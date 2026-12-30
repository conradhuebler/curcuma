/*
 * < CUDA runtime API on SYCL - implementation >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026), see syclrt.h.
 */
#include "syclrt.h"

#include <algorithm>
#include <atomic>
#include <cstdlib>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

struct SyclrtStream {
    sycl::queue q;
    int dev = 0;
    bool blocking = true;   ///< takes part in the ordering with the default stream
};
struct SyclrtEvent {
    int dev = 0;                  ///< device of the recording stream
    std::vector<sycl::event> e;   ///< several after a record on the legacy stream: one per blocking stream
    bool recorded = false;
    bool timing = true;
};

namespace {
/// Transfers through the compute engine instead of the copy engine (before the adapter loads; a user value wins). With
/// the copy engine, processes sharing a GPU wait forever for their first copy: 1-3 of 4 parallel runs, Arc Pro B70,
/// compute-runtime 26.44, Linux 6.18 xe, Dec 2026. EnableDirectSubmission=0 avoided it too, so it is a driver matter.
const bool g_no_copy_engine = [] {
#ifndef _WIN32
    setenv("UR_L0_V2_FORCE_DISABLE_COPY_OFFLOAD", "1", 0);
#endif
    return true;
}();

thread_local cudaError_t t_error = cudaSuccess;
thread_local std::string t_what;
thread_local int t_device = 0;
std::atomic<int> g_async_error { 0 };

struct InitEntry { syclrt::GlobalInit::Fn fn; const void* value; };
std::vector<InitEntry>& inits()
{
    static std::vector<InitEntry> v;
    return v;
}

struct Device {
    sycl::device dev;
    sycl::context ctx;                  ///< one per GPU: without peer access a shared context fails or hangs (B70 pair)
    sycl::queue q;                      ///< default stream
    sycl::queue peer;                   ///< out of order, this device's half of the copies between two GPUs
    std::vector<SyclrtStream*> streams;
    std::size_t used = 0;
    std::once_flag once;
};

struct Runtime {
    std::vector<std::unique_ptr<Device>> devs;
    std::mutex mtx;
    std::unordered_map<void*, std::pair<int, std::size_t>> allocs;
    std::unordered_map<void*, int> host_allocs;   ///< pinned memory -> device whose context owns it
    std::vector<std::unique_ptr<struct Bounce>> bounces;
};

/// Host staging of one copy between two GPUs; pinned memory belongs to one context, hence one buffer per side.
struct Bounce {
    int src = 0, dst = 0;
    std::size_t size = 0;
    void *a = nullptr, *b = nullptr;
    sycl::event last;
    bool busy = false;   ///< taken, `last` not set yet
};

void asyncHandler(sycl::exception_list l)
{
    for (auto& p : l) {
        try {
            std::rethrow_exception(p);
        } catch (const std::exception&) {
            g_async_error = 1;
        }
    }
}

/// Discrete or integrated Intel GPUs with FP64 and 64-bit atomics, Level Zero only (OpenCL lists the same cards again).
Runtime& rt()
{
    static Runtime* r = [] {
        auto* n = new Runtime;   // never destroyed: the plugin stays loaded until the process ends
        try {
            std::vector<sycl::device> found;
            for (const auto& p : sycl::platform::get_platforms()) {
                if (p.get_backend() != sycl::backend::ext_oneapi_level_zero) continue;
                for (const auto& d : p.get_devices(sycl::info::device_type::gpu)) {
                    if (!d.has(sycl::aspect::fp64) || !d.has(sycl::aspect::atomic64)) continue;
                    const auto sg = d.get_info<sycl::info::device::sub_group_sizes>();
                    if (std::find(sg.begin(), sg.end(), std::size_t(32)) == sg.end()) continue;
                    if (!found.empty() && d.get_platform() != found.front().get_platform()) continue;
                    found.push_back(d);
                }
            }
            if (!found.empty()) {
                for (const auto& d : found) {
                    auto e = std::make_unique<Device>();
                    e->dev = d;
                    e->ctx = sycl::context(d);
                    e->q = sycl::queue(e->ctx, d, asyncHandler, sycl::property::queue::in_order());
                    e->peer = sycl::queue(e->ctx, d, asyncHandler);
                    n->devs.push_back(std::move(e));
                }
            }
        } catch (const std::exception&) {
            n->devs.clear();
        }
        return n;
    }();
    return *r;
}

Device& cur()
{
    Runtime& r = rt();
    if (r.devs.empty()) throw sycl::exception(sycl::make_error_code(sycl::errc::runtime), "no usable Intel GPU");
    Device& d = *r.devs[t_device];
    std::call_once(d.once, [&] {
        for (const auto& i : inits()) i.fn(d.q, i.value);
    });
    return d;
}

bool isDefault(cudaStream_t s) { return s == nullptr || s == cudaStreamLegacy; }

/// True for host memory the driver cannot access by itself (std::vector, stack).
bool pageable(const void* p) { return sycl::get_pointer_type(p, cur().ctx) == sycl::usm::alloc::unknown; }

template <class F> cudaError_t guard(F f)
{
    try {
        f();
        return cudaSuccess;
    } catch (const std::exception& e) {
        syclrt::set_error(cudaErrorUnknown, e.what());
        return cudaErrorUnknown;
    }
}

cudaError_t makeStream(cudaStream_t* s, bool blocking, bool high)
{
    return guard([&] {
        Device& d = cur();
        const sycl::property_list pl = high
            ? sycl::property_list { sycl::property::queue::in_order(), sycl::ext::oneapi::property::queue::priority_high() }
            : sycl::property_list { sycl::property::queue::in_order() };
        auto* n = new SyclrtStream { sycl::queue(d.ctx, d.dev, asyncHandler, pl), t_device, blocking };
        std::lock_guard<std::mutex> l(rt().mtx);
        d.streams.push_back(n);
        *s = n;
    });
}
} // namespace

namespace syclrt {
GlobalInit::GlobalInit(Fn fn, const void* value) { inits().push_back({ fn, value }); }

void set_error(cudaError_t e, const char* what)
{
    t_error = e;
    t_what = what ? what : "";
}

int current_device() { return t_device; }

sycl::queue& queue_for(cudaStream_t s)
{
    if (!isDefault(s)) return s->q;
    Device& d = cur();
    std::vector<sycl::queue> qs;
    {
        std::lock_guard<std::mutex> l(rt().mtx);
        for (auto* st : d.streams)
            if (st->blocking) qs.push_back(st->q);
    }
    for (auto& q : qs) q.wait();
    return d.q;
}

void finish(cudaStream_t s)
{
    if (isDefault(s)) cur().q.wait_and_throw();
}
} // namespace syclrt

cudaError_t cudaGetLastError()
{
    cudaError_t e = t_error;
    t_error = cudaSuccess;
    if (e == cudaSuccess && g_async_error.exchange(0)) e = cudaErrorUnknown;
    return e;
}

const char* cudaGetErrorString(cudaError_t e)
{
    if (e == cudaSuccess) return "no error";
    if (e == cudaErrorNotSupported) return "not supported by the SYCL backend";
    if (e == cudaErrorMemoryAllocation) return "out of device memory";
    return t_what.empty() ? "SYCL error" : t_what.c_str();
}

cudaError_t cudaGetDeviceCount(int* n)
{
    *n = static_cast<int>(rt().devs.size());
    return *n > 0 ? cudaSuccess : cudaErrorInvalidDevice;
}
cudaError_t cudaGetDevice(int* d)
{
    *d = t_device;
    return cudaSuccess;
}
cudaError_t cudaSetDevice(int d)
{
    if (d < 0 || d >= static_cast<int>(rt().devs.size())) return cudaErrorInvalidDevice;
    t_device = d;
    return cudaSuccess;
}

cudaError_t cudaGetDeviceProperties(cudaDeviceProp* p, int i)
{
    if (i < 0 || i >= static_cast<int>(rt().devs.size())) return cudaErrorInvalidDevice;
    return guard([&] {
        const sycl::device& d = rt().devs[i]->dev;
        *p = cudaDeviceProp {};
        std::strncpy(p->name, d.get_info<sycl::info::device::name>().c_str(), sizeof(p->name) - 1);
        p->totalGlobalMem = d.get_info<sycl::info::device::global_mem_size>();
        p->multiProcessorCount = static_cast<int>(d.get_info<sycl::info::device::max_compute_units>()) / 8;
    });
}

int syclrt::fp32_ratio(int i)
{
    namespace sx = sycl::ext::oneapi::experimental;
    if (i < 0 || i >= static_cast<int>(rt().devs.size())) return 0;
    try {
        const auto a = rt().devs[i]->dev.get_info<sx::info::device::architecture>();
        return a == sx::architecture::intel_gpu_bmg_g21 || a == sx::architecture::intel_gpu_bmg_g31 ? 16 : 0;
    } catch (const sycl::exception&) {   // architecture unknown to this compiler version
        return 0;
    }
}

cudaError_t cudaDeviceGetAttribute(int* v, cudaDeviceAttr a, int i)
{
    if (i < 0 || i >= static_cast<int>(rt().devs.size())) return cudaErrorInvalidDevice;
    return guard([&] {
        const sycl::device& d = rt().devs[i]->dev;
        switch (a) {
        case cudaDevAttrMultiProcessorCount: *v = static_cast<int>(d.get_info<sycl::info::device::max_compute_units>()) / 8; break;
        // Only read by the cuBLAS stack model of gpu_utils.cpp, which has no counterpart in oneMKL.
        case cudaDevAttrMaxThreadsPerMultiProcessor: *v = 0; break;
        case cudaDevAttrSingleToDoublePrecisionPerfRatio:   // no such query in SYCL: unknown, see fp32_ratio
        case cudaDevAttrComputeCapabilityMajor:
        case cudaDevAttrComputeCapabilityMinor: *v = 0; break;
        case cudaDevAttrMaxSharedMemoryPerBlockOptin: *v = static_cast<int>(d.get_info<sycl::info::device::local_mem_size>()); break;
        }
    });
}

cudaError_t cudaDeviceSynchronize()
{
    // CUDA waits for every stream of the device, not only for the default one
    return guard([] {
        syclrt::queue_for(nullptr).wait_and_throw();
        std::vector<sycl::queue> qs;
        {
            std::lock_guard<std::mutex> l(rt().mtx);
            for (cudaStream_t s : cur().streams) qs.push_back(s->q);
        }
        for (sycl::queue& q : qs) q.wait_and_throw();
    });
}

cudaError_t cudaMemGetInfo(std::size_t* free, std::size_t* total)
{
    return guard([&] {
        Device& d = cur();
        *total = d.dev.get_info<sycl::info::device::global_mem_size>();
        if (d.dev.has(sycl::aspect::ext_intel_free_memory)) {
            *free = d.dev.get_info<sycl::ext::intel::info::device::free_memory>();
        } else {   // own allocations only, other processes are not seen
            std::lock_guard<std::mutex> l(rt().mtx);
            *free = *total > d.used ? *total - d.used : 0;
        }
    });
}

cudaError_t cudaDeviceCanAccessPeer(int* c, int, int)
{
    *c = 0;
    return cudaSuccess;
}
cudaError_t cudaDeviceEnablePeerAccess(int, unsigned) { return cudaErrorNotSupported; }
cudaError_t cudaDeviceGetStreamPriorityRange(int* least, int* greatest)
{
    *least = 0;
    *greatest = -1;
    return cudaSuccess;
}

cudaError_t cudaMalloc(void** p, std::size_t b)
{
    *p = nullptr;
    const cudaError_t e = guard([&] {
        Device& d = cur();
        *p = sycl::malloc_device(b, d.dev, d.ctx);
        if (*p) {
            std::lock_guard<std::mutex> l(rt().mtx);
            rt().allocs[*p] = { t_device, b };
            d.used += b;
        }
    });
    if (e != cudaSuccess) return e;
    return *p ? cudaSuccess : cudaErrorMemoryAllocation;
}

cudaError_t cudaFree(void* p)
{
    if (!p) return cudaSuccess;
    return guard([&] {
        std::vector<sycl::queue> qs;
        std::optional<sycl::context> ctx;   // not default-constructed: that creates a context (2 ms)
        {
            std::lock_guard<std::mutex> l(rt().mtx);
            auto it = rt().allocs.find(p);
            if (it == rt().allocs.end()) return;
            Device& d = *rt().devs[it->second.first];
            d.used -= it->second.second;
            for (auto* s : d.streams) qs.push_back(s->q);
            qs.push_back(d.peer);
            ctx = d.ctx;
            rt().allocs.erase(it);
        }
        for (auto& q : qs) q.wait();   // cudaFree waits for work that may still use the memory; sycl::free does not
        sycl::free(p, *ctx);
    });
}

cudaError_t cudaMallocHost(void** p, std::size_t b)
{
    *p = nullptr;
    const cudaError_t e = guard([&] {
        *p = sycl::malloc_host(b, cur().ctx);
        std::lock_guard<std::mutex> l(rt().mtx);
        if (*p) rt().host_allocs[*p] = t_device;
    });
    if (e != cudaSuccess) return e;
    return *p ? cudaSuccess : cudaErrorMemoryAllocation;
}
cudaError_t cudaFreeHost(void* p)
{
    if (!p) return cudaSuccess;
    return guard([&] {
        std::lock_guard<std::mutex> l(rt().mtx);
        auto it = rt().host_allocs.find(p);
        if (it == rt().host_allocs.end()) return;
        sycl::free(p, rt().devs[it->second]->ctx);
        rt().host_allocs.erase(it);
    });
}

cudaError_t cudaMemcpy(void* d, const void* s, std::size_t b, cudaMemcpyKind)
{
    if (b == 0) return cudaSuccess;
    return guard([&] { syclrt::queue_for(nullptr).memcpy(d, s, b).wait_and_throw(); });
}
cudaError_t cudaMemcpyAsync(void* d, const void* s, std::size_t b, cudaMemcpyKind k, cudaStream_t st)
{
    if (b == 0) return cudaSuccess;
    return guard([&] {
        sycl::event e = syclrt::queue_for(st).memcpy(d, s, b);
        const bool wait = isDefault(st) || (k == cudaMemcpyHostToDevice && pageable(s)) || (k == cudaMemcpyDeviceToHost && pageable(d));
        if (wait) e.wait_and_throw();
    });
}
/// GPU -> pinned host -> pinned host -> GPU. The stream belongs to one of the two devices and is ordered as in CUDA:
/// the copy starts after its earlier work, its later work starts after the copy. Nothing blocks the caller.
cudaError_t cudaMemcpyPeerAsync(void* d, int dd, const void* s, int sd, std::size_t b, cudaStream_t st)
{
    if (b == 0) return cudaSuccess;
    if (dd == sd) return cudaMemcpyAsync(d, s, b, cudaMemcpyDeviceToDevice, st);
    return guard([&] {
        Runtime& r = rt();
        Device &S = *r.devs.at(sd), &D = *r.devs.at(dd);
        sycl::queue& q = syclrt::queue_for(st);
        const int qd = isDefault(st) ? t_device : st->dev;
        if (qd != sd && qd != dd) throw sycl::exception(sycl::make_error_code(sycl::errc::invalid), "peer copy on a third device");
        Bounce* w = nullptr;
        {
            std::lock_guard<std::mutex> l(r.mtx);
            for (auto& x : r.bounces)
                if (!x->busy && x->b && x->src == sd && x->dst == dd && x->size >= b
                    && x->last.get_info<sycl::info::event::command_execution_status>() == sycl::info::event_command_status::complete) {
                    w = x.get();
                    break;
                }
            if (!w) {
                r.bounces.push_back(std::make_unique<Bounce>());
                w = r.bounces.back().get();
                w->src = sd;
                w->dst = dd;
                w->size = std::max<std::size_t>(b, 4096);
                w->a = sycl::malloc_host(w->size, S.ctx);
                w->b = sycl::malloc_host(w->size, D.ctx);
                if (!w->a || !w->b) throw sycl::exception(sycl::make_error_code(sycl::errc::memory_allocation), "peer staging buffer");
            }
            w->busy = true;
        }
        void *ha = w->a, *hb = w->b;
        auto hop = [&](sycl::event e) {
            return q.submit([&](sycl::handler& h) { h.depends_on(e); h.host_task([=] { std::memcpy(hb, ha, b); }); });
        };
        sycl::event last;
        if (qd == dd) {
            const sycl::event before = q.ext_oneapi_submit_barrier();
            // the source device sees the dependency through a host task: its event lives in the other context
            const sycl::event ready = S.peer.submit([&](sycl::handler& h) { h.depends_on(before); h.host_task([] {}); });
            const sycl::event up = S.peer.submit([&](sycl::handler& h) { h.depends_on(ready); h.memcpy(ha, s, b); });
            hop(up);
            last = q.memcpy(d, hb, b);
        } else {
            const sycl::event h2 = hop(q.memcpy(ha, s, b));
            const sycl::event down = D.peer.submit([&](sycl::handler& h) { h.depends_on(h2); h.memcpy(d, hb, b); });
            last = q.submit([&](sycl::handler& h) { h.depends_on(down); h.host_task([] {}); });
        }
        {
            std::lock_guard<std::mutex> l(r.mtx);
            w->last = last;
            w->busy = false;
        }
        if (isDefault(st)) last.wait_and_throw();
    });
}
cudaError_t syclrtPeerCopy(void* dst, cudaStream_t to, const void* src, cudaStream_t from, std::size_t bytes, bool hold)
{
    if (bytes == 0) return cudaSuccess;
    return guard([&] {
        Runtime& r = rt();
        const int sd = from->dev, dd = to->dev;
        Device &S = *r.devs.at(sd), &D = *r.devs.at(dd);
        sycl::queue &qs = syclrt::queue_for(from), &qd = syclrt::queue_for(to);
        Bounce* w = nullptr;
        {
            std::lock_guard<std::mutex> l(r.mtx);
            for (auto& x : r.bounces)
                if (!x->busy && x->src == sd && x->dst == dd && x->size >= bytes && !x->b
                    && x->last.get_info<sycl::info::event::command_execution_status>() == sycl::info::event_command_status::complete) {
                    w = x.get();
                    break;
                }
            if (!w) {
                r.bounces.push_back(std::make_unique<Bounce>());
                w = r.bounces.back().get();
                w->src = sd;
                w->dst = dd;
                w->size = bytes;
                w->a = sycl::malloc_host(bytes, S.ctx);
                w->b = nullptr;
                if (!w->a) throw sycl::exception(sycl::make_error_code(sycl::errc::memory_allocation), "peer staging buffer");
            }
            w->busy = true;
        }
        char* host = static_cast<char*>(w->a);
        const sycl::event written = qs.ext_oneapi_submit_barrier();
        // events of one context reach the other one through host tasks
        const sycl::event unused = qd.ext_oneapi_submit_barrier();
        std::vector<sycl::event> ups, downs;
        const std::size_t piece = std::size_t(8) << 20;
        for (std::size_t o = 0; o < bytes; o += piece) {
            const std::size_t len = std::min(piece, bytes - o);
            const char* s = static_cast<const char*>(src) + o;
            char* d = static_cast<char*>(dst) + o;
            ups.push_back(S.peer.submit([&](sycl::handler& h) { h.depends_on(written); h.memcpy(host + o, s, len); }));
            const sycl::event there = D.peer.submit([&](sycl::handler& h) { h.depends_on(ups.back()); h.depends_on(unused); h.host_task([] {}); });
            downs.push_back(D.peer.submit([&](sycl::handler& h) { h.depends_on(there); h.memcpy(d, host + o, len); }));
        }
        const sycl::event last = qd.ext_oneapi_submit_barrier(downs);
        if (hold) qs.ext_oneapi_submit_barrier(ups);
        std::lock_guard<std::mutex> l(r.mtx);
        w->last = last;
        w->busy = false;
    });
}
cudaError_t cudaMemcpyPeer(void* d, int dd, const void* s, int sd, std::size_t b)
{
    const int keep = t_device;
    t_device = dd;
    const cudaError_t e = cudaMemcpyPeerAsync(d, dd, s, sd, b, nullptr);
    t_device = keep;
    return e;
}
// Claude Generated (Dec 2026), used by the native QM kernels.
cudaError_t cudaMemcpy2DAsync(void* d, std::size_t dp, const void* s, std::size_t sp, std::size_t w, std::size_t h, cudaMemcpyKind k, cudaStream_t st)
{
    if (w == 0 || h == 0) return cudaSuccess;
    return guard([&] {
        sycl::event e = syclrt::queue_for(st).ext_oneapi_memcpy2d(d, dp, s, sp, w, h);
        const bool wait = isDefault(st) || (k == cudaMemcpyHostToDevice && pageable(s)) || (k == cudaMemcpyDeviceToHost && pageable(d));
        if (wait) e.wait_and_throw();
    });
}
/// Page-locks memory of the caller for the copies. The copy functions still treat it as pageable and wait.
cudaError_t cudaHostRegister(void* p, std::size_t b, unsigned)
{
    return guard([&] { sycl::ext::oneapi::experimental::prepare_for_device_copy(p, b, cur().ctx); });
}
cudaError_t cudaHostUnregister(void* p)
{
    return guard([&] { sycl::ext::oneapi::experimental::release_from_device_copy(p, cur().ctx); });
}
cudaError_t cudaMemsetAsync(void* p, int v, std::size_t b, cudaStream_t s)
{
    if (b == 0) return cudaSuccess;
    return guard([&] {
        syclrt::queue_for(s).memset(p, v, b);
        syclrt::finish(s);
    });
}

cudaError_t cudaStreamCreate(cudaStream_t* s) { return makeStream(s, true, false); }
cudaError_t cudaStreamCreateWithFlags(cudaStream_t* s, unsigned f) { return makeStream(s, !(f & cudaStreamNonBlocking), false); }
cudaError_t cudaStreamCreateWithPriority(cudaStream_t* s, unsigned f, int prio) { return makeStream(s, !(f & cudaStreamNonBlocking), prio < 0); }
cudaError_t cudaStreamDestroy(cudaStream_t s)
{
    if (isDefault(s)) return cudaSuccess;
    return guard([&] {
        s->q.wait();
        {
            std::lock_guard<std::mutex> l(rt().mtx);
            auto& v = rt().devs[s->dev]->streams;
            v.erase(std::remove(v.begin(), v.end(), s), v.end());
        }
        delete s;
    });
}
cudaError_t cudaStreamSynchronize(cudaStream_t s)
{
    const cudaError_t e = guard([&] { syclrt::queue_for(s).wait_and_throw(); });
    if (e == cudaSuccess && g_async_error.exchange(0)) return cudaErrorUnknown;
    return e;
}
cudaError_t cudaStreamQuery(cudaStream_t s)
{
    return isDefault(s) || s->q.ext_oneapi_empty() ? cudaSuccess : cudaErrorNotReady;
}
cudaError_t cudaStreamWaitEvent(cudaStream_t s, cudaEvent_t e, unsigned)
{
    if (!e || !e->recorded) return cudaSuccess;
    return guard([&] {
        sycl::queue& q = syclrt::queue_for(s);
        if (e->dev == (isDefault(s) ? t_device : s->dev))
            q.ext_oneapi_submit_barrier(e->e);
        else   // event of another GPU = another context: the wait runs on the host, in stream order
            q.submit([&](sycl::handler& h) { h.depends_on(e->e); h.host_task([] {}); });
        syclrt::finish(s);
    });
}

cudaError_t cudaEventCreate(cudaEvent_t* e) { return cudaEventCreateWithFlags(e, cudaEventDefault); }
cudaError_t cudaEventCreateWithFlags(cudaEvent_t* e, unsigned f)
{
    *e = new SyclrtEvent;
    (*e)->timing = !(f & cudaEventDisableTiming);
    return cudaSuccess;
}
cudaError_t cudaEventDestroy(cudaEvent_t e)
{
    delete e;
    return cudaSuccess;
}
cudaError_t cudaEventRecord(cudaEvent_t e, cudaStream_t s)
{
    return guard([&] {
        e->e.clear();
        e->dev = isDefault(s) ? t_device : s->dev;
        if (s == cudaStreamLegacy) {
            // CUDA orders the legacy stream after every blocking stream, so the event covers their work so far
            // (EEQSolverGPUImpl::orderAfterWorkspace relies on it). Default stream calls have completed on return.
            std::lock_guard<std::mutex> l(rt().mtx);
            for (auto* st : cur().streams)
                if (st->blocking) e->e.push_back(st->q.ext_oneapi_submit_barrier());
        } else {
            sycl::queue& q = syclrt::queue_for(s);
            e->e.push_back(e->timing ? sycl::ext::oneapi::experimental::submit_profiling_tag(q) : q.ext_oneapi_submit_barrier());
        }
        e->recorded = true;
    });
}
cudaError_t cudaEventSynchronize(cudaEvent_t e)
{
    if (!e->recorded) return cudaSuccess;
    return guard([&] { for (auto& x : e->e) x.wait_and_throw(); });
}
cudaError_t cudaEventElapsedTime(float* ms, cudaEvent_t a, cudaEvent_t b)
{
    *ms = 0.f;
    if (a->e.empty() || b->e.empty() || !a->timing || !b->timing) return cudaErrorInvalidValue;
    return guard([&] {
        using end = sycl::info::event_profiling::command_end;
        *ms = static_cast<float>((static_cast<double>(b->e.front().get_profiling_info<end>()) - static_cast<double>(a->e.front().get_profiling_info<end>())) * 1e-6);
    });
}
