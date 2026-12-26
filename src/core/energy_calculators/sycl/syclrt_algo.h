/*
 * < thrust / cub subset on SYCL - Intel GPU backend >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026), see syclrt.h. Scans, reductions and pair sorts run on the device, the segmented
 * sort on the host. All calls are synchronous.
 */
#pragma once
#include "syclrt.h"

#include <algorithm>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace syclrt {
/// USM work memory of one call (the allocator of the runtime reuses freed blocks: 0.2 microseconds per pair of calls).
class WorkBuffer {
public:
    WorkBuffer(sycl::queue& q, std::size_t bytes, bool host)
        : m_q(q)
        , m_p(host ? sycl::malloc_host(bytes, q) : sycl::malloc_device(bytes, q))
    {
        if (!m_p) throw std::runtime_error("work memory: allocation failed");
    }
    ~WorkBuffer() { sycl::free(m_p, m_q); }
    WorkBuffer(const WorkBuffer&) = delete;
    WorkBuffer& operator=(const WorkBuffer&) = delete;
    template <class T> T* as() const { return static_cast<T*>(m_p); }

private:
    sycl::queue& m_q;
    void* m_p;
};

/// Scan in chunks: sums per chunk on the device, offsets on the host, scan inside each chunk on the device. A chunk is read by
/// one work item, load after load, so short arrays get short chunks (with 1024 fixed, 14000 values kept 14 items busy).
template <class T> void scan(cudaStream_t s, const T* in, T* out, std::size_t n, bool inclusive)
{
    if (n == 0) return;
    sycl::queue& q = queue_for(s);
    const std::size_t C = std::clamp<std::size_t>(n / 4096, 32, 1024);
    const std::size_t nc = (n + C - 1) / C;
    WorkBuffer buf(q, nc * sizeof(T), true);
    T* sum = buf.as<T>();
    q.parallel_for(sycl::range<1>(nc), [=](sycl::id<1> c) {
         T a = 0;
         for (std::size_t i = c[0] * C, e = sycl::min(n, i + C); i < e; ++i) a += in[i];
         sum[c] = a;
     }).wait_and_throw();
    std::exclusive_scan(sum, sum + nc, sum, T(0));
    q.parallel_for(sycl::range<1>(nc), [=](sycl::id<1> c) {
         T a = sum[c];
         for (std::size_t i = c[0] * C, e = sycl::min(n, i + C); i < e; ++i) {
             const T v = in[i];   // in == out is allowed
             out[i] = inclusive ? a + v : a;
             a += v;
         }
     }).wait_and_throw();
}

/// Stable sort of (key, value) pairs by a non-negative integer key: radix sort, 6 bits per pass, lowest digit first. One sub-group
/// per chunk of consecutive pairs takes 32 at a time; pairs with the same digit find each other by one mask per digit bit, and
/// their order in the row is their order in the output. With one work item per chunk, pair after pair, 4.1 million pairs took
/// 37 instead of 3.5 ms (Arc Pro B70, 8 passes).
template <class K, class V> void sort_pairs(cudaStream_t s, const K* kin, K* kout, const V* vin, V* vout, std::size_t n)
{
    static_assert(std::is_integral_v<K>);
    if (n == 0) return;
    sycl::queue& q = queue_for(s);
    constexpr std::size_t W = 256, S = 32;   // items per group and per sub-group
    const std::size_t C = n < 1000000 ? 256 : 512;   // pairs per sub-group
    constexpr int bits = 6, D = 1 << bits;
    const std::size_t nc = (n + C - 1) / C;
    WorkBuffer hb(q, 2 * nc * sizeof(K), true), kb(q, n * sizeof(K), false), vb(q, n * sizeof(V), false);
    WorkBuffer cb(q, nc * D * sizeof(unsigned), false);
    const sycl::nd_range<1> items((nc * S + W - 1) / W * W, W);
    K* lim = hb.as<K>();   // smallest and largest key per chunk
    q.parallel_for(items, [=](sycl::nd_item<1> it) [[sycl::reqd_sub_group_size(S)]] {
         const auto sg = it.get_sub_group();
         const std::size_t c = it.get_global_id(0) / S, l = sg.get_local_id()[0];
         if (c >= nc) return;
         K lo = kin[c * C], hi = lo;
         for (std::size_t i = c * C + l, e = sycl::min(n, c * C + C); i < e; i += S) {
             lo = sycl::min(lo, kin[i]);
             hi = sycl::max(hi, kin[i]);
         }
         lo = sycl::reduce_over_group(sg, lo, sycl::minimum<K>());
         hi = sycl::reduce_over_group(sg, hi, sycl::maximum<K>());
         if (l == 0) { lim[2 * c] = lo; lim[2 * c + 1] = hi; }
     }).wait_and_throw();
    const auto mm = std::minmax_element(lim, lim + 2 * nc);
    const K kmin = *mm.first, kmax = *mm.second;
    if (kmin < 0) throw std::runtime_error("sort_pairs: negative key");
    int passes = 1;
    while (passes * bits < static_cast<int>(8 * sizeof(K)) && (kmax >> (passes * bits)) != 0) ++passes;
    unsigned* cnt = cb.as<unsigned>();
    const K* ks = kin;
    const V* vs = vin;
    K* kt = kb.as<K>();
    V* vt = vb.as<V>();
    for (int p = 0; p < passes; ++p) {
        const int sh = p * bits;
        for (const bool place : { false, true }) {   // count the digits of every chunk, then write the pairs behind the scanned counts
            q.submit([&](sycl::handler& g) {
                sycl::local_accessor<unsigned, 1> h(W / S * D, g);
                g.parallel_for(items, [=](sycl::nd_item<1> it) [[sycl::reqd_sub_group_size(S)]] {
                    const auto sg = it.get_sub_group();
                    const std::size_t c = it.get_global_id(0) / S;
                    if (c >= nc) return;
                    const unsigned l = sg.get_local_id()[0], me = 1u << l;
                    unsigned* const next = &h[it.get_local_id(0) / S * D];
                    const auto mask = [&](bool b) { return sycl::reduce_over_group(sg, b ? me : 0u, sycl::bit_or<unsigned>()); };
                    for (int d = l; d < D; d += S) next[d] = place ? cnt[d * nc + c] : 0u;
                    sycl::group_barrier(sg);
                    for (std::size_t i0 = c * C, e = sycl::min(n, c * C + C); i0 < e; i0 += S) {
                        const std::size_t i = i0 + l;
                        const bool on = i < e;
                        const K k = on ? ks[i] : K(0);
                        const unsigned d = static_cast<unsigned>((k >> sh) & (D - 1));
                        unsigned same = mask(on);   // pairs of this row with my digit
                        for (int b = 0; b < bits; ++b) {
                            const bool set = (d >> b) & 1u;
                            const unsigned m = mask(on && set);
                            same &= set ? m : ~m;
                        }
                        const unsigned before = sycl::popcount(same & (me - 1u)), o = on ? next[d] : 0u;
                        if (place && on) {
                            kt[o + before] = k;
                            vt[o + before] = vs[i];
                        }
                        sycl::group_barrier(sg);
                        if (on && before == 0) next[d] = o + sycl::popcount(same);
                        sycl::group_barrier(sg);
                    }
                    if (!place)
                        for (int d = l; d < D; d += S) cnt[d * nc + c] = next[d];
                });
            });
            if (!place) scan(s, cnt, cnt, nc * D, false);
        }
        if (p == 0) {   // from now on between the work memory and the output
            ks = kt; vs = vt; kt = kout; vt = vout;
        } else {
            K* k = const_cast<K*>(ks);
            V* v = const_cast<V*>(vs);
            ks = kt; vs = vt; kt = k; vt = v;
        }
    }
    if (ks != kout) {
        q.memcpy(kout, ks, n * sizeof(K));
        q.memcpy(vout, vs, n * sizeof(V));
    }
    q.wait_and_throw();
}
} // namespace syclrt

namespace thrust {
template <class T> struct device_ptr {
    T* p = nullptr;
    device_ptr() = default;
    explicit device_ptr(T* q) : p(q) {}
    device_ptr operator+(std::ptrdiff_t n) const { return device_ptr(p + n); }
    std::ptrdiff_t operator-(device_ptr o) const { return p - o.p; }
};
namespace cuda {
struct Policy { cudaStream_t s = nullptr; };
struct Par { Policy on(cudaStream_t s) const { return { s }; } };
inline constexpr Par par {};
} // namespace cuda

template <class T> T* raw(T* p) { return p; }
template <class T> T* raw(device_ptr<T> p) { return p.p; }

template <class I, class O> void exclusive_scan(cuda::Policy c, I b, I e, O o) { syclrt::scan(c.s, raw(b), raw(o), e - b, false); }
template <class I, class O> void inclusive_scan(cuda::Policy c, I b, I e, O o) { syclrt::scan(c.s, raw(b), raw(o), e - b, true); }
template <class K, class V> void stable_sort_by_key(cuda::Policy c, K b, K e, V v) { syclrt::sort_pairs(c.s, raw(b), raw(b), raw(v), raw(v), e - b); }
template <class K, class V> void sort_by_key(cuda::Policy c, K b, K e, V v) { stable_sort_by_key(c, b, e, v); }
template <class I> void sequence(cuda::Policy c, I b, I e)
{
    auto* p = raw(b);
    using T = std::remove_reference_t<decltype(*p)>;
    syclrt::queue_for(c.s).parallel_for(sycl::range<1>(e - b), [=](sycl::id<1> i) { p[i] = static_cast<T>(i[0]); }).wait_and_throw();
}
template <class M, class I, class O> void gather(cuda::Policy c, M b, M e, I in, O out)
{
    auto *m = raw(b);
    auto *x = raw(in);
    auto *y = raw(out);
    syclrt::queue_for(c.s).parallel_for(sycl::range<1>(e - b), [=](sycl::id<1> i) { y[i] = x[m[i]]; }).wait_and_throw();
}
template <class I, class J, class O, class F> void transform(cuda::Policy c, I b, I e, J b2, O out, F f)
{
    auto *x = raw(b);
    auto *z = raw(b2);
    auto *y = raw(out);
    syclrt::queue_for(c.s).parallel_for(sycl::range<1>(e - b), [=](sycl::id<1> i) { y[i] = f(x[i], z[i]); }).wait_and_throw();
}
} // namespace thrust

namespace cub {
struct EmptyStorage { int unused; };
template <class T, int N> struct BlockReduce {
    using TempStorage = EmptyStorage;
    BlockReduce(TempStorage&) {}
    T Sum(T v) const { return sycl::reduce_over_group(syclrt::tw::get_work_group<3>(), v, sycl::plus<T>()); }
};
template <class T, int N> struct BlockScan {
    using TempStorage = EmptyStorage;
    BlockScan(TempStorage&) {}
    void ExclusiveSum(T in, T& out, T& total) const
    {
        const auto g = syclrt::tw::get_work_group<3>();
        out = sycl::exclusive_scan_over_group(g, in, sycl::plus<T>());
        total = sycl::reduce_over_group(g, in, sycl::plus<T>());
    }
};
namespace detail {
/// cub convention: a call with tmp == nullptr only returns the size of the work buffer.
template <class F> cudaError_t run(void* tmp, std::size_t& bytes, F f)
{
    if (!tmp) {
        bytes = 1;
        return cudaSuccess;
    }
    try {
        f();
        return cudaSuccess;
    } catch (const std::exception& e) {
        syclrt::set_error(cudaErrorUnknown, e.what());
        return cudaErrorUnknown;
    }
}
} // namespace detail
struct DeviceScan {
    template <class T> static cudaError_t ExclusiveSum(void* t, std::size_t& b, const T* in, T* out, int n, cudaStream_t s)
    {
        return detail::run(t, b, [&] { syclrt::scan(s, in, out, n, false); });
    }
    template <class T> static cudaError_t ExclusiveSum(void* t, std::size_t& b, T* in, T* out, int n, cudaStream_t s) { return ExclusiveSum(t, b, static_cast<const T*>(in), out, n, s); }
};
struct DeviceReduce {
    template <class T> static cudaError_t Max(void* t, std::size_t& b, T* in, T* out, int n, cudaStream_t s)
    {
        return detail::run(t, b, [&] {
            sycl::queue& q = syclrt::queue_for(s);
            const std::size_t m = n, C = 1024, nc = (m + C - 1) / C;
            if (m == 0) return;
            syclrt::WorkBuffer buf(q, nc * sizeof(T), true);
            T* top = buf.as<T>();
            q.parallel_for(sycl::range<1>(nc), [=](sycl::id<1> c) {
                 T a = in[c[0] * C];
                 for (std::size_t i = c[0] * C + 1, e = sycl::min(m, c[0] * C + C); i < e; ++i) a = sycl::max(a, in[i]);
                 top[c] = a;
             }).wait_and_throw();
            const T best = *std::max_element(top, top + nc);
            q.memcpy(out, &best, sizeof(T)).wait_and_throw();
        });
    }
};
struct DeviceRadixSort {
    template <class K, class V> static cudaError_t SortPairs(void* t, std::size_t& b, K* ki, K* ko, V* vi, V* vo, int n, int, int, cudaStream_t s)
    {
        return detail::run(t, b, [&] { syclrt::sort_pairs(s, ki, ko, vi, vo, n); });
    }
};
struct DeviceSegmentedSort {
    template <class K, class O> static cudaError_t SortKeys(void* t, std::size_t& b, K* in, K* out, long long n, int nseg, O* beg, O* end, cudaStream_t s)
    {
        return detail::run(t, b, [&] {
            sycl::queue& q = syclrt::queue_for(s);
            std::vector<K> k(n);
            std::vector<std::remove_const_t<O>> o(nseg), e(nseg);
            q.memcpy(k.data(), in, n * sizeof(K));
            q.memcpy(o.data(), beg, nseg * sizeof(O));
            q.memcpy(e.data(), end, nseg * sizeof(O));
            q.wait_and_throw();
            for (int i = 0; i < nseg; ++i) std::sort(k.begin() + o[i], k.begin() + e[i]);
            q.memcpy(out, k.data(), n * sizeof(K)).wait_and_throw();
        });
    }
};
} // namespace cub
