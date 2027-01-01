/*
 * < gfn1/gfn2, localised orbitals: the block products of the correction steps on an Intel GPU >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). Takes the place of `struct Product` of cuda/xtb_gpu_local.cu in the SYCL plugin and is
 * included from there, after Buf. The terms of every result tile as one list; the kernel: xtb_local_kernel_sycl.cpp. A transposed
 * product gets its A tiles transposed at its first run: they (pieces U, S C, C) stay fixed during a solve, but not from one
 * solve to the next, while the lists (and no upload()) may. So solve() resets `turned` for the transposed products.
 */

struct Product {
    std::vector<const float*> a, b;
    std::vector<float*> c;       ///< result tiles that have at least one term
    std::vector<int> start;      ///< terms of tile t: start[t] .. start[t + 1] - 1
    Buf da, db, dc, ds;
    mutable Buf dt, dq;            ///< transposed A tiles and their pointer list
    mutable bool turned = false;   ///< dq holds the A tiles of this solve
    void clear() { a.clear(); b.clear(); c.clear(); start.assign(1, 0); }
    void build(const std::vector<float*>& out, const std::vector<std::vector<std::pair<const float*, const float*>>>& terms)
    {
        clear();
        for (std::size_t o = 0; o < terms.size(); ++o) {
            if (terms[o].empty()) continue;
            for (const auto& [x, y] : terms[o]) { a.push_back(x); b.push_back(y); }
            c.push_back(out[o]);
            start.push_back(static_cast<int>(a.size()));
        }
    }
    bool upload()
    {
        turned = false;
        const std::size_t n = std::max<std::size_t>(1, a.size()) * sizeof(float*);
        if (!da.need(n) || !db.need(n) || !dc.need(n) || !ds.need(start.size() * sizeof(int))) return false;
        if (c.empty()) return true;
        cudaMemcpy(da.p, a.data(), a.size() * sizeof(float*), cudaMemcpyHostToDevice);
        cudaMemcpy(db.p, b.data(), b.size() * sizeof(float*), cudaMemcpyHostToDevice);
        cudaMemcpy(dc.p, c.data(), c.size() * sizeof(float*), cudaMemcpyHostToDevice);
        return cudaMemcpy(ds.p, start.data(), start.size() * sizeof(int), cudaMemcpyHostToDevice) == cudaSuccess;
    }

    // ESIMD: one work item is one hardware thread; accumulators and loaded vectors are registers we choose ourselves
    /// copies of the A tiles (k x m, lda rows) as m x k
    bool transpose(sycl::queue& q, int m, int k, int lda) const
    {
        std::vector<const float*> from(a);
        std::sort(from.begin(), from.end());
        from.erase(std::unique(from.begin(), from.end()), from.end());
        const std::size_t tile = static_cast<std::size_t>(m) * k;
        if (!dt.need(from.size() * tile * sizeof(float)) || !dq.need(a.size() * sizeof(float*))) return false;
        float* to = static_cast<float*>(dt.p);
        std::vector<const float*> list(a.size());
        for (std::size_t i = 0; i < a.size(); ++i)
            list[i] = to + tile * (std::lower_bound(from.begin(), from.end(), a[i]) - from.begin());
        q.memcpy(dq.p, list.data(), list.size() * sizeof(float*)).wait();
        const float** src = sycl::malloc_device<const float*>(from.size(), q);
        if (!src) return false;
        q.memcpy(src, from.data(), from.size() * sizeof(float*));
        q.parallel_for(sycl::range<3>(from.size(), k, m), [=](sycl::id<3> id) {
             to[id[0] * tile + id[1] * m + id[2]] = src[id[0]][id[2] * lda + id[1]];
         }).wait();
        sycl::free(src, q);
        turned = true;
        return true;
    }
    bool run(cublasHandle_t h, bool transposed, int m, int n, int k, int lda, int ldb, float f) const
    {
        if (c.empty()) return true;
        try {
            sycl::queue& q = syclrt::queue_for(h->stream);
            if (transposed && !turned && !transpose(q, m, k, lda)) return false;
            curcuma::xtb::local_sycl::product(q, static_cast<const float* const*>(transposed ? dq.p : da.p),
                static_cast<const float* const*>(db.p), static_cast<float* const*>(dc.p), static_cast<const int*>(ds.p),
                static_cast<int>(c.size()), m, n, k, transposed ? m : lda, ldb, f);
            return true;
        } catch (const std::exception& e) {
            syclrt::set_error(cudaErrorUnknown, e.what());
            return false;
        }
    }
};
