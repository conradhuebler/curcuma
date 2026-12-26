/*
 * < GFN-FF kernels: techniques of the SYCL port brought to CUDA >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026): CUDA versions of techniques found while tuning the SYCL kernels
 * (sycl/gfnff_kernels_sycl.cu, docs/GFNFF_SYCL.md "Candidates for CUDA and ROCm"). Included at the end of
 * gfnff_kernels.cu, only without USE_SYCL: scripts/cuda2sycl.py never sees this file, the SYCL build does not change.
 * Same arguments, formulas and fixed-point sums as the kernels they replace; measured on one RTX 5090
 * (docs/GFNFF_CUDA_SYCL_TECHNIQUES_2026-12.md).
 */
#pragma once
#ifndef USE_SYCL

// ---- warp helpers ---------------------------------------------------------------------------------------------------

__device__ __forceinline__ double tw_warp_min(double v)
{
    for (int o = 16; o > 0; o >>= 1) v = fmin(v, __shfl_xor_sync(0xffffffffu, v, o));
    return v;
}
__device__ __forceinline__ double tw_warp_max(double v)
{
    for (int o = 16; o > 0; o >>= 1) v = fmax(v, __shfl_xor_sync(0xffffffffu, v, o));
    return v;
}
__device__ __forceinline__ float tw_warp_maxf(float v)
{
    for (int o = 16; o > 0; o >>= 1) v = fmaxf(v, __shfl_xor_sync(0xffffffffu, v, o));
    return v;
}
__device__ __forceinline__ int tw_warp_sum(int v)
{
    for (int o = 16; o > 0; o >>= 1) v += __shfl_xor_sync(0xffffffffu, v, o);
    return v;
}

// ---- spheres around 32 consecutive atoms (SYCL: k_spheres_sycl, xe_near) --------------------------------------------

/// Spheres (centre, radius) around 32 consecutive atoms, or around the atoms of 32 consecutive entries of list; one warp
/// per sphere. Differences to the centre are formed in FP64, so the radius only needs a relative margin. A partner search
/// over spheres first (tw_near) leaves out blocks that are certainly too far; it never decides a pair.
__global__ void k_spheres_cu(int n, const int* __restrict__ list, const double* __restrict__ cx, const double* __restrict__ cy,
                             const double* __restrict__ cz, float4* __restrict__ sphere)
{
    const int lane = threadIdx.x & 31, warps = (gridDim.x * blockDim.x) >> 5, nb = (n + 31) / 32;
    for (int b = (blockIdx.x * blockDim.x + threadIdx.x) >> 5; b < nb; b += warps) {
        const int p = min(32 * b + lane, n - 1), a = list ? list[p] : p;
        const auto mid = [&](double v) { return static_cast<float>(0.5 * (tw_warp_min(v) + tw_warp_max(v))); };
        const float x = mid(cx[a]), y = mid(cy[a]), z = mid(cz[a]);
        const float dx = static_cast<float>(cx[a] - x), dy = static_cast<float>(cy[a] - y), dz = static_cast<float>(cz[a] - z);
        const float r = sqrtf(tw_warp_maxf(dx * dx + dy * dy + dz * dz)) * (1.f + 1e-5f);
        if (lane == 0) sphere[b] = make_float4(x, y, z, r);
    }
}

/// Calls f(p, valid) for the positions p = first .. n - 1 that may lie within radius of (x, y, z): 32 consecutive ones at a
/// time in ascending order, one per lane, valid = p in range. Without spheres (nullptr, with a cell) every position is visited.
/// d_tw_sphere_margin scales the safety margin: 1 = the SYCL margin (default); the negative control of the ctest
/// gfnff_gpu_tuned_sphere sets it far below 1 with -gfnff.dev_cuda_sphere_margin (Claude Generated, Dec 25, 2026; before,
/// the compile-time macro TW_SPHERE_MARGIN). Per translation unit, uploaded by gfnffSetSphereMargin() only when not 1.
__constant__ float d_tw_sphere_margin = 1.0f;
cudaError_t gfnffSetSphereMargin(float margin)
{
    return cudaMemcpyToSymbol(d_tw_sphere_margin, &margin, sizeof(float));
}
template <typename F>
__device__ __forceinline__ void tw_near(int n, int first, double x, double y, double z, double radius, const float4* sphere, F&& f)
{
    const int lane = threadIdx.x & 31, nb = (n + 31) / 32;
    // FP32 with a margin for the rounding of the position (6e-8 of each coordinate) and of the distance
    const float xf = static_cast<float>(x), yf = static_cast<float>(y), zf = static_cast<float>(z);
    const float m = d_tw_sphere_margin;
    const float r = static_cast<float>(radius) * (1.f + 1e-5f * m) + m * 1.5e-7f * (fabsf(xf) + fabsf(yf) + fabsf(zf));
    for (int b0 = first / 32; b0 < nb; b0 += 32) {
        const int b = b0 + lane;
        bool near = b < nb;
        if (near && sphere) {
            const float4 c = sphere[b];
            const float dx = xf - c.x, dy = yf - c.y, dz = zf - c.z, d = r + c.w;
            near = !(dx * dx + dy * dy + dz * dz > d * d);
        }
        for (unsigned m = __ballot_sync(0xffffffffu, near); m; m &= m - 1u) {
            const int p = 32 * (b0 + __ffs(m) - 1) + lane;
            f(p, p >= first && p < n);
        }
    }
}

// ---- all-pairs list kernels: one row i per warp, 32 partners j > i at a time (SYCL: k_*_sycl) ------------------------
// No pair number has to be turned back into (i, j) (FP64 root and 64-bit loop of the pair-per-thread kernels), a batch
// without a hit costs the distances only, and a batch with hits needs one atomic. Same pair tests in the same statements,
// so the same sets; the downstream sums are fixed point, so the write order does not change a bit.

template <bool WRITE>
__device__ __forceinline__ void tw_cn_pairs(int N, const double* cx, const double* cy, const double* cz, const int* atom_types,
                                            double cutoff_factor, double extra_bohr, int* d_counter, int* idx_i, int* idx_j,
                                            double* rcov_sum, const float4* sphere)
{
    constexpr double CN_RCOV_SCALE = 4.0 / 3.0;
    const int lane = threadIdx.x & 31, warps = (gridDim.x * blockDim.x) >> 5;
    double rmax = 0.0;   // largest radius of the table: most pairs are rejected without the type of j
    for (int z = lane; z < 86; z += 32) rmax = fmax(rmax, d_rcov_d3[z]);
    rmax = tw_warp_max(rmax) * CN_RCOV_SCALE;
    int total = 0;
    for (int i = (blockIdx.x * blockDim.x + threadIdx.x) >> 5; i < N; i += warps) {
        const int zi = atom_types[i];
        if (zi < 1 || zi > 86) continue;
        const double xi = cx[i], yi = cy[i], zic = cz[i];
        const double rcov_i = d_rcov_d3[zi - 1] * CN_RCOV_SCALE;
        const double far = cutoff_factor * (rcov_i + rmax) + extra_bohr, far2 = far * far * (1.0 + 1e-9);
        tw_near(N, i + 1, xi, yi, zic, far, sphere, [&](int j, bool valid) {
            bool in = false;
            double rs = 0.0;
            if (valid) {
                double dx = xi - cx[j];
                double dy = yi - cy[j];
                double dz = zic - cz[j];
                applyMIC(dx, dy, dz);
                const double r2 = dx * dx + dy * dy + dz * dz;
                if (!(r2 > far2)) {
                    const int zj = atom_types[j];
                    if (zj >= 1 && zj <= 86) {
                        // statements of k_generate_cn_pairs_count (the same rounding of the limit)
                        const double rij = sqrt(r2);
                        // nvcc contracts rcov_i + rcov_j of k_generate_cn_pairs_write into fma(rcov_d3[zi], scale, rcov_j);
                        // written out so that rcov_sum has the same bits (the CN chain rule reads it; found by the md5 gate)
                        rs = __fma_rn(d_rcov_d3[zi - 1], CN_RCOV_SCALE, __dmul_rn(d_rcov_d3[zj - 1], CN_RCOV_SCALE));
                        in = rij < cutoff_factor * rs + extra_bohr && rij > 1e-10;
                    }
                }
            }
            if (!WRITE) { total += in; return; }
            const unsigned m = __ballot_sync(0xffffffffu, in);
            if (!m) return;
            int pos = lane == 0 ? atomicAdd(d_counter, __popc(m)) : 0;
            pos = __shfl_sync(0xffffffffu, pos, 0) + __popc(m & ((1u << lane) - 1u));
            if (in) { idx_i[pos] = i; idx_j[pos] = j; rcov_sum[pos] = rs; }
        });
    }
    if (!WRITE) {
        total = tw_warp_sum(total);
        if (lane == 0 && total > 0) atomicAdd(d_counter, total);
    }
}

__global__ void k_generate_cn_pairs_count_cu(int N, const double* __restrict__ cx, const double* __restrict__ cy,
    const double* __restrict__ cz, const int* __restrict__ atom_types, double cutoff_factor, double extra_bohr, int* d_count,
    const float4* __restrict__ sphere)
{
    tw_cn_pairs<false>(N, cx, cy, cz, atom_types, cutoff_factor, extra_bohr, d_count, nullptr, nullptr, nullptr, sphere);
}

__global__ void k_generate_cn_pairs_write_cu(int N, const double* __restrict__ cx, const double* __restrict__ cy,
    const double* __restrict__ cz, const int* __restrict__ atom_types, double cutoff_factor, double extra_bohr, int* d_counter,
    int* idx_i, int* idx_j, double* rcov_sum, const float4* __restrict__ sphere)
{
    tw_cn_pairs<true>(N, cx, cy, cz, atom_types, cutoff_factor, extra_bohr, d_counter, idx_i, idx_j, rcov_sum, sphere);
}

/// k_hb_ab_pairs row by row (candidate set; the emitted triples are key-sorted afterwards).
__global__ void k_hb_ab_pairs_cu(int N, const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    const double* __restrict__ bas, const double* __restrict__ aci, const char* __restrict__ ab_ok, double thr1, int cap,
    int* d_counter, int* ab_i, int* ab_j, const float4* __restrict__ sphere)
{
    const int lane = threadIdx.x & 31, warps = (gridDim.x * blockDim.x) >> 5;
    const double radius = sqrt(thr1);
    for (int i = (blockIdx.x * blockDim.x + threadIdx.x) >> 5; i < N; i += warps) {
        if (!ab_ok[i]) continue;
        const double bi = bas[i], ai = aci[i];
        tw_near(N, i + 1, cx[i], cy[i], cz[i], radius, sphere, [&](int j, bool valid) {
            bool in = false;
            if (valid && ab_ok[j] && !(d_hb_dist2(cx, cy, cz, i, j) > thr1)) {
                const double s1 = bi * aci[j], s2 = bas[j] * ai;
                in = !(s1 < 1e-6 && s2 < 1e-6);
            }
            const unsigned m = __ballot_sync(0xffffffffu, in);
            if (!m) return;
            int pos = lane == 0 ? atomicAdd(d_counter, __popc(m)) : 0;
            pos = __shfl_sync(0xffffffffu, pos, 0) + __popc(m & ((1u << lane) - 1u));
            if (in && pos < cap) { ab_i[pos] = i; ab_j[pos] = j; }
        });
    }
}

/// k_hb_hnb with one warp per atom and the distance test also without a cell (k_hb_hnb keeps every hydrogen there): a
/// superset of the hydrogens with double r^2 <= thr2 (differences rounded once to float, margin 1e-4 thr2 as in k_hb_hnb),
/// in hyd_list order. k_hb_detect_pbc applies the double test. With a cell: the set and order of k_hb_hnb.
__global__ void k_hb_hnb_cu(int N, const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    const char* __restrict__ ab_ok, const int* __restrict__ hyd_list, int n_hyd, double thr2,
    int* __restrict__ count, const int* __restrict__ off, int* __restrict__ out, const float4* __restrict__ sphere)
{
    const int lane = threadIdx.x & 31, warps = (gridDim.x * blockDim.x) >> 5;
    const bool pbc = d_has_pbc != 0;
    const DispRowCell fc = dispRowCell();
    const float thr_hi = static_cast<float>(thr2) * 1.0001f;
    const double radius = sqrt(1.0002 * thr2);   // spheres around the hydrogens in the order of hyd_list
    for (int a = (blockIdx.x * blockDim.x + threadIdx.x) >> 5; a < N; a += warps) {
        int c = 0;
        if (ab_ok[a]) {
            const double xa = cx[a], ya = cy[a], za = cz[a];
            const int base = count ? 0 : off[a];
            tw_near(n_hyd, 0, xa, ya, za, radius, sphere, [&](int hq, bool valid) {
                int H = -1;
                bool keep = false;
                if (valid) {
                    H = hyd_list[hq];
                    keep = true;
                    if (!pbc || fc.ok) {
                        float dx = static_cast<float>(cx[H] - xa), dy = static_cast<float>(cy[H] - ya), dz = static_cast<float>(cz[H] - za);
                        if (pbc) { dx = hbWrapF(dx, fc.Lx, fc.iLx); dy = hbWrapF(dy, fc.Ly, fc.iLy); dz = hbWrapF(dz, fc.Lz, fc.iLz); }
                        keep = !(dx * dx + dy * dy + dz * dz > thr_hi);
                    }
                }
                const unsigned m = __ballot_sync(0xffffffffu, keep);
                if (keep && !count) out[base + c + __popc(m & ((1u << lane) - 1u))] = H;
                c += __popc(m);
            });
        }
        if (count && lane == 0) count[a] = c;
    }
}

/// First position in the sorted keys that is not below key.
__device__ __forceinline__ int tw_key_lower(const long long* keys, int n, long long key)
{
    int lo = 0, hi = n;
    while (lo < hi) {
        const int mid = lo + (hi - lo) / 2;
        if (keys[mid] < key) lo = mid + 1; else hi = mid;
    }
    return lo;
}

/// repPairWanted without a cell, the data of atom i read once; kb..ke are the bond keys of row i (a handful, read in turn).
__device__ __forceinline__ bool tw_rep_pair(int N, int i, int j, double xi, double yi, double zi, const double* cx, const double* cy,
                                            const double* cz, double cutoff_sq, const RepDevTables& t, int kb, int ke)
{
    if (!t.valid[j]) return false;
    const double dx = xi - cx[j], dy = yi - cy[j], dz = zi - cz[j];
    if (dx * dx + dy * dy + dz * dz > cutoff_sq) return false;
    const long long key = static_cast<long long>(i) * N + j;
    for (int k = kb; k < ke; ++k)
        if (t.bond_keys[k] == key) return false;
    return true;
}

/// k_rep_rows_count without a cell (row i per warp, spheres): the pairs of k_rep_pairs_count.
__global__ void k_rep_rows_count_cu(int N, const double* __restrict__ cx, const double* __restrict__ cy,
    const double* __restrict__ cz, double cutoff_sq, RepDevTables t, int* __restrict__ row_count, const float4* __restrict__ sphere)
{
    const int lane = threadIdx.x & 31, warps = (gridDim.x * blockDim.x) >> 5;
    const double radius = sqrt(cutoff_sq);
    for (int i = (blockIdx.x * blockDim.x + threadIdx.x) >> 5; i < N; i += warps) {
        const double xi = cx[i], yi = cy[i], zi = cz[i];
        const int kb = tw_key_lower(t.bond_keys, t.n_bond_keys, static_cast<long long>(i) * N);
        const int ke = tw_key_lower(t.bond_keys, t.n_bond_keys, static_cast<long long>(i + 1) * N);
        int c = 0;
        if (t.valid[i])
            tw_near(N, i + 1, xi, yi, zi, radius, sphere, [&](int j, bool valid) {
                c += valid && tw_rep_pair(N, i, j, xi, yi, zi, cx, cy, cz, cutoff_sq, t, kb, ke);
            });
        c = tw_warp_sum(c);
        if (lane == 0) row_count[i] = c;
    }
}

/// k_rep_rows_build without a cell: the list in (i, j) order, pair values in the statements of k_rep_rows_build.
__global__ void k_rep_rows_build_cu(int N, const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    const int* __restrict__ atom_types, double cutoff_sq, RepDevTables t, const int* __restrict__ row_off,
    int* out_i, int* out_j, double* out_alpha, double* out_repab, double* out_rcut, const float4* __restrict__ sphere)
{
    const int lane = threadIdx.x & 31, warps = (gridDim.x * blockDim.x) >> 5;
    const double radius = sqrt(cutoff_sq);
    for (int i = (blockIdx.x * blockDim.x + threadIdx.x) >> 5; i < N; i += warps) {
        if (!t.valid[i]) continue;
        const double xi = cx[i], yi = cy[i], zic = cz[i];
        const int zi = atom_types[i];
        const int kb = tw_key_lower(t.bond_keys, t.n_bond_keys, static_cast<long long>(i) * N);
        const int ke = tw_key_lower(t.bond_keys, t.n_bond_keys, static_cast<long long>(i + 1) * N);
        int base = row_off[i];
        tw_near(N, i + 1, xi, yi, zic, radius, sphere, [&](int j, bool valid) {
            const bool in = valid && tw_rep_pair(N, i, j, xi, yi, zic, cx, cy, cz, cutoff_sq, t, kb, ke);
            const unsigned m = __ballot_sync(0xffffffffu, in);
            if (in) {
                const int zj = atom_types[j];
                double ff = 1.0;
                if (zi == 1 && zj == 1) {
                    ff = t.hhfac;
                    const int k = repKeyFind(t.hh_keys, t.n_hh_keys, static_cast<long long>(i) * N + j);
                    if (k >= 0) ff *= (t.hh_dist[k] == 2) ? t.hh13 : t.hh14;
                } else if ((zi == 1 && t.metal[j]) || (zj == 1 && t.metal[i])) {
                    ff = 0.85;
                } else if ((zi == 1 && zj == 6) || (zj == 1 && zi == 6)) {
                    ff = 0.91;
                } else if ((zi == 1 && zj == 8) || (zj == 1 && zi == 8)) {
                    ff = 1.04;
                }
                const int slot = base + __popc(m & ((1u << lane) - 1u));
                out_i[slot] = i;
                out_j[slot] = j;
                out_alpha[slot] = sqrt(t.dum[i] * t.dum[j]) * ff;
                out_repab[slot] = t.repz[i] * t.repz[j] * t.repscaln;
                out_rcut[slot] = t.r_cut;
            }
            base += __popc(m);
        });
    }
}

/// D4 pair list as k_disp_rows_count (row_count set) and k_disp_rows_build_idx (row_off, out_i, out_j set), one warp per
/// row i: same pairs in the same order (dispRowPairIn decides).
__global__ void k_disp_rows_cu(int N, const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    const int* __restrict__ atom_types, double cutoff_sq, int* __restrict__ row_count, const int* __restrict__ row_off,
    int* __restrict__ out_i, int* __restrict__ out_j, const float4* __restrict__ sphere)
{
    const int lane = threadIdx.x & 31, warps = (gridDim.x * blockDim.x) >> 5;
    const DispRowCell fc = dispRowCell();
    const float cut_lo = static_cast<float>(cutoff_sq) * (1.f - 1e-4f), cut_hi = static_cast<float>(cutoff_sq) * (1.f + 1e-4f);
    const double radius = sqrt(cutoff_sq);
    for (int i = (blockIdx.x * blockDim.x + threadIdx.x) >> 5; i < N; i += warps) {
        const int zi = atom_types[i];
        int c = 0;
        if (zi >= 1 && zi <= D4_MAX_ELEM) {
            const int base = row_count ? 0 : row_off[i];
            tw_near(N, i + 1, cx[i], cy[i], cz[i], radius, sphere, [&](int j, bool valid) {
                const bool in = valid && dispRowPairIn(cx, cy, cz, atom_types, i, j, cutoff_sq, fc, cut_lo, cut_hi);
                if (row_count) { c += in; return; }
                const unsigned m = __ballot_sync(0xffffffffu, in);
                if (in) {
                    const int slot = base + c + __popc(m & ((1u << lane) - 1u));
                    out_i[slot] = i;
                    out_j[slot] = j;
                }
                c += __popc(m);
            });
        }
        if (row_count) {
            c = tw_warp_sum(c);
            if (lane == 0) row_count[i] = c;
        }
    }
}

// ---- forces on the atoms j in three separate arrays (SYCL technique) -------------------------------------------------
// The lanes of a warp update neighbouring atoms j; with x, y, z interleaved one atomic instruction of the warp touches three
// times as many cache lines. The integers are those fix_add would add, so the gradient has the same bits after
// k_soa_force_add_cu. k_dispersion_compact_rows_soa_cu is k_dispersion_compact_rows statement for statement otherwise.

/// grad[3 a + c] += soa[c N + a] (fixed-point integers); soa is zeroed for the next use.
__global__ void k_soa_force_add_cu(int N, unsigned long long* __restrict__ soa, double* __restrict__ grad)
{
    const int a = blockIdx.x * blockDim.x + threadIdx.x;
    if (a >= N) return;
    unsigned long long* gu = reinterpret_cast<unsigned long long*>(grad);
    for (int c = 0; c < 3; ++c) {
        const size_t k = static_cast<size_t>(c) * N + a;
        const unsigned long long v = soa[k];
        if (v) atomicAdd(gu + 3 * a + c, v);
        soa[k] = 0ull;
    }
}

template <bool GRAD>
__global__ GFNFF_KERNEL_BOUNDS void k_dispersion_compact_rows_soa_cu(
    int N, const int* __restrict__ row_off, int n,
    const int*    __restrict__ idx_i,
    const int*    __restrict__ idx_j,
    const int*    __restrict__ atom_types,
    const int*    __restrict__ atype_idx,
    int           nt,
    const double* __restrict__ gw,
    const double* __restrict__ dgw,
    const double* __restrict__ A,
    const double* __restrict__ W,
    const double* __restrict__ r4r2_tab,
    const double* __restrict__ r0sq_tab,
    const double* __restrict__ zeta_atom,
    double        r_cut,
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    double*                    dEdcn,
    double*                    grad,
    double*                    energy,
    unsigned long long* __restrict__ fj)   // [3 N] forces on the atoms j, x, y, z apart
{
    long long local_Efx = 0;

    const int lane = threadIdx.x & 31;
    const int warps = (gridDim.x * blockDim.x) >> 5;
    for (int i = (blockIdx.x * blockDim.x + threadIdx.x) >> 5; i < N; i += warps) {
    unsigned long long gi0 = 0, gi1 = 0, gi2 = 0, ci = 0;
    const int row_end = i + 1 < N ? row_off[i + 1] : n;
    for (int tid = row_off[i] + lane; tid < row_end; tid += 32) {
        int j = idx_j[tid];
        double dx = cx[i] - cx[j];
        double dy = cy[i] - cy[j];
        double dz = cz[i] - cz[j];
        applyMIC(dx, dy, dz);
        double r2 = dx*dx + dy*dy + dz*dz;
        double rij = sqrt(r2);

        if (rij <= r_cut && rij >= 1e-10) {
            // k_dc6dcn_per_pair_tab (ai = i, aj = j)
            const int ti = atype_idx[i], tj = atype_idx[j];
            const int nri = d_refn_const[atom_types[i] - 1], nrj = d_refn_const[atom_types[j] - 1];
            const double* Aij = A + (static_cast<size_t>(i) * nt + tj) * D4_MAX_REF;
            double c6 = 0.0, dji = 0.0, dij = 0.0;
            for (int rj = 0; rj < nrj; ++rj) {
                c6  += gw[j * D4_MAX_REF + rj] * Aij[rj];
                if (GRAD) dji += dgw[j * D4_MAX_REF + rj] * Aij[rj];
            }
            if (GRAD) {
                const double* Wji = W + (static_cast<size_t>(j) * nt + ti) * D4_MAX_REF;
                for (int ri = 0; ri < nri; ++ri)
                    dij += dgw[i * D4_MAX_REF + ri] * Wji[ri];
            }
            const int tp = ti * nt + tj;
            const double r4r2 = r4r2_tab[tp];
            const double zsi = zeta_atom[i], zsj = zeta_atom[j];
            const double zeta = zsi * zsj;

            // k_dispersion
            double r4   = r2  * r2;
            double r6   = r4  * r2;
            double r0s  = r0sq_tab[tp];
            double r0_6 = r0s * r0s * r0s;
            double t6   = 1.0 / (r6 + r0_6);
            double r8   = r6  * r2;
            double r0_8 = r0_6 * r0s;
            double t8   = 1.0 / (r8 + r0_8);

            double disp_sum = t6 + 2.0 * r4r2 * t8;
            local_Efx += fix_round(-c6 * disp_sum * zeta, GFNFF_FIX_ENERGY_DISP);

            // Gradient: dE/dr via chain rule (also in energy mode, as k_dispersion)
            double d6   = -6.0 * r4 * t6 * t6;
            double d8   = -8.0 * r4 * r2 * t8 * t8;
            double dEdr = -c6 * zeta * (d6 + 2.0 * r4r2 * d8) * rij;
            double fac  = dEdr / rij;

            gi0 += fix_incr(fac*dx, GFNFF_FIX_FORCE);
            gi1 += fix_incr(fac*dy, GFNFF_FIX_FORCE);
            gi2 += fix_incr(fac*dz, GFNFF_FIX_FORCE);
            atomicAdd(fj + j, fix_incr(-fac*dx, GFNFF_FIX_FORCE));   // the integer fix_add would add
            atomicAdd(fj + N + j, fix_incr(-fac*dy, GFNFF_FIX_FORCE));
            atomicAdd(fj + 2 * static_cast<size_t>(N) + j, fix_incr(-fac*dz, GFNFF_FIX_FORCE));

            if (GRAD && dEdcn) {
                double disp_value = disp_sum * zeta;
                ci += fix_incr(-dij * disp_value, GFNFF_FIX_FORCE);
                fix_add(&dEdcn[j], -dji * disp_value, GFNFF_FIX_FORCE);
            }
        }
    }
    for (int o = 16; o > 0; o >>= 1) {
        gi0 += __shfl_down_sync(0xFFFFFFFFu, gi0, o);
        gi1 += __shfl_down_sync(0xFFFFFFFFu, gi1, o);
        gi2 += __shfl_down_sync(0xFFFFFFFFu, gi2, o);
        if (GRAD) ci += __shfl_down_sync(0xFFFFFFFFu, ci, o);
    }
    if (lane == 0) {
        atomicAdd(reinterpret_cast<unsigned long long*>(grad) + 3 * i, gi0);
        atomicAdd(reinterpret_cast<unsigned long long*>(grad) + 3 * i + 1, gi1);
        atomicAdd(reinterpret_cast<unsigned long long*>(grad) + 3 * i + 2, gi2);
        if (GRAD && dEdcn) atomicAdd(reinterpret_cast<unsigned long long*>(dEdcn) + i, ci);
    }
    }

    blockReduceAddEnergyFix(local_Efx, energy);
}

void launch_dispersion_compact_rows_soa_cu(cudaStream_t s, int N, const int* row_off, bool gradient, int n, const int* idx_i,
    const int* idx_j, const int* atom_types, const int* atype_idx, int nt, const double* gw, const double* dgw, const double* A,
    const double* W, const double* r4r2_tab, const double* r0sq_tab, const double* zeta_atom, double r_cut, const double* cx,
    const double* cy, const double* cz, double* dEdcn, double* grad, double* energy, unsigned long long* fj)
{
    if (N <= 0 || n <= 0) return;
    const int block = 256, grid = (N + 7) / 8;
    if (gradient)
        k_dispersion_compact_rows_soa_cu<true><<<grid, block, 0, s>>>(N, row_off, n, idx_i, idx_j, atom_types, atype_idx, nt, gw, dgw, A, W,
            r4r2_tab, r0sq_tab, zeta_atom, r_cut, cx, cy, cz, dEdcn, grad, energy, fj);
    else
        k_dispersion_compact_rows_soa_cu<false><<<grid, block, 0, s>>>(N, row_off, n, idx_i, idx_j, atom_types, atype_idx, nt, gw, dgw, A, W,
            r4r2_tab, r0sq_tab, zeta_atom, r_cut, cx, cy, cz, dEdcn, grad, energy, fj);
    k_soa_force_add_cu<<<(N + 255) / 256, 256, 0, s>>>(N, fj, grad);
}

/// k_repulsion with the force on atom i summed in the warp when all its lanes hold pairs of the same atom i (lists built
/// row by row) and the forces on j in soa[3 N] (k_soa_force_add_cu adds them). Pair statements of k_repulsion verbatim;
/// integer sums, so the gradient has the same bits.
__global__ void k_repulsion_soa_cu(
    int n,
    const int*    __restrict__ idx_i,
    const int*    __restrict__ idx_j,
    const double* __restrict__ alpha,
    const double* __restrict__ repab,
    const double* __restrict__ r_cut,
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    double*                    grad,
    double*                    energy,
    unsigned long long* __restrict__ fj, int N)
{
    int tid = blockIdx.x * blockDim.x + threadIdx.x;
    double local_E = 0.0;
    unsigned long long fx = 0ull, fy = 0ull, fz = 0ull;
    int i = -1;

    if (tid < n) {
        i = idx_i[tid];
        int j = idx_j[tid];
        double dx = cx[i] - cx[j];
        double dy = cy[i] - cy[j];
        double dz = cz[i] - cz[j];
        applyMIC(dx, dy, dz);
        double r2  = dx*dx + dy*dy + dz*dz;
        double rij = sqrt(r2);

        if (rij <= r_cut[tid] && rij >= 1e-8) {
            double r1_5  = rij * sqrt(rij);
            double alp_r = alpha[tid] * r1_5;
            if (!isnan(alp_r) && !isnan(repab[tid]) && alp_r <= 700.0) {
                double exp_term = exp(-alp_r);
                double base_E   = repab[tid] * exp_term / rij;
                local_E = base_E;

                double dEdr = -base_E / rij - 1.5 * alpha[tid] * sqrt(rij) * base_E;
                double fac  = dEdr / rij;
                fx = fix_incr(fac*dx, GFNFF_FIX_FORCE);
                fy = fix_incr(fac*dy, GFNFF_FIX_FORCE);
                fz = fix_incr(fac*dz, GFNFF_FIX_FORCE);
                atomicAdd(fj + j, fix_incr(-fac*dx, GFNFF_FIX_FORCE));
                atomicAdd(fj + N + j, fix_incr(-fac*dy, GFNFF_FIX_FORCE));
                atomicAdd(fj + 2 * static_cast<size_t>(N) + j, fix_incr(-fac*dz, GFNFF_FIX_FORCE));
            }
        }
    }
    unsigned long long* gu = reinterpret_cast<unsigned long long*>(grad);
    const int i0 = __shfl_sync(0xffffffffu, i, 0);
    if (__all_sync(0xffffffffu, tid >= n || i == i0)) {
        for (int o = 16; o > 0; o >>= 1) {
            fx += __shfl_down_sync(0xffffffffu, fx, o);
            fy += __shfl_down_sync(0xffffffffu, fy, o);
            fz += __shfl_down_sync(0xffffffffu, fz, o);
        }
        if ((threadIdx.x & 31) != 0) i = -1;
    }
    if (i >= 0 && (fx | fy | fz) != 0ull) {
        atomicAdd(gu + 3 * i, fx);
        atomicAdd(gu + 3 * i + 1, fy);
        atomicAdd(gu + 3 * i + 2, fz);
    }

    blockReduceAddEnergy(local_E, energy);
}

#include "fp32_pair.cuh"

/// llrint(v 2^52) for |v| < 0.5 with one addition (see xe_fix_half of the SYCL kernels); otherwise fix_incr.
__device__ __forceinline__ unsigned long long tw_fix(double v)
{
    if (fabs(v) < 0.5) return static_cast<unsigned long long>(__double_as_longlong(__dadd_rn(v, 1.5)) - 0x3FF8000000000000ll);
    return fix_incr(v, GFNFF_FIX_FORCE);
}

/// Opt-in (-gfnff.dev_cuda_d4_xe <mask>, Dec 2026): techniques of k_dispersion_compact_rows_sycl on the CUDA tables. Without
/// a cell only. MODE 1 = the pairs within r_cut are collected per warp before the evaluation (the list reaches further);
/// 2 = damping in FP32 pairs (changes the rounding); 4 = C6 = sum_ri g_i(ri) W_j(ti, ri), the row dC6/dCN_i reads anyway
/// (changes the rounding). Every mode: no square root, energy rounded once per thread (changes the rounding).
template <bool GRAD, int MODE>
__global__ GFNFF_KERNEL_BOUNDS void k_dispersion_compact_rows_xe_cu(
    int N, const int* __restrict__ row_off, int n, const int* __restrict__ idx_j,
    const int* __restrict__ atom_types, const int* __restrict__ atype_idx, int nt,
    const double* __restrict__ gw, const double* __restrict__ dgw, const double* __restrict__ A, const double* __restrict__ W,
    const double* __restrict__ r4r2_tab, const double* __restrict__ r0sq_tab, const double* __restrict__ zeta_atom, double r_cut,
    const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    double* dEdcn, double* grad, double* energy)
{
    __shared__ int queue[8][64];   // 256 threads: one queue per warp
    int* q = queue[threadIdx.x >> 5];
    double local_E = 0.0;
    const int lane = threadIdx.x & 31;
    const int warps = (gridDim.x * blockDim.x) >> 5;
    const double rc2 = r_cut * r_cut;
    for (int i = (blockIdx.x * blockDim.x + threadIdx.x) >> 5; i < N; i += warps) {
        unsigned long long gi0 = 0, gi1 = 0, gi2 = 0, ci = 0;
        const double xi = cx[i], yi = cy[i], zi = cz[i], zsi = zeta_atom[i];
        const int ti = atype_idx[i];
        const int nri = d_refn_const[atom_types[i] - 1];
        const double* Ai = A + static_cast<size_t>(i) * nt * D4_MAX_REF;
        double gi[D4_MAX_REF], dgi[D4_MAX_REF];
        for (int r = 0; r < D4_MAX_REF; ++r) {
            gi[r] = r < nri ? gw[i * D4_MAX_REF + r] : 0.0;
            dgi[r] = (GRAD && r < nri) ? dgw[i * D4_MAX_REF + r] : 0.0;
        }
        const int row_end = i + 1 < N ? row_off[i + 1] : n;
        int tid = row_off[i] + lane, queued = 0;
        for (;;) {
            int j = -1;
            if (MODE & 1) {
                while (queued < 32 && tid - lane < row_end) {
                    bool in = false;
                    int jt = -1;
                    if (tid < row_end) {
                        jt = idx_j[tid];
                        const double dx = xi - cx[jt], dy = yi - cy[jt], dz = zi - cz[jt];
                        const double r2 = dx * dx + dy * dy + dz * dz;
                        in = r2 <= rc2 && r2 >= 1e-20;
                    }
                    const unsigned m = __ballot_sync(0xffffffffu, in);
                    if (in) q[queued + __popc(m & ((1u << lane) - 1u))] = jt;
                    queued += __popc(m);
                    tid += 32;
                    __syncwarp();
                }
                if (queued == 0) break;
                j = lane < queued ? q[lane] : -1;
                const int behind = q[32 + lane];
                __syncwarp();
                q[lane] = behind;
                __syncwarp();
                queued = queued > 32 ? queued - 32 : 0;
                if (j < 0) continue;
            } else {
                if (tid >= row_end) break;
                j = idx_j[tid];
                tid += 32;
            }
            const double dx = xi - cx[j], dy = yi - cy[j], dz = zi - cz[j];
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (!(MODE & 1) && !(r2 <= rc2 && r2 >= 1e-20)) continue;
            const int tj = atype_idx[j];
            const int nrj = d_refn_const[atom_types[j] - 1];
            const double* Aij = Ai + tj * D4_MAX_REF;
            const double* Wji = W + (static_cast<size_t>(j) * nt + ti) * D4_MAX_REF;
            double c6 = 0.0, dji = 0.0, dij = 0.0;
            if (MODE & 4) {
                for (int r = 0; r < nri; ++r) {
                    const double v = Wji[r];
                    c6 += gi[r] * v;
                    if (GRAD) dij += dgi[r] * v;
                }
                if (GRAD) for (int r = 0; r < nrj; ++r) dji += dgw[j * D4_MAX_REF + r] * Aij[r];
            } else {
                for (int r = 0; r < nrj; ++r) {
                    c6 += gw[j * D4_MAX_REF + r] * Aij[r];
                    if (GRAD) dji += dgw[j * D4_MAX_REF + r] * Aij[r];
                }
                if (GRAD) for (int r = 0; r < nri; ++r) dij += dgi[r] * Wji[r];
            }
            const int tp = ti * nt + tj;
            const double zeta = zsi * zeta_atom[j];
            double disp, fac;
            if (MODE & 2) {
                const TwPair R2 = tw_split(r2), R0 = tw_split(r0sq_tab[tp]), r42 = tw_split(2.0 * r4r2_tab[tp]);
                const TwPair r4 = tw_mul(R2, R2), r6 = tw_mul(r4, R2), r06 = tw_mul(tw_mul(R0, R0), R0);
                TwPair n6 = r6, n8 = tw_mul(r6, R2);
                tw_add(n6, r06);
                tw_add(n8, tw_mul(r06, R0));
                const TwPair t6 = tw_rcp_pair(n6), t8 = tw_rcp_pair(n8), q8 = tw_mul(r42, t8);
                TwPair dsum = t6, fsum = tw_scale(tw_mul(tw_mul(r4, t6), t6), 6.f);
                tw_add(dsum, q8);
                tw_add(fsum, tw_scale(tw_mul(tw_mul(r6, t8), q8), 8.f));
                disp = tw_value(dsum) * zeta;
                fac = c6 * zeta * tw_value(fsum);
            } else {
                const double r4 = r2 * r2, r6 = r4 * r2, r0s = r0sq_tab[tp], r06 = r0s * r0s * r0s, r42 = 2.0 * r4r2_tab[tp];
                const double n6 = r6 + r06, n8 = r6 * r2 + r06 * r0s;
                const double t = 1.0 / (n6 * n8), t6 = t * n8, t8 = t * n6;
                disp = (t6 + r42 * t8) * zeta;
                fac = c6 * zeta * (6.0 * r4 * t6 * t6 + 8.0 * r42 * r6 * t8 * t8);
            }
            local_E -= c6 * disp;
            gi0 += tw_fix(fac * dx);
            gi1 += tw_fix(fac * dy);
            gi2 += tw_fix(fac * dz);
            add_grad(grad, j, -fac * dx, -fac * dy, -fac * dz);
            if (GRAD && dEdcn) {
                ci += tw_fix(-dij * disp);
                fix_add(&dEdcn[j], -dji * disp, GFNFF_FIX_FORCE);
            }
        }
        for (int o = 16; o > 0; o >>= 1) {
            gi0 += __shfl_down_sync(0xFFFFFFFFu, gi0, o);
            gi1 += __shfl_down_sync(0xFFFFFFFFu, gi1, o);
            gi2 += __shfl_down_sync(0xFFFFFFFFu, gi2, o);
            if (GRAD) ci += __shfl_down_sync(0xFFFFFFFFu, ci, o);
        }
        if (lane == 0) {
            atomicAdd(reinterpret_cast<unsigned long long*>(grad) + 3 * i, gi0);
            atomicAdd(reinterpret_cast<unsigned long long*>(grad) + 3 * i + 1, gi1);
            atomicAdd(reinterpret_cast<unsigned long long*>(grad) + 3 * i + 2, gi2);
            if (GRAD && dEdcn) atomicAdd(reinterpret_cast<unsigned long long*>(dEdcn) + i, ci);
        }
    }
    blockReduceAddEnergyFix(fix_round(local_E, GFNFF_FIX_ENERGY_DISP), energy);
}

template <int MODE>
static void launchDispXe(cudaStream_t s, int N, const int* row_off, bool gradient, int n, const int* idx_j, const int* atom_types,
    const int* atype_idx, int nt, const double* gw, const double* dgw, const double* A, const double* W, const double* r4r2_tab,
    const double* r0sq_tab, const double* zeta_atom, double r_cut, const double* cx, const double* cy, const double* cz,
    double* dEdcn, double* grad, double* energy)
{
    const int block = 256, grid = (N + 7) / 8;
    if (gradient)
        k_dispersion_compact_rows_xe_cu<true, MODE><<<grid, block, 0, s>>>(N, row_off, n, idx_j, atom_types, atype_idx, nt, gw, dgw,
            A, W, r4r2_tab, r0sq_tab, zeta_atom, r_cut, cx, cy, cz, dEdcn, grad, energy);
    else
        k_dispersion_compact_rows_xe_cu<false, MODE><<<grid, block, 0, s>>>(N, row_off, n, idx_j, atom_types, atype_idx, nt, gw, dgw,
            A, W, r4r2_tab, r0sq_tab, zeta_atom, r_cut, cx, cy, cz, dEdcn, grad, energy);
}

void launch_dispersion_compact_rows_xe_cu(int mode, cudaStream_t s, int N, const int* row_off, bool gradient, int n,
    const int* idx_j, const int* atom_types, const int* atype_idx, int nt, const double* gw, const double* dgw, const double* A,
    const double* W, const double* r4r2_tab, const double* r0sq_tab, const double* zeta_atom, double r_cut, const double* cx,
    const double* cy, const double* cz, double* dEdcn, double* grad, double* energy)
{
    if (N <= 0 || n <= 0) return;
#define D4XE(M) case M: launchDispXe<M>(s, N, row_off, gradient, n, idx_j, atom_types, atype_idx, nt, gw, dgw, A, W, r4r2_tab, \
    r0sq_tab, zeta_atom, r_cut, cx, cy, cz, dEdcn, grad, energy); break;
    switch (mode & 7) { D4XE(1) D4XE(2) D4XE(3) D4XE(4) D4XE(5) D4XE(6) D4XE(7) default: break; }
#undef D4XE
}

/// Opt-in (-gfnff.dev_cuda_coulomb_xe 1, Dec 2026): port of k_coulomb_tiles_sycl. Without a cell the far pairs (erf = 1)
/// run in FP32 pairs relative to the first atom of the row tile; the near pairs of each atom are marked and evaluated
/// afterwards in FP64 (erf and exp on filled lanes); far forces on j are summed per warp in its own shared column in a
/// fixed order (no atomic), rounded to fixed point once per atom. Changes the rounding of the Coulomb energy and gradient
/// (about 1e-14 relative per far pair); run to run the result is the same.
__global__ void k_coulomb_tiles_xe_cu(
    int natoms, const int* __restrict__ tiles, const double* __restrict__ alp, double r_cut,
    const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    const double* __restrict__ charges, double* grad, double* energy)
{
    constexpr int T = GFNFF_COUL_TILE;
    static_assert(T % 32 == 0 && T / 32 <= 4, "one shared column per warp, four warps at most");
    __shared__ double sx[T], sy[T], sz[T], sq[T], sa[T];
    __shared__ unsigned long long sgx[T], sgy[T], sgz[T];
    __shared__ double wx[4][T], wy[4][T], wz[4][T];
    __shared__ TwPair px[T], py[T], pz[T], pq[T];
    __shared__ float pc[T];

    const int bi = tiles[2 * blockIdx.x], bj = tiles[2 * blockIdx.x + 1];
    const int t = threadIdx.x;
    const int i = bi * T + t, jl = bj * T + t;
    const bool have_j = jl < natoms;
    sx[t] = have_j ? cx[jl] : 0.0; sy[t] = have_j ? cy[jl] : 0.0; sz[t] = have_j ? cz[jl] : 0.0;
    sq[t] = have_j ? charges[jl] : nan(""); sa[t] = have_j ? alp[jl] : 1.0;
    sgx[t] = 0ull; sgy[t] = 0ull; sgz[t] = 0ull;
    for (int w = 0; w < 4; ++w) wx[w][t] = wy[w][t] = wz[w][t] = 0.0;
    const double cff = d_cff_x2;
    const double ox = cx[bi * T], oy = cy[bi * T], oz = cz[bi * T];
    px[t] = tw_split(sx[t] - ox); py[t] = tw_split(sy[t] - oy); pz[t] = tw_split(sz[t] - oz); pq[t] = tw_split(sq[t]);
    pc[t] = __fmul_rn(__double2float_rn(cff * sa[t]), 1.f + 1e-6f);
    __syncthreads();

    const bool pbc = d_has_pbc != 0;
    const double rc2 = isinf(r_cut) ? r_cut : r_cut * r_cut;
    const bool diag = bi == bj;
    double local_E = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;
    const bool have_i = i < natoms;
    const double qi = have_i ? charges[i] : nan("");
    const bool active = !isnan(qi);
    {
        const double xi = have_i ? cx[i] : 0.0, yi = have_i ? cy[i] : 0.0, zi = have_i ? cz[i] : 0.0, ai = have_i ? alp[i] : 1.0;
        unsigned near[T / 32];
        for (int w = 0; w < T / 32; ++w) near[w] = 0u;
        const int sw = t >> 5;
        if (!pbc) {
            const TwPair xp = tw_split(xi - ox), yp = tw_split(yi - oy), zp = tw_split(zi - oz), qp = tw_split(qi);
            const float ci = __fmul_rn(__double2float_rn(cff * ai), 1.f + 1e-6f);
            const float rcf = isinf(rc2) ? INFINITY : __fmul_rn(__double2float_rn(rc2), 1.f - 1e-6f);
            TwPair* ux = reinterpret_cast<TwPair*>(&wx[sw][0]);
            TwPair* uy = reinterpret_cast<TwPair*>(&wy[sw][0]);
            TwPair* uz = reinterpret_cast<TwPair*>(&wz[sw][0]);
            TwPair pe { 0.f, 0.f }, sgi { 0.f, 0.f }, sgj { 0.f, 0.f }, sgk { 0.f, 0.f };
            for (int k = 0; k < T; ++k) {
                __syncwarp();
                const int jj = (k & ~31) + ((t + k) & 31);
                const TwPair qj = pq[jj];
                if (!active || (diag && jj <= t) || isnan(qj.h)) continue;
                const TwPair dx = tw_diff(xp, px[jj]), dy = tw_diff(yp, py[jj]), dz = tw_diff(zp, pz[jj]);
                const TwPair r2 = tw_norm2(dx, dy, dz);
                if (!(r2.h > __fadd_rn(ci, pc[jj]))) { near[jj >> 5] |= 1u << (jj & 31); continue; }
                if (r2.h > rcf && tw_value(r2) > rc2) continue;
                const TwPair ri = tw_rsqrt_pair2(r2);
                const TwPair e = tw_mul(tw_mul(qp, qj), ri);
                const TwPair fac = tw_mul(tw_mul(e, ri), ri);   // the force is -fac d
                const TwPair fx = tw_mul(fac, dx), fy = tw_mul(fac, dy), fz = tw_mul(fac, dz);
                tw_add(pe, e);
                tw_add(sgi, fx); tw_add(sgj, fy); tw_add(sgk, fz);
                tw_add(ux[jj], fx); tw_add(uy[jj], fy); tw_add(uz[jj], fz);
            }
            local_E = tw_value(pe); gx = -tw_value(sgi); gy = -tw_value(sgj); gz = -tw_value(sgk);
        } else for (int k = 0; k < T; ++k) {
            __syncwarp();
            const int jj = (k & ~31) + ((t + k) & 31);
            const double qj = sq[jj];
            if (!active || (diag && jj <= t) || isnan(qj)) continue;
            double dx = xi - sx[jj], dy = yi - sy[jj], dz = zi - sz[jj];
            applyMIC(dx, dy, dz);
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (r2 < cff * (ai + sa[jj])) { near[jj >> 5] |= 1u << (jj & 31); continue; }
            if (r2 > rc2) continue;
            const double ri = rsqrt(r2);
            const double e = qi * qj * ri;
            const double fac = -e * ri * ri;
            const double fx = fac * dx, fy = fac * dy, fz = fac * dz;
            local_E += e;
            gx += fx; gy += fy; gz += fz;
            wx[sw][jj] -= fx; wy[sw][jj] -= fy; wz[sw][jj] -= fz;
        }
        for (int w = 0; w < T / 32; ++w) {
            for (unsigned m = near[w]; m; m &= m - 1) {
                const int jj = 32 * w + (__ffs(m) - 1);
                double dx = xi - sx[jj], dy = yi - sy[jj], dz = zi - sz[jj];
                if (pbc) applyMIC(dx, dy, dz);
                const double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 > rc2 || r2 < 1e-20) continue;
                const double ri = rsqrt(r2);
                const double gamma_ij = rsqrt(ai + sa[jj]);
                const double gamma_r = gamma_ij * (r2 * ri);
                const double erf_v = erf(gamma_r);
                const double qq = qi * sq[jj];
                const double derf = gamma_ij * exp(-gamma_r * gamma_r) * 1.1283791670955126;
                const double fac = qq * (derf - erf_v * ri) * ri * ri;
                const double fx = fac * dx, fy = fac * dy, fz = fac * dz;
                local_E += qq * erf_v * ri;
                gx += fx; gy += fy; gz += fz;
                atomicAdd(&sgx[jj], tw_fix(-fx));
                atomicAdd(&sgy[jj], tw_fix(-fy));
                atomicAdd(&sgz[jj], tw_fix(-fz));
            }
        }
        if (active) add_grad(grad, i, gx, gy, gz);
    }
    __syncthreads();
    if (have_j) {
        unsigned long long* gu = reinterpret_cast<unsigned long long*>(grad) + 3 * static_cast<size_t>(jl);
        const auto far = [&](double (&w)[4][T]) {
            if (pbc) return ((w[0][t] + w[1][t]) + w[2][t]) + w[3][t];
            const auto v = [&](int c) { return tw_value(*reinterpret_cast<const TwPair*>(&w[c][t])); };
            return ((v(0) + v(1)) + v(2)) + v(3);
        };
        const unsigned long long ax = sgx[t] + tw_fix(far(wx)), ay = sgy[t] + tw_fix(far(wy)), az = sgz[t] + tw_fix(far(wz));
        if (ax) atomicAdd(gu, ax);
        if (ay) atomicAdd(gu + 1, ay);
        if (az) atomicAdd(gu + 2, az);
    }
    blockReduceAddEnergy(local_E, energy);
}

// ---- hydrogen bonds: forces on A and H summed in the warp (SYCL add_grad_shared) ----------------------------------
/// add_grad() for lists whose lanes often name the same atom (the H-bond triples are sorted): the fixed-point forces of
/// equal atoms are summed in the warp, one atomic per atom and component. Integer sums, same bits. Every lane of the warp
/// calls it; a < 0 = nothing to add.
__device__ void add_grad_shared_cu(double* grad, int a, double fx, double fy, double fz)
{
    const unsigned long long ix = a < 0 ? 0ull : fix_incr(fx, GFNFF_FIX_FORCE), iy = a < 0 ? 0ull : fix_incr(fy, GFNFF_FIX_FORCE),
                             iz = a < 0 ? 0ull : fix_incr(fz, GFNFF_FIX_FORCE);
    for (int left = a;;) {
        const int m = __reduce_max_sync(0xffffffffu, left);
        if (m < 0) break;
        const bool mine = left == m;
        unsigned long long x = mine ? ix : 0ull, y = mine ? iy : 0ull, z = mine ? iz : 0ull;
        for (int o = 16; o > 0; o >>= 1) {
            x += __shfl_xor_sync(0xffffffffu, x, o);
            y += __shfl_xor_sync(0xffffffffu, y, o);
            z += __shfl_xor_sync(0xffffffffu, z, o);
        }
        if ((threadIdx.x & 31) == 0) {
            unsigned long long* g = reinterpret_cast<unsigned long long*>(grad) + 3 * static_cast<size_t>(m);
            if (x) atomicAdd(g, x);
            if (y) atomicAdd(g + 1, y);
            if (z) atomicAdd(g + 2, z);
        }
        if (mine) left = -1;
    }
}

/// k_hbonds<PBC> with add_grad_shared_cu for A and H (-gfnff.dev_cuda_hb_shared 0 = k_hbonds). Same gradient bits.
template <bool PBC>
__global__ GFNFF_KERNEL_BOUNDS void k_hbonds_sh_cu(
    int n, const int* __restrict__ idx_i, const int* __restrict__ idx_j, const int* __restrict__ idx_k,
    const int* __restrict__ elem_A, const int* __restrict__ elem_B, const double* __restrict__ q_H, const double* __restrict__ q_A,
    const double* __restrict__ q_B, const double* __restrict__ basicity_A, const double* __restrict__ basicity_B,
    const double* __restrict__ acidity_A, const double* __restrict__ acidity_B, const double* __restrict__ r_cut,
    const int* __restrict__ case_type, const int* __restrict__ nb_B_offset, const int* __restrict__ nb_B_count,
    const int* __restrict__ nb_B_flat, const int* __restrict__ acceptor_parent, const int* __restrict__ nb_C_offset,
    const int* __restrict__ nb_C_count, const int* __restrict__ nb_C_flat, const double* __restrict__ repz_B,
    const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    double* grad, double* energy, double* __restrict__ e_triple)
{
    k_hbonds_body<PBC, false, true>(n, idx_i, idx_j, idx_k, elem_A, elem_B, q_H, q_A, q_B, basicity_A, basicity_B, acidity_A, acidity_B,
        r_cut, case_type, nb_B_offset, nb_B_count, nb_B_flat, acceptor_parent, nb_C_offset, nb_C_count, nb_C_flat, repz_B, cx, cy, cz,
        grad, energy, e_triple, nullptr);
}
template __global__ GFNFF_KERNEL_BOUNDS void k_hbonds_sh_cu<false>(int, const int*, const int*, const int*, const int*, const int*, const double*,
    const double*, const double*, const double*, const double*, const double*, const double*, const double*, const int*, const int*,
    const int*, const int*, const int*, const int*, const int*, const int*, const double*, const double*, const double*, const double*,
    double*, double*, double*);
template __global__ GFNFF_KERNEL_BOUNDS void k_hbonds_sh_cu<true>(int, const int*, const int*, const int*, const int*, const int*, const double*,
    const double*, const double*, const double*, const double*, const double*, const double*, const double*, const int*, const int*,
    const int*, const int*, const int*, const int*, const int*, const int*, const double*, const double*, const double*, const double*,
    double*, double*, double*);

/// launch_k_hbonds with k_hbonds_sh_cu (the virial instantiation stays k_hbonds_vir).
void launch_k_hbonds_sh_cu(bool pbc, dim3 grid, dim3 block, cudaStream_t stream, int n, const int* idx_i, const int* idx_j, const int* idx_k, const int* elem_A, const int* elem_B, const double* q_H, const double* q_A, const double* q_B, const double* basicity_A, const double* basicity_B, const double* acidity_A, const double* acidity_B, const double* r_cut, const int* case_type, const int* nb_B_offset, const int* nb_B_count, const int* nb_B_flat, const int* acceptor_parent, const int* nb_C_offset, const int* nb_C_count, const int* nb_C_flat, const double* repz_B, const double* cx, const double* cy, const double* cz, double* grad, double* energy, double* e_triple, double* vir)
{
    if (vir) { launch_k_hbonds(pbc, grid, block, stream, n, idx_i, idx_j, idx_k, elem_A, elem_B, q_H, q_A, q_B, basicity_A, basicity_B, acidity_A, acidity_B, r_cut, case_type, nb_B_offset, nb_B_count, nb_B_flat, acceptor_parent, nb_C_offset, nb_C_count, nb_C_flat, repz_B, cx, cy, cz, grad, energy, e_triple, vir); return; }
    if (pbc) k_hbonds_sh_cu<true><<<grid, block, 0, stream>>>(n, idx_i, idx_j, idx_k, elem_A, elem_B, q_H, q_A, q_B, basicity_A, basicity_B, acidity_A, acidity_B, r_cut, case_type, nb_B_offset, nb_B_count, nb_B_flat, acceptor_parent, nb_C_offset, nb_C_count, nb_C_flat, repz_B, cx, cy, cz, grad, energy, e_triple);
    else     k_hbonds_sh_cu<false><<<grid, block, 0, stream>>>(n, idx_i, idx_j, idx_k, elem_A, elem_B, q_H, q_A, q_B, basicity_A, basicity_B, acidity_A, acidity_B, r_cut, case_type, nb_B_offset, nb_B_count, nb_B_flat, acceptor_parent, nb_C_offset, nb_C_count, nb_C_flat, repz_B, cx, cy, cz, grad, energy, e_triple);
}

// ---- hydrogen bonds: cases 1 and 2 with every root once -----------------------------------------------------------
/// Claude Generated (Dec 2026, port of the ROCm k_hbonds_c12 / SYCL k_hbonds_sycl): the cases 1 and 2 with up to 4
/// neighbours of B, without a cell. Every root, exponential and reciprocal is formed once for energy and gradient; same
/// terms as k_hbonds, equal to rounding. The other entries stay with k_hbonds_rest_cu (-gfnff.dev_cuda_hb_xe 1).
__global__ GFNFF_KERNEL_BOUNDS void k_hbonds_c12_cu(
    int n,
    const int*    __restrict__ idx_i, const int* __restrict__ idx_j, const int* __restrict__ idx_k,
    const int*    __restrict__ elem_A, const int* __restrict__ elem_B,
    const double* __restrict__ q_H, const double* __restrict__ q_A, const double* __restrict__ q_B,
    const double* __restrict__ basicity_A, const double* __restrict__ basicity_B,
    const double* __restrict__ acidity_A, const double* __restrict__ acidity_B,
    const double* __restrict__ r_cut, const int* __restrict__ case_type,
    const int*    __restrict__ nb_B_offset, const int* __restrict__ nb_B_count, const int* __restrict__ nb_B_flat,
    const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    double* grad, double* energy, double* __restrict__ e_triple)
{
    const int tid = blockIdx.x * blockDim.x + threadIdx.x;
    double local_E = 0.0;
    int sA = -1, sH = -1;   // summed per warp after the term (add_grad_shared_cu)
    double sF[6] = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
    if (tid < n) {
        const int ct = case_type[tid];
        const int nb_cnt = ct >= 2 ? nb_B_count[tid] : 0;
        if (ct <= 2 && nb_cnt <= 4) {
            const int a = idx_i[tid], h = idx_j[tid], b = idx_k[tid];
            const double ax = cx[a], ay = cy[a], az = cz[a], bx = cx[b], by = cy[b], bz = cz[b];
            const double hx = cx[h], hy = cy[h], hz = cz[h];
            const double ab[3] = { ax - bx, ay - by, az - bz }, ah[3] = { ax - hx, ay - hy, az - hz }, bh[3] = { bx - hx, by - hy, bz - hz };
            const double ab2 = ab[0]*ab[0] + ab[1]*ab[1] + ab[2]*ab[2], ah2 = ah[0]*ah[0] + ah[1]*ah[1] + ah[2]*ah[2],
                         bh2 = bh[0]*bh[0] + bh[1]*bh[1] + bh[2]*bh[2];
            const double r_AB = sqrt(ab2), r_AH = sqrt(ah2), r_HB = sqrt(bh2);
            if (r_AB <= r_cut[tid] && r_AB >= 1e-10) {
                const double abi = 1.0 / r_AB, ahi = 1.0 / r_AH, bhi = 1.0 / r_HB;
                const double sum = r_AH + r_HB + 1e-12;
                const int eA = elem_A[tid] - 1, eB = elem_B[tid] - 1;
                const double r_vdw = ((eA >= 0 && eA < 100) ? d_cov_radii[eA] : 1.0) + ((eB >= 0 && eB < 100) ? d_cov_radii[eB] : 1.0);
                const double vdwi = 1.0 / r_vdw, k1 = 49.0 * vdwi, expo = k1 * (sum * abi - 1.0);
                if (expo <= 15.0) {
                    const double ab2i = abi * abi, ab3i = ab2i * abi;
                    const double xl = ab2 * (1.0 / 85.0), xs = 22.0 * r_vdw * ab2i;
                    const double xl2 = xl * xl, xs2 = xs * xs;
                    const double u_long = 1.0 / (1.0 + xl2 * xl2 * xl2), u_short = 1.0 / (1.0 + xs2 * xs2 * xs2);
                    const double env = u_long * u_short, ddamp = 12.0 * (u_long - u_short);   // p / (1 + p) = 1 - u
                    const double ex = exp(expo), t = 1.0 / (1.0 + ex), D = 2.0 * t;
                    const double Q_H = d_charge_scaling(q_H[tid], 15.0, 1.0), Q_A = d_charge_scaling(-q_A[tid], 15.0, 1.0),
                                 Q_B = d_charge_scaling(-q_B[tid], 15.0, 1.0);
                    double ga[3] = { 0.0, 0.0, 0.0 }, gb[3] = { 0.0, 0.0, 0.0 }, gh[3];
                    double f_ab, f_ah = 0.0, f_bh, aterm;   // forces along A-B, A-H, B-H; aterm = dE / d(damp_outl)
                    double E;
                    if (ct == 2) {
                        const double S = acidity_A[tid] * basicity_B[tid] * 0.268 * Q_A * Q_B * Q_H;
                        double ca[4], cb[4], da[4][3], db[4][3], g[4], outl[4], len[4];
                        const double kn = (eB == 6 && nb_cnt == 1 ? 2.0 : 11.20) * vdwi;
                        const int off = nb_B_offset[tid];
                        double T = 1.0;
                        for (int m = 0; m < nb_cnt; ++m) {
                            const int nb = nb_B_flat[off + m];
                            const double x = cx[nb], y = cy[nb], z = cz[nb];
                            da[m][0] = ax - x; da[m][1] = ay - y; da[m][2] = az - z;
                            db[m][0] = bx - x; db[m][1] = by - y; db[m][2] = bz - z;
                            const double a2 = da[m][0]*da[m][0] + da[m][1]*da[m][1] + da[m][2]*da[m][2];
                            const double b2 = db[m][0]*db[m][0] + db[m][1]*db[m][1] + db[m][2]*db[m][2];
                            const double ra = sqrt(a2), rb = sqrt(b2);
                            ca[m] = 1.0 / ra; cb[m] = 1.0 / rb;
                            len[m] = ra + rb;
                            const double e = exp(-kn * (len[m] * abi - 1.0)), tn = 1.0 / (1.0 + e);
                            outl[m] = 2.0 * tn - 1.0;
                            g[m] = e * tn * tn;
                            T *= outl[m];
                        }
                        const double rbhd = env * 1.8 * bhi * bhi * bhi, rabd = -0.8 * env * ab3i, rdamp = rbhd + rabd;
                        E = -S * rdamp * D * T;
                        const double dterm = -S * D * T, nbterm = -S * rdamp * D;
                        aterm = -S * rdamp * T;
                        f_ab = (rdamp * ddamp - 3.0 * rabd) * ab2i * dterm;
                        f_bh = -3.0 * rbhd * bhi * bhi * dterm;
                        for (int m = 0; m < nb_cnt; ++m) {
                            double others = 1.0;
                            for (int o = 0; o < nb_cnt; ++o)
                                if (o != m) others *= outl[o];
                            const double w = 2.0 * nbterm * others * g[m] * kn * abi;
                            f_ab -= w * len[m] * ab2i;
                            double gs[3];
                            for (int c = 0; c < 3; ++c) {
                                const double fa = w * ca[m] * da[m][c], fb = w * cb[m] * db[m][c];
                                ga[c] += fa; gb[c] += fb; gs[c] = -fa - fb;
                            }
                            add_grad(grad, nb_B_flat[off + m], gs[0], gs[1], gs[2]);
                        }
                    } else {
                        const double ah4 = ah2 * ah2, bh4 = bh2 * bh2, den = 1.0 / (ah4 + bh4);
                        const double caa = basicity_A[tid] * Q_A, cbb = basicity_B[tid] * Q_B;
                        const double bas = (caa * ah4 + cbb * bh4) * den, aci = (acidity_B[tid] * ah4 + acidity_A[tid] * bh4) * den;
                        const double rdamp = env * ab3i;
                        aterm = -aci * bas * rdamp * Q_H;
                        E = aterm * D;
                        const double v = 4.0 * den * den * -rdamp * Q_H * D;
                        const double w = v * ((caa - cbb) * aci + (acidity_B[tid] - acidity_A[tid]) * bas);
                        f_ah = w * ah2 * bh4;
                        f_bh = -w * bh2 * ah4;
                        f_ab = (ddamp - 3.0) * ab2i * E;
                    }
                    const double tmp = -2.0 * aterm * ex * t * t * k1 * abi;
                    f_ab -= tmp * sum * ab2i;
                    f_ah += tmp * ahi;
                    f_bh += tmp * bhi;
                    for (int c = 0; c < 3; ++c) {
                        const double x = f_ab * ab[c], y = f_ah * ah[c], z = f_bh * bh[c];
                        ga[c] += x + y; gb[c] += z - x; gh[c] = -y - z;
                    }
                    sA = a; sH = h;
                    for (int c = 0; c < 3; ++c) { sF[c] = ga[c]; sF[3 + c] = gh[c]; }
                    add_grad(grad, b, gb[0], gb[1], gb[2]);
                    local_E = E;
                }
            }
            if (e_triple) e_triple[tid] = local_E;
        }
    }
    add_grad_shared_cu(grad, sA, sF[0], sF[1], sF[2]);
    add_grad_shared_cu(grad, sH, sF[3], sF[4], sF[5]);
    blockReduceAddEnergy(local_E, energy);
}

__global__ GFNFF_KERNEL_BOUNDS void k_hbonds_rest_cu(int n, const int* idx_i, const int* idx_j, const int* idx_k, const int* elem_A, const int* elem_B, const double* q_H, const double* q_A, const double* q_B, const double* basicity_A, const double* basicity_B, const double* acidity_A, const double* acidity_B, const double* r_cut, const int* case_type, const int* nb_B_offset, const int* nb_B_count, const int* nb_B_flat, const int* acceptor_parent, const int* nb_C_offset, const int* nb_C_count, const int* nb_C_flat, const double* repz_B, const double* cx, const double* cy, const double* cz, double* grad, double* energy, double* e_triple)
{
    k_hbonds_body<false, false, true, true>(n, idx_i, idx_j, idx_k, elem_A, elem_B, q_H, q_A, q_B, basicity_A, basicity_B, acidity_A, acidity_B, r_cut, case_type, nb_B_offset, nb_B_count, nb_B_flat, acceptor_parent, nb_C_offset, nb_C_count, nb_C_flat, repz_B, cx, cy, cz, grad, energy, e_triple, nullptr);
}

/// launch_k_hbonds with k_hbonds_c12_cu + k_hbonds_rest_cu; a cell or the virial take launch_k_hbonds_sh_cu.
void launch_k_hbonds_xe_cu(bool pbc, dim3 grid, dim3 block, cudaStream_t stream, int n, const int* idx_i, const int* idx_j, const int* idx_k, const int* elem_A, const int* elem_B, const double* q_H, const double* q_A, const double* q_B, const double* basicity_A, const double* basicity_B, const double* acidity_A, const double* acidity_B, const double* r_cut, const int* case_type, const int* nb_B_offset, const int* nb_B_count, const int* nb_B_flat, const int* acceptor_parent, const int* nb_C_offset, const int* nb_C_count, const int* nb_C_flat, const double* repz_B, const double* cx, const double* cy, const double* cz, double* grad, double* energy, double* e_triple, double* vir)
{
    if (pbc || vir) { launch_k_hbonds_sh_cu(pbc, grid, block, stream, n, idx_i, idx_j, idx_k, elem_A, elem_B, q_H, q_A, q_B, basicity_A, basicity_B, acidity_A, acidity_B, r_cut, case_type, nb_B_offset, nb_B_count, nb_B_flat, acceptor_parent, nb_C_offset, nb_C_count, nb_C_flat, repz_B, cx, cy, cz, grad, energy, e_triple, vir); return; }
    k_hbonds_c12_cu<<<grid, block, 0, stream>>>(n, idx_i, idx_j, idx_k, elem_A, elem_B, q_H, q_A, q_B, basicity_A, basicity_B, acidity_A,
        acidity_B, r_cut, case_type, nb_B_offset, nb_B_count, nb_B_flat, cx, cy, cz, grad, energy, e_triple);
    k_hbonds_rest_cu<<<grid, block, 0, stream>>>(n, idx_i, idx_j, idx_k, elem_A, elem_B, q_H, q_A, q_B, basicity_A, basicity_B, acidity_A, acidity_B, r_cut, case_type, nb_B_offset, nb_B_count, nb_B_flat, acceptor_parent, nb_C_offset, nb_C_count, nb_C_flat, repz_B, cx, cy, cz, grad, energy, e_triple);
}

// ---- (H, B) pairs of the hydrogen-bond coordination number ----------------------------------------------------------

/// (H, B) pairs from the (A, H, B) triples: A bonded to H (slots of H in key_off / key_A, A = N or O), B = N or O, as
/// GFNFF::rebuildBondHBDataCore. has[slot] = 1 for every triple; the pair itself is only listed when it can contribute before
/// the next build: at x = kn (r - rcov) / rcov >= 7 the coordination number (0.5 erfc(x) 2^56) and the force (exp(-x^2) 2^52)
/// round to zero in fixed point, so the sums keep their bits. crx.. = coordinates of the last CN pair list, no atom moves
/// further than margin / 2 from them. The order of the list is not reproducible, the fixed-point sums do not depend on it.
/// Port of k_hb_alpha_select_sycl. Claude Generated (Dec 26, 2026).
__global__ void k_hb_alpha_select_cu(int n, const int* __restrict__ tA, const int* __restrict__ tH, const int* __restrict__ tB,
    const int* __restrict__ atom_types, const int* __restrict__ key_off, const int* __restrict__ key_A, const double* __restrict__ crx,
    const double* __restrict__ cry, const double* __restrict__ crz, double kn, double margin, int cap, int* d_counter,
    int* has, int* __restrict__ out_H, int* __restrict__ out_B, double* __restrict__ out_rcov)
{
    constexpr double rcov_43 = 4.0 / 3.0, rcov_scal = 1.78;   // as updateHBAlphaPairs
    const int t = blockIdx.x * blockDim.x + threadIdx.x, lane = threadIdx.x & 31;
    bool in = false;
    int H = -1, B = -1;
    double rc = 0.0;
    if (t < n) {
        H = tH[t]; B = tB[t];
        const int zb = atom_types[B], A = tA[t];
        if (zb == 7 || zb == 8)
            for (int q = key_off[H]; q < key_off[H + 1]; ++q)
                if (key_A[q] == A) {
                    if (!has[q]) has[q] = 1;   // every writer stores the same value
                    rc = rcov_scal * rcov_43 * (d_rcov_d3[atom_types[H] - 1] + d_rcov_d3[zb - 1]);
                    const double dx = crx[H] - crx[B], dy = cry[H] - cry[B], dz = crz[H] - crz[B], far = rc * (1.0 + 7.0 / kn) + margin;
                    in = !(dx * dx + dy * dy + dz * dz > far * far);
                }
    }
    const unsigned m = __ballot_sync(0xffffffffu, in);
    if (!m) return;
    int pos = lane == 0 ? atomicAdd(d_counter, __popc(m)) : 0;
    pos = __shfl_sync(0xffffffffu, pos, 0) + __popc(m & ((1u << lane) - 1u));
    if (in && pos < cap) { out_H[pos] = H; out_B[pos] = B; out_rcov[pos] = rc; }
}

/// nr_hb (1 = at least one hydrogen bond, the kernels only test >= 1) and hb_H_atom of every bond.
__global__ void k_hb_alpha_bonds_cu(int nb, const int* __restrict__ slot, const int* __restrict__ bond_H, const int* __restrict__ has,
    int* __restrict__ nr_hb, int* __restrict__ hb_H_atom)
{
    const int b = blockIdx.x * blockDim.x + threadIdx.x;
    if (b >= nb) return;
    const bool on = slot[b] >= 0 && has[slot[b]];
    nr_hb[b] = on ? 1 : 0;
    hb_H_atom[b] = on ? bond_H[b] : -1;
}

#endif // USE_SYCL
