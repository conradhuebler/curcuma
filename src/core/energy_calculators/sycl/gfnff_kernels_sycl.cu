/*
 * < GFN-FF pair kernels tuned for Intel GPUs (SYCL backend) >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026): SYCL versions of kernels of ff_methods/cuda/gfnff_kernels.cu and eeq_solver_gpu.cu, same arguments, formulas,
 * cutoffs and fixed-point sums; FP64 or FP32 pairs (XePair, about 46 bits). scripts/cuda2sycl.py starts them in place of the CUDA kernel (SYCL_KERNELS
 * there). A change of a formula in gfnff_kernels.cu must be repeated here; ctest -L sycl compares with the CPU.
 * Why separate: device_global constants are read again in every loop pass (they cannot be kept in a register across an
 * atomic), FP64 sqrt and division are slow against fma, and one lane in a rare branch stalls the other 31.
 */

/// rsqrt() without its range test (two FP64 comparisons), for r^2 of pairs known to be apart: 1e-30 < x < 1e30. Same bits.
__device__ __forceinline__ double xe_rsqrt(double x)
{
    const double y = sycl::native::rsqrt(static_cast<float>(x));
    const double e = fma(-x * y, y, 1.0);
    return fma(y * e, fma(0.375, e, 0.5), y);
}

/// llrint(v * 2^52) for |v| < 0.5 with one addition: v + 1.5 lies in [1, 2), where the last mantissa bit is 2^-52, so the
/// addition rounds to the same integer (ties to even as well) and the mantissa holds it. Claude Generated (Dec 2026).
static_assert(GFNFF_FIX_FORCE == 0x1p52, "xe_fix_half reads the mantissa at the scale 2^52");
__device__ __forceinline__ unsigned long long xe_fix_half(double v)
{
    return static_cast<unsigned long long>(sycl::bit_cast<long long>(v + 1.5) - 0x3FF8000000000000ll);
}

/// Same integer as fix_incr() at the scale GFNFF_FIX_FORCE; small: the caller knows that |v| < 0.5.
__device__ __forceinline__ unsigned long long xe_fix(double v, bool small)
{
    return small ? xe_fix_half(v) : fix_incr(v, GFNFF_FIX_FORCE);
}
__device__ __forceinline__ unsigned long long xe_fix(double v) { return xe_fix(v, fabs(v) < 0.5); }

/// Coordinate difference and reciprocal distance in FP32 pairs (value = h + l, about 46 bits): FP64 runs at a small fraction of
/// the FP32 rate, and the matrix element is stored in FP32 anyway. Needs a compiler that keeps the order of the operations
/// (-fp-model=precise). A pair holds about 48 bits of the coordinate itself, so coordinates are taken relative to an atom of the
/// tile (subtracted in FP64) before the split; otherwise a molecule far from the origin loses digits. Claude Generated (Dec 2026).
struct XePair { float h, l; };
__device__ __forceinline__ XePair xe_split(double x) { const float h = static_cast<float>(x); return { h, static_cast<float>(x - h) }; }
__device__ __forceinline__ XePair xe_diff(float ah, float al, float bh, float bl)
{
    const float s = ah - bh, t = s - ah;
    return { s, ((ah - (s - t)) - (bh + t)) + (al - bl) };
}
/// Sum of squares; the error terms of the products and of both additions go to l.
__device__ __forceinline__ XePair xe_norm2(XePair x, XePair y, XePair z)
{
    const float a = x.h * x.h, b = y.h * y.h, c = z.h * z.h;
    const float ea = sycl::fma(x.h, x.h, -a), eb = sycl::fma(y.h, y.h, -b), ec = sycl::fma(z.h, z.h, -c);
    const float s = a + b, t = s - a, es = (a - (s - t)) + (b - t);
    const float r = s + c, u = r - s, er = (s - (r - u)) + (c - u);
    const float cross = sycl::fma(x.h, x.l, sycl::fma(y.h, y.l, z.h * z.l));
    return { r, (((ea + eb) + ec) + (es + er)) + 2.f * cross };
}
/// 1/sqrt(r.h + r.l) rounded to float: estimate y, residual 1 - r y^2 with the exact products, one correction.
__device__ __forceinline__ float xe_rsqrt_pair(XePair r)
{
    const float y = sycl::native::rsqrt(r.h);
    const float q = y * y, qe = sycl::fma(y, y, -q);
    const float p = r.h * q, pe = sycl::fma(r.h, q, -p);
    const float e = (((1.f - p) - pe) - r.h * qe) - r.l * q;
    return sycl::fma(y, 0.5f * e, y);
}
/// 1/sqrt(r) as a pair: the step of xe_rsqrt with the correction kept apart.
__device__ __forceinline__ XePair xe_rsqrt_pair2(XePair r)
{
    const float y = sycl::native::rsqrt(r.h);
    const float q = y * y, qe = sycl::fma(y, y, -q);
    const float p = r.h * q, pe = sycl::fma(r.h, q, -p);
    const float e = (((1.f - p) - pe) - r.h * qe) - r.l * q;
    return { y, y * e * sycl::fma(0.375f, e, 0.5f) };
}
__device__ __forceinline__ XePair xe_mul(XePair a, XePair b)
{
    const float p = a.h * b.h;
    return { p, sycl::fma(a.h, b.l, sycl::fma(a.l, b.h, sycl::fma(a.h, b.h, -p))) };
}
/// a += b; the rounding error of the high parts is added to the low part.
__device__ __forceinline__ void xe_add(XePair& a, XePair b)
{
    const float s = a.h + b.h, t = s - a.h;
    a.l += ((a.h - (s - t)) + (b.h - t)) + b.l;
    a.h = s;
}
/// 1/a for a in the FP32 range.
__device__ __forceinline__ XePair xe_rcp_pair(XePair a)
{
    const float y = sycl::native::recip(a.h), e = sycl::fma(-a.h, y, 1.f) - a.l * y;
    return { y, y * sycl::fma(e, e, e) };
}
/// a times a power of two or a small integer; exact up to the last bit of h, whose rounding error goes to l.
__device__ __forceinline__ XePair xe_scale(XePair a, float f)
{
    const float p = a.h * f;
    return { p, sycl::fma(a.h, f, -p) + a.l * f };
}
__device__ __forceinline__ double xe_value(XePair a) { return static_cast<double>(a.h) + static_cast<double>(a.l); }

/// k_coulomb_tiles: far pairs (erf = 1) in the first loop, the near pairs of each atom are marked and evaluated afterwards,
/// so that erf and exp run on filled SIMD lanes. Far forces on the j atoms: each sub-group (w) sums into its own column of
/// local memory; at step k its 32 lanes take 32 different j, so no atomic is needed, the order is fixed (same bits in every
/// run), and one rounding to fixed point per atom replaces one per pair. Without a cell the far pairs run in FP32 pairs
/// (XePair, about 46 bits per pair, sums as pairs as well); near pairs and cells stay in FP64.
__global__ void k_coulomb_tiles_sycl(
    int natoms, const int* __restrict__ tiles, const double* __restrict__ alp, double r_cut,
    const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    const double* __restrict__ charges, double* grad, double* energy)
{
    constexpr int T = GFNFF_COUL_TILE;
    __shared__ double sx[T], sy[T], sz[T], sq[T], sa[T];
    __shared__ unsigned long long sgx[T], sgy[T], sgz[T];   // near pairs, fixed point
    __shared__ double wx[4][T], wy[4][T], wz[4][T];         // far pairs, one column per sub-group (without a cell: XePair)
    __shared__ XePair px[T], py[T], pz[T], pq[T];
    __shared__ float pc[T];

    const int bi = tiles[2 * blockIdx.x], bj = tiles[2 * blockIdx.x + 1];
    const int t = threadIdx.x;
    const int i = bi * T + t, jl = bj * T + t;
    const bool have_j = jl < natoms;
    sx[t] = have_j ? cx[jl] : 0.0; sy[t] = have_j ? cy[jl] : 0.0; sz[t] = have_j ? cz[jl] : 0.0;
    sq[t] = have_j ? charges[jl] : nan(""); sa[t] = have_j ? alp[jl] : 1.0;
    sgx[t] = 0ull; sgy[t] = 0ull; sgz[t] = 0ull;
    for (int w = 0; w < 4; ++w) wx[w][t] = wy[w][t] = wz[w][t] = 0.0;   // also the pair (0, 0)
    const double cff = d_cff_x2_dg.get();
    const double ox = cx[bi * T], oy = cy[bi * T], oz = cz[bi * T];   // origin of the FP32 pairs, see XePair
    px[t] = xe_split(sx[t] - ox); py[t] = xe_split(sy[t] - oy); pz[t] = xe_split(sz[t] - oz); pq[t] = xe_split(sq[t]);
    pc[t] = static_cast<float>(cff * sa[t]) * (1.f + 1e-6f);
    __syncthreads();

    const bool pbc = d_has_pbc_dg.get() != 0;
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
            const XePair xp = xe_split(xi - ox), yp = xe_split(yi - oy), zp = xe_split(zi - oz), qp = xe_split(qi);
            const float ci = static_cast<float>(cff * ai) * (1.f + 1e-6f);
            const float rcf = isinf(rc2) ? INFINITY : static_cast<float>(rc2) * (1.f - 1e-6f);   // above: decided in FP64
            XePair *ux = reinterpret_cast<XePair*>(&wx[sw][0]), *uy = reinterpret_cast<XePair*>(&wy[sw][0]), *uz = reinterpret_cast<XePair*>(&wz[sw][0]);
            XePair pe { 0.f, 0.f }, sgi { 0.f, 0.f }, sgj { 0.f, 0.f }, sgk { 0.f, 0.f };
            for (int k = 0; k < T; ++k) {
                __syncwarp();
                const int jj = (k & ~31) + ((t + k) & 31);
                const XePair qj = pq[jj];
                if (!active || (diag && jj <= t) || sycl::isnan(qj.h)) continue;
                const XePair dx = xe_diff(xp.h, xp.l, px[jj].h, px[jj].l), dy = xe_diff(yp.h, yp.l, py[jj].h, py[jj].l);
                const XePair dz = xe_diff(zp.h, zp.l, pz[jj].h, pz[jj].l);
                const XePair r2 = xe_norm2(dx, dy, dz);
                if (!(r2.h > ci + pc[jj])) { near[jj >> 5] |= 1u << (jj & 31); continue; }
                if (r2.h > rcf && xe_value(r2) > rc2) continue;
                const XePair ri = xe_rsqrt_pair2(r2);
                const XePair e = xe_mul(xe_mul(qp, qj), ri);
                const XePair fac = xe_mul(xe_mul(e, ri), ri);   // the force is -fac d
                const XePair fx = xe_mul(fac, dx), fy = xe_mul(fac, dy), fz = xe_mul(fac, dz);
                xe_add(pe, e);
                xe_add(sgi, fx); xe_add(sgj, fy); xe_add(sgk, fz);
                xe_add(ux[jj], fx); xe_add(uy[jj], fy); xe_add(uz[jj], fz);
            }
            local_E = xe_value(pe); gx = -xe_value(sgi); gy = -xe_value(sgj); gz = -xe_value(sgk);
        } else for (int k = 0; k < T; ++k) {
            __syncwarp();   // the next lane reads the slot this lane has just written
            const int jj = (k & ~31) + ((t + k) & 31);   // the lanes of a sub-group: 32 different j
            const double qj = sq[jj];
            if (!active || (diag && jj <= t) || isnan(qj)) continue;   // NaN also marks the slots behind the last atom
            double dx = xi - sx[jj], dy = yi - sy[jj], dz = zi - sz[jj];
            if (pbc) applyMIC(dx, dy, dz);
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (r2 < cff * (ai + sa[jj])) { near[jj >> 5] |= 1u << (jj & 31); continue; }
            if (r2 > rc2) continue;
            const double ri = xe_rsqrt(r2);
            const double e = qi * qj * ri;
            const double fac = -e * ri * ri;
            const double fx = fac * dx, fy = fac * dy, fz = fac * dz;
            local_E += e;
            gx += fx; gy += fy; gz += fz;
            wx[sw][jj] -= fx; wy[sw][jj] -= fy; wz[sw][jj] -= fz;
        }
        for (int w = 0; w < T / 32; ++w) {
            for (unsigned m = near[w]; m; m &= m - 1) {
                const int jj = 32 * w + static_cast<int>(sycl::ctz(m));
                double dx = xi - sx[jj], dy = yi - sy[jj], dz = zi - sz[jj];
                if (pbc) applyMIC(dx, dy, dz);
                const double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 > rc2 || r2 < 1e-20) continue;
                const double ri = rsqrt(r2);
                const double gamma_ij = rsqrt(ai + sa[jj]);
                const double gamma_r = gamma_ij * (r2 * ri);
                const double erf_v = erf(gamma_r);
                const double qq = qi * sq[jj];
                const double derf = gamma_ij * exp(-gamma_r * gamma_r) * 1.1283791670955126;   // 2/sqrt(pi)
                const double fac = qq * (derf - erf_v * ri) * ri * ri;
                const double fx = fac * dx, fy = fac * dy, fz = fac * dz;
                local_E += qq * erf_v * ri;
                gx += fx; gy += fy; gz += fz;
                atomicAdd(&sgx[jj], xe_fix(-fx));
                atomicAdd(&sgy[jj], xe_fix(-fy));
                atomicAdd(&sgz[jj], xe_fix(-fz));
            }
        }
        if (active) add_grad(grad, i, gx, gy, gz);
    }
    __syncthreads();
    if (have_j) {
        unsigned long long* gu = reinterpret_cast<unsigned long long*>(grad) + 3 * jl;
        const auto far = [&](double (&w)[4][T]) {   // the four columns in fixed order
            if (pbc) return ((w[0][t] + w[1][t]) + w[2][t]) + w[3][t];
            const auto v = [&](int c) { return xe_value(sycl::bit_cast<XePair>(w[c][t])); };
            return ((v(0) + v(1)) + v(2)) + v(3);
        };
        atomicAdd(gu, sgx[t] + xe_fix(far(wx)));
        atomicAdd(gu + 1, sgy[t] + xe_fix(far(wy)));
        atomicAdd(gu + 2, sgz[t] + xe_fix(far(wz)));
    }
    blockReduceAddEnergy(local_E, energy);
}

/// Forces on the atoms j collected as three arrays x[N], y[N], z[N] behind the tables: the lanes of a sub-group update
/// neighbouring atoms, whose components are neighbours in memory only in this order (atomics on x, y, z interleaved took most
/// of the kernel time). k_disp_soa_sycl sets them to zero, k_soa_force_add_sycl adds them to the gradient; integer sums, same bits.
__device__ __forceinline__ size_t xe_disp_force_offset(int N, int nt) { return static_cast<size_t>((nt + 1) * D4_MAX_REF) * N; }

__global__ void k_soa_force_add_sycl(int N, const double* __restrict__ soa, double* __restrict__ grad)
{
    const int a = blockIdx.x * blockDim.x + threadIdx.x;
    if (a >= N) return;
    const unsigned long long* f = reinterpret_cast<const unsigned long long*>(soa);
    unsigned long long* gu = reinterpret_cast<unsigned long long*>(grad);
    for (int c = 0; c < 3; ++c) atomicAdd(gu + 3 * a + c, f[static_cast<size_t>(c) * N + a]);
}

/// W and dgw reordered to [type][reference][atom] and [reference][atom] (dgw behind W; energy only: null, not written): the
/// lanes of a sub-group read neighbouring atoms j, which are neighbours in memory in this order. Claude Generated (Dec 2026).
__global__ void k_disp_soa_sycl(int N, int nt, const double* __restrict__ W, const double* __restrict__ dgw, double* __restrict__ soa)
{
    const int a = blockIdx.x * blockDim.x + threadIdx.x;
    if (a >= N) return;
    for (int t = 0; t < nt; ++t)
        for (int r = 0; r < D4_MAX_REF; ++r)
            soa[static_cast<size_t>(t * D4_MAX_REF + r) * N + a] = W[(static_cast<size_t>(a) * nt + t) * D4_MAX_REF + r];
    for (int c = 0; c < 3; ++c) soa[xe_disp_force_offset(N, nt) + static_cast<size_t>(c) * N + a] = 0.0;   // integer 0 as well
    if (!dgw) return;
    for (int r = 0; r < D4_MAX_REF; ++r)
        soa[static_cast<size_t>(nt * D4_MAX_REF + r) * N + a] = dgw[static_cast<size_t>(a) * D4_MAX_REF + r];
}

/// k_dispersion_compact_rows with W = the tables of k_disp_soa_sycl: data of atom i read once per row; dE/dr / r needs neither r nor a division by it.
/// The atomics on the atoms j limit this kernel (forces in separate arrays, see above), then the table reads. Damping terms in
/// FP32 pairs, one range test for the three force components, the energy rounded once per thread. Atom tiles were slower.
template <bool GRAD>
__global__ void k_dispersion_compact_rows_sycl(
    int N, const int* __restrict__ row_off, int n, const int* __restrict__ /*idx_i*/, const int* __restrict__ idx_j,
    const int* __restrict__ atom_types, const int* __restrict__ atype_idx, int nt,
    const double* __restrict__ gw, const double* __restrict__ dgw, const double* __restrict__ A, const double* __restrict__ W,
    const double* __restrict__ r4r2_tab, const double* __restrict__ r0sq_tab, const double* __restrict__ zeta_atom, double r_cut,
    const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    double* dEdcn, double* grad, double* energy)
{
    const double* dgj = W + static_cast<size_t>(nt * D4_MAX_REF) * N;
    __shared__ int queue[8][64];   // 256 threads: one queue per sub-group
    int* q = queue[threadIdx.x >> 5];
    double local_E = 0.0;
    const int lane = threadIdx.x & 31;
    const int warps = (gridDim.x * blockDim.x) >> 5;
    const bool pbc = d_has_pbc_dg.get() != 0;
    const double rc2 = r_cut * r_cut;
    const float rc_lo = static_cast<float>(rc2) * (1.f - 1e-5f), rc_hi = static_cast<float>(rc2) * (1.f + 1e-5f);
    unsigned long long* gu = reinterpret_cast<unsigned long long*>(grad);
    unsigned long long* cu = reinterpret_cast<unsigned long long*>(dEdcn);
    unsigned long long* fj = reinterpret_cast<unsigned long long*>(const_cast<double*>(W)) + xe_disp_force_offset(N, nt);
    for (int i = (blockIdx.x * blockDim.x + threadIdx.x) >> 5; i < N; i += warps) {
        unsigned long long gi0 = 0, gi1 = 0, gi2 = 0, ci = 0;
        const double xi = cx[i], yi = cy[i], zi = cz[i], zsi = zeta_atom[i];
        const int ti = atype_idx[i];
        const int nri = d_refn_const_dg.get()[atom_types[i] - 1];
        const double* Ai = A + static_cast<size_t>(i) * nt * D4_MAX_REF;
        const double* Wi = W + static_cast<size_t>(ti * D4_MAX_REF) * N;   // W_j(r) = Wi[r N + j]
        double gi[D4_MAX_REF], dgi[D4_MAX_REF];
        for (int r = 0; r < D4_MAX_REF; ++r) {
            gi[r] = r < nri ? gw[i * D4_MAX_REF + r] : 0.0;
            dgi[r] = (GRAD && r < nri) ? dgw[i * D4_MAX_REF + r] : 0.0;
        }
        const int row_end = i + 1 < N ? row_off[i + 1] : n;
        int tid = row_off[i] + lane, queued = 0;
        for (;;) {
            // the list reaches further than r_cut: collect 32 pairs within r_cut before the expensive part
            while (queued < 32 && tid - lane < row_end) {
                bool in = false;
                int jt = -1;
                if (tid < row_end) {
                    jt = idx_j[tid];
                    double dx = xi - cx[jt], dy = yi - cy[jt], dz = zi - cz[jt];
                    if (pbc) applyMIC(dx, dy, dz);
                    const float ax = static_cast<float>(dx), ay = static_cast<float>(dy), az = static_cast<float>(dz);
                    const float rf = ax * ax + ay * ay + az * az;
                    in = rf < rc_lo && rf > 1e-18f;
                    if (!in && rf <= rc_hi) {   // next to the limit (or coincident atoms): decided in FP64
                        const double r2 = dx * dx + dy * dy + dz * dz;
                        in = r2 <= rc2 && r2 >= 1e-20;
                    }
                }
                const unsigned m = __ballot_sync(0xffffffffu, in);
                if (in) q[queued + __popc(m & ((1u << lane) - 1u))] = jt;
                queued += __popc(m);
                tid += 32;
                __syncwarp();
            }
            if (queued == 0) break;
            const int j = lane < queued ? q[lane] : -1;
            const int behind = q[32 + lane];
            __syncwarp();
            q[lane] = behind;
            __syncwarp();
            queued = queued > 32 ? queued - 32 : 0;
            if (j < 0) continue;
            double dx = xi - cx[j], dy = yi - cy[j], dz = zi - cz[j];
            if (pbc) applyMIC(dx, dy, dz);
            const double r2 = dx * dx + dy * dy + dz * dz;
            const int tj = atype_idx[j];
            const int nrj = d_refn_const_dg.get()[atom_types[j] - 1];
            // C6 = sum_r g_i(r) W_j(r) with W_j(r) = sum_s C6ref(r, s) g_j(s): the row of W that dC6/dCN_i reads anyway
            double c6 = 0.0, dji = 0.0, dij = 0.0;
            for (int r = 0; r < nri; ++r) {
                const double v = Wi[static_cast<size_t>(r) * N + j];
                c6 += gi[r] * v;
                if (GRAD) dij += dgi[r] * v;
            }
            if (GRAD) {
                const double* Aij = Ai + tj * D4_MAX_REF;
                for (int r = 0; r < nrj; ++r) dji += dgj[static_cast<size_t>(r) * N + j] * Aij[r];
            }
            const int tp = ti * nt + tj;
            const double zeta = zsi * zeta_atom[j];
            // damping in FP32 pairs: disp = 1/n6 + r42/n8, n6 = r^6 + r0^6, n8 = r^8 + r0^8
            const XePair R2 = xe_split(r2), R0 = xe_split(r0sq_tab[tp]), r42 = xe_split(2.0 * r4r2_tab[tp]);
            const XePair r4 = xe_mul(R2, R2), r6 = xe_mul(r4, R2), r06 = xe_mul(xe_mul(R0, R0), R0);
            XePair n6 = r6, n8 = xe_mul(r6, R2);
            xe_add(n6, r06);
            xe_add(n8, xe_mul(r06, R0));
            const XePair t6 = xe_rcp_pair(n6), t8 = xe_rcp_pair(n8), q8 = xe_mul(r42, t8);
            XePair dsum = t6, fsum = xe_scale(xe_mul(xe_mul(r4, t6), t6), 6.f);
            xe_add(dsum, q8);
            xe_add(fsum, xe_scale(xe_mul(xe_mul(r6, t8), q8), 8.f));
            const double disp = xe_value(dsum) * zeta;
            local_E -= c6 * disp;
            const double fac = c6 * zeta * xe_value(fsum);
            const bool small = fac * fac * r2 < 0.25;   // every component below 0.5
            const unsigned long long fx = xe_fix(fac * dx, small), fy = xe_fix(fac * dy, small), fz = xe_fix(fac * dz, small);
            gi0 += fx; gi1 += fy; gi2 += fz;
            atomicAdd(fj + j, 0ull - fx);
            atomicAdd(fj + N + j, 0ull - fy);
            atomicAdd(fj + 2 * static_cast<size_t>(N) + j, 0ull - fz);
            if (GRAD && dEdcn) {
                ci += xe_fix(-dij * disp);
                atomicAdd(cu + j, xe_fix(-dji * disp));
            }
        }
        for (int o = 16; o > 0; o >>= 1) {
            gi0 += __shfl_down_sync(0xFFFFFFFFu, gi0, o);
            gi1 += __shfl_down_sync(0xFFFFFFFFu, gi1, o);
            gi2 += __shfl_down_sync(0xFFFFFFFFu, gi2, o);
            if (GRAD) ci += __shfl_down_sync(0xFFFFFFFFu, ci, o);
        }
        if (lane == 0) {
            atomicAdd(gu + 3 * i, gi0);
            atomicAdd(gu + 3 * i + 1, gi1);
            atomicAdd(gu + 3 * i + 2, gi2);
            if (GRAD && dEdcn) atomicAdd(cu + i, ci);
        }
    }
    blockReduceAddEnergyFix(fix_round(local_E, GFNFF_FIX_ENERGY_DISP), energy);
}

/// k_repulsion: E = repab exp(-alpha r^1.5) / r. If the 32 lanes hold pairs of one atom i (lists built row by row), its
/// gradient is added once per sub-group.
/// The force on j goes to fj[sj j + c sc], c = 0..2: the gradient itself (3, 1) or three separate arrays (1, N).
__device__ __forceinline__ void xe_repulsion(
    int n, const int* __restrict__ idx_i, const int* __restrict__ idx_j, const double* __restrict__ alpha,
    const double* __restrict__ repab, const double* __restrict__ r_cut,
    const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz, double* grad, double* energy,
    unsigned long long* fj, size_t sj, size_t sc)
{
    const int tid = blockIdx.x * blockDim.x + threadIdx.x;
    const bool in = tid < n;
    double local_E = 0.0;
    unsigned long long fx = 0, fy = 0, fz = 0;
    int i = -1;
    unsigned long long* gu = reinterpret_cast<unsigned long long*>(grad);
    if (in) {
        i = idx_i[tid];
        const int j = idx_j[tid];
        double dx = cx[i] - cx[j], dy = cy[i] - cy[j], dz = cz[i] - cz[j];
        if (d_has_pbc_dg.get()) applyMIC(dx, dy, dz);
        const double r2 = dx * dx + dy * dy + dz * dz, rc = r_cut[tid];
        if (r2 <= rc * rc && r2 >= 1e-16) {
            const double ri = rsqrt(r2), r = r2 * ri, sr = r * rsqrt(r), a = alpha[tid];
            const double x = a * r * sr;
            if (x <= 700.0 && !isnan(repab[tid])) {
                local_E = repab[tid] * exp(-x) * ri;
                const double fac = -local_E * (ri + 1.5 * a * sr) * ri;
                fx = xe_fix(fac * dx); fy = xe_fix(fac * dy); fz = xe_fix(fac * dz);
                atomicAdd(fj + sj * j, 0ull - fx);
                atomicAdd(fj + sj * j + sc, 0ull - fy);
                atomicAdd(fj + sj * j + 2 * sc, 0ull - fz);
            }
        }
    }
    const auto sg = syclrt::tw::get_sub_group();
    const int i0 = sycl::reduce_over_group(sg, i, sycl::maximum<int>());
    if (sycl::all_of_group(sg, !in || i == i0)) {
        fx = sycl::reduce_over_group(sg, fx, sycl::plus<unsigned long long>());
        fy = sycl::reduce_over_group(sg, fy, sycl::plus<unsigned long long>());
        fz = sycl::reduce_over_group(sg, fz, sycl::plus<unsigned long long>());
        i = (sg.get_local_linear_id() == 0) ? i0 : -1;
    }
    if (i >= 0 && (fx | fy | fz) != 0ull) {
        atomicAdd(gu + 3 * i, fx);
        atomicAdd(gu + 3 * i + 1, fy);
        atomicAdd(gu + 3 * i + 2, fz);
    }
    blockReduceAddEnergy(local_E, energy);
}

__global__ void k_repulsion_sycl(
    int n, const int* __restrict__ idx_i, const int* __restrict__ idx_j, const double* __restrict__ alpha,
    const double* __restrict__ repab, const double* __restrict__ r_cut,
    const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz, double* grad, double* energy)
{
    xe_repulsion(n, idx_i, idx_j, alpha, repab, r_cut, cx, cy, cz, grad, energy, reinterpret_cast<unsigned long long*>(grad), 3, 1);
}

/// k_repulsion with the forces on j in soa[3 N] (zero before), added to the gradient by k_soa_force_add_sycl.
__global__ void k_repulsion_soa_sycl(
    int N, double* __restrict__ soa, int n, const int* __restrict__ idx_i, const int* __restrict__ idx_j, const double* __restrict__ alpha,
    const double* __restrict__ repab, const double* __restrict__ r_cut,
    const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz, double* grad, double* energy)
{
    xe_repulsion(n, idx_i, idx_j, alpha, repab, r_cut, cx, cy, cz, grad, energy, reinterpret_cast<unsigned long long*>(soa), 1, N);
}

// ---- EEQ matrix in 128 x 128 tiles (ff_methods/cuda/eeq_solver_gpu.cu) ----------------------------------------------

/// k_eeq_build_matrix_f32_tiles: far elements (erf = 1) first, the near ones of each thread afterwards. FP32
/// storage: distances in FP32 pairs, so a far element equals the rounded FP64 value except close to a tie, and the choice is
/// made with a margin towards near (erf gives 1 there). Sub-group w: rows 32 (w & 3) .. +31 (one per lane),
/// columns 64 (w >> 2) .. +63; each lane keeps two column atoms in registers and the sub-group reads them from there.
template <typename R>
__global__ void k_eeq_build_matrix_f32_tiles_sycl(int N, const double* __restrict__ cx, const double* __restrict__ cy,
                                                  const double* __restrict__ cz, const double* __restrict__ alpha,
                                                  const double* __restrict__ gam, R* __restrict__ A, double cutoff_sq, long long t0)
{
    const long long t = t0 + blockIdx.x;
    const auto sg = syclrt::tw::get_sub_group();
    const int tid = threadIdx.x, lane = tid & 31, w = tid >> 5;
    int bi, bj;
    eeq_tile_coords(t, bi, bj);
    const double cff = d_cff_x2_eeq_dg.get();
    const bool cut = cutoff_sq > 0.0;
    const int l0 = 32 * (w & 3), i = bi * 128 + l0 + lane;
    const bool have = i < N;
    const double xi = have ? cx[i] : 0.0, yi = have ? cy[i] : 0.0, zi = have ? cz[i] : 0.0, ai = have ? alpha[i] : 1.0;
    const float fi = static_cast<float>(cff * ai) * (1.f + 1e-6f);
    const double ox = cx[bi * 128], oy = cy[bi * 128], oz = cz[bi * 128];   // origin of the FP32 pairs, see XePair
    const XePair xp = xe_split(xi - ox), yp = xe_split(yi - oy), zp = xe_split(zi - oz);
    R* tile = A + ((t - t0) << 14);
    for (int h = 0; h < 2; ++h) {
        const int c0 = 64 * (w >> 2) + 32 * h, j0 = bj * 128 + c0, jl = j0 + lane, ncol = N - j0;
        const bool hj = jl < N;
        const double xl = hj ? cx[jl] : 0.0, yl = hj ? cy[jl] : 0.0, zl = hj ? cz[jl] : 0.0, al = hj ? alpha[jl] : 1.0;
        const float fl = static_cast<float>(cff * al) * (1.f + 1e-6f);
        const XePair xq = xe_split(xl - ox), yq = xe_split(yl - oy), zq = xe_split(zl - oz);
        const auto of = [&](auto v, int k) { return sycl::group_broadcast(sg, v, k); };
        unsigned near = 0u;
#pragma unroll
        for (int k = 0; k < 32; ++k) {
            const bool in = have && k < ncol;
            R v;
            bool far, beyond = false;
            if constexpr (sizeof(R) == 4) {
                const XePair r2 = xe_norm2(xe_diff(xp.h, xp.l, of(xq.h, k), of(xq.l, k)), xe_diff(yp.h, yp.l, of(yq.h, k), of(yq.l, k)),
                                           xe_diff(zp.h, zp.l, of(zq.h, k), of(zq.l, k)));
                far = r2.h > fi + of(fl, k);
                v = xe_rsqrt_pair(r2);
                if (cut) beyond = static_cast<double>(r2.h) + r2.l > cutoff_sq;
            } else {
                const double dx = xi - of(xl, k), dy = yi - of(yl, k), dz = zi - of(zl, k);
                const double r2 = dx * dx + dy * dy + dz * dz;
                far = !(r2 < cff * (ai + of(al, k)));
                v = xe_rsqrt(r2);
                beyond = cut && r2 > cutoff_sq;
            }
            if (in && !far) near |= 1u << k;   // also the diagonal element
            tile[((c0 + k) << 7) + l0 + lane] = (in && far && !beyond) ? v : R(0);
        }
        for (; near; near &= near - 1) {
            const int k = static_cast<int>(sycl::ctz(near)), j = j0 + k;
            double v;
            if (i == j) v = gam[i] + TSQRT2PI_GPU / sqrt(ai);
            else {
                const double dx = xi - cx[j], dy = yi - cy[j], dz = zi - cz[j];
                const double r2 = dx * dx + dy * dy + dz * dz;
                if (cut && r2 > cutoff_sq) continue;
                const double r = sqrt(r2);
                v = erf(r / sqrt(ai + alpha[j])) / r;
            }
            tile[((c0 + k) << 7) + l0 + lane] = static_cast<R>(v);
        }
    }
}

/// k_eeq_matvec_f32_tiles with the group sum of the hardware for the column sums (same values as the shuffle tree in the
/// test of Dec 23, 2026; FP32 storage 223 against 267 microseconds at 7320 atoms, then limited by the memory bandwidth).
template <bool SHORT, typename R>
__global__ void k_eeq_matvec_f32_tiles_sycl(int N, const R* __restrict__ A, const double* __restrict__ x, double* __restrict__ P,
                                            long long t_first)
{
    __shared__ double sxr[128], sxc[128], rows[8][128], cols[128];
    const long long t = t_first + blockIdx.x;
    int bi, bj;
    eeq_tile_coords(t, bi, bj);
    const int i0 = bi * 128, j0 = bj * 128;
    const int tid = threadIdx.x, lane = tid & 31, w = tid >> 5;
    if (tid < 128) sxr[tid] = (i0 + tid < N) ? x[i0 + tid] : 0.0;
    else           sxc[tid - 128] = (j0 + tid - 128 < N) ? x[j0 + tid - 128] : 0.0;
    __syncthreads();
    using Acc = typename std::conditional<SHORT, float, double>::type;
    const auto sg = syclrt::tw::get_sub_group();
    const R* tile = A + ((t - t_first) << 14);
    const Acc x0 = static_cast<Acc>(sxr[lane]), x1 = static_cast<Acc>(sxr[lane + 32]);
    const Acc x2 = static_cast<Acc>(sxr[lane + 64]), x3 = static_cast<Acc>(sxr[lane + 96]);
    Acc t0 = 0, t1 = 0, t2 = 0, t3 = 0;
    for (int k = 0; k < 16; ++k) {
        const int c = 16 * w + k;
        const R* col = tile + (c << 7);
        const Acc a0 = col[lane], a1 = col[lane + 32], a2 = col[lane + 64], a3 = col[lane + 96];
        const Acc xc = static_cast<Acc>(sxc[c]);
        t0 = fma(a0, xc, t0); t1 = fma(a1, xc, t1); t2 = fma(a2, xc, t2); t3 = fma(a3, xc, t3);
        const Acc s = sycl::reduce_over_group(sg, fma(a3, x3, fma(a2, x2, fma(a1, x1, a0 * x0))), sycl::plus<Acc>());
        if (lane == 0) cols[c] = s;
    }
    rows[w][lane] = t0; rows[w][lane + 32] = t1; rows[w][lane + 64] = t2; rows[w][lane + 96] = t3;
    __syncthreads();
    if (tid < 128) {
        if (i0 + tid < N) {
            double s = 0.0;
            for (int q = 0; q < 8; ++q) s += rows[q][tid];
            P[static_cast<size_t>(bj) * N + i0 + tid] = s;
        }
        if (bi != bj && j0 + tid < N) P[static_cast<size_t>(bi) * N + j0 + tid] = cols[tid];
    }
}

/// k_eeq_matvec_free_tiles_f32 (y = A x for the CG iterations, elements formed in FP32, nothing stored). Coordinates relative to
/// an atom of the tile, subtracted in FP64. Far pairs, erf(x) = 1 in FP32 from x = 4 on, in the first loop; the near pairs of a
/// lane are marked there and evaluated afterwards. Their column part is summed in fixed point as in the FP64 kernel below.
/// Partial sums as in k_eeq_matvec_f32_tiles_sycl. Claude Generated (Dec 2026).
template <bool SHORT>
__global__ void k_eeq_matvec_free_tiles_f32_sycl(int N, const double* __restrict__ cx, const double* __restrict__ cy,
                                                 const double* __restrict__ cz, const double* __restrict__ alpha,
                                                 const double* __restrict__ gam, double cutoff_sq, const double* __restrict__ x,
                                                 double* __restrict__ P, long long t_first)
{
    constexpr float FAR2 = 16.0f;
    __shared__ sycl::float4 pj[128];   // x, y, z, x[j]
    __shared__ float pa[128];
    __shared__ double rows[8][128], cols[128];
    __shared__ unsigned long long fcol[128];
    int bi, bj;
    eeq_tile_coords(t_first + blockIdx.x, bi, bj);
    const int i0 = bi * 128, j0 = bj * 128;
    const int tid = threadIdx.x, lane = tid & 31, w = tid >> 5;
    const double ox = cx[i0], oy = cy[i0], oz = cz[i0];
    if (tid < 128) {
        const int j = j0 + tid;
        const bool in = j < N;
        // a column behind the end sits far away and has weight 0
        pj[tid] = in ? sycl::float4(static_cast<float>(cx[j] - ox), static_cast<float>(cy[j] - oy), static_cast<float>(cz[j] - oz),
                                    static_cast<float>(x[j]))
                     : sycl::float4(1e15f, 0.0f, 0.0f, 0.0f);
        pa[tid] = in ? FAR2 * static_cast<float>(alpha[j]) : 0.0f;
        fcol[tid] = 0ull;
    }
    __syncthreads();
    using Acc = typename std::conditional<SHORT, float, double>::type;
    const auto sg = syclrt::tw::get_sub_group();
    const bool diag_tile = bi == bj;
    const float cut = cutoff_sq > 0.0 ? static_cast<float>(cutoff_sq) : 1e38f;
    float xi[4], yi[4], zi[4], ai[4], vi[4];
    Acc acc[4];
    unsigned near[4];
#pragma unroll
    for (int m = 0; m < 4; ++m) {
        const int i = i0 + lane + 32 * m;
        const bool in = i < N;
        xi[m] = in ? static_cast<float>(cx[i] - ox) : -1e15f;
        yi[m] = in ? static_cast<float>(cy[i] - oy) : 0.0f;
        zi[m] = in ? static_cast<float>(cz[i] - oz) : 0.0f;
        ai[m] = in ? FAR2 * static_cast<float>(alpha[i]) : 0.0f;
        vi[m] = in ? static_cast<float>(x[i]) : 0.0f;
        acc[m] = 0; near[m] = 0u;
    }
    for (int k = 0; k < 16; ++k) {
        const int c = 16 * w + k;
        const sycl::float4 q = pj[c];
        const float aj = pa[c];
        Acc s = 0;
#pragma unroll
        for (int m = 0; m < 4; ++m) {
            const float dx = xi[m] - q.x(), dy = yi[m] - q.y(), dz = zi[m] - q.z();
            const float r2 = fmaf(dx, dx, fmaf(dy, dy, dz * dz));
            const bool is_near = r2 < ai[m] + aj;   // also the diagonal element
            float a = sycl::native::rsqrt(r2);
            a = (is_near || r2 > cut) ? 0.0f : a;
            near[m] += is_near ? 1u << k : 0u;
            acc[m] = fma(static_cast<Acc>(a), static_cast<Acc>(q.w()), acc[m]);
            s = fma(static_cast<Acc>(a), static_cast<Acc>(vi[m]), s);
        }
        s = sycl::reduce_over_group(sg, s, sycl::plus<Acc>());
        if (lane == 0) cols[c] = s;
    }
#pragma unroll
    for (int m = 0; m < 4; ++m) {
        double r = acc[m];
        const int l = lane + 32 * m;
        for (unsigned b = near[m]; b; b &= b - 1) {
            const int c = 16 * w + static_cast<int>(sycl::ctz(b));
            float a;
            if (diag_tile && c == l) a = static_cast<float>(gam[i0 + l] + TSQRT2PI_GPU / sqrt(alpha[i0 + l]));
            else {
                const float dx = xi[m] - pj[c].x(), dy = yi[m] - pj[c].y(), dz = zi[m] - pj[c].z();
                const float r2 = fmaf(dx, dx, fmaf(dy, dy, dz * dz));
                if (r2 > cut) continue;
                const float ri = sycl::native::rsqrt(r2);
                a = ri * erff(4.0f * r2 * ri * sycl::native::rsqrt(ai[m] + pa[c]));   // 4 = sqrt(FAR2)
            }
            r = fma(static_cast<double>(a), static_cast<double>(pj[c].w()), r);
            if (!diag_tile) atomicAdd(&fcol[c], xe_fix(static_cast<double>(a) * vi[m]));
        }
        rows[w][l] = r;
    }
    __syncthreads();
    if (tid < 128) {
        if (i0 + tid < N) {
            double s = 0.0;
            for (int q = 0; q < 8; ++q) s += rows[q][tid];
            P[static_cast<size_t>(bj) * N + i0 + tid] = s;
        }
        if (!diag_tile && j0 + tid < N)
            P[static_cast<size_t>(bi) * N + j0 + tid] =
                cols[tid] + static_cast<double>(static_cast<long long>(fcol[tid])) * (1.0 / GFNFF_FIX_FORCE);
    }
}

/// k_eeq_matvec_free_tiles (y = A x without a stored matrix, the residual check of the FP32 matrix): far pairs (erf = 1) in FP32
/// pairs, near pairs marked in the first loop and evaluated in FP64 afterwards on filled lanes. The column part of the near
/// pairs is summed in fixed point (scale 2^52), because the near columns of the lanes of a sub-group can coincide; the integer
/// sum does not depend on the order. Claude Generated (Dec 2026).
__global__ void k_eeq_matvec_free_tiles_sycl(int N, int nT, const double* __restrict__ cx, const double* __restrict__ cy,
                                             const double* __restrict__ cz, const double* __restrict__ alpha,
                                             const double* __restrict__ gam, double cutoff_sq, const double* __restrict__ x,
                                             double* __restrict__ P, long long t_first)
{
    constexpr int T = 128;
    __shared__ double sx[T], sy[T], sz[T], sa[T], sv[T];
    __shared__ XePair px[T], py[T], pz[T], pv[T], wcs[8][64];
    __shared__ float pc[T];
    __shared__ double rs[2][T];
    __shared__ unsigned long long fcol[T];
    int bi, bj;
    eeq_tile_coords(t_first + blockIdx.x, bi, bj);
    const int i0 = bi * T, j0 = bj * T;
    const int tid = threadIdx.x, lane = tid & 31, w = tid >> 5;
    const double cff = d_cff_x2_eeq_dg.get();
    const double ox = cx[i0], oy = cy[i0], oz = cz[i0];   // origin of the FP32 pairs, see XePair
    if (tid < T) {
        const int j = j0 + tid;
        const bool in = j < N;
        sx[tid] = in ? cx[j] : 0.0; sy[tid] = in ? cy[j] : 0.0; sz[tid] = in ? cz[j] : 0.0;
        sa[tid] = in ? alpha[j] : 1.0; sv[tid] = in ? x[j] : 0.0;
        fcol[tid] = 0ull;
        px[tid] = xe_split(sx[tid] - ox); py[tid] = xe_split(sy[tid] - oy); pz[tid] = xe_split(sz[tid] - oz); pv[tid] = xe_split(sv[tid]);
        pc[tid] = static_cast<float>(cff * sa[tid]) * (1.f + 1e-6f);
    }
    wcs[w][lane] = wcs[w][lane + 32] = XePair { 0.f, 0.f };
    __syncthreads();
    const double rc2 = cutoff_sq > 0.0 ? cutoff_sq : 1e300;
    const int rl = 32 * (w & 3) + lane, i = i0 + rl;   // rows 32 (w & 3) .. +31, columns 64 (w >> 2) .. +63
    const bool row_in = i < N, diag_tile = bi == bj;
    const double xi = row_in ? cx[i] : 0.0, yi = row_in ? cy[i] : 0.0, zi = row_in ? cz[i] : 0.0;
    const double ai = row_in ? alpha[i] : 1.0, vi = row_in ? x[i] : 0.0;
    const int c0 = 64 * (w >> 2), ncol = N - j0;
    const XePair xp = xe_split(xi - ox), yp = xe_split(yi - oy), zp = xe_split(zi - oz), vp = xe_split(vi);
    const float ci = static_cast<float>(cff * ai) * (1.f + 1e-6f), rcf = static_cast<float>(fmin(rc2, 1e38)) * (1.f - 1e-6f);
    XePair rfar { 0.f, 0.f };
    unsigned near[2] = { 0u, 0u };
    for (int sub = 0; sub < 2; ++sub) {
        for (int k = 0; k < 32; ++k) {
            const int cb = (lane + k) & 31, cw = sub * 32 + cb, cl = c0 + cw;   // 32 different columns per sub-group
            if (row_in && cl < ncol) {
                const XePair r2 = xe_norm2(xe_diff(xp.h, xp.l, px[cl].h, px[cl].l), xe_diff(yp.h, yp.l, py[cl].h, py[cl].l),
                                           xe_diff(zp.h, zp.l, pz[cl].h, pz[cl].l));
                if (!(r2.h > ci + pc[cl])) near[sub] |= 1u << cb;   // also the diagonal element (r2 = 0)
                else if (!(r2.h > rcf) || xe_value(r2) <= rc2) {
                    const XePair a = xe_rsqrt_pair2(r2);
                    xe_add(rfar, xe_mul(a, pv[cl]));
                    if (!diag_tile) xe_add(wcs[w][cw], xe_mul(a, vp));
                }
            }
            __syncwarp();
        }
    }
    double racc = xe_value(rfar);
    for (int sub = 0; sub < 2; ++sub) {
        for (unsigned m = near[sub]; m; m &= m - 1) {
            const int cl = c0 + sub * 32 + static_cast<int>(sycl::ctz(m));
            double a;
            if (diag_tile && cl == rl) a = gam[i] + TSQRT2PI_GPU / sqrt(ai);
            else {
                const double dx = xi - sx[cl], dy = yi - sy[cl], dz = zi - sz[cl];
                const double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 > rc2) continue;
                const double rinv = rsqrt(r2);
                a = erf(rsqrt(ai + sa[cl]) * (r2 * rinv)) * rinv;
            }
            racc = fma(a, sv[cl], racc);
            if (!diag_tile) atomicAdd(&fcol[cl], xe_fix(a * vi));
        }
    }
    rs[w >> 2][rl] = racc;
    __syncthreads();
    if (tid < T) {
        if (i0 + tid < N) P[static_cast<size_t>(bj) * N + i0 + tid] = rs[0][tid] + rs[1][tid];
        if (!diag_tile && j0 + tid < N) {
            const int h = tid >> 6, cw = tid & 63;
            P[static_cast<size_t>(bi) * N + j0 + tid] =
                (((xe_value(wcs[4 * h][cw]) + xe_value(wcs[4 * h + 1][cw])) + xe_value(wcs[4 * h + 2][cw])) + xe_value(wcs[4 * h + 3][cw]))
                + static_cast<double>(static_cast<long long>(fcol[tid])) * (1.0 / GFNFF_FIX_FORCE);
        }
    }
}

// Small kernels of the projected CG (Dec 2026, Claude Generated). Their time is the latency of loads that wait for each other,
// so several loads are started before the first value is used; the order of the additions does not change.

/// k_eeq_free_reduce with eight loads in flight, same sum bit for bit.
__global__ void k_eeq_free_reduce_sycl(int N, int nT, const double* __restrict__ P, double* __restrict__ y)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= N) return;
    const double* p = P + i;
    const size_t n = N;
    double s = 0.0;
    int b = 0;
    for (; b + 8 <= nT; b += 8, p += 8 * n) {
        const double v0 = p[0], v1 = p[n], v2 = p[2 * n], v3 = p[3 * n], v4 = p[4 * n], v5 = p[5 * n], v6 = p[6 * n], v7 = p[7 * n];
        s += v0; s += v1; s += v2; s += v3; s += v4; s += v5; s += v6; s += v7;
    }
    for (; b < nT; ++b, p += n) s += *p;
    y[i] = s;
}

/// k_li_csr_spmv with eight entries in flight; entries behind the row end count as zero.
__global__ void k_li_csr_spmv_sycl(int nrows, const int* __restrict__ rp, const int* __restrict__ col, const double* __restrict__ val,
                                   const double* __restrict__ x, double* __restrict__ y, int subtract)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= nrows) return;
    const int end = rp[i + 1];
    double s = 0.0;
    for (int e = rp[i]; e < end; e += 8) {
        int c[8];
        double v[8], xv[8];
#pragma unroll
        for (int k = 0; k < 8; ++k) {
            const int q = e + k < end ? e + k : end - 1;
            c[k] = col[q];
            v[k] = val[q];
        }
#pragma unroll
        for (int k = 0; k < 8; ++k) xv[k] = x[c[k]];
#pragma unroll
        for (int k = 0; k < 8; ++k) s += e + k < end ? v[k] * xv[k] : 0.0;
    }
    if (subtract) y[i] -= s; else y[i] = s;
}

/// Spheres (centre, radius) around 32 consecutive atoms, or around the atoms of 32 consecutive entries of list; one sub-group
/// per sphere. Differences to the centre are formed in FP64, so the radius only needs a relative margin. A partner search
/// over spheres first (xe_near) leaves out blocks that are certainly too far; it never decides a pair. Claude Generated (Dec 2026).
__global__ void k_spheres_sycl(int n, const int* __restrict__ list, const double* __restrict__ cx, const double* __restrict__ cy,
                               const double* __restrict__ cz, float4* __restrict__ sphere)
{
    const int lane = threadIdx.x & 31, warps = (gridDim.x * blockDim.x) >> 5, nb = (n + 31) / 32;
    const auto sg = syclrt::tw::get_sub_group();
    for (int b = (blockIdx.x * blockDim.x + threadIdx.x) >> 5; b < nb; b += warps) {
        const int p = std::min(32 * b + lane, n - 1), a = list ? list[p] : p;
        const auto mid = [&](double v) {
            return static_cast<float>(0.5 * (sycl::reduce_over_group(sg, v, sycl::minimum<double>()) + sycl::reduce_over_group(sg, v, sycl::maximum<double>())));
        };
        const float x = mid(cx[a]), y = mid(cy[a]), z = mid(cz[a]);
        const float dx = static_cast<float>(cx[a] - x), dy = static_cast<float>(cy[a] - y), dz = static_cast<float>(cz[a] - z);
        const float r = sqrtf(sycl::reduce_over_group(sg, dx * dx + dy * dy + dz * dz, sycl::maximum<float>())) * (1.f + 1e-5f);
        if (lane == 0) sphere[b] = make_float4(x, y, z, r);
    }
}

/// Calls f(p, valid) for the positions p = first .. n - 1 that may lie within radius of (x, y, z): 32 consecutive ones at a time in
/// ascending order, one per lane, valid = p in range. Without spheres (nullptr, with a cell) every position is visited.
template <typename F>
__device__ __forceinline__ void xe_near(int n, int first, double x, double y, double z, double radius, const float4* sphere, F&& f)
{
    const int lane = threadIdx.x & 31, nb = (n + 31) / 32;
    // FP32 with a margin for the rounding of the position (6e-8 of each coordinate) and of the distance
    const float xf = static_cast<float>(x), yf = static_cast<float>(y), zf = static_cast<float>(z);
    const float r = static_cast<float>(radius) * (1.f + 1e-5f) + 1.5e-7f * (fabsf(xf) + fabsf(yf) + fabsf(zf));
    for (int b0 = first / 32; b0 < nb; b0 += 32) {
        const int b = b0 + lane;
        bool near = b < nb;
        if (near && sphere) {
            const float4 c = sphere[b];
            const float dx = xf - c.x, dy = yf - c.y, dz = zf - c.z, d = r + c.w;
            near = !(dx * dx + dy * dy + dz * dz > d * d);
        }
        for (unsigned m = __ballot_sync(0xffffffffu, near); m; m &= m - 1u) {
            const int p = 32 * (b0 + static_cast<int>(sycl::ctz(m))) + lane;
            f(p, p >= first && p < n);
        }
    }
}

/// k_li_count that also writes the neighbours: list[i * cap ..] = atom << 1 | kept in ascending order without i. Counts are
/// complete when cap is too small (the caller repeats). The pair is decided by the same FP64 test; spheres of 32 atoms
/// only skip atoms that are certainly outside R_ext. Claude Generated (Dec 2026).
__global__ void k_li_neighbours_sycl(int N, const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
                                     const float4* __restrict__ xf, const float4* __restrict__ sphere,
                                     const unsigned int* __restrict__ maxabs, double E2, double R2, int cap,
                                     int* __restrict__ nblk, int* __restrict__ nkeep, int* __restrict__ list)
{
    const int lane = threadIdx.x & 31, warps = (gridDim.x * blockDim.x) >> 5;
    const float E2f = li_prefilter_bound(E2, maxabs);
    const double radius = sqrt(E2);
    for (int i = (blockIdx.x * blockDim.x + threadIdx.x) >> 5; i < N; i += warps) {
        const float4 pi = xf[i];
        int n = 0, k = 1;
        xe_near(N, 0, cx[i], cy[i], cz[i], radius, sphere, [&](int j, bool valid) {
            bool in = false, kept = false;
            if (valid && j != i) {
                const float4 pj = xf[j];
                const float fx = pi.x - pj.x, fy = pi.y - pj.y, fz = pi.z - pj.z;
                if (fx * fx + fy * fy + fz * fz <= E2f) {
                    const double r2 = li_r2(cx, cy, cz, i, j);
                    in = r2 <= E2;
                    kept = r2 <= R2;
                }
            }
            const unsigned h = __ballot_sync(0xffffffffu, in);
            if (!h) return;
            const int p = n + __popc(h & ((1u << lane) - 1u));
            if (in && p < cap) list[static_cast<size_t>(i) * cap + p] = (j << 1) | (kept ? 1 : 0);
            n += __popc(h);
            k += __popc(__ballot_sync(0xffffffffu, kept));
        });
        if (lane == 0) { nblk[i] = n + 1; nkeep[i] = k; }
    }
}

/// Row i of the local inverse as k_li_blocks<double, 2> (no stored matrix), in FP32 and with one sub-group per atom: no
/// barrier of the work-group, which took most of the time there. G is only a preconditioner; the solution is checked with
/// the FP64 product. The neighbours come from k_li_neighbours_sycl. Atom i is put last: with
/// B = L L^T row i of the inverse is then one backward solve, L^T x = e_n / L_nn. Left-looking factorisation, the elements are
/// formed when their column is due (coordinates relative to atom i). Local memory per sub-group in floats: triangle, x,
/// position and alpha, index. fail as in k_li_blocks (1: pivot <= 0, the caller repeats in FP64). Claude Generated (Dec 2026).
__global__ void k_li_blocks_f32_sycl(int N, const int* __restrict__ atoms, int count,
                                     const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
                                     const int* __restrict__ list, int cap, const double* __restrict__ alpha, const double* __restrict__ gam, double cutoff_sq,
                                     const int* __restrict__ nblk, const int* __restrict__ rowptr, int n_max,
                                     int* __restrict__ Gcol, double* __restrict__ Glval, int* fail)
{
    extern __shared__ float li_smemf[];
    const int lane = threadIdx.x & 31, warp = threadIdx.x >> 5, warps = (gridDim.x * blockDim.x) >> 5;
    const int npk = n_max * (n_max + 1) / 2;
    float* L = li_smemf + warp * (npk + 6 * n_max);
    float *x = L + npk, *px = x + n_max, *py = px + n_max, *pz = py + n_max, *pa = pz + n_max;
    int* idx = reinterpret_cast<int*>(pa + n_max);   // atom << 1 | kept
    const auto sg = syclrt::tw::get_sub_group();
    const float cutf = cutoff_sq > 0.0 ? static_cast<float>(cutoff_sq) : 3e38f;
    for (int b = (blockIdx.x * blockDim.x + threadIdx.x) >> 5; b < count; b += warps) {
        const int i = atoms[b];
        // (a) neighbours within R_ext in ascending order without i, then i
        const int n = nblk[i];
        if (n > n_max || n > cap + 1) {
            if (lane == 0) atomicExch(fail, 2);
            continue;
        }
        for (int p = lane; p < n - 1; p += 32) idx[p] = list[static_cast<size_t>(i) * cap + p];
        if (lane == 0) idx[n - 1] = (i << 1) | 1;
        __syncwarp();
        for (int p = lane; p < n; p += 32) {
            const int j = idx[p] >> 1;
            px[p] = static_cast<float>(cx[j] - cx[i]); py[p] = static_cast<float>(cy[j] - cy[i]); pz[p] = static_cast<float>(cz[j] - cz[i]);
            pa[p] = static_cast<float>(alpha[j]);
        }
        __syncwarp();
        // (b) B = L L^T, column by column; the diagonal of L is stored as its reciprocal
        bool ok = true;
        float inv = 0.f;
        for (int c = 0; c < n && ok; ++c) {
            float* Lc = L + li_col(c, n);
            const float xc = px[c], yc = py[c], zc = pz[c], ac = pa[c];
            for (int r0 = c; r0 < n; r0 += 32) {
                const int r = r0 + lane;
                const bool on = r < n;
                float v = 0.f;
                if (on) {
                    if (r == c) v = static_cast<float>(gam[idx[c] >> 1]) + static_cast<float>(TSQRT2PI_GPU) * sycl::native::rsqrt(ac);
                    else {
                        const float dx = px[r] - xc, dy = py[r] - yc, dz = pz[r] - zc, r2 = dx * dx + dy * dy + dz * dz;
                        const float ri = sycl::native::rsqrt(r2), as = ac + pa[r];
                        v = ri;
                        if (r2 < 16.f * as) v = sycl::erf(r2 * ri * sycl::native::rsqrt(as)) * ri;   // erf(4) = 1 in FP32
                        if (r2 > cutf) v = 0.f;
                    }
                }
                for (int k = 0; k < c; ++k) {
                    const float* Lk = L + li_col(k, n) - k;
                    const float l = Lk[c];
                    if (on) v = sycl::fma(-l, Lk[r], v);
                }
                if (r0 == c) {
                    const float p = sycl::group_broadcast(sg, v, 0);
                    ok = p > 0.f;
                    inv = sycl::rsqrt(p);
                }
                if (on) Lc[r - c] = r == c ? inv : v * inv;
            }
            __syncwarp();
        }
        if (!ok) {
            if (lane == 0) atomicExch(fail, 1);
            continue;
        }
        // (c) L^T x = e_n / L_nn
        if (lane == 0) x[n - 1] = inv * inv;
        __syncwarp();
        for (int c = n - 2; c >= 0; --c) {
            const float* Lc = L + li_col(c, n) - c;
            float s = 0.f;
            for (int r = c + 1 + lane; r < n; r += 32) s = sycl::fma(Lc[r], x[r], s);
            s = sycl::reduce_over_group(sg, s, sycl::plus<float>());
            if (lane == 0) x[c] = -s * Lc[c];
            __syncwarp();
        }
        // (d) kept entries of row i, ascending columns
        if (lane == 0) {
            int p = rowptr[i];
            const int pend = rowptr[i + 1];
            bool own = false;
            for (int m = 0; m < n; ++m) {
                const bool last = m == n - 1;
                if (!own && (last || (idx[m] >> 1) > i)) {
                    if (p < pend) { Gcol[p] = i; Glval[p] = x[n - 1]; }
                    ++p;
                    own = true;
                }
                if (last || !(idx[m] & 1)) continue;
                if (p < pend) { Gcol[p] = idx[m] >> 1; Glval[p] = x[m]; }
                ++p;
            }
            if (p != pend) atomicExch(fail, 2);
        }
    }
}

/// Fragment sums out[f] = sum of v over fragment f (PROJECT = false), or v -= mean of v over its fragment (PROJECT = true, one
/// launch instead of sum, factor and scatter). One sub-group per fragment, eight fragments per block of 256 threads; a fragment
/// with more than 256 atoms is summed by the whole block (one sub-group needed 44 dependent loads for 1410 atoms). Fixed order.
template <bool PROJECT>
__global__ void k_frag_sum_sycl(int nfrag, double* __restrict__ v, const int* __restrict__ off, const int* __restrict__ idx,
                                const double* __restrict__ inv_frag_atoms, double* __restrict__ out)
{
    constexpr int kLarge = 256;
    __shared__ double part[8];
    const auto sg = syclrt::tw::get_sub_group();
    const int tid = threadIdx.x, lane = tid & 31, w = tid >> 5, f0 = 8 * blockIdx.x;
    const auto sum = [&](int first, int end, int step) {
        double a = 0.0;
        for (int p = first; p < end; p += 4 * step) {
            int c[4];
            double x[4];
#pragma unroll
            for (int k = 0; k < 4; ++k) c[k] = idx[p + k * step < end ? p + k * step : end - 1];
#pragma unroll
            for (int k = 0; k < 4; ++k) x[k] = v[c[k]];
#pragma unroll
            for (int k = 0; k < 4; ++k) a += p + k * step < end ? x[k] : 0.0;
        }
        return sycl::reduce_over_group(sg, a, sycl::plus<double>());
    };
    const int f = f0 + w;
    if (f < nfrag && off[f + 1] - off[f] <= kLarge) {
        const int b = off[f], e = off[f + 1];
        const double s = sum(b + lane, e, 32);
        if (PROJECT) {
            const double d = -s * inv_frag_atoms[f];
            for (int p = b + lane; p < e; p += 32) v[idx[p]] += d;
        } else if (lane == 0) out[f] = s;
    }
    for (int g = f0; g < f0 + 8 && g < nfrag; ++g) {
        const int b = off[g], e = off[g + 1];
        if (e - b <= kLarge) continue;
        const double sw = sum(b + tid, e, 256);
        __syncthreads();
        if (lane == 0) part[w] = sw;
        __syncthreads();
        double s = 0.0;
        for (int q = 0; q < 8; ++q) s += part[q];
        if (PROJECT) {
            const double d = -s * inv_frag_atoms[g];
            for (int p = b + tid; p < e; p += 256) v[idx[p]] += d;
        } else if (tid == 0) out[g] = s;
    }
}

// All-pairs list kernels (Dec 2026, Claude Generated): one row i per sub-group, 32 partners j > i at a time. No pair number has to
// be turned back into (i, j), a batch without a hit costs the distances only, and a batch with hits needs one atomic.

/// Pair test of k_generate_cn_pairs_*: r < cutoff_factor (rcov_i + rcov_j) 4/3 + extra; the root only within 1e-9 of the limit.
__device__ __forceinline__ bool xe_cn_pair(double r2, double cut)
{
    const double c2 = cut * cut;
    if (r2 > c2 * (1.0 + 1e-9) || r2 < 1e-24) return false;
    const double r = sqrt(r2);
    return r < cut && r > 1e-10;
}

template <bool WRITE>
__device__ __forceinline__ void xe_cn_pairs(int N, const double* cx, const double* cy, const double* cz, const int* atom_types,
                                            double cutoff_factor, double extra_bohr, int* d_counter, int* idx_i, int* idx_j,
                                            double* rcov_sum, const float4* sphere)
{
    constexpr double CN_RCOV_SCALE = 4.0 / 3.0;
    const int lane = threadIdx.x & 31, warps = (gridDim.x * blockDim.x) >> 5;
    const bool pbc = d_has_pbc_dg.get() != 0;
    const double* rcov = d_rcov_d3_dg.get();
    double rmax = 0.0;   // largest radius of the table: most pairs are rejected without the type of j
    for (int z = lane; z < 86; z += 32) rmax = fmax(rmax, rcov[z]);
    rmax = sycl::reduce_over_group(syclrt::tw::get_sub_group(), rmax, sycl::maximum<double>()) * CN_RCOV_SCALE;
    int total = 0;
    for (int i = (blockIdx.x * blockDim.x + threadIdx.x) >> 5; i < N; i += warps) {
        const int zi = atom_types[i];
        if (zi < 1 || zi > 86) continue;
        const double xi = cx[i], yi = cy[i], zic = cz[i], ri = rcov[zi - 1] * CN_RCOV_SCALE;
        const double far = cutoff_factor * (ri + rmax) + extra_bohr, far2 = far * far * (1.0 + 1e-9);
        xe_near(N, i + 1, xi, yi, zic, far, sphere, [&](int j, bool valid) {
            bool in = false;
            double rs = 0.0;
            if (valid) {
                double dx = xi - cx[j], dy = yi - cy[j], dz = zic - cz[j];
                if (pbc) applyMIC(dx, dy, dz);
                const double r2 = dx * dx + dy * dy + dz * dz;
                if (!(r2 > far2)) {
                    const int zj = atom_types[j];
                    if (zj >= 1 && zj <= 86) {
                        const double rj = rcov[zj - 1] * CN_RCOV_SCALE;   // own statement: no fused multiply-add, bits of the CUDA kernel
                        rs = ri + rj;
                        in = xe_cn_pair(r2, cutoff_factor * rs + extra_bohr);
                    }
                }
            }
            if (!WRITE) { total += in; return; }
            const unsigned m = __ballot_sync(0xffffffffu, in);
            if (!m) return;
            int pos = lane == 0 ? atomicAdd(d_counter, __popc(m)) : 0;
            pos = sycl::group_broadcast(syclrt::tw::get_sub_group(), pos, 0) + __popc(m & ((1u << lane) - 1u));
            if (in) { idx_i[pos] = i; idx_j[pos] = j; rcov_sum[pos] = rs; }
        });
    }
    if (!WRITE) {
        total = sycl::reduce_over_group(syclrt::tw::get_sub_group(), total, sycl::plus<int>());
        if (lane == 0 && total > 0) atomicAdd(d_counter, total);
    }
}

__global__ void k_generate_cn_pairs_count_sycl(int N, const double* __restrict__ cx, const double* __restrict__ cy,
    const double* __restrict__ cz, const int* __restrict__ atom_types, double cutoff_factor, double extra_bohr, int* d_count,
    const float4* __restrict__ sphere)
{
    xe_cn_pairs<false>(N, cx, cy, cz, atom_types, cutoff_factor, extra_bohr, d_count, nullptr, nullptr, nullptr, sphere);
}

__global__ void k_generate_cn_pairs_write_sycl(int N, const double* __restrict__ cx, const double* __restrict__ cy,
    const double* __restrict__ cz, const int* __restrict__ atom_types, double cutoff_factor, double extra_bohr, int* d_counter,
    int* idx_i, int* idx_j, double* rcov_sum, const float4* __restrict__ sphere)
{
    xe_cn_pairs<true>(N, cx, cy, cz, atom_types, cutoff_factor, extra_bohr, d_counter, idx_i, idx_j, rcov_sum, sphere);
}

__global__ void k_hb_ab_pairs_sycl(int N, const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    const double* __restrict__ bas, const double* __restrict__ aci, const char* __restrict__ ab_ok, double thr1, int cap,
    int* d_counter, int* ab_i, int* ab_j, const float4* __restrict__ sphere)
{
    const int lane = threadIdx.x & 31, warps = (gridDim.x * blockDim.x) >> 5;
    const bool pbc = d_has_pbc_dg.get() != 0;
    const double radius = sqrt(thr1);
    for (int i = (blockIdx.x * blockDim.x + threadIdx.x) >> 5; i < N; i += warps) {
        if (!ab_ok[i]) continue;
        const double xi = cx[i], yi = cy[i], zi = cz[i], bi = bas[i], ai = aci[i];
        xe_near(N, i + 1, xi, yi, zi, radius, sphere, [&](int j, bool valid) {
            bool in = false;
            if (valid && ab_ok[j]) {
                double dx = xi - cx[j], dy = yi - cy[j], dz = zi - cz[j];
                if (pbc) applyMIC(dx, dy, dz);
                in = !(dx * dx + dy * dy + dz * dz > thr1) && !(bi * aci[j] < 1e-6 && bas[j] * ai < 1e-6);
            }
            const unsigned m = __ballot_sync(0xffffffffu, in);
            if (!m) return;
            int pos = lane == 0 ? atomicAdd(d_counter, __popc(m)) : 0;
            pos = sycl::group_broadcast(syclrt::tw::get_sub_group(), pos, 0) + __popc(m & ((1u << lane) - 1u));
            if (in && pos < cap) { ab_i[pos] = i; ab_j[pos] = j; }
        });
    }
}

/// k_hb_hnb with one sub-group per atom, and with the distance test also without a cell (the shared kernel keeps every
/// hydrogen there). Same set and order with a cell. Double differences rounded once to float, margin as in k_hb_hnb: a
/// superset of the hydrogens with r^2 <= thr2, k_hb_detect_pbc applies the double test. Claude Generated (Dec 2026).
__global__ void k_hb_hnb_sycl(int N, const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    const char* __restrict__ ab_ok, const int* __restrict__ hyd_list, int n_hyd, double thr2,
    int* __restrict__ count, const int* __restrict__ off, int* __restrict__ out, const float4* __restrict__ sphere)
{
    const int lane = threadIdx.x & 31, warps = (gridDim.x * blockDim.x) >> 5;
    const bool pbc = d_has_pbc_dg.get() != 0;
    const DispRowCell fc = dispRowCell();
    const float thr_hi = static_cast<float>(thr2) * 1.0001f;
    const double radius = sqrt(1.0002 * thr2);   // spheres around the hydrogens in the order of hyd_list
    for (int a = (blockIdx.x * blockDim.x + threadIdx.x) >> 5; a < N; a += warps) {
        int c = 0;
        if (ab_ok[a]) {
            const double xa = cx[a], ya = cy[a], za = cz[a];
            const int base = count ? 0 : off[a];
            xe_near(n_hyd, 0, xa, ya, za, radius, sphere, [&](int hq, bool valid) {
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

/// k_hbonds without a cell: cases 1 and 2 (up to 4 neighbours of B), the other entries go to k_hbonds_body. Same terms; every
/// root, exponential and reciprocal is formed once for energy and gradient, and with expo = k (s - r_AB) / r_AB the factor
/// expo / (s - r_AB) of the reference gradient is k / r_AB. Results equal to rounding. Claude Generated (Dec 2026).
__global__ void k_hbonds_sycl(
    int n,
    const int*    __restrict__ idx_i,
    const int*    __restrict__ idx_j,
    const int*    __restrict__ idx_k,
    const int*    __restrict__ elem_A,
    const int*    __restrict__ elem_B,
    const double* __restrict__ q_H,
    const double* __restrict__ q_A,
    const double* __restrict__ q_B,
    const double* __restrict__ basicity_A,
    const double* __restrict__ basicity_B,
    const double* __restrict__ acidity_A,
    const double* __restrict__ acidity_B,
    const double* __restrict__ r_cut,
    const int*    __restrict__ case_type,
    const int*    __restrict__ nb_B_offset,
    const int*    __restrict__ nb_B_count,
    const int*    __restrict__ nb_B_flat,
    const int*    __restrict__ acceptor_parent,
    const int*    __restrict__ nb_C_offset,
    const int*    __restrict__ nb_C_count,
    const int*    __restrict__ nb_C_flat,
    const double* __restrict__ repz_B,
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    double*                    grad,
    double*                    energy,
    double*       __restrict__ e_triple)
{
    const int tid = blockIdx.x * blockDim.x + threadIdx.x;
    long long e_sum = 0;
    int A = -1, B = -1, H = -1, rest = n;
    double ga[3] = { 0.0, 0.0, 0.0 }, gb[3] = { 0.0, 0.0, 0.0 }, gh[3] = { 0.0, 0.0, 0.0 };
    if (tid < n) {
        const int ct = case_type[tid], nb_cnt = ct >= 2 ? nb_B_count[tid] : 0;
        if (ct > 2 || nb_cnt > 4) rest = tid;
        else {
            double E = 0.0;
            const int a = idx_i[tid], h = idx_j[tid], b = idx_k[tid];
            const double ax = cx[a], ay = cy[a], az = cz[a], bx = cx[b], by = cy[b], bz = cz[b], hx = cx[h], hy = cy[h], hz = cz[h];
            const double ab[3] = { ax - bx, ay - by, az - bz }, ah[3] = { ax - hx, ay - hy, az - hz }, bh[3] = { bx - hx, by - hy, bz - hz };
            const double ab2 = ab[0] * ab[0] + ab[1] * ab[1] + ab[2] * ab[2], ah2 = ah[0] * ah[0] + ah[1] * ah[1] + ah[2] * ah[2],
                         bh2 = bh[0] * bh[0] + bh[1] * bh[1] + bh[2] * bh[2];
            const double abi = rsqrt(ab2), ahi = rsqrt(ah2), bhi = rsqrt(bh2);
            const double r_AB = ab2 * abi, sum = ah2 * ahi + bh2 * bhi;
            const int eA = elem_A[tid] - 1, eB = elem_B[tid] - 1;
            const double* cov = d_cov_radii_dg.get();
            const double r_vdw = ((eA >= 0 && eA < 100) ? cov[eA] : 1.0) + ((eB >= 0 && eB < 100) ? cov[eB] : 1.0);
            const double vdwi = 1.0 / r_vdw, k1 = 49.0 * vdwi, expo = k1 * (sum * abi - 1.0);
            if (r_AB <= r_cut[tid] && r_AB >= 1e-10 && expo <= 15.0) {
                A = a; B = b; H = h;
                const double ab2i = abi * abi, ab3i = ab2i * abi;
                const auto pow6 = [](double x) { const double x2 = x * x; return x2 * x2 * x2; };
                const double u_long = 1.0 / (1.0 + pow6(ab2 * (1.0 / 85.0))), u_short = 1.0 / (1.0 + pow6(22.0 * r_vdw * ab2i));
                const double env = u_long * u_short, ddamp = 12.0 * (u_long - u_short);   // p / (1 + p) = 1 - u
                const double ex = exp(expo), t = 1.0 / (1.0 + ex), D = 2.0 * t;
                const double wA = 1.0 + exp(15.0 * q_A[tid]), wB = 1.0 + exp(15.0 * q_B[tid]), wH = 1.0 + exp(-15.0 * q_H[tid]);
                double f_ab, f_ah = 0.0, f_bh, aterm;   // forces along A-B, A-H, B-H; aterm = dE / d(damp_outl)
                if (ct == 2) {
                    const double S = acidity_A[tid] * basicity_B[tid] * 0.268 / (wA * wB * wH);
                    double ca[4], cb[4], da[4][3], db[4][3], g[4], outl[4], len[4];
                    const double kn = (eB == 6 && nb_cnt == 1 ? 2.0 : 11.20) * vdwi;
                    const int off = nb_B_offset[tid];
                    double T = 1.0;
                    for (int m = 0; m < nb_cnt; ++m) {
                        const int nb = nb_B_flat[off + m];
                        const double x = cx[nb], y = cy[nb], z = cz[nb];
                        da[m][0] = ax - x; da[m][1] = ay - y; da[m][2] = az - z;
                        db[m][0] = bx - x; db[m][1] = by - y; db[m][2] = bz - z;
                        const double a2 = da[m][0] * da[m][0] + da[m][1] * da[m][1] + da[m][2] * da[m][2];
                        const double b2 = db[m][0] * db[m][0] + db[m][1] * db[m][1] + db[m][2] * db[m][2];
                        ca[m] = rsqrt(a2); cb[m] = rsqrt(b2);
                        len[m] = a2 * ca[m] + b2 * cb[m];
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
                        double f[3];
                        for (int c = 0; c < 3; ++c) {
                            const double fa = w * ca[m] * da[m][c], fb = w * cb[m] * db[m][c];
                            ga[c] += fa; gb[c] += fb; f[c] = -fa - fb;
                        }
                        add_grad(grad, nb_B_flat[off + m], f[0], f[1], f[2]);
                    }
                } else {
                    const double ah4 = ah2 * ah2, bh4 = bh2 * bh2, den = 1.0 / (ah4 + bh4);
                    const double caa = basicity_A[tid] / wA, cbb = basicity_B[tid] / wB, QH = 1.0 / wH;
                    const double bas = (caa * ah4 + cbb * bh4) * den, aci = (acidity_B[tid] * ah4 + acidity_A[tid] * bh4) * den;
                    const double rdamp = env * ab3i;
                    aterm = -aci * bas * rdamp * QH;
                    E = aterm * D;
                    const double v = 4.0 * den * den * -rdamp * QH * D;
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
            }
            e_sum = fix_round(E, GFNFF_FIX_ENERGY);
            if (e_triple) e_triple[tid] = E;
        }
    }
    if (__ballot_sync(0xffffffffu, rest < n))
        k_hbonds_body<false, false>(n, idx_i, idx_j, idx_k, elem_A, elem_B, q_H, q_A, q_B, basicity_A, basicity_B, acidity_A,
            acidity_B, r_cut, case_type, nb_B_offset, nb_B_count, nb_B_flat, acceptor_parent, nb_C_offset, nb_C_count, nb_C_flat,
            repz_B, cx, cy, cz, grad, energy, e_triple, nullptr, rest, &e_sum);
    // the list is sorted by A, H, B: equal atoms A and H within the sub-group
    add_grad_shared(grad, A, ga[0], ga[1], ga[2]);
    if (B >= 0) add_grad(grad, B, gb[0], gb[1], gb[2]);
    add_grad_shared(grad, H, gh[0], gh[1], gh[2]);
    blockReduceAddEnergyFix(e_sum, energy);
}

/// First position in the sorted keys that is not below key.
__device__ __forceinline__ int xe_key_lower(const long long* keys, int n, long long key)
{
    int lo = 0, hi = n;
    while (lo < hi) {
        const int mid = lo + (hi - lo) / 2;
        if (keys[mid] < key) lo = mid + 1; else hi = mid;
    }
    return lo;
}

/// repRowPairWanted without a cell, the data of atom i read once; kb..ke are the bond keys of row i (a handful, read in turn).
__device__ __forceinline__ bool xe_rep_pair(int N, int i, int j, double xi, double yi, double zi, const double* cx, const double* cy,
                                            const double* cz, double cutoff_sq, const RepDevTables& t, int kb, int ke)
{
    const double dx = xi - cx[j], dy = yi - cy[j], dz = zi - cz[j];
    if (dx * dx + dy * dy + dz * dz > cutoff_sq) return false;
    if (!t.valid[j]) return false;
    const long long key = static_cast<long long>(i) * N + j;
    for (int k = kb; k < ke; ++k)
        if (t.bond_keys[k] == key) return false;
    return true;
}

__global__ void k_rep_rows_count_sycl(int N, const double* __restrict__ cx, const double* __restrict__ cy,
    const double* __restrict__ cz, double cutoff_sq, RepDevTables t, int* __restrict__ row_count,
    const float4* __restrict__ sphere)
{
    const int lane = threadIdx.x & 31, warps = (gridDim.x * blockDim.x) >> 5;
    const bool pbc = d_has_pbc_dg.get() != 0;
    const DispRowCell fc = dispRowCell();
    const float cut_lo = static_cast<float>(cutoff_sq) * (1.f - 1e-4f), cut_hi = static_cast<float>(cutoff_sq) * (1.f + 1e-4f);
    const double radius = sqrt(cutoff_sq);
    for (int i = (blockIdx.x * blockDim.x + threadIdx.x) >> 5; i < N; i += warps) {
        const double xi = cx[i], yi = cy[i], zi = cz[i];
        const int kb = xe_key_lower(t.bond_keys, t.n_bond_keys, static_cast<long long>(i) * N);
        const int ke = xe_key_lower(t.bond_keys, t.n_bond_keys, static_cast<long long>(i + 1) * N);
        int c = 0;
        if (t.valid[i])
            xe_near(N, i + 1, xi, yi, zi, radius, sphere, [&](int j, bool valid) {
                c += valid && (pbc ? repRowPairWanted(N, i, j, cx, cy, cz, cutoff_sq, t, fc, cut_lo, cut_hi)
                                   : xe_rep_pair(N, i, j, xi, yi, zi, cx, cy, cz, cutoff_sq, t, kb, ke));
            });
        c = sycl::reduce_over_group(syclrt::tw::get_sub_group(), c, sycl::plus<int>());
        if (lane == 0) row_count[i] = c;
    }
}

/// k_rep_rows_build: the same list in the same order, pair values in the same statements.
__global__ void k_rep_rows_build_sycl(int N, const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    const int* __restrict__ atom_types, double cutoff_sq, RepDevTables t, const int* __restrict__ row_off,
    int* out_i, int* out_j, double* out_alpha, double* out_repab, double* out_rcut, const float4* __restrict__ sphere)
{
    const int lane = threadIdx.x & 31, warps = (gridDim.x * blockDim.x) >> 5;
    const bool pbc = d_has_pbc_dg.get() != 0;
    const DispRowCell fc = dispRowCell();
    const float cut_lo = static_cast<float>(cutoff_sq) * (1.f - 1e-4f), cut_hi = static_cast<float>(cutoff_sq) * (1.f + 1e-4f);
    const double radius = sqrt(cutoff_sq);
    for (int i = (blockIdx.x * blockDim.x + threadIdx.x) >> 5; i < N; i += warps) {
        if (!t.valid[i]) continue;
        const double xi = cx[i], yi = cy[i], zic = cz[i];
        const int zi = atom_types[i];
        const int kb = xe_key_lower(t.bond_keys, t.n_bond_keys, static_cast<long long>(i) * N);
        const int ke = xe_key_lower(t.bond_keys, t.n_bond_keys, static_cast<long long>(i + 1) * N);
        int base = row_off[i];
        xe_near(N, i + 1, xi, yi, zic, radius, sphere, [&](int j, bool valid) {
            const bool in = valid && (pbc ? repRowPairWanted(N, i, j, cx, cy, cz, cutoff_sq, t, fc, cut_lo, cut_hi)
                                          : xe_rep_pair(N, i, j, xi, yi, zic, cx, cy, cz, cutoff_sq, t, kb, ke));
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

/// D4 pair list as k_disp_rows_count (row_count set) and k_disp_rows_build_idx (row_off, out_i, out_j set), one sub-group per row i:
/// same pairs in the same order. Without a cell the blocks of partners are chosen by their spheres. Claude Generated (Dec 2026).
__global__ void k_disp_rows_sycl(int N, const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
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
            xe_near(N, i + 1, cx[i], cy[i], cz[i], radius, sphere, [&](int j, bool valid) {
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
            c = sycl::reduce_over_group(syclrt::tw::get_sub_group(), c, sycl::plus<int>());
            if (lane == 0) row_count[i] = c;
        }
    }
}

/// (H, B) pairs of the hydrogen-bond coordination number from the (A, H, B) triples: A bonded to H (slots of H in key_off / key_A,
/// A = N or O), B = N or O, as rebuildBondHBDataCore. has[slot] = 1 for every triple; the pair itself is only listed when
/// it can contribute before the next build: at x = kn (r - rcov) / rcov >= 7 the coordination number (0.5 erfc(x) 2^56) and the
/// force (exp(-x^2) 2^52) round to zero in fixed point. crx.. = coordinates of the last build, no atom moves further than
/// margin / 2 from them. Claude Generated (Dec 2026).
__global__ void k_hb_alpha_select_sycl(int n, const int* __restrict__ tA, const int* __restrict__ tH, const int* __restrict__ tB,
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
                    if (!has[q]) has[q] = 1;
                    const double* rcov = d_rcov_d3_dg.get();
                    rc = rcov_scal * rcov_43 * (rcov[atom_types[H] - 1] + rcov[zb - 1]);
                    const double dx = crx[H] - crx[B], dy = cry[H] - cry[B], dz = crz[H] - crz[B], far = rc * (1.0 + 7.0 / kn) + margin;
                    in = !(dx * dx + dy * dy + dz * dz > far * far);
                }
    }
    const unsigned m = __ballot_sync(0xffffffffu, in);
    if (!m) return;
    int pos = lane == 0 ? atomicAdd(d_counter, __popc(m)) : 0;
    pos = sycl::group_broadcast(syclrt::tw::get_sub_group(), pos, 0) + __popc(m & ((1u << lane) - 1u));
    if (in && pos < cap) { out_H[pos] = H; out_B[pos] = B; out_rcov[pos] = rc; }
}

/// nr_hb (1 = at least one hydrogen bond, the kernels only test >= 1) and hb_H_atom of every bond.
__global__ void k_hb_alpha_bonds_sycl(int nb, const int* __restrict__ slot, const int* __restrict__ bond_H, const int* __restrict__ has,
                                      int* __restrict__ nr_hb, int* __restrict__ hb_H_atom)
{
    const int b = blockIdx.x * blockDim.x + threadIdx.x;
    if (b >= nb) return;
    const bool on = slot[b] >= 0 && has[slot[b]];
    nr_hb[b] = on ? 1 : 0;
    hb_H_atom[b] = on ? bond_H[b] : -1;
}
