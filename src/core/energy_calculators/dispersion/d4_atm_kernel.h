/*
 * <Three-body dispersion energy of D4, eight atom triples at a time>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). Axilrod-Teller-Muto term as in dftd4 atm.f90, atoms i > j > k:
 *     E = - c9 f (3/8 (A + C - B)(A - C + B)(C + B - A) / r^5 + 1 / r^3),   A, B, C = r_ij^2, r_ik^2, r_jk^2,  r = r_ij r_ik r_jk,
 *     f = 1 / (1 + 6 (r0 / r)^(alpha / 3)),   c9 = - s9 sqrt|c6_ij c6_ik c6_jk|.
 * All factors of a pair are in tables, one division per triple is left. A pair outside the cutoff has sqrt|c6| = 0 in the table and so
 * adds zero: no test per triple.
 */
#pragma once

#if defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__) && defined(__linux__)
#define CURCUMA_ATM_CLONES __attribute__((target_clones("arch=x86-64-v4", "arch=x86-64-v3", "default")))
#else
#define CURCUMA_ATM_CLONES
#endif

namespace curcuma::atm {

/// Quantities of the pairs (i, k) in the order of the neighbours k of i; padded to a multiple of 8.
struct PairRow {
    const double *s;      ///< sqrt|c6|, 0 outside the cutoff
    const double *pw;     ///< (r0 / r)^(alpha / 3)
    const double *inv;    ///< 1 / r
    const double *own;    ///< dC6/dCN of the first atom / C6
    const double *other;  ///< dC6/dCN of atom k / C6
};

/// Adds the triples (i, j, k), k = 0 .. n - 1, for one pair (i, j). x, y, z, r2: r_k - r_i and its square; ij[5]: s (with -s9), pw, inv, own,
/// other of the pair (i, j); row[m][index[k]]: the same five of the pair (j, k), blocks of 8 with all s = 0 are left out; d[4]: r_j - r_i and its square. g[4][k]: gradient and dE/dCN of the atoms k, gj[4]: of j, dcn_i of i.
/// Returns the energy.
CURCUMA_ATM_CLONES inline double triples(int n, const double* x, const double* y, const double* z, const double* r2, const PairRow& ik,
    const int* index, const double* const* row, const double* ij, const double* d, double alpha, double* const* g, double* gj, double* dcn_i)
{
    typedef double V __attribute__((vector_size(64), aligned(8), may_alias));
    const auto at = [](const double* p) -> const V& { return *reinterpret_cast<const V*>(p); };
    const double A = d[3], iA = ij[2] * ij[2];
    V e {}, jx {}, jy {}, jz {}, jd {}, id {};
    for (int k = 0; k < n; k += 8) {
        int place[8];
        double js[8], any = 0.0;
        for (int l = 0; l < 8; ++l) {
            place[l] = index[k + l < n ? k + l : k];
            js[l] = k + l < n ? row[0][place[l]] : 0.0;
            any += js[l];
        }
        if (any == 0.0) continue;
        double jpw[8], jinv[8], jown[8], jother[8];
        for (int l = 0; l < 8; ++l) { jpw[l] = row[1][place[l]]; jinv[l] = row[2][place[l]]; jown[l] = row[3][place[l]]; jother[l] = row[4][place[l]]; }
        const V dx = at(x + k) - d[0], dy = at(y + k) - d[1], dz = at(z + k) - d[2];
        const V B = at(r2 + k), C = dx * dx + dy * dy + dz * dz;
        const V inv_ik = at(ik.inv + k), inv_jk = at(jinv);
        const V u = ij[2] * inv_ik * inv_jk, u2 = u * u, u3 = u2 * u, u5 = 0.375 * u3 * u2;
        const V c9 = ij[0] * at(ik.s + k) * at(js), pw = ij[1] * at(ik.pw + k) * at(jpw);
        const V f = 1.0 / (1.0 + 6.0 * pw);
        const V ang = (A + C - B) * (A - C + B) * (C + B - A) * u5 + u3;
        const V dE = ang * f * c9;
        e += dE;
        const V h = -2.0 * alpha * ang * pw * f * f, w = f * u5;   // - d(angular part) f + (angular part) df, each over r^2
        const V AA = A * A + 0.0 * B, BB = B * B, CC = C * C;
        const V gij = c9 * iA * (h + w * (A * AA + AA * (C + B) + A * (3.0 * CC + 2.0 * C * B + 3.0 * BB) - 5.0 * (C - B) * (C - B) * (C + B)));
        const V gik = c9 * inv_ik * inv_ik * (h + w * (B * BB + BB * (C + A) + B * (3.0 * CC + 2.0 * C * A + 3.0 * AA) - 5.0 * (C - A) * (C - A) * (C + A)));
        const V gjk = c9 * inv_jk * inv_jk * (h + w * (C * CC + CC * (B + A) + C * (3.0 * BB + 2.0 * B * A + 3.0 * AA) - 5.0 * (B - A) * (B - A) * (B + A)));
        jx += gij * d[0] - gjk * dx;
        jy += gij * d[1] - gjk * dy;
        jz += gij * d[2] - gjk * dz;
        const auto add = [&](double* p, const V& v) { *reinterpret_cast<V*>(p) += v; };
        add(g[0] + k, gik * at(x + k) + gjk * dx);
        add(g[1] + k, gik * at(y + k) + gjk * dy);
        add(g[2] + k, gik * at(z + k) + gjk * dz);
        const V half = 0.5 * dE;
        id -= half * (ij[3] + at(ik.own + k));
        jd -= half * (ij[4] + at(jown));
        add(g[3] + k, -half * (at(ik.other + k) + at(jother)));
    }
    double sum = 0.0;
    for (int l = 0; l < 8; ++l) {
        sum -= e[l];
        gj[0] += jx[l]; gj[1] += jy[l]; gj[2] += jz[l]; gj[3] += jd[l];
        *dcn_i += id[l];
    }
    return sum;
}

/// out[m][k] = table m (row of atom j) at the neighbours k of i.
CURCUMA_ATM_CLONES inline void gatherRow(int n, const int* index, const double* const* row, double* const* out)
{
    for (int m = 0; m < 5; ++m) {
        const double* a = row[m];
        double* o = out[m];
#pragma GCC ivdep
        for (int k = 0; k < n; ++k) o[k] = a[index[k]];
    }
}
} // namespace curcuma::atm
