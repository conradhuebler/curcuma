/*
 * <Native GFN1/GFN2: integrals by shell pairs and the Fock matrix and populations from blocks of atom pairs, CPU>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). GFN2 needs overlap, dipole and quadrupole integrals in every SCF iteration, formerly as ten dense nao x nao
 * matrices. Here each atom pair (A, B), A <= B, has one block with the ten integrals next to each other, operators relative to
 * atom B, quadrupole traceless (1.5 r r - 0.5 tr). Pairs whose primitives are all below exp(-46) have no block. With
 * dR = B - A, u = 1.5 v_qp(A) - 0.5 tr v_qp(A) the Fock matrix of the pair, both operators at A and at B included, is
 *     F = H0 - 1/2 [ S (v_a + v_b + dR.v_dp(A) + dR u dR) + (v_dp(A) + v_dp(B) + 2 u dR).D + (v_qp(A) + v_qp(B)).Q ]
 * and the moments of A follow from the sums over P S, P D and P Q of the block (shift of the origin by dR).
 * GFN1 has no multipoles and uses the list of pairs only, with the dense S and H0: both are zero outside the pairs.
 * With a cell every integral is a sum over the images of B within the cutoff of the integrals. A single shift dR does not exist then, so the
 * moments relative to A are stored as well: F = H0 - 1/2 [ S (v_a + v_b) + v_dp(B).D_B + v_qp(B).Q_B + v_dp(A).D_A + v_qp(A).Q_A ].
 * Not with a device SCF: that uses the dense matrices.
 */

#include "xtb_native.h"

#include "STO_CGTO.hpp"
#include "parameters/gfn1_params.hpp"
#include "parameters/gfn2_params.hpp"
#include "parameters/xtb_params_extra.hpp"
#include "xtb_ao_utils.hpp"
#include "xtb_gradient_shellpair.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <vector>

namespace curcuma::xtb::shellpair {
#ifdef CURCUMA_SHELLPAIR_KERNEL
bool available()
{
    static const bool on = [] { const char* e = std::getenv("CURCUMA_GRAD_SHELLPAIR"); return !(e && *e == '0'); }();   // 0: former loop
    return on;
}
CURCUMA_SHELLPAIR_CLONES void integrals(PairWork* work, int n, bool mp)
{
    for (int i = 0; i < n; ++i) {
        PairWork& s = work[i];
        switch (9 * mp + 3 * s.k->la + s.k->lb) {
        case 0: integrals<0, 0, false>(s); break;
        case 1: integrals<0, 1, false>(s); break;
        case 2: integrals<0, 2, false>(s); break;
        case 3: integrals<1, 0, false>(s); break;
        case 4: integrals<1, 1, false>(s); break;
        case 5: integrals<1, 2, false>(s); break;
        case 6: integrals<2, 0, false>(s); break;
        case 7: integrals<2, 1, false>(s); break;
        case 8: integrals<2, 2, false>(s); break;
        case 9: integrals<0, 0, true>(s); break;
        case 10: integrals<0, 1, true>(s); break;
        case 11: integrals<0, 2, true>(s); break;
        case 12: integrals<1, 0, true>(s); break;
        case 13: integrals<1, 1, true>(s); break;
        case 14: integrals<1, 2, true>(s); break;
        case 15: integrals<2, 0, true>(s); break;
        case 16: integrals<2, 1, true>(s); break;
        default: integrals<2, 2, true>(s); break;
        }
    }
}
CURCUMA_SHELLPAIR_CLONES void moments(const KindPair& k, double r2, const double* dR, double (*out)[25], bool mp)
{
    switch (9 * mp + 3 * k.la + k.lb) {
    case 0: moments<0, 0, false>(k, r2, dR, out); break;
    case 1: moments<0, 1, false>(k, r2, dR, out); break;
    case 2: moments<0, 2, false>(k, r2, dR, out); break;
    case 3: moments<1, 0, false>(k, r2, dR, out); break;
    case 4: moments<1, 1, false>(k, r2, dR, out); break;
    case 5: moments<1, 2, false>(k, r2, dR, out); break;
    case 6: moments<2, 0, false>(k, r2, dR, out); break;
    case 7: moments<2, 1, false>(k, r2, dR, out); break;
    case 8: moments<2, 2, false>(k, r2, dR, out); break;
    case 9: moments<0, 0, true>(k, r2, dR, out); break;
    case 10: moments<0, 1, true>(k, r2, dR, out); break;
    case 11: moments<0, 2, true>(k, r2, dR, out); break;
    case 12: moments<1, 0, true>(k, r2, dR, out); break;
    case 13: moments<1, 1, true>(k, r2, dR, out); break;
    case 14: moments<1, 2, true>(k, r2, dR, out); break;
    case 15: moments<2, 0, true>(k, r2, dR, out); break;
    case 16: moments<2, 1, true>(k, r2, dR, out); break;
    default: moments<2, 2, true>(k, r2, dR, out); break;
    }
}
/// f[e] = sum_k w[k] block[k][e]
CURCUMA_SHELLPAIR_CLONES void contract(int ne, const double* __restrict__ w, const double* __restrict__ block, double* __restrict__ f)
{
    const auto run = [&](int n) __attribute__((always_inline)) {
        for (int e = 0; e < n; ++e) f[e] = w[0] * block[e];
        for (int k = 1; k < 10; ++k)
            for (int e = 0; e < n; ++e) f[e] += w[k] * block[k * n + e];
    };
    if (ne == 16) run(16); else if (ne == 4) run(4); else if (ne == 1) run(1); else run(ne);
}
/// s[k] = sum_e p[e] block[k][e], k = 1 .. 9
CURCUMA_SHELLPAIR_CLONES void sums(int ne, const double* __restrict__ p, const double* __restrict__ block, double* __restrict__ s)
{
    if (ne == 16) {
        for (int k = 1; k < 10; ++k) {
            V8 a, b, x, y;
            std::memcpy(&a, p, 64); std::memcpy(&b, p + 8, 64);
            std::memcpy(&x, block + 16 * k, 64); std::memcpy(&y, block + 16 * k + 8, 64);
            const V8 v = a * x + b * y;
            s[k] = ((v[0] + v[4]) + (v[1] + v[5])) + ((v[2] + v[6]) + (v[3] + v[7]));
        }
        return;
    }
    for (int k = 1; k < 10; ++k) {
        double t = 0.0;
        for (int e = 0; e < ne; ++e) t += p[e] * block[k * ne + e];
        s[k] = t;
    }
}
/// contract() and sums() of a far pair: S = block[0 .. ne-1] in FP64, the nine others in FP32, the arithmetic in FP64.
CURCUMA_SHELLPAIR_CLONES void contractFar(int ne, const double* __restrict__ w, const double* __restrict__ S, double* __restrict__ f)
{
    typedef float F8 __attribute__((vector_size(32)));
    const float* rest = reinterpret_cast<const float*>(S + ne);
    if (ne == 16) {
        V8 a, b;
        std::memcpy(&a, S, 64); std::memcpy(&b, S + 8, 64);
        a *= w[0]; b *= w[0];
        for (int k = 0; k < 9; ++k) {
            F8 x, y;
            std::memcpy(&x, rest + 16 * k, 32); std::memcpy(&y, rest + 16 * k + 8, 32);
            a += w[k + 1] * __builtin_convertvector(x, V8);
            b += w[k + 1] * __builtin_convertvector(y, V8);
        }
        std::memcpy(f, &a, 64); std::memcpy(f + 8, &b, 64);
        return;
    }
    for (int e = 0; e < ne; ++e) f[e] = w[0] * S[e];
    for (int k = 0; k < 9; ++k)
        for (int e = 0; e < ne; ++e) f[e] += w[k + 1] * rest[k * ne + e];
}
CURCUMA_SHELLPAIR_CLONES void sumsFar(int ne, const double* __restrict__ p, const double* __restrict__ S, double* __restrict__ s)
{
    typedef float F8 __attribute__((vector_size(32)));
    const float* rest = reinterpret_cast<const float*>(S + ne);
    if (ne == 16) {
        V8 a, b;
        std::memcpy(&a, p, 64); std::memcpy(&b, p + 8, 64);
        for (int k = 0; k < 9; ++k) {
            F8 x, y;
            std::memcpy(&x, rest + 16 * k, 32); std::memcpy(&y, rest + 16 * k + 8, 32);
            const V8 v = a * __builtin_convertvector(x, V8) + b * __builtin_convertvector(y, V8);
            s[k + 1] = ((v[0] + v[4]) + (v[1] + v[5])) + ((v[2] + v[6]) + (v[3] + v[7]));
        }
        return;
    }
    for (int k = 0; k < 9; ++k) {
        double t = 0.0;
        for (int e = 0; e < ne; ++e) t += p[e] * rest[k * ne + e];
        s[k + 1] = t;
    }
}
CURCUMA_SHELLPAIR_CLONES void symmetricColumn(int n, const double* m, double qj, const double* q, double* y, double& dot)
{
    V8 sum[2] = {}, a, b, c;
    int i = 0;
    for (; i + 16 <= n; i += 16)
        for (int k = 0; k < 2; ++k) {
            std::memcpy(&a, m + i + 8 * k, 64); std::memcpy(&b, y + i + 8 * k, 64); std::memcpy(&c, q + i + 8 * k, 64);
            b += a * qj;
            sum[k] += a * c;
            std::memcpy(y + i + 8 * k, &b, 64);
        }
    const V8 v = sum[0] + sum[1];
    double t = ((v[0] + v[4]) + (v[1] + v[5])) + ((v[2] + v[6]) + (v[3] + v[7]));
    for (; i < n; ++i) { y[i] += m[i] * qj; t += m[i] * q[i]; }
    dot += t;
}
/// t[j] = q_j / (r_ij^2 + 1/gam_ij^2)^(3/2) for all shells j, gam_ij^-1 = (gi + g_j) / 2 or its reciprocal: loops the compiler vectorises.
CURCUMA_SHELLPAIR_CLONES __attribute__((optimize("O3", "no-math-errno")))
void coulombRow(int n, const double* __restrict__ x, const double* __restrict__ y, const double* __restrict__ z, const double* __restrict__ q,
    const double* __restrict__ g, double xi, double yi, double zi, double gi, bool harmonic, double* __restrict__ t)
{
    if (harmonic)
        for (int j = 0; j < n; ++j) {
            const double dx = xi - x[j], dy = yi - y[j], dz = zi - z[j], inv = 0.5 * (gi + g[j]), a = dx*dx + dy*dy + dz*dz + inv*inv;
            t[j] = q[j] / (a * __builtin_sqrt(a));
        }
    else
        for (int j = 0; j < n; ++j) {
            const double dx = xi - x[j], dy = yi - y[j], dz = zi - z[j], inv = 2.0 / (gi + g[j]), a = dx*dx + dy*dy + dz*dz + inv*inv;
            t[j] = q[j] / (a * __builtin_sqrt(a));
        }
}
#else
bool available() { return false; }
void integrals(PairWork*, int, bool) {}
void moments(const KindPair&, double, const double*, double (*)[25], bool) {}
void contract(int, const double*, const double*, double*) {}
void sums(int, const double*, const double*, double*) {}
void contractFar(int, const double*, const double*, double*) {}
void sumsFar(int, const double*, const double*, double*) {}
void symmetricColumn(int n, const double* m, double qj, const double* q, double* y, double& dot) { for (int i = 0; i < n; ++i) { y[i] += m[i] * qj; dot += m[i] * q[i]; } }
void coulombRow(int, const double*, const double*, const double*, const double*, const double*, double, double, double, double, bool, double*) {}
#endif
}

namespace curcuma::xtb {

/// GFN1: the first shell of each angular momentum of an atom.
bool XTB::isValenceShell(int ish) const
{
    if (m_method != MethodType::GFN1) return false;
    for (int s = m_basis.ish_at[m_basis.sh2at[ish]]; s < ish; ++s)
        if (m_basis.ang_sh[s] == m_basis.ang_sh[ish]) return false;
    return true;
}

/// H0 scale of a pair of shells on different atoms, without self-energies and shell polynomials.
double XTB::h0ShellScale(int ish_a, int ish_b) const
{
    const int zi = m_basis.z[m_basis.sh2at[ish_a]], zj = m_basis.z[m_basis.sh2at[ish_b]];
    if (m_method == MethodType::GFN1) {
        const bool vi = isValenceShell(ish_a), vj = isValenceShell(ish_b);
        const double den = std::pow(pauling_en[zi-1] - pauling_en[zj-1], 2);
        if (vi && vj)
            return gfn1::kpair(zi, zj)
                 * gfn1::kshell(m_basis.ang_sh[ish_a], m_basis.ang_sh[ish_b])
                 * (1.0 + gfn1::enscale * den);
        if (vi && !vj)
            return 0.5 * (gfn1::kshell(m_basis.ang_sh[ish_a], m_basis.ang_sh[ish_a]) + gfn1::kdiff);
        if (!vi && vj)
            return 0.5 * (gfn1::kshell(m_basis.ang_sh[ish_b], m_basis.ang_sh[ish_b]) + gfn1::kdiff);
        return 1.0 * gfn1::kdiff;
    }
    const double zeta_a = m_basis.cgto[ish_a].slater_exp, zeta_b = m_basis.cgto[ish_b].slater_exp;
    const double den = std::pow(pauling_en[zi-1] - pauling_en[zj-1], 2);
    const double enp = 1.0 + gfn2::enscale * den;
    const double km  = gfn2::kpair(zi, zj)
                     * gfn2::kshell(m_basis.ang_sh[ish_a], m_basis.ang_sh[ish_b])
                     * enp;
    const double zij = std::pow(2.0 * std::sqrt(zeta_a * zeta_b)
                                 / (zeta_a + zeta_b), gfn2::wexp);
    return zij * km;
}

void XTB::shellKinds(const std::vector<CGTO::Shell>& shells, shellpair::Kinds& out) const
{
    const int nsh = m_basis.nsh;
    out.of.assign(nsh, -1);
    out.pairs.clear();
    std::vector<int> first;       // a shell of each kind
    std::vector<char> valence(nsh);
    for (int i = 0; i < nsh; ++i) valence[i] = isValenceShell(i);
    for (int i = 0; i < nsh; ++i) {
        const auto same = [&](int j) {
            return m_basis.z[m_basis.sh2at[i]] == m_basis.z[m_basis.sh2at[j]] && m_basis.ang_sh[i] == m_basis.ang_sh[j] && valence[i] == valence[j]
                && m_basis.cgto[i].slater_exp == m_basis.cgto[j].slater_exp && shells[i].nprim == shells[j].nprim
                && shells[i].alpha == shells[j].alpha && shells[i].coeff == shells[j].coeff;
        };
        std::size_t k = 0;
        while (k < first.size() && !same(first[k])) ++k;
        if (k == first.size()) first.push_back(i);
        out.of[i] = static_cast<int>(k);
    }
    out.n = static_cast<int>(first.size());
    for (const int a : first)
        for (const int b : first)
            out.pairs.push_back(shellpair::makeKindPair(m_basis.ang_sh[a], shells[a].alpha, shells[a].coeff, shells[a].nprim,
                m_basis.ang_sh[b], shells[b].alpha, shells[b].coeff, shells[b].nprim, h0ShellScale(a, b)));
}

/// S and H0 of a molecule; false = no kernel. Every unordered atom pair once, exactly symmetric.
bool XTB::overlapH0Blocks(const Vector& se, Matrix& S, Matrix& H0) const
{
    if (!shellpair::available() || m_fast_icut || m_pbc) return false;
    const int nsh = m_basis.nsh, nat = m_atomcount, nao = m_basis.nao;
    if (std::any_of(m_basis.ang_sh.begin(), m_basis.ang_sh.end(), [](int l) { return l > 2; })) return false;
    std::vector<CGTO::Shell> shells(nsh);
    for (int s = 0; s < nsh; ++s) shells[s] = as_cgto_shell(m_basis.cgto[s]);
    shellpair::Kinds kinds;
    shellKinds(shells, kinds);
    const int threads = effectiveIntraThreads(nsh);
    parallelStripes(threads, [&](int tid, int nth) {
        for (int s = tid; s < nsh; s += nth) {
            S.middleRows(m_basis.iao_sh[s], m_basis.nao_sh[s]).setZero();
            H0.middleRows(m_basis.iao_sh[s], m_basis.nao_sh[s]).setZero();
        }
    });
    const Matrix R = m_geometry * AA_TO_AU;
    double smallest = 1.0e30;
    for (const shellpair::KindPair& k : kinds.pairs) smallest = std::min(smallest, k.eta[0]);
    const double reach2 = shellpair::kMaxExponent / smallest;   // no pair of shells reaches further
    parallelStripes(threads, [&](int tid, int nth) {
        double out[10][25];
        for (int jat = tid; jat < nat; jat += nth)
            for (int iat = 0; iat <= jat; ++iat) {
                const double dR[3] = { R(jat, 0) - R(iat, 0), R(jat, 1) - R(iat, 1), R(jat, 2) - R(iat, 2) };
                const double r2 = dR[0] * dR[0] + dR[1] * dR[1] + dR[2] * dR[2];
                if (r2 > reach2) continue;
                const double rr = std::sqrt(std::sqrt(r2) / (atomic_rad_au(m_basis.z[iat]) + atomic_rad_au(m_basis.z[jat])));
                for (int a = m_basis.ish_at[iat]; a < m_basis.ish_at[iat] + m_basis.nsh_at[iat]; ++a)
                    for (int b = m_basis.ish_at[jat]; b < m_basis.ish_at[jat] + m_basis.nsh_at[jat]; ++b) {
                        const shellpair::KindPair& k = kinds.at(a, b);
                        if (k.eta[0] * r2 > shellpair::kMaxExponent) continue;
                        shellpair::moments(k, r2, dR, out, false);
                        double h = 0.5 * (se(a) + se(b));
                        if (iat != jat) h *= k.hs * (1.0 + m_h0.shpoly[a] * rr) * (1.0 + m_h0.shpoly[b] * rr);
                        const int na = m_basis.nao_sh[a], nb = m_basis.nao_sh[b];
                        for (int i = 0; i < na; ++i)
                            for (int j = 0; j < nb; ++j) {
                                const int mu = m_basis.iao_sh[a] + i, nu = m_basis.iao_sh[b] + j;
                                const double s = mu == nu ? 1.0 : out[0][shellpair::functionIndex(m_basis.ang_sh[a], i) + na * shellpair::functionIndex(m_basis.ang_sh[b], j)];
                                S(mu, nu) = S(nu, mu) = s;
                                H0(mu, nu) = H0(nu, mu) = h * s;
                            }
                    }
            }
    });
    (void)nao;
    return true;
}

/// A pair whose dipole and quadrupole integrals (atomic units, operators at atom B) are all below this keeps them in FP32: rounding below
/// kFarIntegral 2^-24. The overlap stays in FP64. CURCUMA_FAR_INTEGRAL: diagnostic, 0 = everything in FP64.
static const double kFarIntegral = [] { const char* e = std::getenv("CURCUMA_FAR_INTEGRAL"); return e ? std::atof(e) : 1.0e-2; }();

/// Integrals and H0 of a geometry as blocks of atom pairs, S as a dense matrix too (for the eigensolver). false = not possible, S unchanged.
bool XTB::buildPairBlocks(const Vector& se, Matrix& S)
{
    m_pair_blocks.valid = m_s_pairs = false;
    m_pair_blocks.fock = nullptr;
    if (!shellpair::available() || m_fast_icut || m_gpu_scf) return false;
    if (spinPolActive() && (!splitEigensolveAllowed() || m_pseudo_cpu || std::min(m_nalpha, m_nbeta) < 1.0)) return false;   // no solveSpinPairs()
    const int nsh = m_basis.nsh, nat = m_atomcount;
    if (std::any_of(m_basis.ang_sh.begin(), m_basis.ang_sh.end(), [](int l) { return l > 2; })) return false;
    std::vector<CGTO::Shell> shells(nsh);
    for (int s = 0; s < nsh; ++s) shells[s] = as_cgto_shell(m_basis.cgto[s]);
    PairBlocks& B = m_pair_blocks;
    B.kinds = std::make_shared<shellpair::Kinds>();
    shellpair::Kinds& kinds = *B.kinds;
    shellKinds(shells, kinds);
    B.integrals = m_method == MethodType::GFN2;
    B.cell = m_pbc;
    const PBCUtils::LatticeImageList images = B.cell ? PBCUtils::makeLatticeImageList(m_cell_bohr, pbcIntegralCutoffBohr()) : PBCUtils::LatticeImageList {};
    const int threads = effectiveIntraThreads(nsh);
    B.geometry = m_geometry * AA_TO_AU;
    B.first_ao.assign(nat, 0);
    B.n_ao.assign(nat, 0);
    for (int i = 0; i < nat; ++i) {
        B.first_ao[i] = m_basis.iao_sh[m_basis.ish_at[i]];
        for (int s = m_basis.ish_at[i]; s < m_basis.ish_at[i] + m_basis.nsh_at[i]; ++s) B.n_ao[i] += m_basis.nao_sh[s];
    }
    B.columns.resize(nat);
    std::atomic<bool> finite { true };
    const Matrix& R = B.geometry;
    parallelStripes(threads, [&](int tid, int nth) {
        double out[10][25];
        for (int jat = tid; jat < nat; jat += nth) {
            if (B.cell) {
                if (!pairBlockColumnCell(jat, se, images)) finite = false;
                continue;
            }
            PairBlocks::Column& col = B.columns[jat];
            const int nb = B.n_ao[jat];
            col.atom.clear();
            std::size_t len = 0;
            for (int iat = 0; iat <= jat; ++iat) {
                const double r2 = (R.row(jat) - R.row(iat)).squaredNorm();
                double eta = 1.0e30;
                for (int a = m_basis.ish_at[iat]; a < m_basis.ish_at[iat] + m_basis.nsh_at[iat]; ++a)
                    for (int b = m_basis.ish_at[jat]; b < m_basis.ish_at[jat] + m_basis.nsh_at[jat]; ++b) eta = std::min(eta, kinds.at(a, b).eta[0]);
                if (eta * r2 > shellpair::kMaxExponent) continue;
                col.atom.push_back(iat);
                len += static_cast<std::size_t>(B.n_ao[iat]) * nb;
            }
            const std::size_t elements = len;
            for (auto* v : { &col.h, &col.f, &col.p, &col.w }) if (v->size() < len) v->resize(len + len / 8);
            if (!B.integrals) {
                if (col.s.size() < len) col.s.resize(len + len / 8);
            } else if (col.data.size() < 10 * len) col.data.resize(10 * (len + len / 8));
            double *block = B.integrals ? col.data.data() : col.s.data(), *h0 = col.h.data();
            col.far.assign(col.atom.size(), 0);
            unsigned char* far = col.far.data();
            for (const int iat : col.atom) {
                const int na = B.n_ao[iat], ne = na * nb;
                const double dR[3] = { R(jat, 0) - R(iat, 0), R(jat, 1) - R(iat, 1), R(jat, 2) - R(iat, 2) };
                const double r2 = dR[0] * dR[0] + dR[1] * dR[1] + dR[2] * dR[2];
                const double rr = std::sqrt(std::sqrt(r2) / (atomic_rad_au(m_basis.z[iat]) + atomic_rad_au(m_basis.z[jat])));
                for (int a = m_basis.ish_at[iat]; a < m_basis.ish_at[iat] + m_basis.nsh_at[iat]; ++a)
                    for (int b = m_basis.ish_at[jat]; b < m_basis.ish_at[jat] + m_basis.nsh_at[jat]; ++b) {
                        const shellpair::KindPair& kind = kinds.at(a, b);
                        shellpair::moments(kind, r2, dR, out, B.integrals);
                        double h = 0.5 * (se(a) + se(b));
                        if (iat != jat) h *= kind.hs * (1.0 + m_h0.shpoly[a] * rr) * (1.0 + m_h0.shpoly[b] * rr);
                        const int nsa = m_basis.nao_sh[a], nsb = m_basis.nao_sh[b];
                        const int i0 = m_basis.iao_sh[a] - B.first_ao[iat], j0 = m_basis.iao_sh[b] - B.first_ao[jat];
                        for (int i = 0; i < nsa; ++i)
                            for (int j = 0; j < nsb; ++j) {
                                const int from = shellpair::functionIndex(m_basis.ang_sh[a], i) + nsa * shellpair::functionIndex(m_basis.ang_sh[b], j);
                                const int to = (i0 + i) * nb + j0 + j;
                                block[to] = iat == jat && a == b && i == j ? 1.0 : out[0][from];
                                h0[to] = h * block[to];
                                if (!B.integrals) continue;
                                const double tr = 0.5 * (out[4][from] + out[6][from] + out[9][from]);
                                for (int k = 1; k < 4; ++k) block[k * ne + to] = out[k][from];
                                for (int k = 4; k < 10; ++k) block[k * ne + to] = 1.5 * out[k][from] - (k == 4 || k == 6 || k == 9 ? tr : 0.0);
                            }
                    }
                if (B.integrals) {
                    double largest = 0.0;
                    for (int e = ne; e < 10 * ne; ++e) largest = std::max(largest, std::abs(block[e]));
                    *far = largest < kFarIntegral;
                    if (*far) {   // in place: the FP32 value k is written behind the FP64 value k, which has been read
                        float* rest = reinterpret_cast<float*>(block + ne);
                        for (int e = 0; e < 9 * ne; ++e) {
                            double x;
                            std::memcpy(&x, block + ne + e, sizeof(x));
                            const float y = static_cast<float>(x);
                            std::memcpy(rest + e, &y, sizeof(y));
                        }
                    }
                }
                block += B.integrals ? PairBlocks::blockLength(ne, *far) : ne;
                ++far;
                h0 += ne;
            }
            if (!Eigen::Map<const Eigen::VectorXd>(col.h.data(), elements).allFinite()) finite = false;   // H0 = S x factor: S as well
        }
    });
    if (!finite) return false;   // the caller makes dense matrices and finds the reason
    B.valid = true;
    m_s_pairs = m_local_wanted > 0.0 && !B.cell;   // nobody reads m_S while localDensityStep() makes the density
    if (m_s_pairs) { S.resize(0, 0); m_S_space.resize(0, 0); return true; }
    S = std::move(m_S_space);
    S.resize(m_basis.nao, m_basis.nao);
    parallelStripes(threads, [&](int tid, int nth) { for (int mu = tid; mu < m_basis.nao; mu += nth) S.row(mu).setZero(); });
    scatterPairBlocks(B.integrals ? &PairBlocks::Column::data : &PairBlocks::Column::s, B.integrals, S);
    B.valid = true;
    return true;
}

/// Column jat of the blocks with a cell: image sums as in getHamiltonianH0Periodic() and setupMultipolePeriodic() (same images, same
/// cutoff), primitives below exp(-kMaxExponent) left out. false: not finite. Claude Generated (Dec 2026).
bool XTB::pairBlockColumnCell(int jat, const Vector& se, const PBCUtils::LatticeImageList& images)
{
    PairBlocks& B = m_pair_blocks;
    const Matrix& R = B.geometry;
    const shellpair::Kinds& kinds = *B.kinds;
    PairBlocks::Column& col = B.columns[jat];
    const int nb = B.n_ao[jat];
    col.atom.clear(); col.image.clear(); col.n_image.clear();
    std::size_t len = 0;
    const double xj[3] = { R(jat, 0), R(jat, 1), R(jat, 2) };
    const auto shells_of = [&](int at, auto&& f) { for (int s = m_basis.ish_at[at]; s < m_basis.ish_at[at] + m_basis.nsh_at[at]; ++s) f(s); };
    for (int iat = 0; iat <= jat; ++iat) {
        double eta = 1.0e30;
        shells_of(iat, [&](int a) { shells_of(jat, [&](int b) { eta = std::min(eta, kinds.at(a, b).eta[0]); }); });
        const double xi[3] = { R(iat, 0), R(iat, 1), R(iat, 2) };
        int n = 0;
        PBCUtils::forEachImage(images, xi, xj, iat == jat, [&](double dx, double dy, double dz, double r2) {
            if (eta * r2 > shellpair::kMaxExponent) return;
            col.image.insert(col.image.end(), { -dx, -dy, -dz });
            ++n;
        });
        if (n == 0 && iat != jat) continue;
        col.atom.push_back(iat);
        col.n_image.push_back(n);
        len += static_cast<std::size_t>(B.n_ao[iat]) * nb;
    }
    for (auto* v : { &col.h, &col.f, &col.p, &col.w }) if (v->size() < len) v->resize(len + len / 8);
    std::vector<double>& S = B.integrals ? col.data : col.s;
    const std::size_t want = B.integrals ? 10 * len : len;
    if (S.size() < want) S.resize(want + want / 8);
    std::fill_n(S.data(), want, 0.0);
    std::fill_n(col.h.data(), len, 0.0);
    if (B.integrals) {
        if (col.other.size() < PairBlocks::kPad + 9 * len) col.other.resize(PairBlocks::kPad + 9 * (len + len / 8));
        std::fill_n(col.other.data(), PairBlocks::kPad + 9 * len, 0.0);
    }
    col.far.assign(col.atom.size(), 0);
    double out[10][25];
    double *block = S.data(), *other = B.integrals ? col.other.data() + PairBlocks::kPad : nullptr, *h0 = col.h.data();
    const double* image = col.image.data();
    for (std::size_t at = 0; at < col.atom.size(); ++at) {
        const int iat = col.atom[at], ne = B.n_ao[iat] * nb;
        const double rad = atomic_rad_au(m_basis.z[iat]) + atomic_rad_au(m_basis.z[jat]);
        const auto add = [&](const double* dR, bool onsite) {
            const double r2 = dR[0] * dR[0] + dR[1] * dR[1] + dR[2] * dR[2], rr = std::sqrt(std::sqrt(r2) / rad), x = dR[0], y = dR[1], z = dR[2];
            shells_of(iat, [&](int a) { shells_of(jat, [&](int b) {
                const shellpair::KindPair& kind = kinds.at(a, b);
                if (kind.eta[0] * r2 > shellpair::kMaxExponent) return;
                shellpair::moments(kind, r2, dR, out, B.integrals);
                double h = 0.5 * (se(a) + se(b));
                if (!onsite) h *= kind.hs * (1.0 + m_h0.shpoly[a] * rr) * (1.0 + m_h0.shpoly[b] * rr);
                const int nsa = m_basis.nao_sh[a], nsb = m_basis.nao_sh[b];
                const int i0 = m_basis.iao_sh[a] - B.first_ao[iat], j0 = m_basis.iao_sh[b] - B.first_ao[jat];
                for (int i = 0; i < nsa; ++i)
                    for (int j = 0; j < nsb; ++j) {
                        const int from = shellpair::functionIndex(m_basis.ang_sh[a], i) + nsa * shellpair::functionIndex(m_basis.ang_sh[b], j);
                        const int to = (i0 + i) * nb + j0 + j;
                        const double s = onsite && a == b && i == j ? 1.0 : out[0][from];
                        block[to] += s;
                        h0[to] += h * s;
                        if (!B.integrals) continue;
                        const double n = out[0][from], dx = out[1][from], dy = out[2][from], dz = out[3][from];
                        for (int k = 1; k < 10; ++k) block[k * ne + to] += out[k][from];
                        const double shifted[9] = { dx + x * n, dy + y * n, dz + z * n,
                            out[4][from] + 2.0 * x * dx + x * x * n, out[5][from] + x * dy + y * dx + x * y * n, out[6][from] + 2.0 * y * dy + y * y * n,
                            out[7][from] + x * dz + z * dx + x * z * n, out[8][from] + y * dz + z * dy + y * z * n, out[9][from] + 2.0 * z * dz + z * z * n };
                        for (int k = 0; k < 9; ++k) other[k * ne + to] += shifted[k];
                    }
            }); });
        };
        if (iat == jat) {
            const double none[3] = { 0.0, 0.0, 0.0 };
            add(none, true);
        }
        for (int n = 0; n < col.n_image[at]; ++n, image += 3) add(image, false);
        if (B.integrals)
            for (double* q : { block + 4 * ne, other + 3 * ne })   // traceless
                for (int e = 0; e < ne; ++e) {
                    const double tr = 0.5 * (q[e] + q[2 * ne + e] + q[5 * ne + e]);
                    for (int k = 0; k < 6; ++k) q[k * ne + e] = 1.5 * q[k * ne + e] - (k == 0 || k == 2 || k == 5 ? tr : 0.0);
                }
        block += B.integrals ? 10 * ne : ne;
        if (other) other += 9 * ne;
        h0 += ne;
    }
    return Eigen::Map<const Eigen::VectorXd>(col.h.data(), len).allFinite();
}

namespace {
/// 1.5 q - 0.5 tr(q) on the diagonal, order xx, xy, yy, xz, yz, zz
inline void traceless(const double* q, double* u)
{
    const double t = 0.5 * (q[0] + q[2] + q[5]);
    for (int k = 0; k < 6; ++k) u[k] = 1.5 * q[k];
    u[0] -= t; u[2] -= t; u[5] -= t;
}
}

void XTB::gatherPairBlocks(const Matrix& M, std::vector<double> PairBlocks::Column::*to)
{
    PairBlocks& B = m_pair_blocks;
    parallelStripes(effectiveIntraThreads(m_basis.nao), [&](int tid, int nth) {
        for (int jat = tid; jat < m_atomcount; jat += nth) {
            double* x = (B.columns[jat].*to).data();
            for (const int iat : B.columns[jat].atom)
                for (int mu = B.first_ao[iat]; mu < B.first_ao[iat] + B.n_ao[iat]; ++mu, x += B.n_ao[jat])
                    std::copy_n(&M(mu, B.first_ao[jat]), B.n_ao[jat], x);
        }
    });
}

/// H0 - F of every pair from the potentials, see the head of this file: out(iat, jat, first element of the pair in the column, block).
template <class Out> void XTB::potentialOfPairBlocks(const Eigen::VectorXd& v_ao, const Potential& pot, Out&& out) const
{
    const PairBlocks& B = m_pair_blocks;
    const Matrix& R = B.geometry;
    parallelStripes(effectiveIntraThreads(m_basis.nao), [&](int tid, int nth) {
        double f[256] = {};
        for (int jat = tid; jat < m_atomcount; jat += nth) {
            const PairBlocks::Column& col = B.columns[jat];
            const double* block = B.integrals ? col.data.data() : col.s.data();
            const int nb = B.n_ao[jat], nu0 = B.first_ao[jat];
            std::size_t first = 0;
            const unsigned char* far = col.far.data();
            const double* other = col.other.data() + (B.cell && B.integrals ? PairBlocks::kPad : 0);
            for (const int iat : col.atom) {
                const int na = B.n_ao[iat], mu0 = B.first_ao[iat], ne = na * nb;
                if (B.integrals && B.cell) {
                    double w[10] = {}, g[256];   // w[0] = 0: the overlap comes with v_ao, and other has none
                    for (int k = 0; k < 3; ++k) w[1 + k] = pot.v_dp(k, jat);
                    for (int k = 0; k < 6; ++k) w[4 + k] = pot.v_qp(k, jat);
                    shellpair::contract(ne, w, block, f);
                    for (int k = 0; k < 3; ++k) w[1 + k] = pot.v_dp(k, iat);
                    for (int k = 0; k < 6; ++k) w[4 + k] = pot.v_qp(k, iat);
                    shellpair::contract(ne, w, other - ne, g);
                    other += 9 * ne;
                    for (int a = 0; a < na; ++a)
                        for (int b = 0; b < nb; ++b) f[a * nb + b] = 0.5 * (f[a * nb + b] + g[a * nb + b] + block[a * nb + b] * (v_ao(mu0 + a) + v_ao(nu0 + b)));
                } else if (B.integrals) {
                    const double *di = &pot.v_dp(0, iat), *qi = &pot.v_qp(0, iat), *dj = &pot.v_dp(0, jat), *qj = &pot.v_qp(0, jat);
                    const double x = R(jat, 0) - R(iat, 0), y = R(jat, 1) - R(iat, 1), z = R(jat, 2) - R(iat, 2);
                    double u[6], w[10];
                    traceless(qi, u);
                    const double ux = 2.0 * u[0] * x + u[1] * y + u[3] * z, uy = u[1] * x + 2.0 * u[2] * y + u[4] * z, uz = u[3] * x + u[4] * y + 2.0 * u[5] * z;
                    w[0] = x * di[0] + y * di[1] + z * di[2] + 0.5 * (x * ux + y * uy + z * uz);
                    w[1] = di[0] + dj[0] + ux; w[2] = di[1] + dj[1] + uy; w[3] = di[2] + dj[2] + uz;
                    for (int k = 0; k < 6; ++k) w[4 + k] = qi[k] + qj[k];
                    if (*far) shellpair::contractFar(ne, w, block, f); else shellpair::contract(ne, w, block, f);
                    for (int a = 0; a < na; ++a)
                        for (int b = 0; b < nb; ++b) f[a * nb + b] = 0.5 * (f[a * nb + b] + block[a * nb + b] * (v_ao(mu0 + a) + v_ao(nu0 + b)));
                } else
                    for (int a = 0; a < na; ++a)
                        for (int b = 0; b < nb; ++b) f[a * nb + b] = 0.5 * block[a * nb + b] * (v_ao(mu0 + a) + v_ao(nu0 + b));
                out(iat, jat, first, f);
                block += B.integrals ? PairBlocks::blockLength(ne, *far) : ne;
                ++far;
                first += ne;
            }
        }
    });
}

/// F = H0 + potentials as a dense matrix, any H0 with the zeros of the overlap. F is zero outside the pairs: the zeros are written once per
/// geometry. F: storage of an earlier matrix, as new pages and full copies cost more than the blocks.
Matrix XTB::fockFromPairBlocks(const Matrix& H0, const Eigen::VectorXd& v_ao, const Potential& pot, Matrix F) const
{
    const PairBlocks& B = m_pair_blocks;
    const int nao = m_basis.nao;
    if (F.rows() != nao || F.cols() != nao || F.data() != B.fock) {
        F.resize(nao, nao);
        parallelStripes(effectiveIntraThreads(nao), [&](int tid, int nth) {
            for (int mu = tid; mu < nao; mu += nth) F.row(mu).setZero();
        });
        B.fock = F.data();
    }
    potentialOfPairBlocks(v_ao, pot, [&](int iat, int jat, std::size_t, const double* f) {
        for (int mu = B.first_ao[iat]; mu < B.first_ao[iat] + B.n_ao[iat]; ++mu)
            for (int nu = B.first_ao[jat]; nu < B.first_ao[jat] + B.n_ao[jat]; ++nu) {
                const double v = H0(mu, nu) - *f++;
                F(mu, nu) = v;
                if (iat != jat) F(nu, mu) = v;
            }
    });
    return F;
}

void XTB::pairFock()
{
    PairBlocks& B = m_pair_blocks;
    Eigen::VectorXd v_ao(m_basis.nao);
    for (int ao = 0; ao < m_basis.nao; ++ao) v_ao(ao) = m_pot.v_sh(m_basis.ao2sh[ao]) + m_pot.v_at(m_basis.ao2at[ao]);
    potentialOfPairBlocks(v_ao, m_pot, [&](int iat, int jat, std::size_t first, const double* v) {
        double* f = B.columns[jat].f.data() + first;
        const double* h = B.columns[jat].h.data() + first;
        for (int e = 0; e < B.n_ao[iat] * B.n_ao[jat]; ++e) f[e] = h[e] - v[e];
    });
    m_F.resize(0, 0);
    m_fock_pairs = true;
}

/// M(mu, nu) = M(nu, mu) = elements of the blocks; integrals: from is Column::data, its S.
void XTB::scatterPairBlocks(std::vector<double> PairBlocks::Column::*from, bool integrals, Matrix& M) const
{
    const PairBlocks& B = m_pair_blocks;
    parallelStripes(effectiveIntraThreads(m_basis.nao), [&](int tid, int nth) {
        for (int jat = tid; jat < m_atomcount; jat += nth) {
            const double* x = (B.columns[jat].*from).data();
            const unsigned char* far = B.columns[jat].far.data();
            for (const int iat : B.columns[jat].atom) {
                const int na = B.n_ao[iat], nb = B.n_ao[jat], mu0 = B.first_ao[iat], nu0 = B.first_ao[jat];
                for (int a = 0; a < na; ++a)
                    for (int b = 0; b < nb; ++b) {
                        M(mu0 + a, nu0 + b) = x[a * nb + b];
                        if (iat != jat) M(nu0 + b, mu0 + a) = x[a * nb + b];
                    }
                x += integrals ? PairBlocks::blockLength(na * nb, *far) : na * nb;
                ++far;
            }
        }
    });
}

void XTB::completeFock()
{
    if (!m_fock_pairs) return;
    m_fock_pairs = false;
    m_F = Matrix::Zero(m_basis.nao, m_basis.nao);
    scatterPairBlocks(&PairBlocks::Column::f, false, m_F);
}

void XTB::completeOverlap()
{
    if (!m_s_pairs) return;
    m_s_pairs = false;
    m_S = Matrix::Zero(m_basis.nao, m_basis.nao);
    scatterPairBlocks(m_pair_blocks.integrals ? &PairBlocks::Column::data : &PairBlocks::Column::s, m_pair_blocks.integrals, m_S);
}

void XTB::completeH0()
{
    completeOverlap();
    if (!m_h0_pairs) return;
    m_h0_pairs = false;
    m_H0 = Matrix::Zero(m_basis.nao, m_basis.nao);
    scatterPairBlocks(&PairBlocks::Column::h, false, m_H0);
}

/// Tr(P H0), sums per atom added in the order of the atoms (independent of the thread count). After populationsFromPairBlocks().
double XTB::bandEnergyFromPairBlocks() const
{
    const PairBlocks& B = m_pair_blocks;
    const int nat = m_atomcount;
    Eigen::VectorXd e(nat);
    parallelStripes(effectiveIntraThreads(m_basis.nao), [&](int tid, int nth) {
        for (int jat = tid; jat < nat; jat += nth) {
            const PairBlocks::Column& col = B.columns[jat];
            const double *p = col.p.data(), *h = col.h.data();
            double off = 0.0, on = 0.0;
            for (const int iat : col.atom) {
                double& sum = iat == jat ? on : off;
                for (int k = 0; k < B.n_ao[iat] * B.n_ao[jat]; ++k) sum += *p++ * *h++;
            }
            e(jat) = on + 2.0 * off;
        }
    });
    return e.sum();
}

/// Shell populations and atomic moments (tblite convention, negative as valence deviations) of the density: Column::p, or m_wfn.P if it is made.
void XTB::populationsFromPairBlocks(Vector& n_sh)
{
    if (!m_density_pairs) gatherPairBlocks(m_wfn.P, &PairBlocks::Column::p);
    const PairBlocks& B = m_pair_blocks;
    const int nat = m_atomcount, nao = m_basis.nao, threads = effectiveIntraThreads(nao);
    const Matrix& R = B.geometry;
    struct Part { Eigen::VectorXd n; Eigen::MatrixXd d, q; };
    std::vector<Part> parts(threads);
    parallelStripes(threads, [&](int tid, int nth) {
        Part& t = parts[tid];
        t.n = Eigen::VectorXd::Zero(nao);
        if (!B.integrals) {
            for (int jat = tid; jat < nat; jat += nth) {
                const double *p = B.columns[jat].p.data(), *S = B.columns[jat].s.data();
                for (const int iat : B.columns[jat].atom)
                    for (int mu = B.first_ao[iat]; mu < B.first_ao[iat] + B.n_ao[iat]; ++mu)
                        for (int nu = B.first_ao[jat]; nu < B.first_ao[jat] + B.n_ao[jat]; ++nu) {
                            const double ps = *p++ * *S++;
                            t.n(mu) += ps;
                            if (iat != jat) t.n(nu) += ps;
                        }
            }
            return;
        }
        t.d = Eigen::MatrixXd::Zero(3, nat);
        t.q = Eigen::MatrixXd::Zero(6, nat);
        double s[10];
        for (int jat = tid; jat < nat; jat += nth) {
            const PairBlocks::Column& col = B.columns[jat];
            const double *block = col.data.data(), *p = col.p.data(), *other = col.other.data() + (B.cell ? PairBlocks::kPad : 0);
            const unsigned char* far = col.far.data();
            const int nb = B.n_ao[jat], nu0 = B.first_ao[jat];
            for (const int iat : col.atom) {
                const int na = B.n_ao[iat], mu0 = B.first_ao[iat], ne = na * nb;
                s[0] = 0.0;
                for (int a = 0; a < na; ++a) {
                    for (int b = 0; b < nb; ++b) {
                        const double ps = p[a * nb + b] * block[a * nb + b];
                        s[0] += ps;
                        t.n(mu0 + a) += ps;
                        if (iat != jat) t.n(nu0 + b) += ps;
                    }
                }
                if (*far) shellpair::sumsFar(ne, p, block, s); else shellpair::sums(ne, p, block, s);
                for (int k = 0; k < 3; ++k) t.d(k, jat) -= s[1 + k];
                for (int k = 0; k < 6; ++k) t.q(k, jat) -= s[4 + k];
                if (B.cell) {
                    if (iat != jat) {
                        shellpair::sums(ne, p, other - ne, s);
                        for (int k = 0; k < 3; ++k) t.d(k, iat) -= s[1 + k];
                        for (int k = 0; k < 6; ++k) t.q(k, iat) -= s[4 + k];
                    }
                    other += 9 * ne;
                } else if (iat != jat) {
                    const double x = R(jat, 0) - R(iat, 0), y = R(jat, 1) - R(iat, 1), z = R(jat, 2) - R(iat, 2);
                    const double dx = s[1], dy = s[2], dz = s[3], n = s[0];
                    const double raw[6] = { 2.0 * x * dx + x * x * n, x * dy + y * dx + x * y * n, 2.0 * y * dy + y * y * n,
                        x * dz + z * dx + x * z * n, y * dz + z * dy + y * z * n, 2.0 * z * dz + z * z * n };
                    double shift[6];
                    traceless(raw, shift);
                    t.d(0, iat) -= dx + x * n; t.d(1, iat) -= dy + y * n; t.d(2, iat) -= dz + z * n;
                    for (int k = 0; k < 6; ++k) t.q(k, iat) -= s[4 + k] + shift[k];
                }
                block += PairBlocks::blockLength(ne, *far);
                ++far;
                p += ne;
            }
        }
    });
    for (int t = 1; t < threads; ++t) {
        if (parts[t].n.size() == 0) continue;
        parts[0].n += parts[t].n;
        if (!B.integrals) continue;
        parts[0].d += parts[t].d;
        parts[0].q += parts[t].q;
    }
    n_sh = Vector::Zero(m_basis.nsh);
    for (int mu = 0; mu < nao; ++mu) n_sh(m_basis.ao2sh[mu]) += parts[0].n(mu);
    if (!B.integrals) return;
    m_wfn.dp_at = std::move(parts[0].d);
    m_wfn.qp_at = std::move(parts[0].q);
}

/// Gradient of H0, of the overlap (Pulay) and of the integrals in the multipole energy, and dE/dCN of H0, from the blocks of P (Column::p) and
/// W (Column::w). Formulas: head of xtb_gradient_shellpair.h.
void XTB::addPairBlockGradient(const Vector& se, bool mp_grad, Vector& dEdcn)
{
    const PairBlocks& B = m_pair_blocks;
    const Matrix& R = B.geometry;
    const int nat = m_atomcount, threads = effectiveIntraThreads(nat);
    std::vector<Matrix> grad_parts(threads, Matrix::Zero(nat, 3));
    std::vector<Vector> dEdcn_parts(threads, Vector::Zero(nat));
    parallelStripes(threads, [&](int tid, int nth) {
        Matrix& grad = grad_parts[tid];
        Vector& dcn = dEdcn_parts[tid];
        shellpair::PairWork work[16];
        double sum_ps[16], shp[16];   // sum P S, factor of the shell polynomials
        for (int jat = tid; jat < nat; jat += nth) {
            const PairBlocks::Column& col = B.columns[jat];
            const int nb = B.n_ao[jat];
            const unsigned char* far = col.far.data();
            const double *P = col.p.data(), *W = col.w.data(), *H = col.h.data(), *S = B.integrals ? col.data.data() : col.s.data();
            for (const int iat : col.atom) {
                const int ne = B.n_ao[iat] * nb;
                const double *p = P, *w = W, *h = H, *s = S;
                P += ne; W += ne; H += ne;
                S += B.integrals ? PairBlocks::blockLength(ne, *far) : ne;
                ++far;
                if (iat == jat) {   // H0 on the diagonal is the self-energy
                    for (int ish = m_basis.ish_at[iat]; ish < m_basis.ish_at[iat] + m_basis.nsh_at[iat]; ++ish)
                        for (int a = m_basis.iao_sh[ish] - B.first_ao[iat], end = a + m_basis.nao_sh[ish]; a < end; ++a) dcn(iat) -= m_h0.kcn[ish] * p[a * nb + a];
                    continue;
                }
                const double dR[3] = { R(jat, 0) - R(iat, 0), R(jat, 1) - R(iat, 1), R(jat, 2) - R(iat, 2) };
                const double r2 = dR[0] * dR[0] + dR[1] * dR[1] + dR[2] * dR[2];
                if (r2 < 1.0e-12) continue;
                const double rr = std::sqrt(std::sqrt(r2) / (atomic_rad_au(m_basis.z[iat]) + atomic_rad_au(m_basis.z[jat])));
                int n = 0;
                for (int sa = m_basis.ish_at[iat]; sa < m_basis.ish_at[iat] + m_basis.nsh_at[iat]; ++sa)
                    for (int sb = m_basis.ish_at[jat]; sb < m_basis.ish_at[jat] + m_basis.nsh_at[jat]; ++sb) {
                        const shellpair::KindPair& kp = B.kinds->at(sa, sb);
                        if (kp.eta[0] * r2 > shellpair::kMaxExponent) continue;   // S < 1e-19
                        const int na = m_basis.nao_sh[sa], mb = m_basis.nao_sh[sb];
                        const int from = (m_basis.iao_sh[sa] - B.first_ao[iat]) * nb + m_basis.iao_sh[sb] - B.first_ao[jat];
                        const double pi_a = 1.0 + m_h0.shpoly[sa] * rr, pi_b = 1.0 + m_h0.shpoly[sb] * rr;
                        const double h_factor = kp.hs * pi_a * pi_b, h_av = 0.5 * (se(sa) + se(sb)) * h_factor;
                        const double v_ab = m_pot.v_sh(sa) + m_pot.v_at(iat) + m_pot.v_sh(sb) + m_pot.v_at(jat);
                        shellpair::PairWork& sw = work[n];
                        double ps = 0.0, ph = 0.0;
                        for (int i = 0; i < na; ++i)
                            for (int j = 0; j < mb; ++j) {
                                const int e = from + i * nb + j;
                                const int at = shellpair::functionIndex(m_basis.ang_sh[sa], i) + na * shellpair::functionIndex(m_basis.ang_sh[sb], j);
                                ps += p[e] * s[e];
                                ph += p[e] * h[e];
                                sw.w[at] = m_sval_h0_only ? 2.0 * p[e] * h_av : p[e] * (2.0 * h_av - v_ab) - 2.0 * w[e];
                                sw.p[at] = -p[e];
                            }
                        sw.k = &kp;
                        sw.r2 = r2;
                        std::copy(dR, dR + 3, sw.dR);
                        sum_ps[n] = ps;
                        shp[n++] = -2.0 * ph * (m_h0.shpoly[sa] / pi_a + m_h0.shpoly[sb] / pi_b) * rr / (2.0 * r2);
                        dcn(iat) -= m_h0.kcn[sa] * h_factor * ps;
                        dcn(jat) -= m_h0.kcn[sb] * h_factor * ps;
                    }
                if (n == 0) continue;
                double G[3];
                shellPairGradient(work, n, sum_ps, shp, iat, jat, mp_grad, G);
                for (int k = 0; k < 3; ++k) { grad(iat, k) += G[k]; grad(jat, k) -= G[k]; }
            }
        }
    });
    for (int t = 0; t < threads; ++t) {
        m_gradient += grad_parts[t];
        dEdcn += dEdcn_parts[t];
    }
}

/// addPairBlockGradient() with a cell, every image of a pair on its own; an image of the atom itself counts half, gives no force, but dE/dCN
/// and the virial -G (x) (A - B). The on-site dE/dCN is not included. Claude Generated (Dec 2026).
void XTB::addPairBlockGradientCell(const Vector& se, bool mp_grad, Vector& dEdcn, Eigen::Matrix3d* virial)
{
    const PairBlocks& B = m_pair_blocks;
    const int nat = m_atomcount, threads = effectiveIntraThreads(nat);
    struct Part { Matrix g; Vector dcn; Eigen::Matrix3d v = Eigen::Matrix3d::Zero(); };
    std::vector<Part> parts(threads);
    parallelStripes(threads, [&](int tid, int nth) {
        Part t;
        t.g = Matrix::Zero(nat, 3);
        t.dcn = Vector::Zero(nat);
        shellpair::PairWork work[16];
        double sum_ps[16], shp[16], out[10][25];
        for (int jat = tid; jat < nat; jat += nth) {
            const PairBlocks::Column& col = B.columns[jat];
            const int nb = B.n_ao[jat];
            const double *p = col.p.data(), *w = col.w.data(), *dR = col.image.data();
            for (std::size_t at = 0; at < col.atom.size(); ++at) {
                const int iat = col.atom[at];
                const double weight = iat == jat ? 0.5 : 1.0;
                for (int image = 0; image < col.n_image[at]; ++image, dR += 3) {
                    const double r2 = dR[0] * dR[0] + dR[1] * dR[1] + dR[2] * dR[2];
                    const double rr = std::sqrt(std::sqrt(r2) / (atomic_rad_au(m_basis.z[iat]) + atomic_rad_au(m_basis.z[jat])));
                    int n = 0;
                    for (int sa = m_basis.ish_at[iat]; sa < m_basis.ish_at[iat] + m_basis.nsh_at[iat]; ++sa)
                        for (int sb = m_basis.ish_at[jat]; sb < m_basis.ish_at[jat] + m_basis.nsh_at[jat]; ++sb) {
                            const shellpair::KindPair& kp = B.kinds->at(sa, sb);
                            if (kp.eta[0] * r2 > shellpair::kMaxExponent) continue;
                            const int na = m_basis.nao_sh[sa], mb = m_basis.nao_sh[sb];
                            const int from = (m_basis.iao_sh[sa] - B.first_ao[iat]) * nb + m_basis.iao_sh[sb] - B.first_ao[jat];
                            const double pi_a = 1.0 + m_h0.shpoly[sa] * rr, pi_b = 1.0 + m_h0.shpoly[sb] * rr;
                            const double h_factor = kp.hs * pi_a * pi_b, h_av = 0.5 * (se(sa) + se(sb)) * h_factor;
                            const double v_ab = m_pot.v_sh(sa) + m_pot.v_at(iat) + m_pot.v_sh(sb) + m_pot.v_at(jat);
                            shellpair::moments(kp, r2, dR, out, false);   // the overlap of this image, the blocks hold sums
                            shellpair::PairWork& sw = work[n];
                            double ps = 0.0;
                            for (int i = 0; i < na; ++i)
                                for (int j = 0; j < mb; ++j) {
                                    const int e = from + i * nb + j;
                                    const int k = shellpair::functionIndex(m_basis.ang_sh[sa], i) + na * shellpair::functionIndex(m_basis.ang_sh[sb], j);
                                    ps += p[e] * out[0][k];
                                    sw.w[k] = p[e] * (2.0 * h_av - v_ab) - 2.0 * w[e];
                                    sw.p[k] = -p[e];
                                }
                            sw.k = &kp;
                            sw.r2 = r2;
                            std::copy(dR, dR + 3, sw.dR);
                            sum_ps[n] = ps;
                            shp[n++] = -2.0 * h_av * ps * (m_h0.shpoly[sa] / pi_a + m_h0.shpoly[sb] / pi_b) * rr / (2.0 * r2);
                            t.dcn(iat) -= weight * m_h0.kcn[sa] * h_factor * ps;
                            t.dcn(jat) -= weight * m_h0.kcn[sb] * h_factor * ps;
                        }
                    if (n == 0 || (iat == jat && !virial)) continue;
                    double G[3];
                    shellPairGradient(work, n, sum_ps, shp, iat, jat, mp_grad, G);
                    if (iat != jat)
                        for (int k = 0; k < 3; ++k) { t.g(iat, k) += G[k]; t.g(jat, k) -= G[k]; }
                    if (virial)
                        for (int k = 0; k < 3; ++k) for (int l = 0; l < 3; ++l) t.v(k, l) += weight * G[k] * dR[l];
                }
                p += B.n_ao[iat] * nb;
                w += B.n_ao[iat] * nb;
            }
        }
        parts[tid] = std::move(t);
    });
    for (const Part& t : parts) {
        if (t.dcn.size() == 0) continue;
        m_gradient += t.g;
        dEdcn += t.dcn;
        if (virial) *virial += t.v;
    }
}

/// Gradient of an atom pair from its shell pairs with w, p, k, r2 and dR set; adds the potentials of the multipoles.
void XTB::shellPairGradient(shellpair::PairWork* work, int nwork, const double* sum_ps, const double* shp, int iat, int jat, bool mp_grad, double* G) const
{
    // potentials of the atom pair, quadrupole order xx, xy, yy, xz, yz, zz
    const double* dR = work[0].dR;
    double u[6] = {}, di[3] = {};
    if (mp_grad) {
        double qi[6], qj[6], c[3], q[6];
        for (int k = 0; k < 6; ++k) { qi[k] = m_pot.v_qp(k, iat); qj[k] = m_pot.v_qp(k, jat); }
        for (int k = 0; k < 3; ++k) di[k] = m_pot.v_dp(k, iat);
        const double ti = 0.5 * (qi[0] + qi[2] + qi[5]), tj = 0.5 * (qj[0] + qj[2] + qj[5]);
        for (int k = 0; k < 6; ++k) {
            const bool diag = k == 0 || k == 2 || k == 5;
            u[k] = 1.5 * qi[k] - (diag ? ti : 0.0);
            q[k] = u[k] + 1.5 * qj[k] - (diag ? tj : 0.0);
        }
        const double ux = 2.0*u[0]*dR[0] + u[1]*dR[1] + u[3]*dR[2];
        const double uy = u[1]*dR[0] + 2.0*u[2]*dR[1] + u[4]*dR[2];
        const double uz = u[3]*dR[0] + u[4]*dR[1] + 2.0*u[5]*dR[2];
        const double cS = dR[0]*di[0] + dR[1]*di[1] + dR[2]*di[2] + 0.5 * (dR[0]*ux + dR[1]*uy + dR[2]*uz);
        c[0] = di[0] + m_pot.v_dp(0, jat) + ux; c[1] = di[1] + m_pot.v_dp(1, jat) + uy; c[2] = di[2] + m_pot.v_dp(2, jat) + uz;
        for (int i = 0; i < nwork; ++i) {
            std::copy(c, c + 3, work[i].c);
            std::copy(q, q + 6, work[i].q);
            for (int k = 0; k < (2 * work[i].k->la + 1) * (2 * work[i].k->lb + 1); ++k) work[i].w[k] += work[i].p[k] * cS;
        }
    }
    shellpair::integrals(work, nwork, mp_grad);
    G[0] = G[1] = G[2] = 0.0;
    for (int i = 0; i < nwork; ++i) {
        for (int k = 0; k < 3; ++k) G[k] += work[i].G[k] + shp[i] * dR[k];
        if (!mp_grad) continue;
        const double ps = sum_ps[i], *D = work[i].D;   // the origin B of the moments moves against A
        const double b0 = ps * dR[0] - D[0], b1 = ps * dR[1] - D[1], b2 = ps * dR[2] - D[2];
        G[0] += ps * di[0] + 2.0*u[0]*b0 + u[1]*b1 + u[3]*b2;
        G[1] += ps * di[1] + u[1]*b0 + 2.0*u[2]*b1 + u[4]*b2;
        G[2] += ps * di[2] + u[3]*b0 + u[4]*b1 + 2.0*u[5]*b2;
    }
}

} // namespace curcuma::xtb
