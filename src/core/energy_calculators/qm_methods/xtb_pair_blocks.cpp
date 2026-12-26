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
 * Not with d shells, cells, a device SCF: those use the dense matrices.
 */

#include "xtb_native.h"

#include "STO_CGTO.hpp"
#include "parameters/gfn1_params.hpp"
#include "parameters/gfn2_params.hpp"
#include "parameters/xtb_params_extra.hpp"
#include "xtb_ao_utils.hpp"
#include "xtb_gradient_shellpair.h"

#include <algorithm>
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
        switch (4 * mp + 2 * s.k->la + s.k->lb) {
        case 0: integrals<0, 0, false>(s); break;
        case 1: integrals<0, 1, false>(s); break;
        case 2: integrals<1, 0, false>(s); break;
        case 3: integrals<1, 1, false>(s); break;
        case 4: integrals<0, 0, true>(s); break;
        case 5: integrals<0, 1, true>(s); break;
        case 6: integrals<1, 0, true>(s); break;
        default: integrals<1, 1, true>(s); break;
        }
    }
}
CURCUMA_SHELLPAIR_CLONES void moments(const KindPair& k, double r2, const double* dR, double (*out)[9], bool mp)
{
    switch (4 * mp + 2 * k.la + k.lb) {
    case 0: moments<0, 0, false>(k, r2, dR, out); break;
    case 1: moments<0, 1, false>(k, r2, dR, out); break;
    case 2: moments<1, 0, false>(k, r2, dR, out); break;
    case 3: moments<1, 1, false>(k, r2, dR, out); break;
    case 4: moments<0, 0, true>(k, r2, dR, out); break;
    case 5: moments<0, 1, true>(k, r2, dR, out); break;
    case 6: moments<1, 0, true>(k, r2, dR, out); break;
    default: moments<1, 1, true>(k, r2, dR, out); break;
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
void moments(const KindPair&, double, const double*, double (*)[9], bool) {}
void contract(int, const double*, const double*, double*) {}
void sums(int, const double*, const double*, double*) {}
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
    out.all = true;
    std::vector<int> first;       // a shell of each kind
    std::vector<char> valence(nsh);
    for (int i = 0; i < nsh; ++i) valence[i] = isValenceShell(i);
    for (int i = 0; i < nsh; ++i) {
        if (m_basis.ang_sh[i] >= 2) { out.all = false; continue; }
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

/// S and H0 of a molecule with s and p shells only; false = d shells or no kernel. Every unordered atom pair once, exactly symmetric.
bool XTB::overlapH0Blocks(const Vector& se, Matrix& S, Matrix& H0) const
{
    if (!shellpair::available() || m_fast_icut || m_pbc) return false;
    const int nsh = m_basis.nsh, nat = m_atomcount, nao = m_basis.nao;
    if (std::any_of(m_basis.ang_sh.begin(), m_basis.ang_sh.end(), [](int l) { return l >= 2; })) return false;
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
        double out[10][9];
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
                                const double s = mu == nu ? 1.0 : out[0][(na == 1 ? 0 : ao_to_type(1, i) - 1) + na * (nb == 1 ? 0 : ao_to_type(1, j) - 1)];
                                S(mu, nu) = S(nu, mu) = s;
                                H0(mu, nu) = H0(nu, mu) = h * s;
                            }
                    }
            }
    });
    (void)nao;
    return true;
}

/// Blocks of all atom pairs for buildFock and updatePopulations (GFN1: list of pairs). false = not possible, the dense integrals are needed.
bool XTB::buildPairBlocks()
{
    m_pair_blocks.valid = false;
    m_pair_blocks.fock = nullptr;
    if (!shellpair::available() || m_fast_icut || m_pbc || m_gpu_scf || openShell() || spinPolActive()) return false;
    const int nsh = m_basis.nsh, nat = m_atomcount;
    if (std::any_of(m_basis.ang_sh.begin(), m_basis.ang_sh.end(), [](int l) { return l >= 2; })) return false;
    std::vector<CGTO::Shell> shells(nsh);
    for (int s = 0; s < nsh; ++s) shells[s] = as_cgto_shell(m_basis.cgto[s]);
    shellpair::Kinds kinds;
    shellKinds(shells, kinds);
    PairBlocks& B = m_pair_blocks;
    B.integrals = m_method == MethodType::GFN2;
    const int threads = effectiveIntraThreads(nsh);
    B.geometry = m_geometry * AA_TO_AU;
    B.first_ao.assign(nat, 0);
    B.n_ao.assign(nat, 0);
    for (int i = 0; i < nat; ++i) {
        B.first_ao[i] = m_basis.iao_sh[m_basis.ish_at[i]];
        for (int s = m_basis.ish_at[i]; s < m_basis.ish_at[i] + m_basis.nsh_at[i]; ++s) B.n_ao[i] += m_basis.nao_sh[s];
    }
    B.columns.resize(nat);
    const Matrix& R = B.geometry;
    parallelStripes(threads, [&](int tid, int nth) {
        double out[10][9];
        for (int jat = tid; jat < nat; jat += nth) {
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
                len += 10 * static_cast<std::size_t>(B.n_ao[iat]) * nb;
            }
            if (!B.integrals) continue;
            if (col.data.size() < len) col.data.resize(len + len / 8);
            double* block = col.data.data();
            for (const int iat : col.atom) {
                const int na = B.n_ao[iat], ne = na * nb;
                const double dR[3] = { R(jat, 0) - R(iat, 0), R(jat, 1) - R(iat, 1), R(jat, 2) - R(iat, 2) };
                const double r2 = dR[0] * dR[0] + dR[1] * dR[1] + dR[2] * dR[2];
                for (int a = m_basis.ish_at[iat]; a < m_basis.ish_at[iat] + m_basis.nsh_at[iat]; ++a)
                    for (int b = m_basis.ish_at[jat]; b < m_basis.ish_at[jat] + m_basis.nsh_at[jat]; ++b) {
                        shellpair::moments(kinds.at(a, b), r2, dR, out, true);
                        const int nsa = m_basis.nao_sh[a], nsb = m_basis.nao_sh[b];
                        const int i0 = m_basis.iao_sh[a] - B.first_ao[iat], j0 = m_basis.iao_sh[b] - B.first_ao[jat];
                        for (int i = 0; i < nsa; ++i)
                            for (int j = 0; j < nsb; ++j) {
                                const int from = (nsa == 1 ? 0 : ao_to_type(1, i) - 1) + nsa * (nsb == 1 ? 0 : ao_to_type(1, j) - 1);
                                const int to = (i0 + i) * nb + j0 + j;
                                const double tr = 0.5 * (out[4][from] + out[6][from] + out[9][from]);
                                block[to] = iat == jat && a == b && i == j ? 1.0 : out[0][from];
                                for (int k = 1; k < 4; ++k) block[k * ne + to] = out[k][from];
                                for (int k = 4; k < 10; ++k) block[k * ne + to] = 1.5 * out[k][from] - (k == 4 || k == 6 || k == 9 ? tr : 0.0);
                            }
                    }
                block += 10 * ne;
            }
        }
    });
    B.valid = true;
    return true;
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

/// F = H0 + potentials from the blocks, see the head of this file. H0 is zero outside the pairs (same cutoff in overlapH0Blocks), and so
/// is F: the zeros are written once per geometry. F: storage of an earlier matrix, as new pages and full copies cost more than the blocks.
Matrix XTB::fockFromPairBlocks(const Matrix& H0, const Eigen::VectorXd& v_ao, const Potential& pot, Matrix F) const
{
    const PairBlocks& B = m_pair_blocks;
    const int nat = m_atomcount, nao = m_basis.nao, threads = effectiveIntraThreads(nao);
    const Matrix& R = B.geometry;
    if (F.rows() != nao || F.cols() != nao || F.data() != B.fock) {
        F.resize(nao, nao);
        parallelStripes(threads, [&](int tid, int nth) {
            for (int mu = tid; mu < nao; mu += nth) F.row(mu).setZero();
        });
        B.fock = F.data();
    }
    if (!B.integrals) {
        parallelStripes(threads, [&](int tid, int nth) {
            for (int jat = tid; jat < nat; jat += nth)
                for (const int iat : B.columns[jat].atom)
                    for (int mu = B.first_ao[iat]; mu < B.first_ao[iat] + B.n_ao[iat]; ++mu)
                        for (int nu = B.first_ao[jat]; nu < B.first_ao[jat] + B.n_ao[jat]; ++nu)
                            F(mu, nu) = F(nu, mu) = H0(mu, nu) - 0.5 * m_S(mu, nu) * (v_ao(mu) + v_ao(nu));
        });
        return F;
    }
    parallelStripes(threads, [&](int tid, int nth) {
        double f[256];
        for (int jat = tid; jat < nat; jat += nth) {
            const PairBlocks::Column& col = B.columns[jat];
            const double* block = col.data.data();
            const int nb = B.n_ao[jat], nu0 = B.first_ao[jat];
            const double *dj = &pot.v_dp(0, jat), *qj = &pot.v_qp(0, jat);
            for (const int iat : col.atom) {
                const int na = B.n_ao[iat], mu0 = B.first_ao[iat], ne = na * nb;
                const double *di = &pot.v_dp(0, iat), *qi = &pot.v_qp(0, iat);
                const double x = R(jat, 0) - R(iat, 0), y = R(jat, 1) - R(iat, 1), z = R(jat, 2) - R(iat, 2);
                double u[6], w[10];
                traceless(qi, u);
                const double ux = 2.0 * u[0] * x + u[1] * y + u[3] * z, uy = u[1] * x + 2.0 * u[2] * y + u[4] * z, uz = u[3] * x + u[4] * y + 2.0 * u[5] * z;
                w[0] = x * di[0] + y * di[1] + z * di[2] + 0.5 * (x * ux + y * uy + z * uz);
                w[1] = di[0] + dj[0] + ux; w[2] = di[1] + dj[1] + uy; w[3] = di[2] + dj[2] + uz;
                for (int k = 0; k < 6; ++k) w[4 + k] = qi[k] + qj[k];
                shellpair::contract(ne, w, block, f);
                for (int a = 0; a < na; ++a)
                    for (int b = 0; b < nb; ++b) {
                        const int e = a * nb + b, mu = mu0 + a, nu = nu0 + b;
                        const double v = H0(mu, nu) - 0.5 * (f[e] + block[e] * (v_ao(mu) + v_ao(nu)));
                        F(mu, nu) = v;
                        if (iat != jat) F(nu, mu) = v;
                    }
                block += 10 * ne;
            }
        }
    });
    return F;
}

/// Tr(P H0), sums per atom added in the order of the atoms (independent of the thread count).
double XTB::bandEnergyFromPairBlocks() const
{
    const PairBlocks& B = m_pair_blocks;
    const int nat = m_atomcount;
    Eigen::VectorXd e(nat);
    parallelStripes(effectiveIntraThreads(m_basis.nao), [&](int tid, int nth) {
        for (int jat = tid; jat < nat; jat += nth) {
            double off = 0.0, on = 0.0;
            for (const int iat : B.columns[jat].atom)
                for (int mu = B.first_ao[iat]; mu < B.first_ao[iat] + B.n_ao[iat]; ++mu)
                    for (int nu = B.first_ao[jat]; nu < B.first_ao[jat] + B.n_ao[jat]; ++nu) (iat == jat ? on : off) += m_wfn.P(mu, nu) * m_H0(mu, nu);
            e(jat) = on + 2.0 * off;
        }
    });
    return e.sum();
}

/// Shell populations and atomic moments (tblite convention, negative as valence deviations) of the density m_wfn.P.
void XTB::populationsFromPairBlocks(Vector& n_sh)
{
    const PairBlocks& B = m_pair_blocks;
    const int nat = m_atomcount, nao = m_basis.nao, threads = effectiveIntraThreads(nao);
    const Matrix& R = B.geometry;
    struct Part { Eigen::VectorXd n; Eigen::MatrixXd d, q; };
    std::vector<Part> parts(threads);
    parallelStripes(threads, [&](int tid, int nth) {
        Part& t = parts[tid];
        t.n = Eigen::VectorXd::Zero(nao);
        if (!B.integrals) {
            for (int jat = tid; jat < nat; jat += nth)
                for (const int iat : B.columns[jat].atom)
                    for (int mu = B.first_ao[iat]; mu < B.first_ao[iat] + B.n_ao[iat]; ++mu)
                        for (int nu = B.first_ao[jat]; nu < B.first_ao[jat] + B.n_ao[jat]; ++nu) {
                            const double ps = m_wfn.P(mu, nu) * m_S(mu, nu);
                            t.n(mu) += ps;
                            if (iat != jat) t.n(nu) += ps;
                        }
            return;
        }
        t.d = Eigen::MatrixXd::Zero(3, nat);
        t.q = Eigen::MatrixXd::Zero(6, nat);
        double p[256], s[10];
        for (int jat = tid; jat < nat; jat += nth) {
            const PairBlocks::Column& col = B.columns[jat];
            const double* block = col.data.data();
            const int nb = B.n_ao[jat], nu0 = B.first_ao[jat];
            for (const int iat : col.atom) {
                const int na = B.n_ao[iat], mu0 = B.first_ao[iat], ne = na * nb;
                s[0] = 0.0;
                for (int a = 0; a < na; ++a) {
                    const double* P = &m_wfn.P(mu0 + a, nu0);
                    for (int b = 0; b < nb; ++b) {
                        const int e = a * nb + b;
                        p[e] = P[b];
                        const double ps = P[b] * block[e];
                        s[0] += ps;
                        t.n(mu0 + a) += ps;
                        if (iat != jat) t.n(nu0 + b) += ps;
                    }
                }
                shellpair::sums(ne, p, block, s);
                for (int k = 0; k < 3; ++k) t.d(k, jat) -= s[1 + k];
                for (int k = 0; k < 6; ++k) t.q(k, jat) -= s[4 + k];
                if (iat != jat) {
                    const double x = R(jat, 0) - R(iat, 0), y = R(jat, 1) - R(iat, 1), z = R(jat, 2) - R(iat, 2);
                    const double dx = s[1], dy = s[2], dz = s[3], n = s[0];
                    const double raw[6] = { 2.0 * x * dx + x * x * n, x * dy + y * dx + x * y * n, 2.0 * y * dy + y * y * n,
                        x * dz + z * dx + x * z * n, y * dz + z * dy + y * z * n, 2.0 * z * dz + z * z * n };
                    double shift[6];
                    traceless(raw, shift);
                    t.d(0, iat) -= dx + x * n; t.d(1, iat) -= dy + y * n; t.d(2, iat) -= dz + z * n;
                    for (int k = 0; k < 6; ++k) t.q(k, iat) -= s[4 + k] + shift[k];
                }
                block += 10 * ne;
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

} // namespace curcuma::xtb
