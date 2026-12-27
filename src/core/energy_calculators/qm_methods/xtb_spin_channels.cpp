/*
 * <Native GFN1/GFN2: spin polarisation on blocks of atom pairs, CPU>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). Spin s has its own Fock matrix F_s = F +- 1/2 S (u_mu + u_nu) and n_s electrons. Its density is half of that of a
 * closed shell with 2 n_s electrons in F_s, so each spin goes through solveEigen() as such a closed shell, with orbitals, energies and
 * occupations of its own (SpinChannel): eigensolve in parts, rotation steps and densities on atom pairs without a second version of them.
 *     P = (P_a + P_b) / 2,   Pm = (P_a - P_b) / 2,   -TS = (TS_a + TS_b) / 2      (P_s of the closed shells)
 * The gradient has - P (v_a + v_b) - 2 W + Pm (u_a + u_b) per overlap derivative: with W' = (W_a + W_b) / 2 - Pm (u_a + u_b) / 2 it is the one
 * without polarisation.
 */

#include "xtb_native.h"

#include "xtb_eigen_split.h"

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace curcuma::xtb {

/// The numbers of electrons of the closed shell of spin s, as long as the object lives.
struct XTB::ChannelNumbers {
    XTB& x;
    const double alpha, beta, electrons;
    const decltype(XTB::m_spin) spin;
    ChannelNumbers(XTB& xtb, int s) : x(xtb), alpha(xtb.m_nalpha), beta(xtb.m_nbeta), electrons(xtb.m_wfn.nocc), spin(xtb.m_spin)
    {
        const double n = s == 0 ? alpha : beta;
        x.m_nalpha = x.m_nbeta = n;
        x.m_wfn.nocc = 2.0 * n;
        x.m_spin = 0;
        x.m_channels = false;
    }
    ~ChannelNumbers()
    {
        x.m_nalpha = alpha;
        x.m_nbeta = beta;
        x.m_wfn.nocc = electrons;
        x.m_spin = spin;
        x.m_channels = true;
    }
};

void XTB::swapChannel(int s)
{
    SpinChannel& c = m_channel[s];
    std::swap(m_split, c.split);
    std::swap(m_wfn.eps, c.eps);
    std::swap(m_wfn.focc, c.focc);
    m_wfn.C.swap(c.C);
}

/// f(column, element of the pair, S, u_mu + u_nu, on the diagonal block) for all elements of the pair blocks, parallel over the columns
template <class F> void XTB::overSpinBlocks(const Vector& u_sh, F&& f)
{
    PairBlocks& B = m_pair_blocks;
    parallelStripes(effectiveIntraThreads(m_basis.nao), [&](int tid, int nth) {
        for (int jat = tid; jat < m_atomcount; jat += nth) {
            PairBlocks::Column& col = B.columns[jat];
            const double* S = B.integrals ? col.data.data() : col.s.data();
            const unsigned char* far = col.far.data();
            std::size_t e = 0;
            for (const int iat : col.atom) {
                const int na = B.n_ao[iat], nb = B.n_ao[jat];
                for (int a = 0; a < na; ++a) {
                    const int mu = B.first_ao[iat] + a;
                    for (int b = 0; b < nb; ++b, ++e) {
                        const int nu = B.first_ao[jat] + b;
                        f(col, e, S[a * nb + b], u_sh(m_basis.ao2sh[mu]) + u_sh(m_basis.ao2sh[nu]), mu, nu);
                    }
                }
                S += B.integrals ? PairBlocks::blockLength(na * nb, *far) : na * nb;
                ++far;
            }
        }
    });
}

bool XTB::solveSpinPairs(const Vector& u_sh)
{
    const bool fp32 = m_eig_fp32, early = m_refine_early, refine = m_refine_ok;
    bool any_fp32 = false, ok = true;
    double ts = 0.0;
    m_channels = true;
    for (PairBlocks::Column& col : m_pair_blocks.columns) { std::swap(col.f, col.g); col.f.resize(col.g.size()); col.q.resize(col.p.size()); }
    for (const int s : { 1, 0 }) {   // alpha last: its orbitals are those of the printout
        const double half = s == 0 ? 0.5 : -0.5;
        overSpinBlocks(u_sh, [&](PairBlocks::Column& col, std::size_t e, double S, double u, int, int) { col.f[e] = col.g[e] + half * S * u; });
        SpinChannel& c = m_channel[s];
        m_fock_pairs = true;
        m_eig_fp32 = fp32;
        m_refine_early = early;
        m_refine_ok = refine && c.refine;
        if (c.split == nullptr && m_channel[1 - s].split) {   // L^-1 of the other spin
            c.split = std::make_shared<EigenSplit>();
            c.split->inv = m_channel[1 - s].split->inv;
        }
        swapChannel(s);
        {
            ChannelNumbers closed(*this, s);
            ok = solveEigen(Matrix(), m_S);
            if (ok) {
                ts += 0.5 * electronicFreeEnergy();
                c.pairs = m_density_pairs;
                if (!c.pairs) { gatherPairBlocks(m_wfn.P, &PairBlocks::Column::p); c.P = m_wfn.P; }
            }
        }
        swapChannel(s);
        if (refine) c.refine = m_refine_ok;
        any_fp32 = any_fp32 || m_eig_fp32;
        if (!ok) break;
        if (s == 1) for (PairBlocks::Column& col : m_pair_blocks.columns) std::swap(col.p, col.q);
    }
    for (PairBlocks::Column& col : m_pair_blocks.columns) std::swap(col.f, col.g);
    m_F.resize(0, 0);
    m_fock_pairs = true;
    m_refine_ok = refine;
    m_eig_fp32 = any_fp32;
    if (!ok) return false;
    parallelStripes(effectiveIntraThreads(m_basis.nao), [&](int tid, int nth) {
        for (int jat = tid; jat < m_atomcount; jat += nth) {
            PairBlocks::Column& col = m_pair_blocks.columns[jat];
            for (std::size_t e = 0; e < col.p.size(); ++e) {
                const double a = col.p[e], b = col.q[e];
                col.p[e] = 0.5 * (a + b);
                col.q[e] = 0.5 * (a - b);
            }
        }
    });
    m_ts_uhf = ts;
    m_density_pairs = true;
    m_split = m_channel[0].split;
    m_wfn.eps = m_channel[0].eps;
    m_wfn.C = m_channel[0].C;
    m_wfn.focc = 0.5 * (m_channel[0].focc + m_channel[1].focc);
    m_wfn.Pm.resize(0, 0);
    m_wfn.W_valid = false;
    return true;
}

/// m_l = sum over mu in l and all nu of Pm S
Vector XTB::spinPairPopulations()
{
    const int nat = m_atomcount;
    const PairBlocks& B = m_pair_blocks;   // summed in the order of the atoms: independent of the number of threads
    std::vector<std::vector<std::pair<int, double>>> terms(nat);
    parallelStripes(effectiveIntraThreads(m_basis.nao), [&](int tid, int nth) {
        for (int jat = tid; jat < nat; jat += nth) {
            const PairBlocks::Column& col = B.columns[jat];
            const double *S = B.integrals ? col.data.data() : col.s.data(), *q = col.q.data();
            const unsigned char* far = col.far.data();
            for (const int iat : col.atom) {
                const int na = B.n_ao[iat], nb = B.n_ao[jat];
                double row[16] = {}, column[16] = {};
                for (int a = 0; a < na; ++a)
                    for (int b = 0; b < nb; ++b) { const double t = q[a * nb + b] * S[a * nb + b]; row[a] += t; column[b] += t; }
                for (int a = 0; a < na; ++a) terms[jat].emplace_back(m_basis.ao2sh[B.first_ao[iat] + a], row[a]);
                if (iat != jat) for (int b = 0; b < nb; ++b) terms[jat].emplace_back(m_basis.ao2sh[B.first_ao[jat] + b], column[b]);
                q += na * nb;
                S += B.integrals ? PairBlocks::blockLength(na * nb, *far) : na * nb;
                ++far;
            }
        }
    });
    Vector m = Vector::Zero(m_basis.nsh);
    for (const auto& t : terms) for (const auto& [shell, v] : t) m(shell) += v;
    return m;
}

/// W' of the head of this file to Column::w
bool XTB::spinWeightedPairs()
{
    const int n = m_basis.nao;
    for (const int s : { 1, 0 }) {
        swapChannel(s);
        bool ok = false;
        {
            ChannelNumbers closed(*this, s);
            ok = splitWeightedPairs();
            if (!ok && m_wfn.C.rows() == n && m_wfn.C.cols() == n && m_wfn.focc.size() == n) {   // LAPACK solution
                const Matrix Cw = m_wfn.C * m_wfn.focc.cwiseProduct(m_wfn.eps).asDiagonal();
                const Matrix W = Cw * m_wfn.C.transpose();
                gatherPairBlocks(W, &PairBlocks::Column::w);
                ok = true;
            }
        }
        swapChannel(s);
        if (!ok) throw std::runtime_error("energy-weighted density of a spin channel");
        if (s == 1) for (PairBlocks::Column& col : m_pair_blocks.columns) { std::swap(col.w, col.g); col.w.resize(col.g.size()); }
    }
    Vector u_sh;
    spinPotential(m_wfn.m_sh, u_sh);
    overSpinBlocks(u_sh, [](PairBlocks::Column& col, std::size_t e, double, double u, int, int) { col.w[e] = 0.5 * (col.w[e] + col.g[e]) - 0.5 * col.q[e] * u; });
    return true;
}

/// P and Pm as dense matrices
void XTB::completeSpinDensity()
{
    Matrix P[2];
    for (const int s : { 1, 0 }) {
        if (!m_channel[s].pairs) { P[s] = m_channel[s].P; continue; }
        swapChannel(s);
        {
            ChannelNumbers closed(*this, s);
            m_density_pairs = true;
            completeDensity();
        }
        swapChannel(s);
        P[s] = m_wfn.P;
    }
    m_wfn.P = 0.5 * (P[0] + P[1]);
    m_wfn.Pm = 0.5 * (P[0] - P[1]);
    m_density_pairs = false;
}

/// Orbital energies (orbitals) of alpha after rotation steps, refineEigenvectors() with the Fock matrix of alpha
bool XTB::spinEigenvectors(bool orbitals)
{
    Vector u_sh;
    spinPotential(m_wfn.m_sh, u_sh);
    const bool pairs = m_fock_pairs;
    Matrix F;
    if (pairs) for (PairBlocks::Column& col : m_pair_blocks.columns) { std::swap(col.f, col.g); col.f.resize(col.g.size()); }
    else F = m_F;
    overSpinBlocks(u_sh, [&](PairBlocks::Column& col, std::size_t e, double S, double u, int mu, int nu) {
        if (pairs) col.f[e] = col.g[e] + 0.5 * S * u;
        else { m_F(mu, nu) += 0.5 * S * u; if (m_basis.ao2at[mu] != m_basis.ao2at[nu]) m_F(nu, mu) = m_F(mu, nu); }
    });
    bool done;
    {
        ChannelNumbers closed(*this, 0);
        done = refineEigenvectors(orbitals);
    }
    if (pairs) for (PairBlocks::Column& col : m_pair_blocks.columns) std::swap(col.f, col.g);
    else m_F = std::move(F);
    return done;
}

} // namespace curcuma::xtb
