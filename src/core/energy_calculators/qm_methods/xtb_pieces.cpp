/*
 * < gfn1/gfn2: rough orbitals of large molecules from overlapping pieces >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026).
 */
#include "xtb_pieces.h"
#include "xtb_native.h"
#include "host_lapack.h"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace curcuma::xtb {

std::vector<Piece> planPieces(const std::vector<int>& z, const std::vector<double>& n0, const std::vector<int>& ao2at,
                              const std::vector<std::vector<int>>& bonds, int nocc, int target, int whole, std::string& why,
                              const std::vector<double>& q, bool* charged)
{
    const int nat = static_cast<int>(z.size());
    std::vector<int> nao(nat, 0), mol(nat, -1);
    for (int a : ao2at) ++nao[a];

    // Molecules and bridges (bonds outside of rings): depth-first search, low = earliest atom reachable without the bond to the parent.
    std::vector<int> order, up(nat, -1), at(nat, -1), low(nat, 0), size;
    int nmol = 0;
    for (int s = 0; s < nat; ++s) {
        if (mol[s] >= 0) continue;
        std::vector<std::pair<int, size_t>> stack { { s, 0 } };
        mol[s] = nmol; at[s] = low[s] = static_cast<int>(order.size()); order.push_back(s);
        size.push_back(nao[s]);
        while (!stack.empty()) {
            auto& [a, next] = stack.back();
            if (next < bonds[a].size()) {
                const int b = bonds[a][next++];
                if (mol[b] < 0) {
                    mol[b] = nmol; up[b] = a; at[b] = low[b] = static_cast<int>(order.size()); order.push_back(b);
                    size[nmol] += nao[b];
                    stack.push_back({ b, 0 });
                } else if (b != up[a]) low[a] = std::min(low[a], at[b]);
            } else {
                const int done = a;
                stack.pop_back();
                if (!stack.empty()) low[stack.back().first] = std::min(low[stack.back().first], low[done]);
            }
        }
        ++nmol;
    }
    const auto sp3 = [&](int a) { return z[a] == 6 && bonds[a].size() == 4; };
    // may the bond between a and its parent be cut?
    const auto cuttable = [&](int a) {
        const int p = up[a];
        if (p < 0 || low[a] <= at[p] || size[mol[a]] <= whole || bonds[a].size() < 2 || bonds[p].size() < 2) return false;
        const auto partner = [&](int x) { return x == 6 || x == 7 || x == 8 || x == 16; };
        return (sp3(a) && partner(z[p])) || (sp3(p) && partner(z[a]));
    };
    // units = atoms that stay together; pieces: subtrees of at least `target` functions, from the leaves
    std::vector<char> cut(nat, 0), can(nat, 0);
    std::vector<int> rest(nao), unit(nat), piece(nat, -1);
    for (int a = 0; a < nat; ++a) can[a] = cuttable(a);
    for (int i = nat - 1; i >= 0; --i) {
        const int a = order[i];
        if (can[a] && rest[a] >= target) cut[a] = 1;
        else if (up[a] >= 0) rest[up[a]] += rest[a];
    }
    int np = 0, nu = 0;
    std::vector<std::vector<int>> members, unit_atoms;
    for (int a : order) {
        if (up[a] < 0 || cut[a]) { piece[a] = np++; members.emplace_back(); } else piece[a] = piece[up[a]];
        if (up[a] < 0 || can[a]) { unit[a] = nu++; unit_atoms.emplace_back(); } else unit[a] = unit[up[a]];
        members[piece[a]].push_back(a);
        unit_atoms[unit[a]].push_back(a);
    }
    // electrons: formal charges of ammonium nitrogen and carboxylate, else neutral atoms
    std::vector<double> el(np, 0.0), ea(n0);
    for (int a = 0; a < nat; ++a) {
        if (z[a] == 7 && bonds[a].size() == 4) ea[a] -= 1.0;
        if (z[a] == 6 && bonds[a].size() == 3
            && std::count_if(bonds[a].begin(), bonds[a].end(), [&](int b) { return z[b] == 8 && bonds[b].size() == 1; }) == 2) ea[a] += 1.0;
        el[piece[a]] += ea[a];
    }
    // Electron pair of a cut bond to the more electronegative atom: its share of the pair is the larger one.
    const auto rank = [&](int a) { return z[a] == 8 ? 3 : z[a] == 7 ? 2 : z[a] == 16 ? 1 : 0; };
    struct Cut { int own, other; };
    std::vector<std::vector<Cut>> cuts(np);
    for (int a = 0; a < nat; ++a) {
        if (!cut[a]) continue;
        int o = a, q = up[a];
        if (rank(q) > rank(o) || (rank(q) == rank(o) && q < o)) std::swap(o, q);
        cuts[piece[o]].push_back({ o, q }); cuts[piece[q]].push_back({ o, q });
        el[piece[o]] += 1.0; el[piece[q]] -= 1.0;
    }
    // Charges the rules above do not know (Dec 28, 2026)
    if (static_cast<int>(q.size()) == nat) {
        std::vector<double> miss(np, 0.0);   // charge by q minus the formal one
        for (int a = 0; a < nat; ++a) miss[piece[a]] += q[a] - (n0[a] - ea[a]);
        double left = 2.0 * nocc;
        for (double x : el) left -= x;
        const auto change = [&](int k, double electrons) {
            // the atom: one with too many (cation) or too few bonds (anion) if there is one, then by q
            int best = -1; double most = -1e30;
            for (int a : members[k]) {
                const int b = static_cast<int>(bonds[a].size()), usual = z[a] == 7 ? 3 : z[a] == 8 || z[a] == 16 ? 2 : z[a] == 6 ? 4 : 1;
                const double v = (electrons < 0.0 ? q[a] + 10.0 * (b > usual) : -q[a] + 10.0 * (b < usual && z[a] != 6)) - (z[a] == 1 ? 5.0 : 0.0);
                if (v > most) { most = v; best = a; }
            }
            ea[best] += electrons; el[k] += electrons; miss[k] += electrons; left -= electrons;
        };
        for (int k = 0; k < np; ++k)
            if (std::lround(el[k]) % 2 != 0) change(k, miss[k] > 0.0 ? -1.0 : 1.0);
        // two electrons at a time where they fit the charges best
        while (std::fabs(left) > 1.5) {
            const double e = left > 0.0 ? 2.0 : -2.0;
            int best = -1; double least = 1e30;
            for (int k = 0; k < np; ++k) {
                int all = 0;
                for (int a : members[k]) all += nao[a];
                if (el[k] + e < -0.5 || el[k] + e > 2.0 * all + 0.5) continue;
                const double cost = std::pow(miss[k] + e, 2) - std::pow(miss[k], 2);
                if (cost < least) { least = cost; best = k; }
            }
            if (best < 0) { why = "charged system"; return {}; }
            change(best, e);
        }
    }
    if (charged) for (int a = 0; a < nat; ++a) if (std::fabs(ea[a] - n0[a]) > 0.5) *charged = true;
    std::vector<int> ao0(nat, -1);
    for (int i = 0; i < static_cast<int>(ao2at.size()); ++i) if (ao0[ao2at[i]] < 0) ao0[ao2at[i]] = i;

    std::vector<Piece> out(np);
    int pairs = 0;
    std::vector<int> dist(nat, -1);
    for (int k = 0; k < np; ++k) {
        Piece& p = out[k];
        int all = 0;
        for (int a : members[k]) all += nao[a];
        p.nocc = static_cast<int>(std::lround(0.5 * el[k]));
        if (std::fabs(el[k] - 2.0 * p.nocc) > 1.0e-6) { why = "odd number of electrons in a piece"; return {}; }
        if (p.nocc <= 0 && all > 0 && el[k] < 0.0) { why = "piece without electrons"; return {}; }
        if (p.nocc > all) { why = "more pairs than basis functions in a piece"; return {}; }
        p.nemp = all - p.nocc;
        p.whole = cuts[k].empty();
        pairs += p.nocc;
        // region: the piece and all units that begin within REACH bonds of it
        constexpr int REACH = 4;
        std::vector<int> seen = members[k];
        for (int a : seen) dist[a] = 0;
        std::vector<int> units;
        for (size_t i = 0; i < seen.size(); ++i) {
            const int a = seen[i];
            units.push_back(unit[a]);
            if (dist[a] < REACH) for (int b : bonds[a]) if (dist[b] < 0) { dist[b] = dist[a] + 1; seen.push_back(b); }
        }
        for (int a : seen) dist[a] = -1;
        std::sort(units.begin(), units.end());
        units.erase(std::unique(units.begin(), units.end()), units.end());
        for (int u : units) p.atoms.insert(p.atoms.end(), unit_atoms[u].begin(), unit_atoms[u].end());
        std::sort(p.atoms.begin(), p.atoms.end());
        double er = 0.0;
        for (int a : p.atoms) {
            er += ea[a];
            for (int b : bonds[a]) if (!std::binary_search(p.atoms.begin(), p.atoms.end(), b)) er += 1.0;   // see solvePiece
        }
        p.region_occ = static_cast<int>(std::floor(0.5 * er + 1.0e-6));
        // Weights: a pair inside the piece reaches 1, the pair of an own cut bond about 0.8, that of a foreign one at most 0.6; the partner atom
        // must stay below 0.6 for its lone pairs. The empty orbitals the other way round.
        constexpr double PARTNER = 0.55;
        for (int a : p.atoms) {
            const bool in = piece[a] == k;
            double wo = in ? 1.0 : 0.0, wv = wo;
            for (const Cut& c : cuts[k]) {
                if (piece[c.own] == k && a == c.other) wo = PARTNER;
                if (piece[c.other] == k && a == c.own) wv = PARTNER;
            }
            p.core.push_back(in);
            for (int i = 0; i < nao[a]; ++i) { p.ao.push_back(ao0[a] + i); p.wo.push_back(wo); p.wv.push_back(wv); }
        }
    }
    if (pairs != nocc) { why = "charged system"; return {}; }
    return out;
}

/// Eigenvalues and eigenvectors, with Eigen where the program has no LAPACK.
static bool eigen(int n, double* A, double* w)
{
    if (hostlapack::available()) return hostlapack::syevd(n, A, w, 1);
    Eigen::Map<Eigen::MatrixXd> a(A, n, n);
    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(a);
    if (es.info() != Eigen::Success) return false;
    const Eigen::MatrixXd v = es.eigenvectors();
    a = v;
    std::copy_n(es.eigenvalues().data(), n, w);
    return true;
}

bool solvePiece(const Piece& p, double* F, double* S, std::vector<double>& C, std::vector<double>& e, double& separation)
{
    using V = std::vector<double>;
    const int m = static_cast<int>(p.ao.size()), nk = p.nocc + p.nemp;
    const size_t mm = static_cast<size_t>(m) * m;
    using CMap = Eigen::Map<const Eigen::MatrixXd, 0, Eigen::OuterStride<>>;
    enum { N, T_ };
    const auto gemm = [](int a, int b, int r, int c, int k, const double* A, int la, const double* B, int lb, double* X, int lx) {   // X = A B
        Eigen::Map<Eigen::MatrixXd, 0, Eigen::OuterStride<>> x(X, r, c, Eigen::OuterStride<>(lx));
        const CMap ma(A, a == N ? r : k, a == N ? k : r, Eigen::OuterStride<>(la)), mb(B, b == N ? k : c, b == N ? c : k, Eigen::OuterStride<>(lb));
        if (a == N && b == N) x.noalias() = ma * mb;
        else if (a == N) x.noalias() = ma * mb.transpose();
        else x.noalias() = ma.transpose() * mb;
    };
    separation = 1.0;
    // Y = S^-1/2, F' = Y F Y = U eps U^T
    V s(m), eps(m), T(mm), Y(mm);
    if (!eigen(m, S, s.data()) || !(s[0] > 1.0e-8)) return false;
    for (int j = 0; j < m; ++j) { const double x = 1.0 / std::sqrt(std::sqrt(s[j])); for (int i = 0; i < m; ++i) T[i + size_t(j) * m] = x * S[i + size_t(j) * m]; }
    gemm(N, T_, m, m, m, T.data(), m, T.data(), m, Y.data(), m);
    for (int j = 0; j < m; ++j) for (int i = 0; i < j; ++i) F[i + size_t(j) * m] = F[j + size_t(i) * m];
    gemm(N, N, m, m, m, F, m, Y.data(), m, T.data(), m);
    gemm(N, N, m, m, m, Y.data(), m, T.data(), m, F, m);
    if (!eigen(m, F, eps.data())) return false;
    C.assign(static_cast<size_t>(m) * nk, 0.0);
    e.assign(nk, 0.0);
    if (p.whole) {
        std::copy(eps.begin(), eps.end(), e.begin());
        gemm(N, N, m, m, m, Y.data(), m, F, m, C.data(), m);
        return true;
    }
    // A bond cut at the rim of the region leaves a singly occupied level. All of them are filled (planPieces): in gfn1 they lie below the lone pairs
    // of oxygen, and half filled they would take the electrons of these.
    const int mo = p.region_occ;
    // from the orbitals first .. first + count - 1 of the region: the `keep` combinations of largest weight, then diagonal in F
    const auto choose = [&](int first, int count, int keep, const V& weight, int to) {
        if (keep == 0) return true;
        if (keep > count) return false;
        const double* U = F + size_t(first) * m;
        V A(static_cast<size_t>(m) * count), M(static_cast<size_t>(count) * count), w(count), B(static_cast<size_t>(count) * keep), E(static_cast<size_t>(keep) * keep), g(keep);
        for (int j = 0; j < count; ++j) for (int i = 0; i < m; ++i) A[i + size_t(j) * m] = weight[i] * U[i + size_t(j) * m];
        gemm(T_, N, count, count, m, U, m, A.data(), m, M.data(), count);
        if (!eigen(count, M.data(), w.data())) return false;
        if (keep < count) separation = std::min(separation, w[count - keep] - w[count - keep - 1]);
        const double* K = M.data() + size_t(count - keep) * count;
        for (int j = 0; j < keep; ++j) for (int i = 0; i < count; ++i) B[i + size_t(j) * count] = eps[first + i] * K[i + size_t(j) * count];
        gemm(T_, N, keep, keep, count, K, count, B.data(), count, E.data(), keep);
        if (!eigen(keep, E.data(), g.data())) return false;
        gemm(N, N, count, keep, keep, K, count, E.data(), keep, B.data(), count);
        V X(static_cast<size_t>(m) * keep);
        gemm(N, N, m, keep, count, U, m, B.data(), count, X.data(), m);
        gemm(N, N, m, keep, m, Y.data(), m, X.data(), m, C.data() + size_t(to) * m, m);
        std::copy(g.begin(), g.end(), e.begin() + to);
        return true;
    };
    return choose(0, mo, p.nocc, p.wo, 0) && choose(mo, m - mo, p.nemp, p.wv, p.nocc);
}

}   // namespace curcuma::xtb
