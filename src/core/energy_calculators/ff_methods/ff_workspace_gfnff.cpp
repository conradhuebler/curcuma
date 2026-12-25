/*
 * <FFWorkspace GFN-FF Energy Term Calculators>
 * Copyright (C) 2019 - 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 *
 * Claude Generated (March 2026): GFN-FF energy term calculators ported from
 * ForceFieldThread to FFWorkspace. Physics formulas are identical — only the
 * data access pattern changes (ranges on shared master lists, per-partition
 * accumulators instead of per-thread copies).
 *
 * Reference: Spicher/Grimme J. Chem. Theory Comput. 2020 (GFN-FF)
 * Reference: Fortran gfnff_engrad.F90 (energy and gradient formulas)
 */

#include "src/core/energy_calculators/ff_methods/gfnff_dev_options.h"
#include "src/core/energy_calculators/ff_methods/pme.h"  // Dec 2026 (lgfnff)
#include "ff_workspace.h"
#include "cn_calculator.h"
#include "eeq_solver.h"       // rev-gfnff stage 2 "B2": EEQSolver::sqeKappa, shared with the SQE solve
#include "gfnff_par.h"
#include "rev_well_table.h"   // rev-gfnff 3a(iii): AI-fitted per-element-pair well parameters
#include "rev_well_table_v2.h" // rev-gfnff 3a(iii) step 2 + 3b: free-curvature / bond-order table
#include "rev_harris_table.h"  // rev-gfnff P3 "harris": non-self-consistent excess-electron correction
#include "forcefieldfunctions.h"
#include "gfnff_geometry.h"
#include "src/core/units.h"
#include "src/core/periodic_table.h" // PeriodicTable::getMetalType (onium rule, Oct 2026)
#include "src/core/curcuma_logger.h"
#include "src/core/math_compat.h"
#include "src/core/energy_calculators/dispersion/d4_pair_c6.h"  // fused D4 pair C6 (Oct 2026)
#include "coulomb_farfield.h"  // shared far-field threshold, CPU and GPU (Dec 19, 2026)
#include "coulomb_pair_simd.h"  // vectorised implicit Coulomb pairs (Dec 2026, C2-1)

#include <fmt/core.h>
#include <cstdlib>
#include <fmt/format.h>

#include <atomic>
#include <cmath>
#include <functional>
#include <future>
#include <unordered_map>

// Claude Generated (Dec 2026, triclinic stage 1): minimum image of the kernels below. The orthorhombic branch is
// the Nov 2026 call verbatim; the skewed one is out of line. No inactive check: every call site sits inside a
// cell branch already. The HB and XB kernels do not use it: there the run-time branch moved the last bits of the
// orthorhombic gradient (gate B), so they take the cell shape as a template parameter (SKEW).
static inline void wsMinimumImage(const PBCUtils::CellGeometry& cell, double& dx, double& dy, double& dz)
{
    if (cell.ortho)
        PBCUtils::applyMinimumImageOrtho(cell.oc, dx, dy, dz);
    else
        PBCUtils::minimumImageGeneral(cell, dx, dy, dz);
}

// ============================================================================
// HB Coordination Numbers (must run before bonds, only on partition 0)
// Reference: Fortran gfnff_engrad.F90:361, gfnff_data_types.f90:88
// ============================================================================

namespace {
// Topology stamp of a bond list (pairs in list order), the cache key of the HB ring-rule sets m_hb_near.
size_t bondListStamp(const std::vector<Bond>& bonds)
{
    size_t stamp = bonds.size();
    for (const auto& b : bonds)
        stamp = stamp * 1000003u + static_cast<size_t>(b.i) * 7919u + static_cast<size_t>(b.j);
    return stamp;
}
} // namespace

int FFWorkspace::removeFadingBonds(const std::set<std::pair<int, int>>& pairs)
{
    // Claude Generated (Nov 19, 2026; docs/REV_GFNFF_FADING_REMOVAL_2026-11-19.md). A dropped fading well has w ~ 0,
    // so erasing its entry changes its own term by ~0. Two caches are derived from the whole list and would be
    // rebuilt by the next call because the list changed: the well-form parameters (prepareWellForms(), whose H-O
    // row reads the oxygen's partners from m_bonds, a fading copy included: fa2/meoh2 M2 -13 kJ/mol on an O-H well
    // when the copy left) and the HB ring-rule sets (keyed on bondListStamp()). Both keep their values for the
    // remaining bonds here; they are re-derived at the next regeneration of the slot, whose jump is measured.
    const size_t n0 = m_bonds.size();
    std::vector<char> erase(n0, 0);
    int removed = 0;
    for (size_t p = 0; p < n0; ++p) {
        const Bond& b = m_bonds[p];
        if (b.rev_fading && pairs.count({ std::min(b.i, b.j), std::max(b.i, b.j) }) > 0) {
            erase[p] = 1;
            ++removed;
        }
    }
    if (removed == 0)
        return 0;
    auto compact = [&](auto& v) {
        if (v.size() != n0)
            return;
        size_t w = 0;
        for (size_t p = 0; p < n0; ++p)
            if (!erase[p])
                v[w++] = v[p];
        v.resize(w);
    };
    const bool keep_near = (m_hb_near_stamp == bondListStamp(m_bonds));
    compact(m_bonds);
    compact(m_rev_well);
    compact(m_rev_well_stamp);
    if (keep_near)
        m_hb_near_stamp = bondListStamp(m_bonds);
    const int T = m_num_parts;   // M7 (Dec 25, 2026): every partition, not only one per thread (devel partitions per thread)
    for (int t = 0; t < T; ++t)
        m_partitions[t].bonds = linearRange(m_bonds.size(), t, T);
    return removed;
}

void FFWorkspace::computeHBCoordinationNumbers(int p)
{
    // Only partition 0 runs this — it modifies the shared m_bonds array,
    // but each bond.hb_cn_H is written by only one entry, so no race.
    if (p != 0) return;
    if (m_bond_hb_data.empty()) return;

    static const std::vector<double>& rcov_base = GFNFFParameters::covalent_rad_d3;
    constexpr double rcov_43 = 4.0 / 3.0;
    constexpr double kn = 27.5;
    constexpr double rcov_scal = 1.78;
    constexpr double thr = 900.0;
    constexpr double inv_sqrt_pi = 0.5641895835477563;

    // Claude Generated (Nov 15, 2026, CPU thread scaling): this ran serially on the main thread before every
    // partition dispatch (1.6-1.8 ms per call at 1296 atoms, at every thread count). Now the entries are cut into
    // contiguous blocks on the pool; each block runs the former loop body unchanged into its own list, and the lists
    // are concatenated in block order, i.e. the list the serial loop built (entry order, B order within an entry).
    // The per-H sums are formed afterwards on this thread in that order, so hb_cn_H, the entries and the CSR index
    // are bitwise the former ones for every thread count.
    const int ne = static_cast<int>(m_bond_hb_data.size());
    // -gfnff.dev_stepphase true: one HBCN line per call on stderr (pairs, ms of the pair pass / copy / serial rest)
    static const bool phase_log = curcuma::gfnff::devflag("dev_stepphase");
    const auto tp0 = std::chrono::steady_clock::now();
    // a block of fewer than ~32 entries is not worth a dispatch
    const int T = (m_pool && m_num_threads > 1) ? std::max(1, std::min(m_num_threads, ne / 32)) : 1;
    m_hb_cn_part.resize(T);
    m_hb_cn_part_terms.resize(T);
    auto lo = [ne, T](int t) { return static_cast<int>(static_cast<long long>(ne) * t / T); };
    auto block = [&](int t) {
        // the block lists live on the worker's stack while they grow (their capacity is kept in the members): the
        // vector headers of neighbouring blocks share a cache line, and push_back through them made the pass as slow
        // as the serial loop (false sharing, measured 1.25 ms of 1.43 at 8 threads)
        std::vector<HBGradEntry> out;
        std::vector<double> terms;
        out.swap(m_hb_cn_part[t]);
        terms.swap(m_hb_cn_part_terms[t]);
        out.clear();
        terms.clear();
        for (int e = lo(t); e < lo(t + 1); ++e) {
            const auto& entry = m_bond_hb_data[e];
            int H = entry.H;
            int ati = m_atom_types[H];

            for (int B : entry.B_atoms) {
                int atj = m_atom_types[B];
                double dx = m_geometry(B, 0) - m_geometry(H, 0);
                double dy = m_geometry(B, 1) - m_geometry(H, 1);
                double dz = m_geometry(B, 2) - m_geometry(H, 2);
                if (m_cell_bohr.active)  // Nov 2026 (A4b): B as the image next to H, as in calcHydrogenBonds
                    wsMinimumImage(m_cell_bohr, dx, dy, dz);
                double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 > thr) continue;
                double r = std::sqrt(r2);

                double rcovij = rcov_scal * rcov_43 * (rcov_base[ati - 1] + rcov_base[atj - 1]);
                double arg = -kn * (r - rcovij) / rcovij;
                double tmp = 0.5 * (1.0 + curcuma_erf(arg));
                double dCN_dr = inv_sqrt_pi * (-kn / rcovij) * std::exp(-arg * arg) / r;
                // Nov 15, 2026: a pair whose count term and derivative are both exactly zero (erf = -1 and exp
                // underflow, r > ~2 r_cov: 38k of 46k pairs at 1296 waters) is not stored. Its contributions were
                // + 0.0 to hb_cn_H and +-0.0 times a factor to two gradient rows; leaving them out changes no
                // value (x + 0 = x), at most the sign of a component that is exactly zero.
                if (tmp == 0.0 && dCN_dr == 0.0)
                    continue;
                terms.push_back(tmp);

                Eigen::Vector3d r_HB(dx, dy, dz);
                out.push_back({H, B, -dCN_dr * r_HB, dCN_dr * r_HB});
            }
        }
        m_hb_cn_part[t].swap(out);
        m_hb_cn_part_terms[t].swap(terms);
    };
    auto run = [&](const std::function<void(int)>& f) {
        if (T == 1) { f(0); return; }
        std::vector<std::future<void>> futures;
        futures.reserve(T - 1);
        for (int t = 1; t < T; ++t)
            futures.push_back(m_pool->enqueue([&f, t]() { f(t); }));
        f(0);
        for (auto& fu : futures) fu.get();
    };
    run(block);
    const auto tp1 = std::chrono::steady_clock::now();
    std::vector<int> off(T + 1, 0);
    for (int t = 0; t < T; ++t) off[t + 1] = off[t] + static_cast<int>(m_hb_cn_part[t].size());
    const int npairs = off[T];
    m_hb_grad_entries.resize(npairs);
    m_hb_cn_terms.resize(npairs);
    run([&](int t) {
        std::copy(m_hb_cn_part[t].begin(), m_hb_cn_part[t].end(), m_hb_grad_entries.begin() + off[t]);
        std::copy(m_hb_cn_part_terms[t].begin(), m_hb_cn_part_terms[t].end(), m_hb_cn_terms.begin() + off[t]);
    });

    const auto tp2 = std::chrono::steady_clock::now();
    // per-H sums in the serial order (a dense vector instead of the former unordered_map: same additions from 0.0)
    const int nat = static_cast<int>(m_atom_types.size());
    m_hb_cn_sum.assign(nat, 0.0);
    for (int k = 0; k < npairs; ++k) m_hb_cn_sum[m_hb_grad_entries[k].H_atom] += m_hb_cn_terms[k];

    for (auto& bond : m_bonds) {
        if (bond.nr_hb < 1) continue;
        int H = -1;
        if (m_atom_types[bond.i] == 1) H = bond.i;
        else if (m_atom_types[bond.j] == 1) H = bond.j;
        if (H >= 0) {
            bond.hb_cn_H = m_hb_cn_sum[H];  // 0.0 for an H without a pair inside thr, as the former map lookup
        }
    }
    // rev-gfnff G0 (Claude Generated, Nov 18, 2026): bridge-ring rule of the HB softening of the mixed/sigmapi/strength
    // H-O core (RevSettings::well_mixed_hb_min_ring). The softening a -> a sqrt(1 - 0.1 hb_cn_H) is the force-field image
    // of the red shift of the donor X-H stretch, which needs the n -> sigma*(X-H) charge transfer of a near-linear
    // X-H...B (Badger-Bauer relation; J. Chem. Phys. 5 (1937) 839). An intramolecular contact that closes a ring of
    // fewer than min_ring atoms (H included; ring = bond-graph distance donor..B + 2) is too bent for it: vicinal and
    // 1,3-diols show OH shifts of 10-90 cm-1 against ~160 cm-1 for the 7-ring of 1,4-butanediol. Such contacts are
    // left out of the H's softening count (m_hb_cn_soft), every other count stays. A topology constant per contact:
    // the gradient keeps the dCN entries of the counted contacts only (calcBonds). 0 = every contact (bitwise as before).
    if (m_rev.enabled && m_rev.well_mixed_hb_min_ring > 0) {
        const int depth = m_rev.well_mixed_hb_min_ring - 3;    // skip contacts with dist(D, B) <= depth
        const size_t stamp = bondListStamp(m_bonds);           // topology stamp: the bond list itself
        if (m_hb_near_stamp != stamp || static_cast<int>(m_hb_near.size()) != nat) {
            std::vector<std::vector<int>> adj(nat);
            for (const auto& b : m_bonds)
                if (b.i >= 0 && b.j >= 0 && b.i < nat && b.j < nat) { adj[b.i].push_back(b.j); adj[b.j].push_back(b.i); }
            m_hb_near.assign(nat, {});
            for (int H = 0; H < nat; ++H) {
                if (m_atom_types[H] != 1 || adj[H].size() != 1 || depth < 1)
                    continue;                                   // only a terminal H has one donor
                const int D = adj[H][0];
                std::vector<int> frontier{ D }, seen{ D, H };
                for (int dd = 1; dd <= depth; ++dd) {           // bounded breadth-first search from the donor
                    std::vector<int> next;
                    for (int a : frontier)
                        for (int nb : adj[a])
                            if (std::find(seen.begin(), seen.end(), nb) == seen.end()) { seen.push_back(nb); next.push_back(nb); }
                    m_hb_near[H].insert(m_hb_near[H].end(), next.begin(), next.end());
                    frontier.swap(next);
                }
            }
            m_hb_near_stamp = stamp;
        }
        m_hb_soft_skip.assign(npairs, 0);
        m_hb_cn_soft.assign(nat, 0.0);
        for (int k = 0; k < npairs; ++k) {
            const int H = m_hb_grad_entries[k].H_atom, Bt = m_hb_grad_entries[k].B_atom;
            const auto& nr = m_hb_near[H];
            if (std::find(nr.begin(), nr.end(), Bt) != nr.end())
                m_hb_soft_skip[k] = 1;
            else
                m_hb_cn_soft[H] += m_hb_cn_terms[k];            // same order of additions as m_hb_cn_sum
        }
    } else {
        m_hb_soft_skip.clear();
        m_hb_cn_soft.clear();
    }


    // CSR index by H atom. The per-H entry order equals the order the former linear
    // scan visited them, so the gradient accumulation order (and result) is unchanged.
    m_hb_grad_offsets.assign(nat + 1, 0);
    for (const auto& e : m_hb_grad_entries) ++m_hb_grad_offsets[e.H_atom + 1];
    for (int a = 0; a < nat; ++a) m_hb_grad_offsets[a + 1] += m_hb_grad_offsets[a];
    m_hb_grad_list.resize(m_hb_grad_entries.size());
    std::vector<int> fill(m_hb_grad_offsets.begin(), m_hb_grad_offsets.end() - 1);
    for (int k = 0; k < static_cast<int>(m_hb_grad_entries.size()); ++k)
        m_hb_grad_list[fill[m_hb_grad_entries[k].H_atom]++] = k;
    if (phase_log) {
        const auto tp3 = std::chrono::steady_clock::now();
        auto ms = [](auto a, auto b) { return std::chrono::duration<double, std::milli>(b - a).count(); };
        long long nz = 0;
        for (int k = 0; k < npairs; ++k) nz += (m_hb_cn_terms[k] != 0.0);
        fmt::print(stderr, "HBCN entries {} pairs {} nonzero_cn {} blocks {} ms pairs {:.3f} copy {:.3f} serial {:.3f}\n", ne, npairs, nz, T,
                   ms(tp0, tp1), ms(tp1, tp2), ms(tp2, tp3));
    }
}

// ============================================================================
// Periodic cell: local image frame of a bonded term
// Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A4a)
//
// With an active cell every bonded term (bond, angle, torsion, inversion, sTors) is evaluated
// on a small local copy of its atoms in which each atom is the minimum image next to its chain
// predecessor (bond vector x_atom - x_ref taken as minimum image, Allen & Tildesley 2017,
// Sec. 1.6.3). So the bond, angle and torsion vectors are minimum-image vectors and a molecule
// that the input tears across a face gives the same term as the intact one. The local copy
// differs from the true positions by whole lattice vectors per atom, so d(term)/d(local
// position) = d(term)/d(true position): the gradient goes to the same atom indices as before,
// with the same sign. Without a cell nothing here runs; the kernels read m_geometry as before.
// ============================================================================

/// loc.row(slot) = loc.row(ref_slot) + minimum image of (geo.row(atom) - loc.row(ref_slot)).
static inline void placeMinimumImage(const PBCUtils::CellGeometry& cell, const GeoGradMatrix& geo,
                                     GeoGradMatrix& loc, int slot, int atom, int ref_slot)
{
    double d0 = geo(atom, 0) - loc(ref_slot, 0);
    double d1 = geo(atom, 1) - loc(ref_slot, 1);
    double d2 = geo(atom, 2) - loc(ref_slot, 2);
    PBCUtils::minimumImage(cell, d0, d1, d2);
    loc(slot, 0) = loc(ref_slot, 0) + d0;
    loc(slot, 1) = loc(ref_slot, 1) + d1;
    loc(slot, 2) = loc(ref_slot, 2) + d2;
}

/// Local frame of a four-atom chain a-b-c-d (torsions, sTors): b at its position, a and c
/// next to b, d next to c; slots 0..3 = a, b, c, d.
static inline void placeChainOfFour(const PBCUtils::CellGeometry& cell, const GeoGradMatrix& geo,
                                    GeoGradMatrix& loc, int a, int b, int c, int d)
{
    loc.row(1) = geo.row(b);
    placeMinimumImage(cell, geo, loc, 0, a, 1);
    placeMinimumImage(cell, geo, loc, 2, c, 1);
    placeMinimumImage(cell, geo, loc, 3, d, 2);
}

// ============================================================================
// Atomic virial of one term (Claude Generated, Nov 2026, WP-PERIODIC-NONBONDED N1)
//
// Xi_ab = -dE/d(eps_ab) at fixed fractional coordinates. For a term whose energy depends on the positions
// x_a^frame it was evaluated with (the kernel's image frame; plain positions without a cell), a strain moves every
// frame position affinely, so dE_term/d(eps_ab) = sum_a x_{a,a}^frame G_{a,b}, i.e. Xi_ab -= x_a G_b over the
// atoms of the term with the gradient rows G the term wrote. The row sum of one term is zero (translation
// invariance), so the origin of the frame drops out; positions are taken relative to the first atom to keep the
// products small. VirialTermRows records the accumulator rows before the term and reads the difference after it,
// so every write site of a kernel is covered without touching the kernel's arithmetic. An atom listed twice (an
// HB neighbour of B that is also the donor A) is counted once with its first frame position; the frames agree
// there (A4b closure). Pair kernels use virialPair(): Xi_ab -= d_a G_{i,b} with d = x_i - x_j (minimum image).
// ============================================================================
struct VirialTermRows {
    struct Entry {
        int atom;
        Eigen::Vector3d pos;
        Eigen::RowVector3d before;
    };
    std::vector<Entry> e;
    void begin() { e.clear(); }
    void add(int atom, const Eigen::Vector3d& pos, const GeoGradMatrix& grad)
    {
        for (const Entry& x : e)
            if (x.atom == atom)
                return;
        e.push_back({ atom, pos, grad.row(atom) });
    }
    void finish(const GeoGradMatrix& grad, Eigen::Matrix3d& xi) const
    {
        if (e.empty())
            return;
        const Eigen::Vector3d origin = e[0].pos;
        for (const Entry& x : e) {
            const Eigen::RowVector3d dG = grad.row(x.atom) - x.before;
            xi.noalias() -= (x.pos - origin) * dG;
        }
    }
};

/// Xi_ab -= d_a G_b for a pair term: d = x_i - x_j as the kernel formed it, G = gradient row added to atom i (atom j gets -G).
static inline void virialPair(Eigen::Matrix3d& xi, const Eigen::Vector3d& d_ij, const Eigen::Vector3d& grad_i)
{
    xi.noalias() -= d_ij * grad_i.transpose();
}

/**
 * @brief HB-X crossing estimator, one triple (Claude Generated, Nov 2026; derivation in docs/WP-PERIODIC-NONBONDED.md HB-X)
 *
 * The triple is listed while its normalised search criterion h = |d|^2/thr < 1, where d stands for the vectors of the
 * active criterion (one vector, or the sum over three for the HB case-1 sum of squares). An affine strain eps moves h
 * by dh/d(eps_ab) = 2 sum d_a d_b / thr, so the truncated energy has the impulsive virial E delta(h - 1) dh/d(eps).
 * Over the list, sum_t E_t delta(h_t - 1) is f(1), f(h) = density of the triples in h times their mean energy, which
 * is estimated from the shell h0 <= h < 1 (u = (h - h0)/(1 - h0)) with the weight (-2 + 6u)/(1 - h0): exact for an f
 * linear across the shell (int_0^1 w = 1, int_0^1 w (u - 1) = 0); the flat weight 1/(1 - h0) is biased by the slope of
 * f (measured: -10 bar at shell 0.05 on water). dh/d(eps) is taken on the surface (the triple scaled radially onto
 * it): 2 sum d d^T / sum |d|^2. Result: Xi += 2 E (-2 + 6u) / (1 - h0) * M, M = sum d d^T / sum |d|^2 (trace 1).
 * Outside the shell nothing is added.
 */
static inline void crossingShellAdd(Eigen::Matrix3d& xi, double E, double h, double h0, const Eigen::Vector3d* d, int nd)
{
    if (!(h >= h0 && h < 1.0))
        return;
    Eigen::Matrix3d m = Eigen::Matrix3d::Zero();
    double n2 = 0.0;
    for (int k = 0; k < nd; ++k) {
        m.noalias() += d[k] * d[k].transpose();
        n2 += d[k].squaredNorm();
    }
    const double u = (h - h0) / (1.0 - h0);
    xi += (2.0 * E * (-2.0 + 6.0 * u) / ((1.0 - h0) * n2)) * m;
}

/// The row recorder exists only in the VIRIAL instantiation; the other gets an empty struct (no object, no code).
struct NoVirialRows { };
template <bool V> struct VirialRowsOf { using type = NoVirialRows; };
template <> struct VirialRowsOf<true> { using type = VirialTermRows; };

// ============================================================================
// Bond Stretching (GFN-FF exponential potential)
// Reference: Fortran gfnff_engrad.F90:675-721
// ============================================================================

// Merge of rev-gfnff and feature/bulk (Claude Generated, Nov 2026): the six bonded kernels keep the
// rev-gfnff signature (accumulator, list, index range - the same code evaluates the primary and the
// alternative topology of a blend) and are templated on VIRIAL as in feature/bulk (N1). Without a
// cell and with VIRIAL = false every statement is the former rev-gfnff kernel statement; the cell
// branches (A4a local image frame) and the `if constexpr (VIRIAL)` blocks are the bulk additions.
// rev terms with a periodic cell (Claude Generated, Nov 2026): every rev distance inside these kernels is
// a frame distance (minimum image) and the rev gradient rows are inside the virial recorders. The rev
// terms that write the gradient after the partitions (valence-share chain rule, E_over, SQE hardness) take
// the minimum-image pair vector revPairVector() and add their pair virial themselves (FFVirialComponents
// share / over_coord). The react corner blend and the SQE charge model with a cell stay refused (GFNFF set-up).
template <bool VIRIAL>
void FFWorkspace::calcBondsImpl(FFAccumulator& acc, const std::vector<Bond>& list, std::pair<int, int> range)
{
    auto [begin, end] = range;
    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    bool use_dynamic_r0 = (m_d3_cn.size() > 0);
    const bool pbc = m_cell_bohr.active;  // Nov 2026 (A4a): minimum-image bond vector
    // Claude Generated (Sep 14, 2026): the per-pair well-depth dump, same switch as the share
    // table of prepareValenceShare() (-gfnff.dev_sharedump). Read once per process.
    static const bool s_share_dump = [] {
        const char* d = curcuma::gfnff::devopt("dev_sharedump");
        return d && d[0] == '1';
    }();
    // rev-gfnff stage 3a(i) (Claude Generated, Sep 2026): take the pair's OWN erf-CN
    // contribution out of the CN that builds its r0 (see the block below). rev-only: with
    // rev disabled the r0 is bit-identical to before.
    const bool rev_cn_pair = m_rev.enabled && use_dynamic_r0
                             && m_rev_cn_rcov.size() == static_cast<size_t>(m_natoms);
    // rev-gfnff stage 3a(ii) (Claude Generated, Sep 2026): the valence share factor c_ij. It
    // needs the per-atom bond-order sums of THIS corner, built by prepareValenceShare() on the
    // main thread (see the block in calcBonds below).
    const bool rev_share = m_rev.enabled && m_rev.valence_share
                           && m_rev_share_sum.size() == m_natoms
                           && m_rev_share_val.size() == m_natoms
                           && static_cast<int>(m_rev.valence.size()) == m_natoms;
    // rev-gfnff 3a(ii) (Sep 18, 2026): the conserving share reads the PER-ATOM f built by
    // prepareConservingShare; if that vector is missing the delivered branch is taken.
    const bool rev_share_conserving = rev_share && m_rev.share_conserving
                                      && m_rev_share_f.size() == m_natoms
                                      && m_rev_share_dfdS.size() == m_natoms;
    // rev-gfnff stage 3a(iii) (Sep 18, 2026): the per-bond well-form parameters of this corner,
    // built by prepareWellForms() on the main thread (the erf-Morse bisection must not run per
    // energy call). Bonds whose element pair has no class-A entry keep form = 0 = the Gaussian.
    const bool rev_well_on = m_rev.enabled && m_rev.well_form != 0
                             && m_rev_well.size() == list.size();

    for (int idx = begin; idx < end; ++idx) {
        const auto& bond = list[idx];

        Eigen::VectorXd vi = m_geometry.row(bond.i);
        Eigen::VectorXd vj = m_geometry.row(bond.j);
        if (pbc) {  // j as the image next to i; dr/dx_j is the same for every image of j
            double d0 = vj(0) - vi(0), d1 = vj(1) - vi(1), d2 = vj(2) - vi(2);
            wsMinimumImage(m_cell_bohr, d0, d1, d2);
            vj(0) = vi(0) + d0;
            vj(1) = vi(1) + d1;
            vj(2) = vi(2) + d2;
        }
        Matrix derivate;
        double rij = UFF::BondStretching(vi, vj, derivate, m_do_gradient);

        double dcpair_dr = 0.0;   // d cn_ij / dr, needed by the gradient below
        double r0_ij;
        if (use_dynamic_r0 && bond.z_i > 0 && bond.z_j > 0 &&
            bond.i < m_d3_cn.size() && bond.j < m_d3_cn.size()) {
            double cn_i = m_d3_cn(bond.i);
            double cn_j = m_d3_cn(bond.j);
            if (rev_cn_pair) {
                // rev-gfnff stage 3a(i): r0 = (r0_base + cnfak*CN)*ff is built from
                //     CN_i' = CN_i - cn_ij(r) + 1,
                // i.e. the partner counts as PRESENT even while the pair stretches, where
                // cn_ij is the pair's own contribution to the raw CN
                //     cn_ij(r) = 0.5*(1 + erf(kn*(r - R)/R)),  R = rcov_i + rcov_j  (Bohr)
                // (CNCalculator::pairCNContribution — the same expression the CN itself is built
                // from). Without it, atom i loses j's count as the bond opens, r0 shrinks and the
                // well retreats from the departing atom: a positive feedback with no physical
                // counterpart (a real C-H bond SHORTENS by ~0.012 A when stretched), worth
                // +9..+22 kcal/mol on every X-H bond at 1.3-1.4 r_eq. At r_eq cn_ij is 0.97-0.99,
                // so the correction is +0.01..0.03 in CN and r0 barely moves. This is the
                // continuous form of the frozen-CN (gfnff-fast) reference: it removes only the
                // pair's own fading, not the neighbour re-parametrisation a real topology change
                // produces. 0 new parameters; smooth in r (no branch).
                const double rcov_sum = m_rev_cn_rcov[bond.i] + m_rev_cn_rcov[bond.j];
                if (rcov_sum > 0.0) {
                    const double cpair = CNCalculator::pairCNContribution(rij, rcov_sum);
                    cn_i += 1.0 - cpair;
                    cn_j += 1.0 - cpair;
                    if (m_do_gradient)
                        dcpair_dr = CNCalculator::pairCNContributionDerivative(rij, rcov_sum);
                }
            }
            double ra = bond.r0_base_i + bond.cnfak_i * cn_i;
            double rb = bond.r0_base_j + bond.cnfak_j * cn_j;
            r0_ij = (ra + rb + bond.rabshift) * bond.ff;
        } else {
            r0_ij = bond.r0_ij;
        }

        double dr = rij - r0_ij;
        double alpha_orig = bond.exponent;
        double alpha = alpha_orig;
        double k_b = bond.fc;

        // egbond_hb: Modified exponent for HB X-H bonds
        // Reference: Fortran gfnff_engrad.F90:957-958
        if (bond.nr_hb >= 1) {
            constexpr double VBOND_SCALE = 0.9;
            double t1 = 1.0 - VBOND_SCALE;
            alpha = (-t1 * bond.hb_cn_H + 1.0) * alpha_orig;
        }

        double exp_term = std::exp(-alpha * dr * dr);
        double energy = k_b * exp_term;
        // rev-gfnff stage 1 (Sep 2026): the well is switched off smoothly by the continuous
        // bond order instead of being dropped when the bond leaves the topology.
        double w = 1.0, dwdr = 0.0;
        if (m_rev.enabled && m_rev.bond_weight)
            w = revWeight(bond.i, bond.j, rij, &dwdr);
        // rev-gfnff stage 3a(iii) (Claude Generated, Sep 18, 2026): the two alternative well
        // forms. `well` is the pair's well BEFORE the term weight and the valence share;
        // `dwell_dx` its derivative in x = r - r0. The new forms are NOT multiplied by w (they
        // decay by themselves - see RevSettings::well_form), the delivered Gaussian is.
        double well = k_b * exp_term;
        double dwell_dx = -2.0 * alpha * dr * well;
        bool new_form = false;
        double dwell_dhb = 0.0;   // G0 'mixed' (Nov 17, 2026): d well / d hb_cn_H of an HB-softened MG well, else 0
        // G0 third design 'sigmapi' (Claude Generated, Nov 18, 2026): the form carries the term weight w itself (on its
        // Gaussian core only), so the generic "new forms are not multiplied by w" logic below must not touch it again.
        // dwell_dw = d well / d w at fixed x (the core's Gaussian, plus the Morse part for a fading well).
        bool self_weighted = false;
        double dwell_dw = 0.0;
        if (rev_well_on && idx < static_cast<int>(m_rev_well.size()) && m_rev_well[idx].form == 6) {
            // E = (1 - S) [ w Eg - dD ] + S Em        (RevSettings::well_pi_weight has the full definition)
            //   Eg = k_b exp(-alpha_eff x^2)            the delivered Gaussian, k_b < 0 (bitwise exp_term above)
            //   Em = -D (2 y - y^2), y = exp(-a x)      Morse, a = p1 sqrt(f), f = alpha_eff / alpha_orig (HB softening)
            //   S  = 10 t^3 - 15 t^4 + 6 t^5,  t = clamp((u - u1)/(u2 - u1), 0, 1),  u = x / R_cov (p2)
            // At u <= u1: E = w Eg - dD, i.e. the GFN-FF force and curvature exactly; the depth change is a constant.
            // S is C2 (S' = S'' = 0 at both ends), so E is C2 in r. x = r - r0 with r0 dynamic, R_cov constant:
            // E depends on r and r0 only through x, so dE/dr0 = -dE/dr and the CN chain rule below is unchanged.
            const RevWellPar& wp = m_rev_well[idx];
            const double D = wp.D, dD = wp.D - std::abs(k_b);
            const double x = dr;
            const double u1 = m_rev.well_switch_begin, u2 = m_rev.well_switch_end;
            const double inv_span = 1.0 / ((u2 - u1) * wp.p2);           // dt/dx
            const double t = std::min(1.0, std::max(0.0, (x / wp.p2 - u1) / (u2 - u1)));
            const double S = t * t * t * (10.0 + t * (-15.0 + 6.0 * t));
            const double dS_dx = (t > 0.0 && t < 1.0) ? 30.0 * t * t * (1.0 - t) * (1.0 - t) * inv_span : 0.0;
            const double Eg = exp_term * k_b;                             // == well before this block
            const double dEg_dx = -2.0 * alpha * x * Eg;
            const bool fading6 = bond.rev_fading && m_rev.fading_well_weight && m_rev.bond_weight;   // 5c: as fade_w below
            const double fade = fading6 ? w : 1.0;
            double Em = 0.0, dEm_dx = 0.0, dEm_da = 0.0, a_eff = wp.p1, da_dhb = 0.0;
            if (S > 0.0) {
                if (bond.nr_hb >= 1) {
                    // alpha = (1 - 0.1 hb_cn_H) alpha_orig (egbond_hb above), so a = p1 sqrt(alpha/alpha_orig)
                    const double f = alpha / alpha_orig;
                    const double sf = std::sqrt(f);
                    a_eff = wp.p1 * sf;
                    da_dhb = wp.p1 * (-0.05 / sf);                        // d(p1 sqrt(1 - 0.1 h))/dh
                }
                const double y = std::exp(-std::min(std::max(a_eff * x, -50.0), 200.0));
                Em = -D * (2.0 * y - y * y);
                dEm_dx = -D * (2.0 - 2.0 * y) * (-a_eff * y);
                dEm_da = -D * (2.0 - 2.0 * y) * (-x * y);
            }
            well = (1.0 - S) * (w * Eg - dD) + S * fade * Em;
            dwell_dx = (1.0 - S) * w * dEg_dx + S * fade * dEm_dx + dS_dx * (fade * Em - (w * Eg - dD));
            dwell_dw = (1.0 - S) * Eg + (fading6 ? S * Em : 0.0);
            if (bond.nr_hb >= 1) {
                // d/d hb_cn_H: the Gaussian's alpha (dEg/dh = 0.1 alpha_orig x^2 Eg) and the Morse range
                dwell_dhb = (1.0 - S) * w * (0.1 * alpha_orig * x * x * Eg) + S * fade * dEm_da * da_dhb;
            }
            new_form = true;
            self_weighted = true;
        } else if (rev_well_on && idx < static_cast<int>(m_rev_well.size()) && m_rev_well[idx].form != 0) {
            const RevWellPar& wp = m_rev_well[idx];
            // rev-gfnff 3a(iii) step 2 (Claude Generated, Sep 20, 2026): the well coordinate. The
            // curvature-pinned forms (1, 2) inherit the model's r0 exactly and have dr0 == 0, so
            // `xw` is bitwise `dr` for them; the free-curvature forms add the fitted r0 offset.
            // dr0 is a CONSTANT, so dx/dr = 1 and d x/d r0 = -1 exactly as before: the gradient
            // and the CN chain rule below are untouched by it.
            const double xw = (wp.dr0 != 0.0) ? (dr - wp.dr0) : dr;
            double y, dy_dx, dy_dhb = 0.0;
            if (wp.form == 2) {
                // erf-Morse: y = erfc((x - u)/sigma) / erfc(-u/sigma)
                const double n0 = std::erfc(-wp.p1 / wp.p2);
                const double z = (xw - wp.p1) / wp.p2;
                y = std::erfc(z) / n0;
                dy_dx = -2.0 / (1.7724538509055159 * wp.p2 * n0) * std::exp(-z * z);
            } else {
                // MG (form 1 curvature-pinned, form 3 free curvature): y = exp(-(a x + beta x^2))
                // G0 'mixed' with rev_well_mixed_hb (Claude Generated, Nov 17, 2026): the Gaussian's egbond_hb softening
                // alpha -> f alpha, f = 1 - 0.1 hb_cn_H (gfnff_engrad.F90:957-958), carried over as a -> a sqrt(f), so that
                // the well's curvature 2 D a^2 scales with f exactly as the Gaussian's 2 alpha |k_b| does. hb_soft is false
                // for every other form, and then a_eff is bitwise wp.p1 (no multiplication happens).
                double a_eff = wp.p1, da_dhb = 0.0;
                if (wp.hb_soft && bond.nr_hb >= 1) {
                    // bridge-ring rule (RevSettings::well_mixed_hb_min_ring): the count without the small-ring contacts
                    const double hcn_s = m_hb_cn_soft.empty() ? bond.hb_cn_H
                                                              : m_hb_cn_soft[(m_atom_types[bond.i] == 1) ? bond.i : bond.j];
                    const double f = 1.0 - 0.1 * hcn_s;
                    const double sf = std::sqrt(f);
                    a_eff = wp.p1 * sf;
                    da_dhb = wp.p1 * (-0.05 / sf);
                }
                const double phi = a_eff * xw + wp.p2 * xw * xw;
                const double yr = std::exp(-std::min(std::max(phi, -50.0), 200.0));
                y = yr;
                dy_dx = -(a_eff + 2.0 * wp.p2 * xw) * yr;
                dy_dhb = -xw * da_dhb * yr;
            }
            // The inner side is capped at y = 2 (C1, exact below y = 1.6, so the fitted region
            // and the minimum itself are untouched): E = -D(2y - y^2) = D((y-1)^2 - 1) is then
            // bounded in [-D, 0] exactly as the Gaussian is in [k_b, 0]. The repulsive wall stays
            // the repulsion term's job, as it is for the Gaussian.
            constexpr double kYCap = 2.0, kYCapWidth = 0.2;
            const double t = y / kYCap;
            const double yc = kYCap * shareMinOne(t, kYCapWidth);
            const double dyc_dy = shareMinOneD(t, kYCapWidth);
            well = -wp.D * (2.0 * yc - yc * yc);
            dwell_dx = -wp.D * (2.0 - 2.0 * yc) * dyc_dy * dy_dx;
            if (dy_dhb != 0.0)
                dwell_dhb = -wp.D * (2.0 - 2.0 * yc) * dyc_dy * dy_dhb;
            // rev-gfnff P3 (Claude Generated, Sep 23, 2026): a half-order (2c-3e) row keeps the
            // Morse-type inner wall instead of the cap. The extra electron in sigma* is what makes
            // X2- repel at compression where X2 still binds, and no other term knows the electron
            // count; the plain repulsion term (identical for X2 and X2-) is +51 kcal/mol at
            // Cl2- r = 1.52 A against a reference of +183. Blended in by the half-order weight u,
            // so an order >= 1 (u = 0, every existing bond) is bit-identical.
            if (wp.uncap > 0.0) {
                const double u = wp.uncap;
                const double wu = -wp.D * (2.0 * y - y * y);
                const double dwu = -wp.D * (2.0 - 2.0 * y) * dy_dx;
                well = (1.0 - u) * well + u * wu;
                dwell_dx = (1.0 - u) * dwell_dx + u * dwu;
                if (dy_dhb != 0.0)
                    dwell_dhb = (1.0 - u) * dwell_dhb + u * (-wp.D * (2.0 - 2.0 * y) * dy_dhb);
            }
            new_form = true;
        }
        // 5c (Oct 17, 2026): a fading well carries the term weight whatever its form, so that it is
        // ~0 where the scan drops it (w < rev_bo_break). `own_decay` = the new-form branch without w.
        const bool fade_w = new_form && !self_weighted && bond.rev_fading && m_rev.fading_well_weight && m_rev.enabled && m_rev.bond_weight;
        const bool own_decay = new_form && !fade_w;
        energy = own_decay ? well : well * w;
        // Diagnostic (Claude Generated, Sep 26, 2026; _log/PI_STAR_STATUS.md section 12): the
        // RUNTIME well inputs, in particular r0_ij AFTER the stage-3a(i) pair-CN correction, which
        // the dev_bonddump r0_dyn does not include. Zero cost unless -gfnff.dev_welldump is set (former CURCUMA_WELLDUMP).
        static const bool s_welldump = curcuma::gfnff::devflag("dev_welldump");
        if (s_welldump)
            fmt::print("WELLDUMP {}-{} r={:.6f} r0={:.6f} fc={:.6f} alpha={:.6f} form={} well={:.10f} w={:.6f} E={:.10f}\n",
                       bond.i + 1, bond.j + 1, rij, r0_ij, k_b, alpha_orig,
                       new_form ? m_rev_well[idx].form : 0, well, w, energy);
        // rev-gfnff stage 3a(ii) (Claude Generated, Sep 2026): valence share.
        //     E = -k_b e^{-a dr^2} w c,     c = 1/2 (f_i + f_j),
        //     f_i = clip((Val_i - sum_{k != j} w_ik) / w_ij, 0, 1),
        // w_ij is the pair's OWN term weight, so f_i reads how much of atom i's valence the OTHER
        // partners already claim. A lone bond always has f > 1 (sum = 0) and a saturated
        // equilibrium atom has sum_{k != j} w = (n_i - 1) w < Val_i - w at w <= 1, so both are
        // clipped to exactly 1 and the equilibrium term stays bit-identical. It bites where two
        // partners share one valence (the exchange transition state), where the two wells then add
        // to one well's worth instead of two. Zero element data: the clip width is the unit
        // interval itself (shareClip) and Val_i is the over-coordination term's own valence table,
        // made hypervalent-correct by the settled-partner count (see prepareValenceShare).
        // What the share factor multiplies: the delivered Gaussian TIMES the term weight, or the
        // new well form on its own. Every dE/d(share input) below is this number times a purely
        // share-side derivative, so the two well forms share one code path from here on.
        const double base = energy;
        double cshare = 1.0, dcdw = 0.0;
        // Claude Generated (Nov 14, 2026, TODO #35): a pair outside the share (metal end,
        // RevSettings::share_metal_pairs false) keeps c = 1 and feeds no share derivative.
        const bool share_skip = idx < static_cast<int>(m_rev_share_skip.size()) && m_rev_share_skip[idx];
        if (rev_share && !share_skip && w > 1e-12 && idx < static_cast<int>(m_rev_share_g.size())) {
            const double inv = 1.0 / w;
            // the "K" of the share formulas below is base/w: the share's own derivatives carry a
            // 1/w (f_i has w in its denominator), which is a property of the share, not the well.
            // For the delivered Gaussian that is the well itself - written that way rather than as
            // base*inv, because (K*w)*(1/w) is NOT bitwise K and the react MD amplifies one ulp
            // (Known Issue #33): measured, the round trip alone moved the 20-cell grid from 1186
            // to 1263 rebuilds.
            const double Kshare = own_decay ? base * inv : well;
            // rev-gfnff stage 3a(ii) Sep 14, 2026: g = the genuineness of THIS pair (the smooth
            // 1,3 proxy, m_bonds order). It enters twice - the pair claims only w g of valence on
            // each end (so it is inside the sums, built by prepareValenceShare), and its own well
            // is multiplied by c = 1 - g (1 - (f_i + f_j)/2): g = 1 gives the plain share, g = 0
            // (a 1,3 contact) leaves the well exactly as it is.
            const double g = m_rev_share_g[idx];
            if (rev_share_conserving) {
                // rev-gfnff 3a(ii) "conserving" (Claude Generated, Sep 18, 2026, FABLE_REVIEW_2
                // A.5): f is a PER-ATOM factor, f_i = min(1, Val_i/S_i), and the pair takes the
                // PRODUCT. Both f and df/dS come from prepareConservingShare; the pair's own w
                // enters only through S_i, which the Lambda pass of applyValenceShareGradient
                // already carries, so there is no dc/dw term here and no settled-count channel.
                const double fi = m_rev_share_f(bond.i), fj = m_rev_share_f(bond.j);
                cshare = 1.0 - g * (1.0 - fi * fj);
                energy *= cshare;
                if (m_do_gradient) {
                    // dE/dS_i = (dE/df_i) (df_i/dS_i) = base g f_j * dfdS_i - stored directly as
                    // dE/d sum_i, which is what the Lambda pass multiplies by g_p dw/dr.
                    acc.dEdshare(bond.i) += base * g * fj * m_rev_share_dfdS(bond.i);
                    acc.dEdshare(bond.j) += base * g * fi * m_rev_share_dfdS(bond.j);
                    // dE/dg at fixed sums: c = 1 - g (1 - f_i f_j)
                    m_rev_share_dg[idx] += base * (-(1.0 - fi * fj));
                }
            } else {
            const double gi = (m_rev_share_val(bond.i) - m_rev_share_sum(bond.i) + w * g) * inv;
            const double gj = (m_rev_share_val(bond.j) - m_rev_share_sum(bond.j) + w * g) * inv;
            const double fi = shareClip(gi), fj = shareClip(gj);
            cshare = 1.0 - g * (1.0 - 0.5 * (fi + fj));
            energy *= cshare;
            if (m_do_gradient) {
                const double di = shareClipD(gi), dj = shareClipD(gj);
                // Claude Generated (Sep 13, 2026): d c / d w at fixed SUMS - the sum's own
                // w-dependence is supplied by the Lambda pass of applyValenceShareGradient.
                // With u_i = (Val_i - sum_i + w g)/w = (Val_i - sum_i)/w + g at constant sum_i,
                // du_i/dw = -(u_i - g)/w, and c = 1 - g (1 - (f_i + f_j)/2) carries the g in front:
                //     dc/dw = -(g/2) [ f_i'(u_i - g) + f_j'(u_j - g) ] / w.
                // The "sums free" form -g_i/w (the earlier code, whose comment already claimed
                // "fixed sums") double-counts Lambda: at the rkt06 exchange TS the analytic
                // gradient was then 0.4 % short of the FD of the share energy (1.4e-04 vs
                // 4.7e-06 Eh/Angstrom after the fix).
                dcdw = -0.5 * g * (di * (gi - g) + dj * (gj - g)) * inv;
                // dE_pair/d sum_i = -Kshare g f_i' / 2 (the pair's own S does not enter its own
                // sum, so no extra own-pair term here)
                acc.dEdshare(bond.i) += -0.5 * Kshare * g * di;
                acc.dEdshare(bond.j) += -0.5 * Kshare * g * dj;
                // dE_pair/d g = K w d c/d g, with f_i = clip((Val_i - sum_i)/w + g) so that
                // d f_i/d g = f_i' = shareClipD(g_i) = di:
                //     d c/d g = -(1 - (f_i + f_j)/2) + (g/2)(di + dj).
                // The g-dependence of the SUMS is the second half of the same derivative and is
                // applied in applyValenceShareGradient (it spans three atoms).
                m_rev_share_dg[idx] += base * (-(1.0 - 0.5 * (fi + fj)) + 0.5 * g * (di + dj));
            }
            }
        }
        acc.energy.bond += energy;
        // Claude Generated (Sep 14, 2026): CURCUMA_SHAREDUMP=1 also prints the per-pair WELL DEPTH
        // D_p = -k_b e^{-a dr^2} w (positive) next to the share factor it is multiplied by. The
        // prepareValenceShare() dump above cannot print it: the dynamic r0 (and hence the Gaussian)
        // is formed here, not there. D_p and the per-atom budget Val are the two inputs the
        // offline QP prototype of FABLE_BOND_STATE 3.2 needs. Env-gated, zero cost when unset;
        // with -threads 1 the order is the bond-list order.
        if (s_share_dump)
            CurcumaLogger::result(fmt::format(
                "shareD {:3d} {:3d}-{:3d} r {:9.5f} D {:14.8f} w {:9.6f} c {:9.6f} E {:14.8f}",
                idx, bond.i + 1, bond.j + 1, rij, -base, w, cshare, energy));

        if (m_do_gradient) {
            // d(w E_gauss)/dr = w dE_gauss/dr + E_gauss dw/dr, E_gauss = energy / w.
            // Only the first part depends on r0 and therefore on CN: dEdr stays the
            // Gaussian derivative for the chain rule below, the weight part goes to the
            // Cartesian gradient directly.
            // dE/dr at fixed w and c. Both well forms depend on r only through x = r - r0, so
            // this is also -dE/dr0 and the CN chain rule below is unchanged.
            // Same ulp caveat as Kshare above: for the Gaussian the delivered association
            // (-2 alpha dr) * energy is kept verbatim, which is bitwise what it always was.
            double dEdr = own_decay ? (dwell_dx * cshare) : (fade_w ? (dwell_dx * w * cshare) : (-2.0 * alpha * dr * energy));
            // dE/dr through the term weight. Delivered: E = K w c, so dE/dw = K (c + w dc/dw).
            // New forms: E = well c and the weight is NOT on the well, so only the share's own
            // dc/dw survives, dE/dw = base dc/dw.
            double dEdw = own_decay ? (dcdw != 0.0 ? base * dcdw : 0.0)
                                   : well * (cshare + (dcdw != 0.0 ? w * dcdw : 0.0));
            // sigmapi (Nov 18, 2026): the weight sits inside the well (Gaussian core), so dE/dw gains c * d well/dw.
            if (self_weighted)
                dEdw += cshare * dwell_dw;
            double dEdr_cart = dEdr + ((w != 1.0 || dwdr != 0.0) ? dEdw * dwdr : 0.0);
            acc.gradient.row(bond.i) += dEdr_cart * derivate.row(0);
            acc.gradient.row(bond.j) += dEdr_cart * derivate.row(1);
            if constexpr (VIRIAL) {  // N1: d = x_i - x_j (frame), G_i = dEdr_cart * derivate.row(0)
                const Eigen::Vector3d d(vi(0) - vj(0), vi(1) - vj(1), vi(2) - vj(2));
                const Eigen::Vector3d gi = dEdr_cart * Eigen::Vector3d(derivate(0, 0), derivate(0, 1), derivate(0, 2));
                virialPair(acc.virial.bond, d, gi);
            }

            // HB alpha-modulation chain-rule gradient. Not applicable to the new well forms:
            // they do not use the modulated alpha (see prepareWellForms), so there is nothing to
            // differentiate - and applying the Gaussian's dE/d hb_cn_H to them would be wrong.
            // G0 'mixed' (Nov 17, 2026): an HB-softened MG well (rev_well_mixed_hb) has its own dE/d hb_cn_H, the well's
            // derivative times what multiplies the well afterwards (w for a fading well, and the share factor c).
            if (bond.nr_hb >= 1 && (!new_form || dwell_dhb != 0.0)) {
                constexpr double t1 = 0.1;
                double zz = !new_form ? t1 * alpha_orig * dr * dr * energy
                                      : dwell_dhb * (own_decay ? 1.0 : w) * cshare;
                int H = (m_atom_types[bond.i] == 1) ? bond.i : bond.j;
                // bridge-ring rule (Nov 18, 2026): an HB-softened mixed H-O core counts only the contacts that are not
                // skipped, so its dE/d hb_cn_H acts on those entries only (the Gaussian and the form-6 core keep all)
                const bool ring_rule = new_form && !m_hb_soft_skip.empty() && idx < static_cast<int>(m_rev_well.size())
                                       && m_rev_well[idx].hb_soft && m_rev_well[idx].form != 6;
                if (H + 1 < static_cast<int>(m_hb_grad_offsets.size())) {
                    for (int k = m_hb_grad_offsets[H]; k < m_hb_grad_offsets[H + 1]; ++k) {
                        if (ring_rule && m_hb_soft_skip[m_hb_grad_list[k]])
                            continue;
                        const auto& hbg = m_hb_grad_entries[m_hb_grad_list[k]];
                        acc.gradient.row(H) += zz * hbg.dCN_dH.transpose();
                        acc.gradient.row(hbg.B_atom) += zz * hbg.dCN_dB.transpose();
                        if constexpr (VIRIAL) {  // N1: B as the image next to H (computeHBCoordinationNumbers); G_B = zz dCN_dB
                            double d0 = m_geometry(hbg.B_atom, 0) - m_geometry(H, 0);
                            double d1 = m_geometry(hbg.B_atom, 1) - m_geometry(H, 1);
                            double d2 = m_geometry(hbg.B_atom, 2) - m_geometry(H, 2);
                            if (pbc)
                                wsMinimumImage(m_cell_bohr, d0, d1, d2);
                            virialPair(acc.virial.bond, Eigen::Vector3d(d0, d1, d2), Eigen::Vector3d(zz * hbg.dCN_dB));
                        }
                    }
                }
            }

            // Bond dr0/dCN chain-rule contribution
            if (use_dynamic_r0 && bond.z_i > 0 && bond.z_j > 0) {
                double yy = -dEdr;
                acc.dEdcn(bond.i) += yy * bond.ff * bond.cnfak_i;
                acc.dEdcn(bond.j) += yy * bond.ff * bond.cnfak_j;
                acc.dEdcn_bond(bond.i) += yy * bond.ff * bond.cnfak_i;
                acc.dEdcn_bond(bond.j) += yy * bond.ff * bond.cnfak_j;

                // rev-gfnff stage 3a(i): with CN_i' = CN_i - cn_ij(r) + 1 the CN chain rule above
                // still supplies dE/dCN * dCN_i/dx (which contains the pair's own contribution),
                // so only its pair part has to be removed again: dCN_i'/dx = dCN_i/dx - d cn_ij/dx,
                // with d cn_ij/dx_i = +(dcn/dr) * d r/dx_i. The same dE/dCN coefficient is used,
                // hence dE/dx_i = -(dE/dCN_i + dE/dCN_j) * (dcn/dr) * dr/dx_i.
                if (rev_cn_pair && dcpair_dr != 0.0) {
                    const double coef = -(yy * bond.ff * (bond.cnfak_i + bond.cnfak_j)) * dcpair_dr;
                    acc.gradient.row(bond.i) += coef * derivate.row(0);
                    acc.gradient.row(bond.j) += coef * derivate.row(1);
                    if constexpr (VIRIAL) {  // merge (Nov 2026): same pair vector as the bond itself
                        const Eigen::Vector3d d(vi(0) - vj(0), vi(1) - vj(1), vi(2) - vj(2));
                        virialPair(acc.virial.bond, d, coef * Eigen::Vector3d(derivate(0, 0), derivate(0, 1), derivate(0, 2)));
                    }
                }
            }
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_bond += (acc.gradient - grad_before);
}

// ============================================================================
// Angle Bending (GFN-FF cosine + distance damping)
// Reference: Fortran gfnff_engrad.F90:857-916
// ============================================================================

template <bool VIRIAL>
void FFWorkspace::calcAnglesImpl(FFAccumulator& acc, const std::vector<Angle>& list, std::pair<int, int> range)
{
    auto [begin, end] = range;
    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    const double pi = 3.14159265358979323846;
    const double linear_threshold = 1.0e-6;
    const double atcuta = tables().gen.atcuta; // runtime table (Sep 2026)
    constexpr double rcov_scale_angle = 4.0 / 3.0;

    auto get_rcov_bohr = [&](int atomic_number) -> double {
        if (atomic_number >= 1 && atomic_number <= static_cast<int>(GFNFFParameters::covalent_rad_d3.size()))
            return GFNFFParameters::covalent_rad_d3[atomic_number - 1] * rcov_scale_angle;
        return 1.0 * GFNFFParameters::gfnff_aatoau * rcov_scale_angle;
    };

    // Nov 2026 (A4a): with a cell the positions come from the local image frame (slots 0, 1, 2 =
    // i, j, k; i and k next to the centre j), see placeMinimumImage(). Gradient rows below still
    // use angle.i/j/k.
    const bool pbc = m_cell_bohr.active;
    GeoGradMatrix loc;
    if (pbc) loc.resize(3, 3);
    const GeoGradMatrix& G = pbc ? loc : m_geometry;
    typename VirialRowsOf<VIRIAL>::type rows;  // N1

    for (int idx = begin; idx < end; ++idx) {
        const auto& angle = list[idx];
        int si = angle.i, sj = angle.j, sk = angle.k;
        if (pbc) {
            loc.row(1) = m_geometry.row(angle.j);
            placeMinimumImage(m_cell_bohr, m_geometry, loc, 0, angle.i, 1);
            placeMinimumImage(m_cell_bohr, m_geometry, loc, 2, angle.k, 1);
            si = 0; sj = 1; sk = 2;
        }
        auto i = G.row(si);
        auto j = G.row(sj);
        auto k = G.row(sk);
        Matrix derivate;
        double costheta = UFF::AngleBending(i, j, k, derivate, m_do_gradient);
        costheta = std::max(-1.0, std::min(1.0, costheta));

        double theta = std::acos(costheta);
        double theta0 = angle.theta0_ijk;
        double k_ijk = angle.fc;
        double energy, dedtheta;

        if (std::abs(pi - theta0) < linear_threshold) {
            double dtheta = theta - theta0;
            energy = k_ijk * dtheta * dtheta;
            dedtheta = 2.0 * k_ijk * dtheta;
        } else {
            double costheta0 = std::cos(theta0);
            double dcostheta = costheta - costheta0;
            energy = k_ijk * dcostheta * dcostheta;
            double sintheta = std::sin(theta);
            dedtheta = 2.0 * k_ijk * sintheta * (costheta0 - costheta);
        }

        double r_ij_sq = (i - j).squaredNorm();
        double r_jk_sq = (k - j).squaredNorm();

        double rcov_i = get_rcov_bohr(m_atom_types[angle.i]);
        double rcov_j = get_rcov_bohr(m_atom_types[angle.j]);
        double rcov_k = get_rcov_bohr(m_atom_types[angle.k]);

        double rcut_ij_sq = atcuta * (rcov_i + rcov_j) * (rcov_i + rcov_j);
        double rcut_jk_sq = atcuta * (rcov_j + rcov_k) * (rcov_j + rcov_k);

        double rr_ij = (r_ij_sq / rcut_ij_sq); rr_ij = rr_ij * rr_ij;
        double rr_jk = (r_jk_sq / rcut_jk_sq); rr_jk = rr_jk * rr_jk;

        double damp_ij = 1.0 / (1.0 + rr_ij);
        double damp_jk = 1.0 / (1.0 + rr_jk);

        double damp2ij = (r_ij_sq > 1e-8) ? -2.0 * 2.0 * rr_ij / (r_ij_sq * (1.0 + rr_ij) * (1.0 + rr_ij)) : 0.0;
        double damp2jk = (r_jk_sq > 1e-8) ? -2.0 * 2.0 * rr_jk / (r_jk_sq * (1.0 + rr_jk) * (1.0 + rr_jk)) : 0.0;

        // rev-gfnff stage 1 (Sep 2026): each bond of the angle contributes its continuous
        // bond order as an extra factor; damp2 stays "(d factor/dr)/r" so the gradient code
        // below is unchanged.
        if (m_rev.enabled && m_rev.term_weights) {
            double r_ij = std::sqrt(r_ij_sq), r_jk = std::sqrt(r_jk_sq);
            double dw_ij = 0.0, dw_jk = 0.0;
            double w_ij = revWeight(angle.i, angle.j, r_ij, &dw_ij);
            double w_jk = revWeight(angle.j, angle.k, r_jk, &dw_jk);
            damp2ij = damp2ij * w_ij + damp_ij * dw_ij / std::max(r_ij, 1e-8);
            damp2jk = damp2jk * w_jk + damp_jk * dw_jk / std::max(r_jk, 1e-8);
            damp_ij *= w_ij;
            damp_jk *= w_jk;
        }
        double damp = damp_ij * damp_jk;

        acc.energy.angle += energy * damp;

        if (m_do_gradient) {
            // Claude Generated (Mar 2026): Use intermediate Vector to force column orientation
            // Mixing derivate.row() (1×3 row) with VectorXd (3×1 column) in += is undefined
            // in Eigen. Force all to column vectors first, matching ForceFieldThread pattern.
            Vector vab = (i - j).transpose();
            Vector vcb = (k - j).transpose();

            Vector term1 = energy * damp2ij * damp_jk * vab;
            Vector term2 = energy * damp2jk * damp_ij * vcb;

            Vector grad_i = dedtheta * damp * Vector(derivate.row(0));
            Vector grad_j = dedtheta * damp * Vector(derivate.row(1));
            Vector grad_k = dedtheta * damp * Vector(derivate.row(2));

            if constexpr (VIRIAL) {  // N1: frame positions i, j, k against the rows written below
                rows.begin();
                rows.add(angle.i, Eigen::Vector3d(i.transpose()), acc.gradient);
                rows.add(angle.j, Eigen::Vector3d(j.transpose()), acc.gradient);
                rows.add(angle.k, Eigen::Vector3d(k.transpose()), acc.gradient);
            }
            acc.gradient.row(angle.i) += (grad_i + term1).transpose();
            acc.gradient.row(angle.j) += (grad_j - term1 - term2).transpose();
            acc.gradient.row(angle.k) += (grad_k + term2).transpose();
            if constexpr (VIRIAL)
                rows.finish(acc.gradient, acc.virial.angle);
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_angle += (acc.gradient - grad_before);
}

// ============================================================================
// Dihedral Torsion (GFN-FF with distance damping)
// Reference: Fortran gfnff_engrad.F90:1041-1122
// ============================================================================

/* Claude Generated (Nov 2026, rev-gfnff, opt-in rev_linear_guard; docs/REV_GFNFF_REACT_HEAT_2026-11-19.md).
 * Linear-angle guard of the torsion and inversion terms. A dihedral angle is undefined when three consecutive
 * atoms of its quartet are collinear (|v1 x v2| = 0), an out-of-plane angle when the centre lies on the line of
 * two neighbours (|re x rd| = 0). The GFN-FF energy V (1 + cos(n (phi - phi0) + pi)) is bounded but jumps across
 * that line, and d phi / d r grows as 1 / (r sin theta) (gfnff_helpers.f90 dphidr, domegadr: same form), so the
 * force is unbounded while the energy is not. The reference never builds such a term: chktors (gfnff_ini2.f90)
 * drops a torsion with a bond angle above 170 degrees at set-up, and static topologies do not reach the line.
 * With react topologies at high temperature it is reached (measured: N-C-O at 179.998 degrees, 2.8e3 Eh/A).
 * The guard is the continuous form of chktors: the term is multiplied by
 *     f(s2) = 1 for s2 >= s2a,   f = 3 u^2 - 2 u^3, u = s2 / s2a, below,
 * s2 = sin^2 of the angle between a and b, s2a = sin^2(rev_linear_guard_angle). f is C1 at s2a, and the force
 * f dE/dphi dphi/dr ~ u^2 / sin theta stays bounded (-> 0) at the line. Returns f and df/da, df/db. */
namespace {
struct LinearGuard {
    double f = 1.0;
    Eigen::Vector3d da = Eigen::Vector3d::Zero(), db = Eigen::Vector3d::Zero();
};
inline LinearGuard linearGuard(const Eigen::Vector3d& a, const Eigen::Vector3d& b, double s2a)
{
    LinearGuard g;
    const double aa = a.squaredNorm(), bb = b.squaredNorm(), ab = a.dot(b);
    if (aa <= 0.0 || bb <= 0.0)
        return g;
    const double c2 = ab * ab / (aa * bb);
    const double s2 = 1.0 - c2;
    if (s2 >= s2a)
        return g;
    const double u = std::max(s2, 0.0) / s2a;
    g.f = u * u * (3.0 - 2.0 * u);
    const double dfds2 = 6.0 * u * (1.0 - u) / s2a;
    // ds2/da = -d(c2)/da, c2 = ab^2 / (aa bb)
    g.da = -dfds2 * ((2.0 * ab / (aa * bb)) * b - (2.0 * c2 / aa) * a);
    g.db = -dfds2 * ((2.0 * ab / (aa * bb)) * a - (2.0 * c2 / bb) * b);
    return g;
}
} // namespace

template <bool VIRIAL>
void FFWorkspace::calcDihedralsImpl(FFAccumulator& acc, const std::vector<Dihedral>& list, std::pair<int, int> range)
{
    auto [begin, end] = range;
    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    const double atcutt = tables().gen.atcutt;         // runtime tables (Sep 2026)
    const double atcutt_nci = tables().gen.atcutt_nci;
    constexpr double rcov_scale_tors = 4.0 / 3.0;

    auto get_rcov_bohr = [&](int atomic_number) -> double {
        if (atomic_number >= 1 && atomic_number <= static_cast<int>(GFNFFParameters::covalent_rad_d3.size()))
            return GFNFFParameters::covalent_rad_d3[atomic_number - 1] * rcov_scale_tors;
        return 1.0 * GFNFFParameters::gfnff_aatoau * rcov_scale_tors;
    };

    // Nov 2026 (A4a): local image frame with a cell (slots 0..3 = i, j, k, l), placeChainOfFour()
    const bool pbc = m_cell_bohr.active;
    GeoGradMatrix loc;
    if (pbc) loc.resize(4, 3);
    const GeoGradMatrix& G = pbc ? loc : m_geometry;
    typename VirialRowsOf<VIRIAL>::type rows;  // N1

    for (int idx = begin; idx < end; ++idx) {
        const auto& dih = list[idx];
        int si = dih.i, sj = dih.j, sk = dih.k, sl = dih.l;
        if (pbc) {
            placeChainOfFour(m_cell_bohr, m_geometry, loc, dih.i, dih.j, dih.k, dih.l);
            si = 0; sj = 1; sk = 2; sl = 3;
        }

        Matrix derivate;
        double phi = GFNFF_Geometry::calculateDihedralAngle(
            G.row(si).transpose(),
            G.row(sj).transpose(),
            G.row(sk).transpose(),
            G.row(sl).transpose(),
            derivate, m_do_gradient);

        double V = dih.V;
        double n = dih.n;
        double phi0 = dih.phi0;
        // Primary torsion: E = V * (1 + cos(n*(phi - phi0) + pi)) * damp
        // Reference: gfnff_engrad.F90:1268 — c1 = n*(phi-phi0) + pi
        double c1 = n * (phi - phi0) + M_PI;
        double energy = V * (1.0 + std::cos(c1));

        // Three-bond distance damping
        Eigen::Vector3d ri = G.row(si).transpose();
        Eigen::Vector3d rj = G.row(sj).transpose();
        Eigen::Vector3d rk = G.row(sk).transpose();
        Eigen::Vector3d rl = G.row(sl).transpose();

        double r_ij_sq = (ri - rj).squaredNorm();
        double r_jk_sq = (rj - rk).squaredNorm();
        double r_kl_sq = (rk - rl).squaredNorm();

        double atcut = dih.is_nci ? atcutt_nci : atcutt;

        double rcov_i = get_rcov_bohr(m_atom_types[dih.i]);
        double rcov_j = get_rcov_bohr(m_atom_types[dih.j]);
        double rcov_k = get_rcov_bohr(m_atom_types[dih.k]);
        double rcov_l = get_rcov_bohr(m_atom_types[dih.l]);

        double rcut_ij = atcut * (rcov_i + rcov_j) * (rcov_i + rcov_j);
        double rcut_jk = atcut * (rcov_j + rcov_k) * (rcov_j + rcov_k);
        double rcut_kl = atcut * (rcov_k + rcov_l) * (rcov_k + rcov_l);

        double rr_ij = (r_ij_sq / rcut_ij); rr_ij *= rr_ij;
        double rr_jk = (r_jk_sq / rcut_jk); rr_jk *= rr_jk;
        double rr_kl = (r_kl_sq / rcut_kl); rr_kl *= rr_kl;

        double damp_ij = 1.0 / (1.0 + rr_ij);
        double damp_jk = 1.0 / (1.0 + rr_jk);
        double damp_kl = 1.0 / (1.0 + rr_kl);
        double damp2ij = (r_ij_sq > 1e-8) ? -4.0 * rr_ij / (r_ij_sq * (1.0 + rr_ij) * (1.0 + rr_ij)) : 0.0;
        double damp2jk = (r_jk_sq > 1e-8) ? -4.0 * rr_jk / (r_jk_sq * (1.0 + rr_jk) * (1.0 + rr_jk)) : 0.0;
        double damp2kl = (r_kl_sq > 1e-8) ? -4.0 * rr_kl / (r_kl_sq * (1.0 + rr_kl) * (1.0 + rr_kl)) : 0.0;
        int rev_extra_i = -1, rev_extra_l = -1;
        int rev_slot_i = -1, rev_slot_l = -1;  // merge (Nov 2026): frame slots of the bonded partners
        double rev_d1 = 0.0, rev_d3 = 0.0, rev_r1 = 0.0, rev_r3 = 0.0, rev_w1 = 1.0, rev_w3 = 1.0, rev_damp0_ij = 0.0, rev_damp0_kl = 0.0;
        if (m_rev.enabled && m_rev.term_weights) { // rev-gfnff stage 1 (Sep 2026), see calcAngles
            double r1 = std::sqrt(r_ij_sq), r2 = std::sqrt(r_jk_sq), r3 = std::sqrt(r_kl_sq);
            double d1 = 0.0, d2 = 0.0, d3 = 0.0;
            // The stored quartet is NOT the bonded chain: the central bond is j-k, but the outer
            // atoms hang crosswise (i on k, l on j; the GFN-FF damping deliberately uses the
            // 1,3 distances i-j and k-l). The rev weight of an outer atom must be the weight of
            // its BOND, so it is taken from the bonded partner (Sep 12, 2026: with the wrong pairs
            // the weights were 0.5-0.96 at equilibrium and halved caffeine's torsion term).
            const int pi = m_bonded_pairs.count({ dih.i, dih.k }) ? dih.k : dih.j;
            const int pl = m_bonded_pairs.count({ dih.l, dih.j }) ? dih.j : dih.k;
            // without a cell the slot is the atom index and G is m_geometry (the former expression)
            rev_slot_i = (pi == dih.k) ? sk : sj;
            rev_slot_l = (pl == dih.j) ? sj : sk;
            const double r1b = (G.row(si) - G.row(rev_slot_i)).norm();
            const double r3b = (G.row(sl) - G.row(rev_slot_l)).norm();
            double w1 = revWeight(dih.i, pi, r1b, &d1), w2 = revWeight(dih.j, dih.k, r2, &d2), w3 = revWeight(dih.l, pl, r3b, &d3);
            (void)r1; (void)r3;
            // d w1 / d r acts on the bond i-pi, not on i-j: fold it into the Cartesian gradient of
            // that pair directly (below) and keep damp2 for the j-k chain-rule only
            damp2jk = damp2jk * w2 + damp_jk * d2 / std::max(r2, 1e-8);
            damp2ij *= w1; damp2kl *= w3;
            rev_extra_i = pi; rev_extra_l = pl; rev_d1 = d1; rev_d3 = d3; rev_r1 = r1b; rev_r3 = r3b; rev_w1 = w1; rev_w3 = w3;
            rev_damp0_ij = damp_ij; rev_damp0_kl = damp_kl;
            damp_ij *= w1; damp_jk *= w2; damp_kl *= w3;
        }
        double damp = damp_ij * damp_jk * damp_kl;

        // rev_linear_guard (Claude Generated, Nov 2026): see linearGuard(); off or f = 1: the former statements
        LinearGuard lg1, lg2;
        double lgF = 1.0;
        if (m_rev.enabled && m_rev.linear_guard) {
            lg1 = linearGuard(rj - ri, rk - rj, m_rev.linear_guard_s2);
            lg2 = linearGuard(rk - rj, rl - rk, m_rev.linear_guard_s2);
            lgF = lg1.f * lg2.f;
        }
        const bool lg_on = lgF < 1.0;
        if (lg_on)
            acc.energy.dihedral += energy * damp * lgF;
        else
            acc.energy.dihedral += energy * damp;

        if (m_do_gradient) {
            double dEdphi = -V * n * std::sin(c1) * damp;

            if constexpr (VIRIAL) {  // N1 (the rev partners pi, pl are among j, k)
                rows.begin();
                rows.add(dih.i, ri, acc.gradient);
                rows.add(dih.j, rj, acc.gradient);
                rows.add(dih.k, rk, acc.gradient);
                rows.add(dih.l, rl, acc.gradient);
            }
            Eigen::Matrix<double, 4, 3> lg_snap;
            if (lg_on) {
                lg_snap.row(0) = acc.gradient.row(dih.i);
                lg_snap.row(1) = acc.gradient.row(dih.j);
                lg_snap.row(2) = acc.gradient.row(dih.k);
                lg_snap.row(3) = acc.gradient.row(dih.l);
            }
            // derivate.row() is 1×3: no .transpose() needed for row() +=
            acc.gradient.row(dih.i) += dEdphi * derivate.row(0);
            acc.gradient.row(dih.j) += dEdphi * derivate.row(1);
            acc.gradient.row(dih.k) += dEdphi * derivate.row(2);
            acc.gradient.row(dih.l) += dEdphi * derivate.row(3);

            // Damping gradient terms (damp2 = (d factor/dr)/r, bond weights included above)

            Eigen::Vector3d vij = ri - rj;
            Eigen::Vector3d vjk = rj - rk;
            Eigen::Vector3d vkl = rk - rl;

            Eigen::Vector3d t1 = energy * damp2ij * damp_jk * damp_kl * vij;
            Eigen::Vector3d t2 = energy * damp_ij * damp2jk * damp_kl * vjk;
            Eigen::Vector3d t3 = energy * damp_ij * damp_jk * damp2kl * vkl;

            // .transpose() converts Vector3d (3×1) to RowVector (1×3) for row() +=
            acc.gradient.row(dih.i) += t1.transpose();
            acc.gradient.row(dih.j) += (-t1 + t2).transpose();
            acc.gradient.row(dih.k) += (-t2 + t3).transpose();
            acc.gradient.row(dih.l) += (-t3).transpose();
            if (rev_extra_i >= 0) { // d w1 / d r on the bond i-pi and d w3 / d r on l-pl (rev-gfnff, Sep 12, 2026)
                if (rev_r1 > 1e-8) {
                    const double f1 = energy * rev_damp0_ij * damp_jk * damp_kl * rev_d1 / rev_r1;
                    Eigen::Vector3d g1 = f1 * (G.row(si) - G.row(rev_slot_i)).transpose();
                    acc.gradient.row(dih.i) += g1.transpose();
                    acc.gradient.row(rev_extra_i) -= g1.transpose();
                }
                if (rev_r3 > 1e-8) {
                    const double f3 = energy * damp_ij * damp_jk * rev_damp0_kl * rev_d3 / rev_r3;
                    Eigen::Vector3d g3 = f3 * (G.row(sl) - G.row(rev_slot_l)).transpose();
                    acc.gradient.row(dih.l) += g3.transpose();
                    acc.gradient.row(rev_extra_l) -= g3.transpose();
                }
            }
            if (lg_on) { // rev_linear_guard: scale the term's own gradient by F, add E dF/dr (all four atoms distinct)
                const int lg_at[4] = { dih.i, dih.j, dih.k, dih.l };
                for (int q = 0; q < 4; ++q)
                    acc.gradient.row(lg_at[q]) = lg_snap.row(q) + lgF * (acc.gradient.row(lg_at[q]) - lg_snap.row(q));
                const double E0 = energy * damp;
                const Eigen::Vector3d g1a = E0 * lg2.f * lg1.da, g1b = E0 * lg2.f * lg1.db;
                const Eigen::Vector3d g2a = E0 * lg1.f * lg2.da, g2b = E0 * lg1.f * lg2.db;
                acc.gradient.row(dih.i) -= g1a.transpose();
                acc.gradient.row(dih.j) += (g1a - g1b - g2a).transpose();
                acc.gradient.row(dih.k) += (g1b + g2a - g2b).transpose();
                acc.gradient.row(dih.l) += g2b.transpose();
            }
            if constexpr (VIRIAL)
                rows.finish(acc.gradient, acc.virial.dihedral);
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_torsion += (acc.gradient - grad_before);
}

// ============================================================================
// Extra Torsions (sp3-sp3 gauche, same formula)
// ============================================================================

template <bool VIRIAL>
void FFWorkspace::calcExtraTorsionsImpl(FFAccumulator& acc, const std::vector<Dihedral>& list, std::pair<int, int> range)
{
    auto [begin, end] = range;
    if (begin == end) return;

    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    const double atcutt = tables().gen.atcutt; // runtime table (Sep 2026)
    constexpr double rcov_scale_tors = 4.0 / 3.0;

    auto get_rcov_bohr = [&](int atomic_number) -> double {
        if (atomic_number >= 1 && atomic_number <= static_cast<int>(GFNFFParameters::covalent_rad_d3.size()))
            return GFNFFParameters::covalent_rad_d3[atomic_number - 1] * rcov_scale_tors;
        return 1.0 * GFNFFParameters::gfnff_aatoau * rcov_scale_tors;
    };

    // Nov 2026 (A4a): local image frame with a cell, as in calcDihedrals()
    const bool pbc = m_cell_bohr.active;
    GeoGradMatrix loc;
    if (pbc) loc.resize(4, 3);
    const GeoGradMatrix& G = pbc ? loc : m_geometry;
    typename VirialRowsOf<VIRIAL>::type rows;  // N1

    for (int idx = begin; idx < end; ++idx) {
        const auto& dih = list[idx];
        int si = dih.i, sj = dih.j, sk = dih.k, sl = dih.l;
        if (pbc) {
            placeChainOfFour(m_cell_bohr, m_geometry, loc, dih.i, dih.j, dih.k, dih.l);
            si = 0; sj = 1; sk = 2; sl = 3;
        }

        Matrix derivate;
        double phi = GFNFF_Geometry::calculateDihedralAngle(
            G.row(si).transpose(),
            G.row(sj).transpose(),
            G.row(sk).transpose(),
            G.row(sl).transpose(),
            derivate, m_do_gradient);

        double V = dih.V;
        double n = dih.n;
        double phi0 = dih.phi0;
        // Extra torsion: same formula as primary — c1 = n*(phi-phi0) + π
        // Reference: gfnff_engrad.F90:1268 — ALL torsions with tlist(5)>0 use +π
        double c1 = n * (phi - phi0) + M_PI;
        double energy = V * (1.0 + std::cos(c1));

        Eigen::Vector3d ri = G.row(si).transpose();
        Eigen::Vector3d rj = G.row(sj).transpose();
        Eigen::Vector3d rk = G.row(sk).transpose();
        Eigen::Vector3d rl = G.row(sl).transpose();

        double r_ij_sq = (ri - rj).squaredNorm();
        double r_jk_sq = (rj - rk).squaredNorm();
        double r_kl_sq = (rk - rl).squaredNorm();

        double rcov_i = get_rcov_bohr(m_atom_types[dih.i]);
        double rcov_j = get_rcov_bohr(m_atom_types[dih.j]);
        double rcov_k = get_rcov_bohr(m_atom_types[dih.k]);
        double rcov_l = get_rcov_bohr(m_atom_types[dih.l]);

        double rcut_ij = atcutt * (rcov_i + rcov_j) * (rcov_i + rcov_j);
        double rcut_jk = atcutt * (rcov_j + rcov_k) * (rcov_j + rcov_k);
        double rcut_kl = atcutt * (rcov_k + rcov_l) * (rcov_k + rcov_l);

        double rr_ij = (r_ij_sq / rcut_ij); rr_ij *= rr_ij;
        double rr_jk = (r_jk_sq / rcut_jk); rr_jk *= rr_jk;
        double rr_kl = (r_kl_sq / rcut_kl); rr_kl *= rr_kl;

        double damp_ij = 1.0 / (1.0 + rr_ij);
        double damp_jk = 1.0 / (1.0 + rr_jk);
        double damp_kl = 1.0 / (1.0 + rr_kl);
        double damp2ij = (r_ij_sq > 1e-8) ? -4.0 * rr_ij / (r_ij_sq * (1.0 + rr_ij) * (1.0 + rr_ij)) : 0.0;
        double damp2jk = (r_jk_sq > 1e-8) ? -4.0 * rr_jk / (r_jk_sq * (1.0 + rr_jk) * (1.0 + rr_jk)) : 0.0;
        double damp2kl = (r_kl_sq > 1e-8) ? -4.0 * rr_kl / (r_kl_sq * (1.0 + rr_kl) * (1.0 + rr_kl)) : 0.0;
        int rev_extra_i = -1, rev_extra_l = -1;
        int rev_slot_i = -1, rev_slot_l = -1;  // merge (Nov 2026): frame slots of the bonded partners
        double rev_d1 = 0.0, rev_d3 = 0.0, rev_r1 = 0.0, rev_r3 = 0.0, rev_w1 = 1.0, rev_w3 = 1.0, rev_damp0_ij = 0.0, rev_damp0_kl = 0.0;
        if (m_rev.enabled && m_rev.term_weights) { // rev-gfnff stage 1 (Sep 2026), see calcAngles
            double r1 = std::sqrt(r_ij_sq), r2 = std::sqrt(r_jk_sq), r3 = std::sqrt(r_kl_sq);
            double d1 = 0.0, d2 = 0.0, d3 = 0.0;
            // The stored quartet is NOT the bonded chain: the central bond is j-k, but the outer
            // atoms hang crosswise (i on k, l on j; the GFN-FF damping deliberately uses the
            // 1,3 distances i-j and k-l). The rev weight of an outer atom must be the weight of
            // its BOND, so it is taken from the bonded partner (Sep 12, 2026: with the wrong pairs
            // the weights were 0.5-0.96 at equilibrium and halved caffeine's torsion term).
            const int pi = m_bonded_pairs.count({ dih.i, dih.k }) ? dih.k : dih.j;
            const int pl = m_bonded_pairs.count({ dih.l, dih.j }) ? dih.j : dih.k;
            // without a cell the slot is the atom index and G is m_geometry (the former expression)
            rev_slot_i = (pi == dih.k) ? sk : sj;
            rev_slot_l = (pl == dih.j) ? sj : sk;
            const double r1b = (G.row(si) - G.row(rev_slot_i)).norm();
            const double r3b = (G.row(sl) - G.row(rev_slot_l)).norm();
            double w1 = revWeight(dih.i, pi, r1b, &d1), w2 = revWeight(dih.j, dih.k, r2, &d2), w3 = revWeight(dih.l, pl, r3b, &d3);
            (void)r1; (void)r3;
            // d w1 / d r acts on the bond i-pi, not on i-j: fold it into the Cartesian gradient of
            // that pair directly (below) and keep damp2 for the j-k chain-rule only
            damp2jk = damp2jk * w2 + damp_jk * d2 / std::max(r2, 1e-8);
            damp2ij *= w1; damp2kl *= w3;
            rev_extra_i = pi; rev_extra_l = pl; rev_d1 = d1; rev_d3 = d3; rev_r1 = r1b; rev_r3 = r3b; rev_w1 = w1; rev_w3 = w3;
            rev_damp0_ij = damp_ij; rev_damp0_kl = damp_kl;
            damp_ij *= w1; damp_jk *= w2; damp_kl *= w3;
        }
        double damp = damp_ij * damp_jk * damp_kl;

        // rev_linear_guard (Claude Generated, Nov 2026): see linearGuard(); off or f = 1: the former statements
        LinearGuard lg1, lg2;
        double lgF = 1.0;
        if (m_rev.enabled && m_rev.linear_guard) {
            lg1 = linearGuard(rj - ri, rk - rj, m_rev.linear_guard_s2);
            lg2 = linearGuard(rk - rj, rl - rk, m_rev.linear_guard_s2);
            lgF = lg1.f * lg2.f;
        }
        const bool lg_on = lgF < 1.0;
        if (lg_on)
            acc.energy.dihedral += energy * damp * lgF;
        else
            acc.energy.dihedral += energy * damp;

        if (m_do_gradient) {
            double dEdphi = -V * n * std::sin(c1) * damp;
            if constexpr (VIRIAL) {  // N1 (the rev partners pi, pl are among j, k)
                rows.begin();
                rows.add(dih.i, ri, acc.gradient);
                rows.add(dih.j, rj, acc.gradient);
                rows.add(dih.k, rk, acc.gradient);
                rows.add(dih.l, rl, acc.gradient);
            }
            Eigen::Matrix<double, 4, 3> lg_snap;
            if (lg_on) {
                lg_snap.row(0) = acc.gradient.row(dih.i);
                lg_snap.row(1) = acc.gradient.row(dih.j);
                lg_snap.row(2) = acc.gradient.row(dih.k);
                lg_snap.row(3) = acc.gradient.row(dih.l);
            }
            // derivate.row() is 1×3: no .transpose() needed for row() +=
            acc.gradient.row(dih.i) += dEdphi * derivate.row(0);
            acc.gradient.row(dih.j) += dEdphi * derivate.row(1);
            acc.gradient.row(dih.k) += dEdphi * derivate.row(2);
            acc.gradient.row(dih.l) += dEdphi * derivate.row(3);


            Eigen::Vector3d t1 = energy * damp2ij * damp_jk * damp_kl * (ri - rj);
            Eigen::Vector3d t2 = energy * damp_ij * damp2jk * damp_kl * (rj - rk);
            Eigen::Vector3d t3 = energy * damp_ij * damp_jk * damp2kl * (rk - rl);

            // .transpose() converts Vector3d (3×1) to RowVector (1×3) for row() +=
            acc.gradient.row(dih.i) += t1.transpose();
            acc.gradient.row(dih.j) += (-t1 + t2).transpose();
            acc.gradient.row(dih.k) += (-t2 + t3).transpose();
            acc.gradient.row(dih.l) += (-t3).transpose();
            if (rev_extra_i >= 0) { // d w1 / d r on the bond i-pi and d w3 / d r on l-pl (rev-gfnff, Sep 12, 2026)
                if (rev_r1 > 1e-8) {
                    const double f1 = energy * rev_damp0_ij * damp_jk * damp_kl * rev_d1 / rev_r1;
                    Eigen::Vector3d g1 = f1 * (G.row(si) - G.row(rev_slot_i)).transpose();
                    acc.gradient.row(dih.i) += g1.transpose();
                    acc.gradient.row(rev_extra_i) -= g1.transpose();
                }
                if (rev_r3 > 1e-8) {
                    const double f3 = energy * damp_ij * damp_jk * rev_damp0_kl * rev_d3 / rev_r3;
                    Eigen::Vector3d g3 = f3 * (G.row(sl) - G.row(rev_slot_l)).transpose();
                    acc.gradient.row(dih.l) += g3.transpose();
                    acc.gradient.row(rev_extra_l) -= g3.transpose();
                }
            }
            if (lg_on) { // rev_linear_guard: scale the term's own gradient by F, add E dF/dr (all four atoms distinct)
                const int lg_at[4] = { dih.i, dih.j, dih.k, dih.l };
                for (int q = 0; q < 4; ++q)
                    acc.gradient.row(lg_at[q]) = lg_snap.row(q) + lgF * (acc.gradient.row(lg_at[q]) - lg_snap.row(q));
                const double E0 = energy * damp;
                const Eigen::Vector3d g1a = E0 * lg2.f * lg1.da, g1b = E0 * lg2.f * lg1.db;
                const Eigen::Vector3d g2a = E0 * lg1.f * lg2.da, g2b = E0 * lg1.f * lg2.db;
                acc.gradient.row(dih.i) -= g1a.transpose();
                acc.gradient.row(dih.j) += (g1a - g1b - g2a).transpose();
                acc.gradient.row(dih.k) += (g1b + g2a - g2b).transpose();
                acc.gradient.row(dih.l) += g2b.transpose();
            }
            if constexpr (VIRIAL)
                rows.finish(acc.gradient, acc.virial.dihedral);
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_torsion += (acc.gradient - grad_before);
}

// ============================================================================
// Inversions (out-of-plane bending)
// Reference: ForceFieldThread::CalculateGFNFFInversionContribution
// Uses domegadr analytical derivatives from gfnff_inversions.cpp
// ============================================================================

template <bool VIRIAL>
void FFWorkspace::calcInversionsImpl(FFAccumulator& acc, const std::vector<Inversion>& list, std::pair<int, int> range)
{
    // Claude Generated (Mar 2026): Complete inversion with gradient
    // Ported from ForceFieldThread::CalculateGFNFFInversionContribution
    // Reference: gfnff_engrad.F90:1355-1387
    auto [begin, end] = range;
    if (begin == end) return;

    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    constexpr double rcov_scale = 4.0 / 3.0;

    auto get_rcov = [&](int at) -> double {
        if (at >= 1 && at <= static_cast<int>(GFNFFParameters::covalent_rad_d3.size()))
            return GFNFFParameters::covalent_rad_d3[at - 1] * rcov_scale;
        return 1.0 * GFNFFParameters::gfnff_aatoau * rcov_scale;
    };

    const double atcutt_inv = tables().gen.atcutt; // runtime table (Sep 2026), captured by the lambdas
    auto calc_damp = [atcutt_inv](double rsq, double rcov_a, double rcov_b) -> double {
        double rcut = atcutt_inv * (rcov_a + rcov_b) * (rcov_a + rcov_b);
        double rr = (rsq / rcut) * (rsq / rcut);
        return 1.0 / (1.0 + rr);
    };

    auto calc_ddamp = [atcutt_inv](double r2_val, double rcov_a, double rcov_b) -> double {
        if (r2_val < 1e-8) return 0.0;
        double rcut_val = atcutt_inv * (rcov_a + rcov_b) * (rcov_a + rcov_b);
        double rr_val = (r2_val / rcut_val) * (r2_val / rcut_val);
        double one_plus_rr = 1.0 + rr_val;
        return -4.0 * rr_val / (r2_val * one_plus_rr * one_plus_rr);
    };

    // Nov 2026 (A4a): local image frame with a cell: the centre i at its position, its three
    // bonded neighbours as the images next to it (slots 0..3 = i, j, k, l); the 1-3 damping
    // distances nb1-nb2, nb1-nb3 follow from these positions.
    const bool pbc = m_cell_bohr.active;
    GeoGradMatrix loc;
    if (pbc) loc.resize(4, 3);
    const GeoGradMatrix& G = pbc ? loc : m_geometry;
    typename VirialRowsOf<VIRIAL>::type rows;  // N1

    for (int idx = begin; idx < end; ++idx) {
        const auto& inv = list[idx];
        int si = inv.i, sj = inv.j, sk = inv.k, sl = inv.l;
        if (pbc) {
            loc.row(0) = m_geometry.row(inv.i);
            placeMinimumImage(m_cell_bohr, m_geometry, loc, 1, inv.j, 0);
            placeMinimumImage(m_cell_bohr, m_geometry, loc, 2, inv.k, 0);
            placeMinimumImage(m_cell_bohr, m_geometry, loc, 3, inv.l, 0);
            si = 0; sj = 1; sk = 2; sl = 3;
        }

        // Atom layout: i=center, j=nb1, k=nb2, l=nb3
        Eigen::Vector3d r_center = G.row(si).transpose();
        Eigen::Vector3d r_nb1 = G.row(sj).transpose();
        Eigen::Vector3d r_nb2 = G.row(sk).transpose();
        Eigen::Vector3d r_nb3 = G.row(sl).transpose();

        // Out-of-plane angle via calculateOutOfPlaneAngle
        Matrix derivate;
        double omega = GFNFF_Geometry::calculateOutOfPlaneAngle(
            r_center, r_nb1, r_nb2, r_nb3, derivate, m_do_gradient);

        // Damping: nb1 as hub (NOT star topology)
        // Reference: gfnff_engrad.F90:1356-1365
        double rcov_c = get_rcov(m_atom_types[inv.i]);
        double rcov_1 = get_rcov(m_atom_types[inv.j]);
        double rcov_2 = get_rcov(m_atom_types[inv.k]);
        double rcov_3 = get_rcov(m_atom_types[inv.l]);

        double rij_sq = (r_nb1 - r_center).squaredNorm();  // nb1-center: bond
        double rjk_sq = (r_nb1 - r_nb2).squaredNorm();     // nb1-nb2: 1-3 distance
        double rjl_sq = (r_nb1 - r_nb3).squaredNorm();     // nb1-nb3: 1-3 distance

        double damp_ij = calc_damp(rij_sq, rcov_c, rcov_1);
        double damp_jk = calc_damp(rjk_sq, rcov_2, rcov_1);
        double damp_jl = calc_damp(rjl_sq, rcov_1, rcov_3);
        // rev-gfnff stage 1 (Sep 2026): the three centre-neighbour bonds carry the weights
        double w_inv = 1.0, dw_c1 = 0.0, dw_c2 = 0.0, dw_c3 = 0.0, r_c1 = 0.0, r_c2 = 0.0, r_c3 = 0.0;
        if (m_rev.enabled && m_rev.term_weights) {
            r_c1 = std::sqrt(rij_sq);
            r_c2 = (r_nb2 - r_center).norm();
            r_c3 = (r_nb3 - r_center).norm();
            const double w1 = revWeight(inv.i, inv.j, r_c1, &dw_c1);
            const double w2 = revWeight(inv.i, inv.k, r_c2, &dw_c2);
            const double w3 = revWeight(inv.i, inv.l, r_c3, &dw_c3);
            w_inv = w1 * w2 * w3;
            // d(w_inv)/dr_ck expressed through the other two weights
            dw_c1 *= w2 * w3; dw_c2 *= w1 * w3; dw_c3 *= w1 * w2;
        }
        double damp = damp_ij * damp_jk * damp_jl * w_inv;

        // Energy and dE/domega
        double V = inv.fc;
        double et = 0.0;
        double dEdomega = 0.0;

        if (inv.potential_type == 0) {
            // Planar sp2: E = V*(1 - cos(omega)) * damp
            et = V * (1.0 - std::cos(omega));
            dEdomega = V * std::sin(omega) * damp;
        } else {
            // Saturated N: E = V*(cos(omega) - cos(omega0))^2 * damp
            double diff = std::cos(omega) - std::cos(inv.omega0);
            et = V * diff * diff;
            dEdomega = -2.0 * V * std::sin(omega) * diff * damp;
        }

        // rev_linear_guard (Claude Generated, Nov 2026): the out-of-plane angle is undefined when the centre lies on
        // the line nb1-nb2 (re x rd = 0); see linearGuard(). Off or f = 1: the former statements.
        LinearGuard lgi;
        if (m_rev.enabled && m_rev.linear_guard)
            lgi = linearGuard(r_center - r_nb1, r_nb2 - r_nb1, m_rev.linear_guard_s2);
        const bool lg_on = lgi.f < 1.0;
        if (lg_on)
            acc.energy.inversion += et * damp * lgi.f;
        else
            acc.energy.inversion += et * damp;

        if (m_do_gradient) {
            if constexpr (VIRIAL) {  // N1
                rows.begin();
                rows.add(inv.i, r_center, acc.gradient);
                rows.add(inv.j, r_nb1, acc.gradient);
                rows.add(inv.k, r_nb2, acc.gradient);
                rows.add(inv.l, r_nb3, acc.gradient);
            }
            Eigen::Matrix<double, 4, 3> lg_snap;
            if (lg_on) {
                lg_snap.row(0) = acc.gradient.row(inv.i);
                lg_snap.row(1) = acc.gradient.row(inv.j);
                lg_snap.row(2) = acc.gradient.row(inv.k);
                lg_snap.row(3) = acc.gradient.row(inv.l);
            }
            // PART 1: Omega derivative
            // Note: derivate.row() is 1×3; no transpose needed for row() += row()
            acc.gradient.row(inv.i) += dEdomega * derivate.row(0);
            acc.gradient.row(inv.j) += dEdomega * derivate.row(1);
            acc.gradient.row(inv.k) += dEdomega * derivate.row(2);
            acc.gradient.row(inv.l) += dEdomega * derivate.row(3);

            // PART 2: Damping gradient (nb1 as hub)
            // Reference: gfnff_engrad.F90:1379-1385
            double ddamp_ij = calc_ddamp(rij_sq, rcov_c, rcov_1);
            double ddamp_jk = calc_ddamp(rjk_sq, rcov_2, rcov_1);
            double ddamp_jl = calc_ddamp(rjl_sq, rcov_1, rcov_3);

            Eigen::Vector3d vab = r_nb1 - r_center;  // j - i
            Eigen::Vector3d vcb = r_nb1 - r_nb2;     // j - k
            Eigen::Vector3d vdc = r_nb1 - r_nb3;     // j - l

            Eigen::Vector3d term1 = (et * ddamp_ij * damp_jk * damp_jl) * vab;
            Eigen::Vector3d term2 = (et * ddamp_jk * damp_ij * damp_jl) * vcb;
            Eigen::Vector3d term3 = (et * ddamp_jl * damp_ij * damp_jk) * vdc;

            // center: -term1, nb1(hub): +term1+term2+term3, nb2: -term2, nb3: -term3
            // Note: .transpose() converts Vector3d (3×1) to RowVector (1×3) for row() +=
            // (the damping product below excludes w_inv, whose gradient follows separately)
            const double dpl = damp_ij * damp_jk * damp_jl;
            acc.gradient.row(inv.i) -= (w_inv * term1).transpose();
            acc.gradient.row(inv.j) += (w_inv * (term1 + term2 + term3)).transpose();
            acc.gradient.row(inv.k) -= (w_inv * term2).transpose();
            acc.gradient.row(inv.l) -= (w_inv * term3).transpose();
            if (m_rev.enabled && m_rev.term_weights) {
                // dE/dr_ck of the bond-order weights: et * dpl * d(w_inv)/dr_ck along the centre-neighbour vector
                auto add_pair = [&](int a, int b, const Eigen::Vector3d& vab, double r, double dw) {
                    if (r < 1e-8) return;
                    Eigen::Vector3d g = (et * dpl * dw / r) * vab;
                    acc.gradient.row(a) -= g.transpose();
                    acc.gradient.row(b) += g.transpose();
                };
                add_pair(inv.i, inv.j, r_nb1 - r_center, r_c1, dw_c1);
                add_pair(inv.i, inv.k, r_nb2 - r_center, r_c2, dw_c2);
                add_pair(inv.i, inv.l, r_nb3 - r_center, r_c3, dw_c3);
            }
            if (lg_on) { // rev_linear_guard: scale by f, add E df/dr
                const int lg_at[4] = { inv.i, inv.j, inv.k, inv.l };
                for (int q = 0; q < 4; ++q)
                    acc.gradient.row(lg_at[q]) = lg_snap.row(q) + lgi.f * (acc.gradient.row(lg_at[q]) - lg_snap.row(q));
                const double E0 = et * damp;
                const Eigen::Vector3d ga = E0 * lgi.da, gb = E0 * lgi.db;
                acc.gradient.row(inv.i) += ga.transpose();
                acc.gradient.row(inv.j) -= (ga + gb).transpose();
                acc.gradient.row(inv.k) += gb.transpose();
            }
            if constexpr (VIRIAL)
                rows.finish(acc.gradient, acc.virial.inversion);
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_torsion += (acc.gradient - grad_before);
}

// ============================================================================
// Triple Bond Torsions (sTors_eg)
// Reference: Fortran gfnff_engrad.F90:3454
// ============================================================================

template <bool VIRIAL>
void FFWorkspace::calcSTorsionsImpl(FFAccumulator& acc, const std::vector<GFNFFSTorsion>& list, std::pair<int, int> range)
{
    auto [begin, end] = range;
    if (begin == end) return;

    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    // Nov 2026 (A4a): local image frame with a cell. The sTors atoms ii-jj-kk-ll are not a bond
    // chain (jj and kk sit at the two ends of the C#C unit, about 7.5 Bohr apart); each step of
    // the chain is still far below L/2, so placeChainOfFour() images them consistently.
    const bool pbc = m_cell_bohr.active;
    GeoGradMatrix loc;
    if (pbc) loc.resize(4, 3);
    const GeoGradMatrix& G = pbc ? loc : m_geometry;
    typename VirialRowsOf<VIRIAL>::type rows;  // N1

    for (int idx = begin; idx < end; ++idx) {
        const auto& stor = list[idx];
        int si = stor.i, sj = stor.j, sk = stor.k, sl = stor.l;
        if (pbc) {
            placeChainOfFour(m_cell_bohr, m_geometry, loc, stor.i, stor.j, stor.k, stor.l);
            si = 0; sj = 1; sk = 2; sl = 3;
        }
        Matrix derivate;
        // GFN-FF uses Bohr coordinates internally (m_au = 1.0)
        double phi = GFNFF_Geometry::calculateDihedralAngle(
            G.row(si).transpose(),
            G.row(sj).transpose(),
            G.row(sk).transpose(),
            G.row(sl).transpose(),
            derivate, m_do_gradient);

        double erefhalf = stor.erefhalf;
        double energy = -erefhalf * std::cos(2.0 * phi) + erefhalf;
        acc.energy.stors += energy;

        if (m_do_gradient) {
            double dEdphi = 2.0 * erefhalf * std::sin(2.0 * phi);
            if constexpr (VIRIAL) {  // N1
                rows.begin();
                rows.add(stor.i, Eigen::Vector3d(G.row(si).transpose()), acc.gradient);
                rows.add(stor.j, Eigen::Vector3d(G.row(sj).transpose()), acc.gradient);
                rows.add(stor.k, Eigen::Vector3d(G.row(sk).transpose()), acc.gradient);
                rows.add(stor.l, Eigen::Vector3d(G.row(sl).transpose()), acc.gradient);
            }
            // derivate.row() is 1×3: no .transpose() needed for row() +=
            acc.gradient.row(stor.i) += dEdphi * derivate.row(0);
            acc.gradient.row(stor.j) += dEdphi * derivate.row(1);
            acc.gradient.row(stor.k) += dEdphi * derivate.row(2);
            acc.gradient.row(stor.l) += dEdphi * derivate.row(3);
            if constexpr (VIRIAL)
                rows.finish(acc.gradient, acc.virial.stors);
        }
    }

    // Track sTorsion gradient in torsion component (matches ForceFieldThread)
    if (acc.has_components && m_do_gradient)
        acc.grad_torsion += (acc.gradient - grad_before);
}

// ============================================================================
// Dispersion (GFN-FF modified BJ damping)
// Reference: gfnff_gdisp0.f90:365-377
// ============================================================================

template <bool VIRIAL>
void FFWorkspace::calcDispersionImpl(int p)
{
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].dispersions;
    if (begin == end) return;

    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    // Pair-list position hint for the dc6dcn lookup: the D4 list is walked in its own
    // (sorted) order, so after the first binary search each lookup is a direct hit.
    std::size_t dc6_hint = static_cast<std::size_t>(begin);
    for (int idx = begin; idx < end; ++idx) {
        const auto& disp = m_dispersions[idx];

        Eigen::Vector3d ri = m_geometry.row(disp.i);
        Eigen::Vector3d rj = m_geometry.row(disp.j);
        Eigen::Vector3d rij_vec = ri - rj;
        double rij = rij_vec.norm();

        if (rij > disp.r_cut || rij < 1e-8) continue;

        double r2 = rij * rij;
        double r6 = r2 * r2 * r2;
        double r0_6 = disp.r0_squared * disp.r0_squared * disp.r0_squared;
        double t6 = 1.0 / (r6 + r0_6);
        double r8 = r6 * r2;
        double r0_8 = r0_6 * disp.r0_squared;
        double t8 = 1.0 / (r8 + r0_8);

        double disp_sum = t6 + 2.0 * disp.r4r2ij * t8;
        double energy = -disp.C6 * disp_sum * disp.zetac6;
        acc.energy.dispersion += energy;

        if (m_do_gradient) {
            double d6 = -6.0 * r2 * r2 * t6 * t6;
            double d8 = -8.0 * r2 * r2 * r2 * t8 * t8;
            double ddisp_dr2 = d6 + 2.0 * disp.r4r2ij * d8;
            double dEdr = -disp.C6 * disp.zetac6 * ddisp_dr2 * rij;

            Eigen::Vector3d grad = dEdr * rij_vec / rij;
            acc.gradient.row(disp.i) += grad.transpose();
            acc.gradient.row(disp.j) -= grad.transpose();
            if constexpr (VIRIAL)
                virialPair(acc.virial.dispersion, rij_vec, grad);  // N1

            // dc6dcn chain-rule (Oct 2026: per-pair lookup; a pair outside the D4 list had a
            // zero matrix cell, and subtracting 0 left dEdcn unchanged, so it is skipped)
            double dc6_di, dc6_dj;
            if (m_dc6dcn_ptr && m_dc6dcn_ptr->lookup(disp.i, disp.j, dc6_hint, dc6_di, dc6_dj)) {
                double disp_value = disp_sum * disp.zetac6;
                acc.dEdcn(disp.i) -= dc6_di * disp_value;
                acc.dEdcn(disp.j) -= dc6_dj * disp_value;
            }
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_dispersion += (acc.gradient - grad_before);
}

// ============================================================================
// D4 Dispersion (same formula, separate parameter list)
// Reference: gfnff_gdisp0.f90:365-377
// ============================================================================

// Claude Generated (Nov 2026, sugar diagnosis): CURCUMA_PAIR_DUMP=1 prints every pair energy of the D4 dispersion,
// bonded / non-bonded repulsion and Coulomb kernels ("PAIRE kind i j E", 1-based) and the per-atom EEQ self terms
// ("SELFE", postProcess). Read once; the energy path is unchanged (no arithmetic behind the flag). Use -threads 1.
// Compiled in only with -DCURCUMA_PAIR_DUMP_ENABLED: a print statement inside the pair loops changes the compiler's
// contraction choices and with it the last bit of some energies (methanol, caffeine) even when it never executes,
// so the default build carries no dump code at all (bitwise reference).
#ifdef CURCUMA_PAIR_DUMP_ENABLED
static bool s_pair_dump() { static const bool on = curcuma::gfnff::devflag("dev_pair_dump"); return on; }
#define CURCUMA_PAIR_DUMP_PRINT(...) do { if (s_pair_dump()) fmt::print(__VA_ARGS__); } while (0)
#else
#define CURCUMA_PAIR_DUMP_PRINT(...) do { } while (0)
#endif

template <bool VIRIAL>
void FFWorkspace::calcD4DispersionImpl(int p)
{
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].d4_dispersions;
    if (begin == end) return;

    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    // Pair-list position hint for the dc6dcn lookup (see calcDispersion).
    std::size_t dc6_hint = static_cast<std::size_t>(begin);
    // Claude Generated (Oct 2026): fused C6 - with a view, C6 and dC6/dCN of each pair are
    // evaluated here from per-atom data (same operations as D4ParameterGenerator's
    // getChargeWeightedC6 / computeDC6DCN, see d4_pair_c6.h) instead of read from the pair
    // list, which the generator then no longer rewrites every step. Pairs beyond r_cut are
    // skipped before any C6 work.
    const D4FusedC6View* fv = m_d4_fused_c6;
    constexpr int NREF = 7;  // D4ParameterGenerator::MAX_REF, row length of the view arrays
    for (int idx = begin; idx < end; ++idx) {
        const auto& disp = m_d4_dispersions[idx];

        Eigen::Vector3d ri = m_geometry.row(disp.i);
        Eigen::Vector3d rj = m_geometry.row(disp.j);
        Eigen::Vector3d rij_vec = ri - rj;
        // Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A3b): minimum image with a periodic
        // cell (no-op without one). r_cut < L_min/2 (GFNFF::dispersionRadiiBohr(), checked in
        // configurePeriodicCell()), so at most one image of j lies within r_cut of i, and it is
        // this one; energy, force and the dE/dCN terms below all use it.
        if (m_cell_bohr.active)
            wsMinimumImage(m_cell_bohr, rij_vec[0], rij_vec[1], rij_vec[2]);
        double rij = rij_vec.norm();

        if (rij > disp.r_cut || rij < 1e-10) continue;

        double r2 = rij * rij;
        double r6 = r2 * r2 * r2;
        double r0_6 = disp.r0_squared * disp.r0_squared * disp.r0_squared;
        double t6 = 1.0 / (r6 + r0_6);
        double r8 = r6 * r2;
        double r0_8 = r0_6 * disp.r0_squared;
        double t8 = 1.0 / (r8 + r0_8);

        double disp_sum = t6 + 2.0 * disp.r4r2ij * t8;
        // C6(i,j) = sum_b g_i[Z_j][b] w_j[b] (fused) or the value stored in the pair
        size_t g_row = 0;
        double C6 = disp.C6;
        if (fv) {
            g_row = (static_cast<size_t>(disp.i) * fv->K + fv->slot[disp.j]) * NREF;
            C6 = D4PairC6::c6(fv->g + g_row, fv->w + static_cast<size_t>(disp.j) * NREF, fv->nb[disp.j]);
        }
        double pair_energy = -C6 * disp_sum * disp.zetac6;
        acc.energy.dispersion += pair_energy;
        CURCUMA_PAIR_DUMP_PRINT("PAIRE disp {:4d} {:4d} {:+.12f}\n", disp.i + 1, disp.j + 1, pair_energy);  // Claude Generated (Nov 2026, sugar diagnosis)

        if (m_do_gradient) {
            double d6 = -6.0 * r2 * r2 * t6 * t6;
            double d8 = -8.0 * r2 * r2 * r2 * t8 * t8;
            double ddisp_dr2 = d6 + 2.0 * disp.r4r2ij * d8;
            double dEdr = -C6 * disp.zetac6 * ddisp_dr2 * rij;

            Eigen::Vector3d grad = dEdr * rij_vec / rij;
            acc.gradient.row(disp.i) += grad.transpose();
            acc.gradient.row(disp.j) -= grad.transpose();
            if constexpr (VIRIAL)
                virialPair(acc.virial.dispersion, rij_vec, grad);  // N1: minimum-image d, CN part in postProcess

            // dc6dcn chain-rule, per-pair lookup (see calcDispersion); fused: computed here.
            // Every pair of the workspace list is in the generator's list, so the lookup of
            // the unfused path always succeeds once the pointer is set.
            double dc6_di, dc6_dj;
            bool have_dc6 = false;
            if (fv) {
                if (m_dc6dcn_ptr) {
                    const size_t jw = static_cast<size_t>(disp.j) * NREF;
                    D4PairC6::dc6dcn(fv->g_d + g_row, fv->dg_d + g_row, fv->w_d + jw, fv->dw_d + jw,
                                     fv->nb_d[disp.j], dc6_di, dc6_dj);
                    have_dc6 = true;
                }
            } else {
                have_dc6 = m_dc6dcn_ptr && m_dc6dcn_ptr->lookup(disp.i, disp.j, dc6_hint, dc6_di, dc6_dj);
            }
            if (have_dc6) {
                double disp_value = disp_sum * disp.zetac6;
                acc.dEdcn(disp.i) -= dc6_di * disp_value;
                acc.dEdcn(disp.j) -= dc6_dj * disp_value;
            }
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_dispersion += (acc.gradient - grad_before);
}

// Claude Generated (Dec 2026, H11): calcD4DispersionImpl on the compact pair storage (compactD4Pairs()). A copy of
// the function above with the per-pair fields read from the tables (r4r2ij, R0^2 by element pair, zetac6 =
// zeta_i * zeta_j, one r_cut); every expression is the same, so energy and gradient are bitwise those of the full
// list. The full-list function stays unchanged (its instantiation is the former code). Change both together.
template <bool VIRIAL>
void FFWorkspace::calcD4DispersionCompactImpl(int p)
{
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].d4_dispersions;
    if (begin == end) return;

    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    // Pair-list position hint for the dc6dcn lookup (see calcDispersion).
    std::size_t dc6_hint = static_cast<std::size_t>(begin);
    // Claude Generated (Oct 2026): fused C6 - with a view, C6 and dC6/dCN of each pair are
    // evaluated here from per-atom data (same operations as D4ParameterGenerator's
    // getChargeWeightedC6 / computeDC6DCN, see d4_pair_c6.h) instead of read from the pair
    // list, which the generator then no longer rewrites every step. Pairs beyond r_cut are
    // skipped before any C6 work.
    const D4FusedC6View* fv = m_d4_fused_c6;
    static const bool fast_recip = [] { const char* e = curcuma::gfnff::devopt("dev_cpu_recip"); return e && e[0] == '1'; }();
    constexpr int NREF = 7;  // D4ParameterGenerator::MAX_REF, row length of the view arrays
    for (int idx = begin; idx < end; ++idx) {
        const D4PairCompact& disp = m_d4_compact[idx];

        Eigen::Vector3d ri = m_geometry.row(disp.i);
        Eigen::Vector3d rj = m_geometry.row(disp.j);
        Eigen::Vector3d rij_vec = ri - rj;
        // Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A3b): minimum image with a periodic
        // cell (no-op without one). r_cut < L_min/2 (GFNFF::dispersionRadiiBohr(), checked in
        // configurePeriodicCell()), so at most one image of j lies within r_cut of i, and it is
        // this one; energy, force and the dE/dCN terms below all use it.
        if (m_cell_bohr.active)
            wsMinimumImage(m_cell_bohr, rij_vec[0], rij_vec[1], rij_vec[2]);
        double rij = rij_vec.norm();

        if (rij > m_d4c_rcut || rij < 1e-10) continue;
        // Claude Generated (Dec 2026): the table loads follow the range test (the list reaches 10 Bohr beyond the
        // evaluation radius, so up to about 40 % of the pairs (uniform density) end at the test above); values and operations unchanged.
        // H11: the values the full list held for this pair (checked bit for bit in compactD4Pairs())
        const size_t e_pair = static_cast<size_t>(m_d4c_slot[disp.i]) * m_d4c_K + m_d4c_slot[disp.j];
        const double disp_r0_squared = m_d4c_r0sq[e_pair];
        const double disp_r4r2ij = m_d4c_r4r2[e_pair];
        const double disp_zetac6 = m_d4c_zeta[disp.i] * m_d4c_zeta[disp.j];

        double r2 = rij * rij;
        double r6 = r2 * r2 * r2;
        double r0_6 = disp_r0_squared * disp_r0_squared * disp_r0_squared;
        double t6 = 1.0 / (r6 + r0_6);
        double r8 = r6 * r2;
        double r0_8 = r0_6 * disp_r0_squared;
        double t8 = 1.0 / (r8 + r0_8);

        double disp_sum = t6 + 2.0 * disp_r4r2ij * t8;
        // C6(i,j) = sum_b g_i[Z_j][b] w_j[b] (fused) or the value stored in the pair
        size_t g_row = 0;
        double C6 = disp.C6;
        if (fv) {
            g_row = (static_cast<size_t>(disp.i) * fv->K + fv->slot[disp.j]) * NREF;
            C6 = D4PairC6::c6(fv->g + g_row, fv->w + static_cast<size_t>(disp.j) * NREF, fv->nb[disp.j]);
        }
        double pair_energy = -C6 * disp_sum * disp_zetac6;
        acc.energy.dispersion += pair_energy;

        if (m_do_gradient) {
            double d6 = -6.0 * r2 * r2 * t6 * t6;
            double d8 = -8.0 * r2 * r2 * r2 * t8 * t8;
            double ddisp_dr2 = d6 + 2.0 * disp_r4r2ij * d8;
            double dEdr = -C6 * disp_zetac6 * ddisp_dr2 * rij;

            // Claude Generated (Dec 2026): -gfnff.dev_cpu_recip 1: one division for the three components (the
            // quotient dEdr / rij times the vector; another rounding in the last bit)
            Eigen::Vector3d grad = fast_recip ? Eigen::Vector3d((dEdr / rij) * rij_vec) : Eigen::Vector3d(dEdr * rij_vec / rij);
            acc.gradient.row(disp.i) += grad.transpose();
            acc.gradient.row(disp.j) -= grad.transpose();
            if constexpr (VIRIAL)
                virialPair(acc.virial.dispersion, rij_vec, grad);  // N1: minimum-image d, CN part in postProcess

            // dc6dcn chain-rule, per-pair lookup (see calcDispersion); fused: computed here.
            // Every pair of the workspace list is in the generator's list, so the lookup of
            // the unfused path always succeeds once the pointer is set.
            double dc6_di, dc6_dj;
            bool have_dc6 = false;
            if (fv) {
                if (m_dc6dcn_ptr) {
                    const size_t jw = static_cast<size_t>(disp.j) * NREF;
                    D4PairC6::dc6dcn(fv->g_d + g_row, fv->dg_d + g_row, fv->w_d + jw, fv->dw_d + jw,
                                     fv->nb_d[disp.j], dc6_di, dc6_dj);
                    have_dc6 = true;
                }
            } else {
                have_dc6 = m_dc6dcn_ptr && m_dc6dcn_ptr->lookup(disp.i, disp.j, dc6_hint, dc6_di, dc6_dj);
            }
            if (have_dc6) {
                double disp_value = disp_sum * disp_zetac6;
                acc.dEdcn(disp.i) -= dc6_di * disp_value;
                acc.dEdcn(disp.j) -= dc6_dj * disp_value;
            }
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_dispersion += (acc.gradient - grad_before);
}

// ============================================================================
// Bonded Repulsion — E = repab * exp(-α*r^1.5) / r
// Reference: Fortran gfnff_engrad.F90:467-495
// ============================================================================

template <bool VIRIAL>
void FFWorkspace::calcBondedRepulsionImpl(int p)
{
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].bonded_reps;
    if (begin == end) return;

    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    // Nov 2026 (A4a): minimum-image pair vector with a cell (no-op without one); 20 Bohr < L_min/2
    // (activeCutoffsBohr()), so the nearest image is the only one within r_cut.
    const bool pbc = m_cell_bohr.active;
    for (int idx = begin; idx < end; ++idx) {
        const auto& rep = m_bonded_reps[idx];

        Eigen::Vector3d ri = m_geometry.row(rep.i);
        Eigen::Vector3d rj = m_geometry.row(rep.j);
        Eigen::Vector3d rij_vec = ri - rj;
        if (pbc)
            wsMinimumImage(m_cell_bohr, rij_vec[0], rij_vec[1], rij_vec[2]);
        double rij = rij_vec.norm();
        if (rij > rep.r_cut || rij < 1e-8) continue;

        double r_1_5 = rij * std::sqrt(rij);
        double base_energy, dEdr;
        if (rep.blend && m_rev.enabled && m_rev.blend_repulsion) {
            // rev-gfnff stage 1 (Sep 2026): b E_bonded + (1-b) E_nonbonded with the continuous
            // bond order b of the pair; the list membership no longer decides the parameter set.
            double dw = 0.0;
            const double w = revBlend(rep.i, rep.j, rij, &dw); // bonded list: crossover at 1.7x/-12, 1 - 1e-9 at 1.1x, 0.9993 at the turning point of a hot X-H bond (1.38x)
            const double eb = rep.repab_b * std::exp(-rep.alpha_b * r_1_5) / rij;
            const double en = rep.repab_n * std::exp(-rep.alpha_n * r_1_5) / rij;
            base_energy = w * eb + (1.0 - w) * en;
            const double deb = -eb / rij - 1.5 * rep.alpha_b * std::sqrt(rij) * eb;
            const double den = -en / rij - 1.5 * rep.alpha_n * std::sqrt(rij) * en;
            dEdr = w * deb + (1.0 - w) * den + (eb - en) * dw;
        } else {
            double exp_term = std::exp(-rep.alpha * r_1_5);
            base_energy = rep.repab * exp_term / rij;
            dEdr = (-base_energy / rij - 1.5 * rep.alpha * std::sqrt(rij) * base_energy);
        }
        acc.energy.bonded_rep += base_energy;
        CURCUMA_PAIR_DUMP_PRINT("PAIRE repb {:4d} {:4d} {:+.12f}\n", rep.i + 1, rep.j + 1, base_energy);  // Claude Generated (Nov 2026, sugar diagnosis)

        if (m_do_gradient) {
            Eigen::Vector3d grad = dEdr * rij_vec / rij;
            acc.gradient.row(rep.i) += grad.transpose();
            acc.gradient.row(rep.j) -= grad.transpose();
            if constexpr (VIRIAL)
                virialPair(acc.virial.repulsion, rij_vec, grad);  // N1
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_repulsion += (acc.gradient - grad_before);
}

// ============================================================================
// Non-bonded Repulsion — same formula, different parameter set
// Reference: Fortran gfnff_engrad.F90:255-276
// ============================================================================

template <bool VIRIAL>
void FFWorkspace::calcNonbondedRepulsionImpl(int p)
{
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].nonbonded_reps;
    if (begin == end) return;
    // Non-bonded repulsion goes to total gradient only, NOT to g_rep component

    // Nov 2026 (A4a): minimum-image pair vector with a cell, as in calcD4Dispersion(): the list
    // holds pairs (i < j, each once, never images); r_cut 20 < L_min/2, so only the nearest image
    // of j can lie within r_cut of i, and no self-image can.
    const bool pbc = m_cell_bohr.active;
    for (int idx = begin; idx < end; ++idx) {
        const auto& rep = m_nonbonded_reps[idx];

        Eigen::Vector3d ri = m_geometry.row(rep.i);
        Eigen::Vector3d rj = m_geometry.row(rep.j);
        Eigen::Vector3d rij_vec = ri - rj;
        if (pbc)
            wsMinimumImage(m_cell_bohr, rij_vec[0], rij_vec[1], rij_vec[2]);
        double rij = rij_vec.norm();
        if (rij > rep.r_cut || rij < 1e-8) continue;

        double r_1_5 = rij * std::sqrt(rij);
        double base_energy, dEdr;
        if (rep.blend && m_rev.enabled && m_rev.blend_repulsion) {
            // rev-gfnff stage 1 (Sep 2026): b E_bonded + (1-b) E_nonbonded with the continuous
            // bond order b of the pair; the list membership no longer decides the parameter set.
            double dw = 0.0;
            const double w = revBlendNB(rep.i, rep.j, rij, &dw); // non-bonded list: tight switch (1.3x/-12), ~0 at 1,4 / H-bond distances
            const double eb = rep.repab_b * std::exp(-rep.alpha_b * r_1_5) / rij;
            const double en = rep.repab_n * std::exp(-rep.alpha_n * r_1_5) / rij;
            base_energy = w * eb + (1.0 - w) * en;
            const double deb = -eb / rij - 1.5 * rep.alpha_b * std::sqrt(rij) * eb;
            const double den = -en / rij - 1.5 * rep.alpha_n * std::sqrt(rij) * en;
            dEdr = w * deb + (1.0 - w) * den + (eb - en) * dw;
        } else {
            double exp_term = std::exp(-rep.alpha * r_1_5);
            base_energy = rep.repab * exp_term / rij;
            dEdr = (-base_energy / rij - 1.5 * rep.alpha * std::sqrt(rij) * base_energy);
        }
        acc.energy.nonbonded_rep += base_energy;
        CURCUMA_PAIR_DUMP_PRINT("PAIRE repn {:4d} {:4d} {:+.12f}\n", rep.i + 1, rep.j + 1, base_energy);  // Claude Generated (Nov 2026, sugar diagnosis)

        // Claude Generated (Dec 2026): opt-in intermolecular pair repulsion A exp(-b r), setPairRepulsionExtra()
        if (m_prx_n > 0) {
            const int ti = m_prx_type[rep.i], tj = m_prx_type[rep.j];
            if (ti >= 0 && tj >= 0 && m_prx_frag[rep.i] != m_prx_frag[rep.j]) {
                // pair class: 0 both inside the region, 1 one inside, 2 both outside (no region: every pair is class 2)
                const int cls = m_prx_region.empty() ? 2 : (m_prx_region[rep.i] != m_prx_region[rep.j] ? 1 : (m_prx_region[rep.i] ? 0 : 2));
                const int ix = (cls * m_prx_n + ti) * m_prx_n + tj;
                const double a = m_prx_a[ix];
                if (a != 0.0) {
                    const double b = m_prx_b[ix];
                    const double e_x = a * std::exp(-b * rij);
                    acc.energy.nonbonded_rep += e_x;
                    if (m_do_gradient) {
                        Eigen::Vector3d gx = (-b * e_x / rij) * rij_vec;
                        acc.gradient.row(rep.i) += gx.transpose();
                        acc.gradient.row(rep.j) -= gx.transpose();
                        if constexpr (VIRIAL)
                            virialPair(acc.virial.repulsion, rij_vec, gx);
                    }
                }
            }
        }

        if (m_do_gradient) {
            Eigen::Vector3d grad = dEdr * rij_vec / rij;
            acc.gradient.row(rep.i) += grad.transpose();
            acc.gradient.row(rep.j) -= grad.transpose();
            if constexpr (VIRIAL)
                virialPair(acc.virial.repulsion, rij_vec, grad);  // N1
        }
    }
}

// ============================================================================
// Coulomb (TERM 1: pairwise electrostatics)
// TERM 2+3 (self-energy) handled in postProcess()
// Reference: Fortran gfnff_engrad.F90:1378-1389
// ============================================================================

// Claude Generated (Oct 2026): exact far-field shortcut of the Coulomb pair term
// E = q_i q_j erf(gamma r)/r, gamma = 1/sqrt(alpha_i+alpha_j). For gamma r >= 6.5 (gamma^2 r^2 >= 42.25)
// erf(gamma r) is exactly 1.0 in FP64 (std::erf and portable_erf return 1.0 from x >= 5.9216, checked on
// 34 M grid points) and exp(-42.25) = 4.4e-19, so the derivative term gamma*exp*2/sqrt(pi)/r is ~3e-18
// relative to erf/r^2, below half an ulp: the pair becomes q_i q_j / r and the force -q_i q_j / r^3 * d.
// The test r^2 >= X2*(alpha_i+alpha_j) needs neither sqrt nor erf nor exp. Switch: -gfnff.farfield_shortcut.
static constexpr double COULOMB_FARFIELD_GAMMA_R = curcuma_coulomb_farfield::kGammaR;   // 6.5, shared with the GPU kernels
static constexpr double COULOMB_FARFIELD_X2 = COULOMB_FARFIELD_GAMMA_R * COULOMB_FARFIELD_GAMMA_R;  // 42.25

// Claude Generated (Nov 2026, coulomb_14_oo_scale): SCALED = false is the former kernel statement for statement (the
// pair-factor lookup is compiled out, so the reference path stays bitwise); SCALED = true multiplies q_j of a listed
// pair by its factor before the unchanged energy/gradient expressions.
template <bool VIRIAL, bool SCALED>
void FFWorkspace::calcCoulombImpl(int p)
{
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].coulombs;
    const auto [atom_begin, atom_end] = m_partitions[p].coulomb_atoms;
    if (begin == end && atom_begin == atom_end) return;

    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    // Claude Generated (Sep 2026): implicit pairs. Everything a pair needs is per-atom - the EEQ
    // charge and alpeeq (gamma_ij = 1/sqrt(alp_i+alp_j)) - so the N^2/2 list does not have to
    // exist. Storing it costs 128 bytes per pair: 3.4 GB and ~0.5 s of pure write bandwidth at
    // 7320 atoms, which no amount of threading removes (measured). Same formula and the same
    // i<j pair set as the stored path below; the CUDA k_coulomb_implicit kernel is the device
    // twin of this loop.
    if (atom_begin < atom_end) {
        const double sqrt_pi = 1.772453850905516;
        const bool have_q = (m_eeq_charges.size() == m_natoms);
        const bool have_alp = (m_coul_alp.size() == m_natoms);
        const bool far_field = m_farfield_shortcut;
#if defined(CURCUMA_COULOMB_SIMD)
        // Claude Generated (Dec 2026, C2-1): same pairs, same operations and same summation order with the pair
        // arithmetic in FP64 SIMD (coulomb_pair_simd.h, bitwise equal). The virial instantiation, the switch
        // -gfnff.farfield_shortcut false and builds without AVX2/AVX-512 keep the scalar loop below.
        if (!VIRIAL && have_q && have_alp && far_field) {
            if (m_do_gradient)
                curcuma_coulomb_simd::implicitPairs<true>(atom_begin, atom_end, m_natoms, m_geometry.data(),
                    m_eeq_charges.data(), m_coul_alp.data(), m_coulomb_implicit_rcut, acc.energy.coulomb,
                    acc.gradient.data());
            else
                curcuma_coulomb_simd::implicitPairs<false>(atom_begin, atom_end, m_natoms, m_geometry.data(),
                    m_eeq_charges.data(), m_coul_alp.data(), m_coulomb_implicit_rcut, acc.energy.coulomb, nullptr);
        } else
#endif
        if (have_q && have_alp) {
            for (int i = atom_begin; i < atom_end; ++i) {
                const double qi = m_eeq_charges(i);
                const double alp_i = m_coul_alp(i);
                if (std::isnan(qi) || alp_i <= 0.0) continue;
                const Eigen::Vector3d ri = m_geometry.row(i);
                for (int j = i + 1; j < m_natoms; ++j) {
                    const double qj = SCALED ? coulombPairScaledCharge(i, j, m_eeq_charges(j)) : m_eeq_charges(j);
                    const double alp_j = m_coul_alp(j);
                    if (std::isnan(qj) || alp_j <= 0.0) continue;
                    const Eigen::Vector3d rij_vec = ri - m_geometry.row(j).transpose();
                    const double r2 = rij_vec.squaredNorm();
                    const double alp_sum = alp_i + alp_j;
                    if (far_field && r2 >= COULOMB_FARFIELD_X2 * alp_sum) {
                        // Far field: erf(gamma r) == 1.0 exactly, the exp term is below one ulp of
                        // 1/r^2 (see COULOMB_FARFIELD_X2). Same operations as the general branch
                        // with erf_term = 1.0 and derf_dr dropped, so the result is bit-identical.
                        const double rij = std::sqrt(r2);  // == rij_vec.norm()
                        if (rij > m_coulomb_implicit_rcut) continue;
                        acc.energy.coulomb += qi * qj / rij;
                        CURCUMA_PAIR_DUMP_PRINT("PAIRE coul {:4d} {:4d} {:+.12f}\n", i + 1, j + 1, qi * qj / rij);  // Claude Generated (Nov 2026, sugar diagnosis)
                        if (m_do_gradient) {
                            const double dEdr_pair = qi * qj * (-1.0 / (rij * rij));
                            const Eigen::Vector3d grad = dEdr_pair * rij_vec / rij;
                            acc.gradient.row(i) += grad.transpose();
                            acc.gradient.row(j) -= grad.transpose();
                            if constexpr (VIRIAL)
                                virialPair(acc.virial.coulomb, rij_vec, grad);  // N1 (plain distances: cluster virial)
                        }
                        continue;
                    }
                    const double rij = rij_vec.norm();
                    if (rij > m_coulomb_implicit_rcut || rij < 1e-10) continue;

                    const double gamma_ij = 1.0 / std::sqrt(alp_sum);
                    const double gamma_r = gamma_ij * rij;
                    const double erf_term = curcuma_erf(gamma_r);
                    acc.energy.coulomb += qi * qj * erf_term / rij;
                    CURCUMA_PAIR_DUMP_PRINT("PAIRE coul {:4d} {:4d} {:+.12f}\n", i + 1, j + 1, qi * qj * erf_term / rij);  // Claude Generated (Nov 2026, sugar diagnosis)

                    if (m_do_gradient) {
                        const double exp_term = std::exp(-gamma_r * gamma_r);
                        const double derf_dr = gamma_ij * exp_term * (2.0 / sqrt_pi);
                        const double dEdr_pair = qi * qj * (derf_dr / rij - erf_term / (rij * rij));
                        const Eigen::Vector3d grad = dEdr_pair * rij_vec / rij;
                        acc.gradient.row(i) += grad.transpose();
                        acc.gradient.row(j) -= grad.transpose();
                        if constexpr (VIRIAL)
                            virialPair(acc.virial.coulomb, rij_vec, grad);  // N1
                    }
                }
            }
        }
        if (acc.has_components && m_do_gradient)
            acc.grad_coulomb += (acc.gradient - grad_before);
        if (begin == end) return;
        if (acc.has_components && m_do_gradient) grad_before = acc.gradient;
    }

    for (int idx = begin; idx < end; ++idx) {
        const auto& coul = m_coulombs[idx];

        Eigen::Vector3d ri = m_geometry.row(coul.i);
        Eigen::Vector3d rj = m_geometry.row(coul.j);
        Eigen::Vector3d rij_vec = ri - rj;
        double rij = rij_vec.norm();
        if (rij > coul.r_cut || rij < 1e-10) continue;

        // Dynamic EEQ charges (fall back to static if unavailable/NaN)
        double qi = coul.q_i, qj = coul.q_j;
        if (m_eeq_charges.size() > 0) {
            double qi_dyn = m_eeq_charges(coul.i);
            double qj_dyn = m_eeq_charges(coul.j);
            if (!std::isnan(qi_dyn) && !std::isnan(qj_dyn)) {
                qi = qi_dyn;
                qj = qj_dyn;
            }
        }
        if constexpr (SCALED)  // Claude Generated (Nov 2026, coulomb_14_oo_scale): factor s on q_i q_j
            qj = coulombPairScaledCharge(std::min(coul.i, coul.j), std::max(coul.i, coul.j), qj);

        double gamma_r = coul.gamma_ij * rij;
        if (m_farfield_shortcut && gamma_r >= COULOMB_FARFIELD_GAMMA_R) {
            // Far field, same exact shortcut as the implicit loop above.
            acc.energy.coulomb += qi * qj / rij;
            CURCUMA_PAIR_DUMP_PRINT("PAIRE coul {:4d} {:4d} {:+.12f}\n", coul.i + 1, coul.j + 1, qi * qj / rij);  // Claude Generated (Nov 2026, sugar diagnosis)
            if (m_do_gradient) {
                const double dEdr_pair = qi * qj * (-1.0 / (rij * rij));
                Eigen::Vector3d grad = dEdr_pair * rij_vec / rij;
                acc.gradient.row(coul.i) += grad.transpose();
                acc.gradient.row(coul.j) -= grad.transpose();
                if constexpr (VIRIAL)
                    virialPair(acc.virial.coulomb, rij_vec, grad);  // N1
            }
            continue;
        }
        double erf_term = curcuma_erf(gamma_r);
        double energy_pair = qi * qj * erf_term / rij;
        acc.energy.coulomb += energy_pair;
        CURCUMA_PAIR_DUMP_PRINT("PAIRE coul {:4d} {:4d} {:+.12f}\n", coul.i + 1, coul.j + 1, energy_pair);  // Claude Generated (Nov 2026, sugar diagnosis)

        if (m_do_gradient) {
            const double sqrt_pi = 1.772453850905516;
            double exp_term = std::exp(-gamma_r * gamma_r);
            double derf_dr = coul.gamma_ij * exp_term * (2.0 / sqrt_pi);
            double dEdr_pair = qi * qj * (derf_dr / rij - erf_term / (rij * rij));

            Eigen::Vector3d grad = dEdr_pair * rij_vec / rij;
            acc.gradient.row(coul.i) += grad.transpose();
            acc.gradient.row(coul.j) -= grad.transpose();
            if constexpr (VIRIAL)
                virialPair(acc.virial.coulomb, rij_vec, grad);  // N1
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_coulomb += (acc.gradient - grad_before);
}

// ============================================================================
// Periodic Coulomb by Ewald summation (Claude Generated, Nov 2026, WP-PERIODIC-NONBONDED B2)
// Pair term of the GFN-FF Coulomb energy, sum_{i<j} q_i q_j erf(g_ij r)/r (calcCoulomb above), summed over
// all periodic images: point-charge Ewald sum plus the real-space Gaussian correction -erfc(g_ij r)/r per
// pair (ewald.h). Partition p takes the pair range [begin, end) of the per-step pair list and the k range
// [k_begin, k_end) of the half-space k list, both linear splits as every other list here, so the result at a
// fixed thread count is reproducible. Self, background and Gaussian background terms: postProcess().
// Charges: m_eeq_charges (fixed during the step, the non-periodic EEQ until B3); alp: m_coul_alp (alpeeq).
// ============================================================================
template <bool VIRIAL>
void FFWorkspace::calcCoulombEwaldImpl(int p)
{
    auto& acc = m_accumulators[p];
    const int T = m_num_threads;
    // Dec 2026 (lgfnff, experimental): the mesh sum is evaluated once (partition 0, own threads)
    if (auto* pme = m_pme_host; pme && acc.coulomb_potentials.size() != m_natoms) {
        pme->setThreads(T);
        if (p != 0)
            return;
        Matrix before;
        if (acc.has_components && m_do_gradient) before = acc.gradient;
        pme->prepare(*m_ewald, Eigen::MatrixXd(m_geometry), m_coul_alp);  // no-op when calculate() prepared it
        curcuma::ewald::EwaldEnergyTerms t;
        Eigen::MatrixXd g;
        Eigen::Matrix3d vir = Eigen::Matrix3d::Zero();
        pme->evaluate(m_eeq_charges, t, m_do_gradient ? &g : nullptr, (VIRIAL && m_do_gradient) ? &vir : nullptr);
        acc.energy.coulomb += t.real + t.reciprocal;
        acc.ewald_real += t.real;
        acc.ewald_recip += t.reciprocal;
        if (m_do_gradient)
            acc.gradient += g;
        if constexpr (VIRIAL) {
            if (m_do_gradient)
                acc.virial.coulomb += vir;
        }
        if (acc.has_components && m_do_gradient)
            acc.grad_coulomb += (acc.gradient - before);
        return;
    }
    const curcuma::ewald::EwaldGeometryCache& cache = *m_ewald_cache;  // built in calculate() for this geometry (P1)
    const auto [begin, end] = linearRange(static_cast<int>(cache.pairs.size()), p, T);
    const auto [k_begin, k_end] = linearRange(m_ewald->numberOfKVectors(), p, T);
    if (begin == end && k_begin == k_end)
        return;

    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    const bool want_pot = acc.coulomb_potentials.size() == m_natoms;
    curcuma::ewald::EwaldResult res;
    if (m_do_gradient)
        res.gradient = Eigen::MatrixXd::Zero(m_natoms, 3);
    if (want_pot)
        res.potentials = Eigen::VectorXd::Zero(m_natoms);

    const auto t0 = std::chrono::steady_clock::now();
    m_ewald->realSpaceRangeCached(cache, m_eeq_charges, begin, end, m_do_gradient, want_pot, res);
    const auto t1 = std::chrono::steady_clock::now();
    m_ewald->reciprocalRange(cache.table, m_eeq_charges, k_begin, k_end, m_do_gradient, want_pot, res);
    const auto t2 = std::chrono::steady_clock::now();
    acc.ewald_real_ms += std::chrono::duration<double, std::milli>(t1 - t0).count();
    acc.ewald_recip_ms += std::chrono::duration<double, std::milli>(t2 - t1).count();

    acc.energy.coulomb += res.terms.real + res.terms.reciprocal;
    acc.ewald_real += res.terms.real;
    acc.ewald_recip += res.terms.reciprocal;
    if (m_do_gradient)
        acc.gradient += res.gradient;
    if (want_pot)
        acc.coulomb_potentials += res.potentials;
    if constexpr (VIRIAL) {
        // N1 (Nov 2026): separate passes over the same pair and k ranges (ewald.cpp, derivation there); the
        // self term is strain-independent, the background terms are added in postProcess().
        if (m_do_gradient) {
            m_ewald->realSpaceVirialRange(cache, m_eeq_charges, begin, end, acc.virial.coulomb);
            m_ewald->reciprocalVirialRange(cache.table, m_eeq_charges, k_begin, k_end, acc.virial.coulomb);
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_coulomb += (acc.gradient - grad_before);
}

// ============================================================================
// HB/XB Damping Helper Functions: ws_damping_short_range/ws_damping_long_range/
// ws_damping_out_of_line/ws_charge_scaling moved (Sep 2026) to gfnff_par.h under
// GFNFFParameters, so gfnff_method.cpp's detection-time strength pre-check can share them
// exactly. Brought into scope here via the `using namespace GFNFFParameters;` below.
// ============================================================================

// ============================================================================
// Hydrogen Bonds (three-body A-H...B)
// Reference: gfnff_engrad.F90 - abhgfnff_eg1, abhgfnff_eg2new, abhgfnff_eg3
// ============================================================================

template <bool VIRIAL, bool COOP, bool SKEW>
void FFWorkspace::calcHydrogenBondsImpl(int p)
{
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].hbonds;
    if (begin == end) return;
    // hb_cooperativity (Claude Generated, Nov 2026): the COOP instantiation multiplies every donor-bonded triple by
    // f = 1 + c S (S from computeHBCooperativityCounts); COOP = false keeps the former statements (bitwise reference).
    [[maybe_unused]] const double coop_c = m_hb_coop;
    [[maybe_unused]] const double coop_a = m_hb_anticoop;
    [[maybe_unused]] std::vector<std::pair<int, double>> coop_used;  // (entry index, coefficient +c or -a) of the current triple's S and T

    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    using namespace GFNFFParameters;

    // Nov 2026 (WP-PERIODIC-NONBONDED A4b): with a cell each triple is evaluated in a local image
    // frame anchored on the hydrogen: A and B as the minimum images next to H, the neighbours of B and
    // the acceptor parent C next to B, the neighbours D of C next to C (case 3). All distances, the
    // out-of-line terms, the lone-pair vector and the H...B=C angle / D-B-C-H torsions therefore come
    // from minimum-image vectors of one consistent geometry, also for a molecule torn across a face.
    // The frame differs from the true positions by whole lattice vectors per atom, so the gradient rows
    // and signs are unchanged (same argument as placeMinimumImage). Without a cell imageNear() returns
    // the row of m_geometry, i.e. the former code path value for value.
    const bool pbc = m_cell_bohr.active;
    auto imageNear = [&](int atom, const Eigen::Vector3d& ref) -> Eigen::Vector3d {
        Eigen::Vector3d x = m_geometry.row(atom).transpose();
        if (!pbc)
            return x;
        double d0 = x(0) - ref(0), d1 = x(1) - ref(1), d2 = x(2) - ref(2);
        // Dec 2026 (triclinic stage 1): a run-time branch here moved the last bits of the orthorhombic kernel (gate B),
        // so the cell shape is a template parameter; SKEW false is the Nov 2026 statement
        if constexpr (SKEW)
            PBCUtils::minimumImageGeneral(m_cell_bohr, d0, d1, d2);
        else
            PBCUtils::applyMinimumImageOrtho(m_cell_bohr.oc, d0, d1, d2);
        return Eigen::Vector3d(ref(0) + d0, ref(1) + d1, ref(2) + d2);
    };
    typename VirialRowsOf<VIRIAL || COOP>::type rows;  // N1 (COOP reuses the row recorder to scale the triple's rows)

    for (int idx = begin; idx < end; ++idx) {
        const auto& hb = m_hbonds[idx];
        // Partitions own disjoint index ranges, so writing slot idx needs no lock.
        const bool record = m_record_hb_energies && idx < static_cast<int>(m_hb_triple_energy.size());
        if (record)
            m_hb_triple_energy[idx] = 0.0;

        Eigen::Vector3d pos_H = m_geometry.row(hb.j).transpose();
        Eigen::Vector3d pos_A = imageNear(hb.i, pos_H);
        Eigen::Vector3d pos_B = imageNear(hb.k, pos_H);

        double r_AH = (pos_H - pos_A).norm();
        double r_HB = (pos_B - pos_H).norm();
        double r_AB = (pos_B - pos_A).norm();

        if (r_AB > hb.r_cut) continue;

        double r_AH_4 = r_AH * r_AH * r_AH * r_AH;
        double r_HB_4 = r_HB * r_HB * r_HB * r_HB;
        double denom_DA = 1.0 / (r_AH_4 + r_HB_4);

        // HBond uses Phase 1 topology charges from struct (same as ForceFieldThread)
        // NOT Phase 2 EEQ charges — Fortran gfnff_engrad uses nhb1/nhb2 list charges
        double Q_H = ws_charge_scaling(hb.q_H, HB_ST, HB_SF);
        double Q_A = ws_charge_scaling(-hb.q_A, HB_ST, HB_SF);
        double Q_B = ws_charge_scaling(-hb.q_B, HB_ST, HB_SF);

        double bas = (Q_A * hb.basicity_A * r_AH_4 + Q_B * hb.basicity_B * r_HB_4) * denom_DA;
        double aci = (hb.acidity_B * r_AH_4 + hb.acidity_A * r_HB_4) * denom_DA;

        int elem_A = m_atom_types[hb.i];
        int elem_B = m_atom_types[hb.k];
        double r_vdw_AB = covalent_radii[elem_A - 1] + covalent_radii[elem_B - 1];

        double damp_short = ws_damping_short_range(r_AB, r_vdw_AB, HB_SCUT, HB_ALP);
        double damp_long = ws_damping_long_range(r_AB, HB_LONGCUT, HB_ALP);
        double damp_env = damp_short * damp_long;

        double damp_outl = ws_damping_out_of_line(r_AH, r_HB, r_AB, r_vdw_AB, HB_BACUT);

        double outl_nb_tot = 1.0;
        if (hb.case_type >= 2) {
            double hbnbcut_save = (elem_B == 7 && hb.neighbors_B.size() == 1) ? 2.0 : HB_NBCUT;
            for (int nb : hb.neighbors_B) {
                Eigen::Vector3d pos_nb = imageNear(nb, pos_B);
                double r_Anb = (pos_nb - pos_A).norm();
                double r_Bnb = (pos_nb - pos_B).norm();
                double expo_nb = (hbnbcut_save / r_vdw_AB) * ((r_Anb + r_Bnb) / r_AB - 1.0);
                outl_nb_tot *= (2.0 / (1.0 + std::exp(-expo_nb)) - 1.0);
            }
        }

        double rdamp;
        if (hb.case_type >= 2) {
            rdamp = damp_env * (1.8 / (r_HB * r_HB * r_HB) - 0.8 / (r_AB * r_AB * r_AB));
        } else {
            rdamp = damp_env / (r_AB * r_AB * r_AB);
        }

        // Case 4: Virtual LP (with gradient variables)
        // Claude Generated (Mar 2026): Port from ForceFieldThread with LP gradient support
        double outl_lp = 1.0;
        Eigen::Vector3d lp_pos = pos_B;
        double lp_dist = 0.0;
        int nbb_lp = 0;
        Eigen::Vector3d lp_vector = Eigen::Vector3d::Zero();
        if (hb.case_type == 4) {
            int z_B = m_atom_types[hb.k];
            double repz_B = (z_B >= 1 && z_B <= static_cast<int>(tables().repz.size()))
                          ? tables().repz[z_B - 1] : 1.0;
            lp_dist = 0.50 - 0.018 * repz_B;
            static constexpr double HBLPCUT = 56.0;

            nbb_lp = static_cast<int>(hb.neighbors_B.size());
            for (int nb_idx : hb.neighbors_B) {
                lp_vector += (imageNear(nb_idx, pos_B) - pos_B);
            }
            double vnorm = lp_vector.norm();
            if (vnorm > 1e-10 && nbb_lp > 0) {
                lp_pos = pos_B + (-lp_dist) * (lp_vector / vnorm);
                double ralp = (pos_A - lp_pos).norm();
                double expo_lp_val = (HBLPCUT / r_vdw_AB) * ((ralp + lp_dist + 1e-12) / r_AB - 1.0);
                outl_lp = 2.0 / (1.0 + std::exp(expo_lp_val));
            } else {
                nbb_lp = 0;
                outl_lp = 1.0;
            }
        }

        double qhoutl = Q_H * damp_outl * outl_nb_tot * outl_lp;

        // Case 3: eangl + etors (with gradient data)
        // Claude Generated (Mar 2026): Full port from ForceFieldThread with gradient
        // Reference: gfnff_engrad.F90:2574-2583 (egbend_nci_mul), 2529-2557 (egtors_nci_mul)
        double eangl = 1.0, etors = 1.0;
        struct TorsGrad {
            double energy;
            Eigen::Matrix<double, 4, 3> grad;
            int D_idx;
        };
        std::vector<TorsGrad> tors_data;
        Eigen::Matrix<double, 3, 3> gangl_3body = Eigen::Matrix<double, 3, 3>::Zero();
        int jj_idx = -1, kk_idx = -1, ll_idx = -1;

        if (hb.case_type == 3 && hb.acceptor_parent_index != -1) {
            int B_idx = hb.k;
            int C_idx = hb.acceptor_parent_index;
            int H_idx = hb.j;
            jj_idx = B_idx;
            kk_idx = C_idx;
            ll_idx = H_idx;

            // eangl: angle bending H...B=C (matching ForceFieldThread exactly)
            {
                double c0 = 120.0 * M_PI / 180.0;
                double fc_bend = 1.0 - BEND_HB;
                double kijk = fc_bend / ((std::cos(0.0) - std::cos(c0)) * (std::cos(0.0) - std::cos(c0)));

                Eigen::Vector3d va = imageNear(C_idx, pos_B);  // C next to B (A4b)
                Eigen::Vector3d vb = pos_B;
                Eigen::Vector3d vc = pos_H;

                Eigen::Vector3d vab = va - vb;
                Eigen::Vector3d vcb = vc - vb;
                double rab2_a = vab.squaredNorm();
                double rcb2_a = vcb.squaredNorm();
                Eigen::Vector3d vp = vcb.cross(vab);
                double rp = vp.norm() + 1e-14;

                double cosa = vab.dot(vcb) / (std::sqrt(rab2_a) * std::sqrt(rcb2_a) + 1e-14);
                cosa = std::clamp(cosa, -1.0, 1.0);
                double theta_a = std::acos(cosa);

                double ea, deddt;
                if (M_PI - c0 < 1e-6) {
                    double dt = theta_a - c0;
                    ea = kijk * dt * dt;
                    deddt = 2.0 * kijk * dt;
                } else {
                    ea = kijk * (cosa - std::cos(c0)) * (cosa - std::cos(c0));
                    deddt = 2.0 * kijk * std::sin(theta_a) * (std::cos(c0) - cosa);
                }
                eangl = 1.0 - ea;

                if (m_do_gradient) {
                    Eigen::Vector3d deda_v = vab.cross(vp) * (-deddt / (rab2_a * rp));
                    Eigen::Vector3d dedc_v = vcb.cross(vp) * (deddt / (rcb2_a * rp));
                    Eigen::Vector3d dedb_v = deda_v + dedc_v;
                    gangl_3body.row(0) = dedb_v.transpose();
                    gangl_3body.row(1) = -deda_v.transpose();
                    gangl_3body.row(2) = -dedc_v.transpose();
                }
            }

            // etors: product of torsion terms D-B-C-H (with gradient)
            const Eigen::Vector3d pos_C = imageNear(C_idx, pos_B);
            for (int D_idx : hb.neighbors_C) {
                if (D_idx == B_idx) continue;
                Matrix dihedral_grad;
                double phi = GFNFF_Geometry::calculateDihedralAngle(
                    imageNear(D_idx, pos_C),  // D next to C (A4b)
                    pos_B,
                    pos_C,
                    pos_H,
                    dihedral_grad, m_do_gradient);

                double tshift = TORS_HB;
                double fc_tors = (1.0 - tshift) / 2.0;
                double phi0_tors = M_PI / 2.0;
                int rn = 2;
                double dphi1 = phi - phi0_tors;
                double c1 = rn * dphi1 + M_PI;
                double et = (1.0 + std::cos(c1)) * fc_tors + tshift;
                double dij = -rn * std::sin(c1) * fc_tors;

                TorsGrad tg;
                tg.energy = et;
                tg.D_idx = D_idx;
                tg.grad = Eigen::Matrix<double, 4, 3>::Zero();
                if (m_do_gradient && dihedral_grad.rows() == 4) {
                    for (int a = 0; a < 4; ++a) {
                        tg.grad.row(a) = dij * dihedral_grad.row(a);
                    }
                }
                tors_data.push_back(tg);
            }

            etors = 1.0;
            for (const auto& tg : tors_data) {
                etors *= tg.energy;
            }
        }

        // Energy: case-specific formula (matching ForceFieldThread)
        double global_scale = 1.0;
        if (hb.case_type == 2 || hb.case_type == 4) global_scale = XHACI_GLOBABH;
        else if (hb.case_type == 3) global_scale = XHACI_COH;

        double E_HB;
        if (hb.case_type >= 2) {
            double const_val = hb.acidity_A * hb.basicity_B * Q_A * Q_B * global_scale;
            E_HB = -rdamp * qhoutl * const_val * eangl * etors;
        } else {
            E_HB = -bas * aci * rdamp * qhoutl;
        }
        acc.energy.hbond += E_HB;
        if (record)
            m_hb_triple_energy[idx] = E_HB;

        // hb_cooperativity (Claude Generated, Nov 2026): S = n_acc(A) + n_don(B) over the other donor-bonded triples,
        // without the two triples between the same pair of molecules (sequential motifs); T = n_don(A) + n_acc(B)
        // without the triple itself (double-donor / double-acceptor motifs). E_coop = (c S - a T) E_HB; case 1: 0.
        double coop_S = 0.0, coop_E = 0.0;  // coop_S holds c S - a T (the factor f - 1)
        if constexpr (COOP) {
            coop_used.clear();
            if (hb.case_type >= 2 && !m_hb_coop_entries.empty()) {
                for (int e = m_hb_coop_acc_off[hb.i]; e < m_hb_coop_acc_off[hb.i + 1]; ++e) {
                    const int t = m_hb_coop_acc_list[e];
                    if (m_hb_coop_entries[t].A == hb.k || m_hb_coop_entries[t].w == 0.0) continue;  // B donating to A: same pair
                    coop_S += coop_c * m_hb_coop_entries[t].w;
                    coop_used.emplace_back(t, coop_c);
                }
                for (int e = m_hb_coop_don_off[hb.k]; e < m_hb_coop_don_off[hb.k + 1]; ++e) {
                    const int t = m_hb_coop_don_list[e];
                    if (m_hb_coop_entries[t].B == hb.i || m_hb_coop_entries[t].w == 0.0) continue;  // B donating to A: same pair
                    coop_S += coop_c * m_hb_coop_entries[t].w;
                    coop_used.emplace_back(t, coop_c);
                }
                if (coop_a != 0.0) {
                    for (int e = m_hb_coop_don_off[hb.i]; e < m_hb_coop_don_off[hb.i + 1]; ++e) {
                        const int t = m_hb_coop_don_list[e];
                        const HBCoopEntry& en = m_hb_coop_entries[t];
                        if ((en.H == hb.j && en.B == hb.k) || en.w == 0.0) continue;  // the triple itself
                        coop_S -= coop_a * en.w;
                        coop_used.emplace_back(t, -coop_a);
                    }
                    for (int e = m_hb_coop_acc_off[hb.k]; e < m_hb_coop_acc_off[hb.k + 1]; ++e) {
                        const int t = m_hb_coop_acc_list[e];
                        const HBCoopEntry& en = m_hb_coop_entries[t];
                        if ((en.H == hb.j && en.A == hb.i) || en.w == 0.0) continue;  // the triple itself
                        coop_S -= coop_a * en.w;
                        coop_used.emplace_back(t, -coop_a);
                    }
                }
                coop_E = coop_S * E_HB;
                acc.energy.hbond += coop_E;
                acc.energy.hbond_coop += coop_E;
                if (record)
                    m_hb_triple_energy[idx] += coop_E;
            }
        }

        static const bool hb_dump = (curcuma::gfnff::devflag("dev_hb_dump"));  // once, not per triple
        if (hb_dump && std::abs(E_HB) > 1e-13) {
            fmt::print("HBTRIP A={:3d} H={:3d} B={:3d} case={} E={:.12f}\n",
                       hb.i+1, hb.j+1, hb.k+1, hb.case_type, E_HB);
        }

        // Claude Generated (May 2026, HB-investigation): per-case split for Fortran comparison
        switch (hb.case_type) {
            case 1: acc.energy.hbond_case1 += E_HB; ++acc.energy.hbond_case1_count; break;
            case 2: acc.energy.hbond_case2 += E_HB; ++acc.energy.hbond_case2_count; break;
            case 3: acc.energy.hbond_case3 += E_HB; ++acc.energy.hbond_case3_count; break;
            case 4: acc.energy.hbond_case4 += E_HB; ++acc.energy.hbond_case4_count; break;
            default: break;
        }
        if constexpr (COOP) {  // the cooperative part belongs to the same case (sum of cases = hbond)
            switch (hb.case_type) {
                case 2: acc.energy.hbond_case2 += coop_E; break;
                case 3: acc.energy.hbond_case3 += coop_E; break;
                case 4: acc.energy.hbond_case4 += coop_E; break;
                default: break;
            }
        }

        // ========== ANALYTICAL GRADIENT CALCULATION ==========
        // Claude Generated (Mar 2026): Complete port from ForceFieldThread
        // Reference: gfnff_engrad.F90 - abhgfnff_eg1/eg2new/eg2_rnr/eg3
        if (m_do_gradient) {
            if constexpr (VIRIAL || COOP) {  // N1: every atom a gradient row below can reach, at its frame position
                rows.begin();
                rows.add(hb.i, pos_A, acc.gradient);
                rows.add(hb.j, pos_H, acc.gradient);
                rows.add(hb.k, pos_B, acc.gradient);
                for (int nb : hb.neighbors_B)
                    rows.add(nb, imageNear(nb, pos_B), acc.gradient);
                if (hb.case_type == 3 && hb.acceptor_parent_index != -1) {
                    const Eigen::Vector3d pc = imageNear(hb.acceptor_parent_index, pos_B);
                    rows.add(hb.acceptor_parent_index, pc, acc.gradient);
                    for (int D_idx : hb.neighbors_C)
                        if (D_idx != hb.k)
                            rows.add(D_idx, imageNear(D_idx, pc), acc.gradient);
                }
            }
            // Fortran convention distance vectors (all in Bohr)
            Eigen::Vector3d drab = pos_A - pos_B;  // A - B
            Eigen::Vector3d drah = pos_A - pos_H;  // A - H
            Eigen::Vector3d drbh = pos_B - pos_H;  // B - H

            double rab2 = r_AB * r_AB;
            double rbh2 = r_HB * r_HB;
            double rah2 = r_AH * r_AH;
            double rahprbh = r_AH + r_HB + 1e-12;

            // Damping derivative intermediates
            double ratio1 = std::pow(rab2 / HB_LONGCUT, HB_ALP);
            double shortcut = HB_SCUT * r_vdw_AB;
            double ratio3 = std::pow(shortcut / rab2, HB_ALP);
            double ddamp = (-2.0 * HB_ALP * ratio1 / (1.0 + ratio1))
                         + ( 2.0 * HB_ALP * ratio3 / (1.0 + ratio3));

            // Out-of-line intermediates for gradient
            double expo = (HB_BACUT / r_vdw_AB) * (rahprbh / r_AB - 1.0);
            if (expo > 15.0) continue;  // Fortran early return (gfnff_engrad.F90:1781)
            double ratio2 = std::exp(expo);

            Eigen::Vector3d ga = Eigen::Vector3d::Zero();
            Eigen::Vector3d gb = Eigen::Vector3d::Zero();
            Eigen::Vector3d gh = Eigen::Vector3d::Zero();

            if (hb.case_type >= 2) {
                // ===== Case 2/3/4: abhgfnff_eg2new gradient =====
                const double p_bh = 1.0 + tables().gen.hbabmix;   // 1 + hbabmix (runtime table)
                const double p_ab = -tables().gen.hbabmix;  // -hbabmix
                double rbhdamp = damp_env * p_bh / (rbh2 * r_HB);
                double rabdamp = damp_env * p_ab / (rab2 * r_AB);

                double const_val = hb.acidity_A * hb.basicity_B * Q_A * Q_B * global_scale;
                double dterm  = -qhoutl * eangl * etors * const_val;
                double aterm  = -rdamp * Q_H * outl_nb_tot * outl_lp * eangl * etors * const_val;
                double nbterm = -rdamp * Q_H * damp_outl * outl_lp * eangl * etors * const_val;

                // Damping part: rab
                double gi = ((rabdamp + rbhdamp) * ddamp - 3.0 * rabdamp) / rab2;
                gi *= dterm;
                Eigen::Vector3d dg = gi * drab;
                ga = dg;
                gb = -dg;

                // Damping part: rbh
                gi = -3.0 * rbhdamp / rbh2;
                gi *= dterm;
                dg = gi * drbh;
                gb += dg;
                gh = -dg;

                // Out-of-line: rab
                double tmp1 = -2.0 * aterm * ratio2 * expo
                            / ((1.0 + ratio2) * (1.0 + ratio2))
                            / (rahprbh - r_AB);
                gi = -tmp1 * rahprbh / rab2;
                dg = gi * drab;
                ga += dg;
                gb -= dg;

                // Out-of-line: rah, rbh
                gi = tmp1 / r_AH;
                Eigen::Vector3d dga_outl = gi * drah;
                ga += dga_outl;
                gi = tmp1 / r_HB;
                Eigen::Vector3d dgb_outl = gi * drbh;
                gb += dgb_outl;
                gh += -dga_outl - dgb_outl;

                // Neighbor out-of-line gradient (Case >= 2)
                double hbnbcut_g = (elem_B == 7 && hb.neighbors_B.size() == 1) ? 2.0 : HB_NBCUT;
                for (size_t nb_i = 0; nb_i < hb.neighbors_B.size(); ++nb_i) {
                    int nb = hb.neighbors_B[nb_i];
                    Eigen::Vector3d pos_nb = imageNear(nb, pos_B);
                    Eigen::Vector3d dranb = pos_A - pos_nb;
                    Eigen::Vector3d drbnb = pos_B - pos_nb;
                    double ranb = dranb.norm();
                    double rbnb = drbnb.norm();
                    double ranbprbnb = ranb + rbnb + 1e-12;

                    double expo_nb_i = (hbnbcut_g / r_vdw_AB) * (ranbprbnb / r_AB - 1.0);
                    double ratio2_nb_i = std::exp(-expo_nb_i);
                    double outl_nb_i = 2.0 / (1.0 + ratio2_nb_i) - 1.0;

                    double outl_nb_others = 1.0;
                    if (std::abs(outl_nb_i) > 1e-12) {
                        outl_nb_others = outl_nb_tot / outl_nb_i;
                    }

                    double tmp2 = 2.0 * nbterm * outl_nb_others * ratio2_nb_i * expo_nb_i
                                / ((1.0 + ratio2_nb_i) * (1.0 + ratio2_nb_i))
                                / (ranbprbnb - r_AB);

                    double gi_nb = -tmp2 * ranbprbnb / rab2;
                    dg = gi_nb * drab;
                    ga += dg;
                    gb -= dg;

                    gi_nb = tmp2 / ranb;
                    Eigen::Vector3d dga_nb = gi_nb * dranb;
                    ga += dga_nb;
                    gi_nb = tmp2 / rbnb;
                    Eigen::Vector3d dgb_nb = gi_nb * drbnb;
                    gb += dgb_nb;
                    acc.gradient.row(nb) += (-dga_nb - dgb_nb).transpose();
                }

                // Case 4: LP out-of-line gradient
                if (hb.case_type == 4 && nbb_lp > 0) {
                    double lpterm = -rdamp * Q_H * damp_outl * outl_nb_tot * const_val;
                    double ralp = (pos_A - lp_pos).norm();
                    double rblp = lp_dist;
                    double ralpprblp = ralp + rblp + 1e-12;
                    static constexpr double HBLPCUT = 56.0;
                    double expo_lp_val = (HBLPCUT / r_vdw_AB) * (ralpprblp / r_AB - 1.0);
                    double ratio2_lp_val = std::exp(expo_lp_val);

                    // LP out-of-line: rab
                    double tmp3 = -2.0 * lpterm * ratio2_lp_val * expo_lp_val
                                / ((1.0 + ratio2_lp_val) * (1.0 + ratio2_lp_val))
                                / (ralpprblp - r_AB);
                    double gi_lp = -tmp3 * ralpprblp / rab2;
                    Eigen::Vector3d dg_lp = gi_lp * drab;
                    ga += dg_lp;
                    gb -= dg_lp;

                    // LP out-of-line: ralp
                    Eigen::Vector3d dralp = pos_A - lp_pos;
                    gi_lp = tmp3 / (ralp + 1e-12);
                    Eigen::Vector3d dga_lp = gi_lp * dralp;
                    ga += dga_lp;

                    // Fortran: gb -= dga (uses dga, not dgb)
                    gb -= dga_lp;
                    Eigen::Vector3d glp = -dga_lp;

                    // LP neighbor chain rule
                    double vnorm = lp_vector.norm();
                    if (vnorm > 1e-10) {
                        Eigen::Matrix3d gii = Eigen::Matrix3d::Zero();
                        for (int col = 0; col < 3; ++col) {
                            Eigen::Vector3d unit_vec = Eigen::Vector3d::Zero();
                            unit_vec(col) = -1.0;
                            gii.col(col) = -lp_dist * static_cast<double>(nbb_lp)
                                         * (unit_vec / vnorm + lp_vector * lp_vector(col) / std::pow(vnorm, 3.0));
                        }
                        Eigen::Vector3d gnb_lp = gii * glp;
                        gb += gnb_lp;
                        Eigen::Vector3d gnb_lp_share = gnb_lp / static_cast<double>(nbb_lp);
                        for (int nb_idx : hb.neighbors_B) {
                            acc.gradient.row(nb_idx) -= gnb_lp_share.transpose();
                        }
                    }
                }

                // Case 3: angle bending and torsion gradient contributions
                if (hb.case_type == 3 && jj_idx >= 0) {
                    double bterm_c3 = -rdamp * qhoutl * etors * const_val;
                    double tterm_c3 = -rdamp * qhoutl * eangl * const_val;

                    acc.gradient.row(jj_idx) += bterm_c3 * gangl_3body.row(0);
                    acc.gradient.row(kk_idx) += bterm_c3 * gangl_3body.row(1);
                    acc.gradient.row(ll_idx) += bterm_c3 * gangl_3body.row(2);

                    for (size_t k = 0; k < tors_data.size(); ++k) {
                        double factor_k = (std::abs(tors_data[k].energy) > 1e-12)
                                        ? etors / tors_data[k].energy : 0.0;
                        double t_k = factor_k * tterm_c3;
                        acc.gradient.row(tors_data[k].D_idx) += t_k * tors_data[k].grad.row(0);
                        acc.gradient.row(jj_idx)             += t_k * tors_data[k].grad.row(1);
                        acc.gradient.row(kk_idx)             += t_k * tors_data[k].grad.row(2);
                        acc.gradient.row(ll_idx)             += t_k * tors_data[k].grad.row(3);
                    }
                }
            } else {
                // ===== Case 1: abhgfnff_eg1 gradient =====
                double caa = Q_A * hb.basicity_A;
                double cbb = Q_B * hb.basicity_B;

                double rterm = -aci * rdamp * qhoutl;
                double dterm = -aci * bas * qhoutl;
                double sterm = -rdamp * bas * qhoutl;
                double aterm = -aci * bas * rdamp * Q_H;

                double denom_val = 1.0 / (r_AH_4 + r_HB_4);
                double tmp = denom_val * denom_val * 4.0;
                double dd24a = rah2 * r_HB_4 * tmp;
                double dd24b = rbh2 * r_AH_4 * tmp;

                // Donor-acceptor: bas
                double gi = (caa - cbb) * dd24a * rterm;
                ga = gi * drah;
                gi = (cbb - caa) * dd24b * rterm;
                gb = gi * drbh;
                gh = -ga - gb;

                // Donor-acceptor: aci
                gi = (hb.acidity_B - hb.acidity_A) * dd24a;
                Eigen::Vector3d dga_aci = gi * drah * sterm;
                ga += dga_aci;
                gi = (hb.acidity_A - hb.acidity_B) * dd24b;
                Eigen::Vector3d dgb_aci = gi * drbh * sterm;
                gb += dgb_aci;
                gh += -dga_aci - dgb_aci;

                // Damping: rab
                gi = rdamp * (ddamp - 3.0) / rab2;
                Eigen::Vector3d dg = gi * drab * dterm;
                ga += dg;
                gb -= dg;

                // Out-of-line: rab
                gi = aterm * 2.0 * ratio2 * expo * rahprbh
                   / ((1.0 + ratio2) * (1.0 + ratio2))
                   / (rahprbh - r_AB) / rab2;
                dg = gi * drab;
                ga += dg;
                gb -= dg;

                // Out-of-line: rah, rbh
                double tmp_outl = -2.0 * aterm * ratio2 * expo
                                / ((1.0 + ratio2) * (1.0 + ratio2))
                                / (rahprbh - r_AB);
                Eigen::Vector3d dga_outl = drah * tmp_outl / r_AH;
                ga += dga_outl;
                Eigen::Vector3d dgb_outl = drbh * tmp_outl / r_HB;
                gb += dgb_outl;
                gh += -dga_outl - dgb_outl;
            }

            // Accumulate: A=hb.i, B=hb.k, H=hb.j
            acc.gradient.row(hb.i) += ga.transpose();
            acc.gradient.row(hb.k) += gb.transpose();
            acc.gradient.row(hb.j) += gh.transpose();
            if constexpr (COOP) {
                // d(f E_t)/dr = f dE_t/dr + E_t d(c S - a T)/dr: scale the rows this triple wrote by f - 1 ...
                if (coop_S != 0.0) {
                    const double fm1 = coop_S;
                    for (const auto& x : rows.e) {
                        const Eigen::RowVector3d dG = acc.gradient.row(x.atom) - x.before;
                        acc.gradient.row(x.atom) += fm1 * dG;
                    }
                }
            }
            if constexpr (VIRIAL)
                rows.finish(acc.gradient, acc.virial.hbond);  // N1 (the expo > 15 'continue' above wrote no row: 0)
            if constexpr (COOP) {
                // ... then the count derivative on the (H', B') pairs of the entries that formed S and T (pair form, so
                // the virial is the pair contraction, after rows.finish so that these rows are not counted twice)
                if (!coop_used.empty()) {
                    for (const auto& [t, coef] : coop_used) {
                        const HBCoopEntry& en = m_hb_coop_entries[t];
                        const Eigen::Vector3d gH = (coef * E_HB) * en.dw_dH;
                        acc.gradient.row(en.H) += gH.transpose();
                        acc.gradient.row(en.B) -= gH.transpose();
                        if constexpr (VIRIAL)
                            virialPair(acc.virial.hbond, en.d_HB, gH);
                    }
                }
            }
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_hb += (acc.gradient - grad_before);
}

// ============================================================================
// Halogen Bonds (three-body A-X...B)
// Reference: gfnff_engrad.F90 - rbxgfnff_eg
// ============================================================================

template <bool VIRIAL, bool SKEW>
void FFWorkspace::calcHalogenBondsImpl(int p)
{
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].xbonds;
    if (begin == end) return;

    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    using namespace GFNFFParameters;

    // Nov 2026 (WP-PERIODIC-NONBONDED A4b): with a cell A and B are the minimum images next to the
    // halogen X (local image frame as in calcHydrogenBonds); the r_XB cut r_cut = 20 Bohr is below
    // L_min/2 (checked in GFNFF::activeCutoffsBohr), so the image of B within it is unique.
    const bool pbc = m_cell_bohr.active;
    for (int idx = begin; idx < end; ++idx) {
        const auto& xb = m_xbonds[idx];

        Eigen::Vector3d pos_A = m_geometry.row(xb.i).transpose();
        Eigen::Vector3d pos_X = m_geometry.row(xb.j).transpose();
        Eigen::Vector3d pos_B = m_geometry.row(xb.k).transpose();
        if (pbc) {
            for (Eigen::Vector3d* p : { &pos_A, &pos_B }) {
                double d0 = (*p)(0) - pos_X(0), d1 = (*p)(1) - pos_X(1), d2 = (*p)(2) - pos_X(2);
                if constexpr (SKEW)  // Dec 2026: template parameter, see calcHydrogenBondsImpl
                    PBCUtils::minimumImageGeneral(m_cell_bohr, d0, d1, d2);
                else
                    PBCUtils::applyMinimumImageOrtho(m_cell_bohr.oc, d0, d1, d2);
                *p = Eigen::Vector3d(pos_X(0) + d0, pos_X(1) + d1, pos_X(2) + d2);
            }
        }

        Eigen::Vector3d r_AX_vec = pos_X - pos_A;
        Eigen::Vector3d r_XB_vec = pos_B - pos_X;
        Eigen::Vector3d r_AB_vec = pos_B - pos_A;

        double r_AX = r_AX_vec.norm();
        double r_XB = r_XB_vec.norm();
        double r_AB = r_AB_vec.norm();

        if (r_XB > xb.r_cut) continue;

        // Claude Generated (Mar 2026): Fixed to match ForceFieldThread exactly
        int elem_A = m_atom_types[xb.i];
        int elem_B = m_atom_types[xb.k];
        double r_vdw_AB = covalent_radii[elem_A - 1] + covalent_radii[elem_B - 1];

        double damp_short = ws_damping_short_range(r_XB, r_vdw_AB, XB_SCUT, HB_ALP);
        double damp_long = ws_damping_long_range(r_XB, HB_LONGCUT_XB, HB_ALP);

        // XB out-of-line: uses xbacut directly, not divided by radab
        double ratio_outl = (r_AX + r_XB) / r_AB;
        double expo_outl = XB_BACUT * (ratio_outl - 1.0);
        if (expo_outl > 15.0) continue;  // Early exit matching Fortran
        double damp_outl = 2.0 / (1.0 + std::exp(expo_outl));

        double Q_X = ws_charge_scaling(xb.q_X, XB_ST, XB_SF);
        double Q_B = ws_charge_scaling(-xb.q_B, XB_ST, XB_SF);

        // Energy: R_damp = damp_short * damp_long * damp_outl / r_XB^3
        // (Fixed: was r_AB^3, now r_XB^3 matching ForceFieldThread/Fortran)
        double R_damp = damp_short * damp_long * damp_outl / (r_XB * r_XB * r_XB);
        double E_XB = -R_damp * Q_B * xb.acidity_X * Q_X;
        acc.energy.xbond += E_XB;

        // ========== ANALYTICAL GRADIENT CALCULATION ==========
        // Claude Generated (Mar 2026): Port from ForceFieldThread
        // Reference: gfnff_engrad.F90 - rbxgfnff_eg()
        if (m_do_gradient) {
            // Short-range damping derivative w.r.t. r_XB.
            // damp_s = 1/(1+t), t = (scut*rvdw/r^2)^alp, dt/dr = -2*alp*t/r
            // => d(damp_s)/dr = +2*alp*damp_s*t / (r*(1+t))
            // (Fortran rbxgfnff_eg: +2*hbalp*ratio3/(1+ratio3); Known Issue #46, sign was wrong)
            double ratio_short = XB_SCUT * r_vdw_AB / (r_XB * r_XB);
            double damp_short_term = std::pow(ratio_short, HB_ALP);
            double ddamp_short_dr = 2.0 * HB_ALP * damp_short * damp_short_term
                                  / (r_XB * (1.0 + damp_short_term));

            // Long-range damping derivative w.r.t. r_XB.
            // damp_l = 1/(1+u), u = (r^2/longcut)^alp, du/dr = 2*alp*u/r
            // => d(damp_l)/dr = -2*alp*damp_l*u / (r*(1+u))
            // (Fortran: -2*hbalp*ratio1/(1+ratio1); Known Issue #46, was r/longcut instead of 1/r)
            double ratio_long = (r_XB * r_XB) / HB_LONGCUT_XB;
            double damp_long_term = std::pow(ratio_long, HB_ALP);
            double ddamp_long_dr = -2.0 * HB_ALP * damp_long * damp_long_term
                                 / (r_XB * (1.0 + damp_long_term));

            // Out-of-line damping derivatives
            double exp_term = std::exp(expo_outl);
            double denom_outl = 1.0 + exp_term;
            double ddamp_outl_drAX = -2.0 * exp_term * XB_BACUT
                                   / (r_AB * denom_outl * denom_outl);
            double ddamp_outl_drXB = ddamp_outl_drAX;
            double ddamp_outl_drAB = 2.0 * exp_term * XB_BACUT * (r_AX + r_XB)
                                   / (r_AB * r_AB * denom_outl * denom_outl);

            // R_damp chain rule derivatives
            double dRdamp_drXB = (ddamp_short_dr * damp_long * damp_outl
                                + damp_short * ddamp_long_dr * damp_outl
                                + damp_short * damp_long * ddamp_outl_drXB) / (r_XB * r_XB * r_XB)
                               - 3.0 * R_damp / r_XB;
            double dRdamp_drAX = damp_short * damp_long * ddamp_outl_drAX / (r_XB * r_XB * r_XB);
            double dRdamp_drAB = damp_short * damp_long * ddamp_outl_drAB / (r_XB * r_XB * r_XB);

            double E_prefactor = -Q_B * xb.acidity_X * Q_X;
            double dE_drXB = E_prefactor * dRdamp_drXB;
            double dE_drAX = E_prefactor * dRdamp_drAX;
            double dE_drAB = E_prefactor * dRdamp_drAB;

            Eigen::Vector3d grad_rAX_unit = r_AX_vec / (r_AX + 1e-14);
            Eigen::Vector3d grad_rXB_unit = r_XB_vec / (r_XB + 1e-14);
            Eigen::Vector3d grad_rAB_unit = r_AB_vec / (r_AB + 1e-14);

            // A: dr_AX/dA = -unit_AX, dr_AB/dA = -unit_AB
            Eigen::Vector3d grad_A = -dE_drAX * grad_rAX_unit - dE_drAB * grad_rAB_unit;
            // X: dr_AX/dX = +unit_AX, dr_XB/dX = -unit_XB
            Eigen::Vector3d grad_X = dE_drAX * grad_rAX_unit - dE_drXB * grad_rXB_unit;
            // B: dr_XB/dB = +unit_XB, dr_AB/dB = +unit_AB
            Eigen::Vector3d grad_B = dE_drXB * grad_rXB_unit + dE_drAB * grad_rAB_unit;

            acc.gradient.row(xb.i) += grad_A.transpose();
            acc.gradient.row(xb.j) += grad_X.transpose();
            acc.gradient.row(xb.k) += grad_B.transpose();
            if constexpr (VIRIAL) {  // N1: frame anchored on X; grad_X = -(grad_A + grad_B)
                virialPair(acc.virial.xbond, Eigen::Vector3d(pos_A - pos_X), grad_A);
                virialPair(acc.virial.xbond, Eigen::Vector3d(pos_B - pos_X), grad_B);
            }
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_xb += (acc.gradient - grad_before);
}

// ============================================================================
// ATM Three-Body Dispersion (Axilrod-Teller-Muto)
// Reference: external/cpp-d4/src/damping/atm.cpp:70-138
// ============================================================================

void FFWorkspace::calcATM(int p)
{
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].atm_triples;
    if (begin == end) return;

    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    using namespace GFNFFParameters;

    for (int idx = begin; idx < end; ++idx) {
        const auto& triple = m_atm_triples[idx];

        Eigen::Vector3d pos_i = m_geometry.row(triple.i).transpose();
        Eigen::Vector3d pos_j = m_geometry.row(triple.j).transpose();
        Eigen::Vector3d pos_k = m_geometry.row(triple.k).transpose();

        double rij = (pos_i - pos_j).norm();
        double rik = (pos_i - pos_k).norm();
        double rjk = (pos_j - pos_k).norm();

        double r2ij = rij * rij, r2ik = rik * rik, r2jk = rjk * rjk;

        double c9 = triple.s9 * std::sqrt(std::fabs(triple.C6_ij * triple.C6_ik * triple.C6_jk));

        int zi = m_atom_types[triple.i], zj = m_atom_types[triple.j], zk = m_atom_types[triple.k];
        // Claude Generated (May 2026, GPU/CPU 8.9 µEh fix): GFN-FF covalent radii
        // (covalent_rad_d3). Earlier rcov_bohr (= r0_gfnff) was a GFN-FF-specific bond-r0
        // table, not the covalent radii ATM expects. Drove the polymer ATM mismatch.
        // (Jul 2026) The GPU uploads its rcov from this same covalent_rad_d3 array now.
        double r_cov_i = (zi > 0 && zi <= static_cast<int>(covalent_rad_d3.size())) ? covalent_rad_d3[zi - 1] : 1.0;
        double r_cov_j = (zj > 0 && zj <= static_cast<int>(covalent_rad_d3.size())) ? covalent_rad_d3[zj - 1] : 1.0;
        double r_cov_k = (zk > 0 && zk <= static_cast<int>(covalent_rad_d3.size())) ? covalent_rad_d3[zk - 1] : 1.0;

        double r0ij = triple.a1 * std::sqrt(3.0 * r_cov_i * r_cov_j) + triple.a2;
        double r0ik = triple.a1 * std::sqrt(3.0 * r_cov_i * r_cov_k) + triple.a2;
        double r0jk = triple.a1 * std::sqrt(3.0 * r_cov_j * r_cov_k) + triple.a2;

        double rijk = rij * rik * rjk;
        double r2ijk = r2ij * r2ik * r2jk;
        double r3ijk = rijk * r2ijk;

        double fdmp = 1.0 / (1.0 + 6.0 * std::pow(r0ij * r0ik * r0jk / rijk, triple.alp / 3.0));

        double A = r2ij + r2jk - r2ik;
        double B = r2ij + r2ik - r2jk;
        double C = r2ik + r2jk - r2ij;
        double ang = (0.375 * A * B * C / r2ijk + 1.0) / r3ijk;

        acc.energy.atm += ang * fdmp * c9 / 3.0 * triple.triple_scale;
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_atm += (acc.gradient - grad_before);
}

// ============================================================================
// ATM Gradient (analytical)
// Reference: external/cpp-d4/src/damping/atm.cpp:141-289
// ============================================================================

template <bool VIRIAL>
void FFWorkspace::calcATMGradientImpl(int p)
{
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].atm_triples;
    if (begin == end) return;

    using namespace GFNFFParameters;

    for (int idx = begin; idx < end; ++idx) {
        const auto& triple = m_atm_triples[idx];

        Eigen::Vector3d pos_i = m_geometry.row(triple.i).transpose();
        Eigen::Vector3d pos_j = m_geometry.row(triple.j).transpose();
        Eigen::Vector3d pos_k = m_geometry.row(triple.k).transpose();

        Eigen::Vector3d rij_vec = pos_j - pos_i;
        Eigen::Vector3d rik_vec = pos_k - pos_i;
        Eigen::Vector3d rjk_vec = pos_k - pos_j;

        double rij = rij_vec.norm(), rik = rik_vec.norm(), rjk = rjk_vec.norm();
        double r2ij = rij * rij, r2ik = rik * rik, r2jk = rjk * rjk;

        // Negative c9 for gradient (dispersion is attractive)
        double c9 = -triple.s9 * std::sqrt(std::fabs(triple.C6_ij * triple.C6_ik * triple.C6_jk));

        int zi = m_atom_types[triple.i], zj = m_atom_types[triple.j], zk = m_atom_types[triple.k];
        // Claude Generated (May 2026): D3 covalent radii (matches GPU + ATM theory).
        double r_cov_i = (zi > 0 && zi <= static_cast<int>(covalent_rad_d3.size())) ? covalent_rad_d3[zi - 1] : 1.0;
        double r_cov_j = (zj > 0 && zj <= static_cast<int>(covalent_rad_d3.size())) ? covalent_rad_d3[zj - 1] : 1.0;
        double r_cov_k = (zk > 0 && zk <= static_cast<int>(covalent_rad_d3.size())) ? covalent_rad_d3[zk - 1] : 1.0;

        double r0ij = triple.a1 * std::sqrt(3.0 * r_cov_i * r_cov_j) + triple.a2;
        double r0ik = triple.a1 * std::sqrt(3.0 * r_cov_i * r_cov_k) + triple.a2;
        double r0jk = triple.a1 * std::sqrt(3.0 * r_cov_j * r_cov_k) + triple.a2;
        double r0ijk = r0ij * r0ik * r0jk;

        double rijk = rij * rik * rjk;
        double r2ijk = r2ij * r2ik * r2jk;
        double r3ijk = rijk * r2ijk;
        double r5ijk = r2ijk * r3ijk;

        double tmp = std::pow(r0ijk / rijk, triple.alp / 3.0);
        double fdmp = 1.0 / (1.0 + 6.0 * tmp);
        double dfdmp = -2.0 * triple.alp * tmp * fdmp * fdmp;

        double A = r2ij + r2jk - r2ik;
        double B = r2ij + r2ik - r2jk;
        double C = r2ik + r2jk - r2ij;
        double ang = (0.375 * A * B * C / r2ijk + 1.0) / r3ijk;

        double dang_ij = -0.375 * (std::pow(r2ij, 3) + std::pow(r2ij, 2) * (r2jk + r2ik)
                          + r2ij * (3.0 * std::pow(r2jk, 2) + 2.0 * r2jk * r2ik + 3.0 * std::pow(r2ik, 2))
                          - 5.0 * std::pow(r2jk - r2ik, 2) * (r2jk + r2ik)) / r5ijk;

        double dang_ik = -0.375 * (std::pow(r2ik, 3) + std::pow(r2ik, 2) * (r2jk + r2ij)
                          + r2ik * (3.0 * std::pow(r2jk, 2) + 2.0 * r2jk * r2ij + 3.0 * std::pow(r2ij, 2))
                          - 5.0 * std::pow(r2jk - r2ij, 2) * (r2jk + r2ij)) / r5ijk;

        double dang_jk = -0.375 * (std::pow(r2jk, 3) + std::pow(r2jk, 2) * (r2ik + r2ij)
                          + r2jk * (3.0 * std::pow(r2ik, 2) + 2.0 * r2ik * r2ij + 3.0 * std::pow(r2ij, 2))
                          - 5.0 * std::pow(r2ik - r2ij, 2) * (r2ik + r2ij)) / r5ijk;

        double prefactor = c9 * triple.triple_scale / 3.0;
        Eigen::Vector3d dgij = prefactor * (-dang_ij * fdmp + ang * dfdmp) / r2ij * rij_vec;
        Eigen::Vector3d dgik = prefactor * (-dang_ik * fdmp + ang * dfdmp) / r2ik * rik_vec;
        Eigen::Vector3d dgjk = prefactor * (-dang_jk * fdmp + ang * dfdmp) / r2jk * rjk_vec;

        acc.gradient.row(triple.i) += -(dgij + dgik);
        acc.gradient.row(triple.j) += (dgij - dgjk);
        acc.gradient.row(triple.k) += (dgik + dgjk);
        if constexpr (VIRIAL) {  // N1: plain positions (ATM has no minimum image, A3b); Xi -= sum x G with origin i
            virialPair(acc.virial.atm, rij_vec, Eigen::Vector3d(dgij - dgjk));
            virialPair(acc.virial.atm, rik_vec, Eigen::Vector3d(dgik + dgjk));
        }
    }
}

// ============================================================================
// Bonded ATM (BATM) for 1,4-pairs
// Reference: gfnff_engrad.F90:3267-3334 (batmgfnff_eg)
// ============================================================================

template <bool VIRIAL>
void FFWorkspace::calcBATMImpl(int p)
{
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].batm_triples;
    if (begin == end) return;

    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    const double fqq = 3.0;

    for (int idx = begin; idx < end; ++idx) {
        const auto& batm = m_batm_triples[idx];

        Eigen::Vector3d i_pos = m_geometry.row(batm.i).transpose();
        Eigen::Vector3d j_pos = m_geometry.row(batm.j).transpose();
        Eigen::Vector3d k_pos = m_geometry.row(batm.k).transpose();

        Eigen::Vector3d rij_vec = j_pos - i_pos;
        Eigen::Vector3d rik_vec = k_pos - i_pos;
        Eigen::Vector3d rjk_vec = k_pos - j_pos;

        double r2ij = rij_vec.squaredNorm();
        double r2jk = rjk_vec.squaredNorm();
        double r2ik = rik_vec.squaredNorm();

        double rij = std::sqrt(r2ij), rjk = std::sqrt(r2jk), rik = std::sqrt(r2ik);

        double rijk3 = r2ij * r2jk * r2ik;
        double mijk = -r2ij + r2jk + r2ik;
        double imjk = r2ij - r2jk + r2ik;
        double ijmk = r2ij + r2jk - r2ik;

        double ang = 0.375 * ijmk * imjk * mijk / rijk3;
        double rav3 = std::pow(rijk3, 1.5);
        double angr9 = (ang + 1.0) / rav3;

        // Phase-1 topology charges (fixed)
        double fi = std::min(std::max(1.0 - fqq * m_topology_charges(batm.i), -4.0), 4.0);
        double fj = std::min(std::max(1.0 - fqq * m_topology_charges(batm.j), -4.0), 4.0);
        double fk = std::min(std::max(1.0 - fqq * m_topology_charges(batm.k), -4.0), 4.0);

        double c9 = fi * fj * fk * batm.zb3atm_i * batm.zb3atm_j * batm.zb3atm_k;
        double energy = c9 * angr9;
        acc.energy.batm += energy;

        if (m_do_gradient) {
            double dang_ij = -0.375 * (std::pow(r2ij, 3) + std::pow(r2ij, 2) * (r2jk + r2ik)
                                  + r2ij * (3.0 * std::pow(r2jk, 2) + 2.0 * r2jk * r2ik + 3.0 * std::pow(r2ik, 2))
                                  - 5.0 * std::pow(r2jk - r2ik, 2) * (r2jk + r2ik))
                                  / (rij * rijk3 * rav3);

            double dang_jk = -0.375 * (std::pow(r2jk, 3) + std::pow(r2jk, 2) * (r2ik + r2ij)
                                  + r2jk * (3.0 * std::pow(r2ik, 2) + 2.0 * r2ik * r2ij + 3.0 * std::pow(r2ij, 2))
                                  - 5.0 * std::pow(r2ik - r2ij, 2) * (r2ik + r2ij))
                                  / (rjk * rijk3 * rav3);

            double dang_ik = -0.375 * (std::pow(r2ik, 3) + std::pow(r2ik, 2) * (r2jk + r2ij)
                                  + r2ik * (3.0 * std::pow(r2jk, 2) + 2.0 * r2jk * r2ij + 3.0 * std::pow(r2ij, 2))
                                  - 5.0 * std::pow(r2jk - r2ij, 2) * (r2jk + r2ij))
                                  / (rik * rijk3 * rav3);

            Eigen::Vector3d dgij = -dang_ij * c9 * (rij_vec / rij);
            Eigen::Vector3d dgjk = -dang_jk * c9 * (rjk_vec / rjk);
            Eigen::Vector3d dgik = -dang_ik * c9 * (rik_vec / rik);

            acc.gradient.row(batm.j) += (-dgij + dgjk);
            acc.gradient.row(batm.k) += (-dgik - dgjk);
            acc.gradient.row(batm.i) += (dgij + dgik);
            if constexpr (VIRIAL) {  // N1: plain positions (BATM has no minimum image, A3b); origin at i
                virialPair(acc.virial.batm, rij_vec, Eigen::Vector3d(-dgij + dgjk));
                virialPair(acc.virial.batm, rik_vec, Eigen::Vector3d(-dgik - dgjk));
            }
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_batm += (acc.gradient - grad_before);
}

// ============================================================================
// rev-gfnff stage 3a(ii) (Claude Generated, Sep 2026): valence share of the bond well
//   E_ij = -k_b e^{-a dr^2} w_ij c_ij,  c_ij = 1/2 (f_i + f_j),
//   f_i  = clip((Val_i - sum_{k != j} w_ik) / w_ij, 0, 1),
//   Val_i = Val_Z(i) + softplus(sum_k shareClip(b_ik) - Val_Z(i))      (b = the tight bond order)
// Pairwise wells carry no valence conservation: at an exchange transition state the well of the
// breaking and the well of the forming bond are both evaluated at full depth, so the pair sum is
// two wells where one bond's worth of valence is available. c_ij makes the two wells share it.
//
// The per-atom sums are built HERE, once per topology corner, from the corner's own bond list -
// so the stage-1b corner blend carries a change of the sums in over s exactly like every other
// neighbour re-parameterisation of a topology swap (a pair joins the list at s = 0, where its
// corner has weight 0). Val_Z is the per-element sigma valence the over-coordination term already
// uses (revValence(Z), no second table); the clip is C1 and exactly 0/1 outside [0,1].
//
// Val_i is the HYPERVALENT-CORRECT reading of that table: the nominal valence plus a saturating
// term in the settled-partner count. Since sum_k shareClip(b_ik) <= n_i (the bond count) and
// shareClip <= 1, Val_i equals Val_Z(i) EXACTLY whenever n_i <= Val_Z(i) - so a saturated
// equilibrium, an unsaturated atom and a stretched bond all keep the nominal valence and the
// term stays bit-identical - and it grows only for an atom with MORE partners than its nominal
// valence. An ammonium's fourth bond, a hydronium's third and a perchlorate's fourth are settled
// partners and are credited (c = 1 on every genuine bond); a migrating H that hangs two PARTIAL
// bonds off one valence has a settled count at or below 1, so it still shares them.
// ============================================================================

void FFWorkspace::prepareValenceShare()
{
    const int N = m_natoms;
    const int nb = static_cast<int>(m_bonds.size());
    if (N == 0 || static_cast<int>(m_rev.valence.size()) != N) {
        m_rev_share_sum.resize(0);
        m_rev_share_val.resize(0);
        m_rev_share_dval.resize(0);
        m_rev_share_g.clear();
        m_rev_share_dg.clear();
        m_rev_share_gclip.clear();
        m_rev_share_sig.clear();
        m_rev_share_dsig.clear();
        return;
    }
    if (m_rev_share_sum.size() != N) {
        m_rev_share_sum.resize(N);
        m_rev_share_val.resize(N);
        m_rev_share_dval.resize(N);
    }
    m_rev_share_sum.setZero();
    m_rev_share_val.setZero();
    m_rev_share_dval.setZero();
    m_rev_share_g.assign(nb, 1.0);
    m_rev_share_dg.assign(nb, 0.0);
    m_rev_share_gclip.assign(nb, 0.0);
    m_rev_share_sig.assign(nb, 0.0);
    m_rev_share_dsig.assign(nb, 0.0);
    // rev-gfnff stage 3a(ii) (Claude Generated, Sep 14, 2026): the smooth 1,3 proxy needs, per
    // pair, the settled weights of the pairs that share a partner with it, so the corner's bond
    // list is indexed by atom once. `adj` holds BOND INDICES (m_bonds order); the pair's own
    // weight w and settled weight sigma are computed in the same pass.
    m_rev_adj.assign(N, {});
    std::vector<double> wp(nb, 0.0);
    // Claude Generated (Nov 14, 2026, TODO #35): with RevSettings::share_metal_pairs false a pair with a
    // metal end is outside the share altogether - no claim on either end's valence (w = 0 here), no
    // settled partner (sigma = 0), and calcBonds / applyValenceShareGradient skip it through
    // m_rev_share_skip. The pair stays in m_rev_adj so the 1,3 proxy's neighbour lookup is unchanged
    // (its sigma is 0, so it contributes nothing there either). With the flag true (default) the
    // vector is empty and every expression below is bit for bit the former one.
    const bool skip_metal = !m_rev.share_metal_pairs && static_cast<int>(m_atom_types.size()) == N;
    m_rev_share_skip.assign(skip_metal ? nb : 0, 0);
    for (int p = 0; p < nb; ++p) {
        const Bond& b = m_bonds[p];
        if (b.i < 0 || b.j < 0 || b.i >= N || b.j >= N)
            continue;
        const Eigen::Vector3d d = revPairVector(b.i, b.j);  // minimum image with a cell (Nov 2026)
        const double r = d.norm();
        if (r < 1e-8)
            continue;
        m_rev_adj[b.i].push_back(p);
        m_rev_adj[b.j].push_back(p);
        if (skip_metal && (PeriodicTable::getMetalType(m_atom_types[b.i]) > 0
                           || PeriodicTable::getMetalType(m_atom_types[b.j]) > 0)) {
            m_rev_share_skip[p] = 1;   // sigma, dsig and wp stay 0
            continue;
        }
        double dbdr = 0.0;
        const double bo = revOrder(b.i, b.j, r, &dbdr);
        m_rev_share_sig[p] = shareSettled(bo);
        m_rev_share_dsig[p] = shareSettledD(bo) * dbdr;
        wp[p] = revWeight(b.i, b.j, r, nullptr);
    }
    // Pass 2: the genuineness g_p of every pair - g = shareClip(1 - t) with
    //     t_p = sum_{k != i,j} sigma_ik sigma_jk
    // the bond-order leak of a SETTLED shared partner (k is a neighbour of BOTH ends). The two
    // ends themselves are never counted: a bond index of i's list whose other end is j cannot be
    // matched by an entry of j's list (whose other ends are != j). With the proxy off, g = 1 and
    // t = 0 for every pair, i.e. exactly the unmasked share.
    const bool onethree = m_rev.share_onethree;
    if (onethree) {
        if (static_cast<int>(m_rev_share_stamp.size()) != N)
            m_rev_share_stamp.assign(N, -1);
        else
            std::fill(m_rev_share_stamp.begin(), m_rev_share_stamp.end(), -1);
        for (int p = 0; p < nb; ++p) {
            const Bond& b = m_bonds[p];
            if (b.i < 0 || b.j < 0 || b.i >= N || b.j >= N)
                continue;
            // stamp[k] = the BOND INDEX of the pair (i, k) while k is a neighbour of i, -1
            // otherwise. The entries are cleared again after the pair, so the array is all -1
            // between pairs (the invariant the membership test relies on).
            for (int qa : m_rev_adj[b.i])
                m_rev_share_stamp[otherEndOf(qa, b.i)] = qa;
            double t = 0.0;
            for (int qb : m_rev_adj[b.j]) {
                const int k = otherEndOf(qb, b.j);
                const int qa = m_rev_share_stamp[k];
                if (qa >= 0)
                    t += m_rev_share_sig[qa] * m_rev_share_sig[qb];
            }
            for (int qa : m_rev_adj[b.i])
                m_rev_share_stamp[otherEndOf(qa, b.i)] = -1;
            const double leak = 1.0 - t;
            m_rev_share_g[p] = shareClip(leak);
            m_rev_share_gclip[p] = -shareClipD(leak);
        }
    }
    // Pass 3: the per-atom sums. sum_i = sum_k w_ik g_ik - the CLAIM of i's partners on its
    // valence, which a 1,3 contact (g = 0) does not make. The settled count that drives the
    // effective valence below stays over ALL partners: sigma is exactly 0 for a 1,3 contact of
    // two ends that are not themselves settled (the F...F pairs of a compressed BF4-), and where
    // it is not, the partner genuinely carries bond order toward both ends.
    for (int p = 0; p < nb; ++p) {
        const Bond& b = m_bonds[p];
        if (b.i < 0 || b.j < 0 || b.i >= N || b.j >= N)
            continue;
        const double claim = wp[p] * m_rev_share_g[p];
        m_rev_share_sum(b.i) += claim;
        m_rev_share_sum(b.j) += claim;
        m_rev_share_val(b.i) += m_rev_share_sig[p];
        m_rev_share_val(b.j) += m_rev_share_sig[p];
    }
    // Pass 4: the effective valence. Val_Z + G(settled - Val_Z) is exactly the nominal valence
    // for every atom with at most Val_Z partners (a saturated atom, a stretched bond, a radical)
    // and only grows for an atom that carries MORE partners than its nominal valence - the only
    // case in which the share can bite at all.
    // Claude Generated (Sep 15, 2026): -gfnff.rev_budget_fix_h true exempts HYDROGEN from that
    // growth. The softplus is right for a hypervalent centre but wrong for an H: a hydrogen has one
    // valence, and a bridging H (a just-formed H2 still bonded to its carbon) is a 3c-2e bond whose
    // two partial wells must SHARE that one valence. Without the exemption its budget reaches 2 as
    // soon as the second partner's tight bond order crosses the settled window, and BOTH wells jump
    // from half share to full share inside one step with no topology event - the measured origin of
    // the hot react-MD blow-ups (see the RevSettings member documentation). The derivative channel
    // is zeroed with it: m_rev_share_dval is read only as the dVal_i/d(settled) factor of
    // applyValenceShareGradient, so a constant budget must contribute exactly nothing there.
    const bool fix_h = m_rev.budget_fix_h && static_cast<int>(m_atom_types.size()) == N;
    // Claude Generated (Sep 18, 2026): the "conserving" share of FABLE_REVIEW_2 A.5 replaces this
    // whole pass (see RevSettings::share_conserving). Its budget is built from the SAME wide sum
    // S_i that the share divides by, not from the settled count - that is what makes NH4+ / H3O+
    // come out at exactly Val = S, i.e. f = 1 and a bit-identical energy, instead of the +0.17 /
    // +0.05 kcal/mol the review measured offline with the settled-count budget.
    const bool conserving = m_rev.share_conserving;
    m_rev_share_hfirst = false;
    if (conserving) {
        prepareConservingShare(fix_h);
        // Claude Generated (Nov 18, 2026, proton-transfer prototype P1, RevSettings::share_h_first, opt-in): the
        // H-first share. The first pass above fixed f_H of every hydrogen from its plain sum S_H (an H keeps
        // Val = 1, fix_h). A non-H atom now counts an H partner j by the fraction f_j that H gives it,
        //     S_i = sum_j w_ij g_ij h_j,   h_j = f_j (Z_j = 1), 1 otherwise,
        // and the second pass recomputes the non-H factors from these sums. The H sums are not touched (an H counts
        // its partners plainly), so the second pass reproduces f_H bit for bit. Same pair order as pass 3; a term
        // with h_j = 1 adds the plain claim, so a structure without a shared H (all f_H = 1) is bitwise unchanged.
        if (m_rev.share_h_first && fix_h) {
            m_rev_share_hfirst = true;
            for (int i = 0; i < N; ++i)
                if (m_atom_types[i] != 1)
                    m_rev_share_sum(i) = 0.0;
            for (int p = 0; p < nb; ++p) {
                const Bond& b = m_bonds[p];
                if (b.i < 0 || b.j < 0 || b.i >= N || b.j >= N)
                    continue;
                const double claim = wp[p] * m_rev_share_g[p];
                const bool hi = m_atom_types[b.i] == 1, hj = m_atom_types[b.j] == 1;
                if (!hi)
                    m_rev_share_sum(b.i) += hj ? claim * m_rev_share_f(b.j) : claim;
                if (!hj)
                    m_rev_share_sum(b.j) += hi ? claim * m_rev_share_f(b.i) : claim;
            }
            prepareConservingShare(fix_h);
        }
    } else {
        m_rev_share_f.resize(0);
        m_rev_share_dfdS.resize(0);
        m_rev_share_cap.resize(0);
        for (int i = 0; i < N; ++i) {
            if (fix_h && m_atom_types[i] == 1) {
                m_rev_share_dval(i) = 0.0;
                m_rev_share_val(i) = m_rev.valence[i];
                continue;
            }
            const double x = m_rev_share_val(i) - m_rev.valence[i];
            m_rev_share_dval(i) = shareExcessD(x);
            m_rev_share_val(i) = m_rev.valence[i] + shareExcess(x);
        }
    }
    // Claude Generated (Sep 14, 2026): CURCUMA_SHAREDUMP=1 prints the per-pair share table of the
    // corner that is being evaluated - the only place the 1,3 proxy and the share's argument are
    // visible (same convention as CURCUMA_NBDIAG / CURCUMA_BONDDUMP / CURCUMA_REVDUMP: zero cost
    // when unset). Columns: pair, r, w, tight b, g, sum/Val at both ends, the share arguments and
    // the resulting c.
    if (const char* d = curcuma::gfnff::devopt("dev_sharedump"); d && d[0] == '1') {
        CurcumaLogger::result(fmt::format(
            "share dump: corner with {} bonds, onethree {}", nb, onethree ? 1 : 0));
        for (int p = 0; p < nb; ++p) {
            const Bond& b = m_bonds[p];
            if (b.i < 0 || b.j < 0 || b.i >= N || b.j >= N)
                continue;
            const double r = revPairVector(b.i, b.j).norm();
            const double w = revWeight(b.i, b.j, r, nullptr);
            const double bo = revOrder(b.i, b.j, r, nullptr);
            double c1, c2, fi, fj, cshare;
            if (p < static_cast<int>(m_rev_share_skip.size()) && m_rev_share_skip[p]) {
                CurcumaLogger::result(fmt::format("share {:3d} {:3d}-{:3d} r {:8.4f} w {:7.4f} b {:7.4f} metal pair outside the share, c  1.0000",
                    p, b.i + 1, b.j + 1, r, w, bo));
                continue;
            }
            if (conserving) {
                // u = Val/S (the argument of the smooth min), f = the per-atom share factor
                c1 = m_rev_share_sum(b.i) > 1e-12 ? m_rev_share_val(b.i) / m_rev_share_sum(b.i) : 1.0;
                c2 = m_rev_share_sum(b.j) > 1e-12 ? m_rev_share_val(b.j) / m_rev_share_sum(b.j) : 1.0;
                fi = m_rev_share_f(b.i);
                fj = m_rev_share_f(b.j);
                cshare = 1.0 - m_rev_share_g[p] * (1.0 - fi * fj);
            } else {
                c1 = (m_rev_share_val(b.i) - m_rev_share_sum(b.i) + w * m_rev_share_g[p])
                     / (w > 1e-12 ? w : 1e-12);
                c2 = (m_rev_share_val(b.j) - m_rev_share_sum(b.j) + w * m_rev_share_g[p])
                     / (w > 1e-12 ? w : 1e-12);
                fi = shareClip(c1);
                fj = shareClip(c2);
                cshare = 1.0 - m_rev_share_g[p] * (1.0 - 0.5 * (fi + fj));
            }
            CurcumaLogger::result(fmt::format(
                "share {:3d} {:3d}-{:3d} r {:8.4f} w {:7.4f} b {:7.4f} sig {:7.4f} g {:7.4f} "
                "sum {:7.4f}/{:7.4f} Val {:7.4f}/{:7.4f} u {:7.4f}/{:7.4f} f {:7.4f}/{:7.4f} c {:7.4f}",
                p, b.i + 1, b.j + 1, r, w, bo,
                m_rev_share_sig[p], m_rev_share_g[p],
                m_rev_share_sum(b.i), m_rev_share_sum(b.j),
                m_rev_share_val(b.i), m_rev_share_val(b.j), c1, c2, fi, fj, cshare));
        }
        if (conserving && m_rev_share_cap.size() == N) {
            for (int i = 0; i < N; ++i)
                CurcumaLogger::result(fmt::format(
                    "shareA {:3d} Z {:3d} S {:9.5f} ValZ {:6.3f} cap {:7.4f} Val {:9.5f} "
                    "f {:9.6f} dfdS {:12.6e}",
                    i + 1, (static_cast<int>(m_atom_types.size()) == N ? m_atom_types[i] : 0),
                    m_rev_share_sum(i), m_rev.valence[i], m_rev_share_cap(i),
                    m_rev_share_val(i), m_rev_share_f(i), m_rev_share_dfdS(i)));
        }
    }
}

// ============================================================================
// rev-gfnff stage 3a(ii), the "conserving" share (Claude Generated, Sep 18, 2026)
// FABLE_REVIEW_2 A.5. Per atom:
//     S_i    = sum_k w_ik g_ik                       (built by Pass 3 above)
//     X_i    = the excess-budget cap, element/charge rule (capForAtom below)
//     Val_i  = Val_Z + min(G(S_i - Val_Z), X_i)      G = shareExcess, min = shareMinOne
//     f_i    = min(1, Val_i / S_i)                   shareMinOne again
//     c_ij   = 1 - g_ij (1 - f_i f_j)                = f_i f_j for an ordinary pair (g = 1)
// and d f_i / d S_i is stored, because EVERY geometry dependence of this mode runs through the
// term weights w that build S_i - the budget included. That is why m_rev_share_dval is 0 here:
// the settled-count channel of the delivered rule has no counterpart, and the existing Lambda
// pass over dw/dr carries the whole chain rule (applyValenceShareGradient).
// ============================================================================
// ============================================================================
// rev-gfnff stage 3a(iii): the bond-well forms (Claude Generated, Sep 18, 2026)
// FABLE_REVIEW_2 B. Both new forms are E = -D (2y - y^2) with E(r0) = -D and E'(r0) = 0
// identically, and both are curvature-pinned to the delivered Gaussian's 2 alpha |k_b|, so a
// (MG) resp. u (erf-Morse) follows from the depth. Only the depth scale s = D/|k_b| and the tail
// are fitted, per element pair (rev_well_table.h, from scripts/revgfnff_wellfit.py).
//
// The bisection for u is the erf-Morse form's extra setup cost (the MG form has a closed form)
// and is the reason this runs once per corner, on the main thread, instead of per energy call.
// ============================================================================
double FFWorkspace::wellErfMorseU(double D, double sigma, double K)
{
    // g(u) = (2/(sigma sqrt(pi))) e^{-z^2}/erfc(z) at z = -u/sigma is |y'(0)| and decreases
    // monotonically in u; the pinned curvature 2 D g^2 = K gives g = sqrt(K/(2D)).
    const double tgt = std::sqrt(K / (2.0 * D));
    auto g = [&](double u) {
        const double z = -u / sigma;
        if (z > 25.0)
            return 2.0 * z / sigma;                     // erfc asymptotics, avoids 0/0
        return 2.0 / (sigma * 1.7724538509055159) * std::exp(-z * z) / std::erfc(z);
    };
    double lo = -40.0 * sigma, hi = 8.0 * sigma;
    if (g(lo) < tgt || g(hi) > tgt)
        return std::numeric_limits<double>::quiet_NaN();
    for (int it = 0; it < 80; ++it) {
        const double mid = 0.5 * (lo + hi);
        if (g(mid) > tgt)
            lo = mid;
        else
            hi = mid;
    }
    return 0.5 * (lo + hi);
}

void FFWorkspace::prepareWellForms()
{
    const int nb = static_cast<int>(m_bonds.size());
    if (!m_rev.enabled || m_rev.well_form == 0 || nb == 0) {
        m_rev_well.clear();
        m_rev_well_stamp.clear();
        m_rev_well_stamp_form = -1;
        return;
    }
    // Cache: the inputs are per-bond constants (fc, exponent and the two element numbers), so
    // the whole pass - and in particular the erf-Morse bisection - only has to run when the bond
    // list or its parameters change, not on every energy call.
    bool same = (m_rev_well_stamp_form == m_rev.well_form)
                && m_rev_well_stamp.size() == static_cast<size_t>(nb)
                && m_rev_well.size() == static_cast<size_t>(nb);
    if (same) {
        for (int p = 0; p < nb; ++p) {
            const Bond& b = m_bonds[p];
            const auto& st = m_rev_well_stamp[p];
            if (st[0] != b.fc || st[1] != b.exponent
                || st[2] != static_cast<double>(b.z_i) || st[3] != static_cast<double>(b.z_j)
                || st[4] != ((m_rev.well_form == 7) ? b.rev_depth_scale : b.rev_order) || st[5] != b.rev_pi_excess
                || st[6] != b.rev_depth_scale) {
                same = false;
                break;
            }
        }
    }
    if (same)
        return;
    m_rev_well_stamp.resize(nb);
    m_rev_well_stamp_form = m_rev.well_form;
    for (int p = 0; p < nb; ++p) {
        const Bond& b = m_bonds[p];
        m_rev_well_stamp[p] = { b.fc, b.exponent, static_cast<double>(b.z_i),
                                static_cast<double>(b.z_j),
                                // form 7 ('strength', Nov 18, 2026): the depth depends on the order only through
                                // Bond::rev_depth_scale, so that is the stamp entry (no new member, no layout change)
                                (m_rev.well_form == 7) ? b.rev_depth_scale
                                : (m_rev.well_order_override >= 0.0) ? m_rev.well_order_override
                                                                     : b.rev_order,
                                b.rev_pi_excess,
                                // TM ligand depth (Claude Generated, Nov 18, 2026): outside form 7 the depth factor is
                                // set only by revTMLigandDepth and selects the form-6 kernel below
                                b.rev_depth_scale };
    }
    m_rev_well.assign(nb, RevWellPar{});
    // The table is in Angstrom units (that is how the class-A fit reports it and how the header
    // reads); the workspace works in Bohr. beta [1/A^2] -> [1/Bohr^2] multiplies by (A/Bohr)^2
    // and sigma [A] -> [Bohr] divides by it.
    constexpr double kBohrPerAng = 1.8897261246257702;
    std::vector<std::pair<int, int>> missing;
    // G0 'mixed' (Claude Generated, Nov 17, 2026): form 5 reads the mg3 table (order-keyed) for the selected element
    // pairs only; every other bond is skipped here, keeps form 0 and is therefore the delivered Gaussian, bitwise.
    // sigmapi (form 6, Nov 18, 2026): the pairs of rev_well_mixed_pairs (default H-O) keep the 'mixed' well (the v3 H-O
    // rows at the Gaussian depth, with the HB softening) as their equilibrium core; every other bond takes form 6.
    // strength (form 7, Nov 18, 2026): as sigmapi, with the depth D = |k_b| * Bond::rev_depth_scale.
    const bool mixed = (m_rev.well_form == 5) || (m_rev.well_form == 6) || (m_rev.well_form == 7);
    const bool order_keyed = (m_rev.well_form == 4) || mixed;
    for (int p = 0; p < nb; ++p) {
        const Bond& b = m_bonds[p];
        if (b.z_i <= 0 || b.z_j <= 0)
            continue;
        // G0 third design 'sigmapi' (Claude Generated, Nov 18, 2026; RevSettings::well_pi_weight). No table: the depth
        // follows Pauling's bond-energy / bond-order relation with one pi-to-sigma ratio lambda,
        //     D = |k_b| (1 + lambda (n - 1)) / n,   n = clamp(continuous bond order, 1, 3),
        // (L. Pauling, The Nature of the Chemical Bond, 3rd ed. 1960, ch. 3 and 7; H. S. Johnston, Adv. Chem. Phys. 3
        // (1960) 131 for the bond-energy/bond-order idea), because GFN-FF's |k_b| is linear in n (Spicher & Grimme, Angew.
        // Chem. Int. Ed. 59 (2020) 15665: k_b carries the pi bond order linearly), i.e. it prices a pi bond like a sigma
        // bond. p1 = the Morse range a = sqrt(alpha |k_b| / D) without the HB softening (Morse, Phys. Rev. 34 (1929) 57:
        // curvature 2 D a^2 = 2 alpha |k_b| = the Gaussian's at r0), p2 = R_cov = rcov_i + rcov_j, the length that scales
        // the stretch u = (r - r0)/R_cov: GFN-FF covalent radii (element constants, the ones the rev react scan uses),
        // so u has no hidden geometry dependence (a topology r0 would carry the CN of the set-up geometry).
        const bool form67 = (m_rev.well_form == 6) || (m_rev.well_form == 7);
        const bool mixed_pair6 = form67
            && std::find(m_rev.well_mixed_pairs.begin(), m_rev.well_mixed_pairs.end(),
                         std::make_pair(std::min(b.z_i, b.z_j), std::max(b.z_i, b.z_j))) != m_rev.well_mixed_pairs.end();
        if (form67 && !mixed_pair6) {
            const double kb6 = std::abs(b.fc);
            const int nat6 = static_cast<int>(m_rev.rcov.size());
            if (kb6 <= 0.0 || b.i >= nat6 || b.j >= nat6 || !(m_rev.rcov[b.i] + m_rev.rcov[b.j] > 0.0))
                continue;                               // form stays 0 -> the Gaussian
            const double ord6 = (m_rev.well_order_override >= 0.0) ? m_rev.well_order_override : b.rev_order;
            const double n6 = std::min(3.0, std::max(1.0, ord6));
            // G0 fourth design 'strength' (Claude Generated, Nov 18, 2026): D = |k_b| g, g = Bond::rev_depth_scale
            // (localised-pi and 3-ring bond-strength factor, a topology constant; revStrengthDepthScale in
            // gfnff_method.cpp has the equation and the literature). Evaluated by the form-6 code path: same Gaussian
            // core, switch and Morse tail, only D differs. rev_well_order_override does not act on g.
            double D6 = (m_rev.well_form == 7) ? kb6 * b.rev_depth_scale
                                               : kb6 * (1.0 + m_rev.well_pi_weight * (n6 - 1.0)) / n6;
            // TM ligand depth (Claude Generated, Nov 18, 2026): in form 6 the factor is 1 except where revTMLigandDepth
            // added a TM-ligand depth; that addition (in units of |k_b|) goes on top of the sigma/pi depth.
            if (m_rev.well_form == 6 && b.rev_depth_scale != 1.0)
                D6 += kb6 * (b.rev_depth_scale - 1.0);
            double a6 = std::sqrt(b.exponent * kb6 / D6);
            // RWP-Q Q16 way 1 (Claude Generated, Dec 22, 2026; reached through the Q17 switch below since the Q16 switch for all
            // bonds was removed on Dec 14, 2026): the curvature-pinned a
            // recovers at the switch end x_e = u2 R_cov a smaller share of the depth than the Gaussian core it replaces, so the
            // C2 blend between them adds a falling slope and the stretch curve flattens and turns over between u1 and u2
            // (docs/REV_GFNFF_Q16_STRETCH_TAIL_AND_ANION_BOND_FACTOR_2026-12-22.md section 1). Matched share:
            //     (1 - exp(-a x_e))^2 = 1 - exp(-alpha x_e^2)   =>   a = -ln(1 - sqrt(1 - exp(-alpha x_e^2))) / x_e
            // alpha = the GFN-FF pair exponent (without the HB softening, as p1 above), R_cov from atomic radii: a per-bond constant.
            // RWP-Q Q17 (Claude Generated, Dec 23, 2026; RevSettings::well_tail_match_skip_h, preset b2): the tail match on bonds
            // without an H end only; a bond to hydrogen keeps the curvature-pinned a (AHB21 / PT scans untouched by construction).
            if (m_rev.well_tail_match_skip_h && b.z_i != 1 && b.z_j != 1) {
                const double xe = m_rev.well_switch_end * (m_rev.rcov[b.i] + m_rev.rcov[b.j]);
                const double share = 1.0 - std::exp(-b.exponent * xe * xe);
                if (xe > 0.0 && share > 0.0 && share < 1.0)
                    a6 = -std::log(1.0 - std::sqrt(share)) / xe;
            }
            m_rev_well[p] = RevWellPar{ D6, a6, m_rev.rcov[b.i] + m_rev.rcov[b.j], 6 };
            continue;
        }
        // TM ligand depth prototype (Claude Generated, Nov 18, 2026; rev_tm_x_depth / rev_tm_l_depth, opt-in). Outside
        // form 7 Bond::rev_depth_scale differs from 1 only where revTMLigandDepth (gfnff_method.cpp) gave a
        // transition-metal-ligand bond an additional depth. Such a bond takes the form-6 kernel whatever the selected
        // form: D = |k_b| rev_depth_scale, the Gaussian core unchanged below rev_well_switch_begin (the depth change is a
        // constant there, no force), a Morse tail of the Gaussian's curvature 2 alpha |k_b| beyond rev_well_switch_end.
        // Every other bond (factor exactly 1.0) skips this branch, so forms 1-5 are bitwise unchanged with the switch off.
        if (m_rev.well_form != 7 && b.rev_depth_scale != 1.0) {
            const double kbt = std::abs(b.fc);
            const int natt = static_cast<int>(m_rev.rcov.size());
            if (kbt > 0.0 && b.i < natt && b.j < natt && m_rev.rcov[b.i] + m_rev.rcov[b.j] > 0.0) {
                const double Dt = kbt * b.rev_depth_scale;
                m_rev_well[p] = RevWellPar{ Dt, std::sqrt(b.exponent * kbt / Dt), m_rev.rcov[b.i] + m_rev.rcov[b.j], 6 };
                continue;
            }
        }
        if (mixed) {
            const std::pair<int, int> key{ std::min(b.z_i, b.z_j), std::max(b.z_i, b.z_j) };
            if (std::find(m_rev.well_mixed_pairs.begin(), m_rev.well_mixed_pairs.end(), key) == m_rev.well_mixed_pairs.end())
                continue;                               // not selected: form 0, the Gaussian (no 'missing' report)
        }
        const bool v2 = (m_rev.well_form >= 3);
        const RevWellTable::Entry* e = v2 ? nullptr : RevWellTable::find(b.z_i, b.z_j);
        // rev-gfnff 3a(iii) step 2 / 3b (Claude Generated, Sep 20, 2026): the free-curvature
        // table. Form 3 ('mg2') keys on the element pair, form 4 ('mg3') on the element pair AND
        // the continuous bond order, interpolated between the class-A orders of that pair.
        double v2_s = 0.0, v2_ca = 0.0, v2_beta = 0.0, v2_dr0 = 0.0;
        bool have_v2 = false;
        if (v2) {
            const double ord = (m_rev.well_order_override >= 0.0) ? m_rev.well_order_override
                                                                  : b.rev_order;
            if (order_keyed && ord > 0.0)
                have_v2 = RevWellTableV2::findOrder(b.z_i, b.z_j, ord,
                                                    v2_s, v2_ca, v2_beta, v2_dr0);
            // rev-gfnff P3 pi* prototype (Claude Generated, Sep 25, 2026; _log/PI_STAR_STATUS.md):
            // a perceived pi* excess (Bond::rev_pi_excess > 0, only set for an isolated diatomic
            // radical anion with a pi-excess row) blends the order row towards the pair's
            // pi-excess row. Skipped whenever rev_pi_excess == 0, i.e. for every other bond.
            // A pair whose ORDER table has no row (S-S) takes the pi-excess row on its own: the
            // perception only fires for pairs with a pi-excess row, and y = 1 replaces the order
            // row completely anyway. (Sep 26, 2026, PI_STAR_STATUS.md section 12: the first
            // version needed an S-S order-3 row in kOrderEntries just to open this branch, and
            // that row leaked into DEFAULT rev-gfnff - every S-S bond, S8 +104 kcal/mol.)
            if (order_keyed && b.rev_pi_excess > 0.0 && !have_v2
                && RevWellTableV2::hasPiExcess(b.z_i, b.z_j)) {
                v2_s = v2_ca = v2_beta = v2_dr0 = 0.0;
                RevWellTableV2::applyPiExcess(b.z_i, b.z_j, 1.0, v2_s, v2_ca, v2_beta, v2_dr0);
                have_v2 = true;
            } else if (order_keyed && have_v2 && b.rev_pi_excess > 0.0)
                RevWellTableV2::applyPiExcess(b.z_i, b.z_j, b.rev_pi_excess,
                                              v2_s, v2_ca, v2_beta, v2_dr0);
            if (!have_v2) {
                // form 3, or form 4 on a pair the ORDER table does not cover: the element-pair
                // fit of the same (free-curvature) form.
                if (const RevWellTableV2::Entry* p2e = RevWellTableV2::find(b.z_i, b.z_j)) {
                    v2_s = p2e->s;
                    v2_ca = p2e->ca;
                    v2_beta = p2e->beta;
                    v2_dr0 = p2e->dr0;
                    have_v2 = true;
                }
            }
        }
        // H-O well row experiment (Claude Generated, Nov 11, 2026): v3 rows keyed on the oxygen environment and the
        // diagnostic overrides. The shipped v2 row of H-O (dr0 -0.138 A, ca 1.22, fit rms 3.03) puts the water O-H
        // minimum at 0.918 A (r2SCAN-3c 0.962); the v3 rows keep s and beta of the v2 row and re-solve dr0 and ca per
        // environment so that the RELAXED model O-H length and curvature match r2SCAN-3c (docs/REV_GFNFF_STAGE3A.md).
        if (have_v2 && v2 && ((b.z_i == 1 && b.z_j == 8) || (b.z_i == 8 && b.z_j == 1))) {
            if (m_rev.well_table == 3) {
                // environment of the oxygen: 0 = alcohol (O bound to a C with four partners), 1 = water-like (O bound
                // only to H), 2 = O-bound (peroxide; same row as the alcohol, see below), 3 = acid/phenol-like (O bound to a C or N with
                // three or fewer partners; an N partner with more goes to the alcohol row). Solved on r2SCAN-3c relaxed O-H lengths and rigid-scan curvatures of
                // methanol+ethanol / water / H2O2 / formic acid (Nov 11, 2026); s and beta stay those of the v2 row.
                const int o_atom = (b.z_i == 8) ? b.i : b.j, h_atom = (b.z_i == 8) ? b.j : b.i;
                int cls = 1;
                int c_partner = -1;
                bool has_on = false;
                for (const Bond& o : m_bonds) {
                    const int other = (o.i == o_atom) ? o.j : (o.j == o_atom) ? o.i : -1;
                    if (other < 0 || other == h_atom)
                        continue;
                    const int z = m_atom_types[other];
                    if (z == 8)
                        has_on = true;           // peroxide: its own row (the model's base r0 is 0.05 A too short there)
                    else if (z != 1 && c_partner < 0)
                        c_partner = other;       // C, N, ...: N-O-H (hydroxylamine) takes the alcohol row (the peroxide row put it at 1.027 A)
                }
                if (has_on)
                    cls = 2;
                else if (c_partner >= 0) {
                    int deg = 0;
                    for (const Bond& o : m_bonds)
                        if (o.i == c_partner || o.j == c_partner)
                            ++deg;
                    cls = (deg >= 4) ? 0 : 3;
                }
                // The peroxide row solved on H2O2 (dr0 +0.1315, ca 1.296) reproduced its O-H (0.967 A) but relaxed the O-O bond
                // to 1.73 A (reference 1.469): the base r0 of a peroxide O-H is coupled to the O-O bond through the CN, which a
                // constant offset cannot repair. O-bound O-H therefore takes the alcohol row (measured deviation, STAGE3A).
                static constexpr double kV3dr0[4] = { -0.0170, 0.0170, -0.0170, 0.0122 };   // [A] alcohol, water, O-bound (= alcohol), acid
                static constexpr double kV3ca[4] = { 1.2649, 1.3020, 1.2649, 1.3054 };
                v2_dr0 = kV3dr0[cls];
                v2_ca = kV3ca[cls];
                // G0 'mixed' with the depth pinned to the Gaussian's (s = 1, Claude Generated, Nov 17, 2026): the same
                // v3 solve (secant on the relaxed r2SCAN-3c O-H length, ca from the rigid-scan curvature at the relaxed
                // geometry; water 0.9618 A / 1264, methanol 0.9622 / 1240, ethanol 0.9635 / 1240, formic acid 0.9673 /
                // 1244 kcal/mol/A^2) re-run on the s = 1 well, whose larger a = ca sqrt(alpha) makes the well more
                // anharmonic, so the v3 rows of s = 1.55 relax the water O-H to 0.9646 instead of 0.9618 A.
                // Alcohol = mean of methanol (-0.0049 / 1.4323) and ethanol (+0.0011 / 1.4303). Scratchpad well_form/solve.
                if (mixed && !m_rev.well_mixed_depth_mg3) {
                    static constexpr double kV3s1dr0[4] = { -0.0019, 0.0242, -0.0019, 0.0204 };   // [A]
                    static constexpr double kV3s1ca[4] = { 1.4313, 1.4127, 1.4313, 1.4322 };
                    v2_dr0 = kV3s1dr0[cls];
                    v2_ca = kV3s1ca[cls];
                }
            }
            if (m_rev.ho_dr0_override > -8.0)
                v2_dr0 = m_rev.ho_dr0_override;
            if (m_rev.ho_ca_override > -8.0)
                v2_ca = m_rev.ho_ca_override;
        }
        if (!e && !have_v2) {
            const int z1 = std::min(b.z_i, b.z_j), z2 = std::max(b.z_i, b.z_j);
            if (std::find(missing.begin(), missing.end(), std::make_pair(z1, z2)) == missing.end())
                missing.emplace_back(z1, z2);
            continue;                                   // form stays 0 -> Gaussian for this bond
        }
        const double kb = std::abs(b.fc);
        if (kb <= 0.0)
            continue;
        // The HB alpha modulation (egbond_hb) is DELIBERATELY not applied to the new forms: it
        // would enter through a resp. u and its chain rule (dE/d hb_cn_H) has no counterpart
        // there. Using alpha_orig keeps the well and its gradient exactly consistent; the cost is
        // that a hydrogen-bond donor's X-H bond is not softened in these forms. Documented, not
        // measured against a reference (the class-A set has no hydrogen bond).
        const double alpha = b.exponent;
        const double K = 2.0 * alpha * kb;
        if (v2) {
            // E = -D (2y - y^2), y = exp(-(a x + beta x^2)), x = r - r0 - dr0, with
            //     D = s |k_b|,  a = ca sqrt(alpha / s),  i.e.  K_well = 2 D a^2 = ca^2 K_gauss.
            // ca = 1 and dr0 = 0 reproduce the curvature-pinned branch below BIT-FOR-BIT
            // (x * 1.0 == x, dr - 0.0 == dr), which is how this path was verified.
            // G0 'mixed': the depth pinned to the Gaussian's (s = 1) unless rev_well_mixed_depth mg3. The minimum (dr0)
            // and the curvature K_well = ca^2 K_gauss do not depend on s, so they stay those of the mg3 row.
            if (mixed && !m_rev.well_mixed_depth_mg3)
                v2_s = 1.0;
            // INACTIVE (2026-12-13): Q5 criteria missed, no default candidate (docs/REV_GFNFF_Q5_PROTON_WINDOW_IONIC_DEPTH_2026-12-07.md; reason at the PARAM in gfnff.h), rev_well_ionic_xh
            // rev_well_ionic_xh (Claude Generated, Dec 7, 2026, opt-in): the Pauling ionic depth P (chi_i - chi_j)^2 / |k_b| on
            // the mixed X-H core too. For an X-H bond revStrengthDepthScale sets no pi, ring or TM factor, so its depth scale
            // is exactly 1 + ionic part. s enters a = ca sqrt(alpha / s), so the curvature 2 D a^2 = ca^2 K stays; only the
            // depth (and with it the anharmonicity) changes. Off: v2_s untouched (bitwise).
            if (mixed && m_rev.well_form == 7 && m_rev.well_mixed_ionic && (b.z_i == 1 || b.z_j == 1))
                v2_s += b.rev_depth_scale - 1.0;
            const double D = v2_s * kb;
            m_rev_well[p] = RevWellPar{ D, v2_ca * std::sqrt(alpha / v2_s),
                                        v2_beta / (kBohrPerAng * kBohrPerAng), 3,
                                        v2_dr0 * kBohrPerAng };
            // rev-gfnff P3 (Sep 23, 2026): 0 for every order >= 1 and every pair without a
            // half-order row, so only a perceived 2c-3e bond (Bond::rev_order < 1) uncaps.
            if (order_keyed) {
                const double ord = (m_rev.well_order_override >= 0.0) ? m_rev.well_order_override : b.rev_order;
                m_rev_well[p].uncap = RevWellTableV2::halfOrderWeight(b.z_i, b.z_j, ord);
            }
            m_rev_well[p].hb_soft = mixed && m_rev.well_mixed_hb;
        } else if (m_rev.well_form == 1) {
            const double D = e->mg_s * kb;
            m_rev_well[p] = RevWellPar{ D, std::sqrt(alpha / e->mg_s),
                                        e->mg_beta / (kBohrPerAng * kBohrPerAng), 1 };
        } else {
            const double D = e->em_s * kb;
            const double sigma = e->em_sigma * kBohrPerAng;
            const double u = wellErfMorseU(D, sigma, K);
            if (std::isfinite(u))
                m_rev_well[p] = RevWellPar{ D, u, sigma, 2 };
        }
    }
    if (!missing.empty() && CurcumaLogger::get_verbosity() >= 2) {
        std::string s;
        for (const auto& m : missing)
            s += fmt::format("{}{}-{}", s.empty() ? "" : ", ", m.first, m.second);
        CurcumaLogger::warn(fmt::format(
            "rev-gfnff well form: no class-A parameters for element pair(s) {} - those bonds keep "
            "the delivered Gaussian", s));
    }
}

/**
 * @brief Counter-ion check of the parity alternative of onium/halonium condition (d) (RevSettings::share_onium_counterion_mode)
 *
 * Claude Generated (Dec 19, 2026, RWP-Q Q34/Q35, test_cases/revgfnff_q35/PREREG.md). In a neutral closed-shell system
 * GFN-FF gives every fragment the charge 0, so condition (d) reads an odd electron count as "cation of an ion pair".
 * The topology alone cannot tell NH4+ Cl- from the radical pair NH4 + H or from two hypervalent radicals (methanol-
 * dimer collapse, CH3-OH2 + CH-OH2). This test asks for the partner that must hold the extra electron:
 *   cation-by-parity component : has a centre (after conditions (a)-(c)), Qf < 1, odd electron count;
 *   counter-anion candidate    : no centre, odd electron count, at least one atom with Z > 1 (the H atom stays out), and
 *     partner_any (Q35 V-a, mode any_neutral)  : Qf <= 0;
 *     partner_q   (Q35 V-d, mode any_q)        : any Qf (a charge-shifted pair NH3(+1) / NH4(0) pairs up).
 * Returns true when the candidates are at least as many as the cation-by-parity components (or there are none).
 * Per-corner constant (bond list and phase-1 charges only), no chain rule. The Q34 partner test (Pauling EN above carbon,
 * mode en) and the modes any, en_noparity_charged, en_neutral failed Q34/Q35 and were removed on 2026-12-19 (commit
 * 7cb77fd3 reproduces them).
 */
static bool parityCounterionsPresent(const std::vector<int>& comp, int ncomp, const std::vector<double>& qcomp,
                                     const std::vector<long>& zcomp, const std::vector<char>& centre,
                                     const std::vector<int>& Z, bool partner_any_charge)
{
    std::vector<char> has_centre(ncomp, 0), has_acceptor(ncomp, 0);
    for (int i = 0; i < static_cast<int>(comp.size()); ++i) {
        if (centre[i])
            has_centre[comp[i]] = 1;
        if (Z[i] > 1)
            has_acceptor[comp[i]] = 1;
    }
    int n_cation = 0, n_anion = 0;
    for (int c = 0; c < ncomp; ++c) {
        const long Qf = std::lround(qcomp[c]);
        const bool odd = ((zcomp[c] - Qf) % 2) != 0;
        if (!odd)
            continue;
        if (has_centre[c] && Qf < 1)
            ++n_cation;
        else if (!has_centre[c] && (partner_any_charge || Qf <= 0) && has_acceptor[c])
            ++n_anion;
    }
    return n_anion >= n_cation;
}

/**
 * @brief parity_ok of condition (d) for the counter-ion mode (RWP-Q Q35, PREREG.md section 2.2, table "The modes")
 *
 * Claude Generated (Dec 19, 2026). mode off = true (no work); any_neutral: no check when Q_tot != 0 (Q_tot = lround of the
 * sum of the phase-1 topological charges of the whole system; system_charge is compared once for a warning); any_q: one rule
 * for every charge state.
 */
static bool parityOkForMode(int mode, const std::vector<int>& comp, int ncomp, const std::vector<double>& qcomp,
                            const std::vector<long>& zcomp, const std::vector<char>& centre, const std::vector<int>& Z,
                            double qsum_all, int system_charge)
{
    switch (mode) {
    case ONIUM_CI_OFF:
        return true;
    case ONIUM_CI_ANY_NEUTRAL: {
        const long Q_tot = std::lround(qsum_all);
        if (Q_tot != system_charge) {
            static std::atomic<bool> warned{ false };
            if (!warned.exchange(true))
                CurcumaLogger::warn(fmt::format("rev_share_onium_counterion: rounded topological charge sum {} differs from the "
                                                "system charge {}; the mode gate uses the topological sum (warned once)",
                                                Q_tot, system_charge));
        }
        return Q_tot != 0 ? true : parityCounterionsPresent(comp, ncomp, qcomp, zcomp, centre, Z, false);
    }
    case ONIUM_CI_ANY_Q:
        return parityCounterionsPresent(comp, ncomp, qcomp, zcomp, centre, Z, true);
    default:
        return true;   // unreachable: GFNFF::setupRevSettings rejects unknown and removed modes
    }
}

// Claude Generated (Sep 2026): see the doxygen comment on the declaration (ff_workspace.h) -
// the per-atom budget cap X_i of the conserving share, as a pure function of its five scalar
// arguments, so it can be evaluated outside a populated FFWorkspace (the rev-gfnff pair-validity
// gate, GFNFF::findInvalidPairValidityPairs, calls it directly). Verbatim body of the loop this
// replaced in prepareConservingShare() below - no behaviour change there.
double FFWorkspace::shareCapForAtom(int Z, double qgroup_i, bool donor_i, bool onium_i, double valz, bool fix_h,
                                     bool& delivered_growth)
{
    delivered_growth = false;
    double cap = 0.0;
    if (Z == 1 || Z == 9) {
        cap = 0.0;                   // H is never hypervalent; F is never hypervalent
        // Claude Generated (Nov 18, 2026, prototype P2): ... except a fluoronium centre (R2F+, RFH+), which carries
        // two bonds like the isoelectronic R2O. onium_i is true for F only when RevSettings::share_halonium_rule set it
        // in prepareShareCaps(), so this branch is bitwise the former code with the switch off.
        if (Z == 9 && onium_i)
            cap = 1.0;
    } else {
        const int grp = (Z >= 1 && Z <= 86) ? GFNFFParameters::periodic_group[Z - 1] : 0;
        const int period = Z <= 2 ? 1 : Z <= 10 ? 2 : Z <= 18 ? 3 : Z <= 36 ? 4 : Z <= 54 ? 5 : 6;
        if (grp < 0) {
            // A d-block element: periodic_group is negative for it, and FABLE_REVIEW_2 A.5
            // does not cover metals. Their coordination numbers routinely exceed any sigma
            // valence, so the charge rule would scale EVERY metal-ligand well by Val_Z/CN.
            // Deliberate, documented carve-out: a transition metal keeps the delivered
            // growth (cap = the softplus itself), i.e. this mode does not touch it. NOT
            // measured - no metal is in any rev-gfnff reference set.
            delivered_growth = true;
        } else if (grp == 3) {
            // NB: GFNFFParameters::periodic_group uses MAIN-GROUP numbering 1-8, not IUPAC
            // 1-18 - so "group 13" of FABLE_REVIEW_2 A.5 (B, Al, Ga, In, Tl) is 3 here and
            // "groups 15-17" (N/P/As.., O/S/Se.., F/Cl/Br..) are 5-7. Measured the hard way:
            // with the IUPAC numbers no rule ever fired and ClO4- fell to the charge rule
            // (cap 0.65 instead of 5), costing +164 kcal/mol.
            cap = 1.0;               // the empty orbital: BF4-, BH4-, AlCl4-, H3N-BH3
        } else if (period >= 3 && grp >= 5 && grp <= 7) {
            cap = 6.0 - valz;        // the octet expansion the valence table already grants P/S
        } else {
            cap = shareClip(qgroup_i);   // C, N, O and the rest: granted by charge
            // ... and, on top of it, by the donor rule: a full valence goes into the
            // acceptor's empty orbital whatever the donor's charge says. max(), never a
            // replacement - a charged donor keeps whichever cap is larger.
            if (donor_i)
                cap = std::max(cap, 1.0);
            // Claude Generated (Oct 17, 2026): the onium rule (RevSettings::share_onium_rule) -
            // an ammonium/oxonium centre carries Val_Z + 1 genuine bonds whatever its EEQ
            // group charge says. Same max(), same branch as the donor rule.
            if (onium_i)
                cap = std::max(cap, 1.0);
        }
    }
    if (fix_h && Z == 1)
        cap = 0.0;
    return cap;
}

// Claude Generated (Oct 16, 2026, OverCoord diagnosis): the cap bookkeeping of prepareConservingShare()
// (qgroup, donor, shareCapForAtom) moved here unchanged so that calcOverCoordination() can grant the
// same excess budget. m_rev_share_cap(i) = 99 for a d-block element (delivered growth), else X_i.
void FFWorkspace::prepareShareCaps(bool fix_h)
{
    const int N = m_natoms;
    if (m_rev_share_cap.size() != N)
        m_rev_share_cap.resize(N);
    const bool have_types = static_cast<int>(m_atom_types.size()) == N;
    const bool have_q = m_topology_charges.size() == N;
    // Q_i = the topological (phase-1 EEQ) charge of atom i plus that of its H partners IN THIS
    // CORNER. It is what separates NH4+ from NH3 + H: the +1 of an ammonium sits on the N-H4
    // group as a whole (the N itself is negative), and a neutral CH4 + H group carries 0 however
    // close the radical is. Built from the corner's own bond list, so it is a constant inside a
    // corner and a change is carried by the s-blend, exactly like every other corner quantity.
    std::vector<double> qgroup(N, 0.0);
    if (have_q) {
        for (int i = 0; i < N; ++i)
            qgroup[i] = m_topology_charges(i);
        if (have_types) {
            for (int p = 0; p < static_cast<int>(m_bonds.size()); ++p) {
                const Bond& b = m_bonds[p];
                if (b.i < 0 || b.j < 0 || b.i >= N || b.j >= N)
                    continue;
                if (m_atom_types[b.j] == 1)
                    qgroup[b.i] += m_topology_charges(b.j);
                if (m_atom_types[b.i] == 1)
                    qgroup[b.j] += m_topology_charges(b.i);
            }
        }
    }
    // rev-gfnff stage 3a(ii), the DONOR RULE (Claude Generated, Sep 19, 2026; FABLE_REVIEW_2
    // A.5's open item, WORK_STATUS 3.8(1)). A dative bond puts a WHOLE valence into the
    // acceptor's empty orbital, and the donor's EEQ charge does not show it (~+0.2, not +1), so
    // the charge rule alone leaves an amine borane's nitrogen at Val ~ 3.2 against S ~ 4 and
    // scales all four of its wells by ~0.8. donor[i] is true when i has a partner IN THIS CORNER
    // that is either
    //   (a) a group-13 element - an empty p orbital, which no bond count can reveal (BH3, AlCl3),
    //   (b) an atom with FEWER partners than its own nominal sigma valence, i.e. a free
    //       coordination site: the amine oxide's 1-coordinate O (Val_Z 2), the N-ylide's
    //       3-coordinate C (Val_Z 4).
    // Both tests read the corner's bond list only, so donor[] is a per-corner CONSTANT exactly
    // like qgroup above - no chain rule runs through it and a change is carried by the s-blend.
    // It grants X_i >= 1, and only in the charge branch below: group 13 and the period >= 3
    // octet expansion already carry a larger cap. A one-coordinate hydrogen is NOT deficient
    // (nb == Val_Z == 1), which is why a radical adduct (CH4 + H, NH3 + H, ...) is untouched.
    std::vector<char> donor(N, 0);
    std::vector<int> nb_count(N, 0);
    if (have_types && (m_rev.share_donor_rule || m_rev.share_onium_rule || m_rev.share_halonium_rule)) {
        for (int p = 0; p < static_cast<int>(m_bonds.size()); ++p) {
            const Bond& b = m_bonds[p];
            if (b.i < 0 || b.j < 0 || b.i >= N || b.j >= N)
                continue;
            ++nb_count[b.i];
            ++nb_count[b.j];
        }
    }
    if (m_rev.share_donor_rule && have_types) {
        auto acceptor = [&](int j) {
            const int Zj = m_atom_types[j];
            if (Zj >= 1 && Zj <= 86 && GFNFFParameters::periodic_group[Zj - 1] == 3)
                return true;                                  // (a) group 13, main-group numbering
            return nb_count[j] < m_rev.valence[j] - 0.5;      // (b) a free coordination site
        };
        for (int p = 0; p < static_cast<int>(m_bonds.size()); ++p) {
            const Bond& b = m_bonds[p];
            if (b.i < 0 || b.j < 0 || b.i >= N || b.j >= N)
                continue;
            if (acceptor(b.j))
                donor[b.i] = 1;
            if (acceptor(b.i))
                donor[b.j] = 1;
        }
        // Claude Generated (Nov 18, 2026, prototype K1, RevSettings::share_halogen_donor, opt-in):
        //   (c) a hypervalent acceptor - a period >= 3 element of main groups 15-17 that carries MORE
        //       partners than its nominal sigma valence (Br in NH3...BrF: N and F against Val_Z 1) - makes
        //       an N or O partner a donor. The N lone pair is the extra bond of the 3c-4e acceptor
        //       (Pimentel-Rundle picture of the halogen-bond complex), so the N keeps all four wells at f = 1
        //       instead of 3/4. Same corner bond list and nb_count as (a)/(b): a per-corner constant.
        if (m_rev.share_halogen_donor) {
            auto hyper_acceptor = [&](int j) {
                const int Zj = m_atom_types[j];
                if (Zj <= 10 || Zj > 86)
                    return false;                             // period >= 3 only
                const int grp = GFNFFParameters::periodic_group[Zj - 1];
                return grp >= 5 && grp <= 7 && nb_count[j] > m_rev.valence[j] + 0.5;
            };
            auto n_or_o = [&](int i) { return m_atom_types[i] == 7 || m_atom_types[i] == 8; };
            for (int p = 0; p < static_cast<int>(m_bonds.size()); ++p) {
                const Bond& b = m_bonds[p];
                if (b.i < 0 || b.j < 0 || b.i >= N || b.j >= N)
                    continue;
                if (n_or_o(b.i) && hyper_acceptor(b.j))
                    donor[b.i] = 1;
                if (n_or_o(b.j) && hyper_acceptor(b.i))
                    donor[b.j] = 1;
            }
        }
    }
    // rev-gfnff stage 3a(ii), the ONIUM RULE (Claude Generated, Oct 17, 2026; RevSettings::
    // share_onium_rule). onium[i] is true for N with exactly 4 and O with exactly 3 partners in
    // this corner (Val_Z + 1) when
    //   (a) the system is closed shell (uhf 0, even electron count): NH3 + H, H2O + H stay out;
    //   (b) no partner is a metal (metal pairs are outside E_over since Oct 16, 2026);
    //   (c) no partner is itself over-coordinated (nb_j > Val_Z(j)): a bridging H or a
    //       halogen-bonded I/Br keeps the centre out;
    //   (d) the bond-list component the atom belongs to shows it is a cation: its rounded
    //       topological charge is >= +1, or it holds an ODD number of electrons (sum Z - Q) in a
    //       closed-shell system - the cation of a neutral ion pair, to which GFN-FF assigns
    //       fragment charge 0. (d) keeps neutral one-component structures out (a C...O bond
    //       forming in a transition state, a zwitterion), at the price of a dication paired with
    //       two anions (even component, charge 0), which it cannot see.
    // Like donor[], a per-corner constant read from the bond list and the topological charges -
    // no chain rule, a change is carried by the s-blend. Measured (test_cases/revgfnff_share_onium/
    // REPORT_onium.md): qgroup of an NR4+ or R2OH+ centre is ~0 (the charge sits on the alkyl H;
    // in a neutral ion pair every GFN-FF fragment carries charge 0), so these centres had X = 0,
    // f = 3/4 resp. 2/3 on all their wells and E_over ~ 0.066 Eh.
    std::vector<char> onium(N, 0);
    if (m_rev.share_onium_rule && m_rev.closed_shell && have_types && have_q) {
        bool any = false;
        for (int i = 0; i < N; ++i) {
            const int Z = m_atom_types[i];
            if ((Z == 7 && nb_count[i] == 4) || (Z == 8 && nb_count[i] == 3)) {
                onium[i] = 1;
                any = true;
            }
        }
        if (any) {
            // (b), (c): a metal partner or an over-coordinated partner blocks the centre
            std::vector<char> blocks(N, 0);
            for (int j = 0; j < N; ++j)
                blocks[j] = (PeriodicTable::getMetalType(m_atom_types[j]) > 0)
                            || (nb_count[j] > static_cast<int>(std::lround(m_rev.valence[j])));
            std::vector<std::vector<int>> adj(N);
            for (const Bond& b : m_bonds) {
                if (b.i < 0 || b.j < 0 || b.i >= N || b.j >= N)
                    continue;
                adj[b.i].push_back(b.j);
                adj[b.j].push_back(b.i);
                if (blocks[b.j])
                    onium[b.i] = 0;
                if (blocks[b.i])
                    onium[b.j] = 0;
            }
            // (d): connected components of this corner's bond list, their charge and electrons
            std::vector<int> comp(N, -1);
            int ncomp = 0;
            for (int s0 = 0; s0 < N; ++s0) {
                if (comp[s0] >= 0)
                    continue;
                std::vector<int> stack{ s0 };
                comp[s0] = ncomp;
                while (!stack.empty()) {
                    const int a = stack.back();
                    stack.pop_back();
                    for (int c : adj[a])
                        if (comp[c] < 0) {
                            comp[c] = ncomp;
                            stack.push_back(c);
                        }
                }
                ++ncomp;
            }
            std::vector<double> qcomp(ncomp, 0.0);
            std::vector<long> zcomp(ncomp, 0);
            for (int i = 0; i < N; ++i) {
                qcomp[comp[i]] += m_topology_charges(i);
                zcomp[comp[i]] += m_atom_types[i];
            }
            // Claude Generated (Dec 19, 2026, RWP-Q Q34, opt-in RevSettings::share_onium_counterion_mode): the parity
            // alternative of (d) needs a counter-anion candidate per cation-by-parity component (parityCounterionsPresent).
            // Q35 (Dec 19, 2026): the check became a mode (parityOkForMode); mode off = true without any work, as before.
            double qsum_all = 0.0;
            if (m_rev.share_onium_counterion_mode != ONIUM_CI_OFF)
                for (int i = 0; i < N; ++i)
                    qsum_all += m_topology_charges(i);
            const bool parity_ok = parityOkForMode(m_rev.share_onium_counterion_mode, comp, ncomp, qcomp, zcomp, onium,
                                                   m_atom_types, qsum_all, m_rev.system_charge);
            for (int i = 0; i < N; ++i) {
                if (!onium[i])
                    continue;
                const long Qf = std::lround(qcomp[comp[i]]);
                const bool odd_electrons = parity_ok && ((zcomp[comp[i]] - Qf) % 2) != 0;
                if (!(Qf >= 1 || odd_electrons))
                    onium[i] = 0;
            }
        }
    }
    // Claude Generated (Nov 18, 2026, proton-transfer prototype P2, RevSettings::share_halonium_rule, opt-in): the
    // HALONIUM rule - a fluorine with exactly 2 partners in this corner (Val_Z + 1) in a closed-shell cationic
    // component, no metal partner. Conditions (a), (b), (d) of the onium rule above; (c) is NOT applied: the F of
    // a fluoronium bridge F-H-F+ shares a bridging H (2 partners > Val_H) and is exactly the case meant. R2F+ is
    // isoelectronic with R2O (two genuine bonds). Cl, Br, I need no rule (octet-expansion cap). The flag is
    // passed to shareCapForAtom through its onium argument (F reads it only when this rule set it).
    if (m_rev.share_halonium_rule && m_rev.closed_shell && have_types && have_q) {
        std::vector<char> halo(N, 0);
        bool any = false;
        for (int i = 0; i < N; ++i)
            if (m_atom_types[i] == 9 && nb_count[i] == 2) {
                halo[i] = 1;
                any = true;
            }
        if (any) {
            std::vector<std::vector<int>> adj(N);
            for (const Bond& b : m_bonds) {
                if (b.i < 0 || b.j < 0 || b.i >= N || b.j >= N)
                    continue;
                adj[b.i].push_back(b.j);
                adj[b.j].push_back(b.i);
                if (PeriodicTable::getMetalType(m_atom_types[b.j]) > 0)
                    halo[b.i] = 0;
                if (PeriodicTable::getMetalType(m_atom_types[b.i]) > 0)
                    halo[b.j] = 0;
            }
            std::vector<int> comp(N, -1);
            int ncomp = 0;
            for (int s0 = 0; s0 < N; ++s0) {
                if (comp[s0] >= 0)
                    continue;
                std::vector<int> stack{ s0 };
                comp[s0] = ncomp;
                while (!stack.empty()) {
                    const int a = stack.back();
                    stack.pop_back();
                    for (int c : adj[a])
                        if (comp[c] < 0) {
                            comp[c] = ncomp;
                            stack.push_back(c);
                        }
                }
                ++ncomp;
            }
            std::vector<double> qcomp(ncomp, 0.0);
            std::vector<long> zcomp(ncomp, 0);
            for (int i = 0; i < N; ++i) {
                qcomp[comp[i]] += m_topology_charges(i);
                zcomp[comp[i]] += m_atom_types[i];
            }
            // Claude Generated (Dec 19, 2026, RWP-Q Q34, opt-in): the same counter-ion check as in the onium rule; a
            // component with an F centre or an onium centre is never a counter-anion candidate.
            bool parity_ok = true;
            if (m_rev.share_onium_counterion_mode != ONIUM_CI_OFF) {
                std::vector<char> centre(N, 0);
                double qsum_all = 0.0;
                for (int i = 0; i < N; ++i) {
                    centre[i] = (halo[i] || onium[i]) ? 1 : 0;
                    qsum_all += m_topology_charges(i);
                }
                parity_ok = parityOkForMode(m_rev.share_onium_counterion_mode, comp, ncomp, qcomp, zcomp, centre,
                                            m_atom_types, qsum_all, m_rev.system_charge);
            }
            for (int i = 0; i < N; ++i) {
                if (!halo[i])
                    continue;
                const long Qf = std::lround(qcomp[comp[i]]);
                const bool odd_electrons = parity_ok && ((zcomp[comp[i]] - Qf) % 2) != 0;
                if (Qf >= 1 || odd_electrons)
                    onium[i] = 1;
            }
        }
    }
    for (int i = 0; i < N; ++i) {
        const int Z = have_types ? m_atom_types[i] : 0;
        // Claude Generated (Sep 2026): extracted to the public static shareCapForAtom() so the
        // pair-validity gate (GFNFF::findInvalidPairValidityPairs, gfnff_pair_validity.cpp) can
        // read the identical formula without needing a populated FFWorkspace. Behaviour here is
        // unchanged - same branches, same inputs (qgroup[i], donor[i] built above), same output.
        bool delivered_growth = false;
        const double cap = shareCapForAtom(Z, qgroup[i], donor[i] != 0, onium[i] != 0, m_rev.valence[i], fix_h, delivered_growth);
        m_rev_share_cap(i) = delivered_growth ? 99.0 : cap;
    }
}

void FFWorkspace::prepareConservingShare(bool fix_h)
{
    const int N = m_natoms;
    if (m_rev_share_f.size() != N) {
        m_rev_share_f.resize(N);
        m_rev_share_dfdS.resize(N);
    }
    prepareShareCaps(fix_h);
    const double a = m_rev.share_min_width > 1e-6 ? m_rev.share_min_width : 1e-6;
    for (int i = 0; i < N; ++i) {
        const double S = m_rev_share_sum(i);
        const double valz = m_rev.valence[i];
        // --- the cap X_i (prepareShareCaps above; 99 = d-block, delivered growth) -------------
        const bool delivered_growth = m_rev_share_cap(i) >= 99.0;
        const double cap = m_rev_share_cap(i);
        // --- the budget ----------------------------------------------------------------
        const double exc_arg = S - valz;
        const double G = shareExcess(exc_arg);
        const double dG = shareExcessD(exc_arg);          // d G / d S
        double val, dval_dS;
        if (delivered_growth) {
            val = valz + G;
            dval_dS = dG;
        } else if (cap <= 1e-12) {
            val = valz;
            dval_dS = 0.0;
        } else {
            // min(G, cap) = cap * shareMinOne(G/cap): exactly G below cap (1 - a), exactly cap
            // above it, C1 in between - and, crucially, EXACTLY cap once the softplus has
            // saturated, which is what makes an ammonium's Val equal its S to the last bit.
            const double t = G / cap;
            val = valz + cap * shareMinOne(t, a);
            dval_dS = shareMinOneD(t, a) * dG;
        }
        m_rev_share_val(i) = val;
        m_rev_share_dval(i) = 0.0;       // the settled-count channel does not exist in this mode
        // --- the share factor ----------------------------------------------------------
        if (S <= 1e-12) {
            m_rev_share_f(i) = 1.0;
            m_rev_share_dfdS(i) = 0.0;
            continue;
        }
        const double x = val / S;
        m_rev_share_f(i) = shareMinOne(x, a);
        // d f/d S = f'(x) * (val' S - val)/S^2
        m_rev_share_dfdS(i) = shareMinOneD(x, a) * (dval_dS * S - val) / (S * S);
    }
}

void FFWorkspace::applyValenceShareGradient()
{
    if (m_dEdshare_total.size() != m_natoms || m_natoms == 0)
        return;
    if (m_rev_share_val.size() != m_natoms || m_rev_share_dval.size() != m_natoms)
        return;
    // Lambda_i = sum over i's pairs of dE_pair/d sum_i. Every sum depends on the geometry only
    // through the term weights of the atom's own pairs, so the second pass is the same dw/dr
    // switch over the same bond list - d sum_i/dx = sum_k (dw_ik/dr) d r_ik/dx.
    // The effective valence adds a second chain: dE/dVal_i = -Lambda_i (the pair carries
    // +1/2 K g f_i' for Val_i and -1/2 K g f_i' for sum_i, i.e. the two are exact negatives), and
    // dVal_i/dr = dG/dx * shareSettledD(b_ik) * db_ik/dr, so the same bond list carries it too.
    const bool share_masked = m_rev_share_g.size() == m_bonds.size();
    // Nov 2026 (cell): pair vectors as minimum images; the atomic virial of a pair force g on i (-g on j) along
    // d = x_i - x_j is Xi -= d g^T (virialPair), collected in FFVirialComponents::share.
    // The virial runs as a pass of its own (Nov 2026): sharing the force vector with the virial changed the FMA
    // contraction of the gradient rows in the last bit, so the gradient passes stay the former code.
    const bool virial = virialRequested();
    // Claude Generated (Nov 14, 2026, TODO #35): pairs outside the share (RevSettings::share_metal_pairs false)
    const bool have_skip = m_rev_share_skip.size() == m_bonds.size();
    // Claude Generated (Nov 18, 2026, prototype P1, RevSettings::share_h_first): with the H-first sums a non-H atom i
    // counts an H partner j as w g f_j, f_j = f_H(S_j). Two extra chains:
    //   (1) dS_i/dw_ij = g f_j (instead of g)          -> the pair factor m_i below,
    //   (2) dS_i/dS_j  = w_ij g_ij df_j/dS_j            -> Lam_j += df_j/dS_j sum_i Lam_i w_ij g_ij  (j = H, i != H).
    // S_j of the H itself is the plain sum, so the pair's own dw feeds Lam_j with factor 1. Lam = dE/dS from calcBonds.
    const bool hfirst = m_rev_share_hfirst && static_cast<int>(m_atom_types.size()) == m_natoms
                        && m_rev_share_dfdS.size() == m_natoms && m_rev_share_f.size() == m_natoms;
    Vector lam_h;
    if (hfirst) {
        lam_h = m_dEdshare_total;
        for (int p = 0; p < static_cast<int>(m_bonds.size()); ++p) {
            const Bond& b = m_bonds[p];
            if (b.i < 0 || b.j < 0 || b.i >= m_natoms || b.j >= m_natoms)
                continue;
            if (have_skip && m_rev_share_skip[p])
                continue;
            const bool hi = m_atom_types[b.i] == 1, hj = m_atom_types[b.j] == 1;
            if (hi == hj)
                continue;
            const double r = revPairVector(b.i, b.j).norm();
            if (r < 1e-8)
                continue;
            const double claim = revWeight(b.i, b.j, r, nullptr) * (share_masked ? m_rev_share_g[p] : 1.0);
            if (hi)
                lam_h(b.i) += m_rev_share_dfdS(b.i) * m_dEdshare_total(b.j) * claim;
            else
                lam_h(b.j) += m_rev_share_dfdS(b.j) * m_dEdshare_total(b.i) * claim;
        }
    }
    // sum of the two ends' dE/dS times the end's dS/d(claim) factor (1, or f_H for a non-H end with an H partner)
    auto lamPair = [&](const Bond& b) -> double {
        if (!hfirst)
            return m_dEdshare_total(b.i) + m_dEdshare_total(b.j);
        const bool hi = m_atom_types[b.i] == 1, hj = m_atom_types[b.j] == 1;
        const double mi = (!hi && hj) ? m_rev_share_f(b.j) : 1.0;
        const double mj = (!hj && hi) ? m_rev_share_f(b.i) : 1.0;
        return lam_h(b.i) * mi + lam_h(b.j) * mj;
    };
    auto pairDEdr = [&](int p, const Bond& b, double r) -> double {
        if (have_skip && m_rev_share_skip[p])
            return 0.0;   // no claim, no settled part: the pair's w and b never entered a sum
        double dwdr = 0.0;
        revWeight(b.i, b.j, r, &dwdr);
        double dbdr = 0.0;
        const double bo = revOrder(b.i, b.j, r, &dbdr);
        // dE/d sum: the term weight of this pair feeds both atoms' sums, and the pair may only be
        // CLAIMED in proportion to its genuineness, so the whole channel carries g_p (g = 1 for an
        // ordinary bond, and the pair's own g enters its own f through the credit-back term, which
        // calcBonds' dcdw carries). Verified against the FD of the energy with g = 1 and g < 1:
        // without the factor the share's sum channel is short by (1 - g_p) times the atoms' claims.
        double dEdr_sum = 0.0;
        if (dwdr != 0.0) {
            if (!hfirst) {
                const double coeff = share_masked ? m_rev_share_g[p]
                                                        * (m_dEdshare_total(b.i) + m_dEdshare_total(b.j))
                                                  : (m_dEdshare_total(b.i) + m_dEdshare_total(b.j));
                dEdr_sum = coeff * dwdr;
            } else {
                dEdr_sum = (share_masked ? m_rev_share_g[p] * lamPair(b) : lamPair(b)) * dwdr;
            }
        }
        // dE/d Val: only the SETTLED part of the pair changes Val (shareSettledD is 0 outside the
        // unit interval of b, so a pair that is fully or barely bonded contributes nothing).
        double dEdr_val = 0.0;
        if (dbdr != 0.0) {
            const double scd = shareSettledD(bo);
            if (scd != 0.0)
                dEdr_val = -(m_dEdshare_total(b.i) * m_rev_share_dval(b.i)
                             + m_dEdshare_total(b.j) * m_rev_share_dval(b.j)) * scd * dbdr;
        }
        return dEdr_sum + dEdr_val;
    };
    for (int p = 0; p < static_cast<int>(m_bonds.size()); ++p) {
        const Bond& b = m_bonds[p];
        if (b.i < 0 || b.j < 0 || b.i >= m_natoms || b.j >= m_natoms)
            continue;
        const Eigen::Vector3d d = revPairVector(b.i, b.j);
        const double r = d.norm();
        if (r < 1e-8)
            continue;
        const double dEdr = pairDEdr(p, b, r);
        if (dEdr == 0.0)
            continue;
        const double f = dEdr / r;
        const Eigen::Vector3d g = f * d;
        m_result_gradient.row(b.i) += g.transpose();
        m_result_gradient.row(b.j) -= g.transpose();
    }
    if (virial) {
        for (int p = 0; p < static_cast<int>(m_bonds.size()); ++p) {
            const Bond& b = m_bonds[p];
            if (b.i < 0 || b.j < 0 || b.i >= m_natoms || b.j >= m_natoms)
                continue;
            const Eigen::Vector3d d = revPairVector(b.i, b.j);
            const double r = d.norm();
            if (r < 1e-8)
                continue;
            const double dEdr = pairDEdr(p, b, r);
            if (dEdr != 0.0)
                virialPair(m_result_virial.share, d, (dEdr / r) * d);
        }
    }
    // rev-gfnff stage 3a(ii) (Claude Generated, Sep 14, 2026): the THREE-BODY chain rule of the
    // smooth 1,3 proxy. g_p = shareClip(1 - t_p) with t_p = sum_k sigma_ik sigma_jk, so
    //     dg_p/dx = (dg_p/dt_p) * sum_k [ sigma_jk (d sigma_ik/dr_ik) dr_ik/dx
    //                                     + sigma_ik (d sigma_jk/dr_jk) dr_jk/dx ],
    // i.e. every shared settled partner k of a pair pulls on the two bonds i-k and j-k. The
    // coefficient of g_p in the energy is the pair's own dE/dg (accumulated by calcBonds) PLUS the
    // second half of the same derivative - g_p also feeds the SUMS of its two atoms, which the
    // sum chain above carries as dE/d sum_i = dEdshare(i) - so
    //     Lambda_p = dE/dg_p + w_p (dEdshare(i) + dEdshare(j)).
    // Same place and the same per-corner bond list as the sum chain, so the corner blend carries
    // it identically.
    {
        bool any = false;
        for (const double v : m_rev_share_dg)
            if (v != 0.0) { any = true; break; }
        if (any && m_rev_share_gclip.size() == m_bonds.size()
            && m_rev_share_stamp.size() == static_cast<size_t>(m_natoms)) {
            // two instantiations: the gradient pass (the former code) and, with a cell, the virial pass
            auto threeBody = [&](auto vir_tag) {
                constexpr bool VIR = decltype(vir_tag)::value;
                std::fill(m_rev_share_stamp.begin(), m_rev_share_stamp.end(), -1);
                auto addRadial = [&](int a, int c, double dEdr) {
                    const Eigen::Vector3d d = revPairVector(a, c);
                    const double r = d.norm();
                    if (r < 1e-8 || dEdr == 0.0)
                        return;
                    const double f = dEdr / r;
                    if constexpr (VIR) {
                        virialPair(m_result_virial.share, d, f * d);
                    } else {
                        m_result_gradient.row(a) += (f * d).transpose();
                        m_result_gradient.row(c) -= (f * d).transpose();
                    }
                };
                for (int p = 0; p < static_cast<int>(m_bonds.size()); ++p) {
                    const Bond& b = m_bonds[p];
                    if (b.i < 0 || b.j < 0 || b.i >= m_natoms || b.j >= m_natoms)
                        continue;
                    const double r = revPairVector(b.i, b.j).norm();
                    if (r < 1e-8)
                        continue;
                    const double wp = (have_skip && m_rev_share_skip[p]) ? 0.0 : revWeight(b.i, b.j, r, nullptr);
                    const double lam = hfirst ? m_rev_share_dg[p] + wp * lamPair(b)
                                              : m_rev_share_dg[p]
                                       + wp * (m_dEdshare_total(b.i) + m_dEdshare_total(b.j));
                    const double cd = m_rev_share_gclip[p] * lam;
                    if (cd == 0.0)
                        continue;
                    for (int qa : m_rev_adj[b.i])
                        m_rev_share_stamp[otherEndOf(qa, b.i)] = qa;
                    for (int qb : m_rev_adj[b.j]) {
                        const int k = otherEndOf(qb, b.j);
                        const int qa = m_rev_share_stamp[k];
                        if (qa < 0)
                            continue;
                        // d sigma_ik / dr_ik dr_ik/dx  and  d sigma_jk / dr_jk dr_jk/dx
                        addRadial(b.i, k, cd * m_rev_share_sig[qb] * m_rev_share_dsig[qa]);
                        addRadial(b.j, k, cd * m_rev_share_sig[qa] * m_rev_share_dsig[qb]);
                    }
                    for (int qa : m_rev_adj[b.i])
                        m_rev_share_stamp[otherEndOf(qa, b.i)] = -1;
                }
            };
            threeBody(std::false_type{});
            if (virial)
                threeBody(std::true_type{});
        }
    }
}

// ============================================================================
// rev-gfnff stage 1: over-coordination energy (Claude Generated, Sep 2026)
//   bo_sum_i = sum_j b_ij BO_ij over every pair that carries the blended repulsion
//   E_over  = sum_i p_i sp(bo_sum_i - Val_i)^2,  sp = softplus (rev_bond_order.h)
// Two passes over the pairs: the sums first, then the gradient through d b_ij / dr.
// Runs after the partitions (needs the complete sums).
//
// Thread pool (Claude Generated, Nov 15, 2026, docs/REV_GFNFF_GPU.md section 5): the pair passes run on the
// workspace pool. The bonded and the non-bonded repulsion list form one index range 0..P-1 (bonded first), cut into
// T contiguous blocks; block t sums into its own per-atom vector / gradient matrix / virial, and the main thread adds
// the blocks in the order t = 0..T-1, so the result is the same for a fixed thread count. T = 1 (one thread, or
// fewer than kOverMinPairsPerThread pairs per thread) writes the members directly in the former order: bit for bit
// the serial code. The per-atom softplus stays serial (O(N)). The first pass also keeps the indices of the pairs that
// are not "far" (overPairFar: b and db/dr exactly 0), and the later passes run over those only.
// ============================================================================

namespace {
/// Claude Generated (Nov 15, 2026): pairs per thread below which the passes stay on one thread (pool dispatch costs
/// ~10-20 us, a pair ~5-10 ns)
constexpr long kOverMinPairsPerThread = 4096;
}

/// Claude Generated (Nov 15, 2026): the b2 switch b = 1/2 (1 + erf(x)), x = k (r - R2)/R2, is EXACTLY 0 and its
/// derivative k/(R2 sqrt(pi)) exp(-x^2) EXACTLY 0 in double precision for x < -27.3 (erf(x) = -1 below x ~ -5.9,
/// exp(-x^2) underflows to 0 below -x^2 ~ -745.1). A pair with x < -30, i.e. (k < 0) r > (1 + 30/|k|) R2 = far_c R2,
/// adds +0 to the sums and a zero vector to the gradient and virial, so skipping it changes no bit; the test runs on
/// r^2, which saves the sqrt, the erf and the exp of every distant non-bonded pair (two thirds of the 432-water box).
/// far_c <= 0 (k >= 0, a switch that does not vanish at large r) skips nothing.
bool FFWorkspace::overPairFar(int i, int j, double r2, double far_c) const
{
    if (far_c <= 0.0)
        return false;
    const double R = m_rev.R2(i, j);
    if (!(R > 0.0))
        return false;
    const double rf = far_c * R;
    return r2 > rf * rf;
}

// Claude Generated (Nov 17, 2026, M2): the valence of E_over, moved out of calcOverCoordination() unchanged, so that the
// device E_over of the GPU hybrid (FFWorkspaceGPU::setOverCoordValence) reads the same numbers.
void FFWorkspace::overCoordinationValence(std::vector<double>& val_i)
{
    const int N = m_natoms;
    val_i.clear();
    if (N == 0 || static_cast<int>(m_rev.valence.size()) != N)
        return;
    // Claude Generated (Oct 16, 2026, OverCoord diagnosis): the valence the penalty measures against is
    // Val_Z + X_i, the SAME budget the conserving share grants (RevSettings::over_budget). X_i is a
    // per-corner constant (charges, bond list), so no derivative runs through it. A d-block cap of
    // 99 means no penalty; metal pairs are already out of the sums through bo_mult.
    val_i.resize(N);
    if (m_rev.over_budget) {
        prepareShareCaps(m_rev.budget_fix_h && static_cast<int>(m_atom_types.size()) == N);
        for (int i = 0; i < N; ++i)
            val_i[i] = m_rev.valence[i] + m_rev_share_cap(i);
    } else {
        for (int i = 0; i < N; ++i)
            val_i[i] = m_rev.valence[i];
    }
}

void FFWorkspace::calcOverCoordination(bool gradient)
{
    const int N = m_natoms;
    if (N == 0 || static_cast<int>(m_rev.over_p.size()) != N || static_cast<int>(m_rev.valence.size()) != N)
        return;
    m_rev_bo_sum = Vector::Zero(N);
    // Nov 2026 (cell): minimum-image pair vector; the pair virial goes to FFVirialComponents::over_coord
    const bool virial = gradient && virialRequested();
    auto pair_r = [&](int i, int j, Eigen::Vector3d* vec) {
        const Eigen::Vector3d d = revPairVector(i, j);
        if (vec) *vec = d;
        return d.norm();
    };
    // --- the pair range and its blocks (thread pool, Nov 15, 2026) ----------------------------------------------
    const int nb = static_cast<int>(m_bonded_reps.size());
    const long P = static_cast<long>(nb) + static_cast<long>(m_nonbonded_reps.size());
    auto rep_at = [&](long p) -> const GFNFFRepulsion& {
        return p < nb ? m_bonded_reps[p] : m_nonbonded_reps[p - nb];
    };
    int T = 1;
    if (m_pool && m_num_threads > 1)
        T = static_cast<int>(std::max(1L, std::min(static_cast<long>(m_num_threads), P / kOverMinPairsPerThread)));
    if (static_cast<int>(m_over_blocks.size()) < T)
        m_over_blocks.resize(T);
    auto block_lo = [&](int t) { return (P * t) / T; };
    auto run = [&](const std::function<void(int)>& f) {
        if (T == 1) {
            f(0);
            return;
        }
        std::vector<std::future<void>> futures;
        futures.reserve(T - 1);
        for (int t = 1; t < T; ++t)
            futures.push_back(m_pool->enqueue([&f, t]() { f(t); }));
        f(0);
        for (auto& fu : futures)
            fu.get();
    };
    // a per-atom vector of block t: the member itself for T = 1, else the block's zeroed buffer
    auto block_vec = [&](int t, Vector& target) -> Vector& {
        if (T == 1)
            return target;
        Vector& v = m_over_blocks[t].vec;
        v = Vector::Zero(N);
        return v;
    };
    auto reduce_vec = [&](Vector& target) {
        if (T == 1)
            return;
        for (int t = 0; t < T; ++t)
            target += m_over_blocks[t].vec;
    };

    // pass 1: the sums bo_sum_i, and the list of the pairs that are not far. r = sqrt(|d|^2) is d.norm() bit for bit.
    const double far_c = m_rev.bo2_width < 0.0 ? 1.0 + 30.0 / (-m_rev.bo2_width) : 0.0;
    run([&](int t) {
        auto& blk = m_over_blocks[t];
        Vector& sum = block_vec(t, m_rev_bo_sum);
        blk.pairs.clear();
        const long lo = block_lo(t), hi = block_lo(t + 1);
        auto sweep = [&](const std::vector<GFNFFRepulsion>& list, long offset, long a, long e) {
            for (long q = a; q < e; ++q) {
                const auto& rep = list[q];
                if (!rep.blend) continue;
                const double r2 = revPairVector(rep.i, rep.j).squaredNorm();
                if (overPairFar(rep.i, rep.j, r2, far_c)) continue;
                const double r = std::sqrt(r2);
                if (r < 1e-8) continue;
                blk.pairs.push_back(offset + q);
                const double b = revOrder(rep.i, rep.j, r, nullptr) * rep.bo_mult;
                sum(rep.i) += b;
                sum(rep.j) += b;
            }
        };
        // the block's part of the bonded list, then of the non-bonded list (the former order)
        sweep(m_bonded_reps, 0, std::min<long>(lo, nb), std::min<long>(hi, nb));
        sweep(m_nonbonded_reps, nb, std::max<long>(lo, nb) - nb, std::max<long>(hi, nb) - nb);
    });
    reduce_vec(m_rev_bo_sum);

    std::vector<double> val_i;
    overCoordinationValence(val_i);   // Nov 17, 2026 (M2): moved unchanged into its own function (shared with the GPU)
    // Claude Generated (Oct 17, 2026, TS calibration, RevSettings::over_partner_weight): the partner-weighted
    // sum   s_i = sum_j b_ij g_j,   g_j = shareMinOne(val_j / bo_sum_j, a)   (= min(1, Val_j/bo_sum_j), C1).
    // E_i = p_i softplus(s_i - val_i - shift)^2. Chain rule for a pair (m, n) with b = b_mn:
    //   dE/db = dE_m/ds_m g_n + dE_n/ds_n g_m + A_m g_m' + A_n g_n',   A_m = sum_i dE_i/ds_i b_im,
    // where g_m' = d g_m / d bo_sum_m = shareMinOneD(x) (-val_m / bo_sum_m^2) and the A_m sum runs over the
    // partners i of m (the same pair lists). Three passes over the pairs instead of two; with the flag off
    // g = 1, g' = 0 and the code below reduces to the plain sum exactly (the plain branch is kept as is).
    const bool pw = m_rev.over_partner_weight;
    std::vector<double> g_i(N, 1.0), dg_i(N, 0.0);
    Vector s_i = m_rev_bo_sum;
    if (pw) {
        const double a = m_rev.share_min_width > 1e-6 ? m_rev.share_min_width : 1e-6;
        for (int i = 0; i < N; ++i) {
            const double bs = m_rev_bo_sum(i);
            if (bs > 1e-10 && val_i[i] < 99.0) {
                const double x = val_i[i] / bs;
                g_i[i] = shareMinOne(x, a);
                dg_i[i] = shareMinOneD(x, a) * (-val_i[i] / (bs * bs));
            }
        }
        s_i = Vector::Zero(N);
        run([&](int t) {
            Vector& s = block_vec(t, s_i);
            for (const long p : m_over_blocks[t].pairs) {
                const auto& rep = rep_at(p);
                const double r = pair_r(rep.i, rep.j, nullptr);
                const double b = revOrder(rep.i, rep.j, r, nullptr) * rep.bo_mult;
                s(rep.i) += b * g_i[rep.j];
                s(rep.j) += b * g_i[rep.i];
            }
        });
        reduce_vec(s_i);
    }
    double e_over = 0.0;
    Vector dEdsum = Vector::Zero(N); // dE_over / d s_i (= d bo_sum_i with the flag off)
    for (int i = 0; i < N; ++i) {
        double dsp = 0.0;
        const double sp = RevGFNFF::softplus(s_i(i) - val_i[i] - m_rev.over_shift, m_rev.over_k, &dsp);
        e_over += m_rev.over_p[i] * sp * sp;
        dEdsum(i) = 2.0 * m_rev.over_p[i] * sp * dsp;
    }
    m_result_energy.over_coord += e_over;
    if (!gradient)
        return;

    // the radial pair force dE/db * bo_mult * db/dr / r of pair p, applied to the gradient of block t (the member
    // for T = 1) and, in a pass of its own, to the virial (Nov 2026 (cell): sharing g with the virial changed the
    // FMA contraction of the gradient rows in the last bit, so the gradient pass stays the former statement)
    Vector A;
    if (pw) {
        A = Vector::Zero(N); // A_m = sum_i dE_i/ds_i b_im over the partners i of m
        run([&](int t) {
            Vector& a_t = block_vec(t, A);
            for (const long p : m_over_blocks[t].pairs) {
                const auto& rep = rep_at(p);
                const double r = pair_r(rep.i, rep.j, nullptr);
                const double b = revOrder(rep.i, rep.j, r, nullptr) * rep.bo_mult;
                a_t(rep.i) += dEdsum(rep.j) * b;
                a_t(rep.j) += dEdsum(rep.i) * b;
            }
        });
        reduce_vec(A);
    }
    auto dEdb_of = [&](const GFNFFRepulsion& rep) -> double {
        if (pw)
            return dEdsum(rep.i) * g_i[rep.j] + dEdsum(rep.j) * g_i[rep.i]
                + A(rep.i) * dg_i[rep.i] + A(rep.j) * dg_i[rep.j];
        return dEdsum(rep.i) + dEdsum(rep.j);
    };
    run([&](int t) {
        auto& blk = m_over_blocks[t];
        GeoGradMatrix* grad = &m_result_gradient;
        if (T > 1) {
            blk.grad = GeoGradMatrix::Zero(N, 3);
            grad = &blk.grad;
        }
        for (const long p : blk.pairs) {
            const auto& rep = rep_at(p);
            Eigen::Vector3d vec;
            const double r = pair_r(rep.i, rep.j, &vec);
            const double dbdr = revOrderD(rep.i, rep.j, r);
            const double f = dEdb_of(rep) * rep.bo_mult * dbdr / r;
            Eigen::Vector3d g = f * vec;
            grad->row(rep.i) += g.transpose();
            grad->row(rep.j) -= g.transpose();
        }
        if (virial) {
            Eigen::Matrix3d* vir = &m_result_virial.over_coord;
            if (T > 1) {
                blk.vir.setZero();
                vir = &blk.vir;
            }
            for (const long p : blk.pairs) {
                const auto& rep = rep_at(p);
                Eigen::Vector3d vec;
                const double r = pair_r(rep.i, rep.j, &vec);
                const double dbdr = revOrderD(rep.i, rep.j, r);
                virialPair(*vir, vec, (dEdb_of(rep) * rep.bo_mult * dbdr / r) * vec);
            }
        }
    });
    if (T > 1) {
        for (int t = 0; t < T; ++t) {
            m_result_gradient += m_over_blocks[t].grad;
            if (virial)
                m_result_virial.over_coord += m_over_blocks[t].vir;
        }
    }
}

// ============================================================================
// rev-gfnff stage 2: bond hardness of the split-charge model (Claude Generated, Sep 2026)
//   E_sqe   = sum_(ij) 1/2 kappa_ij p_ij^2,   kappa_ij(b) = kappa0_ij / b_ij(r)
//   dE/dr   = 1/2 p_ij^2 dkappa/db db/dr = -1/2 p_ij^2 kappa0_ij / b_ij^2 db_ij/dr
// E is variational in p (the SQE system is solved to dE/dp = 0 before the kernel runs), so
// the only explicit r-dependence left is b_ij — the p_ij are held fixed here. b is the same
// bond order the over-coordination term uses (RevSettings::R2 / bo2_width).
// Runs on the main thread after the partitions, next to calcOverCoordination().
// docs/REV_GFNFF_STAGE2.md
// ============================================================================

void FFWorkspace::calcSqeHardness(bool gradient)
{
    if (m_sqe_pairs.empty() || m_natoms == 0)
        return;
    const double bmin = std::max(m_sqe_bmin, 1e-12);
    double e_sqe = 0.0;
    // Nov 2026: minimum-image pair vectors (revPairVector). The SQE charge model is refused with a cell (the
    // Ewald EEQ does not solve the split-charge system), so this term has no virial component.
    for (const SqePairData& sp : m_sqe_pairs) {
        if (sp.i < 0 || sp.j < 0 || sp.i >= m_natoms || sp.j >= m_natoms)
            continue;
        // rev-gfnff P3 alternative "frac" (Claude Generated, Sep 23, 2026,
        // _log/P2P3_ALTERNATIVES_STATUS.md): E_x = 1/2 c K_ij(r) q_i q_j with the pair's EEQ
        // curvature K_ij = A_ii + A_jj - 2 A_ij(r), A_ii = gam_i + sqrt(2/pi)/sqrt(alp_i),
        // A_ij = erf(r / sqrt(alp_i + alp_j)) / r - the same matrix the SQE solve used, so q is
        // stationary for E + E_x and the gradient at fixed q is complete:
        // dE_x/dr = -c q_i q_j dA_ij/dr.
        if (sp.frac_c > 0.0 && m_eeq_charges.size() == m_natoms && m_coul_alp.size() == m_natoms
            && m_coul_gam.size() == m_natoms && m_coul_alp(sp.i) > 0.0 && m_coul_alp(sp.j) > 0.0) {
            const double sqrt_2_over_pi = 0.797884560802865;
            const Eigen::Vector3d dvec = revPairVector(sp.i, sp.j);
            const double rr = dvec.norm();
            if (rr > 1e-8) {
                const double qi = m_eeq_charges(sp.i), qj = m_eeq_charges(sp.j);
                const double Aii = m_coul_gam(sp.i) + sqrt_2_over_pi / std::sqrt(m_coul_alp(sp.i));
                const double Ajj = m_coul_gam(sp.j) + sqrt_2_over_pi / std::sqrt(m_coul_alp(sp.j));
                const double g = 1.0 / std::sqrt(m_coul_alp(sp.i) + m_coul_alp(sp.j));
                const double ef = curcuma_erf(g * rr);
                const double Aij = ef / rr;
                e_sqe += 0.5 * sp.frac_c * (Aii + Ajj - 2.0 * Aij) * qi * qj;
                if (gradient) {
                    const double dAdr = g * std::exp(-g * g * rr * rr) * 1.1283791670955126 / rr - ef / (rr * rr);
                    const double dEdr = -sp.frac_c * qi * qj * dAdr;
                    const Eigen::Vector3d gx = (dEdr / rr) * dvec;
                    m_result_gradient.row(sp.i) += gx.transpose();
                    m_result_gradient.row(sp.j) -= gx.transpose();
                }
            }
        }
        // rev-gfnff P3 alternative "harris" (Claude Generated, Sep 24, 2026,
        // _log/P2P3_HARRIS_STATUS.md): E_h = x_ij g(r_ij). x_ij is the corner's topological
        // excess-electron count (a constant within the corner), so dE_h/dr = x_ij g'(r) is the
        // whole derivative - no charge dependence, nothing of it reaches the SQE solve.
        // The term exists exactly where the pair's charge is free: a pair with b <= bmin is
        // dropped from the SQE solve (EEQSolver pair selection, same b), its charge is pinned at
        // q0 and it carries no delocalisation energy to correct (measured in react mode: without
        // this gate the correction outlived the delocalisation by +147 / +247 kcal/mol).
        if (sp.harris_x != 0.0 && static_cast<int>(m_atom_types.size()) == m_natoms) {
            const Eigen::Vector3d dvec = revPairVector(sp.i, sp.j);
            const double rr = dvec.norm();
            double g = 0.0, dgdr = 0.0;
            if (rr > 1e-8 && revOrder(sp.i, sp.j, rr / sp.b_scale, nullptr) > m_sqe_bmin
                && RevHarrisTable::harrisG(m_atom_types[sp.i], m_atom_types[sp.j], rr, g, dgdr)) {
                e_sqe += sp.harris_x * g;
                if (gradient) {
                    const Eigen::Vector3d gx = (sp.harris_x * dgdr / rr) * dvec;
                    m_result_gradient.row(sp.i) += gx.transpose();
                    m_result_gradient.row(sp.j) -= gx.transpose();
                }
            }
        }
        if ((sp.kappa0 == 0.0 && sp.kappa_x == 0.0) || sp.p == 0.0)
            continue;
        const Eigen::Vector3d d = revPairVector(sp.i, sp.j);
        const double r = d.norm();
        if (r < 1e-8)
            continue;
        double dbdr = 0.0;
        const double b_raw = revOrder(sp.i, sp.j, r / sp.b_scale, gradient ? &dbdr : nullptr);
        dbdr /= sp.b_scale;   // d b(r / s) / dr
        // Below the floor the pair is rigid: the solver has already forced p = 0 there, and
        // clamping keeps kappa (and its derivative) finite if a pair drifts out mid-step.
        const bool clamped = (b_raw <= bmin);
        const double b = clamped ? bmin : b_raw;
        const double pp = sp.p * sp.p;
        // rev-gfnff stage 2 "B2": kappa(b) and dkappa/db come from the one shared function the
        // SQE solve used, so p is stationary for exactly this kappa and the envelope-theorem
        // gradient below is complete. form 0 (kappa0/b, the default) is bit-identical to the
        // original hard-coded expression.
        double dkdb = 0.0;
        const double kap = EEQSolver::sqeKappa(sp.kappa0, b, m_sqe_kappa_form, m_sqe_kappa_exponent,
                                               gradient ? &dkdb : nullptr);
        // rev-gfnff P3 (Sep 23, 2026): the flat excess-electron hardness adds energy only - it
        // does not depend on b, so dkdb above is the whole derivative.
        e_sqe += 0.5 * (kap + sp.kappa_x) * pp;
        if (!gradient || clamped)
            continue;
        const double dEdr = 0.5 * pp * dkdb * dbdr;
        const Eigen::Vector3d g = (dEdr / r) * d;
        m_result_gradient.row(sp.i) += g.transpose();
        m_result_gradient.row(sp.j) -= g.transpose();
    }
    m_result_energy.sqe_hardness += e_sqe;
}

// ============================================================================
// N1 (Nov 2026): dispatch on the virial request outside the loops (the six bonded kernels in the
// rev-gfnff signature acc/list/range, merge Nov 2026); the false instantiation is the
// former kernel, the true one also accumulates the atomic virial (ff_workspace.h, FFVirialComponents).
// ============================================================================
void FFWorkspace::calcBonds(FFAccumulator& acc, const std::vector<Bond>& list, std::pair<int, int> range)
{
    if (m_want_virial)
        calcBondsImpl<true>(acc, list, range);
    else
        calcBondsImpl<false>(acc, list, range);
}
void FFWorkspace::calcAngles(FFAccumulator& acc, const std::vector<Angle>& list, std::pair<int, int> range)
{
    if (m_want_virial)
        calcAnglesImpl<true>(acc, list, range);
    else
        calcAnglesImpl<false>(acc, list, range);
}
void FFWorkspace::calcDihedrals(FFAccumulator& acc, const std::vector<Dihedral>& list, std::pair<int, int> range)
{
    if (m_want_virial)
        calcDihedralsImpl<true>(acc, list, range);
    else
        calcDihedralsImpl<false>(acc, list, range);
}
void FFWorkspace::calcExtraTorsions(FFAccumulator& acc, const std::vector<Dihedral>& list, std::pair<int, int> range)
{
    if (m_want_virial)
        calcExtraTorsionsImpl<true>(acc, list, range);
    else
        calcExtraTorsionsImpl<false>(acc, list, range);
}
void FFWorkspace::calcInversions(FFAccumulator& acc, const std::vector<Inversion>& list, std::pair<int, int> range)
{
    if (m_want_virial)
        calcInversionsImpl<true>(acc, list, range);
    else
        calcInversionsImpl<false>(acc, list, range);
}
void FFWorkspace::calcSTorsions(FFAccumulator& acc, const std::vector<GFNFFSTorsion>& list, std::pair<int, int> range)
{
    if (m_want_virial)
        calcSTorsionsImpl<true>(acc, list, range);
    else
        calcSTorsionsImpl<false>(acc, list, range);
}
void FFWorkspace::calcDispersion(int p)
{
    if (m_dispersion_scale != 1.0) {  // term-scale diagnostic (Nov 2026): the 1.0 path below stays the former code
        calcTermScaled(p, ScaledTerm::Dispersion, m_dispersion_scale, [this, p]() {
            if (m_want_virial)
                calcDispersionImpl<true>(p);
            else
                calcDispersionImpl<false>(p);
        });
        return;
    }
    if (m_want_virial)
        calcDispersionImpl<true>(p);
    else
        calcDispersionImpl<false>(p);
}
void FFWorkspace::calcD4Dispersion(int p)
{
    if (m_d4_is_compact) {   // Dec 2026 (H11): compact pair storage (only GFN-FF with the fused C6 view)
        if (m_dispersion_scale != 1.0) {
            calcTermScaled(p, ScaledTerm::Dispersion, m_dispersion_scale, [this, p]() {
                if (m_want_virial) calcD4DispersionCompactImpl<true>(p);
                else               calcD4DispersionCompactImpl<false>(p);
            });
            return;
        }
        if (m_want_virial) calcD4DispersionCompactImpl<true>(p);
        else               calcD4DispersionCompactImpl<false>(p);
        return;
    }
    if (m_dispersion_scale != 1.0) {  // term-scale diagnostic (Nov 2026): the 1.0 path below stays the former code
        calcTermScaled(p, ScaledTerm::Dispersion, m_dispersion_scale, [this, p]() {
            if (m_want_virial)
                calcD4DispersionImpl<true>(p);
            else
                calcD4DispersionImpl<false>(p);
        });
        return;
    }
    if (m_want_virial)
        calcD4DispersionImpl<true>(p);
    else
        calcD4DispersionImpl<false>(p);
}
void FFWorkspace::calcBondedRepulsion(int p)
{
    if (m_repulsion_scale != 1.0) {  // term-scale diagnostic (Nov 2026): the 1.0 path below stays the former code
        calcTermScaled(p, ScaledTerm::Repulsion, m_repulsion_scale, [this, p]() {
            if (m_want_virial)
                calcBondedRepulsionImpl<true>(p);
            else
                calcBondedRepulsionImpl<false>(p);
        });
        return;
    }
    if (m_want_virial)
        calcBondedRepulsionImpl<true>(p);
    else
        calcBondedRepulsionImpl<false>(p);
}
void FFWorkspace::calcNonbondedRepulsion(int p)
{
    if (m_repulsion_scale != 1.0) {  // term-scale diagnostic (Nov 2026): the 1.0 path below stays the former code
        calcTermScaled(p, ScaledTerm::Repulsion, m_repulsion_scale, [this, p]() {
            if (m_want_virial)
                calcNonbondedRepulsionImpl<true>(p);
            else
                calcNonbondedRepulsionImpl<false>(p);
        });
        return;
    }
    if (m_want_virial)
        calcNonbondedRepulsionImpl<true>(p);
    else
        calcNonbondedRepulsionImpl<false>(p);
}
void FFWorkspace::calcCoulomb(int p)
{
    if (m_coulomb_scale != 1.0) {  // term-scale diagnostic (Nov 2026): the 1.0 path below stays the former code
        calcTermScaled(p, ScaledTerm::Coulomb, m_coulomb_scale, [this, p]() {
            if (m_want_virial)
                m_coul_pair_scale.empty() ? calcCoulombImpl<true, false>(p) : calcCoulombImpl<true, true>(p);
            else
                m_coul_pair_scale.empty() ? calcCoulombImpl<false, false>(p) : calcCoulombImpl<false, true>(p);
        });
        return;
    }
    if (m_want_virial)
        m_coul_pair_scale.empty() ? calcCoulombImpl<true, false>(p) : calcCoulombImpl<true, true>(p);
    else
        m_coul_pair_scale.empty() ? calcCoulombImpl<false, false>(p) : calcCoulombImpl<false, true>(p);
}
// Claude Generated (Nov 29, 2026, GPU parity, docs/REV_GFNFF_GPU.md section 10): coulomb_14_oo_scale on the GPU path.
// The device sums the unscaled pair kernel q_i q_j erf(g r)/r over every pair; the CPU kernel multiplies the listed
// 1,4 O..O pairs by s. The difference is (s - 1) times the pair kernel of the listed pairs, evaluated here with the
// statements of the implicit loop of calcCoulombImpl (charges fixed: the Phase-2 charges minimise the scaled functional,
// they come from the host EEQ solver, which carries the same pairs in its matrix). No cell (refused with C14).
double FFWorkspace::evaluateCoulombPairScaleCorrection(const GeoGradMatrix& geometry_bohr, const Vector& q, bool gradient,
                                                       GeoGradMatrix* grad_out) const
{
    double e = 0.0;
    if (m_coul_pair_scale.empty() || q.size() != m_natoms || m_coul_alp.size() != m_natoms
        || geometry_bohr.rows() != m_natoms)
        return 0.0;
    const double sqrt_pi = 1.772453850905516;
    for (const auto& [key, s] : m_coul_pair_scale) {
        const int i = static_cast<int>(key / m_natoms);
        const int j = static_cast<int>(key % m_natoms);
        const double qi = q(i), qj = q(j);
        const double alp_i = m_coul_alp(i), alp_j = m_coul_alp(j);
        if (std::isnan(qi) || std::isnan(qj) || alp_i <= 0.0 || alp_j <= 0.0) continue;
        const double f = s - 1.0;
        const Eigen::Vector3d rij_vec = geometry_bohr.row(i).transpose() - geometry_bohr.row(j).transpose();
        const double r2 = rij_vec.squaredNorm();
        const double alp_sum = alp_i + alp_j;
        const double rij = std::sqrt(r2);
        if (rij > m_coulomb_implicit_rcut || rij < 1e-10) continue;
        double erf_term = 1.0, derf_dr = 0.0;
        if (!(m_farfield_shortcut && r2 >= COULOMB_FARFIELD_X2 * alp_sum)) {
            const double gamma_ij = 1.0 / std::sqrt(alp_sum);
            const double gamma_r = gamma_ij * rij;
            erf_term = curcuma_erf(gamma_r);
            derf_dr = gamma_ij * std::exp(-gamma_r * gamma_r) * (2.0 / sqrt_pi);
        }
        e += f * qi * qj * erf_term / rij;
        if (gradient && grad_out) {
            const double dEdr_pair = f * qi * qj * (derf_dr / rij - erf_term / (rij * rij));
            const Eigen::Vector3d g = dEdr_pair * rij_vec / rij;
            grad_out->row(i) += g.transpose();
            grad_out->row(j) -= g.transpose();
        }
    }
    return e;
}

void FFWorkspace::calcCoulombEwald(int p)
{
    if (m_coulomb_scale != 1.0) {  // term-scale diagnostic (Nov 2026): the 1.0 path below stays the former code
        calcTermScaled(p, ScaledTerm::Coulomb, m_coulomb_scale, [this, p]() {
            if (m_want_virial)
                calcCoulombEwaldImpl<true>(p);
            else
                calcCoulombEwaldImpl<false>(p);
        });
        return;
    }
    if (m_want_virial)
        calcCoulombEwaldImpl<true>(p);
    else
        calcCoulombEwaldImpl<false>(p);
}
// hb_cooperativity (Claude Generated, Nov 2026): the smooth counts behind S_t = n_acc(A) + n_don(B). One entry per
// donor-bonded triple (cases 2-4) of the list: w(r_HB) in the HB-CN form of computeHBCoordinationNumbers (kn = 27.5,
// r_cov = 1.78 * 4/3 (r_D3(H) + r_D3(B)), minimum image with a cell), its derivative and the pair vector; indexed by
// acceptor atom (what the atom accepts) and by donor atom (what the atom donates). Entries with w = 0 (r > 1.22 r_cov)
// are kept in the lists but skipped by the kernel. Runs once per evaluation on the main thread (reads m_hbonds,
// which the HB/XB refresh may have replaced), before the partitions.
void FFWorkspace::computeHBCooperativityCounts()
{
    const int nat = static_cast<int>(m_atom_types.size());
    m_hb_coop_entries.clear();
    m_hb_coop_acc_off.assign(nat + 1, 0);
    m_hb_coop_don_off.assign(nat + 1, 0);
    static const std::vector<double>& rcov_base = GFNFFParameters::covalent_rad_d3;
    constexpr double rcov_43 = 4.0 / 3.0;
    constexpr double kn = 27.5;
    constexpr double rcov_scal = 1.78;
    constexpr double inv_sqrt_pi = 0.5641895835477563;
    for (const auto& hb : m_hbonds) {
        if (hb.case_type < 2)
            continue;
        HBCoopEntry e;
        e.A = hb.i; e.H = hb.j; e.B = hb.k;
        double dx = m_geometry(hb.j, 0) - m_geometry(hb.k, 0);
        double dy = m_geometry(hb.j, 1) - m_geometry(hb.k, 1);
        double dz = m_geometry(hb.j, 2) - m_geometry(hb.k, 2);
        if (m_cell_bohr.active)
            wsMinimumImage(m_cell_bohr, dx, dy, dz);
        e.d_HB = Eigen::Vector3d(dx, dy, dz);
        const double r = e.d_HB.norm();
        const double rcovij = rcov_scal * rcov_43 * (rcov_base[m_atom_types[hb.j] - 1] + rcov_base[m_atom_types[hb.k] - 1]);
        const double arg = -kn * (r - rcovij) / rcovij;
        e.w = 0.5 * (1.0 + curcuma_erf(arg));
        const double dw_dr = (e.w == 0.0) ? 0.0 : inv_sqrt_pi * (-kn / rcovij) * std::exp(-arg * arg);
        e.dw_dH = (dw_dr / r) * e.d_HB;
        m_hb_coop_entries.push_back(e);
        ++m_hb_coop_acc_off[hb.k + 1];
        ++m_hb_coop_don_off[hb.i + 1];
    }
    for (int a = 0; a < nat; ++a) {
        m_hb_coop_acc_off[a + 1] += m_hb_coop_acc_off[a];
        m_hb_coop_don_off[a + 1] += m_hb_coop_don_off[a];
    }
    const int n = static_cast<int>(m_hb_coop_entries.size());
    m_hb_coop_acc_list.assign(n, 0);
    m_hb_coop_don_list.assign(n, 0);
    std::vector<int> fa(m_hb_coop_acc_off.begin(), m_hb_coop_acc_off.end() - 1);
    std::vector<int> fd(m_hb_coop_don_off.begin(), m_hb_coop_don_off.end() - 1);
    for (int t = 0; t < n; ++t) {
        m_hb_coop_acc_list[fa[m_hb_coop_entries[t].B]++] = t;
        m_hb_coop_don_list[fd[m_hb_coop_entries[t].A]++] = t;
    }
}

template <bool VIRIAL>
void FFWorkspace::calcHydrogenBondsDispatch(int p)
{
    // Merge M6 (Dec 23, 2026): devel's SKEW parameter (triclinic stage 1, skewed engine cell) joins revgfnff's COOP
    // parameter; SKEW false, COOP false is the former kernel. hb_cooperativity with a skewed cell is refused at set-up
    // (GFNFF::initializeForceField), so the <*, true, true> instantiation is compiled but not reached.
    const bool skew = m_cell_bohr.active && !m_cell_bohr.ortho;
    if (hbCooperativityActive()) {  // hb_cooperativity (Nov 2026): c = a = 0 runs the former kernel instantiation
        if (skew)
            calcHydrogenBondsImpl<VIRIAL, true, true>(p);
        else
            calcHydrogenBondsImpl<VIRIAL, true, false>(p);
    } else if (skew) {
        calcHydrogenBondsImpl<VIRIAL, false, true>(p);
    } else {
        calcHydrogenBondsImpl<VIRIAL, false, false>(p);
    }
}

void FFWorkspace::calcHydrogenBonds(int p)
{
    if (m_hbs_active) {  // scoped factors (Dec 2026): the kernel runs once per class range of this partition
        const auto full = m_partitions[p].hbonds;
        int start = 0;
        for (int g = 0; g < 3; ++g) {
            const int lo = std::max(full.first, start), hi = std::min(full.second, m_hbs_end[g]);
            start = m_hbs_end[g];
            if (lo >= hi) continue;
            m_partitions[p].hbonds = { lo, hi };
            calcHydrogenBondsScaledBy(p, m_hb_scale * m_hbs_f[g]);
        }
        m_partitions[p].hbonds = full;
        return;
    }
    if (m_hb_scale != 1.0) {  // hb_scale diagnostic (Nov 2026): the 1.0 path below stays the former code
        calcHydrogenBondsScaled(p);
        return;
    }
    // Dec 2026 (triclinic stage 1): the skewed-cell instantiation is chosen in calcHydrogenBondsDispatch (merge M6)
    if (m_want_virial)
        calcHydrogenBondsDispatch<true>(p);
    else
        calcHydrogenBondsDispatch<false>(p);
}

// hb_scale (Claude Generated, Nov 2026): diagnostic factor s on the hydrogen-bond term, not part of the
// reference (gfnff_engrad.F90 has no such factor). The unchanged kernel runs first; then everything it added
// to this partition's accumulator is multiplied by s: E_HB and its per-case split, the gradient rows (also the
// grad_hb component), the HB virial component and the recorded per-triple energies. E_HB is linear in the
// prefactor, so this is exactly the energy s * E_HB with its consistent gradient and virial. Not touched: the HB
// detection (same triples, pair-energy filter on the unscaled E_HB), the HB-CN modulation of the X-H bond
// strength (calcBonds, bond energy and its CN chain rule), the halogen bonds, the counts.
void FFWorkspace::calcHydrogenBondsScaled(int p) { calcHydrogenBondsScaledBy(p, m_hb_scale); }

void FFWorkspace::calcHydrogenBondsScaledBy(int p, double s)
{
    auto& acc = m_accumulators[p];
    const FFEnergyComponents e0 = acc.energy;
    const bool grad = m_do_gradient;
    GeoGradMatrix g0, ghb0;
    if (grad) {
        g0 = acc.gradient;
        if (acc.has_components)
            ghb0 = acc.grad_hb;
    }
    const Eigen::Matrix3d xi0 = acc.virial.hbond;

    if (m_want_virial)
        calcHydrogenBondsDispatch<true>(p);
    else
        calcHydrogenBondsDispatch<false>(p);

    acc.energy.hbond = e0.hbond + s * (acc.energy.hbond - e0.hbond);
    acc.energy.hbond_coop = e0.hbond_coop + s * (acc.energy.hbond_coop - e0.hbond_coop);  // hb_cooperativity part
    acc.energy.hbond_case1 = e0.hbond_case1 + s * (acc.energy.hbond_case1 - e0.hbond_case1);
    acc.energy.hbond_case2 = e0.hbond_case2 + s * (acc.energy.hbond_case2 - e0.hbond_case2);
    acc.energy.hbond_case3 = e0.hbond_case3 + s * (acc.energy.hbond_case3 - e0.hbond_case3);
    acc.energy.hbond_case4 = e0.hbond_case4 + s * (acc.energy.hbond_case4 - e0.hbond_case4);
    if (grad) {
        acc.gradient = g0 + s * (acc.gradient - g0);
        if (acc.has_components)
            acc.grad_hb = ghb0 + s * (acc.grad_hb - ghb0);
    }
    if (m_want_virial)
        acc.virial.hbond = xi0 + s * (acc.virial.hbond - xi0);
    auto [begin, end] = m_partitions[p].hbonds;
    if (m_record_hb_energies)
        for (int idx = begin; idx < end && idx < static_cast<int>(m_hb_triple_energy.size()); ++idx)
            m_hb_triple_energy[idx] *= s;
}
// HB-X (Claude Generated, Nov 2026): crossing estimator of the HB/XB search radii, a pass of its own after the HB/XB
// kernels of the partition. The kernels are not touched: code added inside them (even when switched off at run time)
// changed the floating-point contraction of their VIRIAL instantiation and the last bits of the NPT pressure. The HB
// energies come from the per-triple record of calcHydrogenBondsImpl (switched on with the estimator, scaled by
// hb_scale); the frame is the kernel's (A and B as the images next to H). Derivation at crossingShellAdd().
void FFWorkspace::calcHBCrossing(int p)
{
    if (!m_want_virial || !m_hb_cross_on || !m_do_gradient)
        return;
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].hbonds;
    if (begin == end || static_cast<int>(m_hb_triple_energy.size()) < end)
        return;
    const bool pbc = m_cell_bohr.active;
    auto imageNear = [&](int atom, const Eigen::Vector3d& ref) -> Eigen::Vector3d {
        Eigen::Vector3d x = m_geometry.row(atom).transpose();
        if (!pbc)
            return x;
        double d0 = x(0) - ref(0), d1 = x(1) - ref(1), d2 = x(2) - ref(2);
        wsMinimumImage(m_cell_bohr, d0, d1, d2);
        return Eigen::Vector3d(ref(0) + d0, ref(1) + d1, ref(2) + d2);
    };
    for (int idx = begin; idx < end; ++idx) {
        const auto& hb = m_hbonds[idx];
        const double E = m_hb_triple_energy[idx];
        if (E == 0.0)
            continue;
        const Eigen::Vector3d pos_H = m_geometry.row(hb.j).transpose();
        const Eigen::Vector3d pos_A = imageNear(hb.i, pos_H);
        const Eigen::Vector3d pos_B = imageNear(hb.k, pos_H);
        const Eigen::Vector3d dv[3] = { pos_B - pos_A, pos_H - pos_A, pos_B - pos_H };
        const double rab2 = dv[0].squaredNorm();
        const double h1 = rab2 / m_hb_cross_thr1;
        const double h2 = (hb.case_type == 1) ? (rab2 + dv[1].squaredNorm() + dv[2].squaredNorm()) / m_hb_cross_thr2 : 0.0;
        if (h2 > h1)
            crossingShellAdd(acc.virial.hb_crossing, E, h2, m_hb_cross_h0, dv, 3);
        else
            crossingShellAdd(acc.virial.hb_crossing, E, h1, m_hb_cross_h0, dv, 1);
    }
}

// HB-X: the XB counterpart. The XB kernel keeps no per-triple record, so E_XB is re-evaluated here with the energy
// statements of calcHalogenBondsImpl (same helpers, same order; frame on X). Criterion h = max(r_AB^2/hbthr2,
// r_XB^2/r_cut^2).
void FFWorkspace::calcXBCrossing(int p)
{
    if (!m_want_virial || !m_hb_cross_on || !m_do_gradient)
        return;
    using namespace GFNFFParameters;
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].xbonds;
    const bool pbc = m_cell_bohr.active;
    for (int idx = begin; idx < end; ++idx) {
        const auto& xb = m_xbonds[idx];
        Eigen::Vector3d pos_A = m_geometry.row(xb.i).transpose();
        Eigen::Vector3d pos_X = m_geometry.row(xb.j).transpose();
        Eigen::Vector3d pos_B = m_geometry.row(xb.k).transpose();
        if (pbc) {
            for (Eigen::Vector3d* q : { &pos_A, &pos_B }) {
                double d0 = (*q)(0) - pos_X(0), d1 = (*q)(1) - pos_X(1), d2 = (*q)(2) - pos_X(2);
                wsMinimumImage(m_cell_bohr, d0, d1, d2);
                *q = Eigen::Vector3d(pos_X(0) + d0, pos_X(1) + d1, pos_X(2) + d2);
            }
        }
        const Eigen::Vector3d dv[2] = { pos_B - pos_A, pos_B - pos_X };
        const double r_AX = (pos_X - pos_A).norm();
        const double r_XB = dv[1].norm();
        const double r_AB = dv[0].norm();
        if (r_XB > xb.r_cut)
            continue;
        const int elem_A = m_atom_types[xb.i];
        const int elem_B = m_atom_types[xb.k];
        const double r_vdw_AB = covalent_radii[elem_A - 1] + covalent_radii[elem_B - 1];
        const double damp_short = ws_damping_short_range(r_XB, r_vdw_AB, XB_SCUT, HB_ALP);
        const double damp_long = ws_damping_long_range(r_XB, HB_LONGCUT_XB, HB_ALP);
        const double expo_outl = XB_BACUT * ((r_AX + r_XB) / r_AB - 1.0);
        if (expo_outl > 15.0)
            continue;
        const double damp_outl = 2.0 / (1.0 + std::exp(expo_outl));
        const double Q_X = ws_charge_scaling(xb.q_X, XB_ST, XB_SF);
        const double Q_B = ws_charge_scaling(-xb.q_B, XB_ST, XB_SF);
        const double E = -(damp_short * damp_long * damp_outl / (r_XB * r_XB * r_XB)) * Q_B * xb.acidity_X * Q_X;
        const double h1 = dv[0].squaredNorm() / m_xb_cross_thr2;
        const double h2 = r_XB * r_XB / (xb.r_cut * xb.r_cut);
        if (h2 > h1)
            crossingShellAdd(acc.virial.xb_crossing, E, h2, m_hb_cross_h0, dv + 1, 1);
        else
            crossingShellAdd(acc.virial.xb_crossing, E, h1, m_hb_cross_h0, dv, 1);
    }
}

// term-scale switches (Claude Generated, Nov 2026): diagnostic factors repulsion_scale, dispersion_scale and
// coulomb_scale, not part of the reference. Same scheme as calcHydrogenBondsScaled: the unchanged kernel runs, then
// everything it added to this partition's accumulator for its term is multiplied by s (energy fields, gradient
// rows, the per-term gradient component, the dE/dCN of the dispersion kernels, the term's virial component; for the
// Coulomb kernels also the Ewald real/reciprocal split and the pair potentials dE/dq). Every term is linear in its
// prefactor, so this is exactly s * E_term with its consistent gradient and virial. The parts outside the kernels
// are scaled where they are formed: the D4 tail in setDispersionTail(), the Coulomb self term, the Ewald
// self/background terms and TERM 1b in postProcess().
void FFWorkspace::calcTermScaled(int p, ScaledTerm term, double s, const std::function<void()>& kernel)
{
    auto& acc = m_accumulators[p];
    const FFEnergyComponents e0 = acc.energy;
    const bool grad = m_do_gradient;
    GeoGradMatrix* comp = nullptr;
    Eigen::Matrix3d* xi = nullptr;
    switch (term) {
    case ScaledTerm::Repulsion:
        comp = &acc.grad_repulsion;
        xi = &acc.virial.repulsion;
        break;
    case ScaledTerm::Dispersion:
        comp = &acc.grad_dispersion;
        xi = &acc.virial.dispersion;
        break;
    case ScaledTerm::Coulomb:
        comp = &acc.grad_coulomb;
        xi = &acc.virial.coulomb;
        break;
    }
    GeoGradMatrix g0, gc0;
    Vector dcn0, pot0;
    if (grad) {
        g0 = acc.gradient;
        if (acc.has_components)
            gc0 = *comp;
        if (term == ScaledTerm::Dispersion)
            dcn0 = acc.dEdcn;
    }
    const Eigen::Matrix3d xi0 = *xi;
    const double er0 = acc.ewald_real, ek0 = acc.ewald_recip;
    const bool pot = term == ScaledTerm::Coulomb && acc.coulomb_potentials.size() == m_natoms;
    if (pot)
        pot0 = acc.coulomb_potentials;

    kernel();

    auto sc = [s](double& x, double x0) { x = x0 + s * (x - x0); };
    switch (term) {
    case ScaledTerm::Repulsion:
        sc(acc.energy.bonded_rep, e0.bonded_rep);
        sc(acc.energy.nonbonded_rep, e0.nonbonded_rep);
        break;
    case ScaledTerm::Dispersion:
        sc(acc.energy.dispersion, e0.dispersion);
        break;
    case ScaledTerm::Coulomb:
        sc(acc.energy.coulomb, e0.coulomb);
        sc(acc.ewald_real, er0);
        sc(acc.ewald_recip, ek0);
        if (pot)
            acc.coulomb_potentials = pot0 + s * (acc.coulomb_potentials - pot0);
        break;
    }
    if (grad) {
        acc.gradient = g0 + s * (acc.gradient - g0);
        if (acc.has_components)
            *comp = gc0 + s * (*comp - gc0);
        if (term == ScaledTerm::Dispersion)
            acc.dEdcn = dcn0 + s * (acc.dEdcn - dcn0);
    }
    if (m_want_virial)
        *xi = xi0 + s * (*xi - xi0);
}

void FFWorkspace::calcHalogenBonds(int p)
{
    if (m_cell_bohr.active && !m_cell_bohr.ortho) {  // Dec 2026 (triclinic stage 1)
        if (m_want_virial)
            calcHalogenBondsImpl<true, true>(p);
        else
            calcHalogenBondsImpl<false, true>(p);
        return;
    }
    if (m_want_virial)
        calcHalogenBondsImpl<true>(p);
    else
        calcHalogenBondsImpl<false>(p);
}
void FFWorkspace::calcATMGradient(int p)
{
    if (m_want_virial)
        calcATMGradientImpl<true>(p);
    else
        calcATMGradientImpl<false>(p);
}
void FFWorkspace::calcBATM(int p)
{
    if (m_want_virial)
        calcBATMImpl<true>(p);
    else
        calcBATMImpl<false>(p);
}

// ============================================================================
// Adjacent-H-bond cooperativity term (Claude Generated, Nov 2026, rev-gfnff)
// docs/REV_GFNFF_HB_COOPERATIVITY.md. An own energy component (FFEnergyComponents::hbcoop), the HB term stays the
// reference. For every pair of donor-bonded triples t = A-H...B (cases 2-4 of m_hbonds) that share a molecule M:
//   motif 0 seq: M = B_t = A_t'  (M accepts t, donates t'; chain),   H1 = H_t (incoming), H2 = H_t' (own)
//   motif 1 dd : M = A_t = A_t'  (M donates both),                   H1 = H_t, H2 = H_t' (own, own)
//   motif 2 aa : M = B_t = B_t'  (M accepts both),                   H1 = H_t, H2 = H_t' (incoming, incoming)
//   E = k_motif * F_t F_t' * (L_t L_t')^m * G(theta),   F = w exp(-beta (r_HB - r0))  [radial factor, r0 = 1.9 A]
//   w(r_HB) = 1/2 (1 + erf(-kn (r - r_cov)/r_cov)), kn = 27.5, r_cov = 1.78 * 4/3 (r_D3(H) + r_D3(B))   [HB-CN form]
//   L = (1 - cos(A-H...B))/2                                                                           [1 = linear]
//   G = exp(-kappa (cos theta - cos0)^2), theta = angle H1-M-H2 (seq, aa); G = 1 for dd
// Positions in a frame anchored on M (minimum image with a cell), so all vectors are consistent and the gradient
// rows and signs are the same as without a cell; the virial is the row contraction of the term (VirialTermRows).
// ============================================================================
void FFWorkspace::buildHBCoopPairs()
{
    m_hbcoop_pairs.clear();
    const int nat = static_cast<int>(m_atom_types.size());
    static const std::vector<double>& rcov_base = GFNFFParameters::covalent_rad_d3;
    constexpr double rcov_43 = 4.0 / 3.0;
    constexpr double rcov_scal = 1.78;
    // Claude Generated (Nov 15, 2026, CPU thread scaling): the filter over the whole H-bond list (all cases; ~1 ms per
    // call at 1296 waters, serial before every partition dispatch) runs in contiguous blocks of m_hbonds on the pool;
    // each block keeps the former loop body and the block lists are concatenated in order, i.e. the former list.
    const int nhb = static_cast<int>(m_hbonds.size());
    const int T = (m_pool && m_num_threads > 1) ? std::max(1, std::min(m_num_threads, nhb / 2048)) : 1;
    m_hbcoop_tr_part.resize(T);
    auto lo = [nhb, T](int t) { return static_cast<int>(static_cast<long long>(nhb) * t / T); };
    auto block = [&](int t) {
        std::vector<HBCoopTriple> out;  // on the worker's stack while it grows (no false sharing of the headers)
        out.swap(m_hbcoop_tr_part[t]);
        out.clear();
        for (int ihb = lo(t); ihb < lo(t + 1); ++ihb) {
            const auto& hb = m_hbonds[ihb];
            if (hb.case_type < 2)
                continue;
            double dx = m_geometry(hb.j, 0) - m_geometry(hb.k, 0);
            double dy = m_geometry(hb.j, 1) - m_geometry(hb.k, 1);
            double dz = m_geometry(hb.j, 2) - m_geometry(hb.k, 2);
            if (m_cell_bohr.active)
                wsMinimumImage(m_cell_bohr, dx, dy, dz);
            const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
            const double rcovij = rcov_scal * rcov_43 * (rcov_base[m_atom_types[hb.j] - 1] + rcov_base[m_atom_types[hb.k] - 1]);
            if (r > 1.25 * rcovij)  // w(r) is exactly 0 beyond 1.22 r_cov (erf(-6) == -1 in double)
                continue;
            // strength weighting (Claude Generated, Nov 10, 2026): acidity_A basicity_B q_A q_B global_scale of this triple with the
            // RAW topology charges, relative to the water value (the HB kernel's saturated charge scaling Q = e^{15q}/(e^{15q}+1)
            // is 0.998 to 1.000 for every O, so it cannot distinguish alcohol (q -0.42) or ether (-0.33) from water (-0.57) O;
            // the raw product does: s = 0.55 resp. 0.43 per bond). Negative products (a positive acceptor charge) give s = 0.
            double s = 1.0;
            if (m_hbcoop.strength_power != 0.0) {
                using namespace GFNFFParameters;
                const double gs = (hb.case_type == 3) ? XHACI_COH : XHACI_GLOBABH;
                // capped at 1: a bond is never more cooperative than the water bond the term was fitted to (an OH- acceptor
                // with q about -0.9 would otherwise get s = 2 to 3 per bond, i.e. 4 to 9 times the water pair energy)
                s = std::clamp(hb.acidity_A * hb.basicity_B * hb.q_A * hb.q_B * gs / m_hbcoop.strength_ref, 0.0, 1.0);
            }
            // charged double donor (Claude Generated, Nov 12, 2026): formal charge of the donor's fragment (H3O+, NH4+ +1,
            // water 0); only read with k_dd_q != 0
            const double qM = (m_hbcoop.k_dd_q != 0.0) ? hb.q_frag_A : 0.0;
            out.push_back({ hb.i, hb.j, hb.k, static_cast<int>(&hb - &m_hbonds[0]), s, qM });
        }
        m_hbcoop_tr_part[t].swap(out);
    };
    if (T == 1) {
        block(0);
    } else {
        std::vector<std::future<void>> futures;
        futures.reserve(T - 1);
        for (int t = 1; t < T; ++t)
            futures.push_back(m_pool->enqueue([&block, t]() { block(t); }));
        block(0);
        for (auto& f : futures) f.get();
    }
    m_hbcoop_tr.clear();
    for (int t = 0; t < T; ++t)
        m_hbcoop_tr.insert(m_hbcoop_tr.end(), m_hbcoop_tr_part[t].begin(), m_hbcoop_tr_part[t].end());
    const int n = static_cast<int>(m_hbcoop_tr.size());
    if (n < 2)
        return;
    std::vector<std::vector<int>> acc(nat), don(nat);
    for (int t = 0; t < n; ++t) {
        acc[m_hbcoop_tr[t].B].push_back(t);
        don[m_hbcoop_tr[t].A].push_back(t);
    }
    for (int M = 0; M < nat; ++M) {
        for (int t : acc[M])
            for (int u : don[M])
                if (m_hbcoop_tr[u].B != m_hbcoop_tr[t].A)  // three distinct molecules in a chain
                    m_hbcoop_pairs.push_back({ 0, t, u, M });
        for (std::size_t a = 0; a < don[M].size(); ++a)
            for (std::size_t b = a + 1; b < don[M].size(); ++b)
                m_hbcoop_pairs.push_back({ 1, don[M][a], don[M][b], M });
        for (std::size_t a = 0; a < acc[M].size(); ++a)
            for (std::size_t b = a + 1; b < acc[M].size(); ++b)
                m_hbcoop_pairs.push_back({ 2, acc[M][a], acc[M][b], M });
    }
}

void FFWorkspace::calcHBCoop(int p)
{
    if (m_want_virial)
        calcHBCoopImpl<true>(p);
    else
        calcHBCoopImpl<false>(p);
}

template <bool VIRIAL>
void FFWorkspace::calcHBCoopImpl(int p)
{
    auto& acc = m_accumulators[p];
    const int T = m_num_parts;   // M7 (Dec 25, 2026): partition p of m_num_parts (devel: several per thread from 4000 atoms)
    const int np = static_cast<int>(m_hbcoop_pairs.size());
    const int begin = static_cast<int>(static_cast<long long>(np) * p / T);
    const int end = static_cast<int>(static_cast<long long>(np) * (p + 1) / T);
    if (begin == end)
        return;
    Matrix grad_before;
    if (acc.has_components && m_do_gradient)
        grad_before = acc.gradient;
    static const std::vector<double>& rcov_base = GFNFFParameters::covalent_rad_d3;
    constexpr double rcov_43 = 4.0 / 3.0;
    constexpr double kn = 27.5;
    constexpr double rcov_scal = 1.78;
    constexpr double inv_sqrt_pi = 0.5641895835477563;
    const bool pbc = m_cell_bohr.active;
    const HBCoopParams& hp = m_hbcoop;
    const int m = hp.lin_power;
    auto imageNear = [&](int atom, const Eigen::Vector3d& ref) -> Eigen::Vector3d {
        Eigen::Vector3d x = m_geometry.row(atom).transpose();
        if (!pbc)
            return x;
        double d0 = x(0) - ref(0), d1 = x(1) - ref(1), d2 = x(2) - ref(2);
        wsMinimumImage(m_cell_bohr, d0, d1, d2);
        return Eigen::Vector3d(ref(0) + d0, ref(1) + d1, ref(2) + d2);
    };
    // one H bond of the pair: w(r_HB) and L(phi) with their derivatives on A, H, B
    struct Bond {
        int A, H, B;
        Eigen::Vector3d xA, xH, xB;
        double w, L;
        Eigen::Vector3d dw_H, dw_B;          // dw/dx (dw/dx_A = 0)
        Eigen::Vector3d dL_A, dL_H, dL_B;    // dL/dx
    };
    auto evalBond = [&](const HBCoopTriple& t, const Eigen::Vector3d& ref, Bond& b) {
        b.A = t.A; b.H = t.H; b.B = t.B;
        b.xA = imageNear(t.A, ref); b.xH = imageNear(t.H, ref); b.xB = imageNear(t.B, ref);
        const Eigen::Vector3d dHB = b.xH - b.xB;
        const double r = dHB.norm();
        const double rcovij = rcov_scal * rcov_43 * (rcov_base[m_atom_types[t.H] - 1] + rcov_base[m_atom_types[t.B] - 1]);
        const double arg = -kn * (r - rcovij) / rcovij;
        const double w = 0.5 * (1.0 + curcuma_erf(arg));
        const double ex = std::exp(-hp.beta * (r - hp.r0));  // radial factor
        b.w = w * ex;                                         // F = w exp(-beta (r - r0)) and its derivative
        const double dw_dr = (w == 0.0) ? 0.0 : (inv_sqrt_pi * (-kn / rcovij) * std::exp(-arg * arg) - hp.beta * w) * ex;
        b.dw_H = (dw_dr / r) * dHB;
        b.dw_B = -b.dw_H;
        const Eigen::Vector3d v1 = b.xA - b.xH, v2 = b.xB - b.xH;
        const double n1 = v1.norm(), n2 = v2.norm();
        const double c = v1.dot(v2) / (n1 * n2);
        b.L = 0.5 * (1.0 - c);
        const Eigen::Vector3d dc_A = v2 / (n1 * n2) - (c / (n1 * n1)) * v1;
        const Eigen::Vector3d dc_B = v1 / (n1 * n2) - (c / (n2 * n2)) * v2;
        b.dL_A = -0.5 * dc_A;
        b.dL_B = -0.5 * dc_B;
        b.dL_H = -(b.dL_A + b.dL_B);
    };
    typename VirialRowsOf<VIRIAL>::type rows;
    Bond b1, b2;
    for (int idx = begin; idx < end; ++idx) {
        const HBCoopPair& pr = m_hbcoop_pairs[idx];
        const Eigen::Vector3d xM = m_geometry.row(pr.M).transpose();
        evalBond(m_hbcoop_tr[pr.t1], xM, b1);
        evalBond(m_hbcoop_tr[pr.t2], xM, b2);
        if (b1.w == 0.0 || b2.w == 0.0)
            continue;
        double k = (pr.motif == 0) ? hp.k_seq : (pr.motif == 1) ? hp.k_dd : hp.k_aa;
        // charged double donor (Claude Generated, Nov 12, 2026, opt-in k_dd_q): k_dd (s s')^p + k_dd_q Q_M Q_M, Q_M the
        // formal charge of the donor molecule M of both bonds (0 for water and every neutral donor: k_dd exactly)
        const bool dd_q = (pr.motif == 1 && hp.k_dd_q != 0.0);
        if (k == 0.0 && !dd_q)
            continue;
        if (hp.strength_power != 0.0) {  // strength weighting: k times (s_t s_t')^p, a constant per pair (no extra gradient)
            const double ss = m_hbcoop_tr[pr.t1].s * m_hbcoop_tr[pr.t2].s;
            k *= (hp.strength_power == 1.0) ? ss : std::pow(ss, hp.strength_power);
        }
        if (dd_q)
            k += hp.k_dd_q * m_hbcoop_tr[pr.t1].qM * m_hbcoop_tr[pr.t2].qM;  // constant per pair: the gradient below carries k
        // angle factor at M between the two hydrogens of the pair (seq, aa); 1 for dd
        double G = 1.0, dG_dc = 0.0, cth = 0.0;
        Eigen::Vector3d u1 = Eigen::Vector3d::Zero(), u2 = Eigen::Vector3d::Zero();
        double nu1 = 1.0, nu2 = 1.0;
        if (pr.motif != 1 && hp.kappa != 0.0) {
            u1 = b1.xH - xM; u2 = b2.xH - xM;
            nu1 = u1.norm(); nu2 = u2.norm();
            cth = u1.dot(u2) / (nu1 * nu2);
            const double d = cth - hp.cos0;
            G = std::exp(-hp.kappa * d * d);
            dG_dc = -2.0 * hp.kappa * d * G;
        }
        // linearity factor P = (L1 L2)^m
        double P = 1.0, dP_dL1 = 0.0, dP_dL2 = 0.0;
        if (m > 0) {
            const double LL = b1.L * b2.L;
            double LLm1 = 1.0;
            for (int q = 1; q < m; ++q)
                LLm1 *= LL;
            P = LLm1 * LL;
            dP_dL1 = m * LLm1 * b2.L;
            dP_dL2 = m * LLm1 * b1.L;
        }
        const double ww = b1.w * b2.w;
        const double E = k * ww * P * G;
        acc.energy.hbcoop += E;
        static const bool coop_dump = curcuma::gfnff::devflag("dev_hbcoop_dump");  // diagnostics (Claude Generated, Nov 2026)
        if (coop_dump) {
            const auto& h1 = m_hbonds[m_hbcoop_tr[pr.t1].hb];
            const auto& h2 = m_hbonds[m_hbcoop_tr[pr.t2].hb];
            fmt::print("HBCOOP motif={} M={} t1=({},{},{}) t2=({},{},{}) F1={:.4f} F2={:.4f} L1={:.4f} L2={:.4f} G={:.4f} E={:.8f} s1={:.17g} s2={:.17g} acb1={:.3f},{:.3f} acb2={:.3f},{:.3f} q1={:.3f},{:.3f} q2={:.3f},{:.3f} qH={:.4f},{:.4f} qM={:.3f},{:.3f} k={:.6f}\n",
                pr.motif, pr.M + 1, b1.A + 1, b1.H + 1, b1.B + 1, b2.A + 1, b2.H + 1, b2.B + 1, b1.w, b2.w, b1.L, b2.L, G, E,
                m_hbcoop_tr[pr.t1].s, m_hbcoop_tr[pr.t2].s,
                h1.acidity_A, h1.basicity_B, h2.acidity_A, h2.basicity_B, h1.q_A, h1.q_B, h2.q_A, h2.q_B,
                h1.q_H, h2.q_H, m_hbcoop_tr[pr.t1].qM, m_hbcoop_tr[pr.t2].qM, k * 627.5094740631);
        }
        if (!m_do_gradient)
            continue;
        if constexpr (VIRIAL) {
            rows.begin();
            rows.add(pr.M, xM, acc.gradient);
            for (const Bond* b : { &b1, &b2 }) {
                rows.add(b->A, b->xA, acc.gradient);
                rows.add(b->H, b->xH, acc.gradient);
                rows.add(b->B, b->xB, acc.gradient);
            }
        }
        // dE = k [ dw1 w2 P G + w1 dw2 P G + ww dP G + ww P dG ]
        const double cw1 = k * b2.w * P * G, cw2 = k * b1.w * P * G;
        acc.gradient.row(b1.H) += (cw1 * b1.dw_H).transpose();
        acc.gradient.row(b1.B) += (cw1 * b1.dw_B).transpose();
        acc.gradient.row(b2.H) += (cw2 * b2.dw_H).transpose();
        acc.gradient.row(b2.B) += (cw2 * b2.dw_B).transpose();
        if (m > 0) {
            const double cL1 = k * ww * G * dP_dL1, cL2 = k * ww * G * dP_dL2;
            acc.gradient.row(b1.A) += (cL1 * b1.dL_A).transpose();
            acc.gradient.row(b1.H) += (cL1 * b1.dL_H).transpose();
            acc.gradient.row(b1.B) += (cL1 * b1.dL_B).transpose();
            acc.gradient.row(b2.A) += (cL2 * b2.dL_A).transpose();
            acc.gradient.row(b2.H) += (cL2 * b2.dL_H).transpose();
            acc.gradient.row(b2.B) += (cL2 * b2.dL_B).transpose();
        }
        if (dG_dc != 0.0) {
            const double cG = k * ww * P * dG_dc;
            const Eigen::Vector3d dc_1 = u2 / (nu1 * nu2) - (cth / (nu1 * nu1)) * u1;
            const Eigen::Vector3d dc_2 = u1 / (nu1 * nu2) - (cth / (nu2 * nu2)) * u2;
            acc.gradient.row(b1.H) += (cG * dc_1).transpose();
            acc.gradient.row(b2.H) += (cG * dc_2).transpose();
            acc.gradient.row(pr.M) -= (cG * (dc_1 + dc_2)).transpose();
        }
        if constexpr (VIRIAL)
            rows.finish(acc.gradient, acc.virial.hbcoop);
    }
    if (acc.has_components && m_do_gradient)
        acc.grad_hbcoop += (acc.gradient - grad_before);
}

// ============================================================================
// Charge-assisted hydrogen-bond term for ionic donors / acceptors (Claude Generated, Nov 2026, rev-gfnff, opt-in
// PARAM gfnff.hb_qassist; docs/REV_GFNFF_ANION_HB.md). Own energy component FFEnergyComponents::hbq; the HB kernel,
// its detection and the HB-CN bond modulation are untouched. Per donor-bonded triple A-H...B (cases 2 to 4):
//   E_t = -K_t F(r_HB) L^m,  K_t = k_acc max(0, -q_B - q_acc0) + k_don max(0, q_H - q_don0)  [raw topology charges]
//     (opt-in hb_qassist_kcap: K_t = min(K_t, k_cap); opt-in hb_qassist_bounded: F saturates below r_sat, see below)
//   F = w(r) exp(-alpha (r - r0)),  w = 1/2 (1 + erf(-kn (r - r_cov)/r_cov))  [HB-CN form, exactly 0 beyond 1.22 r_cov]
//   L = (1 - cos(A-H...B))/2
// Triples with K_t = 0 (every neutral water / alcohol / amide bond) are not listed, so neutral systems are untouched.
// Same frame conventions as the cooperativity term (anchored on H, minimum image); gradient analytic, virial by rows.
// ============================================================================
void FFWorkspace::buildHBQAssistTriples()
{
    m_hbq_tr.clear();
    static const std::vector<double>& rcov_base = GFNFFParameters::covalent_rad_d3;
    constexpr double rcov_43 = 4.0 / 3.0;
    constexpr double rcov_scal = 1.78;
    for (const auto& hb : m_hbonds) {
        if (hb.case_type < 2)
            continue;
        const double dqB = std::max(0.0, -hb.q_B - m_hbq.q_acc0);
        const double dqH = std::max(0.0, hb.q_H - m_hbq.q_don0);
        double K = m_hbq.k_acc * dqB + m_hbq.k_don * dqH;
        if (m_hbq.k_cap > 0.0) K = std::min(K, m_hbq.k_cap);  // hb_qassist_kcap (Claude Generated, Nov 19, 2026)
        if (K == 0.0)
            continue;
        double dx = m_geometry(hb.j, 0) - m_geometry(hb.k, 0);
        double dy = m_geometry(hb.j, 1) - m_geometry(hb.k, 1);
        double dz = m_geometry(hb.j, 2) - m_geometry(hb.k, 2);
        if (m_cell_bohr.active)
            wsMinimumImage(m_cell_bohr, dx, dy, dz);
        const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
        const double rcovij = rcov_scal * rcov_43 * (rcov_base[m_atom_types[hb.j] - 1] + rcov_base[m_atom_types[hb.k] - 1]);
        if (r > 1.25 * rcovij)  // w(r) is exactly 0 beyond 1.22 r_cov
            continue;
        m_hbq_tr.push_back({ hb.i, hb.j, hb.k, static_cast<int>(&hb - &m_hbonds[0]), K });
    }
}

// Claude Generated (Nov 17, 2026, revgfnff GPU hybrid M4, docs/REV_GFNFF_GPU.md section 9): the geometry-independent
// part of buildHBCoopPairs and buildHBQAssistTriples for the device kernels. Every donor-bonded triple (cases 2-4) is a
// candidate; the CPU r <= 1.25 r_cov filter is not applied here because a filtered triple has w == 0 exactly, which the
// device kernels test per step (a pair with one w == 0 bond is skipped on the CPU as well).
void FFWorkspace::exportRevHBCandidates(RevHBCandidates& out) const
{
    out = RevHBCandidates();
    for (auto* v : { &out.A, &out.H, &out.B }) v->reserve(m_hbonds.size());
    for (auto* v : { &out.rc, &out.s, &out.qM, &out.K }) v->reserve(m_hbonds.size());
    static const std::vector<double>& rcov_base = GFNFFParameters::covalent_rad_d3;
    constexpr double rcov_43 = 4.0 / 3.0;
    constexpr double rcov_scal = 1.78;
    for (const auto& hb : m_hbonds) {
        if (hb.case_type < 2)
            continue;
        double s = 1.0;   // buildHBCoopPairs, statement for statement
        if (m_hbcoop.strength_power != 0.0) {
            using namespace GFNFFParameters;
            const double gs = (hb.case_type == 3) ? XHACI_COH : XHACI_GLOBABH;
            s = std::clamp(hb.acidity_A * hb.basicity_B * hb.q_A * hb.q_B * gs / m_hbcoop.strength_ref, 0.0, 1.0);
        }
        const double qM = (m_hbcoop.k_dd_q != 0.0) ? hb.q_frag_A : 0.0;
        double K = 0.0;   // buildHBQAssistTriples, statement for statement
        if (m_hbq.enabled) {
            const double dqB = std::max(0.0, -hb.q_B - m_hbq.q_acc0);
            const double dqH = std::max(0.0, hb.q_H - m_hbq.q_don0);
            K = m_hbq.k_acc * dqB + m_hbq.k_don * dqH;
            if (m_hbq.k_cap > 0.0) K = std::min(K, m_hbq.k_cap);  // hb_qassist_kcap (Claude Generated, Nov 19, 2026)
        }
        out.A.push_back(hb.i);
        out.H.push_back(hb.j);
        out.B.push_back(hb.k);
        out.rc.push_back(rcov_scal * rcov_43 * (rcov_base[m_atom_types[hb.j] - 1] + rcov_base[m_atom_types[hb.k] - 1]));
        out.s.push_back(s);
        out.qM.push_back(qM);
        out.K.push_back(K);
    }
}

void FFWorkspace::calcHBQAssist(int p)
{
    if (m_want_virial)
        calcHBQAssistImpl<true>(p);
    else
        calcHBQAssistImpl<false>(p);
}

template <bool VIRIAL>
void FFWorkspace::calcHBQAssistImpl(int p)
{
    auto& acc = m_accumulators[p];
    const int T = m_num_parts;   // M7 (Dec 25, 2026): partition p of m_num_parts (devel: several per thread from 4000 atoms)
    const int nt = static_cast<int>(m_hbq_tr.size());
    const int begin = static_cast<int>(static_cast<long long>(nt) * p / T);
    const int end = static_cast<int>(static_cast<long long>(nt) * (p + 1) / T);
    if (begin == end)
        return;
    Matrix grad_before;
    if (acc.has_components && m_do_gradient)
        grad_before = acc.gradient;
    static const std::vector<double>& rcov_base = GFNFFParameters::covalent_rad_d3;
    constexpr double rcov_43 = 4.0 / 3.0;
    constexpr double kn = 27.5;
    constexpr double rcov_scal = 1.78;
    constexpr double inv_sqrt_pi = 0.5641895835477563;
    const bool pbc = m_cell_bohr.active;
    const HBQAssistParams& qp = m_hbq;
    const int m = qp.lin_power;
    auto imageNear = [&](int atom, const Eigen::Vector3d& ref) -> Eigen::Vector3d {
        Eigen::Vector3d x = m_geometry.row(atom).transpose();
        if (!pbc)
            return x;
        double d0 = x(0) - ref(0), d1 = x(1) - ref(1), d2 = x(2) - ref(2);
        wsMinimumImage(m_cell_bohr, d0, d1, d2);
        return Eigen::Vector3d(ref(0) + d0, ref(1) + d1, ref(2) + d2);
    };
    typename VirialRowsOf<VIRIAL>::type rows;
    static const bool q_dump = curcuma::gfnff::devflag("dev_hbq_dump");  // diagnostics (Claude Generated, Nov 2026)
    for (int idx = begin; idx < end; ++idx) {
        const HBQTriple& t = m_hbq_tr[idx];
        const Eigen::Vector3d xH = m_geometry.row(t.H).transpose();
        const Eigen::Vector3d xA = imageNear(t.A, xH), xB = imageNear(t.B, xH);
        const Eigen::Vector3d dHB = xH - xB;
        const double r = dHB.norm();
        const double rcovij = rcov_scal * rcov_43 * (rcov_base[m_atom_types[t.H] - 1] + rcov_base[m_atom_types[t.B] - 1]);
        const double arg = -kn * (r - rcovij) / rcovij;
        const double w = 0.5 * (1.0 + curcuma_erf(arg));
        if (w == 0.0)
            continue;
        // hb_qassist_bounded (Claude Generated, Nov 2026): below r_sat the exponent -alpha (r - r0) is continued as
        // -alpha (r_sat - r0) + 1 - exp(-alpha (r_sat - r)) (same value and slope at r_sat, C1), so F <= e F(r_sat)
        // instead of exp(alpha r0) at r -> 0. r_sat = 0 or r >= r_sat: the former statements.
        double ex, dF_dr;
        if (qp.r_sat > 0.0 && r < qp.r_sat) {
            const double es = std::exp(-qp.alpha * (qp.r_sat - r));
            ex = std::exp(-qp.alpha * (qp.r_sat - qp.r0) + 1.0 - es);
            dF_dr = (inv_sqrt_pi * (-kn / rcovij) * std::exp(-arg * arg) - qp.alpha * es * w) * ex;
        } else {
            ex = std::exp(-qp.alpha * (r - qp.r0));
            dF_dr = (inv_sqrt_pi * (-kn / rcovij) * std::exp(-arg * arg) - qp.alpha * w) * ex;
        }
        const double F = w * ex;
        // linearity L = (1 - cos(A-H...B))/2 and its derivative
        const Eigen::Vector3d v1 = xA - xH, v2 = xB - xH;
        const double n1 = v1.norm(), n2 = v2.norm();
        const double c = v1.dot(v2) / (n1 * n2);
        const double L = 0.5 * (1.0 - c);
        double P = 1.0, dP_dL = 0.0;
        if (m > 0) {
            double Lm1 = 1.0;
            for (int q = 1; q < m; ++q)
                Lm1 *= L;
            P = Lm1 * L;
            dP_dL = m * Lm1;
        }
        const double E = -t.K * F * P;
        acc.energy.hbq += E;
        if (q_dump)
            fmt::print("HBQ A={} H={} B={} r={:.4f} w={:.4f} F={:.4f} L={:.4f} K={:.4f} E={:.8f}\n", t.A + 1, t.H + 1, t.B + 1,
                r * 0.52917721067, w, F, L, t.K * 627.5094740631, E);
        if (!m_do_gradient)
            continue;
        if constexpr (VIRIAL) {
            rows.begin();
            rows.add(t.A, xA, acc.gradient);
            rows.add(t.H, xH, acc.gradient);
            rows.add(t.B, xB, acc.gradient);
        }
        // dE = -K [ dF P + F dP ]
        const Eigen::Vector3d gF = (-t.K * P * dF_dr / r) * dHB;  // dE/dx_H from F (dE/dx_B = -gF)
        acc.gradient.row(t.H) += gF.transpose();
        acc.gradient.row(t.B) -= gF.transpose();
        if (m > 0) {
            const Eigen::Vector3d dc_A = v2 / (n1 * n2) - (c / (n1 * n1)) * v1;
            const Eigen::Vector3d dc_B = v1 / (n1 * n2) - (c / (n2 * n2)) * v2;
            const double cL = -t.K * F * dP_dL * (-0.5);  // dE/dL * dL/dc, dL/dc = -1/2
            acc.gradient.row(t.A) += (cL * dc_A).transpose();
            acc.gradient.row(t.B) += (cL * dc_B).transpose();
            acc.gradient.row(t.H) -= (cL * (dc_A + dc_B)).transpose();
        }
        if constexpr (VIRIAL)
            rows.finish(acc.gradient, acc.virial.hbq);
    }
    if (acc.has_components && m_do_gradient)
        acc.grad_hbq += (acc.gradient - grad_before);
}

// ============================================================================
// Ion-pair contact term (Claude Generated, Nov 12, 2026, rev-gfnff, opt-in PARAM gfnff.ion_q2_k;
// docs/REV_GFNFF_ANION_HB.md section 8). Own energy component FFEnergyComponents::ionq2. Over every pair of EEQ
// fragments / charge groups (A, B) with formal charges Q_A Q_B < 0 whose atoms are not connected by bonds:
//   E = -k |Q_A Q_B| S(N_AB),   N_AB = sum_{i in A, j in B} g(r_ij),   g = 1/2 (1 + erf(-kn (r - r0_ij)/r0_ij)),
//   r0_ij = rscale (R_i + R_j), R = GFN-FF CN radii;   S(N) = N  or  n0 (1 - exp(-N/n0)) (sat = n0 > 0).
// dE/dx_i = -k |Q_A Q_B| S'(N_AB) g'(r_ij) (x_i - x_j)/r_ij per atom pair; S'(N) needs the complete count of the
// group pair, so N_AB is formed on the main thread (computeIonQ2Counts) before the partitions. Minimum image on
// every atom pair, virial by the pair vector. Atom pairs with arg < -6 (g < 2e-17) are skipped in both passes.
// ============================================================================
void FFWorkspace::buildIonQ2Pairs()
{
    m_ionq2_built = true;
    m_ionq2_pairs.clear();
    m_ionq2_atoms.clear();
    m_ionq2_r0.clear();
    m_ionq2_N.clear();
    const int n = m_natoms;
    if (static_cast<int>(m_ionq2_group.size()) != n || m_ionq2_qgroup.empty())
        return;
    const int ng = static_cast<int>(m_ionq2_qgroup.size());
    // topological fragments (union-find over the bond list): a group pair inside one molecule (zwitterion) is not a contact ion pair
    std::vector<int> parent(n);
    for (int i = 0; i < n; ++i)
        parent[i] = i;
    auto find = [&](int a) {
        while (parent[a] != a) {
            parent[a] = parent[parent[a]];
            a = parent[a];
        }
        return a;
    };
    for (const auto& b : m_bonds) {
        if (b.i < 0 || b.j < 0 || b.i >= n || b.j >= n)
            continue;
        const int ra = find(b.i), rb = find(b.j);
        if (ra != rb)
            parent[ra] = rb;
    }
    std::vector<std::vector<int>> atoms_of(ng);
    for (int i = 0; i < n; ++i) {
        const int g = m_ionq2_group[i];
        if (g >= 0 && g < ng)
            atoms_of[g].push_back(i);
    }
    for (int gA = 0; gA < ng; ++gA) {
        const double qA = m_ionq2_qgroup[gA];
        if (qA == 0.0 || atoms_of[gA].empty())
            continue;
        for (int gB = gA + 1; gB < ng; ++gB) {
            const double qB = m_ionq2_qgroup[gB];
            if (qA * qB >= 0.0 || atoms_of[gB].empty())
                continue;
            const int first = static_cast<int>(m_ionq2_atoms.size());
            for (int i : atoms_of[gA]) {
                const int fi = find(i);
                const double Ri = GFNFFParameters::gfnff_cn_rcov_bohr(m_atom_types[i]);
                for (int j : atoms_of[gB]) {
                    if (find(j) == fi)
                        continue;
                    m_ionq2_atoms.emplace_back(i, j);
                    m_ionq2_r0.push_back(m_ionq2.rscale * (Ri + GFNFFParameters::gfnff_cn_rcov_bohr(m_atom_types[j])));
                }
            }
            const int count = static_cast<int>(m_ionq2_atoms.size()) - first;
            if (count == 0)
                continue;
            m_ionq2_pairs.push_back({ gA, gB, std::abs(qA * qB), first, count });
        }
    }
    m_ionq2_N.assign(m_ionq2_pairs.size(), 0.0);
}

void FFWorkspace::computeIonQ2Counts()
{
    static const bool q_dump = curcuma::gfnff::devflag("dev_ionq2_dump");  // diagnostics (Claude Generated, Nov 2026)
    const bool pbc = m_cell_bohr.active;
    const double kn = m_ionq2.kn;
    for (size_t p = 0; p < m_ionq2_pairs.size(); ++p) {
        const IonQ2Pair& gp = m_ionq2_pairs[p];
        double N = 0.0;
        for (int a = gp.first; a < gp.first + gp.count; ++a) {
            const auto [i, j] = m_ionq2_atoms[a];
            double dx = m_geometry(i, 0) - m_geometry(j, 0);
            double dy = m_geometry(i, 1) - m_geometry(j, 1);
            double dz = m_geometry(i, 2) - m_geometry(j, 2);
            if (pbc)
                wsMinimumImage(m_cell_bohr, dx, dy, dz);
            const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
            const double r0 = m_ionq2_r0[a];
            const double arg = -kn * (r - r0) / r0;
            if (arg < -6.0)
                continue;
            N += 0.5 * (1.0 + curcuma_erf(arg));
        }
        m_ionq2_N[p] = N;
        if (q_dump) {
            const double S = (m_ionq2.sat > 0.0) ? m_ionq2.sat * (1.0 - std::exp(-N / m_ionq2.sat)) : N;
            fmt::print("IONQ2 groups {} {} |QaQb|={:.3f} natompairs={} N={:.6f} S={:.6f} E={:.8f} kcal/mol\n", gp.gA + 1, gp.gB + 1, gp.wq,
                gp.count, N, S, -m_ionq2.k * gp.wq * S * 627.5094740631);
        }
    }
}

void FFWorkspace::calcIonQ2(int p)
{
    if (m_want_virial)
        calcIonQ2Impl<true>(p);
    else
        calcIonQ2Impl<false>(p);
}

template <bool VIRIAL>
void FFWorkspace::calcIonQ2Impl(int p)
{
    auto& acc = m_accumulators[p];
    const int T = m_num_parts;   // M7 (Dec 25, 2026): partition p of m_num_parts (devel: several per thread from 4000 atoms)
    const int np = static_cast<int>(m_ionq2_pairs.size());
    // partition over the group pairs: each one's energy and all of its atom-pair gradients in one partition
    const int begin = static_cast<int>(static_cast<long long>(np) * p / T);
    const int end = static_cast<int>(static_cast<long long>(np) * (p + 1) / T);
    if (begin == end)
        return;
    Matrix grad_before;
    if (acc.has_components && m_do_gradient)
        grad_before = acc.gradient;
    constexpr double inv_sqrt_pi = 0.5641895835477563;
    const bool pbc = m_cell_bohr.active;
    const double kn = m_ionq2.kn;
    for (int ip = begin; ip < end; ++ip) {
        const IonQ2Pair& gp = m_ionq2_pairs[ip];
        const double N = m_ionq2_N[ip];
        double S, dS;
        if (m_ionq2.sat > 0.0) {
            dS = std::exp(-N / m_ionq2.sat);
            S = m_ionq2.sat * (1.0 - dS);
        } else {
            S = N;
            dS = 1.0;
        }
        const double pref = -m_ionq2.k * gp.wq;  // E = pref S(N)
        acc.energy.ionq2 += pref * S;
        if (!m_do_gradient)
            continue;
        const double dE_dN = pref * dS;
        for (int a = gp.first; a < gp.first + gp.count; ++a) {
            const auto [i, j] = m_ionq2_atoms[a];
            double dx = m_geometry(i, 0) - m_geometry(j, 0);
            double dy = m_geometry(i, 1) - m_geometry(j, 1);
            double dz = m_geometry(i, 2) - m_geometry(j, 2);
            if (pbc)
                wsMinimumImage(m_cell_bohr, dx, dy, dz);
            const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
            const double r0 = m_ionq2_r0[a];
            const double arg = -kn * (r - r0) / r0;
            if (arg < -6.0)
                continue;
            const double dg_dr = -(kn / r0) * inv_sqrt_pi * std::exp(-arg * arg);  // d/dr of 1/2 (1 + erf(arg))
            const double f = dE_dN * dg_dr / r;
            const Eigen::Vector3d d(dx, dy, dz);
            const Eigen::Vector3d gi = f * d;
            acc.gradient.row(i) += gi.transpose();
            acc.gradient.row(j) -= gi.transpose();
            if constexpr (VIRIAL)
                virialPair(acc.virial.ionq2, d, gi);
        }
    }
    if (acc.has_components && m_do_gradient)
        acc.grad_ionq2 += (acc.gradient - grad_before);
}
