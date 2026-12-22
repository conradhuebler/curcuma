/*
 * < GFN-FF: chemistry-aware, continuous fragment-charge placement >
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
 * Claude Generated (Sep 24, 2026) - AI-generated, machine-tested only; human production
 * testing pending. Design and validation: test_cases/revgfnff/_log/FRAG_CHARGE_STATUS.md.
 *
 * -gfnff.frag_charge_model ensemble
 * ---------------------------------
 * The reference GFN-FF (pprcht/xtb) puts the whole net charge of a molecule that it perceives as
 * several fragments on fragment 0 - the fragment of atom 1 - and pins each fragment's Phase-1 and
 * Phase-2 EEQ charge sum to that integer. That rule is (1) index dependent (H3O+(H2O)6 with a
 * water written first gets a charged WATER) and (2) discrete: at the pass-1 bond threshold the
 * charge of a symmetric X2- pair jumps from (-1/2,-1/2) to (-1,0), a 100-200 kcal/mol step.
 *
 * The model here keeps the reference's physics INSIDE each charge state and changes only which
 * states are used and how they are weighted:
 *
 *   variant v = (grouping of the base fragments into EEQ constraint groups, integer charge per
 *               group); E_v = the complete reference GFN-FF energy for that assignment, with all
 *               qa-dependent parameters consistent with it (a GFNFF instance with an override).
 *
 *   contact edge (f,g): s_ij = r_ij / r_thr_ij, r_thr = the pass-1 (qa = 0) getnb threshold, so
 *               s = 1 is exactly where pass 1 splits the pair. L(s) = smootherstep on [1, s_max],
 *               lambda_fg = prod_ij L(s_ij).  lambda = 0: in contact (merged), 1: separated.
 *
 *   corner c   = subset of the window edges that are merged (2^k, as in the rev-gfnff stage-1
 *               topology corners): W_c = prod_{e in c}(1 - lambda_e) prod_{e not in c} lambda_e.
 *
 *   placement p = integer charges on the corner's groups; E_c = sum_p omega_p E_p with
 *               omega = softmax(-E_p / tau) (smooth stand-in for the PPLB lowest-state limit).
 *
 *   E = sum_c W_c E_c,
 *   dE/dx = sum_c [ W_c sum_p omega_p (1 - (E_p - E_c)/tau) dE_p/dx ] + sum_e (sum_c E_c dW_c/dlambda_e) dlambda_e/dx
 *
 * Limits: all separated -> lowest-energy integer placement (reference physics, carrier chosen by
 * energy, not by index); symmetric -> exact average of mirror states (correct dissociation limit
 * with consistent parameters); at the pass-1 split lambda -> 0 -> only the merged corner, which is
 * the one-fragment charge model of the other side of the threshold (continuous).
 */

#include "gfnff.h"
#include "src/core/periodic_table.h"
#include "src/core/elements.h"
#include "src/core/units.h"
#include "src/core/energy_calculators/ff_methods/gfnff_par.h"
#include "src/core/math_compat.h"
#include "src/core/curcuma_logger.h"
#include "src/core/energy_calculators/ff_methods/gfnff_dev_options.h"

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>

#include <fmt/format.h>

namespace {

/// smootherstep L(s) on [1, s_max] and its derivative dL/ds (C2 at both ends)
inline void fragWindowL(double s, double s_max, double& L, double& dL)
{
    if (s <= 1.0) { L = 0.0; dL = 0.0; return; }
    if (s >= s_max) { L = 1.0; dL = 0.0; return; }
    const double w = s_max - 1.0;
    const double t = (s - 1.0) / w;
    L = t * t * t * (10.0 - 15.0 * t + 6.0 * t * t);
    dL = 30.0 * t * t * (1.0 - t) * (1.0 - t) / w;
}

/// Experimental atomic electron affinities in eV (NIST / Andersen, Haugen, Hotop, J. Phys. Chem.
/// Ref. Data 28 (1999) 1511; rounded), for -gfnff.frag_charge_atomic_ea (opt-in). 0 = anion not
/// bound (He, Be, N, Ne, Mg, Ar, Zn, Kr, Cd, Xe, Hg, Rn); NaN = not tabulated here (transition
/// metals, lanthanides, ...), which makes the rule fall back to the free-charge weighting.
/// Claude Generated (Sep 2026), test_cases/revgfnff/_log/I2_CLF_STATUS.md.
double atomicElectronAffinityEV(int z)
{
    switch (z) {
    case 1: return 0.754195;  case 2: return 0.0;       case 3: return 0.618049;  case 4: return 0.0;
    case 5: return 0.279723;  case 6: return 1.262119;  case 7: return 0.0;       case 8: return 1.461105;
    case 9: return 3.401190;  case 10: return 0.0;      case 11: return 0.547926; case 12: return 0.0;
    case 13: return 0.43283;  case 14: return 1.389521; case 15: return 0.746607; case 16: return 2.077103;
    case 17: return 3.612724; case 18: return 0.0;      case 19: return 0.501459; case 30: return 0.0;
    case 32: return 1.232712; case 33: return 0.8048;   case 34: return 2.020605; case 35: return 3.363588;
    case 36: return 0.0;      case 37: return 0.485916; case 48: return 0.0;      case 50: return 1.112066;
    case 51: return 1.047401; case 52: return 1.970875; case 53: return 3.059047; case 54: return 0.0;
    case 55: return 0.471626; case 80: return 0.0;      case 82: return 0.356743; case 83: return 0.942363;
    case 86: return 0.0;
    default: return std::numeric_limits<double>::quiet_NaN();
    }
}

/// scoped per-thread verbosity (the variants run silently)
struct FragQuiet {
    int saved;
    explicit FragQuiet(int level) : saved(CurcumaLogger::thread_verbosity()) { CurcumaLogger::set_thread_verbosity(level); }
    ~FragQuiet() { CurcumaLogger::set_thread_verbosity(saved); }
};

/// all compositions of `units` identical units over `m` slots
void compositions(int units, int m, std::vector<int>& cur, std::vector<std::vector<int>>& out)
{
    if (m == 0) {
        if (units == 0) out.push_back(cur);
        return;
    }
    if (m == 1) {
        cur.push_back(units);
        out.push_back(cur);
        cur.pop_back();
        return;
    }
    for (int k = units; k >= 0; --k) {
        cur.push_back(k);
        compositions(units - k, m - 1, cur, out);
        cur.pop_back();
    }
}

/// rank contribution of one group carrying c units: [odd electron count] + (G+1)*[no electron left].
/// Same expressions as the pre-Oct-2026 enumeration (qg = unit * c as double, ne as long).
inline int fragRankTerm(long nelec, double unit, int c, int G)
{
    const double qg = unit * c;
    const long ne = nelec - static_cast<long>(qg);
    int r = 0;
    if (ne & 1L) ++r;
    if (ne <= 0) r += G + 1;
    return r;
}

/// score contribution (free-charge pre-selection) of one group carrying c units, same float
/// expression as the enumeration: (unit*c) * qfree / nq, added to S in group order.
inline double fragScoreTerm(double unit, int c, double qfree, int nq)
{
    const double qg = unit * c;
    return qg * qfree / static_cast<double>(nq);
}

/// sparse placement prefix: (group, units) for the groups with c > 0, groups ascending
using FragNZ = std::vector<std::pair<int, int>>;

/// dense(a) > dense(b) lexicographically, i.e. a comes first in the old enumeration order
/// (compositions() runs k = units .. 0 at the first slot, recursively)
bool fragLexGreater(const FragNZ& a, const FragNZ& b)
{
    size_t i = 0;
    for (; i < a.size() && i < b.size(); ++i) {
        if (a[i].first != b[i].first)
            return a[i].first < b[i].first;   // a is non-zero at an earlier group where b is zero
        if (a[i].second != b[i].second)
            return a[i].second > b[i].second;
    }
    return i < a.size() && i >= b.size();
}

/// frag_charge_counterion (Claude Generated, Dec 22, 2026, RWP-Q Q55): formal charge of an isolated atom whose closed-shell
/// ion is one electron away from a noble gas - halogens -1, alkali metals +1; 0 = never pre-assigned (H, every other element).
inline int counterionCharge(int z)
{
    switch (z) {
    case 9: case 17: case 35: case 53: case 85: return -1;
    case 3: case 11: case 19: case 37: case 55: case 87: return +1;
    default: return 0;
    }
}

/// frag_charge_counterion, host filter (Claude Generated, Dec 22, 2026, RWP-Q Q56): an atom that can carry a positive
/// charge as a closed-shell centre - group 15 and 16 (lone pair: ammonium, oxonium, sulfonium, ...) or a metal. A group
/// without one (CH3 in an SN2 transition state) never receives the positive rest charge of the pre-assignment.
inline bool counterionHostAtom(int z)
{
    switch (z) {
    case 7: case 15: case 33: case 51: case 83:
    case 8: case 16: case 34: case 52: case 84: return true;
    default: return z >= 1 && z <= 86 && PeriodicTable::getMetalType(z) > 0;
    }
}

/// frag_charge_counterion: atom-aware open-shell count of one group at integer charge q. A one-atom group is closed shell
/// only with a noble-gas electron count (Cl+ has an even count and is a triplet); every other group keeps the parity test
/// of fragRankTerm. A group left without electrons costs G + 1, as there.
inline int counterionRankTerm(long nelec, int q, bool one_atom, int G)
{
    const long ne = nelec - q;
    int r = 0;
    if (one_atom) {
        if (!(ne == 2 || ne == 10 || ne == 18 || ne == 36 || ne == 54 || ne == 86)) ++r;
    } else if (ne & 1L)
        ++r;
    if (ne <= 0) r += G + 1;
    return r;
}

void addScaled(FFEnergyComponents& a, const FFEnergyComponents& b, double w)
{
    a.bond += w * b.bond; a.angle += w * b.angle; a.dihedral += w * b.dihedral; a.inversion += w * b.inversion;
    a.dispersion += w * b.dispersion; a.vdw += w * b.vdw; a.rep += w * b.rep;
    a.bonded_rep += w * b.bonded_rep; a.nonbonded_rep += w * b.nonbonded_rep;
    a.coulomb += w * b.coulomb; a.hbond += w * b.hbond; a.xbond += w * b.xbond;
    a.atm += w * b.atm; a.batm += w * b.batm; a.stors += w * b.stors; a.over_coord += w * b.over_coord;
    a.sqe_hardness += w * b.sqe_hardness;
    a.disp_tail += w * b.disp_tail;  // Nov 2026 (A3c)
    // Claude Generated (Nov 13, 2026, TODO #31 B): the rev-gfnff H-bond / ion components were missing
    // here, so HBQAssistEnergy() & co. could only report the master placement (E_hbq = 0 when the
    // reference rule charges the wrong fragment). Diagnostics only; the energy and gradient blend
    // never read these fields.
    a.hbcoop += w * b.hbcoop; a.hbq += w * b.hbq; a.ionq2 += w * b.ionq2; a.hbond_coop += w * b.hbond_coop;
    a.hbond_case1 += w * b.hbond_case1; a.hbond_case2 += w * b.hbond_case2;
    a.hbond_case3 += w * b.hbond_case3; a.hbond_case4 += w * b.hbond_case4;
}

long binom(int n, int k)
{
    if (k < 0 || k > n) return 0;
    long r = 1;
    for (int i = 1; i <= k; ++i) r = r * (n - k + i) / i;
    return r;
}

} // namespace

void GFNFF::setFragmentOverride(const std::vector<int>& fraglist, int nfrag, const std::vector<double>& qfrag)
{
    m_frag_override.active = true;
    m_frag_override.fraglist = fraglist;
    m_frag_override.nfrag = nfrag;
    m_frag_override.qfrag = qfrag;
    m_frag_is_variant = true;
}

double GFNFF::fragPass1Threshold(int i, int j) const
{
    // Identical to perceiveGeometricBonds() at qa = 0 (pass 1 of the q-loop, gfnff_ini2.f90:111-126
    // + getnb icase 1): threshold = fm_i fm_j rthr rab(Z_i,Z_j,normcn) fat_i fat_j.
    using GFNFFParameters::normcn;
    constexpr double rthr = 1.25;
    constexpr double rthr2 = 1.00;
    const int zi = m_atoms[i], zj = m_atoms[j];
    const double ncn_i = (zi >= 1 && zi <= 86) ? static_cast<double>(normcn[zi - 1]) : 4.0;
    const double ncn_j = (zj >= 1 && zj <= 86) ? static_cast<double>(normcn[zj - 1]) : 4.0;
    auto fm = [&](int z) {
        const int mt = PeriodicTable::getMetalType(z);
        return mt == 2 ? rthr2 : (mt == 1 ? rthr2 + 0.025 : 1.0);
    };
    double rco = GFNFFParameters::computeRabEstimate(zi, zj, ncn_i, ncn_j);
    // Fragments split by the charge-shrunk pass 2 (cations: rtmp -= qa*fq, gfnff_ini2.f90:122):
    // anchor the window at THAT threshold, with the pass-1 charges it was built from.
    if (m_frag_split_pass == 2 && static_cast<int>(m_bond_qa.size()) == m_atomcount) {
        constexpr double rqshrink = 0.23;
        auto fq = [&](int z) { const int mt = PeriodicTable::getMetalType(z); return rqshrink * (mt > 0 ? 2.0 : 1.0); };
        rco -= m_bond_qa[i] * fq(zi) + m_bond_qa[j] * fq(zj);
    }
    rco *= fat[zi] * fat[zj];
    double thr = fm(zi) * fm(zj) * rthr * rco;
    // rev_excess_bond_extend (Sep 27, 2026): a 2c-3e candidate pair splits at the EXTENDED
    // threshold, so its window starts there. Isolation is tested with the ordinary pass-1
    // criterion against every other atom (the same "no other bond" condition as the rule).
    if (m_rev_bond_extend > 1.0 && revX2PairExtendable(i, j))
        return m_rev_bond_extend * getnbThresholdPass1(i, j);   // charge-independent, as the rule
    return thr;
}

std::vector<GFNFF::FragEdge> GFNFF::fragWindowEdges(const std::vector<int>& fraglist, int nfrag) const
{
    std::map<std::pair<int, int>, FragEdge> edges;
    // Nov 2026 (A4c): with a periodic cell the contact distance is the minimum image, so fragments
    // touching across a cell face enter the window like any other pair (functor chosen once per call).
    auto collect = [&](auto&& pair_distance) {
        for (int i = 0; i < m_atomcount; ++i) {
            const int fi = fraglist[i] - 1;
            for (int j = i + 1; j < m_atomcount; ++j) {
                const int fj = fraglist[j] - 1;
                if (fi == fj || fi < 0 || fj < 0 || fi >= nfrag || fj >= nfrag)
                    continue;
                // frag_charge_window_scope x2 (Oct 2026): only a contact the X2- model is calibrated
                // for may blend with a merged corner; any other contact keeps the discrete placement
                // (FRAG_CHARGE_WINDOW_SCOPE_STATUS.md: he2+_1.0 -233 kcal/mol from an unscoped window).
                if (m_frag_window_x2_only && !revX2WindowElements(i, j))
                    continue;
                // frag_charge_window_scope heavy (Dec 5, 2026, RWP3b): the rev_frag_soft_pairs heavy rule, no hydrogen and
                // no metal end (a hydrogen bond or a cation-ligand contact never merges two groups through the window)
                if (m_frag_window_heavy_only) {
                    bool heavy = true;
                    for (int a : { i, j }) {
                        const int z = m_atoms[a];
                        if (z == 1 || (z >= 1 && z <= 86 && PeriodicTable::getMetalType(z) != 0)) heavy = false;
                    }
                    if (!heavy) continue;
                }
                const double r = pair_distance(i, j);
                const double thr = fragPass1Threshold(i, j);
                if (thr <= 0.0 || r >= m_frag_s_max * thr)
                    continue;
                double L, dL;
                fragWindowL(r / thr, m_frag_s_max, L, dL);
                const auto key = std::make_pair(std::min(fi, fj), std::max(fi, fj));
                FragEdge& e = edges[key];
                e.f = key.first;
                e.g = key.second;
                e.contacts.push_back({ i, j, thr, L, dL });
            }
        }
    };
    if (m_cell_bohr_ortho.active)
        collect([&](int i, int j) { return pairVectorBohr(i, j).norm(); });
    else
        collect([&](int i, int j) { return (m_geometry_bohr.row(i) - m_geometry_bohr.row(j)).norm(); });
    std::vector<FragEdge> out;
    for (auto& kv : edges) {
        FragEdge e = std::move(kv.second);
        e.lambda = 1.0;
        for (const auto& c : e.contacts)
            e.lambda *= c.L;
        out.push_back(std::move(e));
    }
    return out;
}

json GFNFF::fragVariantParameters() const
{
    json p = m_parameters;
    p.erase("gfnff");          // its keys are already promoted; it would re-enable the ensemble
    p.erase("geometry_file");  // no on-disk topology cache shared with the master
    p["cache_topology"] = false;
    p["frag_charge_model"] = "reference";
    p["print_timing"] = false;
    // Claude Generated (Nov 13, 2026, TODO #27 (3)): the GFNFF constructor passes an unknown flat key
    // through MergeJson(), which LOWERCASES it (global.h), and only the keys of a "gfnff" sub-object are
    // promoted with their original spelling. Without a sub-object every mixed-case PARAM - today the six
    // rev_sqe_kappa_{H,C,N,O,F,Cl} - arrived in the variant as "rev_sqe_kappa_o" and read back as 0:
    // kappa had no effect on any charged multi-fragment system (OH-...H2O identical to 8 digits at
    // kappa 0.5 while the master solved with kappa 0.53 Eh). Hand the flat copy over as the sub-object
    // too, so the variant promotes exactly the master's resolved keys.
    p["gfnff"] = p;
    return p;
}

bool GFNFF::fragEnsemblePlacement(FragPlacementSummary& out)
{
    // Claude Generated (Nov 2026, GPU frag-charge placement). Planning pass of fragEnsembleBlend() only.
    out = FragPlacementSummary();
    if (!m_initialized || !m_frag_ensemble || m_frag_is_variant || m_charge == 0)
        return false;
    fragEnsembleBlend(false, 0.0, &out);
    return out.fragments > 0;
}

GFNFF* GFNFF::fragVariant(const std::string& key, const std::vector<int>& group_of_atom, int ngroups,
                          const std::vector<double>& qgroup, const std::set<std::pair<int, int>>* force_on,
                          const std::set<std::pair<int, int>>* force_off)
{
    for (auto& v : m_frag_variants)
        if (v.key == key)
            return v.ff.get();

    auto sub = std::make_unique<GFNFF>(fragVariantParameters());
    sub->setThreadCount(m_threads);
    sub->setFragmentOverride(group_of_atom, ngroups, qgroup);
    if (force_on && force_off && (!force_on->empty() || !force_off->empty()))
        sub->setBondMembershipOverride(*force_on, *force_off);   // frag_charge_window_bonds (Dec 5, 2026)
    // External charges with charges_fragment_project eeq (Claude Generated, Nov 2026, docs/EXTERNAL_CHARGES.md):
    // the variant takes the master's charges and projects them onto ITS group charges qgroup.
    if (m_ext_charges)
        sub->inheritExternalCharges(*m_ext_charges);

    Mol mol;
    mol.m_number_atoms = m_atomcount;
    mol.m_atoms = m_atoms;
    mol.m_geometry = m_geometry_bohr * BOHR_TO_ANGSTROM;
    mol.m_charge = m_charge;
    mol.m_spin = m_spin;
    // react_frag_charge_ensemble (Nov 20, 2026): in react mode m_forced_bonds IS the master's react set, incl. the
    // bonds of transitions in flight at full order; seeding a variant with it put such a bond into the variant at
    // s = 1 (AHB21/13 N3-...HF: +59 kcal/mol over the master). A react variant starts as a fresh react instance at
    // this geometry (the Mol's own bonds, normally none) and runs its own scans from there.
    mol.m_bonds = (m_topology_mode == "react") ? m_mol_bonds : m_forced_bonds;
    mol.m_has_pbc = m_has_pbc;
    mol.m_unit_cell = m_unit_cell;
    bool ok = false;
    {
        FragQuiet quiet(0);
        ok = sub->InitialiseMolecule(mol) && !sub->eeqSolveFailed();
    }
    if (!ok) {
        CurcumaLogger::warn(fmt::format("GFNFF frag_charge_model ensemble: variant {} failed to initialise - skipped", key));
        return nullptr;
    }
    FragVariant v;
    v.key = key;
    v.ff = std::move(sub);
    m_frag_variants.push_back(std::move(v));
    return m_frag_variants.back().ff.get();
}

std::vector<std::vector<int>> GFNFF::fragEnumeratePlacements(int nq, double unit, const std::vector<long>& nelec,
    const std::vector<double>& qfree_g, int max_placements)
{
    // The pre-Oct-2026 code of fragEnsembleBlend(), unchanged in its arithmetic: all
    // compositions, minimum rank, stable sort by S (only if more than max_placements), truncate.
    const int G = static_cast<int>(nelec.size());
    std::vector<std::vector<int>> comps;
    std::vector<int> cur;
    compositions(nq, G, cur, comps);
    struct Cand { size_t idx; int radicals; double S; };
    std::vector<Cand> cands;
    int rmin = std::numeric_limits<int>::max();
    for (size_t n = 0; n < comps.size(); ++n) {
        Cand c{ n, 0, 0.0 };
        for (int g = 0; g < G; ++g) {
            c.radicals += fragRankTerm(nelec[g], unit, comps[n][g], G);
            c.S += fragScoreTerm(unit, comps[n][g], qfree_g[g], nq);
        }
        rmin = std::min(rmin, c.radicals);
        cands.push_back(c);
    }
    std::vector<Cand> kept;
    for (const auto& c : cands)
        if (c.radicals == rmin) kept.push_back(c);
    if (static_cast<int>(kept.size()) > max_placements) {
        std::stable_sort(kept.begin(), kept.end(), [](const Cand& x, const Cand& y) { return x.S > y.S; });
        kept.resize(max_placements);
    }
    std::vector<std::vector<int>> out;
    for (const auto& c : kept) out.push_back(comps[c.idx]);
    return out;
}

std::vector<std::vector<int>> GFNFF::fragSelectPlacements(int nq, double unit, const std::vector<long>& nelec,
    const std::vector<double>& qfree_g, int max_placements, bool* exact_tiebreak)
{
    // Claude Generated (Oct 2026). Replaces the full enumeration, which held C(nq+G-1, nq)
    // vectors of length G (497 groups, nq = 3: 2e7 vectors, ~41 GB) before any filter acted.
    //
    // Both the rank and the score S are sums of per-group terms, so the placements are paths
    // through the states (g, u) = (groups decided, units used). Rank: exact minimum by DP
    // (suffix minima suf[g][r], prefix minima pre[u]). Only states on a minimum-rank path are
    // kept; every prefix there has the same rank, so prefixes in one state differ only in S and
    // in their enumeration order (lexicographic, decided inside the prefix).
    // Selection: prefix B in a state can be dropped if at least K = max_placements other
    // prefixes A beat it for EVERY common suffix. A beats B for every suffix if
    //   (S_A >= S_B and A before B in enumeration order)   - float addition is monotone, a tie
    //                                                          is then broken by the order, or
    //   (S_A - S_B > delta)                                  - the gap survives all remaining
    //                                                          roundings (delta bound below).
    // Then the true top K are never dropped, and a final sort with the old comparator over the
    // survivors gives exactly the old list. If there are at most K placements nothing is
    // dropped and the list is returned in enumeration order (the old code did not sort then).
    if (exact_tiebreak) *exact_tiebreak = true;
    const int G = static_cast<int>(nelec.size());
    const int K = std::max(1, max_placements);
    if (G == 0 || nq < 0)
        return {};
    const int Q = nq + 1;
    constexpr int INF = std::numeric_limits<int>::max() / 4;

    // suffix minima: suf[g*Q + r] = minimum rank of r units over groups g .. G-1
    std::vector<int> suf(static_cast<size_t>(G + 1) * Q, INF);
    suf[static_cast<size_t>(G) * Q + 0] = 0;
    for (int g = G - 1; g >= 0; --g)
        for (int r = 0; r <= nq; ++r) {
            int best = INF;
            for (int c = 0; c <= r; ++c) {
                const int tail = suf[static_cast<size_t>(g + 1) * Q + (r - c)];
                if (tail < INF) best = std::min(best, fragRankTerm(nelec[g], unit, c, G) + tail);
            }
            suf[static_cast<size_t>(g) * Q + r] = best;
        }
    const int rmin = suf[nq];

    // delta: every partial sum and term is bounded by M = sum |qfree_g| (c <= nq); each of the
    // <= G remaining additions shifts a difference by at most 2 u M (u = DBL_EPSILON/2). Doubled.
    double M = 0.0;
    for (double q : qfree_g) M += std::abs(q);
    const double delta = 4.0 * (G + 1) * DBL_EPSILON * M * 1.01;
    const size_t cap = static_cast<size_t>(64) * K + 64;   // per state; only near-tie clusters reach it

    struct Entry { double S; FragNZ nz; };
    auto beats = [](const Entry& a, const Entry& b) {   // the old comparator: S descending, then enumeration order
        if (a.S > b.S) return true;
        if (b.S > a.S) return false;
        return fragLexGreater(a.nz, b.nz);
    };
    std::vector<int> pre(Q, INF), npre(Q);
    pre[0] = 0;
    std::vector<unsigned long long> cnt(Q, 0), ncnt(Q);
    cnt[0] = 1;
    constexpr unsigned long long CNT_SAT = 1ull << 62;
    std::vector<std::vector<Entry>> cur(Q), nxt(Q);
    cur[0].push_back({ 0.0, {} });
    for (int g = 0; g < G; ++g) {
        const size_t sg = static_cast<size_t>(g) * Q, sg1 = static_cast<size_t>(g + 1) * Q;
        std::fill(npre.begin(), npre.end(), INF);
        for (int u = 0; u <= nq; ++u) {
            if (pre[u] >= INF || pre[u] + suf[sg + (nq - u)] != rmin) continue;   // not on a minimum path
            for (int c = 0; u + c <= nq; ++c)
                npre[u + c] = std::min(npre[u + c], pre[u] + fragRankTerm(nelec[g], unit, c, G));
        }
        for (int t = 0; t <= nq; ++t) { nxt[t].clear(); ncnt[t] = 0; }
        for (int u = 0; u <= nq; ++u) {
            if (pre[u] >= INF || pre[u] + suf[sg + (nq - u)] != rmin) continue;
            for (int c = 0; u + c <= nq; ++c) {
                const int t = u + c;
                if (npre[t] >= INF || npre[t] + suf[sg1 + (nq - t)] != rmin) continue;
                if (pre[u] + fragRankTerm(nelec[g], unit, c, G) != npre[t]) continue;
                ncnt[t] = std::min(CNT_SAT, ncnt[t] + cnt[u]);
                const double term = fragScoreTerm(unit, c, qfree_g[g], nq);
                for (const Entry& e : cur[u]) {
                    Entry x{ e.S + term, e.nz };
                    if (c > 0) x.nz.emplace_back(g, c);
                    nxt[t].push_back(std::move(x));
                }
            }
        }
        // prune every state: drop an entry that at least K others beat for every suffix
        for (int t = 0; t <= nq; ++t) {
            std::vector<Entry>& L = nxt[t];
            if (L.size() <= static_cast<size_t>(K)) continue;
            std::vector<char> keep(L.size(), 1);
            for (size_t b = 0; b < L.size(); ++b) {
                int dom = 0;
                for (size_t a = 0; a < L.size() && dom < K; ++a)
                    if (a != b && ((L[a].S >= L[b].S && fragLexGreater(L[a].nz, L[b].nz)) || (L[a].S - L[b].S > delta)))
                        ++dom;
                keep[b] = dom < K;
            }
            std::vector<Entry> kept;
            for (size_t b = 0; b < L.size(); ++b)
                if (keep[b]) kept.push_back(std::move(L[b]));
            if (kept.size() > cap) {   // near-tie cluster wider than the cap: keep the best by the old comparator
                std::sort(kept.begin(), kept.end(), beats);
                kept.resize(cap);
                if (exact_tiebreak) *exact_tiebreak = false;
            }
            L = std::move(kept);
        }
        std::swap(cur, nxt);
        pre = npre;
        cnt = ncnt;
    }
    std::vector<Entry>& fin = cur[nq];
    if (cnt[nq] <= static_cast<unsigned long long>(K))
        std::sort(fin.begin(), fin.end(), [](const Entry& a, const Entry& b) { return fragLexGreater(a.nz, b.nz); });
    else {
        std::sort(fin.begin(), fin.end(), beats);
        if (fin.size() > static_cast<size_t>(K)) fin.resize(K);
    }
    std::vector<std::vector<int>> out;
    out.reserve(fin.size());
    for (const Entry& e : fin) {
        std::vector<int> v(G, 0);
        for (const auto& p : e.nz) v[p.first] = p.second;
        out.push_back(std::move(v));
    }
    return out;
}

double GFNFF::fragEnsembleBlend(bool gradient, double e_master, FragPlacementSummary* plan_only)
{
    const TopologyInfo& topo = getCachedTopology();
    if (static_cast<int>(topo.fraglist.size()) != m_atomcount || static_cast<int>(topo.nb_full.size()) != m_atomcount) {
        m_frag_variants.clear();
        return e_master;
    }
    // react_frag_charge_ensemble (Claude Generated, Nov 20, 2026): in topology_mode react every variant is a react
    // instance with its own bond history (seeded from the master's react set when it is built). The master's topology
    // events do not discard them - a fresh variant would lose its transitions in flight and fading wells, i.e. jump by
    // exactly what the stage-1 corner blend avoids. Only the free-charge probe (a constant of the master topology) is
    // refreshed. The ensemble is on in react mode only with that switch (constructor).
    const bool react_ens = (m_topology_mode == "react");
    if (m_topology_version != m_frag_variants_topo_version) {
        if (!react_ens)
            m_frag_variants.clear();
        m_frag_free_q = Vector();
        m_frag_variants_topo_version = m_topology_version;
    }

    // ---- base fragments at THIS geometry -------------------------------------------------
    // Components of the kept bond graph restricted to the pairs a fresh pass-1 perception would
    // still bond (s <= 1). With a fresh topology this is the reference fragmentation; with a
    // topology carried over from another geometry (MD, optimisation, batch reuse) a bond that has
    // meanwhile been stretched past the split is cut here, so the energy does not depend on where
    // the topology was built (package 25 section 4, topology-history dependence).
    std::vector<int> fraglist(m_atomcount, 0);
    int F = 0;
    const bool proton_mode = react_ens && m_react_frag_proton;
    std::vector<FragEdge> proton_edges;
    if (proton_mode) {
        // react_frag_proton_assign (Claude Generated, Nov 20, 2026). Core atoms: every non-hydrogen and every hydrogen
        // with a pass-1 hydrogen partner (H2, H3+). Base fragments: components of the pass-1 restricted react bonds
        // between core atoms; each remaining hydrogen joins the fragment of its closest core atom (geometric, any fragment), or
        // is a bridge (its own base fragment plus one proton edge) when its second-closest partner in ANOTHER fragment
        // lies within the window. A hydrogen therefore never joins two fragments into one constraint group.
        std::vector<char> core(m_atomcount, 1);
        for (int i = 0; i < m_atomcount; ++i)
            if (m_atoms[i] == 1) {
                core[i] = 0;
                for (int j : topo.nb_full[i])
                    if (j >= 0 && j < m_atomcount && m_atoms[j] == 1 && pairVectorBohr(i, j).norm() <= fragPass1Threshold(i, j))
                        core[i] = 1;
            }
        std::vector<int> parent(m_atomcount);
        std::iota(parent.begin(), parent.end(), 0);
        std::function<int(int)> root = [&](int a) { return parent[a] == a ? a : (parent[a] = root(parent[a])); };
        for (int i = 0; i < m_atomcount; ++i)
            for (int j : topo.nb_full[i]) {
                if (j <= i || j >= m_atomcount || !core[i] || !core[j]) continue;
                if (pairVectorBohr(i, j).norm() <= fragPass1Threshold(i, j))
                    parent[root(i)] = root(j);
            }
        struct Bridge { int h, a, b; double thr_a, thr_b, sig, dsig; };
        std::vector<Bridge> bridges;
        const double wdt = m_react_frag_proton_width;
        // INACTIVE (2026-12-13): Q5 criteria missed, no default candidate (docs/REV_GFNFF_Q5_PROTON_WINDOW_IONIC_DEPTH_2026-12-07.md; reason at the PARAM in gfnff.h), react_frag_proton_window_cross
        // react_frag_proton_window_cross (Claude Generated, Dec 7, 2026, opt-in): rank the partners by r and measure the
        // window in d = (r_B - r_A) / T, T = (thr_A + thr_B)/2, so it is centred on the geometric crossing r_A = r_B.
        // T is a topology constant like thr, so the gradient below is the s-path one with thr_a = thr_b = T.
        const bool cross = m_react_frag_proton_cross;
        for (int h = 0; h < m_atomcount; ++h) {
            if (core[h]) continue;
            std::map<int, std::pair<double, int>> best;   // core component root -> (s, partner); (r, partner) with cross
            // every core atom is a candidate (geometric, not the react bond list): a react event that adds a partner
            // must not change the assignment discontinuously; sigma has compact support, so far atoms carry no weight
            for (int j = 0; j < m_atomcount; ++j) {
                if (j == h || !core[j]) continue;
                const double thr = fragPass1Threshold(h, j);
                if (thr <= 0.0) continue;
                const double s = cross ? pairVectorBohr(h, j).norm() : pairVectorBohr(h, j).norm() / thr;
                const int rj = root(j);
                auto it = best.find(rj);
                if (it == best.end() || s < it->second.first) best[rj] = { s, j };
            }
            if (best.empty()) continue;                       // no core atom at all: its own fragment
            std::vector<std::pair<double, int>> c;
            for (const auto& kv : best) c.push_back(kv.second);
            std::sort(c.begin(), c.end());
            double thr_a = fragPass1Threshold(h, c[0].second), thr_b = (c.size() >= 2) ? fragPass1Threshold(h, c[1].second) : thr_a;
            if (cross) thr_a = thr_b = 0.5 * (thr_a + thr_b);
            const double d = (c.size() >= 2) ? (c[1].first - c[0].first) / (cross ? thr_a : 1.0) : 1e30;
            if (d >= wdt) {                                   // unambiguous: joins its closest partner's fragment
                parent[root(h)] = root(c[0].second);
                continue;
            }
            double L, dL;                                     // sigma = (1 - L(d/w))/2, dsigma/dd = -dL/2 (dL per unit d)
            fragWindowL(1.0 + d / wdt, 2.0, L, dL);
            bridges.push_back({ h, c[0].second, c[1].second, thr_a, thr_b, 0.5 * (1.0 - L), -0.5 * dL / wdt });
            if (c.size() > 2 && (c[2].first - c[0].first) / (cross ? thr_a : 1.0) < wdt && !m_frag_warned_proton) {
                CurcumaLogger::warn("GFNFF react_frag_proton_assign: a hydrogen has three partners in different fragments inside the window; "
                                    "only the two closest are blended (the third enters discontinuously)");
                m_frag_warned_proton = true;
            }
        }
        std::map<int, int> lab;
        for (int i = 0; i < m_atomcount; ++i) {
            auto it = lab.find(root(i));
            if (it == lab.end())
                it = lab.emplace(root(i), static_cast<int>(lab.size()) + 1).first;
            fraglist[i] = it->second;
        }
        F = static_cast<int>(lab.size());
        for (const auto& b : bridges) {
            FragEdge e;
            e.f = fraglist[b.h] - 1;
            e.g = fraglist[b.b] - 1;
            e.alt = fraglist[b.a] - 1;
            e.proton = b.h; e.ia = b.a; e.ib = b.b; e.thr_a = b.thr_a; e.thr_b = b.thr_b;
            e.lambda = 1.0 - b.sig;   // weight of the assignment to the closest partner (bit unset)
            e.dsig = b.dsig;
            proton_edges.push_back(std::move(e));
        }
    } else {
        std::vector<int> parent(m_atomcount);
        std::iota(parent.begin(), parent.end(), 0);
        std::function<int(int)> root = [&](int a) { return parent[a] == a ? a : (parent[a] = root(parent[a])); };
        for (int i = 0; i < m_atomcount; ++i)
            for (int j : topo.nb_full[i]) {
                if (j <= i || j >= m_atomcount) continue;
                const double r = pairVectorBohr(i, j).norm();  // Nov 2026 (A4c): minimum image with a cell
                if (r <= fragPass1Threshold(i, j))
                    parent[root(i)] = root(j);
            }
        std::map<int, int> lab;
        for (int i = 0; i < m_atomcount; ++i) {
            auto it = lab.find(root(i));
            if (it == lab.end())
                it = lab.emplace(root(i), static_cast<int>(lab.size()) + 1).first;
            fraglist[i] = it->second;
        }
        F = static_cast<int>(lab.size());
    }
    // ---- react_frag_heavy_split_blend (Claude Generated, Dec 2026, RWP-Q Q14) ------------------------------
    // The base fragmentation above cuts a master react bond the moment it is stretched past its pass-1 threshold. Between
    // two non-hydrogen atoms that cut moves the charge variants to a new fragmentation in one step (CH3NH- in water:
    // +170 kcal/mol at r(N-C) 1.85 A, carried and fresh, docs/REV_GFNFF_Q14_*). With the switch every such cut bond is a
    // window contact between its two base fragments, exactly like the static window (fragWindowEdges): separated weight
    // lambda = prod L(s_p), L = smootherstep from s = 1 (L = 0, the merged corner = the unsplit fragmentation, i.e. the
    // variants of the step before) to s = s_max (L = 1, the hard split). Only pairs of the master's bond list qualify, so a
    // pair that was never bonded is never merged (as in the base fragmentation itself). Hydrogens keep their own rule
    // (proton edges or the plain cut). Off: heavy_edges stays empty and every line below runs as before.
    // Eligibility (m_frag_heavy_eligible): a bond the master FORMS inside the window would enter with lambda < 1, i.e. as a
    // jump (measured: O-O formations in hot water, Q14 K2); such a bond keeps the hard rule until it has once been
    // compressed to s <= 1. Seeded with the bonds of the first evaluated topology (a fresh -sp blends its own bonds).
    std::vector<FragEdge> heavy_edges;
    if (react_ens && m_parameters.value("react_frag_heavy_split_blend", false)) {   // fallback == PARAM default (gfnff.h)
        const double hs_max = m_parameters.value("react_frag_heavy_split_s_max", 1.25);   // > 1 checked in the constructor
        std::set<std::pair<int, int>> bonded;
        for (int i = 0; i < m_atomcount; ++i) {
            if (m_atoms[i] == 1) continue;
            for (int j : topo.nb_full[i]) {
                if (j <= i || j >= m_atomcount || m_atoms[j] == 1) continue;
                bonded.insert({ i, j });
                if (!m_frag_heavy_seeded || pairVectorBohr(i, j).norm() <= fragPass1Threshold(i, j))
                    m_frag_heavy_eligible.insert({ i, j });
            }
        }
        m_frag_heavy_seeded = true;
        for (auto it = m_frag_heavy_eligible.begin(); it != m_frag_heavy_eligible.end();)
            it = bonded.count(*it) ? std::next(it) : m_frag_heavy_eligible.erase(it);   // broken by the master
        std::map<std::pair<int, int>, FragEdge> by_pair;
        for (const auto& pr : m_frag_heavy_eligible) {
            const int i = pr.first, j = pr.second;
            const int fi = fraglist[i] - 1, fj = fraglist[j] - 1;
            if (fi == fj || fi < 0 || fj < 0) continue;      // still bonded in the base, or bridged by another path
            const double r = pairVectorBohr(i, j).norm();     // minimum image with a cell (A4c)
            const double thr = fragPass1Threshold(i, j);
            if (thr <= 0.0 || r >= hs_max * thr) continue;    // beyond the window: the hard split, L = 1
            double L, dL;
            fragWindowL(r / thr, hs_max, L, dL);
            const auto key = std::make_pair(std::min(fi, fj), std::max(fi, fj));
            FragEdge& e = by_pair[key];
            e.f = key.first;
            e.g = key.second;
            e.contacts.push_back({ i, j, thr, L, dL });
        }
        for (auto& kv : by_pair) {
            FragEdge e = std::move(kv.second);
            e.lambda = 1.0;
            for (const auto& c : e.contacts) e.lambda *= c.L;
            heavy_edges.push_back(std::move(e));
        }
    }
    // frag_charge_counterion (Claude Generated, Dec 22, 2026, RWP-Q Q55, opt-in; fallback == PARAM default in gfnff.h, no
    // member: plugin ABI unchanged). A neutral system enters the ensemble only with the switch and only when the base
    // fragmentation holds an isolated halogen or alkali atom; otherwise the master energy is returned as before.
    const bool counterion = m_parameters.value("frag_charge_counterion", false);
    if (m_charge == 0) {
        bool any_ion = false;
        if (counterion) {
            std::vector<int> natom_f(F, 0), z_f(F, 0);
            for (int i = 0; i < m_atomcount; ++i) {
                ++natom_f[fraglist[i] - 1];
                z_f[fraglist[i] - 1] = m_atoms[i];
            }
            for (int f = 0; f < F && !any_ion; ++f)
                any_ion = natom_f[f] == 1 && counterionCharge(z_f[f]) != 0;
        }
        if (!any_ion) {
            m_frag_prev_weights.clear();   // no blend in this call: a later plan-change line must not compare against it
            return e_master;
        }
    }
    // exactly the master's own charge model -> nothing to blend (bit-identical to the reference)
    if (F < 2 && topo.nfrag < 2)
        return e_master;

    // ---- contact edges inside the window -------------------------------------------------
    std::vector<FragEdge> edges = proton_mode ? std::move(proton_edges) : fragWindowEdges(fraglist, F);
    const int n_proton_edges = proton_mode ? static_cast<int>(edges.size()) : 0;
    if (!heavy_edges.empty()) {
        // Q14: a fragment pair that the static window (s_max > 1) already joins keeps that edge; proton edges never coincide
        std::set<std::pair<int, int>> have;
        if (!proton_mode)
            for (const auto& e : edges) have.insert({ std::min(e.f, e.g), std::max(e.f, e.g) });
        for (auto& e : heavy_edges)
            if (!have.count({ e.f, e.g })) edges.push_back(std::move(e));
    }
    // frag_charge_window_bonds (Claude Generated, Dec 5, 2026, RWP3b): one blended contact per window PAIR instead of per
    // fragment pair, lambda_p = L(s_p). A corner then says for every window pair whether it is bonded (bit set) or not, and
    // its variant gets exactly that bond membership in both q-loop passes. With one window pair per fragment pair the
    // corner weights are those of the per-fragment-pair edges (lambda = product of the L).
    const bool window_bonds = m_frag_window_bonds && !proton_mode && m_topology_mode != "react";
    if (window_bonds) {
        std::vector<FragEdge> per_pair;
        for (const auto& e : edges)
            for (const auto& c : e.contacts) {
                FragEdge pe;
                pe.f = e.f;
                pe.g = e.g;
                pe.contacts = { c };
                pe.lambda = c.L;
                per_pair.push_back(std::move(pe));
            }
        edges = std::move(per_pair);
    }
    if (static_cast<int>(edges.size()) > m_frag_max_edges && proton_mode && static_cast<int>(edges.size()) > n_proton_edges) {
        // Q14 (react_frag_heavy_split_blend with proton edges): the heavy-atom contacts are kept first (the most merged,
        // lowest lambda, if they alone exceed the limit; a dropped one counts as separated, as in the plain window); the
        // remaining slots take the most mixed proton edges, a dropped proton edge stays with its closest partner.
        std::vector<FragEdge> pe(std::make_move_iterator(edges.begin()), std::make_move_iterator(edges.begin() + n_proton_edges));
        std::vector<FragEdge> he(std::make_move_iterator(edges.begin() + n_proton_edges), std::make_move_iterator(edges.end()));
        std::stable_sort(he.begin(), he.end(), [](const FragEdge& a, const FragEdge& b) { return a.lambda < b.lambda; });
        if (static_cast<int>(he.size()) > m_frag_max_edges) he.resize(m_frag_max_edges);
        const size_t keep_p = static_cast<size_t>(m_frag_max_edges) - he.size();
        std::stable_sort(pe.begin(), pe.end(), [](const FragEdge& a, const FragEdge& b) { return std::abs(a.lambda - 0.5) < std::abs(b.lambda - 0.5); });
        for (size_t e = keep_p; e < pe.size(); ++e)
            for (int i = 0; i < m_atomcount; ++i)
                if (fraglist[i] - 1 == pe[e].f) fraglist[i] = pe[e].alt + 1;   // H joins A
        if (pe.size() > keep_p) pe.resize(keep_p);
        std::map<int, int> relab;
        for (int i = 0; i < m_atomcount; ++i)
            if (!relab.count(fraglist[i])) relab.emplace(fraglist[i], static_cast<int>(relab.size()) + 1);
        for (int i = 0; i < m_atomcount; ++i) fraglist[i] = relab[fraglist[i]];
        edges.clear();
        for (auto& e : pe) { e.f = relab[e.f + 1] - 1; e.g = relab[e.g + 1] - 1; e.alt = relab[e.alt + 1] - 1; edges.push_back(std::move(e)); }
        for (auto& e : he) {
            e.f = relab[e.f + 1] - 1; e.g = relab[e.g + 1] - 1;
            if (e.f != e.g) edges.push_back(std::move(e));   // cannot coincide (only H moved), kept as a guard
        }
        F = static_cast<int>(relab.size());
        if (!m_frag_warned_edges) {
            CurcumaLogger::warn(fmt::format("GFNFF react_frag_heavy_split_blend: more window contacts than frag_charge_max_edges ({}); "
                                            "heavy-atom contacts kept first, the least mixed bridging hydrogens stay with their closest partner",
                m_frag_max_edges));
            m_frag_warned_edges = true;
        }
    } else if (static_cast<int>(edges.size()) > m_frag_max_edges) {
        // proton edges: keep the most mixed (lambda closest to 1/2); a dropped one stays with its closest partner
        if (proton_mode) {
            std::stable_sort(edges.begin(), edges.end(), [](const FragEdge& a, const FragEdge& b) { return std::abs(a.lambda - 0.5) < std::abs(b.lambda - 0.5); });
            for (size_t e = m_frag_max_edges; e < edges.size(); ++e)
                for (int i = 0; i < m_atomcount; ++i)
                    if (fraglist[i] - 1 == edges[e].f) fraglist[i] = edges[e].alt + 1;   // H joins A
            edges.resize(m_frag_max_edges);
            std::map<int, int> relab;                                                    // compact the labels again
            for (int i = 0; i < m_atomcount; ++i)
                if (!relab.count(fraglist[i])) relab.emplace(fraglist[i], static_cast<int>(relab.size()) + 1);
            for (int i = 0; i < m_atomcount; ++i) fraglist[i] = relab[fraglist[i]];
            for (auto& e : edges) { e.f = relab[e.f + 1] - 1; e.g = relab[e.g + 1] - 1; e.alt = relab[e.alt + 1] - 1; }
            F = static_cast<int>(relab.size());
            if (!m_frag_warned_edges) {
                CurcumaLogger::warn(fmt::format("GFNFF react_frag_proton_assign: more bridging hydrogens than frag_charge_max_edges ({}); "
                                                "the least mixed stay with their closest partner (discontinuous where they re-enter)", m_frag_max_edges));
                m_frag_warned_edges = true;
            }
        } else
            std::stable_sort(edges.begin(), edges.end(), [](const FragEdge& a, const FragEdge& b) { return a.lambda < b.lambda; });
        if (!m_frag_warned_edges) {
            CurcumaLogger::warn(fmt::format("GFNFF frag_charge_model ensemble: {} fragment contacts inside the window, blending the {} closest "
                                            "(frag_charge_max_edges); the rest are treated as separated",
                edges.size(), m_frag_max_edges));
            m_frag_warned_edges = true;
        }
        edges.resize(m_frag_max_edges);
    }
    // ---- frag_charge_counterion, contact guard (Claude Generated, Dec 22, 2026, RWP-Q Q56; test_cases/revgfnff_q56/PREREG.md) ----
    // An isolated halogen / alkali atom X inside the bonding window of a heavy non-metal atom j (s = r / r_thr between 1 and
    // frag_charge_counterion_s_max) is not a free ion: lambda_X = prod_j L(s_Xj) is one more blended contact. Bit unset
    // (weight lambda_X): X is pre-assigned as above; bit set (weight 1 - lambda_X): X is left to the old rule. The edge joins
    // no fragments (f == g), so the corner's groups are unchanged; its gradient is the ordinary contact term below.
    std::vector<int> guard_frag(edges.size(), -1);   // per edge: base fragment of the guarded atom, -1 = ordinary contact
    if (counterion) {
        const double sc = m_parameters.value("frag_charge_counterion_s_max", 1.25);   // fallback == PARAM default (gfnff.h)
        if (sc > 1.0) {
            std::vector<int> natom_f(F, 0);
            for (int i = 0; i < m_atomcount; ++i) ++natom_f[fraglist[i] - 1];
            std::vector<FragEdge> ge;
            for (int i = 0; i < m_atomcount; ++i) {
                if (natom_f[fraglist[i] - 1] != 1 || counterionCharge(m_atoms[i]) == 0) continue;
                FragEdge e;
                e.f = e.g = fraglist[i] - 1;
                e.lambda = 1.0;
                for (int j = 0; j < m_atomcount; ++j) {
                    const int zj = m_atoms[j];
                    if (j == i || zj == 1 || (zj >= 1 && zj <= 86 && PeriodicTable::getMetalType(zj) != 0)) continue;
                    const double thr = fragPass1Threshold(i, j);
                    if (thr <= 0.0) continue;
                    const double r = pairVectorBohr(i, j).norm();
                    if (r >= sc * thr) continue;
                    double L, dL;
                    fragWindowL(r / thr, sc, L, dL);
                    e.contacts.push_back({ i, j, thr, L, dL });
                    e.lambda *= L;
                }
                if (!e.contacts.empty()) ge.push_back(std::move(e));
            }
            constexpr size_t max_guard = 4;
            if (ge.size() > max_guard) {
                std::stable_sort(ge.begin(), ge.end(), [](const FragEdge& x, const FragEdge& y) { return x.lambda < y.lambda; });
                ge.resize(max_guard);
                if (!m_frag_warned_edges) {
                    CurcumaLogger::warn("GFNFF frag_charge_counterion: more than 4 atomic ions inside a bonding window; the 4 closest are "
                                        "blended, the others count as free ions");
                    m_frag_warned_edges = true;
                }
            }
            for (auto& e : ge) {
                guard_frag.push_back(e.f);
                edges.push_back(std::move(e));
            }
        }
    }
    const int k = static_cast<int>(edges.size());

    // ---- free single-constraint Phase-1 charges (placement pre-selection only) ------------
    auto freeCharges = [&]() -> const Vector& {
        if (m_frag_free_q.size() == m_atomcount)
            return m_frag_free_q;
        EEQSolver::TopologyInput ti;
        ti.neighbor_lists = topo.neighbor_lists;
        ti.nfrag = 1;
        ti.fraglist.assign(m_atomcount, 1);
        ti.qfrag = { static_cast<double>(m_charge) };
        ti.itag = topo.itag;
        ti.covalent_radii.resize(m_atomcount);
        for (int i = 0; i < m_atomcount; ++i) {
            const int z = m_atoms[i];
            ti.covalent_radii[i] = (z >= 1 && z <= static_cast<int>(GFNFFParameters::covalent_radii.size()))
                ? GFNFFParameters::covalent_radii[z - 1] : 1.0;
        }
        FragQuiet quiet(0);
        m_eeq_solver->invalidateCholeskyCache();
        m_frag_free_q = m_eeq_solver->calculateTopologyCharges(m_atoms, m_geometry_bohr, m_charge,
            topo.coordination_numbers, ti, true, threadPool(), m_threads);
        m_eeq_solver->invalidateCholeskyCache();
        m_eeq_solver->invalidateMatrixCache();
        if (m_frag_free_q.size() != m_atomcount)
            m_frag_free_q = Vector::Zero(m_atomcount);
        return m_frag_free_q;
    };

    const int nq = std::abs(m_charge);
    const double unit = (m_charge > 0) ? 1.0 : -1.0;

    // ---- enumerate corners and placements --------------------------------------------------
    // Placement rule (FRAG_CHARGE_STATUS.md section 2): GFN-FF's absolute energies of differently
    // charged fragments are NOT comparable (its "electron affinities" are -554 .. -648 kcal/mol and
    // ordered C6H6 > CH4 > Cl > H2O > F), so the carrier is chosen by chemistry, not by energy:
    //   1. parity: no group stripped of all its electrons if avoidable, then the fewest
    //      odd-electron (radical) groups - a closed-shell ion next to closed-shell neutrals always
    //      wins (H3O+ in water, formate...HF, Cl- + CH4);
    //   2. among those, classes of chemically identical carriers (same element multiset and charge)
    //      are weighted by the free single-constraint Phase-1 EEQ charge they carry (topology
    //      constant, index-free): Omega = softmax(S / sigma);
    //   3. within a class (e.g. the two ends of a symmetric X...X- pair) the members are weighted by
    //      their energies, softmax(-E/tau): there the fragment biases cancel and the energy only
    //      measures the environment.
    struct Place { int variant; int cls; double Omega; };
    std::vector<double> Wc;                                   // weight per active corner
    std::vector<unsigned> corner_mask;
    std::vector<std::vector<Place>> corner_uses;              // per active corner
    const Vector& qfree = freeCharges();
    // A one-group corner of a one-fragment master IS the master's own evaluation: reuse it
    // (exact, and saves one full GFN-FF evaluation per step).
    int master_idx = -1;
    if (topo.nfrag == 1) {
        for (int v = 0; v < static_cast<int>(m_frag_variants.size()); ++v)
            if (m_frag_variants[v].key == "master") master_idx = v;
        if (master_idx < 0) {
            FragVariant mv;
            mv.key = "master";
            m_frag_variants.push_back(std::move(mv));
            master_idx = static_cast<int>(m_frag_variants.size()) - 1;
        }
    }
    // ---- active corners and the variant memory budget (Claude Generated, Oct 2026) ------------
    // Each variant is a complete GFNFF instance: measured 64-74 bytes * N^2 (VmRSS per variant,
    // N = 2822: ~0.5 GB, N = 6200: ~2.6 GB), estimated as 72 bytes * N^2. The budget
    // frag_charge_variant_memory_mb gives the number of variants held at once (>= 1); placements
    // per corner and, if needed, the lightest corners are cut to fit (warning once).
    std::vector<unsigned> act_mask;
    std::vector<double> act_W;
    for (unsigned mask = 0; mask < (1u << k); ++mask) {
        double W = 1.0;
        for (int e = 0; e < k; ++e)
            W *= ((mask >> e) & 1u) ? (1.0 - edges[e].lambda) : edges[e].lambda;
        if (W <= 0.0)
            continue;   // exact: a corner with W = 0 has dW/dx = 0 too (smootherstep is C2 at both ends)
        act_mask.push_back(mask);
        act_W.push_back(W);
    }
    const double variant_bytes = std::max(1.0, 72.0 * static_cast<double>(m_atomcount) * static_cast<double>(m_atomcount));
    const double budget_bytes = static_cast<double>(m_frag_variant_memory_mb) * 1024.0 * 1024.0;
    const int max_held = static_cast<int>(std::min(1.0e6, std::max(1.0, std::floor(budget_bytes / variant_bytes))));
    std::vector<char> act_use(act_mask.size(), 1);
    bool mem_limited = false;
    if (static_cast<int>(act_mask.size()) > max_held) {
        // keep the max_held heaviest corners (ties: lower mask); the rest is renormalised away (Wok)
        std::vector<size_t> order(act_mask.size());
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(), [&](size_t x, size_t y) { return act_W[x] > act_W[y]; });
        std::fill(act_use.begin(), act_use.end(), 0);
        for (int i = 0; i < max_held; ++i) act_use[order[i]] = 1;
        mem_limited = true;
    }
    const int n_corners = std::min(static_cast<int>(act_mask.size()), max_held);
    const int max_place = std::max(1, std::min(m_frag_max_placements, n_corners > 0 ? max_held / n_corners : max_held));

    // ---- plan: the placements every corner needs, before any variant is built ----------------
    // Claude Generated (Oct 2026): ea added to the merge of the Oct-2026 bounded-selection
    // refactor with the Sep-2026 frag_charge_atomic_ea feature (I2_CLF_STATUS.md) - see its use
    // below, right after the memory-budget placement cut.
    struct Cand { std::vector<double> qg; int radicals; double S; std::string cls; double ea; };
    struct CornerPlan {
        unsigned mask = 0;
        double W = 0.0;
        int G = 0;
        bool master = false;                 // the one-group corner of a one-fragment master
        std::vector<int> group_of_atom;
        std::vector<Cand> kept;
        std::map<std::string, double> cls_W;
        std::map<std::string, int> cls_id;
        std::vector<std::string> keys;       // per kept candidate, "" = negligible class (skipped)
        std::set<std::pair<int, int>> force_on, force_off;   // frag_charge_window_bonds (Dec 5, 2026)
    };
    std::vector<CornerPlan> plans;
    int ci_corners = 0, ci_ions = 0;   // frag_charge_counterion: corners that use the pre-assigned placements, ions in the last one
    for (size_t ci = 0; ci < act_mask.size(); ++ci) {
        if (!act_use[ci])
            continue;
        const unsigned mask = act_mask[ci];
        // groups = connected components of the merged edges over the base fragments
        std::vector<int> parent(F);
        std::iota(parent.begin(), parent.end(), 0);
        std::function<int(int)> root = [&](int a) { return parent[a] == a ? a : (parent[a] = root(parent[a])); };
        for (int e = 0; e < k; ++e)
            if ((mask >> e) & 1u)
                parent[root(edges[e].f)] = root(edges[e].g);
            else if (edges[e].alt >= 0)
                parent[root(edges[e].f)] = root(edges[e].alt);   // proton edge, bit unset: the closest partner's fragment
        std::vector<int> gid(F, -1);
        std::map<int, int> rootg;
        for (int f = 0; f < F; ++f) {
            const int r = root(f);
            auto it = rootg.find(r);
            if (it == rootg.end())
                it = rootg.emplace(r, static_cast<int>(rootg.size())).first;
            gid[f] = it->second;
        }
        const int G = static_cast<int>(rootg.size());
        std::vector<int> group_of_atom(m_atomcount);
        std::vector<long> nelec(G, 0);                        // electrons of the NEUTRAL group
        std::vector<double> qfree_g(G, 0.0);
        std::vector<std::vector<int>> zlist(G);
        for (int i = 0; i < m_atomcount; ++i) {
            const int g = gid[fraglist[i] - 1];
            group_of_atom[i] = g + 1;
            nelec[g] += m_atoms[i];
            qfree_g[g] += qfree(i);
            zlist[g].push_back(m_atoms[i]);
        }
        for (auto& z : zlist) std::sort(z.begin(), z.end());

        // placements: minimum rank, then at most frag_charge_max_placements by the free-charge
        // score S. rank = bare_nuclei * (G + 1) + radicals: a placement that strips a group of ALL
        // its electrons (a bare proton next to CO in a pass-2-split CH2O2+) is never preferred to
        // one that does not, whatever the radical count; then the fewest odd-electron groups.
        // fragSelectPlacements() gives the list of the former full enumeration (same members,
        // same order) without enumerating all C(nq+G-1, nq) compositions (Oct 2026).
        std::vector<std::vector<int>> comps;
        bool exact_tiebreak = true;
        bool enumerate = m_frag_enumerate;
        if (enumerate) {
            double ncomp = 1.0;
            for (int t = 1; t <= nq; ++t) ncomp = ncomp * (G - 1 + t) / t;
            if (ncomp > 2.0e6) {
                if (!m_frag_warned_select) {
                    CurcumaLogger::warn(fmt::format("GFNFF frag_charge_enumerate: {:.3g} charge distributions over {} groups exceed the "
                                                    "enumeration limit (2e6) - using the bounded selection", ncomp, G));
                    m_frag_warned_select = true;
                }
                enumerate = false;
            }
        }
        if (nq == 0)
            comps.assign(1, std::vector<int>(G, 0));   // neutral system (frag_charge_counterion only): every group 0
        else if (enumerate)
            comps = fragEnumeratePlacements(nq, unit, nelec, qfree_g, m_frag_max_placements);
        else
            comps = fragSelectPlacements(nq, unit, nelec, qfree_g, m_frag_max_placements, &exact_tiebreak);
        if (!exact_tiebreak && !m_frag_warned_select) {
            CurcumaLogger::warn("GFNFF frag_charge_model ensemble: many placements with free-charge scores equal within rounding; "
                                "their tie order may differ from the full enumeration");
            m_frag_warned_select = true;
        }
        // ---- frag_charge_counterion (Claude Generated, Dec 22, 2026, RWP-Q Q55; test_cases/revgfnff_q55/PREREG.md) ----
        // The rule above places |Q| units of ONE sign and ranks by parity, so a free Cl- in a cationic cluster comes out as
        // Cl+ (16 electrons, even) and the chain loses two units. Here every one-atom group of a halogen (alkali metal) is
        // fixed at -1 (+1), the remaining charge Q' = Q - sum z goes over the other groups by the unchanged rule, and the
        // result is used when its atom-aware open-shell count (counterionRankTerm) is strictly lower than that of the old
        // placements. A tie keeps the old placements, so a run in which the rule does not act is unchanged.
        std::vector<std::vector<int>> ci_q;       // accepted placements, signed integer charge per group
        std::vector<double> ci_S;                 // their free-charge scores (rest groups only; the ions are common to all)
        if (counterion) {
            std::vector<int> zion(G, 0);
            int nion = 0, qion = 0;
            // Q56 contact guard: an atom whose guard bit is set in this corner is not pre-assigned
            std::vector<char> bound(G, 0);
            for (int e = 0; e < k; ++e)
                if (guard_frag[e] >= 0 && ((mask >> e) & 1u)) bound[gid[guard_frag[e]]] = 1;
            for (int g = 0; g < G; ++g)
                if (zlist[g].size() == 1 && !bound[g] && (zion[g] = counterionCharge(zlist[g][0])) != 0) {
                    ++nion;
                    qion += zion[g];
                }
            const int qrest = m_charge - qion, nrest_all = G - nion;
            // Q56 host filter: a positive rest charge is placed over the rest groups with a host atom only (the others stay 0)
            std::vector<int> rest;
            std::vector<long> nelec_r;
            std::vector<double> qfree_r;
            for (int g = 0; g < G; ++g) {
                if (zion[g] != 0) continue;
                if (qrest > 0) {
                    bool host = false;
                    for (int z : zlist[g]) host = host || counterionHostAtom(z);
                    if (!host) continue;
                }
                rest.push_back(g);
                nelec_r.push_back(nelec[g]);
                qfree_r.push_back(qfree_g[g]);
            }
            const int nrest = static_cast<int>(rest.size());
            if (nion > 0 && !(nrest_all == 0 && qrest != 0) && !(nrest == 0 && qrest != 0)) {
                const int nq_r = std::abs(qrest);
                const double unit_r = (qrest > 0) ? 1.0 : -1.0;
                std::vector<std::vector<int>> comps_r;
                if (nrest == 0 || nq_r == 0)
                    comps_r.assign(1, std::vector<int>(nrest, 0));
                else
                    comps_r = fragSelectPlacements(nq_r, unit_r, nelec_r, qfree_r, m_frag_max_placements, nullptr);
                auto rankOf = [&](const std::vector<int>& q) {
                    int r = 0;
                    for (int g = 0; g < G; ++g) r += counterionRankTerm(nelec[g], q[g], zlist[g].size() == 1, G);
                    return r;
                };
                int r_old = std::numeric_limits<int>::max(), r_new = std::numeric_limits<int>::max();
                for (const auto& cmp : comps) {
                    std::vector<int> q(G);
                    for (int g = 0; g < G; ++g) q[g] = static_cast<int>(unit) * cmp[g];
                    r_old = std::min(r_old, rankOf(q));
                }
                std::vector<std::vector<int>> q_new;
                std::vector<double> S_new;
                for (const auto& cr : comps_r) {
                    std::vector<int> q(zion);
                    double S = 0.0;
                    for (int n = 0; n < nrest; ++n) {
                        q[rest[n]] = static_cast<int>(unit_r) * cr[n];
                        if (nq_r > 0) S += fragScoreTerm(unit_r, cr[n], qfree_r[n], nq_r);
                    }
                    r_new = std::min(r_new, rankOf(q));
                    q_new.push_back(std::move(q));
                    S_new.push_back(S);
                }
                if (!q_new.empty() && r_new < r_old) {
                    ci_q = std::move(q_new);
                    ci_S = std::move(S_new);
                    ++ci_corners;
                    ci_ions = nion;
                }
            }
        }
        std::vector<Cand> kept;
        for (size_t n = 0; n < ci_q.size(); ++n) {   // counter-ion placements (empty unless the rule was accepted)
            Cand c;
            c.qg.assign(G, 0.0);
            c.radicals = 0;
            c.S = ci_S[n];
            c.ea = std::numeric_limits<double>::quiet_NaN();
            std::vector<std::string> parts;
            for (int g = 0; g < G; ++g) {
                c.qg[g] = static_cast<double>(ci_q[n][g]);
                c.radicals += counterionRankTerm(nelec[g], ci_q[n][g], zlist[g].size() == 1, G);
                if (ci_q[n][g] != 0) {
                    std::string zs = fmt::format("{:+d}:", ci_q[n][g]);
                    for (int z : zlist[g]) zs += fmt::format("{}.", z);
                    parts.push_back(zs);
                }
            }
            std::sort(parts.begin(), parts.end());
            for (const auto& ps : parts) c.cls += ps + "/";
            kept.push_back(std::move(c));
        }
        if (!ci_q.empty())
            comps.clear();   // the old placements are not used in this corner
        for (const auto& cmp : comps) {
            Cand c;
            c.qg.assign(G, 0.0);
            c.radicals = 0;
            c.S = 0.0;
            c.ea = std::numeric_limits<double>::quiet_NaN();   // atomic EA of a single-atom -1 carrier
            std::vector<std::string> parts;
            for (int g = 0; g < G; ++g) {
                c.qg[g] = unit * cmp[g];
                c.radicals += fragRankTerm(nelec[g], unit, cmp[g], G);
                if (nq > 0)   // nq == 0 only with frag_charge_counterion (neutral system): score 0
                    c.S += fragScoreTerm(unit, cmp[g], qfree_g[g], nq);
                // frag_charge_atomic_ea (Sep 2026, opt-in, I2_CLF_STATUS.md), kept across the
                // Oct 2026 bounded-selection refactor: see the use_ea branch below.
                if (m_charge == -1 && cmp[g] == 1 && zlist[g].size() == 1)
                    c.ea = atomicElectronAffinityEV(zlist[g][0]);
                if (cmp[g] != 0) {
                    std::string zs = fmt::format("{:+d}:", static_cast<int>(c.qg[g]));
                    for (int z : zlist[g]) zs += fmt::format("{}.", z);
                    parts.push_back(zs);
                }
            }
            std::sort(parts.begin(), parts.end());
            for (const auto& ps : parts) c.cls += ps + "/";
            kept.push_back(std::move(c));
        }
        // memory budget: fewer placements per corner, the lowest score S dropped first - exactly
        // what frag_charge_max_placements = max_place would select
        if (static_cast<int>(kept.size()) > max_place) {
            std::stable_sort(kept.begin(), kept.end(), [](const Cand& x, const Cand& y) { return x.S > y.S; });
            kept.resize(max_place);
            mem_limited = true;
        }
        // class weights Omega = softmax(S_class / sigma), S_class = max over its members
        // opt-in frag_charge_atomic_ea (I2_CLF_STATUS.md): when EVERY kept candidate puts the -1 on
        // one single atom with a tabulated EA, rank by that EA instead (the asymptote gap of
        // A- + B vs A + B- is exactly EA(B) - EA(A)); otherwise the free-charge rule below.
        bool use_ea = m_frag_atomic_ea && !kept.empty();
        for (const auto& c : kept)
            if (!std::isfinite(c.ea)) use_ea = false;
        const double sig = use_ea ? m_frag_ea_sigma : m_frag_sigma;
        std::map<std::string, double> cls_S;
        for (const auto& c : kept) {
            const double sc = use_ea ? c.ea : c.S;
            auto it = cls_S.find(c.cls);
            if (it == cls_S.end()) cls_S[c.cls] = sc;
            else it->second = std::max(it->second, sc);
        }
        double smax = -std::numeric_limits<double>::infinity();
        for (const auto& kv : cls_S) smax = std::max(smax, kv.second);
        std::map<std::string, double> cls_W;
        std::map<std::string, int> cls_id;
        double zc = 0.0;
        for (const auto& kv : cls_S) { cls_W[kv.first] = std::exp((kv.second - smax) / sig); zc += cls_W[kv.first]; }
        for (auto& kv : cls_W) { kv.second /= zc; cls_id.emplace(kv.first, static_cast<int>(cls_id.size())); }

        CornerPlan plan;
        plan.mask = mask;
        plan.W = act_W[ci];
        plan.G = G;
        // frag_charge_window_bonds: the corner fixes the membership of its window pairs; the master's own bond list was
        // perceived freely, so it is reused only when there is no window pair (Dec 5, 2026)
        if (G == 1 && master_idx >= 0 && !(window_bonds && k > 0)) {
            plan.master = true;
            kept.clear();
        }
        std::string gkey = "a";
        for (int i = 0; i < m_atomcount; ++i)
            gkey += fmt::format(",{}", group_of_atom[i]);
        if (window_bonds && k > 0) {
            for (int e = 0; e < k; ++e) {
                if (guard_frag[e] >= 0) continue;   // Q56 contact guard: not a bond-membership contact
                const auto& c = edges[e].contacts.front();
                const auto pr = std::make_pair(std::min(c.i, c.j), std::max(c.i, c.j));
                if ((mask >> e) & 1u) plan.force_on.insert(pr);
                else plan.force_off.insert(pr);
                gkey += fmt::format("{}{}-{}", ((mask >> e) & 1u) ? "|+" : "|-", pr.first, pr.second);
            }
        }
        for (const auto& c : kept) {
            std::string key;
            if (cls_W[c.cls] >= 1e-14) {   // negligible class: not worth a GFN-FF evaluation (weight is a topology constant)
                key = gkey + "|q";
                for (int g = 0; g < G; ++g)
                    key += fmt::format(",{}", static_cast<int>(c.qg[g]));
            }
            plan.keys.push_back(std::move(key));
        }
        plan.group_of_atom = std::move(group_of_atom);
        plan.kept = std::move(kept);
        plan.cls_W = std::move(cls_W);
        plan.cls_id = std::move(cls_id);
        plans.push_back(std::move(plan));
    }
    // Q56 contact guard: when every corner ends with the same placements (the guard changes nothing, e.g. the host filter
    // has rejected the pre-assignment anyway) they are evaluated as ONE corner of weight 1, so the result is bitwise the
    // one without the guard and the contact term of the gradient vanishes exactly.
    if (counterion && plans.size() > 1) {
        bool has_guard = false;
        for (int e = 0; e < k; ++e) has_guard = has_guard || guard_frag[e] >= 0;
        bool same = has_guard;
        for (size_t n = 1; same && n < plans.size(); ++n)
            same = plans[n].keys == plans[0].keys && plans[n].master == plans[0].master && plans[n].cls_W == plans[0].cls_W;
        if (same) {
            plans.resize(1);
            plans[0].W = 1.0;
        }
    }
    // frag_charge_counterion: a neutral system in which no corner accepted the pre-assignment keeps the master energy
    // (its all-neutral placement is the master's own charge model; no variant is built, the result is bitwise unchanged)
    if (m_charge == 0 && ci_corners == 0) {
        m_frag_prev_weights.clear();
        return e_master;
    }
    if (mem_limited && !m_frag_warned_memory) {
        CurcumaLogger::warn(fmt::format("GFNFF frag_charge_model ensemble: the charge variants of {} atoms (~{:.0f} MB each) exceed "
                                        "frag_charge_variant_memory_mb = {}; evaluating {} corner(s) with at most {} placement(s) each "
                                        "instead of {} corner(s) x {}",
            m_atomcount, variant_bytes / (1024.0 * 1024.0), m_frag_variant_memory_mb, n_corners, max_place, act_mask.size(),
            m_frag_max_placements));
        m_frag_warned_memory = true;
    }

    // ---- plan only (GPU wrapper): report what would be evaluated, build nothing ----------------
    // Claude Generated (Nov 2026, GPU frag-charge placement). A variant is a distinct non-empty key; a master
    // corner counts once. The single-variant case is exact: a = W * Omega * omega = 1 * 1 * 1 and the window
    // term is empty (k = 0), so E = E_variant, dE/dx = dE_variant/dx and the charges are the variant's.
    if (plan_only) {
        plan_only->fragments = F;
        plan_only->window_contacts = k;
        plan_only->corners = static_cast<int>(plans.size());
        std::set<std::string> uniq;
        const CornerPlan* single = nullptr;
        int single_n = -1;
        for (const auto& pl : plans) {
            if (pl.master)
                plan_only->master_corner = true;
            for (size_t n = 0; n < pl.keys.size(); ++n)
                if (!pl.keys[n].empty() && uniq.insert(pl.keys[n]).second) {
                    single = &pl;
                    single_n = static_cast<int>(n);
                }
        }
        plan_only->variants = static_cast<int>(uniq.size()) + (plan_only->master_corner ? 1 : 0);
        if (plan_only->variants == 1 && !plan_only->master_corner && single && k == 0 && plans.size() == 1) {
            plan_only->group_of_atom = single->group_of_atom;
            plan_only->qgroup = single->kept[single_n].qg;
            plan_only->key = single->keys[single_n];
        }
        return e_master;
    }

    // ---- release variants this step does not need, if keeping them would exceed the budget -----
    {
        std::set<std::string> needed_keys;
        for (const auto& pl : plans)
            for (const auto& key : pl.keys)
                if (!key.empty()) needed_keys.insert(key);
        int held = 0, held_unneeded = 0;
        std::set<std::string> present;
        for (const auto& v : m_frag_variants)
            if (v.ff) {
                ++held;
                present.insert(v.key);
                if (!needed_keys.count(v.key)) ++held_unneeded;
            }
        int to_build = 0;
        for (const auto& key : needed_keys)
            if (!present.count(key)) ++to_build;
        if (held_unneeded > 0 && held + to_build > max_held) {
            m_frag_variants.erase(std::remove_if(m_frag_variants.begin(), m_frag_variants.end(),
                                      [&](const FragVariant& v) { return v.ff && !needed_keys.count(v.key); }),
                m_frag_variants.end());
            master_idx = -1;
            for (int v = 0; v < static_cast<int>(m_frag_variants.size()); ++v)
                if (m_frag_variants[v].key == "master") master_idx = v;
        }
    }

    // ---- build the variants and the corner list --------------------------------------------
    for (const auto& pl : plans) {
        std::vector<Place> uses;
        if (pl.master)
            uses.push_back({ master_idx, 0, 1.0 });
        for (size_t n = 0; n < pl.kept.size(); ++n) {
            const Cand& c = pl.kept[n];
            const std::string& key = pl.keys[n];
            if (key.empty())
                continue;
            GFNFF* ff = fragVariant(key, pl.group_of_atom, pl.G, c.qg, &pl.force_on, &pl.force_off);
            if (!ff)
                continue;
            for (int v = 0; v < static_cast<int>(m_frag_variants.size()); ++v)
                if (m_frag_variants[v].key == key) { uses.push_back({ v, pl.cls_id.at(c.cls), pl.cls_W.at(c.cls) }); break; }
        }
        if (uses.empty())
            continue;
        Wc.push_back(pl.W);
        corner_mask.push_back(pl.mask);
        corner_uses.push_back(std::move(uses));
    }
    if (Wc.empty()) {
        CurcumaLogger::warn("GFNFF frag_charge_model ensemble: no usable charge variant - keeping the reference energy");
        return e_master;
    }
    // renormalise only if a corner had to be dropped (a variant failed); otherwise sum W = 1
    const double Wsum = std::accumulate(Wc.begin(), Wc.end(), 0.0);

    // ---- evaluate the needed variants ------------------------------------------------------
    std::vector<char> needed(m_frag_variants.size(), 0);
    for (const auto& u : corner_uses)
        for (const auto& pl : u)
            needed[pl.variant] = 1;
    const Matrix geom_ang = m_geometry_bohr * BOHR_TO_ANGSTROM;
    struct VariantEvent { int variant; ReactEvent ev; };
    std::vector<VariantEvent> variant_events;
    ++m_frag_step;   // LRU clock of react_frag_max_variants (Nov 24, 2026); read by nothing numerical
    const bool jump_current = react_ens && m_parameters.value("react_frag_variant_jump_current", false);
    for (size_t v = 0; v < m_frag_variants.size(); ++v) {
        m_frag_variants[v].in_use = needed[v] != 0;
        if (!needed[v])
            continue;
        FragVariant& fv = m_frag_variants[v];
        const long prev_used = fv.last_used;   // Q13: evaluated in the preceding call? (react_frag_variant_jump_current)
        fv.last_used = m_frag_step;
        if (!fv.ff) {   // the master itself (see master_idx)
            fv.energy = e_master;
            fv.ok = std::isfinite(e_master) && !m_eeq_solve_failed;
            if (gradient)
                fv.gradient = m_gradient;
            fv.charges = m_charges;
            if (m_workspace)
                fv.comp = m_workspace->energyComponents();
            fv.csr_offset = m_csr_offset;   // rev_charge_state_ref: already inside e_master (Nov 21, 2026)
            fv.csr_feat = m_csr_feat;
            continue;
        }
        FragQuiet quiet(0);
        // charge_source method: the master's side method has just refreshed q2 at this geometry
        if (m_ext_charges && fv.ff->m_ext_charges)
            fv.ff->m_ext_charges->q2 = m_ext_charges->q2;
        fv.ff->UpdateMolecule(geom_ang);
        fv.energy = fv.ff->Calculation(gradient);
        fv.ok = std::isfinite(fv.energy) && !fv.ff->eeqSolveFailed();
        if (react_ens) {   // the variant's own react events (its log is silent); reported below with its weight
            // react_frag_variant_jump_current (Claude Generated, Dec 19, 2026, RWP-Q Q13): an idle variant (not evaluated in the
            // preceding call) measured its 'before' energy with the charges/CN of its last solve at another geometry, so its
            // dE_jump says nothing about the surface: report it as not measurable, like an event without a previous-step state.
            const bool stale = jump_current && prev_used != m_frag_step - 1;
            for (auto& ev : fv.ff->consumeReactEvents()) {
                if (stale)
                    ev.de_jump_eh = std::numeric_limits<double>::quiet_NaN();
                variant_events.push_back({ static_cast<int>(v), ev });
            }
        }
        if (gradient)
            fv.gradient = fv.ff->Gradient();
        fv.charges = fv.ff->Charges();
        if (fv.ff->m_workspace)
            fv.comp = fv.ff->m_workspace->energyComponents();
        fv.csr_offset = fv.ff->m_csr_offset;   // rev_charge_state_ref: inside fv.energy (Nov 21, 2026)
        fv.csr_feat = fv.ff->m_csr_feat;
    }
    // CURCUMA_FRAGENS_TRACE=N (Claude Generated, Nov 24, 2026): every N-th blend step one FRAGTRACE line on stderr with the
    // variant bookkeeping (entries, held instances, in use, distinct groupings, base fragments, released so far).
    // Diagnostics only, nothing numerical reads it (docs/REV_GFNFF_REACT_FRAG_ENSEMBLE.md, "Memory").
    {
        static const long trace_every = [] { const char* s = curcuma::gfnff::devopt("dev_fragens_trace"); return s ? std::atol(s) : 0L; }();
        if (trace_every > 0 && m_frag_step % trace_every == 0) {
            int held = 0, nneed = 0;
            std::set<std::string> groupings;
            for (size_t v = 0; v < m_frag_variants.size(); ++v) {
                if (m_frag_variants[v].ff) ++held;
                if (needed[v]) ++nneed;
                const std::string& kk = m_frag_variants[v].key;
                groupings.insert(kk.substr(0, kk.find('|')));
            }
            std::fprintf(stderr, "FRAGTRACE step %ld entries %zu held %d needed %d groupings %zu F %d k %d released %ld\n",
                m_frag_step, m_frag_variants.size(), held, nneed, groupings.size(), F, k, m_frag_variants_released);
        }
    }

    // ---- blend ---------------------------------------------------------------------------
    // E_c = sum_class Omega_class sum_{p in class} omega_p E_p, omega = softmax(-E/tau) in the class;
    // dE_c/dx = sum Omega omega_p (1 - (E_p - E_class)/tau) dE_p/dx (Omega is a topology constant).
    const double tau = m_frag_tau_eh;
    const int nv = static_cast<int>(m_frag_variants.size());
    std::vector<double> a(nv, 0.0);       // energy weight per variant (sum a = 1)
    std::vector<double> b(nv, 0.0);       // gradient weight per variant
    std::vector<double> Ec(Wc.size(), 0.0);
    double E = 0.0;
    std::vector<char> corner_ok(Wc.size(), 0);
    double Wok = 0.0;
    for (size_t c = 0; c < Wc.size(); ++c) {
        std::map<int, std::vector<size_t>> by_cls;
        for (size_t p = 0; p < corner_uses[c].size(); ++p)
            if (m_frag_variants[corner_uses[c][p].variant].ok)
                by_cls[corner_uses[c][p].cls].push_back(p);
        if (by_cls.empty())
            continue;
        double Om_sum = 0.0;
        for (const auto& kv : by_cls) Om_sum += corner_uses[c][kv.second.front()].Omega;
        double e_c = 0.0;
        std::vector<std::pair<int, double>> wa, wb;   // (variant, a-weight), (variant, b-weight) inside the corner
        for (const auto& kv : by_cls) {
            const double Om = corner_uses[c][kv.second.front()].Omega / Om_sum;
            double emin = std::numeric_limits<double>::infinity();
            for (size_t p : kv.second) emin = std::min(emin, m_frag_variants[corner_uses[c][p].variant].energy);
            double Z = 0.0;
            std::vector<double> om;
            for (size_t p : kv.second) { om.push_back(std::exp(-(m_frag_variants[corner_uses[c][p].variant].energy - emin) / tau)); Z += om.back(); }
            double e_cls = 0.0;
            for (size_t n = 0; n < om.size(); ++n) { om[n] /= Z; e_cls += om[n] * m_frag_variants[corner_uses[c][kv.second[n]].variant].energy; }
            e_c += Om * e_cls;
            for (size_t n = 0; n < om.size(); ++n) {
                const int v = corner_uses[c][kv.second[n]].variant;
                wa.push_back({ v, Om * om[n] });
                wb.push_back({ v, Om * om[n] * (1.0 - (m_frag_variants[v].energy - e_cls) / tau) });
            }
        }
        Ec[c] = e_c;
        corner_ok[c] = 1;
        Wok += Wc[c];
        for (const auto& x : wa) a[x.first] += Wc[c] * x.second;
        for (const auto& x : wb) b[x.first] += Wc[c] * x.second;
        E += Wc[c] * e_c;
    }
    if (Wok <= 0.0) {
        CurcumaLogger::warn("GFNFF frag_charge_model ensemble: every charge variant failed - keeping the reference energy");
        return e_master;
    }
    // a corner whose variants all failed is dropped and the rest renormalised (warned once above)
    E /= Wok;
    for (int v = 0; v < nv; ++v) { a[v] /= Wok; b[v] /= Wok; }
    (void)Wsum;

    // rev_charge_state_ref (Claude Generated, Nov 21, 2026): the offset of every variant is part of its energy, so
    // E = sum_v a_v (E_v + O_v) and the gradient (b_v and the dW/dlambda term below, which uses Ec) are exact; here
    // only the blended offset and features are recorded for the output line (same weights as the energy).
    if (m_csr) {
        m_csr_offset_total = 0.0;
        m_csr_feat_total.clear();
        for (int v = 0; v < nv; ++v) {
            if (a[v] == 0.0) continue;
            m_csr_offset_total += a[v] * m_frag_variants[v].csr_offset;
            for (const auto& kv : m_frag_variants[v].csr_feat)
                m_csr_feat_total[kv.first] += a[v] * kv.second;
        }
    }

    // components and charges: the same weights as the energy
    FFEnergyComponents comp;
    Vector q = Vector::Zero(m_atomcount);
    for (int v = 0; v < nv; ++v) {
        if (a[v] == 0.0) continue;
        addScaled(comp, m_frag_variants[v].comp, a[v]);
        if (m_frag_variants[v].charges.size() == m_atomcount)
            q += a[v] * m_frag_variants[v].charges;
    }

    if (gradient) {
        Matrix g = Matrix::Zero(m_atomcount, 3);
        for (int v = 0; v < nv; ++v)
            if (b[v] != 0.0 && m_frag_variants[v].gradient.rows() == m_atomcount)
                g += b[v] * m_frag_variants[v].gradient;
        // dW_c/dlambda_e contribution
        for (int e = 0; e < k; ++e) {
            double coef = 0.0;   // dE/dlambda_e
            for (size_t c = 0; c < Wc.size(); ++c) {
                if (!corner_ok[c]) continue;
                double d = ((corner_mask[c] >> e) & 1u) ? -1.0 : 1.0;
                for (int e2 = 0; e2 < k; ++e2) {
                    if (e2 == e) continue;
                    d *= ((corner_mask[c] >> e2) & 1u) ? (1.0 - edges[e2].lambda) : edges[e2].lambda;
                }
                coef += d * (Ec[c] - E) / Wok;   // d(sum W E / sum W)/dlambda
            }
            if (coef == 0.0) continue;
            if (edges[e].proton >= 0) {
                // lambda = 1 - sigma(s_B - s_A): dlambda/ds_B = -dsigma/dd, dlambda/ds_A = +dsigma/dd
                if (edges[e].dsig == 0.0) continue;
                const int h = edges[e].proton;
                const Eigen::RowVector3d rb = pairVectorBohr(h, edges[e].ib), ra = pairVectorBohr(h, edges[e].ia);
                const Eigen::RowVector3d dsb = rb / (rb.norm() * edges[e].thr_b), dsa = ra / (ra.norm() * edges[e].thr_a);
                const double cb = -coef * edges[e].dsig, ca = coef * edges[e].dsig;
                g.row(h) += cb * dsb + ca * dsa;
                g.row(edges[e].ib) -= cb * dsb;
                g.row(edges[e].ia) -= ca * dsa;
                continue;
            }
            const auto& cs = edges[e].contacts;
            for (size_t m = 0; m < cs.size(); ++m) {
                if (cs[m].dL == 0.0) continue;
                double dlam = cs[m].dL;
                for (size_t m2 = 0; m2 < cs.size(); ++m2)
                    if (m2 != m) dlam *= cs[m2].L;
                if (dlam == 0.0) continue;
                const Eigen::RowVector3d rij = pairVectorBohr(cs[m].i, cs[m].j);  // Nov 2026 (A4c): minimum image with a cell
                const double r = rij.norm();
                const Eigen::RowVector3d ds = rij / (r * cs[m].thr);
                g.row(cs[m].i) += coef * dlam * ds;
                g.row(cs[m].j) -= coef * dlam * ds;
            }
        }
        m_gradient = g;
    }

    // ---- react_frag_charge_ensemble: plan changes and variant events (Claude Generated, Nov 20, 2026) -------
    // The blend is continuous while the set of weighted variants stays the same (s_max 1.0: one corner, the weights
    // move only through the energy softmax inside a class). When the base fragmentation or the parity decision
    // changes, other variants carry the weight: that is a jump, measured here at THIS geometry as
    // E(new plan) - E(old plan), the old plan's variants evaluated now with their last weights (class softmax not
    // re-evaluated). The old variants are evaluated whatever the verbosity, so no numerical path depends on it.
    if (react_ens) {
        std::map<std::string, double> now;
        for (int v = 0; v < nv; ++v)
            if (a[v] > 0.0) now[m_frag_variants[v].key] = a[v];
        bool changed = !m_frag_prev_weights.empty() && now.size() != m_frag_prev_weights.size();
        if (!changed && !m_frag_prev_weights.empty())
            for (const auto& kv : m_frag_prev_weights)
                if (!now.count(kv.first)) { changed = true; break; }
        if (changed) {
            double e_old = 0.0;
            bool ok = true;
            for (const auto& kv : m_frag_prev_weights) {
                int idx = -1;
                for (int v = 0; v < static_cast<int>(m_frag_variants.size()); ++v)
                    if (m_frag_variants[v].key == kv.first) idx = v;
                double e = std::numeric_limits<double>::quiet_NaN();
                if (idx >= 0 && idx < nv && a[idx] > 0.0)
                    e = m_frag_variants[idx].energy;              // evaluated in this step anyway
                else if (idx >= 0 && !m_frag_variants[idx].ff && kv.first == "master")
                    e = e_master;
                else if (idx >= 0 && m_frag_variants[idx].ff) {
                    FragQuiet quiet(0);
                    m_frag_variants[idx].last_used = m_frag_step;
                    m_frag_variants[idx].ff->UpdateMolecule(geom_ang);
                    e = m_frag_variants[idx].ff->Calculation(false);
                    m_frag_variants[idx].ff->consumeReactEvents();
                }
                if (!std::isfinite(e)) ok = false;
                e_old += kv.second * e;
            }
            ++m_frag_plan_changes;
            m_frag_last_plan_jump = ok ? (E - e_old) : std::numeric_limits<double>::quiet_NaN();
            if (CurcumaLogger::get_verbosity() >= 1) {
                std::string desc;
                for (const auto& kv : now) desc += fmt::format(" [{} w {:.3f}]", kv.first, kv.second);
                CurcumaLogger::result(ok ? fmt::format("FRAGENS plan change #{}: {} -> {} variant(s), dE_jump = {:.6f} Eh ({:+.1f} kJ/mol);{}",
                                               m_frag_plan_changes, m_frag_prev_weights.size(), now.size(), m_frag_last_plan_jump,
                                               m_frag_last_plan_jump * CurcumaUnit::Energy::HARTREE_TO_KJMOL, desc)
                                         : fmt::format("FRAGENS plan change #{}: {} -> {} variant(s), dE_jump = n/a;{}",
                                               m_frag_plan_changes, m_frag_prev_weights.size(), now.size(), desc));
            }
        }
        m_frag_prev_weights = std::move(now);
        if (CurcumaLogger::get_verbosity() >= 1)
            for (const auto& ve : variant_events)
                CurcumaLogger::result(fmt::format("FRAGENS variant react rebuild: {} (+{} -{} bonds), weight {:.3f}, dE_jump = {:.6f} Eh, weighted {:+.1f} kJ/mol",
                    m_frag_variants[ve.variant].key, ve.ev.formed.size(), ve.ev.broken.size(), a[ve.variant], ve.ev.de_jump_eh,
                    a[ve.variant] * ve.ev.de_jump_eh * CurcumaUnit::Energy::HARTREE_TO_KJMOL));
        // The event list a driver reads (SimpleMD flushReactEvents, consumeReactEvents) describes the BLENDED surface:
        // the master's own events enter with the master corner's weight (dropped when it carries none), every variant
        // event with its weight, and a plan change as an event without bond changes whose dE_jump is the measured jump.
        std::vector<ReactEvent> master_ev = consumeReactEvents();
        int mi = -1;
        for (int v = 0; v < nv; ++v)
            if (m_frag_variants[v].key == "master" && !m_frag_variants[v].ff) mi = v;
        if (mi >= 0 && a[mi] > 0.0)
            for (auto& ev : master_ev) {
                ev.de_jump_eh *= a[mi];
                m_react_events.push_back(std::move(ev));
            }
        for (auto& ve : variant_events) {
            ReactEvent ev = ve.ev;
            ev.call = m_react_calls;
            ev.de_jump_eh *= a[ve.variant];
            m_react_events.push_back(std::move(ev));
        }
        if (changed) {
            ReactEvent ev;
            ev.call = m_react_calls;
            ev.de_jump_eh = m_frag_last_plan_jump;
            m_react_events.push_back(std::move(ev));
        }
        if (m_react_events.size() > kReactEventLimit)
            m_react_events.erase(m_react_events.begin(), m_react_events.end() - kReactEventLimit);
    }

    m_energy_total = E;
    m_charges = q;
    m_frag_blend_comp = comp;
    m_frag_blend_valid = true;
    m_frag_last_nvariants = 0;
    for (int v = 0; v < nv; ++v)
        if (a[v] > 0.0) ++m_frag_last_nvariants;

    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::info(fmt::format("GFN-FF frag_charge_model ensemble: {} fragments, {} window contact(s), {} corner(s), {} variant(s)",
            F, k, Wc.size(), m_frag_last_nvariants));
        for (int e = 0; e < k; ++e)
            CurcumaLogger::info(fmt::format("  contact {}-{}: lambda = {:.6f} ({} atom pair(s))", edges[e].f + 1, edges[e].g + 1,
                edges[e].lambda, edges[e].contacts.size()));
        if (ci_corners > 0)
            CurcumaLogger::info(fmt::format("  frag_charge_counterion: atomic ions pre-assigned in {} of {} corner(s) ({} ion(s) in the last one)",
                ci_corners, plans.size(), ci_ions));
        for (int v = 0; v < nv; ++v)
            if (a[v] > 0.0)
                CurcumaLogger::info(fmt::format("  variant {:<40s} weight {:.6f}  E - E(reference rule) = {:+.4f} kcal/mol",
                    m_frag_variants[v].key, a[v], (m_frag_variants[v].energy - e_master) * 627.5094740631));
        CurcumaLogger::info(fmt::format("  blended E = {:.10f} Eh, E - E(reference rule) = {:+.4f} kcal/mol", E, (E - e_master) * 627.5094740631));
        // Claude Generated (Nov 13, 2026, TODO #31 B): the component table printed above by
        // calculationSingle() is the MASTER placement (reference rule); the blended components
        // (same weights as the energy) are the ones the *Energy() accessors return.
        CurcumaLogger::info(fmt::format("  component table above = master placement only; blended: Coulomb {:+.10f}, H-bonds {:+.10f}, "
                                        "HB charge-assisted {:+.10f}, HB cooperativity {:+.10f}, ion-pair Q2 {:+.10f} Eh",
            comp.coulomb, comp.hbond, comp.hbq, comp.hbcoop, comp.ionq2));
    }
    if (react_ens)
        fragReleaseReactVariants();   // after every use of the variant indices of this step
    return E;
}

void GFNFF::fragReleaseReactVariants()
{
    // Claude Generated (Nov 24, 2026), react_frag_max_variants / react_frag_variant_limit.
    // In react mode the variants survive the master's topology events (each keeps its react history), and nothing else
    // released them below the frag_charge_variant_memory_mb budget, whose 72 N^2 estimate misses the fixed size of a
    // GFNFF instance (~10 MB at 96 atoms against 0.63 MB estimated: 12945 variants allowed). A water cluster whose base
    // fragmentation keeps changing built up to 6 new variants per new fragmentation and held 1028 of them (10 GB, 1 ps,
    // sn2_w30 1200 K) while 6 carried weight (docs/REV_GFNFF_REACT_FRAG_ENSEMBLE.md, "Memory").
    // Released here: only variants NOT in use in this step (no corner of the current plan; energy weight a = 0 and
    // gradient weight b = 0), so E and dE/dx of this step are untouched. The previous-plan keys of the next step are the
    // keys with a > 0 now, all in use, so the dE_jump measurement of the next plan change always finds them. A released
    // key that is needed again is rebuilt as a fresh react instance; its re-entry is always a plan change (measured).
    int held = 0;
    for (const auto& v : m_frag_variants)
        if (v.ff) ++held;
    if (m_react_frag_max_variants > 0 && held > m_react_frag_max_variants) {
        std::vector<size_t> cand;   // releasable: held, not in use; oldest first, ties by position (creation order)
        for (size_t v = 0; v < m_frag_variants.size(); ++v)
            if (m_frag_variants[v].ff && !m_frag_variants[v].in_use) cand.push_back(v);
        std::stable_sort(cand.begin(), cand.end(), [&](size_t x, size_t y) { return m_frag_variants[x].last_used < m_frag_variants[y].last_used; });
        const size_t n_rel = std::min(cand.size(), static_cast<size_t>(held - m_react_frag_max_variants));
        if (n_rel > 0) {
            std::vector<char> drop(m_frag_variants.size(), 0);
            for (size_t r = 0; r < n_rel; ++r) drop[cand[r]] = 1;
            size_t w = 0;
            for (size_t v = 0; v < m_frag_variants.size(); ++v)
                if (!drop[v]) {
                    if (w != v) m_frag_variants[w] = std::move(m_frag_variants[v]);
                    ++w;
                }
            m_frag_variants.resize(w);
            held -= static_cast<int>(n_rel);
            m_frag_variants_released += static_cast<long>(n_rel);
        }
    }
    if (m_react_frag_variant_limit > 0) {
        if (held > m_react_frag_variant_limit) {
            int in_use = 0;
            for (const auto& v : m_frag_variants)
                if (v.ff && v.in_use) ++in_use;
            const std::string msg = fmt::format("GFNFF react_frag_charge_ensemble: {} charge variants held ({} in use in this step, {} atoms, "
                                                "each a full react GFN-FF instance, ~10 MB at 96 atoms) exceed react_frag_variant_limit = {}; "
                                                "stopping instead of growing memory. Set -gfnff.react_frag_max_variants (e.g. 32) to release unused "
                                                "variants, or raise/disable the limit (0) deliberately.",
                held, in_use, m_atomcount, m_react_frag_variant_limit);
            CurcumaLogger::error(msg);
            throw std::runtime_error(msg);
        }
        if (!m_frag_warned_variants && 4 * held > m_react_frag_variant_limit) {
            CurcumaLogger::warn(fmt::format("GFNFF react_frag_charge_ensemble: {} charge variants held ({} atoms, ~10 MB each at 96 atoms); "
                                            "the run stops at react_frag_variant_limit = {}. -gfnff.react_frag_max_variants caps them.",
                held, m_atomcount, m_react_frag_variant_limit));
            m_frag_warned_variants = true;
        }
    }
}

void GFNFF::warnReferenceChargePlacement(const TopologyInfo& topo_info, const EEQSolver::TopologyInput& eeq_topology_input,
                                         CxxThreadPool* pool) const
{
    // Claude Generated (Nov 13, 2026, TODO #31 A). The reference rule puts the whole net charge on
    // the fragment of atom 1. The rev-gfnff terms that react to an ion - hb_qassist (default on with
    // revgfnff), charge_groups, ion_q2_k - then act on THAT fragment; with a water written first and
    // the ion elsewhere they silently see no ion (E_hbq = 0, 0.17 Eh on one cluster). Cheap check,
    // once per instance: one free single-constraint Phase-1 solve (the same probe the ensemble uses
    // for its placement pre-selection); if the free charge concentrates on another fragment, warn.
    // Diagnostics only: nothing numerical is read from the probe, the caches it touches are keyed on
    // geometry + CN and rebuilt by the next solve exactly as before.
    if (m_frag_warned_placement || m_atomcount < 2 || !m_eeq_solver)
        return;
    const std::string hbq_mode = m_parameters.value("hb_qassist", std::string("auto"));
    const bool hbq_on = (hbq_mode == "on") || (hbq_mode == "auto" && m_rev_settings.enabled);
    const bool groups_on = !m_user_groups.empty() || m_auto_charge_groups;
    const bool ionq2_on = m_parameters.value("ion_q2_k", 0.0) != 0.0;
    if (!(hbq_on || groups_on || ionq2_on))
        return;
    if (static_cast<int>(topo_info.fraglist.size()) != m_atomcount || topo_info.nfrag < 2)
        return;
    m_frag_warned_placement = true;
    EEQSolver::TopologyInput ti = eeq_topology_input;
    ti.nfrag = 1;
    ti.fraglist.assign(m_atomcount, 1);
    ti.qfrag = { static_cast<double>(m_charge) };
    Vector qfree;
    {
        FragQuiet quiet(0);
        m_eeq_solver->invalidateCholeskyCache();
        m_eeq_solver->invalidateMatrixCache();
        try {
            qfree = m_eeq_solver->calculateTopologyCharges(m_atoms, m_geometry_bohr, m_charge,
                topo_info.coordination_numbers, ti, true, pool, m_threads);
        } catch (...) {
            qfree = Vector();
        }
        m_eeq_solver->invalidateCholeskyCache();
        m_eeq_solver->invalidateMatrixCache();
    }
    if (qfree.size() != m_atomcount)
        return;
    std::vector<double> qf(topo_info.nfrag, 0.0);
    std::vector<int> nf(topo_info.nfrag, 0), first(topo_info.nfrag, -1);
    for (int i = 0; i < m_atomcount; ++i) {
        const int f = topo_info.fraglist[i] - 1;
        if (f < 0 || f >= topo_info.nfrag) continue;
        qf[f] += qfree(i);
        nf[f]++;
        if (first[f] < 0) first[f] = i;
    }
    const double sgn = (m_charge > 0) ? 1.0 : -1.0;
    int carrier = 0;
    for (int f = 1; f < topo_info.nfrag; ++f)
        if (sgn * qf[f] > sgn * qf[carrier]) carrier = f;
    if (carrier == 0)
        return;
    CurcumaLogger::warn(fmt::format(
        "GFN-FF: frag_charge_model reference puts the net charge {:+d} on the fragment of atom 1 ({} atoms, free EEQ share {:+.2f} e), "
        "but the free EEQ puts {:+.2f} e on fragment {} ({} atoms, first atom {}); hb_qassist / charge_groups / ion_q2 act on the "
        "charged fragment only. Write the ion first, or use -gfnff.frag_charge_model ensemble or -gfnff.charge_groups.",
        m_charge, nf[0], qf[0], qf[carrier], carrier + 1, nf[carrier], first[carrier] + 1));
}

// ============================================================================================
// rev_charge_state_ref (Claude Generated, Nov 21, 2026) - AI-generated, machine-tested only; human production
// testing pending. Design and measurements: docs/REV_GFNFF_CHARGE_STATE_REF.md.
//
// GFN-FF absolute energies of differently charged species are not comparable: the EEQ self-energy of an anion and
// the bond terms of its conjugate acid are not calibrated against each other, so F- + H2O -> HF + OH- comes out at
// -141.5 kcal/mol (revgfnff) against +20.8 (W4-11/G21EA cycle). The charge-state reference adds to every EEQ
// constraint group g with integer charge Q_g != 0
//
//     O_g = |Q_g| sum_h w_h c[sign Q_g, Z_h],   w_h = max(0, s Q_h) / sum_h' max(0, s Q_h'),  s = sign Q_g,
//
// h = heavy-atom centres of the group (a hydrogen's Phase-1 charge goes to its bonded heavy atoms of the same group,
// split evenly; a hydrogen without one is its own centre), Q_h = Phase-1 (topology) charge of the centre. Every
// input is a topology constant, so O has no gradient of its own: in a static topology it is a constant per
// species, in the frag_charge_model ensemble each charge variant carries its own O_k and the blend
// E = sum_k W_k (E_k + O_k) moves it continuously through the existing corner weights (react_frag_proton_assign:
// the bridging proton's assignment). Gauge: mu Q = 0 (no electron chemical potential; charge-conserving chemistry
// cannot see it, EA/IP are outside the model). Elements without a table entry contribute 0.
// ============================================================================================

void GFNFF::chargeStateRefTable(std::map<int, double>& anion, std::map<int, double>& cation)
{
    // First subset, fitted Nov 21, 2026 (docs/REV_GFNFF_CHARGE_STATE_REF.md, table with n and sources). Eh per unit
    // group charge. Fit: weighted IRLS-L1 on the reaction errors of revgfnff + rev_frag_soft_charge, training APA7 (7
    // anion proton affinities from W4-11 TAE + G21EA EA + IP(H), local .res values), PA26, PArel, BH76RC (each set
    // weight 1), bare-proton energy e_H free on the PA rows, ridge 1e-3 (anions) and 3e-2 (cations, shrunk: no
    // out-of-sample skill on PA26). Features are the code's own weights w_h. The reference LEVELS of G21EA and BH76RC
    // were not checked against their publications (marked (m) in the preparation): every anion entry rests on them.
    // Elements not listed contribute 0 (no reference data, see TODO.md). Gauge mu Q = 0 (ridge minimum norm).
    anion = {
        { 6, -0.186625 },  // C  (CH3-, CN- share; APA7, n = 2)
        { 7, -0.147706 },  // N  (NH2-, CN- share; APA7, n = 2)
        { 8, -0.118791 },  // O  (OH-; APA7 1 + BH76RC 2)
        { 9, -0.405343 },  // F  (F-; APA7 1 + BH76RC 4)
        { 16, -0.123367 }, // S  (SH-; APA7 1)
        { 17, -0.316939 }, // Cl (Cl-; APA7 1 + BH76RC 2)
        // Br, I (Dec 5, 2026, table T3 of docs/REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md): atomic closure (CCSD(T)/r2SCAN-QZ
        // EA against the model's own atom-ion transition), shifted by the mean T0 - closure of F and Cl, so the F/Cl scale
        // (in-sample fit) enters; no fit of their own, n = 1 per element on the hold-out.
        { 35, -0.310241 }, // Br
        { 53, -0.239332 }, // I
    };
    cation = {
        { 1, -0.068107 },  // H  (H3+; PA26 1)
        { 6, +0.059167 },  // C  (share of protonated organics; PA26 18 + PArel 14)
        { 7, +0.036665 },  // N  (PA26 7 + PArel 8)
        { 8, +0.065590 },  // O  (PA26 4 + PArel 5)
        { 9, -0.035901 },  // F  (PA26 1 + PArel 1)
        { 14, -0.000161 }, // Si (PA26 2)
        { 15, +0.009587 }, // P  (PA26 2 + PArel 1)
        { 16, -0.001032 }, // S  (PA26 3 + PArel 1)
        { 17, -0.067251 }, // Cl (PA26 1 + PArel 2)
        { 35, -0.067836 }, // Br (atomic closure from IE, T3, see the anion block)
        { 53, -0.115265 }, // I  (atomic closure from IE, T3)
    };
}

void GFNFF::parseChargeStateRefOverride(const std::string& spec)
{
    if (spec.empty())
        return;
    if (spec == "zero") {
        for (auto& kv : m_csr_anion) kv.second = 0.0;
        for (auto& kv : m_csr_cation) kv.second = 0.0;
        return;
    }
    size_t pos = 0;
    while (pos < spec.size()) {
        size_t end = spec.find(',', pos);
        if (end == std::string::npos) end = spec.size();
        const std::string item = spec.substr(pos, end - pos);
        pos = end + 1;
        if (item.empty())
            continue;
        const size_t eq = item.find('=');
        if (eq == std::string::npos || eq < 2 || (item[0] != 'a' && item[0] != 'c'))
            throw std::runtime_error("rev_charge_state_ref_values: entry '" + item + "' is not a<Z>=<Eh> or c<Z>=<Eh>");
        int z = 0;
        double v = 0.0;
        try {
            z = std::stoi(item.substr(1, eq - 1));
            v = std::stod(item.substr(eq + 1));
        } catch (...) {
            throw std::runtime_error("rev_charge_state_ref_values: cannot read entry '" + item + "'");
        }
        if (z < 1 || z > 118 || !std::isfinite(v))
            throw std::runtime_error("rev_charge_state_ref_values: entry '" + item + "' out of range");
        (item[0] == 'a' ? m_csr_anion : m_csr_cation)[z] = v;
    }
}

double GFNFF::chargeStateOffset()
{
    m_csr_offset = 0.0;
    m_csr_feat.clear();
    if (!m_csr || !m_cached_topology)
        return 0.0;
    const TopologyInfo& topo = *m_cached_topology;
    const int n = m_atomcount;
    if (static_cast<int>(topo.topology_charges.size()) != n || static_cast<int>(topo.nb_full.size()) != n)
        return 0.0;
    // constraint groups: the instance's own fragments and their integer charges (variant override, charge groups,
    // reference rule); if they do not add up to the total charge, the whole system is one group
    std::vector<int> grp(n, 0);
    std::vector<double> qg;
    bool ok = static_cast<int>(topo.fraglist.size()) == n && topo.nfrag >= 1 && static_cast<int>(topo.qfrag.size()) == topo.nfrag;
    if (ok) {
        double s = 0.0;
        for (double q : topo.qfrag) s += q;
        for (int i = 0; i < n && ok; ++i)
            ok = topo.fraglist[i] >= 1 && topo.fraglist[i] <= topo.nfrag;
        ok = ok && std::abs(s - m_charge) < 1e-6;
    }
    if (ok) {
        for (int i = 0; i < n; ++i) grp[i] = topo.fraglist[i] - 1;
        qg = topo.qfrag;
    } else {
        qg = { static_cast<double>(m_charge) };
        if (!m_csr_warned_qfrag && CurcumaLogger::get_verbosity() >= 1 && m_charge != 0) {
            CurcumaLogger::warn("rev_charge_state_ref: constraint groups inconsistent with the total charge - one group for the whole system");
            m_csr_warned_qfrag = true;
        }
    }
    bool any = false;
    for (double q : qg) any = any || std::abs(q) > 1e-12;
    if (!any)
        return 0.0;
    // heavy-atom centre charges Q_h
    std::vector<double> Qc(n, 0.0);
    std::vector<char> centre(n, 0);
    for (int i = 0; i < n; ++i) {
        if (m_atoms[i] != 1) {
            centre[i] = 1;
            Qc[i] += topo.topology_charges(i);
            continue;
        }
        std::vector<int> heavy;
        for (int j : topo.nb_full[i])
            if (j >= 0 && j < n && m_atoms[j] != 1 && grp[j] == grp[i])
                heavy.push_back(j);
        if (heavy.empty()) {
            centre[i] = 1;
            Qc[i] += topo.topology_charges(i);
        } else
            for (int j : heavy) Qc[j] += topo.topology_charges(i) / static_cast<double>(heavy.size());
    }
    double off = 0.0;
    for (int g = 0; g < static_cast<int>(qg.size()); ++g) {
        const double Q = qg[g];
        if (std::abs(Q) <= 1e-12)
            continue;
        const double s = (Q > 0.0) ? 1.0 : -1.0;
        double sw = 0.0;
        int nc = 0;
        for (int i = 0; i < n; ++i)
            if (centre[i] && grp[i] == g) { sw += std::max(0.0, s * Qc[i]); ++nc; }
        if (nc == 0)
            continue;
        const auto& tab = (s < 0.0) ? m_csr_anion : m_csr_cation;
        for (int i = 0; i < n; ++i) {
            if (!centre[i] || grp[i] != g) continue;
            // no centre carries the sign of the group (not expected): equal shares
            const double w = (sw > 1e-12) ? std::max(0.0, s * Qc[i]) / sw : 1.0 / nc;
            if (w == 0.0) continue;
            const int key = (s < 0.0) ? -m_atoms[i] : m_atoms[i];
            m_csr_feat[key] += std::abs(Q) * w;
            auto it = tab.find(m_atoms[i]);
            if (it != tab.end())
                off += std::abs(Q) * w * it->second;
        }
    }
    m_csr_offset = off;
    return off;
}

// Claude Generated (Nov 29, 2026, GPU parity, docs/REV_GFNFF_GPU.md section 10): the GPU wrappers never call
// calculationSingle(), whose rev_charge_state_ref block adds this offset. Constant topology only (react mode is a
// counted CPU fallback on the GPU): the same offset and the same bookkeeping as that block without the react event.
double GFNFF::chargeStateRefHybridOffset()
{
    if (!m_csr)
        return 0.0;
    const double o = chargeStateOffset();
    m_csr_prev = o;
    m_csr_have_prev = true;
    m_csr_offset_total = o;
    m_csr_feat_total = m_csr_feat;
    if (CurcumaLogger::get_verbosity() >= 2 && o != 0.0)
        CurcumaLogger::info(fmt::format("rev_charge_state_ref: offset {:+.10f} Eh (GPU hybrid, host)", o));
    return o;
}

// ============================================================================================
// INACTIVE (2026-12-13): Q2b EVB line stopped, criteria missed, no default candidate (docs/REV_GFNFF_Q28_EVB_AFTER_NEW_B2_2026-12-13.md; reason at the PARAM in gfnff.h), rev_vb_diabat (also rev_vb_contact_rep, rev_vb_cn_exclude below)
// rev_vb_diabat: valence-bond diabats of an anionic SN2 system (Claude Generated, Dec 5, 2026, RWP-Q Q2b stage 1,
// docs/REV_GFNFF_Q2B_VB_DIABATS_2026-12-05.md). AI-generated, machine-tested only; human production testing pending.
//
// A diabat is the pair (bond membership, charge placement) tied together:
//   A = Nu- ... H3C-X : C-X always bonded, C-Nu never, the molecule charge on the fragment of Nu
//   B = Nu-CH3 ... X- : C-Nu always bonded, C-X never, the molecule charge on the fragment of X
// The bond membership is fixed through the same hook the frag_charge_window_bonds corners use (m_bond_force_on/off in
// perceiveGeometricBonds, both q-loop passes), the charges through the fragment override the ensemble variants use.
// Everything else is the ordinary perception of that bond list at this geometry, so H_kk of an EVB treatment
// (Warshel and Weiss, J. Am. Chem. Soc. 102 (1980) 6218) is the force-field energy of one bonding pattern.
// ============================================================================================

void GFNFF::resolveVBAtoms(int& c, int& nu, int& x) const
{
    // Claude Generated (Dec 6, 2026): split out of setupVBDiabat (unchanged rule) so that rev_vb_evb uses the same atoms
    const int n = m_atomcount;
    c = nu = x = -1;
    if (!m_vb_atoms_spec.empty()) {
        std::string spec = m_vb_atoms_spec;
        std::replace(spec.begin(), spec.end(), ',', ' ');
        std::istringstream in(spec);
        if (!(in >> c >> nu >> x))
            throw std::runtime_error("GFN-FF: rev_vb_atoms must be 'c,nu,x' (three 0-based atom indices), got '" + m_vb_atoms_spec + "'");
    } else {
        // the methyl carbon: the only C with exactly three H within 1.25 A (scripts/q0_holdout.py ts_groups)
        std::vector<int> cands;
        for (int i = 0; i < n; ++i) {
            if (m_atoms[i] != 6)
                continue;
            int nh = 0;
            for (int j = 0; j < n; ++j)
                if (m_atoms[j] == 1 && (m_geometry.row(i) - m_geometry.row(j)).norm() < 1.25)
                    ++nh;
            if (nh == 3)
                cands.push_back(i);
        }
        if (cands.size() != 1)
            throw std::runtime_error(fmt::format("GFN-FF: rev_vb_diabat found {} carbons with three H within 1.25 A (needs exactly one); give -gfnff.rev_vb_atoms c,nu,x", cands.size()));
        c = cands[0];
        // Nu and X: the two nearest non-hydrogen atoms of that carbon, Nu the one with the lower index
        std::vector<std::pair<double, int>> heavy;
        for (int j = 0; j < n; ++j)
            if (j != c && m_atoms[j] != 1)
                heavy.emplace_back((m_geometry.row(c) - m_geometry.row(j)).norm(), j);
        if (heavy.size() < 2)
            throw std::runtime_error("GFN-FF: rev_vb_diabat needs two non-hydrogen partners of the methyl carbon");
        std::sort(heavy.begin(), heavy.end());
        nu = std::min(heavy[0].second, heavy[1].second);
        x = std::max(heavy[0].second, heavy[1].second);
    }
    if (c < 0 || nu < 0 || x < 0 || c >= n || nu >= n || x >= n || c == nu || c == x || nu == x)
        throw std::runtime_error(fmt::format("GFN-FF: rev_vb_atoms {} {} {} out of range or not distinct ({} atoms)", c, nu, x, n));
}

void GFNFF::setupVBDiabat()
{
    if (m_has_pbc)
        throw std::runtime_error("GFN-FF: rev_vb_diabat is not available with a periodic cell");
    int c = -1, nu = -1, x = -1;
    resolveVBAtoms(c, nu, x);
    m_vb_c = c;
    m_vb_nu = nu;
    m_vb_x = x;
    const int bonded = (m_vb_diabat == 1) ? x : nu;
    const int open = (m_vb_diabat == 1) ? nu : x;
    m_bond_force_on = { std::make_pair(std::min(c, bonded), std::max(c, bonded)) };
    m_bond_force_off = { std::make_pair(std::min(c, open), std::max(c, open)) };
    // a re-initialised instance derives its placement again from the new topology
    m_frag_override = FragOverride();
    // stage 1b R2 (Claude Generated, Dec 5, 2026): amplitude D_Z and contact distance r_Z of the charged partner's element.
    // Built-in entries: the C-Z well energy of the model itself (revgfnff b2, CURCUMA_WELLDUMP, release_m Dec 5, 2026) in
    // CH3-Z at the r2SCAN-3c geometry of the Q0 species A1_mol_CH3{F,Cl,Br,I,OH,SH,CN}, and that C-Z distance. No reference
    // energy enters: a closed-shell anion at the distance of the bond it cannot form pays that bond's depth (Born-Mayer
    // wall, decay rho), and the wall falls off with the Born-Mayer universal rho = 0.345 A.
    if (m_vb_contact_rep) {
        std::map<int, std::pair<double, double>> tab = {
            { 9, { 0.15212, 1.3927 } }, { 17, { 0.08600, 1.8091 } }, { 35, { 0.10366, 1.9626 } }, { 53, { 0.08291, 2.1652 } },
            { 8, { 0.14276, 1.4260 } }, { 16, { 0.10552, 1.8386 } }, { 6, { 0.19565, 1.4503 } },
            // Dec 6, 2026 (stage 2b, same rule, A1n_mol_CH3NH2 / A1n_mol_CH3PH2): N of NH2-, P of PH2-
            { 7, { 0.14698, 1.4700 } }, { 15, { 0.09437, 1.8734 } } };
        if (!m_vb_rep_table.empty()) {
            std::string spec = m_vb_rep_table;
            std::replace(spec.begin(), spec.end(), ';', ' ');
            std::istringstream in(spec);
            std::string tok;
            while (in >> tok) {
                int z = 0;
                double d = 0.0, re = 0.0;
                if (std::sscanf(tok.c_str(), "%d:%lf,%lf", &z, &d, &re) != 3 || z <= 0 || !(re > 0.0))
                    throw std::runtime_error("GFN-FF: rev_vb_contact_rep_table entry '" + tok + "' is not 'Z:D_Eh,r_A' with r_A > 0");
                tab[z] = { d, re };
            }
        }
        auto it = tab.find(m_atoms[open]);
        if (it == tab.end())
            throw std::runtime_error(fmt::format("GFN-FF: rev_vb_contact_rep has no entry for element Z = {} (charged partner {}); "
                                                 "give -gfnff.rev_vb_contact_rep_table", m_atoms[open], open));
        m_vb_rep_D = it->second.first;
        m_vb_rep_re_bohr = it->second.second * CurcumaUnit::Length::ANGSTROM_TO_BOHR;
    }
    if (CurcumaLogger::get_verbosity() >= 1)
        CurcumaLogger::result(fmt::format("rev_vb_diabat {}: methyl C {}, bonded partner {} (Z {}), charged partner {} (Z {}), charge {}",
            m_vb_diabat == 1 ? "A" : "B", c, bonded, m_atoms[bonded], open, m_atoms[open], m_charge));
}

/**
 * @brief rev_vb_contact_rep (stage 1b R2, Claude Generated, Dec 5, 2026): Born-Mayer exchange wall of the diabat's
 * charged, non-bonded partner Y against the methyl carbon C, E = D_Z exp(-(r - r_Z)/rho), r = |x_Y - x_C| (Bohr).
 * In the VB picture of SN2 (Shaik and Pross) the state Nu- ... H3C-X at a short C...Nu distance carries the Pauli
 * repulsion of the Nu lone pair against the C-X bond; the force field has no such term for a pair outside the bond list.
 * Gradient dE/dx_Y = -(E/rho) (x_Y - x_C)/r into *grad (Eh/Bohr) when given. AI-generated, machine-tested only.
 */
double GFNFF::vbContactRepulsion(GeoGradMatrix* grad) const
{
    const int open = (m_vb_diabat == 1) ? m_vb_nu : m_vb_x;
    if (m_vb_diabat == 0 || open < 0 || m_vb_c < 0 || !(m_vb_rep_rho_bohr > 0.0)) {
        m_vb_rep_e = 0.0;
        return 0.0;
    }
    const Eigen::Vector3d d = (m_geometry_bohr.row(open) - m_geometry_bohr.row(m_vb_c)).transpose();
    const double r = d.norm();
    const double e = m_vb_rep_D * std::exp(-(r - m_vb_rep_re_bohr) / m_vb_rep_rho_bohr);
    m_vb_rep_e = e;
    if (grad && r > 1e-12) {
        const Eigen::Vector3d g = (-e / m_vb_rep_rho_bohr / r) * d;
        grad->row(open) += g.transpose();
        grad->row(m_vb_c) -= g.transpose();
    }
    return e;
}

void GFNFF::applyVBDiabatGroups(const std::vector<std::vector<int>>& nb) const
{
    const auto fr = detectMolecularFragments(nb);
    const int open = (m_vb_diabat == 1) ? m_vb_nu : m_vb_x;
    const int bonded = (m_vb_diabat == 1) ? m_vb_x : m_vb_nu;
    const auto& fl = fr.second;
    if (static_cast<int>(fl.size()) != m_atomcount || open < 0 || m_vb_c < 0)
        throw std::runtime_error("GFN-FF: rev_vb_diabat: atoms not resolved before the topology build");
    // The charged partner must not be connected to the methyl carbon through any other perceived bond (e.g. a ring or a
    // Nu...H contact); then the diabat is not defined by the two forced pairs alone.
    if (fl[open] == fl[m_vb_c] || fl[bonded] != fl[m_vb_c])
        throw std::runtime_error(fmt::format("GFN-FF: rev_vb_diabat {}: the charged partner {} is still connected to the methyl carbon {} "
                                             "(or the bonded partner {} is not); the diabat is undefined for this bond list",
            m_vb_diabat == 1 ? "A" : "B", open, m_vb_c, bonded));
    std::vector<double> qfrag(fr.first, 0.0);
    qfrag[fl[open] - 1] = static_cast<double>(m_charge);
    m_frag_override.active = true;
    m_frag_override.fraglist = fl;
    m_frag_override.nfrag = fr.first;
    m_frag_override.qfrag = qfrag;
    m_frag_is_variant = true;   // no ensemble blending on top of the diabat
    if (CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::info(fmt::format("rev_vb_diabat: {} fragments, charge {} on fragment {} (atom {})", fr.first, m_charge, fl[open], open));
}

/**
 * @brief rev_vb_cn_exclude (stage 2b R6, Claude Generated, Dec 6, 2026): the fragment of the diabat's charged, non-bonded
 * partner (the free ion of the VB structure) is not coordinated to the rest of the molecule in the per-step GFN-FF CN.
 *
 * CN_i = log(1 + e^cnmax) - log(1 + e^(cnmax - CN_raw,i)), CN_raw,i = sum_j 1/2 (1 + erf(kn (r_ij - R_ij)/R_ij)) (kn -7.5,
 * cnmax 4.4, R_ij = sum of the GFN-FF CN radii; gfnff_cn.f90). Every pair between the ion fragment F (the fragment of the
 * charged partner in the diabat's bond list) and the other atoms is removed: CN_raw of an atom in F is recomputed from the
 * pairs inside F only (a single-atom ion gets CN 0 exactly, where cn_zero_guard holds the self-energy flat), the cross
 * counts are subtracted from the other atoms, and vbExcludeCNPairDerivative() removes the same pairs from dCN/dx.
 * Why: GFN-FF's geometric CN counts the methyl C (and H) for the ion, and the EEQ term -q cnf sqrt(CN) charges an anion
 * cnf sqrt(CN) at short C...Nu distances (F 28, Br 22, I 33 kcal/mol at the symmetric TS). AI-generated, machine-tested only.
 */
static double vbCnCount(double r, double R)
{
    return 0.5 * (1.0 + curcuma_erf(-7.5 * (r - R) / R));
}

void GFNFF::vbExcludeCNPairValue()
{
    const auto& fl = m_frag_override.fraglist;
    const int o = (m_vb_diabat == 1) ? m_vb_nu : m_vb_x;
    if (o < 0 || static_cast<int>(fl.size()) != m_atomcount || m_last_cn_raw.size() != m_atomcount || m_last_cn.size() != m_atomcount)
        throw std::runtime_error("GFN-FF: rev_vb_cn_exclude needs the diabat fragments and the raw CN of the per-step build");
    const double cnmax = 4.4;
    const int fo = fl[o];
    std::vector<double> rc(m_atomcount);
    for (int i = 0; i < m_atomcount; ++i)
        rc[i] = GFNFFParameters::gfnff_cn_rcov_bohr(cnAtoms()[i]);
    // same pair set as the value build: the neighbour list when there is one, else every pair inside the CN threshold
    const bool have_nb = static_cast<int>(m_last_cn_neighbors.size()) == m_atomcount;
    auto partners = [&](int i, auto&& f) {
        if (have_nb) {
            for (int j : m_last_cn_neighbors[i]) f(j);
        } else {
            for (int j = 0; j < m_atomcount; ++j) if (j != i) f(j);
        }
    };
    const double thr = cnThresholdSqBohr();
    for (int i = 0; i < m_atomcount; ++i) {
        if (rc[i] == 0.0)
            continue;
        const bool in_f = fl[i] == fo;
        double raw = 0.0, cross = 0.0;
        partners(i, [&](int j) {
            if (j == i || rc[j] == 0.0)
                return;
            const double r2 = (m_geometry_bohr.row(i) - m_geometry_bohr.row(j)).squaredNorm();
            if (!have_nb && r2 > thr)
                return;
            const double cnt = vbCnCount(std::sqrt(r2), rc[i] + rc[j]);
            if ((fl[j] == fo) == in_f)
                raw += cnt;
            else
                cross += cnt;
        });
        if (in_f)
            m_last_cn_raw[i] = raw;                                       // inside the ion only (exactly 0 for a single atom)
        else if (cross != 0.0)
            m_last_cn_raw[i] = std::max(0.0, m_last_cn_raw[i] - cross);
        else
            continue;
        m_last_cn[i] = curcuma_log(1.0 + curcuma_exp(cnmax)) - curcuma_log(1.0 + curcuma_exp(cnmax - m_last_cn_raw[i]));
    }
}

void GFNFF::vbExcludeCNPairDerivative()
{
    // The derivative build stores per pair (i > j, r_vec = x_j - x_i, comp = d count/dr * r_vec/r):
    //   diag(i) -= dlog_i comp, diag(j) += dlog_j comp, pairs {i, j, -dlog_j comp}, {j, i, +dlog_i comp},
    // dlog = e^cnmax / (e^cnmax + e^CN_raw) from the (already corrected) CN_raw. Undo exactly that for every cross pair.
    const auto& fl = m_frag_override.fraglist;
    const int o = (m_vb_diabat == 1) ? m_vb_nu : m_vb_x;
    if (o < 0 || static_cast<int>(fl.size()) != m_atomcount || m_last_dcn.natoms != m_atomcount)
        return;
    const int fo = fl[o];
    const double kn = -7.5, cnmax = 4.4, sqrtpi = 1.77245385091;
    for (auto& p : m_last_dcn.pairs) {
        if ((fl[p.i] == fo) == (fl[p.j] == fo))
            continue;
        if (p.i > p.j) {
            const int i = p.i, j = p.j;
            const double R = GFNFFParameters::gfnff_cn_rcov_bohr(cnAtoms()[i]) + GFNFFParameters::gfnff_cn_rcov_bohr(cnAtoms()[j]);
            const Eigen::Vector3d rv = m_geometry_bohr.row(j).transpose() - m_geometry_bohr.row(i).transpose();
            const double r = rv.norm();
            const double dr = (r - R) / R;
            const Eigen::Vector3d comp = ((kn / sqrtpi) * std::exp(-kn * kn * dr * dr) / R) * rv / r;
            const double dlog_i = std::exp(cnmax) / (std::exp(cnmax) + std::exp(m_last_cn_raw[i]));
            const double dlog_j = std::exp(cnmax) / (std::exp(cnmax) + std::exp(m_last_cn_raw[j]));
            for (int d = 0; d < 3; ++d) {
                m_last_dcn.diag(i, d) += dlog_i * comp[d];
                m_last_dcn.diag(j, d) -= dlog_j * comp[d];
            }
        }
        p.cx = p.cy = p.cz = 0.0;
    }
}

// ============================================================================================
// INACTIVE (2026-12-13): Q2b EVB line stopped, criteria missed, no default candidate (docs/REV_GFNFF_Q28_EVB_AFTER_NEW_B2_2026-12-13.md; reason at the PARAM in gfnff.h), rev_vb_evb
// rev_vb_evb: two-state EVB over the valence-bond diabats A and B (Claude Generated, Dec 6, 2026, RWP-Q Q2b stage 2,
// docs/REV_GFNFF_Q2B_EVB_STAGE2_2026-12-06.md). AI-generated, machine-tested only; human production testing pending.
//
//   H = | E_A  H12 |   E = m - sqrt(d^2 + H12^2),  m = (E_A + E_B)/2,  d = (E_A - E_B)/2   (lower eigenvalue)
//       | H12  E_B |
//   H12 = sqrt(h_Nu h_X) g,  g = exp(-beta (s_Nu + s_X - s0_Nu - s0_X)),  s_Y = r(C, Y) / (Rcov_C + Rcov_Y)
//   stage 2b (Dec 6, 2026, rev_vb_evb_coupling onesided): g = exp(-b max(0, x)^2), x = s_Nu + s_X - s0_Nu - s0_X
//
// (Warshel and Weiss, J. Am. Chem. Soc. 102 (1980) 6218). E_A, E_B are two complete GFN-FF evaluations of this geometry,
// each by its own GFNFF instance with rev_vb_diabat A / B (bond membership and charge placement fixed, the stage-1b
// diagonal R0 + R2 + R3); every other switch of the master (CSR, preset, ...) is passed on unchanged. Hellmann-Feynman:
//   dE/dx = c_A^2 dE_A/dx + c_B^2 dE_B/dx + 2 c_A c_B dH12/dx,
//   c_A^2 = (1 - d/R)/2, c_B^2 = (1 + d/R)/2, 2 c_A c_B = -H12/R, R = sqrt(d^2 + H12^2).
// Architecture: two owned instances (as the frag_charge_model ensemble variants), so each diabat keeps its own topology,
// EEQ and caches; the master's perceived topology is set up but never evaluated.
// ============================================================================================

void GFNFF::vbEvbBuild()
{
    if (m_has_pbc)
        throw std::runtime_error("GFN-FF: rev_vb_evb is not available with a periodic cell");
    int c = -1, nu = -1, x = -1;
    resolveVBAtoms(c, nu, x);
    m_vb_c = c;
    m_vb_nu = nu;
    m_vb_x = x;
    // h_Z (Eh), s0_Z per element of the attaching atom. Built-in: test_cases/revgfnff_q2b_evb/q2b_evb_stage2_params.py
    // (Dec 6, 2026) on the stage-1b diabats (R0 + R2 + R3, rho 0.345 A, CSR T3), r2SCAN-3c geometries of the Q0 set:
    // h_Z = H12 that reproduces the DLPNO-CCSD(T) forward barrier of the symmetric TS Z-CH3-Z (I: wB97X-3c, no DLPNO),
    // s0_Z = s of the attaching atom at that TS (so g = 1 there). C = carbon of CN-, O = oxygen of OH-, S = sulfur of SH-.
    // Element entries, no group table (design rule): any attaching atom of that element takes the entry.
    std::map<int, std::pair<double, double>> tab = {
        { 9, { 0.15068248, 1.334660 } }, { 17, { 0.07218798, 1.358930 } }, { 35, { 0.10213947, 1.325309 } },
        { 53, { 0.11347030, 1.299637 } }, { 8, { 0.08939884, 1.426807 } }, { 16, { 0.06141417, 1.384218 } },
        { 6, { 0.07832375, 1.399373 } },     // kcal/mol: F 94.55, Cl 45.30, Br 64.09, I 71.20, O 56.10, S 38.54, C 49.15
        // stage 2b (Dec 6, 2026): N of NH2- and P of PH2- by the same rule from the P6 DLPNO symmetric TS (A1n_ts_NH2_NH2_r,
        // A1n_ts_PH2_PH2; q2b_evb_2b.py), kcal/mol 7.69 and 15.54; before, these elements were an error
        { 7, { 0.01224997, 1.454522 } }, { 15, { 0.02477211, 1.385945 } } };
    // stage 2b (Dec 6, 2026): with rev_vb_cn_exclude the diabats are lower at the crossing point, so h_Z is made again by the same
    // rule on those diabats (q2b_evb_2b.py, CSR T3; I from DLPNO of the P6 data); s0_Z are the same geometries.
    if (m_vb_cn_exclude)
        tab = { { 9, { 0.11098997, 1.334660 } }, { 17, { 0.06666052, 1.358930 } }, { 35, { 0.06965389, 1.325309 } },
                { 53, { 0.06392434, 1.299637 } }, { 8, { 0.08085358, 1.426807 } }, { 16, { 0.06187618, 1.384218 } },
                { 6, { 0.08673543, 1.399373 } }, { 7, { 0.00961563, 1.454522 } }, { 15, { 0.02820900, 1.385945 } } };
    if (!m_vb_evb_table.empty()) {
        std::string spec = m_vb_evb_table;
        std::replace(spec.begin(), spec.end(), ';', ' ');
        std::istringstream in(spec);
        std::string tok;
        while (in >> tok) {
            int z = 0;
            double h = 0.0, s0 = 0.0;
            if (std::sscanf(tok.c_str(), "%d:%lf,%lf", &z, &h, &s0) != 3 || z <= 0 || !(h >= 0.0) || !(s0 > 0.0))
                throw std::runtime_error("GFN-FF: rev_vb_evb_table entry '" + tok + "' is not 'Z:h_Eh,s0' with h >= 0 and s0 > 0");
            tab[z] = { h, s0 };
        }
    }
    auto entry = [&](int atom) {
        auto it = tab.find(m_atoms[atom]);
        if (it == tab.end())
            throw std::runtime_error(fmt::format("GFN-FF: rev_vb_evb has no coupling entry for element Z = {} (atom {}); "
                                                 "give -gfnff.rev_vb_evb_table", m_atoms[atom], atom));
        return it->second;
    };
    const auto en = entry(nu), ex = entry(x);
    m_vb_evb_h0 = std::sqrt(en.first * ex.first);
    m_vb_evb_s0 = en.second + ex.second;
    auto rsum = [&](int atom) {
        const int z = m_atoms[atom];
        if (z <= 0 || z >= static_cast<int>(Elements::CovalentRadius.size()) || !(Elements::CovalentRadius[6] > 0.0))
            throw std::runtime_error(fmt::format("GFN-FF: rev_vb_evb: no covalent radius for Z = {}", z));
        return (Elements::CovalentRadius[6] + Elements::CovalentRadius[z]) * CurcumaUnit::Length::ANGSTROM_TO_BOHR;
    };
    m_vb_evb_rnu_bohr = rsum(nu);
    m_vb_evb_rx_bohr = rsum(x);
    m_vb_evb_ff[0].reset();
    m_vb_evb_ff[1].reset();
    if (CurcumaLogger::get_verbosity() >= 1)
        CurcumaLogger::result(fmt::format("rev_vb_evb: methyl C {}, Nu {} (Z {}), X {} (Z {}); sqrt(h_Nu h_X) = {:.4f} kcal/mol, "
                                          "s0_Nu + s0_X = {:.4f}, g {} beta = {:.4f}",
            c, nu, m_atoms[nu], x, m_atoms[x], m_vb_evb_h0 * 627.5094740631, m_vb_evb_s0, m_vb_evb_onesided ? "onesided" : "exp",
            m_vb_evb_onesided ? m_vb_evb_beta1 : m_vb_evb_beta));
}

double GFNFF::vbEvbCalculation(bool gradient)
{
    // build the two diabat instances at the first call after an initialisation
    for (int k = 0; k < 2; ++k) {
        if (m_vb_evb_ff[k])
            continue;
        json p = m_parameters;
        p.erase("gfnff");
        p.erase("geometry_file");
        p["cache_topology"] = false;
        p["print_timing"] = false;
        p["rev_vb_evb"] = false;
        p["rev_vb_diabat"] = (k == 0) ? "A" : "B";
        p["rev_vb_atoms"] = fmt::format("{},{},{}", m_vb_c, m_vb_nu, m_vb_x);
        p["rev_frag_soft_charge"] = false;   // stage-1b R0
        p["rev_vb_contact_rep"] = true;      // R2
        p["rev_vb_bond_dissoc"] = true;      // R3
        p["gfnff"] = p;                      // promote the keys with their spelling (see fragVariantParameters)
        auto sub = std::make_unique<GFNFF>(p);
        sub->setThreadCount(m_threads);
        Mol mol;
        mol.m_number_atoms = m_atomcount;
        mol.m_atoms = m_atoms;
        mol.m_geometry = m_geometry;
        mol.m_charge = m_charge;
        mol.m_spin = m_spin;
        mol.m_bonds = m_mol_bonds;
        bool ok = false;
        {
            FragQuiet quiet(0);
            ok = sub->InitialiseMolecule(mol) && !sub->eeqSolveFailed();
        }
        if (!ok)
            throw std::runtime_error(fmt::format("GFN-FF: rev_vb_evb: diabat {} failed to initialise", k == 0 ? "A" : "B"));
        m_vb_evb_ff[k] = std::move(sub);
    }
    double e[2];
    for (int k = 0; k < 2; ++k) {
        FragQuiet quiet(0);
        m_vb_evb_ff[k]->UpdateMolecule(m_geometry);
        e[k] = m_vb_evb_ff[k]->Calculation(gradient);
        if (!std::isfinite(e[k]) || m_vb_evb_ff[k]->eeqSolveFailed())
            throw std::runtime_error(fmt::format("GFN-FF: rev_vb_evb: diabat {} gave no valid energy", k == 0 ? "A" : "B"));
    }
    // coupling H12 = h0 exp(-beta (s_Nu + s_X - s0)), distances in Bohr (s is dimensionless)
    const Eigen::Vector3d dn = (m_geometry_bohr.row(m_vb_nu) - m_geometry_bohr.row(m_vb_c)).transpose();
    const Eigen::Vector3d dx = (m_geometry_bohr.row(m_vb_x) - m_geometry_bohr.row(m_vb_c)).transpose();
    const double rn = dn.norm(), rx = dx.norm();
    const double sigma = rn / m_vb_evb_rnu_bohr + rx / m_vb_evb_rx_bohr;
    // g: 'exp' (stage 2) exp(-beta x), or 'onesided' (stage 2b) exp(-b max(0, x)^2), x = sigma - sigma0; dgx = (dg/dsigma)/g
    const double xs = sigma - m_vb_evb_s0;
    double g, dgx;
    if (m_vb_evb_onesided) {
        const double xp = std::max(0.0, xs);
        g = std::exp(-m_vb_evb_beta1 * xp * xp);
        dgx = -2.0 * m_vb_evb_beta1 * xp;
    } else {
        g = std::exp(-m_vb_evb_beta * xs);
        dgx = -m_vb_evb_beta;
    }
    const double H = m_vb_evb_h0 * g;
    const double m = 0.5 * (e[0] + e[1]);
    const double d = 0.5 * (e[0] - e[1]);
    const double R = std::sqrt(d * d + H * H);
    const double E = m - R;
    const double cA2 = (R > 0.0) ? 0.5 * (1.0 - d / R) : 0.5;
    const double cB2 = 1.0 - cA2;
    const double cAcB2 = (R > 0.0) ? -H / R : 0.0;   // 2 c_A c_B
    if (gradient) {
        Matrix G = cA2 * m_vb_evb_ff[0]->Gradient() + cB2 * m_vb_evb_ff[1]->Gradient();   // Eh/Bohr
        // dH12/dx = H12 (dg/dsigma)/g dsigma/dx = dgx H12 dsigma/dx, dsigma/dx_Y = (x_Y - x_C) / (r_Y R_Y)
        if (cAcB2 != 0.0 && rn > 1e-12 && rx > 1e-12) {
            const double f = cAcB2 * (dgx * H);
            const Eigen::Vector3d gn = f * dn / (rn * m_vb_evb_rnu_bohr);
            const Eigen::Vector3d gx = f * dx / (rx * m_vb_evb_rx_bohr);
            G.row(m_vb_nu) += gn.transpose();
            G.row(m_vb_x) += gx.transpose();
            G.row(m_vb_c) -= (gn + gx).transpose();
        }
        m_gradient = G;
    }
    m_charges = cA2 * m_vb_evb_ff[0]->Charges() + cB2 * m_vb_evb_ff[1]->Charges();
    const int dom = (cA2 >= 0.5) ? 0 : 1;   // energy components: those of the dominant diabat (the coupling is in none)
    if (m_vb_evb_ff[dom]->m_workspace) {
        m_frag_blend_comp = m_vb_evb_ff[dom]->m_workspace->energyComponents();
        m_frag_blend_valid = true;
    }
    if (m_csr) {
        m_csr_offset_total = cA2 * m_vb_evb_ff[0]->m_csr_offset + cB2 * m_vb_evb_ff[1]->m_csr_offset;
        m_csr_feat_total.clear();
    }
    m_energy_total = E;
    m_vb_evb_last[0] = e[0];
    m_vb_evb_last[1] = e[1];
    m_vb_evb_last[2] = H;
    m_vb_evb_last[3] = cA2;
    m_vb_evb_last[4] = g;
    m_vb_evb_last[5] = sigma;
    if (CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::info(fmt::format("rev_vb_evb: E_A {:.10f} E_B {:.10f} H12 {:.10f} Eh, c_A^2 {:.6f}, g {:.6f}, s_Nu + s_X {:.6f}, E {:.10f} Eh",
            e[0], e[1], H, cA2, g, sigma, E));
    return E;
}
