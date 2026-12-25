/*
 * <FFWorkspace - Unified Force Field Workspace for Curcuma>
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
 * Claude Generated (March 2026): Core workspace logic — init, partition, calculate, reduce.
 */

#include "src/core/energy_calculators/ff_methods/gfnff_dev_options.h"
#include "src/core/energy_calculators/ff_methods/pme.h"  // Dec 2026 (lgfnff)
#include <cstring>
#include "ff_workspace.h"
#include "react_r5_profile.h"
#include "src/core/gpu_fallback.h"
#include "cn_calculator.h"
#include "gfnff_par.h"  // GFNFFParameters::gfnff_cn_rcov_bohr: the one CN radius source (Sep 2026)
#include "src/core/curcuma_logger.h"
#include "src/core/units.h"

#include <fmt/core.h>
#include <fmt/format.h>

#include <algorithm>
#include <atomic>
#include <cstdlib>
#include <cmath>

FFWorkspace::FFWorkspace(int num_threads)
    : m_num_threads(std::max(1, num_threads))
{
}

void FFWorkspace::setInteractionLists(GFNFFParameterSet&& params)
{
    ++m_topology_generation;  // Dec 4, 2026 (react on the GPU hybrid)
    // Move all interaction lists from parameter set (zero-copy)
    m_bonds = std::move(params.bonds);
    m_angles = std::move(params.angles);
    m_dihedrals = std::move(params.dihedrals);
    m_extra_dihedrals = std::move(params.extra_dihedrals);
    m_inversions = std::move(params.inversions);
    m_storsions = std::move(params.storsions);

    // Dispersion routing: D4 vs D3 (same logic as ForceField::setGFNFFParameters)
    m_dispersions.clear();
    m_d4_dispersions.clear();
    m_d4_compact.clear();            // Dec 2026 (H11): a new list starts in full storage
    m_d4_is_compact = false;
    m_d4_compact_rejected = false;
    if (params.dispersion_method == "d4" && !params.d4_compact.pairs.empty()) {
        installD4Compact(std::move(params.d4_compact));   // Dec 2026 (H18): the generator emitted it compact
    } else if (params.dispersion_method == "d4") {
        m_d4_dispersions = std::move(params.dispersions);
    } else {
        m_dispersions = std::move(params.dispersions);
    }

    m_bonded_reps = std::move(params.bonded_repulsions);
    m_nonbonded_reps = std::move(params.nonbonded_repulsions);
    m_coulombs = std::move(params.coulombs);

    m_hbonds = std::move(params.hbonds);
    ++m_hb_list_version;  // M4 (Nov 17, 2026): device copy of the rev H-bond candidates is stale
    sortHBondsByScope();  // merge Dec 20, 2026: scoped H-bond factors need the class order (no-op when off)
    if (m_record_hb_energies)
        m_hb_triple_energy.assign(m_hbonds.size(), 0.0);
    m_xbonds = std::move(params.xbonds);
    m_atm_triples = std::move(params.atm_triples);
    m_batm_triples = std::move(params.batm_triples);

    m_bond_hb_data = std::move(params.bond_hb_data);

    // UFF/QMDFF non-bonded pairs
    m_vdws = std::move(params.vdws);

    m_eeq_charges = std::move(params.eeq_charges);
    m_topology_charges = std::move(params.topology_charges);

    m_e0 = params.e0;

    // Method type and distance unit factor
    m_method_type = params.method_type;
    m_au = (m_method_type != FFMethodType::GFN_FF) ? CurcumaUnit::Length::angstrom_to_bohr_or_legacy(1.889726125) : 1.0;

    m_dispersion_enabled = params.dispersion_enabled;
    m_hbond_enabled = params.hbond_enabled;
    m_repulsion_enabled = params.repulsion_enabled;
    m_coulomb_enabled = params.coulomb_enabled;
    m_coulomb_implicit = params.coulomb_implicit;
    m_coulomb_implicit_rcut = params.coulomb_implicit_rcut;
    // Claude Generated (Nov 2026, coulomb_14_oo_scale): per-pair Coulomb factors (empty = reference)
    m_coul_pair_scale.clear();
    for (const auto& [i, j] : params.coulomb_scaled_pairs) {
        const long long a = std::min(i, j), b = std::max(i, j);
        m_coul_pair_scale[a * static_cast<long long>(m_natoms) + b] = params.coulomb_pair_scale;
    }

    // Build bonded pairs cache for fast repulsion lookup
    m_bonded_pairs.clear();
    for (const auto& bond : m_bonds) {
        m_bonded_pairs.insert({bond.i, bond.j});
        m_bonded_pairs.insert({bond.j, bond.i});
    }

    // Per-atom Coulomb self-energy parameters (for TERM 2+3 in postProcess).
    // Claude Generated (Sep 2026): prefer the dedicated per-atom fields
    // (GFNFF::generateCoulombSelfEnergyNative()), which are populated regardless
    // of pair count. Falling back to scanning m_coulombs (the previous, buggy
    // behaviour) only when a producer of GFNFFParameterSet doesn't fill the new
    // fields (e.g. UFF/QMDFF, which share this struct but have no EEQ self-energy)
    // — that fallback is empty for an isolated atom (0 pairs for N=1), which was
    // exactly the bug: native GFN-FF returned 0.0 Eh for any single charged atom
    // because the pair-derived vectors stayed empty and postProcess()'s
    // `m_coul_gam.size() == m_natoms` guard silently skipped the self-energy.
    if (params.coul_self_gam.size() == m_natoms && m_natoms > 0) {
        m_coul_chi_base = std::move(params.coul_self_chi_base);
        m_coul_gam = std::move(params.coul_self_gam);
        m_coul_alp = std::move(params.coul_self_alp);
        m_coul_cnf = std::move(params.coul_self_cnf);
        m_coul_chi_static = std::move(params.coul_self_chi_static);
    } else if (!m_coulombs.empty() && m_natoms > 0) {
        m_coul_chi_base = Vector::Zero(m_natoms);
        m_coul_gam = Vector::Zero(m_natoms);
        m_coul_alp = Vector::Zero(m_natoms);
        m_coul_cnf = Vector::Zero(m_natoms);
        m_coul_chi_static = Vector::Zero(m_natoms);

        std::vector<bool> atom_seen(m_natoms, false);
        for (const auto& coul : m_coulombs) {
            if (!atom_seen[coul.i]) {
                m_coul_chi_base(coul.i) = coul.chi_base_i;
                m_coul_gam(coul.i) = coul.gam_i;
                m_coul_alp(coul.i) = coul.alp_i;
                m_coul_cnf(coul.i) = coul.cnf_i;
                m_coul_chi_static(coul.i) = coul.chi_i;
                atom_seen[coul.i] = true;
            }
            if (!atom_seen[coul.j]) {
                m_coul_chi_base(coul.j) = coul.chi_base_j;
                m_coul_gam(coul.j) = coul.gam_j;
                m_coul_alp(coul.j) = coul.alp_j;
                m_coul_cnf(coul.j) = coul.cnf_j;
                m_coul_chi_static(coul.j) = coul.chi_j;
                atom_seen[coul.j] = true;
            }
        }
    }
}

void FFWorkspace::setAtomTypes(const std::vector<int>& atoms)
{
    m_atom_types = atoms;
    m_natoms = static_cast<int>(atoms.size());
    // rev-gfnff stage 3a(i) (Claude Generated, Sep 2026): the CN radii the pair correction in
    // calcBonds() needs. Built here (not lazily in a kernel) so that no worker thread writes it.
    // Claude Generated (Sep 2026): uses GFNFFParameters::gfnff_cn_rcov_bohr(), the one CN radius
    // source - this used to call CNCalculator::gfnffCNRadiusBohr(), a separate implementation
    // still on the old CODATA-1986-derived Angstrom->Bohr constant (see gfnff_par.h), which put
    // a systematic ~1-2.5e-10 Eh/bond offset between this corner-blending path and every other
    // CN evaluation in GFN-FF.
    m_rev_cn_rcov.resize(atoms.size());
    for (size_t i = 0; i < atoms.size(); ++i)
        m_rev_cn_rcov[i] = GFNFFParameters::gfnff_cn_rcov_bohr(atoms[i]);
}

void FFWorkspace::partition()
{
    // Claude Generated (Dec 2026): more partitions than threads for the GFN-FF terms (load balance on cores of different
    // speed, dev_ws_parts_per_thread, default 4 per thread from 4000 atoms on, else 1). Not with the periodic Ewald path, which runs one
    // partition per thread.
    m_num_parts = m_num_threads;
    if (m_num_threads > 1 && m_method_type == FFMethodType::GFN_FF && !m_coulomb_ewald) {
        // Default: 4 partitions per thread from 4000 atoms on (water boxes, 10 threads on a 6P+4E CPU: -5 % step time at
        // 5184 atoms, -3.8 % at 6591, neutral at 3000, +7 % at 1029 and +12 % at 309 atoms), else one per thread.
        static const int user_k = [] {
            const char* e = curcuma::gfnff::devopt("dev_ws_parts_per_thread");
            return e ? std::max(1, std::min(16, std::atoi(e))) : 0;
        }();
        const int k = user_k > 0 ? user_k : (m_natoms >= 4000 ? 4 : 1);
        m_num_parts = m_num_threads * k;
    }
    int T = m_num_parts;
    m_partitions.resize(T);
    m_accumulators.resize(T);

    for (int t = 0; t < T; ++t) {
        auto& pr = m_partitions[t];
        pr.bonds = linearRange(m_bonds.size(), t, T);
        pr.angles = linearRange(m_angles.size(), t, T);
        pr.dihedrals = linearRange(m_dihedrals.size(), t, T);
        pr.extra_dihedrals = linearRange(m_extra_dihedrals.size(), t, T);
        pr.inversions = linearRange(m_inversions.size(), t, T);
        pr.storsions = linearRange(m_storsions.size(), t, T);
        pr.dispersions = linearRange(m_dispersions.size(), t, T);
        pr.d4_dispersions = linearRange(d4PairCount(), t, T);
        pr.bonded_reps = linearRange(m_bonded_reps.size(), t, T);
        pr.nonbonded_reps = linearRange(m_nonbonded_reps.size(), t, T);
        pr.coulombs = linearRange(m_coulombs.size(), t, T);
        // Implicit Coulomb: split the OUTER atom index so that every thread gets roughly the
        // same number of (i<j) pairs - atom i carries natoms-1-i of them, so equal atom counts
        // would leave thread 0 with most of the work. Claude Generated (Sep 2026).
        if (m_coulomb_implicit && m_natoms > 1) {
            const double total = 0.5 * static_cast<double>(m_natoms) * (m_natoms - 1);
            auto atom_at = [&](int k) {                 // first atom whose prefix >= k/T of total
                if (k <= 0) return 0;
                if (k >= T) return m_natoms;
                const double want = total * k / T;
                // pairs(i) = i*natoms - i*(i+1)/2 solved for i
                const double n = m_natoms;
                const double disc = (n - 0.5) * (n - 0.5) - 2.0 * want;
                const int i = static_cast<int>(std::ceil((n - 0.5) - std::sqrt(std::max(0.0, disc))));
                return std::min(m_natoms, std::max(0, i));
            };
            pr.coulomb_atoms = { atom_at(t), atom_at(t + 1) };
        } else {
            pr.coulomb_atoms = { 0, 0 };
        }
        pr.hbonds = linearRange(m_hbonds.size(), t, T);
        pr.xbonds = linearRange(m_xbonds.size(), t, T);
        pr.atm_triples = linearRange(m_atm_triples.size(), t, T);
        pr.batm_triples = linearRange(m_batm_triples.size(), t, T);
        pr.vdws = linearRange(m_vdws.size(), t, T);
    }

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info(fmt::format("FFWorkspace: partitioned for {} threads, {} atoms",
            T, m_natoms));
        CurcumaLogger::param("bonds", std::to_string(m_bonds.size()));
        CurcumaLogger::param("angles", std::to_string(m_angles.size()));
        CurcumaLogger::param("dihedrals", std::to_string(m_dihedrals.size()));
        CurcumaLogger::param("dispersions", std::to_string(m_dispersions.size()));
        CurcumaLogger::param("coulombs", std::to_string(m_coulombs.size()));
    }
}

void FFWorkspace::setCNDerivatives(const Vector& cn, const Vector& cnf,
                                    const CNDerivStore& dcn)
{
    m_cn = cn;
    m_cnf = cnf;
    m_dcn = dcn;
}

// Claude Generated (Aug 2026): react topology mode — full list swap on a live workspace.
void FFWorkspace::rebuildInteractionLists(GFNFFParameterSet&& params)
{
    setInteractionLists(std::move(params));
    partition();
}

void FFWorkspace::setRecordHBondEnergies(bool on)
{
    m_user_record_hb = on;
    on = on || (m_hb_cross_on && m_want_virial);   // HB-X: the crossing pass reads the per-triple energies
    m_record_hb_energies = on;
    m_hb_triple_energy.clear();
    if (on)
        m_hb_triple_energy.assign(m_hbonds.size(), 0.0);
}

std::vector<GFNFFHBondEnergy> FFWorkspace::hydrogenBondEnergies() const
{
    std::vector<GFNFFHBondEnergy> out;
    if (!m_user_record_hb || !m_record_hb_energies || m_hb_triple_energy.size() != m_hbonds.size())
        return out;
    out.reserve(m_hbonds.size());
    for (std::size_t i = 0; i < m_hbonds.size(); ++i)
        out.push_back({ m_hbonds[i].i, m_hbonds[i].j, m_hbonds[i].k, m_hbonds[i].case_type, m_hb_triple_energy[i] });
    return out;
}

// Claude Generated (Dec 2026, large-system profiling): see the declaration.
std::vector<std::pair<std::string, size_t>> FFWorkspace::memoryReport() const
{
    std::vector<std::pair<std::string, size_t>> r;
    auto vec = [](const auto& v) { return v.capacity() * sizeof(typename std::decay_t<decltype(v)>::value_type); };
    auto mat = [](const auto& m) { return static_cast<size_t>(m.size()) * sizeof(double); };
    r.emplace_back(fmt::format("WS D4 pairs m_d4_dispersions ({} x {} B)", m_d4_dispersions.size(), sizeof(GFNFFDispersion)), vec(m_d4_dispersions));
    r.emplace_back(fmt::format("WS D4 pairs compact ({} x {} B)", m_d4_compact.size(), sizeof(D4PairCompact)), vec(m_d4_compact));   // Dec 2026 (H11)
    r.emplace_back(fmt::format("WS D3/other dispersions ({})", m_dispersions.size()), vec(m_dispersions));
    r.emplace_back(fmt::format("WS non-bonded repulsion ({} x {} B)", m_nonbonded_reps.size(), sizeof(GFNFFRepulsion)), vec(m_nonbonded_reps));
    r.emplace_back(fmt::format("WS bonded repulsion ({})", m_bonded_reps.size()), vec(m_bonded_reps));
    r.emplace_back(fmt::format("WS explicit Coulomb pairs ({} x {} B; implicit={})", m_coulombs.size(), sizeof(GFNFFCoulomb),
                               m_coulomb_implicit ? 1 : 0), vec(m_coulombs));
    r.emplace_back(fmt::format("WS HB triples ({}) + XB ({}) + HB grad entries", m_hbonds.size(), m_xbonds.size()),
                   vec(m_hbonds) + vec(m_xbonds) + vec(m_hb_grad_entries) + vec(m_hb_grad_offsets) + vec(m_hb_grad_list) + vec(m_hb_triple_energy));
    r.emplace_back("WS bonded terms (bonds, angles, dihedrals, inversions, storsions, bond_hb)",
                   vec(m_bonds) + vec(m_angles) + vec(m_dihedrals) + vec(m_extra_dihedrals) + vec(m_inversions) + vec(m_storsions) + vec(m_bond_hb_data));
    r.emplace_back(fmt::format("WS CN derivative store m_dcn ({} pairs x {} B)", m_dcn.pairs.size(), sizeof(CNDerivPair)),
                   vec(m_dcn.pairs) + mat(m_dcn.diag));
    size_t acc = 0;
    for (const auto& a : m_accumulators) {
        acc += mat(a.gradient) + mat(a.dEdcn) + mat(a.dEdcn_bond) + mat(a.coulomb_potentials);
        acc += mat(a.grad_bond) + mat(a.grad_angle) + mat(a.grad_torsion) + mat(a.grad_repulsion) + mat(a.grad_coulomb)
             + mat(a.grad_dispersion) + mat(a.grad_hb) + mat(a.grad_xb) + mat(a.grad_batm) + mat(a.grad_atm);
    }
    r.emplace_back(fmt::format("WS per-partition accumulators ({})", m_accumulators.size()), acc);
    return r;
}

// Claude Generated (Dec 2026): class of a triple for the scoped H-bond factors: 0 donor and acceptor in the region,
// 1 one of them, 2 neither (also without a region).
void FFWorkspace::sortHBondsByScope()
{
    m_hbs_end[0] = m_hbs_end[1] = m_hbs_end[2] = static_cast<int>(m_hbonds.size());
    if (!m_hbs_active) return;
    ++m_hb_list_version;  // the order of m_hbonds changes (M4 device copy of the rev H-bond candidates)
    auto cls = [this](const GFNFFHydrogenBond& h) {
        const bool a = m_hbs_region[h.i] != 0, b = m_hbs_region[h.k] != 0;
        return (a && b) ? 0 : ((a || b) ? 1 : 2);
    };
    std::stable_sort(m_hbonds.begin(), m_hbonds.end(), [&](const GFNFFHydrogenBond& x, const GFNFFHydrogenBond& y) { return cls(x) < cls(y); });
    int c[3] = { 0, 0, 0 };
    for (const auto& h : m_hbonds) ++c[cls(h)];
    m_hbs_end[0] = c[0]; m_hbs_end[1] = c[0] + c[1]; m_hbs_end[2] = c[0] + c[1] + c[2];
}

void FFWorkspace::updateHBonds(const std::vector<GFNFFHydrogenBond>& hbonds)
{
    m_hbonds = hbonds;
    ++m_hb_list_version;  // M4 (Nov 17, 2026)
    sortHBondsByScope();
    if (m_record_hb_energies)
        m_hb_triple_energy.assign(m_hbonds.size(), 0.0);
    // Re-partition HB ranges only
    int T = m_num_parts;
    for (int t = 0; t < T; ++t) {
        m_partitions[t].hbonds = linearRange(m_hbonds.size(), t, T);
    }
}

void FFWorkspace::updateXBonds(const std::vector<GFNFFHalogenBond>& xbonds)
{
    m_xbonds = xbonds;
    // Re-partition XB ranges only
    int T = m_num_parts;
    for (int t = 0; t < T; ++t) {
        m_partitions[t].xbonds = linearRange(m_xbonds.size(), t, T);
    }
}

void FFWorkspace::updateRepulsion(const std::vector<GFNFFRepulsion>& bonded_reps,
                                   const std::vector<GFNFFRepulsion>& nonbonded_reps)
{
    m_bonded_reps = bonded_reps;
    m_nonbonded_reps = nonbonded_reps;
    // Re-partition repulsion ranges only (same pattern as updateHBonds/updateXBonds)
    int T = m_num_parts;
    for (int t = 0; t < T; ++t) {
        m_partitions[t].bonded_reps = linearRange(m_bonded_reps.size(), t, T);
        m_partitions[t].nonbonded_reps = linearRange(m_nonbonded_reps.size(), t, T);
    }
}

void FFWorkspace::updateD4Dispersions(std::vector<GFNFFDispersion>&& pairs)
{
    // Claude Generated (Sep 2026): same swap + re-partition pattern as updateRepulsion().
    std::vector<D4PairCompact>().swap(m_d4_compact);   // Dec 2026 (H11): drop the compact copy of the former list
    m_d4_is_compact = false;
    m_d4_compact_rejected = false;
    m_d4_dispersions = std::move(pairs);
    int T = m_num_parts;
    for (int t = 0; t < T; ++t)
        m_partitions[t].d4_dispersions = linearRange(m_d4_dispersions.size(), t, T);
}

void FFWorkspace::installD4Compact(D4CompactPairList&& list)
{
    std::vector<GFNFFDispersion>().swap(m_d4_dispersions);
    m_d4_compact = std::move(list.pairs);
    m_d4c_slot = std::move(list.slot);
    m_d4c_K = list.K;
    m_d4c_r4r2 = std::move(list.r4r2);
    m_d4c_r0sq = std::move(list.r0sq);
    m_d4c_zeta = std::move(list.zeta);
    m_d4c_rcut = list.rcut;
    m_d4_is_compact = true;
    m_d4_compact_rejected = false;
}

void FFWorkspace::updateD4CompactPairs(D4CompactPairList&& list)
{
    installD4Compact(std::move(list));
    for (int t = 0; t < m_num_parts; ++t)
        m_partitions[t].d4_dispersions = linearRange(m_d4_compact.size(), t, m_num_parts);
}

std::vector<GFNFFDispersion> FFWorkspace::releaseD4DispersionStorage()
{
    expandD4Pairs();                 // Dec 2026 (H11): hand out full storage
    std::vector<GFNFFDispersion> out;
    out.swap(m_d4_dispersions);
    for (int t = 0; t < m_num_parts; ++t)
        m_partitions[t].d4_dispersions = linearRange(0, t, m_num_parts);
    return out;
}

// Claude Generated (Dec 2026, H11): compact D4 pair storage. Conditions: GFN-FF, fused C6 view (C6 and dC6/dCN
// are then evaluated in the loop and no per-step C6 refresh writes the list), per-atom zeta known; with or without
// a periodic cell (the compact kernel forms the minimum image as the full one does). Every pair is checked bit for bit: r4r2ij and
// R0^2 against the table entry of its element pair, zetac6 against zeta_i * zeta_j (the product the generator
// stored), r_cut against the list value. One mismatch keeps the full list (and stops retrying for this list).
void FFWorkspace::compactD4Pairs()
{
    if (m_d4_is_compact || m_d4_compact_rejected || m_d4_dispersions.empty())
        return;
    // Merge Dec 19, 2026 (revgfnff): swapState() and the corner lists exchange full D4 lists only; with rev-gfnff the
    // list stays in full storage (see GFNFF::d4CompactBuildWanted()).
    if (m_rev.enabled || !m_corners.empty())
        return;
    const D4FusedC6View* fv = m_d4_fused_c6;
    if (!fv || !fv->slot || fv->K <= 0 || !m_d4_atom_zeta || static_cast<int>(m_d4_atom_zeta->size()) != m_natoms) {
        return;   // conditions may change (view set later): no rejection mark
    }
    const int K = fv->K;
    std::vector<double> r4(static_cast<size_t>(K) * K, 0.0), r0(static_cast<size_t>(K) * K, 0.0);
    std::vector<char> seen(static_cast<size_t>(K) * K, 0);
    const std::vector<double>& z = *m_d4_atom_zeta;
    const double rcut = m_d4_dispersions.front().r_cut;
    auto same = [](double a, double b) { return std::memcmp(&a, &b, sizeof(double)) == 0; };
    bool ok = true;
    for (const auto& d : m_d4_dispersions) {
        if (d.i < 0 || d.j < 0 || d.i >= m_natoms || d.j >= m_natoms) { ok = false; break; }
        const int si = fv->slot[d.i], sj = fv->slot[d.j];
        if (si < 0 || sj < 0 || si >= K || sj >= K) { ok = false; break; }
        const size_t e = static_cast<size_t>(si) * K + sj;
        if (!seen[e]) { seen[e] = 1; r4[e] = d.r4r2ij; r0[e] = d.r0_squared; }
        const double zz = z[d.i] * z[d.j];
        if (!same(r4[e], d.r4r2ij) || !same(r0[e], d.r0_squared) || !same(zz, d.zetac6) || !same(rcut, d.r_cut)) {
            ok = false;
            break;
        }
    }
    if (!ok) {
        m_d4_compact_rejected = true;
        return;
    }
    m_d4_compact.resize(m_d4_dispersions.size());
    for (size_t k = 0; k < m_d4_dispersions.size(); ++k) {
        const auto& d = m_d4_dispersions[k];
        m_d4_compact[k] = D4PairCompact{ d.i, d.j, d.C6 };
    }
    m_d4c_slot.assign(fv->slot, fv->slot + m_natoms);
    m_d4c_K = K;
    m_d4c_r4r2.swap(r4);
    m_d4c_r0sq.swap(r0);
    m_d4c_zeta = z;
    m_d4c_rcut = rcut;
    std::vector<GFNFFDispersion>().swap(m_d4_dispersions);   // free the 48 B list
    m_d4_is_compact = true;
}

// Claude Generated (Dec 2026, H11): inverse of compactD4Pairs(); every field gets the value it had.
void FFWorkspace::expandD4Pairs() const
{
    if (!m_d4_is_compact)
        return;
    std::vector<GFNFFDispersion> full(m_d4_compact.size());
    for (size_t k = 0; k < m_d4_compact.size(); ++k) {
        const auto& c = m_d4_compact[k];
        GFNFFDispersion& d = full[k];
        const size_t e = static_cast<size_t>(m_d4c_slot[c.i]) * m_d4c_K + m_d4c_slot[c.j];
        d.i = c.i;
        d.j = c.j;
        d.C6 = c.C6;
        d.r4r2ij = m_d4c_r4r2[e];
        d.r0_squared = m_d4c_r0sq[e];
        d.r_cut = m_d4c_rcut;
        d.zetac6 = m_d4c_zeta[c.i] * m_d4c_zeta[c.j];
    }
    std::vector<D4PairCompact>().swap(m_d4_compact);
    m_d4_dispersions.swap(full);
    m_d4_is_compact = false;
}

void FFWorkspace::updateCoulombPairs(std::vector<GFNFFCoulomb>&& pairs)
{
    // Claude Generated (Sep 2026): same swap + re-partition pattern as updateRepulsion().
    // The per-atom self-energy parameters (m_coul_*) are topology-only and stay untouched.
    m_coulombs = std::move(pairs);
    int T = m_num_parts;
    for (int t = 0; t < T; ++t)
        m_partitions[t].coulombs = linearRange(m_coulombs.size(), t, T);
}

void FFWorkspace::updateBondHBData(const std::vector<int>& nr_hb, std::vector<BondHBEntry>&& data)
{
    // Claude Generated (Sep 2026): see the declaration. nr_hb is indexed like m_bonds.
    const size_t nb = std::min(nr_hb.size(), m_bonds.size());
    for (size_t b = 0; b < nb; ++b)
        m_bonds[b].nr_hb = nr_hb[b];
    m_bond_hb_data = std::move(data);
}

void FFWorkspace::setCoulombSelfEnergyParams(const Vector& chi_base, const Vector& gam,
                                               const Vector& alp, const Vector& cnf,
                                               const Vector& chi_static)
{
    m_coul_chi_base = chi_base;
    m_coul_gam = gam;
    m_coul_alp = alp;
    m_coul_cnf = cnf;
    m_coul_chi_static = chi_static;
}

// Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED B2)
void FFWorkspace::setEwald(const curcuma::ewald::EwaldParameters& p)
{
    if (!m_cell_bohr.active)
        throw std::runtime_error("FFWorkspace::setEwald: no periodic cell set");
    m_ewald = std::make_unique<curcuma::ewald::EwaldSum>(m_cell_bohr, p);  // throws for r_cut > L_min/2 (w_min/2 of a skewed cell)
    m_coulomb_ewald = true;
    if (m_num_parts != m_num_threads) partition();   // the Ewald path runs one partition per thread
}

// Claude Generated (Nov 2026, S2): the Ewald pair part alone, for the GPU hybrid (see ff_workspace.h)
double FFWorkspace::evaluateEwaldCoulomb(const Matrix& geometry_bohr, const Vector& charges, bool gradient,
                                         Matrix* gradient_out, curcuma::ewald::EwaldEnergyTerms* terms_out)
{
    if (!ewaldActive() || m_method_type != FFMethodType::GFN_FF)
        throw std::runtime_error("FFWorkspace::evaluateEwaldCoulomb: Ewald sum not set up (setEwald)");
    if (geometry_bohr.rows() != m_natoms || m_coul_alp.size() != m_natoms || charges.size() != m_natoms)
        throw std::runtime_error("FFWorkspace::evaluateEwaldCoulomb: geometry, alp and charges must have natoms rows");
    m_geometry = geometry_bohr;
    m_eeq_charges = charges;
    m_do_gradient = gradient;
    m_ewald_terms = curcuma::ewald::EwaldEnergyTerms();
    m_ewald_setup_ms = 0.0;
    const bool want_virial = m_want_virial && gradient;
    m_virial_valid = false;  // N1: the hybrid result holds no atomic virial of the local terms (setHybridVirial)
    m_result_virial.reset();
    double e_pair = 0.0;
    bool on_device = false;
    // A2/S3a (Nov 2026, Claude Generated): the CUDA hybrid evaluates the real-space and reciprocal pair part on the
    // device (EwaldDeviceOps, prepared by the EEQ solve of the same step or here); self and background below as on
    // the CPU. A device failure is a counted fallback to the CPU code in the else branch.
    if (m_ewald_device) {
        const auto t0 = std::chrono::high_resolution_clock::now();
        const Eigen::MatrixXd pos = m_geometry;
        Eigen::MatrixXd g;
        Eigen::Matrix3d vir = Eigen::Matrix3d::Zero();
        curcuma::ewald::EwaldEnergyTerms t;
        on_device = m_ewald_device->prepare(*m_ewald, pos, m_coul_alp)
            && m_ewald_device->evaluate(m_eeq_charges, t, gradient ? &g : nullptr, want_virial ? &vir : nullptr);
        m_ewald_setup_ms = m_ewald_device->lastPrepareMs();
        if (on_device) {
            m_ewald_terms.real = t.real;
            m_ewald_terms.reciprocal = t.reciprocal;
            e_pair = t.real + t.reciprocal;
            if (gradient && gradient_out)
                *gradient_out = g;  // N x 3 Eh/Bohr (column- to row-major copy)
            if (want_virial)
                m_result_virial.coulomb = vir;
            m_ewald_real_ms = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t0).count();
            m_ewald_recip_ms = 0.0;
        } else {
            curcuma::reportGpuFallback("gfnff_periodic_ewald_device", "Ewald Coulomb: " + m_ewald_device->lastError());
        }
    }
    if (!on_device) {
        {
            // the same build (or lookup, when the periodic EEQ solve of this step built it) as in calculate()
            auto t0 = std::chrono::high_resolution_clock::now();
            if (!m_ewald_cache)
                m_ewald_cache = std::make_shared<curcuma::ewald::EwaldGeometryCache>();
            const Eigen::MatrixXd pos = m_geometry;
            auto run = [this](int T, const std::function<void(int)>& f) {
                std::vector<std::future<void>> futures;
                futures.reserve(T - 1);
                for (int t = 1; t < T; ++t)
                    futures.push_back(m_pool->enqueue([&f, t]() { f(t); }));
                f(0);
                for (auto& fu : futures)
                    fu.get();
            };
            const int T = (m_pool && m_num_threads > 1) ? m_num_threads : 1;
            m_ewald->buildGeometryCache(pos, &m_coul_alp, *m_ewald_cache, m_ewald_kernel_cap_bytes, T,
                T > 1 ? curcuma::ewald::EwaldParallelFor(run) : curcuma::ewald::EwaldParallelFor());
            m_ewald_setup_ms = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t0).count();
        }
        // A1 (Nov 2026): with the virial requested the Ewald kernels run their VIRIAL instantiation (calcCoulombEwald
        // dispatches on m_want_virial), so the accumulators' virial is reset as well; the result goes to
        // m_result_virial.coulomb / coulomb_bg below and the GPU wrapper completes it (setHybridVirial).
        for (int t = 0; t < m_num_threads; ++t)
            m_accumulators[t].reset(m_natoms, gradient, /*store_components=*/false, /*want_potentials=*/false, want_virial);
        if (m_num_threads == 1 || !m_pool) {
            calcCoulombEwald(0);
        } else {
            std::vector<std::future<void>> futures;
            futures.reserve(m_num_threads - 1);
            for (int t = 1; t < m_num_threads; ++t)
                futures.push_back(m_pool->enqueue([this, t]() { calcCoulombEwald(t); }));
            calcCoulombEwald(0);
            for (auto& f : futures)
                f.get();
        }
        // partition order, as reduce()
        m_ewald_real_ms = m_ewald_recip_ms = 0.0;
        if (gradient && gradient_out) {
            if (gradient_out->rows() != m_natoms || gradient_out->cols() != 3)
                gradient_out->resize(m_natoms, 3);
            gradient_out->setZero();
        }
        for (int t = 0; t < m_num_threads; ++t) {
            const auto& acc = m_accumulators[t];
            if (want_virial)
                m_result_virial.coulomb += acc.virial.coulomb;  // partition order, as reduce()
            e_pair += acc.energy.coulomb;
            m_ewald_terms.real += acc.ewald_real;
            m_ewald_terms.reciprocal += acc.ewald_recip;
            m_ewald_real_ms += acc.ewald_real_ms;
            m_ewald_recip_ms += acc.ewald_recip_ms;
            if (gradient && gradient_out)
                *gradient_out += acc.gradient;
        }
    }
    curcuma::ewald::EwaldResult tail;
    m_ewald->selfAndBackground(m_eeq_charges, &m_coul_alp, /*want_potentials=*/false, tail);
    m_ewald_terms.self = tail.terms.self;
    m_ewald_terms.background = tail.terms.background;
    m_ewald_terms.gaussian_background = tail.terms.gaussian_background;
    e_pair += tail.terms.self + tail.terms.background + tail.terms.gaussian_background;
    if (want_virial)
        m_result_virial.coulomb_bg += curcuma::ewald::EwaldSum::backgroundVirial(m_ewald_terms);  // as postProcessVirial
    if (terms_out)
        *terms_out = m_ewald_terms;
    return e_pair;
}

// Claude Generated (Nov 2026, GPU_PERIODIC_GAPS A1): see ff_workspace.h
void FFWorkspace::setHybridVirial(const FFVirialComponents& v)
{
    m_result_virial = v;
    m_virial_valid = true;
}

// Claude Generated (Nov 2026, CPU threading pass stage 4): phase trace switch and split, timing only
namespace {
thread_local double tl_ws_execute_ms = -1.0, tl_ws_reduce_ms = -1.0, tl_ws_post_ms = -1.0;
}
bool FFWorkspace::phaseTraceEnabled()
{
    static const bool on = curcuma::gfnff::devflag("dev_phase");
    return on;
}
double FFWorkspace::lastExecuteMs() { return tl_ws_execute_ms; }
double FFWorkspace::lastReduceMs() { return tl_ws_reduce_ms; }
double FFWorkspace::lastPostMs() { return tl_ws_post_ms; }

double FFWorkspace::calculateSingle(bool gradient)
{
    const bool do_timing = (CurcumaLogger::get_verbosity() >= 2) || phaseTraceEnabled();
    auto t_calc_start = do_timing ? std::chrono::high_resolution_clock::now() : std::chrono::time_point<std::chrono::high_resolution_clock>{};
    double t_execute = 0.0, t_reduce = 0.0, t_post = 0.0;

    m_do_gradient = gradient;
    if (m_method_type == FFMethodType::GFN_FF)
        compactD4Pairs();            // Dec 2026 (H11): no-op unless a fresh full D4 list can be stored compactly

    // Periodic Coulomb (Claude Generated, Nov 2026, B2): the real-space pair list (minimum image, r < r_cut,
    // linked cells) and the phase table of this geometry, built once here before the partitions read them.
    // Not reached without setEwald(): the non-periodic path is bitwise what it was.
    m_ewald_terms = curcuma::ewald::EwaldEnergyTerms();
    m_ewald_setup_ms = 0.0;
    // Nov 15, 2026 (gpu_cell): the host part of the revgfnff GPU hybrid evaluates no Coulomb (m_host_hybrid; the periodic
    // hybrid's Ewald pair term is FFWorkspace::evaluateEwaldCoulomb()), so it needs no Ewald geometry cache either.
    const bool ewald_now = ewaldActive() && m_coulomb_enabled && !m_host_hybrid && m_method_type == FFMethodType::GFN_FF;
    if (ewald_now) {
        if (m_coul_alp.size() != m_natoms || m_eeq_charges.size() != m_natoms)
            throw std::runtime_error("FFWorkspace: Ewald Coulomb needs per-atom alp and EEQ charges of size natoms");
        auto t0 = std::chrono::high_resolution_clock::now();
        // P1 (Nov 2026): built once per geometry; when the periodic EEQ solve of this step already built it for the
        // same positions, widths and parameters (shared object, bitwise key), this is a lookup.
        if (!m_ewald_cache)
            m_ewald_cache = std::make_shared<curcuma::ewald::EwaldGeometryCache>();
        const Eigen::MatrixXd pos = m_geometry;  // column-major copy (RowMajor workspace geometry)
        auto run = [this](int T, const std::function<void(int)>& f) {
            std::vector<std::future<void>> futures;
            futures.reserve(T - 1);
            for (int t = 1; t < T; ++t)
                futures.push_back(m_pool->enqueue([&f, t]() { f(t); }));
            f(0);
            for (auto& fu : futures)
                fu.get();
        };
        const int T = (m_pool && m_num_threads > 1) ? m_num_threads : 1;
        // Dec 2026 (lgfnff, experimental): with PME the mesh object holds pair list and mesh data of this geometry
        if (auto* pme = m_pme_host; pme && !m_want_coulomb_potentials) {
            pme->setThreads(T);
            pme->prepare(*m_ewald, pos, m_coul_alp);
        }
        else
            m_ewald->buildGeometryCache(pos, &m_coul_alp, *m_ewald_cache, m_ewald_kernel_cap_bytes, T,
                T > 1 ? curcuma::ewald::EwaldParallelFor(run) : curcuma::ewald::EwaldParallelFor());
        m_ewald_setup_ms = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t0).count();
    }
    const bool want_pot = ewald_now && m_want_coulomb_potentials;
    // N1 (Nov 2026): the atomic virial is a by-product of the gradient kernels (virial instantiations)
    const bool want_virial = m_want_virial && gradient && m_method_type == FFMethodType::GFN_FF;
    m_virial_valid = false;
    if (want_virial)
        m_result_virial.reset();

    // Select execute function based on method type
    auto executeMethod = [this](int t) {
        if (m_method_type == FFMethodType::UFF)
            executeUFF(t);
        else if (m_method_type == FFMethodType::QMDFF)
            executeQMDFF(t);
        else if (m_method_type == FFMethodType::CG)
            executeCG(t);
        else
            executeGFNFF(t);
    };

    // Thread-safety fix (Jun 2026): GFN-FF HB coordination numbers write the SHARED
    // m_bonds[].hb_cn_H and m_hb_grad_entries, which calcBonds() then reads. Previously
    // computeHBCoordinationNumbers(0) ran inside partition 0's executeGFNFF with NO barrier
    // before partitions 1..N ran calcBonds — so the other threads read a half-written
    // hb_cn_H (wrong bond exponent -> non-deterministic bond energy, ~0.2 Eh drift on
    // many-fragment systems) and raced on the m_hb_grad_entries push_back. Compute it ONCE
    // here on the main thread, before the parallel dispatch; partitions now only read it.
    // Nov 2026 (M3 timing): wall time of the serial pre-dispatch lists (HB CN, hbcoop pairs, hbq triples, ionq2 counts)
    double t_hbcn = 0.0, t_prelists = 0.0;
    auto t_pre0 = do_timing ? std::chrono::high_resolution_clock::now() : std::chrono::time_point<std::chrono::high_resolution_clock>{};
    if (m_method_type == FFMethodType::GFN_FF)
        computeHBCoordinationNumbers(0);
    if (do_timing) {
        t_hbcn = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t_pre0).count();
        t_pre0 = std::chrono::high_resolution_clock::now();
    }
    // hb_cooperativity (Claude Generated, Nov 2026): the smooth H-bond counts of the current geometry, read by every
    // partition's calcHydrogenBonds; same place and reason as the HB coordination numbers above.
    if (m_method_type == FFMethodType::GFN_FF && m_hbond_enabled && hbCooperativityActive())
        computeHBCooperativityCounts();
    // adjacent-pair cooperativity term (Claude Generated, Nov 2026): the pair list of the current geometry
    // M4 (Nov 17, 2026): with setHostSkipHBTerms the GPU hybrid evaluates hbcoop and hbq on the device
    if (m_method_type == FFMethodType::GFN_FF && m_hbond_enabled && m_hbcoop.enabled && !m_host_skip_hb_terms)
        buildHBCoopPairs();
    // charge-assisted H-bond term (Claude Generated, Nov 2026, rev-gfnff, opt-in): the triple list of the current geometry
    if (m_method_type == FFMethodType::GFN_FF && m_hbond_enabled && m_hbq.enabled && !m_host_skip_hb_terms)
        buildHBQAssistTriples();
    // ion-pair contact term (Claude Generated, Nov 12, 2026, rev-gfnff, opt-in): the pair list is a constant of the
    // topology (built once), the contact counts N_AB belong to the current geometry
    if (m_method_type == FFMethodType::GFN_FF && m_ionq2.enabled) {
        if (!m_ionq2_built)
            buildIonQ2Pairs();
        computeIonQ2Counts();
    }
    if (do_timing)
        t_prelists = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t_pre0).count();

    // Claude Generated (Nov 2026, GPU inventory): wall time of the serial rev-gfnff phases of this call, printed at
    // verbosity >= 2 below so that the per-term table of the energy report accounts for them (timing only).
    double t_rev_prepare = 0.0, t_rev_over = 0.0, t_rev_share = 0.0, t_rev_sqe = 0.0;
    auto t_rev0 = do_timing ? std::chrono::high_resolution_clock::now() : std::chrono::time_point<std::chrono::high_resolution_clock>{};
    // rev-gfnff stage 3a(ii) (Sep 2026): the valence share of a bond needs the atom's complete
    // bond-order sum, so it is built once per corner on the main thread, before the partitions.
    if (m_rev.enabled && m_rev.valence_share && m_method_type == FFMethodType::GFN_FF)
        prepareValenceShare();
    // rev-gfnff stage 3a(iii) (Sep 2026): the per-bond well-form parameters of this corner. Same
    // place and the same reason - the erf-Morse form needs a bisection for its offset, which must
    // not run inside the per-partition energy loop.
    if (m_rev.enabled && m_rev.well_form != 0 && m_method_type == FFMethodType::GFN_FF)
        prepareWellForms();
    if (do_timing)
        t_rev_prepare = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t_rev0).count();

    auto t0 = do_timing ? std::chrono::high_resolution_clock::now() : std::chrono::time_point<std::chrono::high_resolution_clock>{};
    if (m_num_threads == 1) {
        // T=1: Direct call, zero pool overhead
        m_accumulators[0].reset(m_natoms, gradient, m_store_components, want_pot, want_virial);
        executeMethod(0);

        // acc[0] IS the result — zero-copy swap
        m_result_energy = m_accumulators[0].energy;
        m_result_timings = m_accumulators[0].timings;  // Claude Generated (May 2026): per-term timing
        m_ewald_terms.real = m_accumulators[0].ewald_real;       // B2
        m_ewald_terms.reciprocal = m_accumulators[0].ewald_recip;
        m_ewald_real_ms = m_accumulators[0].ewald_real_ms;
        m_ewald_recip_ms = m_accumulators[0].ewald_recip_ms;
        if (want_virial)
            m_result_virial = m_accumulators[0].virial;  // N1
        if (want_pot)
            m_result_coulomb_potentials.swap(m_accumulators[0].coulomb_potentials);
        else
            m_result_coulomb_potentials.resize(0);
        if (gradient) {
            m_result_gradient.swap(m_accumulators[0].gradient);
            m_dEdcn_total = m_accumulators[0].dEdcn;
            m_dEdcn_bond_total = m_accumulators[0].dEdcn_bond;
            m_dEdshare_total = m_accumulators[0].dEdshare;
        }
        if (m_store_components && gradient) {
            m_result_grad_bond.swap(m_accumulators[0].grad_bond);
            m_result_grad_angle.swap(m_accumulators[0].grad_angle);
            m_result_grad_torsion.swap(m_accumulators[0].grad_torsion);
            m_result_grad_repulsion.swap(m_accumulators[0].grad_repulsion);
            m_result_grad_coulomb.swap(m_accumulators[0].grad_coulomb);
            m_result_grad_dispersion.swap(m_accumulators[0].grad_dispersion);
            m_result_grad_hb.swap(m_accumulators[0].grad_hb);
            m_result_grad_xb.swap(m_accumulators[0].grad_xb);
            m_result_grad_batm.swap(m_accumulators[0].grad_batm);
            m_result_grad_atm.swap(m_accumulators[0].grad_atm);
            m_result_grad_hbcoop.swap(m_accumulators[0].grad_hbcoop);
            m_result_grad_hbq.swap(m_accumulators[0].grad_hbq);
            m_result_grad_ionq2.swap(m_accumulators[0].grad_ionq2);
        }
    } else {
        // T>1: Pool + barrier. Claude Generated (Dec 2026): the m_num_parts partitions (a multiple of the thread count
        // for GFN-FF, see partition()) are taken from a counter in ascending order, so a slow core takes fewer of them;
        // every partition has its own accumulator and reduce() adds them in index order (same sums for any schedule).
        // Nov 15, 2026 (CPU thread scaling, revgfnff): each partition zeroes its own accumulator on the thread that takes it
        // (up to 14 N x 3 matrices with the gradient components; a serial loop over all partitions before).
        auto resetAndRun = [this, &executeMethod, gradient, want_pot, want_virial](int p) {
            m_accumulators[p].reset(m_natoms, gradient, m_store_components, want_pot, want_virial);
            executeMethod(p);
        };

        const bool want_balance = do_timing && CurcumaLogger::get_verbosity() >= 3;
        std::vector<double> busy_ms(m_num_threads, 0.0);
        std::atomic<int> next_part(0);
        auto worker = [this, &resetAndRun, &next_part, &busy_ms, want_balance](int t) {
            for (int p = next_part.fetch_add(1); p < m_num_parts; p = next_part.fetch_add(1)) {
                if (want_balance) {
                    const auto tb = std::chrono::high_resolution_clock::now();
                    resetAndRun(p);
                    busy_ms[t] += std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - tb).count();
                } else
                    resetAndRun(p);
            }
        };
        std::vector<std::future<void>> futures;
        futures.reserve(m_num_threads - 1);
        for (int t = 1; t < m_num_threads; ++t)
            futures.push_back(m_pool->enqueue([&worker, t]() { worker(t); }));
        worker(0);  // Main thread takes partitions too
        for (auto& f : futures)
            f.get();

        // Load balance (verbosity >= 3): busy time per thread; the largest value sets the execute time.
        if (want_balance) {
            std::string per_thread;
            double mx = 0.0, sum = 0.0;
            for (int t = 0; t < m_num_threads; ++t) {
                mx = std::max(mx, busy_ms[t]);
                sum += busy_ms[t];
                per_thread += fmt::format(" {:.1f}", busy_ms[t]);
            }
            CurcumaLogger::info(fmt::format("FFWS thread balance ({} partitions): max {:.2f} ms, mean {:.2f} ms, per thread (ms):{}",
                                            m_num_parts, mx, sum / m_num_threads, per_thread));
        }
        // Nov 2026: the reduce has its own stamp (t_reduce was taken before t_execute existed, i.e. it held both)
        const auto t_join = do_timing ? std::chrono::high_resolution_clock::now() : t0;
        reduce();
        if (do_timing) {
            t_reduce = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t_join).count();
        }
    }
    if (do_timing) {
        t_execute = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t0).count() - t_reduce;
    }

    // rev-gfnff stage 1 (Sep 2026): the over-coordination energy needs the complete
    // bond-order sums, so it runs once after the partitions (its pair passes on the pool since Nov 15, 2026).
    t_rev0 = do_timing ? std::chrono::high_resolution_clock::now() : std::chrono::time_point<std::chrono::high_resolution_clock>{};
    if (m_rev.enabled && m_rev.over_coord && m_method_type == FFMethodType::GFN_FF && !m_host_skip_over)   // M2: device E_over
        calcOverCoordination(gradient);
    if (do_timing) {
        t_rev_over = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t_rev0).count();
        t_rev0 = std::chrono::high_resolution_clock::now();
    }
    // rev-gfnff stage 3a(ii) (Sep 2026): the valence share's own chain rule - the share factor of
    // every bond depends on the sum over both atoms' OTHER pairs, so each pair also carries the
    // derivative of those. Same place as E_over: after the complete sums exist.
    if (gradient && m_rev.enabled && m_rev.valence_share && m_method_type == FFMethodType::GFN_FF)
        applyValenceShareGradient();
    if (do_timing) {
        t_rev_share = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t_rev0).count();
        t_rev0 = std::chrono::high_resolution_clock::now();
    }
    // rev-gfnff stage 2 (Sep 2026): the bond-hardness term of the split-charge model. Same
    // place as E_over: it is a per-pair term over the whole corner, not a partitioned list.
    if (m_rev.enabled && !m_sqe_pairs.empty() && m_method_type == FFMethodType::GFN_FF)
        calcSqeHardness(gradient);
    if (do_timing)
        t_rev_sqe = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t_rev0).count();

    t0 = do_timing ? std::chrono::high_resolution_clock::now() : std::chrono::time_point<std::chrono::high_resolution_clock>{};
    postProcess(gradient);
    if (do_timing) {
        t_post = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t0).count();
        // Claude Generated (Nov 2026, GPU inventory): the serial phases of calculateSingle() that the per-term table
        // of the energy report does not show (wall ms, one line; m_rev.enabled false prints zeros for the rev phases).
        CurcumaLogger::result(fmt::format(
            "  FFWorkspace serial phases [ms]: hb_cn={:.3f} hb_lists={:.3f} rev_prepare={:.3f} rev_over_coord={:.3f} rev_share_grad={:.3f} rev_sqe={:.3f} "
            "pool_execute={:.3f} reduce={:.3f} postProcess={:.3f} (lists: bonds {} bonded_rep {} nonbonded_rep {} hb_triples {})",
            t_hbcn, t_prelists, t_rev_prepare, t_rev_over, t_rev_share, t_rev_sqe, t_execute, t_reduce, t_post,
            m_bonds.size(), m_bonded_reps.size(), m_nonbonded_reps.size(), m_hbonds.size()));
    }
    m_virial_valid = want_virial;  // N1: components summed in reduce()/the T=1 copy, remainder in postProcess()
    // Nov 15, 2026 (gpu_cell): the host part of the revgfnff GPU hybrid holds only its own terms, the device terms carry
    // no virial; claiming a valid virial here gave a wrong pressure (-77187 bar against 917 bar on the CPU, 432 H2O box).
    if (m_host_hybrid)
        m_virial_valid = false;
    tl_ws_execute_ms = do_timing ? t_execute : -1.0;
    tl_ws_reduce_ms = do_timing ? t_reduce : -1.0;
    tl_ws_post_ms = do_timing ? t_post : -1.0;

    // CPU ENERGY TERMS (verbosity >= 3)
    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info("=== CPU ENERGY TERMS ===");
        fmt::print("  bond      = {:+.15e}\n", m_result_energy.bond);
        fmt::print("  angle     = {:+.15e}\n", m_result_energy.angle);
        fmt::print("  dihedral  = {:+.15e}\n", m_result_energy.dihedral);
        fmt::print("  inversion = {:+.15e}\n", m_result_energy.inversion);
        fmt::print("  stors     = {:+.15e}\n", m_result_energy.stors);
        fmt::print("  batm      = {:+.15e}\n", m_result_energy.batm);
        fmt::print("  atm       = {:+.15e}\n", m_result_energy.atm);
        fmt::print("  disp      = {:+.15e}\n", m_result_energy.dispersion);
        fmt::print("  brep      = {:+.15e}\n", m_result_energy.bonded_rep);
        fmt::print("  nbrep     = {:+.15e}\n", m_result_energy.nonbonded_rep);
        fmt::print("  coulomb   = {:+.15e}\n", m_result_energy.coulomb);
        fmt::print("  hbond     = {:+.15e}\n", m_result_energy.hbond);
        fmt::print("  xbond     = {:+.15e}\n", m_result_energy.xbond);
        fmt::print("  overcoord = {:+.15e}\n", m_result_energy.over_coord);
        fmt::print("  sqe_hard  = {:+.15e}\n", m_result_energy.sqe_hardness);
        fmt::print("  hbcoop    = {:+.15e}\n", m_result_energy.hbcoop);  // adjacent-pair cooperativity term (Nov 2026)
        fmt::print("  hbq       = {:+.15e}\n", m_result_energy.hbq);     // charge-assisted H-bond term (Nov 2026)
        fmt::print("  ionq2     = {:+.15e}\n", m_result_energy.ionq2);   // ion-pair contact term (Nov 2026, opt-in)
        CurcumaLogger::info("=== CPU ENERGY END ===");
    }

    return m_e0 + m_result_energy.total();
}

void FFWorkspace::executeGFNFF(int p)
{
    // Claude Generated (May 2026): Per-term timing — fills m_accumulators[p].timings.
    // Aggregated across partitions in reduce() for the GFNFFEnergyReport CPU-sum column.
    auto& timings = m_accumulators[p].timings;
    auto tic = []() { return std::chrono::high_resolution_clock::now(); };
    auto toc = [](auto t0) {
        return std::chrono::duration<double, std::milli>(
            std::chrono::high_resolution_clock::now() - t0).count();
    };

    // HB coordination numbers are computed once on the main thread in calculate()
    // BEFORE the parallel dispatch (they write shared m_bonds[].hb_cn_H / m_hb_grad_entries
    // that every partition's calcBonds reads) — see the thread-safety note there.

    // Bonded terms. rev-gfnff stage 1b (Sep 2026): during a topology transition both
    // topologies are evaluated and blended, E = (1 - s) E_alt + s E_primary.
    auto t = tic();
    runBonded(m_accumulators[p], m_partitions[p], &timings);
    (void)t;

    // Non-bonded pairwise terms. Claude Generated (Nov 2026, revgfnff GPU hybrid): with m_host_hybrid the device computes
    // dispersion, Coulomb, H/X-bonds, ATM and BATM; this workspace keeps the rev-modified terms (bonded, repulsion blend).
    if (m_dispersion_enabled && !m_host_hybrid) {
        t = tic();
        calcDispersion(p);
        calcD4Dispersion(p);
        timings.dispersion = toc(t);
    }
    if (m_repulsion_enabled && !m_host_skip_repulsion) {   // M3 (Nov 2026): device repulsion blend in the GPU hybrid
        t = tic(); calcBondedRepulsion(p);    timings.bonded_rep    = toc(t);
        t = tic(); calcNonbondedRepulsion(p); timings.nonbonded_rep = toc(t);
    }
    if (m_coulomb_enabled && !m_host_hybrid) {
        t = tic();
        if (ewaldActive())
            calcCoulombEwald(p);  // Nov 2026 (B2): periodic cell with coulomb_ewald
        else
            calcCoulomb(p);
        timings.coulomb = toc(t);
    }

    // HB/XB three-body terms (device terms in the GPU hybrid; the HB list itself stays, see setHostHybridTerms)
    if (m_hbond_enabled && !m_host_hybrid) {
        t = tic(); calcHydrogenBonds(p); timings.hbond = toc(t);
        if (m_xbond_enabled) { t = tic(); calcHalogenBonds(p);  timings.xbond = toc(t); }
        calcHBCrossing(p);   // HB-X (Nov 2026): pressure crossing estimator, virial only (separate pass, kernels untouched)
        calcXBCrossing(p);
    }

    // Three-body dispersion
    if (!m_atm_triples.empty() && !m_host_hybrid) {
        t = tic();
        calcATM(p);
        if (m_do_gradient) calcATMGradient(p);
        timings.atm = toc(t);
    }

    // Bonded ATM
    if (!m_batm_triples.empty() && !m_host_hybrid) {
        t = tic(); calcBATM(p); timings.batm = toc(t);
    }
    // adjacent-H-bond cooperativity (Claude Generated, Nov 2026, rev-gfnff): own component, pairs built in calculate()
    if (m_hbcoop.enabled && !m_hbcoop_pairs.empty() && !m_host_skip_hb_terms) {
        t = tic(); calcHBCoop(p); timings.hbcoop = toc(t);
    }
    // charge-assisted H-bond term (Claude Generated, Nov 2026, rev-gfnff, opt-in): own component, triples built in calculate()
    if (m_hbq.enabled && !m_hbq_tr.empty() && !m_host_skip_hb_terms) {
        t = tic(); calcHBQAssist(p); timings.hbq = toc(t);
    }
    // ion-pair contact term (Claude Generated, Nov 12, 2026, rev-gfnff, opt-in): own component, atom pairs built once per topology
    if (m_ionq2.enabled && !m_ionq2_atoms.empty()) {
        t = tic(); calcIonQ2(p); timings.ionq2 = toc(t);
    }

    // Triple bond torsions: evaluated inside runBonded() with the other bonded terms.
}

// rev-gfnff stage 1b (Claude Generated, Sep 2026): the six bonded kernels of one topology
void FFWorkspace::runBonded(FFAccumulator& acc, const PartitionRanges& pr, FFTermTimings* timings)
{
    auto tic = []() { return std::chrono::high_resolution_clock::now(); };
    auto toc = [](auto t0) { return std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t0).count(); };
    const auto& bonds = m_bonds;
    const auto& angles = m_angles;
    const auto& dihedrals = m_dihedrals;
    const auto& extra = m_extra_dihedrals;
    const auto& inversions = m_inversions;
    const auto& storsions = m_storsions;
    auto t = tic(); calcBonds(acc, bonds, pr.bonds);            if (timings) timings->bonds = toc(t);
    t = tic();      calcAngles(acc, angles, pr.angles);         if (timings) timings->angles = toc(t);
    t = tic();      calcDihedrals(acc, dihedrals, pr.dihedrals);
                    calcExtraTorsions(acc, extra, pr.extra_dihedrals); if (timings) timings->dihedrals = toc(t);
    t = tic();      calcInversions(acc, inversions, pr.inversions); if (timings) timings->inversions = toc(t);
    if (!storsions.empty()) {
        t = tic();  calcSTorsions(acc, storsions, pr.storsions); if (timings) timings->stors = toc(t);
    }
}



void FFWorkspace::reduce()
{
    // Sum all accumulators into result. Scalars (energies, timings, Ewald split, virial) in partition order on this
    // thread; the per-atom arrays below in row blocks.
    m_result_energy = m_accumulators[0].energy;
    m_result_timings = m_accumulators[0].timings;  // Claude Generated (May 2026)
    m_ewald_terms.real = m_accumulators[0].ewald_real;  // B2 (Nov 2026): fixed partition order, reproducible per thread count
    m_ewald_terms.reciprocal = m_accumulators[0].ewald_recip;
    m_ewald_real_ms = m_accumulators[0].ewald_real_ms;
    m_ewald_recip_ms = m_accumulators[0].ewald_recip_ms;
    const bool virial = m_want_virial && m_do_gradient && m_method_type == FFMethodType::GFN_FF;  // N1
    if (virial)
        m_result_virial = m_accumulators[0].virial;
    for (int t = 1; t < m_num_parts; ++t) {
        m_result_energy += m_accumulators[t].energy;
        m_result_timings += m_accumulators[t].timings;  // Claude Generated (May 2026): CPU-sum
        m_ewald_terms.real += m_accumulators[t].ewald_real;
        m_ewald_terms.reciprocal += m_accumulators[t].ewald_recip;
        m_ewald_real_ms += m_accumulators[t].ewald_real_ms;
        m_ewald_recip_ms += m_accumulators[t].ewald_recip_ms;
        if (virial)
            m_result_virial += m_accumulators[t].virial;  // N1, partition order
    }

    // Per-atom arrays (Claude Generated, Nov 15, 2026, CPU thread scaling): result = acc[0] + acc[1] + ... + acc[T-1]
    // element by element, partitions in ascending order as before; only the atom rows are split over the pool, so every
    // element sees the same additions in the same order (bitwise the former serial reduction). With the gradient
    // components (MD: always) these are up to 14 N x 3 matrices per partition, ~T x 0.5 MB at 1296 atoms.
    const int N = m_natoms;
    const FFAccumulator& a0 = m_accumulators[0];
    // Sizes as the former whole-array assignments: result takes acc[0]'s shape; a partition array of another size
    // is skipped (only the potentials and dEdshare had that guard; the other arrays are N rows in every partition).
    const bool pot = a0.coulomb_potentials.size() == N;
    if (!pot)
        m_result_coulomb_potentials = a0.coulomb_potentials;
    else if (m_result_coulomb_potentials.size() != N)
        m_result_coulomb_potentials.resize(N);
    std::vector<std::pair<GeoGradMatrix*, GeoGradMatrix FFAccumulator::*>> mats;
    std::vector<std::pair<Vector*, Vector FFAccumulator::*>> vecs;
    if (pot)
        vecs.push_back({ &m_result_coulomb_potentials, &FFAccumulator::coulomb_potentials });
    if (m_do_gradient) {
        mats.push_back({ &m_result_gradient, &FFAccumulator::gradient });
        vecs.push_back({ &m_dEdcn_total, &FFAccumulator::dEdcn });
        vecs.push_back({ &m_dEdcn_bond_total, &FFAccumulator::dEdcn_bond });
        // Claude Generated (Sep 14, 2026): dEdshare was never reduced, so with more than one
        // thread the valence share's chain rule (applyValenceShareGradient) read a stale or empty
        // m_dEdshare_total - the share gradient was silently thread-count dependent. The T=1 path
        // always took the accumulator directly, which is why only the threaded path was wrong.
        vecs.push_back({ &m_dEdshare_total, &FFAccumulator::dEdshare });
    }
    if (m_store_components && m_do_gradient) {
        mats.push_back({ &m_result_grad_bond, &FFAccumulator::grad_bond });
        mats.push_back({ &m_result_grad_angle, &FFAccumulator::grad_angle });
        mats.push_back({ &m_result_grad_torsion, &FFAccumulator::grad_torsion });
        mats.push_back({ &m_result_grad_repulsion, &FFAccumulator::grad_repulsion });
        mats.push_back({ &m_result_grad_coulomb, &FFAccumulator::grad_coulomb });
        mats.push_back({ &m_result_grad_dispersion, &FFAccumulator::grad_dispersion });
        mats.push_back({ &m_result_grad_hb, &FFAccumulator::grad_hb });
        mats.push_back({ &m_result_grad_xb, &FFAccumulator::grad_xb });
        mats.push_back({ &m_result_grad_batm, &FFAccumulator::grad_batm });
        mats.push_back({ &m_result_grad_atm, &FFAccumulator::grad_atm });
        mats.push_back({ &m_result_grad_hbcoop, &FFAccumulator::grad_hbcoop });
        mats.push_back({ &m_result_grad_hbq, &FFAccumulator::grad_hbq });
        mats.push_back({ &m_result_grad_ionq2, &FFAccumulator::grad_ionq2 });
    }
    // shape of acc[0]; an array acc[0] does not hold at N rows is copied whole (former assignment) and not summed
    std::vector<char> mat_rows(mats.size(), 0), vec_rows(vecs.size(), 0);
    for (std::size_t k = 0; k < mats.size(); ++k) {
        const GeoGradMatrix& src = a0.*(mats[k].second);
        if (src.rows() == N && src.cols() == 3) {
            if (mats[k].first->rows() != N || mats[k].first->cols() != 3)
                mats[k].first->resize(N, 3);
            mat_rows[k] = 1;
        } else {
            *mats[k].first = src;
        }
    }
    for (std::size_t k = 0; k < vecs.size(); ++k) {
        const Vector& src = a0.*(vecs[k].second);
        if (src.size() == N) {
            if (vecs[k].first->size() != N)
                vecs[k].first->resize(N);
            vec_rows[k] = 1;
        } else {
            *vecs[k].first = src;
        }
    }
    auto sum_rows = [&](int b, int e) {
        const int n = e - b;
        if (n <= 0)
            return;
        for (std::size_t k = 0; k < mats.size(); ++k) {
            if (!mat_rows[k])
                continue;
            auto out = mats[k].first->middleRows(b, n);
            out = (a0.*(mats[k].second)).middleRows(b, n);
            for (int t = 1; t < m_num_parts; ++t) {
                const GeoGradMatrix& m = m_accumulators[t].*(mats[k].second);
                if (m.rows() == N)
                    out += m.middleRows(b, n);
            }
        }
        for (std::size_t k = 0; k < vecs.size(); ++k) {
            if (!vec_rows[k])
                continue;
            auto out = vecs[k].first->segment(b, n);
            out = (a0.*(vecs[k].second)).segment(b, n);
            for (int t = 1; t < m_num_parts; ++t) {
                const Vector& v = m_accumulators[t].*(vecs[k].second);
                if (v.size() == N)
                    out += v.segment(b, n);
            }
        }
    };
    // below ~512 atoms the whole reduction is a few microseconds; the pool dispatch would cost more
    const int T = (m_pool && m_num_threads > 1 && N >= 512) ? m_num_threads : 1;
    if (T == 1) {
        sum_rows(0, N);
    } else {
        auto lo = [N, T](int t) { return static_cast<int>(static_cast<long long>(N) * t / T); };
        std::vector<std::future<void>> futures;
        futures.reserve(T - 1);
        for (int t = 1; t < T; ++t)
            futures.push_back(m_pool->enqueue([&sum_rows, &lo, t]() { sum_rows(lo(t), lo(t + 1)); }));
        sum_rows(lo(0), lo(1));
        for (auto& f : futures)
            f.get();
    }
}

// Cation-ligand induction (Claude Generated, Nov 2026, TODO #35, opt-in; see CationIndParams):
// E = -1/2 k sum_M sum_j q_M^2 alpha_j / (r^4 + R0^4), dE/dr = +2 k q_M^2 alpha_j r^3 / (r^4 + R0^4)^2.
// Sequential, O(n_cations N), thread-count independent. grad (Eh/Bohr) gets the total, grad_comp (may be null) the
// component copy, vir (may be null) the pair virial by the minimum-image pair vector. Returns E (Eh).
double FFWorkspace::cationInductionTerm(const GeoGradMatrix& geom, bool gradient, GeoGradMatrix* grad,
                                        GeoGradMatrix* grad_comp, Eigen::Matrix3d* vir) const
{
    double e_ind = 0.0;
    for (size_t c = 0; c < m_cation_ind.cations.size(); ++c) {
        const int M = m_cation_ind.cations[c];
        const double kq2 = m_cation_ind.k * m_cation_ind.q[c] * m_cation_ind.q[c];
        for (int j = 0; j < m_natoms; ++j) {
            const double alpha = m_cation_ind.alpha[j];
            if (alpha <= 0.0 || j == M)
                continue;
            Eigen::Vector3d d = geom.row(M) - geom.row(j);
            if (m_cell_bohr.active)
                PBCUtils::minimumImage(m_cell_bohr, d(0), d(1), d(2));
            const double r2 = d.squaredNorm();
            const double r4 = r2 * r2;
            const double R0 = m_cation_ind.rcov[M] + m_cation_ind.rcov[j];
            const double den = r4 + R0 * R0 * R0 * R0;
            e_ind += -0.5 * kq2 * alpha / den;
            if (gradient) {
                // dE/dr * (d / r) = 2 k q^2 alpha r^3 / den^2 * d / r = 2 k q^2 alpha r^2 / den^2 * d
                const Eigen::Vector3d g = (2.0 * kq2 * alpha * r2 / (den * den)) * d;
                grad->row(M) += g.transpose();
                grad->row(j) -= g.transpose();
                if (grad_comp) {
                    grad_comp->row(M) += g.transpose();
                    grad_comp->row(j) -= g.transpose();
                }
                if (vir)
                    vir->noalias() -= d * g.transpose();  // as virialPair(): Xi_ab -= d_a G_b
            }
        }
    }
    return e_ind;
}

// Born-Mayer cation-ligand wall (Claude Generated, Nov 2026, TODO #35, rev_cation_wall born; see CationIndParams):
// E = A q_M^2 exp(-(r - Rw_M - Rw_j)/rho), dE/dr = -E/rho; arguments as cationInductionTerm().
double FFWorkspace::cationWallTerm(const GeoGradMatrix& geom, bool gradient, GeoGradMatrix* grad,
                                   GeoGradMatrix* grad_comp, Eigen::Matrix3d* vir) const
{
    double e_wall = 0.0;
    for (size_t c = 0; c < m_cation_ind.cations.size(); ++c) {
        const int M = m_cation_ind.cations[c];
        const double a_eff = m_cation_ind.wall_a * m_cation_ind.q[c] * m_cation_ind.q[c];  // A q_M^2: the per-system fits give A/q^2 constant within a metal (section 12)
        for (int j = 0; j < m_natoms; ++j) {
            if (j == M || m_cation_ind.rwall[j] <= 0.0)
                continue;
            Eigen::Vector3d d = geom.row(M) - geom.row(j);
            if (m_cell_bohr.active)
                PBCUtils::minimumImage(m_cell_bohr, d(0), d(1), d(2));
            const double r = d.norm();
            if (r < 1e-10)
                continue;
            const double x = -(r - m_cation_ind.rwall[M] - m_cation_ind.rwall[j]) / m_cation_ind.wall_rho;
            if (x < -40.0)
                continue;  // exp below 1e-17 of A
            const double e = a_eff * std::exp(x);
            e_wall += e;
            if (gradient) {
                const Eigen::Vector3d g = (-e / m_cation_ind.wall_rho / r) * d;  // dE/dr * d/r
                grad->row(M) += g.transpose();
                grad->row(j) -= g.transpose();
                if (grad_comp) {
                    grad_comp->row(M) += g.transpose();
                    grad_comp->row(j) -= g.transpose();
                }
                if (vir)
                    vir->noalias() -= d * g.transpose();
            }
        }
    }
    return e_wall;
}

// GPU hybrid (Claude Generated, Nov 2026, TODO #35 GPU addendum, docs/REV_GFNFF_ANION_HB.md section 13): both cation
// terms at the given geometry, gradient (Eh/Bohr) into grad_out (zeroed and resized here), no component copies, no
// virial (the GPU path produces none; with a cell, only the S2 periodic hybrid calls this, and the pair loops take the
// minimum image). Returns E_ind + E_wall; the split in e_ind/e_wall.
double FFWorkspace::evaluateCationTermsHost(const GeoGradMatrix& geometry_bohr, bool gradient, GeoGradMatrix* grad_out,
                                            double* e_ind, double* e_wall) const
{
    double ei = 0.0, ew = 0.0;
    if (gradient && grad_out)
        grad_out->setZero(m_natoms, 3);
    GeoGradMatrix* g = (gradient && grad_out) ? grad_out : nullptr;
    if (cationInductionOn())
        ei = cationInductionTerm(geometry_bohr, g != nullptr, g, nullptr, nullptr);
    if (cationWallOn())
        ew = cationWallTerm(geometry_bohr, g != nullptr, g, nullptr, nullptr);
    if (e_ind) *e_ind = ei;
    if (e_wall) *e_wall = ew;
    return ei + ew;
}

void FFWorkspace::postProcess(bool gradient)
{
    const bool do_timing = (CurcumaLogger::get_verbosity() >= 2);
    auto t_post_start = do_timing ? std::chrono::high_resolution_clock::now() : std::chrono::time_point<std::chrono::high_resolution_clock>{};
    double t_self_energy = 0.0, t_chainrule = 0.0;

    // =========================================================================
    // Coulomb TERM 2+3: Self-energy (sequential, thread-count-independent)
    // Reference: Fortran gfnff_engrad.F90:1678-1679
    // =========================================================================
    auto t0 = do_timing ? std::chrono::high_resolution_clock::now() : std::chrono::time_point<std::chrono::high_resolution_clock>{};
    // Nov 2026 (S1): `coulomb false` switches the whole Coulomb term off, the self term and TERM 1b included, as the
    // GPU workspace does (before, the CPU kept +0.71 Eh of self energy on water8 and the two sides disagreed).
    // Nov 2026 (revgfnff GPU hybrid): the self term and TERM 1b belong to the device (k_coulomb_postprocess) when m_host_hybrid
    if (m_coulomb_enabled && !m_host_hybrid && m_coul_gam.size() == m_natoms && m_eeq_charges.size() == m_natoms) {
        const double sqrt_2_over_pi = 0.797884560802865;
        const bool has_cn = (m_cn.size() == m_natoms);
        double E_en = 0.0, E_self = 0.0;

        for (int i = 0; i < m_natoms; ++i) {
            if (m_coul_alp(i) <= 0.0) continue;
            double q = m_eeq_charges(i);
            if (std::isnan(q)) continue;
            double chi;
            if (m_coul_cnf(i) != 0.0 && has_cn) {
                chi = m_coul_chi_base(i) + m_coul_cnf(i) * std::sqrt(std::max(m_cn(i), 0.0));
            } else {
                chi = m_coul_chi_static(i);
            }
            E_en -= q * chi;
            E_self += 0.5 * q * q * (m_coul_gam(i) + sqrt_2_over_pi / std::sqrt(m_coul_alp(i)));
#ifdef CURCUMA_PAIR_DUMP_ENABLED
            // Claude Generated (Nov 2026, sugar diagnosis): per-atom EEQ self terms and charge; compiled in only with
            // -DCURCUMA_PAIR_DUMP_ENABLED (see ff_workspace_gfnff.cpp), switched by -gfnff.dev_pair_dump true
            static const bool pair_dump = curcuma::gfnff::devflag("dev_pair_dump");
            if (pair_dump)
                fmt::print("SELFE {:4d} q={:+.10f} chi={:+.10f} Een={:+.12f} Eself={:+.12f}\n", i + 1, q, chi, -q * chi,
                           0.5 * q * q * (m_coul_gam(i) + sqrt_2_over_pi / std::sqrt(m_coul_alp(i))));
#endif
        }
        if (m_coulomb_scale != 1.0) {  // coulomb_scale diagnostic (Nov 2026): the else branch is the former code
            E_en *= m_coulomb_scale;
            E_self *= m_coulomb_scale;
            m_result_energy.coulomb += E_en + E_self;
        } else
            m_result_energy.coulomb += E_en + E_self;

        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info(fmt::format("  Coulomb self-energy (workspace): EN={:+.12f}, Self={:+.12f} Eh", E_en, E_self));
        }
    }
    // eeq_phase2_reg (Claude Generated, Dec 4, 2026; eeq_phase2_reg.h): E_reg = 1/2 lambda_ij(r) (q_i - q_j)^2 over the
    // short-contact pairs, lambda from the same per-atom gam/alp as the self term above and the same helper the
    // Phase-2 solve uses, so the charges minimise the evaluated functional and dE/dr at fixed q is the full gradient.
    // O(N^2) distance scan, only with the switch on; off = this block is skipped (reference, bit-identical).
    m_eeq_p2reg_npairs = 0;
    if (m_eeq_p2reg.enabled && m_coulomb_enabled && !m_host_hybrid && !m_cell_bohr.active && m_method_type == FFMethodType::GFN_FF
        && m_coul_gam.size() == m_natoms && m_coul_alp.size() == m_natoms && m_eeq_charges.size() == m_natoms
        && m_geometry.rows() == m_natoms) {
        Vector Ad(m_natoms);
        for (int i = 0; i < m_natoms; ++i)
            Ad(i) = m_coul_alp(i) > 0.0 ? EEQPhase2Reg::diagonal(m_coul_gam(i), m_coul_alp(i)) : 0.0;
        const bool store = m_store_components && m_result_grad_coulomb.rows() == m_natoms;
        double E_reg = 0.0;
        for (int i = 1; i < m_natoms; ++i) {
            if (m_coul_alp(i) <= 0.0) continue;
            for (int j = 0; j < i; ++j) {
                if (m_coul_alp(j) <= 0.0) continue;
                const double dx = m_geometry(i, 0) - m_geometry(j, 0);
                const double dy = m_geometry(i, 1) - m_geometry(j, 1);
                const double dz = m_geometry(i, 2) - m_geometry(j, 2);
                const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
                double lam, dlam;
                if (!EEQPhase2Reg::pairLambda(m_eeq_p2reg, Ad(i), Ad(j), m_coul_alp(i), m_coul_alp(j), r, lam, dlam))
                    continue;
                ++m_eeq_p2reg_npairs;
                const double dq = m_eeq_charges(i) - m_eeq_charges(j);
                E_reg += 0.5 * lam * dq * dq;
                if (gradient) {
                    const double f = 0.5 * dq * dq * dlam / r;   // dE/dr / r
                    const double gx = f * dx, gy = f * dy, gz = f * dz;
                    m_result_gradient(i, 0) += gx; m_result_gradient(i, 1) += gy; m_result_gradient(i, 2) += gz;
                    m_result_gradient(j, 0) -= gx; m_result_gradient(j, 1) -= gy; m_result_gradient(j, 2) -= gz;
                    if (store) {
                        m_result_grad_coulomb(i, 0) += gx; m_result_grad_coulomb(i, 1) += gy; m_result_grad_coulomb(i, 2) += gz;
                        m_result_grad_coulomb(j, 0) -= gx; m_result_grad_coulomb(j, 1) -= gy; m_result_grad_coulomb(j, 2) -= gz;
                    }
                }
                if (CurcumaLogger::get_verbosity() >= 3)
                    CurcumaLogger::info(fmt::format("  EEQ Phase-2 regularisation pair {}-{}: r = {:.6f} Bohr, lambda = {:.12e}, dq = {:+.6f}, E = {:+.12e} Eh",
                                                    i + 1, j + 1, r, lam, dq, 0.5 * lam * dq * dq));
            }
        }
        m_result_energy.coulomb += E_reg;
        m_result_energy.eeq_reg += E_reg;
    }
    // Cation-ligand induction and Born-Mayer wall (Claude Generated, Nov 2026, TODO #35, opt-in; see CationIndParams).
    // The pair loops are cationInductionTerm() / cationWallTerm() below, shared with the GPU hybrid
    // (evaluateCationTermsHost); the order of the gradient updates is that of the earlier inline loops.
    if (cationInductionOn()) {
        const bool virial = virialRequested();
        const double e_ind = cationInductionTerm(m_geometry, gradient, &m_result_gradient,
            (m_store_components && m_result_grad_coulomb.rows() == m_natoms) ? &m_result_grad_coulomb : nullptr,
            virial ? &m_result_virial.coulomb : nullptr);
        m_result_energy.coulomb += e_ind;
        m_result_energy.cation_ind += e_ind;
        if (CurcumaLogger::get_verbosity() >= 3)
            CurcumaLogger::info(fmt::format("  Cation-ligand induction (workspace): {:+.12f} Eh", e_ind));
    }
    if (cationWallOn()) {
        const bool virial = virialRequested();
        const double e_wall = cationWallTerm(m_geometry, gradient, &m_result_gradient,
            (m_store_components && m_result_grad_repulsion.rows() == m_natoms) ? &m_result_grad_repulsion : nullptr,
            virial ? &m_result_virial.repulsion : nullptr);
        m_result_energy.nonbonded_rep += e_wall;
        m_result_energy.cation_wall += e_wall;
        if (CurcumaLogger::get_verbosity() >= 3)
            CurcumaLogger::info(fmt::format("  Cation-ligand Born-Mayer wall (workspace): {:+.12f} Eh", e_wall));
    }
    // Periodic Coulomb (Claude Generated, Nov 2026, B2): Ewald self term, neutralising background and the
    // Gaussian background (pi Q/V) sum q_i alp_i of the point-charge-plus-correction sum (ewald.h). Sequential,
    // O(N), thread-count independent. The GFN-FF self term above (Gaussian self-energy, chi) is untouched.
    // Nov 15, 2026 (gpu_cell): not in the host part of the revgfnff GPU hybrid (m_host_hybrid) - in the periodic hybrid
    // these background terms come with FFWorkspace::evaluateEwaldCoulomb() (selfAndBackground there), so adding them here
    // as well would count them twice; m_host_hybrid is false on every CPU path.
    if (ewaldActive() && m_coulomb_enabled && !m_host_hybrid && m_method_type == FFMethodType::GFN_FF
        && m_coul_alp.size() == m_natoms && m_eeq_charges.size() == m_natoms) {
        curcuma::ewald::EwaldResult tail;
        const bool want_pot = m_result_coulomb_potentials.size() == m_natoms;
        if (want_pot)
            tail.potentials = Eigen::VectorXd::Zero(m_natoms);
        m_ewald->selfAndBackground(m_eeq_charges, &m_coul_alp, want_pot, tail);
        if (m_coulomb_scale != 1.0) {  // coulomb_scale (Nov 2026); also scales the background virial built from these
            tail.terms.self *= m_coulomb_scale;
            tail.terms.background *= m_coulomb_scale;
            tail.terms.gaussian_background *= m_coulomb_scale;
            if (want_pot)
                tail.potentials *= m_coulomb_scale;
        }
        m_ewald_terms.self = tail.terms.self;
        m_ewald_terms.background = tail.terms.background;
        m_ewald_terms.gaussian_background = tail.terms.gaussian_background;
        m_result_energy.coulomb += tail.terms.self + tail.terms.background + tail.terms.gaussian_background;
        if (want_pot)
            m_result_coulomb_potentials += tail.potentials;
        if (CurcumaLogger::get_verbosity() >= 3)
            CurcumaLogger::info(fmt::format("  Coulomb Ewald (workspace): real={:+.12f} recip={:+.12f} self={:+.12f} bg={:+.12f} gauss_bg={:+.12f} Eh",
                m_ewald_terms.real, m_ewald_terms.reciprocal, m_ewald_terms.self, m_ewald_terms.background,
                m_ewald_terms.gaussian_background));
    }
    if (do_timing) {
        t_self_energy = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t0).count();
    }

    // Homogeneous long-range D4 tail (Claude Generated, Nov 2026, A3c): energy computed by GFNFF from the
    // current CN weights, see setDispersionTail(); its dE/dCN joins the chain rule below.
    if (m_disp_tail_active && !m_host_hybrid)   // Nov 15, 2026 (gpu_cell): in the GPU hybrid the tail is a device term (k_d4_tail_*)
        m_result_energy.disp_tail = m_disp_tail_energy;

    // =========================================================================
    // dEdcn chain-rule gradient + Coulomb TERM 1b
    // Reference: Fortran gfnff_engrad.F90:418-422 (bond/disp), 449-454 (coulomb)
    // =========================================================================
    t0 = do_timing ? std::chrono::high_resolution_clock::now() : std::chrono::time_point<std::chrono::high_resolution_clock>{};
    // Nov 2026 (revgfnff GPU hybrid): the device applies the CN chain rule to the host dE/dCN (setHostDEdcn); explicit guard
    // although m_dcn stays empty there (setCNDerivatives is only called by GFNFF::Calculation, which the hybrid never runs)
    if (gradient && !m_host_hybrid && !m_dcn.empty() && m_dcn.natoms == m_natoms) {
        // Snapshot gradient before CN chain-rule (diagnostic)
        m_grad_before_cn = m_result_gradient;

        // CPU PRE-CN GRADIENT (verbosity >= 3)
        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info(fmt::format("=== CPU PRE-CN GRADIENT (natoms={}) ===", m_natoms));
            for (int i = 0; i < m_natoms; ++i) {
                fmt::print("  atom {:3d}: {:+.15e} {:+.15e} {:+.15e}\n",
                           i, m_grad_before_cn(i,0), m_grad_before_cn(i,1), m_grad_before_cn(i,2));
            }
            CurcumaLogger::info("=== CPU PRE-CN GRADIENT END ===");
        }

        // Compute TERM 1b qtmp
        Vector qtmp = Vector::Zero(m_natoms);
        bool has_term1b = (m_coulomb_enabled && !m_host_hybrid &&   // S1: off with `coulomb false`, as the GPU postprocess; Nov 2026: device term in the GPU hybrid
                          m_eeq_charges.size() == m_natoms &&
                          m_cnf.size() == m_natoms &&
                          m_cn.size() == m_natoms);
        if (has_term1b) {
            for (int i = 0; i < m_natoms; ++i) {
                double cn_i = std::max(m_cn(i), 0.0);
                // Claude Generated (Oct 2026): gfnff.cn_zero_guard (opt-in with the reference charge model, always on
                // with a fragment-charge override, GFNFF::cnZeroGuardEffective, Oct 31, 2026). At CN_i = 0 exactly (isolated
                // atom: 0.5*(1+erf(x)) rounded to 0, exp(-x^2) in dcn not) the reference formula gives
                // q*cnf*1e16 times a tiny dcn row, a spurious force. The energy term -q*cnf*sqrt(max(CN,0))
                // is flat there, so its derivative is 0. Exact test: for CN > 0 the formula is the true
                // derivative of the evaluated energy (smallest nonzero log-compressed CN is ~1e-15).
                if (m_cn_zero_guard && cn_i == 0.0) {
                    qtmp(i) = 0.0;
                    continue;
                }
                qtmp(i) = m_eeq_charges(i) * m_cnf(i) / (2.0 * std::sqrt(cn_i) + 1e-16);
            }
            if (m_coulomb_scale != 1.0)  // coulomb_scale (Nov 2026): TERM 1b is d(s E_coul)/dCN; gradient and cn_coulomb virial
                qtmp *= m_coulomb_scale;
        }

        // Combined matvec: gradient += dcn * (dEdcn_total - qtmp)
        Vector dEdcn_combined = has_term1b ? (m_dEdcn_total - qtmp).eval() : m_dEdcn_total;
        // A3c tail (Nov 2026): only with a cell; without one this line is not reached, bitwise as before
        const bool tail_cn = m_disp_tail_active && m_disp_tail_dEdcn.size() == m_natoms;
        if (tail_cn)
            dEdcn_combined += m_disp_tail_dEdcn;
        // CPU dEdcn_combined (verbosity >= 3)
        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info(fmt::format("=== CPU dEdcn_combined (natoms={}) ===", m_natoms));
            for (int i = 0; i < m_natoms; ++i) {
                fmt::print("  atom {:3d}: dEdcn={:+.15e} qtmp={:+.15e} comb={:+.15e} cn={:+.15e} cnf={:+.15e}\n",
                           i, m_dEdcn_total(i), (has_term1b ? qtmp(i) : 0.0), dEdcn_combined(i),
                           (m_cn.size() > i ? m_cn(i) : 0.0), (m_cnf.size() > i ? m_cnf(i) : 0.0));
            }
            CurcumaLogger::info("=== CPU dEdcn_combined END ===");
        }
        // Claude Generated (WP4, May 2026): CNDerivStore::applyAdd replaces 3× SpMatrix*v
        m_dcn.applyAdd(dEdcn_combined, m_result_gradient);
        // Per-component CN corrections
        if (m_store_components) {
            Vector dEdcn_disp = m_dEdcn_total - m_dEdcn_bond_total;
            if (tail_cn)
                dEdcn_disp += m_disp_tail_dEdcn;  // tail force counted as dispersion
            m_dcn.applyAdd(m_dEdcn_bond_total, m_result_grad_bond);
            m_dcn.applyAdd(dEdcn_disp, m_result_grad_dispersion);
            if (has_term1b)
                m_dcn.applyAdd(qtmp, m_result_grad_coulomb, -1.0);
        }
        // N1 (Nov 2026): the CN chain rule, the Ewald background and the D4 tail parts of the atomic virial
        if (m_want_virial && m_method_type == FFMethodType::GFN_FF)
            postProcessVirial(has_term1b, qtmp, tail_cn);
    } else if (gradient && m_want_virial && m_method_type == FFMethodType::GFN_FF) {
        postProcessVirial(false, Vector(), false);  // no CN derivative store: background and tail only
    }
    // CPU POST-CN GRADIENT (verbosity >= 3)
    if (gradient) {
        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info(fmt::format("=== CPU POST-CN GRADIENT (natoms={}) ===", m_natoms));
            for (int i = 0; i < m_natoms; ++i) {
                fmt::print("  atom {:3d}: {:+.15e} {:+.15e} {:+.15e}\n",
                           i, m_result_gradient(i,0), m_result_gradient(i,1), m_result_gradient(i,2));
            }
            CurcumaLogger::info("=== CPU POST-CN GRADIENT END ===");

            // Per-component CPU gradient decomposition (verbosity >= 3)
            if (m_store_components) {
                const char* names[] = {"REPULSION", "BONDS", "ANGLES", "DISPERSION", "COULOMB", "HB"};
                const GeoGradMatrix* comps[] = {&m_result_grad_repulsion, &m_result_grad_bond, &m_result_grad_angle,
                                                 &m_result_grad_dispersion, &m_result_grad_coulomb, &m_result_grad_hb};
                for (int c = 0; c < 6; ++c) {
                    if (comps[c]->rows() != m_natoms) continue;
                    CurcumaLogger::info(fmt::format("=== CPU {} GRADIENT ===", names[c]));
                    for (int i = 0; i < m_natoms; ++i) {
                        fmt::print("  atom {:3d}: {:+.15e} {:+.15e} {:+.15e}\n",
                                   i, (*comps[c])(i,0), (*comps[c])(i,1), (*comps[c])(i,2));
                    }
                }
                CurcumaLogger::info("=== CPU PER-COMPONENT END ===");
            }
        }
    }

}

// ============================================================================================
// rev-gfnff stage 1b (Claude Generated, Sep 12, 2026): multi-transition blending over 2^k corners
// ============================================================================================

void FFWorkspace::swapState(TopologyState& st)
{
    std::swap(m_bonds, st.bonds);
    std::swap(m_angles, st.angles);
    std::swap(m_dihedrals, st.dihedrals);
    std::swap(m_extra_dihedrals, st.extra_dihedrals);
    std::swap(m_inversions, st.inversions);
    std::swap(m_storsions, st.storsions);
    std::swap(m_dispersions, st.dispersions);
    std::swap(m_d4_dispersions, st.d4_dispersions);
    std::swap(m_bonded_reps, st.bonded_reps);
    std::swap(m_nonbonded_reps, st.nonbonded_reps);
    std::swap(m_coulombs, st.coulombs);
    std::swap(m_hbonds, st.hbonds);
    ++m_hb_list_version;  // M4 (Nov 17, 2026)
    // Merge Dec 20, 2026 (hybrid-qmmm-gfnff into revgfnff): the corner lists are built unsorted and m_hbs_end is one
    // set for the workspace, so the scoped H-bond factors re-partition the swapped-in list (stable sort, off = no-op).
    if (m_hbs_active)
        sortHBondsByScope();
    std::swap(m_xbonds, st.xbonds);
    std::swap(m_atm_triples, st.atm_triples);
    std::swap(m_batm_triples, st.batm_triples);
    std::swap(m_bond_hb_data, st.bond_hb_data);
    std::swap(m_hb_grad_entries, st.hb_grad_entries);
    std::swap(m_hb_grad_offsets, st.hb_grad_offsets);
    std::swap(m_hb_grad_list, st.hb_grad_list);
    std::swap(m_bonded_pairs, st.bonded_pairs);
    std::swap(m_partitions, st.partitions);
    std::swap(m_eeq_charges, st.eeq_charges);
    std::swap(m_topology_charges, st.topology_charges);
    std::swap(m_coul_chi_base, st.coul_chi_base);
    std::swap(m_coul_gam, st.coul_gam);
    std::swap(m_coul_alp, st.coul_alp);
    std::swap(m_coul_cnf, st.coul_cnf);
    std::swap(m_coul_chi_static, st.coul_chi_static);
    std::swap(m_sqe_pairs, st.sqe_pairs); // rev-gfnff stage 2: the corner's split charges travel with it
    std::swap(m_e0, st.e0);
}

void FFWorkspace::updateTransitions()
{
    for (RevTransition& tr : m_transitions) {
        if (!tr.active || m_geometry.rows() <= std::max(tr.i, tr.j))
            continue;
        Eigen::Vector3d ri = m_geometry.row(tr.i), rj = m_geometry.row(tr.j);
        const double r = (ri - rj).norm();
        double dw = 0.0, dc = 0.0;
        const double w = revWeightRaw(tr.i, tr.j, r, &dw); // the scan's thresholds are on the raw switch
        // Q11 (Claude Generated, Dec 17, 2026): an H-halogen formation under react_hbond_window_scale runs on the order
        // switch of the scaled threshold (c_scale = 1.0 keeps the former statement, bit for bit)
        const double c = (tr.tight && tr.c_scale != 1.0) ? RevGFNFF::bondOrder(r, m_rev.R2(tr.i, tr.j) * tr.c_scale, m_rev.bo2_width, &dc)
            : tr.tight ? revOrder(tr.i, tr.j, r, &dc) : revCoord(tr.i, tr.j, r, &dc);
        // smoothstep in the window: C1 at both ends (the linear clamp had a kink at s = 0 and
        // s = 1, i.e. a force that switches on abruptly at the detected coordinate)
        const double span = tr.w_b - tr.w_a;
        double u = (c - tr.w_a) / span;
        double s, dsdw;
        if (u <= 0.0) { s = 0.0; dsdw = 0.0; }
        else if (u >= 1.0) { s = 1.0; dsdw = 0.0; }
        else if (m_rev.window_c2) { // Claude Generated (Oct 18, 2026): C2 smootherstep, see RevSettings::window_c2
            s = u * u * u * (u * (6.0 * u - 15.0) + 10.0);
            dsdw = 30.0 * u * u * (1.0 - u) * (1.0 - u) / span;
        } else { s = u * u * (3.0 - 2.0 * u); dsdw = 6.0 * u * (1.0 - u) / span; }
        tr.r = r;
        tr.w = w;
        tr.c = c;
        tr.dwdr = dc;
        tr.s = s;
        tr.dsdw = dsdw;
        // Claude Generated (Sep 2026): CURCUMA_BLENDDUMP=1 prints the stage-1b transition table
        // of every energy call - the only place the blend coordinate c, its window [w_a, w_b]
        // and the resulting corner weight s are visible per step. Same env-gate convention as
        // -gfnff.dev_blenddump (former CURCUMA_BLENDDUMP): read once, zero cost when unset, log only (no
        // numerical path depends on it - see Known Issue #33).
        static const bool s_blend_dump = [] {
            const char* d = curcuma::gfnff::devopt("dev_blenddump");
            return d && d[0] == '1';
        }();
        if (s_blend_dump)
            CurcumaLogger::result(fmt::format(
                "blendD {:3d}-{:3d} form {} tight {} wblend {} w_a {:8.5f} w_b {:8.5f} "
                "r {:9.5f} c {:9.6f} s {:9.6f}",
                tr.i + 1, tr.j + 1, tr.forming ? 1 : 0, tr.tight ? 1 : 0, tr.well_blend ? 1 : 0,
                tr.w_a, tr.w_b, r, c, s));
    }
}

void FFWorkspace::beginTransition(RevTransition tr, std::vector<GFNFFParameterSet>&& params)
{
    const int k = static_cast<int>(m_transitions.size());
    const int n_old = 1 << k;
    if (static_cast<int>(m_corners.size()) != n_old) { // k == 0: the slot is the only corner
        m_corners.assign(n_old, TopologyState {});
        m_slot_mask = n_old - 1;
    }
    swapState(m_corners[m_slot_mask]); // the slot now holds the placeholder
    std::vector<TopologyState> corners(2 * n_old);
    for (int m = 0; m < n_old; ++m)
        corners[m] = std::move(m_corners[m]);
    for (int m = 0; m < n_old; ++m) {
        rebuildInteractionLists(std::move(params[m])); // into the empty slot
        swapState(corners[m | (1 << k)]);              // and out again
    }
    if (tr.forming && !tr.well_blend) {
        // the well of the forming pair belongs to every corner, so the blend never touches it
        // (only correct while the join sits where the term weight is ~0; with rev_form_switch =
        // order the join is tight, the well is NOT copied and the blend ramps it in over s)
        const int a = std::min(tr.i, tr.j), b = std::max(tr.i, tr.j);
        auto find_pair = [&](const std::vector<Bond>& list) -> const Bond* {
            for (const auto& bd : list)
                if (std::min(bd.i, bd.j) == a && std::max(bd.i, bd.j) == b)
                    return &bd;
            return nullptr;
        };
        for (int m = 0; m < n_old; ++m) {
            if (find_pair(corners[m].bonds))
                continue;
            if (const Bond* bd = find_pair(corners[m | (1 << k)].bonds)) {
                corners[m].bonds.push_back(*bd);
                swapState(corners[m]);
                partition();
                swapState(corners[m]);
            }
        }
    }
    m_corners = std::move(corners);
    tr.active = true;
    ++m_topology_generation;  // Dec 4, 2026 (react on the GPU hybrid)
    m_transitions.push_back(tr);
    m_slot_mask = (1 << (k + 1)) - 1;
    swapState(m_corners[m_slot_mask]);
    updateTransitions();
}

// Claude Generated (Dec 16, 2026, RWP8 Q10, docs/REV_GFNFF_Q10_UNDO_IN_PLACE_2026-12-16.md): the stored corner is swapped
// into the working members, updated by the same calls the slot gets at an HB/XB re-detection, and swapped out again.
bool FFWorkspace::setCornerHBXB(int mask, const std::vector<GFNFFHydrogenBond>& hbonds, const std::vector<GFNFFHalogenBond>& xbonds,
    const std::vector<int>* nr_hb, std::vector<BondHBEntry>* bond_hb_data)
{
    if (m_transitions.empty() || mask == m_slot_mask || mask < 0 || mask >= static_cast<int>(m_corners.size()))
        return false;
    std::vector<double> keep_triple_energy;
    keep_triple_energy.swap(m_hb_triple_energy); // per-triple record of the slot (not part of a corner state)
    swapState(m_corners[mask]);
    updateHBonds(hbonds);
    updateXBonds(xbonds);
    if (nr_hb && bond_hb_data)
        updateBondHBData(*nr_hb, std::move(*bond_hb_data));
    swapState(m_corners[mask]);
    m_hb_triple_energy.swap(keep_triple_energy);
    return true;
}

void FFWorkspace::endTransition(int t, bool keep_new)
{
    const int k = static_cast<int>(m_transitions.size());
    if (t < 0 || t >= k)
        return;
    const int n = 1 << k;
    swapState(m_corners[m_slot_mask]); // store the slot
    std::vector<TopologyState> kept(n / 2);
    for (int mask = 0; mask < n; ++mask) {
        if (((mask >> t) & 1) != (keep_new ? 1 : 0))
            continue;
        const int nm = (mask & ((1 << t) - 1)) | ((mask >> (t + 1)) << t);
        kept[nm] = std::move(m_corners[mask]);
    }
    m_corners = std::move(kept);
    m_transitions.erase(m_transitions.begin() + t);
    ++m_topology_generation;  // Dec 4, 2026 (react on the GPU hybrid)
    m_slot_mask = (1 << (k - 1)) - 1;
    swapState(m_corners[m_slot_mask]);
    if (m_transitions.empty()) {
        m_corners.clear();
        m_slot_mask = 0;
    }
    updateTransitions();
}

static void addScaledComponents(FFEnergyComponents& a, const FFEnergyComponents& b, double w)
{
    a.bond += w * b.bond; a.angle += w * b.angle; a.dihedral += w * b.dihedral; a.inversion += w * b.inversion;
    a.dispersion += w * b.dispersion; a.vdw += w * b.vdw; a.rep += w * b.rep;
    a.bonded_rep += w * b.bonded_rep; a.nonbonded_rep += w * b.nonbonded_rep;
    a.coulomb += w * b.coulomb; a.hbond += w * b.hbond; a.xbond += w * b.xbond;
    a.atm += w * b.atm; a.batm += w * b.batm; a.stors += w * b.stors; a.over_coord += w * b.over_coord;
    a.sqe_hardness += w * b.sqe_hardness;
    a.hbond_case1 += w * b.hbond_case1; a.hbond_case2 += w * b.hbond_case2; a.hbond_case3 += w * b.hbond_case3; a.hbond_case4 += w * b.hbond_case4;
}

double FFWorkspace::calculate(bool gradient)
{
    if (m_transitions.empty())
        return calculateSingle(gradient);
    // Merge rev-gfnff + feature/bulk (Claude Generated, Nov 2026): the corner blend below averages energy and
    // gradient but not the atomic virial (each calculateSingle() overwrites it), and the transition gradient
    // uses the plain pair vector. GFNFF refuses rev react mode with a cell at set-up (Nov 2026: the static rev
    // topology runs with a cell); this guards any other caller.
    if (m_cell_bohr.active)
        throw std::runtime_error("FFWorkspace: rev-gfnff topology blend (active transition) is not supported with a periodic cell");
    updateTransitions();
    const int k = static_cast<int>(m_transitions.size());
    const int n = 1 << k;
    m_corner_energy.assign(n, 0.0);
    m_corner_gradient.resize(n);
    m_corner_components.assign(n, FFEnergyComponents {});
    std::vector<Vector> dcn(n), dcnb(n);
    // Claude Generated (Dec 5, 2026, stage R5 spike, docs/REV_GFNFF_REACT_R5.md): a non-slot corner whose blend weight
    // is EXACTLY zero because some transition t sits at s_t = 0 (corner has bit t) or s_t = 1 (corner lacks bit t)
    // with ds_t/dw = 0 enters E, G, dE/dCN and every dE/ds_t' (t' != t; t itself has ds/dw = 0) only through a product
    // with that zero factor. -gfnff.react_skip_zero_weight_corners (opt-in) does not evaluate such corners; their
    // products are left out instead of being added as +-0 (identical unless a sum is exactly -0.0 or a skipped corner
    // energy would have been non-finite). The slot corner is always evaluated.
    std::vector<char> zero_w(n, 0);
    int n_zero = 0;
    for (int mask = 0; mask < n; ++mask) {
        if (mask == m_slot_mask)
            continue;
        for (int t = 0; t < k; ++t) {
            const RevTransition& tr = m_transitions[t];
            const bool bit = (mask >> t) & 1;
            if (tr.dsdw == 0.0 && ((bit && tr.s == 0.0) || (!bit && tr.s == 1.0))) {
                zero_w[mask] = 1;
                ++n_zero;
                break;
            }
        }
    }
    const bool skip_zero = m_rev.skip_zero_weight_corners;
    if (curcuma::react_r5::profiling()) {
        auto& P = curcuma::react_r5::Profile::instance();
        P.add("W0 corners in blended calls", 0.0, n);
        P.add("W0 of them non-slot with exact zero weight", 0.0, n_zero);
    }
    for (int mask = 0; mask < n; ++mask) {
        if (skip_zero && zero_w[mask])
            continue; // m_corner_energy[mask] stays 0.0, never read with a non-zero weight
        const bool swap_in = (mask != m_slot_mask);
        if (swap_in)
            swapState(m_corners[mask]);
        if (m_corner_prepare) {
            // Dec 5, 2026 (stage R5): timing only (CURCUMA_REACT_R5_PROF)
            curcuma::react_r5::Scope r5(swap_in ? "W1 corner prepare (own Phase-2 EEQ solve)" : "W1s corner prepare, slot (no solve)");
            m_corner_prepare(mask);
        }
        curcuma::react_r5::Scope r5k("W2 corner calculateSingle (kernels)");
        m_corner_energy[mask] = calculateSingle(gradient);
        m_corner_components[mask] = m_result_energy;
        if (gradient) {
            m_corner_gradient[mask] = m_result_gradient;
            dcn[mask] = m_dEdcn_total;
            dcnb[mask] = m_dEdcn_bond_total;
        }
        if (swap_in)
            swapState(m_corners[mask]);
    }
    auto weight = [&](int mask, int skip) {
        double w = 1.0;
        for (int t = 0; t < k; ++t) {
            if (t == skip)
                continue;
            w *= ((mask >> t) & 1) ? m_transitions[t].s : (1.0 - m_transitions[t].s);
        }
        return w;
    };
    double E = 0.0;
    FFEnergyComponents comp {};
    GeoGradMatrix G;
    Vector dcn_tot, dcnb_tot;
    if (gradient) {
        G = GeoGradMatrix::Zero(m_natoms, 3);
        // the first evaluated corner fixes the sizes (mask 0 unless it was skipped: identical without the switch)
        int m0 = 0;
        while (skip_zero && m0 < n - 1 && zero_w[m0])
            ++m0;
        if (dcn[m0].size() > 0) dcn_tot = Vector::Zero(dcn[m0].size());
        if (dcnb[m0].size() > 0) dcnb_tot = Vector::Zero(dcnb[m0].size());
    }
    for (int mask = 0; mask < n; ++mask) {
        if (skip_zero && zero_w[mask])
            continue;
        const double W = weight(mask, -1);
        E += W * m_corner_energy[mask];
        addScaledComponents(comp, m_corner_components[mask], W);
        if (gradient) {
            G += W * m_corner_gradient[mask];
            if (dcn_tot.size() == dcn[mask].size()) dcn_tot += W * dcn[mask];
            if (dcnb_tot.size() == dcnb[mask].size()) dcnb_tot += W * dcnb[mask];
        }
    }
    if (gradient) {
        // d E / d s_t  (d s_t / d r_t) on the transition pair
        for (int t = 0; t < k; ++t) {
            const RevTransition& tr = m_transitions[t];
            if (tr.dsdw == 0.0 || tr.r <= 1e-8)
                continue;
            double D = 0.0;
            for (int mask = 0; mask < n; ++mask)
                D += (((mask >> t) & 1) ? 1.0 : -1.0) * weight(mask, t) * m_corner_energy[mask];
            const double f = D * tr.dsdw * tr.dwdr / tr.r;
            Eigen::Vector3d ri = m_geometry.row(tr.i), rj = m_geometry.row(tr.j);
            Eigen::Vector3d g = f * (ri - rj);
            G.row(tr.i) += g.transpose();
            G.row(tr.j) -= g.transpose();
        }
        m_result_gradient = G;
        m_dEdcn_total = dcn_tot;
        m_dEdcn_bond_total = dcnb_tot;
    }
    m_result_energy = comp;
    m_virial_valid = false;  // merge (Nov 2026): the virial of the last corner is not the blended one
    // the corners' e0 differ; callers read m_e0 + total(), so the blended offset goes into the Coulomb field
    m_result_energy.coulomb += E - (m_e0 + m_result_energy.total());
    return E;
}

// ============================================================================
// Atomic virial: the parts that are not a kernel sum (Claude Generated, Nov 2026, WP-PERIODIC-NONBONDED N1)
//
// CN chain rule: the gradient of every CN-dependent term is G_i += sum_j v_j dCN_j/dx_i (CNDerivStore::applyAdd,
// entries (i, j, c) with c = dCN_j/dx_i times dlogCN/dcn, plus the diagonal dCN_j/dx_j = -sum_i c). Under a strain
// the pair vector d = x_i - x_j (minimum image, the one the derivative was built with) scales affinely, so
//   Xi_ab -= sum_entries v_j d_a c_b
// (the diagonal entry is the negative row sum and drops out, as the frame origin of every term does). v is the
// same dEdcn_combined that the gradient uses, split as the gradient components are: bond (dr0/dCN), dispersion
// (dC6/dCN and the D4 tail), Coulomb (TERM 1b, -qtmp).
// Ewald background terms ~ 1/V: Xi_ab = (E_bg + E_gbg) delta_ab; the self term is strain-independent.
// D4 tail at fixed r_c (A3c): E_tail ~ 1/V, so Xi_ab = E_tail delta_ab; its dE/dCN is in the chain rule above.
//
// V-LRC long-range pressure correction (Claude Generated, Nov 2026; the classical tail correction of the virial
// pressure for a truncated pair potential, e.g. Allen and Tildesley, Computer Simulation of Liquids, section on
// long-range corrections). For one pair class u(r) = -C_n r^-n, N atoms, rho = N/V, g(r) = 1 beyond r_c:
//   energy tail    E_n = (N rho/2) int_rc^inf 4 pi r^2 u dr       = -2 pi N rho C_n / ((n-3) r_c^(n-3))
//   virial tail    W_n = -(N rho/2) int_rc^inf 4 pi r^2 r u'(r) dr = n E_n   (r u' = -n u)
//   pressure       P_n = W_n / (3V) = (n/3) E_n / V.
// The model derivative above (fixed r_c, fixed pair set: E_n ~ 1/V) gives E_n/V, factor 1 instead of n/3. The
// missing (n-3)/3 E_n/V is the impulsive term of the pairs that cross the sharp radius r_c under the strain
// (energy jump u(r_c) per crossing pair; it equals -(2 pi/3) rho^2 r_c^3 u(r_c) for g = 1). A finite-difference
// strain at constant pair count does not see it. Trace of the correction: (n-3) E_n, i.e. with the two parts of
// the D4 tail (C6: n = 6, C8: n = 8)  tr Xi_lrc = 3 E6_tail + 5 E8_tail, isotropic Xi_lrc = tr/3 * I.
// This is a statistical estimator in the homogeneous approximation (g = 1 beyond r_c, large-r form of the damping
// as the tail energy), NOT a derivative of the model energy; kept in its own component tail_lrc.
// ============================================================================
void FFWorkspace::postProcessVirial(bool has_term1b, const Vector& qtmp, bool tail_cn)
{
    // gpu_box S1 (Nov 2026): in the host part of the GPU hybrid (m_host_hybrid, false on every CPU path) the Ewald
    // backgrounds come with evaluateEwaldCoulomb() and the D4 tail is a device term, so neither is added here.
    if (ewaldActive() && m_coulomb_enabled && !m_host_hybrid)
        m_result_virial.coulomb_bg += curcuma::ewald::EwaldSum::backgroundVirial(m_ewald_terms);
    if (m_disp_tail_active && !m_host_hybrid)
        m_result_virial.disp_tail += m_disp_tail_energy * Eigen::Matrix3d::Identity();
    if (m_disp_tail_active && m_disp_tail_lrc && !m_host_hybrid)
        m_result_virial.tail_lrc += ((3.0 * m_disp_tail_e6 + 5.0 * m_disp_tail_e8) / 3.0) * Eigen::Matrix3d::Identity();
    if (m_dcn.empty() || m_dcn.natoms != m_natoms || m_dEdcn_total.size() != m_natoms)
        return;
    const bool pbc = m_cell_bohr.active;
    Vector v_bond = m_dEdcn_bond_total;
    Vector v_disp = m_dEdcn_total - m_dEdcn_bond_total;
    if (tail_cn)
        v_disp += m_disp_tail_dEdcn;
    Vector v_coul = has_term1b ? Vector(-qtmp) : Vector(Vector::Zero(m_natoms));
    Eigen::Matrix3d xb = Eigen::Matrix3d::Zero(), xd = Eigen::Matrix3d::Zero(), xc = Eigen::Matrix3d::Zero();
    for (const auto& e : m_dcn.pairs) {
        double d0 = m_geometry(e.i, 0) - m_geometry(e.j, 0);
        double d1 = m_geometry(e.i, 1) - m_geometry(e.j, 1);
        double d2 = m_geometry(e.i, 2) - m_geometry(e.j, 2);
        if (pbc)
            PBCUtils::minimumImage(m_cell_bohr, d0, d1, d2);
        const Eigen::Vector3d d(d0, d1, d2);
        const Eigen::Vector3d c(e.cx, e.cy, e.cz);
        const Eigen::Matrix3d outer = d * c.transpose();
        xb -= v_bond(e.j) * outer;
        xd -= v_disp(e.j) * outer;
        xc -= v_coul(e.j) * outer;
    }
    m_result_virial.cn_bond += xb;
    m_result_virial.cn_dispersion += xd;
    m_result_virial.cn_coulomb += xc;
}
