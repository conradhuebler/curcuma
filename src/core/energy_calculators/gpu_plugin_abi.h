/*
 * < GPU backend plugin ABI version >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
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
 */

// Claude Generated (Nov 2026, S0): one version number shared by the plugin loader (gpu_plugin.cpp) and every GPU
// plugin (libcurcuma_cuda.so, libcurcuma_rocm.so, libcurcuma_vulkan.so).
//
// The plugins return C++ objects (ComputationalMethod subclasses) to the executable and call back into it; both
// sides must agree on the vtable of ComputationalMethod and on the layout of every class or struct that crosses
// the boundary (GFNFF, Mol, json, Eigen types, ...). The compiler cannot check that across a dlopen. A plugin built
// from another source state can call the wrong virtual function without any message (example: A6 inserted
// ComputationalMethod::hasPeriodicEnergy() in the middle of the vtable).
//
// Each plugin exports `extern "C" int curcuma_<backend>_abi_version()` (CURCUMA_GPU_PLUGIN_DEFINE_ABI_VERSION below).
// The loader calls it right after dlopen, before any plugin object exists, and refuses the plugin (warning, counted
// GPU fallback, CPU; -gpu_strict true stops with exit code 3) when the symbol is missing or the value differs.
//
// RAISE CURCUMA_GPU_PLUGIN_ABI_VERSION BY ONE whenever a change touches what a plugin and the executable share:
//  - ComputationalMethod (any virtual function added, removed, reordered or with a changed signature; data members),
//  - the C entry points curcuma_<backend>_* (names, signatures, ownership rules),
//  - the layout of shared classes and structs used on both sides (GFNFF and its members, FFWorkspace, Mol,
//    EnergyCalculator-facing types, parameter structs passed by reference),
//  - compile definitions that change such layouts (both sides already share EIGEN_MAX_ALIGN_BYTES, checked separately).
// When in doubt, raise it: the cost is one rebuild of the plugin, the cost of not raising it is undefined behaviour.
//
// History: 0 = plugins built before this check (no symbol); 1 = Nov 2026, after A6 (hasPeriodicEnergy in the vtable);
// 2 = Nov 2026, S1 (GFNFF gained the data member m_gpu_periodic; GFNFF is shared across the boundary);
// 3 = Nov 2026, N1 (GFNFF gained m_want_virial; FFWorkspace and FFAccumulator gained the virial members);
// 4 = Nov 2026, N2 (GFNFF gained m_cutoffs_frozen, m_frozen_d4, m_lists_rebuild_pending, m_cell_update_count);
// 5 = Nov 2026, S-HB (FFWorkspace gained m_hb_scale, the diagnostic hb_scale factor);
// 6 = Nov 2026, V-LRC (FFVirialComponents gained tail_lrc; FFWorkspace gained m_disp_tail_e6/e8/lrc; GFNFF m_pressure_lrc);
// 7 = Nov 2026, T-SCALE (FFWorkspace gained m_repulsion_scale, m_dispersion_scale, m_coulomb_scale, the term-scale factors);
// 8 = Nov 2026, HB-COOP (FFWorkspace gained m_hb_coop and the hb_cooperativity count lists; FFEnergyComponents hbond_coop);
// 9 = Nov 2026, gpu_box S1 (FFWorkspace::evaluateEwaldCoulomb gained the virial output, FFWorkspace::setHybridVirial; the
//     GPU hybrid now feeds the host virial that SimpleMD reads, and SimpleMD lets the barostat run on that path).
// 10 = Nov 17, 2026, M2 (FFWorkspace gained m_host_skip_over and overCoordinationValence(); E_over on the device).
//    and M4 (FFWorkspace gained m_host_skip_hb_terms, m_hb_list_version, exportRevHBCandidates; GFNFF reads
//     PARAM rev_gpu_hb).
// 11 = Nov 18, 2026, prototype K1/K2 (RevSettings, a member of FFWorkspace, gained share_halogen_donor and
//     over_exclude_halogen_pairs).
// 12 = Nov 18, 2026, G0 third well design (RevSettings gained well_pi_weight, well_switch_begin, well_switch_end;
//     Claude Generated).
// 13 = Nov 18, 2026, external charges (GFNFF gained m_ext_charges, a unique_ptr<GFNFFExternalCharges>; sizeof(GFNFF)
//     changes and the plugin allocates GFNFF itself). Claude Generated.
// 14 = Nov 18, 2026, G0 fourth well design 'strength' (Bond gained rev_depth_scale; Claude Generated).
// 15 = Nov 18, 2026, proton-transfer prototypes P1-P3 (RevSettings gained share_h_first, share_halonium_rule,
//     x_bridge_share; FFWorkspace gained m_rev_share_hfirst; Claude Generated).
// 16 = Nov 18, 2026, G0 well ionic/ring rules (RevSettings gained well_mixed_hb_min_ring, FFWorkspace four members; Claude Generated).
// 17 = Nov 19, 2026, react-heat guards (RevSettings gained linear_guard, linear_guard_s2; HBQAssistParams gained r_sat,
//     dq_acc_max, dq_don_max; EEQSolver gained m_rec_p1_def, m_p1_indef_seen; Claude Generated).
// 18 = Nov 19, 2026, hb_qassist bounds split (HBQAssistParams: dq_acc_max, dq_don_max replaced by k_cap; Claude Generated).
// 19 = Nov 21, 2026, rev_charge_state_ref (GFNFF gained m_csr* members, FragVariant csr_offset/csr_feat; the members of
//     rev_frag_soft_charge and react_frag_charge_ensemble of Nov 20 changed sizeof(GFNFF) without a raise; Claude Generated).
// 20 = Nov 21, 2026, rev_metal_form_guard (GFNFF gained m_rev_metal_form_guard, m_rev_metal_form_order,
//     m_rev_metal_revert_order, m_react_scan_suspended, m_react_fd_done; Claude Generated).

#pragma once

// 21 = Nov 24, 2026, react_frag_max_variants / react_frag_variant_limit (GFNFF gained m_react_frag_max_variants,
//     m_react_frag_variant_limit, m_frag_step, m_frag_variants_released, m_frag_warned_variants; FragVariant last_used,
//     in_use; Claude Generated).
#define CURCUMA_GPU_PLUGIN_ABI_VERSION 21

/// Defines `extern "C" int curcuma_<backend>_abi_version()` in a plugin entry file (use at file scope).
#define CURCUMA_GPU_PLUGIN_DEFINE_ABI_VERSION(backend)                                                                \
    extern "C" int curcuma_##backend##_abi_version() { return CURCUMA_GPU_PLUGIN_ABI_VERSION; }
