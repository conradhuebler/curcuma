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
// Numbers 8 to 21 were used on branch revgfnff and 8 to 28 on devel/methods in parallel; both histories are kept below.
// revgfnff branch:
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
// devel/methods branch:
// 8 = Nov 2026, WP-PERIODIC-XTB P4/G1 (ComputationalMethod gained the virtual xtbInstance(); XTB gained m_pbc_device_scf,
//     m_want_virial, m_virial_valid, m_virial, m_disp_virial, m_pbc_mp_tblite_factors; XTB is shared with the xTB GPU
//     wrappers compiled into the plugins).
// 9 = Nov 2026, WP-PERIODIC-XTB G4a (GpuScfBackend gained the virtual dispersionATMPeriodic; the backend vtable is
//     called by XTB in the executable and implemented in the plugin).
// 10 = Nov 2026, WP-PERIODIC-XTB G3 (GpuScfBackend gained the virtual multipoleMatricesPeriodic).
// 11 = Nov 2026, WP-PERIODIC-XTB G5a (GpuScfBackend gained the virtual multipoleGradientPeriodic).
// 12 = Nov 2026, WP-PERIODIC-XTB G4b (GpuScfBackend gained beginDispersionImages/dispersionDedqPeriodic; XTB gained
//      m_pbc_d4_dev_ready).
// 13 = Nov 2026, WP-PERIODIC-XTB G2/G5b/G5c/G5d (GpuScfBackend gained the virtuals ewaldGammaPeriodic,
//      energyWeightedDensity, cnChainGradientPeriodic and repulsionPeriodic; XTB gained m_pbc_dev_wfn).
// 14 = Nov 2026, WP-PERIODIC-XTB G1b (GpuScfBackend::beginComputedPeriodic; XTB gained m_pbc_sx_deferred).
// 15 = Nov 2026, WP-PERIODIC-XTB G1c (GpuScfBackend::setHostLoopPseudo).
// 16 = Nov 2026, WP-PERIODIC-XTB E1 (GpuScfBackend::setHostLoopDensityComplement).
// 17 = Nov 2026, WP-PERIODIC-XTB C1 (GpuScfBackend::d4CnFoldPeriodic).
// 18 = Nov 2026, WP-PERIODIC-XTB H1 (GpuScfBackend::h0PulayGradientPeriodic).
// 19 = Nov 2026, WP-PERIODIC-XTB H2/H3 (GpuScfBackend::ewaldGradientPeriodic, koGradientPeriodic, cnPeriodic).
// 20 = Nov 2026, WP-PERIODIC-XTB H4 (GpuScfBackend::d3DispersionPeriodic).
// 21 = Nov 2026, WP-PERIODIC-XTB H5 (GpuScfBackend::d4PairsPeriodic).
// 22 = Nov 2026, WP-PERIODIC-XTB R2-R4 (GpuScfBackend::beginPotentialPeriodic, downloadConvergedPotentials).
// 23 = Nov 2026, WP-PERIODIC-XTB R5 (GpuScfBackend::periodicGammaResident).
// 24 = Nov 2026, WP-PERIODIC-XTB A1r/B1 (GpuScfBackend::setEigenRefinement, d4CovalentCnPeriodic).
// 25 = Nov 2026, merge of spin polarisation on CUDA (GpuScfBackend spin loop, finalizeSpin) and the EEQ sytrf solver
//      (Core symbol EEQSolver::hostSytrsUpper, EEQSolveMethod::Sytrf before Auto).
// 26 = Nov 2026, GPU_PERIODIC_GAPS A1: GFN-FF device virial (core symbol FFWorkspace::setHybridVirial;
//      FFWorkspace::evaluateEwaldCoulomb now also fills the Ewald virial; GFNFFGpuMethodImpl gained members).
// 27 = Nov 2026, GPU_PERIODIC_GAPS A2/S3: device Ewald of the GFN-FF hybrid (new interface curcuma::ewald::EwaldDeviceOps
//      implemented in the plugin and called by the core; EEQSolver and FFWorkspace gained m_ewald_device; core symbol
//      GFNFF::setEwaldDeviceOps; GFNFFGpuMethodImpl gained m_ewald_device).
// 28 = Nov 2026, HB-X (branch feature/gfnff-pressure-crossing): HB/XB crossing estimator of the pressure
//      (FFVirialComponents gained hb_crossing, xb_crossing; FFWorkspace and FFWorkspaceGPU gained m_hb_cross_*;
//      GFNFF gained m_pressure_hb_crossing, m_pressure_crossing_shell; core symbol GFNFF::hbSearchThresholds).
// revgfnff branch, after its Nov 24 merge of devel/methods:
// 29 = Nov 24, 2026, merge of devel/methods (ABI 28) into revgfnff (ABI 21): the struct and vtable changes of both
//      lines above meet in one binary, so the number is raised past both (Claude Generated).
// 30 = Nov 29, 2026, revgfnff GPU parity (docs/REV_GFNFF_GPU.md section 10): coulomb_14_oo_scale no longer takes the
//      MethodFactory CPU fallback, the plugin applies it (and rev_frag_soft_charge, rev_charge_state_ref) through new core
//      symbols (FFWorkspace::evaluateCoulombPairScaleCorrection, GFNFF::chargeStateRefHybridOffset); an older plugin
//      would compute the unscaled C14 / integer-constrained SOFT result without a message, so it must be refused. No
//      class layout shared with the executable changed (Claude Generated).
// 21 = Nov 24, 2026 (revgfnff numbering, before its merge 29), react_frag_max_variants / react_frag_variant_limit (GFNFF
//     gained m_react_frag_max_variants, m_react_frag_variant_limit, m_frag_step, m_frag_variants_released,
//     m_frag_warned_variants; FragVariant last_used, in_use; Claude Generated).
// devel/methods branch, after d4dbdfc5:
// 29 = Nov 2026, ROCm parity (feature/rocm-parity, A3): GpuScfBackend::periodicStageOnDevice (new virtual in the
//      shared SCF backend interface, used by the periodic ROCm stages).
// 30 = Nov 27 2026, merge of feature/qm (native QM on CUDA) into devel/methods: new C entry points
//      curcuma_cuda_create_qm_* / *_device_info and the qm_gpu_*_backend.h interfaces implemented in the CUDA plugin
//      and called by QMEngine in the executable. Raised by the merge itself (rule "new C entry points"); the merged
//      CUDA plugin was built and run on one RTX 5090 in that session, the ROCm plugin was not built.
// 31 = Nov 28 2026, feature/qm-gpu-rijk: new C entry point curcuma_cuda_create_qm_ri_v2 taking qmint::QMGpuRISetup
//      (column-compact RI-JK tensor, FP64 emulation of the exchange GEMMs; docs/QM_RI_GPU_2026-11.md).
// 32 = Dec 4 2026, feature/qm-periodic-gpu: new C entry point curcuma_cuda_create_qm_pbc_recip taking
//      qmpbc::GpuPbcRecipSetup, curcuma_cuda_create_qm_pbc_exchange taking qmpbc::GpuPbcExchangeSetup and
//      curcuma_cuda_create_qm_pbc_fit taking qmpbc::GpuPbcFitSetup (periodic native
//      QM on CUDA; docs/QM_PERIODIC_2026-11.md section GPU).

// Numbering on origin/devel/methods before the merge below (its 29-31 are different layouts than 29-31 above):
// 29 = Nov 27, 2026, -xtb.fast_cpu (XTB gained m_fast_eig, m_fast_ints, m_fast_atm, m_fast_reduce; D4Evaluator gained m_fast_pow).
//      Raised independently of the ROCm 29 above on another branch; the two 29s are different layouts.
// 30 = Nov 27, 2026, -xtb.fast_cpu levers place/icut (XTB gained m_fast_place, m_fast_icut, m_icut_bohr).
// 31 = Nov 30, 2026, merge of origin/devel/methods: ROCm 29 (periodicStageOnDevice) together with the local 29/30
//      (XTB and D4Evaluator members); a plugin of either 29 or of 30 does not match this core.
// 32 = Nov 30, 2026, merge of devel/methods (ABI 31) into revgfnff (ABI 30): both lines used 29 and 30 for different
//      layouts, so the number is raised past both (Claude Generated).
// 33 = Dec 4, 2026, eeq_phase2_reg: new members in GFNFF, EEQSolver, FFWorkspace and FFEnergyComponents (Claude Generated).
// 34 = Dec 4, 2026, rev_gpu_react: new members in GFNFF (slot device EEQ capture) and FFWorkspace (topology
//      generation counter) (Claude Generated).
// 35 = Dec 4, 2026, react scan neighbour list (stage R2): new members in GFNFF (m_react_scan_nl, m_react_nl_*)
//      (Claude Generated).
// 36 = Dec 5, 2026, RWP3b: new members in GFNFF (m_frag_soft_skip_single, m_frag_window_heavy_only,
//      m_frag_window_bonds, m_bond_force_on, m_bond_force_off) (Claude Generated).
// 37 = Dec 5, 2026, stage R5 spike: RevSettings::skip_zero_weight_corners (FFWorkspace layout) (Claude Generated).
// 38 = Dec 5, 2026, RWP-Q Q2b stage 1: rev_vb_diabat, new members in GFNFF (m_vb_diabat, m_vb_atoms_spec, m_vb_c,
//      m_vb_nu, m_vb_x) (Claude Generated).
// 39 = Dec 5, 2026, RWP-Q Q2b stage 1b: rev_vb_contact_rep / rev_vb_bond_dissoc, new members in GFNFF (m_vb_contact_rep,
//      m_vb_rep_*, m_vb_bond_dissoc) (Claude Generated).
// 40 = Dec 6, 2026, RWP-Q Q2b stage 2: rev_vb_evb, new members in GFNFF (m_vb_evb*, two owned diabat instances)
//      (Claude Generated).
// 41 = Dec 6, 2026, RWP-Q Q2b stage 2b: rev_vb_bond_fade (RevSettings::vb_pair_*, FFWorkspace layout; m_vb_bond_fade,
//      m_vb_fade_*), rev_vb_cn_exclude (m_vb_cn_exclude) and rev_vb_evb_coupling (m_vb_evb_onesided, m_vb_evb_beta1)
//      in GFNFF (Claude Generated).
// 42 = Dec 7, 2026, RWP-Q Q5: react_frag_proton_window_cross, new member in GFNFF (m_react_frag_proton_cross)
//      (Claude Generated).
// 43 = Dec 7, 2026, RWP-Q Q5: rev_well_ionic_xh, RevSettings::well_mixed_ionic (FFWorkspace layout) (Claude Generated).
// 44 = Dec 16, 2026, RWP8 Q10: react_corner_consistent, GFNFF::CornerEEQ::hb_topo (GFNFF layout through m_rev_base_eeq)
//      (Claude Generated).
// 45 = Dec 17, 2026, RWP8 Q11: react_hbond_window_scale, RevTransition::c_scale (FFWorkspace layout through m_transitions)
//      (Claude Generated).
// 46 = Dec 2026, RWP-Q Q14: react_frag_heavy_split_blend, new members in GFNFF (m_frag_heavy_eligible, m_frag_heavy_seeded)
//      (Claude Generated).
// 47 = Dec 2026, RWP-Q Q15: rev_anion_hyb_bond_keep, new member GFNFFTopology::hybridization_bond (sizeof(GFNFF) via
//      m_cached_topology) (Claude Generated).
// 48 = Dec 2026, RWP-Q Q16: rev_well_tail_match, RevSettings::well_tail_match (FFWorkspace layout) (Claude Generated).
// 49 = Dec 2026, RWP-Q Q17: rev_well_tail_match_skip_h, RevSettings::well_tail_match_skip_h (FFWorkspace layout) (Claude Generated).
// 50 = Dec 19, 2026, RWP-Q Q34: rev_share_onium_counterion, RevSettings::share_onium_counterion (FFWorkspace layout)
//      (Claude Generated).
// 51 = Dec 19, 2026, RWP-Q Q35: rev_share_onium_counterion becomes a mode string, RevSettings::share_onium_counterion (bool)
//      -> share_onium_counterion_mode (int) plus RevSettings::system_charge (FFWorkspace layout) (Claude Generated).
//      Dec 19, 2026 (RWP-Q Q36): modes 1-4 removed, values 0/5/6 kept; no layout change, ABI stays 51.

// Numbers 30-45 of branch feature/gfnff-large-systems (merged Dec 19, 2026; they name other layouts than the
// revgfnff numbers 32-51 above, a plugin of either line does not match this core):
// 33 = Dec 5 2026, merge of origin/devel/methods (XTB/D4Evaluator fast_cpu members, ROCm periodicStageOnDevice) with the
//      native QM RI-JK / periodic entry points of 30-32 above.
// 34 = Dec 5 2026, merge of the SCF state file (branch feature/wavefunction-restart, there numbered 32 and 33
//      for different layouts than devel/methods): XTB m_wf_* members, GpuScfBackend::supportsScfState,
//      residentGetState, residentSetMixer.
// 35 = Dec 14 2026, feature/gfnff-large-systems (GFN-FF memory at large N): GFNFF lost m_bond_orders (Vector) and
//      gained m_bond_order_count (Eigen::Index); GFNFFTopology::pi_bond_orders is a PiBondOrderTable (huckel_solver.h)
//      instead of std::vector<double>; lin()/triIdx() return int64. EEQSolver layout unchanged (static helpers only).
// 36 = Dec 14 2026, feature/gfnff-large-systems (levers H4, H5, H11): EEQSolver gained m_inline_distances,
//      m_ppcg_packed and m_phase2_packed (PackedUpperBlocks, packed Phase-2 matrix); FFWorkspace gained the compact
//      D4 pair storage (m_d4_compact, m_d4c_*, m_d4_atom_zeta; m_d4_dispersions is mutable).
// 37 = Dec 14 2026, feature/gfnff-large-systems (lever H18): GFNFFParameterSet gained d4_compact (D4CompactPairList,
//      gfnff_parameters.h); FFWorkspace member layout unchanged (D4PairCompact moved to gfnff_parameters.h).
// 38 = Dec 15 2026, feature/gfnff-large-systems (C1, -gfnff.eeq_fp32): EEQSolver::PackedUpperBlocks gained fp32/fdata,
//      EEQSolver gained m_fp32_free_in (Phase2FreeInputs), m_eeq_fp32 and the FP32 variant/counter members.
// 39 = Dec 15 2026, feature/gfnff-large-systems (C2-2, -gfnff.eeq_matrix_free): EEQSolver gained m_eeq_matrix_free,
//      m_phase2_free_active, m_free_fallbacks, m_matrix_free_skip_reported.
// 40 = Dec 16 2026, feature/gfnff-large-systems (P2-1, packed Phase-1 EEQ matrix): EEQSolver gained
//      m_ppcg_packed_tiles and m_packed_fallback_expand (std::function).
// 41 = Dec 16 2026, feature/gfnff-large-systems (P2-2, set-up Phase 2 with inline distances): EEQSolver gained
//      m_inline_plain.
// 42 = Dec 16 2026, feature/gfnff-large-systems (H8, ppcg start vector from eeq_extrapolation): EEQSolver gained
//      m_ppcg_q_hist, m_ppcg_hist_geom, m_ppcg_hist_frag, m_ppcg_hist_step, m_ppcg_hist_last_iters,
//      m_eeq_extrap_max_step, m_ppcg_extrap_count, m_ppcg_extrap_resets.
// 43 = Dec 16 2026, feature/gfnff-large-systems (lgfnff LG0a, one cutoff set): GFNFF gained m_cutoffs
//      (GFNFFCutoffs), EEQSolver gained m_eeq_distance_cutoff_base.

// 44 (Dec 2026): EEQSolver gained m_ppcg_sparse (constant + sparse Phase-1 matrix).
// 45 = Dec 2026, lgfnff: EwaldDeviceOps::configurePme (new virtual), FFWorkspaceGPU::setD4PairFP32.
// 52 = Dec 19, 2026, merge of origin/feature/gfnff-large-systems (ABI 45 there) into revgfnff (ABI 51): both lines
//      used 33-45 for different layouts, so the number is raised past both; the core holds the union of both member
//      sets (Claude Generated).
// 53 = Dec 19, 2026, RWP-Q Q48 (thin EEQ for revgfnff): EEQSolver gained Phase2HookOperator m_p2hook, m_ppcg_hook,
//      m_p2reg_pairs, m_thin_hook_fallbacks, m_localinv_hook_sig and the soft contacts (FragSoftContact) instead of the
//      Laplacian pointer; GFNFF m_frag_soft_L (Matrix) became m_frag_soft_contacts (Claude Generated).

// Numbers 46-48 of branch feature/hybrid-qmmm-gfnff (built on the large-systems ABI 45; merged Dec 20, 2026; they
// name other layouts than the revgfnff numbers 46-48 above):
// 46 = Dec 19 2026, XTB gained m_frag_opts and the m_fs_* fragment-mode members (xtb.fragment_mode).
// 47 = Dec 19 2026, FFWorkspace gained m_prx_* (gfnff.pair_repulsion, extra intermolecular pair repulsion).
// 48 = Dec 19 2026, FFWorkspace gained m_xbond_enabled (gfnff.xbond); also, without a number of its own, the
//      m_hbs_* members of the scoped H-bond factors (FFWorkspace) and m_hb_bas_scale/m_hb_bas_conj_n
//      (gfnff.hb_basicity_scale, GFNFF).
// 54 = Dec 20, 2026, merge of origin/feature/hybrid-qmmm-gfnff (ABI 48 there) into revgfnff (ABI 53): the core holds
//      the union of both member sets (revgfnff 53 plus hybrid 46-48), the number is raised past both (Claude Generated).

// Numbers 46-48 of origin/devel/methods (built on the large-systems ABI 45; merged Dec 22, 2026; they name other
// layouts than the revgfnff numbers 46-48 and the hybrid-qmmm numbers 46-48 above):
// 46 = Dec 19 2026: GFNFF gained m_pme_host (PmeHostOps per instance instead of a process-wide singleton), EEQSolver and
//      FFWorkspace gained m_pme_host (pointer).
// 47 = Dec 20 2026, merge of fix/eeq-localinv-clamp (its layouts, numbered 35 and 36 there before the numbers 35-46 were taken here):
//      EEQSolver gained m_localinv_clamp/_sticky/_clamps, LocalInversePreconditioner gained clamped, clamped_rows,
//      factorise() and clampRowSums() (row-sum clamp of the local inverse); GFNFFGpuMethodImpl members for the clamp,
//      EEQSolverGPU::setLocalInverseClamp, LocalInverseDeviceStats::clamps, Backend trait has_localinv_device_clamp.
// 48 = Dec 20 2026: GFNFF::captureStaticCNFromDevice (new member function the GPU wrapper calls; static_cn on the device path).
// 55 = Dec 22, 2026, merge of origin/devel/methods (ABI 48 there) into revgfnff (ABI 54): both lines used 46-48 for
//      different layouts, so the number is raised past both; the core holds the union of both member sets (revgfnff 54
//      plus devel 46 m_pme_host, 47 local-inverse clamp, 48 captureStaticCNFromDevice) (Claude Generated).

// Number 49 of origin/devel/methods (merged Dec 23, 2026; names another layout than the revgfnff number 49 above):
// 49 = Dec 22 2026, triclinic stage 1: GFNFF::m_cell_bohr (was m_cell_bohr_ortho, OrthoCell) and FFWorkspace::m_cell_bohr are
//      PBCUtils::CellGeometry, D4ParameterGenerator::m_cell too, GFNFF gained m_dev_cell_general/_reduce, SpatialCellList gained
//      m_skew/m_geom; FFWorkspace::periodicCell() returns a CellGeometry.
// 56 = Dec 23, 2026, merge of origin/devel/methods (ABI 49 there, triclinic cells stages 0-6) into revgfnff (ABI 55): the
//      core holds the union of both member sets (revgfnff 55 plus devel 49 CellGeometry members); the number is raised
//      past both (Claude Generated).

// 57 = Dec 25, 2026, merge of origin/devel/methods (12f09780, still ABI 49 there) into revgfnff (ABI 56): devel added
//      FFWorkspace::m_num_parts (CPU partitions per thread, 505028e0) and changed FFWorkspaceGPU::setCoulombSplitDevices
//      (third parameter) without raising its number; FFWorkspace is shared, so the number is raised here (Claude Generated, M7).

#pragma once

#define CURCUMA_GPU_PLUGIN_ABI_VERSION 57

/// Defines `extern "C" int curcuma_<backend>_abi_version()` in a plugin entry file (use at file scope).
#define CURCUMA_GPU_PLUGIN_DEFINE_ABI_VERSION(backend)                                                                \
    extern "C" int curcuma_##backend##_abi_version() { return CURCUMA_GPU_PLUGIN_ABI_VERSION; }
