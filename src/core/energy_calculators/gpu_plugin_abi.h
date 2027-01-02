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

#pragma once

// 44 (Dec 2026): EEQSolver gained m_ppcg_sparse (constant + sparse Phase-1 matrix).
// 45 = Dec 2026, lgfnff: EwaldDeviceOps::configurePme (new virtual), FFWorkspaceGPU::setD4PairFP32.
// 46 = Dec 19 2026: GFNFF gained m_pme_host (PmeHostOps per instance instead of a process-wide singleton), EEQSolver and
//      FFWorkspace gained m_pme_host (pointer).
// 47 = Dec 20 2026, merge of fix/eeq-localinv-clamp (its layouts, numbered 35 and 36 there before the numbers 35-46 were taken here):
//      EEQSolver gained m_localinv_clamp/_sticky/_clamps, LocalInversePreconditioner gained clamped, clamped_rows,
//      factorise() and clampRowSums() (row-sum clamp of the local inverse); GFNFFGpuMethodImpl members for the clamp,
//      EEQSolverGPU::setLocalInverseClamp, LocalInverseDeviceStats::clamps, Backend trait has_localinv_device_clamp.
// 48 = Dec 20 2026: GFNFF::captureStaticCNFromDevice (new member function the GPU wrapper calls; static_cn on the device path).
// Two branches used 49 and 50 at the same time (first devel/methods, then feature/sycl-xtb):
// 49 = Dec 22 2026, triclinic stage 1: GFNFF::m_cell_bohr (was m_cell_bohr_ortho, OrthoCell) and FFWorkspace::m_cell_bohr are
//      PBCUtils::CellGeometry, D4ParameterGenerator::m_cell too, GFNFF gained m_dev_cell_general/_reduce, SpatialCellList gained
//      m_skew/m_geom; FFWorkspace::periodicCell() returns a CellGeometry.
// 50 = Dec 25 2026: FFWorkspace gained m_num_parts (partitions per thread, CPU load balance); the plugins read FFWorkspace.
// 49 = Dec 24 2026: GpuScfBackend gained the virtual lazyHostWavefunction.
// 50 = Dec 25 2026: XTB gained the m_carry_* members (-scf_carry_orbitals) and m_x_pending.
// 51 = Dec 26 2026: D4Evaluator members of the two-body kernel (m_elements, m_atom_at, m_xyz_at) instead of the pair list.
// 52 = Dec 26 2026: XTB members of the atom pair blocks (PairBlocks, m_fock_pairs, m_h0_pairs, m_S_space), D4Evaluator::m_parallel.
// 53 = Dec 26 2026: merge of both branches; no plugin built from either of them fits.
// 54 = Dec 26 2026: XTB gained m_refine_*, PairBlocks::Column::far; D4Evaluator gained m_atm_pairs.
// 55 = Dec 27 2026: XTB gained m_refine_age, m_refine_converged, m_refine_prev.
// 56 = Dec 27 2026: GpuScfBackend gained the virtuals preferOnTheFlyMultipole and setCellScf.
// 57 = Dec 27 2026: GpuScfBackend::orbitalsAreEigenvectors in place of setCellScf.
// 58 = Dec 27 2026: GpuScfBackend gained the virtuals ewaldOverImages and densityDiagonal.
// 61 = Dec 27 2026: XTB gained m_scf_unconverged, m_scf_rescue (scfFromHigherTemperature).
// 62 = Dec 28 2026: XTB gained m_local* (xtb_local_density.h).
// 63 = Dec 28 2026: H0Data lost hscale, XTB gained m_s_pairs.
// 64 = Dec 28 2026: XTB gained m_gamma_upper.
// 65 = Dec 28 2026: planPieces() takes start charges.
// 66 = Dec 29 2026: EEQSolver and XTB without the EEQ solver batched and the divide-and-conquer SCF.
// 67 = Dec 29 2026: QMGpuXC gained the virtual setFP32.
// 68 = Dec 30 2026: QMGpuXC::setFP32 returns bool.
// 69 = Dec 30 2026: QMGpuXCSetup::ao_cache_share.
// 70 = Dec 30 2026: QMGpuJK::setCoulombOnly.
// 71 = Dec 30 2026: QMGpuXC::setOrbitalFactor.
// 72 = Dec 31 2026: xTB local density, correction steps on the device (origin/devel/methods).
// 73 = Dec 31 2026: QMGpuXCSetup::fp64_emulation.
// 75 = Jan 1 2027: incremental V_xc on the device (-qm.gpu_xc_incremental).
// 76 = Jan 2 2027: xTB local density, orthonormalisation on the device (LocalCgDevice::residentState, LocalCgInput::state_id, LocalCgOutput::V).
// 77 = Jan 2 2027: QMGpuXC::fp32Ratio, QMGpuXCSetup::incremental < 0 = auto.
#define CURCUMA_GPU_PLUGIN_ABI_VERSION 77

/// Defines `extern "C" int curcuma_<backend>_abi_version()` in a plugin entry file (use at file scope).
#define CURCUMA_GPU_PLUGIN_DEFINE_ABI_VERSION(backend)                                                                \
    extern "C" int curcuma_##backend##_abi_version() { return CURCUMA_GPU_PLUGIN_ABI_VERSION; }
