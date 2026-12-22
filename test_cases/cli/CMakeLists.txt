# CLI Test Suite - CMake Integration
# Copyright (C) 2025 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated - Build directory isolation for clean source tree

# =============================================================================
# Claude Generated (October 2025): Copy-and-Run Pattern for Clean Source Tree
# All tests execute from their directories in the BUILD TREE to keep source
# tree clean and consistent with C++ unit test infrastructure.
# =============================================================================

# Helper macro to add CLI test with build directory isolation
# Usage: add_cli_test(CATEGORY TEST_NAME)
# Example: add_cli_test(rmsd 01_default_rmsd)
macro(add_cli_test CATEGORY TEST_NAME)
    # Create test directory in build tree
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${CATEGORY}/${TEST_NAME})

    # Copy test inputs and scripts
    file(GLOB TEST_FILES
         "${CMAKE_CURRENT_SOURCE_DIR}/${CATEGORY}/${TEST_NAME}/*")
    file(COPY ${TEST_FILES}
         DESTINATION ${CMAKE_CURRENT_BINARY_DIR}/${CATEGORY}/${TEST_NAME})

    # Structures from the library test_cases/structures: structures.txt in the test directory lists one structure per
    # line, "<id>" (file name <id>.xyz) or "<id> as <file name>". Bytes are copied unchanged (see structures/README.md).
    set(_struct_list "${CMAKE_CURRENT_SOURCE_DIR}/${CATEGORY}/${TEST_NAME}/structures.txt")
    if(EXISTS "${_struct_list}")
        set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${_struct_list}")
        file(STRINGS "${_struct_list}" _struct_lines)
        foreach(_line IN LISTS _struct_lines)
            string(STRIP "${_line}" _line)
            if(_line STREQUAL "" OR _line MATCHES "^#")
                continue()
            endif()
            if(_line MATCHES "^([^ ]+) +as +([^ ]+)$")
                set(_sid "${CMAKE_MATCH_1}")
                set(_sname "${CMAKE_MATCH_2}")
            else()
                set(_sid "${_line}")
                set(_sname "${_line}.xyz")
            endif()
            file(GLOB _smatch "${CURCUMA_STRUCTURES_DIR}/*/${_sid}.xyz"
                              "${CURCUMA_STRUCTURES_DIR}/*/${_sid}.vtf")
            list(LENGTH _smatch _smatch_n)
            if(NOT _smatch_n EQUAL 1)
                message(FATAL_ERROR "structure '${_sid}' listed in ${_struct_list} is not in test_cases/structures exactly once")
            endif()
            configure_file("${_smatch}" "${CMAKE_CURRENT_BINARY_DIR}/${CATEGORY}/${TEST_NAME}/${_sname}" COPYONLY)
        endforeach()
    endif()

    # Copy shared test utilities to category and cli directories
    file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/test_utils.sh
         DESTINATION ${CMAKE_CURRENT_BINARY_DIR}/${CATEGORY}/)
    file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/test_utils.sh
         DESTINATION ${CMAKE_CURRENT_BINARY_DIR}/)

    # Claude Generated (October 2025): Fix paths and environment in run_test.sh for build directory
    # Tests run from build/test_cases/cli/CATEGORY/TEST_NAME/ instead of source directory
    file(READ "${CMAKE_CURRENT_BINARY_DIR}/${CATEGORY}/${TEST_NAME}/run_test.sh" RUN_TEST_CONTENT)

    # Set PROJECT_ROOT for test_utils.sh to find curcuma binary
    # CMAKE_CURRENT_SOURCE_DIR = test_cases/cli, so go up 2 levels to project root
    set(CORRECT_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/../..")
    set(PROJECT_ROOT_EXPORT "export PROJECT_ROOT='${CORRECT_ROOT}'\n")
    # Remove any hardcoded PROJECT_ROOT lines from the script (from dev environments)
    string(REGEX REPLACE "export PROJECT_ROOT='[^']*'\n?" "" RUN_TEST_CONTENT "${RUN_TEST_CONTENT}")
    string(REPLACE "#!/bin/bash\n" "#!/bin/bash\n${PROJECT_ROOT_EXPORT}\n" RUN_TEST_CONTENT "${RUN_TEST_CONTENT}")

    file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/${CATEGORY}/${TEST_NAME}/run_test.sh" "${RUN_TEST_CONTENT}")

    # Add test running from build directory (clean source tree)
    add_test(
        NAME cli_${CATEGORY}_${TEST_NAME}
        COMMAND bash run_test.sh
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${CATEGORY}/${TEST_NAME}
    )

    # Set timeout for all CLI tests
    set_tests_properties(cli_${CATEGORY}_${TEST_NAME} PROPERTIES TIMEOUT 120)
endmacro()

# =============================================================================
# curcumaopt Tests (6 scenarios)
# =============================================================================

add_cli_test(curcumaopt 01_default_uff_opt)
add_cli_test(curcumaopt 02_gfn2_single_point)
# cli_curcumaopt_02 stays disabled: despite its name the script runs '-method uff' and duplicates 01_default_uff_opt; it needs a decision what it
# should test (checked 2026-10-09: one of its three assertions fails).
set_tests_properties(cli_curcumaopt_02_gfn2_single_point PROPERTIES DISABLED TRUE)
add_cli_test(curcumaopt 03_invalid_method)
add_cli_test(curcumaopt 04_lbfgs_params)
add_cli_test(curcumaopt 05_alias_singlepoint)
add_cli_test(curcumaopt 06_opth_only)
add_cli_test(curcumaopt 07_opt_multixyz)
set_tests_properties(cli_curcumaopt_07_opt_multixyz PROPERTIES TIMEOUT 300 LABELS "curcumaopt;gfnff;multixyz")
add_cli_test(curcumaopt 08_not_converged_report)

# =============================================================================
# GFN-FF Tests (2 scenarios)
# =============================================================================

add_cli_test(gfnff 01_complex_gfnff_singlepoint)
add_cli_test(gfnff 02_caffeine_gfnff_energy_components)
# Claude Generated (Sep 18, 2026): rev-gfnff stage 3a falsifiers (docs/REV_GFNFF_STAGE3A.md).
# 03 is a two-armed falsifier for the valence share, 04 pins the well-form default AND asserts
# that the two new forms are actually reachable.
add_cli_test(gfnff 03_rev_adduct_falsifier)
set_tests_properties(cli_gfnff_03_rev_adduct_falsifier PROPERTIES TIMEOUT 600 LABELS "gfnff;react;rev")
add_cli_test(gfnff 04_rev_well_form)
set_tests_properties(cli_gfnff_04_rev_well_form PROPERTIES TIMEOUT 300 LABELS "gfnff;react;rev")
# Claude Generated (Sep 24, 2026; ported to master Sep 27, 2026): chemistry-aware, continuous
# fragment-charge placement (-gfnff.frag_charge_model ensemble, Known Issue #34/#31,
# docs/FRAG_CHARGE_MODEL.md, test_cases/revgfnff/_log/FRAG_CHARGE_STATUS.md).
add_cli_test(gfnff 05_frag_charge_ensemble)
set_tests_properties(cli_gfnff_05_frag_charge_ensemble PROPERTIES TIMEOUT 900 LABELS "gfnff;frag_charge")
# Claude Generated (Sep 24, 2026): energy-only calls on a reused calculator must use their own CN
# (test_cases/revgfnff/_log/STALE_CN_STATUS.md). Fails 4/4 checks on the pre-fix binary.
add_cli_test(gfnff 06_stale_cn_energy_only)
set_tests_properties(cli_gfnff_06_stale_cn_energy_only PROPERTIES TIMEOUT 300 LABELS "gfnff;stale_cn")
# Claude Generated (Sep 29, 2026): the rev-gfnff pair-validity gate (-gfnff.rev_pair_validity,
# FABLE_BOND_STATE_2.md sec 2.1-rev, test_cases/revgfnff/_log/PAIR_VALIDITY_IMPL_STATUS.md).
add_cli_test(gfnff 07_pair_validity_gate)
set_tests_properties(cli_gfnff_07_pair_validity_gate PROPERTIES TIMEOUT 300 LABELS "gfnff;react;rev;pair_validity")
# Claude Generated (Sep 29, 2026): rev-gfnff Q5, the hydrogen-perception rule set H1/H2/R1/P1
# (-gfnff.rev_h_scope, FABLE_BOND_STATE_2.md sec 7/7.6, test_cases/revgfnff/_log/H_SCOPE_IMPL_STATUS.md).
add_cli_test(gfnff 08_h_scope)
set_tests_properties(cli_gfnff_08_h_scope PROPERTIES TIMEOUT 300 LABELS "gfnff;react;rev;h_scope")
# Claude Generated (Nov 18, 2026): revgfnff prototype K2 (rev_share_halogen_donor + rev_over_exclude_halogen_pairs,
# opt-in) on H3N...BrF of HAL59: off bitwise, on lowers the complex energy, plain gfnff unaffected.
add_cli_test(gfnff 11_rev_halogen_donor)
set_tests_properties(cli_gfnff_11_rev_halogen_donor PROPERTIES TIMEOUT 300 LABELS "gfnff;rev")
# Claude Generated (Nov 18, 2026): revgfnff proton-transfer prototypes P1-P3 (rev_share_h_first, rev_share_halonium_rule,
# rev_x_bridge_share, opt-in) on the (HF)3 TS of PX13 and the F-H-F bridged cation of PArel: off bitwise, on lowers the
# energies, FD gate, plain gfnff unaffected.
add_cli_test(gfnff 14_rev_proton_transfer)
set_tests_properties(cli_gfnff_14_rev_proton_transfer PROPERTIES TIMEOUT 600 LABELS "gfnff;rev")
# Claude Generated (Nov 18, 2026): rev_well_form sigmapi, G0 third bond-well design (docs/REV_GFNFF_STAGE3A.md 2.8)
add_cli_test(gfnff 12_rev_well_sigmapi)
set_tests_properties(cli_gfnff_12_rev_well_sigmapi PROPERTIES TIMEOUT 300 LABELS "gfnff;rev")
# Claude Generated (Nov 18, 2026): external atomic charges (-gfnff.charge_source file, docs/EXTERNAL_CHARGES.md):
# identity with the dumped EEQ charges, Coulomb-only effect of scope phase2, FD gate, error messages.
add_cli_test(gfnff 12_external_charges)
set_tests_properties(cli_gfnff_12_external_charges PROPERTIES TIMEOUT 600 LABELS "gfnff;charges")
# Claude Generated (Nov 18, 2026): rev_well_form strength, G0 fourth bond-well design (docs/REV_GFNFF_STAGE3A.md 2.9)
add_cli_test(gfnff 13_rev_well_strength)
set_tests_properties(cli_gfnff_13_rev_well_strength PROPERTIES TIMEOUT 300 LABELS "gfnff;rev")
# Claude Generated (Nov 18, 2026): ionic-resonance depth and bridge-ring rule of the strength well (STAGE3A 2.10)
add_cli_test(gfnff 14_rev_well_ionic_ring)
set_tests_properties(cli_gfnff_14_rev_well_ionic_ring PROPERTIES TIMEOUT 600 LABELS "gfnff;rev")
# Claude Generated (Nov 18, 2026): transition-metal ligand depth prototype rev_tm_x_depth / rev_tm_l_depth (STAGE3A 2.11)
add_cli_test(gfnff 15_rev_tm_ligand_depth)
set_tests_properties(cli_gfnff_15_rev_tm_ligand_depth PROPERTIES TIMEOUT 600 LABELS "gfnff;rev")
# Claude Generated (Nov 19, 2026): hb_qassist bounds as two independent opt-in switches (hb_qassist_bounded = saturation
# below r_sat, hb_qassist_kcap = K cap) on F-...H2O of AHB21: off bitwise, each alone changes E, FD gate with both active.
add_cli_test(gfnff 16_rev_hbq_bounds)
set_tests_properties(cli_gfnff_16_rev_hbq_bounds PROPERTIES TIMEOUT 300 LABELS "gfnff;rev")
# Claude Generated (Nov 21, 2026): charge-state reference rev_charge_state_ref on F-...H2O of AHB21: off bitwise, static
# shift = c[-,F], gfnff ignores it, react proton window: offset between c[-,O] and c[-,F], FD gate of the assembled surface.
add_cli_test(gfnff 17_rev_charge_state_ref)
set_tests_properties(cli_gfnff_17_rev_charge_state_ref PROPERTIES TIMEOUT 300 LABELS "gfnff;rev")
# Claude Generated (Nov 24, 2026): react_frag_max_variants never releases an in-use variant (bitwise -sp/-md),
# react_frag_variant_limit stops the run with an error (docs/REV_GFNFF_REACT_FRAG_ENSEMBLE.md "Memory").
add_cli_test(gfnff 18_react_frag_variant_cap)
set_tests_properties(cli_gfnff_18_react_frag_variant_cap PROPERTIES TIMEOUT 300 LABELS "gfnff;rev")
# Claude Generated (Dec 1, 2026; Dec 6, 2026: b2): revgfnff preset rev_preset b2 (default since Dec 6) / b1s / b0: default ==
# b0 + explicit B1s flags + pi 0.555 + ring4 0.074, b1s == b0 + B1s flags, explicit flag wins, gfnff ignores it, unknown
# name refused (docs/REV_GFNFF_RULES_OVERVIEW.md). The directory keeps its Dec 1 name.
add_cli_test(gfnff 19_rev_preset_b1s)
set_tests_properties(cli_gfnff_19_rev_preset_b1s PROPERTIES TIMEOUT 300 LABELS "gfnff;rev")
# eeq_phase2_reg (Dec 4, 2026): Phase-2 EEQ short-contact regularisation, switch on/off, FD gate at an H...H pole
add_cli_test(gfnff 20_eeq_phase2_reg)
set_tests_properties(cli_gfnff_20_eeq_phase2_reg PROPERTIES TIMEOUT 300 LABELS "gfnff;rev")
# Claude Generated (Dec 5, 2026, RWP-Q Q2b stage 1): rev_vb_diabat valence-bond diabats on Cl-CH3-Cl TS and F-...CH3Cl:
# off bitwise, A/B symmetric at the TS, physical state lower in the complex, react refused, FD gate of diabat A.
add_cli_test(gfnff 21_rev_vb_diabat)
set_tests_properties(cli_gfnff_21_rev_vb_diabat PROPERTIES TIMEOUT 300 LABELS "gfnff;rev")
add_cli_test(gfnff 22_rev_vb_evb)
set_tests_properties(cli_gfnff_22_rev_vb_evb PROPERTIES TIMEOUT 300 LABELS "gfnff;rev")
add_cli_test(gfnff 23_react_proton_window_cross)
set_tests_properties(cli_gfnff_23_react_proton_window_cross PROPERTIES TIMEOUT 300 LABELS "gfnff;rev")
add_cli_test(gfnff 24_rev_well_ionic_xh)
set_tests_properties(cli_gfnff_24_rev_well_ionic_xh PROPERTIES TIMEOUT 300 LABELS "gfnff;rev")
add_cli_test(gfnff 25_react_undo_energy_consistent)
set_tests_properties(cli_gfnff_25_react_undo_energy_consistent PROPERTIES TIMEOUT 600 LABELS "gfnff;rev")
# Claude Generated (Dec 10, 2026, F1.12 correction): param_json chi/gam/cnf overrides reach the Phase-2 energy
add_cli_test(gfnff 26_param_override_eeq_energy)
set_tests_properties(cli_gfnff_26_param_override_eeq_energy PROPERTIES TIMEOUT 600 LABELS "gfnff;rev")
# Claude Generated (Dec 14, 2026, F1.20): rev_anion_hyb_protonated, off bitwise, neutral/site-less anion bitwise, rule fires, FD gate
add_cli_test(gfnff 27_rev_anion_hyb_protonated)
set_tests_properties(cli_gfnff_27_rev_anion_hyb_protonated PROPERTIES TIMEOUT 600 LABELS "gfnff;rev")
# Claude Generated (Dec 14, 2026, F1.22): rev_anion_hyb_protonated by fragment charge: lone anion = F1.20, ion pairs, zwitterion, two-site anion, FD gate
add_cli_test(gfnff 28_rev_anion_hyb_fragment_charge)
set_tests_properties(cli_gfnff_28_rev_anion_hyb_fragment_charge PROPERTIES TIMEOUT 600 LABELS "gfnff;rev")
# Claude Generated (Dec 15, 2026, F1.23): rev_anion_hyb_elements / rev_anion_hyb_co_fix (V1): defaults bitwise, element filter, CO-rule one step, FD gate
add_cli_test(gfnff 29_rev_anion_hyb_v1)
set_tests_properties(cli_gfnff_29_rev_anion_hyb_v1 PROPERTIES TIMEOUT 600 LABELS "gfnff;rev")
# Claude Generated (Dec 16, 2026, RWP8 Q10): react_corner_consistent: off bitwise, no well copy and current HB lists in the returned corner, FD gates
add_cli_test(gfnff 30_react_corner_consistent)
set_tests_properties(cli_gfnff_30_react_corner_consistent PROPERTIES TIMEOUT 900 LABELS "gfnff;rev")
add_cli_test(gfnff 31_react_contact_window_pair)
set_tests_properties(cli_gfnff_31_react_contact_window_pair PROPERTIES TIMEOUT 600 LABELS "gfnff;rev")
# Claude Generated (Dec 19, 2026, RWP8 Q12b): react_contact_window_pair_skip: '' = absent, skip F-H = off on F/O/H, Cl path unchanged, errors
add_cli_test(gfnff 32_react_contact_window_pair_skip)
set_tests_properties(cli_gfnff_32_react_contact_window_pair_skip PROPERTIES TIMEOUT 600 LABELS "gfnff;rev")
# Claude Generated (Dec 19, 2026, RWP-Q Q13): react_frag_variant_jump_current: static and react MD bitwise, only idle-variant dE_jump -> nan
add_cli_test(gfnff 33_react_frag_variant_jump_current)
set_tests_properties(cli_gfnff_33_react_frag_variant_jump_current PROPERTIES TIMEOUT 1200 LABELS "gfnff;rev")
# Claude Generated (Dec 2026, RWP-Q Q14): react_frag_heavy_split_blend, blended base fragmentation at a heavy-atom bond
add_cli_test(gfnff 34_react_frag_heavy_split_blend)
set_tests_properties(cli_gfnff_34_react_frag_heavy_split_blend PROPERTIES TIMEOUT 900 LABELS "gfnff;rev")
add_cli_test(gfnff 35_rev_anion_hyb_bond_keep)
set_tests_properties(cli_gfnff_35_rev_anion_hyb_bond_keep PROPERTIES TIMEOUT 600 LABELS "gfnff;rev")
add_cli_test(gfnff 36_rev_well_tail_match_anion_bond_factor)
set_tests_properties(cli_gfnff_36_rev_well_tail_match_anion_bond_factor PROPERTIES TIMEOUT 600 LABELS "gfnff;rev")
# Claude Generated (Dec 2026, RWP-Q Q17): rev_well_tail_match_skip_h, the tail match without bonds to hydrogen
add_cli_test(gfnff 37_rev_well_tail_match_skip_h)
set_tests_properties(cli_gfnff_37_rev_well_tail_match_skip_h PROPERTIES TIMEOUT 600 LABELS "gfnff;rev")
add_cli_test(gfnff 38_rev_share_onium_counterion)
set_tests_properties(cli_gfnff_38_rev_share_onium_counterion PROPERTIES TIMEOUT 600 LABELS "gfnff;rev")
# Claude Generated (Dec 22, 2026, RWP-Q Q55): -gfnff.frag_charge_counterion, isolated halogen / alkali atoms as closed-shell
# ions in the ensemble placement (docs/REV_GFNFF_Q55_COUNTERION_PLACEMENT_2026-12-22.md).
add_cli_test(gfnff 39_frag_charge_counterion)
set_tests_properties(cli_gfnff_39_frag_charge_counterion PROPERTIES TIMEOUT 600 LABELS "gfnff;frag_charge")
# Claude Generated (Nov 18, 2026): charges_fragment_project eeq (docs/EXTERNAL_CHARGES.md): neutral two-fragment TS
# above the EEQ energy, Coulomb-only change for a charged complex, identity with the dumped EEQ charges, errors.
add_cli_test(gfnff 13_external_charges_projection)
set_tests_properties(cli_gfnff_13_external_charges_projection PROPERTIES TIMEOUT 600 LABELS "gfnff;charges")
# Claude Generated (Nov 18, 2026): external charges for UFF/QMDFF (shared charge_source block, Coulomb term over the
# vdW pair list) and the setNCI pair-list fix for negative charges (docs/EXTERNAL_CHARGES.md "QMDFF/UFF").
add_cli_test(forcefield 01_external_charges)
set_tests_properties(cli_forcefield_01_external_charges PROPERTIES TIMEOUT 600 LABELS "uff;qmdff;forcefield;charges")
# Claude Generated (Oct 2026): the ensemble with hundreds of fragments - bounded memory (no full enumeration of the
# charge distributions), index-free carrier, equality with the former enumeration, variant memory budget.
add_cli_test(gfnff 08_frag_charge_many_fragments)
set_tests_properties(cli_gfnff_08_frag_charge_many_fragments PROPERTIES TIMEOUT 600 LABELS "gfnff;frag_charge")

# Claude Generated (Nov 2026): one GFN-FF metal table, Sn/Pb/Bi small-CN rule (Zn, Cd, Ga, Sn, Pb, Bi systems vs xtb 6.7.1).
add_cli_test(gfnff 11_metal_type)
set_tests_properties(cli_gfnff_11_metal_type PROPERTIES TIMEOUT 120 LABELS "gfnff")

# Claude Generated (Oct 2026): EEQ solver control (auto thresholds, explicit names, alias, typo, GPU gap).
add_cli_test(gfnff 06_eeq_solver_control)
set_tests_properties(cli_gfnff_06_eeq_solver_control PROPERTIES TIMEOUT 900 RESOURCE_LOCK "gpu" LABELS "gfnff;eeq")
# Claude Generated (Oct 2026): local-inverse preconditioner of the projected PCG (eeq_ppcg_precond localinv).
add_cli_test(gfnff 07_eeq_localinv)
set_tests_properties(cli_gfnff_07_eeq_localinv PROPERTIES TIMEOUT 900 RESOURCE_LOCK "gpu" LABELS "gfnff;eeq")
# Claude Generated (Oct 2026): the GPU GFN-FF wrapper reads the EEQ flags under every spelling (skip_phase2 found Oct 26).
add_cli_test(gfnff 10_gpu_eeq_scope_flags)
set_tests_properties(cli_gfnff_10_gpu_eeq_scope_flags PROPERTIES TIMEOUT 300 RESOURCE_LOCK "gpu" LABELS "gfnff;eeq;gpu" SKIP_RETURN_CODE 77)
# Claude Generated (Oct 2026): exact far-field shortcut of the CPU Coulomb term and EEQ matrix (-gfnff.farfield_shortcut), bit-identity.
add_cli_test(gfnff 09_farfield_shortcut)
set_tests_properties(cli_gfnff_09_farfield_shortcut PROPERTIES TIMEOUT 900 LABELS "gfnff;eeq")

# =============================================================================
# GPU GFN-FF Tests — only registered when USE_CUDA=ON
# =============================================================================

if(USE_CUDA)
    add_cli_test(gfnff_gpu 01_gfnff_gpu_singlepoint)
    set_tests_properties(cli_gfnff_gpu_01_gfnff_gpu_singlepoint
        PROPERTIES TIMEOUT 120 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;cli")
    # Claude Generated (Nov 2026): revgfnff host/device hybrid against the CPU revgfnff (docs/REV_GFNFF_GPU.md).
    add_cli_test(gfnff_gpu 06_revgfnff_gpu_hybrid)
    set_tests_properties(cli_gfnff_gpu_06_revgfnff_gpu_hybrid
        PROPERTIES TIMEOUT 300 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;cli;rev")
    # Claude Generated (Nov 15, 2026): the same hybrid with a periodic cell inside the S2 periodic hybrid (gpu_periodic).
    add_cli_test(gfnff_gpu 07_revgfnff_gpu_cell)
    set_tests_properties(cli_gfnff_gpu_07_revgfnff_gpu_cell
        PROPERTIES TIMEOUT 300 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;cli;rev;pbc")
    # Claude Generated (Nov 17, 2026, M2): device E_over of the hybrid (plain and partner-weighted) on a compressed geometry.
    add_cli_test(gfnff_gpu 08_revgfnff_gpu_over)
    set_tests_properties(cli_gfnff_gpu_08_revgfnff_gpu_over
        PROPERTIES TIMEOUT 300 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;cli;rev")
    # Claude Generated (Nov 17, 2026, M4): hb_coop_term and hb_qassist on the device (rev_gpu_hb) against the CPU.
    add_cli_test(gfnff_gpu 08_revgfnff_gpu_hb_terms)
    set_tests_properties(cli_gfnff_gpu_08_revgfnff_gpu_hb_terms
        PROPERTIES TIMEOUT 300 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;cli;rev;gfnff")
    # Claude Generated (Nov 29, 2026): coulomb_14_oo_scale, rev_frag_soft_charge, rev_charge_state_ref in the hybrid vs CPU.
    add_cli_test(gfnff_gpu 09_revgfnff_gpu_charge_terms)
    set_tests_properties(cli_gfnff_gpu_09_revgfnff_gpu_charge_terms
        PROPERTIES TIMEOUT 300 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;cli;rev")

    # Claude Generated (Nov 2026): frag_charge_model ensemble with one variant runs on the device (H3O+(H2O)2), two
    # variants take the counted fallback (Cl2-), -gpu_strict exits 3 there, gpu_frag_charge_placement false = old fallback.
    add_cli_test(gfnff_gpu 06_cuda_frag_charge_placement)
    set_tests_properties(cli_gfnff_gpu_06_cuda_frag_charge_placement
        PROPERTIES TIMEOUT 300 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;gfnff;cli")
endif()

# ROCm GFN-FF — only when USE_ROCM=ON. Self-skips at runtime if no HIP device.
if(USE_ROCM)
    add_cli_test(gfnff_gpu 02_rocm_singlepoint)
    set_tests_properties(cli_gfnff_gpu_02_rocm_singlepoint
        PROPERTIES TIMEOUT 120 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;rocm;cli")
    # Claude Generated (Oct 2026): ROCm against CPU single point of a Mn complex (D4 Gaussian weights on the device).
    add_cli_test(gfnff_gpu 04_rocm_metal_dispersion)
    set_tests_properties(cli_gfnff_gpu_04_rocm_metal_dispersion
        PROPERTIES TIMEOUT 120 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;rocm;cli")
    # Claude Generated (Oct 2026): charged multi-fragment system, GPU request falls back to the CPU method (frag_charge_model ensemble).
    add_cli_test(gfnff_gpu 05_rocm_charged_fragments)
    set_tests_properties(cli_gfnff_gpu_05_rocm_charged_fragments
        PROPERTIES TIMEOUT 120 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;rocm;cli")
endif()

# Claude Generated (Oct 26, 2026): -gpu auto was removed (operator decision); it warns, counts a GPU fallback and runs on the CPU.
# Needs no GPU, so it is registered in every build.
add_test(NAME cli_gpu_auto_removed
         COMMAND $<TARGET_FILE:curcuma> -sp ${CMAKE_SOURCE_DIR}/test_cases/structures/medium/caffeine.xyz
                 -method gfnff -gpu auto -no_bmt -verbosity 1
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(cli_gpu_auto_removed PROPERTIES TIMEOUT 120 LABELS "gpu;cli"
                     PASS_REGULAR_EXPRESSION "-gpu auto was removed")

# =============================================================================
# Vulkan native-xTB nuclear gradient (V-AP1) — only when USE_VULKAN=ON.
# Self-skips at runtime if no FP64 Vulkan device is present.
# =============================================================================
if(USE_VULKAN)
    add_cli_test(gpu_gradient 01_vulkan_gfn1_gradient)
    set_tests_properties(cli_gpu_gradient_01_vulkan_gfn1_gradient
        PROPERTIES TIMEOUT 120 RESOURCE_LOCK "gpu" LABELS "gpu_gradient;gpu;vulkan;cli")
    # X-AP4: GFN2 D4 EEQ charge-response gradient on the device (q-response).
    add_cli_test(gpu_gradient 02_vulkan_gfn2_qresponse)
    set_tests_properties(cli_gpu_gradient_02_vulkan_gfn2_qresponse
        PROPERTIES TIMEOUT 120 RESOURCE_LOCK "gpu" LABELS "gpu_gradient;gpu;vulkan;cli")
    # V-AP2: GFN2 AO multipole integrals on the device.
    add_cli_test(gpu_multipole 01_vulkan_gfn2_multipole)
    set_tests_properties(cli_gpu_multipole_01_vulkan_gfn2_multipole
        PROPERTIES TIMEOUT 120 RESOURCE_LOCK "gpu" LABELS "gpu_multipole;gpu;vulkan;cli")
endif()

# =============================================================================
# RMSD Tests (6 scenarios)
# =============================================================================

add_cli_test(rmsd 01_default_rmsd)
add_cli_test(rmsd 02_no_reorder)
add_cli_test(rmsd 03_invalid_method)
add_cli_test(rmsd 04_template_elements)
add_cli_test(rmsd 05_fragment_rmsd)
add_cli_test(rmsd 06_alias_reorder)

# =============================================================================
# ConfScan Tests (7 scenarios)
# =============================================================================

add_cli_test(confscan 01_default_scan)
add_cli_test(confscan 02_get_rmsd)
add_cli_test(confscan 03_invalid_rmsd_method)
add_cli_test(confscan 04_slx_logic)
add_cli_test(confscan 05_hybrid_rmsd_elements)
add_cli_test(confscan 06_heavy_only)
add_cli_test(confscan 07_restart_scan)

# Claude Generated (June 2026): ConfScan scenarios run a real multi-pass scan over 44
# conformers (04 runs three reorder passes; 07 runs the scan twice). The 120 s macro
# default is tight on a loaded machine - give them headroom so a busy host doesn't cause
# spurious timeouts.
set_tests_properties(
    cli_confscan_01_default_scan
    cli_confscan_02_get_rmsd
    cli_confscan_03_invalid_rmsd_method
    cli_confscan_04_slx_logic
    cli_confscan_05_hybrid_rmsd_elements
    cli_confscan_06_heavy_only
    cli_confscan_07_restart_scan
    PROPERTIES TIMEOUT 300)

# =============================================================================
# SimpleMD Tests (7 scenarios)
# =============================================================================

add_cli_test(simplemd 01_nve_short_run)
add_cli_test(simplemd 02_nvt_berendsen)
add_cli_test(simplemd 03_invalid_thermostat)
add_cli_test(simplemd 04_rattle_all)
add_cli_test(simplemd 05_spheric_wall)
add_cli_test(simplemd 06_alias_temperature)
add_cli_test(simplemd 07_restart_simulation)
add_cli_test(simplemd 08_cg_spheres)
add_cli_test(simplemd 08_gfnff_acetic_acid_dimer_md)
add_cli_test(simplemd 09_xtbgfnff_acetic_acid_dimer_md)
add_cli_test(simplemd 10_gfnff_polymer_md)
set_tests_properties(cli_simplemd_10_gfnff_polymer_md PROPERTIES TIMEOUT 3600 LABELS "simplemd;gfnff;large_system;performance")
add_cli_test(simplemd 11_diagnostics_dump)
set_tests_properties(cli_simplemd_11_diagnostics_dump PROPERTIES TIMEOUT 180 LABELS "simplemd;gfnff;diagnostics")
add_cli_test(simplemd 12_eeq_cutoff_auto)
add_cli_test(simplemd 13_gfnff_react_noevent)
add_cli_test(simplemd 14_gfnff_react_h_recombination)
set_tests_properties(cli_simplemd_13_gfnff_react_noevent PROPERTIES TIMEOUT 300 LABELS "simplemd;gfnff;react")
set_tests_properties(cli_simplemd_14_gfnff_react_h_recombination PROPERTIES TIMEOUT 300 LABELS "simplemd;gfnff;react")
add_cli_test(simplemd 15_gfnff_react_water_noevent)
set_tests_properties(cli_simplemd_15_gfnff_react_water_noevent PROPERTIES TIMEOUT 300 LABELS "simplemd;gfnff;react")
set_tests_properties(cli_simplemd_12_eeq_cutoff_auto PROPERTIES TIMEOUT 180 LABELS "simplemd;gfnff;eeq_cutoff")
# Claude Generated (Sep 2026): reactive revgfnff (rev-gfnff stage 1b) regression tests
# (docs/REV_GFNFF_STAGE1.md). Systems shared with scripts/revgfnff_jump_stats.py
# (test_cases/revgfnff/systems/).
add_cli_test(simplemd 16_gfnff_rev_h2_smooth)
set_tests_properties(cli_simplemd_16_gfnff_rev_h2_smooth PROPERTIES TIMEOUT 600 LABELS "simplemd;gfnff;react;rev")
add_cli_test(simplemd 17_gfnff_rev_n2h2_norefractory)
set_tests_properties(cli_simplemd_17_gfnff_rev_n2h2_norefractory PROPERTIES TIMEOUT 600 LABELS "simplemd;gfnff;react;rev")
add_cli_test(simplemd 18_gfnff_rev_nve_vs_gfnff)
set_tests_properties(cli_simplemd_18_gfnff_rev_nve_vs_gfnff PROPERTIES TIMEOUT 600 LABELS "simplemd;gfnff;react;rev")
add_cli_test(simplemd 19_gfnff_rev_form_refuses_hbond)
set_tests_properties(cli_simplemd_19_gfnff_rev_form_refuses_hbond PROPERTIES TIMEOUT 300 LABELS "simplemd;gfnff;react;rev")
# Claude Generated (Sep 18, 2026): rev-gfnff stage 3a(ii) - the hydrogen valence budget
# (docs/REV_GFNFF_STAGE3A.md). Two-armed; the -gfnff.rev_budget_fix_h false control must fail.
add_cli_test(simplemd 20_gfnff_rev_h_budget)
set_tests_properties(cli_simplemd_20_gfnff_rev_h_budget PROPERTIES TIMEOUT 600 LABELS "simplemd;gfnff;react;rev")
# Claude Generated (Oct 18, 2026): revgfnff time-step cap, react only and temperature dependent (option B,
# docs/REV_GFNFF_STAGE1.md); checks the effective step from the MD table.
add_cli_test(simplemd 21_gfnff_rev_dt_cap)
set_tests_properties(cli_simplemd_21_gfnff_rev_dt_cap PROPERTIES TIMEOUT 300 LABELS "simplemd;gfnff;react;rev")
# Claude Generated (Oct 23, 2026): opt-in free-valence gate of the 1,3 formation (-gfnff.rev_bo13_valence, task 5j-b,
# docs/REV_GFNFF_STAGE3A.md): caffeine stops rattling, trimethylene still closes C1-C3, switch-off control rattles.
add_cli_test(simplemd 22_gfnff_rev_bo13_valence)
set_tests_properties(cli_simplemd_22_gfnff_rev_bo13_valence PROPERTIES TIMEOUT 300 LABELS "simplemd;gfnff;react;rev")
# Claude Generated (Nov 19, 2026): react MD refuses a topology outside the domain of the GFN-FF parameter formulas
# (Phase-1 charge q < -1/qrepscal made the repulsion exponent NaN; docs/REV_GFNFF_REACT_NAN_2026-11-19.md)
add_cli_test(simplemd 23_gfnff_rev_react_nan)
set_tests_properties(cli_simplemd_23_gfnff_rev_react_nan PROPERTIES TIMEOUT 120 LABELS "simplemd;gfnff;react;rev")
add_cli_test(simplemd 24_gfnff_rev_linear_guard)
set_tests_properties(cli_simplemd_24_gfnff_rev_linear_guard PROPERTIES TIMEOUT 120 LABELS "simplemd;gfnff;react;rev")
# Claude Generated (Nov 19, 2026): removing a dropped fading well erases only its copy (no re-parametrisation of the
# neighbours at the current geometry; docs/REV_GFNFF_FADING_REMOVAL_2026-11-19.md)
add_cli_test(simplemd 25_gfnff_rev_fading_remove)
set_tests_properties(cli_simplemd_25_gfnff_rev_fading_remove PROPERTIES TIMEOUT 120 LABELS "simplemd;gfnff;react;rev")
# Claude Generated (Nov 20, 2026): the revgfnff preset turns rev_fading_remove_in_place (react mode) on by default; an explicit false wins
add_cli_test(simplemd 26_gfnff_rev_react_defaults)
set_tests_properties(cli_simplemd_26_gfnff_rev_react_defaults PROPERTIES TIMEOUT 120 LABELS "simplemd;gfnff;react;rev")
add_cli_test(simplemd 15_csv_output)
set_tests_properties(cli_simplemd_15_csv_output PROPERTIES TIMEOUT 120 LABELS "simplemd;uff;csv")

# Claude Generated (Jul 2026): RMSD-MTD strided-scheme regression tests (docs/RMSD_MTD_TEXTBOOK.md 6)
add_cli_test(simplemd 13_rmsd_mtd_legacy_ab)
set_tests_properties(cli_simplemd_13_rmsd_mtd_legacy_ab PROPERTIES TIMEOUT 300 LABELS "simplemd;gfnff;rmsd_mtd")
add_cli_test(simplemd 14_rmsd_mtd_coverage)
set_tests_properties(cli_simplemd_14_rmsd_mtd_coverage PROPERTIES TIMEOUT 200 LABELS "simplemd;gfnff;rmsd_mtd")
# Claude Generated (Jul 2026): RATTLE must not freeze inter-fragment motion (bias-under-constraints)
add_cli_test(simplemd 15_rattle_mtd_fragments)
set_tests_properties(cli_simplemd_15_rattle_mtd_fragments PROPERTIES TIMEOUT 250 LABELS "simplemd;gfnff;rmsd_mtd;rattle")

# =============================================================================
# ConfGen Tests (Claude Generated, Jul 2026): torsion/energy-decomposition ensemble analysis
# =============================================================================
add_cli_test(confgen 01_matched_pairs)
set_tests_properties(cli_confgen_01_matched_pairs PROPERTIES TIMEOUT 250 LABELS "confgen;gfnff;conformer")
add_cli_test(confgen 02_generate)
set_tests_properties(cli_confgen_02_generate PROPERTIES TIMEOUT 300 LABELS "confgen;gfnff;conformer")

# =============================================================================
# ConfSearch Tests (Claude Generated, Jul 2026)
# =============================================================================
add_cli_test(confsearch 01_gfnff_smoke)
set_tests_properties(cli_confsearch_01_gfnff_smoke PROPERTIES TIMEOUT 400 LABELS "confsearch;gfnff;rmsd_mtd")
add_cli_test(confsearch 02_confgen_phase)
set_tests_properties(cli_confsearch_02_confgen_phase PROPERTIES TIMEOUT 400 LABELS "confsearch;gfnff;confgen")
add_cli_test(confsearch 03_two_stage_phase3b)
set_tests_properties(cli_confsearch_03_two_stage_phase3b PROPERTIES TIMEOUT 400 LABELS "confsearch;gfnff;qmdff;dual_method")
add_cli_test(confsearch 04_relax_pes_opt)
set_tests_properties(cli_confsearch_04_relax_pes_opt PROPERTIES TIMEOUT 400 LABELS "confsearch;gfnff;qmdff;dual_method")
add_cli_test(confsearch 05_seed_cold_bias)
set_tests_properties(cli_confsearch_05_seed_cold_bias PROPERTIES TIMEOUT 600 LABELS "confsearch;gfnff;seeding")

# =============================================================================
# NEB-MD Tests
# =============================================================================

add_cli_test(nebmd 01_gfnff_ethane)
add_cli_test(nebmd 02_neb_optimize)
set_tests_properties(cli_nebmd_01_gfnff_ethane cli_nebmd_02_neb_optimize
    PROPERTIES TIMEOUT 300 LABELS "nebmd;gfnff")
# Claude Generated 2026: scheme 'string' (finite-temperature string, stage 1)
add_cli_test(nebmd 03_string_ethane)
set_tests_properties(cli_nebmd_03_string_ethane PROPERTIES TIMEOUT 300 LABELS "nebmd;gfnff")
# Claude Generated 2026: two-stage pipeline string -> path-CV mean force
add_cli_test(nebmd 04_pipeline_ethane)
set_tests_properties(cli_nebmd_04_pipeline_ethane PROPERTIES TIMEOUT 300 LABELS "nebmd;gfnff")
# Claude Generated 2026: cv_histogram (reference G_ref(s) from a trajectory, synthetic input)
add_cli_test(nebmd 05_cv_histogram)
set_tests_properties(cli_nebmd_05_cv_histogram PROPERTIES TIMEOUT 120 LABELS "nebmd;gfnff")
# Claude Generated 2026: path CV decoupled from the windows (cv_frames) and extended beyond the
# path ends (cv_extend); basin-referenced barrier
add_cli_test(nebmd 06_extended_cv)
set_tests_properties(cli_nebmd_06_extended_cv PROPERTIES TIMEOUT 300 LABELS "nebmd;gfnff")
# Claude Generated 2026: string stage aborts on a dead image (string_abort_on_dead), pipeline
# does not start stage 2
add_cli_test(nebmd 07_string_dead_abort)
set_tests_properties(cli_nebmd_07_string_dead_abort PROPERTIES TIMEOUT 60 LABELS "nebmd;gfnff")
# Claude Generated 2026: fe.csv split of the constrained mean force (gradE + metric + wall = dGds)
add_cli_test(nebmd 08_fe_split)
set_tests_properties(cli_nebmd_08_fe_split PROPERTIES TIMEOUT 300 LABELS "nebmd;gfnff")

# =============================================================================
# CG (Coarse Graining) Tests — disabled: -vtf command not implemented in main.cpp
# =============================================================================

# add_cli_test(cg 01_single_point)

# =============================================================================
# Analysis Tests (2 scenarios)
# =============================================================================

add_cli_test(analysis 01_parallel_equivalence)
# 100 Frames × Scattering braucht länger als Standard-30s
set_tests_properties(cli_analysis_01_parallel_equivalence PROPERTIES TIMEOUT 120)
add_cli_test(analysis 02_scattering_options)

# =============================================================================
# CLI Routing Tests — Claude Generated 2026
# Validates ParameterRegistry-driven flat-flag routing and JSON round-trip
# =============================================================================

add_cli_test(routing 01_flat_param_routing)
add_cli_test(routing 02_roundtrip_replay)
add_cli_test(routing 03_confsearch_param_routing)   # ConfSearch registry migration guard

add_cli_test(routing 04_numeric_bool_flags)          # -write_trajectory 0|1 and other numeric Bool flags (Nov 2026)
add_cli_test(routing 05_unknown_key_warning)         # unknown flags are reported, known ones are not (Nov 2026)
# Claude Generated (Dec 2026): SCF state file of native GFN2 and native QM, docs/WAVEFUNCTION_IO.md
add_cli_test(wavefunction 01_scf_state_file)
if(USE_CUDA)   # device SCF loop of the native QM; skips (exit 77) without a device
    add_cli_test(wavefunction 02_scf_state_file_gpu)
    set_tests_properties(cli_wavefunction_02_scf_state_file_gpu PROPERTIES TIMEOUT 600 RESOURCE_LOCK "gpu" LABELS "gpu;qm_gpu" SKIP_RETURN_CODE 77)
endif()
add_cli_test(routing 06_annotation_warning)           # enum/min/max violations are reported (Nov 2026)
add_cli_test(routing 04_qm_scf_routing)             # shared scf / qm flags for native hf, hf-3c (Oct 2026)
add_cli_test(routing 05_method_help)                # -help <method>, -help methods, unread-parameter warning (Oct 31 2026)
# Claude Generated (Oct 31 2026): every MethodFactory name and every registered parameter of a method module is declared
# in the method catalog (src/core/energy_calculators/method_catalog.cpp, docs/METHODS_OVERVIEW.md).
add_test(NAME method_catalog_consistency COMMAND $<TARGET_FILE:curcuma> -check_method_catalog
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(method_catalog_consistency PROPERTIES TIMEOUT 60 LABELS "cli;routing")
# The knob x method table in docs/METHODS_OVERVIEW.md must be the output of the code table (no second copy that drifts).
add_test(NAME method_catalog_knob_table
         COMMAND bash -c "diff <($<TARGET_FILE:curcuma> -check_method_catalog knobs | grep '^|') <(sed -n '/knob-table-begin/,/knob-table-end/p' '${CMAKE_SOURCE_DIR}/docs/METHODS_OVERVIEW.md' | grep '^|')"
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(method_catalog_knob_table PROPERTIES TIMEOUT 60 LABELS "cli;routing")

# =============================================================================
# Error Handling Tests (6 scenarios) - Phase 1-2 Implementation
# =============================================================================

# Phase 1: File Validation
add_cli_test(errors 01_missing_file)
add_cli_test(errors 02_invalid_xyz_format)
add_cli_test(errors 03_permission_denied)

# Phase 2: Method Validation
add_cli_test(errors 04_typo_method)
add_cli_test(errors 05_method_not_compiled)
add_cli_test(errors 06_list_methods)
add_cli_test(errors 07_qm_periodic_refused)     # native QM + unitcell = error, never the vacuum energy (Nov 2026)

# =============================================================================
# SQM Method Validation Tests
# Native semi-empirical methods vs Ulysses/TBLite reference energies
# Claude Generated (March 2026): Test infrastructure for PM3/AM1/MNDO/GFN1/GFN2
# Claude Generated (April 2026): Tests 06-11 are anchor points for the
#   NATIVE_XTB_ROADMAP migration (docs/NATIVE_XTB_AP{1..5}_PLAN.md).
# =============================================================================

add_cli_test(sqm 01_pm3_singlepoint)
add_cli_test(sqm 02_am1_singlepoint)
add_cli_test(sqm 03_mndo_singlepoint)
add_cli_test(sqm 04_gfn1_singlepoint)
add_cli_test(sqm 05_gfn2_singlepoint)

# Native xTB roadmap anchors — see docs/NATIVE_XTB_*_PLAN.md
add_cli_test(sqm 06_gfn2_extended_singlepoint)     # gfnff-shared molecules, TBLite gfn2 ref
add_cli_test(sqm 07_gfn1_extended_singlepoint)     # gfnff-shared molecules, TBLite gfn1 ref
add_cli_test(sqm 08_ngfn1_baseline_singlepoint)    # native ngfn1 vs TBLite-gfn1 (≤ 5e-4 Eh)
add_cli_test(sqm 09_ngfn2_baseline_singlepoint)    # native ngfn2 broken-state snapshot
add_cli_test(sqm 10_gfn2_optimization_smoke)       # gfn2 -opt anchor (gradient = zero pre-AP-4)
add_cli_test(sqm 11_gfn2_provider_check)           # routing anchor — updated for AP 3 (native backend)
add_cli_test(sqm 12_gfn2_scf_precond)              # -scf_precond frag: same energy, fewer SCF iterations, ignored for ions (Oct 2026)
add_cli_test(sqm 15_flat_flag_routing)             # flat -electronic_temperature routed to the module of -method (Oct 2026)
add_cli_test(sqm 16_scf_criterion_xtb)              # -scf_criterion xtb / -scf_accuracy: xtb 6.7.1 convergence rule (Nov 2026)
add_cli_test(sqm 17_md_default_aspc)               # MD with native gfn1/gfn2 extrapolates SCC charges (aspc) by default (Nov 2026)
add_cli_test(sqm 18_solvent_names_states)           # solvent names (case, xtb aliases), errors, reference states bar1M/reference (Nov 2026)
add_cli_test(sqm 19_cosmo_solvation)                # native ddCOSMO vs xtb 6.7.1 --cosmo, FD gradient, errors (Nov 2026)
add_cli_test(sqm 20_cpcm_solvation)                 # native CPCM vs tblite 0.4.0 --cpcm, FD gradient, errors (Nov 2026)
add_cli_test(sqm 21_cpcmx_solvation)                # native CPCM-X vs xtb 6.7.1 --cpcmx and CPCM-X 1.1.0, errors (Nov 2026)
add_cli_test(sqm 23_d4_cutoffs_xtb_mode)             # -scf_criterion xtb sets the GFN2 D4 cutoffs 40/72 Bohr unless given (Nov 2026, #47)
add_cli_test(sqm 16_spin_polarization)             # -xtb.spin_polarization: triplet O2 energy/gradient against tblite 0.8.0, excluded modes error (Nov 2026)
# -scf_precond frag on the device-resident CUDA loop (Oct 2026); exit 77 (skip) without a usable CUDA device.
if(USE_CUDA)
    add_cli_test(sqm 13_gfn2_scf_precond_cuda)
    set_tests_properties(cli_sqm_13_gfn2_scf_precond_cuda
        PROPERTIES TIMEOUT 300 RESOURCE_LOCK "gpu" LABELS "sqm;gpu;cli" SKIP_RETURN_CODE 77)
    # Open-shell GFN1/GFN2 on the CUDA path against the CPU, energy and gradient (Known Issue #39, Oct 2026).
    add_cli_test(sqm 14_open_shell_cuda)
    set_tests_properties(cli_sqm_14_open_shell_cuda
        PROPERTIES TIMEOUT 300 RESOURCE_LOCK "gpu" LABELS "sqm;gpu;cli" SKIP_RETURN_CODE 77)
    # Spin polarisation on the CUDA path against the CPU: O2 and Pt7, GFN1/GFN2, FP64 and mixed precision (Nov 2026).
    add_cli_test(sqm 22_spin_polarization_cuda)
    set_tests_properties(cli_sqm_22_spin_polarization_cuda
        PROPERTIES TIMEOUT 600 RESOURCE_LOCK "gpu" LABELS "sqm;gpu;cli" SKIP_RETURN_CODE 77)
endif()
# Spin polarisation on the ROCm path against the CPU (A4, Nov 2026): twin of cli_sqm_22, plus -large_system_mode refused.
if(USE_ROCM)
    add_cli_test(sqm 23_spin_polarization_rocm)
    set_tests_properties(cli_sqm_23_spin_polarization_rocm
        PROPERTIES TIMEOUT 600 RESOURCE_LOCK "gpu" LABELS "sqm;gpu;rocm;cli" SKIP_RETURN_CODE 77)
endif()

# -scf_precond frag on the device-resident ROCm loop, GFN1/GFN2 (ROCm counterpart of cli_sqm_13, Nov 2026); exit 77 without a ROCm device.
if(USE_ROCM)
    add_cli_test(sqm 23_gfn2_scf_precond_rocm)
    set_tests_properties(cli_sqm_23_gfn2_scf_precond_rocm
        PROPERTIES TIMEOUT 300 RESOURCE_LOCK "gpu" LABELS "sqm;gpu;rocm;cli" SKIP_RETURN_CODE 77)
    # Screened (sparse) integral storage on ROCm, GFN1/GFN2 against the dense run (A7, Nov 24, 2026); exit 77 without a device.
    add_cli_test(sqm 24_gfn2_sparse_integrals_rocm)
    set_tests_properties(cli_sqm_24_gfn2_sparse_integrals_rocm
        PROPERTIES TIMEOUT 300 RESOURCE_LOCK "gpu" LABELS "sqm;gpu;rocm;cli" SKIP_RETURN_CODE 77)
endif()

# cli_sqm_04..07 are enabled since 2026-10-09: the native gfn1/gfn2 match the TBLite references (4e-9 Eh, OH radical 8e-4 Eh).
# cli_sqm_10 stays disabled: it expects the log markers 'Geometry Optimisation converged' / 'gfn2 Final Energy', which -opt does not print
# at the verbosity used (checked 2026-10-09); the gradient exists since AP4. The test needs a convergence check on input.opt.xyz instead.
set_tests_properties(cli_sqm_10_gfn2_optimization_smoke PROPERTIES DISABLED TRUE)

# Claude Generated (Sep 2026): test 11 asserts `-method ipea1` routes to and matches
# TBLite (ipea1 has no other provider, MethodFactory throws without USE_TBLITE) -
# disable it when this build wasn't configured with TBLite, same DISABLED pattern
# as the tests above, instead of a permanent hard failure.
if(NOT USE_TBLITE)
    set_tests_properties(cli_sqm_11_gfn2_provider_check PROPERTIES DISABLED TRUE)
    message(STATUS "cli_sqm_11_gfn2_provider_check: disabled - USE_TBLITE is OFF (ipea1 has no other provider)")
endif()

# Allow the optimization test more wall-clock — caffeine -opt can run > 30 s
# (kept for reference; test is currently DISABLED)
set_tests_properties(cli_sqm_10_gfn2_optimization_smoke PROPERTIES TIMEOUT 180)

# =============================================================================
# Delta-ML Tests
# Claude Generated (July 2026): train a delta model, use it as a method, reload it.
# Invariants only -- the sharp derivative check lives in the test_deltaml unit test.
# =============================================================================
add_cli_test(deltaml 01_train_and_predict)
add_cli_test(deltaml 02_trajectory_workflow)
set_tests_properties(cli_deltaml_02_trajectory_workflow PROPERTIES TIMEOUT 300)
# Claude Generated (Oct 2026): energy-only second model, warning on gradient use, FD gate.
# Reads the 9-atom fixture of 01_train_and_predict from its sibling build directory.
add_cli_test(deltaml 03_energy_model)
set_tests_properties(cli_deltaml_03_energy_model PROPERTIES TIMEOUT 300)
# Claude Generated (Oct 2026): stored labels equal fresh -sp single points, input order, -threads 1 == 4.
add_cli_test(deltaml 04_label_consistency)
set_tests_properties(cli_deltaml_04_label_consistency PROPERTIES TIMEOUT 300)
# Claude Generated (Oct 2026): learn mode reproducible at a fixed seed, prospective validation columns, al_criterion.
add_cli_test(deltaml 05_al_validation)
set_tests_properties(cli_deltaml_05_al_validation PROPERTIES TIMEOUT 300)
# Claude Generated (Oct 2026): GPU path (prediction parity, FD gate, fit); exits 77 without a CUDA plugin or device.
add_cli_test(deltaml 06_gpu_path)
set_tests_properties(cli_deltaml_06_gpu_path PROPERTIES TIMEOUT 300 SKIP_RETURN_CODE 77 RESOURCE_LOCK "gpu")
# Claude Generated (Oct 2026): -md.seed seeds the initial velocities; no seed keeps the legacy sequence.
add_cli_test(simplemd 16_md_seed)
set_tests_properties(cli_simplemd_16_md_seed PROPERTIES TIMEOUT 120 LABELS "simplemd;gfnff")
add_cli_test(simplemd 17_hold_atoms_bonds)
set_tests_properties(cli_simplemd_17_hold_atoms_bonds PROPERTIES TIMEOUT 120 LABELS "simplemd;curcumaopt;gfnff")

message(STATUS "Added CLI test scenarios with build directory isolation")
message(STATUS "  - Tests execute from: ${CMAKE_CURRENT_BINARY_DIR}/category/test_name")
message(STATUS "  - Source tree remains clean (all outputs in build directory)")
