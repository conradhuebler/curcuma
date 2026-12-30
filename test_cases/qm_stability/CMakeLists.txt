# Native QM SCF robustness (Nov 2026): level shift (-qm.scf_level_shift) and wavefunction stability analysis
# (-qm.scf_stability). Claude Generated.
#
# check_qm_stability.py runs dump_qm_energy (target of qm_basis_embed) and compares with reference.json, written by
# scripts/qm_stability_reference.py (PySCF 2.14: energies, dense (A + B) lowest eigenvalues, followed solutions).
#   qm_levelshift_<case>          energy (and analytic gradient) with -qm.scf_level_shift = without (1e-9 Eh, 1e-8 Eh/Bohr)
#   qm_levelshift_rescue_<case>   undamped Roothaan (scf_mode plain, scf_damping 1) fails without and converges with the
#                                 shift to the PySCF energy (1e-8 Eh)
#   qm_stability_ref_<case>       -qm.scf_stability check: energy (1e-8 Eh) and lowest (A + B) eigenvalues vs PySCF's dense
#                                 matrix (HF 1e-6 Eh; KS 1e-7 Eh: singlet exact F_xc, triplet/UKS a central difference
#                                 of V_xc; measured 1e-8 on H2, 2e-10 on O3)
#   qm_stability_follow_<case>    -qm.scf_stability follow: energy (1e-7 Eh) and <S^2> (1e-4) of the followed solution vs
#                                 PySCF stability() + SCF (ozone: PySCF from the unit exp(K) start), final analysis stable
# Run:  ctest -L qm_stability --output-on-failure
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
    set(_STAB ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_qm_stability.py --dump $<TARGET_FILE:dump_qm_energy>)
    # level shift: converged result independent of the shift (RHF, RKS, UHF; gradients = tight SCF)
    add_test(NAME qm_levelshift_h2o_hf COMMAND ${_STAB} --check shift --case h2o_hf --shift 0.5 --gradient)
    add_test(NAME qm_levelshift_h2o_hf_plain COMMAND ${_STAB} --check shift --case h2o_hf --shift 0.3
             --extra scf_mode=plain)
    add_test(NAME qm_levelshift_h2_b3lyp COMMAND ${_STAB} --check shift --case h2_r2.0_b3lyp --shift 0.5 --gradient)
    add_test(NAME qm_levelshift_ch3_uhf COMMAND ${_STAB} --check shift --case ch3_uhf --shift 0.5 --gradient)
    add_test(NAME qm_levelshift_o3_hf COMMAND ${_STAB} --check shift --case o3_hf --shift 0.3
             --extra scf_level_shift_off=1e-3)
    # level shift rescues undamped Roothaan iterations that oscillate without it
    add_test(NAME qm_levelshift_rescue_o3_hf COMMAND ${_STAB} --check shift --case o3_hf --shift 0.3
             --expect-unconverged-without --extra scf_mode=plain scf_damping=1.0 scf_max_iterations=150)
    add_test(NAME qm_levelshift_rescue_n2_r2.0_hf COMMAND ${_STAB} --check shift --case n2_r2.0_hf --shift 1.0
             --expect-unconverged-without --extra scf_mode=plain scf_damping=1.0 scf_max_iterations=150)
    set_tests_properties(qm_levelshift_h2o_hf qm_levelshift_h2o_hf_plain qm_levelshift_h2_b3lyp qm_levelshift_ch3_uhf
                         qm_levelshift_o3_hf qm_levelshift_rescue_o3_hf qm_levelshift_rescue_n2_r2.0_hf
                         PROPERTIES TIMEOUT 600 LABELS "qm_stability")
    # rotation of the orbitals instead of full diagonalisations (-qm.scf_refine): heavy cores, ECP, RI-JK, small gap (O3),
    # verified stop (integral-direct). Claude Generated (Dec 2026)
    set(_REF ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_qm_refine.py --dump $<TARGET_FILE:dump_qm_energy>)
    add_test(NAME qm_refine_h2o_hf COMMAND ${_REF} --xyz structures/small/water.xyz)
    add_test(NAME qm_refine_br2_hf COMMAND ${_REF} --xyz structures/small/dibromine.xyz)
    add_test(NAME qm_refine_hbr_pbe COMMAND ${_REF} --xyz structures/small/hydrogen-bromide.xyz --method pbe --extra grid=sg1)
    add_test(NAME qm_refine_ch3i_ecp_hf COMMAND ${_REF} --xyz structures/small/iodomethane.xyz)
    add_test(NAME qm_refine_ch3i_ecp_rijk COMMAND ${_REF} --xyz structures/small/iodomethane.xyz --extra ri=jk)
    add_test(NAME qm_refine_ch3i_direct COMMAND ${_REF} --xyz structures/small/iodomethane.xyz --extra scf_direct=on)
    add_test(NAME qm_refine_o3_hf COMMAND ${_REF} --xyz structures/small/ozone.xyz)
    set_tests_properties(qm_refine_h2o_hf qm_refine_br2_hf qm_refine_hbr_pbe qm_refine_ch3i_ecp_hf qm_refine_ch3i_ecp_rijk
                         qm_refine_ch3i_direct qm_refine_o3_hf PROPERTIES TIMEOUT 120 LABELS "qm_stability")
    # stability analysis: eigenvalues against PySCF's dense (A + B), stable and unstable cases
    foreach(_case h2o_hf h2_r2.0_hf h2_r2.0_uhf h2o_r1.8_hf o3_hf n2_r2.0_hf ch3_uhf)
        add_test(NAME qm_stability_ref_${_case} COMMAND ${_STAB} --check ref --case ${_case})
        set_tests_properties(qm_stability_ref_${_case} PROPERTIES TIMEOUT 600 LABELS "qm_stability")
    endforeach()
    foreach(_case h2_r2.0_b3lyp o3_b3lyp h2_r2.0_ub3lyp)
        add_test(NAME qm_stability_ref_${_case} COMMAND ${_STAB} --check ref --case ${_case} --tol 1e-7 --threads 4)
        set_tests_properties(qm_stability_ref_${_case} PROPERTIES TIMEOUT 600 LABELS "qm_stability")
    endforeach()
    # following: RHF -> UHF (H2, water at 1.8 A), UHF internal (H2 with -qm.reference uhf from the restricted solution)
    foreach(_case h2_r2.0_hf h2_r2.0_uhf h2o_r1.8_hf h2_r2.0_b3lyp)
        add_test(NAME qm_stability_follow_${_case} COMMAND ${_STAB} --check follow --case ${_case} --threads 2)
        set_tests_properties(qm_stability_follow_${_case} PROPERTIES TIMEOUT 600 LABELS "qm_stability")
    endforeach()
    # ozone RHF -> UHF/UKS (Nov 5 2026): reference = PySCF UHF/UKS from the same unit-norm exp(K) start (followed_unit);
    # PySCF's own stability() rotation returns to the RKS solution for B3LYP
    add_test(NAME qm_stability_follow_o3_hf COMMAND ${_STAB} --check follow --case o3_hf --threads 2 --followed-key followed_unit)
    add_test(NAME qm_stability_follow_o3_b3lyp COMMAND ${_STAB} --check follow --case o3_b3lyp --threads 4
             --followed-key followed_unit)
    set_tests_properties(qm_stability_follow_o3_hf qm_stability_follow_o3_b3lyp PROPERTIES TIMEOUT 600 LABELS "qm_stability")
endif()
