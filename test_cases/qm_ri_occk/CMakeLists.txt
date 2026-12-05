# -qm.ri_occ_threshold (Claude Generated, Nov 2026; docs/QM_RI_OCCK_2026-11.md): occ-RI-K, an approximation and an
# INACTIVE experiment (measured not beneficial, kept for transparency), HF/def2-SVP, -qm.ri jk, small systems only.
#   qm_ri_occk_default_<mol>      no flag == -qm.ri_occ_threshold 0, every printed SCF line identical, occ path not run
#   qm_ri_occk_energy_<mol>       vs dense RI-JK |dE| <= 1e-7 Eh: benzene t 1e-7 (nothing dropped, path runs), PEO8 t 1e-6
#                                 (K flops below dense required; measured 89 %, +3.7e-9 Eh)
#   qm_ri_occk_repeat_peo8        t 1e-6, 4 threads twice, SCF lines identical
#   qm_ri_occk_gradient_refused   -gradient with the option on fails loud naming it
#   qm_ri_occk_invalid            eigen metric, batched storage, mixed precision, local fit, qcomp, open shell, negative value
# Not tested here (documented in the doc): the def2-TZVP SCF failure, larger systems, timings.
# Run:  ctest -L qm_ri_occk --output-on-failure
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
    curcuma_structure_path(peo8-chain.h-capped _ro_peo8)
    set(_ro_benzene ${CMAKE_CURRENT_SOURCE_DIR}/../qm_hf3c/benzene.xyz)
    set(_RO ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_qm_ri_occk.py --curcuma $<TARGET_FILE:curcuma>)
    set(_ro_tests "")
    foreach(_case benzene peo8)
        add_test(NAME qm_ri_occk_default_${_case} COMMAND ${_RO} --xyz ${_ro_${_case}} --check default)
        list(APPEND _ro_tests qm_ri_occk_default_${_case})
    endforeach()
    add_test(NAME qm_ri_occk_energy_benzene COMMAND ${_RO} --xyz ${_ro_benzene} --check energy --thr 1e-7)
    add_test(NAME qm_ri_occk_energy_peo8 COMMAND ${_RO} --xyz ${_ro_peo8} --check energy --thr 1e-6 --need-drop)
    add_test(NAME qm_ri_occk_repeat_peo8 COMMAND ${_RO} --xyz ${_ro_peo8} --check repeat --thr 1e-6)
    add_test(NAME qm_ri_occk_gradient_refused COMMAND ${_RO} --xyz ${_ro_benzene} --check gradient)
    add_test(NAME qm_ri_occk_invalid COMMAND ${_RO} --xyz ${_ro_benzene} --check invalid)
    list(APPEND _ro_tests qm_ri_occk_energy_benzene qm_ri_occk_energy_peo8 qm_ri_occk_repeat_peo8 qm_ri_occk_gradient_refused
        qm_ri_occk_invalid)
    set_tests_properties(${_ro_tests} PROPERTIES TIMEOUT 1200 LABELS "qm_ri_occk")
endif()
