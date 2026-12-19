# -qm.ri_qcomp_threshold (Claude Generated, Nov 2026; docs/QM_RI_QCOMP_2026-11.md): Q-index compression of the RI-JK
# tensor, an approximation and an INACTIVE experiment (measured not beneficial, kept for transparency), HF/def2-SVP.
#   qm_ri_qcomp_default_<mol>     no flag == -qm.ri_qcomp_threshold 0, every printed SCF line identical, no compression
#   qm_ri_qcomp_keepall_benzene   threshold 1e-300 (all rows kept, B rotated) vs dense |dE| <= 1e-10
#   qm_ri_qcomp_energy_<mol>      vs dense RI-JK |dE| <= 1e-7 Eh, fewer rows than the aux set required: benzene t 1e-5
#                                 (measured 531/558 rows, -3.0e-8 Eh), water octamer t 3e-6 (888/904, +1.5e-8 Eh)
#   qm_ri_qcomp_repeat_benzene    4 threads twice, SCF lines identical
#   qm_ri_qcomp_noreuse_benzene   ri-mp2 does not reuse the compressed SCF tensor
#   qm_ri_qcomp_gradient_refused  -gradient with the option on fails loud naming it
#   qm_ri_qcomp_invalid           eigen metric, batched storage, mixed precision, local fit, occ, sparse, open shell, negative
# Run:  ctest -L qm_ri_qcomp --output-on-failure
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
    curcuma_structure_path(water8-cluster _rq_w8)
    set(_rq_benzene ${CMAKE_CURRENT_SOURCE_DIR}/../qm_hf3c/benzene.xyz)
    set(_RQ ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_qm_ri_qcomp.py --curcuma $<TARGET_FILE:curcuma>)
    set(_rq_tests "")
    foreach(_case benzene w8)
        add_test(NAME qm_ri_qcomp_default_${_case} COMMAND ${_RQ} --xyz ${_rq_${_case}} --check default)
        list(APPEND _rq_tests qm_ri_qcomp_default_${_case} qm_ri_qcomp_energy_${_case})
    endforeach()
    add_test(NAME qm_ri_qcomp_energy_benzene COMMAND ${_RQ} --xyz ${_rq_benzene} --check energy --thr 1e-5 --need-drop)
    add_test(NAME qm_ri_qcomp_energy_w8 COMMAND ${_RQ} --xyz ${_rq_w8} --check energy --thr 3e-6 --need-drop)
    add_test(NAME qm_ri_qcomp_keepall_benzene COMMAND ${_RQ} --xyz ${_rq_benzene} --check keepall)
    add_test(NAME qm_ri_qcomp_repeat_benzene COMMAND ${_RQ} --xyz ${_rq_benzene} --check repeat)
    add_test(NAME qm_ri_qcomp_noreuse_benzene COMMAND ${_RQ} --xyz ${_rq_benzene} --check noreuse)
    add_test(NAME qm_ri_qcomp_gradient_refused COMMAND ${_RQ} --xyz ${_rq_benzene} --check gradient)
    add_test(NAME qm_ri_qcomp_invalid COMMAND ${_RQ} --xyz ${_rq_benzene} --check invalid)
    list(APPEND _rq_tests qm_ri_qcomp_keepall_benzene qm_ri_qcomp_repeat_benzene qm_ri_qcomp_noreuse_benzene
        qm_ri_qcomp_gradient_refused qm_ri_qcomp_invalid)
    set_tests_properties(${_rq_tests} PROPERTIES TIMEOUT 1200 LABELS "qm_ri_qcomp")
endif()
