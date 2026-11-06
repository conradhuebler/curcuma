# -qm.ri_sparse_threshold (Claude Generated, Nov 2026; docs/QM_RI_SPARSE_2026-11.md): the sparse fitted RI-JK tensor
# (kept tiles only, an approximation) against the dense tensor, HF/def2-SVP, -qm.ri jk.
#   qm_ri_sparse_default_<mol>     no flag == -qm.ri_sparse_threshold 0, every printed SCF line identical, sparse path not run
#   qm_ri_sparse_energy_<mol>      threshold 1e-10 vs dense |dE| <= 1e-7 Eh (PEO8 and the water octamer: tiles must be dropped)
#   qm_ri_sparse_keepall_benzene   threshold 1e-300 (all tiles kept) vs dense |dE| <= 1e-10
#   qm_ri_sparse_repeat_peo8       4 threads twice, SCF lines identical
#   qm_ri_sparse_threads_peo8      1, 3, 8 threads vs 4, |dE| <= 1e-10
#   qm_ri_sparse_curve_peo8        thresholds 1e-6..1e-10: stored fraction monotone, |dE| at 1e-9/1e-10 <= 1e-7
#   qm_ri_sparse_gradient_refused  -gradient with the option on fails loud naming it
#   qm_ri_sparse_invalid           eigen metric, batched storage, negative value fail loud
# Structures: qm_hf3c/benzene.xyz (as qm_ri), library peo8-chain.h-capped (58 atoms, extended chain) and water8-cluster.
# Run:  ctest -L qm_ri_sparse --output-on-failure
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
    curcuma_structure_path(peo8-chain.h-capped _rs_peo8)
    curcuma_structure_path(water8-cluster _rs_w8)
    set(_rs_benzene ${CMAKE_CURRENT_SOURCE_DIR}/../qm_hf3c/benzene.xyz)
    set(_RS ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_qm_ri_sparse.py --curcuma $<TARGET_FILE:curcuma>)
    set(_rs_tests "")
    foreach(_case benzene peo8 w8)
        add_test(NAME qm_ri_sparse_default_${_case} COMMAND ${_RS} --xyz ${_rs_${_case}} --check default)
        list(APPEND _rs_tests qm_ri_sparse_default_${_case})
    endforeach()
    add_test(NAME qm_ri_sparse_energy_benzene COMMAND ${_RS} --xyz ${_rs_benzene} --check energy)
    add_test(NAME qm_ri_sparse_energy_peo8 COMMAND ${_RS} --xyz ${_rs_peo8} --check energy --need-drop)
    add_test(NAME qm_ri_sparse_energy_w8 COMMAND ${_RS} --xyz ${_rs_w8} --check energy --need-drop)
    add_test(NAME qm_ri_sparse_keepall_benzene COMMAND ${_RS} --xyz ${_rs_benzene} --check keepall)
    add_test(NAME qm_ri_sparse_repeat_peo8 COMMAND ${_RS} --xyz ${_rs_peo8} --check repeat)
    add_test(NAME qm_ri_sparse_threads_peo8 COMMAND ${_RS} --xyz ${_rs_peo8} --check threads --threads 1,3,8)
    add_test(NAME qm_ri_sparse_curve_peo8 COMMAND ${_RS} --xyz ${_rs_peo8} --check curve)
    add_test(NAME qm_ri_sparse_gradient_refused COMMAND ${_RS} --xyz ${_rs_benzene} --check gradient)
    add_test(NAME qm_ri_sparse_invalid COMMAND ${_RS} --xyz ${_rs_benzene} --check invalid)
    list(APPEND _rs_tests qm_ri_sparse_energy_benzene qm_ri_sparse_energy_peo8 qm_ri_sparse_energy_w8 qm_ri_sparse_keepall_benzene
        qm_ri_sparse_repeat_peo8 qm_ri_sparse_threads_peo8 qm_ri_sparse_curve_peo8 qm_ri_sparse_gradient_refused qm_ri_sparse_invalid)
    set_tests_properties(${_rs_tests} PROPERTIES TIMEOUT 1200 LABELS "qm_ri_sparse")
endif()
