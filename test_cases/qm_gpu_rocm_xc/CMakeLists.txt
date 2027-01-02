# Opt-in V_xc levers of the ROCm plugin (rocm/qm_hip_xc.hip), switch on vs off vs the CPU. Claude Generated (Jan 2027).
# ROCm builds only; skipped (exit 77) without a usable plugin/device. Labels qm_gpu_rocm_xc, qm_gpu_xc, gpu.
#   qm_gpu_rocm_xc_<lever>_benzene_pbe   closed shell, AO screening: orb, cache, fp32, incr
#   qm_gpu_rocm_xc_orb_benzene_tpss      meta-GGA orbital products
#   qm_gpu_rocm_xc_<lever>_methyl_pbe    open shell (UKS): the levers do not apply, the switch must change nothing
if(USE_ROCM)
    find_package(Python3 COMPONENTS Interpreter QUIET)
    if(Python3_Interpreter_FOUND)
        set(_RX ${CMAKE_CURRENT_SOURCE_DIR}/check_qm_gpu_rocm_xc.py)
        set(_RX_BENZENE ${CMAKE_CURRENT_SOURCE_DIR}/../structures/small/benzene.xyz)
        set(_RX_METHYL ${CMAKE_CURRENT_SOURCE_DIR}/../structures/small/methyl.xyz)
        set(_rx_tests "")
        foreach(_lever orb cache fp32 incr)
            add_test(NAME qm_gpu_rocm_xc_${_lever}_benzene_pbe COMMAND ${Python3_EXECUTABLE} ${_RX} --curcuma $<TARGET_FILE:curcuma>
                --xyz ${_RX_BENZENE} --method pbe --lever ${_lever})
            list(APPEND _rx_tests qm_gpu_rocm_xc_${_lever}_benzene_pbe)
            add_test(NAME qm_gpu_rocm_xc_${_lever}_methyl_pbe COMMAND ${Python3_EXECUTABLE} ${_RX} --curcuma $<TARGET_FILE:curcuma>
                --xyz ${_RX_METHYL} --method pbe --spin 1 --lever ${_lever} --expect-unused)
            list(APPEND _rx_tests qm_gpu_rocm_xc_${_lever}_methyl_pbe)
        endforeach()
        add_test(NAME qm_gpu_rocm_xc_orb_benzene_tpss COMMAND ${Python3_EXECUTABLE} ${_RX} --curcuma $<TARGET_FILE:curcuma>
            --xyz ${_RX_BENZENE} --method tpss --lever orb)
        list(APPEND _rx_tests qm_gpu_rocm_xc_orb_benzene_tpss)
        set_tests_properties(${_rx_tests} PROPERTIES TIMEOUT 900 LABELS "qm_gpu_rocm_xc;qm_gpu_xc;gpu" SKIP_RETURN_CODE 77
            RESOURCE_LOCK gpu_device)
    endif()
endif()
