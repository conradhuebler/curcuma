# Opt-in fixed CUDA J/K kernels for the quartet classes with one f shell (CURCUMA_CUDA_MD_F, CURCUMA_QM_GPU_DIRECT_MD_F=1)
# against the default device path and the CPU. Claude Generated (Jan 2027). Skipped (exit 77) for other backends, without a
# device, or with a plugin built without CURCUMA_CUDA_MD_F. Formaldehyde def2-TZVP and a tetramer of it.
if(USE_CUDA)
    find_package(Python3 COMPONENTS Interpreter QUIET)
    if(Python3_Interpreter_FOUND)
        set(_CF ${CMAKE_CURRENT_SOURCE_DIR}/check_qm_gpu_cuda_f.py)
        set(_CF_XYZ ${CMAKE_CURRENT_SOURCE_DIR}/../qm_grad/formaldehyde_distorted.xyz)
        set(_cf_tests "")
        foreach(_case formaldehyde_pbe:1:pbe formaldehyde_hf:1:hf tetramer_pbe:4:pbe)
            string(REPLACE ":" ";" _p ${_case})
            list(GET _p 0 _n)
            list(GET _p 1 _copies)
            list(GET _p 2 _m)
            add_test(NAME qm_gpu_cuda_f_jk_${_n} COMMAND ${Python3_EXECUTABLE} ${_CF} --curcuma $<TARGET_FILE:curcuma>
                --xyz ${_CF_XYZ} --copies ${_copies} --method ${_m})
            list(APPEND _cf_tests qm_gpu_cuda_f_jk_${_n})
        endforeach()
        set_tests_properties(${_cf_tests} PROPERTIES TIMEOUT 1500 LABELS "qm_gpu_cuda_f;gpu" SKIP_RETURN_CODE 77
            RESOURCE_LOCK gpu_device)
    endif()
endif()
