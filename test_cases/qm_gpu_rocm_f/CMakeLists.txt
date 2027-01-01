# Fixed ROCm kernels for the quartet classes with one f shell, opt-in switches vs the default path vs the CPU.
# Claude Generated (Dec 31 2026). ROCm builds only; skipped (exit 77) without a usable plugin/device. Labels qm_gpu_rocm_f, gpu.
#   qm_gpu_rocm_f_jk_*    direct J/K (CURCUMA_QM_GPU_DIRECT_MD_F=1, rocm/qm_hip_direct_md_f<k>.hip): SCF energy of the switch on,
#                         on with a capped grid (lanes loop over several quartets) and off vs each other and the CPU (<= 1e-10 Eh),
#                         first J/K build vs the CPU DirectJK (CURCUMA_QM_GPU_JK_CHECK, <= 1e-11)
#   qm_gpu_rocm_f_grad_*  two-electron gradient (CURCUMA_QM_GPU_GRAD_MD_F=1, rocm/qm_hip_grad.hip): gradient of the switch on,
#                         on with a capped grid and off vs each other (<= 1e-11 Eh/A); the capped grid covers the
#                         (fd|sp)/(fd|ps) classes that a force-inlined body got wrong in the second loop iteration
# Formaldehyde def2-TZVP and a tetramer of it (four copies 4 A apart, built by the script from the same file).
if(USE_ROCM)
    find_package(Python3 COMPONENTS Interpreter QUIET)
    if(Python3_Interpreter_FOUND)
        set(_RF ${CMAKE_CURRENT_SOURCE_DIR}/check_qm_gpu_rocm_f.py)
        set(_RF_FORM ${CMAKE_CURRENT_SOURCE_DIR}/../qm_grad/formaldehyde_distorted.xyz)
        set(_rf_tests "")
        foreach(_case formaldehyde_pbe:1:pbe formaldehyde_hf:1:hf formaldehyde_b3lyp:1:b3lyp tetramer_pbe:4:pbe)
            string(REPLACE ":" ";" _p ${_case})
            list(GET _p 0 _n)
            list(GET _p 1 _copies)
            list(GET _p 2 _m)
            add_test(NAME qm_gpu_rocm_f_jk_${_n} COMMAND ${Python3_EXECUTABLE} ${_RF} --curcuma $<TARGET_FILE:curcuma>
                --xyz ${_RF_FORM} --copies ${_copies} --method ${_m} --mode jk)
            list(APPEND _rf_tests qm_gpu_rocm_f_jk_${_n})
        endforeach()
        foreach(_case formaldehyde_pbe:1:pbe tetramer_pbe:4:pbe)
            string(REPLACE ":" ";" _p ${_case})
            list(GET _p 0 _n)
            list(GET _p 1 _copies)
            list(GET _p 2 _m)
            add_test(NAME qm_gpu_rocm_f_grad_${_n} COMMAND ${Python3_EXECUTABLE} ${_RF} --curcuma $<TARGET_FILE:curcuma>
                --xyz ${_RF_FORM} --copies ${_copies} --method ${_m} --mode grad)
            list(APPEND _rf_tests qm_gpu_rocm_f_grad_${_n})
        endforeach()
        # open shell (Jan 2027): host UHF/UKS loop, device two-density J/K and UHF 2e gradient with the same switches;
        # tetramer with one H removed (formyl radical + 3 formaldehyde, neutral doublet, built by the script)
        set(_RFU ${CMAKE_CURRENT_SOURCE_DIR}/check_qm_gpu_rocm_f_uhf.py)
        add_test(NAME qm_gpu_rocm_f_uhf_jk_radical_b3lyp COMMAND ${Python3_EXECUTABLE} ${_RFU} --curcuma $<TARGET_FILE:curcuma>
            --xyz ${_RF_FORM} --copies 4 --drop-h --charge 0 --spin 1 --method b3lyp --mode jk)
        add_test(NAME qm_gpu_rocm_f_uhf_grad_radical_b3lyp COMMAND ${Python3_EXECUTABLE} ${_RFU} --curcuma $<TARGET_FILE:curcuma>
            --xyz ${_RF_FORM} --copies 4 --drop-h --charge 0 --spin 1 --method b3lyp --mode grad)
        list(APPEND _rf_tests qm_gpu_rocm_f_uhf_jk_radical_b3lyp qm_gpu_rocm_f_uhf_grad_radical_b3lyp)
        set_tests_properties(${_rf_tests} PROPERTIES TIMEOUT 1500 LABELS "qm_gpu_rocm_f;gpu" SKIP_RETURN_CODE 77
            RESOURCE_LOCK gpu_device)
    endif()
endif()
