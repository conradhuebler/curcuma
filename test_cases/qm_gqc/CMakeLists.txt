# GQC-Rxn-3c (native, closed shell, exact CPU integrals): energies and gradients vs PySCF + the reference plugin, FD gate.
# Claude Generated (Dec 2026). References: reference.json (provenance inside), docs/GQC_RXN_3C.md.
#   qm_gqc_energy_<mol>    total energy vs reference, 2e-8 Eh (H2O, CH3Cl, NH4+, HI with def2-ECP)
#   qm_gqc_gradient_<mol>  analytic gradient vs PySCF forces, 5e-8 Eh/Bohr
#   qm_gqc_*_{ch3,o2}      UKS (doublet CH3, triplet O2), same checks
#   qm_gqc_fd, qm_gqc_fd_uks  fully assembled gradient (XC + erf-K + D4 + 1-SRB) vs central differences
#   qm_gqc_energy_ri_<mol> energy with -qm.ri jk vs the plugin's DF, 3e-8 Eh
#   qm_gqc_refuse          cosx and -qm.gpu_scf are errors; qm_gqc_gpu_*: -gpu cuda|sycl with the XC part on the device; qm_gqc_fd_ri*: FD gate with -qm.ri jk
# Run:  ctest -L qm_gqc --output-on-failure
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
    set(_GQC ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_qm_gqc.py $<TARGET_FILE:curcuma>
        ${CMAKE_CURRENT_SOURCE_DIR}/reference.json)
    foreach(_mol h2o ch3cl nh4 hi ch3 o2)
        add_test(NAME qm_gqc_energy_${_mol} COMMAND ${_GQC} energy ${_mol})
        set_tests_properties(qm_gqc_energy_${_mol} PROPERTIES TIMEOUT 900 LABELS "qm_gqc")
        add_test(NAME qm_gqc_energy_ri_${_mol} COMMAND ${_GQC} energy_ri ${_mol})
        set_tests_properties(qm_gqc_energy_ri_${_mol} PROPERTIES TIMEOUT 900 LABELS "qm_gqc")
        add_test(NAME qm_gqc_gradient_${_mol} COMMAND ${_GQC} gradient ${_mol})
        set_tests_properties(qm_gqc_gradient_${_mol} PROPERTIES TIMEOUT 900 LABELS "qm_gqc")
        add_test(NAME qm_gqc_pre_energy_${_mol} COMMAND ${_GQC} energy_pre ${_mol})
        set_tests_properties(qm_gqc_pre_energy_${_mol} PROPERTIES TIMEOUT 900 LABELS "qm_gqc")
        add_test(NAME qm_gqc_pre_gradient_${_mol} COMMAND ${_GQC} gradient_pre ${_mol})
        set_tests_properties(qm_gqc_pre_gradient_${_mol} PROPERTIES TIMEOUT 900 LABELS "qm_gqc")
        if(USE_CUDA OR USE_SYCL)
            add_test(NAME qm_gqc_gpu_energy_${_mol} COMMAND ${_GQC} energy_gpu ${_mol})
            set_tests_properties(qm_gqc_gpu_energy_${_mol} PROPERTIES TIMEOUT 900 LABELS "qm_gqc;qm_gqc_gpu;gpu")
            add_test(NAME qm_gqc_gpu_energy_ri_${_mol} COMMAND ${_GQC} energy_ri_gpu ${_mol})
            set_tests_properties(qm_gqc_gpu_energy_ri_${_mol} PROPERTIES TIMEOUT 900 LABELS "qm_gqc;qm_gqc_gpu;gpu")
            add_test(NAME qm_gqc_gpu_energy_ri_overlap_${_mol} COMMAND ${_GQC} energy_ri_gpu_overlap ${_mol})
            set_tests_properties(qm_gqc_gpu_energy_ri_overlap_${_mol} PROPERTIES TIMEOUT 900 LABELS "qm_gqc;qm_gqc_gpu;gpu")
            add_test(NAME qm_gqc_gpu_energy_ri_int8_${_mol} COMMAND ${_GQC} energy_ri_gpu_int8 ${_mol})
            set_tests_properties(qm_gqc_gpu_energy_ri_int8_${_mol} PROPERTIES TIMEOUT 900 LABELS "qm_gqc;qm_gqc_gpu;gpu")
            add_test(NAME qm_gqc_gpu_gradient_${_mol} COMMAND ${_GQC} gradient_gpu ${_mol})
            set_tests_properties(qm_gqc_gpu_gradient_${_mol} PROPERTIES TIMEOUT 900 LABELS "qm_gqc;qm_gqc_gpu;gpu")
            if(NOT USE_CUDA)
                set_tests_properties(qm_gqc_gpu_energy_${_mol} qm_gqc_gpu_energy_ri_${_mol} qm_gqc_gpu_gradient_${_mol}
                    qm_gqc_gpu_energy_ri_overlap_${_mol} qm_gqc_gpu_energy_ri_int8_${_mol}
                    PROPERTIES ENVIRONMENT "CURCUMA_TEST_GPU=sycl" RESOURCE_LOCK gpu)
            endif()
        endif()
    endforeach()
    add_test(NAME qm_gqc_fd COMMAND ${_GQC} fd h2o)
    set_tests_properties(qm_gqc_fd PROPERTIES TIMEOUT 1800 LABELS "qm_gqc")
    add_test(NAME qm_gqc_fd_uks COMMAND ${_GQC} fd ch3)
    set_tests_properties(qm_gqc_fd_uks PROPERTIES TIMEOUT 1800 LABELS "qm_gqc")
    add_test(NAME qm_gqc_fd_ri COMMAND ${_GQC} fd_ri h2o)
    set_tests_properties(qm_gqc_fd_ri PROPERTIES TIMEOUT 1800 LABELS "qm_gqc")
    add_test(NAME qm_gqc_fd_ri_uks COMMAND ${_GQC} fd_ri ch3)
    set_tests_properties(qm_gqc_fd_ri_uks PROPERTIES TIMEOUT 1800 LABELS "qm_gqc")
    add_test(NAME qm_gqc_refuse COMMAND ${_GQC} refuse)
    set_tests_properties(qm_gqc_refuse PROPERTIES TIMEOUT 300 LABELS "qm_gqc")
endif()
