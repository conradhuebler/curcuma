# GQC-Rxn-3c (native, closed shell, exact CPU integrals): energies and gradients vs PySCF + the reference plugin, FD gate.
# Claude Generated (Dec 2026). References: reference.json (provenance inside), docs/GQC_RXN_3C.md.
#   qm_gqc_energy_<mol>    total energy vs reference, 2e-8 Eh (H2O, CH3Cl, NH4+, HI with def2-ECP)
#   qm_gqc_gradient_<mol>  analytic gradient vs PySCF forces, 5e-8 Eh/Bohr
#   qm_gqc_fd              fully assembled gradient (XC + erf-K + D4 + 1-SRB) vs central differences
#   qm_gqc_energy_ri_<mol> energy with -qm.ri jk vs the plugin's DF, 3e-8 Eh
#   qm_gqc_refuse          cosx, -spin 2 (triplet), the gradient with -qm.ri jk are errors
# Run:  ctest -L qm_gqc --output-on-failure
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
    set(_GQC ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_qm_gqc.py $<TARGET_FILE:curcuma>
        ${CMAKE_CURRENT_SOURCE_DIR}/reference.json)
    foreach(_mol h2o ch3cl nh4 hi)
        add_test(NAME qm_gqc_energy_${_mol} COMMAND ${_GQC} energy ${_mol})
        set_tests_properties(qm_gqc_energy_${_mol} PROPERTIES TIMEOUT 900 LABELS "qm_gqc")
        add_test(NAME qm_gqc_energy_ri_${_mol} COMMAND ${_GQC} energy_ri ${_mol})
        set_tests_properties(qm_gqc_energy_ri_${_mol} PROPERTIES TIMEOUT 900 LABELS "qm_gqc")
        add_test(NAME qm_gqc_gradient_${_mol} COMMAND ${_GQC} gradient ${_mol})
        set_tests_properties(qm_gqc_gradient_${_mol} PROPERTIES TIMEOUT 900 LABELS "qm_gqc")
    endforeach()
    add_test(NAME qm_gqc_fd COMMAND ${_GQC} fd)
    set_tests_properties(qm_gqc_fd PROPERTIES TIMEOUT 1800 LABELS "qm_gqc")
    add_test(NAME qm_gqc_refuse COMMAND ${_GQC} refuse)
    set_tests_properties(qm_gqc_refuse PROPERTIES TIMEOUT 300 LABELS "qm_gqc")
endif()
