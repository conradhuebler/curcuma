# Periodic native HF (QM_PERIODIC P2, docs/QM_PERIODIC_2026-11.md). Claude Generated (Nov 2026).
#   qm_periodic_kernels      C++: own Hermite kernels vs qmint/qmri in vacuum, Ewald/Madelung vs PySCF, omega/precision
#                            independence, 1 vs 4 threads bitwise (test_qm_periodic.cpp)
#   qm_periodic_<case>       curcuma -sp -method hf on a cell vs PySCF Gamma-point GDF RHF (reference.json,
#                            scripts/qm_periodic_pyscf_reference.py), 1e-8 Eh
#   qm_periodic_omega_*      the same with another -qm.pbc_omega (result independent of the split)
#   qm_periodic_ks_<case>    K1: lda/pbe/b3lyp on curcuma's periodic grid vs PySCF pbc.dft.RKS on the same points
#                            (reference_ks.json, scripts/qm_periodic_ks_pyscf_reference.py), 1e-8 Eh
#   qm_periodic_fd_ks_<case> K2: FD gate of the KS gradient (grid response included)
#   U1: amidogen_c8_* (NH2, -spin 1: UHF, UKS-PBE, UKS-B3LYP, also <S^2>) and hydronium_c8_hf_charged
#       (H3O+, -qm.pbc_charged background) in qm_periodic_ks_* and qm_periodic_fd_*
#   qm_periodic_virial_*     V1: cell-scaling FD of the virial (fd_virial_qm_periodic.py), 1e-6 Eh
#   qm_periodic_npt_smoke_*  V1: 2 fs Berendsen NPT of water in the 8 A cell (hf, b3lyp): runs, pressure, volume moves
#   qm_periodic_packed_*     T1: -qm.pbc_storage packed (block-built packed tensor) vs the same references and FD
#   qm_periodic_fd_<case>    G1: -dump_gradient vs central differences of -sp energies (2.5e-4 A), 1e-6 Eh/A (fd_qm_periodic.py)
#   qm_periodic_gpu_*        GPU (Dec 2026): -gpu cuda vs the CPU run (gpu_cpu_qm_periodic.py, 1e-9), memory cap, -gpu_strict, FD with -gpu
# Run:  ctest -L qm_periodic --output-on-failure
add_executable(test_qm_periodic test_qm_periodic.cpp)
target_link_libraries(test_qm_periodic PRIVATE curcuma_core)
target_include_directories(test_qm_periodic PRIVATE ${CMAKE_SOURCE_DIR} ${CMAKE_SOURCE_DIR}/external)
target_compile_features(test_qm_periodic PRIVATE cxx_std_17)
add_test(NAME qm_periodic_kernels COMMAND test_qm_periodic)
set_tests_properties(qm_periodic_kernels PROPERTIES TIMEOUT 900 LABELS "qm_periodic")

find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
    set(_PBC_CHECK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_qm_periodic.py
        --curcuma $<TARGET_FILE:curcuma> --ref ${CMAKE_CURRENT_SOURCE_DIR}/reference.json)
    foreach(_case water_c6 water_c8 water_c12 water_c8_cart water_dimer_ortho ammonia_ortho water_c6_super2)
        add_test(NAME qm_periodic_${_case} COMMAND ${_PBC_CHECK} --case ${_case} "--extra=-threads 4")
        set_tests_properties(qm_periodic_${_case} PROPERTIES TIMEOUT 1800 LABELS "qm_periodic")
    endforeach()
    # T1: packed, block-built tensor (-qm.pbc_storage packed) against the same PySCF references
    add_test(NAME qm_periodic_packed_water_dimer_ortho COMMAND ${_PBC_CHECK} --case water_dimer_ortho "--extra=-threads 4 -qm.pbc_storage packed")
    add_test(NAME qm_periodic_packed_water_c6_super2 COMMAND ${_PBC_CHECK} --case water_c6_super2 "--extra=-threads 4 -qm.pbc_storage packed")
    add_test(NAME qm_periodic_packed_ks_water_dimer_ortho_b3lyp COMMAND ${_PBC_CHECK} --ks ${CMAKE_CURRENT_SOURCE_DIR}/reference_ks.json
        --case water_dimer_ortho_b3lyp "--extra=-threads 4 -qm.pbc_storage packed")
    add_test(NAME qm_periodic_packed_ks_amidogen_c8_ub3lyp COMMAND ${_PBC_CHECK} --ks ${CMAKE_CURRENT_SOURCE_DIR}/reference_ks.json
        --case amidogen_c8_ub3lyp "--extra=-threads 4 -qm.pbc_storage packed")
    add_test(NAME qm_periodic_packed_fd_water_c8 COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/fd_qm_periodic.py
        --curcuma $<TARGET_FILE:curcuma> --ref ${CMAKE_CURRENT_SOURCE_DIR}/reference.json --case water_c8 --method pbe
        "--extra=-threads 4 -qm.pbc_storage packed")
    set_tests_properties(qm_periodic_packed_water_dimer_ortho qm_periodic_packed_water_c6_super2 qm_periodic_packed_ks_water_dimer_ortho_b3lyp
        qm_periodic_packed_ks_amidogen_c8_ub3lyp qm_periodic_packed_fd_water_c8 PROPERTIES TIMEOUT 3000 LABELS "qm_periodic")
    # S1 (Nov 2026): factorised, screened exchange (-qm.pbc_k_screen 1e-10): PySCF energies, gradient FD and virial FD
    set(_KS "-threads 4 -qm.pbc_k_screen 1e-10")
    add_test(NAME qm_periodic_kscreen_water_c6_super2 COMMAND ${_PBC_CHECK} --case water_c6_super2 "--extra=${_KS}")
    add_test(NAME qm_periodic_kscreen_ks_amidogen_c8_ub3lyp COMMAND ${_PBC_CHECK} --ks ${CMAKE_CURRENT_SOURCE_DIR}/reference_ks.json
        --case amidogen_c8_ub3lyp "--extra=${_KS}")
    add_test(NAME qm_periodic_kscreen_fd_water_dimer_ortho COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/fd_qm_periodic.py
        --curcuma $<TARGET_FILE:curcuma> --ref ${CMAKE_CURRENT_SOURCE_DIR}/reference.json --case water_dimer_ortho "--extra=${_KS}")
    add_test(NAME qm_periodic_kscreen_fd_ks_water_c8_b3lyp COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/fd_qm_periodic.py
        --curcuma $<TARGET_FILE:curcuma> --ref ${CMAKE_CURRENT_SOURCE_DIR}/reference.json --case water_c8 --method b3lyp "--extra=${_KS}")
    add_test(NAME qm_periodic_kscreen_fd_amidogen_c8_uhf COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/fd_qm_periodic.py
        --curcuma $<TARGET_FILE:curcuma> --ref ${CMAKE_CURRENT_SOURCE_DIR}/reference.json
        --ks ${CMAKE_CURRENT_SOURCE_DIR}/reference_ks.json --case amidogen_c8_uhf "--extra=${_KS}")
    add_test(NAME qm_periodic_kscreen_virial_water_c8_hf COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/fd_virial_qm_periodic.py
        --curcuma $<TARGET_FILE:curcuma> --ref ${CMAKE_CURRENT_SOURCE_DIR}/reference.json --case water_c8 "--extra=${_KS}")
    add_test(NAME qm_periodic_kscreen_virial_amidogen_uhf COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/fd_virial_qm_periodic.py
        --curcuma $<TARGET_FILE:curcuma> --ref ${CMAKE_CURRENT_SOURCE_DIR}/reference.json --ks ${CMAKE_CURRENT_SOURCE_DIR}/reference_ks.json
        --case amidogen_c8_uhf "--extra=${_KS}")
    set_tests_properties(qm_periodic_kscreen_water_c6_super2 qm_periodic_kscreen_ks_amidogen_c8_ub3lyp qm_periodic_kscreen_fd_water_dimer_ortho
        qm_periodic_kscreen_fd_ks_water_c8_b3lyp qm_periodic_kscreen_fd_amidogen_c8_uhf qm_periodic_kscreen_virial_water_c8_hf
        qm_periodic_kscreen_virial_amidogen_uhf PROPERTIES TIMEOUT 3000 LABELS "qm_periodic")
    foreach(_om 0.3 1.0)
        add_test(NAME qm_periodic_omega_${_om} COMMAND ${_PBC_CHECK} --case water_dimer_ortho "--extra=-threads 4 -qm.pbc_omega ${_om}")
        set_tests_properties(qm_periodic_omega_${_om} PROPERTIES TIMEOUT 1800 LABELS "qm_periodic")
    endforeach()
    foreach(_case water_c8_lda water_c8_pbe water_c8_b3lyp ammonia_ortho_pbe water_dimer_ortho_b3lyp
                  amidogen_c8_uhf amidogen_c8_upbe amidogen_c8_ub3lyp hydronium_c8_hf_charged
                  water_c8_tpss water_c8_scan ammonia_ortho_tpss)
        add_test(NAME qm_periodic_ks_${_case} COMMAND ${_PBC_CHECK} --ks ${CMAKE_CURRENT_SOURCE_DIR}/reference_ks.json --case ${_case} "--extra=-threads 4")
        set_tests_properties(qm_periodic_ks_${_case} PROPERTIES TIMEOUT 1800 LABELS "qm_periodic")
    endforeach()
    foreach(_cm "water_c8;pbe" "water_c8;b3lyp" "ammonia_ortho;lda" "water_c8;tpss")
        list(GET _cm 0 _c)
        list(GET _cm 1 _m)
        add_test(NAME qm_periodic_fd_ks_${_c}_${_m} COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/fd_qm_periodic.py
            --curcuma $<TARGET_FILE:curcuma> --ref ${CMAKE_CURRENT_SOURCE_DIR}/reference.json --case ${_c} --method ${_m} "--extra=-threads 4")
        set_tests_properties(qm_periodic_fd_ks_${_c}_${_m} PROPERTIES TIMEOUT 3000 LABELS "qm_periodic")
    endforeach()
    foreach(_case amidogen_c8_uhf amidogen_c8_upbe hydronium_c8_hf_charged)  # U1: open shell and charged cell
        add_test(NAME qm_periodic_fd_${_case} COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/fd_qm_periodic.py
            --curcuma $<TARGET_FILE:curcuma> --ref ${CMAKE_CURRENT_SOURCE_DIR}/reference.json
            --ks ${CMAKE_CURRENT_SOURCE_DIR}/reference_ks.json --case ${_case} "--extra=-threads 4")
        set_tests_properties(qm_periodic_fd_${_case} PROPERTIES TIMEOUT 3000 LABELS "qm_periodic")
    endforeach()
    add_test(NAME qm_periodic_virial_water_c8_hf COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/fd_virial_qm_periodic.py
        --curcuma $<TARGET_FILE:curcuma> --ref ${CMAKE_CURRENT_SOURCE_DIR}/reference.json --case water_c8 "--extra=-threads 4")
    add_test(NAME qm_periodic_virial_ammonia_pbe COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/fd_virial_qm_periodic.py
        --curcuma $<TARGET_FILE:curcuma> --ref ${CMAKE_CURRENT_SOURCE_DIR}/reference.json --case ammonia_ortho --method pbe "--extra=-threads 4")
    add_test(NAME qm_periodic_virial_water_c8_tpss COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/fd_virial_qm_periodic.py
        --curcuma $<TARGET_FILE:curcuma> --ref ${CMAKE_CURRENT_SOURCE_DIR}/reference.json --case water_c8 --method tpss "--extra=-threads 4")
    set_tests_properties(qm_periodic_virial_water_c8_tpss PROPERTIES TIMEOUT 3000 LABELS "qm_periodic")
    add_test(NAME qm_periodic_virial_amidogen_uhf COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/fd_virial_qm_periodic.py
        --curcuma $<TARGET_FILE:curcuma> --ref ${CMAKE_CURRENT_SOURCE_DIR}/reference.json --ks ${CMAKE_CURRENT_SOURCE_DIR}/reference_ks.json
        --case amidogen_c8_uhf "--extra=-threads 4")
    set_tests_properties(qm_periodic_virial_water_c8_hf qm_periodic_virial_ammonia_pbe qm_periodic_virial_amidogen_uhf
        PROPERTIES TIMEOUT 3000 LABELS "qm_periodic")
    foreach(_m hf b3lyp)
        add_test(NAME qm_periodic_npt_smoke_${_m} COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/npt_smoke_qm_periodic.py
            --curcuma $<TARGET_FILE:curcuma> --ref ${CMAKE_CURRENT_SOURCE_DIR}/reference.json --method ${_m})
        set_tests_properties(qm_periodic_npt_smoke_${_m} PROPERTIES TIMEOUT 3000 LABELS "qm_periodic")
    endforeach()
    foreach(_case water_c8 ammonia_ortho water_dimer_ortho)
        add_test(NAME qm_periodic_fd_${_case} COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/fd_qm_periodic.py
            --curcuma $<TARGET_FILE:curcuma> --ref ${CMAKE_CURRENT_SOURCE_DIR}/reference.json --case ${_case} "--extra=-threads 4")
        set_tests_properties(qm_periodic_fd_${_case} PROPERTIES TIMEOUT 3000 LABELS "qm_periodic")
    endforeach()
    # QM_PERIODIC GPU (Dec 2026, docs/QM_PERIODIC_2026-11.md section GPU): -gpu cuda against the CPU run of the same binary
    # (energy and gradient <= 1e-9, expected fallback categories only), device memory cap (counted fallbacks, CPU result),
    # -gpu_strict, and the FD gate of the assembled surface with -gpu cuda. Exit 77 (SKIP) without plugin or device.
    set(_GPU ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/gpu_cpu_qm_periodic.py --curcuma $<TARGET_FILE:curcuma>
        --ref ${CMAKE_CURRENT_SOURCE_DIR}/reference.json)
    set(_KSF --ks ${CMAKE_CURRENT_SOURCE_DIR}/reference_ks.json)
    set(_pbc_gpu cuda)   # Claude Generated (Jan 2027): the same gates on Intel GPUs in a SYCL-only build
    if(USE_SYCL AND NOT USE_CUDA)
        set(_pbc_gpu sycl)
    endif()
    add_test(NAME qm_periodic_gpu_super2_hf COMMAND ${_GPU} --case water_c6_super2 "--extra=-threads 4 -qm.pbc_k_screen 1e-10")
    add_test(NAME qm_periodic_gpu_dimer_packed COMMAND ${_GPU} --case water_dimer_ortho "--extra=-threads 4 -qm.pbc_storage packed"
        --expect-fallback qm_pbc_jk)
    add_test(NAME qm_periodic_gpu_dimer_dense COMMAND ${_GPU} --case water_dimer_ortho "--extra=-threads 4 -qm.pbc_storage dense"
        --expect-fallback qm_pbc_jk)
    add_test(NAME qm_periodic_gpu_ks_water_c8_b3lyp COMMAND ${_GPU} ${_KSF} --case water_c8_b3lyp "--extra=-threads 4 -qm.pbc_k_screen 1e-10")
    add_test(NAME qm_periodic_gpu_ks_amidogen_c8_uhf COMMAND ${_GPU} ${_KSF} --case amidogen_c8_uhf "--extra=-threads 4 -qm.pbc_k_screen 1e-10")
    add_test(NAME qm_periodic_gpu_memcap COMMAND ${_GPU} --case water_dimer_ortho
        "--extra=-threads 4 -qm.pbc_k_screen 1e-10 -qm.gpu_max_memory_mb 1" --expect-fallback qm_pbc_setup,qm_pbc_jk,qm_pbc_grad,qm_pbc_grad_dens)
    add_test(NAME qm_periodic_gpu_strict COMMAND ${_GPU} --case water_dimer_ortho "--extra=-threads 4 -qm.pbc_k_screen 1e-10 -qm.gpu_max_memory_mb 1" --strict)
    add_test(NAME qm_periodic_gpu_fd_water_dimer_ortho COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/fd_qm_periodic.py
        --curcuma $<TARGET_FILE:curcuma> --ref ${CMAKE_CURRENT_SOURCE_DIR}/reference.json --case water_dimer_ortho
        "--extra=-threads 4 -gpu ${_pbc_gpu} -qm.pbc_k_screen 1e-10")
    add_test(NAME qm_periodic_gpu_fd_amidogen_c8_uhf COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/fd_qm_periodic.py
        --curcuma $<TARGET_FILE:curcuma> --ref ${CMAKE_CURRENT_SOURCE_DIR}/reference.json ${_KSF} --case amidogen_c8_uhf
        "--extra=-threads 4 -gpu ${_pbc_gpu} -qm.pbc_k_screen 1e-10")
    set_tests_properties(qm_periodic_gpu_super2_hf qm_periodic_gpu_dimer_packed qm_periodic_gpu_dimer_dense qm_periodic_gpu_ks_water_c8_b3lyp
        qm_periodic_gpu_ks_amidogen_c8_uhf qm_periodic_gpu_memcap qm_periodic_gpu_strict qm_periodic_gpu_fd_water_dimer_ortho
        qm_periodic_gpu_fd_amidogen_c8_uhf PROPERTIES TIMEOUT 3000 LABELS "qm_periodic;qm_periodic_gpu;qm_gpu;gpu" SKIP_RETURN_CODE 77
        RESOURCE_LOCK gpu ENVIRONMENT "CURCUMA_TEST_GPU=${_pbc_gpu}")
endif()
