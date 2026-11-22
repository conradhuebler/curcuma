# -qm.ri_kernel classic|blocked (Claude Generated, Nov 2026; docs/QM_RI_KERNEL_2026-11.md): the blocked CPU RI-JK J/K
# loop on the stored packed FP64 tensor against the classic loop, same mathematics, other summation order.
#   qm_ri_kernel_default_<mol>    no flag == -qm.ri_kernel blocked -qm.ri_schedule dynamic (the default since Nov 8 2026),
#                                 every printed SCF line identical, E vs PySCF 1e-8
#   qm_ri_kernel_static_<mol>     -qm.ri_schedule static vs dynamic: |dE| <= 1e-10, static first build vs classic <= 1e-11,
#                                 unknown schedule name = error
#   qm_ri_kernel_guess_<mol>      -qm.scf_guess_idempotent false vs the default (auto): |dE| <= 1e-10, projection logged
#   qm_ri_kernel_energy_<mol>     blocked vs classic: first-build max|dJ|, max|dK| <= 1e-11, |dE| <= 1e-10 Eh, PySCF 1e-8
#   qm_ri_kernel_grad_<mol>       gradient blocked vs classic <= 1e-9 Eh/Bohr, vs the PySCF DF gradient <= 5e-10
#   qm_ri_kernel_repeat_benzene   blocked, 4 threads, twice: SCF lines and gradient file identical
#   qm_ri_kernel_threads_benzene  blocked at 1, 3, 8 threads vs 4: |dE| <= 1e-10, max|dg| <= 1e-9
#   qm_ri_kernel_fd_<mol>         assembled surface: -dump_gradient vs four-point central FD of -sp energies (root
#                                 CLAUDE.md gate), H2O (one row block) and benzene (three)
#   qm_ri_kernel_fd_tiles_benzene the same gate with -qm.ri_rank_tile 32 -qm.ri_colcompact true (tiled rank update, band row blocks, compact tensor)
#   qm_ri_kernel_unknown          -qm.ri_kernel foo fails loud
#   qm_ri_kernel_fitsolve         -qm.ri_fit_solve skip == all bitwise (SCF lines, first-build J/K hash) on a generated He120
#                                 chain with all-zero column chunks, default == compact bitwise (compact is the default
#                                 since Nov 19 2026), compact vs all |dE| <= 1e-10 Eh (docs/QM_RI_SETUP_2026-11.md)
#   qm_ri_kernel_3c_<mol>         -qm.ri_3c_kernel tables (default, Nov 22 2026; docs/QM_RI_SETUP_2026-11.md section 7) vs reference: the raw
#                                 3-index tensor element by element <= 1e-13 in def2-SVP, def2-TZVP and with cartesian functions,
#                                 |dE| <= 1e-10, gradient <= 1e-9, batched storage, ri-mp2, lmp2, He120 chain (screened blocks),
#                                 unknown name fails loud
#   qm_ri_kernel_colcompact_<mol> -qm.ri_colcompact (column-compact tensor, Nov 19 2026; docs/QM_RI_COLCOMPACT_2026-11.md): He120 chain
#                                 auto vs false |dE| <= 1e-10, compact first build vs classic <= 1e-11 at 1, 3, 4, 8 threads;
#                                 on <mol> true vs false: HF, B3LYP and UHF gradients <= 1e-9 Eh/Bohr, RI-MP2 and b2plyp on
#                                 the SCF tensor <= 1e-10 Eh, LMP2 <= 1e-9 Eh; true with the classic kernel warns, unknown name fails loud
#   qm_ri_kernel_rankupdate_<mol> -qm.ri_rank_tile / -qm.ri_row_blocks (Nov 20 2026; docs/QM_RI_RANKUPDATE_2026-11.md): He120 chain default vs
#                                 tile 0 + fixed blocks |dE| <= 1e-10, first build (default tile, tile 64) vs classic <= 1e-11 at 1, 3,
#                                 4, 8 threads, static schedule; on <mol> tile 32 vs 0: HF (packed, compact), B3LYP and UHF gradients
#                                 <= 1e-9 Eh/Bohr; a negative tile and an unknown block rule fail loud
#   qm_ri_kernel_opt_formaldehyde -opt -qm.ri jk -qm.ri_kernel blocked reaches the PySCF RI-JK minimum (qm_ri/check_qm_ri.py)
# benzene/def2-SVP (n = 114) runs three row blocks of 48, H2O and formaldehyde one or two.
# Run:  ctest -L qm_ri_kernel --output-on-failure
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
    set(_RK ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_qm_ri_kernel.py --curcuma $<TARGET_FILE:curcuma>)
    set(_rk_tests "")
    foreach(_mol H2O formaldehyde benzene)
        add_test(NAME qm_ri_kernel_default_${_mol} COMMAND ${_RK} --mol ${_mol} --check default)
        add_test(NAME qm_ri_kernel_energy_${_mol} COMMAND ${_RK} --mol ${_mol} --check energy)
        add_test(NAME qm_ri_kernel_grad_${_mol} COMMAND ${_RK} --mol ${_mol} --check gradient)
        add_test(NAME qm_ri_kernel_static_${_mol} COMMAND ${_RK} --mol ${_mol} --check static)
        add_test(NAME qm_ri_kernel_guess_${_mol} COMMAND ${_RK} --mol ${_mol} --check guess)
        list(APPEND _rk_tests qm_ri_kernel_default_${_mol} qm_ri_kernel_energy_${_mol} qm_ri_kernel_grad_${_mol}
            qm_ri_kernel_static_${_mol} qm_ri_kernel_guess_${_mol})
    endforeach()
    add_test(NAME qm_ri_kernel_repeat_benzene COMMAND ${_RK} --mol benzene --check repeat)
    add_test(NAME qm_ri_kernel_threads_benzene COMMAND ${_RK} --mol benzene --check threads --threads 1,3,8)
    add_test(NAME qm_ri_kernel_fd_H2O COMMAND ${_RK} --mol H2O --check fd)
    add_test(NAME qm_ri_kernel_fd_benzene COMMAND ${_RK} --mol benzene --check fd)
    # the same gate on the paths the default does not reach for these molecules: tiled rank update (four tiles), compact tensor, band row blocks
    add_test(NAME qm_ri_kernel_fd_tiles_benzene COMMAND ${_RK} --mol benzene --check fd "--extra=-qm.ri_rank_tile 32 -qm.ri_colcompact true"
        "--expect=row blocks (band)")
    add_test(NAME qm_ri_kernel_unknown COMMAND ${_RK} --mol H2O --check unknown)
    add_test(NAME qm_ri_kernel_fitsolve COMMAND ${_RK} --mol benzene --check fitsolve)
    add_test(NAME qm_ri_kernel_3c_H2O COMMAND ${_RK} --mol H2O --check kernel3c)
    add_test(NAME qm_ri_kernel_3c_formaldehyde COMMAND ${_RK} --mol formaldehyde --check kernel3c)
    add_test(NAME qm_ri_kernel_colcompact_formaldehyde COMMAND ${_RK} --mol formaldehyde --check colcompact)
    add_test(NAME qm_ri_kernel_colcompact_benzene COMMAND ${_RK} --mol benzene --check colcompact)
    add_test(NAME qm_ri_kernel_rankupdate_formaldehyde COMMAND ${_RK} --mol formaldehyde --check rankupdate)
    add_test(NAME qm_ri_kernel_rankupdate_benzene COMMAND ${_RK} --mol benzene --check rankupdate)
    # -opt uses the same J/K: the qm_ri optimisation check (PySCF RI-JK minimum, 1e-9 Eh, 1e-4 A) with the blocked kernel
    add_test(NAME qm_ri_kernel_opt_formaldehyde COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/../qm_ri/check_qm_ri.py
        --curcuma $<TARGET_FILE:curcuma> --ref ${CMAKE_CURRENT_SOURCE_DIR}/../qm_ri/reference.json --mol formaldehyde --ri jk --check opt
        "--extra=-qm.threads 4 -qm.ri_kernel blocked")
    list(APPEND _rk_tests qm_ri_kernel_repeat_benzene qm_ri_kernel_threads_benzene qm_ri_kernel_fd_H2O qm_ri_kernel_fd_benzene qm_ri_kernel_fd_tiles_benzene qm_ri_kernel_unknown
        qm_ri_kernel_3c_H2O qm_ri_kernel_3c_formaldehyde qm_ri_kernel_opt_formaldehyde qm_ri_kernel_fitsolve qm_ri_kernel_colcompact_formaldehyde qm_ri_kernel_colcompact_benzene
        qm_ri_kernel_rankupdate_formaldehyde qm_ri_kernel_rankupdate_benzene)
    set_tests_properties(${_rk_tests} PROPERTIES TIMEOUT 900 LABELS "qm_ri_kernel")
endif()
