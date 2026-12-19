# -qm.ri_k_local (Claude Generated, Nov 21 2026; docs/QM_RI_LOCALK_2026-11.md): local RI-K with a selection fixed after the
# first SCF builds, an APPROXIMATION and opt-in (default off). AI-generated, machine-tested only.
#   qm_ri_localk_default_<mol>     no flag == -qm.ri_k_local false, every printed SCF line identical, local path not run
#   qm_ri_localk_keepall_<mol>     tau 0 (every block kept): kernel vs the plain reference and vs the dense K <= 1e-12
#                                  (CURCUMA_QM_RI_LOCALK_CHECK=1), |dE| vs dense RI-JK <= 1e-10 Eh, same iterations
#                                  keepall and select (Nov 23 2026): the staged dense build (localKDense) vs
#                                  buildStoredBlocked, also for a made-up factor with negative columns, K <= 1e-12, J <= 1e-10
#   qm_ri_localk_select_peo8       tau 1e-4 (blocks dropped, required): kernel vs the reference with the same blocks
#                                  set to zero <= 1e-12
#   qm_ri_localk_energy_peo8       tau 1e-6: |dE| <= 5e-7 Eh/atom vs dense RI-JK, iterations <= dense + 1
#   qm_ri_localk_energy_t5_peo8    tau 1e-5, blocks dropped (required): the same limits
#   qm_ri_localk_b3lyp_peo8        b3lyp, tau 1e-5: the same limits against dense RI-JK b3lyp
#   qm_ri_localk_tzvp_glc          methyl glucopyranoside def2-TZVP, tau 1e-5, scf_threshold 1e-8 (at 1e-10 the DENSE RI-JK of this
#                                  system already sits on its rounding floor, dP ~1.3e-10, and stops after 36-45 iterations
#                                  by chance, with or without the option): the same limits (a def2-TZVP run; the chain
#                                  C16H34/def2-TZVP on which the INACTIVE occ-RI-K failed is in the doc, not in ctest)
#   qm_ri_localk_cluster_uw        urea3-water8 cluster, tau 1e-5: the same limits (a 3D hydrogen-bonded system)
#   qm_ri_localk_repeat_peo8       4 threads twice, SCF lines identical
#   qm_ri_localk_threads_peo8      1, 3, 8 threads vs 4: |dE| <= 1e-9 Eh
#   qm_ri_localk_fd_uw             finite-difference gate of the assembled surface (root CLAUDE.md): -dump_gradient vs four-point FD
#                                  of the energies with the switch on, urea3-water8, tau 1e-6, 2 coordinates, limit 1e-6 Eh/Angstrom
#                                  (K5 of the project); the gradient is that of the dense RI energy, see the doc, section 5
#   qm_ri_localk_invalid           open shell, ri-mp2, b2plyp, -qm.ri j/off, -qm.ri_colcompact false, bad values fail loud;
#                                  the gradient is refused above tau 1e-6 and warned about at 1e-6; a pure functional warns
# Lever 1 (Nov 21 2026, doc section 10): -qm.ri_k_loc pm|pm_mulliken|boys|cholesky and -qm.ri_k_blocks group|atom
# Default of -qm.ri_k_loc is boys since Nov 22 2026 (doc section 12): every case without --loc runs Boys orbitals; the
# former *_boys_* twins of such cases now pass --loc pm and are named *_pm_*.
#   qm_ri_localk_keepall_atom_peo8   single-atom AO blocks, tau 0: kernel vs the reference and the dense K <= 1e-12
#   qm_ri_localk_select_atom_peo8    single-atom AO blocks, tau 1e-4 (blocks dropped): kernel vs the reference <= 1e-12
#   qm_ri_localk_energy_pm_peo8      coefficient Pipek-Mezey orbitals (the default until Nov 22 2026), tau 1e-6: the limits
#   qm_ri_localk_energy_pmm_atom_uw  Mulliken Pipek-Mezey + atom blocks, urea3-water8, tau 1e-5: the same limits
#   qm_ri_localk_energy_chol_peo8    Cholesky orbitals (no rotation), tau 1e-5: the same limits
#   qm_ri_localk_repeat_pm_peo8      coefficient Pipek-Mezey, 4 threads twice: SCF lines identical
#   qm_ri_localk_fd_pm_uw            the finite-difference gate with coefficient Pipek-Mezey orbitals, tau 1e-6, 2 coordinates
#   (qm_ri_localk_invalid also covers unknown values of both switches and the warning without -qm.ri_k_local)
# Lever 3 (Nov 22 2026, doc section 11): -qm.ri_k_polish true (dense polish; result = the dense RI-JK)
#   qm_ri_localk_polish_peo8         tau 1e-5, blocks dropped: |E - E(dense RI-JK)| <= 1e-9 Eh and the gradient within 2e-7
#                                    Eh/Angstrom of the dense RI gradient, the polish ran, no gradient warning
#   qm_ri_localk_polish_pm_uw        the same with coefficient Pipek-Mezey orbitals on urea3-water8
#   qm_ri_localk_polish_b3lyp_peo8   the same with b3lyp
#   qm_ri_localk_fd_polish_uw        the finite-difference gate of the polished surface at tau 1e-5 (where the gate fails
#                                    without the polish), Boys, 2 coordinates, limit 1e-6 Eh/Angstrom
#   qm_ri_localk_repeat_polish_peo8  4 threads twice with the polish: SCF lines identical
#   (qm_ri_localk_invalid also covers: gradient at tau 1e-5 returned with the polish, -qm.ri_k_polish without the switch warns)
# Kernel work (Nov 22 2026, doc section 12): tile order of the compact columns, staging split by triangle, J summed in the
# batches, in-place pair kernel. The keepall/select cases above check K and (new) J = sum_Q g_Q B^Q of the first local build.
#   qm_ri_localk_select_uw           urea3-water8 (3D cluster: the common orbitals of a block pair are rarely one run, so
#                                    the in-place pair kernel runs), tau 1e-5, blocks dropped: kernel vs the reference
#                                    <= 1e-12, J vs the plain sum <= 1e-10
#   qm_ri_localk_select_t3_peo8      PEO8, tau 1e-3 (far beyond any useful value; 11 % of the (aux group, AO block) pairs
#                                    then keep no orbital at all): the J of blocks that are not staged, same limits
# Not tested here (doc): timings, larger systems, other elements than H, C, N, O.
# Run:  ctest -L qm_ri_localk --output-on-failure
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
    curcuma_structure_path(peo8-chain.h-capped _rl_peo8)
    set(_rl_benzene ${CMAKE_CURRENT_SOURCE_DIR}/../qm_hf3c/benzene.xyz)
    curcuma_structure_path(methyl-a-d-glucopyranoside _rl_glc)
    curcuma_structure_path(urea3-water8.gfn2-relaxed _rl_uw)
    set(_RL ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_qm_ri_localk.py --curcuma $<TARGET_FILE:curcuma>)
    set(_rl_tests "")
    foreach(_case benzene peo8)
        add_test(NAME qm_ri_localk_default_${_case} COMMAND ${_RL} --xyz ${_rl_${_case}} --check default)
        add_test(NAME qm_ri_localk_keepall_${_case} COMMAND ${_RL} --xyz ${_rl_${_case}} --check keepall)
        list(APPEND _rl_tests qm_ri_localk_default_${_case} qm_ri_localk_keepall_${_case})
    endforeach()
    add_test(NAME qm_ri_localk_select_peo8 COMMAND ${_RL} --xyz ${_rl_peo8} --check select --tau 1e-4 --need-drop)
    add_test(NAME qm_ri_localk_select_uw COMMAND ${_RL} --xyz ${_rl_uw} --check select --tau 1e-5 --need-drop)
    add_test(NAME qm_ri_localk_select_t3_peo8 COMMAND ${_RL} --xyz ${_rl_peo8} --check select --tau 1e-3 --need-drop)
    add_test(NAME qm_ri_localk_energy_peo8 COMMAND ${_RL} --xyz ${_rl_peo8} --check energy --tau 1e-6)
    add_test(NAME qm_ri_localk_energy_t5_peo8 COMMAND ${_RL} --xyz ${_rl_peo8} --check energy --tau 1e-5 --need-drop)
    add_test(NAME qm_ri_localk_b3lyp_peo8 COMMAND ${_RL} --xyz ${_rl_peo8} --check energy --tau 1e-5 --method b3lyp)
    add_test(NAME qm_ri_localk_tzvp_glc COMMAND ${_RL} --xyz ${_rl_glc} --check energy --tau 1e-5 --basis def2-TZVP --scf-threshold 1e-8)
    add_test(NAME qm_ri_localk_cluster_uw COMMAND ${_RL} --xyz ${_rl_uw} --check energy --tau 1e-5 --need-drop)
    add_test(NAME qm_ri_localk_repeat_peo8 COMMAND ${_RL} --xyz ${_rl_peo8} --check repeat --tau 1e-5)
    add_test(NAME qm_ri_localk_threads_peo8 COMMAND ${_RL} --xyz ${_rl_peo8} --check threads --tau 1e-5)
    add_test(NAME qm_ri_localk_fd_uw COMMAND ${_RL} --xyz ${_rl_uw} --check fd --tau 1e-6 --ncoord 2)
    add_test(NAME qm_ri_localk_invalid COMMAND ${_RL} --xyz ${_rl_benzene} --check invalid)
    add_test(NAME qm_ri_localk_keepall_atom_peo8 COMMAND ${_RL} --xyz ${_rl_peo8} --check keepall --blocks atom)
    add_test(NAME qm_ri_localk_select_atom_peo8 COMMAND ${_RL} --xyz ${_rl_peo8} --check select --tau 1e-4 --need-drop --blocks atom)
    add_test(NAME qm_ri_localk_energy_pm_peo8 COMMAND ${_RL} --xyz ${_rl_peo8} --check energy --tau 1e-6 --loc pm)
    add_test(NAME qm_ri_localk_energy_pmm_atom_uw COMMAND ${_RL} --xyz ${_rl_uw} --check energy --tau 1e-5 --need-drop --loc pm_mulliken --blocks atom)
    add_test(NAME qm_ri_localk_energy_chol_peo8 COMMAND ${_RL} --xyz ${_rl_peo8} --check energy --tau 1e-5 --need-drop --loc cholesky)
    add_test(NAME qm_ri_localk_repeat_pm_peo8 COMMAND ${_RL} --xyz ${_rl_peo8} --check repeat --tau 1e-5 --loc pm)
    add_test(NAME qm_ri_localk_fd_pm_uw COMMAND ${_RL} --xyz ${_rl_uw} --check fd --tau 1e-6 --ncoord 2 --loc pm)
    list(APPEND _rl_tests qm_ri_localk_keepall_atom_peo8 qm_ri_localk_select_atom_peo8 qm_ri_localk_energy_pm_peo8
        qm_ri_localk_energy_pmm_atom_uw qm_ri_localk_energy_chol_peo8 qm_ri_localk_repeat_pm_peo8 qm_ri_localk_fd_pm_uw)
    add_test(NAME qm_ri_localk_polish_peo8 COMMAND ${_RL} --xyz ${_rl_peo8} --check polish --tau 1e-5 --need-drop)
    add_test(NAME qm_ri_localk_polish_pm_uw COMMAND ${_RL} --xyz ${_rl_uw} --check polish --tau 1e-5 --need-drop --loc pm)
    add_test(NAME qm_ri_localk_polish_b3lyp_peo8 COMMAND ${_RL} --xyz ${_rl_peo8} --check polish --tau 1e-5 --method b3lyp)
    add_test(NAME qm_ri_localk_fd_polish_uw COMMAND ${_RL} --xyz ${_rl_uw} --check fd --tau 1e-5 --ncoord 2 --polish)
    add_test(NAME qm_ri_localk_repeat_polish_peo8 COMMAND ${_RL} --xyz ${_rl_peo8} --check repeat --tau 1e-5 --polish)
    list(APPEND _rl_tests qm_ri_localk_polish_peo8 qm_ri_localk_polish_pm_uw qm_ri_localk_polish_b3lyp_peo8 qm_ri_localk_fd_polish_uw
        qm_ri_localk_repeat_polish_peo8)
    list(APPEND _rl_tests qm_ri_localk_select_uw qm_ri_localk_select_t3_peo8 qm_ri_localk_select_peo8 qm_ri_localk_energy_peo8 qm_ri_localk_energy_t5_peo8 qm_ri_localk_b3lyp_peo8
        qm_ri_localk_tzvp_glc qm_ri_localk_cluster_uw qm_ri_localk_fd_uw qm_ri_localk_repeat_peo8 qm_ri_localk_threads_peo8 qm_ri_localk_invalid)
    set_tests_properties(${_rl_tests} PROPERTIES TIMEOUT 1800 LABELS "qm_ri_localk")
endif()
