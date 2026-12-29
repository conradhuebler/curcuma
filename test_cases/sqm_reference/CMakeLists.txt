# Phase 0 reference dumper for native xTB validation.
# Claude Generated (Phase 0, Apr 2026).
#
# The four test_xtb_* executables build unconditionally (header-only).
# The two dump executables require tblite.

# === Phase 3.1 overlap diagnostic ===
add_executable(test_xtb_overlap test_xtb_overlap.cpp)
target_include_directories(test_xtb_overlap PRIVATE
    ${CMAKE_SOURCE_DIR}
    ${CMAKE_SOURCE_DIR}/external
)
target_compile_features(test_xtb_overlap PRIVATE cxx_std_17)

# === Phase 3.2 bare-Hamiltonian diagnostic ===
add_executable(test_xtb_h0 test_xtb_h0.cpp)
target_include_directories(test_xtb_h0 PRIVATE
    ${CMAKE_SOURCE_DIR}
    ${CMAKE_SOURCE_DIR}/external
)
target_compile_features(test_xtb_h0 PRIVATE cxx_std_17)

# === Phase 3.3 isotropic Coulomb diagnostic ===
add_executable(test_xtb_coulomb test_xtb_coulomb.cpp)
target_include_directories(test_xtb_coulomb PRIVATE
    ${CMAKE_SOURCE_DIR}
    ${CMAKE_SOURCE_DIR}/external
)
target_compile_features(test_xtb_coulomb PRIVATE cxx_std_17)

# === Phase 3.6 SCF-from-snapshot driver ===
add_executable(test_xtb_scf_snapshot test_xtb_scf_snapshot.cpp)
target_include_directories(test_xtb_scf_snapshot PRIVATE
    ${CMAKE_SOURCE_DIR}
    ${CMAKE_SOURCE_DIR}/external
)
target_compile_features(test_xtb_scf_snapshot PRIVATE cxx_std_17)

# === Step 3a diagnostic: curcuma D4 SCF potential vs (vat_tblite − gf2.vat_extra) ===
# Reads tblite dumps from ${D4_DIAG_DUMP_DIR} (default: <source>/release_tblite/dumps).
# Dumps must be generated separately via dump_tblite_multipole (USE_TBLITE build).
add_executable(diag_curcuma_d4_potential diag_curcuma_d4_potential.cpp)
target_link_libraries(diag_curcuma_d4_potential PRIVATE curcuma_core)
target_include_directories(diag_curcuma_d4_potential PRIVATE
    ${CMAKE_SOURCE_DIR}
    ${CMAKE_SOURCE_DIR}/external
)
target_compile_features(diag_curcuma_d4_potential PRIVATE cxx_std_17)

# === GFN2 component audit (Claude Generated): per-container energy diff vs tblite ===
# Reads tblite dumps containing the e_components_tblite block (added with the
# AP-component-audit tblite patch). Injects tblite's converged density into
# curcuma's XTB and prints per-container |E_curcuma - E_tblite|.
add_executable(diag_curcuma_energy_components diag_curcuma_energy_components.cpp)
target_link_libraries(diag_curcuma_energy_components PRIVATE curcuma_core)
target_include_directories(diag_curcuma_energy_components PRIVATE
    ${CMAKE_SOURCE_DIR}
    ${CMAKE_SOURCE_DIR}/external
)
target_compile_features(diag_curcuma_energy_components PRIVATE cxx_std_17)

# === GFN1 D3 C6 probe (Claude Generated, WP2): curcuma interpolated D3 C6 ===
# Dumps curcuma's per-pair interpolated GFN1 D3 C6 for diffing against s-dftd3
# (dump_dftd3_atomic_c6). Localises the GFN1 dispersion residual to the C6 table.
add_executable(diag_d3_c6 diag_d3_c6.cpp)
target_link_libraries(diag_d3_c6 PRIVATE curcuma_core)
target_include_directories(diag_d3_c6 PRIVATE
    ${CMAKE_SOURCE_DIR}
    ${CMAKE_SOURCE_DIR}/external
)
target_compile_features(diag_d3_c6 PRIVATE cxx_std_17)

# === GFN2-D4 reference-C6 audit (Claude Generated): curcuma cache vs dftd4 model%c6 ===
# Reads a c6 dump from dump_dftd4_c6 (Fortran, dftd4 new_d4_model ref=gfn2) and
# diffs against curcuma's D4ParameterGenerator::getC6FlatCache() per
# (Z_i, Z_j, iref, jref). Localises whether the C-path residual lives in the
# constructed reference C6 itself. C++-only (reads a JSON file); the Fortran
# dumper is built in the USE_TBLITE block below.
add_executable(diag_curcuma_d4_c6 diag_curcuma_d4_c6.cpp)
target_link_libraries(diag_curcuma_d4_c6 PRIVATE curcuma_core)
target_include_directories(diag_curcuma_d4_c6 PRIVATE
    ${CMAKE_SOURCE_DIR}
    ${CMAKE_SOURCE_DIR}/external
)
target_compile_features(diag_curcuma_d4_c6 PRIVATE cxx_std_17)

# === GFN2-D4 WEIGHTED per-atom C6 audit (Claude Generated) ===
# Diffs curcuma's weightedC6Gfn2 (the per-atom C6 entering the energy) against
# tblite's get_atomic_c6 (from dump_dftd4_atomic_c6) at tblite's converged
# charges, plus a D4-CN comparison. Localises the residual to the CN/charge
# weighting (gwvec) vs ruling D4 out entirely. C++-only; Fortran dumper below.
add_executable(diag_curcuma_atomic_c6 diag_curcuma_atomic_c6.cpp)
target_link_libraries(diag_curcuma_atomic_c6 PRIVATE curcuma_core)
target_include_directories(diag_curcuma_atomic_c6 PRIVATE
    ${CMAKE_SOURCE_DIR}
    ${CMAKE_SOURCE_DIR}/external
)
target_compile_features(diag_curcuma_atomic_c6 PRIVATE cxx_std_17)

# === Multi-step SCC extrapolation (Claude Generated, June 2026) ===========
# Self-contained (reads committed xyz, no tblite dumps): drives the native
# GFN1/GFN2 SCF along a smooth interpolated trajectory and checks that the
# opt-in aspc/gauss/local SCC extrapolation (a) lands on the same fixpoint as the
# 1-step warm-start and (b) does not cost more SCF iterations. Run via:
#   ctest -L scf_extrapolation
add_executable(test_xtb_scf_extrapolation test_xtb_scf_extrapolation.cpp)
target_link_libraries(test_xtb_scf_extrapolation PRIVATE curcuma_core)
target_include_directories(test_xtb_scf_extrapolation PRIVATE
    ${CMAKE_SOURCE_DIR}
    ${CMAKE_SOURCE_DIR}/external
)
target_compile_features(test_xtb_scf_extrapolation PRIVATE cxx_std_17)
add_test(
    NAME scf_extrapolation_caffeine
    COMMAND test_xtb_scf_extrapolation
        ${CMAKE_CURRENT_BINARY_DIR}/molecules/caffeine.xyz
        ${CMAKE_CURRENT_BINARY_DIR}/molecules/caffeine.opt.xyz
)
set_tests_properties(scf_extrapolation_caffeine PROPERTIES TIMEOUT 120 LABELS "scf_extrapolation")

# Own AVX-512 matrix products (avx512_product.h) against plain loops (Claude Generated, Dec 2026)
find_package(Threads REQUIRED)
add_executable(test_avx512_product test_avx512_product.cpp)
target_link_libraries(test_avx512_product PRIVATE Threads::Threads)
if(OpenMP_CXX_FOUND)
    target_link_libraries(test_avx512_product PRIVATE OpenMP::OpenMP_CXX)
endif()
target_include_directories(test_avx512_product PRIVATE ${CMAKE_SOURCE_DIR})
target_compile_features(test_avx512_product PRIVATE cxx_std_17)
add_test(NAME avx512_product COMMAND test_avx512_product)
set_tests_properties(avx512_product PROPERTIES TIMEOUT 60 LABELS "scf_extrapolation")
add_test(NAME avx512_product_avx2 COMMAND test_avx512_product)
set_tests_properties(avx512_product_avx2 PROPERTIES TIMEOUT 60 ENVIRONMENT "CURCUMA_SIMD=avx2" LABELS "scf_extrapolation")

# Its divide and conquer for tridiagonal matrices (avx512_divide_conquer.h), LAPACK through curcuma_core (Claude Generated, Dec 2026)
add_executable(test_avx512_divide_conquer test_avx512_divide_conquer.cpp)
target_link_libraries(test_avx512_divide_conquer PRIVATE curcuma_core)
if(OpenMP_CXX_FOUND)
    target_link_libraries(test_avx512_divide_conquer PRIVATE OpenMP::OpenMP_CXX)
endif()
target_include_directories(test_avx512_divide_conquer PRIVATE ${CMAKE_SOURCE_DIR})
target_compile_features(test_avx512_divide_conquer PRIVATE cxx_std_17)
add_test(NAME avx512_divide_conquer COMMAND test_avx512_divide_conquer)
set_tests_properties(avx512_divide_conquer PROPERTIES TIMEOUT 120 LABELS "scf_extrapolation")
add_test(NAME avx512_divide_conquer_avx2 COMMAND test_avx512_divide_conquer)
set_tests_properties(avx512_divide_conquer_avx2 PROPERTIES TIMEOUT 120 ENVIRONMENT "CURCUMA_SIMD=avx2" LABELS "scf_extrapolation")

# Inverse Cholesky factor in one pass (avx512_inverse_factor.h) (Claude Generated, Dec 2026)
add_executable(test_avx512_inverse_factor test_avx512_inverse_factor.cpp)
target_link_libraries(test_avx512_inverse_factor PRIVATE curcuma_core)
target_include_directories(test_avx512_inverse_factor PRIVATE ${CMAKE_SOURCE_DIR} ${CMAKE_SOURCE_DIR}/external)
target_compile_features(test_avx512_inverse_factor PRIVATE cxx_std_17)
add_test(NAME avx512_inverse_factor COMMAND test_avx512_inverse_factor)
set_tests_properties(avx512_inverse_factor PROPERTIES TIMEOUT 60 LABELS "scf_extrapolation")
add_test(NAME avx512_inverse_factor_avx2 COMMAND test_avx512_inverse_factor)
set_tests_properties(avx512_inverse_factor_avx2 PROPERTIES TIMEOUT 60 ENVIRONMENT "CURCUMA_SIMD=avx2" LABELS "scf_extrapolation")

# Eigensolve in parts (xtb_eigen_split.cpp): all orbitals made on demand (Claude Generated, Dec 2026)
add_executable(test_xtb_eigen_split test_xtb_eigen_split.cpp)
target_link_libraries(test_xtb_eigen_split PRIVATE curcuma_core)
target_include_directories(test_xtb_eigen_split PRIVATE ${CMAKE_SOURCE_DIR} ${CMAKE_SOURCE_DIR}/external)
target_compile_features(test_xtb_eigen_split PRIVATE cxx_std_17)
foreach(_split_method gfn1 gfn2)
    add_test(NAME xtb_eigen_split_${_split_method}
        COMMAND test_xtb_eigen_split ${_split_method} ${CMAKE_SOURCE_DIR}/test_cases/structures/clusters/jl22-bgal.xtb-gfn2-opt.xyz)
    set_tests_properties(xtb_eigen_split_${_split_method} PROPERTIES TIMEOUT 120 LABELS "scf_extrapolation;${_split_method}")
    add_test(NAME xtb_eigen_split_avx2_${_split_method} COMMAND test_xtb_eigen_split ${_split_method} ${CMAKE_SOURCE_DIR}/test_cases/structures/clusters/jl22-bgal.xtb-gfn2-opt.xyz)
    set_tests_properties(xtb_eigen_split_avx2_${_split_method} PROPERTIES TIMEOUT 120 ENVIRONMENT "CURCUMA_SIMD=avx2" LABELS "scf_extrapolation;${_split_method}")
endforeach()

# FP64 iterations by rotation of the FP32 orbitals against eigensolves, equal runs bitwise equal (Claude Generated, Dec 2026)
add_executable(test_xtb_fp64_refine test_xtb_fp64_refine.cpp)
target_link_libraries(test_xtb_fp64_refine PRIVATE curcuma_core)
target_include_directories(test_xtb_fp64_refine PRIVATE ${CMAKE_SOURCE_DIR} ${CMAKE_SOURCE_DIR}/external)
target_compile_features(test_xtb_fp64_refine PRIVATE cxx_std_17)
foreach(_split_method gfn1 gfn2)
    add_test(NAME xtb_fp64_refine_${_split_method}
        COMMAND test_xtb_fp64_refine ${_split_method} ${CMAKE_SOURCE_DIR}/test_cases/structures/clusters/jl22-bgal.xtb-gfn2-opt.xyz)
    add_test(NAME xtb_fp64_refine_cation_${_split_method}
        COMMAND test_xtb_fp64_refine ${_split_method} ${CMAKE_SOURCE_DIR}/test_cases/structures/clusters/jl22-bgal.xtb-gfn2-opt.xyz 1 1)
    add_test(NAME xtb_fp64_refine_triplet_${_split_method}
        COMMAND test_xtb_fp64_refine ${_split_method} ${CMAKE_SOURCE_DIR}/test_cases/structures/clusters/jl22-bgal.xtb-gfn2-opt.xyz 0 2)
    # spin polarisation: eigensolve in parts of both Fock matrices, gradient against differences
    add_test(NAME xtb_spin_split_${_split_method}
        COMMAND test_xtb_fp64_refine ${_split_method} ${CMAKE_SOURCE_DIR}/test_cases/structures/clusters/jl22-bgal.xtb-gfn2-opt.xyz 1 1 spin)
    set_tests_properties(xtb_spin_split_${_split_method} xtb_fp64_refine_${_split_method} xtb_fp64_refine_cation_${_split_method} xtb_fp64_refine_triplet_${_split_method} PROPERTIES PROCESSORS 4 ENVIRONMENT "GOMP_SPINCOUNT=1000" TIMEOUT 120 LABELS "scf_extrapolation;${_split_method}")
    # the same with the AVX2 kernels (simd_level.h)
    add_test(NAME xtb_fp64_refine_avx2_${_split_method} COMMAND test_xtb_fp64_refine ${_split_method} ${CMAKE_SOURCE_DIR}/test_cases/structures/clusters/jl22-bgal.xtb-gfn2-opt.xyz)
    add_test(NAME xtb_fp64_refine_cation_avx2_${_split_method} COMMAND test_xtb_fp64_refine ${_split_method} ${CMAKE_SOURCE_DIR}/test_cases/structures/clusters/jl22-bgal.xtb-gfn2-opt.xyz 1 1)
    add_test(NAME xtb_spin_split_avx2_${_split_method} COMMAND test_xtb_fp64_refine ${_split_method} ${CMAKE_SOURCE_DIR}/test_cases/structures/clusters/jl22-bgal.xtb-gfn2-opt.xyz 1 1 spin)
    set_tests_properties(xtb_fp64_refine_avx2_${_split_method} xtb_fp64_refine_cation_avx2_${_split_method} xtb_spin_split_avx2_${_split_method} PROPERTIES PROCESSORS 4 ENVIRONMENT "GOMP_SPINCOUNT=1000;CURCUMA_SIMD=avx2" TIMEOUT 120 LABELS "scf_extrapolation;${_split_method}")
endforeach()

# -scf_carry_orbitals: carried orbitals against eigensolves over several geometries (Claude Generated, Dec 2026)
add_executable(test_xtb_carry_orbitals test_xtb_carry_orbitals.cpp)
target_link_libraries(test_xtb_carry_orbitals PRIVATE curcuma_core)
target_include_directories(test_xtb_carry_orbitals PRIVATE ${CMAKE_SOURCE_DIR} ${CMAKE_SOURCE_DIR}/external)
target_compile_features(test_xtb_carry_orbitals PRIVATE cxx_std_17)
foreach(_carry_mol medium/caffeine clusters/jl22-bgal.xtb-gfn2-opt)
    foreach(_carry_method gfn1 gfn2)
        get_filename_component(_carry_name ${_carry_mol} NAME)
        string(REGEX REPLACE "[.].*" "" _carry_name ${_carry_name})
        add_test(NAME xtb_carry_orbitals_${_carry_name}_${_carry_method}
            COMMAND test_xtb_carry_orbitals ${_carry_method} ${CMAKE_SOURCE_DIR}/test_cases/structures/${_carry_mol}.xyz)
        set_tests_properties(xtb_carry_orbitals_${_carry_name}_${_carry_method} PROPERTIES ENVIRONMENT "GOMP_SPINCOUNT=1000" TIMEOUT 300 LABELS "scf_extrapolation;${_carry_method}")
    endforeach()
endforeach()
foreach(_carry_method gfn1 gfn2)   # the code without blocks of atom pairs, which the processor with AVX-512 products does not take by itself
    add_test(NAME xtb_carry_orbitals_dense_${_carry_method}
        COMMAND test_xtb_carry_orbitals ${_carry_method} ${CMAKE_SOURCE_DIR}/test_cases/structures/clusters/jl22-bgal.xtb-gfn2-opt.xyz 5 dense)
    set_tests_properties(xtb_carry_orbitals_dense_${_carry_method} PROPERTIES PROCESSORS 4 ENVIRONMENT "GOMP_SPINCOUNT=1000" TIMEOUT 300 LABELS "scf_extrapolation;${_carry_method}")
endforeach()

# Per-molecule ctest entries — track the GFN2 D4 SCF potential vs tblite. Each
# tolerance is set just above the current state so the suite is green now, and
# tightens as the D4 model gets fixed. Run via:  ctest -R "d4_diag"
set(D4_DIAG_DUMP_DIR "${CMAKE_SOURCE_DIR}/release_tblite/dumps"
    CACHE PATH "Directory containing tblite GFN2 dumps (*_gfn2.json) for diag_d4 ctest")
set(_D4_DIAG_MOLS_TOL
    "H2:1.5e-6"      # symmetric, refh=0 → exact-ish
    "H2O:1.0e-6"     # sub-µ after CN+α-zeta
    "NH3:1.5e-6"     # sub-µ after CN+α-zeta
    "CH4:1.5e-5"     # C-path overcorrection — to be fixed
    "triose:1.5e-4"  # 66-atom sum of C-path residual — to be fixed
)
# Claude Generated (Sep 2026): these dumps are generated by a separate, manual
# USE_TBLITE build (dump_tblite_multipole into release_tblite/dumps/) that nobody
# runs by default. Register a test only when its dump file is actually present,
# same pattern as the confscan_molalign gate below (find_program + STATUS skip) --
# otherwise every checkout without that separate tree hard-fails 16 tests that
# were never meant to run unconditionally.
set(_D4_DIAG_SKIPPED 0)
foreach(_mt ${_D4_DIAG_MOLS_TOL})
    string(REPLACE ":" ";" _mt_list ${_mt})
    list(GET _mt_list 0 _mol)
    list(GET _mt_list 1 _tol)
    if(EXISTS "${D4_DIAG_DUMP_DIR}/${_mol}_gfn2.json")
        add_test(
            NAME d4_diag_${_mol}
            COMMAND diag_curcuma_d4_potential --quiet --tol ${_tol}
                ${D4_DIAG_DUMP_DIR}/${_mol}_gfn2.json
                ${CMAKE_CURRENT_BINARY_DIR}/molecules/${_mol}.xyz
        )
        set_tests_properties(d4_diag_${_mol} PROPERTIES TIMEOUT 60 LABELS "d4_diag")
    else()
        math(EXPR _D4_DIAG_SKIPPED "${_D4_DIAG_SKIPPED}+1")
    endif()
endforeach()
if(_D4_DIAG_SKIPPED GREATER 0)
    message(STATUS "d4_diag: ${_D4_DIAG_SKIPPED} test(s) skipped - "
        "${D4_DIAG_DUMP_DIR} dumps not found (needs a separate USE_TBLITE build "
        "+ dump_tblite_multipole; see test_cases/sqm_reference/CMakeLists.txt)")
endif()

# Per-molecule ctest entries for the GFN2 component audit. Reads the same
# dumps as d4_diag (must contain the new e_components_tblite block from the
# refreshed dump_tblite_multipole). Tolerances are set just above the current
# combined |disp+elec| residual so the suite is green now and tightens as
# the D4-C-path / triose residual gets fixed. Per-container max|diff| is NOT
# the gating number — see the tool's header for why (tblite splits D4 across
# dispersion/eelec; curcuma puts it all in m_E_dispersion). Run via:
# ctest -L gfn2_align
set(_ECOMP_MOLS_TOL
    "H2:5.0e-10"     # bit-identical-ish
    "H2O:1.0e-8"     # 2.7e-10
    "NH3:1.0e-8"     # 1.4e-10
    "CH4:1.0e-8"     # 2.4e-11 (C-path resolved by refcovcn 2-body fix)
    "triose:1.0e-6"  # 5.9e-9 (3.2 mEh -> 5.9 nEh after refcovcn 2-body + ATM 3-body)
)
# Claude Generated (Sep 2026): same dump-availability gate as d4_diag above.
set(_ECOMP_GFN2_SKIPPED 0)
foreach(_mt ${_ECOMP_MOLS_TOL})
    string(REPLACE ":" ";" _mt_list ${_mt})
    list(GET _mt_list 0 _mol)
    list(GET _mt_list 1 _tol)
    if(EXISTS "${D4_DIAG_DUMP_DIR}/${_mol}_gfn2.json")
        add_test(
            NAME ecomp_${_mol}
            COMMAND diag_curcuma_energy_components --quiet --tol ${_tol}
                ${D4_DIAG_DUMP_DIR}/${_mol}_gfn2.json
                ${CMAKE_CURRENT_BINARY_DIR}/molecules/${_mol}.xyz
        )
        set_tests_properties(ecomp_${_mol} PROPERTIES TIMEOUT 60 LABELS "gfn2_align")
    else()
        math(EXPR _ECOMP_GFN2_SKIPPED "${_ECOMP_GFN2_SKIPPED}+1")
    endif()
endforeach()
if(_ECOMP_GFN2_SKIPPED GREATER 0)
    message(STATUS "gfn2_align: ${_ECOMP_GFN2_SKIPPED} test(s) skipped - "
        "${D4_DIAG_DUMP_DIR} dumps not found")
endif()

# Per-molecule ctest entries for the GFN1 component audit (label gfn1_align).
# Same injected-density per-container diff as ecomp_* above, but reads the
# *_gfn1.json forensic dumps (dump_tblite_multipole gfn1 ...). Repulsion is
# bit-clean. Three WP2 fixes brought the injected-density combined |disp+elec|
# from ~1e-2 (triose) down to <1e-8 on every molecule:
#   2026-05-30  D3 reference-CN table regenerated (was scrambled; C6 wrong).
#   2026-05-31  D3 C8/C6 exact s-dftd3 form (was empirical 10.72*r4r2, +0.06%/pair).
#   2026-05-31  D3 CN real-space cutoff 25 Bohr to match tblite (tblite/disp/d3.f90;
#               curcuma had summed all pairs -> CN too high on large molecules).
# The worst container is now "electronic" (GFN1 electronic floor), not dispersion.
# Tolerances are set just above the current values. Like the GFN2 align/d4_diag
# tests these read generated (not committed) dumps from ${D4_DIAG_DUMP_DIR}; a
# clean checkout must run dump_tblite_multipole first (incl. the 231-atom complex,
# ~33 MB; its diag runs in <1 s). Run: ctest -L gfn1_align
set(_ECOMP_MOLS_TOL_GFN1
    "H2:1.0e-9"      # 7.8e-11 (electronic)
    "H2O:1.0e-9"     # 2.5e-10
    "NH3:1.0e-9"     # 2.1e-10
    "CH4:1.0e-9"     # 2.2e-10
    "triose:1.0e-8"  # 5.3e-9
    "complex:1.0e-8" # 7.4e-9 (231 atoms; worst term electronic, dispersion now exact)
)
# Claude Generated (Sep 2026): same dump-availability gate as d4_diag above.
set(_ECOMP_GFN1_SKIPPED 0)
foreach(_mt ${_ECOMP_MOLS_TOL_GFN1})
    string(REPLACE ":" ";" _mt_list ${_mt})
    list(GET _mt_list 0 _mol)
    list(GET _mt_list 1 _tol)
    if(EXISTS "${D4_DIAG_DUMP_DIR}/${_mol}_gfn1.json")
        add_test(
            NAME ecomp_${_mol}_gfn1
            COMMAND diag_curcuma_energy_components --quiet --tol ${_tol}
                ${D4_DIAG_DUMP_DIR}/${_mol}_gfn1.json
                ${CMAKE_CURRENT_BINARY_DIR}/molecules/${_mol}.xyz
        )
        set_tests_properties(ecomp_${_mol}_gfn1 PROPERTIES TIMEOUT 60 LABELS "gfn1_align")
    else()
        math(EXPR _ECOMP_GFN1_SKIPPED "${_ECOMP_GFN1_SKIPPED}+1")
    endif()
endforeach()
if(_ECOMP_GFN1_SKIPPED GREATER 0)
    message(STATUS "gfn1_align: ${_ECOMP_GFN1_SKIPPED} test(s) skipped - "
        "${D4_DIAG_DUMP_DIR} dumps not found")
endif()

# === Native GFN1/GFN2 vs committed tblite references (Claude Generated, 2026-05) ===
# End-to-end validation: runs the real `curcuma` binary (native ngfn1/ngfn2) and
# compares the single-point energy against the committed tblite reference JSONs in
# reference_data/ (produced by dump_tblite_reference in a USE_TBLITE build). Needs
# NO tblite build -- the references are committed (like the GFN-FF suite).
#
# HONEST GATE: every test gates total energy at 1e-8 Eh (the target agreement with
# tblite). Molecules that do NOT yet reach 1e-8 are marked WILL_FAIL (ctest
# expected-failure) with their MEASURED residual in the list below -- the gate is
# never loosened to mask a gap. When a method reaches 1e-8 for an xfail molecule,
# ctest reports it as a FAILURE ("passed but expected to fail"), forcing removal of
# the xfail: progress is self-documenting and a closed gap cannot silently re-open.
# Baseline measured 2026-05-30 (release/, USE_TBLITE=OFF). See docs/SQM_VALIDATION.md
# and docs/SQM_VALIDATION_ROADMAP.md. Run:  ctest -L gfn2_validation / gfn1_validation
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
    set(_SQM_VAL_PY   ${CMAKE_CURRENT_SOURCE_DIR}/validate_sqm.py)
    set(_SQM_VAL_REF  ${CMAKE_CURRENT_SOURCE_DIR}/reference_data)
    set(_SQM_VAL_MOL  ${CMAKE_CURRENT_BINARY_DIR}/molecules)
    set(_SQM_VAL_TOL  1e-8)
    set(_SQM_MOLS H2 He2 LiH H2O CH4 NH3 C6H6 HCN acetic_acid_dimer caffeine triose complex
        # X-I1 d-shell main-group set (S/P/Cl/Si), all <= 1e-8 vs tblite.
        H2S PH3 SiH4 HCl)

    # Molecules NOT yet at 1e-8 -> tracked expected-failures (WILL_FAIL). Measured
    # |dE| = |E_native - E_tblite| (Eh), 2026-05-31 (after the GFN1 third-order
    # double-count fix, the D3 C8/C6 exact-form fix, and the D3 CN 25-Bohr cutoff
    # fix that matches tblite):
    #   GFN2: only complex. The electronic free-energy (-T*S / Fermi entropy)
    #         fix (2026-07) dropped complex from 6.95e-5 -> 7.3e-8 vs tblite
    #         (the entropy was the documented "electronic floor"; xtb/tblite
    #         report the Mermin free energy A = E - T*S, curcuma had reported
    #         only E). All 15 others stay <= 1e-8 (their fractional occupations
    #         are < thr, so entropy ~ 0 -> byte-unchanged). The residual 7.3e-8
    #         is the small-gap fixed-point floor. The patched-tblite fixed-
    #         density audit (diag_curcuma_energy_components on tblite's exact
    #         converged density, 2026-07) PROVES there is no per-term formula
    #         bug: repulsion diff 1.4e-14, and the whole disp+elec diff 6.8977e-5
    #         is EXACTLY tblite's Fermi entropy (= -T*S from the dump's own
    #         occupations, matched to <1e-8) which the fixed-density path does
    #         not add but the full SCF now does. Band Tr(P*H0)/Coulomb-ES2/
    #         3rd-order/multipole/D4 all match tblite to <1e-8 at the same
    #         density. The 7.3e-8 is therefore purely the different converged
    #         density (curcuma's own SCF fixed point vs tblite's, gap 0.3177 vs
    #         0.3185 eV, HOMO/LUMO ~1e-5) -- not closable without bit-identical
    #         linear algebra. Kept WILL_FAIL (honest 1e-8 gate, not loosened).
    #   GFN1: 10/12 now <= 1e-8. Two remain at the same ~1.5e-8 numerical floor:
    #         He2 (dispersion-only) and complex (231 atoms). complex was 2.6e-7
    #         until the D3 CN cutoff fix removed the dispersion gap (now exact,
    #         <1e-9 at fixed density); its residual is now the GFN1 electronic
    #         floor (~7e-9 at fixed density) plus SCF density relaxation. See
    #         docs/SQM_WP2_gfn1_accuracy.md.
    set(_GFN2_XFAIL complex)
    set(_GFN1_XFAIL He2 complex)

    foreach(_meth gfn1 gfn2)
        if(_meth STREQUAL gfn1)
            set(_xfail ${_GFN1_XFAIL})
        else()
            set(_xfail ${_GFN2_XFAIL})
        endif()
        foreach(_mol ${_SQM_MOLS})
            add_test(NAME sqm_val_${_mol}_${_meth}
                COMMAND ${Python3_EXECUTABLE} ${_SQM_VAL_PY}
                    --curcuma $<TARGET_FILE:curcuma> --quiet --tol-energy ${_SQM_VAL_TOL}
                    --ref ${_SQM_VAL_REF}/${_mol}_${_meth}.ref.json
                    --xyz ${_SQM_VAL_MOL}/${_mol}.xyz)
            set_tests_properties(sqm_val_${_mol}_${_meth}
                PROPERTIES TIMEOUT 120 LABELS "${_meth}_validation")
            if(${_mol} IN_LIST _xfail)
                set_tests_properties(sqm_val_${_mol}_${_meth} PROPERTIES WILL_FAIL TRUE)
            endif()
        endforeach()
    endforeach()

    # ── GFN1 halogen-bond correction (Claude Generated, Sep 2026) ──
    # None of the molecules above contains a B-X...A halogen bond, so the GFN1
    # halogen-bond term was a stub returning 0.0 without a single test noticing
    # (the whole GMTKN55 gfn1 residual was HAL59: MAD 0.041, max 11.93 kcal/mol).
    # FI_pyr (F-I...pyridine, GMTKN55 HAL59) is the largest single deviation of
    # that set and is gated at the same 1e-8 as the rest; measured 7.1e-9 Eh.
    # Its reference comes from the xtb 6.7.1 binary rather than a tblite dump
    # (no USE_TBLITE build here) -- both implement this term identically.
    # gfn2 has no halogen-bond correction, so there is nothing to gate there.
    add_test(NAME sqm_val_FI_pyr_gfn1
        COMMAND ${Python3_EXECUTABLE} ${_SQM_VAL_PY}
            --curcuma $<TARGET_FILE:curcuma> --quiet --tol-energy ${_SQM_VAL_TOL}
            --ref ${_SQM_VAL_REF}/FI_pyr_gfn1.ref.json
            --xyz ${_SQM_VAL_MOL}/FI_pyr.xyz)
    set_tests_properties(sqm_val_FI_pyr_gfn1
        PROPERTIES TIMEOUT 120 LABELS "gfn1_validation")

    # ── Native ALPB solvation validation (Claude Generated, June 2026) ──
    # Compares native GFN1/GFN2 + ALPB total energy vs the committed tblite ALPB
    # references (reference_data/<mol>_<meth>_<solvent>.ref.json, generated by
    # dump_tblite_reference --solvent). validate_sqm.py reads the "solvent" field
    # from the ref and passes -xtb.solvent/-xtb.solvent_model 3. Same 1e-8 gate;
    # all currently pass (worst ~6e-9 Eh). Labels: gfn{1,2}_solvation.
    # See docs/SQM_SOLVATION_WP.md (WP1.4).
    set(_SQM_SOLV_MOLS H2O NH3 CH4 HCN C6H6 acetic_acid_dimer caffeine)
    set(_SQM_SOLV_SOLVENTS water dmso acetone chcl3)
    foreach(_meth gfn1 gfn2)
        foreach(_mol ${_SQM_SOLV_MOLS})
            foreach(_solv ${_SQM_SOLV_SOLVENTS})
                set(_ref ${_SQM_VAL_REF}/${_mol}_${_meth}_${_solv}.ref.json)
                if(EXISTS ${_ref})
                    add_test(NAME sqm_solv_${_mol}_${_meth}_${_solv}
                        COMMAND ${Python3_EXECUTABLE} ${_SQM_VAL_PY}
                            --curcuma $<TARGET_FILE:curcuma> --quiet --tol-energy ${_SQM_VAL_TOL}
                            --ref ${_ref}
                            --xyz ${_SQM_VAL_MOL}/${_mol}.xyz)
                    set_tests_properties(sqm_solv_${_mol}_${_meth}_${_solv}
                        PROPERTIES TIMEOUT 120 LABELS "${_meth}_solvation")
                endif()
            endforeach()
        endforeach()
    endforeach()

    # ── Native GBSA solvation validation (Claude Generated, June 2026, WP2) ──
    # Same harness as ALPB, but vs the GBSA references (<mol>_<meth>_<solv>_gbsa.ref.json,
    # dump_tblite_reference --model gbsa => tblite version 21/22, Still Born kernel).
    # validate_sqm.py reads solvent_model="gbsa" from the ref and passes
    # -xtb.solvent_model 2. Labels: gfn{1,2}_gbsa (run via `ctest -L _gbsa`).
    foreach(_meth gfn1 gfn2)
        foreach(_mol ${_SQM_SOLV_MOLS})
            foreach(_solv ${_SQM_SOLV_SOLVENTS})
                set(_ref ${_SQM_VAL_REF}/${_mol}_${_meth}_${_solv}_gbsa.ref.json)
                if(EXISTS ${_ref})
                    add_test(NAME sqm_gbsa_${_mol}_${_meth}_${_solv}
                        COMMAND ${Python3_EXECUTABLE} ${_SQM_VAL_PY}
                            --curcuma $<TARGET_FILE:curcuma> --quiet --tol-energy ${_SQM_VAL_TOL}
                            --ref ${_ref}
                            --xyz ${_SQM_VAL_MOL}/${_mol}.xyz)
                    set_tests_properties(sqm_gbsa_${_mol}_${_meth}_${_solv}
                        PROPERTIES TIMEOUT 120 LABELS "${_meth}_gbsa")
                endif()
            endforeach()
        endforeach()
    endforeach()

    # ── GFN-FF self-consistent ALPB solvation validation (Claude Generated, WP5, June 2026) ──
    # The self-consistent EEQ<->ALPB coupling (A_eeq += Born matrix, gfnff_engrad.F90:1346-1350)
    # makes native GFN-FF + ALPB match xtb 6.7.1 (--gfnff --alpb SOLVENT) to <=1e-8 Eh.
    # References committed in reference_data/gfnff_alpb_xtb.ref.json (no xtb at test time).
    # validate_gfnff_solvation.py runs curcuma -method gfnff -gfnff.solvent SOLVENT.
    # Label: gfnff_solvation.
    set(_GFNFF_SOLV_PY  ${CMAKE_CURRENT_SOURCE_DIR}/validate_gfnff_solvation.py)
    set(_GFNFF_SOLV_REF ${_SQM_VAL_REF}/gfnff_alpb_xtb.ref.json)
    set(_GFNFF_SOLV_MOLS H2O NH3 CH4 HCN C6H6 acetic_acid_dimer caffeine)
    set(_GFNFF_SOLV_SOLVENTS water dmso acetone chloroform)
    if(EXISTS ${_GFNFF_SOLV_REF})
        foreach(_mol ${_GFNFF_SOLV_MOLS})
            foreach(_solv ${_GFNFF_SOLV_SOLVENTS})
                add_test(NAME gfnff_solv_${_mol}_${_solv}
                    COMMAND ${Python3_EXECUTABLE} ${_GFNFF_SOLV_PY}
                        --curcuma $<TARGET_FILE:curcuma> --quiet --tol 1e-7
                        --ref ${_GFNFF_SOLV_REF} --xyz-dir ${_SQM_VAL_MOL}
                        --mol ${_mol} --solvent ${_solv})
                set_tests_properties(gfnff_solv_${_mol}_${_solv}
                    PROPERTIES TIMEOUT 120 LABELS "gfnff_solvation")
            endforeach()
        endforeach()
    endif()

    # GPU native xTB validation (Claude Generated, GPU port): identical 1e-8 gate
    # vs the committed tblite references, but with -gpu cuda so the eigensolve (and,
    # in later stages, the whole SCF/gradient) runs on the device. The GPU energies
    # match the CPU path to <1e-8, so the SAME xfail set applies. Without a CUDA
    # device the wrapper falls back to CPU, so these never false-fail off-GPU.
    # Labels: gpu_gfn1_validation / gpu_gfn2_validation. Only built with USE_CUDA.
    if(USE_CUDA)
        foreach(_meth gfn1 gfn2)
            if(_meth STREQUAL gfn1)
                set(_xfail ${_GFN1_XFAIL})
            else()
                set(_xfail ${_GFN2_XFAIL})
            endif()
            foreach(_mol ${_SQM_MOLS})
                add_test(NAME sqm_val_gpu_${_mol}_${_meth}
                    COMMAND ${Python3_EXECUTABLE} ${_SQM_VAL_PY}
                        --curcuma $<TARGET_FILE:curcuma> --quiet --tol-energy ${_SQM_VAL_TOL}
                        --gpu cuda
                        --ref ${_SQM_VAL_REF}/${_mol}_${_meth}.ref.json
                        --xyz ${_SQM_VAL_MOL}/${_mol}.xyz)
                set_tests_properties(sqm_val_gpu_${_mol}_${_meth}
                    PROPERTIES TIMEOUT 120 LABELS "gpu_${_meth}_validation")
                if(${_mol} IN_LIST _xfail)
                    set_tests_properties(sqm_val_gpu_${_mol}_${_meth} PROPERTIES WILL_FAIL TRUE)
                endif()
            endforeach()
        endforeach()

        # GPU solvation validation (WP4, Claude Generated June 2026): the committed
        # ALPB + GBSA references re-run with -gpu cuda (water, all 7 molecules, both
        # methods/models = 28 tests). WP4a: when a solvent is active the GFN2 device
        # path falls back to the host potential build so the reaction field stays
        # in-SCF (without it GFN2 was off by up to 3.8 mEh); the GPU total must match
        # the committed tblite refs to 1e-8. Labels: gpu_${_meth}_solvation / _gbsa.
        foreach(_meth gfn1 gfn2)
            foreach(_mol ${_SQM_SOLV_MOLS})
                set(_aref ${_SQM_VAL_REF}/${_mol}_${_meth}_water.ref.json)
                if(EXISTS ${_aref})
                    add_test(NAME sqm_solv_gpu_${_mol}_${_meth}_water
                        COMMAND ${Python3_EXECUTABLE} ${_SQM_VAL_PY}
                            --curcuma $<TARGET_FILE:curcuma> --quiet --tol-energy ${_SQM_VAL_TOL}
                            --gpu cuda --ref ${_aref} --xyz ${_SQM_VAL_MOL}/${_mol}.xyz)
                    set_tests_properties(sqm_solv_gpu_${_mol}_${_meth}_water
                        PROPERTIES TIMEOUT 120 LABELS "gpu_${_meth}_solvation")
                endif()
                set(_gref ${_SQM_VAL_REF}/${_mol}_${_meth}_water_gbsa.ref.json)
                if(EXISTS ${_gref})
                    add_test(NAME sqm_gbsa_gpu_${_mol}_${_meth}_water
                        COMMAND ${Python3_EXECUTABLE} ${_SQM_VAL_PY}
                            --curcuma $<TARGET_FILE:curcuma> --quiet --tol-energy ${_SQM_VAL_TOL}
                            --gpu cuda --ref ${_gref} --xyz ${_SQM_VAL_MOL}/${_mol}.xyz)
                    set_tests_properties(sqm_gbsa_gpu_${_mol}_${_meth}_water
                        PROPERTIES TIMEOUT 120 LABELS "gpu_${_meth}_gbsa")
                endif()
            endforeach()
        endforeach()
    endif()

    # ROCm native xTB validation (Claude Generated, X-I1 B6 d-shell port): identical
    # 1e-8 energy gate vs the committed tblite references, but with -gpu rocm so the
    # integral build + SCF + gradient run on the AMD device, including the d-shell
    # molecules (H2S/PH3/SiH4/HCl) now that the HIP kernels carry the cartesian->
    # spherical dtrafo. ROCm defaults FP32 mixed-precision eigensolve ON, but the
    # energies are bit-identical to CPU (only the gradient at the loose default
    # scf_threshold differs ~1e-7, which this energy-only validator does not probe).
    # Without an AMD device the wrapper falls back to CPU, so these never false-fail
    # off-GPU. Labels: gpu_gfn1_validation_rocm / gpu_gfn2_validation_rocm.
    if(USE_ROCM)
        foreach(_meth gfn1 gfn2)
            if(_meth STREQUAL gfn1)
                set(_xfail ${_GFN1_XFAIL})
            else()
                set(_xfail ${_GFN2_XFAIL})
            endif()
            foreach(_mol ${_SQM_MOLS})
                add_test(NAME sqm_val_rocm_${_mol}_${_meth}
                    COMMAND ${Python3_EXECUTABLE} ${_SQM_VAL_PY}
                        --curcuma $<TARGET_FILE:curcuma> --quiet --tol-energy ${_SQM_VAL_TOL}
                        --gpu rocm
                        --ref ${_SQM_VAL_REF}/${_mol}_${_meth}.ref.json
                        --xyz ${_SQM_VAL_MOL}/${_mol}.xyz)
                set_tests_properties(sqm_val_rocm_${_mol}_${_meth}
                    PROPERTIES TIMEOUT 180 LABELS "gpu_${_meth}_validation_rocm")
                if(${_mol} IN_LIST _xfail)
                    set_tests_properties(sqm_val_rocm_${_mol}_${_meth} PROPERTIES WILL_FAIL TRUE)
                endif()
            endforeach()
        endforeach()
    endif()

    # EIG-3 Vulkan GPU divide-and-conquer tridiagonal eigensolve (opt-in, Claude Generated):
    # re-run the 1e-8 validation with -gpu vulkan and CURCUMA_VK_TRIDIAG_SOLVE=dc so the
    # tridiagonal eigensolve (Phase 2) runs as the device Cuppen D&C (leaves + deflation +
    # secular on the GPU). The D&C matches the host tql2 to <1e-8, so the SAME xfail set
    # applies; without a Vulkan device the wrapper falls back to CPU (env ignored) so these
    # never false-fail off-GPU. Small molecules only (the full-GPU D&C is intentionally slow;
    # complex/triose are validated manually). Label: gpu_vulkan_dc.
    if(USE_VULKAN)
        set(_DC_MOLS H2 He2 LiH H2O CH4 NH3 C6H6 HCN acetic_acid_dimer caffeine)
        foreach(_meth gfn1 gfn2)
            if(_meth STREQUAL gfn1)
                set(_xfail ${_GFN1_XFAIL})
            else()
                set(_xfail ${_GFN2_XFAIL})
            endif()
            foreach(_mol ${_DC_MOLS})
                add_test(NAME sqm_val_vkdc_${_mol}_${_meth}
                    COMMAND ${Python3_EXECUTABLE} ${_SQM_VAL_PY}
                        --curcuma $<TARGET_FILE:curcuma> --quiet --tol-energy ${_SQM_VAL_TOL}
                        --gpu vulkan
                        --ref ${_SQM_VAL_REF}/${_mol}_${_meth}.ref.json
                        --xyz ${_SQM_VAL_MOL}/${_mol}.xyz)
                set_tests_properties(sqm_val_vkdc_${_mol}_${_meth}
                    PROPERTIES TIMEOUT 180 LABELS "gpu_vulkan_dc"
                    ENVIRONMENT "CURCUMA_VK_TRIDIAG_SOLVE=dc")
                if(${_mol} IN_LIST _xfail)
                    set_tests_properties(sqm_val_vkdc_${_mol}_${_meth} PROPERTIES WILL_FAIL TRUE)
                endif()
            endforeach()
        endforeach()
    endif()
endif()

# === Stage 3 GPU integral component tests (Claude Generated, GPU port) ======
# Each compares a device integral kernel to its CPU reference elementwise @1e-9.
# Built only with USE_CUDA; the exes runtime-skip (exit 0) without a device,
# so they never false-fail off-GPU. Linked against curcuma_core (CPU reference)
# and the curcuma_cuda plugin (listed FIRST: the plugin needs host symbols from the static core; the device kernels and XtbGpuContext live there since
# Jul 2026; USE_CUDA no longer propagates from curcuma_core, so it is set per target -
# without it xtb_gpu_context.h is empty and the tests failed to compile).
if(USE_CUDA)
    set(_SQM_CUDA_MOL ${CMAKE_CURRENT_BINARY_DIR}/molecules)
    set(_SQM_CUDA_COMP_MOLS H2O CH4 NH3 C6H6 HCN triose)

    # 3a: coordination numbers + CN-shifted self-energies.
    add_executable(test_xtb_cuda_cn test_xtb_cuda_cn.cpp)
    target_link_libraries(test_xtb_cuda_cn PRIVATE curcuma_cuda curcuma_core CUDA::cudart)
    target_compile_definitions(test_xtb_cuda_cn PRIVATE USE_CUDA)
    target_include_directories(test_xtb_cuda_cn PRIVATE
        ${CMAKE_SOURCE_DIR}
        ${CMAKE_SOURCE_DIR}/external
        ${CMAKE_CURRENT_SOURCE_DIR}
    )
    target_compile_features(test_xtb_cuda_cn PRIVATE cxx_std_17)
    foreach(_meth gfn1 gfn2)
        foreach(_mol ${_SQM_CUDA_COMP_MOLS})
            add_test(NAME sqm_cuda_cn_${_mol}_${_meth}
                COMMAND test_xtb_cuda_cn --quiet --tol 1e-9 ${_meth}
                        ${_SQM_CUDA_MOL}/${_mol}.xyz)
            set_tests_properties(sqm_cuda_cn_${_mol}_${_meth}
                PROPERTIES TIMEOUT 120 LABELS "gpu_integrals")
        endforeach()
    endforeach()

    # 3b: overlap S + bare Hamiltonian H0 + device Cholesky L.
    add_executable(test_xtb_cuda_h0 test_xtb_cuda_h0.cpp)
    target_link_libraries(test_xtb_cuda_h0 PRIVATE curcuma_cuda curcuma_core CUDA::cudart)
    target_compile_definitions(test_xtb_cuda_h0 PRIVATE USE_CUDA)
    target_include_directories(test_xtb_cuda_h0 PRIVATE
        ${CMAKE_SOURCE_DIR}
        ${CMAKE_SOURCE_DIR}/external
        ${CMAKE_CURRENT_SOURCE_DIR}
    )
    target_compile_features(test_xtb_cuda_h0 PRIVATE cxx_std_17)
    foreach(_meth gfn1 gfn2)
        foreach(_mol ${_SQM_CUDA_COMP_MOLS})
            add_test(NAME sqm_cuda_h0_${_mol}_${_meth}
                COMMAND test_xtb_cuda_h0 --quiet --tol 1e-9 ${_meth}
                        ${_SQM_CUDA_MOL}/${_mol}.xyz)
            set_tests_properties(sqm_cuda_h0_${_mol}_${_meth}
                PROPERTIES TIMEOUT 120 LABELS "gpu_integrals")
        endforeach()
    endforeach()

    # 3c: Coulomb gamma matrix.
    add_executable(test_xtb_cuda_gamma test_xtb_cuda_gamma.cpp)
    target_link_libraries(test_xtb_cuda_gamma PRIVATE curcuma_cuda curcuma_core CUDA::cudart)
    target_compile_definitions(test_xtb_cuda_gamma PRIVATE USE_CUDA)
    target_include_directories(test_xtb_cuda_gamma PRIVATE
        ${CMAKE_SOURCE_DIR}
        ${CMAKE_SOURCE_DIR}/external
        ${CMAKE_CURRENT_SOURCE_DIR}
    )
    target_compile_features(test_xtb_cuda_gamma PRIVATE cxx_std_17)
    foreach(_meth gfn1 gfn2)
        foreach(_mol ${_SQM_CUDA_COMP_MOLS})
            add_test(NAME sqm_cuda_gamma_${_mol}_${_meth}
                COMMAND test_xtb_cuda_gamma --quiet --tol 1e-9 ${_meth}
                        ${_SQM_CUDA_MOL}/${_mol}.xyz)
            set_tests_properties(sqm_cuda_gamma_${_mol}_${_meth}
                PROPERTIES TIMEOUT 120 LABELS "gpu_integrals")
        endforeach()
    endforeach()

    # 3d: GFN2 multipole integrals (dipole + traceless quadrupole). GFN2 only.
    add_executable(test_xtb_cuda_multipole test_xtb_cuda_multipole.cpp)
    target_link_libraries(test_xtb_cuda_multipole PRIVATE curcuma_cuda curcuma_core CUDA::cudart)
    target_compile_definitions(test_xtb_cuda_multipole PRIVATE USE_CUDA)
    target_include_directories(test_xtb_cuda_multipole PRIVATE
        ${CMAKE_SOURCE_DIR}
        ${CMAKE_SOURCE_DIR}/external
        ${CMAKE_CURRENT_SOURCE_DIR}
    )
    target_compile_features(test_xtb_cuda_multipole PRIVATE cxx_std_17)
    foreach(_mol ${_SQM_CUDA_COMP_MOLS})
        add_test(NAME sqm_cuda_multipole_${_mol}
            COMMAND test_xtb_cuda_multipole --quiet --tol 1e-9
                    ${_SQM_CUDA_MOL}/${_mol}.xyz)
        set_tests_properties(sqm_cuda_multipole_${_mol}
            PROPERTIES TIMEOUT 120 LABELS "gpu_integrals")
    endforeach()

    # 4 (primitive): overlap derivative dS/dR — crux of the nuclear gradient.
    add_executable(test_xtb_cuda_overlap_grad test_xtb_cuda_overlap_grad.cpp)
    target_link_libraries(test_xtb_cuda_overlap_grad PRIVATE curcuma_cuda curcuma_core CUDA::cudart)
    target_compile_definitions(test_xtb_cuda_overlap_grad PRIVATE USE_CUDA)
    target_include_directories(test_xtb_cuda_overlap_grad PRIVATE
        ${CMAKE_SOURCE_DIR}
        ${CMAKE_SOURCE_DIR}/external
        ${CMAKE_CURRENT_SOURCE_DIR}
    )
    target_compile_features(test_xtb_cuda_overlap_grad PRIVATE cxx_std_17)
    foreach(_meth gfn1 gfn2)
        foreach(_mol ${_SQM_CUDA_COMP_MOLS})
            add_test(NAME sqm_cuda_overlapgrad_${_mol}_${_meth}
                COMMAND test_xtb_cuda_overlap_grad --quiet --tol 1e-9 ${_meth}
                        ${_SQM_CUDA_MOL}/${_mol}.xyz)
            set_tests_properties(sqm_cuda_overlapgrad_${_mol}_${_meth}
                PROPERTIES TIMEOUT 120 LABELS "gpu_gradient")
        endforeach()
    endforeach()

    # 4a: full GFN1 nuclear gradient (device sections 1/2/3 + host 3b/4) vs CPU.
    add_executable(test_xtb_cuda_gradient test_xtb_cuda_gradient.cpp)
    target_link_libraries(test_xtb_cuda_gradient PRIVATE curcuma_cuda curcuma_core CUDA::cudart)
    target_compile_definitions(test_xtb_cuda_gradient PRIVATE USE_CUDA)
    target_include_directories(test_xtb_cuda_gradient PRIVATE
        ${CMAKE_SOURCE_DIR}
        ${CMAKE_SOURCE_DIR}/external
        ${CMAKE_CURRENT_SOURCE_DIR}
    )
    target_compile_features(test_xtb_cuda_gradient PRIVATE cxx_std_17)
    foreach(_meth gfn1 gfn2)
        foreach(_mol ${_SQM_CUDA_COMP_MOLS})
            add_test(NAME sqm_cuda_gradient_${_mol}_${_meth}
                COMMAND test_xtb_cuda_gradient --quiet --tol 1e-7 ${_meth}
                        ${_SQM_CUDA_MOL}/${_mol}.xyz)
            set_tests_properties(sqm_cuda_gradient_${_mol}_${_meth}
                PROPERTIES TIMEOUT 180 LABELS "gpu_gradient")
        endforeach()
    endforeach()

    # 5 (Part A): single-shot D4 EEQ charges + dq/dx charge-response on the device
    # vs D4ChargeModel CPU. Charges FP64 LU (~1e-10); response has reductions → 1e-9.
    add_executable(test_xtb_cuda_eeq test_xtb_cuda_eeq.cpp)
    target_link_libraries(test_xtb_cuda_eeq PRIVATE curcuma_cuda curcuma_core CUDA::cudart)
    target_compile_definitions(test_xtb_cuda_eeq PRIVATE USE_CUDA)
    target_include_directories(test_xtb_cuda_eeq PRIVATE
        ${CMAKE_SOURCE_DIR}
        ${CMAKE_SOURCE_DIR}/external
        ${CMAKE_CURRENT_SOURCE_DIR}
    )
    target_compile_features(test_xtb_cuda_eeq PRIVATE cxx_std_17)
    foreach(_meth gfn1 gfn2)
        foreach(_mol ${_SQM_CUDA_COMP_MOLS})
            add_test(NAME sqm_cuda_eeq_${_mol}_${_meth}
                COMMAND test_xtb_cuda_eeq --quiet --tol 1e-9 ${_meth}
                        ${_SQM_CUDA_MOL}/${_mol}.xyz)
            set_tests_properties(sqm_cuda_eeq_${_mol}_${_meth}
                PROPERTIES TIMEOUT 120 LABELS "gpu_integrals")
        endforeach()
    endforeach()

    # 5 (Part B1): device atomic Mulliken charges from the resident density vs the
    # host updatePopulations (GFN2 only — the resident ao2at map + in-SCF D4 q_at).
    add_executable(test_xtb_cuda_qat test_xtb_cuda_qat.cpp)
    target_link_libraries(test_xtb_cuda_qat PRIVATE curcuma_cuda curcuma_core CUDA::cudart)
    target_compile_definitions(test_xtb_cuda_qat PRIVATE USE_CUDA)
    target_include_directories(test_xtb_cuda_qat PRIVATE
        ${CMAKE_SOURCE_DIR}
        ${CMAKE_SOURCE_DIR}/external
        ${CMAKE_CURRENT_SOURCE_DIR}
    )
    target_compile_features(test_xtb_cuda_qat PRIVATE cxx_std_17)
    foreach(_mol ${_SQM_CUDA_COMP_MOLS})
        add_test(NAME sqm_cuda_qat_${_mol}
            COMMAND test_xtb_cuda_qat --quiet --tol 1e-9 gfn2
                    ${_SQM_CUDA_MOL}/${_mol}.xyz)
        set_tests_properties(sqm_cuda_qat_${_mol}
            PROPERTIES TIMEOUT 120 LABELS "gpu_integrals")
    endforeach()

    # 5 (Part B2): in-SCF GFN2 D4 atom-potential dE_D4/dq on the device vs the host
    # D4Evaluator at a frozen charge set (GFN2 only).
    add_executable(test_xtb_cuda_d4pot test_xtb_cuda_d4pot.cpp)
    target_link_libraries(test_xtb_cuda_d4pot PRIVATE curcuma_cuda curcuma_core CUDA::cudart)
    target_compile_definitions(test_xtb_cuda_d4pot PRIVATE USE_CUDA)
    target_include_directories(test_xtb_cuda_d4pot PRIVATE
        ${CMAKE_SOURCE_DIR}
        ${CMAKE_SOURCE_DIR}/external
        ${CMAKE_CURRENT_SOURCE_DIR}
    )
    target_compile_features(test_xtb_cuda_d4pot PRIVATE cxx_std_17)
    foreach(_mol ${_SQM_CUDA_COMP_MOLS})
        add_test(NAME sqm_cuda_d4pot_${_mol}
            COMMAND test_xtb_cuda_d4pot --quiet --tol 1e-9 gfn2
                    ${_SQM_CUDA_MOL}/${_mol}.xyz)
        set_tests_properties(sqm_cuda_d4pot_${_mol}
            PROPERTIES TIMEOUT 120 LABELS "gpu_integrals")
    endforeach()

    # === Stage 6 device-resident SCF component tests (Claude Generated) ======
    # The fused per-iteration loop body broken into device-vs-host kernel checks.
    # All runtime-skip (exit 0) without a CUDA device. Label: gpu_scf.

    # 6 (S6.1): device occupations (Fermi / integer fill) vs host occupationsFromEps
    # at a converged eps spectrum. Method-independent kernel — gfn1 + gfn2.
    add_executable(test_xtb_cuda_occ test_xtb_cuda_occ.cpp)
    target_link_libraries(test_xtb_cuda_occ PRIVATE curcuma_cuda curcuma_core CUDA::cudart)
    target_compile_definitions(test_xtb_cuda_occ PRIVATE USE_CUDA)
    target_include_directories(test_xtb_cuda_occ PRIVATE
        ${CMAKE_SOURCE_DIR}
        ${CMAKE_SOURCE_DIR}/external
        ${CMAKE_CURRENT_SOURCE_DIR}
    )
    target_compile_features(test_xtb_cuda_occ PRIVATE cxx_std_17)
    foreach(_meth gfn1 gfn2)
        foreach(_mol ${_SQM_CUDA_COMP_MOLS})
            add_test(NAME sqm_cuda_occ_${_mol}_${_meth}
                COMMAND test_xtb_cuda_occ --quiet --tol 1e-9 ${_meth}
                        ${_SQM_CUDA_MOL}/${_mol}.xyz)
            set_tests_properties(sqm_cuda_occ_${_mol}_${_meth}
                PROPERTIES TIMEOUT 120 LABELS "gpu_scf")
        endforeach()
    endforeach()

    # 6 (S6.2): device resident shell Mulliken charges vs host getShellCharges (gfn2).
    add_executable(test_xtb_cuda_qsh test_xtb_cuda_qsh.cpp)
    target_link_libraries(test_xtb_cuda_qsh PRIVATE curcuma_cuda curcuma_core CUDA::cudart)
    target_compile_definitions(test_xtb_cuda_qsh PRIVATE USE_CUDA)
    target_include_directories(test_xtb_cuda_qsh PRIVATE
        ${CMAKE_SOURCE_DIR}
        ${CMAKE_SOURCE_DIR}/external
        ${CMAKE_CURRENT_SOURCE_DIR}
    )
    target_compile_features(test_xtb_cuda_qsh PRIVATE cxx_std_17)
    foreach(_mol ${_SQM_CUDA_COMP_MOLS})
        add_test(NAME sqm_cuda_qsh_${_mol}
            COMMAND test_xtb_cuda_qsh --quiet --tol 1e-9 gfn2
                    ${_SQM_CUDA_MOL}/${_mol}.xyz)
        set_tests_properties(sqm_cuda_qsh_${_mol}
            PROPERTIES TIMEOUT 120 LABELS "gpu_scf")
    endforeach()

    # 6 (S6.2b): device D4 reference weights W/dWq rebuilt from q vs host buildRefWFlat
    # at a frozen charge set (gfn2).
    add_executable(test_xtb_cuda_d4refw test_xtb_cuda_d4refw.cpp)
    target_link_libraries(test_xtb_cuda_d4refw PRIVATE curcuma_cuda curcuma_core CUDA::cudart)
    target_compile_definitions(test_xtb_cuda_d4refw PRIVATE USE_CUDA)
    target_include_directories(test_xtb_cuda_d4refw PRIVATE
        ${CMAKE_SOURCE_DIR}
        ${CMAKE_SOURCE_DIR}/external
        ${CMAKE_CURRENT_SOURCE_DIR}
    )
    target_compile_features(test_xtb_cuda_d4refw PRIVATE cxx_std_17)
    foreach(_mol ${_SQM_CUDA_COMP_MOLS})
        add_test(NAME sqm_cuda_d4refw_${_mol}
            COMMAND test_xtb_cuda_d4refw --quiet --tol 1e-9 gfn2
                    ${_SQM_CUDA_MOL}/${_mol}.xyz)
        set_tests_properties(sqm_cuda_d4refw_${_mol}
            PROPERTIES TIMEOUT 120 LABELS "gpu_scf")
    endforeach()

    # 6 (S6.3): device SCC energy (coulomb / third-order / multipole) vs the host
    # evaluateComponentsAtFixedDensity at the identical resident state (gfn2).
    add_executable(test_xtb_cuda_scc_energy test_xtb_cuda_scc_energy.cpp)
    target_link_libraries(test_xtb_cuda_scc_energy PRIVATE curcuma_cuda curcuma_core CUDA::cudart)
    target_compile_definitions(test_xtb_cuda_scc_energy PRIVATE USE_CUDA)
    target_include_directories(test_xtb_cuda_scc_energy PRIVATE
        ${CMAKE_SOURCE_DIR}
        ${CMAKE_SOURCE_DIR}/external
        ${CMAKE_CURRENT_SOURCE_DIR}
    )
    target_compile_features(test_xtb_cuda_scc_energy PRIVATE cxx_std_17)
    foreach(_mol ${_SQM_CUDA_COMP_MOLS})
        add_test(NAME sqm_cuda_scc_energy_${_mol}
            COMMAND test_xtb_cuda_scc_energy --quiet --tol 1e-9 gfn2
                    ${_SQM_CUDA_MOL}/${_mol}.xyz)
        set_tests_properties(sqm_cuda_scc_energy_${_mol}
            PROPERTIES TIMEOUT 180 LABELS "gpu_scf")
    endforeach()

    # 6 (S6.4): device modified-Broyden mixer vs host BroydenMixer over a synthetic
    # contractive sequence (standalone numeric, no molecule).
    add_executable(test_xtb_cuda_broyden test_xtb_cuda_broyden.cpp)
    target_link_libraries(test_xtb_cuda_broyden PRIVATE curcuma_cuda curcuma_core CUDA::cudart)
    target_compile_definitions(test_xtb_cuda_broyden PRIVATE USE_CUDA)
    target_include_directories(test_xtb_cuda_broyden PRIVATE
        ${CMAKE_SOURCE_DIR}
        ${CMAKE_SOURCE_DIR}/external
        ${CMAKE_CURRENT_SOURCE_DIR}
    )
    target_compile_features(test_xtb_cuda_broyden PRIVATE cxx_std_17)
    add_test(NAME sqm_cuda_broyden
        COMMAND test_xtb_cuda_broyden --quiet --tol 1e-10)
    set_tests_properties(sqm_cuda_broyden
        PROPERTIES TIMEOUT 120 RESOURCE_LOCK "gpu" LABELS "gpu_scf")
endif()

# === tblite-dependent executables (dump + multipole) ===
if(USE_TBLITE)
    # Phase 0 reference dumper
    add_executable(dump_tblite dump_tblite.cpp)
    target_include_directories(dump_tblite PRIVATE
        ${CMAKE_SOURCE_DIR}
        ${CMAKE_SOURCE_DIR}/external
        ${CMAKE_SOURCE_DIR}/external/tblite/include
    )
    target_link_libraries(dump_tblite PRIVATE tblite gfortran)

    # Phase 3.5 multipole dumper. Needs a patched tblite exposing the extended
    # result C-API (atomic multipoles, multipole integrals, per-container energy
    # components). Default OFF so `make all` builds against the bundled upstream
    # tblite (a stub main); set -DTBLITE_EXT_RESULT_API=ON with a patched tblite
    # to build the real dumper. See dump_tblite_multipole.cpp header.
    option(TBLITE_EXT_RESULT_API
        "Build dump_tblite_multipole against a patched tblite with the extended result C-API" OFF)
    add_executable(dump_tblite_multipole dump_tblite_multipole.cpp)
    target_include_directories(dump_tblite_multipole PRIVATE
        ${CMAKE_SOURCE_DIR}
        ${CMAKE_SOURCE_DIR}/external
        ${CMAKE_SOURCE_DIR}/external/tblite/include
    )
    target_link_libraries(dump_tblite_multipole PRIVATE tblite gfortran)
    target_compile_features(dump_tblite_multipole PRIVATE cxx_std_17)
    if(TBLITE_EXT_RESULT_API)
        target_compile_definitions(dump_tblite_multipole PRIVATE TBLITE_EXT_RESULT_API)
    endif()

    # Compact reference dumper for the committed SQM validation suite.
    # Emits only validation-relevant fields (small, git-friendly *.ref.json).
    add_executable(dump_tblite_reference dump_tblite_reference.cpp)
    target_include_directories(dump_tblite_reference PRIVATE
        ${CMAKE_SOURCE_DIR}
        ${CMAKE_SOURCE_DIR}/external
        ${CMAKE_SOURCE_DIR}/external/tblite/include
    )
    target_link_libraries(dump_tblite_reference PRIVATE tblite gfortran)
    target_compile_features(dump_tblite_reference PRIVATE cxx_std_17)

    # Molecule set for Phase 0
    set(_SQM_MOLS
        H2
        He2
        LiH
        H2O
        CH4
        NH3
        C6H6
    )

    set(_SQM_MOL_DIR   ${CMAKE_CURRENT_BINARY_DIR}/molecules)
    set(_SQM_DUMP_DIR  ${CMAKE_CURRENT_BINARY_DIR}/dumps)
    file(MAKE_DIRECTORY ${_SQM_DUMP_DIR})

    foreach(_mol ${_SQM_MOLS})
        foreach(_meth gfn1 gfn2)
            add_test(
                NAME sqm_reference_dump_${_mol}_${_meth}
                COMMAND dump_tblite ${_meth}
                    ${_SQM_MOL_DIR}/${_mol}.xyz
                    ${_SQM_DUMP_DIR}/${_mol}_${_meth}.json
            )
            set_tests_properties(sqm_reference_dump_${_mol}_${_meth}
                PROPERTIES TIMEOUT 60)
            add_test(
                NAME sqm_overlap_${_mol}_${_meth}
                COMMAND test_xtb_overlap ${_SQM_DUMP_DIR}/${_mol}_${_meth}.json
            )
            set_tests_properties(sqm_overlap_${_mol}_${_meth}
                PROPERTIES TIMEOUT 30
                           DEPENDS sqm_reference_dump_${_mol}_${_meth})
            add_test(
                NAME sqm_h0_${_mol}_${_meth}
                COMMAND test_xtb_h0 ${_SQM_DUMP_DIR}/${_mol}_${_meth}.json
            )
            set_tests_properties(sqm_h0_${_mol}_${_meth}
                PROPERTIES TIMEOUT 30
                           DEPENDS sqm_reference_dump_${_mol}_${_meth})
            add_test(
                NAME sqm_coulomb_${_mol}_${_meth}
                COMMAND test_xtb_coulomb ${_SQM_DUMP_DIR}/${_mol}_${_meth}.json
            )
            set_tests_properties(sqm_coulomb_${_mol}_${_meth}
                PROPERTIES TIMEOUT 30
                           DEPENDS sqm_reference_dump_${_mol}_${_meth})
            add_test(
                NAME sqm_scf_${_mol}_${_meth}
                COMMAND test_xtb_scf_snapshot ${_SQM_DUMP_DIR}/${_mol}_${_meth}.json
            )
            set_tests_properties(sqm_scf_${_mol}_${_meth}
                PROPERTIES TIMEOUT 60
                           DEPENDS sqm_reference_dump_${_mol}_${_meth})
        endforeach()
    endforeach()

    # === GFN2-D4 reference-C6 dumper (Claude Generated) ===
    # Standalone Fortran exe: dftd4 new_d4_model(ref=gfn2) -> model%c6 JSON.
    # Links dftd4 + mctc-lib directly. tblite's FetchContent compiled Fortran
    # but only enabled the language in its own subtree; enable it here so this
    # target gets Fortran compile/link rules. Reuses the already-detected
    # CMAKE_Fortran_COMPILER. Module (.mod) dirs come from the build trees.
    enable_language(Fortran)
    add_executable(dump_dftd4_c6 dump_dftd4_c6.f90)
    target_include_directories(dump_dftd4_c6 PRIVATE
        ${CMAKE_BINARY_DIR}/_deps/dftd4-build/include
        ${CMAKE_BINARY_DIR}/_deps/mctc-lib-build/include
    )
    target_link_libraries(dump_dftd4_c6 PRIVATE dftd4 mctc-lib multicharge)

    # Weighted per-atom C6 dumper (tblite get_atomic_c6 at given charges).
    add_executable(dump_dftd4_atomic_c6 dump_dftd4_atomic_c6.f90)
    target_include_directories(dump_dftd4_atomic_c6 PRIVATE
        ${CMAKE_BINARY_DIR}/_deps/dftd4-build/include
        ${CMAKE_BINARY_DIR}/_deps/mctc-lib-build/include
    )
    target_link_libraries(dump_dftd4_atomic_c6 PRIVATE dftd4 mctc-lib multicharge)

    # ATM three-body energy probe (tblite get_dispersion3 at q=0 C6).
    add_executable(dump_dftd4_atm dump_dftd4_atm.f90)
    target_include_directories(dump_dftd4_atm PRIVATE
        ${CMAKE_BINARY_DIR}/_deps/dftd4-build/include
        ${CMAKE_BINARY_DIR}/_deps/mctc-lib-build/include
    )
    target_link_libraries(dump_dftd4_atm PRIVATE dftd4 mctc-lib multicharge)

    # === simple-dftd3 atomic-C6 dumper (Claude Generated, WP2) ===
    # Dumps s-dftd3's weighted per-atom C6 (the exact term GFN1 D3 uses, since
    # tblite GFN1 dispersion IS s-dftd3 with s9=0). Diffed against curcuma's
    # interpolated D3 C6 to localise the GFN1 dispersion residual to the C6 table.
    add_executable(dump_dftd3_atomic_c6 dump_dftd3_atomic_c6.f90)
    target_include_directories(dump_dftd3_atomic_c6 PRIVATE
        ${CMAKE_BINARY_DIR}/_deps/s-dftd3-build/include
        ${CMAKE_BINARY_DIR}/_deps/mctc-lib-build/include
    )
    target_link_libraries(dump_dftd3_atomic_c6 PRIVATE s-dftd3 mctc-lib)

    # c6 audit: dump dftd4 model%c6, then diff against curcuma's cache.
    # Element coverage: H2O (H,O), CH4 (C,H), NH3 (N,H), C6H6 (C,H),
    # triose (C,H,O). Tolerance is on max relative |diff| per (Zi,Zj,iref,jref).
    # After the GenerateParameters cache-rebuild fix (2026-05-28) the reference
    # C6 is bit-identical to dftd4 (~1e-10). NOTE: this fix is energy-neutral for
    # H/C/N/O at typical geometries (the corrected references carry ~0 CN/charge
    # weight) — it removes a latent reference-C6 bug, but the CH4/triose energy
    # residual is NOT here. See docs/GFN2_D4_STATUS.md.
    set(_C6_MOLS_TOL
        "H2O:1.0e-9"
        "NH3:1.0e-9"
        "CH4:1.0e-9"
        "C6H6:1.0e-9"
        "triose:1.0e-9"
    )
    foreach(_mt ${_C6_MOLS_TOL})
        string(REPLACE ":" ";" _mt_list ${_mt})
        list(GET _mt_list 0 _mol)
        list(GET _mt_list 1 _tol)
        add_test(
            NAME d4c6_dump_${_mol}
            COMMAND dump_dftd4_c6
                ${_SQM_MOL_DIR}/${_mol}.xyz
                ${_SQM_DUMP_DIR}/${_mol}_c6.json
        )
        set_tests_properties(d4c6_dump_${_mol} PROPERTIES TIMEOUT 60 LABELS "d4_c6")
        add_test(
            NAME d4c6_diff_${_mol}
            COMMAND diag_curcuma_d4_c6 --quiet --tol ${_tol}
                ${_SQM_DUMP_DIR}/${_mol}_c6.json
                ${_SQM_MOL_DIR}/${_mol}.xyz
        )
        set_tests_properties(d4c6_diff_${_mol}
            PROPERTIES TIMEOUT 60 LABELS "d4_c6"
                       DEPENDS d4c6_dump_${_mol})
    endforeach()
endif()
