# Structures come from the library test_cases/structures (rules in its README), staged byte for byte into the build tree.
include(${CMAKE_CURRENT_SOURCE_DIR}/structures/structures.cmake)
curcuma_stage_structures(${CMAKE_CURRENT_BINARY_DIR}
    input_aa=aaa-host.rmsd-a input_ab=aaa-host.rmsd-b
    A=aaa-bglc.conf76 B=aaa-bglc.conf96)

# The former molecules/ directories, filled from the library under their old file names
curcuma_stage_structures(${CMAKE_CURRENT_BINARY_DIR}/molecules/dimers
    HH=dihydrogen.r0.47 HCl=hydrogen-chloride OH=hydroxyl)
curcuma_stage_structures(${CMAKE_CURRENT_BINARY_DIR}/molecules/trimers
    HCN=hydrogen-cyanide O3=ozone water=water)
curcuma_stage_structures(${CMAKE_CURRENT_BINARY_DIR}/molecules/ionic NaCl_cluster=na2cl2-isolated-ions)
curcuma_stage_structures(${CMAKE_CURRENT_BINARY_DIR}/molecules/larger
    acetic_acid_dimer=acetic-acid-dimer C6H6=benzene C6H5COOH=benzoic-acid caffeine=caffeine
    CH3OCH3=dimethyl-ether CH3OH=methanol CH4=methane complex=macrocycle-bgal H2O=water.alt1
    HCl=hydrogen-chloride.alt1 mixture2=urea400-water1000 polymer=peo201-chain
    polymer_2x=peo201x2-water1500 polymer_2x_gfn2_opt=peo201x2-water1500.gfn2-relaxed
    polymer_2x_gfnff_opt=peo201x2-water1500.gfnff-min triose=trisaccharide-c18h32o16
    water8_cluster=water8-cluster)
curcuma_stage_structures(${CMAKE_CURRENT_BINARY_DIR}/molecules/staged cl2m_ea25=cl2-anion)
# sqm_reference/molecules, same file names as before
curcuma_stage_structures(${CMAKE_CURRENT_BINARY_DIR}/sqm_reference/molecules
    acetic_acid_dimer=acetic-acid-dimer C6H6=benzene.ideal-d6h caffeine=caffeine caffeine.opt=caffeine.opt
    CH4=methane.ideal-td complex=macrocycle-bgal FI_pyr=fi-pyridine H2=dihydrogen.r0.741 H2O=water.ideal-c2v
    H2S=hydrogen-sulfide.d-shell-validation HCl=hydrogen-chloride.d-shell-validation HCN=hydrogen-cyanide
    He2=helium-dimer.r3.0 LiH=lithium-hydride.r1.595 NH3=ammonia.ideal-c3v PH3=phosphine.d-shell-validation
    SiH4=silane.d-shell-validation triose=trisaccharide-c18h32o16)

# Claude Generated: Test Molecule Registry - Central hardcoded molecule database
# Provides zero-dependency molecule access for all test cases
add_library(test_molecule_registry unit/test_molecule_registry.cpp)

target_link_libraries(test_molecule_registry curcuma_core)
# the registry reads its geometries from the structure library (test_cases/structures)
target_compile_definitions(test_molecule_registry PRIVATE
    CURCUMA_STRUCTURE_LIBRARY_DIR="${CURCUMA_STRUCTURES_DIR}")

if(USE_PCH)
    target_precompile_headers(test_molecule_registry REUSE_FROM curcuma_core)
endif()

add_executable(rmsd_test
        rmsd/main.cpp)

target_link_libraries(rmsd_test curcuma_core)

add_executable(reorder_test
        reorder/main.cpp)

    add_executable(AAAbGlc
            unit/aaabglc_test.cpp)
# Claude Generated: Test executable for Molecule class
add_executable(test_molecule
        unit/test_molecule.cpp)

target_link_libraries(AAAbGlc curcuma_core)
target_link_libraries(reorder_test curcuma_core)
target_link_libraries(test_molecule curcuma_core)
if(USE_PCH)
        target_precompile_headers(AAAbGlc REUSE_FROM curcuma_core)
        target_precompile_headers(reorder_test REUSE_FROM curcuma_core)
        target_precompile_headers(test_molecule REUSE_FROM curcuma_core)
endif()

curcuma_stage_structures(${CMAKE_CURRENT_BINARY_DIR} input=c33h45n9-agal-frames44)

add_executable(confscan_test
        unit/confscan_test.cpp)

target_link_libraries(confscan_test curcuma_core)

#target_link_libraries(curcuma_tests curcuma_core)￼

add_executable(confstat_tests
    unit/test_confstat.cpp
)

target_link_libraries(confstat_tests
        curcuma_core
)

# Claude Generated: Energy calculation test suite
add_executable(test_energy_methods
        unit/test_energy_methods.cpp)

target_link_libraries(test_energy_methods curcuma_core)

if(USE_PCH)
        target_precompile_headers(test_energy_methods REUSE_FROM curcuma_core)
endif()

# Claude Generated 2026: BMT Utils unit test suite
add_executable(test_bmt_utils
        unit/test_bmt_utils.cpp)

target_link_libraries(test_bmt_utils curcuma_core)

if(USE_PCH)
        target_precompile_headers(test_bmt_utils REUSE_FROM curcuma_core)
endif()

add_test(NAME test_bmt_utils COMMAND test_bmt_utils)
set_tests_properties(test_bmt_utils PROPERTIES TIMEOUT 10 LABELS "bmt;unit")

# Claude Generated (Jul 2026): torsion-space reduction (rotatable bonds, rotamer states, setDihedral)
add_executable(test_torsion_space
        test_torsion_space.cpp)

target_link_libraries(test_torsion_space curcuma_core test_molecule_registry)

if(USE_PCH)
        target_precompile_headers(test_torsion_space REUSE_FROM curcuma_core)
endif()

add_test(NAME test_torsion_space COMMAND test_torsion_space)
set_tests_properties(test_torsion_space PROPERTIES TIMEOUT 20 LABELS "conformer;unit")

# Claude Generated (Jul 2026): harmonic geometry restraints (dihedral + distance; FD gradient checks)
add_executable(test_geometry_restraints
        test_geometry_restraints.cpp)

target_link_libraries(test_geometry_restraints curcuma_core test_molecule_registry)

if(USE_PCH)
        target_precompile_headers(test_geometry_restraints REUSE_FROM curcuma_core)
endif()

add_test(NAME test_geometry_restraints COMMAND test_geometry_restraints)
set_tests_properties(test_geometry_restraints PROPERTIES TIMEOUT 60 LABELS "conformer;optimiser;unit")

# Claude Generated 2026: Delta-ML descriptor and regression unit tests
add_executable(test_deltaml
        test_deltaml.cpp)

target_link_libraries(test_deltaml curcuma_core)

if(USE_PCH)
        target_precompile_headers(test_deltaml REUSE_FROM curcuma_core)
endif()

add_test(NAME test_deltaml COMMAND test_deltaml)
set_tests_properties(test_deltaml PROPERTIES TIMEOUT 120 LABELS "deltaml;unit")

# Claude Generated 2026: PLUMED init unit test suite (only built with USE_Plumed)
if(USE_Plumed)
    add_executable(test_plumed_init
            unit/test_plumed_init.cpp)
    target_link_libraries(test_plumed_init curcuma_core)
    if(USE_PCH)
        target_precompile_headers(test_plumed_init REUSE_FROM curcuma_core)
    endif()
    add_test(NAME test_plumed_init COMMAND test_plumed_init)
    set_tests_properties(test_plumed_init PROPERTIES TIMEOUT 10 LABELS "plumed;unit")
    # Claude Generated (Oct 2026): real PLUMED run, a RESTRAINT must oscillate with the analytic period.
    find_package(Python3 COMPONENTS Interpreter)
    if(Python3_Interpreter_FOUND)
        add_test(NAME plumed_bias
                 COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_plumed_bias.py $<TARGET_FILE:curcuma>)
        set_tests_properties(plumed_bias PROPERTIES TIMEOUT 300 LABELS "plumed;md;units")
    endif()
endif()

# Claude Generated: CG Potentials unit test suite
add_executable(test_cg_potentials
        unit/test_cg_potentials.cpp)

target_link_libraries(test_cg_potentials curcuma_core)
add_test(NAME cg_potentials COMMAND test_cg_potentials)

if(USE_PCH)
        target_precompile_headers(test_cg_potentials REUSE_FROM curcuma_core)
endif()

# Note: test_cg_forcefield_integration removed due to complex linking with curcuma_D3
# CG functionality will be tested via CLI integration test instead

# Claude Generated (February 2026): Unified GFN-FF Validation Runner
# Purpose: High-precision validation against standardized analyzer reference data
add_executable(test_gfnff_validation
        unit/test_gfnff_validation.cpp)

target_link_libraries(test_gfnff_validation curcuma_core)

if(USE_PCH)
        target_precompile_headers(test_gfnff_validation REUSE_FROM curcuma_core)
endif()

# Claude Generated (June 2026): per-frame CPU-vs-GPU gradient diagnostic on a fixed
# trajectory — the clean force-backend metric (replaces the misleading MD heat-exchange).
# Builds unconditionally; the gpu config falls back to CPU when CUDA is not compiled in.
add_executable(test_gfnff_grad_traj unit/test_gfnff_grad_traj.cpp)
target_link_libraries(test_gfnff_grad_traj curcuma_core)
if(USE_PCH)
        target_precompile_headers(test_gfnff_grad_traj REUSE_FROM curcuma_core)
endif()

# Claude Generated (Aug 2026): analytic vs finite-difference gradient across a
# react-topology rebuild event (topology_mode=react bond formation).
add_executable(test_gfnff_react_fd unit/test_gfnff_react_fd.cpp)
target_link_libraries(test_gfnff_react_fd curcuma_core)
if(USE_PCH)
        target_precompile_headers(test_gfnff_react_fd REUSE_FROM curcuma_core)
endif()
add_test(NAME gfnff_react_fd_gradient
         COMMAND test_gfnff_react_fd
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

# Claude Generated (Sep 2026): GeometryTools angle/dihedral/radius of gyration.
# External potentials: parsing and selection resolution. Claude Generated 2026.
add_executable(test_external_potentials test_external_potentials.cpp)
target_link_libraries(test_external_potentials curcuma_cap curcuma_core)
add_test(NAME external_potentials COMMAND test_external_potentials)
set_tests_properties(external_potentials PROPERTIES TIMEOUT 300)

add_executable(test_geometry_tools test_geometry_tools.cpp)
target_link_libraries(test_geometry_tools curcuma_core)
if(USE_PCH)
        target_precompile_headers(test_geometry_tools REUSE_FROM curcuma_core)
endif()
add_test(NAME geometry_tools COMMAND test_geometry_tools)
set_tests_properties(geometry_tools PROPERTIES TIMEOUT 60)

# Claude Generated (Sep 2026): react-scan bookkeeping — refractory count, authoritative
# empty bond set, exchange-resolution sigma counts, event record, bond orders.
add_executable(test_gfnff_react_filters test_gfnff_react_filters.cpp)
target_link_libraries(test_gfnff_react_filters curcuma_core)
if(USE_PCH)
        target_precompile_headers(test_gfnff_react_filters REUSE_FROM curcuma_core)
endif()
add_test(NAME gfnff_react_filters
         COMMAND test_gfnff_react_filters
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(gfnff_react_filters PROPERTIES TIMEOUT 120 LABELS "gfnff;react")
# Claude Generated (Sep 27, 2026): frag_charge_model ensemble must not depend on the geometry
# the topology was built at (Known Issue #31; check 5 of cli_gfnff_05_frag_charge_ensemble,
# which needs a reused calculator instance the -sp CLI cannot express).
add_executable(test_gfnff_frag_charge_history unit/test_gfnff_frag_charge_history.cpp)
target_link_libraries(test_gfnff_frag_charge_history curcuma_core)
if(USE_PCH)
        target_precompile_headers(test_gfnff_frag_charge_history REUSE_FROM curcuma_core)
endif()
add_test(NAME gfnff_frag_charge_history
         COMMAND test_gfnff_frag_charge_history
                 ${CMAKE_CURRENT_BINARY_DIR}/molecules/staged/cl2m_ea25.xyz
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(gfnff_frag_charge_history PROPERTIES TIMEOUT 120 LABELS "gfnff;frag_charge")

# Claude Generated (Oct 2026): the bounded placement selection of frag_charge_model ensemble
# (GFNFF::fragSelectPlacements) returns the same placements in the same order as the former full
# enumeration (20000 random cases), and scales to hundreds of fragment groups (docs/FRAG_CHARGE_MODEL.md).
add_executable(test_frag_charge_selection unit/test_frag_charge_selection.cpp)
target_link_libraries(test_frag_charge_selection curcuma_core)
if(USE_PCH)
        target_precompile_headers(test_frag_charge_selection REUSE_FROM curcuma_core)
endif()
add_test(NAME gfnff_frag_charge_selection COMMAND test_frag_charge_selection 20000)
set_tests_properties(gfnff_frag_charge_selection PROPERTIES TIMEOUT 300 LABELS "gfnff;frag_charge")

# Claude Generated (Dec 2026): row kernels of the EEQ product, AVX-512 and AVX2 against the plain code, bit by bit
add_executable(test_eeq_row_kernels unit/test_eeq_row_kernels.cpp)
target_include_directories(test_eeq_row_kernels PRIVATE ${CMAKE_SOURCE_DIR})
add_test(NAME eeq_row_kernels COMMAND test_eeq_row_kernels)
set_tests_properties(eeq_row_kernels PROPERTIES TIMEOUT 60 LABELS "gfnff;eeq;unit")
add_test(NAME gfnff_eeq_matrix_free COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_gfnff_eeq_matrix_free.py
    $<TARGET_FILE:curcuma> ${CMAKE_CURRENT_SOURCE_DIR}/structures/bulk/peo201-water500.xyz)
set_tests_properties(gfnff_eeq_matrix_free PROPERTIES TIMEOUT 300 LABELS "gfnff;eeq")

# Claude Generated (Oct 2026): -gpu backend vs EEQ solver names (rocm: auto/cholesky/ppcg/sytrf; vulkan: all) - name logic, no device.
add_executable(test_eeq_gpu_supports unit/test_eeq_gpu_supports.cpp)
target_link_libraries(test_eeq_gpu_supports curcuma_core)
if(USE_PCH)
        target_precompile_headers(test_eeq_gpu_supports REUSE_FROM curcuma_core)
endif()
add_test(NAME eeq_gpu_supports COMMAND test_eeq_gpu_supports)
set_tests_properties(eeq_gpu_supports PROPERTIES TIMEOUT 60 LABELS "gfnff;eeq")

# Copy reference data to build tree so tests can find them
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/reference_data
     DESTINATION ${CMAKE_CURRENT_BINARY_DIR})

# Register all reference data files as individual CTests
file(GLOB GFNFF_REF_FILES "${CMAKE_CURRENT_SOURCE_DIR}/reference_data/*.ref.json")
foreach(REF_FILE ${GFNFF_REF_FILES})
    get_filename_component(MOL_NAME ${REF_FILE} NAME_WE)
    set(TEST_NAME "gfnff_val_${MOL_NAME}")

    # Path to the reference file in the build directory
    set(BUILD_REF_FILE "${CMAKE_CURRENT_BINARY_DIR}/reference_data/${MOL_NAME}.ref.json")

    add_test(NAME ${TEST_NAME}
             COMMAND test_gfnff_validation ${BUILD_REF_FILE}
             WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(${TEST_NAME} PROPERTIES TIMEOUT 60 LABELS "gfnff;validation")
endforeach()

# Claude Generated (Session 5): Periodic Table utility tests
add_executable(test_periodic_table
        unit/test_periodic_table.cpp)

target_link_libraries(test_periodic_table curcuma_core)

if(USE_PCH)
        target_precompile_headers(test_periodic_table REUSE_FROM curcuma_core)
endif()

add_test(NAME test_periodic_table
         COMMAND test_periodic_table)

# Claude Generated (June 2026, Phase 0 ORCA improvement plan):
# Unit tests for ORCA interface helpers, parsers, and CG-atom guard.
add_executable(test_orca_interface
        unit/test_orca_interface.cpp)

target_link_libraries(test_orca_interface curcuma_core)

if(USE_PCH)
        target_precompile_headers(test_orca_interface REUSE_FROM curcuma_core)
endif()

add_test(NAME test_orca_interface
         COMMAND test_orca_interface)
set_tests_properties(test_orca_interface PROPERTIES TIMEOUT 30 LABELS "orca;unit")

# Claude Generated (Nov 2026): "unitcell a b c" without angles gives a 90/90/90 cell,
# "unitcell abc" gives no cell and a warning (both on the stdout checked below).
add_executable(test_xyz_comment_unitcell
        unit/test_xyz_comment_unitcell.cpp)
target_link_libraries(test_xyz_comment_unitcell curcuma_core test_molecule_registry)
if(USE_PCH)
        target_precompile_headers(test_xyz_comment_unitcell REUSE_FROM curcuma_core)
endif()
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/xyz_comment_unitcell)
add_test(NAME xyz_comment_unitcell
         COMMAND test_xyz_comment_unitcell ${CMAKE_CURRENT_BINARY_DIR}/xyz_comment_unitcell)
# PASS_REGULAR_EXPRESSION replaces the exit-code check: the success line is printed only on exit 0
set_tests_properties(xyz_comment_unitcell PROPERTIES TIMEOUT 30 LABELS "unit;pbc"
    PASS_REGULAR_EXPRESSION "no cell was read[^\n]*unitcell abc.*ALL 11 CHECKS PASSED")

# Claude Generated (May 2026, WP-D Stage B): fast_exp_neg_sq_block unit test
add_executable(test_fast_exp
        unit/test_fast_exp.cpp)

target_link_libraries(test_fast_exp curcuma_core)

if(USE_PCH)
        target_precompile_headers(test_fast_exp REUSE_FROM curcuma_core)
endif()

# Claude Generated (June 2026): opt-in multi-step EEQ PCG warm-start extrapolation.
# Drives GFN-FF (forced PCG) over a smooth trajectory of a multi-fragment system;
# asserts aspc/gauss energies == none (PCG result-neutral) and that the extrapolation
# path fired. Run via: ctest -L eeq_extrapolation
add_executable(test_eeq_extrapolation
        unit/test_eeq_extrapolation.cpp)
target_link_libraries(test_eeq_extrapolation curcuma_core)
if(USE_PCH)
        target_precompile_headers(test_eeq_extrapolation REUSE_FROM curcuma_core)
endif()
add_test(NAME test_eeq_extrapolation
         COMMAND test_eeq_extrapolation
                 ${CMAKE_CURRENT_BINARY_DIR}/molecules/larger/complex.xyz 12)
set_tests_properties(test_eeq_extrapolation PROPERTIES TIMEOUT 180 LABELS "eeq_extrapolation")

# Claude Generated (Dec 2026, H8): eeq_extrapolation for the Phase-2 projected PCG (CPU): no change without history,
# jump guard, energies/gradients not further from the direct solve than the default start, in-process 4-point FD.
add_executable(test_eeq_ppcg_warmstart
        unit/test_eeq_ppcg_warmstart.cpp)
target_link_libraries(test_eeq_ppcg_warmstart curcuma_core)
if(USE_PCH)
        target_precompile_headers(test_eeq_ppcg_warmstart REUSE_FROM curcuma_core)
endif()
add_test(NAME gfnff_eeq_ppcg_warmstart
         COMMAND test_eeq_ppcg_warmstart
                 ${CMAKE_CURRENT_BINARY_DIR}/molecules/larger/complex.xyz)
set_tests_properties(gfnff_eeq_ppcg_warmstart PROPERTIES TIMEOUT 300 LABELS "gfnff;eeq_extrapolation")

# Claude Generated (Oct 2026): a re-initialised GFN-FF calculator must equal a fresh one
# (stale EEQ phase-2 distances after InitialiseMolecule, found while labelling Delta-ML data).
curcuma_structure_path(helicene-frames17 _gfnff_reinit_set)
add_executable(test_gfnff_reinit
        unit/test_gfnff_reinit.cpp)
target_link_libraries(test_gfnff_reinit curcuma_core)
if(USE_PCH)
        target_precompile_headers(test_gfnff_reinit REUSE_FROM curcuma_core)
endif()
add_test(NAME test_gfnff_reinit
         COMMAND test_gfnff_reinit ${_gfnff_reinit_set} 8)
set_tests_properties(test_gfnff_reinit PROPERTIES TIMEOUT 120 LABELS "gfnff;unit")

add_test(NAME test_fast_exp
         COMMAND test_fast_exp)

# Claude Generated (Nov 2026, B0): stand-alone Ewald sum for point charges (ewald.h);
# NaCl Madelung vs Evjen, alpha independence, FD, supercell, charged cell; "perf" = timing scan.
add_executable(test_ewald
        unit/test_ewald.cpp)
target_link_libraries(test_ewald curcuma_core)
if(USE_PCH)
        target_precompile_headers(test_ewald REUSE_FROM curcuma_core)
endif()
add_test(NAME ewald_correctness COMMAND test_ewald)
set_tests_properties(ewald_correctness PROPERTIES TIMEOUT 120 LABELS "ewald;unit")
add_test(NAME ewald_performance COMMAND test_ewald perf)
set_tests_properties(ewald_performance PROPERTIES TIMEOUT 600 LABELS "ewald;perf")

# Claude Generated (Sep 2026): vendored fdlibm erf/acos/exp/log (CURCUMA_PORTABLE_MATH
# layer, docs/PORTABLE_ERF.md) pinned against the host libm + special values. Header-only
# functions, so no library link is needed. Run via: ctest -R test_portable_math
add_executable(test_portable_math unit/test_portable_math.cpp)
target_include_directories(test_portable_math PRIVATE ${CMAKE_SOURCE_DIR})
add_test(NAME test_portable_math COMMAND test_portable_math)
set_tests_properties(test_portable_math PROPERTIES LABELS "portable_math;unit")

# Claude Generated (Session 5): Two-Phase EEQ System Tests
# Tests Phase 1 topology charges and Phase 2 environment corrections
add_executable(test_eeq_two_phase
        unit/test_eeq_two_phase.cpp)

target_link_libraries(test_eeq_two_phase curcuma_core)

if(USE_PCH)
        target_precompile_headers(test_eeq_two_phase REUSE_FROM curcuma_core)
endif()

add_test(NAME test_eeq_two_phase
         COMMAND test_eeq_two_phase)

# Claude Generated (Jul 2026): GFN-FF topology re-entrancy regression guard.
# calculateTopologyInfoOnce() must give identical charges when called twice on
# identical input, both plainly and across an EEQ cache invalidation (the MD/opt
# rebuild path). Guards the Phase-1/Phase-2 Cholesky cache collision.
add_executable(test_gfnff_topology_reentrancy
        unit/test_gfnff_topology_reentrancy.cpp)

target_link_libraries(test_gfnff_topology_reentrancy curcuma_core)

if(USE_PCH)
        target_precompile_headers(test_gfnff_topology_reentrancy REUSE_FROM curcuma_core)
endif()

add_test(NAME test_gfnff_topology_reentrancy
         COMMAND test_gfnff_topology_reentrancy ${CMAKE_CURRENT_BINARY_DIR})

# Claude Generated (Sep 2026, Known Issue #32): energy-only calls on a reused GFN-FF
# calculator must use their own CN (Coulomb chi(CN)) and D4 C6, not the last gradient
# call's. Checks FD-vs-analytic via NumGrad (reused energy-only calls), energy-only vs
# gradient call at one geometry, and reused vs fresh Coulomb / total / D4 dispersion
# energies (the last two fail when only the CN fix, not the C6 refresh, is present).
add_executable(test_gfnff_stale_cn unit/test_gfnff_stale_cn.cpp)
target_link_libraries(test_gfnff_stale_cn curcuma_core test_molecule_registry)
if(USE_PCH)
        target_precompile_headers(test_gfnff_stale_cn REUSE_FROM curcuma_core)
endif()
add_test(NAME gfnff_stale_cn_energy_only
         COMMAND test_gfnff_stale_cn
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(gfnff_stale_cn_energy_only
    PROPERTIES TIMEOUT 300 LABELS "gfnff;stale_cn")

# Claude Generated: PolymerBuild sequence parser tests (prime notation)
add_executable(test_polymerbuild_sequence
        unit/test_polymerbuild_sequence.cpp)

target_link_libraries(test_polymerbuild_sequence curcuma_core)

if(USE_PCH)
        target_precompile_headers(test_polymerbuild_sequence REUSE_FROM curcuma_core)
endif()

add_test(NAME test_polymerbuild_sequence
         COMMAND test_polymerbuild_sequence)

# Claude Generated: PolymerBuild structural tests (Xx selection, geometry comparison)
curcuma_stage_structures(${CMAKE_CURRENT_BINARY_DIR}/polymerbuild fragment_2xx=polymerbuild-fragment-2xx)

add_executable(test_polymerbuild_structure
        unit/test_polymerbuild_structure.cpp)

target_link_libraries(test_polymerbuild_structure curcuma_core)

if(USE_PCH)
        target_precompile_headers(test_polymerbuild_structure REUSE_FROM curcuma_core)
endif()

add_test(NAME test_polymerbuild_structure
         COMMAND test_polymerbuild_structure
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(test_polymerbuild_structure PROPERTIES TIMEOUT 120)

# PDMAEMA 4-mer built with the real optimisation: composition, bonded caps, backbone. Claude Generated 2026.
add_executable(test_polymerbuild_pdmaema test_polymerbuild_pdmaema.cpp)
target_link_libraries(test_polymerbuild_pdmaema curcuma_cap curcuma_core)
target_compile_definitions(test_polymerbuild_pdmaema PRIVATE CURCUMA_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
add_test(NAME polymerbuild_pdmaema COMMAND test_polymerbuild_pdmaema)
set_tests_properties(polymerbuild_pdmaema PROPERTIES TIMEOUT 600)
# 30-mer: about 6 minutes (Oct 2026, one run), so it is not part of the default ctest run.
# Enable with -DCURCUMA_LONG_TESTS=ON, run with ctest -L long.
option(CURCUMA_LONG_TESTS "Register tests that run for minutes (label 'long')" OFF)
if(CURCUMA_LONG_TESTS)
    add_test(NAME polymerbuild_pdmaema_30 COMMAND test_polymerbuild_pdmaema A30)
    set_tests_properties(polymerbuild_pdmaema_30 PROPERTIES TIMEOUT 1800 LABELS long)
    add_test(NAME polymerbuild_pdmaema_ab15 COMMAND test_polymerbuild_pdmaema AB15)
    set_tests_properties(polymerbuild_pdmaema_ab15 PROPERTIES TIMEOUT 3600 LABELS long)
endif()

# Claude Generated (April 2026): CPU GFN-FF analytical vs numerical gradient test
# Tests gradient correctness for all built-in molecules (H2O, CH4, CH3OH, CH3OCH3).
# gfnff_numgrad_builtin compares the analytical Gradient() against the FULL finite
# difference (NumGrad, EEQ + CN recomputed each step) — the physically meaningful
# total derivative an optimiser/MD consumes.
add_executable(test_gfnff_numgrad unit/test_gfnff_numgrad.cpp)
target_link_libraries(test_gfnff_numgrad curcuma_core test_molecule_registry)

if(USE_PCH)
    target_precompile_headers(test_gfnff_numgrad REUSE_FROM curcuma_core)
endif()

add_test(NAME gfnff_numgrad_builtin
         COMMAND test_gfnff_numgrad
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(gfnff_numgrad_builtin
    PROPERTIES TIMEOUT 120 LABELS "gfnff;gradient;cpu")

# NOTE (Claude Generated, June 2026): the former gfnff_numgrad_fixed_charges ctest was
# removed. It compared the analytical gradient against the FIXED-charge finite difference
# (--fixed-charges, EEQ frozen) on the premise that the analytical gradient was a
# frozen-charge approximation (no dq/dx). That premise is obsolete: since the Feb-2026
# Coulomb Term-1b / dynamic-charge gradient work the analytical Gradient() is the TOTAL
# derivative (it includes the charge response), so it correctly disagrees with the
# fixed-charge partial derivative — for polar molecules the charge-response term is large
# and opposes the partial geometry term (H2O: total -1.2e-2 vs partial +2.9e-2 Eh/Bohr).
# The full-EEQ gfnff_numgrad_builtin validates the gradient; the --fixed-charges flag is
# retained on the binary for manual formula diagnostics only (not a pass/fail gate).

# Claude Generated (WP5, June 2026): GFN-FF self-consistent ALPB solvation gradient.
# Analytical Gradient() vs NumGrad() (full FD incl. solvated EEQ re-solve) in water.
# Same 5e-3 Eh/Bohr full-EEQ tolerance as the gas-phase test (the reference gfnff
# gradient is itself frozen-charge — see docs/SQM_SOLVATION_WP.md WP5/S5).
add_test(NAME gfnff_numgrad_alpb_water
         COMMAND test_gfnff_numgrad --solvent water
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(gfnff_numgrad_alpb_water
    PROPERTIES TIMEOUT 180 LABELS "gfnff;gradient;solvation;cpu")

# Claude Generated (June 2026): native GFN1/GFN2 ALPB-solvation gradient test.
# Analytical XTB::Gradient() vs central finite difference of the total energy,
# GFN1 (CM5) + GFN2 (Mulliken) in water. See docs/SQM_SOLVATION_WP.md (WP1.4).
add_executable(test_xtb_solvation_numgrad unit/test_xtb_solvation_numgrad.cpp)
target_link_libraries(test_xtb_solvation_numgrad curcuma_core test_molecule_registry)
target_include_directories(test_xtb_solvation_numgrad PRIVATE ${CMAKE_SOURCE_DIR})
if(USE_PCH)
    target_precompile_headers(test_xtb_solvation_numgrad REUSE_FROM curcuma_core)
endif()
add_test(NAME xtb_solvation_numgrad
         COMMAND test_xtb_solvation_numgrad
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(xtb_solvation_numgrad
    PROPERTIES TIMEOUT 180 LABELS "sqm;solvation;gradient;cpu")

# Claude Generated (March 2026): GPU GFN-FF Validation Test (gfnff GPU vs CPU)
# Only built and registered when USE_CUDA=ON
if(USE_CUDA)
    add_executable(test_gfnff_gpu unit/test_gfnff_gpu.cpp)
    # Sep 2026: USE_CUDA no longer propagates from curcuma_core (the backend is a
    # plugin); the test links the plugin directly for the GFNFFGPUComputationalMethod
    # typeinfo it dynamic_casts to.
    target_link_libraries(test_gfnff_gpu curcuma_core curcuma_cuda CUDA::cudart)
    # S1 (Nov 2026): source root for the geometry_file paths of the .ref.json files (they are relative to a build
    # directory inside the repository; a build directory elsewhere found no structure).
    target_compile_definitions(test_gfnff_gpu PRIVATE USE_CUDA CURCUMA_SOURCE_DIR="${CMAKE_SOURCE_DIR}")

    if(USE_PCH)
        target_precompile_headers(test_gfnff_gpu REUSE_FROM curcuma_core)
    endif()

    # Built-in molecule test (water, methane, ethanol) — no arguments
    add_test(NAME gfnff_gpu_builtin_molecules
             COMMAND test_gfnff_gpu
             WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(gfnff_gpu_builtin_molecules
        PROPERTIES TIMEOUT 120 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;validation")

    # Per-molecule tests using the same reference data as CPU GFN-FF validation
    foreach(REF_FILE ${GFNFF_REF_FILES})
        get_filename_component(MOL_NAME ${REF_FILE} NAME_WE)
        set(BUILD_REF_FILE "${CMAKE_CURRENT_BINARY_DIR}/reference_data/${MOL_NAME}.ref.json")
        set(GPU_TEST_NAME "gfnff_gpu_vs_cpu_${MOL_NAME}")

        add_test(NAME ${GPU_TEST_NAME}
                 COMMAND test_gfnff_gpu ${BUILD_REF_FILE}
                 WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
        set_tests_properties(${GPU_TEST_NAME}
            PROPERTIES TIMEOUT 120 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;validation")
    endforeach()

    # Claude Generated (Nov 2026, S0): the CUDA wrapper refuses a periodic cell even when the guard is bypassed
    add_executable(test_gfnff_gpu_pbc_refuse unit/test_gfnff_gpu_pbc_refuse.cpp)
    target_link_libraries(test_gfnff_gpu_pbc_refuse curcuma_core curcuma_cuda CUDA::cudart test_molecule_registry)
    target_compile_definitions(test_gfnff_gpu_pbc_refuse PRIVATE USE_CUDA)
    if(USE_PCH)
        target_precompile_headers(test_gfnff_gpu_pbc_refuse REUSE_FROM curcuma_core)
    endif()
    add_test(NAME gfnff_gpu_pbc_refuse COMMAND test_gfnff_gpu_pbc_refuse WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(gfnff_gpu_pbc_refuse PROPERTIES TIMEOUT 120 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;pbc")
endif()
# Claude Generated (Nov 24, 2026, ROCm parity B1): the same refusal/opt-in checks on the ROCm wrapper (hybrid accepted
# since B1). Needs a HIP device.
if(USE_ROCM)
    add_executable(test_gfnff_rocm_pbc_refuse unit/test_gfnff_gpu_pbc_refuse.cpp)
    target_link_libraries(test_gfnff_rocm_pbc_refuse curcuma_core curcuma_rocm test_molecule_registry)
    target_compile_definitions(test_gfnff_rocm_pbc_refuse PRIVATE USE_ROCM GFNFF_PBC_REFUSE_ROCM)
    if(USE_PCH)
        target_precompile_headers(test_gfnff_rocm_pbc_refuse REUSE_FROM curcuma_core)
    endif()
    add_test(NAME gfnff_rocm_pbc_refuse COMMAND test_gfnff_rocm_pbc_refuse WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(gfnff_rocm_pbc_refuse PROPERTIES TIMEOUT 120 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;pbc;rocm")

    # Claude Generated (Dec 2026, docs/ROCM_EEQ_DENSE_2026-12-02.md, F9/F10): the ROCm EEQ solver allocates the N^2
    # matrix only on first use; CudaBuffer counts above INT_MAX and EEQSolverHip(46341) dense solves are refused
    # before any allocation (hipMemGetInfo). Skipped (77) without a HIP device.
    add_executable(test_eeq_rocm_dense_alloc unit/test_eeq_rocm_dense_alloc.cpp)
    target_link_libraries(test_eeq_rocm_dense_alloc curcuma_rocm curcuma_core test_molecule_registry ${ROCM_HIP_RT})
    target_include_directories(test_eeq_rocm_dense_alloc PRIVATE ${PROJECT_SOURCE_DIR} /opt/rocm/include)
    target_compile_definitions(test_eeq_rocm_dense_alloc PRIVATE USE_ROCM __HIP_PLATFORM_AMD__)
    add_test(NAME eeq_rocm_dense_alloc COMMAND test_eeq_rocm_dense_alloc WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(eeq_rocm_dense_alloc
        PROPERTIES TIMEOUT 120 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;rocm;eeq" SKIP_RETURN_CODE 77)
endif()

# Claude Generated (Nov 2026, S1): local GFN-FF terms with a cell on the CUDA device against the CPU, term by term
# (pbc_* structures, invariance, supercell, FD, Verlet wrap, bitwise). Built in every configuration; without CUDA
# the program returns 77 (ctest "skipped").
add_executable(test_gfnff_gpu_pbc_terms unit/test_gfnff_gpu_pbc_terms.cpp)
target_link_libraries(test_gfnff_gpu_pbc_terms curcuma_core test_molecule_registry)
if(USE_CUDA)
    target_link_libraries(test_gfnff_gpu_pbc_terms curcuma_cuda CUDA::cudart)
    target_compile_definitions(test_gfnff_gpu_pbc_terms PRIVATE USE_CUDA)
endif()
if(USE_PCH)
    target_precompile_headers(test_gfnff_gpu_pbc_terms REUSE_FROM curcuma_core)
endif()
add_test(NAME gfnff_gpu_pbc_terms COMMAND test_gfnff_gpu_pbc_terms WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(gfnff_gpu_pbc_terms PROPERTIES TIMEOUT 900 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;pbc" SKIP_RETURN_CODE 77)
# Claude Generated (Nov 2026, ROCm parity A2): the same checks on the ROCm device (HIP method class linked from the
# plugin, same structures and thresholds); 77 when no HIP device answers. docs/ROCM_PARITY_A2.md.
if(USE_ROCM)
    add_executable(test_gfnff_rocm_pbc_terms unit/test_gfnff_gpu_pbc_terms.cpp)
    target_link_libraries(test_gfnff_rocm_pbc_terms curcuma_core test_molecule_registry curcuma_rocm)
    target_compile_definitions(test_gfnff_rocm_pbc_terms PRIVATE USE_ROCM GFNFF_PBC_TERMS_ROCM)
    if(USE_PCH)
        target_precompile_headers(test_gfnff_rocm_pbc_terms REUSE_FROM curcuma_core)
    endif()
    add_test(NAME gfnff_rocm_pbc_terms COMMAND test_gfnff_rocm_pbc_terms WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(gfnff_rocm_pbc_terms PROPERTIES TIMEOUT 900 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;pbc;rocm"
                         SKIP_RETURN_CODE 77)
endif()

# Claude Generated (Nov 2026, S2): the CUDA periodic hybrid (local terms on the device, periodic EEQ + Ewald Coulomb on
# the host) against the CPU periodic path: charges, energy, gradient, FD gate, invariances, bitwise. 77 without CUDA.
add_executable(test_gfnff_gpu_pbc_hybrid unit/test_gfnff_gpu_pbc_hybrid.cpp)
target_link_libraries(test_gfnff_gpu_pbc_hybrid curcuma_core test_molecule_registry)
if(USE_CUDA)
    target_link_libraries(test_gfnff_gpu_pbc_hybrid curcuma_cuda CUDA::cudart)
    target_compile_definitions(test_gfnff_gpu_pbc_hybrid PRIVATE USE_CUDA)
endif()
if(USE_PCH)
    target_precompile_headers(test_gfnff_gpu_pbc_hybrid REUSE_FROM curcuma_core)
endif()
add_test(NAME gfnff_gpu_pbc_hybrid COMMAND test_gfnff_gpu_pbc_hybrid WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(gfnff_gpu_pbc_hybrid PROPERTIES TIMEOUT 1800 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;pbc" SKIP_RETURN_CODE 77)
# Claude Generated (Nov 24, 2026, ROCm parity B1): the same checks on the ROCm hybrid (HIP method class from the plugin,
# same boxes and thresholds); 77 when no HIP device answers. docs/ROCM_PARITY_B1.md.
if(USE_ROCM)
    add_executable(test_gfnff_rocm_pbc_hybrid unit/test_gfnff_gpu_pbc_hybrid.cpp)
    target_link_libraries(test_gfnff_rocm_pbc_hybrid curcuma_core test_molecule_registry curcuma_rocm)
    target_compile_definitions(test_gfnff_rocm_pbc_hybrid PRIVATE USE_ROCM GFNFF_PBC_HYBRID_ROCM)
    if(USE_PCH)
        target_precompile_headers(test_gfnff_rocm_pbc_hybrid REUSE_FROM curcuma_core)
    endif()
    add_test(NAME gfnff_rocm_pbc_hybrid COMMAND test_gfnff_rocm_pbc_hybrid WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(gfnff_rocm_pbc_hybrid PROPERTIES TIMEOUT 1800 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;pbc;rocm"
                         SKIP_RETURN_CODE 77)
endif()

# Claude Generated (Nov 2026, GPU_PERIODIC_GAPS A1): atomic virial of the CUDA hybrid against the CPU per term, FD gate
# under cell scaling, bitwise repeat, cell update, NPT smoke test (SimpleMD Berendsen CPU vs GPU). 77 without CUDA.
add_executable(test_gfnff_gpu_pbc_virial unit/test_gfnff_gpu_pbc_virial.cpp)
target_link_libraries(test_gfnff_gpu_pbc_virial curcuma_core test_molecule_registry)
if(USE_CUDA)
    target_link_libraries(test_gfnff_gpu_pbc_virial curcuma_cuda CUDA::cudart)
    target_compile_definitions(test_gfnff_gpu_pbc_virial PRIVATE USE_CUDA)
endif()
if(USE_PCH)
    target_precompile_headers(test_gfnff_gpu_pbc_virial REUSE_FROM curcuma_core)
endif()
add_test(NAME gfnff_gpu_pbc_virial COMMAND test_gfnff_gpu_pbc_virial WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(gfnff_gpu_pbc_virial PROPERTIES TIMEOUT 1800 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;pbc;simplemd" SKIP_RETURN_CODE 77)
# Claude Generated (Dec 19, 2026): the CUDA counterparts of the ROCm PME tests (device PME against the CPU PME and the device
# direct Ewald sum; virial against finite differences with PME) and the device cell lists against the all-pairs searches.
# docs/GFNFF_PME_ROCM_PORT.md
add_test(NAME gfnff_gpu_pbc_virial_pme COMMAND test_gfnff_gpu_pbc_virial --pme WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(gfnff_gpu_pbc_virial_pme PROPERTIES TIMEOUT 900 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;pbc" SKIP_RETURN_CODE 77)
if(USE_CUDA)
    find_package(Python3 COMPONENTS Interpreter)
    add_test(NAME gfnff_gpu_pme
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_gfnff_rocm_pme.py $<TARGET_FILE:curcuma> cuda)
    set_tests_properties(gfnff_gpu_pme PROPERTIES TIMEOUT 900 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;pbc" SKIP_RETURN_CODE 77)
    add_test(NAME gfnff_gpu_cell_lists
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_gfnff_gpu_cell_lists.py $<TARGET_FILE:curcuma> cuda)
    set_tests_properties(gfnff_gpu_cell_lists PROPERTIES TIMEOUT 1800 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;pbc" SKIP_RETURN_CODE 77)
    add_test(NAME gfnff_gpu_farfield
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_gfnff_gpu_farfield.py $<TARGET_FILE:curcuma> cuda)
    set_tests_properties(gfnff_gpu_farfield PROPERTIES TIMEOUT 900 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu" SKIP_RETURN_CODE 77)
    # Claude Generated (Dec 25, 2026): the -gfnff.dev_cuda_* switches of the SYCL techniques: bitwise A/B (same binary),
    # negative control of the sphere bound, rounding-changing opt-ins against the CPU, FD gate with coulomb_xe.
    # docs/GFNFF_CUDA_SYCL_TECHNIQUES_2026-12.md, section "Tests"
    foreach(_m ab_small ab_large sphere vs_cpu fd)
        string(REPLACE "vs_cpu" "cpu" _arg ${_m})
        add_test(NAME gfnff_gpu_tuned_${_m}
                 COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_gfnff_cuda_tuned.py $<TARGET_FILE:curcuma>
                         ${CMAKE_CURRENT_SOURCE_DIR}/structures ${_arg})
        set_tests_properties(gfnff_gpu_tuned_${_m} PROPERTIES TIMEOUT 600 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu" SKIP_RETURN_CODE 77)
    endforeach()
    set_tests_properties(gfnff_gpu_tuned_ab_large PROPERTIES LABELS "gfnff_gpu;gpu;pbc")
endif()
# Claude Generated (Dec 2026): gfn1/gfn2 with d shells, blocks of atom pairs against the former loops
find_package(Python3 COMPONENTS Interpreter)
add_test(NAME xtb_pair_blocks_d
         COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_xtb_pair_blocks.py $<TARGET_FILE:curcuma> ${CMAKE_CURRENT_SOURCE_DIR}/structures)
set_tests_properties(xtb_pair_blocks_d PROPERTIES TIMEOUT 300 LABELS "gfn1;gfn2")
# Claude Generated (Dec 2026): the gfn1/gfn2 checks written for Intel GPUs on CUDA (docs/SQM_PLATFORM_TASKS_2026-12.md, C1).
# No "spin" mode: it asks for the rotation steps per spin.
if(USE_CUDA)
    find_package(Python3 COMPONENTS Interpreter)
    foreach(_m sp options open periodic md fd)
        add_test(NAME xtb_cuda_${_m}
                 COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_xtb_sycl.py $<TARGET_FILE:curcuma>
                         ${CMAKE_CURRENT_SOURCE_DIR}/structures ${_m})
        set_tests_properties(xtb_cuda_${_m} PROPERTIES TIMEOUT 900 RESOURCE_LOCK "gpu" LABELS "xtb_gpu;gpu" SKIP_RETURN_CODE 77
            ENVIRONMENT "CURCUMA_CHECK_BACKEND=cuda")
    endforeach()
    if(NOT USE_SYCL)
        add_executable(test_xtb_gpu_series test_xtb_gpu_series.cpp)
        target_include_directories(test_xtb_gpu_series PRIVATE ${CMAKE_SOURCE_DIR})
        target_link_libraries(test_xtb_gpu_series PRIVATE curcuma_core)
        foreach(_m gfn2 gfn1)
            add_test(NAME xtb_cuda_series_${_m}
                     COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_xtb_sycl.py $<TARGET_FILE:curcuma>
                             ${CMAKE_CURRENT_SOURCE_DIR}/structures series_${_m} $<TARGET_FILE:test_xtb_gpu_series>)
            set_tests_properties(xtb_cuda_series_${_m} PROPERTIES TIMEOUT 900 RESOURCE_LOCK "gpu" LABELS "xtb_gpu;gpu" SKIP_RETURN_CODE 77
                ENVIRONMENT "CURCUMA_PLUGIN_DIR=${CMAKE_BINARY_DIR};CURCUMA_CHECK_BACKEND=cuda")
        endforeach()
    endif()
endif()
# Claude Generated (Dec 2026): Intel GPUs, docs/GFNFF_SYCL.md. Separate from USE_CUDA/USE_ROCM: only the plugin is tested.
if(USE_SYCL)
    find_package(Python3 COMPONENTS Interpreter)
    foreach(_m sp shifted md solvers fp32 periodic md_periodic split)
        add_test(NAME gfnff_sycl_${_m}
                 COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_gfnff_sycl.py $<TARGET_FILE:curcuma>
                         ${CMAKE_CURRENT_SOURCE_DIR}/structures ${_m})
        set_tests_properties(gfnff_sycl_${_m} PROPERTIES TIMEOUT 900 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;sycl" SKIP_RETURN_CODE 77)
    endforeach()
    foreach(_m sp options open spin periodic md fd tight molecules distributed pieces host_integrals pattern_gfn2 pattern_gfn1)
        add_test(NAME xtb_sycl_${_m}
                 COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_xtb_sycl.py $<TARGET_FILE:curcuma>
                         ${CMAKE_CURRENT_SOURCE_DIR}/structures ${_m})
        set_tests_properties(xtb_sycl_${_m} PROPERTIES TIMEOUT 900 RESOURCE_LOCK "gpu" LABELS "xtb_gpu;gpu;sycl" SKIP_RETURN_CODE 77)
    endforeach()
    # one calculator over 16 geometries (as -md) against fresh ones; the script only checks that a device is there
    add_executable(test_xtb_gpu_series test_xtb_gpu_series.cpp)
    target_include_directories(test_xtb_gpu_series PRIVATE ${CMAKE_SOURCE_DIR})
    target_link_libraries(test_xtb_gpu_series PRIVATE curcuma_core)
    foreach(_m gfn2 gfn1)
        add_test(NAME xtb_sycl_series_${_m}
                 COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_xtb_sycl.py $<TARGET_FILE:curcuma>
                         ${CMAKE_CURRENT_SOURCE_DIR}/structures series_${_m} $<TARGET_FILE:test_xtb_gpu_series>)
        set_tests_properties(xtb_sycl_series_${_m} PROPERTIES TIMEOUT 900 RESOURCE_LOCK "gpu" LABELS "xtb_gpu;gpu;sycl" SKIP_RETURN_CODE 77
            ENVIRONMENT "CURCUMA_PLUGIN_DIR=${CMAKE_BINARY_DIR}")
    endforeach()
    add_test(NAME gfnff_sycl_farfield
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_gfnff_gpu_farfield.py $<TARGET_FILE:curcuma> sycl)
    set_tests_properties(gfnff_sycl_farfield PROPERTIES TIMEOUT 900 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;sycl" SKIP_RETURN_CODE 77)
endif()
# Claude Generated (Nov 24, 2026, ROCm parity B2): the same test on the ROCm hybrid (HIP method class, -gpu rocm in (e)).
# Claude Generated (Dec 20, 2026): FD gate of the frozen-CN surface (-gfnff.static_cn true), CPU always, ROCm device when built.
add_executable(test_gfnff_static_cn_fd unit/test_gfnff_static_cn_fd.cpp)
target_link_libraries(test_gfnff_static_cn_fd curcuma_core test_molecule_registry)
foreach(_sm static_cn static_charges static_all)
    add_test(NAME gfnff_${_sm}_fd_cpu COMMAND test_gfnff_static_cn_fd cpu ${_sm} WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(gfnff_${_sm}_fd_cpu PROPERTIES TIMEOUT 600 LABELS "gfnff;gradient")
endforeach()
if(USE_CUDA)
    add_executable(test_gfnff_cuda_static_cn_fd unit/test_gfnff_static_cn_fd.cpp)
    target_link_libraries(test_gfnff_cuda_static_cn_fd curcuma_core test_molecule_registry curcuma_cuda CUDA::cudart)
    target_compile_definitions(test_gfnff_cuda_static_cn_fd PRIVATE USE_CUDA GFNFF_STATICFD_CUDA)
    foreach(_sm static_cn static_charges static_all)
        add_test(NAME gfnff_cuda_${_sm}_fd COMMAND test_gfnff_cuda_static_cn_fd cuda ${_sm} WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
        set_tests_properties(gfnff_cuda_${_sm}_fd PROPERTIES TIMEOUT 900 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;gradient"
                             SKIP_RETURN_CODE 77)
    endforeach()
endif()
if(USE_ROCM)
    add_executable(test_gfnff_rocm_pbc_virial unit/test_gfnff_gpu_pbc_virial.cpp)
    target_link_libraries(test_gfnff_rocm_pbc_virial curcuma_core test_molecule_registry curcuma_rocm)
    target_compile_definitions(test_gfnff_rocm_pbc_virial PRIVATE USE_ROCM GFNFF_PBC_VIRIAL_ROCM)
    if(USE_PCH)
        target_precompile_headers(test_gfnff_rocm_pbc_virial REUSE_FROM curcuma_core)
    endif()
    add_executable(test_gfnff_rocm_static_cn_fd unit/test_gfnff_static_cn_fd.cpp)
    target_link_libraries(test_gfnff_rocm_static_cn_fd curcuma_core test_molecule_registry curcuma_rocm)
    target_compile_definitions(test_gfnff_rocm_static_cn_fd PRIVATE USE_ROCM GFNFF_STATICFD_ROCM)
    foreach(_sm static_cn static_charges static_all)
        add_test(NAME gfnff_rocm_${_sm}_fd COMMAND test_gfnff_rocm_static_cn_fd rocm ${_sm} WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
        set_tests_properties(gfnff_rocm_${_sm}_fd PROPERTIES TIMEOUT 900 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;rocm;gradient"
                             SKIP_RETURN_CODE 77)
    endforeach()
    add_test(NAME gfnff_rocm_pbc_virial COMMAND test_gfnff_rocm_pbc_virial WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    # Claude Generated (Dec 17, 2026): checks (a) GPU vs CPU and (b) FD of the virial with the device PME (docs/GFNFF_PME.md)
    add_test(NAME gfnff_rocm_pbc_virial_pme COMMAND test_gfnff_rocm_pbc_virial --pme WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(gfnff_rocm_pbc_virial_pme PROPERTIES TIMEOUT 900 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;pbc;rocm"
                         SKIP_RETURN_CODE 77)
    set_tests_properties(gfnff_rocm_pbc_virial PROPERTIES TIMEOUT 1800 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;pbc;simplemd;rocm"
                         SKIP_RETURN_CODE 77)
endif()

# Claude Generated (Nov 2026, GPU_PERIODIC_GAPS A2/S3): device Ewald of the CUDA hybrid against the CPU and the host-Ewald
# hybrid (charges, energy, gradient, virial), FD gates, bitwise repeat, fault-injected fallbacks. 77 without CUDA.
add_executable(test_gfnff_gpu_pbc_ewald unit/test_gfnff_gpu_pbc_ewald.cpp)
target_link_libraries(test_gfnff_gpu_pbc_ewald curcuma_core test_molecule_registry)
if(USE_CUDA)
    target_link_libraries(test_gfnff_gpu_pbc_ewald curcuma_cuda CUDA::cudart)
    target_compile_definitions(test_gfnff_gpu_pbc_ewald PRIVATE USE_CUDA)
endif()
if(USE_PCH)
    target_precompile_headers(test_gfnff_gpu_pbc_ewald REUSE_FROM curcuma_core)
endif()
add_test(NAME gfnff_gpu_pbc_ewald COMMAND test_gfnff_gpu_pbc_ewald WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(gfnff_gpu_pbc_ewald PROPERTIES TIMEOUT 1800 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;pbc" SKIP_RETURN_CODE 77)
# Claude Generated (Dec 2026, triclinic stage 4): CUDA hybrid in skewed cells against the CPU (Ewald and PME), supercell,
# FD gate, strain virial with shears, bitwise repeat. 77 without CUDA or a device.
add_executable(test_gfnff_gpu_pbc_triclinic unit/test_gfnff_gpu_pbc_triclinic.cpp)
target_link_libraries(test_gfnff_gpu_pbc_triclinic curcuma_core test_molecule_registry)
if(USE_CUDA)
    target_link_libraries(test_gfnff_gpu_pbc_triclinic curcuma_cuda CUDA::cudart)
    target_compile_definitions(test_gfnff_gpu_pbc_triclinic PRIVATE USE_CUDA)
endif()
if(USE_PCH)
    target_precompile_headers(test_gfnff_gpu_pbc_triclinic REUSE_FROM curcuma_core)
endif()
add_test(NAME gfnff_gpu_pbc_triclinic COMMAND test_gfnff_gpu_pbc_triclinic WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(gfnff_gpu_pbc_triclinic PROPERTIES TIMEOUT 1800 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;pbc" SKIP_RETURN_CODE 77)
add_test(NAME gfnff_gpu_pbc_triclinic_pme COMMAND test_gfnff_gpu_pbc_triclinic --pme WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(gfnff_gpu_pbc_triclinic_pme PROPERTIES TIMEOUT 1800 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;pbc" SKIP_RETURN_CODE 77)
# Dec 23, 2026 (G7): the skewed cell lists of stage 6 (>= 3 search cells per axis), CUDA only (search counters)
add_test(NAME gfnff_gpu_pbc_triclinic_cells COMMAND test_gfnff_gpu_pbc_triclinic --cells WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(gfnff_gpu_pbc_triclinic_cells PROPERTIES TIMEOUT 900 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;pbc" SKIP_RETURN_CODE 77)
add_test(NAME gfnff_gpu_pbc_triclinic_cells_pme COMMAND test_gfnff_gpu_pbc_triclinic --cells --pme WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(gfnff_gpu_pbc_triclinic_cells_pme PROPERTIES TIMEOUT 900 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;pbc" SKIP_RETURN_CODE 77)
# Claude Generated (Dec 2026, triclinic stage 4c): the same source with the HIP method class and GfnffEwaldHip; 77 without a HIP device.
if(USE_ROCM)
    add_executable(test_gfnff_rocm_pbc_triclinic unit/test_gfnff_gpu_pbc_triclinic.cpp)
    target_link_libraries(test_gfnff_rocm_pbc_triclinic curcuma_core curcuma_rocm test_molecule_registry)
    target_compile_definitions(test_gfnff_rocm_pbc_triclinic PRIVATE USE_ROCM GFNFF_PBC_TRICLINIC_ROCM)
    if(USE_PCH)
        target_precompile_headers(test_gfnff_rocm_pbc_triclinic REUSE_FROM curcuma_core)
    endif()
    add_test(NAME gfnff_rocm_pbc_triclinic COMMAND test_gfnff_rocm_pbc_triclinic WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(gfnff_rocm_pbc_triclinic PROPERTIES TIMEOUT 1800 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;pbc;rocm" SKIP_RETURN_CODE 77)
    add_test(NAME gfnff_rocm_pbc_triclinic_pme COMMAND test_gfnff_rocm_pbc_triclinic --pme WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(gfnff_rocm_pbc_triclinic_pme PROPERTIES TIMEOUT 1800 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;pbc;rocm" SKIP_RETURN_CODE 77)
endif()
# Claude Generated (Nov 24, 2026, ROCm parity B1): device Ewald of the ROCm hybrid (GfnffEwaldHip), checks (a)-(d) without
# the hybrid virial (B2) plus (e) the device Ewald object vs the CPU EwaldSum incl. its pair virial; 77 without a HIP device.
if(USE_ROCM)
    add_executable(test_gfnff_rocm_pbc_ewald unit/test_gfnff_gpu_pbc_ewald.cpp)
    target_link_libraries(test_gfnff_rocm_pbc_ewald curcuma_core test_molecule_registry curcuma_rocm)
    target_compile_definitions(test_gfnff_rocm_pbc_ewald PRIVATE USE_ROCM GFNFF_PBC_EWALD_ROCM)
    if(USE_PCH)
        target_precompile_headers(test_gfnff_rocm_pbc_ewald REUSE_FROM curcuma_core)
    endif()
    add_test(NAME gfnff_rocm_pbc_ewald COMMAND test_gfnff_rocm_pbc_ewald WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(gfnff_rocm_pbc_ewald PROPERTIES TIMEOUT 1800 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;pbc;rocm"
                         SKIP_RETURN_CODE 77)
endif()

if(USE_CUDA)

    # Claude Generated (March 2026): GPU analytical vs numerical gradient test
    add_executable(test_gpu_numgrad unit/test_gpu_numgrad.cpp)
    target_link_libraries(test_gpu_numgrad curcuma_core CUDA::cudart)
    target_compile_definitions(test_gpu_numgrad PRIVATE USE_CUDA)
    if(USE_PCH)
        target_precompile_headers(test_gpu_numgrad REUSE_FROM curcuma_core)
    endif()

endif()

# Claude Generated (Sep 2026, MULTI_GPU_GAPS F-11): an energy-only call at a new geometry must
# equal a gradient call there (CPU: stale Coulomb CN; GPU: stale D4 C6).
add_executable(test_gfnff_energy_only_geometry unit/test_gfnff_energy_only_geometry.cpp)
target_link_libraries(test_gfnff_energy_only_geometry curcuma_core)
# The GPU plugin is looked up next to the executable (gpu_plugin.cpp, /proc/self/exe).
set_target_properties(test_gfnff_energy_only_geometry PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})
if(USE_PCH)
    target_precompile_headers(test_gfnff_energy_only_geometry REUSE_FROM curcuma_core)
endif()
foreach(EO_MOL triose caffeine)
    add_test(NAME gfnff_energy_only_geometry_${EO_MOL}
             COMMAND test_gfnff_energy_only_geometry
                     ${CMAKE_CURRENT_BINARY_DIR}/molecules/larger/${EO_MOL}.xyz none
             WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(gfnff_energy_only_geometry_${EO_MOL}
        PROPERTIES TIMEOUT 120 LABELS "gfnff")
    if(USE_CUDA)
        add_test(NAME gfnff_gpu_energy_only_geometry_${EO_MOL}
                 COMMAND test_gfnff_energy_only_geometry
                         ${CMAKE_CURRENT_BINARY_DIR}/molecules/larger/${EO_MOL}.xyz cuda
                 WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
        set_tests_properties(gfnff_gpu_energy_only_geometry_${EO_MOL}
            PROPERTIES TIMEOUT 120 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu")
    endif()
    # Claude Generated (Oct 2026): the same check on ROCm, with the fused dispersion gather (default) and with
    # CURCUMA_ROCM_DISP_FUSED=0 (per-pair C6/dC6dCN kernel). The fused path leaves the per-pair C6 stale in gradient
    # calls and refills it before the next energy-only call; this test is the only one that runs that refill.
    if(USE_ROCM)
        add_test(NAME gfnff_rocm_energy_only_geometry_${EO_MOL}
                 COMMAND test_gfnff_energy_only_geometry
                         ${CMAKE_CURRENT_BINARY_DIR}/molecules/larger/${EO_MOL}.xyz rocm
                 WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
        set_tests_properties(gfnff_rocm_energy_only_geometry_${EO_MOL}
            PROPERTIES TIMEOUT 120 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;rocm")
        add_test(NAME gfnff_rocm_energy_only_geometry_unfused_${EO_MOL}
                 COMMAND test_gfnff_energy_only_geometry
                         ${CMAKE_CURRENT_BINARY_DIR}/molecules/larger/${EO_MOL}.xyz rocm
                 WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
        set_tests_properties(gfnff_rocm_energy_only_geometry_unfused_${EO_MOL}
            PROPERTIES TIMEOUT 120 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;rocm"
                       ENVIRONMENT "CURCUMA_ROCM_DISP_FUSED=0")
    endif()
endforeach()


# Claude Generated (AP5, Apr 2026): GFN1/GFN2 analytical vs numerical gradient test
add_executable(test_xtb_gradient unit/test_xtb_gradient.cpp)
target_link_libraries(test_xtb_gradient curcuma_core)
if(USE_PCH)
    target_precompile_headers(test_xtb_gradient REUSE_FROM curcuma_core)
endif()

set(_GRAD_MOL_DIR ${CMAKE_CURRENT_BINARY_DIR}/sqm_reference/molecules)
foreach(_mol H2O CH4 NH3)
    add_test(NAME xtb_gradient_${_mol}
             COMMAND test_xtb_gradient ${_GRAD_MOL_DIR}/${_mol}.xyz
             WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(xtb_gradient_${_mol}
        PROPERTIES TIMEOUT 120 LABELS "gradient;native_xtb")
endforeach()

# Claude Generated (WP4, Jun 2026): native self-contained symmetric eigensolver
# (the `-eigensolver native` backend) vs Eigen on random symmetric matrices.
add_executable(test_native_eigensolver unit/test_native_eigensolver.cpp)
target_link_libraries(test_native_eigensolver curcuma_core)
if(USE_PCH)
    target_precompile_headers(test_native_eigensolver REUSE_FROM curcuma_core)
endif()
add_test(NAME native_eigensolver COMMAND test_native_eigensolver
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
# OMP_WAIT_POLICY=passive: with more threads than cores in several processes the spinning barriers of libgomp take 12 s instead of 0.8 s
set_tests_properties(native_eigensolver PROPERTIES TIMEOUT 60 LABELS "native_xtb;eigensolver" ENVIRONMENT "OMP_WAIT_POLICY=passive")

# Same binary, the alternative tridiagonalization backends (CURCUMA_EIG_TRED2):
# 'blocked' = our MKL-free BLAS-3 panel reduction with compact-WY block-Q accumulation
# (the GPU-portable kernel), 'scalar' = the unvectorized reference baseline. The default
# run above covers the solver in parts (symmetric_eigensolver.h), 'eigen' = Eigen's reduction, the path of small matrices. Claude Generated.
add_test(NAME native_eigensolver_blocked COMMAND test_native_eigensolver
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(native_eigensolver_blocked PROPERTIES TIMEOUT 60
    LABELS "native_xtb;eigensolver" ENVIRONMENT "CURCUMA_EIG_TRED2=blocked;OMP_WAIT_POLICY=passive")
add_test(NAME native_eigensolver_scalar COMMAND test_native_eigensolver
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(native_eigensolver_scalar PROPERTIES TIMEOUT 60
    LABELS "native_xtb;eigensolver" ENVIRONMENT "CURCUMA_EIG_TRED2=scalar;OMP_WAIT_POLICY=passive")
foreach(variant "eigen;CURCUMA_EIG_TRED2=eigen" "avx2;CURCUMA_SIMD=avx2" "plain;CURCUMA_SIMD=plain")
    list(GET variant 0 name)
    list(GET variant 1 setting)
    add_test(NAME native_eigensolver_${name} COMMAND test_native_eigensolver WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(native_eigensolver_${name} PROPERTIES TIMEOUT 60 LABELS "native_xtb;eigensolver" ENVIRONMENT "${setting};OMP_WAIT_POLICY=passive")
endforeach()

# Claude Generated (Jun 2026): 0 K density-matrix purification kernel (the GEMM-only
# `-eigensolver purify` density path) vs the occupied-subspace projector from Eigen.
add_executable(test_purification unit/test_purification.cpp)
target_link_libraries(test_purification curcuma_core)
if(USE_PCH)
    target_precompile_headers(test_purification REUSE_FROM curcuma_core)
endif()
add_test(NAME purification COMMAND test_purification
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(purification PROPERTIES TIMEOUT 60 LABELS "native_xtb;eigensolver;purification")

# Claude Generated (Jun 2026): seeded block LOBPCG kernel (the iterative `-eigensolver lobpcg`
# path) vs Eigen's lowest-k eigenpairs, incl. a warm-start (subspace-recycling) case.
# The measurement capability. Claude Generated 2026 - checked against geometry
# worked out by hand, not against a previous run of the same code.
# The CIF reader and supercell builder. Claude Generated 2026 - the face-centring
# case is checked against positions worked out on paper, because a reader that
# ignores symmetry returns a well-formed molecule with the wrong atom count.
add_executable(test_cif test_cif.cpp)
target_link_libraries(test_cif curcuma_core)
add_test(NAME cif COMMAND test_cif)
set_tests_properties(cif PROPERTIES TIMEOUT 60)

add_executable(test_measurement test_measurement.cpp)
target_link_libraries(test_measurement curcuma_cap curcuma_core)
add_test(NAME measurement_capability COMMAND test_measurement)
set_tests_properties(measurement_capability PROPERTIES TIMEOUT 120)

# Counter-ion placement. Claude Generated 2026 - checked against properties of the
# constructed box (counts, minimum distances, whole solvent molecules), not a previous run.
add_executable(test_ionize test_ionize.cpp)
target_link_libraries(test_ionize curcuma_cap curcuma_core)
add_test(NAME ionize_capability COMMAND test_ionize)
set_tests_properties(ionize_capability PROPERTIES TIMEOUT 120)

# Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A1): orthorhombic minimum image, GFN-FF cell-size
# check and fragment-wise PBC wrap (docs/WP-PERIODIC-NONBONDED.md)
add_executable(test_pbc_foundation unit/test_pbc_foundation.cpp)
target_link_libraries(test_pbc_foundation curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_pbc_foundation REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_foundation COMMAND test_pbc_foundation WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_foundation PROPERTIES TIMEOUT 120 LABELS "pbc;gfnff")

# Claude Generated (Dec 2026, docs/GFNFF_TRICLINIC_PLAN_2026-12.md stage 0): CellGeometry of skewed cells
# (reduction, minimum image vs brute force, orthorhombic path = makeOrthoCell)
add_executable(test_cell_geometry unit/test_cell_geometry.cpp)
target_link_libraries(test_cell_geometry curcuma_core)
if(USE_PCH)
    target_precompile_headers(test_cell_geometry REUSE_FROM curcuma_core)
endif()
add_test(NAME cell_geometry COMMAND test_cell_geometry WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(cell_geometry PROPERTIES TIMEOUT 120 LABELS "unit;pbc")

# Claude Generated (Nov 2026, WP-PERIODIC-XTB P1): periodic classical terms of the native GFN1/GFN2
# (CN, repulsion, halogen bond, D3/D4 image sums): vacuum limit, supercell, lattice shift, brute force,
# dispersion gradient FD (docs/WP-PERIODIC-XTB.md)
add_executable(test_pbc_xtb_classical unit/test_pbc_xtb_classical.cpp)
target_link_libraries(test_pbc_xtb_classical curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_pbc_xtb_classical REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_xtb_classical COMMAND test_pbc_xtb_classical WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_xtb_classical PROPERTIES TIMEOUT 300 LABELS "pbc;xtb;sqm")

# Claude Generated (Nov 2026, WP-PERIODIC-XTB P2a): periodic native GFN1 energy against tblite 0.4.0
# (water dimer in 8/10/12 A cubes, charges, refusals of gfn2 + cell and gradient + cell)
add_executable(test_pbc_xtb_tblite unit/test_pbc_xtb_tblite.cpp)
target_link_libraries(test_pbc_xtb_tblite curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_pbc_xtb_tblite REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_xtb_tblite COMMAND test_pbc_xtb_tblite WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_xtb_tblite PROPERTIES TIMEOUT 300 LABELS "pbc;xtb;sqm")

# Claude Generated (Nov 2026, WP-PERIODIC-XTB P3): finite-difference gate of the periodic gfn1/gfn2 gradient
# (water dimer in 8 and 12 A cubes, Angstrom steps), force sum, GFN1 forces against tblite
add_executable(test_pbc_xtb_gradient unit/test_pbc_xtb_gradient.cpp)
target_link_libraries(test_pbc_xtb_gradient curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_pbc_xtb_gradient REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_xtb_gradient COMMAND test_pbc_xtb_gradient WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_xtb_gradient PROPERTIES TIMEOUT 600 LABELS "pbc;xtb;sqm")

# Claude Generated (Nov 2026, WP-PERIODIC-XTB P4): atomic virial of the periodic gfn1/gfn2 against central
# differences of the energy under diagonal cell strains; gfn1 against tblite's sigma
add_executable(test_pbc_xtb_virial unit/test_pbc_xtb_virial.cpp)
target_link_libraries(test_pbc_xtb_virial curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_pbc_xtb_virial REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_xtb_virial COMMAND test_pbc_xtb_virial WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_xtb_virial PROPERTIES TIMEOUT 900 LABELS "pbc;xtb;sqm")

# Claude Generated (Nov 2026, WP-PERIODIC-XTB G1): CPU vs -gpu cuda energy/gradient/virial of the periodic gfn1/gfn2
# (host-built periodic matrices, device-resident SCF) and CUDA run-to-run bitwise; the plugin is loaded at run time
# from CURCUMA_PLUGIN_DIR (build root); without plugin or device the test exits 77 (ctest SKIP, Nov 23, 2026)
add_executable(test_pbc_xtb_gpu_parity unit/test_pbc_xtb_gpu_parity.cpp)
target_link_libraries(test_pbc_xtb_gpu_parity curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_pbc_xtb_gpu_parity REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_xtb_gpu_parity COMMAND test_pbc_xtb_gpu_parity WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_xtb_gpu_parity PROPERTIES TIMEOUT 900 LABELS "pbc;xtb;sqm;gpu" RESOURCE_LOCK "gpu"
    SKIP_RETURN_CODE 77 ENVIRONMENT "CURCUMA_PLUGIN_DIR=${CMAKE_BINARY_DIR}")

# Claude Generated (Nov 23, 2026, GPU_PERIODIC_GAPS A4/A7): fault injection into every periodic CUDA device stage of
# gfn1/gfn2 (CURCUMA_PBC_GPU_FAIL): the host fallback is counted (gpu_fallback, -gpu_strict exit 3) and gives the host
# variant's energy/gradient/virial; exit 77 = SKIP without plugin or device
if(NOT WIN32)  # fork/waitpid (sys/wait.h): POSIX only
add_executable(test_pbc_xtb_gpu_fallback unit/test_pbc_xtb_gpu_fallback.cpp)
target_link_libraries(test_pbc_xtb_gpu_fallback curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_pbc_xtb_gpu_fallback REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_xtb_gpu_fallback COMMAND test_pbc_xtb_gpu_fallback WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_xtb_gpu_fallback PROPERTIES TIMEOUT 900 LABELS "pbc;xtb;sqm;gpu" RESOURCE_LOCK "gpu"
    SKIP_RETURN_CODE 77 ENVIRONMENT "CURCUMA_PLUGIN_DIR=${CMAKE_BINARY_DIR}")
endif()

# Claude Generated (Nov 23, 2026, GPU_PERIODIC_GAPS A6/A9): combinations with a cell. pbc_xtb_cell_refusals (any build):
# spin polarisation, solvation, CPCM-X refused on CPU and -gpu cuda; -gpu rocm/vulkan + cell = error or counted CPU
# fallback. pbc_xtb_gpu_combinations (CUDA): open shell and charged cell CPU vs CUDA, multi-GPU split refused; 77 = SKIP
add_executable(test_pbc_xtb_combinations unit/test_pbc_xtb_combinations.cpp)
target_link_libraries(test_pbc_xtb_combinations curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_pbc_xtb_combinations REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_xtb_cell_refusals COMMAND test_pbc_xtb_combinations refusals WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_xtb_cell_refusals PROPERTIES TIMEOUT 300 LABELS "pbc;xtb;sqm" RESOURCE_LOCK "gpu"
    ENVIRONMENT "CURCUMA_PLUGIN_DIR=${CMAKE_BINARY_DIR};CURCUMA_TEST_CPCMX_DB=${CMAKE_CURRENT_SOURCE_DIR}/cli/sqm/21_cpcmx_solvation/cpcmx_db")
add_test(NAME pbc_xtb_gpu_combinations COMMAND test_pbc_xtb_combinations cuda WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_xtb_gpu_combinations PROPERTIES TIMEOUT 900 LABELS "pbc;xtb;sqm;gpu" RESOURCE_LOCK "gpu"
    SKIP_RETURN_CODE 77 ENVIRONMENT "CURCUMA_PLUGIN_DIR=${CMAKE_BINARY_DIR}")

# Claude Generated (Nov 24, 2026, ROCm parity A3): the same parity and combination gates on the ROCm plugin
# (periodic native gfn1/gfn2 with -gpu rocm, docs/ROCM_PARITY_A3.md); 77 = SKIP without plugin or device
if(USE_ROCM)
    add_test(NAME pbc_xtb_gpu_parity_rocm COMMAND test_pbc_xtb_gpu_parity rocm WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(pbc_xtb_gpu_parity_rocm PROPERTIES TIMEOUT 1800 LABELS "pbc;xtb;sqm;gpu;rocm" RESOURCE_LOCK "gpu"
        SKIP_RETURN_CODE 77 ENVIRONMENT "CURCUMA_PLUGIN_DIR=${CMAKE_BINARY_DIR}")
    add_test(NAME pbc_xtb_gpu_fallback_rocm COMMAND test_pbc_xtb_gpu_fallback rocm WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(pbc_xtb_gpu_fallback_rocm PROPERTIES TIMEOUT 900 LABELS "pbc;xtb;sqm;gpu;rocm" RESOURCE_LOCK "gpu"
        SKIP_RETURN_CODE 77 ENVIRONMENT "CURCUMA_PLUGIN_DIR=${CMAKE_BINARY_DIR}")
    add_test(NAME pbc_xtb_gpu_combinations_rocm COMMAND test_pbc_xtb_combinations rocm WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(pbc_xtb_gpu_combinations_rocm PROPERTIES TIMEOUT 900 LABELS "pbc;xtb;sqm;gpu;rocm" RESOURCE_LOCK "gpu"
        SKIP_RETURN_CODE 77 ENVIRONMENT "CURCUMA_PLUGIN_DIR=${CMAKE_BINARY_DIR}")
endif()

# Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A2): periodic coordination number (value and
# derivative), periodic SpatialCellList. Tests the CN only; the energy terms have no minimum image yet.
add_executable(test_pbc_cn unit/test_pbc_cn.cpp)
target_link_libraries(test_pbc_cn curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_pbc_cn REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_cn COMMAND test_pbc_cn WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_cn PROPERTIES TIMEOUT 300 LABELS "pbc;gfnff")

# Claude Generated (Dec 16, 2026, lgfnff LG1): cell-grid scans (CN, D4 pair list, topology CN) equal the
# all-pairs scans bit for bit on random systems with edge cases, and full GFN-FF energy/gradient.
add_executable(test_lgfnff_cell_lists unit/test_lgfnff_cell_lists.cpp)
target_link_libraries(test_lgfnff_cell_lists curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_lgfnff_cell_lists REUSE_FROM curcuma_core)
endif()
add_test(NAME gfnff_lgfnff_cell_lists COMMAND test_lgfnff_cell_lists
    ${CMAKE_SOURCE_DIR}/test_cases/structures/bulk/peo201-water500.xyz WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(gfnff_lgfnff_cell_lists PROPERTIES TIMEOUT 600 LABELS "gfnff;cn")

# Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A3b): periodic D4 dispersion pair term (energy,
# gradient incl. dC6/dCN, cut-off reduction, Verlet list under wrapping). Dispersion term only.
add_executable(test_pbc_dispersion unit/test_pbc_dispersion.cpp)
target_link_libraries(test_pbc_dispersion curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_pbc_dispersion REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_dispersion COMMAND test_pbc_dispersion WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_dispersion PROPERTIES TIMEOUT 300 LABELS "pbc;gfnff")

# Homogeneous long-range D4 tail (WP-PERIODIC-NONBONDED A3c, Claude Generated Nov 2026); --measure for the replica comparison
add_executable(test_pbc_dispersion_tail unit/test_pbc_dispersion_tail.cpp)
target_link_libraries(test_pbc_dispersion_tail curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_pbc_dispersion_tail REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_dispersion_tail COMMAND test_pbc_dispersion_tail WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_dispersion_tail PROPERTIES TIMEOUT 300 LABELS "pbc;gfnff")

# Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED B2): periodic GFN-FF Coulomb pair term by Ewald summation
# (coulomb_ewald): alpha independence with the GFN-FF Gaussian widths, large-cell limit, fixed-charge invariances,
# finite differences, charged cell, pure k-space Gaussian reference, point-charge limit, no-cell bitwise check.
add_executable(test_pbc_coulomb_ewald unit/test_pbc_coulomb_ewald.cpp)
target_link_libraries(test_pbc_coulomb_ewald curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_pbc_coulomb_ewald REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_coulomb_ewald COMMAND test_pbc_coulomb_ewald WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_coulomb_ewald PROPERTIES TIMEOUT 600 LABELS "pbc;gfnff;ewald")

# Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED B3): periodic EEQ with the Ewald matrix (dense and matrix-free),
# consistency of charges, energy and total gradient with a cell (finite differences), large-cell limit, invariances,
# MIC-only EEQ against the Ewald EEQ, no-cell bitwise check.
add_executable(test_pbc_eeq_ewald unit/test_pbc_eeq_ewald.cpp)
target_link_libraries(test_pbc_eeq_ewald curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_pbc_eeq_ewald REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_eeq_ewald COMMAND test_pbc_eeq_ewald WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_eeq_ewald PROPERTIES TIMEOUT 900 LABELS "pbc;gfnff;ewald;eeq")

# Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED N1): atomic virial of the periodic GFN-FF energy against central
# finite differences under an affine strain (term by term and total), invariances, gradient unchanged, pressure in bar.
add_executable(test_pbc_virial unit/test_pbc_virial.cpp)
target_link_libraries(test_pbc_virial curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_pbc_virial REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_virial COMMAND test_pbc_virial WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_virial PROPERTIES TIMEOUT 1800 LABELS "pbc;gfnff;ewald")

# Claude Generated (Nov 2026, V-LRC): long-range pressure correction of the D4 tail (component tail_lrc), water boxes
# and the r_c independence of the corrected pressure for 800 uncorrelated Ne atoms
add_executable(test_pbc_virial_lrc unit/test_pbc_virial_lrc.cpp)
target_link_libraries(test_pbc_virial_lrc curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_pbc_virial_lrc REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_virial_lrc COMMAND test_pbc_virial_lrc WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_virial_lrc PROPERTIES TIMEOUT 1800 LABELS "pbc;gfnff;ewald")

# Claude Generated (Nov 2026, S-HB): diagnostic factor gfnff.hb_scale on the HB term (energy, gradient FD, virial FD, vs hbond false)
add_executable(test_gfnff_hb_scale unit/test_gfnff_hb_scale.cpp)
target_link_libraries(test_gfnff_hb_scale curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_gfnff_hb_scale REUSE_FROM curcuma_core)
endif()
add_test(NAME gfnff_hb_scale COMMAND test_gfnff_hb_scale WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(gfnff_hb_scale PROPERTIES TIMEOUT 1200 LABELS "gfnff;pbc;hbond")

# Claude Generated (Nov 2026, T-SCALE): diagnostic factors gfnff.repulsion_scale, dispersion_scale, coulomb_scale
# (energy linearity, charges unchanged, gradient FD with charges solved anew, virial FD, pressure_lrc on/off)
add_executable(test_gfnff_term_scale unit/test_gfnff_term_scale.cpp)
target_link_libraries(test_gfnff_term_scale curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_gfnff_term_scale REUSE_FROM curcuma_core)
endif()
add_test(NAME gfnff_term_scale COMMAND test_gfnff_term_scale WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(gfnff_term_scale PROPERTIES TIMEOUT 3600 LABELS "gfnff;pbc")

# Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A4a): periodic repulsion and bonded terms (minimum image)
add_executable(test_pbc_bonded_repulsion unit/test_pbc_bonded_repulsion.cpp)
target_link_libraries(test_pbc_bonded_repulsion curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_pbc_bonded_repulsion REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_bonded_repulsion COMMAND test_pbc_bonded_repulsion WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_bonded_repulsion PROPERTIES TIMEOUT 300 LABELS "pbc;gfnff")

# Claude Generated (Dec 2026, triclinic stage 1): GFN-FF with skewed cells, CPU short-range terms (T1-T5 of
# docs/GFNFF_TRICLINIC_PLAN_2026-12.md: reduction, forced general path, supercell equivalence, FD, invariances)
add_executable(test_pbc_triclinic unit/test_pbc_triclinic.cpp)
target_link_libraries(test_pbc_triclinic curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_pbc_triclinic REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_triclinic COMMAND test_pbc_triclinic WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_triclinic PROPERTIES TIMEOUT 900 LABELS "pbc;gfnff" PASS_REGULAR_EXPRESSION "ALL PBC TRICLINIC CHECKS PASSED")

# Claude Generated (Dec 2026, triclinic stage 5): MD, pressure and NPT in skewed cells (docs/GFNFF_TRICLINIC.md, stage 5).
# cpu: cell update, equivalence, pressure, NPT, restart, refusals; cuda: CPU vs CUDA (77 without CUDA or device);
# drift [cuda]: 1 ps NVE drift of a skewed water cell against the cube of equal density.
add_executable(test_pbc_md_triclinic unit/test_pbc_md_triclinic.cpp)
target_link_libraries(test_pbc_md_triclinic curcuma_core test_molecule_registry)
if(USE_CUDA)
    target_link_libraries(test_pbc_md_triclinic curcuma_cuda CUDA::cudart)
    target_compile_definitions(test_pbc_md_triclinic PRIVATE USE_CUDA)
endif()
if(USE_PCH)
    target_precompile_headers(test_pbc_md_triclinic REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_md_triclinic COMMAND test_pbc_md_triclinic cpu WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_md_triclinic PROPERTIES TIMEOUT 1800 LABELS "pbc;gfnff;simplemd" PASS_REGULAR_EXPRESSION "ALL PBC MD TRICLINIC CHECKS PASSED")
add_test(NAME pbc_md_triclinic_drift COMMAND test_pbc_md_triclinic drift WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_md_triclinic_drift PROPERTIES TIMEOUT 3600 LABELS "pbc;gfnff;simplemd;long" PASS_REGULAR_EXPRESSION "ALL PBC MD TRICLINIC CHECKS PASSED")
add_test(NAME gfnff_gpu_md_triclinic COMMAND test_pbc_md_triclinic cuda WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(gfnff_gpu_md_triclinic PROPERTIES TIMEOUT 1800 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;pbc;simplemd" SKIP_RETURN_CODE 77)
add_test(NAME gfnff_gpu_md_triclinic_drift COMMAND test_pbc_md_triclinic drift cuda WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(gfnff_gpu_md_triclinic_drift PROPERTIES TIMEOUT 3600 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;pbc;simplemd;long" SKIP_RETURN_CODE 77)
if(USE_ROCM)   # Claude Generated (Dec 2026): the same source with `-gpu rocm`
    add_executable(test_pbc_md_rocm_triclinic unit/test_pbc_md_triclinic.cpp)
    target_link_libraries(test_pbc_md_rocm_triclinic curcuma_core curcuma_rocm test_molecule_registry)
    target_compile_definitions(test_pbc_md_rocm_triclinic PRIVATE USE_ROCM GFNFF_MD_TRICLINIC_ROCM)
    if(USE_PCH)
        target_precompile_headers(test_pbc_md_rocm_triclinic REUSE_FROM curcuma_core)
    endif()
    add_test(NAME gfnff_rocm_md_triclinic COMMAND test_pbc_md_rocm_triclinic rocm WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(gfnff_rocm_md_triclinic PROPERTIES TIMEOUT 1800 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;pbc;simplemd;rocm" SKIP_RETURN_CODE 77)
    add_test(NAME gfnff_rocm_md_triclinic_drift COMMAND test_pbc_md_rocm_triclinic drift rocm WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(gfnff_rocm_md_triclinic_drift PROPERTIES TIMEOUT 3600 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;pbc;simplemd;long;rocm" SKIP_RETURN_CODE 77)
endif()

# Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A4b): periodic hydrogen- and halogen-bond terms (minimum image)
add_executable(test_pbc_hbond unit/test_pbc_hbond.cpp)
target_link_libraries(test_pbc_hbond curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_pbc_hbond REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_hbond COMMAND test_pbc_hbond WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_hbond PROPERTIES TIMEOUT 300 LABELS "pbc;gfnff")

# Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED N2): barostat cell update (updated instance == fresh instance),
# cutoff-limit abort with restart file, restart with cell and barostat state
add_executable(test_pbc_npt unit/test_pbc_npt.cpp)
target_link_libraries(test_pbc_npt curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_pbc_npt REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_npt_cell_update COMMAND test_pbc_npt WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_npt_cell_update PROPERTIES TIMEOUT 600 LABELS "pbc;simplemd;gfnff;ewald")

# Claude Generated (Nov 2026, GPU_PERIODIC_GAPS A3): pressure terms of the sharp GFN-FF radii (HB/XB, D4, repulsion):
# per-term consistency in ctest; with --xyz FRAME --strain --hb f1,f2 the crossing-term and radius analysis.
add_executable(test_pbc_pressure_cutoffs unit/test_pbc_pressure_cutoffs.cpp)
target_link_libraries(test_pbc_pressure_cutoffs curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_pbc_pressure_cutoffs REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_pressure_cutoffs COMMAND test_pbc_pressure_cutoffs WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_pressure_cutoffs PROPERTIES TIMEOUT 600 LABELS "pbc;gfnff;ewald")
# N2: NPT ideal gas (64 Ne, CSVR 300 K): crescale <V> = (N+1) kT/P0 with relative variance 1/(N+1), berendsen
# <V> = (dof/3) kT/P0 with suppressed fluctuations; 200 ps each (~60 s), block statistics
add_executable(test_pbc_npt_idealgas unit/test_pbc_npt_idealgas.cpp)
target_link_libraries(test_pbc_npt_idealgas curcuma_core)
if(USE_PCH)
    target_precompile_headers(test_pbc_npt_idealgas REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_npt_idealgas_crescale COMMAND test_pbc_npt_idealgas crescale 200 WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_npt_idealgas_crescale PROPERTIES TIMEOUT 1800 LABELS "pbc;simplemd;gfnff;ewald")
add_test(NAME pbc_npt_idealgas_berendsen COMMAND test_pbc_npt_idealgas berendsen 200 WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_npt_idealgas_berendsen PROPERTIES TIMEOUT 1800 LABELS "pbc;simplemd;gfnff;ewald")

# Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A4c): periodic topology generation, reactive scan, cache key
add_executable(test_pbc_topology unit/test_pbc_topology.cpp)
target_link_libraries(test_pbc_topology curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_pbc_topology REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_topology COMMAND test_pbc_topology WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_topology PROPERTIES TIMEOUT 300 LABELS "pbc;gfnff;react")

# Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED D1): with a cell SimpleMD's COM removal must leave the rigid
# rotation alone (it is not conserved under PBC and its removal drained the NVE energy); -restart_file accepts
# the {"MD": {...}} layout curcuma writes.
add_executable(test_pbc_md_com_removal unit/test_pbc_md_com_removal.cpp)
target_link_libraries(test_pbc_md_com_removal curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_pbc_md_com_removal REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_md_com_removal COMMAND test_pbc_md_com_removal WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_md_com_removal PROPERTIES TIMEOUT 300 LABELS "pbc;simplemd;gfnff")

# Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A6): wall_potential pbc is the pure cell wrap with a periodic energy
add_executable(test_pbc_md_wrap_pure unit/test_pbc_md_wrap_pure.cpp)
target_link_libraries(test_pbc_md_wrap_pure curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_pbc_md_wrap_pure REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_md_wrap_pure COMMAND test_pbc_md_wrap_pure WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_md_wrap_pure PROPERTIES TIMEOUT 300 LABELS "pbc;simplemd;gfnff")

# Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A6b): a cell with a non-periodic method is not wrapped, vacuum COM removal
add_executable(test_pbc_md_nonperiodic_cell unit/test_pbc_md_nonperiodic_cell.cpp)
target_link_libraries(test_pbc_md_nonperiodic_cell curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_pbc_md_nonperiodic_cell REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_md_nonperiodic_cell COMMAND test_pbc_md_nonperiodic_cell WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_md_nonperiodic_cell PROPERTIES TIMEOUT 300 LABELS "pbc;simplemd")

# Claude Generated (Nov 2026, F-MD): print_frequency in fs (no SIGFPE, no repeated rows); seed and DOF after a restart
add_executable(test_simplemd_fmd unit/test_simplemd_fmd.cpp)
target_link_libraries(test_simplemd_fmd curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_simplemd_fmd REUSE_FROM curcuma_core)
endif()
add_test(NAME simplemd_print_frequency COMMAND test_simplemd_fmd print WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(simplemd_print_frequency PROPERTIES TIMEOUT 300 LABELS "simplemd")
add_test(NAME simplemd_restart_state COMMAND test_simplemd_fmd restart WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(simplemd_restart_state PROPERTIES TIMEOUT 300 LABELS "simplemd;pbc;gfnff")

# Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED M1): RATTLE with a cell (constraints through wraps, DOF, torn input)
add_executable(test_pbc_md_rattle unit/test_pbc_md_rattle.cpp)
target_link_libraries(test_pbc_md_rattle curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_pbc_md_rattle REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_md_rattle COMMAND test_pbc_md_rattle WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_md_rattle PROPERTIES TIMEOUT 300 LABELS "pbc;simplemd;gfnff")

# Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED M1): cell-grid fragment search == all-pairs scan bit for bit
add_executable(test_molecule_fragments_celllist unit/test_molecule_fragments_celllist.cpp)
target_link_libraries(test_molecule_fragments_celllist curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_molecule_fragments_celllist REUSE_FROM curcuma_core)
endif()
add_test(NAME molecule_fragments_celllist COMMAND test_molecule_fragments_celllist WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(molecule_fragments_celllist PROPERTIES TIMEOUT 300 LABELS "pbc;simplemd;frag")

# Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A3b): a periodic cell sends a GPU GFN-FF method to the CPU
# (MethodFactory::periodicCellNeedsCpu); runs without a GPU, with a stand-in for the plugin wrapper.
if(NOT WIN32)  # fork/waitpid (sys/wait.h): POSIX only
add_executable(test_pbc_gpu_guard unit/test_pbc_gpu_guard.cpp)
target_link_libraries(test_pbc_gpu_guard curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_pbc_gpu_guard REUSE_FROM curcuma_core)
endif()
add_test(NAME pbc_gpu_guard COMMAND test_pbc_gpu_guard WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(pbc_gpu_guard PROPERTIES TIMEOUT 120 LABELS "pbc;gfnff;gpu" RESOURCE_LOCK "gpu")
endif()

# GPU plugin ABI version check (S0, gpu_plugin_abi.h) - Claude Generated (Nov 2026). Runs without a GPU: stand-in
# plugins (no GPU code) without the version symbol, with a wrong and with the right version, and with a wrong Eigen
# alignment. Each lives in its own output directory so that no stand-in can ever sit next to the curcuma executable.
if(NOT WIN32)
    function(curcuma_abi_stub target backend outdir)
        add_library(${target} SHARED unit/gpu_plugin_abi_stub/stub_plugin.cpp)
        target_include_directories(${target} PRIVATE ${CMAKE_SOURCE_DIR} $<TARGET_PROPERTY:curcuma_core,INCLUDE_DIRECTORIES>)
        target_compile_definitions(${target} PRIVATE STUB_BACKEND=${backend} ${ARGN})
        set_target_properties(${target} PROPERTIES OUTPUT_NAME curcuma_${backend}
            LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${outdir})
    endfunction()
    set(_abi_stub_dir abi_stub)
    curcuma_abi_stub(abi_stub_none abitest_none ${_abi_stub_dir})
    curcuma_abi_stub(abi_stub_wrong abitest_wrong ${_abi_stub_dir} "STUB_ABI=(CURCUMA_GPU_PLUGIN_ABI_VERSION+1)")
    curcuma_abi_stub(abi_stub_ok abitest_ok ${_abi_stub_dir} "STUB_ABI=CURCUMA_GPU_PLUGIN_ABI_VERSION")
    curcuma_abi_stub(abi_stub_align abitest_align ${_abi_stub_dir} "STUB_ABI=CURCUMA_GPU_PLUGIN_ABI_VERSION" STUB_ALIGN=8)
    # Stand-ins named like the real CUDA plugin, for the CLI check (CURCUMA_PLUGIN_DIR selects one of them)
    curcuma_abi_stub(abi_stub_cuda_old cuda abi_stub_cuda_old)
    curcuma_abi_stub(abi_stub_cuda_ok cuda abi_stub_cuda_ok "STUB_ABI=CURCUMA_GPU_PLUGIN_ABI_VERSION")

    add_executable(test_gpu_plugin_abi unit/test_gpu_plugin_abi.cpp)
    target_link_libraries(test_gpu_plugin_abi curcuma_core ${CMAKE_DL_LIBS})
    add_dependencies(test_gpu_plugin_abi abi_stub_none abi_stub_wrong abi_stub_ok abi_stub_align abi_stub_cuda_old abi_stub_cuda_ok)
    if(USE_PCH)
        target_precompile_headers(test_gpu_plugin_abi REUSE_FROM curcuma_core)
    endif()
    add_test(NAME gpu_plugin_abi COMMAND test_gpu_plugin_abi ${CMAKE_CURRENT_BINARY_DIR}/${_abi_stub_dir})
    set_tests_properties(gpu_plugin_abi PROPERTIES TIMEOUT 60 LABELS "gpu;plugin")
    add_test(NAME gpu_plugin_abi_cli
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_gpu_plugin_abi_cli.sh $<TARGET_FILE:curcuma>
                ${CMAKE_CURRENT_BINARY_DIR}/abi_stub_cuda_old ${CMAKE_CURRENT_BINARY_DIR}/abi_stub_cuda_ok
                ${CMAKE_SOURCE_DIR}/test_cases/structures/clusters/water8-cluster.xyz
                ${CMAKE_CURRENT_BINARY_DIR}/gpu_plugin_abi_cli_work)
    set_tests_properties(gpu_plugin_abi_cli PROPERTIES TIMEOUT 120 LABELS "gpu;plugin")
endif()

# Streaming trajectory properties. Claude Generated 2026 - geometry worked out by hand.
add_executable(test_trajprops test_trajprops.cpp)
target_link_libraries(test_trajprops curcuma_cap curcuma_core)
add_test(NAME trajprops_capability COMMAND test_trajprops)
set_tests_properties(trajprops_capability PROPERTIES TIMEOUT 120)

# Per-triple GFN-FF hydrogen-bond energies. Claude Generated 2026 - identities that hold by construction.
add_executable(test_hbond_energies test_hbond_energies.cpp)
target_link_libraries(test_hbond_energies curcuma_core)
add_test(NAME hbond_energies COMMAND test_hbond_energies)
set_tests_properties(hbond_energies PROPERTIES TIMEOUT 120)

# Opt-in hydrogen-bond log of SimpleMD. Claude Generated 2026 - reference run vs run with the log on.
add_executable(test_md_hbond_log test_md_hbond_log.cpp)
target_link_libraries(test_md_hbond_log curcuma_cap curcuma_core)
add_test(NAME md_hbond_log COMMAND test_md_hbond_log)
set_tests_properties(md_hbond_log PROPERTIES TIMEOUT 300)
# Claude Generated (Oct 2026): the same per-triple energies from the CUDA/ROCm device workspace against the CPU.
# Exits 0 with a SKIP line when the backend sees no device.
if(USE_CUDA OR USE_ROCM)
    add_executable(test_hbond_energies_gpu unit/test_hbond_energies_gpu.cpp)
    target_link_libraries(test_hbond_energies_gpu curcuma_core test_molecule_registry)
    # The GPU plugin is looked up next to the executable (gpu_plugin.cpp, /proc/self/exe).
    set_target_properties(test_hbond_energies_gpu PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})
    if(USE_CUDA)
        add_test(NAME hbond_energies_cuda COMMAND test_hbond_energies_gpu cuda)
        set_tests_properties(hbond_energies_cuda PROPERTIES TIMEOUT 120 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu")
    endif()
    if(USE_ROCM)
        add_test(NAME hbond_energies_rocm COMMAND test_hbond_energies_gpu rocm)
        set_tests_properties(hbond_energies_rocm PROPERTIES TIMEOUT 120 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;rocm")
    endif()
endif()

add_executable(test_lobpcg unit/test_lobpcg.cpp)
target_link_libraries(test_lobpcg curcuma_core)
if(USE_PCH)
    target_precompile_headers(test_lobpcg REUSE_FROM curcuma_core)
endif()
add_test(NAME lobpcg COMMAND test_lobpcg
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(lobpcg PROPERTIES ENVIRONMENT "GOMP_SPINCOUNT=1000" TIMEOUT 60 LABELS "native_xtb;eigensolver;lobpcg")

# Claude Generated (2026, AP ∂q/∂x — Phase 1): D4 dE/dq analytical-vs-FD test
add_executable(test_d4_dedq unit/test_d4_dedq.cpp)
target_link_libraries(test_d4_dedq curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_d4_dedq REUSE_FROM curcuma_core)
endif()
add_test(NAME d4_dedq COMMAND test_d4_dedq
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(d4_dedq PROPERTIES TIMEOUT 120 LABELS "gradient;dispersion")

# Claude Generated (Phase 3b-2, May 2026): CPSCF orbital-Hessian + Z-vector gate test
add_executable(test_xtb_cpscf unit/test_xtb_cpscf.cpp)
target_link_libraries(test_xtb_cpscf curcuma_core test_molecule_registry)
if(USE_PCH)
    target_precompile_headers(test_xtb_cpscf REUSE_FROM curcuma_core)
endif()
add_test(NAME xtb_cpscf COMMAND test_xtb_cpscf
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(xtb_cpscf PROPERTIES TIMEOUT 120 LABELS "cpscf;native_xtb")

# Claude Generated (large_system_mode, Jun 2026): native-GFN large-system modes
# (-large_system_mode fragments|sparse) fast-proxy regression on caffeine —
# each mode vs its exact/known dense limit + the default path unchanged, plus
# the -eigensolver propagation through fragments. See docs/SQM_LARGE_SYSTEMS.md.
add_test(NAME large_system_modes
         COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/scripts/large_system_modes.sh
                 $<TARGET_FILE:curcuma> ${CMAKE_CURRENT_BINARY_DIR}/molecules/larger
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(large_system_modes PROPERTIES TIMEOUT 180 LABELS "large_system;native_xtb")

# Claude Generated (Dec 2026): -large_system_mode local (localised occupied orbitals) against the SCF without the
# approximation and against finite differences. Exit 77 = no AVX-512. docs/SQM_LOCAL_DENSITY_2026-12.md
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
    add_test(NAME xtb_local_density
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/scripts/xtb_local_density.py
                     $<TARGET_FILE:curcuma> ${CMAKE_CURRENT_SOURCE_DIR}/molecules/larger/complex.xyz
                     ${CMAKE_CURRENT_SOURCE_DIR}/molecules/larger/triose.xyz)
    set_tests_properties(xtb_local_density PROPERTIES TIMEOUT 180 SKIP_RETURN_CODE 77 LABELS "large_system;native_xtb")
    # Claude Generated (Jan 2027): the GPU steps of local against the CPU steps; ROCm has no such steps yet
    foreach(_b sycl cuda)
        string(TOUPPER ${_b} _B)
        if(USE_${_B})
            add_test(NAME xtb_local_device_${_b}
                     COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_xtb_local_device.py
                             $<TARGET_FILE:curcuma> ${CMAKE_CURRENT_SOURCE_DIR}/molecules/larger/polymer.xyz)
            set_tests_properties(xtb_local_device_${_b} PROPERTIES TIMEOUT 600 RESOURCE_LOCK "gpu" SKIP_RETURN_CODE 77
                LABELS "xtb_gpu;gpu;large_system" ENVIRONMENT "CURCUMA_CHECK_BACKEND=${_b}")
            # Claude Generated (Jan 2027): incremental V_xc on the device against full builds
            add_test(NAME qm_gpu_xc_incremental_${_b}
                     COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_qm_gpu_xc_incremental.py
                             $<TARGET_FILE:curcuma> ${CMAKE_CURRENT_SOURCE_DIR}/structures/clusters/acetic-acid-dimer.xyz)
            set_tests_properties(qm_gpu_xc_incremental_${_b} PROPERTIES TIMEOUT 600 RESOURCE_LOCK "gpu" SKIP_RETURN_CODE 77
                LABELS "gpu" ENVIRONMENT "CURCUMA_CHECK_BACKEND=${_b}")
            # Claude Generated (Jan 2027): chunked density kernel against the default one
            add_test(NAME qm_gpu_xc_chunks_${_b}
                     COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_qm_gpu_xc_chunks.py
                             $<TARGET_FILE:curcuma> ${CMAKE_CURRENT_SOURCE_DIR}/structures/clusters/acetic-acid-dimer.xyz)
            set_tests_properties(qm_gpu_xc_chunks_${_b} PROPERTIES TIMEOUT 600 RESOURCE_LOCK "gpu" SKIP_RETURN_CODE 77
                LABELS "gpu" ENVIRONMENT "CURCUMA_CHECK_BACKEND=${_b}")
        endif()
    endforeach()
endif()

# Claude Generated: CLI argument validation test suite (October 2025)
# Include comprehensive Bash-based CLI tests for all capabilities
add_subdirectory(cli)

# Claude Generated (Phase 0, Apr 2026): reference SCC dumps from tblite
# for native GFN1/GFN2 validation (see scripts/extract_xtb_params.py + xtb_native.*)
add_subdirectory(sqm_reference)

# Claude Generated 2026: Path collective variables (Branduardi s,z) validation
add_executable(test_path_cv
        test_path_cv.cpp)

target_link_libraries(test_path_cv curcuma_core)

if(USE_PCH)
        target_precompile_headers(test_path_cv REUSE_FROM curcuma_core)
endif()

add_test(NAME test_path_cv COMMAND test_path_cv)
set_tests_properties(test_path_cv PROPERTIES TIMEOUT 60 LABELS "pathcv;unit")

# Claude Generated 2026: WHAM solver vs a known double-well profile (header-only, no core link)
add_executable(test_wham test_wham.cpp)
target_include_directories(test_wham PRIVATE ${CMAKE_SOURCE_DIR})
add_test(NAME test_wham COMMAND test_wham)
set_tests_properties(test_wham PROPERTIES TIMEOUT 120 LABELS "pathcv;unit")

# Claude Generated 2026: SHAKE/RATTLE scalar constraint, NVE energy conservation (distance CV)
add_executable(test_scalar_constraint test_scalar_constraint.cpp)
target_link_libraries(test_scalar_constraint curcuma_cap curcuma_core)
target_compile_definitions(test_scalar_constraint PRIVATE CURCUMA_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
add_test(NAME test_scalar_constraint COMMAND test_scalar_constraint)
set_tests_properties(test_scalar_constraint PROPERTIES TIMEOUT 300 LABELS "pathcv;unit")

# Claude Generated (Dec 2026): held atoms and held bond lengths in SimpleMD and the optimiser
# (docs/HOLD_ATOMS_BONDS.md): bitwise positions, DOF, temperature, NVE drift, RATTLE bonds, -opt springs.
add_executable(test_md_hold test_md_hold.cpp)
target_link_libraries(test_md_hold curcuma_cap curcuma_core)
target_compile_definitions(test_md_hold PRIVATE CURCUMA_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
add_test(NAME test_md_hold COMMAND test_md_hold)
set_tests_properties(test_md_hold PROPERTIES TIMEOUT 600 LABELS "simplemd;optimiser;unit")

# Claude Generated 2026: SimpleMD umbrella_q restraint (gradient vs FD, parser)
add_executable(test_umbrella_q test_umbrella_q.cpp)
target_link_libraries(test_umbrella_q curcuma_cap curcuma_core)
add_test(NAME test_simplemd_umbrella_q COMMAND test_umbrella_q)
set_tests_properties(test_simplemd_umbrella_q PROPERTIES TIMEOUT 60 LABELS "pathcv;unit")

# Claude Generated 2026: pure string/path helpers (Kabsch, reparametrisation, double-well FTS)
add_executable(test_string_path test_string_path.cpp)
target_link_libraries(test_string_path curcuma_core)
add_test(NAME test_string_path COMMAND test_string_path)
set_tests_properties(test_string_path PROPERTIES TIMEOUT 60 LABELS "pathcv;unit")

# Claude Generated 2026: automatic z threshold (population separation) for -nebmd.cv_histogram
add_executable(test_z_filter test_z_filter.cpp)
target_include_directories(test_z_filter PRIVATE ${CMAKE_SOURCE_DIR})
add_test(NAME test_z_filter COMMAND test_z_filter)
set_tests_properties(test_z_filter PROPERTIES TIMEOUT 60 LABELS "pathcv;unit")

# Claude Generated 2026: grid-free (natural cubic spline) barrier of the mean-force profile
add_executable(test_fe_profile test_fe_profile.cpp)
target_include_directories(test_fe_profile PRIVATE ${CMAKE_SOURCE_DIR})
add_test(NAME test_fe_profile COMMAND test_fe_profile)
set_tests_properties(test_fe_profile PROPERTIES TIMEOUT 60 LABELS "pathcv;unit")

# Claude Generated 2026: absolute TST rate / Eyring free energy across s* (fe_profile.h tstRate)
add_executable(test_tst_rate test_tst_rate.cpp)
target_include_directories(test_tst_rate PRIVATE ${CMAKE_SOURCE_DIR})
add_test(NAME test_tst_rate COMMAND test_tst_rate)
set_tests_properties(test_tst_rate PROPERTIES TIMEOUT 60 LABELS "pathcv;unit")

# Claude Generated (WP1, June 2026): native DFT 1e-integral validation
# (S/T/V vs Python witness + ORCA MO-energy reference). See qm_1e/CMakeLists.txt.
add_subdirectory(qm_1e)

# Claude Generated (WP2, June 2026): native DFT 4-centre ERI validation
# (MD ERI + J/K vs Python witness + 8-fold symmetry / Tr(PJ)==Tr(PK)). See
# qm_2e/CMakeLists.txt. Reuses the qm_1e .xyz geometries (no new inputs).
add_subdirectory(qm_2e)

# Native HF-3c (HF/MINIX + D3BJ + gCP + SRB) vs PySCF + simple-dftd3 + ORCA. Sep 2026.
add_subdirectory(qm_hf3c)

# Native HF / HF-3c analytic gradient vs FD + PySCF (+ simple-dftd3). Sep 2026.
add_subdirectory(qm_grad)
# Native HF analytic Hessian vs FD of the analytic gradient + PySCF. Nov 2026.
add_subdirectory(qm_hessian)
add_subdirectory(qm_gpu)
# Native HF with density fitting (RI-J / RI-JK, WP10) vs PySCF + ORCA. Oct 2026.
add_subdirectory(qm_ri)
add_subdirectory(qm_periodic)  # Claude Generated (Nov 2026): Gamma-point periodic HF vs PySCF (QM_PERIODIC P2)
add_subdirectory(qm_ri_kernel)  # Claude Generated (Nov 2026): -qm.ri_kernel blocked vs classic (CPU RI-JK J/K loop order)
add_subdirectory(qm_ri_sparse)  # Claude Generated (Nov 2026): -qm.ri_sparse_threshold, sparse fitted RI-JK tensor vs dense
add_subdirectory(qm_ri_occk)  # Claude Generated (Nov 2026): -qm.ri_occ_threshold, occ-RI-K (INACTIVE experiment, default off)
add_subdirectory(qm_ri_qcomp)  # Claude Generated (Nov 2026): -qm.ri_qcomp_threshold, Q-index compression (INACTIVE experiment, default off)
add_subdirectory(qm_ri_localk)  # Claude Generated (Nov 21 2026): -qm.ri_k_local, local RI-K with a fixed selection (opt-in, default off)
# Native canonical MP2 (WP11) vs PySCF, CPU and -gpu cuda. Oct 2026.
add_subdirectory(qm_mp2)
add_subdirectory(qm_ccsd)  # Claude Generated (Oct 2026, WP13): canonical RCCSD vs PySCF
add_subdirectory(qm_lmp2)  # Claude Generated (Oct 2026, WP15): local PNO-RI-MP2 (exactness + regression)
add_subdirectory(qm_grid)  # Claude Generated (Oct 2026, WP4): DFT quadrature grid vs PySCF, Lebedev order, N_el
add_subdirectory(qm_lda)  # Claude Generated (Oct 2026, WP5): LDA kernels vs libxc, energies vs PySCF on the same grid
add_subdirectory(qm_pbe)  # Claude Generated (Oct 2026, WP6): PBE kernels vs libxc, V_xc vs FD, energies vs PySCF on the same grid
add_subdirectory(qm_gqc)  # Claude Generated (Dec 2026): GQC-Rxn-3c vs PySCF + reference plugin, FD gate
add_subdirectory(qm_b3lyp)  # Claude Generated (Oct 2026, WP7): B88/LYP kernels vs libxc, hybrid energies vs PySCF on the same grid
add_subdirectory(qm_mgga)  # Claude Generated (Oct 2026, WP11 stage 1): TPSS/SCAN kernels vs libxc, V_xc vs FD, energies vs PySCF
add_subdirectory(qm_dft_grad)  # Claude Generated (Oct 2026, WP8): Kohn-Sham analytic gradient vs FD and PySCF, -opt
add_subdirectory(qm_mgga_grad)  # Claude Generated (Oct 2026, WP11 stage 2): meta-GGA analytic gradient vs FD and PySCF, -opt
add_subdirectory(qm_dh)  # Claude Generated (Oct 2026, WP12 stage 1): double hybrids (P86/B95 kernels, KS + PT2 vs PySCF, D3(BJ) vs ORCA)
add_subdirectory(qm_dh_grad)  # Claude Generated (Oct 2026, WP12 stage 2): double-hybrid analytic gradient vs FD, PySCF, ORCA, -opt
add_subdirectory(qm_gpu_dft)  # Claude Generated (Oct 2026): Kohn-Sham DFT on the GPU vs the CPU (skipped without CUDA)
add_subdirectory(qm_gpu_rocm_f)  # Claude Generated (Dec 31 2026): ROCm one-f kernels (J/K, gradient), switch on vs off vs CPU
add_subdirectory(qm_gpu_rocm_xc)  # Claude Generated (Jan 2027): ROCm opt-in V_xc levers, switch on vs off vs CPU
add_subdirectory(qm_gpu_cuda_f)  # Claude Generated (Jan 2027): CUDA one-f J/K kernels (opt-in CURCUMA_CUDA_MD_F), switch on vs off vs CPU
add_subdirectory(qm_basis_embed)  # Claude Generated (Nov 2026): embedded def2/MINIX basis sets vs the files, search-path priority
add_subdirectory(qm_fg)  # Claude Generated (Nov 2026): f/g shells (def2-TZVP*/QZVP*) vs PySCF and ORCA, FD gate
add_subdirectory(qm_ecp)  # Claude Generated (Nov 2026): Na-Rn, def2-ECP vs PySCF and ORCA, FD gate (labels qm_z, qm_ecp)
add_subdirectory(qm_uhf)  # Claude Generated (Nov 2026, stage 5b): UHF/UKS vs PySCF and ORCA, FD gate (labels qm_uhf, qm_uks)
add_subdirectory(qm_stability)  # Claude Generated (Nov 2026): SCF level shift and wavefunction stability analysis (label qm_stability)
add_subdirectory(qm_cosx)  # Claude Generated (Nov 2026): seminumerical COSX / RIJCOSX exchange (label qm_cosx)
# Claude Generated (Oct 2026): property tests generated from the structure library (test_cases/struct_test_policy.json):
# translation/rotation/permutation invariance, sum of forces and torque, finite-difference gradient, repeat and thread
# independence, CPU against CUDA. The selection is made by scripts/gen_struct_tests.py at configure time.
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
    set(CURCUMA_STRUCT_PYTHON "${Python3_EXECUTABLE}")
    get_filename_component(CURCUMA_STRUCT_REPO "${CMAKE_CURRENT_SOURCE_DIR}/.." ABSOLUTE)
    execute_process(COMMAND "${Python3_EXECUTABLE}" "${CURCUMA_STRUCT_REPO}/scripts/gen_struct_tests.py"
                            --out "${CMAKE_CURRENT_BINARY_DIR}/generated_struct_tests.cmake" --cuda "${USE_CUDA}" --rocm "${USE_ROCM}"
                    RESULT_VARIABLE _struct_gen_rc ERROR_VARIABLE _struct_gen_err)
    if(_struct_gen_rc EQUAL 0)
        include("${CMAKE_CURRENT_BINARY_DIR}/generated_struct_tests.cmake")
        set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
            "${CURCUMA_STRUCTURES_DIR}/manifest.json" "${CMAKE_CURRENT_SOURCE_DIR}/struct_test_policy.json"
            "${CURCUMA_STRUCT_REPO}/scripts/gen_struct_tests.py")
    else()
        message(WARNING "structure property tests not generated: ${_struct_gen_err}")
    endif()
else()
    message(STATUS "Python3 not found - structure property tests are not generated")
endif()

# Claude Generated (Sep 2026): interface-level gradient + frequency contract.
# Guards two things nothing else covered:
#   1. EnergyCalculator::Gradient() must be Eh/Angstrom for EVERY method — SimpleMD
#      integrates it against Angstrom coordinates and the FD Hessian differences it
#      against Angstrom displacements. GFN-FF returned Eh/Bohr here until Sep 2026;
#      gfnff_numgrad_builtin could not see it because it compares GFN-FF's INTERNAL
#      gradient against an internal FD, both in Bohr.
#   2. Vibrational frequencies vs committed xtb 6.7.1 values (no xtb needed at run
#      time). Catches the Eh/Ang^2-vs-Eh/Bohr^2 Hessian bug and the empirical
#      "+47.349 cm-1" offset that used to mask it.
# Verified to FAIL on a pre-fix binary (gfnff gradient ratio 0.5287 = au; frequencies
# 92 % / 92 % / 40 % high for gfn1 / gfn2 / gfnff).
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
    add_test(NAME gradient_unit_contract
             COMMAND ${Python3_EXECUTABLE}
                     ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_gradient_units.py
                     $<TARGET_FILE:curcuma>)
    set_tests_properties(gradient_unit_contract
        PROPERTIES TIMEOUT 300 LABELS "gradient;frequencies;native_xtb;gfnff")

    # Claude Generated (Sep 2026, docs/MULTI_GPU_GAPS.md F-3): the GFN-FF multi-GPU split of one
    # molecule (Coulomb tiles + projected-PCG EEQ) must reproduce the single-device run.
    # Skipped (77) with fewer than two CUDA devices.
    if(USE_CUDA)
        add_test(NAME gfnff_gpu_split_equals_single
                 COMMAND ${Python3_EXECUTABLE}
                         ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_gfnff_gpu_split.py
                         $<TARGET_FILE:curcuma>
                         ${CMAKE_CURRENT_BINARY_DIR}/molecules/larger/polymer_2x.xyz)
        set_tests_properties(gfnff_gpu_split_equals_single
            PROPERTIES TIMEOUT 600 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu" SKIP_RETURN_CODE 77)

        # Claude Generated (Dec 2026): FP32 tile split (cuda_eeq_fp32) with the compact D4 list on the second device
        add_test(NAME gfnff_gpu_split_fp32_tiles
                 COMMAND ${Python3_EXECUTABLE}
                         ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_gfnff_gpu_split.py
                         $<TARGET_FILE:curcuma>
                         ${CMAKE_CURRENT_BINARY_DIR}/molecules/larger/polymer_2x.xyz fp32)
        set_tests_properties(gfnff_gpu_split_fp32_tiles
            PROPERTIES TIMEOUT 600 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu" SKIP_RETURN_CODE 77)

        # Claude Generated (Dec 2026): the opt-in kernels of the multi-GPU split against the default ones and against FD
        add_test(NAME gfnff_gpu_split_optin_gradient
                 COMMAND ${Python3_EXECUTABLE}
                         ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_gfnff_gpu_optin.py
                         $<TARGET_FILE:curcuma>
                         ${CMAKE_CURRENT_BINARY_DIR}/molecules/larger/polymer_2x.xyz)
        set_tests_properties(gfnff_gpu_split_optin_gradient
            PROPERTIES TIMEOUT 900 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;gradient" SKIP_RETURN_CODE 77)

        # Claude Generated (Oct 2026): -gfnff.charge_groups (file/auto/ionpairs) and -gfnff.cn_zero_guard on the CUDA
        # path without CPU fallback (-gpu_strict true): gradient and MD charges against the CPU method. Skipped (77)
        # without a CUDA device or plugin.
        add_test(NAME gfnff_gpu_charge_groups
                 COMMAND ${Python3_EXECUTABLE}
                         ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_gpu_charge_groups.py
                         $<TARGET_FILE:curcuma> ${CMAKE_SOURCE_DIR})
        set_tests_properties(gfnff_gpu_charge_groups
            PROPERTIES TIMEOUT 900 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;charge" SKIP_RETURN_CODE 77)
    endif()

    # Claude Generated (Sep 2026): adaptive (step-rejecting) integrator.
    #   1. adaptive_step is OFF by default and an explicit false is identical to it.
    #   2. The failure mode it exists for reproduces on ONE water: 1750 K, dt = 1 fs, NVE
    #      runs away by +8.78 Eh because the GFN-FF O-H bond stiffens under compression.
    #   3. With the feature the same run conserves energy (-0.003 Eh), with no constraint
    #      and no mass modification.
    # See docs/MD_LARGE_SYSTEMS.md.
    add_test(NAME md_adaptive_step
             COMMAND ${Python3_EXECUTABLE}
                     ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_adaptive_step.py
                     $<TARGET_FILE:curcuma>)
    set_tests_properties(md_adaptive_step
        PROPERTIES TIMEOUT 300 LABELS "md;integrator;gfnff")

    # Claude Generated (Sep 2026): the MD clock. SimpleMD integrates in Angstrom/amu/Hartree,
    # whose time unit is 1.9516 fs, so a step given in femtoseconds has to be converted before
    # it multiplies a velocity. Until Sep 2026 it was not, and every MD ran 1.9516x too fast
    # while energies, forces, temperature and energy conservation all stayed correct - which is
    # why nothing noticed. This test ties the reported time to a vibrational period taken from
    # the (independently validated) Hessian path. See docs/MD_LARGE_SYSTEMS.md.
    add_test(NAME md_time_axis
             COMMAND ${Python3_EXECUTABLE}
                     ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_md_time_axis.py
                     $<TARGET_FILE:curcuma>)
    set_tests_properties(md_time_axis
        PROPERTIES TIMEOUT 300 LABELS "md;integrator;gfnff;units")

    # Claude Generated (Oct 2026): CPU curcuma single points (gfnff, gfn2) against the stored
    # xtb 6.7.1 energies of the structure library. No xtb run; see scripts/check_xtb_library_energies.py.
    add_test(NAME xtb_library_energies
             COMMAND ${Python3_EXECUTABLE}
                     ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_xtb_library_energies.py
                     --curcuma $<TARGET_FILE:curcuma>
                     --reference ${CMAKE_CURRENT_SOURCE_DIR}/reference_data/xtb_library_energies.json
                     --structures ${CMAKE_CURRENT_SOURCE_DIR}/structures)
    set_tests_properties(xtb_library_energies
        PROPERTIES TIMEOUT 900 LABELS "gfnff;sqm;xtb_reference")

    # Claude Generated (Oct 2026): EEQ charge groups inside one connected molecule (-gfnff.charge_groups),
    # PDMAEMA (AB)2 built by polymerbuild; docs/POLYMERBUILD_CHARGE.md.
    add_test(NAME gfnff_charge_groups
             COMMAND ${Python3_EXECUTABLE}
                     ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_charge_groups.py
                     $<TARGET_FILE:curcuma> ${CMAKE_SOURCE_DIR})
    set_tests_properties(gfnff_charge_groups PROPERTIES TIMEOUT 600 LABELS "gfnff;charge")

    # Claude Generated (Oct 2026): opt-in -gfnff.cn_zero_guard (Coulomb TERM 1b at CN = 0, isolated Cl-);
    # energy unchanged, FD gradient check; docs/KNOWN_ISSUES_ARCHIVE.md.
    add_test(NAME gfnff_cn_zero_guard
             COMMAND ${Python3_EXECUTABLE}
                     ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_cn_zero_guard.py
                     $<TARGET_FILE:curcuma> ${CMAKE_SOURCE_DIR})
    set_tests_properties(gfnff_cn_zero_guard PROPERTIES TIMEOUT 300 LABELS "gfnff")

    # Claude Generated (Nov 2026): GFN-FF halogen-bond gradient against a central finite difference of the
    # assembled energy (fi-pyridine, fi-pyridine + acetic acid dimer); Known Issue #46.
    add_test(NAME gfnff_xb_gradient_fd
             COMMAND ${Python3_EXECUTABLE}
                     ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_gfnff_xb_gradient_fd.py
                     $<TARGET_FILE:curcuma> ${CMAKE_SOURCE_DIR})
    set_tests_properties(gfnff_xb_gradient_fd PROPERTIES TIMEOUT 300 LABELS "gfnff")

    # Claude Generated (Nov 2026): GFN-FF terms under atom renumbering; default (xtb inversion sort since
    # Nov 24, 2026) keeps only the Coulomb spread (dgam piadr index cutoff, both references),
    # -gfnff.inversion_sort_xtb false must still show the pprcht inversion spread; docs/GFNFF_ORDER_DEPENDENCE.md.
    add_test(NAME gfnff_order_invariance
             COMMAND ${Python3_EXECUTABLE}
                     ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_gfnff_order_invariance.py
                     $<TARGET_FILE:curcuma> ${CMAKE_SOURCE_DIR})
    set_tests_properties(gfnff_order_invariance PROPERTIES TIMEOUT 300 LABELS "gfnff")

    # Claude Generated (Oct 2026): fused D4 pair C6 (-gfnff.disp_c6_fused, default on) is bit-identical to the
    # stored per-pair path: -sp gradient files and 20-step MD (also with d4_cn_cache_threshold); docs/GFNFF_STATUS.md.
    add_test(NAME gfnff_d4_fused_c6
             COMMAND ${Python3_EXECUTABLE}
                     ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_d4_fused_c6.py
                     $<TARGET_FILE:curcuma> ${CMAKE_SOURCE_DIR})
    set_tests_properties(gfnff_d4_fused_c6 PROPERTIES TIMEOUT 300 LABELS "gfnff;d4")
    # Claude Generated (Oct 2026): CPU projected PCG - deferred constraint block (fallback fills it) and the CG
    # guards that replace the sparse-Cholesky check of the local inverse; docs/EEQ_SOLVER_CONTROL.md.
    add_test(NAME gfnff_eeq_ppcg_guards
             COMMAND ${Python3_EXECUTABLE}
                     ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_eeq_ppcg_guards.py
                     $<TARGET_FILE:curcuma> ${CMAKE_SOURCE_DIR})
    set_tests_properties(gfnff_eeq_ppcg_guards PROPERTIES TIMEOUT 600 LABELS "gfnff;eeq")
    # Claude Generated (Dec 2026): row-sum clamp of the local inverse (eeq_localinv_clamp): two generated diamond crystals where
    # the truncated G is not positive definite, both repair paths, untouched working setting, threads, MD;
    # docs/EEQ_LOCALINV_CPP_MEASUREMENTS_2026-12.md.
    add_test(NAME gfnff_eeq_localinv_clamp
             COMMAND ${Python3_EXECUTABLE}
                     ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_eeq_localinv_clamp.py
                     $<TARGET_FILE:curcuma>)
    set_tests_properties(gfnff_eeq_localinv_clamp PROPERTIES TIMEOUT 600 LABELS "gfnff;eeq")
    # Claude Generated (Dec 2026): the same clamp on the CUDA device projected PCG (k_li_clamp_rowsums) and in the host build;
    # skipped (77) without a CUDA plugin next to the binary or without a device.
    add_test(NAME gfnff_gpu_eeq_localinv_clamp
             COMMAND ${Python3_EXECUTABLE}
                     ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_eeq_localinv_clamp_gpu.py
                     $<TARGET_FILE:curcuma>)
    set_tests_properties(gfnff_gpu_eeq_localinv_clamp PROPERTIES TIMEOUT 900 LABELS "gfnff;eeq;gpu" RESOURCE_LOCK "gpu" SKIP_RETURN_CODE 77)
    # Claude Generated (Nov 2026): EEQ solver sytrf (dsytrf + dsytrs on the augmented matrix, the solve of the Fortran
    # reference) against cholesky on the CPU: energy 1e-10 Eh, Phase-1/Phase-2 and MD charges 1e-10 e; docs/EEQ_SOLVER_CONTROL.md.
    add_test(NAME eeq_sytrf_cpu
             COMMAND ${Python3_EXECUTABLE}
                     ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_eeq_sytrf.py
                     $<TARGET_FILE:curcuma> ${CMAKE_SOURCE_DIR} cpu)
    set_tests_properties(eeq_sytrf_cpu PROPERTIES TIMEOUT 600 LABELS "gfnff;eeq")
    if(USE_CUDA)
        # CUDA sytrf (cusolverDnDsytrf + Xsytrs) against the CPU sytrf: MD charges 1e-9 e, no GPU fallback.
        # Skipped (77) without the plugin or a CUDA device.
        add_test(NAME eeq_sytrf_cuda
                 COMMAND ${Python3_EXECUTABLE}
                         ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_eeq_sytrf.py
                         $<TARGET_FILE:curcuma> ${CMAKE_SOURCE_DIR} cuda)
        set_tests_properties(eeq_sytrf_cuda
            PROPERTIES TIMEOUT 900 RESOURCE_LOCK "gpu" LABELS "gfnff;eeq;gpu;cuda" SKIP_RETURN_CODE 77)
    endif()
    if(USE_ROCM)
        # ROCm sytrf (device rocsolver_dsytrf, host dsytrs) against the CPU sytrf: MD charges 1e-9 e, no GPU fallback.
        # Skipped (77) without the plugin, a HIP device or LAPACK (USE_BLAS=OFF: no host dsytrs).
        add_test(NAME eeq_sytrf_rocm
                 COMMAND ${Python3_EXECUTABLE}
                         ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_eeq_sytrf.py
                         $<TARGET_FILE:curcuma> ${CMAKE_SOURCE_DIR} rocm)
        set_tests_properties(eeq_sytrf_rocm
            PROPERTIES TIMEOUT 900 RESOURCE_LOCK "gpu" LABELS "gfnff;eeq;gpu;rocm" SKIP_RETURN_CODE 77)

        # Claude Generated (Nov 2026, ROCm parity A1): -gfnff.charge_groups and -gfnff.cn_zero_guard on the ROCm
        # device (trait has_charge_groups_cn_guard true), same checks as gfnff_gpu_charge_groups (CUDA) with
        # -gpu rocm -gpu_strict true. Skipped (77) without the plugin or a HIP device.
        add_test(NAME gfnff_rocm_charge_groups
                 COMMAND ${Python3_EXECUTABLE}
                         ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_gpu_charge_groups.py
                         $<TARGET_FILE:curcuma> ${CMAKE_SOURCE_DIR} rocm)
        set_tests_properties(gfnff_rocm_charge_groups
            PROPERTIES TIMEOUT 900 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;rocm;charge" SKIP_RETURN_CODE 77)

        # Claude Generated (Nov 2026, docs/ROCM_PARITY_A6.md, ROCM_PARITY_SPL.md): the opt-in ROCm GFN-FF EEQ,
        # Coulomb-tile and D4 split on ONE device
        # (CURCUMA_ROCM_SPLIT_SAME_DEVICE=1, 2 and 3 participants) against the single-device run, and its refusal
        # without -gfnff.rocm_multi_gpu_split. No real multi-device run. Skipped (77) without plugin or device.
        add_test(NAME gfnff_rocm_split_one_device
                 COMMAND ${Python3_EXECUTABLE}
                         ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_gfnff_rocm_split.py
                         $<TARGET_FILE:curcuma>
                         ${CMAKE_CURRENT_BINARY_DIR}/molecules/larger/polymer_2x.xyz
                         ${CMAKE_CURRENT_BINARY_DIR}/molecules/larger/polymer.xyz)
        # The script passes -gfnff.rocm_disp_half false: the half D4 gather (default since Nov 30, 2026) is not used
        # by the split helpers, so the single-device reference runs the full-row kernel the split compares against.
        set_tests_properties(gfnff_rocm_split_one_device
            PROPERTIES TIMEOUT 1200 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;rocm" SKIP_RETURN_CODE 77)
        # Claude Generated (Dec 2026): -gfnff.rocm_eeq_no_matrix (projected PCG without the N x N matrix) against the
        # default path on polymer_2x (charges, energy, gradient; no d_A in the VRAM report). docs/ROCM_EEQ_NOMATRIX_2026-12.md
        add_test(NAME gfnff_rocm_eeq_nomatrix
                 COMMAND ${Python3_EXECUTABLE}
                         ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_gfnff_rocm_eeq_nomatrix.py
                         $<TARGET_FILE:curcuma>
                         ${CMAKE_CURRENT_BINARY_DIR}/molecules/larger/polymer_2x.xyz)
        set_tests_properties(gfnff_rocm_eeq_nomatrix
            PROPERTIES TIMEOUT 900 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;rocm" SKIP_RETURN_CODE 77)
        # Claude Generated (Dec 17, 2026): device PME (-gfnff.pme true) against the CPU PME and the device direct Ewald sum
        # on a constructed orthorhombic water box (energy, gradient). docs/GFNFF_PME.md, section ROCm
        add_test(NAME gfnff_rocm_pme
                 COMMAND ${Python3_EXECUTABLE}
                         ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_gfnff_rocm_pme.py
                         $<TARGET_FILE:curcuma>)
        set_tests_properties(gfnff_rocm_pme
            PROPERTIES TIMEOUT 900 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;pbc;rocm" SKIP_RETURN_CODE 77)
        # Claude Generated (Dec 18, 2026): -gfnff.static_cn true, CPU and ROCm MD on a constructed periodic water box
        # (force of the frozen-CN energy without the CN chain rule). docs/GFNFF_PME_ROCM_PORT.md
        add_test(NAME gfnff_rocm_static_cn
                 COMMAND ${Python3_EXECUTABLE}
                         ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_gfnff_rocm_static_cn.py
                         $<TARGET_FILE:curcuma>)
        set_tests_properties(gfnff_rocm_static_cn
            PROPERTIES TIMEOUT 1800 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;pbc;rocm" SKIP_RETURN_CODE 77)
        add_test(NAME gfnff_rocm_cell_lists
                 COMMAND ${Python3_EXECUTABLE}
                         ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_gfnff_gpu_cell_lists.py
                         $<TARGET_FILE:curcuma> rocm)
        set_tests_properties(gfnff_rocm_cell_lists
            PROPERTIES TIMEOUT 1800 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;pbc;rocm" SKIP_RETURN_CODE 77)
        # Claude Generated (Dec 20, 2026): row-sum clamp of the local inverse on the ROCm device build (k_li_clamp_rowsums_hip),
        # same script as the CUDA test, two diamond crystals; skipped (77) without the plugin or a HIP device.
        add_test(NAME gfnff_rocm_eeq_localinv_clamp
                 COMMAND ${Python3_EXECUTABLE}
                         ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_eeq_localinv_clamp_gpu.py
                         $<TARGET_FILE:curcuma> rocm)
        set_tests_properties(gfnff_rocm_eeq_localinv_clamp
            PROPERTIES TIMEOUT 900 RESOURCE_LOCK "gpu" LABELS "gfnff;eeq;gpu;rocm" SKIP_RETURN_CODE 77)
        add_test(NAME gfnff_rocm_farfield
                 COMMAND ${Python3_EXECUTABLE}
                         ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_gfnff_gpu_farfield.py
                         $<TARGET_FILE:curcuma> rocm)
        set_tests_properties(gfnff_rocm_farfield
            PROPERTIES TIMEOUT 900 RESOURCE_LOCK "gpu" LABELS "gfnff_gpu;gpu;rocm" SKIP_RETURN_CODE 77)
        # Native GFN2 on ROCm: -gpu_eigensolver_devices / -gpu_density_devices with two devices are refused with a
        # counted fallback (-gpu_strict exit 3), no multi-GPU eigensolver on ROCm.
        add_test(NAME xtb_rocm_multi_gpu_refusal
                 COMMAND ${Python3_EXECUTABLE}
                         ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_xtb_rocm_multi_gpu_refusal.py
                         $<TARGET_FILE:curcuma>
                         ${CMAKE_CURRENT_BINARY_DIR}/molecules/larger/caffeine.xyz)
        set_tests_properties(xtb_rocm_multi_gpu_refusal
            PROPERTIES TIMEOUT 600 RESOURCE_LOCK "gpu" LABELS "gpu;rocm;native_xtb" SKIP_RETURN_CODE 77)
    endif()

    # Claude Generated (Oct 2026): -lbfgs_max_atom_step (per-atom step cap of the lbfgspp optimiser);
    # default off = bit-identical; docs/LBFGS_ATOM_STEP_CAP.md.
    add_test(NAME opt_lbfgs_atom_step_cap
             COMMAND ${Python3_EXECUTABLE}
                     ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_lbfgs_atom_step_cap.py
                     $<TARGET_FILE:curcuma> ${CMAKE_SOURCE_DIR})
    set_tests_properties(opt_lbfgs_atom_step_cap PROPERTIES TIMEOUT 300 LABELS "gfnff;curcumaopt")
endif()

# Claude Generated (Nov 2026): literal fallbacks of gfnff_method.cpp equal the gfnff PARAM defaults
# (docs/debt_2026-11/PARAMS.md H6). Reads the sources only.
add_test(NAME gfnff_param_fallbacks
         COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_gfnff_fallbacks.py ${PROJECT_SOURCE_DIR})
set_tests_properties(gfnff_param_fallbacks PROPERTIES TIMEOUT 60 LABELS "gfnff;routing")


# Claude Generated (Nov 2026): the optimiser default layers agree (docs/debt_2026-11/PARAMS.md H5) and a
# direct call with an empty config optimises (lbfgs_max_line_search 2 stopped at the first step)
add_executable(optimizer_default_layers_test unit/optimizer_default_layers_test.cpp)
target_link_libraries(optimizer_default_layers_test curcuma_core)
add_test(NAME optimizer_default_layers
         COMMAND optimizer_default_layers_test ${CMAKE_CURRENT_SOURCE_DIR}/structures/small/ethane.xyz)
set_tests_properties(optimizer_default_layers PROPERTIES TIMEOUT 120 LABELS "unit;curcumaopt;routing")

# Claude Generated (Nov 2026): ConfigManager::get separates a missing key from a value of the wrong
# type (docs/debt_2026-11/PARAMS.md M8)
add_executable(config_manager_types_test unit/config_manager_types_test.cpp)
target_link_libraries(config_manager_types_test curcuma_core)
add_test(NAME config_manager_types COMMAND config_manager_types_test)
set_tests_properties(config_manager_types PROPERTIES TIMEOUT 60 LABELS "unit;routing")

# Claude Generated (Dec 2026): ScopedBlasThreads restores the thread counts of OpenMP and MKL
add_executable(blas_threads_test unit/blas_threads_test.cpp)
target_link_libraries(blas_threads_test curcuma_core)
add_test(NAME blas_threads COMMAND blas_threads_test)
set_tests_properties(blas_threads PROPERTIES TIMEOUT 60 LABELS "unit")

# Claude Generated (Nov 2026): golden test for CLI2Json routing (docs/debt_2026-11/PARAMS.md, step 0)
add_executable(cli_parser_test cli_parser/cli_parser_test.cpp)
target_link_libraries(cli_parser_test curcuma_core)
add_test(NAME cli_parser_golden COMMAND cli_parser_test ${CMAKE_CURRENT_SOURCE_DIR}/cli_parser/golden.json)
set_tests_properties(cli_parser_golden PROPERTIES LABELS "unit;routing")

# Claude Generated (Dec 22, 2026): with MKL (gnu_thread) the BLAS calls of the native QM code run on OpenMP threads whose
# count follows the thread count of the run, so a 1 against 4 threads comparison is no longer bitwise; the checks assume a
# BLAS that does not depend on it (the CI build has none). OMP and MKL pinned to one thread keep the gates meaningful; the
# threaded BLAS path itself is not covered by these tests. ScopedBlasThreads (qm_engine.cpp one-electron builders, qm_ri.cpp)
# calls MKL_Set_Num_Threads(n) at run time, which the global variables cannot stop; the per-domain setting
# MKL_DOMAIN_NUM_THREADS=MKL_DOMAIN_BLAS=1 outranks it (checked: the six remaining tests pass with it).
if(USE_MKL AND NOT CMAKE_VERSION VERSION_LESS 3.28)   # set_property(TEST ... DIRECTORY) needs CMake 3.28
    function(_curcuma_pin_blas_for_thread_tests dir)
        get_property(_tests DIRECTORY ${dir} PROPERTY TESTS)
        foreach(_t IN LISTS _tests)
            if(_t MATCHES "^qm_.*(threads|vxcfd|grad_screen)")
                set_property(TEST ${_t} DIRECTORY ${dir} APPEND PROPERTY ENVIRONMENT "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;MKL_DYNAMIC=FALSE;MKL_DOMAIN_NUM_THREADS=MKL_DOMAIN_BLAS=1")
            endif()
        endforeach()
        get_property(_subs DIRECTORY ${dir} PROPERTY SUBDIRECTORIES)
        foreach(_s IN LISTS _subs)
            _curcuma_pin_blas_for_thread_tests(${_s})
        endforeach()
    endfunction()
    _curcuma_pin_blas_for_thread_tests(${CMAKE_CURRENT_SOURCE_DIR})
endif()
