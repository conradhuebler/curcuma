cmake_minimum_required(VERSION 3.18)
project(curcuma)

# Claude Generated (Oct 27, 2026): default language standard for targets that set none
# (curcuma_core/_cap/curcuma set their own below). Apple clang and gcc 8 do not default to C++17.
if(NOT DEFINED CMAKE_CXX_STANDARD)
    set(CMAKE_CXX_STANDARD 17)
endif()

# Claude Generated 2026 - MSVC doesn't define M_PI (and friends) from <cmath>
# unless _USE_MATH_DEFINES is set before the first include; 20+ files across
# the codebase use M_PI directly (gcc/clang define it unconditionally), so
# set this project-wide instead of patching every translation unit.
if(MSVC)
    add_compile_definitions(_USE_MATH_DEFINES)
    # Claude Generated 2026 - the codebase uses non-ASCII UTF-8 characters in a few
    # identifiers/comments (e.g. "double Δqraw[6];" in xtb_gradient.cpp). Without
    # /utf-8, MSVC falls back to the system codepage to interpret the source file,
    # misreading the multi-byte UTF-8 sequence as unrelated characters (observed:
    # "error C3872: 'U+201d' is not allowed in an identifier" for what is actually Δ).
    add_compile_options(/utf-8)
endif()

option (USE_XTB
    "Compile XTB and use as library" OFF)

option (USE_TBLITE
    "Compile TBLITE and use as library" OFF)

option (USE_GFNFF
    "Compile external GFN-FF and use as library" OFF)
 
option(USE_ULYSSES
    "Compile Ulysses and use as library" OFF)

option (USE_D3
    "Compile cpp-D4 and use as library" OFF)

option (USE_D4
    "Compile cpp-D4 and use as library" OFF)

option (C17
    "Use C++ 17 Standard" ON)

option (Helper
    "Helper apps for interfaces" OFF)

option (WriteMoreInfo
    "Write statistic files with more info" OFF)

option (USE_Plumed
    "Enable interface to plumed for metadynamics")

option(USE_MARCH_NATIVE
    "Enable -march=native (best performance, NOT portable)" OFF)

option(USE_AVX2
    "Enable AVX2 + FMA instructions (Haswell+, not portable)" OFF)

option(USE_AVX512
    "Enable AVX-512 instructions (Skylake-X+, not portable)" OFF)

# Claude Generated (Aug 2026): self-contained erf()/acos()/exp()/log() (see
# src/core/portable_{erf,acos,exp,log}.h and src/core/math_compat.h) instead
# of the platform CRT/libm. On MinGW/Windows, these dynamically import from
# api-ms-win-crt-math-l1-1-0.dll; Wine's reimplementation of that DLL rounds
# them differently in the last bit than native Windows' ucrtbase, which can
# flip GFN-FF/EEQ's angle- and CN-based classification thresholds
# (hybridisation, bond type, HB donor/acceptor, pi-membership) into a
# different discrete decision for the same geometry. See docs/PORTABLE_ERF.md.
# Off by default to keep existing validated golden-value tests bit-for-bit
# unchanged; the Windows build turns it on (scripts/build_windows.bat) since
# that is where the divergence was observed.
option(USE_PORTABLE_MATH
    "Use vendored fdlibm-derived erf()/acos()/exp()/log() instead of platform CRT/libm (deterministic across Wine/native-Windows)" OFF)

option(USE_BLAS
    "Enable BLAS" OFF)

option(USE_MKL
    "Enable MKL" OFF)

# BLAS/LAPACK discovery for Eigen optimization
# Claude Generated (March 2026): Enable BLAS/LAPACK for native QM methods
if(USE_BLAS AND NOT USE_MKL)
    find_package(BLAS QUIET)
    find_package(LAPACK QUIET)
    if(BLAS_FOUND)
        message(STATUS "BLAS found: ${BLAS_LIBRARIES}")
    else()
        message(WARNING "BLAS requested via USE_BLAS but not found - using Eigen internal implementations")
    endif()
    if(LAPACK_FOUND)
        message(STATUS "LAPACK found: ${LAPACK_LIBRARIES}")
    endif()
endif()

option(CURCUMA_DEBUG
    "Enable debug output and timing" OFF)

option(CURCUMA_COLOR_DEFAULT
    "Enable colors by default" ON)

set(CURCUMA_DEBUG_LEVEL 2 CACHE STRING "Debug verbosity level 0-3")


option(USE_PCH
    "Enable Precompiled Headers for faster compilation" ON)

option(CURCUMA_UNICODE_OUTPUT
    "Print Unicode symbols (sigma, degree, superscripts, ...); OFF prints their ASCII spelling (sigma, deg, ^2) for terminals and log parsers that need it; see src/core/output_symbols.h" ON)
if(CURCUMA_UNICODE_OUTPUT)
    add_compile_definitions(CURCUMA_UNICODE_OUTPUT)
endif()

option(USE_CUDA
    "Build the CUDA GPU plugin libcurcuma_cuda.so (gfnff + gfn1/gfn2 -gpu cuda, requires CUDA toolkit)" OFF)

# Claude Generated (June 2026): ROCm/HIP-accelerated GFN-FF + native xTB (-gpu rocm).
# Requires the ROCm toolkit (hipcc, hipBLAS, rocSOLVER). Separate HIP source tree
# under .../rocm/ mirrors the CUDA .../cuda/ kernels.
option(USE_ROCM
    "Build the ROCm GPU plugin libcurcuma_rocm.so (gfnff/gfn1/gfn2 -gpu rocm, requires ROCm toolkit)" OFF)

# Claude Generated (June 2026): Vulkan-compute-accelerated native xTB (-gpu vulkan).
# Hand-written SPIR-V compute shaders (no BLAS/LAPACK on Vulkan).
# Requires the Vulkan SDK (loader + headers + glslc/glslangValidator).
option(USE_SYCL
    "Build the SYCL GPU plugin libcurcuma_sycl.so (gfnff -gpu sycl on Intel GPUs, requires oneAPI icpx and oneMKL SYCL)" OFF)

option(USE_VULKAN
    "Build the Vulkan GPU plugin libcurcuma_vulkan.so (gfn1/gfn2 -gpu vulkan, requires Vulkan SDK)" OFF)

# ---------------------------------------------------------------------------
# GPU backends are runtime-loaded plugins (Sep 2026)
# ---------------------------------------------------------------------------
# One umbrella flag per backend (USE_CUDA / USE_ROCM / USE_VULKAN) builds ONE shared
# library, libcurcuma_<backend>.so, placed next to the curcuma executable. It holds the
# device code plus the concrete GPU ComputationalMethods and exports a tiny C ABI
# (see src/core/energy_calculators/gpu_plugin.h). curcuma_core and the executable
# contain NO backend symbol and NO backend #ifdef: `-gpu <backend>` dlopen's the plugin
# on demand and falls back to the CPU method (with a warning) when it is absent. So a
# single CPU binary serves every machine; the plugins are optional add-ons, and any
# subset of them can be built into the same tree. Each plugin mirrors curcuma_core's
# compile definitions so shared classes have one ABI on both sides of dlopen.

# WP-D Stage B (May 2026): hand-rolled AVX2 exp(-x^2) for GFN-FF dcn step 3 hot loop.
# Opt-in. Default OFF keeps the build bit-identical to pre-WP. Requires AVX2 (set
# USE_AVX2 or USE_MARCH_NATIVE alongside); CMake errors out if AVX2 cannot be enabled.
option(USE_GFNFF_FAST_EXP
    "Enable SIMD-vectorized exp() in GFN-FF dcn hot loop (WP-D Stage B, requires AVX2)" OFF)
# Sep 2026: every unit conversion uses CODATA 2018 (src/core/units.h). ON restores the
# per-site constants curcuma used before (seven Bohr radii incl. the GFN-FF Fortran literal
# 0.52917726, older Hartree factors) bit for bit - for reproducing earlier results and for
# exact comparison with reference codes. See docs/UNIT_CONSTANTS.md.
option(USE_LEGACY_UNIT_CONSTANTS
    "Use the pre-Sep-2026 per-site unit constants instead of CODATA 2018 everywhere" OFF)
if(USE_LEGACY_UNIT_CONSTANTS)
    add_compile_definitions(CURCUMA_LEGACY_UNIT_CONSTANTS=1)
endif()
option(GFNFF_CN_DCN_FUSION
    "Enable fused CN+DCN single-pass (WP-D Stage D, no SIMD dependency)" OFF)
if(GFNFF_CN_DCN_FUSION)
    add_compile_definitions(GFNFF_CN_DCN_FUSION=1)
endif()

if(USE_MKL)
    # Support both MKL_ROOT and MKLROOT (environment and CMake variables)
    if(NOT MKL_ROOT)
        if(DEFINED ENV{MKL_ROOT})
            set(MKL_ROOT $ENV{MKL_ROOT})
        elseif(DEFINED ENV{MKLROOT})
            set(MKL_ROOT $ENV{MKLROOT})
        endif()
    endif()
    if(NOT MKL_ROOT AND DEFINED MKLROOT)
        set(MKL_ROOT ${MKLROOT})
    endif()

    message(STATUS "MKL_ROOT set to ${MKL_ROOT}")
    if(NOT MKL_ROOT OR MKL_ROOT STREQUAL "")
        message(FATAL_ERROR "MKL_ROOT not set. Please set MKL_ROOT or MKLROOT to the root directory of your MKL installation.\n"
                            "Examples:\n"
                            "  export MKL_ROOT=/opt/intel/oneapi/mkl/latest\n"
                            "  cmake -DMKL_ROOT=/opt/intel/oneapi/mkl/latest ..")
    endif()
    set(MKLROOT ${MKL_ROOT})
endif()



# External dependencies via FetchContent (replaces git submodules)
# SOURCE_DIR set to external/<name> to preserve existing include paths without any source changes
include(FetchContent)

FetchContent_Declare(fmt
    GIT_REPOSITORY https://github.com/fmtlib/fmt
    GIT_TAG        676c2a107e9575663f79095d9b2c9d15168e1285
    SOURCE_DIR     ${CMAKE_SOURCE_DIR}/external/fmt
)
FetchContent_Declare(LBFGSpp
    GIT_REPOSITORY https://github.com/conradhuebler/LBFGSpp
    GIT_TAG        d16c89da2a490307791764aeb2778fa0c1458960
    SOURCE_DIR     ${CMAKE_SOURCE_DIR}/external/LBFGSpp
)
FetchContent_Declare(CxxThreadPool
    GIT_REPOSITORY https://github.com/conradhuebler/CxxThreadPool.git
    # 8b38c00: lost wakeup in the worker pool - m_wp_pending was decremented and
    # notified without m_wp_mutex, hanging StartAndWait() forever. See AIChangelog
    # 2026-08-03; ConfScan's threaded reorder was the reproducer.
    # c514139: worker threads start with one OpenMP thread; before, GFN-FF crashed or hung with an OpenMP OpenBLAS (docs/SQM_THREADING.md)
    GIT_TAG        c514139d4dcd456de67c3b38ced562bdd9107c9e
    SOURCE_DIR     ${CMAKE_SOURCE_DIR}/external/CxxThreadPool
)
# ripser: header-only, no CMakeLists.txt at root — use Populate to avoid add_subdirectory
FetchContent_Declare(ripser
    GIT_REPOSITORY https://github.com/conradhuebler/ripser
    GIT_TAG        5512434c08ffa81a1dda3d1e32206bccc40206b1
    SOURCE_DIR     ${CMAKE_SOURCE_DIR}/external/ripser
)
# cpp-d4: headers always needed, library only when USE_D4=ON
FetchContent_Declare(cpp-d4
    GIT_REPOSITORY https://github.com/conradhuebler/cpp-d4
    GIT_TAG        95882c7203e3b847528d0746a92b184f4cef4dc3
    SOURCE_DIR     ${CMAKE_SOURCE_DIR}/external/cpp-d4
)
# Conditional deps — declared here, FetchContent_MakeAvailable called in if(USE_*) blocks only
FetchContent_Declare(xtb
    GIT_REPOSITORY https://github.com/grimme-lab/xtb
    GIT_TAG        26b28010e805f7d1aeeef39813feb473e69cc4be
    SOURCE_DIR     ${CMAKE_SOURCE_DIR}/external/xtb
)
FetchContent_Declare(tblite
    GIT_REPOSITORY https://github.com/tblite/tblite
    GIT_TAG        9ca469a77cb9433dc6b0469ba5f6effc48a1bda8
    SOURCE_DIR     ${CMAKE_SOURCE_DIR}/external/tblite
)
FetchContent_Declare(gfnff
    GIT_REPOSITORY https://github.com/pprcht/gfnff.git
    GIT_TAG        0491df2ff1fe3cd80fc6a8630fea16f9b6840996
    SOURCE_DIR     ${CMAKE_SOURCE_DIR}/external/gfnff
)
FetchContent_Declare(simple-dftd3
    GIT_REPOSITORY https://github.com/dftd3/simple-dftd3
    GIT_TAG        3a50cbdf8566b3caa8760499ae21746ec9a5e535
    SOURCE_DIR     ${CMAKE_SOURCE_DIR}/external/simple-dftd3
)
FetchContent_Declare(plumed2
    GIT_REPOSITORY https://github.com/plumed/plumed2
    GIT_TAG        d4f7b550416d5aba2ca44ce6c2bca981282acea7
    SOURCE_DIR     ${CMAKE_SOURCE_DIR}/external/plumed2
)

# fmt: full MakeAvailable to get the fmt::fmt-header-only CMake target
FetchContent_MakeAvailable(fmt)

# Header-only libs: Populate only — no add_subdirectory needed (avoids old cmake_minimum_required issues)
# CMP0169 was introduced in CMake 3.30 — only set if available
if(CMAKE_VERSION VERSION_GREATER_EQUAL "3.30")
    cmake_policy(SET CMP0169 OLD)
endif()
foreach(_fc_dep LBFGSpp CxxThreadPool ripser cpp-d4)
    string(TOLOWER "${_fc_dep}" _fc_dep_lower)
    FetchContent_GetProperties(${_fc_dep} POPULATED ${_fc_dep_lower}_populated)
    if(NOT ${_fc_dep_lower}_populated)
        FetchContent_Populate(${_fc_dep})
    endif()
endforeach()

# Claude Generated (Jul 2026): repair a dangling-reference bug in the fetched ripser header.
#
# ripser.h declares its simplex enumerators as FUNCTION-LOCAL STATICS:
#     static simplex_boundary_enumerator facets(0, *this);
#     static simplex_coboundary_enumerator cofacets(*this);
# Both enumerators store `const ripser& parent` and `const binomial_coeff_table&`. A function-local
# static is constructed on the FIRST call and never again, so from the second ripser instance in a
# process onwards these references point at a DESTROYED object -- `parent.n` and the binomial table
# are read from freed memory. curcuma builds one ripser instance per structure (ConfScan's
# persistent-diagram descriptor), so this is hit constantly; it usually goes unnoticed because a
# fresh instance often lands on the same heap address, and it segfaults as soon as the allocation
# pattern changes between two ConfScan runs (reproduced: ConfSearch with two ConfScan passes in one
# cycle crashed in compute_dim_0_pairs; removing `static` fixes it, 0/0 crashes afterwards).
#
# The fix belongs upstream in https://github.com/conradhuebler/ripser -- once it is pushed there and
# the GIT_TAG above is bumped, this step becomes a silent no-op (it only rewrites what it finds).
set(_ripser_header ${CMAKE_SOURCE_DIR}/external/ripser/ripser.h)
if(EXISTS ${_ripser_header})
    file(READ ${_ripser_header} _ripser_src)
    string(FIND "${_ripser_src}" "static simplex_" _ripser_static_pos)
    if(NOT _ripser_static_pos EQUAL -1)
        string(REPLACE "static simplex_boundary_enumerator" "simplex_boundary_enumerator" _ripser_src "${_ripser_src}")
        string(REPLACE "static simplex_coboundary_enumerator" "simplex_coboundary_enumerator" _ripser_src "${_ripser_src}")
        file(WRITE ${_ripser_header} "${_ripser_src}")
        message(STATUS "ripser: removed function-local static simplex enumerators (dangling reference across instances)")
    endif()
endif()

set(CMAKE_MODULE_PATH ${PROJECT_SOURCE_DIR}/cmake)

#if(NOT DEFINED ${CMAKE_BUILD_TYPE})
#    set(CMAKE_BUILD_TYPE RelWithDebInfo)
#endif()



include_directories(SYSTEM  ${CMAKE_SOURCE_DIR}/external/fmt/include
                            ${CMAKE_SOURCE_DIR}/external/LBFGSpp/include
                            ${CMAKE_SOURCE_DIR}/external/ripser
                            ${PROJECT_SOURCE_DIR}/external/eigen-3.4.0
                            ${CMAKE_SOURCE_DIR}/external/cpp-d4/include
                            ${PROJECT_SOURCE_DIR}/external/
                            ${CMAKE_SOURCE_DIR}/external/ulysses-main/src/
                            )


include_directories(${CMAKE_SOURCE_DIR} ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR} )

# Get the current working branch
execute_process(
  COMMAND git rev-parse --abbrev-ref HEAD
  WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
  OUTPUT_VARIABLE GIT_BRANCH
  OUTPUT_STRIP_TRAILING_WHITESPACE
)

# Get the latest tag within the working branch
execute_process(
  COMMAND git describe --tags
  WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
  OUTPUT_VARIABLE GIT_COMMIT_TAG
  OUTPUT_STRIP_TRAILING_WHITESPACE
)

# Get the latest abbreviated commit hash of the working branch
execute_process(
  COMMAND git log -1 --format=%h
  WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
  OUTPUT_VARIABLE GIT_COMMIT_HASH
  OUTPUT_STRIP_TRAILING_WHITESPACE
)

if(UNIX) # dont work on windows systems, compilation fails unfortranatly ...
    execute_process(
        COMMAND git log -1 --format=%aD
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        OUTPUT_VARIABLE GIT_COMMIT_DATE
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )
endif(UNIX)

# Claude Generated (Nov 2026): the -DGIT_* compile definitions were removed (no source read them);
# version.h.in carries the values. The comma is still dropped from the RFC 2822 date.
string(REPLACE "," " " GIT_COMMIT_DATE "${GIT_COMMIT_DATE}")

if(CMAKE_COMPILER_IS_GNUCXX)
    set (_UNIX  ON)
endif()

find_package(OpenMP)
if (OPENMP_FOUND)
    # Claude Generated 2026 - MSVC's plain -openmp is OpenMP 2.0 without "#pragma omp simd" (ewald, RI-MP2).
    # -openmp:experimental adds the SIMD directives and keeps the redistributable vcomp runtime
    # (-openmp:llvm would need libomp140, which Microsoft does not allow to redistribute).
    # Constructs beyond 2.0 (collapse, max reductions) are guarded with _OPENMP in the sources.
    if(MSVC)
        set(OpenMP_C_FLAGS "-openmp:experimental")
        set(OpenMP_CXX_FLAGS "-openmp:experimental")
    endif()
    set (CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
    set (CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${OpenMP_EXE_LINKER_FLAGS}")
    set (openMP ON)
    # Claude Generated 2026 - OpenMP_CXX_FLAGS is only the compiler flag (e.g. Apple
    # Clang's "-Xclang -fopenmp"); it does NOT carry omp.h's include path. On Linux/
    # GCC omp.h ships with the compiler itself so this was never missed, but Apple
    # Clang has no OpenMP runtime at all -- Homebrew's libomp is keg-only, and without
    # this, any TU that includes omp.h (directly, or via Eigen's OpenMP integration)
    # fails with "fatal error: 'omp.h' file not found".
    include_directories(${OpenMP_CXX_INCLUDE_DIRS})
    # Claude Generated 2026 - similarly, OpenMP_EXE_LINKER_FLAGS alone is not enough
    # to actually link the OpenMP runtime on Apple Clang: on GCC, -fopenmp at link
    # time makes the driver pull in libgomp itself, but Apple Clang's "-Xclang
    # -fopenmp" carries no such magic -- the actual "-lomp" comes from
    # OpenMP_CXX_LIBRARIES, which the old flags-only approach here never added.
    # Without it, every executable failed at link with "symbol(s) not found for
    # architecture arm64" (_omp_get_thread_num, _omp_set_num_threads, ...).
    link_libraries(${OpenMP_CXX_LIBRARIES})
endif()

IF(CMAKE_COMPILER_IS_GNUCXX)
    SET(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall -Wno-reorder -pedantic \
                                           -Wextra -Wcast-align -Wcast-qual  -Wchar-subscripts  \
                                           -Wcomment -Wdisabled-optimization \
                                           -Wformat  -Wformat=2 -Wformat-nonliteral -Wformat-security\
                                           -Wformat-y2k  -Wimport  -Winit-self  -Winline -Winvalid-pch\
                                           -Wunsafe-loop-optimizations  -Wno-missing-braces\
                                           -Wmissing-field-initializers -Wmissing-format-attribute  \
                                           -Wmissing-include-dirs -Wmissing-noreturn -Wpacked  -Wparentheses\
                                           -Wpointer-arith -Wno-redundant-decls -Wsequence-point\
                                           -Wsign-compare  -Wstack-protector -Wstrict-aliasing\
                                           -Wstrict-aliasing=2 -Wswitch -Wsuggest-override\
                                           -Wtrigraphs  -Wuninitialized -Wunknown-pragmas  -Wunreachable-code\
                                           -Wunused -Wunused-function  -Wunused-label  -Wunused-parameter\
                                           -Wunused-value  -Wunused-variable  -Wvariadic-macros\
                                           -Wvolatile-register-var  -Wwrite-strings -Wdeprecated-declarations\
                                           -Wno-error=unused-local-typedefs -Wno-error=enum-compare -Wno-narrowing -Werror=return-type -Wno-sign-compare -g")
set (GCC ON)
if(WIN32) # Check if we are on Windows
else()
    SET(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -rdynamic")
endif(WIN32)
ENDIF(CMAKE_COMPILER_IS_GNUCXX)

# CPU feature flags — safe default: none (portable). Enable for target machine only.
include(CheckCXXCompilerFlag)
if(USE_MARCH_NATIVE)
    check_cxx_compiler_flag("-march=native" COMPILER_SUPPORTS_MARCH_NATIVE)
    if(COMPILER_SUPPORTS_MARCH_NATIVE)
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -march=native")
        message(STATUS "CPU: -march=native enabled")
    else()
        message(WARNING "-march=native not supported by compiler")
    endif()
elseif(USE_AVX512)
    check_cxx_compiler_flag("-mavx512f" COMPILER_SUPPORTS_AVX512)
    if(COMPILER_SUPPORTS_AVX512)
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -mavx512f -mavx512vl -mavx512dq -mfma")
        message(STATUS "CPU: AVX-512 enabled")
    else()
        message(WARNING "AVX-512 not supported by compiler")
    endif()
elseif(USE_AVX2)
    check_cxx_compiler_flag("-mavx2" COMPILER_SUPPORTS_AVX2)
    if(COMPILER_SUPPORTS_AVX2)
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -mavx2 -mfma")
        message(STATUS "CPU: AVX2 + FMA enabled")
    else()
        message(WARNING "AVX2 not supported by compiler")
    endif()
endif()

# Eigen ABI alignment (Jun 2026): pin EIGEN_MAX_ALIGN_BYTES to ONE value derived from the
# active CPU-vectorization switch, applied IDENTICALLY to the g++ build (here) and the
# hipcc/nvcc-compiled GPU TUs below. A mismatch (e.g. g++ AVX-512 → 64 vs hipcc clang
# default → 16) gives Eigen objects a different allocator alignment AND a different sizeof
# for over-aligned fixed-size types across the TU boundary → aligned-load SIGSEGV / silent
# corruption (this was the GFN-FF gradient-norm crash on multi-fragment systems). Both sides
# reference ${CURCUMA_EIGEN_ALIGN}, so they can never diverge. 0 = leave Eigen's default (16)
# on both sides (no override) — only set it when a vectorization switch is actually on.
set(CURCUMA_EIGEN_ALIGN 0)
if(USE_MARCH_NATIVE OR USE_AVX512)
    set(CURCUMA_EIGEN_ALIGN 64)
elseif(USE_AVX2)
    set(CURCUMA_EIGEN_ALIGN 32)
endif()
if(NOT CURCUMA_EIGEN_ALIGN EQUAL 0)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -DEIGEN_MAX_ALIGN_BYTES=${CURCUMA_EIGEN_ALIGN}")
    # Claude Generated (Sep 2026): the same pin for nvcc. The hipcc TUs got it in Jun 2026, the
    # CUDA .cu TUs never did: ff_workspace_gpu.cu / gfnff_kernels.cu / xtb_gpu_context.cu include
    # Eigen, so the CUDA plugin carried Eigen's inline allocation code in two ABIs (16 from nvcc,
    # 64 from g++) and the linker kept one. An Eigen vector allocated with one and freed with the
    # other aborts with "free(): invalid pointer" - which is what the March 2026 "CUDA heap
    # corruption" workaround (deliberately leaking the host GFNFF object and parameter set, ~194 MB
    # per structure in a GPU batch) was hiding (docs/MULTI_GPU_GAPS.md F-16).
    set(CMAKE_CUDA_FLAGS "${CMAKE_CUDA_FLAGS} -DEIGEN_MAX_ALIGN_BYTES=${CURCUMA_EIGEN_ALIGN}")
    message(STATUS "Eigen: EIGEN_MAX_ALIGN_BYTES=${CURCUMA_EIGEN_ALIGN} (pinned for g++/nvcc/hipcc ABI parity)")
endif()

# WP-D Stage B (May 2026): USE_GFNFF_FAST_EXP requires AVX2. Either USE_AVX2 or
# USE_MARCH_NATIVE (or USE_AVX512) must be set so __AVX2__ is defined.
if(USE_GFNFF_FAST_EXP)
    if(NOT (USE_AVX2 OR USE_AVX512 OR USE_MARCH_NATIVE))
        message(FATAL_ERROR "USE_GFNFF_FAST_EXP=ON requires AVX2: enable USE_AVX2, USE_AVX512, or USE_MARCH_NATIVE.")
    endif()
    add_compile_definitions(GFNFF_FAST_EXP=1)
    message(STATUS "GFN-FF: fast SIMD exp() enabled in dcn hot loop (WP-D Stage B)")
endif()

if(NOT EXISTS ${PROJECT_SOURCE_DIR}/external/json.hpp)
  file(DOWNLOAD https://github.com/nlohmann/json/releases/download/v3.9.1/json.hpp ${PROJECT_SOURCE_DIR}/external/json.hpp
       TIMEOUT 60  # seconds
       EXPECTED_HASH SHA256=7804b38146921d03374549c9e2a5e3acda097814c43caf2b96a0278e58df26e0
       TLS_VERIFY ON)
endif()

if(NOT EXISTS ${PROJECT_SOURCE_DIR}/external/stb_image_write.h)
  # Pinned to a commit (not "master") so the URL can't move under us again like the
  # previous tinygltf mirror did (its "release" branch/path was removed upstream).
  file(DOWNLOAD https://raw.githubusercontent.com/nothings/stb/1ee679ca2ef753a528db5ba6801e1067b40481b8/stb_image_write.h ${PROJECT_SOURCE_DIR}/external/stb_image_write.h
       TIMEOUT 60  # seconds
       EXPECTED_HASH SHA256=cbd5f0ad7a9cf4468affb36354a1d2338034f2c12473cf1a8e32053cb6914a05
       TLS_VERIFY ON)
endif()

if(NOT EXISTS ${PROJECT_SOURCE_DIR}/external/eigen-3.4.0.zip)
  file(DOWNLOAD https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.zip ${PROJECT_SOURCE_DIR}/external/eigen-3.4.0.zip
       TIMEOUT 60  # seconds
       EXPECTED_HASH SHA256=eba3f3d414d2f8cba2919c78ec6daab08fc71ba2ba4ae502b7e5d4d99fc02cda
       TLS_VERIFY ON)
endif()
file(ARCHIVE_EXTRACT INPUT ${PROJECT_SOURCE_DIR}/external/eigen-3.4.0.zip DESTINATION ${PROJECT_SOURCE_DIR}/external)

# Ulysses: fetched via FetchContent.
# UPDATE_DISCONNECTED prevents the "not a git repository" CI failure when the
# source tree was already populated as a plain directory (no .git present).
# GIT_SHALLOW reduces network traffic on first download.
FetchContent_Declare(ulysses
    GIT_REPOSITORY      https://gitlab.com/siriius/ulysses.git
    GIT_TAG             main
    GIT_SHALLOW         TRUE
    UPDATE_DISCONNECTED TRUE
    SOURCE_DIR          ${CMAKE_SOURCE_DIR}/external/ulysses-main
)
if(USE_ULYSSES)
    FetchContent_MakeAvailable(ulysses)
else()
    # Headers needed for the include path; only fetch if not already present.
    if(NOT EXISTS "${CMAKE_SOURCE_DIR}/external/ulysses-main/src")
        FetchContent_GetProperties(ulysses POPULATED ulysses_populated)
        if(NOT ulysses_populated)
            FetchContent_Populate(ulysses)
        endif()
    endif()
endif()

configure_file (
  "${PROJECT_SOURCE_DIR}/src/global_config.h.in"
  "${PROJECT_BINARY_DIR}/src/global_config.h"
)

configure_file(
  "${PROJECT_SOURCE_DIR}/src/version.h.in"
  "${PROJECT_BINARY_DIR}/src/version.h"
)

set(curcuma_core_SRC
        # Optimization algorithms - Claude Generated (Educational-First Design)
        src/capabilities/optimisation/rf_solver.cpp
        src/capabilities/optimisation/lbfgs.cpp
        src/capabilities/optimizer_interface.cpp
        src/capabilities/optimizer_driver.cpp
        src/capabilities/hold_selection.cpp  # Claude Generated (Dec 2026): hold_atoms / hold_bonds grammar
        src/capabilities/optimizer_factory.cpp
        src/capabilities/ancopt_optimizer.cpp
        src/capabilities/lbfgspp_optimizer.cpp
        src/capabilities/native_optimizer_adapters.cpp
        src/capabilities/persistentdiagram.cpp
        src/capabilities/analysenciplot.cpp
        src/capabilities/curcumamethod.cpp
        src/capabilities/confscan.cpp
        src/capabilities/confsearch.cpp
        src/capabilities/shared_bias_pool.cpp
        src/capabilities/torsion_space.cpp
        src/capabilities/confgen.cpp
        src/capabilities/confstat.cpp
        src/capabilities/activelearn.cpp
        src/capabilities/docking.cpp
        src/capabilities/nebdocking.cpp
        src/capabilities/pairmapper.cpp
        src/capabilities/rmsd.cpp
        src/capabilities/rmsd/rmsd_strategies.cpp
        src/capabilities/rmsd/rmsd_costmatrix.cpp
        src/capabilities/rmsd/rmsd_assignment.cpp
        src/capabilities/rmsdtraj.cpp
        src/capabilities/external_potentials.cpp
        src/capabilities/measurement.cpp
        src/capabilities/ionize.cpp
        src/capabilities/trajprops.cpp
        src/tools/cif.cpp
        src/capabilities/simplemd.cpp
        src/capabilities/nebmd.cpp
        src/capabilities/path_cv.cpp
        src/capabilities/string_path.cpp
        src/capabilities/md_diagnostics.cpp
        src/capabilities/analysis.cpp
        src/capabilities/analysis_output.cpp
        src/capabilities/handlers/general_properties_handler.cpp
        src/capabilities/handlers/scattering_handler.cpp
        src/capabilities/handlers/rdf_handler.cpp
        src/capabilities/handlers/topology_handler.cpp
        src/capabilities/trajectory_statistics.cpp
        src/capabilities/casino.cpp
        src/capabilities/scnp_parser.cpp
        src/capabilities/trajectoryanalysis.cpp
        src/capabilities/polymerbuild.cpp
        src/capabilities/tda_engine.cpp
        src/capabilities/hessian.cpp
        src/capabilities/qmdfffit.cpp
        src/core/energy_calculators/qm_methods/eht.cpp
        src/core/energy_calculators/qm_methods/eht_parameters.cpp
        src/core/energy_calculators/qm_methods/xtb_native.cpp
        src/core/energy_calculators/qm_methods/xtb_h0.cpp
        src/core/energy_calculators/qm_methods/xtb_periodic.cpp
        src/core/energy_calculators/qm_methods/xtb_coulomb.cpp
        src/core/energy_calculators/qm_methods/xtb_thirdorder.cpp
        src/core/energy_calculators/qm_methods/xtb_scf.cpp
        src/core/energy_calculators/qm_methods/xtb_fragment_scf.cpp
        src/core/energy_calculators/qm_methods/xtb_orbital_carry.cpp
        src/core/energy_calculators/qm_methods/xtb_pair_blocks.cpp
        src/core/energy_calculators/qm_methods/xtb_eigen_split.cpp
        src/core/energy_calculators/qm_methods/xtb_local_density.cpp
        src/core/energy_calculators/qm_methods/xtb_pieces.cpp
        src/core/energy_calculators/qm_methods/xtb_spin_channels.cpp
        src/core/energy_calculators/qm_methods/xtb_precond.cpp
        src/core/energy_calculators/qm_methods/xtb_wavefunction_io.cpp
        src/core/wavefunction_file.cpp
        src/core/energy_calculators/qm_methods/xtb_sparse.cpp
        src/core/energy_calculators/qm_methods/native_eigensolver.cpp
        src/core/energy_calculators/qm_methods/host_lapack.cpp
        src/core/energy_calculators/qm_methods/xtb_multipole.cpp
        src/core/energy_calculators/qm_methods/xtb_response.cpp
        src/core/energy_calculators/qm_methods/xtb_gradient.cpp
        src/core/energy_calculators/qm_methods/nddo_params.cpp
        src/core/energy_calculators/ff_methods/gfnff_method.cpp
        src/core/energy_calculators/ff_methods/gfnff_torsions.cpp
        src/core/energy_calculators/ff_methods/gfnff_inversions.cpp
        src/core/energy_calculators/ff_methods/gfnff_frag_charge.cpp
        src/core/energy_calculators/ff_methods/ff_workspace.cpp
        src/core/energy_calculators/ff_methods/ff_workspace_gfnff.cpp
        src/core/energy_calculators/ff_methods/ff_workspace_uff.cpp
        src/core/energy_calculators/ff_methods/ff_workspace_cg.cpp
        src/core/energy_calculators/ff_methods/alpb_solvation.cpp
        src/core/solvation/ddcosmo.cpp
        src/core/solvation/cpcmx_data.cpp
        src/core/solvation/cpcmx_crs.cpp
        src/core/solvation/cpcmx_smd.cpp
        src/core/energy_calculators/ff_methods/eeq_solver.cpp
        src/core/energy_calculators/ff_methods/ewald.cpp
        src/core/energy_calculators/ff_methods/pme.cpp
        src/core/energy_calculators/ff_methods/gfnff_dev_options.cpp
        src/core/energy_calculators/ff_methods/huckel_solver.cpp
        src/core/energy_calculators/qm_methods/qm_driver.cpp
        src/core/energy_calculators/qm_methods/ulyssesinterface.cpp
        src/core/energy_calculators/method_factory.cpp
        src/core/energy_calculators/method_catalog.cpp
        src/core/energy_calculators/gpu_plugin.cpp
        src/core/blas_threads.cpp
        src/core/gpu_device_pool.cpp
        src/core/gpu_fallback.cpp
        src/core/energy_calculators/qm_methods/eht_method.cpp
        src/core/energy_calculators/qm_methods/native_xtb_method.cpp
        src/core/energy_calculators/qm_methods/nddo.cpp
        src/core/energy_calculators/qm_methods/nddo_method.cpp
        src/core/energy_calculators/qm_methods/qm_engine.cpp
        src/core/energy_calculators/qm_methods/qm_integrals.cpp
        src/core/energy_calculators/qm_methods/qm_spherical_fg.cpp
        src/core/energy_calculators/qm_methods/qm_grid.cpp
        src/core/energy_calculators/qm_methods/qm_xc.cpp
        src/core/energy_calculators/qm_methods/qm_xc_spin.cpp
        src/core/energy_calculators/qm_methods/qm_xc_response.cpp
        src/core/energy_calculators/qm_methods/qm_method.cpp
        src/core/energy_calculators/qm_methods/qm_scf.cpp
        src/core/energy_calculators/qm_methods/qm_wavefunction_io.cpp
        src/core/energy_calculators/qm_methods/qm_uscf.cpp
        src/core/energy_calculators/qm_methods/qm_stability.cpp
        src/core/energy_calculators/qm_methods/qm_ri.cpp
        src/core/energy_calculators/qm_methods/qm_cosx.cpp
        src/core/energy_calculators/qm_methods/qm_periodic.cpp
        src/core/energy_calculators/qm_methods/qm_ecp.cpp
        src/core/energy_calculators/qm_methods/qm_basis_embedded.cpp
        src/core/energy_calculators/qm_methods/gcp.cpp
        src/core/energy_calculators/qm_methods/gqc_srb.cpp
        src/core/energy_calculators/qm_methods/hf3c_method.cpp
        src/core/energy_calculators/qm_methods/qm_mp2.cpp
        src/core/energy_calculators/qm_methods/qm_mp2_grad.cpp
        src/core/energy_calculators/qm_methods/qm_hessian.cpp
        src/core/energy_calculators/qm_methods/qm_dh_grad.cpp
        src/core/energy_calculators/qm_methods/qm_dh_grad_gpu.cpp
        src/core/energy_calculators/qm_methods/mp2_method.cpp
        src/core/energy_calculators/qm_methods/qm_ccsd.cpp
        src/core/energy_calculators/qm_methods/ccsd_method.cpp
        src/core/energy_calculators/qm_methods/qm_rimp2.cpp
        src/core/energy_calculators/qm_methods/qm_lmp2.cpp
        src/core/energy_calculators/qm_methods/lmp2_method.cpp
        src/core/energy_calculators/qm_methods/double_hybrid_method.cpp
        src/core/energy_calculators/qm_methods/gfnff_method.cpp
        src/core/energy_calculators/qm_methods/xtb_method.cpp
        src/core/energy_calculators/qm_methods/tblite_method.cpp
        src/core/energy_calculators/qm_methods/ulysses_method.cpp
        src/core/energy_calculators/qm_methods/dispersion_method.cpp
        src/core/energy_calculators/ff_methods/forcefield_method.cpp
        src/core/energycalculator.cpp
        src/core/molecule.cpp
        src/core/xyz_comment_parser.cpp
        src/core/fileiterator.cpp
        src/core/energy_calculators/ff_methods/forcefield.cpp
        src/core/energy_calculators/ff_methods/forcefieldfunctions.h
        src/core/energy_calculators/ff_methods/forcefieldgenerator.cpp
        src/core/energy_calculators/ff_methods/d3param_generator.cpp
        src/core/energy_calculators/ff_methods/d3_reference_cn.cpp
        src/core/energy_calculators/ff_methods/d3_reference_c6.cpp
        src/core/energy_calculators/ff_methods/cn_calculator.cpp
        src/core/energy_calculators/dispersion/d4param_generator.cpp
        src/core/energy_calculators/dispersion/d4_evaluator.cpp
        src/core/energy_calculators/dispersion/d4_charge_model.cpp
        src/core/energy_calculators/dispersion/d4_ncoord.cpp
        src/core/energy_calculators/dispersion/d4_dft.cpp
        src/core/energy_calculators/ff_methods/cg_potentials.cpp
        src/core/energy_calculators/ff_methods/fast_exp.cpp
        src/core/curcuma_logger.cpp
        src/core/citation_database.cpp
        src/core/citation_registry.cpp
        # Delta-ML: descriptor, dataset and sparse kernel-ridge regression
        src/core/ml/descriptor.cpp
        src/core/ml/ml_dataset.cpp
        src/core/ml/krr_model.cpp
        src/core/ml/ml_gpu.cpp
        src/core/energy_calculators/ml_methods/deltaml_method.cpp
        src/tools/formats.h
        src/tools/geometry.h
        src/tools/general.h
        src/core/energy_calculators/qm_methods/orcainterface.h
        src/core/energy_calculators/qm_methods/orcainterface.cpp
        src/core/energy_calculators/qm_methods/orca_method.h
        src/core/energy_calculators/qm_methods/orca_method.cpp
        src/tools/trajectory_writer.cpp
        src/tools/bmt_utils.cpp
        src/tools/pbc_utils.cpp
        src/tools/cell_geometry.cpp
        src/core/imagewriter.cpp
        src/core/parameter_registry.cpp
        src/core/config_manager.cpp
        src/core/cli_parser.cpp
        src/core/periodic_table.cpp
        src/core/functional_groups.cpp
)

set(curcuma_cap_SRC
        src/capabilities/optimisation/rf_solver.cpp
        src/capabilities/optimisation/lbfgs.cpp
        src/capabilities/persistentdiagram.cpp
        src/capabilities/analysenciplot.cpp
        src/capabilities/curcumamethod.cpp
        src/capabilities/confscan.cpp
        src/capabilities/confsearch.cpp
        src/capabilities/shared_bias_pool.cpp
        src/capabilities/torsion_space.cpp
        src/capabilities/confgen.cpp
        src/capabilities/confstat.cpp
        src/capabilities/docking.cpp
        src/capabilities/nebdocking.cpp
        src/capabilities/pairmapper.cpp
        src/capabilities/rmsd.cpp
        src/capabilities/rmsd/rmsd_strategies.cpp
        src/capabilities/rmsd/rmsd_costmatrix.cpp
        src/capabilities/rmsd/rmsd_assignment.cpp
        src/capabilities/rmsdtraj.cpp
        src/capabilities/external_potentials.cpp
        src/capabilities/measurement.cpp
        src/capabilities/ionize.cpp
        src/capabilities/trajprops.cpp
        src/tools/cif.cpp
        src/capabilities/simplemd.cpp
        src/capabilities/nebmd.cpp
        src/capabilities/path_cv.cpp
        src/capabilities/string_path.cpp
        src/capabilities/md_diagnostics.cpp
        src/capabilities/analysis.cpp
        src/capabilities/analysis_output.cpp
        src/capabilities/handlers/general_properties_handler.cpp
        src/capabilities/handlers/scattering_handler.cpp
        src/capabilities/handlers/rdf_handler.cpp
        src/capabilities/handlers/topology_handler.cpp
        src/capabilities/trajectory_statistics.cpp
        src/capabilities/casino.cpp
        src/capabilities/scnp_parser.cpp
        src/capabilities/trajectoryanalysis.cpp
        src/capabilities/polymerbuild.cpp
        src/capabilities/tda_engine.cpp
        src/capabilities/hessian.cpp
        src/capabilities/qmdfffit.cpp
        src/core/imagewriter.cpp
)

add_library(curcuma_core  ${curcuma_core_SRC})

# Claude Generated (WP1): bake the source dir so DFT can locate shipped basis
# .dat files at runtime (resolveBasisFile falls back to this path).
target_compile_definitions(curcuma_core PRIVATE CURCUMA_SOURCE_DIR="${CMAKE_SOURCE_DIR}")

# Claude Generated (October 2025): Add feature flag compile definitions to curcuma_core target
# These are required for method_factory.cpp #ifdef checks to work properly
if(USE_GFNFF)
    target_compile_definitions(curcuma_core PRIVATE USE_GFNFF)
endif()

if(USE_XTB)
    target_compile_definitions(curcuma_core PRIVATE USE_XTB)
endif()

if(USE_TBLITE)
    target_compile_definitions(curcuma_core PRIVATE USE_TBLITE)
endif()

if(USE_ULYSSES)
    target_compile_definitions(curcuma_core PRIVATE USE_ULYSSES)
endif()

if(USE_D3)
    target_compile_definitions(curcuma_core PRIVATE USE_D3)
endif()

if(USE_D4)
    target_compile_definitions(curcuma_core PRIVATE USE_D4)
endif()

# Claude Generated (March 2026): BLAS/MKL compile definitions for native QM methods
# Enables EIGEN_USE_BLAS/EIGEN_USE_LAPACKE optimizations in curcuma_eigen_config.h
if(USE_BLAS)
    target_compile_definitions(curcuma_core PRIVATE USE_BLAS)
endif()

if(USE_MKL)
    target_compile_definitions(curcuma_core PRIVATE USE_MKL)
endif()

# Claude Generated (Aug 2026): see USE_PORTABLE_MATH option above / src/core/math_compat.h
if(USE_PORTABLE_MATH)
    target_compile_definitions(curcuma_core PRIVATE CURCUMA_PORTABLE_MATH)
    message(STATUS "erf()/acos()/exp()/log(): using vendored portable implementations (USE_PORTABLE_MATH=ON)")
endif()

add_library(curcuma_cap  ${curcuma_cap_SRC})

# Enable precompiled headers for faster compilation
if(USE_PCH)
    target_precompile_headers(curcuma_core PRIVATE src/pch.h)
    target_precompile_headers(curcuma_cap PRIVATE src/pch.h)

    message(STATUS "Precompiled headers enabled for curcuma_core")
    
endif()

# Claude Generated 2026 - km (Kuhn-Munkres/Hungarian assignment, c_code/hungarian.c)
# is dead code: nothing in the codebase includes its public interface.c::assign()
# outside c_code/ itself (RMSD reordering uses the header-only Eigen Munkres in
# rmsd/munkres.h instead). It also relies on C99 VLAs throughout (Boolean col_covered[m],
# a flexible array member, etc.), which MSVC's cl.exe has never supported. Skip it
# entirely on MSVC rather than porting a vendored library nothing calls.
if(NOT MSVC)
    set(km_SRC
        src/capabilities/c_code/hungarian.c
        src/capabilities/c_code/interface.c
    )
    add_library(km ${km_SRC})
    target_link_libraries(curcuma_core km)
endif()

if(USE_ULYSSES)
    add_library(ulysses_lib
        src/core/energy_calculators/qm_methods/interface/ulysses.cpp
    )
    target_compile_definitions(ulysses_lib PRIVATE USE_ULYSSES)
    if(USE_BLAS)
        target_link_libraries(ulysses_lib ${BLAS_LIBRARIES})
    endif()
    if(USE_MKL)
        target_include_directories(ulysses_lib PRIVATE ${MKLROOT}/include)
        target_link_libraries(ulysses_lib -m64 -Wl,--no-as-needed -L${MKLROOT}/lib -lmkl_intel_lp64 -lmkl_gnu_thread -lmkl_core)
    endif()

    add_executable(ulysses_helper
        src/helpers/ulysses_helper.cpp
    )
    target_link_libraries(ulysses_helper PUBLIC ulysses_lib curcuma_core)

    target_link_libraries(curcuma_core ulysses_lib)
endif()

add_executable(curcuma
        src/main.cpp
        src/openmp_wait.cpp   # GOMP_SPINCOUNT, see the file
)

# Enable precompiled headers for main executable
if(USE_PCH)
    target_precompile_headers(curcuma REUSE_FROM curcuma_cap)

endif()

if(C17)
    set_property(TARGET curcuma_core PROPERTY CXX_STANDARD 17)
    set_property(TARGET curcuma_cap PROPERTY CXX_STANDARD 17)
    set_property(TARGET curcuma PROPERTY CXX_STANDARD 17)
else()
    set_property(TARGET curcuma_core PROPERTY CXX_STANDARD 14)
    set_property(TARGET curcuma_cap PROPERTY CXX_STANDARD 14)
    set_property(TARGET curcuma PROPERTY CXX_STANDARD 14)
endif(C17)

set(target_dir "bin")
set_property(TARGET curcuma PROPERTY LINK_FLAGS_RELEASE -s)
set_property(TARGET curcuma PROPERTY LINK_FLAGS_RELWITHDEBINFO -s)

if(USE_XTB)
    FetchContent_MakeAvailable(xtb)

    if(NOT TARGET mctc-lib)
      set("mctc-lib-url" "https://github.com/grimme-lab/mctc-lib")
      message(STATUS "Retrieving mctc-lib from ${mctc-lib-url}")
      FetchContent_Declare(
        "mctc-lib"
        GIT_REPOSITORY "${mctc-lib-url}"
        GIT_TAG "HEAD"
      )
      FetchContent_MakeAvailable("mctc-lib")
    endif()
    include_directories(SYSTEM ${PROJECT_BINARY_DIR}/_deps/tblite-src/include/)

    if(HELPERS)
	add_executable(xtb_helper
        	src/helpers/xtb_helper.cpp
            )

    if(C17)
        set_property(TARGET xtb_helper PROPERTY CXX_STANDARD 17)
    else()
        set_property(TARGET xtb_helper PROPERTY CXX_STANDARD 14)
    endif(C17)

    target_link_libraries(xtb_helper lib-xtb-shared pthread dl)
    endif()
    set(curcuma_xtb_SRC
        src/core/energy_calculators/qm_methods/xtbinterface.cpp
    )
    add_library(curcuma_xtb  ${curcuma_xtb_SRC})

    # Claude Generated (October 2025): Add USE_XTB compile definition
    target_compile_definitions(curcuma_xtb PRIVATE USE_XTB)

    target_link_libraries(curcuma_xtb PUBLIC "mctc-lib" lib-xtb-shared gfortran)
    target_link_libraries(curcuma_core curcuma_xtb)

endif()

if(USE_TBLITE)

    if(NOT TARGET mctc-lib)
      set("mctc-lib-url" "https://github.com/grimme-lab/mctc-lib")
      message(STATUS "Retrieving mctc-lib from ${mctc-lib-url}")
      FetchContent_Declare(
        "mctc-lib"
        GIT_REPOSITORY "${mctc-lib-url}"
        GIT_TAG "HEAD"
      )
      FetchContent_MakeAvailable("mctc-lib")
    endif()
    if(NOT TARGET tblite-lib)
    FetchContent_MakeAvailable(tblite)
    include_directories(SYSTEM ${PROJECT_SOURCE_DIR}/external/tblite/include)
    elseif()
 #       include_directories(SYSTEM ${PROJECT_SOURCE_DIR}/external/tblite/include)
    endif()
    if(HELPERS)
    add_executable(tblite_helper
           src/helpers/tblite_helper.cpp
    )


    if(C17)
        set_property(TARGET tblite_helper PROPERTY CXX_STANDARD 17)
    else()
        set_property(TARGET tblite_helper PROPERTY CXX_STANDARD 14)
    endif(C17)
    target_link_libraries(tblite_helper PUBLIC tblite-lib gfortran pthread)
    endif()
    set(curcuma_tblite_SRC
        src/core/energy_calculators/qm_methods/tbliteinterface.cpp
    )
    add_library(curcuma_tblite  ${curcuma_tblite_SRC})

    # Claude Generated (October 2025): Add USE_TBLITE compile definition
    target_compile_definitions(curcuma_tblite PRIVATE USE_TBLITE)

    target_link_libraries(curcuma_tblite PUBLIC "mctc-lib" tblite-lib gfortran)
    target_link_libraries(curcuma_core curcuma_tblite)
endif()

if(USE_GFNFF)
    # External GFN-FF library integration
    if(NOT TARGET gfnff-lib)
        FetchContent_MakeAvailable(gfnff)
        include_directories(SYSTEM ${PROJECT_SOURCE_DIR}/external/gfnff/include)
    endif()
    
    if(HELPERS)
        add_executable(gfnff_helper
               src/helpers/gfnff_helper.cpp
        )

        target_compile_definitions(gfnff_helper PRIVATE USE_GFNFF)
        if(C17)
            set_property(TARGET gfnff_helper PROPERTY CXX_STANDARD 17)
        else()
            set_property(TARGET gfnff_helper PROPERTY CXX_STANDARD 14)
        endif(C17)
        target_link_libraries(gfnff_helper PUBLIC gfnff-lib gfortran pthread)
    endif()
    
    set(curcuma_gfnff_SRC
        src/core/energy_calculators/qm_methods/gfnffinterface.cpp
        src/core/energy_calculators/qm_methods/external_gfnff_method.cpp
    )
    add_library(curcuma_gfnff ${curcuma_gfnff_SRC})

    # Claude Generated (October 2025): Add USE_GFNFF compile definition (CRITICAL FIX)
    target_compile_definitions(curcuma_gfnff PRIVATE USE_GFNFF)

    target_link_libraries(curcuma_gfnff PUBLIC gfnff-lib gfortran)
    target_link_libraries(curcuma_core curcuma_gfnff)

    # Claude Generated (May 2026, ICX-build OpenMP fix): when the C++ side is built with
    # Intel ICX, libiomp5 is the active OpenMP runtime, but gfnff-lib (built via the
    # FetchContent gfortran path) pulls in libgomp transitively. Two OpenMP runtimes in
    # one process corrupt each other's heap (we hit double-free in __kmp_invoke_microtask
    # on polymer MD). libiomp5 ships GOMP_* compat symbols (263 vs 192 in libgomp), so it
    # is a runtime drop-in replacement. We can't drop libgomp from the link line because
    # gfnff-lib carries it as a direct DT_NEEDED entry. Solution: a small wrapper script
    # that LD_PRELOADs libiomp5 before exec — this forces all GOMP_* calls to resolve
    # against libiomp5 and the libgomp instance becomes inert.
    set(_curcuma_need_iomp5_wrapper FALSE)
    if(CMAKE_CXX_COMPILER_ID MATCHES "Intel")
        get_filename_component(_icx_bin_dir "${CMAKE_CXX_COMPILER}" DIRECTORY)
        get_filename_component(_icx_root_dir "${_icx_bin_dir}" DIRECTORY)
        find_library(_curcuma_iomp5
            NAMES iomp5
            HINTS "${_icx_root_dir}/lib" "${_icx_root_dir}/lib/intel64"
            NO_DEFAULT_PATH)
        if(_curcuma_iomp5)
            set(_curcuma_need_iomp5_wrapper TRUE)
        else()
            message(WARNING "ICX detected but libiomp5 not found near ${CMAKE_CXX_COMPILER}. "
                           "If you USE_GFNFF, polymer MD will crash with double-free in "
                           "__kmp_invoke_microtask.")
        endif()
    endif()
endif()

if(USE_D3)
    if(NOT TARGET s-dftd3)
        FetchContent_MakeAvailable(simple-dftd3)
    endif()
    if(HELPERS)
        add_executable(dftd3_helper
           src/helpers/dftd3_helper.cpp
    )
    target_link_libraries(dftd3_helper PUBLIC s-dftd3 gfortran pthread) 
    endif()
    set(curcuma_D3_SRC
           src/core/energy_calculators/qm_methods/dftd3interface.cpp
    )
    add_library(curcuma_D3  ${curcuma_D3_SRC})

    # Claude Generated (October 2025): Add USE_D3 compile definition
    target_compile_definitions(curcuma_D3 PRIVATE USE_D3)

    target_link_libraries(curcuma_D3 s-dftd3)
    target_link_libraries(curcuma_core curcuma_D3 gfortran pthread)
endif()

if(USE_D4)
    # Claude Generated (November 2025): Auto-discover LAPACK/BLAS for DFT-D4
    # First try to find system-installed libraries
    if(NOT DEFINED D4LIBS_DIR OR NOT DEFINED D4INCLUDE_DIR)
        find_package(LAPACK QUIET)
        find_package(BLAS QUIET)

        # Try to find LAPACKE C interface if available
        find_library(LAPACKE_LIBRARY lapacke
                     HINTS /usr/lib /usr/lib64 /usr/local/lib
                           ${LAPACK_ROOT}/lib ${BLAS_ROOT}/lib)

        if(LAPACK_FOUND AND BLAS_FOUND)
            set(LAPACKE_LIBRARIES "${LAPACKE_LIBRARY}" CACHE STRING "LAPACKE library")
            set(CBLAS_LIBRARIES "${BLAS_LIBRARIES}" CACHE STRING "CBLAS library")
            message(STATUS "DFT-D4: Found LAPACK/BLAS - ${LAPACK_LIBRARIES}")
            set(D4_AUTODISCOVERED TRUE)
        else()
            message(WARNING "DFT-D4: LAPACK/BLAS not found via find_package(). Will use manual D4LIBS_DIR/D4INCLUDE_DIR if set.")
        endif()
    else()
        message(STATUS "DFT-D4: Using manual library paths - D4LIBS_DIR=${D4LIBS_DIR}")
        include_directories(${D4INCLUDE_DIR})
        set(D4_AUTODISCOVERED FALSE)
    endif()

    FetchContent_MakeAvailable(cpp-d4)
    if(HELPERS)
    add_executable(dftd4_helper
        src/helpers/dftd4_helper.cpp
        )
    if(C17)
        set_property(TARGET dftd4_helper PROPERTY CXX_STANDARD 17)
    else()
        set_property(TARGET dftd4_helper PROPERTY CXX_STANDARD 14)
    endif(C17)
    if(DEFINED D4LIBS_DIR AND DEFINED D4INCLUDE_DIR)
    	link_directories(${LIBS_DIR})
        target_link_libraries(dftd4_helper PRIVATE libcpp_d4 cblas lapacke pthread)
    else()
    target_link_libraries(dftd4_helper PRIVATE libcpp_d4 ${LAPACKE_LIBRARIES}  ${CBLAS_LIBRARIES} pthread)
    endif(DEFINED D4LIBS_DIR AND DEFINED D4INCLUDE_DIR)
    endif()

    set(curcuma_d4_SRC
        src/core/energy_calculators/qm_methods/dftd4interface.cpp
    )
    add_library(curcuma_d4  ${curcuma_d4_SRC})

    # Claude Generated (October 2025): Add USE_D4 compile definition
    target_compile_definitions(curcuma_d4 PRIVATE USE_D4)

    if(DEFINED D4LIBS_DIR AND DEFINED D4INCLUDE_DIR)
	    target_link_libraries(curcuma_d4 PUBLIC libcpp_d4 cblas lapacke )
    else()
	    target_link_libraries(curcuma_d4 PUBLIC libcpp_d4 ${LAPACKE_LIBRARIES}  ${CBLAS_LIBRARIES} )
    endif(DEFINED D4LIBS_DIR AND DEFINED D4INCLUDE_DIR)
    target_link_libraries(curcuma_core curcuma_d4)
endif()

if(USE_Plumed)
    # Build plumed2 from source via autotools (FetchContent only fetches, does not add_subdirectory)
    FetchContent_GetProperties(plumed2)
    if(NOT plumed2_POPULATED)
        FetchContent_Populate(plumed2)
    endif()

    set(PLUMED2_SOURCE_DIR ${CMAKE_SOURCE_DIR}/external/plumed2)
    set(PLUMED2_LIB        ${PLUMED2_SOURCE_DIR}/src/lib/libplumed.so)

    include(ExternalProject)
    ExternalProject_Add(plumed2_build
        SOURCE_DIR        ${PLUMED2_SOURCE_DIR}
        BINARY_DIR        ${PLUMED2_SOURCE_DIR}
        CONFIGURE_COMMAND ${CMAKE_COMMAND} -E env "CXXFLAGS=-fpermissive -O3" ${PLUMED2_SOURCE_DIR}/configure --disable-python
        BUILD_COMMAND     make -C src/lib -j
        INSTALL_COMMAND   ""
        BUILD_BYPRODUCTS  ${PLUMED2_LIB}
    )

    add_custom_target(plumed2_patch_rpath
        COMMAND patchelf --set-rpath '$$ORIGIN' ${PLUMED2_LIB}
        DEPENDS plumed2_build
        COMMENT "Patching RPATH of libplumed.so"
    )

    add_library(plumed UNKNOWN IMPORTED GLOBAL)
    set_target_properties(plumed PROPERTIES
        IMPORTED_LOCATION             ${PLUMED2_LIB}
        INTERFACE_INCLUDE_DIRECTORIES ${PLUMED2_SOURCE_DIR}/src/wrapper
    )
    add_dependencies(plumed plumed2_build plumed2_patch_rpath)

    target_link_libraries(curcuma_core plumed)
    target_compile_definitions(curcuma_core PRIVATE USE_Plumed)

    message(STATUS "PLUMED2: external project configured, library expected at ${PLUMED2_LIB}")
endif()

# Claude Generated (March 2026): CUDA-accelerated GFN-FF (gfnff -gpu cuda)
# Requires: CUDA toolkit, compute capability >= 6.0 (Pascal / GTX 10xx)
# Build: cmake -DUSE_CUDA=ON && make -j4
if(USE_CUDA)
    find_package(CUDAToolkit REQUIRED)
    # Claude Generated (Sep 2026, multi-GPU): toolkit-aware default architecture list.
    #   Turing 7.5, Ampere 8.0 (A100) / 8.6 (RTX 30xx, RTX A4500), Ada 8.9,
    #   Hopper 9.0 (H100/H200, needs CUDA >= 11.8), Blackwell 10.0 (B200) / 12.0 (RTX 50xx,
    #   both need CUDA >= 12.8). CUDA 13 dropped Pascal 6.x and Volta 7.0.
    # Without a native entry a device falls back to PTX JIT (slow first start) or refuses the
    # kernels, i.e. a silent CPU fallback - the likely cause of "no GPU speedup" on H200.
    # Override for fast local builds, e.g. -DCMAKE_CUDA_ARCHITECTURES=86.
    if(CUDAToolkit_VERSION VERSION_GREATER_EQUAL 13.0)
        set(_curcuma_cuda_archs "75;80;86;89;90;100;120")
    elseif(CUDAToolkit_VERSION VERSION_GREATER_EQUAL 12.8)
        set(_curcuma_cuda_archs "60;70;75;80;86;89;90;100;120")
    elseif(CUDAToolkit_VERSION VERSION_GREATER_EQUAL 11.8)
        set(_curcuma_cuda_archs "60;70;75;80;86;89;90")
    else()
        set(_curcuma_cuda_archs "60;70;75;80;86")
    endif()
    # Must be decided BEFORE enable_language(CUDA): that call otherwise seeds the cache with
    # the compiler's own default and a later set(... CACHE) is ignored.
    if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES OR CMAKE_CUDA_ARCHITECTURES STREQUAL "")
        set(CMAKE_CUDA_ARCHITECTURES "${_curcuma_cuda_archs}" CACHE STRING "CUDA architectures")
    else()
        # Claude Generated (Sep 2026): a CACHE STRING is only ever written once - if this
        # build directory already has ANY value (from a prior -DCMAKE_CUDA_ARCHITECTURES=...,
        # an inherited env var, or a cluster module/toolchain file), the branch above never
        # runs again on any later `cmake`/`make` in the same directory, and the toolkit-aware
        # default (which already includes 90 for H100/H200) is silently skipped forever - the
        # likely cause of "no GPU speedup on H200" when the cached value predates that card.
        # This is not a curcuma bug, just CMake CACHE semantics; make it visible instead of
        # silent. Fix: wipe this build dir (or `cmake --fresh`) to let the default apply, or
        # pass an explicit -DCMAKE_CUDA_ARCHITECTURES=<your target, e.g. 90 for H200>.
        message(STATUS "CMAKE_CUDA_ARCHITECTURES already cached as '${CMAKE_CUDA_ARCHITECTURES}' "
                       "(NOT curcuma's toolkit-aware default '${_curcuma_cuda_archs}') - "
                       "if this build targets a different GPU, wipe this build directory "
                       "or pass -DCMAKE_CUDA_ARCHITECTURES explicitly.")
    endif()
    enable_language(CUDA)
    set(CMAKE_CUDA_STANDARD 17)
    message(STATUS "CUDA ${CUDAToolkit_VERSION}: building device code for architectures ${CMAKE_CUDA_ARCHITECTURES}")

    # CUDA source files - compiled as part of curcuma_core
    set(CUDA_SOURCES
        src/core/energy_calculators/ff_methods/cuda/gfnff_kernels.cu
        src/core/energy_calculators/ff_methods/cuda/ff_workspace_gpu.cu
        src/core/energy_calculators/ff_methods/cuda/eeq_solver_gpu.cu
        src/core/energy_calculators/ff_methods/cuda/ewald_gpu.cu
        src/core/energy_calculators/ff_methods/cuda/gpu_utils.cpp
        src/core/energy_calculators/ff_methods/cuda/eeq_matvec_host.cpp
        src/core/energy_calculators/qm_methods/gfnff_gpu_method.cpp
        # Claude Generated (2026-06): native xTB GPU kernels (compiled by nvcc).
        # The host-side wrapper (xtb_gpu_method.cpp) is added below as a normal source.
        src/core/energy_calculators/qm_methods/cuda/xtb_gpu_context.cu
        # Claude Generated (Dec 2026): localised orbitals, conjugate-gradient steps on the device
        src/core/energy_calculators/qm_methods/cuda/xtb_gpu_local.cu
        # Claude Generated (Oct 2026): native QM J/K on the device (Q-G1)
        src/core/energy_calculators/qm_methods/cuda/qm_gpu_jk.cu
        # Claude Generated (Oct 2026): native QM ERI tensor built on the device (Q-G2)
        src/core/energy_calculators/qm_methods/cuda/qm_gpu_eri.cu
        # Claude Generated (Oct 2026): native QM integral-direct J/K on the device (Q-G3);
        # own TU so it compiles in parallel with qm_gpu_eri.cu (shared qm_gpu_eri_kernels.cuh)
        src/core/energy_calculators/qm_methods/cuda/qm_gpu_direct.cu
        # Claude Generated (Oct 2026): thread-per-quartet kernels of the large classes (own TU, parallel compile)
        src/core/energy_calculators/qm_methods/cuda/qm_gpu_direct_md.cu
        # Claude Generated (Oct 2026, Q-G5): FP32 instances of those kernels (early SCF phase, -qm.gpu_eri_precision)
        src/core/energy_calculators/qm_methods/cuda/qm_gpu_direct_fp32.cu
        # Claude Generated (Dec 2026): Coulomb matrix without exchange (J engine)
        src/core/energy_calculators/qm_methods/cuda/qm_gpu_direct_j.cu
        # Claude Generated (Nov 2026, stage 6b): generic ERI kernel for the classes with f/g shells (Q-G2 and Q-G3)
        src/core/energy_calculators/qm_methods/cuda/qm_gpu_eri_generic.cu
        # Claude Generated (Oct 2026): native QM device-resident SCF loop (Q-G4), cuBLAS/cuSOLVER only
        src/core/energy_calculators/qm_methods/cuda/qm_gpu_scf.cu
        # Claude Generated (Oct 2026): native QM two-electron gradient on the device (Q-G7)
        src/core/energy_calculators/qm_methods/cuda/qm_gpu_grad.cu
        # Claude Generated (Oct 2026): 2e derivative contraction of the MP2 gradient (copy of the Q-G7 kernel)
        src/core/energy_calculators/qm_methods/cuda/qm_gpu_mp2_grad.cu
        # Claude Generated (Oct 2026): native QM one-electron gradient on the device (Q-G8)
        src/core/energy_calculators/qm_methods/cuda/qm_gpu_grad1e.cu
        # Claude Generated (Oct 2026, WP10): density-fitting (RI) contractions, cuBLAS only
        src/core/energy_calculators/qm_methods/cuda/qm_gpu_ri.cu
        # Claude Generated (Oct 2026): RI-JK metric solve B = L^-1 T (cublasDtrsm, streamed chunks)
        src/core/energy_calculators/qm_methods/cuda/qm_gpu_ri_fit.cu
        # Claude Generated (Oct 2026): resource-saving RI (streamed / FP32 tensor, batched exchange solve)
        src/core/energy_calculators/qm_methods/cuda/qm_gpu_ri_lowmem.cu
        # Claude Generated (Oct 2026): native QM canonical MP2 on the device (WP11), cuBLAS only
        src/core/energy_calculators/qm_methods/cuda/qm_gpu_mp2.cu
        # Claude Generated (Oct 2026): native QM RI-MP2 pair energies on the device, cuBLAS only
        src/core/energy_calculators/qm_methods/cuda/qm_gpu_rimp2.cu
        # Claude Generated (Oct 2026): 3-index part of the RI gradient on the device
        src/core/energy_calculators/qm_methods/cuda/qm_gpu_ri_grad.cu
        # Claude Generated (Oct 2026): Kohn-Sham exchange-correlation on the device (V_xc, E_xc, XC gradient)
        src/core/energy_calculators/qm_methods/cuda/qm_gpu_xc.cu
        # Claude Generated (Nov 2026): ECP matrix and ECP gradient on the device (kernels of qm_ecp_kernels.h)
        src/core/energy_calculators/qm_methods/cuda/qm_gpu_ecp.cu
        # Claude Generated (Dec 2026, QM_PERIODIC GPU): reciprocal-space part of the periodic native QM gradient
        src/core/energy_calculators/qm_methods/cuda/qm_gpu_pbc.cu
    )
    # Claude Generated (Jan 2027): fixed J/K kernels for the 54 classes with exactly one f shell (as on SYCL), seven translation
    # units of qm_gpu_direct_md_f.cu; compile time is the price, so opt-in; runtime switch CURCUMA_QM_GPU_DIRECT_MD_F=1 (default off).
    option(CURCUMA_CUDA_MD_F "Build the fixed CUDA J/K kernels for quartet classes with one f shell (slow to compile)" OFF)
    if(CURCUMA_CUDA_MD_F)
        foreach(_p RANGE 6)
            set(_w ${CMAKE_CURRENT_BINARY_DIR}/qm_gpu_direct_md_f_p${_p}.cu)
            file(WRITE ${_w}.tmp "#define QM_MD_PARTS 7\n#define QM_MD_PART ${_p}\n#include \"${CMAKE_CURRENT_SOURCE_DIR}/src/core/energy_calculators/qm_methods/cuda/qm_gpu_direct_md_f.cu\"\n")
            execute_process(COMMAND ${CMAKE_COMMAND} -E copy_if_different ${_w}.tmp ${_w})
            list(APPEND CUDA_SOURCES ${_w})
        endforeach()
        set_property(SOURCE ${CUDA_SOURCES} APPEND PROPERTY COMPILE_DEFINITIONS QM_MD_F=1)
    endif()
    set_property(SOURCE ${CUDA_SOURCES} PROPERTY LANGUAGE CUDA)
    set_property(SOURCE ${CUDA_SOURCES} PROPERTY CUDA_SEPARABLE_COMPILATION ON)

    # Claude Generated (Jul 2026): CUDA is a RUNTIME-LOADED PLUGIN, not baked into
    # curcuma_core. cuBLAS/cuSOLVER run ~40 ms of DT_INIT (kernel dispatch tables) at load
    # time; linking them into the main binary taxed EVERY CPU-only run's startup (~50 ms
    # vs gxtb's ~1 ms). curcuma_core stays CUDA-symbol-free (it drives the GPU only
    # through the CUDA-free GpuScfBackend seam) and dlopen's libcurcuma_cuda.so on demand
    # via gpu_plugin.cpp. Sep 2026: the core no longer carries USE_CUDA at all - the
    # method factory probes the plugin at runtime, so the CPU objects are byte-identical
    # whether or not any GPU plugin is built. USE_CUDA is defined for the plugin only.

    # The loadable GPU plugin: a shared library holding all CUDA device/host code plus the
    # concrete GPU ComputationalMethods. It links the CUDA runtime; its undefined core
    # symbols (XTB, ComputationalMethod, CurcumaLogger, ...) resolve against the curcuma
    # executable at dlopen time (the executable is built -rdynamic, CMAKE_CXX_FLAGS above).
    add_library(curcuma_cuda SHARED
        ${CUDA_SOURCES}
        src/core/energy_calculators/qm_methods/xtb_gpu_method.cpp
        src/core/energy_calculators/qm_methods/cuda/gpu_plugin_entry_cuda.cpp
        # Delta-ML: descriptor, kernel, forces and the fit's design block on the device
        src/core/ml/cuda/ml_model_cuda.cu)
    target_include_directories(curcuma_cuda PRIVATE ${PROJECT_SOURCE_DIR})
    target_link_libraries(curcuma_cuda PRIVATE CUDA::cudart CUDA::cusolver CUDA::cublas CUDA::cufft)
    target_sources(curcuma_cuda PRIVATE
        src/core/energy_calculators/qm_methods/cuda/xtb_distributed_eigensolver_loader.cpp)

    # Claude Generated (Sep 2026, multi-GPU step 3): optional multi-GPU eigensolvers for the
    # resident GFN1/GFN2 SCF (-gpu_eigensolver_devices). Both are optional; the plugin builds
    # and runs single-GPU without them.
    #   cuSOLVERMp + NCCL (default backend): not part of the CUDA toolkit. Point
    #     CUSOLVERMP_ROOT / CUBLASMP_ROOT at the pip wheels nvidia-cusolvermp-cu13 /
    #     nvidia-cublasmp-cu13 (.../site-packages/nvidia/cu13, .../nvidia/cublasmp/cu13) or at
    #     an NVIDIA HPC SDK math_libs directory; NCCL from the system or NCCL_ROOT.
    #   cusolverMg (fallback): ships with the CUDA toolkit, deprecated since CUDA 13.
    option(CURCUMA_MULTI_GPU_EIGENSOLVER "Link cuSOLVERMp/NCCL and cusolverMg when found" ON)
    # Claude Generated (Sep 2026): turn "not found" from a STATUS line into a configure error.
    # Use it on any machine where the distributed eigensolve is the point of the build.
    # Default OFF: the libraries stay OPTIONAL and a machine without them builds and runs
    # (single GPU, batch over GPUs, distributed density - only the split eigensolve is lost).
    option(CURCUMA_REQUIRE_MULTI_GPU_EIGENSOLVER
           "Fail the configure when cuSOLVERMp/cuBLASMp/NCCL are not found (default OFF: optional)" OFF)
    if(CURCUMA_MULTI_GPU_EIGENSOLVER)
        # Separate library, dlopen'ed by libcurcuma_cuda.so on first use: a run host without
        # cuSOLVERMp/NCCL keeps the single-GPU plugin working.
        add_library(curcuma_cuda_mgpu SHARED
            src/core/energy_calculators/qm_methods/cuda/xtb_distributed_eigensolver.cpp)
        target_include_directories(curcuma_cuda_mgpu PRIVATE ${PROJECT_SOURCE_DIR})
        target_link_libraries(curcuma_cuda_mgpu PRIVATE CUDA::cudart CUDA::cublas)
        target_compile_definitions(curcuma_cuda_mgpu PRIVATE USE_CUDA)
        set_target_properties(curcuma_cuda_mgpu PROPERTIES
            POSITION_INDEPENDENT_CODE ON
            LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}")
        add_dependencies(curcuma curcuma_cuda_mgpu)
        find_library(CURCUMA_CUSOLVERMG_LIB NAMES cusolverMg HINTS ${CUDAToolkit_LIBRARY_DIR})
        if(CURCUMA_CUSOLVERMG_LIB)
            target_link_libraries(curcuma_cuda_mgpu PRIVATE ${CURCUMA_CUSOLVERMG_LIB})
            target_compile_definitions(curcuma_cuda_mgpu PRIVATE CURCUMA_HAVE_CUSOLVERMG)
            message(STATUS "Multi-GPU eigensolver: cusolverMg ${CURCUMA_CUSOLVERMG_LIB}")
        endif()
        find_path(CURCUMA_CUSOLVERMP_INCLUDE cusolverMp.h
            HINTS $ENV{CUSOLVERMP_ROOT} ${CUSOLVERMP_ROOT} PATH_SUFFIXES include)
        find_library(CURCUMA_CUSOLVERMP_LIB NAMES cusolverMp libcusolverMp.so.0
            HINTS $ENV{CUSOLVERMP_ROOT} ${CUSOLVERMP_ROOT} PATH_SUFFIXES lib lib64)
        find_library(CURCUMA_CUBLASMP_LIB NAMES cublasmp libcublasmp.so.0
            HINTS $ENV{CUBLASMP_ROOT} ${CUBLASMP_ROOT} PATH_SUFFIXES lib lib64)
        find_path(CURCUMA_CUBLASMP_INCLUDE cublasmp.h
            HINTS $ENV{CUBLASMP_ROOT} ${CUBLASMP_ROOT} PATH_SUFFIXES include)
        find_path(CURCUMA_NCCL_INCLUDE nccl.h HINTS $ENV{NCCL_ROOT} ${NCCL_ROOT} PATH_SUFFIXES include)
        find_library(CURCUMA_NCCL_LIB NAMES nccl HINTS $ENV{NCCL_ROOT} ${NCCL_ROOT} PATH_SUFFIXES lib lib64)
        if(CURCUMA_CUSOLVERMP_INCLUDE AND CURCUMA_CUSOLVERMP_LIB AND CURCUMA_CUBLASMP_LIB
           AND CURCUMA_CUBLASMP_INCLUDE AND CURCUMA_NCCL_INCLUDE AND CURCUMA_NCCL_LIB)
            target_include_directories(curcuma_cuda_mgpu PRIVATE ${CURCUMA_CUSOLVERMP_INCLUDE} ${CURCUMA_CUBLASMP_INCLUDE} ${CURCUMA_NCCL_INCLUDE})
            target_link_libraries(curcuma_cuda_mgpu PRIVATE ${CURCUMA_CUSOLVERMP_LIB} ${CURCUMA_CUBLASMP_LIB} ${CURCUMA_NCCL_LIB})
            target_compile_definitions(curcuma_cuda_mgpu PRIVATE CURCUMA_HAVE_CUSOLVERMP)
            get_filename_component(_mp_dir ${CURCUMA_CUSOLVERMP_LIB} DIRECTORY)
            get_filename_component(_bmp_dir ${CURCUMA_CUBLASMP_LIB} DIRECTORY)
            # The wheels are not on the loader path; bake their directories into the library.
            set_property(TARGET curcuma_cuda_mgpu APPEND PROPERTY BUILD_RPATH "${_mp_dir};${_bmp_dir}")
            set_property(TARGET curcuma_cuda_mgpu APPEND PROPERTY INSTALL_RPATH "${_mp_dir};${_bmp_dir}")
            message(STATUS "Multi-GPU eigensolver: cuSOLVERMp ${CURCUMA_CUSOLVERMP_LIB}, NCCL ${CURCUMA_NCCL_LIB}")
            set(CURCUMA_MGPU_BACKEND "cuSOLVERMp + NCCL")
        else()
            # Claude Generated (Sep 2026): say WHICH piece is missing, and offer to fail here.
            # A single STATUS line in a long configure log is how a cluster build ends up
            # silently Mg-only - and cusolverMg measured 15x slower than one GPU on
            # polymer_2x (docs/GPU_TUNING.md), i.e. that build looks like "multi-GPU does
            # not help" while nothing multi-GPU ever ran.
            set(_mgpu_missing "")
            foreach(_v CURCUMA_CUSOLVERMP_INCLUDE CURCUMA_CUSOLVERMP_LIB
                       CURCUMA_CUBLASMP_INCLUDE CURCUMA_CUBLASMP_LIB
                       CURCUMA_NCCL_INCLUDE CURCUMA_NCCL_LIB)
                if(NOT ${_v})
                    string(APPEND _mgpu_missing "\n     missing: ${_v}")
                endif()
            endforeach()
            set(CURCUMA_MGPU_BACKEND "cusolverMg only (FALLBACK)")
            if(CURCUMA_REQUIRE_MULTI_GPU_EIGENSOLVER)
                message(FATAL_ERROR
                    "CURCUMA_REQUIRE_MULTI_GPU_EIGENSOLVER=ON, but the distributed eigensolver "
                    "cannot be built:${_mgpu_missing}\n"
                    "   Set CUSOLVERMP_ROOT, CUBLASMP_ROOT and NCCL_ROOT (pip wheels "
                    "nvidia-cusolvermp-cuXX / nvidia-cublasmp-cuXX / nvidia-nccl-cuXX, or an "
                    "NVIDIA HPC SDK math_libs/comm_libs directory), or configure with "
                    "-DCURCUMA_REQUIRE_MULTI_GPU_EIGENSOLVER=OFF to accept the cusolverMg "
                    "fallback (measured 15x SLOWER than a single GPU on polymer_2x).")
            endif()
            message(STATUS "Multi-GPU eigensolver: cuSOLVERMp/cuBLASMp/NCCL not found - OPTIONAL, the build continues.${_mgpu_missing}")
            message(STATUS "   Unaffected without them: every single-GPU run, the batch spread over "
                           "several GPUs (-gpu_devices), and the distributed density "
                           "(-gpu_density_devices). Only ONE molecule's eigensolve cannot be split.")
            if(CURCUMA_CUSOLVERMG_LIB)
                message(STATUS "   This build falls back to cusolverMg for that one case; it works "
                               "and stays exact, but measured 15x slower than a single GPU on "
                               "polymer_2x, so prefer -gpu_eigensolver_devices none there.")
            endif()
            message(STATUS "   To enable: pip install nvidia-cusolvermp-cu13 nvidia-cublasmp-cu13 "
                           "nvidia-nccl-cu13, then -DCUSOLVERMP_ROOT=<site-packages>/nvidia/cu13 "
                           "-DCUBLASMP_ROOT=<site-packages>/nvidia/cublasmp/cu13 -DNCCL_ROOT=<prefix>; "
                           "or point them at an NVIDIA HPC SDK math_libs/comm_libs directory.")
            message(STATUS "   To make this a configure error instead: "
                           "-DCURCUMA_REQUIRE_MULTI_GPU_EIGENSOLVER=ON")
        endif()
        # One summary block, after the individual lines, so the outcome is visible at the end
        # of a long configure and can be grepped: `cmake .. | grep "multi-GPU eigensolver"`.
        if(CURCUMA_MGPU_BACKEND STREQUAL "cuSOLVERMp + NCCL")
            if(CURCUMA_CUSOLVERMG_LIB)
                set(_mgpu_summary "cuSOLVERMp + NCCL (cusolverMg also linked as fallback)")
            else()
                set(_mgpu_summary "cuSOLVERMp + NCCL")
            endif()
        elseif(CURCUMA_CUSOLVERMG_LIB)
            set(_mgpu_summary "cusolverMg only - optional cuSOLVERMp missing, see above")
        else()
            set(_mgpu_summary "none - one molecule stays on one GPU (everything else works)")
        endif()
        message(STATUS "=== curcuma multi-GPU eigensolver: ${_mgpu_summary} ===")
    endif()
    # Match curcuma_core's compile definitions EXACTLY so every shared class (XTB, ...) has
    # an identical ABI on both sides of the dlopen boundary. Generator expression captures
    # the final set (incl. USE_GFNFF/USE_MKL/USE_D4/... set elsewhere in this file).
    target_compile_definitions(curcuma_cuda PRIVATE USE_CUDA
        $<TARGET_PROPERTY:curcuma_core,COMPILE_DEFINITIONS>)
    set_target_properties(curcuma_cuda PROPERTIES
        CUDA_ARCHITECTURES "${CMAKE_CUDA_ARCHITECTURES}"
        CUDA_RESOLVE_DEVICE_SYMBOLS ON
        POSITION_INDEPENDENT_CODE ON
        # co-locate the .so with the curcuma executable so gpu_plugin (which looks next to
        # /proc/self/exe) finds it without LD_LIBRARY_PATH.
        LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}")
    # Build the plugin whenever the executable is built.
    add_dependencies(curcuma curcuma_cuda)

    message(STATUS "CUDA enabled: gfn1/gfn2/gfnff -gpu cuda via loadable libcurcuma_cuda.so")
    message(STATUS "CUDA architectures: ${CMAKE_CUDA_ARCHITECTURES}")
endif()

# Claude Generated (June 2026): ROCm/HIP backend (gfnff/gfn1/gfn2 -gpu rocm).
# Build: cmake -DUSE_ROCM=ON -DCMAKE_PREFIX_PATH=/opt/rocm && make -j4
# (USE_ROCM is the single switch - it builds both the native-xTB and GFN-FF GPU paths
#  into ONE plugin, libcurcuma_rocm.so, mirroring CUDA. ROCM_GPU_ARCH is auto-detected
#  from rocminfo; override only if wrong, or give a list for a build without a GPU.)
# The two HIP TUs (xTB context: device handshake + rocSOLVER eigensolver + resident-SCF
# __global__ kernels; GFN-FF: single-TU port of the CUDA kernels) are compiled by hipcc
# into plain relocatable objects via custom commands, then linked into the plugin as
# EXTERNAL_OBJECTs with g++. This builds the device kernels while keeping the HIP-only
# --offload-arch / --hip-link flags off the GNU link (which otherwise flips the link to
# ld.lld and drops the GNU OpenMP runtime libgomp). Only the plugin links libamdhip64 +
# rocSOLVER + rocBLAS; no enable_language(HIP) / CMake HIP machinery is used.
# Sep 2026: converted from `target_sources(curcuma_core ...)` to a dlopen plugin - the
# core and the executable are HIP-free (see the GPU-plugin note near the USE_* options).
if(USE_ROCM)
    find_library(ROCM_HIP_RT amdhip64 REQUIRED PATHS /opt/rocm/lib /opt/rocm/lib64)
    # rocSOLVER/rocBLAS are MANDATORY: eeq_solver_hip.hiph calls rocblas_create_handle /
    # rocsolver_dpotrf unconditionally and the xTB eigensolver is rocSOLVER dsygvd.
    # Search /usr too so a distro that installs ROCm under /usr links without
    # -DCMAKE_PREFIX_PATH=/opt/rocm.
    find_library(ROCM_ROCSOLVER rocsolver REQUIRED PATHS /opt/rocm/lib /opt/rocm/lib64 /usr/lib /usr/lib64)
    find_library(ROCM_ROCBLAS   rocblas   REQUIRED PATHS /opt/rocm/lib /opt/rocm/lib64 /usr/lib /usr/lib64)
    find_program(HIPCC_EXECUTABLE hipcc REQUIRED PATHS /opt/rocm/bin)
    # Claude Generated (Dec 1, 2026): hipBLASLt is optional. With its header found the xTB context is compiled with
    # HAVE_HIPBLASLT (int8 GEMMs of the FP64 GEMM emulation, -xtb.rocm_ozaki_slices, rocm/xtb_hip_ozaki.hiph). Since Dec 3, 2026
    # the library is loaded by dlopen at the first use (no DT_NEEDED): without libhipblaslt at run time the emulation is
    # refused and the plugin loads as before. Only the header is needed to build.
    option(CURCUMA_ROCM_HIPBLASLT "Build the ROCm FP64 GEMM emulation when the hipBLASLt header is installed" ON)
    set(ROCM_HIPBLASLT_FOUND FALSE)
    if(CURCUMA_ROCM_HIPBLASLT)
        find_path(ROCM_HIPBLASLT_INCLUDE hipblaslt/hipblaslt.h PATHS /opt/rocm/include /usr/include)
        if(ROCM_HIPBLASLT_INCLUDE)
            set(ROCM_HIPBLASLT_FOUND TRUE)
            message(STATUS "ROCm: hipBLASLt header found (${ROCM_HIPBLASLT_INCLUDE}), FP64 GEMM emulation built, library loaded at run time")
        else()
            message(STATUS "ROCm: hipBLASLt header not found, FP64 GEMM emulation not built")
        endif()
    endif()

    # Auto-detect the HIP offload arch from rocminfo so the compiled code object
    # matches the installed GPU. A wrong arch (--offload-arch=gfx1150 on a gfx1101
    # RX 7800 XT, etc.) builds fine but the runtime cannot load the kernel and aborts
    # in hip::StatCO::getStatFunc ("Assertion `err == hipSuccess' failed"). Override
    # explicitly with -DROCM_GPU_ARCH=gfxXXXX if auto-detection picks the wrong device
    # (e.g. multi-GPU). Falls back to gfx1150 only if rocminfo is unavailable.
    if(NOT DEFINED ROCM_GPU_ARCH)
        set(_curcuma_gfx "")
        find_program(ROCMINFO_EXECUTABLE rocminfo PATHS /opt/rocm/bin)
        if(ROCMINFO_EXECUTABLE)
            execute_process(
                COMMAND ${ROCMINFO_EXECUTABLE}
                OUTPUT_VARIABLE _rocminfo_out
                RESULT_VARIABLE _rocminfo_rc
                OUTPUT_STRIP_TRAILING_WHITESPACE)
            if(_rocminfo_rc EQUAL 0)
                string(REGEX MATCH "Name:[ \t]+gfx[0-9a-zA-Z]+" _m "${_rocminfo_out}")
                if(_m)
                    string(REGEX REPLACE "Name:[ \t]+" "" _curcuma_gfx "${_m}")
                endif()
            endif()
        endif()
        if(_curcuma_gfx)
            set(ROCM_GPU_ARCH "${_curcuma_gfx}" CACHE STRING "HIP offload arch (auto-detected from rocminfo; override with -DROCM_GPU_ARCH=gfxXXXX)")
            message(STATUS "ROCm: auto-detected GPU offload arch ${ROCM_GPU_ARCH}")
        else()
            message(FATAL_ERROR
                "ROCm: could not auto-detect the GPU offload arch (rocminfo unavailable or "
                "reported no gfx device). Set it explicitly, e.g. "
                "-DROCM_GPU_ARCH=gfx1101 (RX 7800 XT) or -DROCM_GPU_ARCH=gfx1150 (Radeon 890M). "
                "A wrong arch compiles fine but the runtime aborts in hip::StatCO::getStatFunc.")
        endif()
    endif()


    # ROCM_GPU_ARCH may be a list (-DROCM_GPU_ARCH="gfx1100;gfx1150;gfx1200"): one code
    # object per entry in the same binary, the runtime picks the one matching the card.
    # The plugin checks the visible devices against this list at load time and falls back
    # to the CPU when none matches (gpu_plugin_entry_rocm.cpp). Only RDNA (gfx10/11/12) was
    # run; the kernels assume wave32, so other families are refused.
    set(_rocm_offload_flags ${ROCM_GPU_ARCH})
    foreach(_a IN LISTS ROCM_GPU_ARCH)
        if(NOT _a MATCHES "^gfx1[012][0-9a-f][0-9a-f]?$")
            message(FATAL_ERROR "ROCm: '${_a}' is not an RDNA architecture (gfx10xx/gfx11xx/gfx12xx). "
                "The kernels assume wave32 and were only run on gfx1150 and gfx1200.")
        endif()
    endforeach()
    list(TRANSFORM _rocm_offload_flags PREPEND "--offload-arch=")
    string(REPLACE ";" "," _rocm_built_archs "${ROCM_GPU_ARCH}")

    # hipcc compile defines shared by both device TUs. Match the g++ build's Eigen
    # alignment (CURCUMA_EIGEN_ALIGN, set with the march/AVX switch above) so Eigen
    # objects crossing the hipcc TU <-> g++ boundary share one ABI. FMT_HEADER_ONLY:
    # the plugin's g++ sources get it through the mirrored curcuma_core definitions
    # (fmt::fmt-header-only INTERFACE define), but a custom command inherits nothing,
    # so it is spelled out here - otherwise the device TU references the non-inline
    # fmt::vprint and the link fails.
    set(_hipcc_defs -DUSE_ROCM -D__HIP_PLATFORM_AMD__ -DHAVE_ROCSOLVER -DHAVE_ROCBLAS -DFMT_HEADER_ONLY)
    if(NOT CURCUMA_EIGEN_ALIGN EQUAL 0)
        list(APPEND _hipcc_defs -DEIGEN_MAX_ALIGN_BYTES=${CURCUMA_EIGEN_ALIGN})
    endif()
    # USE_D3/USE_D4 are NOT passed - the GFN-FF .hip pulls them from this build's
    # generated global_config.h (-I${PROJECT_BINARY_DIR}), so the device TU and the
    # core never disagree on the dispersion backend. GFN-FF uses its own D4
    # (dispersion/), so configure with -DUSE_D4=ON -DUSE_D3=OFF.
    set(_hipcc_incs
        -I${CMAKE_SOURCE_DIR} -I${PROJECT_SOURCE_DIR} -I${PROJECT_BINARY_DIR}
        -I${PROJECT_SOURCE_DIR}/external
        -I${PROJECT_SOURCE_DIR}/external/fmt/include
        -I${PROJECT_SOURCE_DIR}/external/eigen-3.4.0
        -I${PROJECT_SOURCE_DIR}/external/cpp-d4/include
        -I${PROJECT_SOURCE_DIR}/external/LBFGSpp/include
        -I${PROJECT_SOURCE_DIR}/external/ripser
        -I/opt/rocm/include)

    # ---- native xTB device TU: hipcc -c xtb_hip_context.hip -> .o ----------------
    set(_hip_ctx_src ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/qm_methods/rocm/xtb_hip_context.hip)
    # Claude Generated (Sep 2026): add_custom_command does no implicit header scanning
    # (unlike normal target_sources compilation), so every header this .hip transitively
    # #includes must be listed explicitly in DEPENDS or an edit to one silently leaves a
    # stale .hip.o linked into libcurcuma_rocm.so — an ABI mismatch against the freshly
    # recompiled g++ host objects (struct layout drift, e.g. GFNFFParameterSet growing a
    # field, corrupts memory at runtime instead of failing to build). `rm
    # release/*.hip.o` forces a rebuild if a header is missing from either list below.
    set(_hip_ctx_hdrs
        ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/qm_methods/rocm/xtb_hip_context.h
        ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/qm_methods/rocm/xtb_hip_integrals.hiph
        ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/qm_methods/rocm/xtb_hip_periodic_kernels.hiph
        ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/qm_methods/rocm/xtb_hip_periodic_host.hiph
        ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/qm_methods/rocm/xtb_hip_sparse.hiph
        ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/qm_methods/rocm/xtb_hip_sparse_impl.hiph
        ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/qm_methods/rocm/xtb_hip_hostloop.hiph
        ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/qm_methods/rocm/xtb_hip_hostloop_impl.hiph
        ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/qm_methods/rocm/xtb_hip_ozaki.hiph
        ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/qm_methods/rocm/xtb_hip_ozaki_impl.hiph
        ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/qm_methods/rocm/rocm_solver_guard.h
        ${PROJECT_SOURCE_DIR}/src/core/curcuma_logger.h
        ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/qm_methods/parameters/xtb_params_extra.hpp)
    set(_hip_ctx_obj ${CMAKE_CURRENT_BINARY_DIR}/xtb_hip_context.hip.o)
    set(_hip_ctx_defs ${_hipcc_defs})
    if(ROCM_HIPBLASLT_FOUND)
        list(APPEND _hip_ctx_defs -DHAVE_HIPBLASLT)
    endif()
    add_custom_command(
        OUTPUT  ${_hip_ctx_obj}
        COMMAND ${HIPCC_EXECUTABLE} -c -fPIC -O2 -std=c++17 ${_rocm_offload_flags}
                ${_hip_ctx_defs} ${_hipcc_incs}
                ${_hip_ctx_src} -o ${_hip_ctx_obj}
        DEPENDS ${_hip_ctx_src} ${_hip_ctx_hdrs}
        COMMENT "Compiling HIP xTB context with hipcc (arch ${ROCM_GPU_ARCH})"
        VERBATIM)
    add_custom_target(curcuma_hip_ctx DEPENDS ${_hip_ctx_obj})
    set_source_files_properties(${_hip_ctx_obj} PROPERTIES EXTERNAL_OBJECT TRUE GENERATED TRUE)

    # ---- GFN-FF device TU: hipcc -c gfnff_rocm.hip -> .o ---------------------------
    # Single-TU HIP port of cuda/{gfnff_kernels,ff_workspace_gpu,eeq_solver_gpu,gpu_utils}.
    # See the DEPENDS comment above the xTB context command — same hazard, same fix.
    set(_hip_ff_src ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/ff_methods/rocm/gfnff_rocm.hip)
    set(_hip_ff_hdrs
        ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/ff_methods/rocm/ff_workspace_hip.h
        ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/ff_methods/rocm/eeq_solver_hip.h
        ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/ff_methods/rocm/eeq_solver_hip.hiph
        ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/ff_methods/rocm/gfnff_soa_hip.h
        ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/ff_methods/rocm/gfnff_kernels_hip.h
        ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/ff_methods/rocm/gpu_utils_hip.h
        ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/qm_methods/rocm/rocm_solver_guard.h
        ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/ff_methods/gfnff_parameters.h
        ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/ff_methods/ff_terms.h
        ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/ff_methods/gfnff_par.h
        ${PROJECT_SOURCE_DIR}/src/core/curcuma_logger.h)
    set(_hip_ff_obj ${CMAKE_CURRENT_BINARY_DIR}/gfnff_rocm.hip.o)
    add_custom_command(
        OUTPUT  ${_hip_ff_obj}
        COMMAND ${HIPCC_EXECUTABLE} -c -fPIC -O2 -std=c++17 ${_rocm_offload_flags}
                ${_hipcc_defs} ${_hipcc_incs}
                ${_hip_ff_src} -o ${_hip_ff_obj}
        DEPENDS ${_hip_ff_src} ${_hip_ff_hdrs}
        COMMENT "Compiling HIP GFN-FF kernels with hipcc (arch ${ROCM_GPU_ARCH})"
        VERBATIM)
    add_custom_target(curcuma_hip_gfnff DEPENDS ${_hip_ff_obj})
    set_source_files_properties(${_hip_ff_obj} PROPERTIES EXTERNAL_OBJECT TRUE GENERATED TRUE)

    # ---- native QM engine device TUs: hipcc -c qm_methods/rocm/qm_hip_*.hip -> .o ----------
    # Claude Generated (Nov 2026, QM ROCm WP0, docs/QM_ROCM_WP.md): HIP mirrors of cuda/qm_gpu_*.cu,
    # one custom command per source, same flags as the two TUs above. QM_HIP_HEADERS lists every
    # header these TUs include (no implicit header scanning, see the DEPENDS comment above); each
    # package appends its sources and headers. qm_hip_smoke.hip only compiles the common header and
    # exports curcuma_rocm_qm_probe.
    set(_qm_hip_dir ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/qm_methods/rocm)
    set(QM_HIP_SOURCES
        ${_qm_hip_dir}/qm_hip_smoke.hip
        ${_qm_hip_dir}/qm_hip_jk.hip
        ${_qm_hip_dir}/qm_hip_eri.hip
        ${_qm_hip_dir}/qm_hip_eri_generic.hip
        ${_qm_hip_dir}/qm_hip_direct.hip
        ${_qm_hip_dir}/qm_hip_direct_md.hip
        ${_qm_hip_dir}/qm_hip_direct_fp32.hip
        # one-f classes of the direct J/K in nine parts (Claude Generated, Dec 31 2026; CURCUMA_QM_GPU_DIRECT_MD_F=1)
        ${_qm_hip_dir}/qm_hip_direct_md_f0.hip ${_qm_hip_dir}/qm_hip_direct_md_f1.hip ${_qm_hip_dir}/qm_hip_direct_md_f2.hip
        ${_qm_hip_dir}/qm_hip_direct_md_f3.hip ${_qm_hip_dir}/qm_hip_direct_md_f4.hip ${_qm_hip_dir}/qm_hip_direct_md_f5.hip
        ${_qm_hip_dir}/qm_hip_direct_md_f6.hip ${_qm_hip_dir}/qm_hip_direct_md_f7.hip ${_qm_hip_dir}/qm_hip_direct_md_f8.hip
        ${_qm_hip_dir}/qm_hip_scf.hip
        ${_qm_hip_dir}/qm_hip_grad.hip
        ${_qm_hip_dir}/qm_hip_grad1e.hip
        ${_qm_hip_dir}/qm_hip_xc.hip
        ${_qm_hip_dir}/qm_hip_ri.hip
        ${_qm_hip_dir}/qm_hip_ri_fit.hip
        ${_qm_hip_dir}/qm_hip_ri_lowmem.hip
        ${_qm_hip_dir}/qm_hip_ri_grad.hip
        ${_qm_hip_dir}/qm_hip_mp2.hip
        ${_qm_hip_dir}/qm_hip_rimp2.hip
        ${_qm_hip_dir}/qm_hip_mp2_grad.hip
        ${_qm_hip_dir}/qm_hip_ecp.hip
        ${_qm_hip_dir}/xtb_hip_local.hip)   # large_system_mode local, correction steps (Claude Generated, Jan 2027)
    set(QM_HIP_HEADERS
        ${_qm_hip_dir}/qm_hip_common.hiph
        ${_qm_hip_dir}/qm_hip_jk.hiph
        ${_qm_hip_dir}/qm_hip_eri_kernels.hiph
        ${_qm_hip_dir}/../qm_gpu_backend.h
        ${_qm_hip_dir}/qm_hip_eri_generic.hiph
        ${_qm_hip_dir}/qm_hip_direct_md.hiph
        ${_qm_hip_dir}/qm_hip_direct_md_impl.hiph
        ${_qm_hip_dir}/../qm_gpu_scf_backend.h
        ${_qm_hip_dir}/../qm_gpu_xc_backend.h
        ${_qm_hip_dir}/../qm_gpu_grad_backend.h
        ${_qm_hip_dir}/../qm_gpu_grad1e_backend.h
        ${_qm_hip_dir}/../qm_xc_kernels.h
        ${_qm_hip_dir}/../qm_xc_spin_kernels.h
        ${_qm_hip_dir}/../qm_xc_fxc_kernels.h
        ${_qm_hip_dir}/../qm_gpu_ri_backend.h
        ${_qm_hip_dir}/../qm_gpu_ri_lowmem_backend.h
        ${_qm_hip_dir}/../qm_gpu_ri_grad_backend.h
        ${_qm_hip_dir}/../qm_gpu_mp2_backend.h
        ${_qm_hip_dir}/../qm_gpu_rimp2_backend.h
        ${_qm_hip_dir}/../qm_gpu_mp2_grad_backend.h
        ${_qm_hip_dir}/../qm_ecp_kernels.h
        ${_qm_hip_dir}/../qm_gpu_ecp_backend.h
        ${_qm_hip_dir}/../xtb_local_device.h)
    set(_qm_hip_objs "")
    foreach(_qm_src IN LISTS QM_HIP_SOURCES)
        get_filename_component(_qm_name ${_qm_src} NAME)
        set(_qm_obj ${CMAKE_CURRENT_BINARY_DIR}/${_qm_name}.o)
        add_custom_command(
            OUTPUT  ${_qm_obj}
            COMMAND ${HIPCC_EXECUTABLE} -c -fPIC -O2 -std=c++17 ${_rocm_offload_flags}
                    ${_hipcc_defs} ${_hipcc_incs}
                    ${_qm_src} -o ${_qm_obj}
            DEPENDS ${_qm_src} ${QM_HIP_HEADERS}
            COMMENT "Compiling HIP QM ${_qm_name} with hipcc (arch ${ROCM_GPU_ARCH})"
            VERBATIM)
        set_source_files_properties(${_qm_obj} PROPERTIES EXTERNAL_OBJECT TRUE GENERATED TRUE)
        list(APPEND _qm_hip_objs ${_qm_obj})
    endforeach()
    add_custom_target(curcuma_hip_qm DEPENDS ${_qm_hip_objs})


    # ---- GFN-FF device Ewald TU (Claude Generated, Nov 24, 2026, ROCm parity B1): HIP port of cuda/ewald_gpu.cu,
    # its own translation unit so the GFN-FF kernels above are not recompiled with it. Same DEPENDS rule.
    set(_hip_ew_src ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/ff_methods/rocm/ewald_hip.hip)
    set(_hip_ew_hdrs
        ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/ff_methods/rocm/ewald_hip.h
        ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/ff_methods/ewald.h
        ${PROJECT_SOURCE_DIR}/src/tools/pbc_utils.h
        ${PROJECT_SOURCE_DIR}/src/tools/pbc_gather.h)
    set(_hip_ew_obj ${CMAKE_CURRENT_BINARY_DIR}/ewald_hip.hip.o)
    add_custom_command(
        OUTPUT  ${_hip_ew_obj}
        COMMAND ${HIPCC_EXECUTABLE} -c -fPIC -O2 -std=c++17 ${_rocm_offload_flags}
                ${_hipcc_defs} ${_hipcc_incs}
                ${_hip_ew_src} -o ${_hip_ew_obj}
        DEPENDS ${_hip_ew_src} ${_hip_ew_hdrs}
        COMMENT "Compiling HIP GFN-FF device Ewald with hipcc (arch ${ROCM_GPU_ARCH})"
        VERBATIM)
    add_custom_target(curcuma_hip_ewald DEPENDS ${_hip_ew_obj})
    set_source_files_properties(${_hip_ew_obj} PROPERTIES EXTERNAL_OBJECT TRUE GENERATED TRUE)

    # ---- the loadable plugin: g++ host wrappers + C entry points + the hipcc objects
    # Undefined core symbols (XTB, FFWorkspace, CurcumaLogger, ...) resolve against the
    # -rdynamic curcuma executable at dlopen time, exactly like libcurcuma_cuda.so.
    add_library(curcuma_rocm SHARED
        src/core/energy_calculators/qm_methods/xtb_hip_method.cpp
        src/core/energy_calculators/qm_methods/gfnff_hip_method.cpp
        src/core/energy_calculators/qm_methods/rocm/gpu_plugin_entry_rocm.cpp
        ${_hip_ctx_obj}
        ${_hip_ff_obj}
        ${_qm_hip_objs}
        ${_hip_ew_obj})
    add_dependencies(curcuma_rocm curcuma_hip_ctx curcuma_hip_gfnff curcuma_hip_qm curcuma_hip_ewald)
    target_include_directories(curcuma_rocm PRIVATE ${PROJECT_SOURCE_DIR} /opt/rocm/include)
    target_link_libraries(curcuma_rocm PRIVATE ${ROCM_HIP_RT} ${ROCM_ROCSOLVER} ${ROCM_ROCBLAS})
    # __HIP_PLATFORM_AMD__: the g++-compiled wrappers include <hip/hip_runtime.h> (host-side
    # hipMemcpy for the GPU-Schur charge download). Mirror curcuma_core's definitions for
    # a single ABI across the dlopen boundary (see the CUDA plugin).
    target_compile_definitions(curcuma_rocm PRIVATE
        USE_ROCM __HIP_PLATFORM_AMD__ HAVE_ROCSOLVER HAVE_ROCBLAS
        CURCUMA_ROCM_BUILT_ARCHS="${_rocm_built_archs}"
        $<TARGET_PROPERTY:curcuma_core,COMPILE_DEFINITIONS>)
    set_target_properties(curcuma_rocm PROPERTIES
        POSITION_INDEPENDENT_CODE ON
        LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}")
    add_dependencies(curcuma curcuma_rocm)

    message(STATUS "ROCm enabled: gfn1/gfn2/gfnff -gpu rocm via loadable libcurcuma_rocm.so (arch ${ROCM_GPU_ARCH})")
endif()

# Claude Generated (Dec 2026): SYCL backend for Intel GPUs (gfnff -gpu sycl), docs/GFNFF_SYCL.md.
# There is no third copy of the kernels: scripts/cuda2sycl.py rewrites the launch and storage syntax of the CUDA sources
# at build time, sycl/compat/ supplies the CUDA headers they include. icpx compiles and links the plugin through custom
# commands, the rest of curcuma keeps its compiler.
# Build: cmake -DUSE_SYCL=ON && make -j4   (oneAPI in /opt/intel/oneapi or -DONEAPI_ROOT=...)
if(USE_SYCL)
    set(ONEAPI_ROOT "/opt/intel/oneapi" CACHE PATH "oneAPI installation (icpx, oneMKL SYCL)")
    find_program(ICPX_EXECUTABLE icpx REQUIRED HINTS ${ONEAPI_ROOT}/compiler/latest/bin)
    find_library(MKL_SYCL_BLAS mkl_sycl_blas REQUIRED HINTS ${ONEAPI_ROOT}/mkl/latest/lib)
    find_package(Python3 REQUIRED COMPONENTS Interpreter)
    get_filename_component(_mkl_lib ${MKL_SYCL_BLAS} DIRECTORY)
    get_filename_component(_icpx_root ${ICPX_EXECUTABLE} DIRECTORY)
    # Kernels are compiled ahead of time for the listed devices (icpx names, intel_gpu_bmg_g31 = Arc Pro B70); spir64 adds
    # the generic form that the driver compiles at the first launch on any other Intel GPU (seconds per run).
    set(SYCL_GPU_TARGETS "intel_gpu_bmg_g31,spir64" CACHE STRING "icpx -fsycl-targets of the SYCL plugin")
    set(_sy ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/sycl)
    set(_cu ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/ff_methods/cuda)
    set(_gen ${CMAKE_CURRENT_BINARY_DIR}/sycl_gen)
    file(MAKE_DIRECTORY ${_gen})
    set(_gen_files "")
    # native QM (hf, DFT, RI, MP2, gradients, ECP; docs/QM_SYCL.md); the periodic part (qm_gpu_pbc.cu) is not ported
    set(_qm_src qm_gpu_jk.cu qm_gpu_eri.cu qm_gpu_eri_generic.cu qm_gpu_direct.cu qm_gpu_direct_md.cu qm_gpu_direct_md_f.cu qm_gpu_direct_fp32.cu qm_gpu_direct_j.cu
        qm_gpu_scf.cu qm_gpu_grad.cu qm_gpu_grad1e.cu qm_gpu_xc.cu qm_gpu_ri.cu qm_gpu_ri_fit.cu qm_gpu_ri_lowmem.cu
        qm_gpu_ri_grad.cu qm_gpu_mp2.cu qm_gpu_mp2_grad.cu qm_gpu_rimp2.cu qm_gpu_ecp.cu
        qm_gpu_grad_md_sycl.cu)   # two-electron gradient written for Intel GPUs (used by qm_gpu_grad.cu)
    file(GLOB _qm_hdr RELATIVE ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/qm_methods/cuda CONFIGURE_DEPENDS
        ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/qm_methods/cuda/qm_gpu_*.cuh)
    list(APPEND _qm_hdr qm_gpu_jk_cuda.h)
    foreach(_f gfnff_kernels.cu eeq_solver_gpu.cu ewald_gpu.cu ff_workspace_gpu.cu gfnff_kernels.cuh gfnff_kernels_sycl.cu
            xtb_gpu_context.cu xtb_gpu_integrals_device.cuh xtb_gpu_local.cu ${_qm_src} ${_qm_hdr})
        set(_o ${_gen}/${_f})
        set(_i ${_cu}/${_f})
        if(_f MATCHES "_sycl\\.cu$")   # pair kernels tuned for Intel GPUs, started instead of the CUDA ones
            set(_i ${_sy}/${_f})
        elseif(_f MATCHES "^(xtb|qm)_")
            set(_i ${PROJECT_SOURCE_DIR}/src/core/energy_calculators/qm_methods/cuda/${_f})
        endif()
        if(_f MATCHES "\\.cu$")
            set(_o ${_o}.h)
        endif()
        add_custom_command(OUTPUT ${_o}
            COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/cuda2sycl.py ${_i} ${_o}
            DEPENDS ${_i} ${PROJECT_SOURCE_DIR}/scripts/cuda2sycl.py
            VERBATIM)
        list(APPEND _gen_files ${_o})
    endforeach()

    # -fp-model=precise: the icpx default is fast-math, which removes the NaN checks of the kernels.
    # -fsycl-id-queries-range=size_t: grid x block exceeds 2^31 from about 70000 atoms on.
    # -fno-sycl-rdc: no kernel uses code of another file, so the device code is compiled with its object (parallel in make,
    # only for the files that changed) instead of all at once in the link.
    set(_sy_split -fno-sycl-rdc -fsycl-device-code-split=per_kernel -fsycl-max-parallel-link-jobs=2)
    set(_sy_flags -fsycl -fsycl-id-queries-range=size_t -fsycl-targets=${SYCL_GPU_TARGETS} ${_sy_split} -fPIC -O2 -std=c++17 -fp-model=precise -DUSE_CUDA -DUSE_SYCL -DMKL_ILP64 -DFMT_HEADER_ONLY=1
        "-D$<JOIN:$<TARGET_PROPERTY:curcuma_core,COMPILE_DEFINITIONS>,$<SEMICOLON>-D>")
    # zstd-compressed device images: the fixed QM kernels made the plugin 1.8 GB, close to the 2 GiB reach of the x86
    # relocations. Images are unpacked when a kernel is first used. Older compilers without the option build uncompressed.
    execute_process(COMMAND ${ICPX_EXECUTABLE} --help OUTPUT_VARIABLE _icpx_help ERROR_QUIET)
    set(_sy_compress "")
    if(_icpx_help MATCHES "offload-compress")
        set(_sy_compress --offload-compress)
    endif()
    list(APPEND _sy_flags ${_sy_compress})
    if(NOT CURCUMA_EIGEN_ALIGN EQUAL 0)
        list(APPEND _sy_flags -DEIGEN_MAX_ALIGN_BYTES=${CURCUMA_EIGEN_ALIGN})
    endif()
    set(_sy_incs -I${_sy}/compat -I${_gen} -I${_sy} -I${_cu} -I${PROJECT_SOURCE_DIR}/src/core/energy_calculators/qm_methods/cuda
        -I${PROJECT_SOURCE_DIR} -I${PROJECT_BINARY_DIR}
        -I${PROJECT_SOURCE_DIR}/external -I${PROJECT_SOURCE_DIR}/external/fmt/include
        -I${PROJECT_SOURCE_DIR}/external/eigen-3.4.0 -I${PROJECT_SOURCE_DIR}/external/cpp-d4/include
        -I${PROJECT_SOURCE_DIR}/external/LBFGSpp/include -I${PROJECT_SOURCE_DIR}/external/ripser
        -I${_mkl_lib}/../include)
    # make does not rebuild a custom command when its options change: the objects depend on this file
    file(GENERATE OUTPUT ${_gen}/flags.txt CONTENT "${_sy_flags}")
    set(_sy_objs "")
    foreach(_s syclrt syclrt_mkl syclrt_warmup gfnff_sycl gfnff_sycl_method xtb_split xtb_sycl xtb_sycl_method xtb_local_sycl xtb_local_kernel_sycl gpu_plugin_entry_sycl)
        set(_o ${CMAKE_CURRENT_BINARY_DIR}/${_s}.sycl.o)
        add_custom_command(OUTPUT ${_o}
            COMMAND ${ICPX_EXECUTABLE} ${_sy_flags} ${_sy_incs} -MD -MF ${_o}.d -c ${_sy}/${_s}.cpp -o ${_o}
            DEPENDS ${_sy}/${_s}.cpp ${_gen_files} ${_gen}/flags.txt
            DEPFILE ${_o}.d
            COMMENT "Compiling ${_s}.cpp with icpx"
            COMMAND_EXPAND_LISTS VERBATIM)
        list(APPEND _sy_objs ${_o})
    endforeach()
    # one object per QM source; the files with one kernel per class (J/K, gradient) in 7 parts
    set(_qm_objs "")
    foreach(_f ${_qm_src})
        if(_f MATCHES "(direct_(md|md_f|fp32|j)|grad_md_sycl)\\.cu$")
            foreach(_p 0 1 2 3 4 5 6)
                list(APPEND _qm_objs "${_f}@${_p}")
            endforeach()
        else()
            list(APPEND _qm_objs "${_f}@-")
        endif()
    endforeach()
    foreach(_q ${_qm_objs})
        string(REGEX REPLACE "@.*" "" _f ${_q})
        string(REGEX REPLACE ".*@" "" _p ${_q})
        set(_o ${CMAKE_CURRENT_BINARY_DIR}/${_f}.sycl.o)
        set(_part "")
        if(NOT _p STREQUAL "-")
            set(_o ${CMAKE_CURRENT_BINARY_DIR}/${_f}.p${_p}.sycl.o)
            set(_part -DQM_MD_PARTS=7 -DQM_MD_PART=${_p})
        endif()
        add_custom_command(OUTPUT ${_o}
            COMMAND ${ICPX_EXECUTABLE} ${_sy_flags} -w ${_part} "-DQM_SYCL_FILE=\"${_f}.h\"" ${_sy_incs}
                    -I${PROJECT_SOURCE_DIR}/src/core/energy_calculators/qm_methods
                    -I${PROJECT_SOURCE_DIR}/src/core/energy_calculators/qm_methods/cuda
                    -MD -MF ${_o}.d -c ${_sy}/qm_sycl.cpp -o ${_o}
            DEPENDS ${_sy}/qm_sycl.cpp ${_gen_files} ${_gen}/flags.txt
            DEPFILE ${_o}.d
            COMMENT "Compiling ${_q} with icpx"
            COMMAND_EXPAND_LISTS VERBATIM)
        list(APPEND _sy_objs ${_o})
    endforeach()
    set(_sy_lib ${CMAKE_BINARY_DIR}/libcurcuma_sycl.so)
    add_custom_command(OUTPUT ${_sy_lib}
        COMMAND ${ICPX_EXECUTABLE} -fsycl -fsycl-id-queries-range=size_t -fsycl-targets=${SYCL_GPU_TARGETS} ${_sy_compress} -shared -fPIC -fno-sycl-rdc -fsycl-device-code-split=per_kernel -fsycl-max-parallel-link-jobs=8 ${_sy_objs} -o ${_sy_lib}
                -L${_mkl_lib} -lmkl_sycl_blas -lmkl_sycl_lapack -lmkl_sycl_dft -lmkl_intel_ilp64 -lmkl_sequential -lmkl_core
                -Wl,-rpath,${_mkl_lib} -Wl,-rpath,${_icpx_root}/../lib
        DEPENDS ${_sy_objs}
        COMMENT "Linking libcurcuma_sycl.so"
        VERBATIM)
    add_custom_target(curcuma_sycl ALL DEPENDS ${_sy_lib})
    message(STATUS "SYCL enabled: gfnff, gfn1, gfn2 and native QM with -gpu sycl via loadable libcurcuma_sycl.so (${ICPX_EXECUTABLE})")
endif()

# Claude Generated (June 2026): Vulkan compute backend (gfn1/gfn2 -gpu vulkan).
# Build: cmake -DUSE_VULKAN=ON && make -j4
# Host Vulkan context (instance/device/queue handshake) + native-xTB wrapper; the
# hand-written SPIR-V compute shaders under vulkan/shaders/ are embedded by the
# context sources. GFN-FF has no Vulkan port yet (the plugin's GFN-FF entry point
# returns nullptr and the core falls back to CPU).
# Sep 2026: converted from `target_sources(curcuma_core ...)` to the dlopen plugin
# libcurcuma_vulkan.so - the core and the executable are Vulkan-loader-free (see the
# GPU-plugin note near the USE_* options).
if(USE_VULKAN)
    find_package(Vulkan REQUIRED)

    add_library(curcuma_vulkan SHARED
        src/core/energy_calculators/qm_methods/vulkan/vk_context.cpp
        src/core/energy_calculators/qm_methods/vulkan/xtb_vulkan_context.cpp
        src/core/energy_calculators/qm_methods/xtb_vulkan_method.cpp
        src/core/energy_calculators/qm_methods/vulkan/gpu_plugin_entry_vulkan.cpp)
    target_include_directories(curcuma_vulkan PRIVATE ${PROJECT_SOURCE_DIR} ${Vulkan_INCLUDE_DIRS})
    target_link_libraries(curcuma_vulkan PRIVATE Vulkan::Vulkan)
    target_compile_definitions(curcuma_vulkan PRIVATE USE_VULKAN
        $<TARGET_PROPERTY:curcuma_core,COMPILE_DEFINITIONS>)
    set_target_properties(curcuma_vulkan PROPERTIES
        POSITION_INDEPENDENT_CODE ON
        LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}")
    add_dependencies(curcuma curcuma_vulkan)

    message(STATUS "Vulkan enabled: gfn1/gfn2 -gpu vulkan via loadable libcurcuma_vulkan.so")
endif()

# Claude Generated 2026 - MSVC has no pthread (threads come from the CRT); MinGW
# (winpthreads), Linux and macOS still need -lpthread. Guard the link item so MSVC
# doesn't try to open a nonexistent pthread.lib (LNK1181) when anything links
# curcuma_core/curcuma_cap (parallel_scf, qurcuma, ...).
if(MSVC)
    set(CURCUMA_PTHREAD "")
else()
    set(CURCUMA_PTHREAD pthread)
endif()
target_link_libraries(curcuma_core ${CURCUMA_PTHREAD} fmt::fmt-header-only )
target_link_libraries(curcuma_cap ${CURCUMA_PTHREAD} fmt::fmt-header-only )

# Link BLAS/LAPACK for curcuma_core.
# EIGEN_USE_BLAS: per-file in eeq_solver.cpp (avoids Eigen 3.4 complex-type conflict).
# EIGEN_USE_LAPACKE: per-target on curcuma_core — safe because no TU uses complex Eigen types
#   alongside LAPACKE. Enables LAPACK dsyevd (divide-and-conquer) inside SelfAdjointEigenSolver
#   for ~3-5x speedup on matrices with N > 300 (Tier M/L ANC regeneration fallback).
find_package(BLAS QUIET)
find_package(LAPACK QUIET)
# WP1 (2026-06): when USE_MKL, link ONLY the explicit threaded MKL below
# (mkl_gnu_thread). find_package(BLAS) resolves to the SEQUENTIAL MKL
# (libmkl_sequential), which — linked alongside the threaded layer — loads first and
# wins, forcing every BLAS/LAPACK call (incl. the SCF eigensolve) single-threaded.
if(BLAS_FOUND AND NOT USE_MKL)
    target_link_libraries(curcuma_core ${BLAS_LIBRARIES})
    target_compile_definitions(curcuma_core PUBLIC HAVE_BLAS)
    message(STATUS "BLAS linked for curcuma_core")
endif()
if(LAPACK_FOUND AND NOT USE_MKL)
    target_link_libraries(curcuma_core ${LAPACK_LIBRARIES})
    message(STATUS "LAPACK linked for curcuma_core")
endif()

# LAPACKE C interface — needed for EIGEN_USE_LAPACKE. Re-use the LAPACKE_LIBRARY already
# discovered by the DFT-D4 search above, or do a fresh search if that block was skipped.
if(NOT LAPACKE_LIBRARY)
    find_library(LAPACKE_LIBRARY lapacke
                 HINTS /usr/lib /usr/lib64 /usr/local/lib)
endif()
if(LAPACKE_LIBRARY)
    target_link_libraries(curcuma_core ${LAPACKE_LIBRARY})
    target_compile_definitions(curcuma_core PUBLIC HAVE_LAPACKE)
    # EIGEN_USE_LAPACKE is NOT set globally here — it breaks TUs that use local variables
    # named 'I' (C99 complex macro conflict with LAPACKE headers). Define it per-file instead:
    #   rf_solver.cpp, lbfgs.cpp — both safe (no variable named 'I').
    # See ancopt_optimizer.cpp: renamed Matrix3d I -> inertia to fix the same issue.
    # Source files guard their EIGEN_USE_LAPACKE with #ifdef HAVE_LAPACKE so the build
    # works without LAPACKE installed.
    message(STATUS "LAPACKE found: ${LAPACKE_LIBRARY} — linking, EIGEN_USE_LAPACKE applied per-file")
else()
    message(STATUS "LAPACKE not found — SelfAdjointEigenSolver uses Eigen built-in path")
endif()


# NOT USE_MKL: the threaded MKL block below already provides BLAS/LAPACK symbols, and
# linking the find_package (sequential MKL) result here would override its threading (WP1).
if(USE_BLAS AND NOT USE_MKL)
    if(BLAS_FOUND)
        target_link_libraries(curcuma_core ${BLAS_LIBRARIES})
        if(LAPACK_FOUND)
            target_link_libraries(curcuma_core ${LAPACK_LIBRARIES})
        endif()
    else()
        # Fallback to hardcoded library name if find_package failed but library exists
        target_link_libraries(curcuma_core blas)
    endif()
endif()
if(USE_MKL)
    target_include_directories(curcuma_core PRIVATE ${MKLROOT}/include)
    target_include_directories(curcuma_cap PRIVATE ${MKLROOT}/include)
    # Claude Generated (Dec 2026): -lgomp after the MKL libraries, as in Intel's link line for the
    # gnu_thread layer. libmkl_gnu_thread needs libgomp's GOMP_* symbols without listing libgomp; a
    # consumer whose own libgomp comes earlier on the line loses it to --as-needed (qurcuma's
    # test_curcumaschemas, CI Dec 10, 2026). Here it stays under the --no-as-needed above.
    target_link_libraries(curcuma_core -m64 -Wl,--no-as-needed -L${MKLROOT}/lib -lmkl_intel_lp64 -lmkl_gnu_thread -lmkl_core -lgomp -lpthread -lm -ldl)
endif()
if(WIN32) # Check if we are on Windows
else()
     target_link_libraries(curcuma_core dl )
endif(WIN32)

target_link_libraries(curcuma fmt::fmt-header-only)

target_link_libraries(curcuma curcuma_core)

# Claude Generated (Oct 2026): energy-only ablation, local persistent-homology features vs ACSF
# (src/helpers/ml_barcode_ablation.cpp). Experiment helper, not registered in ctest.
add_executable(ml_barcode_ablation src/helpers/ml_barcode_ablation.cpp)
target_link_libraries(ml_barcode_ablation curcuma_cap curcuma_core curcuma_cap)

# Claude Generated (May 2026, ICX + USE_GFNFF OpenMP fix): when both Intel ICX (libiomp5)
# and gfortran-built gfnff-lib (libgomp DT_NEEDED) end up in the same binary, the two
# OpenMP runtimes corrupt each other's heap. We hit double-free in __kmp_invoke_microtask
# on polymer MD. libiomp5 ships GOMP_* compat symbols (263 vs 192 in libgomp), so it is a
# runtime drop-in replacement. Use patchelf to rewrite curcuma's DT_NEEDED so it loads
# libiomp5 instead of libgomp.so.1 — single binary, no wrapper, no LD_PRELOAD needed.
if(_curcuma_need_iomp5_wrapper)
    find_program(PATCHELF_EXECUTABLE patchelf)
    if(PATCHELF_EXECUTABLE)
        add_custom_command(TARGET curcuma POST_BUILD
            COMMAND "${PATCHELF_EXECUTABLE}" --replace-needed libgomp.so.1 libiomp5.so
                    "$<TARGET_FILE:curcuma>"
            COMMENT "ICX + GFN-FF: patchelf replace-needed libgomp.so.1 → libiomp5.so "
                    "to avoid double-OMP-runtime heap corruption"
            VERBATIM)
        message(STATUS "ICX + GFN-FF: patchelf will rewrite libgomp→libiomp5 in curcuma "
                       "post-build (avoids double-runtime heap corruption).")
    else()
        message(WARNING "ICX + USE_GFNFF detected but patchelf not found. The curcuma "
                        "binary will crash with double-free in MD parallel regions. "
                        "Install patchelf, OR run with: "
                        "LD_PRELOAD=${_curcuma_iomp5} ./curcuma ...")
    endif()
endif()
add_executable(curcuma_helper
        src/helpers/main.cpp)
        
add_executable(parallel_scf
        src/helpers/parallel_scf.cpp)
target_link_libraries(parallel_scf curcuma_core)

target_link_libraries(curcuma_helper fmt::fmt-header-only)
target_link_libraries(curcuma_helper curcuma_core)

# Enable precompiled headers for helper executables
if(USE_PCH)
    target_precompile_headers(curcuma_helper REUSE_FROM curcuma_core)
    # target_precompile_headers(cli_helper REUSE_FROM curcuma_core)
    target_precompile_headers(parallel_scf REUSE_FROM curcuma_core)
endif()

set_property(TARGET curcuma_helper PROPERTY LINK_FLAGS_RELEASE -s)
set_property(TARGET curcuma_helper PROPERTY LINK_FLAGS_RELWITHDEBINFO -s)

if(C17)
    set_property(TARGET curcuma_helper PROPERTY CXX_STANDARD 17)
else()
    set_property(TARGET curcuma_helper PROPERTY CXX_STANDARD 14)
endif(C17)

include(CTest)
add_subdirectory(test_cases)

target_sources(Continuous
  PRIVATE
    src/core/energy_calculators/ff_methods/qmdff_par.h
)
add_test(NAME molecule_comprehensive COMMAND test_molecule)

add_test(NAME AAAbGlc_dtemplate COMMAND AAAbGlc dtemplate WORKING_DIRECTORY ${PROJECT_BINARY_DIR}/test_cases)
add_test(NAME AAAbGlc_free COMMAND AAAbGlc free WORKING_DIRECTORY ${PROJECT_BINARY_DIR}/test_cases)
add_test(NAME AAAbGlc_template COMMAND AAAbGlc template WORKING_DIRECTORY ${PROJECT_BINARY_DIR}/test_cases)
add_test(NAME AAAbGlc_subspace COMMAND AAAbGlc subspace WORKING_DIRECTORY ${PROJECT_BINARY_DIR}/test_cases)
#add_test(NAME AAAbGlc_incremental COMMAND AAAbGlc incr WORKING_DIRECTORY ${PROJECT_BINARY_DIR}/test_cases)

#set_tests_properties(AAAbGlc_incremental PROPERTIES TIMEOUT 300)

add_test(NAME confscan_subspace COMMAND confscan_test subspace WORKING_DIRECTORY ${PROJECT_BINARY_DIR}/test_cases)
add_test(NAME confscan_free COMMAND confscan_test free WORKING_DIRECTORY ${PROJECT_BINARY_DIR}/test_cases)
add_test(NAME confscan_dtemplate COMMAND confscan_test dtemplate WORKING_DIRECTORY ${PROJECT_BINARY_DIR}/test_cases)
add_test(NAME confscan_template COMMAND confscan_test template WORKING_DIRECTORY ${PROJECT_BINARY_DIR}/test_cases)
# Claude Generated (June 2026): The molalign scenario shells out to the external
# 'molalign' binary. Only register it when that binary is found, otherwise the
# test fails on machines without the optional dependency (false negative).
find_program(MOLALIGN_BIN molalign)
if(MOLALIGN_BIN)
    add_test(NAME confscan_molalign COMMAND confscan_test molalign WORKING_DIRECTORY ${PROJECT_BINARY_DIR}/test_cases)
else()
    message(STATUS "molalign binary not found - skipping confscan_molalign test")
endif()
add_test(NAME confscan_sLX1 COMMAND confscan_test sLX1 WORKING_DIRECTORY ${PROJECT_BINARY_DIR}/test_cases)
add_test(NAME confscan_sLX2 COMMAND confscan_test sLX2 WORKING_DIRECTORY ${PROJECT_BINARY_DIR}/test_cases)
add_test(NAME confscan_sLX2Reset COMMAND confscan_test sLX2Reset WORKING_DIRECTORY ${PROJECT_BINARY_DIR}/test_cases)
add_test(NAME confscan_sLX20 COMMAND confscan_test sLX20 WORKING_DIRECTORY ${PROJECT_BINARY_DIR}/test_cases)
add_test(NAME confscan_sLX20Reset COMMAND confscan_test sLX20Reset WORKING_DIRECTORY ${PROJECT_BINARY_DIR}/test_cases)

add_test(NAME confstat COMMAND confstat_tests WORKING_DIRECTORY ${PROJECT_BINARY_DIR}/test_cases)

# Claude Generated: Comprehensive test for Molecule class before refactoring
add_test(NAME energy_methods COMMAND test_energy_methods WORKING_DIRECTORY ${PROJECT_BINARY_DIR}/test_cases)

# Claude Generated: Parameter I/O system comprehensive tests (October 2025)
add_test(
    NAME parameter_io_tests
    COMMAND bash ${CMAKE_SOURCE_DIR}/test_cases/scripts/test_parameter_io.sh
    WORKING_DIRECTORY ${PROJECT_BINARY_DIR}
)

# --- Auto-generated Parameter Registry (Plan 4.1) ---

# 1. Define the parser executable
add_executable(curcuma_param_parser scripts/param_parser/main.cpp)

# Claude Generated (Oct 26, 2026): the parser runs during the build (GenerateParams) on the machine that builds, so it must run on any
# x86-64 CPU. It needs no vector code, but it inherits CMAKE_CXX_FLAGS (-march=native, -mavx2, -mavx512f ... above): an AVX512 build on a
# CI runner without AVX512 would die with "illegal instruction" when the parser starts. Give this target the baseline instruction set;
# target options come after CMAKE_CXX_FLAGS, so they win. Only flags the compiler knows are added (no effect on MSVC or ARM).
if(NOT MSVC)
    include(CheckCXXCompilerFlag)
    foreach(_flag -march=x86-64 -mtune=generic -mno-avx512f -mno-avx512vl -mno-avx512dq -mno-avx512bw -mno-avx2 -mno-avx -mno-fma)
        string(MAKE_C_IDENTIFIER "CURCUMA_PP_${_flag}" _var)
        check_cxx_compiler_flag("${_flag}" ${_var})
        if(${_var})
            target_compile_options(curcuma_param_parser PRIVATE ${_flag})
        endif()
    endforeach()
endif()

# 2. Get all header files in the project
file(GLOB_RECURSE ALL_PROJECT_HEADERS "src/*.h" "src/**/*.h")

# Claude Generated (October 2025): Ensure generated directory exists before writing output file
file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/generated")

# 3. Define the custom command to run the parser
add_custom_command(
    OUTPUT ${CMAKE_CURRENT_BINARY_DIR}/generated/parameter_registry.h
    COMMAND curcuma_param_parser
            --output ${CMAKE_CURRENT_BINARY_DIR}/generated/parameter_registry.h
            --inputs ${ALL_PROJECT_HEADERS}
    DEPENDS curcuma_param_parser ${ALL_PROJECT_HEADERS}
    COMMENT "Generating C++ parameter registry from source headers"
)

# 4. Create a target for the generation step
add_custom_target(GenerateParams DEPENDS ${CMAKE_CURRENT_BINARY_DIR}/generated/parameter_registry.h)

# 5. Make the main library depend on the generated file
add_dependencies(curcuma_core GenerateParams)

# 6. Add the generated directory to the include paths
include_directories(${CMAKE_CURRENT_BINARY_DIR}/generated)
target_include_directories(curcuma_core SYSTEM BEFORE PUBLIC ${CMAKE_CURRENT_BINARY_DIR}/generated)

# --- End of Auto-generated Parameter Registry ---

# Claude Generated 2026 - only install curcuma's own standalone executables when
# curcuma is the top-level project (its own release/ build), not when it's
# consumed as a FetchContent dependency (e.g. by qurcuma, which excludes both
# targets from the default build via EXCLUDE_FROM_ALL). Otherwise the consuming
# project's own `install`/`cpack` aggregates this rule and fails trying to
# install a curcuma_helper binary that was never built.
if(CMAKE_PROJECT_NAME STREQUAL PROJECT_NAME)
    install(TARGETS curcuma RUNTIME DESTINATION bin)
    install(TARGETS curcuma_helper RUNTIME DESTINATION bin)
endif()
