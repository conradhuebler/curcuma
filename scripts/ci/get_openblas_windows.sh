#!/bin/bash
# Fetch the official OpenBLAS release zip for Windows x64 (BLAS + LAPACK, DYNAMIC_ARCH, pthreads;
# libopenblas.dll imports only KERNEL32 and msvcrt) and export it to the following workflow steps:
#   OPENBLAS_DIR    unpacked zip (bin/libopenblas.dll, lib/libopenblas.lib and .dll.a, include/,
#                   LICENSE added here: BSD-3-Clause asks for the notice in binary distributions)
#   OPENBLAS_CMAKE  CMake options that make find_package(BLAS/LAPACK) pick it and switch on
#                   curcuma's LAPACK paths (USE_BLAS)
# Used by the MSVC compile check (ccpp.yml). The MinGW release build can use it too
# (CURCUMA_CMAKE_EXTRA=$OPENBLAS_CMAKE; scripts/collect_dlls.ps1 then copies the DLL and the licence
# into bin/), but in CI that build exceeded its 180-minute limit (Dec 10, 2026) and runs without BLAS.
# Version and checksum are pinned. Claude Generated (Dec 2026).
set -euo pipefail
v=0.3.34
sha=e9cb6134541f36c27346d5fc5995652f060fba227cebbbabcbda5a5a44d7c76b
t=$(cygpath -u "$RUNNER_TEMP")
curl -sSfL -o "$t/openblas.zip" "https://github.com/OpenMathLib/OpenBLAS/releases/download/v${v}/OpenBLAS-${v}-x64.zip"
echo "${sha}  $t/openblas.zip" | sha256sum -c -
mkdir -p "$t/openblas"
7z x -y -o"$(cygpath -w "$t/openblas")" "$(cygpath -w "$t/openblas.zip")" > /dev/null
curl -sSfL -o "$t/openblas/LICENSE" "https://raw.githubusercontent.com/OpenMathLib/OpenBLAS/v${v}/LICENSE"
ls "$t/openblas/bin" "$t/openblas/lib"
d=$(cygpath -m "$t/openblas")
echo "OPENBLAS_DIR=$d" >> "$GITHUB_ENV"
echo "OPENBLAS_CMAKE=-DUSE_BLAS=ON -DBLA_VENDOR=OpenBLAS -DCMAKE_PREFIX_PATH=$d" >> "$GITHUB_ENV"
