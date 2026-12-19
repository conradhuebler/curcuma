#!/bin/bash
# Build one Linux variant inside an AlmaLinux 8 container (glibc 2.28, so the result runs
# on current distributions) and pack it into a tar.gz that carries its own libraries.
#   linux_container_build.sh gpu   AVX512 + CUDA + ROCm plugins   (image rocm/dev-almalinux-8)
#   linux_container_build.sh cpu   AVX2, no AVX512, no GPU plugins (image almalinux:8)
# Run with the repository mounted at /src and an output directory mounted at /out, see
# .github/workflows/ci-variants.yml. Claude Generated; only run on GitHub Actions, never locally.
set -euo pipefail
VARIANT="${1:?gpu|cpu}"
SRC=/src
BUILD=/tmp/build
ROCM_ARCHS="gfx1100;gfx1150;gfx1200"

dnf -y install dnf-plugins-core epel-release
dnf config-manager --set-enabled powertools || dnf config-manager --set-enabled crb
dnf -y install gcc-toolset-12-gcc-c++ gcc-toolset-12-gcc-gfortran make git wget patchelf \
    cmake
# oneMKL (BLAS/LAPACK, USE_MKL) from Intel's yum repository, core package only (no SYCL).
cat > /etc/yum.repos.d/oneAPI.repo <<'REPO'
[oneAPI]
name=Intel oneAPI repository
baseurl=https://yum.repos.intel.com/oneapi
enabled=1
gpgcheck=1
repo_gpgcheck=1
gpgkey=https://yum.repos.intel.com/intel-gpg-keys/GPG-PUB-KEY-INTEL-SW-PRODUCTS.PUB
REPO
dnf -y install intel-oneapi-mkl-core-devel-2026.2
MKLROOT=$(ls -d /opt/intel/oneapi/mkl/2026.2 2>/dev/null || ls -d /opt/intel/oneapi/mkl/20* | sort -V | tail -n1)
export LD_LIBRARY_PATH="$MKLROOT/lib:${LD_LIBRARY_PATH:-}"  # MKL is linked with -L/-l, no RUNPATH
# shellcheck disable=SC1091
source /opt/rh/gcc-toolset-12/enable

if [ "$VARIANT" = gpu ]; then
    dnf config-manager --add-repo https://developer.download.nvidia.com/compute/cuda/repos/rhel8/x86_64/cuda-rhel8.repo
    dnf -y install cuda-toolkit-12-8
    export PATH=/usr/local/cuda/bin:/opt/rocm/bin:$PATH
    CMAKE_VARIANT=(-DUSE_AVX512=ON -DUSE_CUDA=ON -DUSE_ROCM=ON
                   "-DROCM_GPU_ARCH=${ROCM_ARCHS}" -DCMAKE_PREFIX_PATH=/opt/rocm)
else
    CMAKE_VARIANT=(-DUSE_AVX2=ON)
fi

mkdir -p "$BUILD"
cd "$BUILD"
cmake "$SRC" -DCMAKE_BUILD_TYPE=Release "${CMAKE_VARIANT[@]}" -DUSE_MKL=ON -DMKL_ROOT="$MKLROOT" \
    -DUSE_XTB=OFF -DUSE_TBLITE=OFF -DUSE_D3=OFF -DUSE_D4=OFF -DUSE_Plumed=OFF > cmake.log 2>&1 \
    || { tail -n 60 cmake.log; exit 1; }
# nvcc/hipcc and the large gfnff_method.cpp need several GB per job; a first run with
# -j$(nproc) lost the runner (out of memory). One job per 3 GB of RAM.
JOBS=$(awk -v n="$(nproc)" '/MemAvailable/{m=int($2/3000000); print (m<n?(m<1?1:m):n)}' /proc/meminfo)
( while sleep 60; do echo "[watch] $(free -m | awk 'NR==2{print "mem used/free MB: "$3"/"$4}') $(df -h /tmp | awk 'NR==2{print "disk free: "$4}')"; done ) &
make -j"$JOBS" > make.log 2>&1 || { grep -n -B3 -A6 -m6 -E " error|Error [0-9]|undefined reference|cannot find|fatal" make.log | cut -c1-300; exit 1; }
tail -n 3 make.log

bash "$SRC/scripts/ci/package_linux.sh" "$BUILD" /out "$VARIANT"
ls -l /out
