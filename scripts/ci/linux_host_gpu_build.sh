#!/bin/bash
# Build one part of the Linux release (ISA=avx512 (default) or avx2) directly on an ubuntu-22.04
# runner, without a container, and pack it with package_linux.sh. Claude Generated.
# Usage: linux_host_gpu_build.sh configure | make <target...> | package  (one workflow step each,
# so a lost runner shows which part was running).
# BACKEND selects the part (linux-gpu.yml runs one job per part, in parallel):
#   cpu   executable and base archive; no CUDA/ROCm toolchain installed
#   cuda  libcurcuma_cuda.so and its archive; CUDA toolkit only, the core is not built
#   rocm  libcurcuma_rocm.so and its archive; ROCm only, the core is not built
#   all   everything in one build tree (the layout before Dec 2026)
# Without BACKEND, GPU=1 means all and GPU=0 means cpu.
# The plugins need no core build: their core symbols resolve against the -rdynamic executable
# at dlopen time; they only copy curcuma_core's compile definitions, so every job configures
# with the same ISA and MKL options.
# CUDA from NVIDIA's apt repository, ROCm from repo.radeon.com; run on GitHub Actions only.
set -euo pipefail
SRC="$PWD"
BUILD="$SRC/build_gpu"
OUT="$SRC/out"
ROCM_ARCHS="gfx1100;gfx1150;gfx1200"
ISA="${ISA:-avx512}"
GPU="${GPU:-1}"
if [ -z "${BACKEND:-}" ]; then BACKEND=all; [ "$GPU" = 1 ] || BACKEND=cpu; fi
case "$BACKEND" in cpu|cuda|rocm|all) ;; *) echo "BACKEND must be cpu, cuda, rocm or all"; exit 1;; esac
want() { [ "$BACKEND" = all ] || [ "$BACKEND" = "$1" ]; }
case "$ISA" in avx512) ISA_FLAG=-DUSE_AVX512=ON;; avx2) ISA_FLAG=-DUSE_AVX2=ON;; *) echo "ISA must be avx512 or avx2"; exit 1;; esac
ROCM_REPO_VERSION="${ROCM_REPO_VERSION:-7.2.1}"
# oneMKL (BLAS/LAPACK for the CPU paths, USE_MKL): Intel's apt repository, core package only.
MKL_PACKAGE="${MKL_PACKAGE:-intel-oneapi-mkl-core-devel-2026.2}"
mkl_root() { ls -d /opt/intel/oneapi/mkl/2026.2 2>/dev/null || ls -d /opt/intel/oneapi/mkl/20* 2>/dev/null | sort -V | tail -n1; }
# Per-file compile times: every compiler call goes through this launcher, which appends
# "<seconds> <peak RSS MB> <object>" to $TIMING_LOG (uploaded by the workflow when the step fails).
TIMING_LOG="$BUILD/compile_times.txt"
LAUNCHER="$BUILD/time_compile.sh"

report() { echo "[$1] $(date -u +%H:%M:%S) $(df -h / | awk 'NR==2{print "disk free: "$4}') $(free -m | awk 'NR==2{print "mem used MB: "$3}')"; }

export PATH=/usr/local/cuda-12.8/bin:/opt/rocm/bin:$PATH
case "${1:?configure|make|package}" in
configure)
report start
wget -qO- https://apt.repos.intel.com/intel-gpg-keys/GPG-PUB-KEY-INTEL-SW-PRODUCTS.PUB \
    | gpg --dearmor | sudo tee /usr/share/keyrings/oneapi-archive-keyring.gpg > /dev/null
echo "deb [signed-by=/usr/share/keyrings/oneapi-archive-keyring.gpg] https://apt.repos.intel.com/oneapi all main" \
    | sudo tee /etc/apt/sources.list.d/oneAPI.list
sudo apt-get update
sudo apt-get install -y g++-12 gfortran-12 cmake patchelf wget gnupg ca-certificates time
sudo apt-get install -y --no-install-recommends "$MKL_PACKAGE"
MKLROOT="$(mkl_root)"; ls "$MKLROOT"/lib/libmkl_core.so*
report mkl

if want cuda; then
# CUDA toolkit (nvcc + cudart + cublas + cusolver)
wget -q https://developer.download.nvidia.com/compute/cuda/repos/ubuntu2204/x86_64/cuda-keyring_1.1-1_all.deb
sudo dpkg -i cuda-keyring_1.1-1_all.deb
sudo apt-get update
sudo apt-get install -y --no-install-recommends cuda-nvcc-12-8 cuda-cudart-dev-12-8 \
    libcublas-dev-12-8 libcusolver-dev-12-8 cuda-nvrtc-dev-12-8 libcusparse-dev-12-8 libnvjitlink-dev-12-8
report cuda
fi

if want rocm; then
# ROCm (hipcc, runtime, rocBLAS, rocSOLVER)
wget -qO- https://repo.radeon.com/rocm/rocm.gpg.key | sudo gpg --dearmor -o /etc/apt/keyrings/rocm.gpg
for v in "$ROCM_REPO_VERSION" latest; do
    echo "deb [arch=amd64 signed-by=/etc/apt/keyrings/rocm.gpg] https://repo.radeon.com/rocm/apt/$v jammy main" \
        | sudo tee /etc/apt/sources.list.d/rocm.list
    sudo apt-get update && break
done
# Ubuntu ships its own rocminfo, rocm-cmake and rocm-device-libs (version 5.0.0), which
# outrank the vendor's 7.x packages by version number. Priority above 1000 makes the vendor
# repository win.
printf 'Package: *\nPin: release o=repo.radeon.com\nPin-Priority: 1001\n' | sudo tee /etc/apt/preferences.d/rocm-pin
sudo apt-get update
# rocm-hip-sdk is the vendor's meta package (compiler, device libraries, runtime, rocBLAS,
# rocSOLVER). Ubuntu's own rocm-device-libs (5.0) must not be mixed in.
sudo apt-get install -y --no-install-recommends rocm-hip-sdk
BC=$(find /opt/rocm* -name ockl.bc 2>/dev/null | head -n 3)
echo "ROCm device library: ${BC:-NOT FOUND}"
[ -n "$BC" ] || { ls /opt; ls /opt/rocm* | head -n 30; exit 1; }
report rocm
fi

mkdir -p "$BUILD"; cd "$BUILD"
# GNU time's %M is the largest resident set of the compiler and the processes it waited for
# (nvcc's cicc/ptxas), in KB.
printf '#!/bin/bash\n# compiler launcher: log "<seconds> <peak RSS MB> <output>"\nout=?; prev=\nfor a in "$@"; do [ "$prev" = -o ] && out="$a"; prev="$a"; done\ntf=$(mktemp); /usr/bin/time -f "%%e %%M" -o "$tf" "$@"; rc=$?\nread -r sec kb < <(tail -n1 "$tf"); rm -f "$tf"\necho "${sec%%.*} $(( ${kb:-0} / 1024 )) ${out#%s/}$([ $rc = 0 ] || echo " FAILED($rc)")" >> %s\nexit $rc\n' \
    "$BUILD" "$TIMING_LOG" > "$LAUNCHER"
chmod +x "$LAUNCHER"; : > "$TIMING_LOG"
GPU_FLAGS=(-DUSE_CUDA=OFF -DUSE_ROCM=OFF)
want cuda && GPU_FLAGS+=(-DUSE_CUDA=ON -DCUDAToolkit_ROOT=/usr/local/cuda-12.8 -DCMAKE_CUDA_COMPILER_LAUNCHER="$LAUNCHER")
want rocm && GPU_FLAGS+=(-DUSE_ROCM=ON "-DROCM_GPU_ARCH=${ROCM_ARCHS}" -DCMAKE_PREFIX_PATH=/opt/rocm)
CXX=g++-12 CC=gcc-12 FC=gfortran-12 cmake "$SRC" -DCMAKE_BUILD_TYPE=Release \
    $ISA_FLAG "${GPU_FLAGS[@]}" -DUSE_MKL=ON -DMKL_ROOT="$MKLROOT" -DCMAKE_CXX_COMPILER_LAUNCHER="$LAUNCHER" \
    -DUSE_XTB=OFF -DUSE_TBLITE=OFF -DUSE_D3=OFF -DUSE_D4=OFF -DUSE_Plumed=OFF > cmake.log 2>&1 \
    || { tail -n 60 cmake.log; exit 1; }
grep -E "CUDA architectures|ROCm enabled" cmake.log || true

;;
make)
    cd "$BUILD"
    shift; TARGETS=("${@:-all}"); NAME=$(IFS=_; echo "${TARGETS[*]}")
    export LD_LIBRARY_PATH="$(mkl_root)/lib:${LD_LIBRARY_PATH:-}"  # MKL is linked with -L/-l, no RUNPATH
    # Two jobs at most, at low priority: nvcc, hipcc and gfnff_method.cpp need several GB each
    # and a full-speed -j4 starved the runner (lost communication).
    JOBS=$(awk -v n="$(nproc)" '/MemAvailable/{m=int($2/4000000); m=(m<n?m:n); print (m<2?(m<1?1:m):2)}' /proc/meminfo)
    # Progress every 5 minutes: the compiles finished since the last report and the running ones.
    ( seen=0; while sleep 300; do report "make $NAME"
        n=$(wc -l < "$TIMING_LOG"); [ "$n" -gt "$seen" ] && sed -n "$((seen+1)),${n}p" "$TIMING_LOG" | sed 's/^/  done: /'; seen=$n
        { pgrep -a -f time_compile.sh | grep -o -- ' -c [^ ]*' | sed "s|^ -c $SRC/|  running: |"; } || true
        { ps -eo rss=,comm= --sort=-rss | head -n 4 | awk '{printf "  rss: %d MB %s\n", $1/1024, $2}'; } || true
        free -m | awk '/Swap/{print "  swap used MB: "$3}'
      done ) &
    WATCH=$!
    # MAKE_TIMEOUT (e.g. 200m): stop make before the job limit, so the step fails with the
    # timing table instead of the job being cancelled with an empty log.
    # MAKE_MEMORY_MAX (e.g. 13G): run make in a systemd scope with that memory limit, so a
    # compiler that outgrows the runner is killed (visible error, log kept) instead of starving
    # the runner agent ("lost communication", no log at all: CUDA plugin, Dec 12, 2026).
    CAP=()
    if [ -n "${MAKE_MEMORY_MAX:-}" ]; then
        CAP=(sudo systemd-run --scope --quiet -p "MemoryMax=$MAKE_MEMORY_MAX" -p "MemorySwapMax=${MAKE_SWAP_MAX:-2G}"
             --uid="$(id -u)" --gid="$(id -g)" env PATH="$PATH" LD_LIBRARY_PATH="$LD_LIBRARY_PATH" HOME="$HOME")
        echo "make runs with MemoryMax=$MAKE_MEMORY_MAX MemorySwapMax=${MAKE_SWAP_MAX:-2G}, -j$JOBS"
    fi
    # MAKE_KEEP_GOING=1: make -k, so one failing compile does not hide the times of the others.
    KEEP=(); [ "${MAKE_KEEP_GOING:-0}" = 1 ] && KEEP=(-k)
    rc=0
    timeout "${MAKE_TIMEOUT:-0}" "${CAP[@]}" nice -n 19 make "${KEEP[@]}" -j"$JOBS" "${TARGETS[@]}" > "make_$NAME.log" 2>&1 || rc=$?
    kill "$WATCH" 2>/dev/null || true
    echo "make exit code $rc"
    # sort | head under pipefail: sort gets SIGPIPE on a long log, so the status is ignored.
    echo "Slowest compiles (seconds, peak RSS MB, object):"; { sort -rn "$TIMING_LOG" | head -n 15; } || true
    grep FAILED "$TIMING_LOG" || true
    awk '{s+=$1} END {printf "%d compiles, %d s compiler time in total\n", NR, s}' "$TIMING_LOG"
    if [ "$rc" = 124 ]; then echo "make stopped after MAKE_TIMEOUT=$MAKE_TIMEOUT"; exit 1; fi
    if [ "$rc" != 0 ]; then
        grep -n -B3 -A6 -m6 -E " error|Error [0-9]|undefined reference|cannot find|fatal" "make_$NAME.log" | cut -c1-300; exit 1
    fi
    tail -n 3 "make_$NAME.log";;
package)
    # ldd resolves the dependencies of the CUDA/ROCm libraries (e.g. libcusparse -> libnvJitLink)
    # only through the library path.
    export LD_LIBRARY_PATH=/usr/local/cuda-12.8/lib64:/opt/rocm/lib:$(mkl_root)/lib:${LD_LIBRARY_PATH:-}
mkdir -p "$OUT"
case "$BACKEND" in all) PARTS="base cuda rocm";; cpu) PARTS=base;; *) PARTS=$BACKEND;; esac
bash "$SRC/scripts/ci/package_linux.sh" "$BUILD" "$OUT" "$ISA" "$PARTS"
;;
esac
