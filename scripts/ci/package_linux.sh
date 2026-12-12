#!/bin/bash
# package_linux.sh <build dir> <out dir> <isa> [parts]: pack the curcuma executable and each GPU plugin
# into its own archive, all with the top directory curcuma-<isa>/ so that unpacking the plugin
# archives next to the base archive merges them into one flat directory.
#   curcuma-linux-<isa>.tar.gz          executable and the non-glibc libraries it needs
#   curcuma-plugin-cuda-<isa>.tar.gz    libcurcuma_cuda.so and the CUDA libraries (if built)
#   curcuma-plugin-rocm-<isa>.tar.gz    libcurcuma_rocm.so, ROCm libraries, rocBLAS kernels (if built)
# Flat layout because the core dlopen()s libcurcuma_<backend>.so from the executable's directory
# (gpu_plugin.cpp) and rocBLAS looks for rocblas/library next to its own .so. A plugin only fits
# the executable of the same <isa> (shared Eigen alignment). Vulkan is not packaged.
# [parts]: any of "base cuda rocm" (default all three). linux-gpu.yml packs each part in its own
# job; a plugin packed without the base then leaves out what the base archive always ships
# (GCC runtime, oneMKL), as it does when both are packed together. linux-gpu.yml's gpu-test job
# checks the merged directory with ldd.
# Claude Generated.
set -euo pipefail
BUILD="$1"; OUT="$2"; ISA="$3"; PARTS=" ${4:-base cuda rocm} "
STAGE="$OUT/stage"
TOP="curcuma-$ISA"
rm -rf "$STAGE"; mkdir -p "$STAGE/base/$TOP" "$OUT"

# Libraries that must come from the target system (glibc and the loader).
SYSTEM='^(libc|libm|libdl|librt|libpthread|libutil|libresolv|libnsl|libcrypt|ld-linux-x86-64|linux-vdso)\.so'
# In the base archive of every build (plugin packed without the base, see [parts]).
BASE_SHIPS='^(libstdc\+\+|libgcc_s|libgomp|libgfortran|libquadmath|libmkl_)'
[[ "$PARTS" == *" base "* ]] && BASE_SHIPS='^$'

# bundle <dir>: copy every non-glibc library the files in <dir> need, unless the base
# directory already has it.
bundle() {
    local dir="$1"
    for round in 1 2 3; do
        for f in "$dir"/*.so* "$dir/curcuma"; do
            [ -e "$f" ] || continue
            ldd "$f" | awk '/=> \//{print $3}' | while read -r lib; do
                base=$(basename "$lib")
                [[ "$base" =~ $SYSTEM ]] && continue
                [[ "$base" =~ $BASE_SHIPS ]] && continue
                [ -e "$STAGE/base/$TOP/$base" ] || [ -e "$dir/$base" ] || cp -L "$lib" "$dir/$base"
            done
        done
    done
}

if [[ "$PARTS" == *" base "* ]]; then
cp "$BUILD/curcuma" "$STAGE/base/$TOP/"
bundle "$STAGE/base/$TOP"

# oneMKL (USE_MKL builds): libmkl_core dlopens its CPU-specific kernels (def, mc3, avx2, avx512,
# avx10 and the vml_* set) by absolute path from its own directory, which ldd does not show. They
# are copied next to it, and the licence goes with them (Intel Simplified Software License:
# redistribution of the unmodified binaries with the notice and terms).
MKL_CORE=$(ldd "$STAGE/base/$TOP/curcuma" | awk '/libmkl_core/{print $3}')
if [ -n "$MKL_CORE" ]; then
    MKL_LIB=$(dirname "$(readlink -f "$MKL_CORE")")
    for f in "$MKL_LIB"/libmkl_{def,mc3,avx,avx2,avx512,avx10}.so.[0-9]* "$MKL_LIB"/libmkl_vml_*.so.[0-9]*; do
        if [ -e "$f" ]; then cp -L "$f" "$STAGE/base/$TOP/"; fi
    done
    LIC=$(find "$MKL_LIB/.." -path '*licensing*' -name license.txt | head -n1)
    [ -n "$LIC" ] || { echo "oneMKL license.txt not found; it has to ship with the libraries"; exit 1; }
    mkdir -p "$STAGE/base/$TOP/licenses/oneMKL"
    cp "$LIC" "$(dirname "$LIC")/third-party-programs.txt" "$STAGE/base/$TOP/licenses/oneMKL/"
    du -ch "$STAGE/base/$TOP"/libmkl_* | tail -n1
fi
fi

for b in cuda rocm; do
    [[ "$PARTS" == *" $b "* ]] && [ -f "$BUILD/libcurcuma_$b.so" ] || continue
    d="$STAGE/$b/$TOP"; mkdir -p "$d"
    cp "$BUILD/libcurcuma_$b.so" "$d/"
    bundle "$d"
done

# rocBLAS kernels (RDNA only; the gfx9 kernels are the bulk of the library and unused).
if [ -d "$STAGE/rocm/$TOP" ] && [ -d /opt/rocm/lib/rocblas/library ]; then
    mkdir -p "$STAGE/rocm/$TOP/rocblas"
    cp -r /opt/rocm/lib/rocblas/library "$STAGE/rocm/$TOP/rocblas/"
    rm -f "$STAGE"/rocm/"$TOP"/rocblas/library/*gfx9* "$STAGE"/rocm/"$TOP"/rocblas/library/*gfx8* "$STAGE"/rocm/"$TOP"/rocblas/library/*gfx7*
fi

# The MKL libraries keep their headers: the licence forbids modifying them, and they need no RUNPATH
# (curcuma has all three linked MKL libraries as direct dependencies, see above for the rest).
for f in "$STAGE"/*/"$TOP"/*.so* "$STAGE/base/$TOP/curcuma"; do
    [ -e "$f" ] || continue
    case "$(basename "$f")" in libmkl_*) continue;; esac
    patchelf --set-rpath '$ORIGIN' "$f" 2>/dev/null || true
done

[ -e "$STAGE/base/$TOP/curcuma" ] && tar -C "$STAGE/base" -czf "$OUT/curcuma-linux-$ISA.tar.gz" "$TOP"
for b in cuda rocm; do
    [ -d "$STAGE/$b" ] && tar -C "$STAGE/$b" -czf "$OUT/curcuma-plugin-$b-$ISA.tar.gz" "$TOP"
done
for d in "$STAGE"/*; do du -sh "$d"; done
du -ah "$STAGE" | sort -rh | head -n 12 || true
ls -l "$OUT"/*.tar.gz
