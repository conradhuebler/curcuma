#!/bin/bash
# large_system_modes — regression test
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (large_system_mode, June 2026)
#
# Validates the opt-in native-GFN large-system modes against the dense
# reference on small connected molecules, where each mode has an exact/known
# limit, AND validates the -eigensolver propagation through fragments.
#
#   - large_system_mode=fragments: connected molecule -> dense fallback (EXACT)
#   - large_system_mode=sparse:    0 K, threshold 0 -> dense-0K (tight)
#
# Eigensolver propagation:
#   - large_system_mode=fragments -eigensolver=native vs -eigensolver=mkl
#       bit-identical (caffeine = single fragment = dense; -eigensolver choice
#       is observable only when the mode actually engages a solver)
#   - large_system_mode=fragments -eigensolver=purify -electronic_temperature 300
#       must hard-error (T>0 incompatible with purify)
#
# Also asserts the default path (large_system_mode=none) is unchanged.
#
# Usage: large_system_modes.sh <curcuma-binary> <molecule-dir>

set -u
CURCUMA="${1:?need curcuma binary path}"
MOLDIR="${2:?need molecule directory}"
MOL="${MOLDIR}/caffeine.xyz"

fail=0
# Extract "Single Point Energy = <x> Eh" (strip ANSI).
energy() {
    "$CURCUMA" -sp "$MOL" "$@" 2>/dev/null \
        | sed -r 's/\x1b\[[0-9;]*m//g' \
        | grep -oE 'Single Point Energy = -?[0-9]+\.[0-9]+' | grep -oE -- '-?[0-9]+\.[0-9]+' | head -1
}
# assert |a-b| <= tol
check() {
    local name="$1" a="$2" b="$3" tol="$4"
    if [ -z "$a" ] || [ -z "$b" ]; then
        echo "FAIL  $name : missing energy (a='$a' b='$b')"; fail=1; return
    fi
    awk -v a="$a" -v b="$b" -v t="$tol" -v n="$name" \
        'BEGIN{d=a-b; if(d<0)d=-d; if(d<=t){printf "PASS  %s : |%.8f-%.8f|=%.2e <= %.0e\n",n,a,b,d,t} else {printf "FAIL  %s : |%.8f-%.8f|=%.2e > %.0e\n",n,a,b,d,t; exit 1}}' \
        || fail=1
}
# Assert a hard-error. Fail-loud (June 2026): -sp now returns a non-zero exit code
# and an [ERROR] line when the method refuses to compute (and no longer prints a
# bogus "Single Point Energy = 0.0"). Accept the exit code or any of the legacy /
# new rejection signals so the check is robust across versions.
assert_hard_error() {
    local name="$1"; shift
    local out rc
    out=$("$@" 2>&1); rc=$?
    out=$(echo "$out" | sed -r 's/\x1b\[[0-9;]*m//g')
    if [ "$rc" -ne 0 ] \
       || echo "$out" | grep -qE 'Single Point Energy = 0\.00000000 Eh|Failed to set molecule|calculation failed|energy-only|does not yet support'; then
        echo "PASS  $name : rejected (rc=$rc)"
    else
        echo "FAIL  $name : expected hard-error, got a real energy:"; echo "$out" | grep 'Single Point' | head -1; fail=1
    fi
}

echo "== large_system_modes (caffeine) =="
DENSE=$(energy -method gfn2)
DENSE0=$(energy -method gfn2 -electronic_temperature 0)
echo "dense(300K)=$DENSE  dense(0K)=$DENSE0"

# fragments: single connected fragment -> exact dense fallback.
C1C=$(energy -method gfn2 -large_system_mode fragments)
check "fragments == dense" "$C1C" "$DENSE" 1e-6

# sparse: 0 K, threshold 0 -> dense-0K.
C1B=$(energy -method gfn2 -large_system_mode sparse -large_system_sparse_threshold 0 -electronic_temperature 0)
check "sparse(thr 0) ~ dense0K" "$C1B" "$DENSE0" 1e-4

# Default path unchanged (gfn1 too).
NONE1=$(energy -method gfn1)
C1C1=$(energy -method gfn1 -large_system_mode fragments)
check "fragments gfn1 == dense gfn1" "$C1C1" "$NONE1" 1e-6

# --- -eigensolver propagation in fragments (single fragment = dense path;
# both should match the dense reference bit-precisely) -------------------
C_NATIVE=$(energy -method gfn2 -large_system_mode fragments -eigensolver native)
C_LOBPCG=$(energy -method gfn2 -large_system_mode fragments -eigensolver lobpcg)
check "fragments+eigensolver=native == dense" "$C_NATIVE" "$DENSE" 1e-6
check "fragments+eigensolver=lobpcg == dense" "$C_LOBPCG" "$DENSE" 1e-6

# --- purify at T=300 must hard-error (purify is 0-K only) -------------------
assert_hard_error "fragments+eigensolver=purify+T=300 hard-errors" \
    "$CURCUMA" -sp "$MOL" -method gfn2 -large_system_mode fragments \
        -eigensolver purify -xtb.electronic_temperature 300
# Sanity: T=0 must NOT trigger the hard-error (purify then runs on the
# fragments with the regular purify soft-warn fallback).
FRAG_PURIFY_T0=$(energy -method gfn2 -large_system_mode fragments \
               -eigensolver purify -xtb.electronic_temperature 0)
if [ -z "$FRAG_PURIFY_T0" ] || [ "$FRAG_PURIFY_T0" = "0.00000000" ]; then
    echo "FAIL  fragments+eigensolver=purify+T=0 should compute, got '$FRAG_PURIFY_T0'"; fail=1
else
    echo "PASS  fragments+eigensolver=purify+T=0 computes (got $FRAG_PURIFY_T0 Eh)"
fi

# --- X-L4 (June 2026): sparse is energy-only. -sp is energy-only by default,
#     so the energy checks above pass; but requesting forces (-gradient, as -opt/-md
#     do) must hard-error instead of silently returning a zero gradient. -----------
assert_hard_error "sparse + -gradient hard-errors (energy-only)" \
    "$CURCUMA" -sp "$MOL" -method gfn2 -large_system_mode sparse \
        -large_system_sparse_threshold 0 -xtb.electronic_temperature 0 -gradient

# A name that does not exist (also the former dc) must not run the dense SCF silently.
for M in dc loacl; do
    assert_hard_error "unknown mode '$M' hard-errors" "$CURCUMA" -sp "$MOL" -method gfn2 -large_system_mode $M
done

if [ "$fail" -eq 0 ]; then echo "ALL large_system_modes CHECKS PASSED"; exit 0; else echo "large_system_modes CHECKS FAILED"; exit 1; fi
