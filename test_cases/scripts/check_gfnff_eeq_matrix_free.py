#!/usr/bin/env python3
"""GFN-FF on the CPU: EEQ product without a stored matrix (-gfnff.eeq_matrix_free), also in FP32 (with -gfnff.eeq_fp32).
Claude Generated (Dec 2026)

usage: check_gfnff_eeq_matrix_free.py <curcuma> <structure.xyz>
Energy and gradient against the stored FP64 matrix, with the instruction set of the processor, AVX2 and plain code.
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

NUMBER = re.compile(r"-?\d+\.\d+(?:[eE][-+]?\d+)?")


def run(binary, xyz, flags, simd):
    with tempfile.TemporaryDirectory() as d:
        shutil.copy(xyz, os.path.join(d, "m.xyz"))
        env = dict(os.environ, CURCUMA_SIMD=simd)
        r = subprocess.run([binary, "-sp", "m.xyz", "-method", "gfnff", "-threads", "2", "-no_bmt", "-dump_gradient", "g.txt",
                            "-verbosity", "2", "-solve_method", "ppcg"] + flags, cwd=d, env=env, capture_output=True, text=True, timeout=300)
        path = os.path.join(d, "g.txt")
        if r.returncode or not os.path.exists(path):
            sys.exit(f"run failed ({flags}, {simd}): {r.stdout[-800:]}{r.stderr[-800:]}")
        both = "no stored matrix, CG products in FP32" in r.stdout + r.stderr
        return [float(x) for x in NUMBER.findall(open(path).read())], both


def main():
    binary, xyz = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
    free = ["-gfnff.eeq_matrix_free", "true"]
    both = free + ["-gfnff.eeq_fp32", "true"]
    jobs = [("stored FP64", [], ""), ("matrix-free FP64", free, ""), ("matrix-free FP32", both, ""),
            ("matrix-free FP32, AVX2", both, "avx2"), ("matrix-free FP32, plain", both, "plain")]
    with ThreadPoolExecutor(2) as pool:
        results = list(pool.map(lambda j: run(binary, xyz, j[1], j[2]), jobs))
    ref, bad = results[0][0], 0
    for (name, flags, _), (values, used) in zip(jobs[1:], results[1:]):
        diff = max(abs(a - b) for a, b in zip(ref, values)) if len(ref) == len(values) and len(ref) > 3 else 1.0
        ok = diff < 1e-9 and used == (flags == both)
        bad += not ok
        print(f"{name:28s} largest difference of the gradient file {diff:.1e} {'ok' if ok else 'FAIL'}")
    print("ALL MATRIX-FREE EEQ CHECKS PASSED" if not bad else f"{bad} failed")
    return bad != 0


if __name__ == "__main__":
    sys.exit(main())
