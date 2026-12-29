#!/usr/bin/env python3
# Claude Generated (Dec 2026)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
"""gfn1 and gfn2 on Intel GPUs: energy and gradient of -gpu sycl against the CPU, SCF threshold 1e-9.

Modes:  sp        closed and open shells, d and heavy elements, charged systems, up to 231 atoms
        options   solvation, spin polarisation, FP64 only, SCF guess
        open      cations, anions and triplets of 173 and 325 atoms (steps with fractional occupations), one of them against differences
        spin      spin polarisation, cation and triplet of 173 atoms; fails when no rotation step runs
        periodic  water box with a cell
        md        short MD, potential energy per step
        pattern_gfn2, pattern_gfn1    products on the screened pair pattern (2910 atoms) against full ones, single point and MD, with two GPUs also on both
        tight     buffers released early and no Cholesky factor (default for molecules near the memory limit) against the normal path, 648 atoms
        molecules first SCF step from the orbitals of the single molecules against a full solve, HOMO-LUMO gap against the CPU, 648 atoms
        distributed orbitals split over the cards, no dense matrix (CURCUMA_GPU_SPLIT), on one and two cards against the normal path, 648 atoms
        pieces    start from pieces of one large molecule (divide and conquer), dense and split orbitals, against full solves
        host_integrals    the integral build of the device fails (fault injection): the result with host integrals against the CPU
        fd        gradient of the device against central differences of its own energy
        series_gfn2, series_gfn1    one calculator over 16 geometries against fresh ones (test_xtb_gpu_series)

Usage: check_xtb_sycl.py <curcuma-binary> <test_cases/structures> <mode> [test_xtb_gpu_series]      exit 77 = skipped
"""
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
import time

import check_gfnff_sycl as c

c.GRAD_LIMIT = 2e-8    # Eh/Angstrom, follows the SCF threshold
TIGHT = ["-scf_threshold", "1e-9"]
SP = [("small/water.xyz", []), ("small/iodomethane.xyz", []), ("small/methylene-triplet.xyz", ["-spin", "2"]),
      ("small/water-cation.xyz", ["-charge", "1", "-spin", "1"]), ("small/hydrogen-sulfide.d-shell-validation.xyz", []),
      ("small/caesium-iodide.xyz", []), ("medium/caffeine.xyz", []), ("clusters/water8-cluster.xyz", []),
      ("clusters/macrocycle-bgal.xyz", [])]


def shift_atoms(path, width=0.05):
    """Moves every atom off the grid. On the grid many pairs are exactly half an edge apart; there the multipole sum of gfn2, whose images are
    counted from the nearest one, has a kink and rounding decides which of two gradients (2e-5 Eh/Angstrom apart) comes out."""
    rng = random.Random(11)
    with open(path) as fh:
        lines = fh.read().split("\n")
    for i in range(2, 2 + int(lines[0])):
        e, *x = lines[i].split()
        lines[i] = " ".join([e] + [f"{float(v) + rng.uniform(-width, width):.8f}" for v in x])
    with open(path, "w") as fh:
        fh.write("\n".join(lines))


def fd(name, binary, xyz, common, count=6, h=0.002):
    """Central differences of the assembled energy, `count` random components."""
    args = ["-gpu", c.BACKEND, "-gpu_strict", "true"] + TIGHT + common
    _, g = c.run(binary, xyz, args)
    lines = open(xyz).read().splitlines()
    rng, worst = random.Random(3), 0.0
    for _ in range(count):
        a, k = rng.randrange(len(g)), rng.randrange(3)
        e = []
        for s in (1, -1):
            w = lines[2 + a].split()
            w[1 + k] = f"{float(w[1 + k]) + s * h:.10f}"
            with tempfile.NamedTemporaryFile("w", suffix=".xyz", delete=False) as t:
                t.write("\n".join(lines[:2 + a] + [" ".join(w)] + lines[3 + a:]) + "\n")
            e.append(c.run(binary, t.name, args)[0])
            os.unlink(t.name)
        worst = max(worst, abs((e[0] - e[1]) / (2 * h) - g[a][k]))
    ok = worst <= 1e-5     # the printed energy has 8 decimals: 2.5e-6 from rounding alone
    print(f"FD {name}: max |dE/dx - g| = {worst:.1e} Eh/A {'ok' if ok else 'FAIL'}")
    return ok


# Variants of variants(): name, environment, options, trace that must appear on stderr
PATTERN = [("full", {"CURCUMA_GPU_PATTERN_PRODUCTS": "0"}, [], None),
           ("pattern", {"CURCUMA_GPU_PATTERN_PRODUCTS": "1"}, [], r"pattern products used()"),
           ("two cards", {"CURCUMA_GPU_PATTERN_PRODUCTS": "1", "CURCUMA_GPU_TWO_CARDS": "1"}, [], r"second card: (\d+) products")]
SCREENED = ["-gpu_sparse_integrals", "on"]
TIGHT_MEMORY = [("full", {"CURCUMA_GPU_TIGHT_MEMORY": "0"}, SCREENED, None),
                ("tight memory", {"CURCUMA_GPU_TIGHT_MEMORY": "1"}, SCREENED, r"S from the pair list()"),
                ("tight memory, full solves", {"CURCUMA_GPU_TIGHT_MEMORY": "1"}, SCREENED + ["-scf_pseudo_diag_max_steps", "2"],
                 r"Cholesky factor built again()")]
MOLECULES = [("full solve", {"CURCUMA_GPU_FRAG_START": "0"}, [], None),
             ("start from molecules", {"CURCUMA_GPU_FRAG_START": "500"}, [], r"start from (\d+) molecules")]

SPLIT = [("one card, dense orbitals", {"CURCUMA_GPU_SPLIT": "0"}, SCREENED, None),
         ("split orbitals, one card", {"CURCUMA_GPU_SPLIT": "1"}, SCREENED, r"split FP64 step()"),
         ("split orbitals, two cards", {"CURCUMA_GPU_SPLIT": "2"}, SCREENED, r"split card 1: rows (\d+)")]

PIECES = [("full solve", {"CURCUMA_GPU_FRAG_START": "0"}, SCREENED, None),
          ("start from pieces", {}, SCREENED, r"start from (\d+) pieces"),
          ("start from pieces, split orbitals", {"CURCUMA_GPU_SPLIT": "2"}, SCREENED, r"split first step()")]


def gap(m, binary, xyz):
    """HOMO-LUMO gap in eV, CPU against the rotation steps of the device with both starts."""
    out = []
    for env, args in (({}, []), ({"CURCUMA_GPU_FRAG_START": "0"}, ["-gpu", c.BACKEND]), ({"CURCUMA_GPU_FRAG_START": "500"}, ["-gpu", c.BACKEND])):
        with tempfile.TemporaryDirectory() as tmp:
            shutil.copy(xyz, os.path.join(tmp, "m.xyz"))
            p = subprocess.run([binary, "-sp", "m.xyz", "-method", m, "-no_bmt", "-verbosity", "3", "-threads", "4"] + args, cwd=tmp, capture_output=True,
                               text=True, timeout=300, env={**os.environ, **env})
        found = re.findall(r"HOMO = .*gap = +([0-9.]+) eV", re.sub(r"\x1b\[[0-9;]*m", "", p.stdout))
        out.append(float(found[-1]) if found else float("nan"))
    ok = all(abs(x - out[0]) <= 5e-3 for x in out)
    print(f"{m} gap CPU {out[0]} eV, device {out[1]} (full solve first), {out[2]} (start from molecules) {'ok' if ok else 'FAIL'}")
    return ok


def variants(m, binary, xyz, table):
    """Single point and MD of each variant against the first one. Fails when the trace of a variant is missing (it did not run)."""
    ref, good = None, True
    for name, env, extra, trace in table:
        with tempfile.TemporaryDirectory() as tmp:
            t0 = time.time()
            shutil.copy(xyz, os.path.join(tmp, "m.xyz"))
            p = subprocess.run([binary, "-md", "m.xyz", "-method", m, "-gpu", c.BACKEND, "-gpu_strict", "true", "-no_bmt", "-verbosity", "2", "-threads", "4",
                                "-md.max_time", "1", "-md.time_step", "1", "-md.seed", "1"] + extra, cwd=tmp, capture_output=True, text=True, timeout=300,
                               env={**os.environ, "CURCUMA_PSEUDO_TRACE": "1", **env})
            if "only one visible" in p.stderr:
                print("one GPU visible: two cards not tested")
                break
            t1 = time.time()
            keep = {k: os.environ.get(k) for k in env}
            os.environ.update(env)
            e1, g = c.run(binary, xyz, ["-gpu", c.BACKEND, "-gpu_strict", "true"] + TIGHT + extra)
            for k, v in keep.items():
                os.environ.pop(k) if v is None else os.environ.update({k: v})
        out = re.sub(r"\x1b\[[0-9;]*m", "", p.stdout)
        e = [e1] + [float(x) for x in re.findall(r"Final Energy: +(-[0-9.]+)", out)]
        used = sum(int(x or 1) for x in re.findall(trace, p.stderr)) if trace else 1
        if ref is None:
            ref = (e, g)
        de = max(abs(a - b) for a, b in zip(e, ref[0]))
        dg = max(abs(x - y) for a, b in zip(g, ref[1]) for x, y in zip(a, b))
        ok = p.returncode == 0 and len(e) >= 2 and len(e) == len(ref[0]) and de <= 2e-6 and dg <= 2 * c.GRAD_LIMIT and used > 0
        print(f"{m} {name}: {len(e)} energies, max |dE| = {de:.1e} Eh, max |dG| = {dg:.1e} Eh/A, used {used}, MD {t1 - t0:.0f} s, gradient {time.time() - t1:.0f} s {'ok' if ok else 'FAIL'}")
        good = good and ok
    return good


def main():
    if len(sys.argv) < 4:
        print(__doc__)
        return 2
    binary, root, mode = os.path.abspath(sys.argv[1]), sys.argv[2], sys.argv[3]
    if not os.path.exists(os.path.join(os.path.dirname(binary), f"libcurcuma_{c.BACKEND}.so")):
        print("SKIP: no SYCL plugin next to the binary")
        return 77
    path = lambda f: os.path.abspath(os.path.join(root, f))
    if subprocess.run([binary, "-sp", path("small/water.xyz"), "-method", "gfn2", "-gpu", c.BACKEND, "-gpu_strict", "true", "-no_bmt"],
                      capture_output=True, cwd=tempfile.gettempdir()).returncode == 3:
        print("SKIP: no usable Intel GPU")
        return 77
    if mode in ("series_gfn2", "series_gfn1"):
        return subprocess.run([os.path.abspath(sys.argv[4]), c.BACKEND, path("bulk/peo201-chain.xyz"), "16", mode[7:]]).returncode
    res = []
    for m in ("gfn2", "gfn1"):
        c.METHOD = m
        sp = lambda n, f, o: res.append(c.compare(f"{m} {n}", binary, f, [], TIGHT + o))
        if mode == "sp":
            for f, o in SP:
                sp(os.path.basename(f), path(f), o)
            sp("216 waters (early pseudo-diagonalisation, n > 1000)", path("bulk/water216-box.sc-s1.xyz"), [])
            # fewer than four threads: the solver of syclrt_eig.h, with its split divide and conquer, from n = 512 on
            sp("216 waters, two threads (own eigensolver)", path("bulk/water216-box.sc-s1.xyz"), ["-threads", "2"])
        elif mode == "open":
            small, large = "clusters/jl22-bgal.conf6.xyz", "large/polystyrene20.gfnff-min.xyz"
            cation, anion, triplet = ["-charge", "1", "-spin", "1"], ["-charge", "-1", "-spin", "1"], ["-spin", "2"]
            for n, f, o in (("173 cation", small, cation), ("173 anion", small, anion), ("173 triplet", small, triplet),
                            ("325 cation", large, cation), ("325 triplet", large, triplet)):
                sp(n, path(f), o)
            res.append(fd(f"{m} 173 cation", binary, path(small), cation, 3))
        elif mode == "spin":     # rotation steps for each spin (XtbGpuContext::spinChannelSolve)
            f, pol = path("clusters/jl22-bgal.conf6.xyz"), ["-xtb.spin_polarization", "true"]
            cation, triplet = ["-charge", "1", "-spin", "1"] + pol, ["-spin", "2"] + pol
            for n, o in (("cation", cation), ("triplet", triplet), ("cation, screened", cation + ["-gpu_sparse_integrals", "on"]),
                         ("triplet, FP64", triplet + ["-scf_mixed_precision", "false"])):
                sp("173 " + n + ", spin polarisation", f, o)
            res.append(fd(f"{m} 173 triplet, spin polarisation", binary, f, triplet, 3))
            _, g_cpu = c.run(binary, f, TIGHT + cation)
            os.environ["CURCUMA_GPU_HOST_GRADIENT"] = "1"     # needs P, Pm and the orbitals of both spins on the host
            _, g_host = c.run(binary, f, ["-gpu", c.BACKEND] + TIGHT + cation)
            del os.environ["CURCUMA_GPU_HOST_GRADIENT"]
            dev = max(abs(x - y) for a, b in zip(g_cpu, g_host) for x, y in zip(a, b))
            print(f"{m} gradient on the host from the orbitals of the card: max |dG| = {dev:.1e} Eh/A {'ok' if dev <= 1e-8 else 'FAIL'}")
            res.append(dev <= 1e-8)
            out = subprocess.run([binary, "-sp", f, "-method", m, "-gpu", c.BACKEND, "-no_bmt"] + triplet, capture_output=True, text=True,
                                 cwd=tempfile.gettempdir(), env={**os.environ, "CURCUMA_PSEUDO_TRACE": "1"})
            steps = out.stderr.count("fractional step: core") + out.stderr.count("pseudo step taken")
            print(f"{m} rotation steps: {steps} {'ok' if steps > 0 else 'FAIL'}")
            res.append(steps > 0)
        elif mode == "options":
            f = path("medium/caffeine.xyz")
            for o in (["-solvent_model", "alpb", "-solvent", "water"], ["-solvent_model", "gbsa", "-solvent", "water"],
                      ["-xtb.solvent_model", "cosmo", "-solvent", "water"], ["-scf_mixed_precision", "false"], ["-scf_guess", "h0"]):
                sp("caffeine " + " ".join(o), f, o)
            # solvation above 250 basis functions: gfn1 with ALPB on the resident loop, else the gfn2 potential of the card plus terms of the host
            f, cation = path("clusters/jl22-bgal.conf6.xyz"), ["-charge", "1", "-spin", "1"]
            for n, o in (("ALPB", ["-solvent", "water"]), ("ALPB cation", ["-solvent", "water"] + cation), ("CPCM", ["-solvent", "water", "-solvent_model", "cpcm"]),
                         ("ALPB cation, spin polarisation", ["-solvent", "water", "-xtb.spin_polarization", "true"] + cation)):
                sp("173 " + n, f, o)
            for o in ("on", "off"):   # both kernel sets in the screened storage; off is the default on CUDA
                sp(f"macrocycle, screened, pair kernels {o}", path("clusters/macrocycle-bgal.xyz"), ["-gpu_pair_kernels", o, "-gpu_sparse_integrals", "on"])
            # small gap: the LUMO occupation is above 1e-12, W must still take the occupied block of the pseudo step only
            for m in ("caesium-iodide", "caffeine"):
                sp(m + ", FP64 pseudo-diagonalisation", path(("small/" if m != "caffeine" else "medium/") + m + ".xyz"), ["-scf_pseudo_diag_fp64", "true"])
            sp("triplet methylene, spin polarisation", path("small/methylene-triplet.xyz"),
               ["-spin", "2", "-xtb.spin_polarization", "true"])
        elif mode == "periodic":
            cell, tmp = c.water_box(4)
            shift_atoms(cell)
            sp("64 waters with a cell", cell, [])
            sp("64 waters with a cell, FP64 rotation steps asked for", cell, ["-scf_pseudo_diag_fp64", "true"])
            shutil.rmtree(tmp, ignore_errors=True)
        elif mode == "md":
            res.append(c.md(f"{m} caffeine", binary, path("medium/caffeine.xyz"), [], 10, TIGHT))
            res.append(c.md(f"{m} jl22-bgal", binary, path("clusters/jl22-bgal.conf6.xyz"), [], 5, TIGHT))
            res.append(c.md(f"{m} jl22-bgal, ALPB water", binary, path("clusters/jl22-bgal.conf6.xyz"), [], 5, TIGHT + ["-solvent", "water"]))
        elif mode.startswith("pattern"):
            if m not in mode:
                continue
            res.append(variants(m, binary, path("bulk/peo201-water500.xyz"), PATTERN))
        elif mode == "tight":
            res.append(variants(m, binary, path("bulk/water216-box.sc-s1.xyz"), TIGHT_MEMORY))
        elif mode == "distributed":   # one GPU visible: both shares on the same card
            res.append(variants(m, binary, path("bulk/water216-box.sc-s1.xyz"), SPLIT))
        elif mode == "pieces":        # one molecule of 1410 atoms
            res.append(variants(m, binary, path("bulk/peo201-chain.xyz"), PIECES))
        elif mode == "host_integrals":
            os.environ["CURCUMA_GPU_FAIL_INTS"] = "1"
            for f in ("medium/caffeine.xyz", "clusters/jl22-bgal.conf6.xyz"):
                e0, g0 = c.run(binary, path(f), TIGHT)
                e1, g1 = c.run(binary, path(f), ["-gpu", c.BACKEND] + TIGHT)     # not strict: the fallback is the subject
                dg = max(abs(x - y) for a, b in zip(g0, g1) for x, y in zip(a, b))
                ok = abs(e0 - e1) <= 1e-7 and dg <= c.GRAD_LIMIT
                print(f"{m} {os.path.basename(f)}, host integrals: dE = {e1 - e0:.1e} Eh, max |dG| = {dg:.1e} Eh/A {'ok' if ok else 'FAIL'}")
                res.append(ok)
            del os.environ["CURCUMA_GPU_FAIL_INTS"]
        elif mode == "molecules":
            res.append(variants(m, binary, path("bulk/water216-box.sc-s1.xyz"), MOLECULES))
            res.append(gap(m, binary, path("bulk/water216-box.sc-s1.xyz")))
        elif mode == "fd":
            res.append(fd(f"{m} caffeine", binary, path("medium/caffeine.xyz"), []))
            res.append(fd(f"{m} iodomethane", binary, path("small/iodomethane.xyz"), []))
        else:
            print(__doc__)
            return 2
    return 0 if all(res) else 1


if __name__ == "__main__":
    sys.exit(main())
