#!/usr/bin/env python3
"""-qm.ri_k_local: local RI-K with a selection fixed after the first builds, against the dense RI-JK.
Claude Generated (Nov 21 2026; AI-generated, machine-tested only). Code: qm_ri.cpp section 4g, doc: docs/QM_RI_LOCALK_2026-11.md.

Modes (--check), all at -qm.ri jk, HF unless stated, -qm.scf_threshold --scf-threshold (1e-10), 4 threads:
  default    no flag vs -qm.ri_k_local false: every printed SCF line identical, the local path is not named in the log.
  keepall    -qm.ri_k_tau 0 (every block kept): the kernel check line of the first local build
             (CURCUMA_QM_RI_LOCALK_CHECK=1) reports max|K~ - Kref| and max|K~ - Kdense| <= --tol-k (1e-12), max|J - Jref| <= --tol-j, max|dg| <=
             --tol-k; |E - E(dense RI-JK)| <= --tol (1e-10 Eh); iterations equal.
  select     -qm.ri_k_tau --tau: the same check line with a real selection (blocks_kept < 1 required with --need-drop):
             max|K~ - Kref| <= --tol-k, where Kref is the plain sum of X X^T with the unselected blocks set to zero.
             keepall and select also read the 'dense check' line (Nov 23 2026): the first dense build of the run through
             the staged X step (localKDense) against buildStoredBlocked, max|dK| <= --tol-k, max|dJ| <= --tol-j.
  energy     -qm.ri_k_tau --tau vs dense: |dE| <= --tol-atom Eh per atom (5e-7, the K4 limit of the project),
             iterations <= dense + 1, a local build was run; with --need-drop the selection must drop blocks.
             --method b3lyp runs the hybrid functional instead of HF.
  repeat     twice at 4 threads: SCF lines identical.
  threads    --threads 1,3,8 vs 4: |dE| <= 1e-9 Eh.
  fd         finite-difference statement of the assembled surface with the option on: -gradient -dump_gradient against
             the four-point central difference of the energies of displaced runs (their dump files: 17 digits, SCF
             at the tight gradient threshold) for --ncoord coordinates spread over the molecule, h = --h Angstrom. Prints the largest deviation; passes when it is <= --tol-fd (Eh/Angstrom). The analytic
             gradient is that of the DENSE RI energy at the local-K density; each displaced geometry makes its own
             selection. See the doc for what this measures.
  polish     -qm.ri_k_polish true (lever 3, Nov 22 2026) at -qm.ri_k_tau --tau against the dense RI-JK, both with
             -gradient: a local build ran and the polish line is printed, |dE| <= --tol-polish (1e-9 Eh), largest
             gradient component difference <= --tol-grad (2e-7 Eh/Angstrom), no gradient warning or refusal.
  --polish   adds -qm.ri_k_polish true to the runs of fd (the finite-difference gate of the polished surface) and of
             repeat.
  --loc / --blocks pass -qm.ri_k_loc / -qm.ri_k_blocks to every run with the switch (lever 1, Nov 21 2026).
  invalid    refusals: open shell, ri-mp2, b2plyp, -qm.ri j, -qm.ri off, -qm.ri_colcompact false, a negative tau, select
             iteration 0 fail loud; -gradient is refused at tau 1e-5 and returned with a warning at 1e-6, with
             -qm.ri_k_polish true it is returned at tau 1e-5 without either; -qm.ri_k_polish without the switch warns;
             a pure functional (pbe) runs and warns that the option has no effect.
Every run sets CURCUMA_QM_RI_LOCALK_FORCE=1: on molecules of this size the selection keeps nearly everything and the
engine would otherwise run the dense kernel (its own "not worth it" rule), which would test nothing.
Plain python3 (no numpy).
"""
import argparse, os, re, shutil, subprocess, sys, tempfile

ap = argparse.ArgumentParser()
ap.add_argument("--curcuma", required=True)
ap.add_argument("--xyz", required=True)
ap.add_argument("--check", required=True)
ap.add_argument("--basis", default="def2-SVP")
ap.add_argument("--method", default="hf")
ap.add_argument("--tau", default="1e-6")
ap.add_argument("--tol", type=float, default=1e-10)
ap.add_argument("--tol-k", type=float, default=1e-12)
ap.add_argument("--tol-j", type=float, default=1e-10)  # J of the local kernel (summed inside the batches since Nov 22 2026) vs sum_Q g_Q B^Q
ap.add_argument("--tol-atom", type=float, default=5e-7)
ap.add_argument("--tol-fd", type=float, default=1e-6)
ap.add_argument("--h", type=float, default=1e-3)
ap.add_argument("--ncoord", type=int, default=6)
ap.add_argument("--threads", default="1,3,8")
ap.add_argument("--need-drop", action="store_true")
ap.add_argument("--scf-threshold", default="1e-10")
ap.add_argument("--nthreads", type=int, default=4)
ap.add_argument("--loc", default="")     # -qm.ri_k_loc (lever 1, Nov 21 2026); empty = not passed (default boys since Nov 22 2026)
ap.add_argument("--blocks", default="")  # -qm.ri_k_blocks; empty = not passed (default group)
ap.add_argument("--polish", action="store_true")  # -qm.ri_k_polish true (lever 3, Nov 22 2026)
ap.add_argument("--tol-polish", type=float, default=1e-9)
ap.add_argument("--tol-grad", type=float, default=2e-7)
a = ap.parse_args()

BASE = ["-method", a.method, "-qm.basis", a.basis, "-qm.ri", "jk", "-qm.scf_threshold", a.scf_threshold, "-verbosity", "2", "-no_bmt"]
NAME = os.path.basename(a.xyz)
LK = ["-qm.ri_k_local", "true"]
if a.loc:
    LK += ["-qm.ri_k_loc", a.loc]
if a.blocks:
    LK += ["-qm.ri_k_blocks", a.blocks]
if a.polish:
    LK += ["-qm.ri_k_polish", "true"]


# one row of the SCF table (qm_scf_print.h) without its time column. Claude Generated (Dec 2026)
SCF_ROW = re.compile(r"\s\d+\s+-?\d+\.\d{10}(?:\s+\d\.\d\de[+-]\d+){3}")


def scf_rows(txt):
    return [m.group() for m in map(SCF_ROW.search, txt.splitlines()) if m]


def run(args, threads=None, env=None, base=None, xyz_text=None, dump=False):
    """One curcuma -sp call in its own directory; returns (rc, text, gradient rows or None, energy line of the dump)."""
    with tempfile.TemporaryDirectory() as tmp:
        geom = os.path.join(tmp, "mol.xyz")
        if xyz_text is None:
            shutil.copy(a.xyz, geom)
        else:
            open(geom, "w").write(xyz_text)
        cmd = [a.curcuma, "-sp", geom] + (BASE if base is None else base) + ["-qm.threads", str(threads or a.nthreads)] + args
        gfile = os.path.join(tmp, "g.txt")
        if dump:
            cmd += ["-gradient", "-dump_gradient", gfile]
        e = dict(os.environ)
        # the test molecules are small: without this the engine finds the dense kernel faster and runs it (exact)
        e["CURCUMA_QM_RI_LOCALK_FORCE"] = "1"
        if env:
            e.update(env)
        out = subprocess.run(cmd, capture_output=True, text=True, timeout=3000, cwd=tmp, env=e)
        grad = None
        if dump and os.path.exists(gfile):
            grad = open(gfile).read()
    return out.returncode, re.sub(r"\x1b\[[0-9;]*m", "", out.stdout + out.stderr), grad


def need(rc, txt, what):
    if rc != 0:
        print(txt[-3000:])
        sys.exit(f"{what}: curcuma exited with {rc}")


def energy(txt):
    ee = re.search(r"E_elec: (-?\d+\.\d+) Eh", txt)
    en = re.search(r"E_nn\s*: (-?\d+\.\d+) Eh", txt)
    if not ee or not en:
        print(txt[-3000:])
        sys.exit("no E_elec / E_nn in the output")
    return float(ee.group(1)) + float(en.group(1))


def scf_lines(txt):
    return scf_rows(txt) + [l for l in txt.splitlines() if "E_elec:" in l]


def iters(txt):
    return len(scf_rows(txt))


def stats(txt):
    """(local builds, blocks kept %) of the statistics line; exits when the local path did not run."""
    m = re.search(r"local RI-K tau \S+: (\d+) selection build\(s\), (\d+) local build\(s\), (\d+) refused.*?([0-9.]+) % of the blocks kept", txt)
    if not m or int(m.group(1)) != 1 or int(m.group(2)) == 0:
        print(txt[-3000:])
        sys.exit("the local RI-K path did not run (statistics line missing, or no local build)")
    return int(m.group(2)), float(m.group(4))


def checkline(txt):
    m = re.search(r"QM RI local-K check: .*blocks_kept=([0-9.]+) max\|K~-Kref\|=(\S+) max\|K~-Kdense\|=(\S+) max\|K\|=(\S+) max\|dg\|=(\S+) "
                  r"max\|J-Jref\|=(\S+)", txt)
    if not m:
        print(txt[-3000:])
        sys.exit("no 'QM RI local-K check' line (CURCUMA_QM_RI_LOCALK_CHECK=1)")
    return tuple(float(m.group(i)) for i in range(1, 7))


def denseline(txt):
    """max|K - Kblocked|, max|J - Jblocked| of the staged dense build (Nov 23 2026: the dense builds of a run with the
    switch take the X step of the local kernel; the line compares the first one with buildStoredBlocked)."""
    m = re.search(r"QM RI local-K dense check: .*max\|K-Kblocked\|=(\S+) max\|K\|=\S+ max\|J-Jblocked\|=(\S+)", txt)
    # the same comparison for a factor with negative columns, which the check makes up (no SCF of these tests has one)
    ms = re.search(r"QM RI local-K dense check, signed factor: .*max\|K-Kblocked\|=(\S+) max\|K\|=\S+ max\|J-Jblocked\|=(\S+)", txt)
    if not m or not ms:
        print(txt[-3000:])
        sys.exit("no 'QM RI local-K dense check' lines (CURCUMA_QM_RI_LOCALK_CHECK=1)")
    return max(float(m.group(1)), float(ms.group(1))), max(float(m.group(2)), float(ms.group(2)))


natoms = int(open(a.xyz).readline().split()[0])

if a.check == "default":
    rc0, t0, _ = run([])
    need(rc0, t0, "default run")
    rc1, t1, _ = run(["-qm.ri_k_local", "false"])
    need(rc1, t1, "-qm.ri_k_local false run")
    same = scf_lines(t0) == scf_lines(t1) and len(scf_lines(t0)) > 2
    clean = all("local RI-K" not in t for t in (t0, t1))
    ok = same and clean
    print(f"{NAME}: default and -qm.ri_k_local false SCF lines {'identical' if same else 'DIFFER'} ({len(scf_lines(t0))} lines), "
          f"local path {'not run' if clean else 'RAN'}  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check in ("keepall", "select"):
    tau = "0" if a.check == "keepall" else a.tau
    rc0, t0, _ = run([])
    need(rc0, t0, "dense run")
    rc1, t1, _ = run(LK + ["-qm.ri_k_tau", tau], env={"CURCUMA_QM_RI_LOCALK_CHECK": "1"})
    need(rc1, t1, "local run")
    nloc, kept = stats(t1)
    fk, dref, ddense, kmax, dg, dj = checkline(t1)
    dkd, djd = denseline(t1)
    d = energy(t1) - energy(t0)
    ok = dref <= a.tol_k and dg <= a.tol_k and dj <= a.tol_j and dkd <= a.tol_k and djd <= a.tol_j
    if a.check == "keepall":
        ok = ok and ddense <= a.tol_k and abs(d) <= a.tol and iters(t1) == iters(t0)
    elif a.need_drop:
        ok = ok and fk < 1.0
    print(f"{NAME}: tau {tau}: blocks kept {100 * fk:.2f} %, {nloc} local builds, max|K~-Kref| {dref:.2e}, max|K~-Kdense| {ddense:.2e}, "
          f"max|dg| {dg:.2e} (tol {a.tol_k:.0e}), max|J-Jref| {dj:.2e} (tol {a.tol_j:.0e}), staged dense build vs blocked max|dK| {dkd:.2e} max|dJ| {djd:.2e}, E - E(dense) {d:+.3e} Eh, iterations {iters(t1)} ({iters(t0)})  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "energy":
    rc0, t0, _ = run([])
    need(rc0, t0, "dense run")
    rc1, t1, _ = run(LK + ["-qm.ri_k_tau", a.tau])
    need(rc1, t1, "local run")
    nloc, kept = stats(t1)
    d = energy(t1) - energy(t0)
    ok = abs(d) / natoms <= a.tol_atom and iters(t1) <= iters(t0) + 1 and (kept < 100.0 or not a.need_drop)
    print(f"{NAME} {a.method}/{a.basis}: tau {a.tau}: blocks kept {kept:.1f} %, E - E(dense) {d:+.3e} Eh = {d / natoms:+.2e} per atom "
          f"(tol {a.tol_atom:.0e}), iterations {iters(t1)} (dense {iters(t0)}), {nloc} local builds  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "repeat":
    rc0, t0, _ = run(LK + ["-qm.ri_k_tau", a.tau])
    need(rc0, t0, "first run")
    rc1, t1, _ = run(LK + ["-qm.ri_k_tau", a.tau])
    need(rc1, t1, "second run")
    stats(t0)
    same = scf_lines(t0) == scf_lines(t1)
    print(f"{NAME}: local RI-K at 4 threads twice: SCF lines {'identical' if same else 'DIFFER'}  {'ok' if same else 'FAIL'}")
    sys.exit(0 if same else 1)

if a.check == "threads":
    rc, t4, _ = run(LK + ["-qm.ri_k_tau", a.tau], threads=4)
    need(rc, t4, "4 threads")
    e4, worst = energy(t4), 0.0
    for t in a.threads.split(","):
        rc, txt, _ = run(LK + ["-qm.ri_k_tau", a.tau], threads=int(t))
        need(rc, txt, f"{t} threads")
        stats(txt)
        worst = max(worst, abs(energy(txt) - e4))
    ok = worst <= 1e-9
    print(f"{NAME}: local RI-K at threads {a.threads} vs 4: max|dE| {worst:.2e} (tol 1e-9)  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "polish":
    def dumped(text):
        e, g = None, []
        for line in text.splitlines():
            if line.startswith("# energy"):
                e = float(line.split()[2])
            elif not line.startswith("#") and line.strip():
                g.append([float(x) for x in line.split()])
        return e, g

    rc0, t0, g0 = run([], dump=True)
    need(rc0, t0, "dense run")
    rc1, t1, g1 = run(LK + ["-qm.ri_k_polish", "true", "-qm.ri_k_tau", a.tau], dump=True)
    need(rc1, t1, "polished run")
    nloc, kept = stats(t1)
    if g0 is None or g1 is None:
        sys.exit("no gradient dump")
    (e0, gr0), (e1, gr1) = dumped(g0), dumped(g1)
    dg = max(abs(x - y) for r0, r1 in zip(gr0, gr1) for x, y in zip(r0, r1))
    m = re.search(r"local RI-K polish: local builds up to iteration (\d+), (\d+) dense iteration", t1)
    clean = "RI gradient with -qm.ri_k_local true" not in t1 and "RI gradient refused" not in t1
    ok = m is not None and clean and abs(e1 - e0) <= a.tol_polish and dg <= a.tol_grad and (kept < 100.0 or not a.need_drop)
    print(f"{NAME} {a.method}/{a.basis}: polish at tau {a.tau}: blocks kept {kept:.1f} %, {nloc} local builds, "
          f"{'switch after iteration ' + m.group(1) + ', ' + m.group(2) + ' dense iterations' if m else 'NO polish line'}, iterations {iters(t1)} "
          f"(dense {iters(t0)}), E - E(dense) {e1 - e0:+.3e} Eh (tol {a.tol_polish:.0e}), max|g - g(dense)| {dg:.2e} Eh/Angstrom "
          f"(tol {a.tol_grad:.0e}), gradient {'without warning' if clean else 'WARNED OR REFUSED'}  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "fd":
    lines = open(a.xyz).read().splitlines()
    atoms = [l.split() for l in lines[2:2 + natoms]]
    opt = LK + ["-qm.ri_k_tau", a.tau]

    def geom(i, k, dx):
        out = [lines[0], lines[1]]
        for j, at in enumerate(atoms):
            c = [float(x) for x in at[1:4]]
            if j == i:
                c[k] += dx
            out.append(f"{at[0]} {c[0]:.12f} {c[1]:.12f} {c[2]:.12f}")
        return "\n".join(out) + "\n"

    def dump(text):
        """(energy, gradient rows) of a -dump_gradient file: '# energy <Eh, 17 digits>' and natoms rows in Eh/Angstrom."""
        e, g = None, []
        for line in text.splitlines():
            if line.startswith("# energy"):
                e = float(line.split()[2])
            elif not line.startswith("#") and line.strip():
                g.append([float(x) for x in line.split()])
        return e, g

    rc, t, gtxt = run(opt, dump=True)
    need(rc, t, "analytic gradient run")
    nloc, kept = stats(t)
    if gtxt is None:
        sys.exit("no gradient dump")
    _, grad = dump(gtxt)
    worst, where = 0.0, None
    step = max(1, (3 * natoms) // a.ncoord)
    for c in list(range(0, 3 * natoms, step))[: a.ncoord]:
        i, k = divmod(c, 3)
        e = {}
        for f in (-2, -1, 1, 2):
            # the displaced energies come from gradient runs too: the SCF is then converged to the tight threshold
            rc, tt, gt = run(opt, xyz_text=geom(i, k, f * a.h), dump=True)
            need(rc, tt, "displaced run")
            e[f] = dump(gt)[0]
        fd = (e[-2] - 8 * e[-1] + 8 * e[1] - e[2]) / (12 * a.h)
        dev = abs(fd - grad[i][k])
        print(f"  atom {i + 1} coordinate {k}: analytic {grad[i][k]:+.9f}, finite difference {fd:+.9f}, deviation {dev:.2e} Eh/Angstrom")
        if dev > worst:
            worst, where = dev, (i + 1, k)
    ok = worst <= a.tol_fd
    print(f"{NAME}: local RI-K tau {a.tau} (blocks kept {kept:.1f} %): analytic gradient vs four-point FD of -sp energies, {a.ncoord} "
          f"coordinates, h {a.h} A: max deviation {worst:.2e} Eh/Angstrom at {where} (tol {a.tol_fd:.0e})  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "invalid":
    HF = ["-qm.basis", a.basis, "-qm.scf_threshold", "1e-10", "-verbosity", "2", "-no_bmt"]
    cases = [
        (["-method", "hf", "-qm.ri", "jk", "-spin", "2"] + HF + LK, "closed shell"),
        (["-method", "ri-mp2", "-qm.ri", "jk"] + HF + LK, "not for ri-mp2"),
        (["-method", "b2plyp", "-qm.ri", "jk"] + HF + LK, "not for b2plyp"),
        (["-method", "hf", "-qm.ri", "j"] + HF + LK, "needs -qm.ri jk"),
        (["-method", "hf"] + HF + LK, "needs -qm.ri jk"),
        (["-method", "hf", "-qm.ri", "jk", "-qm.ri_colcompact", "false"] + HF + LK, "needs the column-compact tensor"),
        (["-method", "hf", "-qm.ri", "jk", "-qm.ri_k_tau", "-1"] + HF + LK, "ri_k_tau"),
        (["-method", "hf", "-qm.ri", "jk", "-qm.ri_k_select_iter", "0"] + HF + LK, "ri_k_select_iter"),
        (["-method", "hf", "-qm.ri", "jk", "-qm.ri_k_loc", "nonsense"] + HF + LK, "unknown -qm.ri_k_loc"),
        (["-method", "hf", "-qm.ri", "jk", "-qm.ri_k_blocks", "nonsense"] + HF + LK, "unknown -qm.ri_k_blocks"),
    ]
    ok = True
    for args, msg in cases:
        rc, txt, _ = run([], base=args)
        good = rc != 0 and msg in txt
        ok = ok and good
        print(f"  {' '.join(x for x in args if x not in HF)}: {'refused' if good else 'NOT REFUSED'} ({msg})")
    # gradient: refused above tau 1e-6 (it failed the finite-difference gate at 1e-5), returned with a warning at 1e-6
    rc, txt, _ = run([], base=["-method", "hf", "-qm.ri", "jk", "-qm.ri_k_tau", "1e-5", "-gradient"] + HF + LK)
    good = "RI gradient refused with -qm.ri_k_local" in txt
    ok = ok and good
    print(f"  -gradient at tau 1e-5: {'refused' if good else 'NOT REFUSED'}")
    rc, txt, _ = run([], base=["-method", "hf", "-qm.ri", "jk", "-gradient"] + HF + LK)
    good = rc == 0 and "RI gradient with -qm.ri_k_local true" in txt and "RI gradient refused" not in txt
    ok = ok and good
    print(f"  -gradient at tau 1e-6: {'returned with the warning' if good else 'UNEXPECTED'}")
    # lever 3: with the dense polish the result is the dense RI-JK, the gradient is returned at any tau without the warning
    rc, txt, _ = run([], base=["-method", "hf", "-qm.ri", "jk", "-qm.ri_k_tau", "1e-5", "-qm.ri_k_polish", "true", "-gradient"] + HF + LK)
    good = rc == 0 and "RI gradient refused" not in txt and "RI gradient with -qm.ri_k_local true" not in txt and "local RI-K polish" in txt
    ok = ok and good
    print(f"  -gradient at tau 1e-5 with -qm.ri_k_polish true: {'returned, no warning' if good else 'UNEXPECTED'}")
    rc, txt, _ = run([], base=["-method", "hf", "-qm.ri", "jk", "-qm.ri_k_polish", "true"] + HF)
    good = rc == 0 and "have no effect without -qm.ri_k_local true" in txt and "local RI-K tau" not in txt
    ok = ok and good
    print(f"  -qm.ri_k_polish true without the switch: {'runs dense with the warning' if good else 'UNEXPECTED'}")
    rc, txt, _ = run([], base=["-method", "pbe", "-qm.ri", "jk"] + HF + LK)
    good = rc == 0 and "has no effect" in txt
    ok = ok and good
    print(f"  pbe: {'runs with the warning' if good else 'UNEXPECTED'}")
    rc, txt, _ = run([], base=["-method", "hf", "-qm.ri", "jk", "-qm.ri_k_loc", "pm"] + HF)
    good = rc == 0 and "have no effect without -qm.ri_k_local true" in txt and "local RI-K tau" not in txt
    ok = ok and good
    print(f"  -qm.ri_k_loc pm (not the default) without the switch: {'runs dense with the warning' if good else 'UNEXPECTED'}")
    print(f"{NAME}: refusals of -qm.ri_k_local  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

sys.exit(f"unknown --check {a.check}")
