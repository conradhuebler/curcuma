#!/usr/bin/env python3
"""-qm.ri_kernel classic|blocked: the blocked CPU RI-JK J/K loop against the classic one. Claude Generated (Nov 2026).

Both kernels form the same J and K from the stored packed FP64 tensor in a different order of operations
(qm_ri.cpp, RIJK::build and RIJK::buildStoredBlocked; docs/QM_RI_KERNEL_2026-11.md). Modes (--check):
  default   no flag vs -qm.ri_kernel blocked -qm.ri_schedule dynamic: every printed SCF line and E_elec identical (the
            default is the blocked kernel with the dynamic schedule since Nov 8 2026), the log names "kernel blocked,
            schedule dynamic", E vs PySCF (test_cases/qm_ri/reference.json) <= 1e-8 Eh.
  static    -qm.ri_schedule static vs dynamic (blocked kernel, 4 threads): |dE| <= --tol, first-build max|dJ|, max|dK|
            <= --tol-jk from the static run's own kernel check line (CURCUMA_QM_RI_KERNEL_CHECK=1, vs classic); the
            log names "schedule static"; -qm.ri_schedule foo fails loud.
  guess     -qm.scf_guess_idempotent auto (default with RI-JK) vs false: |dE| <= --tol (same fixed point, another SCF
            path), the verbosity-3 log of the default run names the idempotent projection, the false run does not.
  energy    blocked vs classic: |dE| <= --tol (1e-10 Eh at scf_threshold 1e-10); CURCUMA_QM_RI_KERNEL_CHECK=1 line of the
            first build: max|dJ|, max|dK| <= --tol-jk (1e-11); the log names "kernel blocked"; E vs PySCF <= 1e-8.
  gradient  -gradient -dump_gradient: blocked vs classic max|dg| <= --tol-grad (1e-9 Eh/Bohr), blocked vs the PySCF DF
            gradient (test_cases/qm_ri/reference_grad.json) <= 5e-10 Eh/Bohr.
  repeat    blocked twice at 4 threads: SCF lines, E_elec and the gradient file identical (bitwise reproducible).
  threads   blocked at --threads (e.g. 1, 3, 8) vs blocked at 4: |dE| <= --tol, max|dg| <= --tol-grad.
  fd        root CLAUDE.md finite-difference gate of the assembled surface: -sp -gradient -dump_gradient with -qm.ri jk
            -qm.ri_kernel blocked vs the four-point central difference of the -sp energies (the dump file's energy
            line, 17 digits), all coordinates, h = 1e-3 Angstrom, tol 1e-7 Eh/Bohr (the two-point difference has an
            O(h^2) error of 1.1e-6 Eh/Bohr at this h for both kernels, 2.7e-7 at h/2). --extra adds flags to every run,
            --expect is a text the analytic run must print (Nov 20 2026: the gate on the tiled rank update and the band
            row blocks of a forced column-compact tensor).
  unknown   -qm.ri_kernel foo must fail loud (non-zero exit, message), never run.
  fitsolve  -qm.ri_fit_solve skip|compact|all (setup solve B = L^-1 T, docs/QM_RI_SETUP_2026-11.md) on a generated chain of
            120 He atoms 10 Angstrom apart (n = 600: packed columns of distant pairs are exactly zero and fill whole
            256-column chunks): skip == all in every SCF line and in the first-build J/K hash
            (CURCUMA_QM_RI_KERNEL_HASH=1), the default (must report "compact", the default since Nov 19 2026) == compact
            in the same two, skip solves fewer columns than all, compact fewer than skip, |E compact - E all| <= --tol;
            on --mol: skip SCF lines == all, default == compact; -qm.ri_fit_solve foo fails loud.
  colcompact  -qm.ri_colcompact auto|true|false (column-compact tensor of the CPU J/K build, docs/QM_RI_COLCOMPACT_2026-11.md;
            Claude Generated, Nov 19 2026). On the He120 chain: the default (auto) reports "column-compact tensor", false does
            not, |dE| <= --tol, the compact first build vs the classic loop max|dJ|, max|dK| <= --tol-jk at 1, 3, 4
            and 8 threads (CURCUMA_QM_RI_KERNEL_CHECK=1); the first-build J/K hash at these thread counts is reported
            (-qm.scf_guess_idempotent false: thread-independent input density; identical in a -DUSE_BLAS=ON build). On --mol with -qm.ri_colcompact true
            (forced: these molecules have ~no zero column, auto keeps the packed tensor) vs false: HF |dE| <= --tol and
            max|dg| <= --tol-grad, the same for b3lyp and for UHF (-spin 2); RI-MP2, LMP2 (global fit) and b2plyp (RI-PT2)
            on the rows of the RI-JK tensor |dE| <= --tol (LMP2 10 x --tol); true with -qm.ri_kernel classic warns
            "not used"; -qm.ri_colcompact foo fails loud.
  rankupdate  -qm.ri_rank_tile (tiled rank update K += X X^T) and -qm.ri_row_blocks band|fixed (row blocks of the
            column-compact kernel), docs/QM_RI_RANKUPDATE_2026-11.md (Claude Generated, Nov 20 2026). On the He120 chain
            (n = 600, column-compact): the default reports "(band)" row blocks, -qm.ri_row_blocks fixed "(fixed)";
            default vs -qm.ri_rank_tile 0 -qm.ri_row_blocks fixed |dE| <= --tol; the first build of the default and of
            -qm.ri_rank_tile 64 vs the classic loop max|dJ|, max|dK| <= --tol-jk at 1, 3, 4 and 8 threads, J/K hash
            reported; -qm.ri_schedule static with tiles |dE| <= --tol. On --mol with -qm.ri_rank_tile 32 (several
            tiles on the packed and, forced, the compact tensor) vs 0: HF, B3LYP and UHF (-spin 2) |dE| <= --tol,
            max|dg| <= --tol-grad; -qm.ri_rank_tile -1 and -qm.ri_row_blocks foo fail loud.
  kernel3c  -qm.ri_3c_kernel tables|reference (kernel of the 3-index integrals (P|mn), docs/QM_RI_SETUP_2026-11.md section 7;
            Claude Generated, Nov 22 2026). On --mol in def2-SVP, def2-TZVP and def2-SVP with cartesian d functions
            (-qm.cartesian_d: cartesian auxiliary functions, the identity transformation): the raw tensor of both kernels
            (CURCUMA_QM_RI_DUMP) element by element, max|d| <= 1e-13 (absolute, values O(1); measured 4e-15), |dE| <= --tol; the default
            reports "kernel tables" and gives the SCF lines of tables; in def2-SVP also max|dg| <= --tol-grad, batched storage
            (-qm.ri_storage batched) |dE| <= --tol, ri-mp2 and lmp2 (their own RI setup) |dE| <= --tol (lmp2 10 x). On the
            He120 chain (screened blocks, pairs whose first block is skipped): |dE| <= --tol and the same block count.
            -qm.ri_3c_kernel foo fails loud.
Plain python3 (no numpy).
"""
import argparse, json, os, re, subprocess, sys, tempfile

ap = argparse.ArgumentParser()
ap.add_argument("--curcuma", required=True)
ap.add_argument("--mol", required=True)
ap.add_argument("--check", required=True)
ap.add_argument("--tol", type=float, default=1e-10)
ap.add_argument("--tol-jk", type=float, default=1e-11)
ap.add_argument("--tol-grad", type=float, default=1e-9)
ap.add_argument("--threads", default="1")
ap.add_argument("--kernel", default="blocked", help="--check fd: kernel under test")
ap.add_argument("--h", type=float, default=1.0e-3, help="--check fd: step (Angstrom)")
ap.add_argument("--extra", default="", help="--check fd: further curcuma flags (space separated), e.g. the tiled rank update on a forced compact tensor")
ap.add_argument("--expect", default="", help="--check fd: text the output of the gradient run must contain")
a = ap.parse_args()

HERE = os.path.dirname(os.path.abspath(__file__))
RI = os.path.join(HERE, "..", "qm_ri")
ref = json.load(open(os.path.join(RI, "reference.json")))[a.mol]
xyz = os.path.join(RI, ref["xyz"])
BOHR = 0.529177210903  # -dump_gradient writes Eh/Angstrom
HF = ["-method", "hf", "-qm.ri", "jk", "-qm.scf_threshold", "1e-10", "-verbosity", "2", "-no_bmt"]


# one row of the SCF table (qm_scf_print.h) without its time column. Claude Generated (Dec 2026)
SCF_ROW = re.compile(r"\s\d+\s+-?\d+\.\d{10}(?:\s+\d\.\d\de[+-]\d+){3}")


def scf_rows(txt):
    return [m.group() for m in map(SCF_ROW.search, txt.splitlines()) if m]


def run(args, threads=4, env=None, geom=None, cwd=None, method=None):
    base = HF if method is None else ["-method", method] + HF[2:]
    cmd = [a.curcuma, "-sp", geom or xyz] + base + ["-qm.threads", str(threads)] + args
    e = dict(os.environ)
    if env:
        e.update(env)
    out = subprocess.run(cmd, capture_output=True, text=True, timeout=3000, env=e, cwd=cwd)
    return out.returncode, re.sub(r"\x1b\[[0-9;]*m", "", out.stdout + out.stderr)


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


def total_energy(txt, method):
    """Correlated run: the 12-decimal result lines (Eh). ri-mp2: E(HF) + E(MP2 corr); else the E(<method>) line."""
    if method == "ri-mp2":
        hf = re.search(r"E\(HF\)\s*=\s*(-?\d+\.\d+) Eh", txt)
        co = re.search(r"E\(MP2 corr\)\s*=\s*(-?\d+\.\d+) Eh", txt)
        if hf and co:
            return float(hf.group(1)) + float(co.group(1))
    else:
        m = re.search(r"E\(" + re.escape(method) + r"\)\s*=\s*(-?\d+\.\d+) Eh", txt)
        if m:
            return float(m.group(1))
    print(txt[-3000:])
    sys.exit(f"no result energy line of {method} in the output")


def scf_lines(txt):
    return scf_rows(txt) + [l for l in txt.splitlines() if "E_elec:" in l]


def read_dump(path):
    e, g = None, []
    for line in open(path):
        if line.startswith("# energy"):
            e = float(line.split()[2])
        elif not line.startswith("#") and line.strip():
            g += [float(x) * BOHR for x in line.split()]
    return e, g


def gradient(args, threads=4, geom=None, method=None):
    with tempfile.TemporaryDirectory() as tmp:
        dump = os.path.join(tmp, "g.txt")
        rc, txt = run(args + ["-gradient", "-dump_gradient", dump], threads=threads, geom=geom, cwd=tmp, method=method)
        need(rc, txt, "gradient run")
        if not os.path.exists(dump):
            sys.exit("no gradient file")
        raw = open(dump).read()
        e, g = read_dump(dump)
    return e, g, raw, txt


BLOCKED = ["-qm.ri_kernel", "blocked"]

if a.check == "fitsolve":
    # Claude Generated (Nov 2026)
    def cols(txt):
        m = re.search(r"-qm\.ri_fit_solve (\w+): (\d+) of (\d+) columns", txt)
        if not m:
            print(txt[-3000:])
            sys.exit("no -qm.ri_fit_solve statistics in the RI setup line")
        return m.group(1), int(m.group(2)), int(m.group(3))

    def khash(txt):
        m = re.search(r"QM RI kernel hash: (.*)", txt)
        if not m:
            print(txt[-3000:])
            sys.exit("no kernel hash line")
        return m.group(1).strip()

    with tempfile.TemporaryDirectory() as tmp:
        chain = os.path.join(tmp, "he120.xyz")
        with open(chain, "w") as f:
            f.write("120\nHe chain, 10 Angstrom spacing (generated by check_qm_ri_kernel.py)\n")
            for i in range(120):
                f.write(f"He {10.0 * i:.6f} 0.0 0.0\n")
        res = {}
        for mode in ("default", "skip", "all", "compact"):
            rc, txt = run([] if mode == "default" else ["-qm.ri_fit_solve", mode], env={"CURCUMA_QM_RI_KERNEL_HASH": "1"}, geom=chain, cwd=tmp)
            need(rc, txt, f"He chain, {mode}")
            res[mode] = (scf_lines(txt), khash(txt), cols(txt), energy(txt))
    d_name, d_cols, total = res["default"][2]
    s_cols, c_cols = res["skip"][2][1], res["compact"][2][1]
    # skip == all bitwise (same dtrsm calls on the same data); default == compact bitwise (the default IS compact)
    same = res["skip"][0] == res["all"][0] and res["skip"][1] == res["all"][1] and len(res["all"][0]) > 2
    same_dc = res["default"][0] == res["compact"][0] and res["default"][1] == res["compact"][1] and len(res["compact"][0]) > 2
    fewer = d_name == "compact" and d_cols == c_cols and s_cols < res["all"][2][1] == total and 0 < c_cols < s_cols
    dc = res["compact"][3] - res["all"][3]
    mol = {}
    for mode in ("default", "skip", "all", "compact"):
        rc0, t0 = run([] if mode == "default" else ["-qm.ri_fit_solve", mode])
        need(rc0, t0, f"{mode} run")
        mol[mode] = (scf_lines(t0), energy(t0))
    mol_same = mol["skip"][0] == mol["all"][0] and mol["default"][0] == mol["compact"][0] and len(mol["all"][0]) > 2
    mol_dc = mol["compact"][1] - mol["all"][1]
    rc2, t2 = run(["-qm.ri_fit_solve", "foo"])
    loud = rc2 != 0 and "unknown -qm.ri_fit_solve" in t2
    ok = same and same_dc and fewer and abs(dc) <= a.tol and mol_same and abs(mol_dc) <= a.tol and loud
    print(f"He120 chain: skip vs all SCF lines and J/K hash {'identical' if same else 'DIFFER'}, default vs compact "
          f"{'identical' if same_dc else 'DIFFER'}; columns solved all {res['all'][2][1]}, skip {s_cols}, compact {c_cols}, default "
          f"({d_name}) {d_cols} of {total} ({'ok' if fewer else 'WRONG'}); E compact - all {dc:+.2e} (tol {a.tol:.0e}); {a.mol}: "
          f"skip vs all and default vs compact SCF lines {'identical' if mol_same else 'DIFFER'}, E compact - all {mol_dc:+.2e}; "
          f"unknown name {'fails loud' if loud else 'NOT REJECTED'}  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "kernel3c":
    # Claude Generated (Nov 22 2026)
    K3 = "-qm.ri_3c_kernel"
    msgs, ok = [], True

    def read3c(path):
        with open(path) as f:
            f.readline()
            return [float(x) for line in f for x in line.split()]

    def blocks(txt):
        m = re.search(r"3-index [\d.]+ ms \((\d+) of (\d+) shell blocks, kernel (\w+)\)", txt)
        if not m:
            print(txt[-3000:])
            sys.exit("no 3-index statistics with the kernel name in the RI setup line")
        return int(m.group(1)), int(m.group(2)), m.group(3)

    for label, extra in (("def2-SVP", []), ("def2-TZVP", ["-qm.basis", "def2-TZVP"]), ("def2-SVP cartesian", ["-qm.cartesian_d", "true"])):
        with tempfile.TemporaryDirectory() as tmp:
            res = {}
            for k in ("tables", "reference"):
                rc, txt = run(extra + [K3, k], env={"CURCUMA_QM_RI_DUMP": os.path.join(tmp, k)}, cwd=tmp)
                need(rc, txt, f"{label}, {k}")
                res[k] = (read3c(os.path.join(tmp, k + "_3c.txt")), energy(txt), blocks(txt))
            rc, txt = run(extra, cwd=tmp)
            need(rc, txt, f"{label}, default")
            rct, txtt = run(extra + [K3, "tables"], cwd=tmp)
            need(rct, txtt, f"{label}, tables")
        t, r = res["tables"][0], res["reference"][0]
        dmax = max(abs(x - y) for x, y in zip(t, r)) if len(t) == len(r) and t else float("inf")
        vmax = max(abs(x) for x in r)
        de = res["tables"][1] - res["reference"][1]
        dflt = blocks(txt)[2] == "tables" and scf_lines(txt) == scf_lines(txtt) and len(scf_lines(txt)) > 2
        names = res["tables"][2][2] == "tables" and res["reference"][2][2] == "reference" and res["tables"][2][:2] == res["reference"][2][:2]
        good = dmax <= 1e-13 and abs(de) <= a.tol and dflt and names
        ok = ok and good
        msgs.append(f"{label}: {len(r)} elements, max|(P|mn) tables - reference| {dmax:.2e} (largest element {vmax:.2e}, tol 1e-13), "
                    f"E tables - reference {de:+.2e} (tol {a.tol:.0e}), default {'is tables' if dflt else 'IS NOT tables'}"
                    f"{'' if names else ', kernel name or block count WRONG'}")
    # gradient, batched storage and the correlation RI setup (def2-SVP)
    et, gt, _, _ = gradient([K3, "tables"])
    er, gr, _, _ = gradient([K3, "reference"])
    dg = max(abs(x - y) for x, y in zip(gt, gr))
    ok = ok and dg <= a.tol_grad and abs(et - er) <= a.tol
    msgs.append(f"gradient tables vs reference max|dg| {dg:.2e} Eh/Bohr (tol {a.tol_grad:.0e})")
    eb = {}
    for k in ("tables", "reference"):
        rc, txt = run([K3, k, "-qm.ri_storage", "batched"])
        need(rc, txt, f"batched, {k}")
        if "batched" not in txt:
            ok = False
            msgs.append("batched storage NOT reported")
        eb[k] = energy(txt)
    ok = ok and abs(eb["tables"] - eb["reference"]) <= a.tol and abs(eb["tables"] - et) <= a.tol
    msgs.append(f"batched storage E tables - reference {eb['tables'] - eb['reference']:+.2e}, batched - stored {eb['tables'] - et:+.2e}")
    for method, tol in (("ri-mp2", a.tol), ("lmp2", 10 * a.tol)):
        ec = {}
        for k in ("tables", "reference"):
            rc, txt = run([K3, k] + (["-qm.lmp2_fit", "global"] if method == "lmp2" else []), method=method)
            need(rc, txt, f"{method}, {k}")
            ec[k] = total_energy(txt, method)
        d = ec["tables"] - ec["reference"]
        ok = ok and abs(d) <= tol
        msgs.append(f"{method} E tables - reference {d:+.2e} (tol {tol:.0e})")
    # screened blocks: the bra tables are built at the first block of a pair that passes the screen
    with tempfile.TemporaryDirectory() as tmp:
        chain = os.path.join(tmp, "he120.xyz")
        with open(chain, "w") as f:
            f.write("120\nHe chain, 10 Angstrom spacing (generated by check_qm_ri_kernel.py)\n")
            for i in range(120):
                f.write(f"He {10.0 * i:.6f} 0.0 0.0\n")
        ch = {}
        for k in ("tables", "reference"):
            rc, txt = run([K3, k], geom=chain, cwd=tmp)
            need(rc, txt, f"He chain, {k}")
            ch[k] = (energy(txt), blocks(txt))
    dch = ch["tables"][0] - ch["reference"][0]
    same_blocks = ch["tables"][1][:2] == ch["reference"][1][:2] and 0 < ch["tables"][1][0] < ch["tables"][1][1]
    ok = ok and abs(dch) <= a.tol and same_blocks
    msgs.append(f"He120 chain ({ch['tables'][1][0]} of {ch['tables'][1][1]} blocks{'' if same_blocks else ', block counts WRONG'}): "
                f"E tables - reference {dch:+.2e}")
    rc2, t2 = run([K3, "foo"])
    loud = rc2 != 0 and "unknown -qm.ri_3c_kernel" in t2
    ok = ok and loud
    msgs.append(f"unknown name {'fails loud' if loud else 'NOT REJECTED'}")
    print(f"{a.mol}: " + "; ".join(msgs) + f"  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "colcompact":
    # Claude Generated (Nov 19 2026)
    CC = "-qm.ri_colcompact"
    msgs, ok = [], True

    def khash(txt):
        m = re.search(r"QM RI kernel hash: (.*)", txt)
        if not m:
            print(txt[-3000:])
            sys.exit("no kernel hash line")
        return m.group(1).strip()

    with tempfile.TemporaryDirectory() as tmp:
        chain = os.path.join(tmp, "he120.xyz")
        with open(chain, "w") as f:
            f.write("120\nHe chain, 10 Angstrom spacing (generated by check_qm_ri_kernel.py)\n")
            for i in range(120):
                f.write(f"He {10.0 * i:.6f} 0.0 0.0\n")
        rc, t_auto = run([], geom=chain, cwd=tmp)
        need(rc, t_auto, "He chain, default")
        rc, t_off = run([CC, "false"], geom=chain, cwd=tmp)
        need(rc, t_off, "He chain, false")
        used = "column-compact tensor" in t_auto and "column-compact" not in t_off
        d = energy(t_auto) - energy(t_off)
        # first build of the compact kernel against the classic loop at 1, 3, 4 and 8 threads; the J/K hash of the first
        # build is reported, not required: it is bitwise thread-count independent only in a build with -DUSE_BLAS=ON
        # (Eigen's own kernels choose their blocking from the thread count), docs/QM_RI_COLCOMPACT_2026-11.md section 6
        dJ = dK = 0.0
        hashes = []
        for t in (1, 3, 4, 8):
            rc, tt = run(["-qm.scf_guess_idempotent", "false", "-qm.scf_max_iterations", "1", "-qm.scf_allow_unconverged", "true"], threads=t,
                         env={"CURCUMA_QM_RI_KERNEL_HASH": "1", "CURCUMA_QM_RI_KERNEL_CHECK": "1"}, geom=chain, cwd=tmp)
            m = re.search(r"QM RI kernel check: n=(\d+) nfit=(\d+) r=(\d+) max\|dJ\|=(\S+) max\|dK\|=(\S+)", tt)
            if not m or "column-compact" not in tt:
                print(tt[-3000:])
                sys.exit(f"He chain at {t} threads: the column-compact kernel did not run or printed no kernel check line")
            dJ, dK = max(dJ, float(m.group(4))), max(dK, float(m.group(5)))
            hashes.append(khash(tt))
        same_h = len(set(hashes)) == 1
        good = used and abs(d) <= a.tol and dJ <= a.tol_jk and dK <= a.tol_jk
        ok = ok and good
        msgs.append(f"He120 chain: auto uses the compact tensor, false does not: {'yes' if used else 'NO'}; E auto - false {d:+.2e} (tol {a.tol:.0e}); "
                    f"compact first build vs classic at 1, 3, 4, 8 threads max|dJ|={dJ:.2e} max|dK|={dK:.2e} (tol {a.tol_jk:.0e}); J/K hash at "
                    f"these thread counts {'identical' if same_h else 'differs (expected without -DUSE_BLAS=ON)'}")
    # forced on --mol against the packed tensor: HF, B3LYP and UHF gradients, RI-MP2 energy, double-hybrid gradient
    # (RI-MP2, LMP2 with the global fit and the double hybrid's RI-PT2 read the rows of the SCF tensor; energy only)
    for label, method, extra, grad in (("hf", None, [], True), ("b3lyp", "b3lyp", [], True), ("uhf", None, ["-spin", "2"], True),
                                       ("ri-mp2", "ri-mp2", [], False), ("lmp2", "lmp2", ["-qm.lmp2_fit", "global"], False),
                                       ("b2plyp", "b2plyp", [], False)):
        if grad:
            e1, g1, _, t1 = gradient([CC, "true"] + extra, method=method)
            e0, g0, _, t0 = gradient([CC, "false"] + extra, method=method)
            dg = max(abs(x - y) for x, y in zip(g0, g1))
        else:
            rc, t1 = run([CC, "true"] + extra, method=method)
            need(rc, t1, f"{label} true")
            rc, t0 = run([CC, "false"] + extra, method=method)
            need(rc, t0, f"{label} false")
            e1, e0, dg = total_energy(t1, method), total_energy(t0, method), 0.0
            if "RI tensor of the SCF reused" not in t1 and method != "b2plyp":
                print(t1[-3000:])
                sys.exit(f"{label}: the SCF tensor was not reused, the check would not read the compact rows")
        used = "column-compact" in t1 and "column-compact" not in t0
        # LMP2 truncates pairs and PNOs by thresholds and iterates to 1e-9: a rounding-level change of the SCF moves it more
        tol = 10.0 * a.tol if label == "lmp2" else a.tol
        good = used and abs(e1 - e0) <= tol and dg <= a.tol_grad
        ok = ok and good
        msgs.append(f"{a.mol} {label}: compact used {'yes' if used else 'NO'}, dE {e1 - e0:+.2e}" + (f", max|dg| {dg:.2e} Eh/Bohr" if grad else "")
                    + ("" if good else " FAIL"))
    rc, tw = run([CC, "true", "-qm.ri_kernel", "classic"])
    need(rc, tw, "true with the classic kernel")
    warned = "-qm.ri_colcompact true not used" in tw and "column-compact tensor" not in tw
    rc2, t2 = run([CC, "foo"])
    loud = rc2 != 0 and "unknown -qm.ri_colcompact" in t2
    ok = ok and warned and loud
    msgs.append(f"true with -qm.ri_kernel classic {'warns and runs packed' if warned else 'NOT REPORTED'}; unknown name "
                f"{'fails loud' if loud else 'NOT REJECTED'}")
    print("; ".join(msgs) + f"  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "rankupdate":
    # Claude Generated (Nov 20 2026)
    TILE, ROWS = "-qm.ri_rank_tile", "-qm.ri_row_blocks"
    msgs, ok = [], True
    with tempfile.TemporaryDirectory() as tmp:
        chain = os.path.join(tmp, "he120.xyz")
        with open(chain, "w") as f:
            f.write("120\nHe chain, 10 Angstrom spacing (generated by check_qm_ri_kernel.py)\n")
            for i in range(120):
                f.write(f"He {10.0 * i:.6f} 0.0 0.0\n")
        rc, t_new = run([], geom=chain, cwd=tmp)
        need(rc, t_new, "He chain, default")
        rc, t_old = run([TILE, "0", ROWS, "fixed"], geom=chain, cwd=tmp)
        need(rc, t_old, "He chain, tile 0 / fixed")
        rc, t_st = run(["-qm.ri_schedule", "static"], geom=chain, cwd=tmp)
        need(rc, t_st, "He chain, static schedule")
        named = "row blocks (band)" in t_new and "row blocks (fixed)" in t_old
        d, ds = energy(t_new) - energy(t_old), energy(t_st) - energy(t_old)
        dJ = dK = 0.0
        hashes = {}
        for extra in ([], [TILE, "64"]):
            for t in (1, 3, 4, 8):
                rc, tt = run(extra + ["-qm.scf_guess_idempotent", "false", "-qm.scf_max_iterations", "1", "-qm.scf_allow_unconverged", "true"],
                             threads=t, env={"CURCUMA_QM_RI_KERNEL_HASH": "1", "CURCUMA_QM_RI_KERNEL_CHECK": "1"}, geom=chain, cwd=tmp)
                m = re.search(r"QM RI kernel check: n=(\d+) nfit=(\d+) r=(\d+) max\|dJ\|=(\S+) max\|dK\|=(\S+)", tt)
                h = re.search(r"QM RI kernel hash: (.*)", tt)
                if not m or not h or "row blocks (band)" not in tt:
                    print(tt[-3000:])
                    sys.exit(f"He chain at {t} threads: no kernel check or hash line, or the band row blocks did not run")
                dJ, dK = max(dJ, float(m.group(4))), max(dK, float(m.group(5)))
                hashes.setdefault(" ".join(extra), set()).add(h.group(1).strip())
        same_h = all(len(v) == 1 for v in hashes.values())
        good = named and abs(d) <= a.tol and abs(ds) <= a.tol and dJ <= a.tol_jk and dK <= a.tol_jk
        ok = ok and good
        msgs.append(f"He120 chain: row block rule named in the setup line {'yes' if named else 'NO'}; E default - (tile 0, fixed) {d:+.2e}, "
                    f"static schedule {ds:+.2e} (tol {a.tol:.0e}); first build (default tile and tile 64) vs classic at 1, 3, 4, 8 threads "
                    f"max|dJ|={dJ:.2e} max|dK|={dK:.2e} (tol {a.tol_jk:.0e}); J/K hash per tile width at these thread counts "
                    f"{'identical' if same_h else 'differs (expected without -DUSE_BLAS=ON)'}" + ("" if good else " FAIL"))
    for label, method, extra in (("hf packed", None, ["-qm.ri_colcompact", "false"]), ("hf compact", None, ["-qm.ri_colcompact", "true"]),
                                 ("b3lyp compact", "b3lyp", ["-qm.ri_colcompact", "true"]), ("uhf compact", None, ["-qm.ri_colcompact", "true", "-spin", "2"])):
        e1, g1, _, t1 = gradient([TILE, "32"] + extra, method=method)
        e0, g0, _, t0 = gradient([TILE, "0", ROWS, "fixed"] + extra, method=method)
        dg = max(abs(x - y) for x, y in zip(g0, g1))
        good = abs(e1 - e0) <= a.tol and dg <= a.tol_grad
        ok = ok and good
        msgs.append(f"{a.mol} {label}: tile 32 vs one SYRK dE {e1 - e0:+.2e}, max|dg| {dg:.2e} Eh/Bohr" + ("" if good else " FAIL"))
    rc1, t1 = run([TILE, "-1"])
    rc2, t2 = run([ROWS, "foo"])
    loud = rc1 != 0 and "invalid -qm.ri_rank_tile" in t1 and rc2 != 0 and "unknown -qm.ri_row_blocks" in t2
    ok = ok and loud
    msgs.append(f"-qm.ri_rank_tile -1 and -qm.ri_row_blocks foo {'fail loud' if loud else 'NOT REJECTED'}")
    print("; ".join(msgs) + f"  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "default":
    rc0, t0 = run([])
    need(rc0, t0, "default run")
    rc1, t1 = run(BLOCKED + ["-qm.ri_schedule", "dynamic"])
    need(rc1, t1, "blocked/dynamic run")
    same = scf_lines(t0) == scf_lines(t1) and len(scf_lines(t0)) > 2
    marker = "kernel blocked, schedule dynamic" in t0 and "kernel blocked, schedule dynamic" in t1
    dp = energy(t0) - ref["pyscf"]["jk"]
    ok = same and marker and abs(dp) <= 1e-8
    print(f"{a.mol}: default and -qm.ri_kernel blocked -qm.ri_schedule dynamic SCF lines {'identical' if same else 'DIFFER'} "
          f"({len(scf_lines(t0))} lines), marker {'found' if marker else 'MISSING'}, E - PySCF {dp:+.2e}  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "static":
    rc0, t0 = run(BLOCKED + ["-qm.ri_schedule", "dynamic"])
    need(rc0, t0, "dynamic run")
    rc1, t1 = run(BLOCKED + ["-qm.ri_schedule", "static"], env={"CURCUMA_QM_RI_KERNEL_CHECK": "1"})
    need(rc1, t1, "static run")
    m = re.search(r"QM RI kernel check: n=(\d+) nfit=(\d+) r=(\d+) max\|dJ\|=(\S+) max\|dK\|=(\S+)", t1)
    if not m or "schedule static" not in t1:
        print(t1[-3000:])
        sys.exit("static schedule did not run (no check line / no 'schedule static' in the build statistics)")
    dJ, dK = float(m.group(4)), float(m.group(5))
    d = energy(t1) - energy(t0)
    rc2, t2 = run(BLOCKED + ["-qm.ri_schedule", "foo"])
    loud = rc2 != 0 and "unknown -qm.ri_schedule" in t2
    ok = abs(d) <= a.tol and dJ <= a.tol_jk and dK <= a.tol_jk and loud
    print(f"{a.mol}: E static - dynamic {d:+.2e} (tol {a.tol:.0e}); static first build vs classic max|dJ|={dJ:.2e} max|dK|={dK:.2e} "
          f"(tol {a.tol_jk:.0e}); unknown schedule {'fails loud' if loud else 'NOT REJECTED'}  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "guess":
    rc0, t0 = run(["-verbosity", "3"])
    need(rc0, t0, "default run")
    rc1, t1 = run(["-qm.scf_guess_idempotent", "false", "-verbosity", "3"])
    need(rc1, t1, "scf_guess_idempotent false run")
    d = energy(t1) - energy(t0)
    marker = "idempotent projection" in t0 and "idempotent projection" not in t1
    ok = abs(d) <= a.tol and marker
    print(f"{a.mol}: E (idempotent guess off) - E (default) {d:+.2e} (tol {a.tol:.0e}); projection logged {'in the default run only' if marker else 'WRONG'}; "
          f"iterations {len(scf_rows(t0))} vs {len(scf_rows(t1))}  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "energy":
    rc0, t0 = run(["-qm.ri_kernel", "classic"])
    need(rc0, t0, "classic run")
    rc1, t1 = run(BLOCKED, env={"CURCUMA_QM_RI_KERNEL_CHECK": "1"})
    need(rc1, t1, "blocked run")
    m = re.search(r"QM RI kernel check: n=(\d+) nfit=(\d+) r=(\d+) max\|dJ\|=(\S+) max\|dK\|=(\S+)", t1)
    if not m or "kernel blocked" not in t1:
        print(t1[-3000:])
        sys.exit("blocked kernel did not run (no check line / no 'kernel blocked' in the build statistics)")
    dJ, dK = float(m.group(4)), float(m.group(5))
    e0, e1 = energy(t0), energy(t1)
    d, dp = e1 - e0, e1 - ref["pyscf"]["jk"]
    ok = abs(d) <= a.tol and dJ <= a.tol_jk and dK <= a.tol_jk and abs(dp) <= 1e-8
    print(f"{a.mol} (n={m.group(1)}, nfit={m.group(2)}, r={m.group(3)}): first build max|dJ|={dJ:.2e} max|dK|={dK:.2e} "
          f"(tol {a.tol_jk:.0e}); E blocked - classic {d:+.2e} (tol {a.tol:.0e}); E - PySCF {dp:+.2e}  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "gradient":
    gref = json.load(open(os.path.join(RI, "reference_grad.json")))["cases"][a.mol]["jk"]
    _, g0, _, _ = gradient(["-qm.ri_kernel", "classic"])
    _, g1, _, t1 = gradient(BLOCKED)
    if "kernel blocked" not in t1:
        sys.exit("blocked kernel did not run")
    d = max(abs(x - y) for x, y in zip(g0, g1))
    dp = max(abs(x - y) for x, y in zip(g1, gref["gradient"]))
    ok = d <= a.tol_grad and dp <= 5e-10 and len(g1) == len(gref["gradient"])
    print(f"{a.mol}: gradient blocked - classic max {d:.2e} Eh/Bohr (tol {a.tol_grad:.0e}), blocked - PySCF {dp:.2e} (tol 5e-10)  "
          f"{'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "repeat":
    _, _, r0, t0 = gradient(BLOCKED)
    _, _, r1, t1 = gradient(BLOCKED)
    same = scf_lines(t0) == scf_lines(t1) and r0 == r1 and "kernel blocked" in t0
    print(f"{a.mol}: blocked at 4 threads twice: SCF lines and gradient file {'identical' if same else 'DIFFER'}  "
          f"{'ok' if same else 'FAIL'}")
    sys.exit(0 if same else 1)

if a.check == "threads":
    e4, g4, _, _ = gradient(BLOCKED, threads=4)
    worst_e, worst_g = 0.0, 0.0
    for t in a.threads.split(","):
        e, g, _, txt = gradient(BLOCKED, threads=int(t))
        if "kernel blocked" not in txt:
            sys.exit("blocked kernel did not run")
        worst_e = max(worst_e, abs(e - e4))
        worst_g = max(worst_g, max(abs(x - y) for x, y in zip(g, g4)))
    ok = worst_e <= a.tol and worst_g <= a.tol_grad
    print(f"{a.mol}: blocked at threads {a.threads} vs 4: max|dE| {worst_e:.2e} (tol {a.tol:.0e}), max|dg| {worst_g:.2e} "
          f"(tol {a.tol_grad:.0e})  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "fd":
    lines = open(xyz).read().splitlines()
    nat = int(lines[0])
    atoms = [l.split() for l in lines[2:2 + nat]]
    el = [x[0] for x in atoms]
    X = [[float(v) for v in x[1:4]] for x in atoms]
    KER = ["-qm.ri_kernel", a.kernel] + a.extra.split()
    _, g, _, txt = gradient(KER)
    if a.kernel == "blocked" and "kernel blocked" not in txt:
        sys.exit("blocked kernel did not run")
    if a.expect and a.expect not in txt:
        print(txt[-3000:])
        sys.exit(f"'{a.expect}' not in the output: the path under test did not run")
    h = a.h  # Angstrom
    worst = 0.0
    with tempfile.TemporaryDirectory() as tmp:
        for i in range(nat):
            for k in range(3):
                ep = []
                for s in (2, 1, -1, -2):
                    Y = [row[:] for row in X]
                    Y[i][k] += s * h
                    p = os.path.join(tmp, f"d{i}_{k}_{s + 2}.xyz")
                    with open(p, "w") as f:
                        f.write(f"{nat}\n\n" + "".join(f"{el[j]} {Y[j][0]:.12f} {Y[j][1]:.12f} {Y[j][2]:.12f}\n" for j in range(nat)))
                    e, _, _, _ = gradient(KER, geom=p)
                    ep.append(e)
                fd = (-ep[0] + 8 * ep[1] - 8 * ep[2] + ep[3]) / (12 * h) * BOHR  # four-point stencil, O(h^4); Eh/Bohr
                worst = max(worst, abs(fd - g[3 * i + k]))
    ok = worst <= 1e-7
    print(f"{a.mol}: -qm.ri_kernel {a.kernel}{' ' + a.extra if a.extra else ''} analytic gradient vs four-point central FD of the -sp energies (h = {h} A): max {worst:.2e} Eh/Bohr "
          f"(tol 1e-7)  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "unknown":
    rc, txt = run(["-qm.ri_kernel", "foo"])
    msg = "unknown -qm.ri_kernel" in txt
    print(f"exit code {rc}, message {'found' if msg else 'missing'}")
    sys.exit(0 if (rc != 0 and msg) else 1)

sys.exit("unknown --check " + a.check)
