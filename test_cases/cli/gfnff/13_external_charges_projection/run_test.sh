#!/bin/bash

# Test: fragment projection of external charges (-gfnff.charges_fragment_project, docs/EXTERNAL_CHARGES.md)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Nov 18, 2026) - AI-generated, machine-tested; human production testing pending
#
#   1. NEUTRAL TS  - HCOOH...H2O proton-transfer TS (2 gfnff fragments), gfn2 Mulliken charges, scope phase2:
#                    without projection E < E(EEQ) (Mulliken carries ~0.5 e across the fragments); with
#                    projection eeq E >= E(EEQ); the explicit 'none' equals the default bitwise
#   2. ION COMPLEX - F-...CH3Cl (q -1, 2 fragments), scope phase2: with projection eeq only the Coulomb term
#                    differs from EEQ (Phase 1 keeps the ensemble placement); without projection other terms move
#   3. IDENTITY    - EEQ charges dumped with frag_charge_model reference, fed back with projection eeq and
#                    frag_charge_model reference, scope all: E = E(EEQ) within 1e-8 Eh (both structures)
#   4. ERRORS/LOG  - unknown value: exit code 1 and a message; verbosity 2 prints the group sums

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 13: external charges, fragment projection"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" STRUCT="$SCRIPT_DIR" python3 - <<'PYEOF'
import glob, json, os, shutil, subprocess, sys, tempfile
B = os.environ["CURCUMA"]; S = os.environ["STRUCT"]
fails = 0
KCAL = 627.5094740631

def check(name, ok, msg):
    global fails
    print(("PASS " if ok else "FAIL ") + f"{name}: {msg}")
    if not ok: fails += 1

def run(args, d):
    p = subprocess.run([B] + args, cwd=d, capture_output=True, text=True, timeout=600)
    return p.returncode, p.stdout + p.stderr

BASE = ["-method", "gfnff", "-threads", "1", "-no_bmt", "-gfnff.cache_topology", "false", "-verbosity", "1"]
MULL = ["-gfnff.charge_source", "method", "-gfnff.charges_method", "gfn2", "-gfnff.charge_scope", "phase2"]

def sp(d, charge, extra):
    for f in glob.glob(os.path.join(d, "o.jsonl")): os.remove(f)
    rc, out = run(["-sp", "mol.xyz", "-charge", str(charge), "-batch", "true", "-batch_out", "o.jsonl"] + BASE + extra, d)
    if rc != 0 or not os.path.exists(os.path.join(d, "o.jsonl")):
        return None, None, out
    r = json.loads(open(os.path.join(d, "o.jsonl")).readline())
    return r["energy_eh"], r["terms"], out

def setup(name):
    d = tempfile.mkdtemp(); shutil.copy(os.path.join(S, name + ".xyz"), os.path.join(d, "mol.xyz")); return d

# 1. neutral TS
d = setup("formic-acid-water.proton-transfer-ts")
e0, _, _ = sp(d, 0, [])
en, _, _ = sp(d, 0, MULL)
en2, _, _ = sp(d, 0, MULL + ["-gfnff.charges_fragment_project", "none"])
ex, _, _ = sp(d, 0, MULL + ["-gfnff.charges_fragment_project", "eeq"])
if None in (e0, en, en2, ex):
    check("neutral TS runs", False, "a run failed")
else:
    check("neutral TS without projection", en < e0, f"E - E(EEQ) = {(en - e0) * KCAL:+.2f} kcal/mol (expected < 0)")
    check("neutral TS none == default", en2 == en, f"|dE| = {abs(en2 - en):.1e} Eh")
    check("neutral TS projection eeq", ex >= e0, f"E - E(EEQ) = {(ex - e0) * KCAL:+.2f} kcal/mol (expected >= 0)")
shutil.rmtree(d, ignore_errors=True)

# 2. charged complex
d = setup("fluoride-ch3cl.sn2-complex")
e0, t0, _ = sp(d, -1, [])
en, tn, _ = sp(d, -1, MULL)
ex, tx, out = sp(d, -1, MULL + ["-gfnff.charges_fragment_project", "eeq", "-verbosity", "2"])
if None in (e0, en, ex):
    check("ion complex runs", False, "a run failed")
else:
    moved_x = [k for k in t0 if abs(tx[k] - t0[k]) > 1e-12]
    moved_n = [k for k in t0 if abs(tn[k] - t0[k]) > 1e-12]
    check("ion complex projection eeq: Coulomb only", moved_x == ["Coulomb"],
          f"terms moved {moved_x}, dE = {(ex - e0) * KCAL:+.2f} kcal/mol")
    check("ion complex without projection: Phase 1 differs", len(moved_n) > 1,
          f"terms moved {moved_n}, dE = {(en - e0) * KCAL:+.2f} kcal/mol")
    check("log group sums", "Phase 2 group sums" in out and "ensemble" in out, "verbosity-2 lines present")

# 3. identity with the dumped EEQ charges
for name, q in (("formic-acid-water.proton-transfer-ts", 0), ("fluoride-ch3cl.sn2-complex", -1)):
    dd = setup(name)
    ref = ["-gfnff.frag_charge_model", "reference"]
    e0, _, _ = sp(dd, q, ref + ["-gfnff.dump_charges", "true"])
    dumps = glob.glob(os.path.join(dd, "charges_dump_N*.json"))
    if not dumps or e0 is None:
        check(f"identity {name}", False, "no dump"); continue
    os.rename(dumps[0], os.path.join(dd, "q.json"))
    e1, _, _ = sp(dd, q, ref + ["-gfnff.charge_source", "file", "-gfnff.charge_file", "q.json", "-gfnff.charge_scope", "all",
                               "-gfnff.charges_fragment_project", "eeq"])
    check(f"identity {name}", e1 is not None and abs(e1 - e0) < 1e-8, f"|dE| = {abs(e1 - e0) if e1 is not None else -1:.2e} Eh")
    shutil.rmtree(dd, ignore_errors=True)

# 4. errors
rc, out = run(["-sp", "mol.xyz", "-charge", "-1"] + BASE + MULL + ["-gfnff.charges_fragment_project", "bogus"], d)
check("error unknown value", rc == 1 and "unknown charges_fragment_project" in out and "Segmentation" not in out, f"rc={rc}")
shutil.rmtree(d, ignore_errors=True)
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
