"""Compares two results.jsonl files of real_run.py run by run (same name and variant): iterations, energy, fallback.

Claude Generated (Dec 2026), AI-written, machine-run only; not reviewed by a human.
Used for the regression check of the row-sum clamp: runs without a fallback before must be unchanged (iterations and the
printed energy), runs with a fallback before are listed with their new iteration count.
Usage: python real_compare.py OLD.jsonl NEW.jsonl [OLD2.jsonl NEW2.jsonl ...]
"""
import json
import sys


def load(p):
    return {(r["name"], r["variant"]): r for r in (json.loads(l) for l in open(p) if l.startswith("{"))}


tot = same = 0
fixed, changed, missing = [], [], []
args = sys.argv[1:]
for old_p, new_p in zip(args[0::2], args[1::2]):
    old, new = load(old_p), load(new_p)
    for k, o in old.items():
        n = new.get(k)
        if n is None or n.get("rc") != 0 or n.get("iters") is None:
            missing.append((k, None if n is None else n.get("rc")))
            continue
        tot += 1
        if o["fallback_warnings"] and not n["fallback_warnings"]:
            fixed.append((k, o["iters"], n["iters"]))
        elif o["iters"] == n["iters"] and o.get("energy_Eh") == n.get("energy_Eh") and o["fallback_warnings"] == n["fallback_warnings"]:
            same += 1
        else:
            changed.append((k, o["iters"], n["iters"], o.get("energy_Eh"), n.get("energy_Eh"), o["fallback_warnings"], n["fallback_warnings"]))
print(f"compared {tot} runs: {same} identical (iterations, energy, fallback), {len(fixed)} fallbacks repaired, {len(changed)} changed, {len(missing)} missing or failed")
for k, a, b in fixed:
    print(f"  repaired: {k[0]} {k[1]}: Jacobi count {a} -> localinv {b}")
for c in changed:
    print(f"  CHANGED: {c}")
for m in missing:
    print(f"  MISSING: {m}")
