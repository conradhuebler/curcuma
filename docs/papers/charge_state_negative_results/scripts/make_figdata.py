#!/usr/bin/env python3
# Claude Generated (Dec 10, 2026): extracts the plot data of the charge-state paper from existing JSON tables.
# No curcuma run, no ORCA run, no fit: every value is read from the files below or is a mean/difference of them.
# Sources (relative to the repository root):
#   test_cases/revgfnff_q2b_evb/f14_species_table.json   per-species PA (DLPNO, b2) and error
#   test_cases/revgfnff_q2b_evb/f15_ez_function.json     LOO-MAD of M0, M5, M5h, M6, M7
#   test_cases/revgfnff_q2b_evb/f16_ref_charges.json     Hirshfeld, CHELPG, MBIS, IAO, Loewdin, Mulliken site charges
#   test_cases/revgfnff_q2b_evb/f18_ref_charges2.json    mk and Becke site charges
#   test_cases/revgfnff_q2b_evb/f19_esp_charge_error.json, f110_esp_followup.json  charge-descriptor tests, term spans
#   test_cases/revgfnff_q2b_evb/f111_sqe_anions.json     SQE kappa scan
#   test_cases/revgfnff_q2b_evb/f112_c1_result.json      EEQ Jacobian (single parameters, singular directions)
# Output: figures/data/*.dat (whitespace tables for pgfplots) and figures/data/check_values.txt.
# Usage: python3 scripts/make_figdata.py <repo_root>
import json
import os
import sys

root = sys.argv[1] if len(sys.argv) > 1 else "../../.."
src = os.path.join(root, "test_cases", "revgfnff_q2b_evb")
here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, "..", "figures", "data")
os.makedirs(out, exist_ok=True)
check = []


def load(name):
    with open(os.path.join(src, name)) as f:
        return json.load(f)


# ---------------------------------------------------------------- Fig. 1: error per element and role
f14 = load("f14_species_table.json")["species"]
EL_ORDER = ["C", "N", "O", "P", "S", "F", "Cl", "Br", "I"]
for role in ("anion", "cation"):
    rows = [s for s in f14 if s["role"] == role]
    mean_role = sum(s["err_b2"] for s in rows) / len(rows)
    check.append(f"fig1 {role}: n = {len(rows)}, role mean err_b2 = {mean_role:.1f} (subtracted)")
    with open(os.path.join(out, f"fig1_{role}.dat"), "w") as f:
        f.write("x xj err label\n")
        for el in EL_ORDER:
            grp = sorted([s for s in rows if s["element"] == el], key=lambda s: s["err_b2"])
            for i, s in enumerate(grp):
                x = EL_ORDER.index(el)
                xj = x + (i - (len(grp) - 1) / 2) * 0.09  # deterministic jitter, display only
                f.write(f"{x} {xj:.3f} {s['err_b2'] - mean_role:.3f} {s['label'].replace(' ', '_')}\n")
    with open(os.path.join(out, f"fig1_{role}_mean.dat"), "w") as f:
        f.write("x mean n span\n")
        for el in EL_ORDER:
            e = [s["err_b2"] - mean_role for s in rows if s["element"] == el]
            if e:
                f.write(f"{EL_ORDER.index(el)} {sum(e) / len(e):.3f} {len(e)} {max(e) - min(e):.3f}\n")
                check.append(f"fig1 {role} {el}: n = {len(e)}, span = {max(e) - min(e):.1f}")

# ---------------------------------------------------------------- Fig. 2: substituent series, change relative to parent
by = {s["label"]: s for s in f14}
series = {
    "anion": [("N", ["NH2-", "CH3NH-", "(CH3)2N-"]), ("O", ["OH-", "CH3O-"]),
              ("P", ["PH2-", "CH3PH-", "(CH3)2P-"]), ("S", ["SH-", "CH3S-"])],
    "cation": [("N", ["NH4+", "CH3NH3+", "(CH3)2NH2+", "(CH3)3NH+"]), ("O", ["H3O+", "CH3OH2+", "(CH3)2OH+"]),
               ("P", ["PH4+", "CH3PH3+", "(CH3)2PH2+", "(CH3)3PH+"]), ("S", ["H3S+", "CH3SH2+", "(CH3)2SH+"])],
}
for role, sl in series.items():
    for el, labels in sl:
        p0 = by[labels[0]]
        with open(os.path.join(out, f"fig2_{role}_{el}.dat"), "w") as f:
            f.write("nme dmodel ddlpno label\n")
            for k, lab in enumerate(labels):
                s = by[lab]
                dm = s["pa_b2"] - p0["pa_b2"]
                dd = s["pa_dlpno"] - p0["pa_dlpno"]
                f.write(f"{k} {dm:.3f} {dd:.3f} {lab}\n")
                check.append(f"fig2 {role} {lab}: dPA model {dm:+.1f}, DLPNO {dd:+.1f} (rel. {labels[0]})")

# ---------------------------------------------------------------- Fig. 4: LOO-MAD bars
f15 = load("f15_ez_function.json")["models"]
with open(os.path.join(out, "fig4_ez.dat"), "w") as f:
    f.write("model anion cation\n")
    for m in ["M0", "M5", "M5h", "M6", "M7"]:
        a = f15[f"b2_anion_{m}"]["loo_mad"]
        c = f15[f"b2_cation_{m}"]["loo_mad"]
        f.write(f"{m} {a:.2f} {c:.2f}\n")
        check.append(f"fig4a b2 {m}: LOO-MAD anion {a:.1f} (n = {f15[f'b2_anion_{m}']['loo_n']}), "
                     f"cation {c:.1f} (n = {f15[f'b2_cation_{m}']['loo_n']})")

f19 = load("f19_esp_charge_error.json")
f110 = load("f110_esp_followup.json")
t = f110["tests"]["main (b2 anions)"]
check.append("f19 keys: " + ", ".join(list(f19.keys())[:12]))
rows3b = [("M0", t["A1"]["M0"])]
# F1.9 ESP slope (mk6, b2) and Becke counter-check, read from f19
def f19_row(scheme, variant):
    for key in ("tests", "results", "rows"):
        if key in f19:
            tab = f19[key]
            if isinstance(tab, dict):
                for k, v in tab.items():
                    if scheme in k and variant in k and ("csr" in k) == ("csr" in variant):
                        return v
            else:
                for v in tab:
                    if v.get("scheme") == scheme and v.get("variant") == variant:
                        return v
    return None
for scheme in ("mk6", "becke"):
    r = f19_row(scheme, "b2")
    if r is not None:
        val = r.get("loo_mad", r.get("loo"))
        rows3b.append((scheme, val))
        check.append(f"fig4b f19 {scheme} b2: {json.dumps(r)[:200]}")
rows3b += [("A1", t["A1"]["Mnd"]), ("A2", t["A2"]["loo"]), ("A3", t["A3"]["loo"]), ("A4", t["A4_eta"]["loo"])]
with open(os.path.join(out, "fig4_charge.dat"), "w") as f:
    f.write("test loo\n")
    for name, v in rows3b:
        f.write(f"{name} {v:.2f}\n")
        check.append(f"fig4b {name}: LOO-MAD {v:.2f}")
check.append(f"fig4b A1 Mn (n_heavy only) {t['A1']['Mn']:.2f}")

# ---------------------------------------------------------------- Fig. 3: term spans per element (anions)
summ = f110["aprime_summary"]
with open(os.path.join(out, "fig3_spans.dat"), "w") as f:
    f.write("el err Bond Elin Ehard Epair Coulomb Other n\n")
    for k, el in enumerate(["C", "N", "O", "P", "S"]):
        s = summ[f"anion|{el}"]
        sp = s["spans"]
        other = max(sp[x] for x in ["Angle", "Dihedral", "Inversion", "Dispersion", "Repulsion (bonded)",
                                     "Repulsion (nonbond)", "BATM", "OverCoord", "H-bonds"])
        f.write(f"{el} {s['span_err']:.2f} {sp['Bond']:.2f} {sp['E_lin']:.2f} {sp['E_hard']:.2f} "
                f"{sp['E_pair']:.2f} {sp['Coulomb']:.2f} {other:.2f} {s['n']}\n")
        check.append(f"fig3 {el}: n {s['n']}, span err {s['span_err']:.0f}, Bond {sp['Bond']:.0f}, "
                     f"Coulomb {sp['Coulomb']:.0f}, E_hard {sp['E_hard']:.0f}, max other {other:.1f}")

# ---------------------------------------------------------------- Fig. 5: charge schemes at selected sites
f16 = {s["label"]: s for s in load("f16_ref_charges.json")["species"]}
f18 = {s["label"]: s for s in load("f18_ref_charges2.json")["species"]}
lvl = "PBE0/def2-TZVPD"
schemes16 = ["hirshfeld", "chelpg", "mbis", "iao", "loewdin", "mulliken"]
schemes18 = ["mk", "becke"]
sel = ["NH4+", "CH3O-", "CN-", "PH2-"]
with open(os.path.join(out, "fig5_charges.dat"), "w") as f:
    f.write("species q2 " + " ".join(schemes16 + schemes18) + "\n")
    for k, lab in enumerate(sel):
        a = f16[lab]
        b = f18[lab]
        vals = [a["levels"][lvl]["schemes"][s]["site"] for s in schemes16]
        vals += [b["levels"][lvl]["schemes"][s]["site"] for s in schemes18]
        q2 = a["curcuma"]["q2_site"]
        f.write(f"{k} {q2:.3f} " + " ".join(f"{v:.3f}" for v in vals) + "\n")
        # long format per species for the dot plot: one row per scheme, curcuma q2 last
        safe = {"NH4+": "nh4", "CH3O-": "ch3o", "CN-": "cn", "PH2-": "ph2"}[lab]
        with open(os.path.join(out, f"fig5_{safe}.dat"), "w") as g:
            g.write("y q\n")
            for j, v in enumerate(vals):
                g.write(f"{j} {v:.3f}\n")
            g.write(f"{len(vals)} {q2:.3f}\n")
        check.append(f"fig5 {lab} (site {a['element']}): q2 {q2:+.2f}; " +
                     ", ".join(f"{s} {v:+.2f}" for s, v in zip(schemes16 + schemes18, vals)))

# ---------------------------------------------------------------- Fig. 6: SQE kappa scan and EEQ Jacobian
f111 = load("f111_sqe_anions.json")["metrics"]
with open(os.path.join(out, "fig6_kappa.dat"), "w") as f:
    f.write("kappa M0 sd dN dO\n")
    for key in ["b2|eeq|0.0", "b2|sqe|0.05", "b2|sqe|0.1", "b2|sqe|0.2", "b2|sqe|0.4", "b2|sqe|0.8"]:
        m = f111[key]
        kap = float(key.split("|")[2])
        f.write(f"{kap} {m['anion']['M0']:.3f} {m['anion']['sd_ratio']:.3f} "
                f"{m['series']['NH2-->(CH3)2N-']['model']:.2f} {m['series']['OH-->CH3O-']['model']:.2f}\n")
        check.append(f"fig6a {key}: M0 {m['anion']['M0']:.1f}, sd {m['anion']['sd_ratio']:.2f}, "
                     f"N series {m['series']['NH2-->(CH3)2N-']['model']:.0f}, O {m['series']['OH-->CH3O-']['model']:.0f}")

f112 = load("f112_c1_result.json")
with open(os.path.join(out, "fig6_single.dat"), "w") as f:
    f.write("sent pa kind el\n")
    nb = 0
    for name, pa, sent, ratio in f112["single"]:
        kind, z = name.split(":")
        if z in ("35", "53"):
            continue  # Br, I: no sentinel contains them ("blind"), not plotted
        nb += 1
        f.write(f"{max(sent, 1e-3):.4f} {max(pa, 1e-3):.4f} {kind.replace('_eeq', '')} {z}\n")
    for kind in ("chi", "gam", "alpha", "cnf"):
        with open(os.path.join(out, f"fig6_single_{kind}.dat"), "w") as g:
            g.write("sent pa el\n")
            for name, pa, sent, ratio in f112["single"]:
                k_, z = name.split(":")
                if k_ == kind + "_eeq" and z not in ("35", "53"):
                    g.write(f"{max(sent, 1e-3):.4f} {max(pa, 1e-3):.4f} {z}\n")
    check.append(f"fig6b non-blind single parameters plotted: {nb}; max ratio "
                 f"{max(r for n_, p, s, r in f112['single'] if r != float('inf')):.3f}")
with open(os.path.join(out, "fig6_sv.dat"), "w") as f:
    f.write("k parms\n")
    for k, v in enumerate(f112["pa_rms_step"][:15]):
        f.write(f"{k + 1} {v:.3f}\n")
check.append("fig6c PA RMS along singular directions: " + ", ".join(f"{v:.1f}" for v in f112["pa_rms_step"][:6]))

with open(os.path.join(out, "check_values.txt"), "w") as f:
    f.write("\n".join(check) + "\n")
print("\n".join(check))
