import csv, sys, collections
rows = list(csv.DictReader(open(sys.argv[1])))
by = collections.defaultdict(list)
for r in rows: by[r["set"]].append(r)
tot = {"n":0}
for s, rs in by.items():
    ok = [r for r in rs if r["e_old"] not in ("None","") and r["e_new"] not in ("None","")]
    fail = [r for r in rs if r not in ok]
    d = [(abs(float(r["e_new"]) - float(r["e_old"])), r) for r in ok]
    nd = sum(1 for x, _ in d if x > 0)
    nbig = sum(1 for x, _ in d if x > 1e-8)
    gd = [float(r["gmax_diff"]) for r in ok if r["gmax_diff"] not in ("", "len")]
    gtxt = sum(1 for r in ok if r["grad_text_equal"] != "1")
    print(f"{s}: n={len(rs)} compared={len(ok)} failed_any={len(fail)} (both failed {sum(1 for r in fail if r['e_old'] in ('None','') and r['e_new'] in ('None',''))}) dE!=0: {nd} dE>1e-8: {nbig} max|dE|={max([x for x,_ in d] or [0]):.3e} max|dg|={max(gd or [0]):.3e} grad_text_differs={gtxt} time old/new sum {sum(float(r['t_old']) for r in rs):.0f}/{sum(float(r['t_new']) for r in rs):.0f} s")
    for x, r in sorted(d, key=lambda t: -t[0])[:int(sys.argv[2]) if len(sys.argv)>2 else 10]:
        if x > 0: print(f"   {x:.3e} {r['name']} {r['e_old']} {r['e_new']} g={r['gmax_diff']}")
    for r in fail[:10]: print("   FAIL", r["name"], r["e_old"], r["e_new"])
