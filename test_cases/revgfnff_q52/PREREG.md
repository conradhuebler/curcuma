# Q52 pre-registration (written before any b2 or re-run number was seen; 2026-12-22)

Data: copy of the hybrid-frames artefact (energies.csv, geometries in geoms/), n = 1 per structure.
Quantity: E_int = E(complex) - sum E(fragment at complex geometry), kcal/mol (kJ/mol = 4.184 x), water = 3 atoms, solute = first n atoms.
Binary: test_cases/revgfnff_q51/curcuma_release_m (md5 b7e83126), `-sp`, methods `revgfnff` (preset b2 = default) and `gfnff`; at most 4 threads.
Reference: GFN2 from energies.csv; for the N-acceptor dimers (not in the csv) GFN2 run with the same binary. GFN2 is not a safe reference
(too weak at amino N, too attractive at C-H...O, README); agreement with GFN2 alone is not evidence that b2 is right.

Check 0: plain gfnff must reproduce the csv gfnff column; deviation > 0.05 kcal/mol is reported (and the csv column is then not used as the gfnff value).

Sets (n structures): water clusters w2, c2-c13 (9 files; w2 and c2 are the same dimer), receptor-water r2, r6, r12.opt, r12 (4), sugar-water s1-s12 (6),
N-acceptor dimers (10 files: nh3, meNH2, me2NH, MeCN, pyridine, imidazole, aniline_w.opt, aniline_d, aminopyridine_w.opt, aminopyridine_d; water = last 3 atoms).

Criteria per set:
- C1: mean |E_int(b2) - E_int(GFN2)| < mean |E_int(gfnff) - E_int(GFN2)|.
- C2: no set worsens by more than 0.5 kcal/mol in that mean absolute deviation (b2 minus gfnff <= +0.5).
- Additional (from REV_GFNFF_QMMM_LEVERS K2): at r12 (FF-MD geometry) b2 E_int not more than 5 kcal/mol more negative than gfnff.
- A set passes when C1 and C2 hold. n per set is small (4 to 10), single structures, so a pass is not a statistic; sets are not pooled.
Nothing in this file is changed after the data; later additions are marked "post hoc" in the report.
