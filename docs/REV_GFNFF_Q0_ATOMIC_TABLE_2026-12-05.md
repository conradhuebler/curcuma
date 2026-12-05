# RWP-Q Q0: atomic charge-state table, ground configurations (Dec 5, 2026, 🤖 ⚙️)

Source: `_q0_orca` jobs `B_atom_<El>_q<-1|0|+1>_*` (archive copy: `_agent_artifacts_2026-11-18/q0/q0_summary.json`, key `B`), ORCA 6.1.0, free atoms and
ions in their ground configuration, one atom per job (n = 1 per element and method). IE = E(+1) - E(0), EA = E(0) - E(-1), chi = (IE + EA)/2, J = IE - EA
(E(q) = chi q + 1/2 J q^2, the EEQ/EEM root). Best available method per element: CCSD(T) (atoms with a cc basis), else r2SCAN with a quadruple-zeta
basis (`r2qz_int`, integer occupations). Hybrid valence states (promoted configurations) are NOT in this table; they need the promoted-configuration
jobs (not run: ORCA has no fixed fractional occupations for them) or a state-averaged CASSCF (not tried).

| El | method | IE / eV | EA / eV | chi / eV | J / eV |
|---|---|---|---|---|---|
| C | CCSD(T) | 11.21 | 1.24 | 6.23 | 9.97 |
| N | CCSD(T) | 14.50 | -0.23 | 7.14 | 14.73 |
| O | CCSD(T) | 13.51 | 1.40 | 7.46 | 12.11 |
| F | CCSD(T) | 17.35 | 3.38 | 10.37 | 13.97 |
| Si | CCSD(T) | 8.14 | 1.40 | 4.77 | 6.74 |
| P | CCSD(T) | 10.50 | 0.69 | 5.60 | 9.81 |
| S | CCSD(T) | 10.25 | 2.04 | 6.15 | 8.21 |
| Cl | CCSD(T) | 12.89 | 3.61 | 8.25 | 9.28 |
| Br | CCSD(T) | 11.81 | 3.50 | 7.66 | 8.31 |
| I | r2SCAN/QZ | 10.54 | 3.26 | 6.90 | 7.28 |

Checks (experimental values quoted from memory, not looked up): CCSD(T) reproduces the known IE and EA of F, Cl, O, C within about 0.1 eV (e.g. F EA 3.38 vs
3.40, Cl EA 3.61 vs 3.61, O EA 1.40 vs 1.46, C IE 11.21 vs 11.26); r2SCAN-3c integer-occupation EA is 0.3 to 0.6 eV too low for F (2.80), N (-0.73),
P (0.41). Not tested: that atomic chi and J transfer to charge-state energies in molecules (the first real Q0 measurement, needs the F- + H2O / PA26
balance); the hold-out harness is `scripts/q0_holdout.py` (agent job running). Missing: H, B, metals, Z > 53.
