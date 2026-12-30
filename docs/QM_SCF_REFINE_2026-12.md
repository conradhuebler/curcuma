# Native QM SCF: rotation of the orbitals instead of a full diagonalisation (Dec 30, 2026)

> 🤖 AI-generated, ⚙️ machine-tested on one machine (8 threads). Human production testing is pending.

`-qm.scf_refine on` (default off), closed-shell SCF loop on the host (`hf`, `hf-3c`, density functionals, double hybrids; also with J/K or
V_xc on a GPU, for example `-qm.ri j -gpu sycl`). Code: `qm_orbital_refine.h`, called from `QMEngine::runSCF`.

## Method

With the orbitals U = X^-1 C of the last iteration (occupied U_o in FP64, virtual U_v in FP32) and the new Fock matrix F' = X^T F X:

    H_oo = U_o^T F' U_o  (diagonalised, FP64)      R = F' U_o - U_o H_oo      T = U_v^T R
    theta_ki = -T_ki / (e_k - e_i)                 U_o <- orth(U_o + U_v theta)

- F' U_o is formed as X^T (F (X U_o)); X^T F X and new virtual orbitals are not made. R is FP64 and zero at the solution.
- The occupied block is solved exactly, so core levels need no separate treatment.
- A full diagonalisation runs while the last density change is above 0.015 sqrt(number of occupied orbitals), when the largest angle is
  above 0.003 or the gap below 0.02 Eh, and for the converged orbitals and density. Same idea as `XTB::refineStep()` ([SQM_THREADING.md](SQM_THREADING.md)).

## Measured

- Tests `qm_refine_*` (tight SCF, energy and gradient on against off): water, Br2, HBr, O3, CH3I with ECP (exact, RI-JK, integral-direct).
- The virtual orbitals stay those of the last diagonalisation, so an early start costs iterations: CH3I/HF needs 17 without, 27 when
  angles up to 0.1 or 0.03 are accepted, 17 with 0.01 and 0.003. A second rotation per iteration also cures it, for twice the time.
- Up to four rotations per iteration gave no fewer iterations on caffeine and C18H32O16.
- Time, def2-SVP, J/K and V_xc on one Arc Pro B70, eigensolves on 8 CPU threads (n = 2 for the first two rows, else 1); same energies in
  8 decimals and the same iteration counts:

| Molecule | Method | Iterations, rotated | Eigensolves off / on (ms) | SCF loop off / on (s) |
|---|---|---|---|---|
| C18H32O16, 636 functions | pbe, RI-J | 15, 8 | 196 / 145 | 5.93 / 5.89 |
| caffeine | b3lyp, RI-JK | 15, 7 | 39 / 29 | 1.34 / 1.31 |
| caffeine | hf, RI-JK | 15, 8 | 37 / 26 | 0.39 / 0.37 |
| 3 urea + 8 water | pbe, RI-J | 15, 7 | 94 / 73 | 2.93 / 2.91 |
| 3 urea + 8 water | hf, RI-JK | 13, 7 | 77 / 55 | 1.77 / 1.76 |

The eigensolve is 2 to 10 % of the SCF loop, the gain on the loop 1 to 4 %, which is near the scatter for the smaller molecules.

## Not covered

Open shells, the device-resident SCF loop (a warning says so), `-opt` and `-md` runs, molecules above 636 functions, metals. FP32 full
diagonalisations in the early iterations are not implemented.
