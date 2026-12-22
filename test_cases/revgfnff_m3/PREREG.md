# M3 PREREG (Dec 22, 2026, written before the Part B runs)

Observation from M2 (n = 1 run per backend, plain gfnff, 2035-atom crystal `test_cases/revgfnff_m2/md_diag_*`, ppcg diag,
5 fs at 0.5 fs, 8 threads): CPU and CUDA MD start equal (6 printed digits), diag record 0 (written after the first
integration step) differs by 9.6e-6 Eh and max |dq| 7.6e-4 e, growing to 6.4e-5 Eh at record 9. The single point at the
start geometry agrees to 1.2e-11 Eh, |dg| 3e-14 Eh/A. Re-read from the files before writing this: max |dq| per record
stays 7.6e-4 to 8.2e-4 e (does not grow), dE grows; positions of the NVE runs differ by 2e-6 A at frame 2 (print precision 1e-6 A).

Questions: real difference or report quantity; before the merge or not.

Hypotheses and the observation that refutes each:
- H1 report quantity: the diag file writes different charge sets on CPU and GPU (EEQ vs fragment-rule charges, or the
  charges of the previous call), the energies themselves agree. Refuted if CPU and GPU energies at the same geometry in
  the MD (or batch) path differ by more than 1e-9 Eh; then at most the dq part can be a report effect.
- H2 HB/XB list: the device builds the HB/XB list with another order/threshold or freezes it. Refuted if the difference
  stays (same size) with the HB/XB update forced every step (M2: stays) and in a batch single point without MD bookkeeping;
  confirmed only if switching HB/XB off removes it.
- H3 far-field threshold 6.5 (post-merge) vs 6.0 (pre-merge): refuted if `-gfnff.farfield_shortcut false` leaves the
  CPU-GPU difference unchanged (> 1e-9 Eh) and the pre-merge pair (ABI 54) shows the same difference.
- H4 nondeterminism / threads: refuted if CPU 1 thread vs CPU 8 threads agree to < 1e-9 Eh per step and two GPU runs are
  equal to < 1e-9 Eh, while CPU vs GPU differ by ~1e-5 Eh.
- H5 state of a reused calculator (second and later calls differ from the first call on one backend; e.g. a list, cache
  or warm start updated only on one side): refuted if fresh single points (new calculator per frame) on the MD frames show
  the same CPU-GPU difference as the MD; supported if fresh single points agree to 1e-10 and reused-calculator calls
  (MD or `-sp -batch`) do not.

Classification target: "already before the merge" (pre-merge host 9c605c99 + ABI-54 plugin from e0f86ade show it),
"from devel" (devel CUDA build shows it, only if cheap), or "new by the merge" (pre-merge pair clean, merged build not).

Measurements: (1) merged build, CPU 1 thread vs CUDA, same MD as M2 (diag records full precision); CPU 8 threads; GPU twice.
(2) Same with the pre-merge pair; host-only differences 9c605c99..e0f86ade are frag_charge_counterion (opt-in), no GPU source.
(3) Fresh and batch single points on the CPU MD frames, CPU vs CUDA. (4) farfield_shortcut false. (5) devel only if cheap.
