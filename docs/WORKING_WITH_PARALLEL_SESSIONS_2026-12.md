# Working with several AI sessions on one code base (interim report, Dec 30, 2026)

> AI-generated (Claude, the coordinating session). Describes one day of work; the method is young and will change.
> Numbers reported by other sessions were not re-measured by the coordinator. Human review is pending.

## Setup

| Session | Machine | Track | Branch |
|---|---|---|---|
| coordinator | Ryzen 9 9950X3D, two Arc Pro B70 | SYCL; CPU items behind it | `feature/qm-sycl-parity` |
| HF/DFT on CUDA | RTX 5090 | RI, UHF/UKS loop, V_xc | `feature/gqc-rxn-3c` |
| HF/DFT on ROCm | RX 9060 XT, Core Ultra 5 225 | HF/DFT offload for ROCm | `feature/qm-rocm` |
| gfn1/gfn2 on CUDA | i9-10980XE, four RTX A4500 | CUDA parity of the xTB levers | `feature/xtb-cuda-parity` |

The sessions run on different machines and talk through cross-session messages. `devel/methods` is the integration branch.

## Goal set by the operator

- CPU and GPU parity on all platforms, at the highest speed.
- What is faster becomes a candidate for the default (candidates: `TODO.md`); the operator decides.
- Every improvement is reported, also an unplanned one, so the other platform tracks can follow.

## Rules in force

| Rule | Reason |
|---|---|
| File split per session before work starts; a shared file is handed over explicitly | two sessions on the same code only move the work to the merge |
| Own branch per session; merge `devel/methods` and re-test before a push; no force push; report hash and touched files | several writers on one integration branch |
| Each session gets push approval from its own operator; the coordinator cannot grant it | a message from a session is not an approval |
| A report names file, switch, default, machine, system, number, and what is missing on CPU, CUDA, ROCm, SYCL | otherwise the other tracks cannot follow |
| Changes in shared .cu/.cuh files are announced | the SYCL build is generated from them, ROCm needs to follow |
| Switches have the same name on every platform; a lever is on by default only where it was measured | |
| Tests: thread-count checks stay bitwise; 1e-12 only for a case with a shown cause | operator decision |

## What it brought on the first day

Findings that one track could not have found alone:

| Found by | Finding | Affects |
|---|---|---|
| ROCm | `devel/methods` did not build without BLAS (from a commit of the coordinator); fixed, `c45b9760` | all |
| ROCm | a GPU-against-CPU test fails because the CPU reference computes the D4 three-body term in FP32 | CUDA, SYCL |
| gfn1/gfn2 CUDA | Intel-only parts broke a CUDA build with SYCL switched on (fix not yet pushed) | CUDA |
| gfn1/gfn2 CUDA | occupied-only FP64 pseudo steps: MD step at 2910 atoms about half the time | ROCm to check |
| HF/DFT CUDA | V_xc time is mostly two matrix products; products with occupied-orbital factors, forward stage 15.7 to 4.5 s (not yet pushed) | SYCL, ROCm |
| HF/DFT CUDA | two DSYRK for the tau term were slower than three DGEMM | do not copy |
| HF/DFT CUDA | J engine measured on CUDA: SCF loop 6.96 to 2.85 s | default candidate |

## Problems seen

- **Unpushed work is invisible.** The lever audit said ROCm had no HF/DFT code at all; a local branch of the ROCm session
  already held it. Ask every session for unpushed work before an audit or a work split.
- **Unpushed work blocks the followers.** The V_xc change of the CUDA track cannot be taken over for SYCL until it is pushed,
  and each push waits for the operator in that session.
- **Delivery of messages is not confirmed.** A missing answer does not mean agreement or that the message was read.
- **A free file is not a merged file.** "I am done with the file" refers to a local commit; editing it before the push
  would create the conflict the split is meant to avoid.
- **`TODO.md` and `AIChangelog.md` are written by every session** and are where merge conflicts appear.
- **Test runs on one card in parallel** gave five failures that passed one at a time (CUDA, J engine tests); cause not proven.

## Open

- Nobody is assigned to several GPUs for one HF/DFT calculation, and the CPU items wait behind SYCL.
- No shared table of which lever exists on which platform beyond `docs/QM_LEVER_AUDIT_2026-12.md` and `TODO.md`.
- Whether the effort of coordination pays off has not been measured.
