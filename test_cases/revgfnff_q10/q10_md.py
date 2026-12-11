#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 16, 2026, RWP8 Q10; AI-generated, machine-tested only).
"""Q10 runner: react NVE with corner-consistent undo (docs/REV_GFNFF_Q10_UNDO_IN_PLACE_2026-12-16.md).

Same protocol as test_cases/revgfnff_q9/q9_md.py (= Q8 E0: Q7 eq start states, Q8 BASE flags, 5 ps NVE, csv row every
0.25 fs, 1 thread, cl_w30 and h3o_w30, seeds 42-44). NOTE: -md.time_step 0.125 is overridden by the restart file
(dT 0.25): every run integrates at 0.25 fs (log line 'time_step').

  R0   Q8 E0 flags, new binary, switch off (bitwise gate against Q9 R0 / Q8 E0)
  C0   + -gfnff.react_corner_consistent true                          (acceptance arm 1)
  C1   + react_corner_consistent + react_undo_energy_consistent true   (acceptance arm 2)
  D0   switch off + CURCUMA_REACT_SURFJUMP=1 CURCUMA_REACT_Q10=1 (mechanism: per-undo decomposition, Q10UNDO lines)
  C0d / C1d  C0 / C1 + the same diagnostics
  R0e / C0e  R0 / C0 + CURCUMA_REACT_EVENTLOG=1 (one REACT_EV line per event kind)
  Pce / Phe  C0e with only the copy part / only the HB part of the switch (CURCUMA_Q10_PART=copy|hb, diagnostic)
  Ph / Ph1   C0 / C1 with only the HB part (CURCUMA_Q10_PART=hb; information, not an acceptance arm)
  C1c2       C1 + -gfnff.rev_window_c2 true (C2 blend window; diagnostic of the remaining dt-dependent drift)
  R0w / C0w / C1w  R0 / C0 / C1 + CURCUMA_REACT_WORKCHECK=1 (work mismatch per call, trajectory unchanged; q10_work.py)

usage: python3 q10_md.py --curcuma BIN [--jobs 6] [--arms C0,C1] [--out DIR] [--maxtime FS] [--systems ...] [--seeds ...]
"""
import os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q9'))
import q9_md  # noqa: E402

DIAG = {'CURCUMA_REACT_SURFJUMP': '1', 'CURCUMA_REACT_Q10': '1'}
CC = ['-gfnff.react_corner_consistent', 'true']
UE = ['-gfnff.react_undo_energy_consistent', 'true']
q9_md.ARMS.clear()
q9_md.ARMS.update({
    'R0': ([], None),
    'C0': (CC, None),
    'C1': (CC + UE, None),
    'D0': ([], DIAG),
    'D1': (UE, DIAG),
    'C0d': (CC, DIAG),
    'C1d': (CC + UE, DIAG),
    'R0e': ([], {'CURCUMA_REACT_EVENTLOG': '1'}),
    'C0e': (CC, {'CURCUMA_REACT_EVENTLOG': '1'}),
    'Pce': (CC, {'CURCUMA_REACT_EVENTLOG': '1', 'CURCUMA_Q10_PART': 'copy'}),
    'Phe': (CC, {'CURCUMA_REACT_EVENTLOG': '1', 'CURCUMA_Q10_PART': 'hb'}),
    'Ph': (CC, {'CURCUMA_Q10_PART': 'hb'}),
    'Ph1': (CC + UE, {'CURCUMA_Q10_PART': 'hb'}),
    'C1c2': (CC + UE + ['-gfnff.rev_window_c2', 'true'], None),
    'R0w': ([], {'CURCUMA_REACT_WORKCHECK': '1'}),
    'C0w': (CC, {'CURCUMA_REACT_WORKCHECK': '1'}),
    'C1w': (CC + UE, {'CURCUMA_REACT_WORKCHECK': '1'}),
})

if __name__ == '__main__':
    if '--out' not in sys.argv:
        sys.argv += ['--out', f'{HERE}/runs']
    q9_md.main()
