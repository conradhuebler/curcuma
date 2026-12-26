"""Smallest eigenvalue of the 2x2 EEQ matrix of an atom pair versus distance (A is not SPD at short distance).

Claude Generated (Dec 2026), AI-written and machine-run only; not reviewed by a human.
PYTHON RE-IMPLEMENTATION for analysis: NOT the curcuma C++ code (src/core/energy_calculators/ff_methods/eeq_solver.cpp).
Parameters gam/alpha/chi (H, C, O) from gfnff_par.h, dgam/alpha charge factors from eeq_solver.cpp; Phase-1 charges
of water are placeholders; right-hand side is -chi only. Results say nothing about the C++ code or real GFN-FF runs.
Needs numpy and scipy, no network, writes nothing. Run from this directory. Context: docs/EEQ_LOCALINV_LOCALITY_2026-12.md
"""
# lambda_min of the 2x2 EEQ block for two atoms at distance d (bohr), base parameters of gfnff_par.h
import numpy as np
from li import *
for za,zb,name in ((1,1,"H-H"),(1,8,"O-H"),(1,6,"C-H"),(6,6,"C-C"),(8,8,"O-O")):
    out=[]
    for d in (0.6,0.8,1.0,1.2,1.4,1.8,2.1,2.9):
        X=np.array([[0,0,0],[d,0,0.]]);A,_,_=buildA(X,np.array([za,zb]),None,False)
        out.append(f"{d}:{np.linalg.eigvalsh(A)[0]:+.3f}")
    print(name," ".join(out))
