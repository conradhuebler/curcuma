#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q54; AI-generated, machine-run only, not reviewed). Shared definitions of the Q54 study; reuses the Q49 scripts.
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); Q49 = os.path.join(os.path.dirname(HERE), 'revgfnff_q49'); sys.path.insert(0, Q49)
import q49_orca as Q
# name: (smiles, class)
NEW = {'ethylamine': ('CCN', 'prim'), 'isopropylamine': ('CC(C)N', 'prim'), 'diethylamine': ('CCNCC', 'sec'), 'pyrrolidine': ('C1CCNC1', 'sec'),
       'dimethylethylamine': ('CCN(C)C', 'tert'), 'nmethylpyrrolidine': ('CN1CCCC1', 'tert'), 'imidazole': ('c1c[nH]cn1', 'arom'), 'pyrimidine': ('c1cncnc1', 'arom'),
       'pyridazine': ('c1ccnnc1', 'arom'), 'mepyridine2': ('Cc1ccccn1', 'arom'), 'nmethylaniline': ('CNc1ccccc1', 'conj'), 'ptoluidine': ('Cc1ccc(N)cc1', 'conj'),
       'acetonitrile': ('CC#N', 'nitrile'), 'hcn': ('C#N', 'nitrile'), 'methylenimine': ('C=N', 'imine'), 'nmethylmethylenimine': ('C=NC', 'imine')}
OLD = {'nh3': 'nh3', 'ch3nh2': 'prim', 'me2nh': 'sec', 'me3n': 'tert', 'pyridine': 'arom', 'aniline': 'conj'}   # Q49 N complexes (geometries reused from q49 geoms)
OREF = ['h2o', 'ch3oh', 'me2o', 'formamide']
CLASS = {**OLD, **{k: v[1] for k, v in NEW.items()}}
NAMES = list(NEW)            # complexes run in Q54
def geom(n): return f'{Q49}/geoms/{n}.xyz' if n in OLD or n in OREF else f'{HERE}/geoms/{n}.xyz'
ALL = list(OLD) + NAMES + OREF
