## GMTKN55 metal reactions: MAD (kcal/mol) after removing reaction classes with a reference-class problem

| selection | n | gfnff | b2 | b1s | b0 |
|---|---:|---:|---:|---:|---:|
| all metal | 105 | 255.5 | 211.6 | 211.7 | 223.3 |
| without G21IP, DIPCS10 (ionisation energies of free atoms/ions) | 98 | 197.1 | 150.0 | 150.2 | 162.6 |
| ... and without MB16-43 (artificial 16-atom clusters decomposed into hydrides/elements) | 57 | 48.3 | 42.9 | 42.8 | 42.8 |
| ... and without W4-11 (atomisation of small molecules incl. Li/Be/Na/Mg/Al) | 48 | 36.2 | 29.8 | 29.7 | 29.6 |
| MB16-43 only | 41 | 403.9 | 299.0 | 299.5 | 329.1 |
| MB16-43 without #22 (b2 OverCoord outlier) | 40 | 407.0 | 260.0 | 260.5 | 297.1 |

Subsets present among metal reactions: AL2X6 (n=6), ALK8 (n=8), ALKBDE10 (n=9), CHB6 (n=6), DC13 (n=1), DIPCS10 (n=2), G21IP (n=5), G2RC (n=2), HEAVY28 (n=14), HEAVYSB11 (n=2), MB16-43 (n=41), W4-11 (n=9)

## MOR41 bias structure (n = 41, kcal/mol)

gfnff: MAD 62.6; MD +56.4; MAD after subtracting the median error (+49.0): 42.5; Pearson r(err, ref) -0.24; err<0 n=4, err>0 n=37
b2: MAD 56.2; MD +46.6; MAD after subtracting the median error (+46.9): 38.7; Pearson r(err, ref) -0.24; err<0 n=5, err>0 n=36
b1s: MAD 57.0; MD +48.4; MAD after subtracting the median error (+46.9): 38.4; Pearson r(err, ref) -0.26; err<0 n=5, err>0 n=36
b0: MAD 58.5; MD +54.2; MAD after subtracting the median error (+54.2): 38.2; Pearson r(err, ref) -0.09; err<0 n=6, err>0 n=35

MOR41 by reaction partner (the small molecule released/consumed), gfnff / b2 MD and MAD:

| class (reactions) | n | gfnff MD | gfnff MAD | b2 MD | b2 MAD |
|---|---:|---:|---:|---:|---:|
| other | 11 | +39.5 | 46.6 | +36.1 | 42.2 |
| COD | 7 | +27.7 | 27.7 | +22.5 | 37.6 |
| CO | 5 | +47.8 | 83.1 | +18.5 | 62.8 |
| H2 | 4 | +127.7 | 127.7 | +90.3 | 90.3 |
| C2H4 | 3 | +44.4 | 44.4 | +44.2 | 44.2 |
| Bz | 2 | +61.7 | 61.7 | +62.6 | 62.6 |
| C3H8 | 1 | +116.7 | 116.7 | +117.0 | 117.0 |
| C2H6 | 1 | +36.8 | 36.8 | +36.5 | 36.5 |
| CO2 | 1 | +71.1 | 71.1 | +22.4 | 22.4 |
| AcI | 1 | +88.9 | 88.9 | +89.1 | 89.1 |
| AcCl | 1 | +74.6 | 74.6 | +79.1 | 79.1 |
| C2H4+COD | 1 | +5.3 | 5.3 | +4.8 | 4.8 |
| C2H4+PhOH | 1 | +79.6 | 79.6 | +87.0 | 87.0 |
| C2H4+PhSH | 1 | +105.7 | 105.7 | +110.5 | 110.5 |
| C2H4+PhSeH | 1 | +97.9 | 97.9 | +97.6 | 97.6 |

MOR41 by metal period (4d/5d vs 3d; elements as in the reactions; n = reactions):

| period | n | gfnff MD | gfnff MAD | b2 MD | b2 MAD |
|---|---:|---:|---:|---:|---:|
| 3d | 10 | +53.5 | 71.2 | +20.7 | 53.3 |
| 4d | 21 | +49.2 | 52.9 | +48.9 | 52.1 |
| 5d | 10 | +74.4 | 74.4 | +67.6 | 67.6 |

MOR41 metals present: Al (n=1), Co (n=1), Cr (n=3), Fe (n=1), Ir (n=6), Mn (n=1), Mo (n=3), Ni (n=3), Pd (n=2), Pt (n=3), Rh (n=6), Ru (n=10), Ti (n=1), W (n=1)
