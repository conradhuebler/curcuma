# Third-party notices

Data from other projects that is compiled into the curcuma binary, with its license. Code libraries under `external/`
carry their own license files and are not listed here.
The last section lists the runtime libraries that the release binaries of the CI ship next to curcuma.

## Basis Set Exchange (built-in basis sets of the native QM engine)

**What is derived from it.** The GENERATED headers `src/core/energy_calculators/qm_methods/qm_basis_data_*.h` and
`qm_basis_tables.h` (written by `scripts/qm_basis_export_tables.py`, BSE repository commit
`4adaf1372c7101620ca1a9f3130be9ae97fb8f30`, master of 2026-08-07, downloaded 2026-11-01; every generated header carries
source, commit and the BSD-3 text below). Stage 1 (Nov 2026) built in five sets for H-Ne; stage 2 (Nov 2026) every def2
set of the BSE for every element it has:

| Built-in sets | Elements | BSE source (`basis_set_exchange/tests/sources/`) |
|---|---|---|
| def2-SVP, def2-SV(P), def2-TZVP, def2-TZVPP, def2-QZVP, def2-QZVPP | H-Rn (86) | `<name>.1.tm.bz2` |
| def2-SVPD, def2-TZVPD, def2-TZVPPD, def2-QZVPD, def2-QZVPPD | H-La, Hf-Rn (72) | `<name>.1.tm.bz2` |
| def2-mTZVP, def2-mTZVPP | H-Rn, Th-Lr (100) | `def2-mtzvp(p).1.tm.bz2` |
| def2-universal-JFIT, def2-universal-JKFIT, def2-SV(P)-JKFIT | H-Rn (86) | `<name>.1.tm.bz2` |
| def2-mTZVPP-RIJ | H-Ar, Fe (19) | `def2-mtzvpp-rij.1.tm.bz2` |
| def2-{SVP,SV(P),SVPD,TZVP,TZVPP,TZVPD,TZVPPD,QZVPP,QZVPPD}-RIFIT | H-La, Hf-Rn (72) | `<name>.1.tm.bz2` |
| def2-QZVP-RIFIT | H-Ca, Ga-Sr, In-Ba, Tl-Rn (42) | `def2-qzvp-rifit.1.tm.bz2` |
| def2-ECP (effective core potentials, Turbomole text, used by `qm_ecp.cpp` since Nov 2026) | Rb-Rn (50) | `def2-ecp.1.tm.bz2` |
| MINIX (stage 5a, Nov 2026: H-Rn) | H-Rn (86) | MINIS part H-Ar: `basis_set_exchange/data/huzinaga/MINI-scaled.0.json` ('Scaled MINI'); K-Zn: `data/AHLRICHS_VDZ.0.table.json` ('Ahlrichs VDZ' = SV); Ga-Rn: `def2-svp.1.tm.bz2` |
| MINIX-ECP (stage 5a) | Rb-Rn (50) | `def2-ecp.1.tm.bz2`; In-Xe, Tl-At: `data/STUTTGART_RLC-ECP.0.table.json` ('Stuttgart RLC ECP'), rewritten as below |

def2 data: every exponent/coefficient token unchanged except a Fortran `D` exponent marker written as `E`; shell order as
in the `.tm` source. The generator checks each set against the BSE json data composed the way BSE composes it
(`data/<name>.1.table.json` -> element json -> component files): same elements, same numbers as IEEE doubles for every
primitive; it reports where only the spelling of a number (`.80` vs `0.80`) or the shell order differs (shell order differs
for many elements, e.g. H-Ne of the diffuse sets, because BSE composes base + add files). The ECP sections inside the
orbital `.tm` files equal `def2-ecp.1.tm.bz2`; BSE's def2-mTZVP/-mTZVPP carry no ECP for any element.

**Turbomole origin.** The BSE file headers of the def2 sets state `Version: 1  (Data from Turbomole 7.3)`; the BSE notes
name Florian Weigend as original contributor (PI F. Weigend, R. Ahlrichs). The owner decided that the BSE BSD-3 notice
suffices; the Turbomole terms themselves were **not verified**. For MINI-scaled the BSE notes name David Feller as original
contributor (15 Jan 2007).

**Shipped files.** The files in `src/core/energy_calculators/qm_methods/` stay in the repository and take precedence over
the built-in copies when found in the basis search path. `def2-SV(P).dat` (86 elements) has the same numbers as BSE for
every element; for 37 elements beyond Ne (Sc-Zn, Rb, In-Xe, Ce-Lu, Tl-Rn) its shell order differs from the `.tm` source
(not a number difference; an earlier note of "33 differing elements beyond Ar" was this order difference).

**MINIX.** Composition from R. Sure, S. Grimme, J. Comput. Chem. 2013, 34, 1672-1685, Table 1:

| Elements | MINIX |
|---|---|
| H-He, B-Ne | MINIS |
| Li-Be | MINIS + 1(p) |
| Na-Mg | MINIS + 1(p) |
| Al-Ar | MINIS + 1(d) |
| K-Zn | SV |
| Ga-Kr | SVP |
| Rb-Xe | def2-SV(P) with ECP |

Built in: H-Rn (stage 5a, Nov 2026; H-Ne before), composed as ORCA 6.1 exports MINIX (`orca_exportbasis -b minix`,
the reference for HF-3c here). Per element:

| Element | Exponents | Contraction coefficients |
|---|---|---|
| H-Ar (MINIS shells) | BSE MINI-scaled | BSE MINI-scaled, each contraction renormalised to a unit-norm contracted function, 10 decimals |
| Li, Be, Na, Mg (added p shell: 0.1 / 0.25 / 0.05 / 0.2, coefficient 1) | ORCA 6.1 `orca_exportbasis -b minix` (not in BSE) | ORCA 6.1 |
| Al-Ar (added d shell: 0.30, 0.35, 0.45, 0.55, 0.65, 0.696) | ORCA 6.1 export tokens (equal to the def2-SV(P) d of BSE) | ORCA 6.1 |
| K-Zn | BSE 'Ahlrichs VDZ' json tokens (= SV) | unchanged |
| Ga-Rn | BSE def2-SVP Turbomole tokens (Table 1 says SVP for Ga-Kr, def2-SV(P) for Rb-Xe; ORCA's MINIX has the def2-SVP f shell for Y-Cd and La-Hg, so it is def2-SVP throughout) | unchanged |

**MINIX-ECP** (Rb-Rn, the ECPs ORCA 6.1 assigns to MINIX, `-qm.ecp MINIX-ECP`, automatic for MINIX): def2-ECP for
Rb-Cd, Cs-Hg and Rn; for In-Xe and Tl-At ORCA uses the large-core Stuttgart ECPs (ECP46MWB, ECP78MWB; Bergner et al.,
Mol. Phys. 80, 1431 (1993)) together with the def2-SVP valence basis. BSE writes these with semi-local s, p, d, f (and
g for Xe and Tl-At) potentials and a zero local potential; ORCA's export takes the f potential as the local part
(every l < 3 block becomes U_l - U_f) and has no g potential, and for Po its d block additionally contains -U_g. The
generator reproduces ORCA's form from the BSE numbers (`minix_ecp()`).

**ORCA 6.1 comparison of MINIX H-Rn and MINIX-ECP** (`--compare-orca`, 2026-11-01, strict for MINIX): 989 shells,
exponents within the rounding of ORCA's 10th decimal (max abs. diff 5.0e-11), normalised coefficients max abs. 1.1e-8
in ORCA's scale (Ce s shells, strongly cancelling contractions printed with 10 decimals); MINIX-ECP: 50 elements, same
core sizes and potentials, max rel. diff 2.2e-8 (ORCA's own data have fewer digits for Y-Cd, Xe, Hf-Hg; the BSE values
are kept).

The renormalised BSE coefficients equal the ORCA 6.1 export and the shipped `MINIX.dat` token for token (raw BSE
coefficients differ from them by up to 1.1e-6 relative, a pure normalisation factor per contraction).

**ORCA 6.1 cross-check** (`orca_exportbasis -b <name>`, H-Ne, measured 2026-11-01 with
`scripts/qm_basis_export_tables.py --compare-orca DIR`; ORCA prints 10 decimals and renormalises contractions, so
coefficients are compared after normalising both sides; shells matched by L, length and exponents):

| Set (ORCA name) | shells | exponents, max rel. diff | coefficients (normalised), max rel. diff | max abs. diff (ORCA scale) |
|---|---|---|---|---|
| def2-SVP, def2-SV(P) | 52, 51 | 5.1e-10 | 1.5e-08 | 8.6e-11 |
| def2-SVPD | 71 | 1.6e-09 | 1.5e-08 | 8.6e-11 |
| def2-TZVP, -TZVPP, -TZVPD, -TZVPPD | 91-115 | <= 1.7e-09 | 2.7e-07 | 1.9e-10 |
| def2-QZVP, -QZVPP, -QZVPD, -QZVPPD | 149-166 | 2.0e-09 | 1.7e-06 | 2.4e-10 |
| def2-mTZVP, def2-mTZVPP | 74, 78 | 1.1e-09 | 2.7e-07 | 1.9e-10 |
| def2-universal-JFIT (def2/J), -JKFIT (def2/JK) | 130, 199 | 0 | <= 3.5e-09 | 5.5e-11 |
| def2-mTZVPP-RIJ (def2-mTZVPP/J) | 103 | 1.5e-10 | 4.7e-10 | 5.3e-11 |
| def2-<X>-RIFIT (def2-<X>/C), X = SVP, SVPD, TZVP, TZVPP, TZVPD, TZVPPD, QZVPP, QZVPPD | 129-313 | 0 | <= 1.3e-09 | 5.5e-11 |
| MINIX | 26 | 0 | 0 | 0 |

All differences are at the 1e-10 print resolution of ORCA (the larger relative values belong to small coefficients). Not
compared (ORCA 6.1 has no such name): def2-SV(P)-JKFIT, def2-SV(P)-RIFIT, def2-QZVP-RIFIT, def2-ECP. Elements beyond Ne
were not compared with ORCA.

**License of the Basis Set Exchange** (BSD-3-Clause, https://github.com/MolSSI-BSE/basis_set_exchange, file `LICENSE`),
reproduced verbatim:

```
Copyright (c) 2020 The Molecular Sciences Software Institute, Virginia Tech

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions
are met:

1. Redistributions of source code must retain the above copyright
notice, this list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright
notice, this list of conditions and the following disclaimer in the
documentation and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of its
contributors may be used to endorse or promote products derived
from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
POSSIBILITY OF SUCH DAMAGE.
```

**References.** def2: F. Weigend, R. Ahlrichs, Phys. Chem. Chem. Phys. 7, 3297-3305 (2005); A. Schaefer, H. Horn,
R. Ahlrichs, J. Chem. Phys. 97, 2571-2577 (1992); QZVP: F. Weigend, F. Furche, R. Ahlrichs, J. Chem. Phys. 119,
12753-12762 (2003); diffuse sets: D. Rappoport, F. Furche, J. Chem. Phys. 133, 134105 (2010); lanthanides: R. Gulde,
P. Pollak, F. Weigend, J. Chem. Theory Comput. 8, 4062-4068 (2012). def2-mTZVP: J. G. Brandenburg et al., J. Chem. Phys.
148, 064104 (2018); def2-mTZVPP and -RIJ: S. Grimme et al., J. Chem. Phys. 154, 064103 (2021). def2-universal-JFIT:
F. Weigend, Phys. Chem. Chem. Phys. 8, 1057-1065 (2006); def2-universal-JKFIT, def2-SV(P)-JKFIT: F. Weigend, J. Comput.
Chem. 29, 167-175 (2008). RIFIT: F. Weigend, M. Haeser, H. Patzelt, R. Ahlrichs, Chem. Phys. Lett. 294, 143-152 (1998);
C. Haettig, Phys. Chem. Chem. Phys. 7, 59-66 (2005); A. Hellweg, C. Haettig, S. Hoefener, W. Klopper, Theor. Chem. Acc.
117, 587-597 (2007); A. Hellweg, D. Rappoport, Phys. Chem. Chem. Phys. 17, 1010-1017 (2015). def2-ECP (per element, as
listed by BSE): Andrae et al. Theor. Chim. Acta 77, 123 (1990); Dolg et al. Theor. Chim. Acta 75, 173 (1989) and J. Chem.
Phys. 90, 1730 (1989); Leininger et al. Chem. Phys. Lett. 255, 274 (1996); Kaupp et al. J. Chem. Phys. 94, 1360 (1991);
Metz et al. J. Chem. Phys. 113, 2563 (2000) and Theor. Chem. Acc. 104, 22 (2000); Peterson et al. J. Chem. Phys. 119,
11113 (2003); Dolg et al. Theor. Chim. Acta 85, 441 (1993); Cao, Dolg J. Chem. Phys. 115, 7348 (2001). MINIX/HF-3c:
R. Sure, S. Grimme, J. Comput. Chem. 2013, 34, 1672-1685. Basis Set Exchange: B. P. Pritchard et al., J. Chem. Inf.
Model. 59, 4814-4820 (2019). MINIX-ECP large-core part: A. Bergner, M. Dolg, W. Kuechle, H. Stoll, H. Preuss, Mol.
Phys. 80, 1431-1441 (1993). The orbital and fitting references are cited at run time (`qm_citations.h`) whether the
file or the built-in copy is loaded; of the ECP references Andrae et al. 1990 and Metz et al. 2000 are cited when the
def2-ECP is used (Nov 2026), the others and the lanthanide basis reference are not.

Status: AI-generated, machine-tested (Claude Generated, Nov 2026).

## Runtime libraries in the release binaries (BLAS/LAPACK)

The CI release builds (`.github/workflows/ccpp.yml`, `linux-gpu.yml`, `ci-variants.yml`) ship a BLAS/LAPACK library
with the executable (Dec 2026); the licence files travel in the archives too.

**Intel oneAPI Math Kernel Library (oneMKL)**, Linux AppImages and tarballs: oneMKL 2026.2 from Intel's package
repository (`intel-oneapi-mkl-core-devel-2026.2`), the libraries `libmkl_intel_lp64`, `libmkl_gnu_thread`,
`libmkl_core` and the CPU-specific kernels it loads (`libmkl_def`, `mc3`, `avx2`, `avx512`, `avx10`, `vml_*`). They
are redistributed unmodified (`scripts/ci/package_linux.sh` does not patch them); `licenses/oneMKL/` in the archive
holds `license.txt` and `third-party-programs.txt` of the installed oneMKL. Licence terms:

```text
Intel Simplified Software License (Version October 2022)

Intel® oneAPI Math Kernel Library (oneMKL): Copyright (C) 1985 Intel Corporation

Use and Redistribution.  You may use and redistribute the software, which 
is provided in binary form only, (the “Software”), without modification, 
provided the following conditions are met:

* Redistributions must reproduce the above copyright notice and these terms 
  of use in the Software and in the documentation and/or other materials 
  provided with the distribution.
* Neither the name of Intel nor the names of its suppliers may be used to 
  endorse or promote products derived from this Software without specific 
  prior written permission.
* No reverse engineering, decompilation, or disassembly of the Software is 
  permitted, nor any modification or alteration of the Software or its 
  operation at any time, including during execution.

No other licenses.  Except as provided in the preceding section, Intel grants no 
licenses or other rights by implication, estoppel or otherwise to, patent, 
copyright, trademark, trade name, service mark or other intellectual property 
licenses or rights of Intel.

Third party software.  “Third Party Software” means the files (if any) listed in 
the “third-party-software.txt” or other similarly-named text file that may be 
included with the Software. Third Party Software, even if included with the 
distribution of the Software, may be governed by separate license terms, 
including without limitation, third party license terms, open source software 
notices and terms, and/or other Intel software license terms. These separate 
license terms solely govern Your use of the Third Party Software.

DISCLAIMER.  THIS SOFTWARE IS PROVIDED "AS IS" AND ANY EXPRESS OR IMPLIED 
WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF 
MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE, AND NON-INFRINGEMENT ARE 
DISCLAIMED. THIS SOFTWARE IS NOT INTENDED FOR USE IN SYSTEMS OR APPLICATIONS 
WHERE FAILURE OF THE SOFTWARE MAY CAUSE PERSONAL INJURY OR DEATH AND YOU AGREE 
THAT YOU ARE FULLY RESPONSIBLE FOR ANY CLAIMS, COSTS, DAMAGES, EXPENSES, AND 
ATTORNEYS’ FEES ARISING OUT OF ANY SUCH USE, EVEN IF ANY CLAIM ALLEGES THAT 
INTEL WAS NEGLIGENT REGARDING THE DESIGN OR MANUFACTURE OF THE SOFTWARE.

LIMITATION OF LIABILITY. IN NO EVENT WILL INTEL BE LIABLE FOR ANY DIRECT, 
INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, 
BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, 
DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF 
LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE 
OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF 
ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

No support.  Intel may make changes to the Software, at any time without notice, 
and is not obligated to support, update or provide training for the Software. 

Termination. Your right to use the Software is terminated in the event of your 
breach of this license.

Feedback.  Should you provide Intel with comments, modifications, corrections, 
enhancements or other input (“Feedback”) related to the Software, Intel will be 
free to use, disclose, reproduce, license or otherwise distribute or exploit the 
Feedback in its sole discretion without any obligations or restrictions of any 
kind, including without limitation, intellectual property rights or licensing 
obligations.

Compliance with laws.  You agree to comply with all relevant laws and regulations 
governing your use, transfer, import or export (or prohibition thereof) of the 
Software.

Governing law.  All disputes will be governed by the laws of the United States of 
America and the State of Delaware without reference to conflict of law 
principles and subject to the exclusive jurisdiction of the state or federal 
courts sitting in the State of Delaware, and each party agrees that it submits 
to the personal jurisdiction and venue of those courts and waives any 
objections. THE UNITED NATIONS CONVENTION ON CONTRACTS FOR THE INTERNATIONAL 
SALE OF GOODS (1980) IS SPECIFICALLY EXCLUDED AND WILL NOT APPLY TO THE 
SOFTWARE.
```

**OpenBLAS**, Windows archive, only when it is built with `scripts/ci/get_openblas_windows.sh` (the CI release build
does not, see `ccpp.yml`): release `OpenBLAS-0.3.34-x64.zip` of https://github.com/OpenMathLib/OpenBLAS
(`libopenblas.dll`), BSD-3-Clause; `scripts/collect_dlls.ps1` ships the licence as `OpenBLAS-LICENSE.txt` next to the DLL. Copyright (c) 2011-2014, The OpenBLAS Project. All rights reserved.
Redistribution and use in source and binary forms, with or without modification, are permitted provided that the
following conditions are met: 1. Redistributions of source code must retain the above copyright notice, this list of
conditions and the following disclaimer. 2. Redistributions in binary form must reproduce the above copyright notice,
this list of conditions and the following disclaimer in the documentation and/or other materials provided with the
distribution. 3. Neither the name of the OpenBLAS project nor the names of its contributors may be used to endorse or
promote products derived from this software without specific prior written permission. THIS SOFTWARE IS PROVIDED BY
THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO,
THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR
BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
POSSIBILITY OF SUCH DAMAGE.

The GCC runtime libraries shipped with the Linux and Windows binaries (`libgomp`, `libgfortran`, `libstdc++`, ...) are
under the GPL with the GCC Runtime Library Exception, which permits this distribution.

Status: AI-generated (Claude Generated, Dec 2026); the licence text above is copied from the oneMKL 2026.0 install, the
CI ships the text of the installed version.
