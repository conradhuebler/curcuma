/*
 * <Citations of the native ab-initio QM basis sets>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Claude Generated (Oct 2026): registers the literature of the basis sets a native QM run actually loads, so that
 * CitationRegistry prints it at program end and writes it to curcuma_citations.bib. The entries live in
 * src/core/citation_database.cpp (DOIs checked against Crossref). Attribution is by basis set NAME; a user-supplied
 * file with another name is not cited (nothing is guessed). The shipped files are Basis Set Exchange downloads
 * (def2-*, JFIT/JKFIT) or the ORCA export of MINIX (HF-3c), see their headers.
 */

#pragma once

#include "src/core/citation_registry.h"
#include "qm_xc.h"  // XCFunctional (kohnSham)

#include <algorithm>
#include <cctype>
#include <string>

namespace qmcite {

inline std::string lowerStem(const std::string& name)
{
    std::string s = name.substr(name.find_last_of('/') == std::string::npos ? 0 : name.find_last_of('/') + 1);
    std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return std::tolower(c); });
    for (const char* ext : { ".dat", ".turbomole" })
        if (s.size() > std::string(ext).size() && s.compare(s.size() - std::string(ext).size(), std::string(ext).size(), ext) == 0)
            s.erase(s.size() - std::string(ext).size());
    return s;
}

inline void bse()
{
    CitationRegistry::cite("bse_2019");
    CitationRegistry::cite("bse_2007");
    CitationRegistry::cite("bse_1996");
}

/// Orbital basis set by name or file (def2-SV(P), def2-SVP, ...; MINIX).
inline void orbitalBasis(const std::string& name_or_file)
{
    const std::string s = lowerStem(name_or_file);
    if (s == "def2-mtzvp") {   // Claude Generated (Nov 2026): stage-2 built-in sets, references as listed by BSE
        CitationRegistry::cite("def2_mtzvp");
        bse();
    } else if (s == "def2-mtzvpp") {
        CitationRegistry::cite("def2_mtzvpp");
        bse();
    } else if (s.rfind("def2-", 0) == 0) {
        CitationRegistry::cite("def2_basis");
        if (s.rfind("def2-sv", 0) == 0)
            CitationRegistry::cite("def2_sv_1992");
        if (s.rfind("def2-qzv", 0) == 0)
            CitationRegistry::cite("def2_qzvp_2003");
        if (s.size() > 6 && s.back() == 'd' && s.find("vp") != std::string::npos)  // def2-SVPD ... def2-QZVPPD
            CitationRegistry::cite("def2_diffuse");
        bse();
    } else if (s == "minix") {
        CitationRegistry::cite("hf3c");   // MINIX is defined in the HF-3c paper
        bse();                             // MINIS, Ahlrichs SV and def2-SVP parts taken from BSE (Nov 2026)
    }
}

/// Auxiliary (density fitting) basis set by name or file (def2-universal-JFIT / -JKFIT, def2-SV(P)-JKFIT, def2-*-RIFIT,
/// def2-mTZVPP-RIJ).
inline void auxBasis(const std::string& name_or_file)
{
    const std::string s = lowerStem(name_or_file);
    CitationRegistry::cite("ri_hf");
    if (s.find("rifit") != std::string::npos) {   // def2-*-RIFIT (= def2-*/C), Claude Generated (Nov 2026)
        CitationRegistry::cite("def2_rifit_1998");
        if (s.find("qzvpp") != std::string::npos) CitationRegistry::cite("def2_rifit_2005");
        if (s.find("vpd-") != std::string::npos || s.find("vppd-") != std::string::npos)
            CitationRegistry::cite("def2_rifit_diffuse");
        bse();
    } else if (s.find("mtzvpp-rij") != std::string::npos) {
        CitationRegistry::cite("def2_mtzvpp");
        bse();
    } else if (s.find("jkfit") != std::string::npos) {
        CitationRegistry::cite("def2_jkfit");
        bse();
    } else if (s.find("jfit") != std::string::npos) {
        CitationRegistry::cite("def2_jfit");
        bse();
    }
}

/// Effective core potential by name (def2-ECP: Weigend & Ahlrichs 2005 define the combination, Stuttgart ECPs for
/// the 4d/5d and post-d elements; the half-numerical integral scheme). Claude Generated (Nov 2026).
inline void ecp(const std::string& name)
{
    if (lowerStem(name) == "def2-ecp") {
        CitationRegistry::cite("def2_basis");
        CitationRegistry::cite("ecp_stuttgart_4d5d");
        CitationRegistry::cite("ecp_stuttgart_postd");
        bse();
    } else if (lowerStem(name) == "minix-ecp") {  // Nov 2026: def2-ECP plus large-core Stuttgart ECPs (In-Xe, Tl-At)
        CitationRegistry::cite("def2_basis");
        CitationRegistry::cite("ecp_stuttgart_4d5d");
        CitationRegistry::cite("ecp_stuttgart_postd");
        CitationRegistry::cite("ecp_stuttgart_large_core");
        bse();
    }
    CitationRegistry::cite("ecp_half_numerical");
}

/// Closed-shell HF/SCF machinery of the native engine: Roothaan-Hall equations, McMurchie-Davidson integrals, Pulay DIIS.
inline void hf()
{
    CitationRegistry::cite("roothaan");
    CitationRegistry::cite("md_integrals");
    CitationRegistry::cite("diis");
}

/// Open-shell (unrestricted) SCF of the native engine: Pople-Nesbet UHF; UKS in a finite basis (stage 5b, Nov 2026).
inline void uhf(bool kohn_sham)
{
    CitationRegistry::cite("pople_nesbet");
    if (kohn_sham) CitationRegistry::cite("uks_finite_basis");
}

/// Seminumerical (chain-of-spheres) exchange, -qm.exchange_method cosx (Claude Generated, Nov 2026).
inline void cosx() { CitationRegistry::cite("cosx_neese2009"); }

/// Integral-direct SCF with Schwarz / density-weighted screening.
inline void directScf()
{
    CitationRegistry::cite("direct_scf");
    CitationRegistry::cite("schwarz_screening");
}

/// MP2 variants by method name: mp2, scs-mp2, sos-mp2, ri-mp2, scs-ri-mp2, sos-ri-mp2.
inline void mp2(const std::string& variant, bool gradient = false)
{
    CitationRegistry::cite("mp2");
    if (variant.find("scs") != std::string::npos) CitationRegistry::cite("scs_mp2");
    if (variant.find("sos") != std::string::npos) CitationRegistry::cite("sos_mp2");
    if (variant.find("ri-mp2") != std::string::npos) {
        CitationRegistry::cite("ri_mp2_feyereisen");
        CitationRegistry::cite("ri_vahtras");
        CitationRegistry::cite("ri_mp2_weigend");
    }
    if (gradient) CitationRegistry::cite("zvector");
}

/// Canonical closed-shell CCSD.
inline void ccsd()
{
    CitationRegistry::cite("ccsd_purvis");
    CitationRegistry::cite("ccsd_scuseria");
    CitationRegistry::cite("ccsd_stanton");
}

/// Local PNO-RI-MP2: localiser "pm" or "boys", Boughton-Pulay domains, pair natural orbitals.
inline void lmp2(const std::string& localizer)
{
    mp2("ri-mp2");
    CitationRegistry::cite("lmp2_pulay");
    CitationRegistry::cite("lmp2_saebo");
    CitationRegistry::cite("boughton_pulay");
    CitationRegistry::cite(localizer == "boys" ? "foster_boys" : "pipek_mezey");
    CitationRegistry::cite("pno_edmiston");
    CitationRegistry::cite("pno_meyer");
    CitationRegistry::cite("pno_neese");
    CitationRegistry::cite("dlpno_mp2");
}

/// HF-3c composite (HF/MINIX, D3(BJ), gCP, SRB).
inline void hf3c()
{
    CitationRegistry::cite("hf3c");
    CitationRegistry::cite("gcp");
    CitationRegistry::cite("d3");
    CitationRegistry::cite("bj");
}

/// Closed-shell Kohn-Sham (WP5 LDA, WP6 PBE, WP7 B3LYP, WP11 TPSS/SCAN; Claude Generated Oct 2026): Kohn-Sham, the papers of the
/// kernels in the functional (Dirac/Slater exchange, VWN correlation with both variants in one paper, PBE with its
/// PW92 LDA correlation, B88, LYP with the Laplacian-free form of Miehlich et al.), for a hybrid (a_x != 0) Becke 1993
/// and Stephens et al. 1994 (B3LYP), and the molecular grid (Becke partition, Treutler radial, Lebedev angular).
inline void kohnSham(const qmxc::XCFunctional& f, bool treutler_radial)
{
    CitationRegistry::cite("kohn_sham");
    for (const qmxc::XCTerm& t : f.terms) {
        switch (t.kernel) {
            case qmxc::XCKernel::SlaterX:
                CitationRegistry::cite("dirac_exchange");
                CitationRegistry::cite("slater_exchange");
                break;
            case qmxc::XCKernel::VWN5_C:
            case qmxc::XCKernel::VWNRPA_C:
                CitationRegistry::cite("vwn");
                break;
            case qmxc::XCKernel::PW92_C:
                CitationRegistry::cite("pw92");
                break;
            case qmxc::XCKernel::PBE_X:
            case qmxc::XCKernel::PBE_C:
                CitationRegistry::cite("pbe");
                CitationRegistry::cite("pw92");
                break;
            case qmxc::XCKernel::B88_X:
                CitationRegistry::cite("b88");
                break;
            case qmxc::XCKernel::LYP_C:
                CitationRegistry::cite("lyp");
                CitationRegistry::cite("lyp_miehlich");
                break;
            case qmxc::XCKernel::TPSS_X:  // WP11: TPSS correlation builds on PBE correlation (PW92 LDA part)
            case qmxc::XCKernel::TPSS_C:
                CitationRegistry::cite("tpss");
                if (t.kernel == qmxc::XCKernel::TPSS_C) {
                    CitationRegistry::cite("pbe");
                    CitationRegistry::cite("pw92");
                }
                break;
            case qmxc::XCKernel::SCAN_X:  // WP11: SCAN correlation uses PW92 in eps_c^1
            case qmxc::XCKernel::SCAN_C:
                CitationRegistry::cite("scan");
                if (t.kernel == qmxc::XCKernel::SCAN_C) CitationRegistry::cite("pw92");
                break;
            case qmxc::XCKernel::P86_C:  // WP12: P86 gradient term on PZ81 (libxc GGA_C_P86) or VWN5 (ORCA's P86)
                CitationRegistry::cite("p86");
                CitationRegistry::cite("pz81");
                break;
            case qmxc::XCKernel::P86VWN_C:
                CitationRegistry::cite("p86");
                CitationRegistry::cite("vwn");
                break;
            case qmxc::XCKernel::B95_C:  // WP12: B95 uses PW92 for the spin-resolved LDA parts
                CitationRegistry::cite("b95");
                CitationRegistry::cite("pw92");
                break;
        }
    }
    if (f.name == "b3lyp") {
        CitationRegistry::cite("becke1993");
        CitationRegistry::cite("b3lyp");
    }
    CitationRegistry::cite("becke_grid");
    if (treutler_radial) CitationRegistry::cite("treutler_grid");
    CitationRegistry::cite("lebedev");
}

/// Double hybrids (WP12 stage 1, Claude Generated, Oct 2026) by method name: the paper of the functional, the
/// PT2 part (MP2, with RI the RI-MP2 papers), D3(BJ) for the -d3bj names (Grimme 2010 D3, Grimme 2011 BJ, and for
/// b2plyp/b2gp-plyp the D3(BJ) parameter paper). The KS part is cited by kohnSham() when the SCF runs.
void doubleHybrid(const std::string& name, bool ri, bool d3bj);  // defined in double_hybrid_method.cpp (-Winline)
/// GQC-Rxn-3c (Dec 2026, Claude Generated): functional form, attenuation, PW92 constants, basis and radii.
inline void gqcRxn3c()
{
    CitationRegistry::cite("gqc_rxn_3c");
    CitationRegistry::cite("wb97mv");
    CitationRegistry::cite("b97mv");
    CitationRegistry::cite("gill1996erf");
    CitationRegistry::cite("pw92");
    CitationRegistry::cite("libxc2018");
    CitationRegistry::cite("def2_basis");  // ma-def2-SVP-pol is derived from the def2 sets
    CitationRegistry::cite("ma_def2");
    CitationRegistry::cite("pyykko");
}

/// DFT-D4 of the native DFT methods (WP12 stage 4, Claude Generated, Oct 2026): D4 model papers and the dftd4
/// library whose data and algorithm the native code follows. Defined in double_hybrid_method.cpp.
void d4Dft();

/// Kohn-Sham nuclear gradient (WP8, Claude Generated, Oct 2026): the closed-shell gradient formulas and, with
/// -qm.grid_response, the Becke weight derivative (Becke 1988 grid paper is cited by kohnSham()).
inline void ksGradient(bool grid_response)
{
    CitationRegistry::cite("ks_gradient_jgp");
    if (grid_response) {
        CitationRegistry::cite("ks_gradient_gjpf");
        CitationRegistry::cite("becke_grid");
    }
}

/// Optional SCF tools and the periodic path (Claude Generated, Dec 2026).
inline void stability() { CitationRegistry::cite("scf_stability"); }
inline void levelShift() { CitationRegistry::cite("level_shift"); }
inline void atomicGuess() { CitationRegistry::cite("sad_guess"); }
inline void hessian() { CitationRegistry::cite("cphf_derivatives"); }
/// Gamma-point periodic RI-JK with Ewald sums and the exxdiv = ewald correction.
inline void periodic()
{
    CitationRegistry::cite("pbc_gdf");
    CitationRegistry::cite("ewald1921");
    CitationRegistry::cite("pbc_exxdiv");
    CitationRegistry::cite("pbc_singularity");
}

} // namespace qmcite
