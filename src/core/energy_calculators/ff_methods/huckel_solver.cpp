/*
 * <Hückel Solver for GFN-FF π-Bond Order Calculation>
 * Copyright (C) 2019 - 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (January 14, 2026) - Phase 1: Full Hückel Implementation
 *
 * Port from Fortran:
 * - gfnff_ini.f90:928-1062 (main Hückel algorithm)
 * - gfnff_qm.f90:39-154 (diagonalization and density matrix)
 * - gfnff_param.f90:818-840 (parameters)
 */

#include "src/core/energy_calculators/ff_methods/gfnff_dev_options.h"
#include "huckel_solver.h"
#include "src/core/curcuma_logger.h"

#include <Eigen/Eigenvalues>
#include <fmt/format.h>
#include <algorithm>
#include <numeric>
#include <cmath>
#include <set>
#include <iostream>
#include "src/core/output_symbols.h"

// ============================================================================
// Main Entry Point
// ============================================================================

PiBondOrderTable HuckelSolver::calculatePiBondOrders(
    const std::vector<int>& atoms,
    const std::vector<int>& hybridization,
    const std::vector<int>& pi_fragments,
    const std::vector<double>& charges,
    const std::vector<std::pair<int,int>>& bonds,
    const Eigen::MatrixXd& geometry_bohr,
    const std::vector<int>& itag,
    const std::vector<int>& pi_system_charge,
    std::vector<int>* pi_atoms_final)
{
    const int natoms = static_cast<int>(atoms.size());
    const int nbonds = static_cast<int>(bonds.size());

    // Initialize π-bond orders to zero
    // Triangular addressing: pbo[huckel_lin(i,j)] for atom pair (i,j).
    // Claude Generated (Dec 2026): sparse table with the virtual size N(N+1)/2 (64-bit) instead of
    // a zero-filled dense vector; unwritten pairs read +0.0 exactly as before.
    const std::int64_t ntriangular = static_cast<std::int64_t>(natoms) * (natoms + 1) / 2;
    PiBondOrderTable pbo;
    pbo.reset(ntriangular);

    // Fortran itmp / post-Hückel piadr (gfnff_ini.f90:1009-1016)
    if (pi_atoms_final) {
        pi_atoms_final->assign(natoms, 0);
    }

    // Create itag vector if not provided (all zeros)
    std::vector<int> tags = itag;
    if (tags.empty()) {
        tags.resize(natoms, 0);
    }

    // Find unique π-system IDs (excluding 0 which means "not in π-system")
    std::set<int> pi_system_ids;
    for (int frag : pi_fragments) {
        if (frag > 0) {
            pi_system_ids.insert(frag);
        }
    }

    int picount = static_cast<int>(pi_system_ids.size());
    if (picount == 0) {
        if (m_verbosity >= 3) {
            CurcumaLogger::info("HuckelSolver: No " SYM_PI "-systems found, returning zero bond orders");
        }
        return pbo;
    }

    if (m_verbosity >= 3) {
        CurcumaLogger::info(fmt::format("HuckelSolver: Processing {} " SYM_PI "-system(s)", picount));
    }

    // Process each π-system separately
    for (int pis : pi_system_ids) {
        // ====================================================================
        // Step 1: Identify atoms in this π-system and count electrons
        // Port from gfnff_ini.f90:946-980
        // ====================================================================

        std::vector<int> pi_atoms;       // Original atom indices in this system
        std::vector<int> pi_atom_map(natoms, -1);  // Original → π-system index
        std::vector<int> pi_electrons(natoms, 0);  // π-electrons per atom

        int nelpi = 0;  // Total π-electrons

        for (int k = 0; k < natoms; k++) {
            if (pi_fragments[k] == pis) {
                int pi_idx = static_cast<int>(pi_atoms.size());
                pi_atoms.push_back(k);
                pi_atom_map[k] = pi_idx;

                // Count π-electrons for this atom
                int nel_atom = countPiElectrons(atoms[k], hybridization[k], tags[k]);
                pi_electrons[k] = nel_atom;
                nelpi += nel_atom;

                // Cap at 2 electrons per atom (as in Fortran)
                if (pi_electrons[k] > 2) {
                    pi_electrons[k] = 2;
                }
            }
        }

        int npi = static_cast<int>(pi_atoms.size());

        if (curcuma::gfnff::devflag("dev_huckeldump")) {
            for (int k : pi_atoms) {
                fmt::print("HUCKELATOM pis={} atom={}(Z={}) hyb={} tag={} nel={}\n",
                           pis, k + 1, atoms[k], hybridization[k], tags[k], pi_electrons[k]);
            }
        }

        // Claude Generated (Jul 2026, F3): subtract the pi-system charge (ipis) from
        // the electron count. Port from xtb gfnff_ini.f90:874 (nelpi = nelpi - ipis(pis)).
        // ipis is the charge localised on this pi-system (computed in GFNFF via the
        // qheavy + neutralize-fragment + re-EEQ + dqa*1.1 path). Neutral molecules have
        // ipis=0 (unchanged); charged hosts otherwise get nelpi too large by the charge
        // -> wrong Hückel occupations -> wrong pibo -> wrong bond term.
        if (!pi_system_charge.empty() && pis >= 0 && pis < static_cast<int>(pi_system_charge.size())) {
            nelpi -= pi_system_charge[pis];
        }

        // Skip if too small (need at least 2 atoms and 1 electron)
        if (npi < 2 || nelpi < 1) {
            if (m_verbosity >= 3) {
                CurcumaLogger::info(fmt::format("HuckelSolver: Skipping " SYM_PI "-system {} (npi={}, nel={})",
                                  pis, npi, nelpi));
            }
            continue;
        }

        if (m_verbosity >= 3) {
            CurcumaLogger::info(fmt::format("HuckelSolver: " SYM_PI "-system {} has {} atoms, {} electrons",
                              pis, npi, nelpi));
        }

        // ====================================================================
        // Step 2: Iterative Hückel loop
        // Port from gfnff_ini.f90:985-1025
        // ====================================================================

        double E_old = 0.0;
        Eigen::MatrixXd P_old = Eigen::MatrixXd::Constant(npi, npi, 2.0/3.0);  // Benzene reference
        Eigen::MatrixXd H_converged;  // Hamiltonian (pre-solve) of the last iteration
        double pisip = 0.0;           // HOMO energy of the converged solve

        for (int iter = 0; iter < maxhiter; iter++) {
            // Build Hamiltonian with P-dependent off-diagonal coupling
            Eigen::MatrixXd H = buildHamiltonian(
                pi_atoms, pi_atom_map, pi_electrons,
                atoms, hybridization, charges, bonds, geometry_bohr,
                P_old
            );
            H_converged = H;  // save the Hamiltonian before solve overwrites it with the density

            // Solve eigenvalue problem and get density matrix
            // H is modified in place to contain the density matrix
            double E_new = solveAndBuildDensity(H, nelpi, &pisip);

            if (m_verbosity >= 3) {
                CurcumaLogger::info(fmt::format("  Iter {}: E = {:.6f}", iter + 1, E_new));
            }

            // Check convergence
            if (std::abs(E_new - E_old) < conv_threshold) {
                if (m_verbosity >= 3) {
                    CurcumaLogger::info(fmt::format("  Converged after {} iterations", iter + 1));
                }
                P_old = H;  // H now contains density matrix
                break;
            }

            P_old = H;  // H now contains density matrix
            E_old = E_new;
        }

        // ====================================================================
        // Step 2b: "wrong pi occupation" fallback
        // Port from xtb gfnff_ini.f90:1082-1099 (NOT gated on print, unlike the
        // pprcht standalone which nests it in `if(pr2)`). If the HOMO energy of the
        // converged FT-HMO solve is > 0.40, the pi occupation is deemed wrong; redo
        // the final solve of the converged Hamiltonian with one fewer electron.
        // This fires for the odd-nelpi=7 metal-coordinated N-heteroaromatic rings
        // (ED21/PR16/ED16a): without it, all 7 electrons occupy an antibonding
        // orbital (HOMO eps ~2.3) -> too-weak rings (+180 kcal vs the reference);
        // with it, nelpi -> 6 reproduces the reference GFN-FF.
        //
        // et FIX (Jul 23, 2026): the redo uses et=300, NOT the main solve's et=4000.
        // The pprcht/gfnff reference (our port source, gfnff_ini.f90:993) re-solves
        // the reduced-electron Hamiltonian at 300 K (`gfnffqmsolve(...,300.0d0,...)`),
        // a deliberately colder temperature that sharpens the occupation; only the
        // FIRST solve uses 4000. Using 4000 for the redo (the xtb variant) left a
        // systematic ~0.005-0.008 piBO offset on these fragments (PR25/ED25/PR21/
        // ED21/PR16 +2-3 kcal, all in the bond term). We DO keep the fallback always
        // firing (xtb-like), NOT print-gated like the pprcht standalone (`if(pr2)`) —
        // print-gating would make the energy depend on the verbosity flag.
        // Neutral even-nelpi and no-fallback odd systems (ED36 nelpi=5,
        // pisip=-1.545) never enter this branch and are unaffected.
        // ====================================================================
        if (pisip > 0.40 && nelpi > 1 && H_converged.rows() == npi) {
            if (m_verbosity >= 3) {
                CurcumaLogger::info(fmt::format(
                    "  Wrong pi occupation (HOMO eps={:.4f} > 0.40): second attempt with Nel={} at et=300",
                    pisip, nelpi - 1));
            }
            Eigen::MatrixXd H_redo = H_converged;
            solveAndBuildDensity(H_redo, nelpi - 1, &pisip, 300.0);  // pprcht redo at 300 K
            P_old = H_redo;
        }

        // ====================================================================
        // Step 3: Extract π-bond orders from density matrix
        // Port from gfnff_ini.f90:1043-1055
        // ====================================================================

        for (const auto& [ii, jj] : bonds) {
            int ia = pi_atom_map[ii];
            int ja = pi_atom_map[jj];

            if (ia >= 0 && ja >= 0) {
                // Bond order is the density matrix element
                double bond_order = P_old(ja, ia);
                pbo.set(huckel_lin(ii, jj), bond_order);

                // Fortran gfnff_ini.f90:1009-1010 marks BOTH ends here (itmp), independent
                // of the bond-order value; line 1016 then replaces piadr with it.
                if (pi_atoms_final) {
                    (*pi_atoms_final)[ii] = 1;
                    (*pi_atoms_final)[jj] = 1;
                }

                if (m_verbosity >= 3) {
                    CurcumaLogger::info(fmt::format("  Bond {}-{}: pbo = {:.4f}", ii, jj, bond_order));
                }
            }
        }
    }

    return pbo;
}

// ============================================================================
// π-Electron Counting
// ============================================================================

int HuckelSolver::countPiElectrons(int atom_type, int hyb, int tag) const
{
    // Port from gfnff_ini.f90:959-978
    // Returns number of π-electrons contributed by this atom

    int nel = 0;

    switch (atom_type) {
        case 5:  // Boron
            if (hyb == 1) nel = 1;  // B in borane (sp hybridized)
            break;

        case 6:  // Carbon
            if (tag != 1) nel = 1;  // Skip carbenes (itag=1)
            break;

        case 7:  // Nitrogen
            // The Fortran reference (gfnff_ini.f90:917-920) uses three INDEPENDENT
            // ifs here, and the first two overlap: a nitro N (hyb=2, itag=1) matches
            // both and therefore contributes 2 electrons, not 1. Its own comment says
            // so ("the itag=1 avoids an odd el number for the nitro group (its 4)").
            // Do NOT collapse this into an else-if chain.
            if (hyb == 2 && tag == 1) nel += 1;  // NO₂ group: extra electron
            if (hyb <= 2) nel += 1;              // sp or sp²
            if (hyb == 3) nel += 2;              // sp³ (lone pair)
            break;

        case 8:  // Oxygen
            if (hyb == 1) {
                nel = 1;  // sp (carbonyl)
            } else if (hyb == 2) {
                nel = 1;  // sp² (ether)
            } else if (hyb == 3) {
                nel = 2;  // sp³ (lone pairs)
            }
            break;

        case 9:  // Fluorine
            if (hyb != 1) {
                nel = 2;  // Standard F
            } else {
                nel = 3;  // sp hybridized (fluor-furan+ case)
            }
            break;

        case 16:  // Sulfur
            if (hyb == 1) {
                nel = 1;
            } else if (hyb == 2) {
                nel = 1;
            } else if (hyb == 3) {
                nel = 2;
            }
            break;

        case 17:  // Chlorine
            if (hyb == 0) {
                nel = 2;
            } else if (hyb == 1) {
                nel = 3;
            }
            break;

        default:
            // Other elements: no π-electrons
            nel = 0;
            break;
    }

    return nel;
}

// ============================================================================
// Hamiltonian Construction
// ============================================================================

Eigen::MatrixXd HuckelSolver::buildHamiltonian(
    const std::vector<int>& pi_atoms,
    const std::vector<int>& pi_atom_map,
    const std::vector<int>& pi_electrons,
    const std::vector<int>& atom_types,
    const std::vector<int>& hybridization,
    const std::vector<double>& charges,
    const std::vector<std::pair<int,int>>& bonds,
    const Eigen::MatrixXd& geometry_bohr,
    const Eigen::MatrixXd& P_old) const
{
    int npi = static_cast<int>(pi_atoms.size());
    Eigen::MatrixXd H = Eigen::MatrixXd::Zero(npi, npi);

    // ========================================
    // Diagonal elements (Coulomb integrals)
    // H_ii = hdiag[Z] + q*hueckelp3 - (nel-1)*pilpf
    // Port from gfnff_ini.f90:990-993
    // ========================================

    for (int i = 0; i < npi; i++) {
        int atom_idx = pi_atoms[i];
        int Z = atom_types[atom_idx];
        double q = charges[atom_idx];
        int nel = pi_electrons[atom_idx];

        // Get element-specific diagonal value (default 0 for unlisted elements)
        double h_diag = (Z < 18) ? hdiag[Z] : 0.0;

        // Build diagonal element
        H(i, i) = h_diag + q * hueckelp3 - static_cast<double>(nel - 1) * pilpf;
    }

    // ========================================
    // Off-diagonal elements (exchange integrals)
    // H_ij = -β * (1 - hiter*(2/3 - P_old_ij))
    // Port from gfnff_ini.f90:995-1008
    // ========================================

    for (const auto& [ii, jj] : bonds) {
        int ia = pi_atom_map[ii];
        int ja = pi_atom_map[jj];

        if (ia >= 0 && ja >= 0) {
            int Z_i = atom_types[ii];
            int Z_j = atom_types[jj];
            int hyb_i = hybridization[ii];
            int hyb_j = hybridization[jj];

            // Get element-specific β values
            // Claude Generated (Jul 2026, F3 fix): default 0.0 for Z>=18, NOT 1.0. xtb's
            // gen%hoffdiag is zero for any element not explicitly parameterised (B,C,N,O,
            // F,S,Cl only — gfnff_param.f90:701-707); the Fortran array is initialised to
            // 0. Using 1.0 here (the C reference value) wrongly couples heavy halogens
            // (Br, I) and other Z>=18 atoms into the π-Hückel, giving non-zero pibo on
            // e.g. C-I bonds where xtb gives 0. This over-stiffened C-I bonds on the
            // S30L 15/16 hosts (iodine macrocycle). Default 0.0 matches xtb exactly.
            double h_off_i = (Z_i < 18) ? hoffdiag[Z_i] : 0.0;
            double h_off_j = (Z_j < 18) ? hoffdiag[Z_j] : 0.0;

            // Geometric mean of β values
            double beta = std::sqrt(h_off_i * h_off_j);

            // Small distance distortion to break symmetry in degenerate systems (COT)
            // P2a (Apr 2026): Compute distance on-the-fly instead of N×N matrix lookup
            double dx = geometry_bohr(ii, 0) - geometry_bohr(jj, 0);
            double dy = geometry_bohr(ii, 1) - geometry_bohr(jj, 1);
            double dz = geometry_bohr(ii, 2) - geometry_bohr(jj, 2);
            double dist = std::sqrt(dx*dx + dy*dy + dz*dz);
            beta -= 1.0e-9 * dist;

            // Iteration damping factor
            double damping = hiter;

            // Triple bond correction (sp hybridized atoms are less conjugated)
            if (hyb_i == 1) damping *= htriple;
            if (hyb_j == 1) damping *= htriple;

            // P-dependent scaling with benzene (P=2/3) as reference
            // When P = 2/3, full coupling; deviations reduce coupling
            double P_old_ij = P_old(ja, ia);
            double H_ij = -beta * (1.0 - damping * (2.0/3.0 - P_old_ij));

            H(ja, ia) = H_ij;
            H(ia, ja) = H_ij;
        }
    }

    return H;
}

// ============================================================================
// Eigenvalue Solver and Density Matrix
// ============================================================================

double HuckelSolver::solveAndBuildDensity(Eigen::MatrixXd& H, int nel, double* pisip_out, double et) const
{
    // Port from gfnff_qm.f90:39-154
    //
    // CRITICAL: Fortran uses spin-split (alpha/beta) Fermi smearing:
    //   1. occu() splits nel electrons into alpha (nel/2) and beta (nel/2)
    //   2. fermismear() runs separately per spin channel, occupations [0,1]
    //   3. focc = focca + foccb → total occupations [0,2] per orbital
    //
    // For closed-shell (nopen=0, which is always the case in GFN-FF):
    // This is equivalent to: run Fermi with target nel/2, then double occupations.

    int ndim = static_cast<int>(H.rows());

    // ========================================
    // Step 1: Diagonalize Hamiltonian
    // ========================================

    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(H);
    if (solver.info() != Eigen::Success) {
        CurcumaLogger::error("HuckelSolver: Eigenvalue decomposition failed");
        return 0.0;
    }

    Eigen::VectorXd eigenvalues = solver.eigenvalues();
    Eigen::MatrixXd eigenvectors = solver.eigenvectors();

    // ========================================
    // Step 2: Scale energies to eV
    // Port from gfnff_qm.f90:98
    // ========================================

    eigenvalues *= 0.1 * hartree_to_ev;

    // ========================================
    // Step 3: Compute occupations via two-channel Fermi smearing
    // Port from gfnff_qm.f90:81-104 (the et>1e-3 branch; GFN-FF always calls with
    // et=4000, nopen=0 — gfnff_ini.f90:1065,1089).
    //
    // occu() (scc_core.f90) splits nel into per-spin occupied counts (nopen=0):
    //   even nel:  ihomoa = ihomob = nel/2
    //   odd  nel:  ihomoa = nel/2 + 1, ihomob = nel/2   (alpha keeps the odd e-)
    // fermismear then runs SEPARATELY per spin channel; focc = focca + foccb.
    //
    // Claude Generated (Jul 2026): the previous port hard-coded the closed-shell
    // assumption (ihomoa==ihomob==nel/2, one smear doubled). That is exact for EVEN
    // nel but WRONG for ODD nel (metal-coordinated Cp-type rings, nelpi=5): it
    // placed only 2*(nel/2)=nel-1 electrons (dropping the odd e-) AND ran the
    // biradical test at orbital nel/2 instead of the true alpha HOMO nel/2+1, so
    // curcuma spuriously fired the symmetry-break branch and returned Kekulé-
    // localized pibo where xtb gives the delocalized aromatic value. For even nel
    // focca and foccb are identical, so occ = focca+foccb == 2*focca — bit-identical
    // to the old path (benzene / COT / cyclobutadiene and the real antiaromatic
    // branch are unchanged; only odd-nel systems are affected).
    // ========================================

    int ihomob = nel / 2;               // beta occupied count (occu, nopen=0)
    int ihomoa = nel / 2 + (nel % 2);   // alpha keeps the odd electron

    std::vector<double> occ(ndim, 0.0);
    if (ihomoa > 0 && ihomoa <= ndim) {
        std::vector<double> focca = fermiSmear(eigenvalues, ihomoa, et);
        for (int i = 0; i < ndim; i++) occ[i] += focca[i];
    }
    if (ihomob > 0 && ihomob <= ndim) {
        std::vector<double> foccb = fermiSmear(eigenvalues, ihomob, et);
        for (int i = 0; i < ndim; i++) occ[i] += foccb[i];
    }

    // ========================================
    // Step 4: Check for perfect biradical (anti-aromatic)
    // Port from gfnff_qm.f90:95-104
    //
    // Fortran (1-based): if(ihomoa+1.le.ndim) if(abs(focc(ihomoa)-focc(ihomoa+1))<1e-4)
    // 0-based: compare occ[ihomoa-1] and occ[ihomoa]. ihomoa is the alpha HOMO from
    // occu (nel/2+1 for odd nel), NOT nel/2. focc values are total [0,2] occupations.
    // ========================================

    if (ihomoa >= 1 && ihomoa + 1 <= ndim) {
        if (std::abs(occ[ihomoa - 1] - occ[ihomoa]) < 1e-4) {
            // Perfect biradical detected - break symmetry (COT / cyclobutadiene)
            if (m_verbosity >= 3) {
                CurcumaLogger::info("  Perfect biradical detected, breaking symmetry");
            }
            std::fill(occ.begin(), occ.end(), 0.0);
            for (int i = 0; i < nel / 2; i++) {
                occ[i] = 2.0;
            }
        }
    }

    // ========================================
    // Step 5: Compute electronic energy
    // E = Σ occ_i * ε_i (Fortran: focca = focc*e; eel = sum(focca))
    // ========================================

    double E_el = 0.0;
    for (int i = 0; i < ndim; i++) {
        E_el += occ[i] * eigenvalues(i);
    }

    // pisip = HOMO orbital energy (eV, scaled): the eps of the highest orbital
    // with occ > 0.5. Port from gfnff_ini.f90:1069-1072 (do i=1,npi; if occ>0.5
    // pisip=eps(i)). The caller compares it against 0.40 for the "wrong pi
    // occupation" fallback. eps units match Fortran (both *0.1*27.2114).
    if (pisip_out) {
        double pisip = 0.0;
        for (int i = 0; i < ndim; i++) {
            if (occ[i] > 0.5) pisip = eigenvalues(i);
        }
        *pisip_out = pisip;
    }

    // ========================================
    // Step 6: Build density matrix
    // P = C * diag(occ) * C^T
    // ========================================

    H = computeDensityMatrix(eigenvectors, occ);

    return E_el;
}

// ============================================================================
// Fermi Smearing
// ============================================================================

std::vector<double> HuckelSolver::fermiSmear(
    const Eigen::VectorXd& eigenvalues,
    int nel,
    double temp) const
{
    // Port from gfnff_qm.f90:157-219
    //
    // This function implements a SINGLE spin channel Fermi smearing.
    // nel = number of electrons in this spin channel (e.g., nel_total/2 for closed-shell)
    // Returns occupations in [0,1] per orbital for one spin channel.
    // The caller is responsible for combining alpha+beta channels.

    int norbs = static_cast<int>(eigenvalues.size());
    std::vector<double> occ(norbs, 0.0);

    // If temperature is negligible, use integer occupation
    // One electron per orbital in single spin channel
    if (temp < 1.0) {
        for (int i = 0; i < nel && i < norbs; i++) {
            occ[i] = 1.0;
        }
        return occ;
    }

    // Boltzmann factor in eV
    double bkt = boltz_ev * temp;

    // Initial guess for Fermi energy: midpoint between HOMO and LUMO
    // nel is per spin channel, so HOMO is orbital nel-1, LUMO is orbital nel (0-based)
    int ihomo = std::min(nel, norbs) - 1;
    int ilumo = std::min(nel, norbs - 1);
    double e_fermi = 0.5 * (eigenvalues(ihomo) + eigenvalues(ilumo));

    double target_occ = static_cast<double>(nel);

    // Iterative search for Fermi level
    for (int cycle = 0; cycle < 200; cycle++) {
        double total_occ = 0.0;
        double total_deriv = 0.0;

        for (int i = 0; i < norbs; i++) {
            double x = (eigenvalues(i) - e_fermi) / bkt;

            double fermi_func = 0.0;
            double fermi_deriv = 0.0;

            if (x < 50.0) {
                double exp_x = std::exp(x);
                fermi_func = 1.0 / (exp_x + 1.0);
                fermi_deriv = exp_x / (bkt * (exp_x + 1.0) * (exp_x + 1.0));
            }

            occ[i] = fermi_func;
            total_occ += fermi_func;
            total_deriv += fermi_deriv;
        }

        double delta_fermi = (target_occ - total_occ) / total_deriv;
        e_fermi += delta_fermi;

        if (std::abs(target_occ - total_occ) < 1e-9) {
            break;
        }
    }

    return occ;
}

// ============================================================================
// Density Matrix Construction
// ============================================================================

Eigen::MatrixXd HuckelSolver::computeDensityMatrix(
    const Eigen::MatrixXd& C,
    const std::vector<double>& occ) const
{
    // Port from gfnff_qm.f90:281-304
    // P_μν = Σ_i n_i * C_μi * C_νi

    int ndim = static_cast<int>(C.rows());

    // Create scaled coefficient matrix: Ptmp_μi = C_μi * n_i
    Eigen::MatrixXd Ptmp(ndim, ndim);
    for (int i = 0; i < ndim; i++) {
        for (int mu = 0; mu < ndim; mu++) {
            Ptmp(mu, i) = C(mu, i) * occ[i];
        }
    }

    // P = C * Ptmp^T = C * (C * diag(occ))^T
    Eigen::MatrixXd P = C * Ptmp.transpose();

    return P;
}
