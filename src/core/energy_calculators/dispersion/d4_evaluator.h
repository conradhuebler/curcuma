/*
 * D4 Dispersion Evaluator — energy + analytical gradient
 *
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify it
 * under the terms of the GNU General Public License v3 (or later).
 *
 * Claude Generated 2026 — extracted from GFN-FF's ForceFieldThread D4 path,
 * generalised to serve both GFN-FF and native GFN2.
 *
 * Pedagogical note on damping formulas:
 *   The two damping variants "modified BJ" (GFN-FF Fortran) and standard
 *   Becke-Johnson D4 (Caldeweyher 2019) are mathematically the same expression
 *
 *        E_pair = -ζc6 · C6 · ( s6·t6  +  s8·r4r2_ij·t8 )
 *
 *   with t_n = 1/(r^n + R0^n) and R0 = a1·sqrt(r4r2_ij) + a2.
 *   They differ only in the scaling values: GFN-FF hard-codes s6=1, s8=2;
 *   GFN2 uses s6=1, s8=2.7 (Bannwarth 2019). The enum DampingFormula keeps
 *   the call site declarative and gives a hook for future variants that may
 *   need a structurally different kernel.
 *
 * Reference: gfnff_gdisp0.f90:365-377 (Fortran), Caldeweyher et al. J. Chem.
 *            Phys. 150, 154122 (2019), Bannwarth et al. JCTC 15, 1652 (2019).
 */

#pragma once

#include "src/core/energy_calculators/cell_sums.h"
#include "d4param_generator.h"
#include "src/core/energy_calculators/ff_methods/gfnff_parameters.h"  // GFNFFDispersion
#include "src/core/global.h"
#include "src/tools/pbc_utils.h"

#include <Eigen/Dense>
#include <cstdlib>
#include <functional>
#include <memory>
#include <new>
#include <vector>

// Optional intra-evaluator worker pool (WP2 extension): the GFN2 whole-molecule D4
// loop can fan out over atoms. Forward-declared to keep the heavy CxxThreadPool header
// out of this widely-included file; d4_evaluator.cpp includes it.
class CxxThreadPool;
namespace curcuma::d4pair { struct Kind; }   // d4_pair_kernel.h
namespace curcuma::atm { struct Pair; }      // d4_atm_kernel.h

namespace curcuma::dispersion {

enum class DampingFormula {
    ModifiedBJ_GFNFF,  ///< GFN-FF default (s6=1, s8=2)
    StandardBJ_D4      ///< Standard D4 BJ damping (Caldeweyher 2019)
};

struct D4Params {
    double s6 = 0.0;
    double s8 = 0.0;
    double s9 = 0.0;     ///< Three-body ATM scaling (s9; GFN2=5.0). 0 disables ATM.
    double a1 = 0.0;
    double a2 = 0.0;     ///< In Bohr
    double alpha = 16.0; ///< ATM zero-damping exponent (dftd4 alp; GFN2=16.0)
    DampingFormula damping = DampingFormula::ModifiedBJ_GFNFF;
    /// AP6b: native GFN2 uses the exact dftd4 per-reference charge weighting
    /// (D4ParameterGenerator::weightedC6Gfn2). GFN-FF leaves this false and keeps
    /// its CN-only + single-zeta-prefactor pair data (pair.C6·pair.zetac6).
    bool per_reference_charge = false;
};

/**
 * @brief Stateless D4 dispersion energy + gradient kernel.
 *
 * The evaluator borrows a non-owning pointer to a D4ParameterGenerator that
 * carries the reference data (C6 tables, r4r2 polarizabilities, dc6/dCN).
 * It provides two entry points:
 *
 *   1. pairEnergyAndGradient(): per-pair primitive used by GFN-FF's
 *      ForceFieldThread, which already maintains a precomputed pair list.
 *
 *   2. computeEnergyAndGradient(): whole-molecule loop used by native GFN2,
 *      which has no precomputed pair structures.
 *
 * Thread safety: the evaluator itself is stateless; concurrent calls are
 * safe as long as the backing D4ParameterGenerator's read-only data is
 * stable for the geometry under evaluation.
 */
class D4Evaluator {
public:
    D4Evaluator(D4ParameterGenerator* data, const D4Params& params);
    virtual ~D4Evaluator();  // defined in .cpp (unique_ptr<CxxThreadPool> member)

    // Intra-evaluator thread budget (WP2 extension, Claude Generated): how many cores
    // the whole-molecule computeEnergyAndGradient() pair loop may use. Set by the caller
    // (native xTB passes its gated effectiveIntraThreads); default 1 (serial). The pair
    // loop writes thread-local partials reduced afterwards, so results are bit-identical
    // up to floating-point reassociation. Per-pair reads of the generator (weightedC6Gfn2,
    // dc6dcn) are const and thread-safe.
    void setThreads(int n) { m_threads = (n < 1) ? 1 : n; }
    /// Runs worker(t, n), t = 0 .. n - 1, on threads of the caller, e.g. the OpenMP threads of its eigensolver: an own pool would share the
    /// cores with them while they wait actively. Claude Generated (Dec 2026).
    using Parallel = std::function<void(int, const std::function<void(int, int)>&)>;
    void setParallel(Parallel p) { m_parallel = std::move(p); }
    /// Native GFN2 -xtb.fast_cpu lever atm (Claude Generated Nov 27, 2026; default since Nov 30, 2026): the molecular ATM damping power
    /// (r0/r)^(alpha/3) as the product of three per-pair powers (one std::pow per neighbour pair, not per triple).
    /// Not bit-identical (rounding level).
    void setFastPow(bool on) { m_fast_pow = on; }

    // ---------- per-pair (ForceFieldThread style) ----------
    //
    // Inputs:
    //   pair        precomputed C6, r4r2ij, r0_squared, zetac6, r_cut
    //   rij_bohr    vector r_i - r_j in Bohr
    //
    // Outputs:
    //   E             pair energy (Hartree)
    //   dE_dr_vec     dE/dr_i in Hartree/Bohr (negate for atom j)
    //   dE_dCN_i,j    chain-rule accumulators -> caller distributes via dCN/dx
    //   disp_sum_out  s6·t6 + s8·r4r2ij·t8 (so the caller can reuse it for
    //                 the CN chain rule without recomputing)
    //
    //   pair_index    position of the pair in the generator's pair list if known (O(1)
    //                 dc6dcn lookup); otherwise the lookup binary-searches (Oct 2026)
    //
    // Returns false if the pair is beyond cutoff or degenerate (E=0, grad=0).
    bool pairEnergyAndGradient(const GFNFFDispersion& pair,
                               const Eigen::Vector3d& rij_bohr,
                               bool with_gradient,
                               double& E,
                               Eigen::Vector3d& dE_dr_vec,
                               double& dE_dCN_i,
                               double& dE_dCN_j,
                               double& disp_sum_out,
                               std::size_t pair_index = static_cast<std::size_t>(-1)) const;

    // ---------- whole-molecule (GFN2 style) ----------
    //
    // Loops i<j over atoms, sums pair energies, accumulates gradients +
    // dE/dCN vector. The caller multiplies dEdCN_out by dCN/dx_k (computed
    // elsewhere) to obtain the CN-chain-rule contribution to the Cartesian
    // gradient.
    //
    // dEdq_out holds the per-atom charge derivative dE_D4/dq_A. It is the
    // first half of the charge-response chain rule; the caller multiplies it
    // by dq_A/dx (from EEQ response or CPSCF) to obtain the Cartesian
    // contribution. Only the zetac6 factor is charge-dependent (the CN-only
    // C6 weighting is not), so this term is exact for the GFN-FF/GFN2 model.
    // Pass with_dEdq=false to skip it (e.g. static-prefactor mode).
    //
    // Side effect: refreshes the underlying generator's CN-dependent state
    // (dc6dcn matrix) via D4ParameterGenerator::updateCNValuesForGradient()
    // if with_gradient is true.
    //
    // Returns total D4 dispersion energy (Hartree).
    double computeEnergyAndGradient(const std::vector<int>& atoms,
                                    const Matrix& geometry_bohr,
                                    bool with_gradient,
                                    Matrix& gradient_out,
                                    Vector& dEdCN_out,
                                    Vector& dEdq_out,
                                    bool with_dEdq = false);

    /// dE_D4/dq of the per-reference path (GFN2) for new charges at the same geometry, without energy and gradient. The damping sum of a
    /// pair, D(i, j), depends on the geometry only and is kept until invalidatePairCache(); with the reference weights W(j, b) the potential is
    ///   dE/dq_i = - sum_a dW(i, a)/dq_i sum_types t sum_b C6ref(i, t, a, b) sum_{j in t} D(i, j) W(j, b).
    /// The generator must hold CN and weights of this geometry (GenerateParameters). Independent of the thread count.
    /// Claude Generated (Dec 2026).
    void chargePotential(const std::vector<int>& atoms, const Matrix& geometry_bohr, const Vector& q, Vector& dEdq_out,
        const PBCUtils::LatticeImageList* images = nullptr);   // images: sums over a cell, its cutoff wins

    // ---------- ATM three-body term (GFN2) ----------
    //
    // Axilrod-Teller-Muto triple-dipole dispersion with Chai--Head-Gordon zero
    // damping + BJ critical radii. Exact port of dftd4 get_atm_dispersion
    // (damping/atm.f90). Returns the ATM energy (Hartree) and, if with_gradient,
    // ACCUMULATES the Cartesian gradient (Hartree/Bohr) into gradient_out and the
    // CN chain-rule term into dEdCN_out (both are += , not overwritten — call
    // after computeEnergyAndGradient so the 2-body contributions stay).
    //
    // dftd4 evaluates the ATM at the q=0 (CN-only) reference C6, so the term is
    // charge-INDEPENDENT — there is no q-response (matches tblite
    // get_dispersion_nonsc). No-op when m_params.s9 == 0.
    //
    // cutoff_bohr: real-space cutoff for the 3-body sum. xtb passes 40.0 Bohr
    //   (scf_module.F90:767, d4_gradient's cutoff3); tblite uses realspace_cutoff(disp3=25)
    //   (disp/d4.f90:82). curcuma follows tblite, its reference for GFN1/GFN2; pass 40.0
    //   via -xtb.d4_atm_cutoff to reproduce the xtb binary. Claude Generated (Sep 2026).
    double computeATM(const std::vector<int>& atoms,
                      const Matrix& geometry_bohr,
                      bool with_gradient,
                      Matrix& gradient_out,
                      Vector& dEdCN_out,
                      double cutoff_bohr = 25.0);

    // ---------- periodic image sums (WP-PERIODIC-XTB P1, Claude Generated Nov 2026) ----------
    //
    // computeEnergyAndGradientPeriodic: the per-reference GFN2 pair term (per_reference_charge
    // must be set) summed over every lattice image (j, T) with |x_i - x_j - T| < images.cutoff,
    // pairs j <= i, the self images (i, i, T != 0) with 1/2 per translation: dftd4
    // damping/rational.f90 get_dispersion_energy/derivs with `trans`. Outputs as in
    // computeEnergyAndGradient (gradient Eh/Bohr, dE/dCN, dE/dq; all overwritten). The generator
    // must hold the periodic CN (GenerateParameters after setPrecomputedCovalentCN) and the charges
    // (setTopologyCharges). Serial.
    double computeEnergyAndGradientPeriodic(const std::vector<int>& atoms,
                                            const Matrix& geometry_bohr,
                                            const PBCUtils::LatticeImageList& images,
                                            bool with_gradient,
                                            Matrix& gradient_out,
                                            Vector& dEdCN_out,
                                            Vector& dEdq_out,
                                            bool with_dEdq = false,
                                            Eigen::Matrix3d* virial_out = nullptr);
    // computeATMPeriodic: dftd4 damping/atm.f90 get_atm_dispersion_energy/derivs with `trans`
    // (iat, jat <= iat, T_j, kat <= jat, T_k; triple_scale on the atom indices). Accumulates
    // (+=) into gradient_out and dEdCN_out like computeATM. Serial.
    double computeATMPeriodic(const std::vector<int>& atoms,
                              const Matrix& geometry_bohr,
                              const PBCUtils::LatticeImageList& images,
                              bool with_gradient,
                              Matrix& gradient_out,
                              Vector& dEdCN_out,
                              Eigen::Matrix3d* virial_out = nullptr);
    /// The same in FP32 (d4_atm_kernel.h) with setFastPow and alpha = 16, from the C6 of the caller. Claude Generated (Dec 2026).
    double atmImages(const Matrix& c6, const Matrix& dc6dcn, const std::vector<double>& r4r2, const std::vector<double>& xyz,
        const PBCUtils::LatticeImageList& images, Matrix& gradient_out, Vector& dEdCN_out, Eigen::Matrix3d* virial_out);
    // virial_out (P4, both functions): Xi_ab -= sum (dE/dd_a) d_b over every image pair / triple edge incl. the
    // self images, i.e. -dE/d(eps_ab) at fixed fractional coordinates, added (+=) into the given 3x3 (Eh).

    // ---------- CUDA hook (not used in this AP) ----------
    //
    const D4Params& params() const { return m_params; }

    // The damping matrix of chargePotential() belongs to one geometry: the native xTB driver calls this for every new one.
    void invalidatePairCache() { m_damping_cached = false; }

    /// Wall time (ms) of the reference-weight and C6 set-up of the last computeATMPeriodic call (verbosity-3
    /// profile only, no numerical effect). Claude Generated (Nov 2026).
    double lastAtmSetupMs() const { return m_last_atm_setup_ms; }

private:
    // The unified single-pair formula (see header comment).
    // Returns disp_sum = s6·t6 + s8·r4r2ij·t8 so callers can reuse it.
    inline double evalDispSum(double t6, double t8, double r4r2ij) const;

    // Stage T (WP-PERIODIC-XTB, Claude Generated Nov 2026): fixed-block runner for the periodic loops. The
    // block count depends only on the atom count, worker t takes the blocks t, t + T, ...; the callers keep
    // one accumulator set per block and reduce in block order, so energies, gradients, dE/dCN and dE/dq are
    // the same for every thread count (and run to run). Serial when m_threads <= 1.
    void runBlocks(int nblocks, const std::function<void(int)>& f);
    /// Two-body energy of computeEnergyAndGradient() for per_reference_charge; adds to the given arrays (dEdq may be nullptr).
    double perReferenceEnergy(const std::vector<int>& atoms, const Matrix& geometry_bohr, bool with_gradient, Matrix& gradient, Vector& dEdCN, Vector* dEdq,
        const PBCUtils::LatticeImageList* images = nullptr, Eigen::Matrix3d* virial = nullptr);
    std::vector<curcuma::cellsum::Rows> elementRows(const PBCUtils::LatticeImageList& images) const;   // the places of every element
    static int periodicBlockCount(int nat) { return nat < 32 ? nat : 32; }

    D4ParameterGenerator* m_data;  // non-owning
    D4Params m_params;

    // Two-body term with charge dependent references (d4_pair_kernel.h). The atoms have places sorted by element, every element starts at a
    // multiple of 8 and is filled up with atoms far away and without weights. Claude Generated (Dec 2026).
    struct Element {
        int first, count, Z, refs;   ///< first place, places with filling, atomic number, reference states
    };
    void setPlaces(const std::vector<int>& atoms, const Matrix& geometry_bohr);
    curcuma::d4pair::Kind kind(const Element& a, const Element& b) const;
    std::vector<Element> m_elements;
    std::vector<int> m_atom_at;             // atom at a place, -1: filling
    Eigen::MatrixXd m_xyz_at;               // places x 3
    Eigen::MatrixXd m_damping;              // A(r) of d4_pair_kernel.h, places x places, kept until invalidatePairCache()
    bool m_damping_cached = false;

    // WP2-extension intra-evaluator parallelism (Claude Generated). m_pool is created
    // lazily for m_threads>1; reused across SCF iterations and geometry steps.
    int m_threads = 1;
    bool m_fast_pow = false;   // setFastPow(): ATM damping power from a per-pair table (native GFN2 default since Nov 30, 2026)
    std::unique_ptr<CxxThreadPool> m_pool;
    Parallel m_parallel;
    void onThreads(int n, const std::function<void(int, int)>& worker);
    /// Table of the pairs for the three-body term, computeATM() with setFastPow (Claude Generated, Dec 2026).
    struct FreeDelete { void operator()(void* p) const { std::free(p); } };
    std::unique_ptr<void, FreeDelete> m_atm_pairs;   // from calloc; the table starts at the next multiple of 64 bytes
    std::size_t m_atm_pairs_size = 0;
    double m_last_atm_setup_ms = 0.0;
};

}  // namespace curcuma::dispersion
