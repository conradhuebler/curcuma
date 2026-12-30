/*
 * <Native ab-initio QM Method Wrapper (HF / KS-DFT)>
 * Copyright (C) 2019 - 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * ComputationalMethod wrapper for the native QM engine (QMEngine). The level
 * (hf/lda/pbe/b3lyp) is passed as a QMFunctional enum set by the method name in
 * MethodFactory, not as a parameter. Engine settings come from the `qm` scope
 * (`-qm.basis`, `-qm.scf_*`); the pre-Sep-2026 `dft` scope is still merged.
 * Analytic gradient: `hf` (WP8, Sep 2026) and `lda`/`pbe`/`b3lyp` (WP8 DFT, Oct 2026), returned in Eh/Angstrom.
 * D4 (WP12 stage 4, Oct 2026): `pbe-d4`, `b3lyp-d4`, `tpss-d4`, `scan-d4` or `-qm.dispersion d4` add the native
 * DFT-D4 (curcuma::dispersion::D4DftDispersion, EEQ charges, ATM) to energy and gradient, CPU.
 *
 * Claude Generated: Native KS-DFT method wrapper for MethodFactory integration,
 *                   renamed DFTMethod -> QMMethod (Sep 2026)
 *
 * This program is free software under GPL-3.0
 */

#pragma once

#include "../computational_method.h"
#include "qm_engine.h"
#include "src/core/molecule.h"
#include <memory>
#include <string>

namespace curcuma::dispersion {
class D4DftDispersion;
}

class QMMethod : public ComputationalMethod {
public:
    /// with_d4_name: the method name carried "-d4" (pbe-d4, ...); -qm.dispersion d4|none overrides it.
    explicit QMMethod(QMFunctional functional, const json& config = json{}, bool with_d4_name = false);
    ~QMMethod();

    bool setMolecule(const Mol& mol) override;
    bool updateGeometry(const Matrix& geometry) override;
    double calculateEnergy(bool gradient = false) override;

    Matrix getGradient() const override;
    Vector getCharges() const override;
    Vector getBondOrders() const override { return Vector::Zero(0); }
    Position getDipole() const override { return Position::Zero(); }

    std::string getMethodName() const override { return m_method_name; }
    bool isThreadSafe() const override { return true; }

    /// Analytic gradient for `hf` (WP8, Sep 2026) and the Kohn-Sham functionals (WP8 DFT, Oct 2026).
    bool hasGradient() const override { return m_engine->hasGradient(); }
    void setThreadCount(int threads) override { (void)threads; }
    void setParameters(const json& params) override { (void)params; }
    json getParameters() const override { return json{}; }
    /// WP10: -qm.ri j|jk has an RI gradient since Oct 2026; a gradient that cannot be formed is an error.
    bool hasError() const override { return m_has_error; }
    /// QM_PERIODIC G1 (Nov 2026): true with a cell (Gamma-point periodic hf); SimpleMD then wraps and drops 3 DOF.
    bool hasPeriodicEnergy() const override { return m_engine->isPeriodic(); }
    std::string getErrorMessage() const override { return m_error_message; }

    json getEnergyDecomposition() const override;
    bool saveToFile(const std::string& filename) const override { (void)filename; return false; }

    /**
     * @brief Engine configuration from a method config: registry defaults, then
     *        the top level, then the legacy `dft` scope, then the `qm` scope
     *        (later wins). Shared with HF3CMethod. Claude Generated (Sep 2026).
     */
    static json engineConfig(const json& config);

    /// The native engine (Claude Generated, Nov 2026): the -hessian capability calls QMEngine::computeHessian on it.
    QMEngine* engine() const { return m_engine.get(); }
    /// QM_PERIODIC V1 (Claude Generated, Nov 2026): new orthorhombic cell (Angstrom) for the barostat.
    bool updateCell(const Eigen::Matrix3d& cell_angstrom, std::string& why);

    /**
     * @brief Refusal of a periodic cell (Claude Generated, Nov 2026, QM_PERIODIC stage P0).
     *
     * The native ab-initio engine has no lattice sums: a Mol with a unit cell (m_has_pbc) would silently give the
     * vacuum energy of the cell contents. Every native QM wrapper (hf, lda/pbe/b3lyp/tpss/scan, hf-3c, mp2/ri-mp2,
     * lmp2, ccsd, double hybrids) calls this first in setMolecule().
     * @return true (and the error text in `why`, also logged) when the molecule carries a cell
     */
    static bool refusePeriodicCell(const Mol& mol, const std::string& method, std::string& why);

private:
    std::unique_ptr<QMEngine> m_engine;
    Mol m_molecule;
    bool m_calculation_done;
    double m_last_energy;
    std::string m_method_name;
    std::unique_ptr<curcuma::dispersion::D4DftDispersion> m_d4;  ///< WP12 stage 4, null without D4
    double m_e_disp = 0.0;
    double m_e_srb = 0.0;       ///< GQC-Rxn-3c 1-SRB term (Eh), 0 for every other method
    Matrix m_srb_gradient_bohr; ///< its gradient (Eh/Bohr)
    Matrix m_d4_gradient_bohr;
};
