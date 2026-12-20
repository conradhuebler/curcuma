/*
 * <Subtractive QM/MM hybrid: native GFN1/GFN2 region inside a GFN-FF system>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0.
 *
 * Claude Generated (Dec 2026): method names gfn2-in-gfnff, gfn1-in-gfnff.
 */

#pragma once

#include "computational_method.h"
#include "qm_methods/xtb_native.h"

#include <memory>
#include <string>
#include <vector>

/**
 * @brief Subtractive two-layer hybrid (ONIOM2, mechanical embedding) of native GFN-xTB and GFN-FF.
 *
 * The QM region (-xtb.hybrid_qm_atoms, e.g. a receptor-sugar complex) is computed with native GFN1/GFN2; everything
 * else (e.g. explicit solvent) and the interaction of the region with it is computed with GFN-FF:
 *   E = E_FF(all) + E_xTB(region) - E_FF(region).
 * The gradient is the same combination, so it is exact for this energy. The region must not be covalently bonded to
 * the rest (no link atoms); the region and the rest are neutral separately unless -xtb.hybrid_qm_charge is given.
 * Mechanical embedding (default): the solvent does not polarise the xTB region (no point charges in the xTB Hamiltonian).
 * Electrostatic embedding (-xtb.hybrid_embedding electrostatic): the rest enters the xTB Hamiltonian as fixed point charges Q_c
 * (EEQ charges of the rest alone, frozen at set-up), and the Coulomb term of GFN-FF between the region and the rest is removed:
 *   E = E_FF(all, no Coulomb) - E_FF(region, no Coulomb) + [E_FF(rest) - E_FF(rest, no Coulomb)] + E_xTB(region in the field of Q).
 * Exact gradient (Q are constants), including the forces the region exerts on the rest.
 * Not a reference method (docs/HYBRID_QM_FF.md).
 */
class HybridMethod : public ComputationalMethod {
public:
    HybridMethod(curcuma::xtb::MethodType method, const json& config = json{});
    ~HybridMethod() override = default;

    bool setMolecule(const Mol& mol) override;
    bool updateGeometry(const Matrix& geometry) override;
    double calculateEnergy(bool gradient = false) override;
    Matrix getGradient() const override { return m_gradient; }
    Vector getCharges() const override { return m_charges; }
    Vector getBondOrders() const override { return Vector{}; }
    Position getDipole() const override { return Position{ 0.0, 0.0, 0.0 }; }
    bool hasGradient() const override { return true; }
    std::string getMethodName() const override;
    bool isThreadSafe() const override { return false; }
    void setThreadCount(int threads) override;
    void setParameters(const json& params) override { m_config = params; }
    json getParameters() const override { return m_config; }
    bool hasError() const override { return m_has_error; }
    void clearError() override { m_has_error = false; m_error_message.clear(); }
    std::string getErrorMessage() const override { return m_error_message; }
    json getEnergyDecomposition() const override;
    void setWarmStart(bool on) override;
    void resetWarmStart() override;
    void setIterativeMode(bool on) override;

private:
    curcuma::xtb::MethodType m_method;
    json m_config;
    int m_threads = 1;
    bool m_has_error = false;
    std::string m_error_message;
    bool m_warm = true, m_iterative = false;

    std::vector<int> m_qm;                             ///< atom indices of the xTB region (0-based, ascending)
    Matrix m_geometry;                                 ///< Angstrom
    std::unique_ptr<ComputationalMethod> m_ff_all, m_ff_qm, m_xtb_qm;
    // electrostatic embedding (m_embed): the rest alone with and without Coulomb, its frozen charges
    bool m_embed = false;
    std::vector<int> m_env;                            ///< atom indices of the rest (0-based, ascending)
    std::unique_ptr<ComputationalMethod> m_ff_env, m_ff_env0;
    Vector m_qenv;                                     ///< fixed point charges of the rest, e
    double m_e_env = 0.0, m_e_env0 = 0.0;

    double m_energy = 0.0, m_e_ff_all = 0.0, m_e_ff_qm = 0.0, m_e_xtb_qm = 0.0;
    Matrix m_gradient;
    Vector m_charges;

    std::string scopedString(const char* key, const std::string& fallback) const;
    int scopedInt(const char* key, int fallback) const;
    bool parseRegion(const std::string& spec, int natoms);
    Matrix regionGeometry() const;
    bool fail(const std::string& message);
};
