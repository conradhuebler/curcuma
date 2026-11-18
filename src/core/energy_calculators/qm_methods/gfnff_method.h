/*
 * < GFN-FF Computational Method Wrapper >
 * Copyright (C) 2025 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 *
 */

#pragma once

#include "../computational_method.h"
#include "../ff_methods/gfnff.h"

#include <memory>

/**
 * @brief ComputationalMethod adapter for GFN-FF
 *
 * This wrapper provides the ComputationalMethod interface for the native
 * GFN-FF implementation, allowing it to be used through the EnergyCalculator
 * polymorphic system.
 */

  // TODO: Move GFNFF class to the force field methods directory
  // TODO: Is this obsolete now that GFNFF is located in ff_methods/gfnff.h or somewhere
class GFNFFComputationalMethod : public ComputationalMethod {
public:
    GFNFFComputationalMethod(const std::string& method_name, const json& config);
    ~GFNFFComputationalMethod() = default;

    // ComputationalMethod interface
    bool setMolecule(const Mol& mol) override;
    double calculateEnergy(bool gradient = false) override;
    Matrix getGradient() const override;
    Vector getCharges() const override;
    Vector getBondOrders() const override;
    Position getDipole() const override;
    /// Claude Generated 2026 — return GFN-FF CN from last calculateEnergy() call
    Vector getCN() const override;
    bool updateGeometry(const Matrix& geometry) override;
    bool hasGradient() const override { return true; }
    bool isThreadSafe() const override { return false; }
    std::string getMethodName() const override { return m_method_name; }

    /// Test hook: #EEQ PCG solves that used the multi-step warm-start extrapolation.
    /// Claude Generated.
    long eeqPcgExtrapolationCount() const {
        return m_gfnff ? m_gfnff->eeqPcgExtrapolationCount() : -1;
    }

    // Configuration
    void setThreadCount(int threads) override;
    void setParameters(const json& params) override;
    json getParameters() const override;

    // Error handling
    bool hasError() const override;
    void clearError() override;
    std::string getErrorMessage() const override;

    // Energy decomposition (JSON output)
    json getEnergyDecomposition() const override;

    // WP-S2 (May 2026): per-step diagnostics hooks
    int getHBCount() const override;
    int getXBCount() const override;

    // WP-P1 (May 2026): per-phase CPU timing breakdown for MD diagnostics
    json getLastPrepTiming() const override;
    void setForcePhaseTiming(bool on) override;

    /// Access underlying GFNFF for diagnostics (e.g. workspace dEdcn)
    GFNFF* getGFNFF() const { return m_gfnff.get(); }
    GFNFF* gfnffInstance() const override { return m_gfnff.get(); }
    /// Claude Generated (Nov 2026, A6): cell set and the periodic Ewald EEQ/Coulomb active (all other terms use MIC).
    bool hasPeriodicEnergy() const override;

private:
    /// charge_source method (Claude Generated, Nov 2026, docs/EXTERNAL_CHARGES.md): evaluate the side
    /// method at the current geometry and hand its charges to GFN-FF; initial = before InitialiseMolecule().
    bool updateMethodCharges(bool initial);

    std::unique_ptr<GFNFF> m_gfnff;
    std::unique_ptr<ComputationalMethod> m_charge_method;  ///< side method of charge_source method (else null)
    std::string m_charge_method_name;                      ///< its name (gfn2, gfn1, ...)
    std::string m_charge_kind;                             ///< what its getCharges() returns, for the log
    bool m_charge_geometry_dirty = false;                  ///< geometry changed since the last charge evaluation
    bool m_charge_motion_warned = false;                   ///< MD/opt warning printed once
    int m_charge_method_calls = 0;                         ///< number of side-method evaluations
    double m_charge_method_ms = 0.0;                       ///< their summed wall time (ms)
    json m_parameters;
    std::string m_method_name;
    bool m_has_error = false;
    std::string m_error_message;
    double m_last_energy = 0.0;
};