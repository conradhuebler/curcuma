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

#include "gfnff_method.h"
#include "src/core/citation_registry.h"
#include "src/tools/general.h"
#include "src/core/energy_calculators/method_factory.h"

#include <algorithm>
#include <chrono>

GFNFFComputationalMethod::GFNFFComputationalMethod(const std::string& method_name, const json& config)
    : m_parameters(config)
    , m_method_name(method_name)
{
    m_gfnff = std::make_unique<GFNFF>(config);

    // charge_source method (Claude Generated, Nov 2026, docs/EXTERNAL_CHARGES.md): GFNFF validated the options;
    // the side method is built here because MethodFactory lives outside the force-field library.
    const GFNFFExternalCharges* ext = m_gfnff->externalCharges();
    if (ext && ext->source == "method") {
        m_charge_method_name = ext->method;
        std::string m = m_charge_method_name;
        std::transform(m.begin(), m.end(), m.begin(), [](unsigned char c) { return std::tolower(c); });
        if (m.find("gfnff") != std::string::npos || m == "uff" || m == "uff-d3" || m == "qmdff" || m == "cg")
            throw std::runtime_error(fmt::format("charges_method '{}' is a force field; use a QM method (gfn2, gfn1)", m_charge_method_name));
        if (m == "gfn2" || m == "gfn1")
            m_charge_kind = "Mulliken charges of native " + m + " (q = n0 - n, minimal-basis populations)";
        else
            m_charge_kind = "ComputationalMethod::getCharges() of " + m + " (type not documented in curcuma)";
        json cfg = config;
        cfg["method"] = m_charge_method_name;
        cfg["gpu"] = "none";
        m_charge_method = MethodFactory::create(m_charge_method_name, cfg);
        if (!m_charge_method)
            throw std::runtime_error(fmt::format("charges_method '{}' could not be created", m_charge_method_name));
    }
}

bool GFNFFComputationalMethod::updateMethodCharges(bool initial)
{
    const auto t0 = std::chrono::steady_clock::now();
    const int saved = CurcumaLogger::get_verbosity();
    if (saved < 3)
        CurcumaLogger::set_verbosity(0);   // the side method's SCF output is not part of the GFN-FF log
    m_charge_method->calculateEnergy(false);
    CurcumaLogger::set_verbosity(saved);
    const bool failed = m_charge_method->hasError();
    const Vector q = m_charge_method->getCharges();
    const double dt = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    m_charge_method_ms += dt;
    ++m_charge_method_calls;
    if (failed) {
        m_has_error = true;
        m_error_message = fmt::format("charges_method {} failed: {}", m_charge_method_name, m_charge_method->getErrorMessage());
        CurcumaLogger::error(m_error_message);
        return false;
    }
    if (q.size() == 0 || (q.array() == 0.0).all()) {
        m_has_error = true;
        m_error_message = fmt::format("charges_method {} returned no atomic charges (getCharges() empty or all zero)",
                                      m_charge_method_name);
        CurcumaLogger::error(m_error_message);
        return false;
    }
    try {
        m_gfnff->setMethodCharges(q, m_charge_kind, initial);
    } catch (const std::exception& e) {
        m_has_error = true;
        m_error_message = e.what();
        CurcumaLogger::error(m_error_message);
        return false;
    }
    m_charge_geometry_dirty = false;
    if (CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::info(fmt::format("GFN-FF charges_method {}: evaluation {} took {:.1f} ms (mean {:.1f} ms), sum {:+.6f} e",
            m_charge_method_name, m_charge_method_calls, dt, m_charge_method_ms / m_charge_method_calls, q.sum()));
    return true;
}

bool GFNFFComputationalMethod::setMolecule(const Mol& mol) {
    if (!m_gfnff) {
        CurcumaLogger::error("GFNFFComputationalMethod: m_gfnff is nullptr!");
        return false;
    }

    // Cache check is now done inside GFNFF::initializeForceField()
    // where it has access to the ForceField instance

    // charge_source method (Claude Generated, Nov 2026): charges of the start geometry first; they are the
    // Phase-1 charges of the topology build as well (scope all/phase1)
    if (m_charge_method) {
        if (!m_charge_method->setMolecule(mol)) {
            m_has_error = true;
            m_error_message = "charges_method " + m_charge_method_name + ": setMolecule failed";
            CurcumaLogger::error(m_error_message);
            return false;
        }
        if (!updateMethodCharges(true))
            return false;
    }

    if (!m_gfnff->InitialiseMolecule(mol)) {
        CurcumaLogger::error("GFNFFComputationalMethod: InitialiseMolecule failed");
        return false;
    }

    // F-Q4 (Claude Generated): refuse a topology built on EEQ placeholder charges
    // instead of letting a wrong Coulomb energy/gradient propagate silently.
    if (m_gfnff->eeqSolveFailed()) {
        m_has_error = true;
        m_error_message = "GFN-FF EEQ solver fell back to placeholder charges during "
                          "topology setup; refusing to return an energy built on wrong charges";
        CurcumaLogger::error(m_error_message);
        return false;
    }

    return true;
}

bool GFNFFComputationalMethod::updateGeometry(const Matrix& geometry) {
    if (!m_gfnff) {
        CurcumaLogger::error("GFNFFComputationalMethod: m_gfnff is nullptr!");
        return false;
    }

    if (m_charge_method) {
        m_charge_method->updateGeometry(geometry);
        m_charge_geometry_dirty = true;
        if (!m_charge_motion_warned) {
            m_charge_motion_warned = true;
            CurcumaLogger::warn(fmt::format("GFN-FF charge_source method ({}) with a moving geometry: the charges are "
                "recomputed at every step, but the force has no dq/dx term - it is not the gradient of the energy "
                "along the path (MD: energy not conserved; optimisation: approximate force)", m_charge_method_name));
        }
    }
    return m_gfnff->UpdateMolecule(geometry);
}

double GFNFFComputationalMethod::calculateEnergy(bool gradient) {
    CitationRegistry::cite("gfnff");
    CitationRegistry::cite("curcuma_reimpl", "gfnff");   // validation of this native implementation (Huebler 2026)
    CitationRegistry::cite("d4", "gfnff");
    CitationRegistry::cite("eeq", "gfnff");
    CitationRegistry::cite("pyykko", "gfnff");
    CitationRegistry::cite("sanderson", "gfnff");
    CitationRegistry::cite("ghosh_islam", "gfnff");
    CitationRegistry::cite("atm", "d3");
    CitationRegistry::cite("bj", "d3");
    CitationRegistry::cite("casimir_polder", "d4");
    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info("=== GFNFFComputationalMethod::calculateEnergy() START ===");
    }

    if (m_charge_method && m_charge_geometry_dirty && !updateMethodCharges(false))
        return 0.0;

    m_last_energy = m_gfnff->Calculation(gradient);

    // F-Q4 (Claude Generated): a per-step EEQ fallback (opt/MD) means the charges — and
    // hence the Coulomb energy/gradient — are wrong. Flag it so EnergyCalculator refuses
    // the result instead of feeding E to an optimiser/integrator.
    if (m_gfnff->eeqSolveFailed()) {
        m_has_error = true;
        m_error_message = "GFN-FF EEQ solver fell back to placeholder charges; the Coulomb "
                          "energy/gradient is unreliable";
        CurcumaLogger::error(m_error_message);
    }

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::success("GFNFFComputationalMethod::calculateEnergy complete");
        CurcumaLogger::energy_abs(m_last_energy, "GFN-FF Energy");
    }

    return m_last_energy;
}

Matrix GFNFFComputationalMethod::getGradient() const {
    // The unit contract of ComputationalMethod::getGradient() is Eh/Angstrom: the
    // native xTB path converts explicitly (xtb_native.cpp:1480, "m_gradient /= au")
    // and every consumer — SimpleMD's Verlet integrator, the LBFGS interfaces, the
    // finite-difference Hessian — takes the returned matrix raw, with coordinates in
    // Angstrom. GFN-FF works internally in Bohr like its Fortran reference, so the
    // conversion has to happen here. It was missing (Claude Generated fix, Sep 2026).
    //
    // Consequence while it was missing: MD forces were a factor 1/au = 1.8897 too
    // small. The signature was an NVE total-energy drift INDEPENDENT of the time
    // step — 3.4e-3 Eh on CH4 over 500 fs at dt = 0.5, 0.25 and 0.125 fs alike —
    // where gfn2 on the same system drifts with dt^2 as an integrator should. After
    // the fix GFN-FF drifts 7.6e-5 / 1.9e-5 / 5.0e-6 Eh at those three step sizes
    // (ratios 4.0 and 3.8), matching gfn2's 7.7e-5 / 2.2e-5 / 6.0e-6.
    //
    // Energies were never affected, and neither were optimised geometries: a uniform
    // scale on the gradient does not move a stationary point (it does change how soon
    // a gradient-norm convergence test fires, so optimiser step counts shift).
    return m_gfnff->Gradient() / au;
}

Vector GFNFFComputationalMethod::getCharges() const {
    return m_gfnff->Charges();
}

Vector GFNFFComputationalMethod::getBondOrders() const {
    return m_gfnff->BondOrders();
}

Position GFNFFComputationalMethod::getDipole() const {
    return Position{0.0, 0.0, 0.0};
}

// Claude Generated 2026: Return GFN-FF coordination numbers from last calculateEnergy() call
Vector GFNFFComputationalMethod::getCN() const {
    return m_gfnff ? m_gfnff->getLastCN() : Vector();
}

void GFNFFComputationalMethod::setThreadCount(int threads) {
    // Claude Generated (WP1, May 2026): forward to GFNFF::setThreadCount, which keeps
    // m_parameters["threads"] and the cached m_threads member in sync. EnergyCalculator
    // calls this after MethodFactory::create, so the post-construction path now works.
    if (m_gfnff) {
        m_gfnff->setThreadCount(threads);
    }
    if (m_charge_method)
        m_charge_method->setThreadCount(threads);
    m_parameters["threads"] = (threads > 0 ? threads : 1);
}

void GFNFFComputationalMethod::setParameters(const json& params) {
    m_parameters = params;
    if (m_gfnff) {
        m_gfnff->setParameters(params);
    }
}

json GFNFFComputationalMethod::getParameters() const {
    return m_parameters;
}

bool GFNFFComputationalMethod::hasError() const {
    return m_has_error;
}

void GFNFFComputationalMethod::clearError() {
    m_has_error = false;
    m_error_message.clear();
}

json GFNFFComputationalMethod::getEnergyDecomposition() const {
    json energy_json;

    if (!m_gfnff) {
        // Return zero JSON if GFNFF not initialized
        energy_json = {
            {"Bond", 0.0},
            {"Angle", 0.0},
            {"Torsion", 0.0},
            {"Inversion", 0.0},
            {"Dispersion", 0.0},
            {"Coulomb", 0.0},
            {"HBond", 0.0},
            {"XBond", 0.0},
            {"ATM", 0.0},
            {"BATM", 0.0}
        };
        return energy_json;
    }

    // Get all energy components from GFNFF
    energy_json["Bond"] = m_gfnff->BondEnergy();
    energy_json["Angle"] = m_gfnff->AngleEnergy();
    energy_json["Torsion"] = m_gfnff->DihedralEnergy();
    energy_json["Inversion"] = m_gfnff->InversionEnergy();
    energy_json["Dispersion"] = m_gfnff->DispersionEnergy();
    // Nov 2026 (A3c): homogeneous long-range D4 tail, a separate key and only with a periodic cell
    if (m_gfnff->DispersionTailEnergy() != 0.0)
        energy_json["DispersionTail"] = m_gfnff->DispersionTailEnergy();
    energy_json["Coulomb"] = m_gfnff->CoulombEnergy();
    // Claude Generated (Jul 2026): the repulsion term was missing from the decomposition although
    // the accessor exists. For GFN-FF it is one of the largest contributions (+1.06 Eh = 2781 kJ/mol
    // on a 90-atom test molecule), so the components did not even approximately sum to the total
    // energy -- fatal for any analysis that attributes energy differences to structural features
    // (ConfGen). Merge rev-gfnff + feature/bulk (Nov 2026): reported only as the two split keys
    // RepulsionBonded/RepulsionNonbonded below (the rev-gfnff fit scripts read them); a third
    // summed "Repulsion" key would count the term twice for every caller that sums all keys.
    energy_json["HBond"] = m_gfnff->HydrogenBondEnergy();
    energy_json["XBond"] = m_gfnff->HalogenBondEnergy();
    energy_json["ATM"] = m_gfnff->ATMEnergy();
    energy_json["BATM"] = m_gfnff->BatmEnergy();
    // Claude Generated (Sep 2026, rev-gfnff): the remaining terms of the verbosity-2 table,
    // so a batch single point carries the complete decomposition.
    energy_json["sTors"] = m_gfnff->STorsEnergy();
    energy_json["RepulsionBonded"] = m_gfnff->BondedRepulsionEnergy();
    energy_json["RepulsionNonbonded"] = m_gfnff->NonbondedRepulsionEnergy();
    energy_json["OverCoord"] = m_gfnff->OverCoordEnergy();   // rev-gfnff stage 1
    energy_json["SqeHardness"] = m_gfnff->SqeHardnessEnergy(); // rev-gfnff stage 2

    return energy_json;
}

std::string GFNFFComputationalMethod::getErrorMessage() const {
    return m_error_message;
}

// WP-S2 (May 2026): per-step diagnostics hooks for MDDiagnosticsWriter
int GFNFFComputationalMethod::getHBCount() const
{
    return m_gfnff ? static_cast<int>(m_gfnff->getLastHBonds().size()) : 0;
}

int GFNFFComputationalMethod::getXBCount() const
{
    return m_gfnff ? static_cast<int>(m_gfnff->getLastXBonds().size()) : 0;
}

// Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A6): with a cell, D4, CN, repulsion, bonded terms and HB/XB use
// minimum-image distances (A2-A4); Coulomb and EEQ are periodic only with coulomb_ewald (B2/B3). periodicEEQActive()
// implies the cell and coulomb_ewald. coulomb_ewald false (plain distances in Coulomb/EEQ) is not periodic.
bool GFNFFComputationalMethod::hasPeriodicEnergy() const
{
    return m_gfnff && m_gfnff->hasPBC() && m_gfnff->periodicEEQActive();
}

// WP-P1 (May 2026): expose the cached PrepTiming as JSON for MDDiagnosticsWriter
json GFNFFComputationalMethod::getLastPrepTiming() const
{
    if (!m_gfnff) return {};
    const auto& t = m_gfnff->getLastPrepTiming();
    return {
        {"cn",          t.cn},
        {"eeq_topo",    t.eeq_topo},
        {"cnf",         t.cnf},
        {"dcn",         t.dcn},
        {"d4_gw",       t.d4_gw},
        {"eeq_solve",   t.eeq_solve},
        {"charge_dist", t.charge_dist},
        {"total",       t.total},
    };
}

void GFNFFComputationalMethod::setForcePhaseTiming(bool on)
{
    if (m_gfnff) m_gfnff->setForcePhaseTiming(on);
}