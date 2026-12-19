/*
 * <Native HF-3c composite method -- implementation>
 * Copyright (C) 2019 - 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * See hf3c_method.h for the model and the validation references.
 *
 * Claude Generated: native HF-3c composite (Sep 2026)
 *
 * This program is free software under GPL-3.0
 */

#include "hf3c_method.h"
#include "qm_citations.h"
#include "qm_method.h"

#include "src/core/curcuma_logger.h"
#include "src/core/units.h"
#include "src/core/energy_calculators/ff_methods/cn_calculator.h"

#include <fmt/format.h>

#include <algorithm>

HF3CMethod::HF3CMethod(const json& config)
    : m_gcp_params(gcp::hf3c())
{
    json engine_config = QMMethod::engineConfig(config);
    // HF-3c is defined with the MINIX basis; any other basis is a different method.
    const std::string requested = engine_config.value("basis", std::string("MINIX"));
    const bool user_basis = (config.contains("qm") && config["qm"].contains("basis"))
        || (config.contains("dft") && config["dft"].contains("basis"));
    if (user_basis && requested != "MINIX" && CurcumaLogger::get_verbosity() >= 1)
        CurcumaLogger::warn(fmt::format(
            "hf-3c: basis '{}' ignored -- HF-3c is defined with MINIX (use -method hf for other bases)",
            requested));
    engine_config["basis"] = "MINIX";
    // WP10 (Claude Generated, Oct 2026): HF-3c is defined with exact integrals in MINIX, and no
    // auxiliary set is fitted to MINIX; -qm.ri is ignored here (warning) rather than changing the method.
    const std::string ri = engine_config.contains("ri") && engine_config["ri"].is_string() ? engine_config["ri"].get<std::string>() : "off";
    if (ri != "off" && ri != "false" && CurcumaLogger::get_verbosity() >= 1)
        CurcumaLogger::warn("hf-3c: -qm.ri " + ri + " ignored -- HF-3c uses exact integrals (use -method hf for RI)");
    engine_config["ri"] = "off";
    // Claude Generated (Nov 2026): HF-3c keeps the exact exchange as well (COSX is a variant of -method hf)
    if (engine_config.contains("exchange_method") && engine_config["exchange_method"].is_string()
        && engine_config["exchange_method"].get<std::string>() != "exact" && CurcumaLogger::get_verbosity() >= 1)
        CurcumaLogger::warn("hf-3c: -qm.exchange_method " + engine_config["exchange_method"].get<std::string>()
                            + " ignored -- HF-3c uses exact exchange (use -method hf for COSX)");
    engine_config["exchange_method"] = "exact";
    // Stage 5a (Claude Generated, Nov 2026): Rb-Rn need the MINIX-ECP (ORCA 6.1's MINIX ECPs, large core for In-Xe
    // and Tl-At); another -qm.ecp is a different method.
    const std::string ecp = engine_config.contains("ecp") && engine_config["ecp"].is_string() ? engine_config["ecp"].get<std::string>() : "auto";
    std::string ecp_low = ecp;
    std::transform(ecp_low.begin(), ecp_low.end(), ecp_low.begin(), ::tolower);
    if (ecp_low != "auto" && ecp_low != "minix-ecp" && CurcumaLogger::get_verbosity() >= 1)
        CurcumaLogger::warn("hf-3c: -qm.ecp " + ecp + " ignored -- HF-3c uses MINIX-ECP for Rb-Rn");
    engine_config["ecp"] = "MINIX-ECP";

    m_engine = std::make_unique<QMEngine>(QMFunctional::HF, engine_config);
    m_d3 = std::make_unique<D3ParameterGenerator>(D3ParameterGenerator::createForHF3C());
    qmcite::hf3c();   // HF-3c = HF/MINIX + D3(BJ) + gCP + SRB: all four references
}

bool HF3CMethod::setMolecule(const Mol& mol)
{
    m_molecule = mol;
    m_calculation_done = false;
    m_error = false;
    if (QMMethod::refusePeriodicCell(mol, "hf-3c", m_run_message)) {  // QM_PERIODIC P0 (Nov 2026)
        m_error = true;
        return false;
    }
    if (!gcp::supports(mol.m_atoms)) {
        CurcumaLogger::error("hf-3c: only H-Rn (Z <= 86) are supported (MINIX basis, MINIX-ECP, gCP/SRB tables); "
                             "closed shell only");
        m_error = true;
        return false;
    }
    m_engine->resetForNewMolecule();  // a reused object must not keep the old molecule
    if (!m_engine->QMInterface::InitialiseMolecule(mol)) {
        m_error = true;
        return false;
    }
    return true;
}

bool HF3CMethod::updateGeometry(const Matrix& geometry)
{
    m_calculation_done = false;
    m_molecule.m_geometry = geometry;
    return m_engine->UpdateMolecule(geometry);
}

double HF3CMethod::calculateEnergy(bool gradient)
{
    if (m_error) return 0.0;
    m_run_error = false;
    m_run_message.clear();
    const int n = static_cast<int>(m_molecule.m_atoms.size());

    // 1) Hartree-Fock in the MINIX basis (prints its own SCF status at verbosity >= 1);
    //    with `gradient` the engine also builds the analytic RHF gradient (Eh/Bohr).
    m_e_hf = m_engine->Calculation(gradient);

    // 2) D3(BJ) dispersion -- geometry in Angstrom, like the GFN1 D3 call site in
    //    xtb_native.cpp: the direct pair gradient comes back in Eh/Bohr, the CN chain
    //    rule dE/dCN * dCN/dR is added by addD3CNGradient (its output scaled by the
    //    Angstrom->Bohr factor so both parts are Eh/Bohr).
    const std::vector<int>& atoms = m_molecule.m_atoms;
    m_d3->prepareForEnergyGradient(atoms, m_molecule.m_geometry);
    Matrix g_d3 = Matrix::Zero(n, 3);
    Vector dEdcn = Vector::Zero(n);
    m_e_d3 = m_d3->getEnergyAndGradient(gradient, g_d3, dEdcn);
    if (gradient && dEdcn.size() == n)
        CNCalculator::addD3CNGradient(atoms, m_molecule.m_geometry, dEdcn, g_d3,
                                      /*k1=*/16.0, /*k2=*/4.0 / 3.0,
                                      /*distance_unit_to_bohr=*/CurcumaUnit::Length::BOHR_TO_ANGSTROM);

    // 3) gCP + SRB -- geometry in Bohr, gradient in Eh/Bohr.
    const Matrix xyz_bohr = m_molecule.m_geometry * CurcumaUnit::Length::ANGSTROM_TO_BOHR;
    Matrix g_gcp;
    const double e_gcp_total = gcp::energy(atoms, xyz_bohr, m_gcp_params, gradient ? &g_gcp : nullptr);
    m_e_srb = gcp::baseEnergy(atoms, xyz_bohr, m_gcp_params);
    m_e_gcp = e_gcp_total - m_e_srb;

    m_e_total = m_e_hf + m_e_d3 + e_gcp_total;
    m_calculation_done = true;

    if (gradient) {
        if (m_engine->scfConverged())
            m_gradient_bohr = m_engine->gradientBohr() + g_d3 + g_gcp;
        else
            m_gradient_bohr = Matrix::Zero(n, 3);  // engine already warned
        m_gradient_parts = { m_engine->gradientBohr(), g_d3, g_gcp };
    }

    if (CurcumaLogger::get_verbosity() >= 1) {
        CurcumaLogger::result(m_engine->isOpenShell() ? "native HF-3c = UHF/MINIX + D3(BJ) + gCP + SRB (open shell; D3, gCP, SRB spin independent)"
                                                      : "native HF-3c = HF/MINIX + D3(BJ) + gCP + SRB");
        CurcumaLogger::result(fmt::format("  E(HF/MINIX) = {:.12f} Eh", m_e_hf));
        CurcumaLogger::result(fmt::format("  E(D3BJ)     = {:.12f} Eh", m_e_d3));
        CurcumaLogger::result(fmt::format("  E(gCP)      = {:.12f} Eh", m_e_gcp));
        CurcumaLogger::result(fmt::format("  E(SRB)      = {:.12f} Eh", m_e_srb));
        CurcumaLogger::result(fmt::format("  E(HF-3c)    = {:.12f} Eh", m_e_total));
        CurcumaLogger::energy_abs(m_e_total, "total HF-3c energy");
        if (!m_engine->scfConverged())
            CurcumaLogger::warn("hf-3c: HF SCF did not converge -- the energy is not meaningful");
    }
    // Claude Generated (Oct 27 2026): master's rule (docs/SCF_MODES.md "Failure handling"): an unconverged SCF is an
    // error unless -scf_allow_unconverged true; a gradient of an unconverged SCF is always an error.
    if (m_engine->spinStateRejected()) {  // stage 5b: electrons / -spin / -qm.reference contradict
        m_run_error = true;
        m_run_message = "hf-3c: " + m_engine->spinError();
    } else if (!m_engine->scfConverged() && !m_engine->scfAllowUnconverged()) {
        m_run_error = true;
        m_run_message = fmt::format("hf-3c: HF SCF did not converge within {} iterations; "
                                    "-scf_allow_unconverged true accepts the unconverged energy", m_engine->scfMaxIter());
    } else if (gradient && m_engine->gradientFailed()) {
        m_run_error = true;
        m_run_message = "hf-3c: " + m_engine->gradientError();
    }
    return m_e_total;
}

Matrix HF3CMethod::getGradient() const
{
    if (m_gradient_bohr.rows() != m_molecule.AtomCount())
        return Matrix::Zero(m_molecule.AtomCount(), 3);
    // Eh/Bohr internally; the ComputationalMethod contract is Eh/Angstrom.
    return m_gradient_bohr * CurcumaUnit::Length::ANGSTROM_TO_BOHR;
}

json HF3CMethod::getEnergyDecomposition() const
{
    json decomp;
    decomp["hf"] = m_e_hf;
    decomp["d3"] = m_e_d3;
    decomp["gcp"] = m_e_gcp;
    decomp["srb"] = m_e_srb;
    decomp["total"] = m_e_total;
    if (m_engine->isOpenShell() && m_engine->scfConverged()) decomp["s2"] = m_engine->spinSquared();  // stage 5b
    if (!m_engine->stabilityReport().empty()) decomp["stability"] = m_engine->stabilityReport();  // -qm.scf_stability
    return decomp;
}
