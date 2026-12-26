/*
 * <Native ab-initio QM: wavefunction and SCF state file>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0.
 *
 * Claude Generated (Dec 2026). Same file format as the native xTB writer (src/core/wavefunction_file.h,
 * docs/WAVEFUNCTION_IO.md); the QM blocks are "scf" (density), "energy", "basis_set" and "orbitals".
 * AI-generated, machine-tested only.
 */

#include "qm_engine.h"

#include "src/core/curcuma_logger.h"
#include "src/core/units.h"
#include "src/core/wavefunction_file.h"
#include "src/tools/bmt_utils.h"

#include <algorithm>
#include <cmath>
#include <filesystem>

using curcuma::wfio::columns;
using curcuma::wfio::fromColumns;
using curcuma::wfio::toEigen;
using curcuma::wfio::toStd;

namespace {
// A relative output name lands in the BMT directory; the restart input is read as given.
std::string wfSavePath(const std::string& name)
{
    return std::filesystem::path(name).is_absolute() ? name : BMTUtils::processOutputPath(name);
}
} // namespace

bool QMEngine::wfStopRequested()
{
    if (m_wf_save.empty() || !std::filesystem::exists("stop")) return false;
    m_wf_stopped = true;
    return true;
}

/// Identity of the calculation that a restart file must share: elements, basis, functional, electron count, spin.
static json wfIdentity(const QMEngine& e, const std::vector<int>& atoms, const std::string& basis, const std::string& functional,
                       int electrons, int nalpha, int nbeta, bool cartesian_d, int nbf)
{
    (void)e;
    return { { "elements", atoms }, { "basis", basis }, { "functional", functional }, { "electrons", electrons },
             { "n_alpha", nalpha }, { "n_beta", nbeta }, { "cartesian_d", cartesian_d }, { "nbf", nbf } };
}

void QMEngine::wfWrite(int iterations, bool converged, const Matrix* P, const Matrix* Pa, const Matrix* Pb,
                       bool with_energy) const
{
    if (m_wf_save.empty()) return;
    const bool open = Pa && Pb;
    json doc;
    doc["method"] = "qm";
    json geom = json::array();
    for (int a = 0; a < m_atomcount; ++a) geom.push_back({ m_geometry(a, 0), m_geometry(a, 1), m_geometry(a, 2) });
    doc["molecule"] = { { "elements", m_atoms }, { "geometry_angstrom", geom }, { "charge", m_charge },
                        { "electrons", m_num_electrons }, { "n_alpha", m_nalpha }, { "n_beta", m_nbeta } };
    const std::string functional = isKohnSham() ? m_xc.name : std::string("hf");
    doc["identity"] = wfIdentity(*this, m_atoms, m_basis_name, functional, m_num_electrons, m_nalpha, m_nbeta, m_cartesian_d, m_nbf);
    doc["settings"] = { { "functional", functional }, { "functional_label", isKohnSham() ? m_xc.label() : std::string("hf") },
                        { "basis", m_basis_name }, { "spherical_d", !m_cartesian_d }, { "open_shell", m_open_shell },
                        { "ecp", m_ecp_name } };
    doc["converged"] = converged;
    doc["scf_iterations"] = iterations;

    // The SCF variable: the density (spin-summed for a closed shell; alpha and beta for an open shell) that the next
    // iteration starts from. A converged file holds the converged density.
    json scf = { { "nbf", m_nbf } };
    if (open) {
        scf["density_alpha"] = columns(*Pa);
        scf["density_beta"] = columns(*Pb);
    } else if (P) {
        scf["density"] = columns(*P);
    }
    doc["scf"] = scf;

    if (with_energy && converged)
        doc["energy"] = { { "scf_total_eh", m_total_energy }, { "electronic_eh", m_e_elec },
                          { "nuclear_repulsion_eh", calculateCoreRepulsionEnergy() }, { "kinetic_eh", m_et },
                          { "nuclear_attraction_eh", m_ev }, { "coulomb_eh", m_ej }, { "exchange_eh", m_ex },
                          { "xc_eh", isKohnSham() ? m_exc : 0.0 } };

    if (converged && m_wf_orbitals && m_mo.rows() == m_nbf && m_energies.size() == m_mo.cols()) {
        // Cartesian primitives as the engine holds them, and the cartesian -> spherical transform of the d, f, g shells
        // (rows: cartesian functions, columns: the nbf basis functions the density and the orbitals refer to).
        json fn = json::array();
        for (const auto& o : m_gto_basis)
            fn.push_back({ { "atom", o.atom }, { "type", static_cast<int>(o.type) }, { "exponents", o.exponents },
                           { "coefficients", o.coefficients } });
        json basis = { { "spherical", !m_cartesian_d }, { "cartesian_functions", fn },
                       { "type_codes", "0 s; 1-3 px,py,pz; 4-9 xx,yy,zz,xy,xz,yz; 10-19 f lexicographic; 20-34 g lexicographic" } };
        if (m_Q.size() != 0) {
            json tr = json::array();
            for (int i = 0; i < m_Q.rows(); ++i)
                for (int j = 0; j < m_Q.cols(); ++j)
                    if (m_Q(i, j) != 0.0) tr.push_back({ i, j, m_Q(i, j) });
            basis["cartesian_to_spherical"] = { { "rows", m_Q.rows() }, { "cols", m_Q.cols() }, { "nonzero", tr } };
        }
        doc["basis_set"] = basis;
        auto occ = [&](int n, int total) { Eigen::VectorXd f = Eigen::VectorXd::Zero(total); f.head(n).setConstant(1.0); return f; };
        if (open) {
            doc["orbitals"] = { { "restricted", false },
                                { "alpha", { { "energies_eh", toStd(m_energies) }, { "occupations", toStd(occ(m_nalpha, m_energies.size())) },
                                             { "coefficients", columns(m_mo) } } },
                                { "beta", { { "energies_eh", toStd(m_energies_b) }, { "occupations", toStd(occ(m_nbeta, m_energies_b.size())) },
                                            { "coefficients", columns(m_mo_b) } } } };
        } else {
            Eigen::VectorXd f = occ(m_num_electrons / 2, m_energies.size()) * 2.0;
            doc["orbitals"] = { { "restricted", true }, { "energies_eh", toStd(m_energies) }, { "occupations", toStd(f) },
                                { "coefficients", columns(m_mo) } };
        }
    }

    const std::string path = wfSavePath(m_wf_save);
    std::string error;
    if (!curcuma::wfio::write(path, std::move(doc), error)) {
        CurcumaLogger::warn("Wavefunction file not written: " + error);
        return;
    }
    if (CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::info_fmt("Wavefunction file written: {} (iteration {}{})", path, iterations, converged ? ", converged" : "");
}

bool QMEngine::wfLoadRestart()
{
    m_wf_P = Matrix();
    m_wf_Pa = Matrix();
    m_wf_Pb = Matrix();
    m_wf_split = false;
    m_wf_load_failed = false;
    if (m_wf_restart.empty() || m_wf_restart_used) return true;
    m_wf_restart_used = true;

    json doc;
    std::string error;
    if (!curcuma::wfio::read(m_wf_restart, doc, error)) {
        CurcumaLogger::error("wf_restart: " + error);
        m_wf_load_failed = true;
        return false;
    }
    try {
        const std::string functional = isKohnSham() ? m_xc.name : std::string("hf");
        const json& id = doc.at("identity");
        auto refuse = [&](const std::string& why) {
            CurcumaLogger::error("wf_restart: " + m_wf_restart + " " + why);
            m_wf_load_failed = true;
            return false;
        };
        if (doc.at("method") != "qm") return refuse("belongs to another kind of method (not native QM)");
        if (id.at("elements") != json(m_atoms)) return refuse("has another element list");
        if (id.at("nbf").get<int>() != m_nbf || id.at("basis").get<std::string>() != m_basis_name
            || id.at("cartesian_d").get<bool>() != m_cartesian_d)
            return refuse("was written with another basis set (" + id.at("basis").get<std::string>() + ", " + std::to_string(id.at("nbf").get<int>()) + " functions)");
        if (id.at("electrons").get<int>() != m_num_electrons) return refuse("has another electron count");
        if (id.at("functional").get<std::string>() != functional)
            CurcumaLogger::warn("wf_restart: the file was written with " + id.at("functional").get<std::string>() + ", this run is " + functional
                                + "; its density is used as the start");
        const json& scf = doc.at("scf");
        const int n = m_nbf;
        Matrix P, Pa, Pb;
        bool split = false;
        if (scf.contains("density_alpha")) {
            Pa = fromColumns(scf.at("density_alpha"), n, n);
            Pb = fromColumns(scf.at("density_beta"), n, n);
            P = Pa + Pb;
            split = id.at("n_alpha").get<int>() == m_nalpha && id.at("n_beta").get<int>() == m_nbeta;
        } else {
            P = fromColumns(scf.at("density"), n, n);
        }
        // Same geometry: the density is used as it is. Another geometry (another overlap matrix): it is projected on the
        // idempotent density of the new overlap, as the warm start of an optimisation step does (projectIdempotent).
        bool same_geometry = true;
        const json& g = doc.at("molecule").at("geometry_angstrom");
        for (int a = 0; a < m_atomcount && same_geometry; ++a)
            for (int k = 0; k < 3; ++k)
                if (std::fabs(g[a][k].get<double>() - m_geometry(a, k)) > 1e-8) same_geometry = false;
        if (!same_geometry) {
            Eigen::MatrixXd Co;
            double l1 = 0.0, l2 = 0.0;
            auto project = [&](const Matrix& M, int nocc, double factor) -> Matrix {   // factor 2: closed shell P, 1: spin density
                if (nocc <= 0) return Matrix::Zero(n, n);
                const Matrix Pi = projectIdempotent(M * (2.0 / factor), nocc, Co, l1, l2);
                return Pi.size() ? Matrix(Pi * (factor / 2.0)) : Matrix();
            };
            Matrix Pn;
            if (split) {
                Matrix Pan = project(Pa, m_nalpha, 1.0), Pbn = project(Pb, m_nbeta, 1.0);
                if (Pan.size() && Pbn.size()) { Pa = Pan; Pb = Pbn; P = Pa + Pb; Pn = P; }
            } else if (m_num_electrons % 2 == 0) {
                Pn = project(P, m_num_electrons / 2, 2.0);
                if (Pn.size()) P = Pn;
            }
            if (!Pn.size()) {   // odd electron count without spin densities: only the electron count is restored
                const double t = P.cwiseProduct(m_S).sum();
                if (t > 0.0) P *= m_num_electrons / t;
            }
        }
        // a density that does not hold the electrons of this calculation is not a start
        const double tr = P.cwiseProduct(m_S).sum();
        if (std::fabs(tr - m_num_electrons) > 0.05)
            return refuse(fmt::format("holds {:.3f} electrons in Tr(PS), this calculation has {}", tr, m_num_electrons));
        m_wf_P = P;
        if (split) { m_wf_Pa = Pa; m_wf_Pb = Pb; m_wf_split = true; }
        if (CurcumaLogger::get_verbosity() >= 1)
            CurcumaLogger::result(fmt::format("SCF initial guess: density of {} ({} SCF, {} iterations{})", m_wf_restart,
                                              doc.value("converged", false) ? "converged" : "unfinished", doc.value("scf_iterations", 0),
                                              same_geometry ? "" : "; another geometry, the density is projected on the new overlap"));
    } catch (const std::exception& e) {
        CurcumaLogger::error("wf_restart: " + m_wf_restart + ": " + e.what());
        m_wf_load_failed = true;
        return false;
    }
    return true;
}
