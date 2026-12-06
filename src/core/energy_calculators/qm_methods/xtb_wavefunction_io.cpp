/*
 * <Native GFN1/GFN2: wavefunction and SCF state file>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0.
 *
 * Claude Generated. See docs/WAVEFUNCTION_IO.md.
 */

#include "xtb_native.h"

#include "src/core/curcuma_logger.h"
#include "src/core/wavefunction_file.h"
#include "src/tools/bmt_utils.h"

#include <filesystem>

namespace curcuma::xtb {

using json = nlohmann::json;

namespace {

std::vector<double> toStd(const Eigen::VectorXd& v) { return { v.data(), v.data() + v.size() }; }

Eigen::VectorXd toEigen(const json& j)
{
    const auto v = j.get<std::vector<double>>();
    return Eigen::Map<const Eigen::VectorXd>(v.data(), static_cast<Eigen::Index>(v.size()));
}

// One array per column: atoms for the multipoles, orbitals for the coefficients.
template <typename M>
json columns(const M& m)
{
    json out = json::array();
    for (Eigen::Index c = 0; c < m.cols(); ++c) out.push_back(toStd(m.col(c)));
    return out;
}

Eigen::MatrixXd fromColumns(const json& j, int rows, int cols)
{
    if (static_cast<int>(j.size()) != cols) throw std::runtime_error("wrong number of columns");
    Eigen::MatrixXd m(rows, cols);
    for (int c = 0; c < cols; ++c) {
        const Eigen::VectorXd v = toEigen(j[c]);
        if (v.size() != rows) throw std::runtime_error("wrong column length");
        m.col(c) = v;
    }
    return m;
}

// A relative output name lands in the BMT directory; the restart input is read as given.
std::string savePath(const std::string& name)
{
    return std::filesystem::path(name).is_absolute() ? name : BMTUtils::processOutputPath(name);
}

} // namespace

json XTB::wavefunctionHeader() const
{
    json doc;
    doc["method"] = m_method == MethodType::GFN1 ? "gfn1" : "gfn2";

    json geom = json::array();
    for (int a = 0; a < m_atomcount; ++a)
        geom.push_back({ m_geometry(a, 0), m_geometry(a, 1), m_geometry(a, 2) });
    doc["molecule"] = { { "elements", m_basis.z }, { "geometry_angstrom", geom },
                        { "electrons", m_wfn.nocc }, { "unpaired_electrons", nUhf() } };
    if (m_pbc) doc["molecule"]["cell_bohr"] = { m_cell_bohr.L[0], m_cell_bohr.L[1], m_cell_bohr.L[2] };

    doc["settings"] = { { "electronic_temperature", m_electronic_temp }, { "solvent", m_solvent },
                        { "solvent_model", m_solvent_model }, { "solvent_epsilon", m_solvent_epsilon },
                        { "spin_polarization", spinPolActive() }, { "scf_mode", scfModeName(m_scf_mode) } };
    doc["shells"] = { { "atom", m_basis.sh2at }, { "l", m_basis.ang_sh } };
    return doc;
}

bool XTB::writeWavefunction(int iterations, bool converged, const WfLoopState* loop,
                            const BroydenMixer::State* mixer, bool with_energy) const
{
    json doc = wavefunctionHeader();
    doc["converged"] = converged;
    doc["scf_iterations"] = iterations;

    // Final energy (Eh), known only after the post-SCF terms. "electronic" contains spin_polarization and entropy.
    if (with_energy)
        doc["energy"] = { { "total_eh", m_E_total }, { "electronic_eh", m_E_electronic },
                          { "repulsion_eh", m_E_repulsion }, { "dispersion_eh", m_E_dispersion },
                          { "halogen_bond_eh", m_E_halogen_bond }, { "coulomb_shell_eh", m_E_coulomb_shell },
                          { "third_order_eh", m_E_third_order }, { "multipole_eh", m_E_multipole },
                          { "spin_polarization_eh", m_E_spin }, { "entropy_eh", m_E_entropy } };

    json scc;
    scc["shell_charges"] = toStd(m_wfn.q_sh);
    scc["atomic_charges"] = toStd(m_wfn.q_at);
    if (m_method == MethodType::GFN2 && m_wfn.dp_at.cols() == m_atomcount) {
        scc["atomic_dipoles"] = columns(m_wfn.dp_at);
        scc["atomic_quadrupoles"] = columns(m_wfn.qp_at);
    }
    if (spinPolActive()) scc["shell_magnetisation"] = toStd(m_wfn.m_sh);
    doc["scc"] = scc;

    if (loop)
        doc["loop"] = { { "energy_old", loop->e_old }, { "dq_prev", loop->dq_prev },
                        { "dq_best_fp32", loop->dq_best_fp32 }, { "dq_fp32_last", loop->dq_fp32_last },
                        { "fp32_stall", loop->fp32_stall }, { "fp32_exhausted", loop->fp32_exhausted },
                        { "xtb_lastdiag", loop->xtb_lastdiag }, { "xtb_converged_once", loop->xtb_converged_once } };
    if (loop && loop->resident_q_at.size() == m_atomcount)
        doc["loop"]["resident_atomic_charges"] = toStd(loop->resident_q_at);
    if (mixer) {
        json dF = json::array(), u = json::array();
        for (const auto& v : mixer->dF) dF.push_back(toStd(v));
        for (const auto& v : mixer->u) u.push_back(toStd(v));
        // Packing of the mixed vector: q_sh, then (GFN2) dipoles and quadrupoles component-major, then m_sh.
        doc["mixer"] = { { "type", "broyden" }, { "iter", mixer->iter }, { "x_last", toStd(mixer->vin_last) },
                         { "f_last", toStd(mixer->F_last) }, { "df", dF }, { "u", u }, { "w", mixer->w } };
    }

    // Orbitals only for a converged restricted SCF (the beta orbitals of a spin-polarised SCF are not kept).
    if (converged && m_wf_orbitals && !spinPolActive() && m_wfn.C.rows() == m_basis.nao
        && m_wfn.eps.size() == m_wfn.C.cols()) {
        json shells = json::array();
        for (int s = 0; s < m_basis.nsh; ++s)
            shells.push_back({ { "atom", m_basis.sh2at[s] }, { "l", m_basis.ang_sh[s] },
                               { "principal_n", m_basis.cgto[s].principal_n },
                               { "slater_exponent", m_basis.cgto[s].slater_exp },
                               { "exponents", m_basis.cgto[s].alpha }, { "coefficients", m_basis.cgto[s].coeff } });
        doc["basis"] = { { "spherical", true }, { "ao_order", "s; p: y,z,x; d: m=-2,-1,0,+1,+2" }, { "shells", shells } };
        doc["orbitals"] = { { "restricted", true }, { "energies_eh", toStd(m_wfn.eps) },
                            { "occupations", toStd(m_wfn.focc) }, { "coefficients", columns(m_wfn.C) } };
    }

    const std::string path = savePath(m_wf_save);
    std::string error;
    if (!curcuma::wfio::write(path, std::move(doc), error)) {
        CurcumaLogger::warn("Wavefunction file not written: " + error);
        return false;
    }
    if (CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::info_fmt("Wavefunction file written: {} (iteration {}{})", path, iterations,
                                converged ? ", converged" : "");
    return true;
}

bool XTB::readWavefunction(bool& exact, WfLoopState& loop, BroydenMixer::State& mixer)
{
    exact = false;
    json doc;
    std::string error;
    if (!curcuma::wfio::read(m_wf_restart, doc, error)) { setHardError("wf_restart: " + error); return false; }
    try {
        const json head = wavefunctionHeader();
        if (doc.at("method") != head["method"] || doc.at("molecule").at("elements") != head["molecule"]["elements"]
            || doc.at("shells") != head["shells"]) {
            setHardError("wf_restart: " + m_wf_restart + " belongs to another method, element list or basis");
            return false;
        }
        const int nsh = m_basis.nsh, nat = m_atomcount;
        const json& scc = doc.at("scc");
        const Eigen::VectorXd q_sh = toEigen(scc.at("shell_charges"));
        if (q_sh.size() != nsh) throw std::runtime_error("wrong number of shell charges");
        m_wfn.q_sh = q_sh;
        m_wfn.q_at = Vector::Zero(nat);
        for (int s = 0; s < nsh; ++s) m_wfn.q_at(m_basis.sh2at[s]) += q_sh(s);
        if (m_method == MethodType::GFN2) {
            m_wfn.dp_at = fromColumns(scc.at("atomic_dipoles"), 3, nat);
            m_wfn.qp_at = fromColumns(scc.at("atomic_quadrupoles"), 6, nat);
        }
        if (spinPolActive() && scc.contains("shell_magnetisation")) {
            const Eigen::VectorXd m = toEigen(scc["shell_magnetisation"]);
            if (m.size() != nsh) throw std::runtime_error("wrong shell_magnetisation length");
            m_wfn.m_sh = m;
        }

        // Exact resume only for the same problem; the file stores doubles that round-trip, so compare exactly.
        const bool same = doc.at("molecule") == head["molecule"] && doc.at("settings") == head["settings"];
        if (same && !doc.at("converged").get<bool>() && m_scf_mode == ScfMode::Broyden
            && doc.contains("mixer") && doc.contains("loop")) {
            const json& l = doc["loop"];
            loop.e_old = l.at("energy_old"); loop.dq_prev = l.at("dq_prev");
            loop.dq_best_fp32 = l.at("dq_best_fp32"); loop.dq_fp32_last = l.at("dq_fp32_last");
            loop.fp32_stall = l.at("fp32_stall"); loop.fp32_exhausted = l.at("fp32_exhausted");
            loop.xtb_lastdiag = l.at("xtb_lastdiag"); loop.xtb_converged_once = l.at("xtb_converged_once");
            if (l.contains("resident_atomic_charges")) {
                loop.resident_q_at = toEigen(l["resident_atomic_charges"]);
                if (loop.resident_q_at.size() != nat) throw std::runtime_error("wrong resident_atomic_charges length");
            }
            const json& m = doc["mixer"];
            mixer.iter = m.at("iter");
            mixer.vin_last = toEigen(m.at("x_last"));
            mixer.F_last = toEigen(m.at("f_last"));
            for (const auto& v : m.at("df")) mixer.dF.push_back(toEigen(v));
            for (const auto& v : m.at("u")) mixer.u.push_back(toEigen(v));
            mixer.w = m.at("w").get<std::vector<double>>();
            const Eigen::Index len = mixer.vin_last.size();
            bool ok = mixer.F_last.size() == len && mixer.u.size() == mixer.dF.size() && mixer.w.size() == mixer.dF.size();
            for (size_t k = 0; ok && k < mixer.dF.size(); ++k) ok = mixer.dF[k].size() == len && mixer.u[k].size() == len;
            if (!ok) throw std::runtime_error("inconsistent mixer history");
            m_wf_iter_offset = doc.at("scf_iterations");
            exact = true;
        }
    } catch (const std::exception& e) {
        setHardError("wf_restart: " + m_wf_restart + ": " + e.what());
        return false;
    }
    return true;
}

} // namespace curcuma::xtb
