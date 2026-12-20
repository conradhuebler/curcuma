/*
 * <Subtractive QM/MM hybrid: native GFN1/GFN2 region inside a GFN-FF system>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0.
 *
 * Claude Generated (Dec 2026). Scientific background: subtractive QM/MM with mechanical embedding (ONIOM2 scheme,
 * E = E_low(all) + E_high(region) - E_low(region)); the literature reference is not yet added (unchecked, see docs/HYBRID_QM_FF.md).
 */

#include "hybrid_method.h"

#include "method_factory.h"
#include "qm_methods/native_xtb_method.h"
#include "src/core/curcuma_logger.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <set>
#include <sstream>

using curcuma::xtb::MethodType;

HybridMethod::HybridMethod(MethodType method, const json& config)
    : m_method(method)
    , m_config(config)
{
}

std::string HybridMethod::getMethodName() const
{
    return m_method == MethodType::GFN1 ? "gfn1-in-gfnff" : "gfn2-in-gfnff";
}

std::string HybridMethod::scopedString(const char* key, const std::string& fallback) const
{
    if (m_config.contains("xtb") && m_config["xtb"].is_object() && m_config["xtb"].contains(key))
        return m_config["xtb"][key].get<std::string>();
    return m_config.value(key, fallback);
}

int HybridMethod::scopedInt(const char* key, int fallback) const
{
    if (m_config.contains("xtb") && m_config["xtb"].is_object() && m_config["xtb"].contains(key))
        return m_config["xtb"][key].get<int>();
    return m_config.value(key, fallback);
}

bool HybridMethod::fail(const std::string& message)
{
    m_has_error = true;
    m_error_message = message;
    CurcumaLogger::error(getMethodName() + ": " + message);
    return false;
}

/// "1-80,95" (1-based, inclusive ranges) -> sorted 0-based atom indices
bool HybridMethod::parseRegion(const std::string& spec, int natoms)
{
    std::set<int> s;
    std::istringstream in(spec);
    std::string tok;
    while (std::getline(in, tok, ',')) {
        if (tok.empty())
            continue;
        try {
            const auto dash = tok.find('-');
            const int a = std::stoi(tok.substr(0, dash));
            const int b = (dash == std::string::npos) ? a : std::stoi(tok.substr(dash + 1));
            if (a < 1 || b < a || b > natoms)
                return false;
            for (int i = a; i <= b; ++i)
                s.insert(i - 1);
        } catch (const std::exception&) {
            return false;
        }
    }
    m_qm.assign(s.begin(), s.end());
    return !m_qm.empty() && static_cast<int>(m_qm.size()) < natoms;
}

Matrix HybridMethod::regionGeometry() const
{
    Matrix g(static_cast<int>(m_qm.size()), 3);
    for (size_t k = 0; k < m_qm.size(); ++k)
        g.row(static_cast<int>(k)) = m_geometry.row(m_qm[k]);
    return g;
}

bool HybridMethod::setMolecule(const Mol& mol)
{
    clearError();
    m_ff_all.reset();
    m_ff_qm.reset();
    m_xtb_qm.reset();
    m_ff_env.reset();
    m_ff_env0.reset();
    m_embed = false;
    if (mol.m_has_pbc)
        return fail("a unit cell is not supported");
    if (std::abs(mol.m_spin) > 1e-12)
        return fail("closed shell only (spin 0)");
    const std::string spec = scopedString("hybrid_qm_atoms", "");
    if (spec.empty())
        return fail("set -xtb.hybrid_qm_atoms (1-based atom list of the xTB region, e.g. 1-80)");
    if (!parseRegion(spec, mol.m_number_atoms))
        return fail("hybrid_qm_atoms '" + spec + "' is not a valid list inside the molecule (the rest must not be empty)");
    m_geometry = mol.m_geometry;

    Mol sub;
    sub.m_number_atoms = static_cast<int>(m_qm.size());
    sub.m_charge = scopedInt("hybrid_qm_charge", 0);
    sub.m_spin = 0.0;
    sub.m_geometry = regionGeometry();
    sub.m_atoms.resize(m_qm.size());
    for (size_t k = 0; k < m_qm.size(); ++k)
        sub.m_atoms[k] = mol.m_atoms[m_qm[k]];

    json ffcfg = m_config;
    ffcfg["gfnff"]["cache_topology"] = false;   // three GFN-FF topologies of different atom sets must not share a cache file
    json xcfg = m_config;
    xcfg["xtb"]["fragment_mode"] = "none";

    const std::string emb = scopedString("hybrid_embedding", "mechanical");
    if (emb != "mechanical" && emb != "electrostatic")
        return fail("hybrid_embedding must be mechanical or electrostatic, got '" + emb + "'");
    m_embed = (emb == "electrostatic");
    json ffcfg_nc = ffcfg;                       // GFN-FF without its Coulomb term (electrostatic embedding)
    ffcfg_nc["gfnff"]["coulomb"] = false;

    m_ff_all = MethodFactory::create("gfnff", m_embed ? ffcfg_nc : ffcfg);
    m_ff_qm = MethodFactory::create("gfnff", m_embed ? ffcfg_nc : ffcfg);
    m_xtb_qm = std::make_unique<NativeXtbMethod>(m_method, xcfg);
    if (!m_ff_all || !m_ff_qm || !m_xtb_qm)
        return fail("a sub-method could not be created");
    std::vector<ComputationalMethod*> kids = { m_ff_all.get(), m_ff_qm.get(), m_xtb_qm.get() };
    if (m_embed) {
        m_env.clear();
        std::set<int> inqm(m_qm.begin(), m_qm.end());
        for (int i = 0; i < mol.m_number_atoms; ++i)
            if (!inqm.count(i)) m_env.push_back(i);
        Mol rest;
        rest.m_number_atoms = static_cast<int>(m_env.size());
        rest.m_charge = static_cast<int>(mol.m_charge) - sub.m_charge;
        rest.m_spin = 0.0;
        rest.m_geometry = Matrix(static_cast<int>(m_env.size()), 3);
        rest.m_atoms.resize(m_env.size());
        for (size_t k = 0; k < m_env.size(); ++k) {
            rest.m_geometry.row(static_cast<int>(k)) = mol.m_geometry.row(m_env[k]);
            rest.m_atoms[k] = mol.m_atoms[m_env[k]];
        }
        m_ff_env = MethodFactory::create("gfnff", ffcfg);
        m_ff_env0 = MethodFactory::create("gfnff", ffcfg_nc);
        if (!m_ff_env || !m_ff_env0)
            return fail("a sub-method could not be created");
        kids.push_back(m_ff_env.get()); kids.push_back(m_ff_env0.get());
        for (ComputationalMethod* m : { m_ff_env.get(), m_ff_env0.get() }) {
            m->setThreadCount(m_threads); m->setWarmStart(m_warm); m->setIterativeMode(m_iterative);
        }
        if (!m_ff_env->setMolecule(rest))
            return fail("GFN-FF refused the rest of the system: " + m_ff_env->getErrorMessage());
        if (!m_ff_env0->setMolecule(rest))
            return fail("GFN-FF (no Coulomb) refused the rest of the system: " + m_ff_env0->getErrorMessage());
        m_ff_env->calculateEnergy(false);          // frozen point charges: EEQ charges of the rest alone at this geometry
        m_qenv = m_ff_env->getCharges();
        const std::string qf = scopedString("hybrid_env_charges", "");   // fixed charges from a file (one per atom of the rest)
        if (!qf.empty()) {
            std::ifstream in(qf);
            std::vector<double> v;
            double x;
            while (in >> x) v.push_back(x);
            if (v.size() != m_env.size())
                return fail("hybrid_env_charges '" + qf + "' holds " + std::to_string(v.size()) + " charges, the rest has " + std::to_string(m_env.size()) + " atoms");
            for (size_t k = 0; k < v.size(); ++k) m_qenv(static_cast<int>(k)) = v[k];
        }
        if (m_qenv.size() != static_cast<int>(m_env.size()))
            return fail("GFN-FF returned no charges for the rest of the system");
    }
    for (ComputationalMethod* m : kids) {
        m->setThreadCount(m_threads);
        m->setWarmStart(m_warm);
        m->setIterativeMode(m_iterative);
    }
    if (!m_ff_all->setMolecule(mol))
        return fail("GFN-FF refused the whole system: " + m_ff_all->getErrorMessage());
    if (!m_ff_qm->setMolecule(sub))
        return fail("GFN-FF refused the xTB region: " + m_ff_qm->getErrorMessage());
    if (!m_xtb_qm->setMolecule(sub))
        return fail("xTB refused the region: " + m_xtb_qm->getErrorMessage());
    return true;
}

bool HybridMethod::updateGeometry(const Matrix& geometry)
{
    if (!m_ff_all)
        return fail("no molecule set");
    m_geometry = geometry;
    const Matrix g = regionGeometry();
    bool ok = m_ff_all->updateGeometry(geometry) && m_ff_qm->updateGeometry(g) && m_xtb_qm->updateGeometry(g);
    if (m_embed) {
        Matrix ge(static_cast<int>(m_env.size()), 3);
        for (size_t k = 0; k < m_env.size(); ++k) ge.row(static_cast<int>(k)) = geometry.row(m_env[k]);
        ok = ok && m_ff_env->updateGeometry(ge) && m_ff_env0->updateGeometry(ge);
    }
    return ok;
}

double HybridMethod::calculateEnergy(bool gradient)
{
    if (!m_ff_all)
        return 0.0;
    clearError();
    Matrix renv;
    if (m_embed) {
        // point charges of the rest into the xTB Hamiltonian (positions in Angstrom, charges frozen at set-up)
        renv = Matrix(static_cast<int>(m_env.size()), 3);
        for (size_t k = 0; k < m_env.size(); ++k) renv.row(static_cast<int>(k)) = m_geometry.row(m_env[k]);
        auto* xtb = m_xtb_qm->xtbInstance();
        if (!xtb || !xtb->setExternalPointCharges(renv, m_qenv)) {
            fail("electrostatic embedding: " + std::string(xtb ? xtb->errorMessage() : "no xTB instance"));
            return 0.0;
        }
    }
    m_e_ff_all = m_ff_all->calculateEnergy(gradient);
    m_e_ff_qm = m_ff_qm->calculateEnergy(gradient);
    m_e_xtb_qm = m_xtb_qm->calculateEnergy(gradient);
    if (m_embed) {
        m_e_env = m_ff_env->calculateEnergy(gradient);
        m_e_env0 = m_ff_env0->calculateEnergy(gradient);
    }
    std::vector<ComputationalMethod*> kids = { m_ff_all.get(), m_ff_qm.get(), m_xtb_qm.get() };
    if (m_embed) { kids.push_back(m_ff_env.get()); kids.push_back(m_ff_env0.get()); }
    for (ComputationalMethod* m : kids)
        if (m->hasError()) {
            fail("a sub-calculation failed: " + m->getErrorMessage());
            return 0.0;
        }
    m_energy = m_e_ff_all + m_e_xtb_qm - m_e_ff_qm;
    if (m_embed) m_energy += m_e_env - m_e_env0;
    m_charges = m_ff_all->getCharges();
    const Vector qx = m_xtb_qm->getCharges();
    for (size_t k = 0; k < m_qm.size() && static_cast<int>(k) < qx.size() && m_qm[k] < m_charges.size(); ++k)
        m_charges(m_qm[k]) = qx(static_cast<int>(k));
    if (gradient) {
        m_gradient = m_ff_all->getGradient();
        const Matrix gx = m_xtb_qm->getGradient();
        const Matrix gf = m_ff_qm->getGradient();
        for (size_t k = 0; k < m_qm.size(); ++k)
            m_gradient.row(m_qm[k]) += gx.row(static_cast<int>(k)) - gf.row(static_cast<int>(k));
        if (m_embed) {
            const Matrix ge = m_ff_env->getGradient() - m_ff_env0->getGradient();
            const Matrix gc = m_xtb_qm->xtbInstance()->externalChargeGradient();   // force of the region on the point charges
            for (size_t k = 0; k < m_env.size(); ++k) {
                m_gradient.row(m_env[k]) += ge.row(static_cast<int>(k));
                if (gc.rows() == static_cast<int>(m_env.size()))
                    m_gradient.row(m_env[k]) += gc.row(static_cast<int>(k));
            }
        }
    }
    return m_energy;
}

json HybridMethod::getEnergyDecomposition() const
{
    return json{ { "ff_all", m_e_ff_all }, { "xtb_region", m_e_xtb_qm }, { "ff_region", m_e_ff_qm }, { "total", m_energy },
                 { "embedding", m_embed ? "electrostatic" : "mechanical" }, { "ff_rest", m_e_env }, { "ff_rest_no_coulomb", m_e_env0 },
                 { "region_atoms", static_cast<int>(m_qm.size()) } };
}

void HybridMethod::setThreadCount(int threads)
{
    m_threads = std::max(1, threads);
    for (ComputationalMethod* m : { m_ff_all.get(), m_ff_qm.get(), m_xtb_qm.get(), m_ff_env.get(), m_ff_env0.get() })
        if (m) m->setThreadCount(m_threads);
}

void HybridMethod::setWarmStart(bool on)
{
    m_warm = on;
    for (ComputationalMethod* m : { m_ff_all.get(), m_ff_qm.get(), m_xtb_qm.get(), m_ff_env.get(), m_ff_env0.get() })
        if (m) m->setWarmStart(on);
}

void HybridMethod::resetWarmStart()
{
    for (ComputationalMethod* m : { m_ff_all.get(), m_ff_qm.get(), m_xtb_qm.get(), m_ff_env.get(), m_ff_env0.get() })
        if (m) m->resetWarmStart();
}

void HybridMethod::setIterativeMode(bool on)
{
    m_iterative = on;
    for (ComputationalMethod* m : { m_ff_all.get(), m_ff_qm.get(), m_xtb_qm.get(), m_ff_env.get(), m_ff_env0.get() })
        if (m) m->setIterativeMode(on);
}
