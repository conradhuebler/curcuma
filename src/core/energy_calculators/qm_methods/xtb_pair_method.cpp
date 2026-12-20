/*
 * <Pair decomposition of native GFN1/GFN2 (many-body expansion cut after pairs)>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0.
 *
 * Claude Generated (Dec 2026). Scientific background: truncated many-body expansion of the energy of a molecular
 * assembly (two-body level); the literature reference is not yet added (unchecked, see docs/XTB_PAIRS.md).
 */

#include "xtb_pair_method.h"

#include "native_xtb_method.h"
#include "src/core/curcuma_logger.h"

#include <algorithm>
#include <cmath>
#include <sstream>

#ifdef _OPENMP
#include <omp.h>
#endif

using curcuma::xtb::MethodType;

PairXtbMethod::PairXtbMethod(MethodType method, const json& config)
    : m_method(method)
    , m_config(config)
{
    m_pair_cutoff = scopedDouble("pair_cutoff", 12.0);
    m_pair_switch = scopedDouble("pair_switch", 2.0);
}

std::string PairXtbMethod::getMethodName() const
{
    return m_method == MethodType::GFN1 ? "gfn1-pairs" : "gfn2-pairs";
}

double PairXtbMethod::scopedDouble(const char* key, double fallback) const
{
    if (m_config.contains("xtb") && m_config["xtb"].is_object() && m_config["xtb"].contains(key))
        return m_config["xtb"][key].get<double>();
    return m_config.value(key, fallback);
}

std::string PairXtbMethod::scopedString(const char* key, const std::string& fallback) const
{
    if (m_config.contains("xtb") && m_config["xtb"].is_object() && m_config["xtb"].contains(key))
        return m_config["xtb"][key].get<std::string>();
    return m_config.value(key, fallback);
}

bool PairXtbMethod::fail(const std::string& message)
{
    m_has_error = true;
    m_error_message = message;
    CurcumaLogger::error(getMethodName() + ": " + message);
    return false;
}

Matrix PairXtbMethod::subGeometry(const std::vector<int>& atoms) const
{
    Matrix g(static_cast<int>(atoms.size()), 3);
    for (size_t k = 0; k < atoms.size(); ++k)
        g.row(static_cast<int>(k)) = m_geometry.row(atoms[k]);
    return g;
}

bool PairXtbMethod::makeJob(Job& job, const std::vector<int>& atoms, int charge)
{
    job.atoms = atoms;
    Mol sub;
    sub.m_number_atoms = static_cast<int>(atoms.size());
    sub.m_charge = charge;
    sub.m_spin = 0.0;
    sub.m_geometry = subGeometry(atoms);
    sub.m_atoms.resize(atoms.size());
    for (size_t k = 0; k < atoms.size(); ++k)
        sub.m_atoms[k] = m_mol.m_atoms[atoms[k]];
    json child = m_config;
    child["xtb"]["fragment_mode"] = "none";   // the sub-calculations are ordinary GFN
    job.method = std::make_unique<NativeXtbMethod>(m_method, child);
    job.method->setThreadCount(1);
    job.method->setWarmStart(m_warm);
    job.method->setIterativeMode(m_iterative);
    if (!job.method->setMolecule(sub))
        return fail("a sub-calculation refused its molecule: " + job.method->getErrorMessage());
    return true;
}

bool PairXtbMethod::setMolecule(const Mol& mol)
{
    clearError();
    m_mol = mol;
    m_geometry = mol.m_geometry;
    m_mono.clear();
    m_pairs.clear();
    m_frag.clear();
    m_frag_charge.clear();
    if (mol.m_has_pbc)
        return fail("a unit cell is not supported");
    if (std::abs(mol.m_spin) > 1e-12)
        return fail("closed shell only (spin 0)");

    const std::string sizes = scopedString("fragment_sizes", "");
    const int n = mol.m_number_atoms;
    if (!sizes.empty()) {
        std::istringstream in(sizes);
        std::string tok;
        int a = 0;
        while (std::getline(in, tok, ',')) {
            const int k = std::stoi(tok);
            if (k <= 0 || a + k > n)
                return fail("fragment_sizes do not fit the atom count");
            std::vector<int> f(k);
            for (int t = 0; t < k; ++t)
                f[t] = a + t;
            a += k;
            m_frag.push_back(f);
        }
        if (a != n)
            return fail("fragment_sizes do not add up to the atom count (" + std::to_string(a) + " of " + std::to_string(n) + ")");
    } else {
        curcuma::Molecule tmp(mol);
        m_frag = tmp.GetFragments();
    }
    if (m_frag.empty())
        return fail("no fragments found");

    m_frag_charge.assign(m_frag.size(), 0);
    const std::string ch = scopedString("fragment_charges", "");
    if (!ch.empty()) {
        std::istringstream in(ch);
        std::string tok;
        size_t k = 0;
        while (std::getline(in, tok, ',') && k < m_frag_charge.size())
            m_frag_charge[k++] = std::stoi(tok);
    }
    int qsum = 0;
    for (int q : m_frag_charge)
        qsum += q;
    if (qsum != mol.m_charge)
        return fail("the fragment charges add up to " + std::to_string(qsum) + " but the molecule charge is " + std::to_string(mol.m_charge)
                    + " (set -xtb.fragment_charges)");

    m_mono.resize(m_frag.size());
    for (size_t i = 0; i < m_frag.size(); ++i)
        if (!makeJob(m_mono[i], m_frag[i], m_frag_charge[i]))
            return false;
    m_have_molecule = true;
    CurcumaLogger::info(getMethodName() + ": " + std::to_string(m_frag.size()) + " fragments, pair cutoff "
                        + std::to_string(m_pair_cutoff) + " A, switch width " + std::to_string(m_pair_switch) + " A");
    return true;
}

bool PairXtbMethod::updateGeometry(const Matrix& geometry)
{
    if (geometry.rows() != m_mol.m_number_atoms || geometry.cols() != 3)
        return fail("updateGeometry: wrong shape");
    m_geometry = geometry;
    return true;
}

namespace {
/// quintic switch: 1 for r <= cut - width, 0 for r >= cut; derivative with respect to r
void switchFunction(double r, double cut, double width, double& s, double& ds)
{
    if (r >= cut) { s = 0.0; ds = 0.0; return; }
    if (width <= 0.0 || r <= cut - width) { s = 1.0; ds = 0.0; return; }
    const double t = (cut - r) / width;
    s = t * t * t * (10.0 - 15.0 * t + 6.0 * t * t);
    ds = -30.0 * t * t * (1.0 - t) * (1.0 - t) / width;
}
} // namespace

double PairXtbMethod::calculateEnergy(bool gradient)
{
    if (!m_have_molecule) { fail("no molecule set"); return 0.0; }
    clearError();
    const int nfrag = static_cast<int>(m_frag.size());
    const int natoms = m_mol.m_number_atoms;

    // smallest atom-atom distance of every fragment pair (and which atoms)
    struct Contact { double r = 1e30; int a = -1, b = -1; };
    std::map<PairKey, Contact> contact;
    for (int i = 0; i < nfrag; ++i)
        for (int j = i + 1; j < nfrag; ++j) {
            Contact c;
            for (int a : m_frag[i])
                for (int b : m_frag[j]) {
                    const double r = (m_geometry.row(a) - m_geometry.row(b)).norm();
                    if (r < c.r) { c.r = r; c.a = a; c.b = b; }
                }
            if (c.r < m_pair_cutoff)
                contact[{ i, j }] = c;
        }
    // create the pairs that came into range, drop those far outside (memory)
    for (const auto& kv : contact)
        if (!m_pairs.count(kv.first)) {
            std::vector<int> atoms = m_frag[kv.first.i];
            atoms.insert(atoms.end(), m_frag[kv.first.j].begin(), m_frag[kv.first.j].end());
            if (!makeJob(m_pairs[kv.first], atoms, m_frag_charge[kv.first.i] + m_frag_charge[kv.first.j]))
                return 0.0;
        }
    for (auto it = m_pairs.begin(); it != m_pairs.end();) {
        const auto c = contact.find(it->first);
        if (c == contact.end()) {
            double r = 1e30;
            for (int a : m_frag[it->first.i]) for (int b : m_frag[it->first.j]) r = std::min(r, (m_geometry.row(a) - m_geometry.row(b)).norm());
            if (r > m_pair_cutoff + 1.0) { it = m_pairs.erase(it); continue; }
        }
        ++it;
    }

    std::vector<Job*> jobs;
    for (auto& m : m_mono) jobs.push_back(&m);
    for (auto& kv : contact) jobs.push_back(&m_pairs[kv.first]);
    // largest jobs first; every job gets threads in proportion to its N^3 cost (the biggest pair would otherwise
    // be the serial critical path of every step)
    std::sort(jobs.begin(), jobs.end(), [](const Job* a, const Job* b) { return a->atoms.size() > b->atoms.size(); });
    const int njob = static_cast<int>(jobs.size());
    double wsum = 0.0;
    for (Job* j : jobs) wsum += std::pow(static_cast<double>(j->atoms.size()), 3);
    for (Job* j : jobs) {
        const double w = std::pow(static_cast<double>(j->atoms.size()), 3);
        j->method->setThreadCount(std::max(1, static_cast<int>(std::lround(m_threads * w / wsum))));
        j->method->updateGeometry(subGeometry(j->atoms));
    }
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(std::max(1, std::min(njob, m_threads)))
#endif
    // outer parallelism is capped at -threads; the thread budget of the large jobs comes on top of it (at most about 2x)
    for (int k = 0; k < njob; ++k) {
        Job& j = *jobs[k];
        j.energy = j.method->calculateEnergy(gradient);
        j.ok = !j.method->hasError();
        if (gradient) j.gradient = j.method->getGradient();
        j.charges = j.method->getCharges();
    }
    for (Job* j : jobs)
        if (!j->ok) { fail("a sub-calculation failed: " + j->method->getErrorMessage()); return 0.0; }

    m_e_mono = 0.0;
    m_e_pairs = 0.0;
    m_pairs_active = 0;
    m_charges = Vector::Zero(natoms);
    if (gradient) m_gradient = Matrix::Zero(natoms, 3);
    for (int i = 0; i < nfrag; ++i) {
        const Job& m = m_mono[i];
        m_e_mono += m.energy;
        for (size_t k = 0; k < m.atoms.size(); ++k) {
            if (m.charges.size() > static_cast<int>(k)) m_charges(m.atoms[k]) += m.charges(static_cast<int>(k));
            if (gradient) m_gradient.row(m.atoms[k]) += m.gradient.row(static_cast<int>(k));
        }
    }
    for (const auto& kv : contact) {
        const int i = kv.first.i, j = kv.first.j;
        double s, ds;
        switchFunction(kv.second.r, m_pair_cutoff, m_pair_switch, s, ds);
        if (s == 0.0 && ds == 0.0) continue;
        ++m_pairs_active;
        const Job& p = m_pairs.at(kv.first);
        const Job& mi = m_mono[i];
        const Job& mj = m_mono[j];
        const double ecorr = p.energy - mi.energy - mj.energy;
        m_e_pairs += s * ecorr;
        const int ni = static_cast<int>(m_frag[i].size());
        for (size_t k = 0; k < p.atoms.size(); ++k) {
            const int at = p.atoms[k];
            const Job& own = (static_cast<int>(k) < ni) ? mi : mj;
            const int ko = (static_cast<int>(k) < ni) ? static_cast<int>(k) : static_cast<int>(k) - ni;
            if (p.charges.size() > static_cast<int>(k) && own.charges.size() > ko)
                m_charges(at) += s * (p.charges(static_cast<int>(k)) - own.charges(ko));
            if (gradient) m_gradient.row(at) += s * (p.gradient.row(static_cast<int>(k)) - own.gradient.row(ko));
        }
        if (gradient && ds != 0.0) {
            const Eigen::RowVector3d v = m_geometry.row(kv.second.a) - m_geometry.row(kv.second.b);
            const Eigen::RowVector3d g = ecorr * ds * v / kv.second.r;
            m_gradient.row(kv.second.a) += g;
            m_gradient.row(kv.second.b) -= g;
        }
    }
    m_energy = m_e_mono + m_e_pairs;
    return m_energy;
}

json PairXtbMethod::getEnergyDecomposition() const
{
    return json{ { "monomers", m_e_mono }, { "pair_corrections", m_e_pairs }, { "total", m_energy },
                 { "fragments", static_cast<int>(m_frag.size()) }, { "pairs_active", m_pairs_active } };
}

void PairXtbMethod::setWarmStart(bool on)
{
    m_warm = on;
    for (auto& m : m_mono) if (m.method) m.method->setWarmStart(on);
    for (auto& kv : m_pairs) if (kv.second.method) kv.second.method->setWarmStart(on);
}

void PairXtbMethod::resetWarmStart()
{
    for (auto& m : m_mono) if (m.method) m.method->resetWarmStart();
    for (auto& kv : m_pairs) if (kv.second.method) kv.second.method->resetWarmStart();
}

void PairXtbMethod::setIterativeMode(bool on)
{
    m_iterative = on;
    for (auto& m : m_mono) if (m.method) m.method->setIterativeMode(on);
    for (auto& kv : m_pairs) if (kv.second.method) kv.second.method->setIterativeMode(on);
}
