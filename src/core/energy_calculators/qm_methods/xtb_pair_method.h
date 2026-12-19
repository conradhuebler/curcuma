/*
 * <Pair decomposition (many-body expansion truncated at pairs) of native GFN1/GFN2>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0.
 *
 * Claude Generated (Dec 2026): method names gfn1-pairs, gfn2-pairs.
 */

#pragma once

#include "../computational_method.h"
#include "xtb_native.h"
#include "src/core/molecule.h"

#include <map>
#include <memory>
#include <string>
#include <vector>

/**
 * @brief Pair decomposition of GFN1/GFN2-xTB: each molecule on its own plus a correction for every pair of nearby molecules.
 *
 * With molecules (fragments) i, j, ... the total energy is approximated by the many-body expansion cut after the pairs
 *   E = sum_i E_i + sum_{i<j} s(r_ij) (E_ij - E_i - E_j),
 * where E_i, E_ij are ordinary native GFN calculations of one molecule or of two molecules together and r_ij is the
 * smallest atom-atom distance between i and j. s is a quintic switch, 1 up to pair_cutoff - pair_switch and 0 from
 * pair_cutoff on, so that the energy is continuous in MD (the force can jump where the closest atom pair changes). Terms with three or more molecules are not included
 * (polarisation and charge transfer that need three partners). The gradient is the exact derivative of this energy.
 * All single-molecule and pair calculations are independent and run in parallel; every one keeps its own SCF state,
 * so MD warm starts work as for the plain method. Fragments are the covalently bonded molecules of the input
 * (Molecule::GetFragments) or the consecutive atom blocks of -xtb.fragment_sizes.
 *
 * Closed shell only; every fragment is neutral unless -xtb.fragment_charges is given.
 * Not a reference method: it is an approximation of gfn1/gfn2 for assemblies of separate molecules (docs/XTB_PAIRS.md).
 */
class PairXtbMethod : public ComputationalMethod {
public:
    PairXtbMethod(curcuma::xtb::MethodType method, const json& config = json{});
    ~PairXtbMethod() override = default;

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
    void setThreadCount(int threads) override { m_threads = std::max(1, threads); }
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
    struct Job {
        std::vector<int> atoms;                         ///< atom indices (into the full molecule) in the order of the job molecule
        std::unique_ptr<ComputationalMethod> method;
        double energy = 0.0;
        Matrix gradient;
        Vector charges;
        bool ok = true;
    };
    struct PairKey {
        int i, j;
        bool operator<(const PairKey& o) const { return i != o.i ? i < o.i : j < o.j; }
    };

    curcuma::xtb::MethodType m_method;
    json m_config;
    int m_threads = 1;
    bool m_has_error = false;
    std::string m_error_message;

    Mol m_mol;
    bool m_have_molecule = false;
    std::vector<std::vector<int>> m_frag;               ///< atom indices of every fragment
    std::vector<int> m_frag_charge;
    std::vector<Job> m_mono;
    std::map<PairKey, Job> m_pairs;
    Matrix m_geometry;                                  ///< current coordinates, Angstrom
    double m_pair_cutoff = 12.0, m_pair_switch = 2.0;
    bool m_warm = true, m_iterative = false;

    double m_energy = 0.0;
    double m_e_mono = 0.0, m_e_pairs = 0.0;
    int m_pairs_active = 0;
    Matrix m_gradient;
    Vector m_charges;

    double scopedDouble(const char* key, double fallback) const;
    std::string scopedString(const char* key, const std::string& fallback) const;
    bool makeJob(Job& job, const std::vector<int>& atoms, int charge);
    Matrix subGeometry(const std::vector<int>& atoms) const;
    bool fail(const std::string& message);
};
