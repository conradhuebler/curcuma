/**
 * @file test_lgfnff_cell_lists.cpp
 * @brief lgfnff LG1: the cell-grid scans of GFN-FF equal the all-pairs scans bit for bit.
 *
 * Checks (CURCUMA_LGFNFF_GRID_MIN_ATOMS test hook lgfnffGridMinAtomsOverride(): 0 = grid path,
 * INT_MAX = former all-pairs path):
 *   1. GRID    OrderedPairGrid::candidates is ascending and a superset of every partner within r
 *              (Lower / Upper / All), random systems and edge cases.
 *   2. CN      CNCalculator::calculateGFNFFCNWithNeighbors (serial and pool), calculateGFNFFCN mode 1,
 *              calculateGFNFFCNLocal (topology CN): values, raw sums and neighbour lists identical.
 *   3. D4      D4ParameterGenerator::GenerateDispersionPairsNative: every pair field identical.
 *   4. GFNFF   full energy and gradient (fused CN, D4 list, topology CN, 4 threads) identical: registry
 *              molecules caffeine, triose, hydronium_water2 and the library structure in argv[1] (optional).
 * Edge cases: pairs exactly at the cutoff (< and <=), duplicated atoms, atoms with rcov 0 (Z = 0, 87),
 * negative and large (1e5 Bohr) coordinates, a thin line, a dense cluster, a sparse gas, N = 1, 2.
 *
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 * Claude Generated (Dec 16, 2026) - AI-generated, machine-tested; human production testing pending
 */

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <random>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "external/CxxThreadPool/include/CxxThreadPool.hpp"
#include "src/core/curcuma_logger.h"
#include "src/core/config_manager.h"
#include "src/core/energy_calculators/dispersion/d4param_generator.h"
#include "src/core/energy_calculators/ff_methods/cn_calculator.h"
#include "src/core/energy_calculators/ff_methods/gfnff.h"
#include "src/core/energy_calculators/ff_methods/ordered_pair_grid.h"
#include "src/core/molecule.h"
#include "src/tools/formats.h"
#include "test_molecule_registry.h"

namespace {

int g_fails = 0;
int g_checks = 0;

void check(const std::string& name, bool ok)
{
    ++g_checks;
    if (!ok) {
        ++g_fails;
        std::cout << "FAIL " << name << std::endl;
    }
}

bool sameBits(const std::vector<double>& a, const std::vector<double>& b)
{
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0);
}

struct System {
    std::string name;
    std::vector<int> Z;
    Eigen::MatrixXd x;   // Bohr
};

System randomBox(const std::string& name, int n, double edge, double offset, std::mt19937& rng, bool with_rcov0)
{
    System s;
    s.name = name;
    s.Z.resize(n);
    s.x.resize(n, 3);
    const int el[] = { 1, 1, 6, 8, 7, 16, 17, 35 };
    std::uniform_real_distribution<double> u(0.0, edge);
    std::uniform_int_distribution<int> e(0, 7);
    for (int i = 0; i < n; ++i) {
        s.Z[i] = el[e(rng)];
        for (int k = 0; k < 3; ++k)
            s.x(i, k) = offset + u(rng);
    }
    if (with_rcov0 && n > 10) {
        s.Z[3] = 0;    // rcov 0 (outside 1..86)
        s.Z[7] = 87;
    }
    return s;
}

/// Pairs placed exactly at r (along x, exact in binary), duplicated atoms, plus filler.
System edgeSystem(double r, std::mt19937& rng)
{
    System s = randomBox("edge", 1200, 90.0, -45.0, rng, false);
    s.name = "edge_r" + std::to_string(static_cast<int>(r));
    s.x.row(10) << 0.0, 0.0, 0.0;
    s.x.row(11) << r, 0.0, 0.0;                       // exactly at r: excluded by '<', kept by '<='
    s.x.row(12) << -r, 0.0, 0.0;
    s.x.row(13) << 0.0, std::nextafter(r, 0.0), 0.0;  // just inside
    s.x.row(14) << 0.0, 0.0, std::nextafter(r, 1e9);  // just outside
    s.x.row(20) = s.x.row(21);                        // duplicated atom (distance 0)
    s.x.row(22) = s.x.row(21);
    return s;
}

std::vector<System> systems(std::mt19937& rng)
{
    std::vector<System> out;
    out.push_back(randomBox("n1", 1, 10.0, 0.0, rng, false));
    out.push_back(randomBox("n2", 2, 5.0, 0.0, rng, false));
    out.push_back(randomBox("dense", 1500, 22.0, 0.0, rng, true));      // ~0.14 atoms/Bohr^3
    out.push_back(randomBox("water_like", 2500, 63.0, -20.0, rng, true));
    out.push_back(randomBox("sparse", 800, 400.0, 0.0, rng, false));
    out.push_back(randomBox("far", 1000, 70.0, 1.0e5, rng, false));      // large coordinates
    {
        System s = randomBox("line", 1500, 1.0, 0.0, rng, false);        // thin: 1 x 1 x 1500 Bohr
        for (int i = 0; i < 1500; ++i)
            s.x(i, 0) = 1.1 * i - 800.0;
        out.push_back(s);
    }
    out.push_back(edgeSystem(10.0, rng));
    out.push_back(edgeSystem(60.0, rng));
    return out;
}

void testGrid(const System& s, double r)
{
    OrderedPairGrid g;
    if (!g.build(s.x, r)) {
        check(s.name + " grid build", s.x.rows() == 0);
        return;
    }
    std::vector<int> cand;
    std::vector<uint64_t> scratch;
    const int n = static_cast<int>(s.x.rows());
    for (int i = 0; i < n; i += std::max(1, n / 97)) {
        for (auto side : { OrderedPairGrid::Side::Lower, OrderedPairGrid::Side::Upper, OrderedPairGrid::Side::All }) {
            g.candidates(i, side, cand, scratch);
            bool ok = std::is_sorted(cand.begin(), cand.end())
                && std::adjacent_find(cand.begin(), cand.end()) == cand.end();
            for (int j = 0; j < n && ok; ++j) {
                if (j == i) continue;
                if (side == OrderedPairGrid::Side::Lower && j > i) continue;
                if (side == OrderedPairGrid::Side::Upper && j < i) continue;
                const double d2 = (s.x.row(i) - s.x.row(j)).squaredNorm();
                if (d2 <= r * r && !std::binary_search(cand.begin(), cand.end(), j))
                    ok = false;
            }
            for (int j : cand)
                if (j == i) ok = false;
            check(s.name + " grid superset r=" + std::to_string(r) + " i=" + std::to_string(i), ok);
        }
    }
}

void testCN(const System& s, CxxThreadPool* pool)
{
    using CR = CNCalculator::CNResult;
    auto run = [&](int min_atoms, int threads) {
        lgfnffGridMinAtomsOverride() = min_atoms;
        CR r = CNCalculator::calculateGFNFFCNWithNeighbors(s.Z, s.x, 10.0, -7.5, 4.4, pool, threads, nullptr);
        lgfnffGridMinAtomsOverride() = -1;
        return r;
    };
    const CR ref = run(INT_MAX, 1);
    for (int threads : { 1, 4 }) {
        const CR grid = run(0, threads);
        const CR all = run(INT_MAX, threads);
        for (const CR* c : { &grid, &all }) {
            const std::string tag = s.name + (c == &grid ? " grid" : " allpairs") + " T=" + std::to_string(threads);
            check(tag + " CN values", sameBits(c->cn_values, ref.cn_values));
            check(tag + " CN raw", sameBits(c->cn_raw, ref.cn_raw));
            check(tag + " CN neighbours", c->neighbors == ref.neighbors);
        }
    }
    // mode 1 of calculateGFNFFCN (LG0c race fix) = the one-thread neighbour-list result
    lgfnffGridMinAtomsOverride() = 0;
    const std::vector<double> m1g = CNCalculator::calculateGFNFFCN(s.Z, s.x, 10.0, 1.0, -7.5, 4.4, nullptr);
    lgfnffGridMinAtomsOverride() = INT_MAX;
    const std::vector<double> m1a = CNCalculator::calculateGFNFFCN(s.Z, s.x, 10.0, 1.0, -7.5, 4.4, nullptr);
    lgfnffGridMinAtomsOverride() = -1;
    check(s.name + " CN mode1 grid", sameBits(m1g, ref.cn_values));
    check(s.name + " CN mode1 allpairs", sameBits(m1a, ref.cn_values));
    // topology CN (40 Bohr): local cell list vs full scan
    const std::vector<double> full = CNCalculator::calculateGFNFFCN(s.Z, s.x, GFNFFCutoffs::kTopologyCNThresholdSqBohr, -7.5, 4.4, nullptr, nullptr);
    std::vector<double> local;
    if (CNCalculator::calculateGFNFFCNLocal(s.Z, s.x, GFNFFCutoffs::kTopologyCNThresholdSqBohr, -7.5, 4.4, local))
        check(s.name + " topology CN local", sameBits(local, full));
}

struct D4Pairs {
    std::vector<GFNFFDispersion> p;
};

bool samePairs(const std::vector<GFNFFDispersion>& a, const std::vector<GFNFFDispersion>& b)
{
    if (a.size() != b.size())
        return false;
    for (size_t k = 0; k < a.size(); ++k) {
        const auto& x = a[k];
        const auto& y = b[k];
        if (x.i != y.i || x.j != y.j) return false;
        if (std::memcmp(&x.C6, &y.C6, sizeof(double)) || std::memcmp(&x.r4r2ij, &y.r4r2ij, sizeof(double))
            || std::memcmp(&x.r0_squared, &y.r0_squared, sizeof(double)) || std::memcmp(&x.r_cut, &y.r_cut, sizeof(double))
            || std::memcmp(&x.zetac6, &y.zetac6, sizeof(double)))
            return false;
    }
    return true;
}

void testD4(const System& s)
{
    // valid elements only (the D4 reference data); Z outside 1..86 is mapped to carbon
    std::vector<int> Z = s.Z;
    for (int& z : Z)
        if (z < 1 || z > 86) z = 6;
    auto build = [&](int min_atoms) {
        nlohmann::json in = nlohmann::json::object();
        in["d4_cn_cache_threshold"] = 0.0;
        ConfigManager cfg("d4param", in);
        D4ParameterGenerator gen(cfg);
        gen.setTopologyCharges(Eigen::VectorXd::Zero(static_cast<int>(Z.size())));
        lgfnffGridMinAtomsOverride() = min_atoms;
        auto p = gen.GenerateDispersionPairsNative(Z, s.x);
        lgfnffGridMinAtomsOverride() = -1;
        return p;
    };
    const auto a = build(INT_MAX);
    const auto g = build(0);
    check(s.name + " D4 pair list (" + std::to_string(a.size()) + " pairs)", samePairs(a, g));
}

void testGFNFF(const std::string& label, const curcuma::Molecule& mol)
{
    const std::string path = label;
    if (mol.AtomCount() == 0) {
        check("GFNFF load " + path, false);
        return;
    }
    auto run = [&](int min_atoms) {
        lgfnffGridMinAtomsOverride() = min_atoms;
        json c = json::object();
        c["threads"] = 4;
        c["cache_topology"] = false;
        GFNFF ff(c);
        ff.InitialiseMolecule(mol.getMolInfo());
        const double e = ff.Calculation(true);
        Eigen::MatrixXd gr = ff.Gradient();
        lgfnffGridMinAtomsOverride() = -1;
        std::vector<double> v(gr.data(), gr.data() + gr.size());
        v.push_back(e);
        return v;
    };
    const auto a = run(INT_MAX);
    const auto g = run(0);
    check("GFNFF energy+gradient grid == all-pairs (" + path + ")", sameBits(a, g));
    check("GFNFF energy finite and non-zero (" + path + ")", std::isfinite(a.back()) && a.back() != 0.0);
    std::printf("GFNFF %s N=%d E=%.10f Eh (grid and all-pairs bitwise %s)\n", path.c_str(), mol.AtomCount(), a.back(),
        sameBits(a, g) ? "equal" : "DIFFERENT");
}

} // namespace

int main(int argc, char** argv)
{
    CurcumaLogger::set_verbosity(0);
    std::mt19937 rng(20261216u);
    CxxThreadPool pool;
    pool.setProgressBar(CxxThreadPool::ProgressBarType::None);
    for (const System& s : systems(rng)) {
        testGrid(s, 10.0);
        testGrid(s, 60.0);
        testCN(s, &pool);
        testD4(s);
    }
    for (const char* name : { "caffeine", "triose", "hydronium_water2" })
        testGFNFF(name, TestMolecules::TestMoleculeRegistry::createMolecule(name, false));
    if (argc > 1)   // optional larger structure from the library (ctest passes peo201-water500)
        testGFNFF(argv[1], Files::LoadFile(argv[1]));
    std::cout << (g_fails == 0 ? "PASS" : "FAIL") << " lgfnff_cell_lists: " << g_checks - g_fails << "/" << g_checks
              << " checks" << std::endl;
    return g_fails == 0 ? 0 : 1;
}
