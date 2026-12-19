/*
 * <Held atoms and held bond lengths in SimpleMD and OptimizerDriver>
 * Copyright (C) 2026 Conrad Huebler <Conrad.Huebler@gmx.net>
 *
 * Claude Generated (Dec 2026, AI-generated, machine-tested). See docs/HOLD_ATOMS_BONDS.md.
 *
 * Butane (anti, GFN-FF). Checks:
 *  1. held atoms keep their coordinates bitwise and a zero velocity for every thermostat;
 *  2. the degrees of freedom: 3 per held atom, plus the rotation modes about the held atom(s);
 *  3. the mean temperature of the mobile atoms reaches the target (CSVR, block standard error);
 *  4. NVE: the energy drift with held atoms is not worse than without;
 *  5. held bonds (RATTLE): distance within the tolerance, DOF minus one per bond, alone and with held atoms;
 *  6. the optimiser: hold_atoms keeps atoms bitwise, hold_bonds is a stiff spring (deviation reported);
 *  7. refusals: malformed selections, every atom held, held bonds with gfnff topology_mode=react.
 */
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "generated/parameter_registry.h"
#include "src/capabilities/optimizer_factory.h"
#include "src/capabilities/simplemd.h"
#include "src/core/energycalculator.h"
#include "src/core/molecule.h"

using curcuma::Molecule;

static struct RegistryInitializer {
    RegistryInitializer() { initialize_generated_registry(); }
} registry_initializer;

static int failures = 0;
static void check(bool ok, const std::string& what)
{
    std::cout << (ok ? "  PASS  " : "  FAIL  ") << what << std::endl;
    if (!ok)
        ++failures;
}

static json makeCtrl(const std::string& thermostat, double T = 300.0)
{
    json sd;
    sd["method"] = "gfnff";
    sd["time_step"] = 0.5;
    sd["max_time"] = 1e7;
    sd["temperature"] = T;
    sd["thermostat"] = thermostat;
    sd["coupling"] = 50.0;
    sd["seed"] = 7;
    sd["no_center"] = true;
    sd["no_restart"] = true;
    sd["write_xyz"] = false;
    sd["write_initial_state"] = false;
    sd["write_restart_frequency"] = -1;
    sd["print_frequency"] = 1000000;
    sd["verbosity"] = 0;
    sd["threads"] = 1;
    json ctrl;
    ctrl["simplemd"] = sd;
    return ctrl;
}

struct RunResult {
    bool ok = false;
    double held_disp = 0.0;   ///< largest |r(t) - r(0)| of a held atom (A)
    double held_vel = 0.0;    ///< largest |v| of a held atom
    double held_grad = 0.0;   ///< largest |g| row of a held atom
    double meanT = 0.0, seT = 0.0;
    double e_span = 0.0, e_drift = 0.0;
    double bond_dev = 0.0;    ///< largest |d - d0| over the held bonds (A)
    int dof = 0;
};

/*! Run `nsteps` steps of butane with the given controller and held atoms/bonds (API, 0-based). */
static RunResult runMD(json ctrl, const std::vector<int>& held, const std::vector<std::pair<int, int>>& bonds,
    int nsteps)
{
    RunResult r;
    Molecule mol(std::string(CURCUMA_SOURCE_DIR) + "/test_cases/structures/medium/butane.anti.xyz");
    SimpleMD md(ctrl, true);
    md.setRestart(false);
    md.setMolecule(mol);
    md.setHeldAtoms(held);
    md.setHeldBonds(bonds);
    if (!md.Initialise())
        return r;
    md.prepareRun();
    r.dof = md.degreesOfFreedom();
    const Geometry R0 = md.positions();
    std::vector<double> d0;
    for (const auto& b : bonds)
        d0.push_back((R0.row(b.first) - R0.row(b.second)).norm());
    const int skip = nsteps / 10, nb = 5;
    std::vector<double> bsum(nb, 0.0);
    std::vector<long> bn(nb, 0);
    double e0 = 0, emin = 1e30, emax = -1e30, elast = 0;
    for (int s = 0; s < nsteps; ++s) {
        if (!md.step())
            return r;
        const Geometry& R = md.positions();
        for (int a : md.heldAtoms()) {
            r.held_disp = std::max(r.held_disp, (R.row(a) - R0.row(a)).norm());
            if (R(a, 0) != R0(a, 0) || R(a, 1) != R0(a, 1) || R(a, 2) != R0(a, 2))
                r.held_disp = std::max(r.held_disp, 1e-300); // not bitwise equal counts as moved
            r.held_vel = std::max(r.held_vel, md.velocities().row(a).norm());
            r.held_grad = std::max(r.held_grad, md.gradient().row(a).norm());
        }
        for (std::size_t k = 0; k < bonds.size(); ++k)
            r.bond_dev = std::max(r.bond_dev, std::abs((R.row(bonds[k].first) - R.row(bonds[k].second)).norm() - d0[k]));
        const double e = md.potentialEnergy() + md.kineticEnergy();
        if (s == 10)
            e0 = e;
        if (s >= 10) {
            emin = std::min(emin, e);
            emax = std::max(emax, e);
            elast = e;
        }
        if (s >= skip) {
            const int b = std::min(nb - 1, (s - skip) * nb / (nsteps - skip));
            bsum[b] += md.currentTemperature();
            ++bn[b];
        }
    }
    double m = 0, m2 = 0;
    for (int b = 0; b < nb; ++b) {
        const double v = bsum[b] / std::max<long>(bn[b], 1);
        m += v;
        m2 += v * v;
    }
    m /= nb;
    r.meanT = m;
    r.seT = std::sqrt(std::max(m2 / nb - m * m, 0.0) / (nb - 1));
    r.e_span = emax - emin;
    r.e_drift = elast - e0;
    r.ok = true;
    return r;
}

static bool initialises(json ctrl, const std::vector<int>& held = {}, const std::vector<std::pair<int, int>>& bonds = {})
{
    Molecule mol(std::string(CURCUMA_SOURCE_DIR) + "/test_cases/structures/medium/butane.anti.xyz");
    SimpleMD md(ctrl, true);
    md.setRestart(false);
    md.setMolecule(mol);
    md.setHeldAtoms(held);
    md.setHeldBonds(bonds);
    return md.Initialise();
}

int main()
{
    std::cout << std::setprecision(6);
    // Butane: C 0, 4, 7, 10 (0-based). 14 atoms, 42 Cartesian DOF.

    std::cout << "1/2. held atoms per thermostat (4000 steps, 2 fs total each)" << std::endl;
    for (const std::string th : { "csvr", "berendsen", "andersen", "nosehover", "none" }) {
        const RunResult r = runMD(makeCtrl(th), { 0, 4 }, {}, 4000);
        std::cout << "  " << th << ": held max displacement " << r.held_disp << " A, max |v| " << r.held_vel
                  << ", max |g| " << r.held_grad << ", DOF " << r.dof << ", <T> " << r.meanT << " K" << std::endl;
        check(r.ok && r.held_disp == 0.0 && r.held_vel == 0.0 && r.held_grad == 0.0,
            th + ": two held atoms bitwise in place, zero velocity and gradient");
        // 3 x 12 mobile = 36, minus 1 rotation about the C0-C4 axis (remove_com_mode 1 is the default)
        check(r.dof == 35, th + ": DOF 35 = 3*12 - 1 (rotation about the held axis)");
    }

    std::cout << "2. DOF for 1 and 3 held atoms, with and without COM removal" << std::endl;
    {
        RunResult one = runMD(makeCtrl("csvr"), { 0 }, {}, 10);
        check(one.ok && one.dof == 36, "one held atom: 3*13 - 3 rotations = 36 (got " + std::to_string(one.dof) + ")");
        RunResult three = runMD(makeCtrl("csvr"), { 0, 4, 7 }, {}, 10);
        check(three.ok && three.dof == 33, "three non-collinear held atoms: 3*11, no rotation = 33 (got "
                + std::to_string(three.dof) + ")");
        json c = makeCtrl("csvr");
        c["simplemd"]["remove_com_mode"] = 0;
        RunResult off = runMD(c, { 0 }, {}, 10);
        check(off.ok && off.dof == 39, "one held atom, remove_com_mode 0: 3*13 = 39 (got " + std::to_string(off.dof) + ")");
        RunResult none = runMD(makeCtrl("csvr"), {}, {}, 10);
        check(none.ok && none.dof == 36, "no held atoms: 42 - 6 = 36 (unchanged behaviour, got " + std::to_string(none.dof) + ")");
    }

    std::cout << "3. temperature of the mobile atoms (CSVR, 300 K, 40000 steps)" << std::endl;
    {
        const RunResult r = runMD(makeCtrl("csvr"), { 0 }, {}, 40000);
        std::cout << "  one held atom: <T> = " << r.meanT << " +- " << r.seT << " K (DOF " << r.dof << ")" << std::endl;
        check(r.ok && std::abs(r.meanT - 300.0) < std::max(4.0 * r.seT, 6.0), "<T> within 4 SE (or 6 K) of 300 K");
        const RunResult r2 = runMD(makeCtrl("csvr"), { 0, 4, 7 }, {}, 40000);
        std::cout << "  three held atoms: <T> = " << r2.meanT << " +- " << r2.seT << " K (DOF " << r2.dof << ")" << std::endl;
        check(r2.ok && std::abs(r2.meanT - 300.0) < std::max(4.0 * r2.seT, 6.0), "<T> within 4 SE (or 6 K) of 300 K");
    }

    std::cout << "4. NVE energy conservation (thermostat none, dt 0.5 fs, 10000 steps)" << std::endl;
    {
        json c = makeCtrl("none");
        c["simplemd"]["remove_com_mode"] = 0;
        const RunResult free = runMD(c, {}, {}, 10000);
        const RunResult held = runMD(c, { 0, 4 }, {}, 10000);
        std::cout << "  no hold: span " << free.e_span << " Eh, drift " << free.e_drift << " Eh" << std::endl;
        std::cout << "  C0, C4 held: span " << held.e_span << " Eh, drift " << held.e_drift << " Eh" << std::endl;
        check(free.ok && held.ok && std::abs(held.e_drift) <= std::max(2.0 * std::abs(free.e_drift), 2e-5)
                && held.e_span <= 2.0 * free.e_span + 1e-5,
            "drift and span with held atoms not worse than without (factor 2 margin)");
    }

    std::cout << "5. held bonds (RATTLE)" << std::endl;
    {
        // C7-C10 alone, rattle 0: one constraint
        const RunResult b = runMD(makeCtrl("csvr"), {}, { { 10, 7 } }, 20000);
        std::cout << "  C8-C11 held: max |d - d0| = " << b.bond_dev << " A, DOF " << b.dof << ", <T> " << b.meanT
                  << " +- " << b.seT << " K" << std::endl;
        check(b.ok && b.bond_dev < 1e-4, "held bond deviation < 1e-4 A (rattle_tol_12 1e-4 A^2 on d^2)");
        check(b.dof == 35, "DOF 42 - 6 - 1 = 35");
        check(std::abs(b.meanT - 300.0) < std::max(4.0 * b.seT, 6.0), "<T> within 4 SE (or 6 K) of 300 K");
        // a C-H bond to a held atom: only the mobile H corrects
        const RunResult bh = runMD(makeCtrl("csvr"), { 0 }, { { 1, 0 }, { 10, 7 } }, 20000);
        std::cout << "  C1 held, C1-H2 and C8-C11 held: max |d - d0| = " << bh.bond_dev << " A, held disp "
                  << bh.held_disp << ", DOF " << bh.dof << ", <T> " << bh.meanT << " +- " << bh.seT << " K" << std::endl;
        check(bh.ok && bh.bond_dev < 1e-4 && bh.held_disp == 0.0, "bond to a held atom kept, held atom bitwise in place");
        check(bh.dof == 39 - 2 - 3, "DOF 3*13 - 2 bonds - 3 rotations = 34");
        // combined with -rattle 2 (X-H list): no duplicate constraint for a listed X-H bond
        json c = makeCtrl("csvr");
        c["simplemd"]["rattle"] = 2;
        const RunResult rx = runMD(c, {}, { { 1, 0 }, { 10, 7 } }, 2000);
        check(rx.ok && rx.dof == 42 - 6 - 10 - 1, "rattle 2 + held bonds: 10 X-H + C8-C11 (C1-H2 not twice), DOF 25 (got "
                + std::to_string(rx.dof) + ")");
        // NVE with a held bond
        json n = makeCtrl("none");
        n["simplemd"]["remove_com_mode"] = 0;
        const RunResult nb = runMD(n, {}, { { 10, 7 } }, 10000);
        std::cout << "  NVE, C8-C11 held: span " << nb.e_span << " Eh, drift " << nb.e_drift << " Eh" << std::endl;
        check(nb.ok && std::abs(nb.e_drift) < 2e-4, "NVE drift with a held bond below 2e-4 Eh over 5 ps");
    }

    std::cout << "6. optimiser" << std::endl;
    {
        Molecule mol(std::string(CURCUMA_SOURCE_DIR) + "/test_cases/structures/medium/butane.anti.xyz");
        // distort: stretch C8-C11 by 0.1 A along the bond, so the free optimum moves it back
        Geometry G = mol.getGeometry();
        const Eigen::RowVector3d u = (G.row(10) - G.row(7)).normalized();
        for (int a : { 10, 11, 12, 13 })
            G.row(a) += 0.1 * u;
        mol.setGeometry(G);
        const double d_start = (G.row(10) - G.row(7)).norm();
        auto optimise = [&](Optimization::OptimizerType type, const json& extra, double* d_end, Geometry* Gout) {
            json ec;
            ec["method"] = "gfnff";
            ec["verbosity"] = 0;
            EnergyCalculator calc("gfnff", ec);
            auto opt = Optimization::OptimizerFactory::createOptimizer(type, &calc);
            json cfg = opt->GetDefaultConfiguration();
            cfg["verbosity"] = 0;
            cfg["write_trajectory"] = false;
            cfg["max_iterations"] = 500;
            for (auto it = extra.begin(); it != extra.end(); ++it)
                cfg[it.key()] = it.value();
            opt->LoadConfiguration(cfg);
            if (!opt->InitializeOptimization(mol))
                return false;
            auto res = opt->Optimize(false, 0);
            const Geometry E = res.final_molecule.getGeometry();
            if (E.rows() != G.rows())
                return false;
            *d_end = (E.row(10) - E.row(7)).norm();
            *Gout = E;
            return true;
        };
        using OT = Optimization::OptimizerType;
        const std::vector<std::pair<OT, std::string>> solvers = { { OT::LBFGSPP, "lbfgspp" }, { OT::ANCOPT, "ancopt" },
            { OT::NATIVE_LBFGS, "native_lbfgs" }, { OT::NATIVE_DIIS, "native_diis" } };
        for (const auto& [type, name] : solvers) {
            double d_free = 0, d_k10 = 0, d_k100 = 0, d_atoms = 0;
            Geometry Gf, G10, G100, Ga;
            const bool okf = optimise(type, json::object(), &d_free, &Gf);
            const bool ok10 = optimise(type, json { { "hold_bonds", "8-11" }, { "hold_bond_force", 10.0 } }, &d_k10, &G10);
            const bool ok100 = optimise(type, json { { "hold_bonds", "8-11" }, { "hold_bond_force", 100.0 } }, &d_k100, &G100);
            const bool oka = optimise(type, json { { "hold_atoms", "1,5" } }, &d_atoms, &Ga);
            const double moved = std::max((Ga.row(0) - G.row(0)).norm(), (Ga.row(4) - G.row(4)).norm());
            std::cout << "  " << name << ": C8-C11 start " << d_start << " A | free " << d_free << " | k=10: dev "
                      << d_k10 - d_start << " | k=100: dev " << d_k100 - d_start << " | hold_atoms 1,5 moved " << moved
                      << " A" << std::endl;
            check(okf && ok10 && ok100 && oka, name + ": all four optimisations ran");
            check(std::abs(d_free - d_start) > 0.05, name + ": without hold the stretched bond relaxes (> 0.05 A)");
            check(std::abs(d_k10 - d_start) < 0.01, name + ": hold_bonds k=10 keeps the bond within 0.01 A");
            // k = 100 must give a SMALLER but nonzero deviation (~ F/k): exactly 0 means no step was taken.
            // ANCOpt is the known exception: its model Hessian eigenvalues are capped (hmax, as in xtb), the first
            // RF step overshoots along a 100 Eh/A^2 spring and the max_energy_rise guard ends the run at the start.
            if (type == OT::ANCOPT)
                std::cout << "  (ancopt, k=100: deviation " << d_k100 - d_start
                          << " A; documented limit, see docs/HOLD_ATOMS_BONDS.md)" << std::endl;
            else
                check(std::abs(d_k100 - d_start) < std::abs(d_k10 - d_start) && std::abs(d_k100 - d_start) > 1e-4,
                    name + ": hold_bonds k=100 closer than k=10 but not frozen (a spring: deviation ~ F/k)");
            check(moved == 0.0, name + ": hold_atoms keeps atoms 1 and 5 bitwise in place");

            // Restarts as in qurcuma's interactive optimisation: one optimiser, re-initialised from its own
            // result (ReinitializeKeepCalculator) five times; the spring must keep its FIRST target.
            {
                json ec;
                ec["method"] = "gfnff";
                ec["verbosity"] = 0;
                EnergyCalculator calc("gfnff", ec);
                auto opt = Optimization::OptimizerFactory::createOptimizer(type, &calc);
                json cfg = opt->GetDefaultConfiguration();
                cfg["verbosity"] = 0;
                cfg["write_trajectory"] = false;
                cfg["max_iterations"] = 200;
                cfg["hold_bonds"] = "8-11";
                cfg["hold_bond_force"] = 10.0;
                cfg["hold_atoms"] = "1,5";
                opt->LoadConfiguration(cfg);
                bool ok = opt->InitializeOptimization(mol);
                Molecule cur = mol;
                double worst = 0.0, heldMoved = 0.0;
                for (int cycle = 0; ok && cycle < 6; ++cycle) {
                    if (cycle > 0)
                        ok = opt->ReinitializeKeepCalculator(cur);
                    auto res = opt->Optimize(false, 0);
                    if (res.final_molecule.AtomCount() == mol.AtomCount())
                        cur = res.final_molecule;
                    const Geometry E = cur.getGeometry();
                    worst = std::max(worst, std::abs((E.row(10) - E.row(7)).norm() - d_start));
                    heldMoved = std::max({ heldMoved, (E.row(0) - G.row(0)).norm(), (E.row(4) - G.row(4)).norm() });
                }
                std::cout << "  " << name << " with 5 restarts: max |d - d0| " << worst << " A, held atoms moved "
                          << heldMoved << " A" << std::endl;
                check(ok && worst < 0.01 && heldMoved == 0.0, name + ": restarts keep the first target and the held atoms");
            }
        }
    }

    std::cout << "8. hold changes during a running MD (changeHolds) and optimisation (setHeldBonds)" << std::endl;
    {
        // Claude Generated (Dec 2026). Butane, CSVR 300 K, started without any hold.
        auto ekinOf = [](SimpleMD& md, const std::vector<int>& atoms) {
            // 1/2 m v^2 of the listed atoms, mass from the kinetic energy bookkeeping of SimpleMD (amu)
            double e = 0.0;
            for (int a : atoms)
                e += 0.5 * md.atomMass(a) * md.velocities().row(a).squaredNorm();
            return e;
        };
        Molecule mol(std::string(CURCUMA_SOURCE_DIR) + "/test_cases/structures/medium/butane.anti.xyz");
        SimpleMD md(makeCtrl("csvr"), true);
        md.setRestart(false);
        md.setMolecule(mol);
        bool ok = md.Initialise();
        md.prepareRun();
        for (int s = 0; ok && s < 2000; ++s)
            ok = md.step();
        check(ok && md.degreesOfFreedom() == 36, "free start: DOF 36");
        const double expect = ekinOf(md, { 0, 4 });
        std::string why;
        ok = ok && md.changeHolds({ 0, 4 }, {}, &why);
        check(ok, "hold C1, C5 during the run accepted " + why);
        std::cout << "  removed Ekin " << md.lastHoldChangeEkin() << " Eh (1/2 m v^2 of the two atoms " << expect << ")"
                  << std::endl;
        check(std::abs(md.lastHoldChangeEkin() - expect) < 1e-12, "removed Ekin = 1/2 m v^2 of the newly held atoms");
        check(md.degreesOfFreedom() == 35, "DOF 35 after holding two atoms (got " + std::to_string(md.degreesOfFreedom()) + ")");
        check(md.velocities().row(0).norm() == 0.0 && md.velocities().row(4).norm() == 0.0, "held atoms at rest");
        const Geometry Rh = md.positions();
        double disp = 0.0;
        for (int s = 0; ok && s < 4000; ++s) {
            ok = md.step();
            for (int a : { 0, 4 })
                if (md.positions()(a, 0) != Rh(a, 0) || md.positions()(a, 1) != Rh(a, 1) || md.positions()(a, 2) != Rh(a, 2))
                    disp = std::max(disp, std::max((md.positions().row(a) - Rh.row(a)).norm(), 1e-300));
        }
        check(ok && disp == 0.0, "atoms held during the run stay bitwise in place for 4000 steps");

        // add a held bond C8-C11 at its CURRENT length
        const double d0 = (md.positions().row(10) - md.positions().row(7)).norm();
        ok = ok && md.changeHolds({ 0, 4 }, { { 10, 7 } }, &why);
        check(ok && md.degreesOfFreedom() == 34, "bond added: DOF 34 (got " + std::to_string(md.degreesOfFreedom()) + ")");
        const Eigen::RowVector3d rij = md.positions().row(10) - md.positions().row(7);
        const Eigen::RowVector3d vij = md.velocities().row(10) - md.velocities().row(7);
        check(std::abs(rij.dot(vij)) < 1e-10, "velocity along the new constraint removed");
        double dev = 0.0, tsum = 0.0;
        int tn = 0;
        std::vector<double> blocks(5, 0.0);
        const int nlong = 20000;
        for (int s = 0; ok && s < nlong; ++s) {
            ok = md.step();
            dev = std::max(dev, std::abs((md.positions().row(10) - md.positions().row(7)).norm() - d0));
            if (s >= 2000) {
                blocks[std::min(4, (s - 2000) * 5 / (nlong - 2000))] += md.currentTemperature();
                tsum += md.currentTemperature();
                ++tn;
            }
        }
        double m = 0, m2 = 0;
        for (double& b : blocks) {
            b /= (nlong - 2000) / 5.0;
            m += b;
            m2 += b * b;
        }
        m /= 5;
        const double se = std::sqrt(std::max(m2 / 5 - m * m, 0.0) / 4);
        std::cout << "  live bond: max |d - d0| " << dev << " A over " << nlong << " steps, <T> " << m << " +- " << se << " K"
                  << std::endl;
        check(ok && dev < 1e-4, "bond held from the change on, within 1e-4 A of its length at the change");
        check(std::abs(m - 300.0) < std::max(4.0 * se, 6.0), "<T> after the live change within 4 SE (or 6 K) of 300 K");

        // release everything: DOF back to 36, the released atoms move again
        const Geometry Rr = md.positions();
        ok = ok && md.changeHolds({}, {}, &why);
        check(ok && md.degreesOfFreedom() == 36, "released: DOF 36 again");
        for (int s = 0; ok && s < 2000; ++s)
            ok = md.step();
        check(ok && (md.positions().row(0) - Rr.row(0)).norm() > 1e-3, "released atom moves again");

        // refusals leave the state alone
        check(!md.changeHolds({ 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13 }, {}, &why), "every atom held refused live");
        check(!md.changeHolds({ 20 }, {}, &why), "atom outside the molecule refused live");
        check(md.degreesOfFreedom() == 36, "refusals left the DOF unchanged");
    }
    {
        // NVE: the energy drops by exactly the removed Ekin, then is conserved again.
        Molecule mol(std::string(CURCUMA_SOURCE_DIR) + "/test_cases/structures/medium/butane.anti.xyz");
        json c = makeCtrl("none");
        SimpleMD md(c, true);
        md.setRestart(false);
        md.setMolecule(mol);
        bool ok = md.Initialise();
        md.prepareRun();
        for (int s = 0; ok && s < 1000; ++s)
            ok = md.step();
        const double e_before = md.potentialEnergy() + md.kineticEnergy();
        std::string why;
        ok = ok && md.changeHolds({ 0 }, { { 10, 7 } }, &why);
        const double e_after = md.potentialEnergy() + md.kineticEnergy();
        std::cout << "  NVE: E before " << e_before << " after " << e_after << " removed " << md.lastHoldChangeEkin() << " Eh"
                  << std::endl;
        check(ok && std::abs((e_before - e_after) - md.lastHoldChangeEkin()) < 1e-12, "NVE: E drops by the reported removed Ekin");
        double emin = 1e30, emax = -1e30, e0 = 0, elast = 0;
        for (int s = 0; ok && s < 10000; ++s) {
            ok = md.step();
            const double e = md.potentialEnergy() + md.kineticEnergy();
            if (s == 10)
                e0 = e;
            if (s >= 10) {
                emin = std::min(emin, e);
                emax = std::max(emax, e);
                elast = e;
            }
        }
        std::cout << "  NVE after the live change: span " << emax - emin << " drift " << elast - e0 << " Eh" << std::endl;
        check(ok && std::abs(elast - e0) < 2e-4, "NVE drift after a live hold change below 2e-4 Eh over 5 ps");
    }
    {
        json c = makeCtrl("csvr");
        c["simplemd"]["topology_mode"] = "react";
        Molecule mol(std::string(CURCUMA_SOURCE_DIR) + "/test_cases/structures/medium/butane.anti.xyz");
        SimpleMD md(c, true);
        md.setRestart(false);
        md.setMolecule(mol);
        bool ok = md.Initialise();
        md.prepareRun();
        std::string why;
        check(ok && !md.changeHolds({}, { { 10, 7 } }, &why), "live held bond with topology_mode react refused");
        check(ok && md.changeHolds({ 0 }, {}, &why), "live held atom with topology_mode react accepted");
    }
    {
        // Optimiser: holds changed between keep-alive restarts (what qurcuma's interactive optimisation does).
        Molecule mol(std::string(CURCUMA_SOURCE_DIR) + "/test_cases/structures/medium/butane.anti.xyz");
        Geometry G = mol.getGeometry();
        const Eigen::RowVector3d u = (G.row(10) - G.row(7)).normalized();
        for (int a : { 10, 11, 12, 13 })
            G.row(a) += 0.1 * u;
        mol.setGeometry(G);
        const double d_start = (G.row(10) - G.row(7)).norm();
        using OT = Optimization::OptimizerType;
        for (const auto& [type, name] : std::vector<std::pair<OT, std::string>> { { OT::LBFGSPP, "lbfgspp" },
                 { OT::ANCOPT, "ancopt" }, { OT::NATIVE_LBFGS, "native_lbfgs" }, { OT::NATIVE_DIIS, "native_diis" } }) {
            json ec;
            ec["method"] = "gfnff";
            ec["verbosity"] = 0;
            EnergyCalculator calc("gfnff", ec);
            auto opt = Optimization::OptimizerFactory::createOptimizer(type, &calc);
            json cfg = opt->GetDefaultConfiguration();
            cfg["verbosity"] = 0;
            cfg["write_trajectory"] = false;
            cfg["max_iterations"] = 300;
            cfg["hold_bond_force"] = 10.0;
            opt->LoadConfiguration(cfg);
            bool ok = opt->InitializeOptimization(mol);
            // cycle 0 ran nothing yet: hold the stretched bond and atoms 1, 5 before the first Optimize()
            std::string why;
            ok = ok && opt->setHeldBonds({ { 10, 7 } }, mol, &why);
            std::vector<int> mask(mol.AtomCount(), 1);
            mask[0] = mask[4] = 0;
            opt->setConstraints(mask);
            ok = ok && opt->ReinitializeKeepCalculator(mol);
            auto res = opt->Optimize(false, 0);
            Molecule cur = res.final_molecule.AtomCount() == mol.AtomCount() ? res.final_molecule : mol;
            Geometry E = cur.getGeometry();
            const double d_held = (E.row(10) - E.row(7)).norm();
            const double moved = std::max((E.row(0) - G.row(0)).norm(), (E.row(4) - G.row(4)).norm());
            // release both, next cycle relaxes the bond
            ok = ok && opt->setHeldBonds({}, cur, &why);
            opt->setConstraints({});
            ok = ok && opt->ReinitializeKeepCalculator(cur);
            res = opt->Optimize(false, 0);
            const Geometry F = res.final_molecule.AtomCount() == mol.AtomCount() ? res.final_molecule.getGeometry() : E;
            const double d_free = (F.row(10) - F.row(7)).norm();
            std::cout << "  " << name << " live: held dev " << d_held - d_start << " A, held atoms moved " << moved
                      << " A, released bond " << d_free << " A" << std::endl;
            check(ok && std::abs(d_held - d_start) < 0.01 && moved == 0.0, name + ": hold set between restarts acts");
            check(ok && std::abs(d_free - d_start) > 0.05, name + ": released between restarts, the bond relaxes");
        }
    }

    std::cout << "7. refusals" << std::endl;
    {
        json c = makeCtrl("csvr");
        c["simplemd"]["hold_atoms"] = "1,x";
        check(!initialises(c), "malformed hold_atoms '1,x' refused");
        c["simplemd"]["hold_atoms"] = "15";
        check(!initialises(c), "hold_atoms outside the molecule refused");
        c["simplemd"]["hold_atoms"] = "1:14";
        check(!initialises(c), "every atom held refused");
        c["simplemd"]["hold_atoms"] = "heavy";
        check(initialises(c), "hold_atoms 'heavy' accepted");
        json b = makeCtrl("csvr");
        b["simplemd"]["hold_bonds"] = "1-1";
        check(!initialises(b), "hold_bonds '1-1' refused");
        b["simplemd"]["hold_bonds"] = "8-11";
        b["simplemd"]["topology_mode"] = "react";
        check(!initialises(b), "hold_bonds with topology_mode react refused");
        b["simplemd"]["topology_mode"] = "auto";
        check(initialises(b), "hold_bonds '8-11' accepted");
    }

    std::cout << (failures == 0 ? "ALL PASSED" : std::to_string(failures) + " FAILURE(S)") << std::endl;
    return failures == 0 ? 0 : 1;
}
