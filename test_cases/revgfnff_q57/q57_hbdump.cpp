// Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
// Claude Generated (Dec 2026, RWP-Q Q57; AI-generated, machine-run only, not reviewed).
// Standalone driver (not part of src/): per-triple GFN-FF H-bond energies of one xyz file and the factors of the
// kernel formula (FFWorkspace::calcHydrogenBonds, ff_workspace_gfnff.cpp), recomputed here from the list fields and
// the geometry. usage: q57_hbdump <method> <file.xyz>; prints CSV rows to stdout.
#include "src/core/energycalculator.h"
#include "src/core/energy_calculators/ff_methods/gfnff.h"
#include "src/core/energy_calculators/ff_methods/gfnff_par.h"
#include "src/core/molecule.h"
#include "generated/parameter_registry.h"
#include <cmath>
#include <cstdio>
#include <string>
using namespace GFNFFParameters;
struct RI { RI() { initialize_generated_registry(); } } ri;
int main(int argc, char** argv)
{
    if (argc < 3) return 2;
    curcuma::Molecule mol(argv[2]);
    json config = { { "verbosity", 0 }, { "threads", 1 }, { "gfnff", json::object() } };
    EnergyCalculator ec(argv[1], config);
    ec.setMolecule(mol.getMolInfo());
    GFNFF* g = ec.Interface() ? ec.Interface()->gfnffInstance() : nullptr;
    if (!g) return 3;
    g->setRecordHBondEnergies(true);
    const double etot = ec.CalculateEnergy(false);
    auto en = g->hydrogenBondEnergies();
    auto list = g->getLastHBonds();
    const double hbterm = ec.getEnergyDecomposition().value("HBond", 0.0);
    const double A2B = 1.0 / 0.529177210903;
    std::printf("#total %.10f hbterm %.12f ntriples %zu\n", etot, hbterm, list.size());
    std::printf("i,j,k,Zi,Zk,case,E,basA,basB,acA,acB,qH,qA,qB,QH,QA,QB,rAH,rHB,rAB,rdamp,doutl,onb,olp,gs,angtors,nbB\n");
    for (size_t t = 0; t < list.size(); ++t) {
        const auto& hb = list[t];
        auto P = [&](int a) { Eigen::Vector3d v; auto p = mol.Atom(a).second; v << p[0], p[1], p[2]; return v * A2B; };
        Eigen::Vector3d H = P(hb.j), A = P(hb.i), B = P(hb.k);
        double rAH = (H - A).norm(), rHB = (B - H).norm(), rAB = (B - A).norm();
        int Zi = mol.Atom(hb.i).first, Zk = mol.Atom(hb.k).first;
        double QH = ws_charge_scaling(hb.q_H, HB_ST, HB_SF), QA = ws_charge_scaling(-hb.q_A, HB_ST, HB_SF), QB = ws_charge_scaling(-hb.q_B, HB_ST, HB_SF);
        double rvdw = covalent_radii[Zi - 1] + covalent_radii[Zk - 1];
        double dshort = ws_damping_short_range(rAB, rvdw, HB_SCUT, HB_ALP), dlong = ws_damping_long_range(rAB, HB_LONGCUT, HB_ALP);
        double doutl = ws_damping_out_of_line(rAH, rHB, rAB, rvdw, HB_BACUT);
        double onb = 1.0;
        if (hb.case_type >= 2) {
            double sv = (Zk == 7 && hb.neighbors_B.size() == 1) ? 2.0 : HB_NBCUT;
            for (int nb : hb.neighbors_B) {
                double rAn = (P(nb) - A).norm(), rBn = (P(nb) - B).norm();
                double ex = (sv / rvdw) * ((rAn + rBn) / rAB - 1.0);
                onb *= (2.0 / (1.0 + std::exp(-ex)) - 1.0);
            }
        }
        double rdamp = (hb.case_type >= 2) ? dshort * dlong * (1.8 / (rHB * rHB * rHB) - 0.8 / (rAB * rAB * rAB)) : dshort * dlong / (rAB * rAB * rAB);
        double olp = 1.0;
        if (hb.case_type == 4) {
            double repzB = (Zk >= 1 && Zk <= (int)repz.size()) ? repz[Zk - 1] : 1.0;
            double lpd = 0.50 - 0.018 * repzB; Eigen::Vector3d lv = Eigen::Vector3d::Zero();
            for (int nb : hb.neighbors_B) lv += (P(nb) - B);
            double vn = lv.norm();
            if (vn > 1e-10 && !hb.neighbors_B.empty()) {
                Eigen::Vector3d lp = B + (-lpd) * (lv / vn);
                double ralp = (A - lp).norm();
                olp = 2.0 / (1.0 + std::exp((56.0 / rvdw) * ((ralp + lpd + 1e-12) / rAB - 1.0)));
            }
        }
        double gs = (hb.case_type == 2 || hb.case_type == 4) ? XHACI_GLOBABH : (hb.case_type == 3 ? XHACI_COH : 1.0);
        double E = en[t].energy, ang = std::nan("");
        if (hb.case_type >= 2) {
            double base = -rdamp * QH * doutl * onb * olp * hb.acidity_A * hb.basicity_B * QA * QB * gs;
            ang = base != 0.0 ? E / base : std::nan("");
        }
        std::printf("%d,%d,%d,%d,%d,%d,%.12e,%g,%g,%g,%g,%g,%g,%g,%g,%g,%g,%g,%g,%g,%.8e,%g,%g,%g,%g,%.8g,%zu\n", hb.i, hb.j, hb.k, Zi, Zk, hb.case_type, E, hb.basicity_A, hb.basicity_B,
            hb.acidity_A, hb.acidity_B, hb.q_H, hb.q_A, hb.q_B, QH, QA, QB, rAH / A2B, rHB / A2B, rAB / A2B, rdamp, doutl, onb, olp, gs, ang, hb.neighbors_B.size());
    }
    return 0;
}
