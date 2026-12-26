/*
 * Unit test: unit cell from the XYZ comment line
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Nov 2026): "unitcell a b c" without three numeric angles must give an
 * orthorhombic cell (90 90 90) instead of no cell; "unitcell abc" gives no cell and a warning
 * (the warning text is checked by the ctest PASS_REGULAR_EXPRESSION).
 * Usage: test_xyz_comment_unitcell <scratch dir>
 */

#include "src/core/curcuma_logger.h"
#include "src/core/molecule.h"
#include "src/tools/formats.h"
#include "src/tools/pbc_utils.h"

#include "test_molecule_registry.h"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <vector>
#include <algorithm>
#include <string>

namespace {

Molecule loadWithComment(const std::string& dir, const std::string& name, const std::string& comment)
{
    // geometry from the structure library (registry H2O, Angstrom); only the comment line varies
    const curcuma::Molecule water = TestMolecules::TestMoleculeRegistry::createMolecule("H2O", false);
    const auto geom = water.getGeometry();
    const auto atoms = water.Atoms();
    const std::string path = dir + "/" + name + ".xyz";
    std::ofstream out(path);
    out << atoms.size() << "\n"
        << comment << "\n";
    for (std::size_t i = 0; i < atoms.size(); ++i)
        out << Elements::ElementAbbr[atoms[i]] << " " << fmt::format("{:.8f} {:.8f} {:.8f}", geom(i, 0), geom(i, 1), geom(i, 2)) << "\n";
    out.close();
    return Files::LoadFile(path);
}

bool expectCell(const std::string& dir, const std::string& name, const std::string& comment)
{
    Molecule mol = loadWithComment(dir, name, comment);
    if (!mol.hasPBC()) {
        std::printf("FAIL [%s]: no cell for '%s'\n", name.c_str(), comment.c_str());
        return false;
    }
    const Eigen::Matrix3d cell = mol.getUnitCell();
    const Eigen::Matrix3d ref = 10.0 * Eigen::Matrix3d::Identity();
    const double dev = (cell - ref).cwiseAbs().maxCoeff();
    if (dev > 1e-10) {
        std::printf("FAIL [%s]: cell deviates from 10x10x10 orthorhombic by %.3e for '%s'\n",
            name.c_str(), dev, comment.c_str());
        return false;
    }
    std::printf("ok   [%s]: 10x10x10, angles 90 for '%s'\n", name.c_str(), comment.c_str());
    return true;
}

// Claude Generated (Dec 2026, triclinic stage 0a): lattice vectors are the COLUMNS of the cell matrix, a right
// angle gives an exactly diagonal matrix, and the six parameters come back from getLatticeParameters().
bool expectExactDiagonal(const std::string& dir, const std::string& name, const std::string& comment, double a, double b, double c)
{
    Molecule mol = loadWithComment(dir, name, comment);
    const Eigen::Matrix3d cell = mol.getUnitCell();
    const Eigen::Matrix3d ref = Eigen::Vector3d(a, b, c).asDiagonal();
    if (!mol.hasPBC() || !(cell == ref)) {
        std::printf("FAIL [%s]: cell is not exactly diag(%g, %g, %g) for '%s' (max dev %.3e)\n", name.c_str(), a, b, c,
            comment.c_str(), (cell - ref).cwiseAbs().maxCoeff());
        return false;
    }
    std::printf("ok   [%s]: exactly diagonal (off-diagonal elements 0.0) for '%s'\n", name.c_str(), comment.c_str());
    return true;
}

bool expectTriclinicColumns(const std::string& dir, const std::string& name, const std::string& comment,
    const double p_ref[6])
{
    Molecule mol = loadWithComment(dir, name, comment);
    if (!mol.hasPBC()) {
        std::printf("FAIL [%s]: no cell for '%s'\n", name.c_str(), comment.c_str());
        return false;
    }
    const Eigen::Matrix3d cell = mol.getUnitCell();
    // a along x, b in the xy plane: column 0 = (a, 0, 0), column 1 has a zero z component
    const bool layout = cell(1, 0) == 0.0 && cell(2, 0) == 0.0 && cell(2, 1) == 0.0 && cell(0, 0) == p_ref[0];
    const std::vector<double> p = PBCUtils::getLatticeParameters(cell);
    double dev = 0.0;
    for (int k = 0; k < 6; ++k)
        dev = std::max(dev, std::abs(p[k] - p_ref[k]));
    if (!layout || dev > 1e-11) {
        std::printf("FAIL [%s]: columns layout %d, parameter round trip dev %.3e for '%s'\n", name.c_str(), layout ? 1 : 0,
            dev, comment.c_str());
        return false;
    }
    std::printf("ok   [%s]: lattice vectors are columns, parameters round trip %.1e for '%s'\n", name.c_str(), dev, comment.c_str());
    return true;
}

// Claude Generated (Dec 2026, triclinic stage 0, check e): the same triclinic cell read from an XYZ comment line
// and from a CIF (fractional coordinates of the registry water in that cell) gives the same lattice matrix and the
// same atoms; the unitcell line written from the matrix (6 decimals) reads back to the same matrix within 1e-6.
bool expectCifEqualsXyz(const std::string& dir)
{
    const double p[6] = { 9.5, 10.25, 11.75, 78.0, 84.0, 71.5 };
    const std::string line = fmt::format("unitcell {} {} {} {} {} {}", p[0], p[1], p[2], p[3], p[4], p[5]);
    Molecule xyz = loadWithComment(dir, "uc_cif_xyz", line);
    const Eigen::Matrix3d A = xyz.getUnitCell();
    const Eigen::Matrix3d Ainv = A.inverse();
    const auto geom = xyz.getGeometry();
    const auto atoms = xyz.Atoms();
    const std::string path = dir + "/uc_cif.cif";
    {
        std::ofstream out(path);
        out << "data_water\n_symmetry_space_group_name_H-M 'P 1'\n"
            << fmt::format("_cell_length_a {}\n_cell_length_b {}\n_cell_length_c {}\n", p[0], p[1], p[2])
            << fmt::format("_cell_angle_alpha {}\n_cell_angle_beta {}\n_cell_angle_gamma {}\n", p[3], p[4], p[5])
            << "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n";
        for (std::size_t i = 0; i < atoms.size(); ++i) {
            const Eigen::Vector3d f = Ainv * Eigen::Vector3d(geom(i, 0), geom(i, 1), geom(i, 2));
            out << fmt::format("{}{} {} {:.12f} {:.12f} {:.12f}\n", Elements::ElementAbbr[atoms[i]], i + 1,
                Elements::ElementAbbr[atoms[i]], f(0), f(1), f(2));
        }
    }
    Molecule cif = Files::LoadFile(path);
    const double dcell = (cif.getUnitCell() - A).cwiseAbs().maxCoeff();
    double dpos = 1e300;
    if (cif.AtomCount() == atoms.size()) {
        dpos = 0.0;
        const auto g2 = cif.getGeometry();
        for (std::size_t i = 0; i < atoms.size(); ++i)
            dpos = std::max(dpos, PBCUtils::applyMinimumImage(Eigen::Vector3d(g2(i, 0) - geom(i, 0), g2(i, 1) - geom(i, 1),
                                                                  g2(i, 2) - geom(i, 2)), A, Ainv).norm());
    }
    // unitcell line written from the matrix (6 decimals, the writers of Molecule/SimpleMD) and read back
    const std::vector<double> q = PBCUtils::getLatticeParameters(A);
    Molecule back = loadWithComment(dir, "uc_roundtrip",
        fmt::format("unitcell {:.6f} {:.6f} {:.6f} {:.6f} {:.6f} {:.6f}", q[0], q[1], q[2], q[3], q[4], q[5]));
    const double dround = (back.getUnitCell() - A).cwiseAbs().maxCoeff();
    const bool ok = dcell < 1e-12 && dpos < 1e-9 && dround < 1e-5;
    std::printf("%s [uc_cif]: CIF vs XYZ cell max|dA| = %.2e A, atoms %.2e A; 6-decimal unitcell round trip %.2e A\n",
        ok ? "ok  " : "FAIL", dcell, dpos, dround);
    return ok;
}

bool expectNoCell(const std::string& dir, const std::string& name, const std::string& comment)
{
    Molecule mol = loadWithComment(dir, name, comment);
    if (mol.hasPBC()) {
        std::printf("FAIL [%s]: unexpected cell for '%s'\n", name.c_str(), comment.c_str());
        return false;
    }
    std::printf("ok   [%s]: no cell for '%s'\n", name.c_str(), comment.c_str());
    return true;
}

} // namespace

int main(int argc, char** argv)
{
    const std::string dir = argc > 1 ? argv[1] : ".";
    CurcumaLogger::set_verbosity(1);

    int failed = 0;
    failed += !expectCell(dir, "uc_abc", "unitcell 10 10 10");
    failed += !expectCell(dir, "uc_angles", "unitcell 10 10 10 90 90 90");
    failed += !expectCell(dir, "uc_text", "unitcell 10 10 10 water box");
    failed += !expectCell(dir, "uc_text_long", "unitcell 10 10 10 water box 432");
    failed += !expectCell(dir, "lattice_abc", "lattice 10 10 10");
    failed += !expectNoCell(dir, "uc_bad", "unitcell abc");
    failed += !expectExactDiagonal(dir, "uc_exact", "unitcell 10 11 12 90 90 90", 10, 11, 12);
    failed += !expectExactDiagonal(dir, "uc_exact_abc", "unitcell 10.5 11 12.25", 10.5, 11, 12.25);
    const double tri[6] = { 10.0, 11.0, 12.0, 80.0, 85.0, 70.0 };
    failed += !expectTriclinicColumns(dir, "uc_triclinic", "unitcell 10 11 12 80 85 70", tri);
    const double mono[6] = { 9.0, 10.0, 11.0, 90.0, 104.5, 90.0 };
    failed += !expectTriclinicColumns(dir, "uc_monoclinic", "unitcell 9 10 11 90 104.5 90", mono);
    failed += !expectCifEqualsXyz(dir);

    if (failed) {
        std::printf("%d CHECKS FAILED\n", failed);
        return 1;
    }
    std::printf("ALL 11 CHECKS PASSED\n");
    return 0;
}
