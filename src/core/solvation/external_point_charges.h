/*
 * <External point charges for the native xTB SCF>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026): electrostatic embedding for gfn1-in-gfnff / gfn2-in-gfnff (docs/HYBRID_QM_FF.md).
 */

#pragma once

#include "src/core/solvation/implicit_solvation.h"

#include <cmath>
#include <stdexcept>

/**
 * @brief Fixed external point charges Q_c at R_c acting on the xTB atomic charges q_A.
 *
 * Energy E = sum_A q_A V_A with V_A = sum_c Q_c / |r_A - R_c| (atomic units, plain Coulomb; no damping, so charges that
 * come very close to a QM atom over-polarise it). It uses the ImplicitSolvationModel slot of the SCF: the potential
 * shift is v_A = dE/dq_A = V_A, linear in q, and the nuclear gradient at fixed q is -q_A Q_c (r_A - R_c) / r^3 on the
 * QM atoms (the Mulliken response is carried by the overlap-derivative term, which reads the same potential). The
 * gradient on the external charges is the negative of the force on them and is kept in @ref chargeGradient (Eh/Bohr).
 * The charges Q_c are constants: no dQ/dR response, so the energy is a conservative function of the positions.
 * Not combinable with an implicit solvent; closed and open shell, CPU only.
 */
class ExternalPointCharges final : public ImplicitSolvationModel {
public:
    /// Set the charges: positions in Bohr (M x 3) and charges in e (M).
    void setCharges(const Matrix& xyz_bohr, const Vector& q)
    {
        if (xyz_bohr.rows() != q.size() || (xyz_bohr.size() > 0 && xyz_bohr.cols() != 3))
            throw std::runtime_error("ExternalPointCharges: positions (M x 3) and charges (M) do not match");
        m_R = xyz_bohr;
        m_Q = q;
        m_grad_c = Matrix::Zero(m_R.rows(), 3);
    }
    int count() const { return static_cast<int>(m_Q.size()); }
    /// Gradient on the external charges from the last addGradient(), Eh/Bohr (M x 3).
    const Matrix& chargeGradient() const { return m_grad_c; }

    bool init(const std::vector<int>&, const std::string&, const std::string&) override { return true; }

    void update(const std::vector<int>&, const Matrix& xyz_bohr) override
    {
        const int n = static_cast<int>(xyz_bohr.rows());
        m_V = Vector::Zero(n);
        for (int a = 0; a < n; ++a)
            for (int c = 0; c < m_Q.size(); ++c) {
                const double r = std::sqrt((xyz_bohr.row(a) - m_R.row(c)).squaredNorm());
                if (r < 1e-8) throw std::runtime_error("ExternalPointCharges: a point charge lies on a QM atom");
                m_V(a) += m_Q(c) / r;
            }
    }

    void addPotential(const Vector&, Vector& v_at) const override
    {
        if (m_V.size() == v_at.size()) v_at += m_V;
    }

    double energy(const Vector& q_at) const override { return m_V.size() == q_at.size() ? q_at.dot(m_V) : 0.0; }

    void addGradient(const std::vector<int>&, const Matrix& xyz_bohr, const Vector& q_at, Matrix& gradient) override
    {
        m_grad_c = Matrix::Zero(m_R.rows(), 3);
        for (int a = 0; a < xyz_bohr.rows(); ++a)
            for (int c = 0; c < m_Q.size(); ++c) {
                const Eigen::RowVector3d d = xyz_bohr.row(a) - m_R.row(c);
                const double r = std::sqrt(d.squaredNorm());
                const Eigen::RowVector3d g = -q_at(a) * m_Q(c) * d / (r * r * r);   // dE/dr_A
                gradient.row(a) += g;
                m_grad_c.row(c) -= g;
            }
    }

private:
    Matrix m_R;              ///< M x 3, Bohr
    Vector m_Q;              ///< M, e
    Vector m_V;              ///< potential at the QM atoms
    Matrix m_grad_c;         ///< gradient on the charges
};
