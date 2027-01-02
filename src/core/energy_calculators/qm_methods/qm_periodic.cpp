/*
 * <Native QM engine -- periodic Gamma-point integrals (orthorhombic cell), QM_PERIODIC P2>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Formulation and literature: qm_periodic.h and docs/QM_PERIODIC_2026-11.md (P1 decision: PySCF's range-separated
 * GDF with exxdiv = 'ewald').
 *
 * Building blocks (Helgaker, Jorgensen, Olsen, ch. 9.5 and 9.9):
 *   - a primitive charge distribution (product of two primitives, or one auxiliary primitive) is expanded in Hermite
 *     Gaussians: Omega(r) = sum_tuv h_tuv Lambda_tuv(r; p, P), Lambda_tuv = d^t/dPx^t d^u/dPy^u d^v/dPz^v e^{-p|r-P|^2};
 *   - the Coulomb interaction of two such distributions is
 *       (Omega_a | 1/r | Omega_b) = 2 pi^{5/2} / (p q sqrt(p+q)) sum_tuv sum_tau h^a_tuv (-1)^{tau+nu+phi}
 *                                    h^b_{tau nu phi} R_{t+tau, u+nu, v+phi}(alpha, P - Q),  alpha = pq/(p+q),
 *     with R built from the Boys functions F_n(alpha R^2);
 *   - erf(omega r)/r replaces alpha by alpha_w = alpha omega^2 / (alpha + omega^2) and multiplies by
 *     sqrt(alpha_w / alpha) (Gill, Adamson 1996); erfc = full - erf;
 *   - the Fourier transform of a Hermite Gaussian is (pi/p)^{3/2} e^{-G^2/4p} e^{-i G P} (-iG_x)^t (-iG_y)^u (-iG_z)^v.
 * The periodic kernel v (qm_periodic.h) = real-space erfc lattice sum + reciprocal sum of the erf part (G != 0)
 * - pi/(omega^2 V) times the product of the two charges.
 *
 * Threading: every loop writes only the rows of its own outer index (home orbital shell, aux shell), so each matrix
 * element is accumulated by one thread in a fixed order: the result does not depend on the thread count.
 *
 * Claude Generated (Nov 2026). AI-generated, machine-tested against PySCF 2.14.
 *
 * This program is free software under GPL-3.0
 */

#include "qm_periodic.h"
#include "src/core/blas_threads.h"

#include "qm_citations.h"
#include "qm_engine.h"
#include "qm_integrals.hpp"  // qmint::boysFunction
#include "qm_xc_kernels.h"   // qmgrid::kern::beckeIterate
#include "src/core/curcuma_logger.h"
#include "src/core/gpu_fallback.h"
#include "src/core/energy_calculators/gpu_plugin.h"  // QM_PERIODIC GPU: createQmPbcRecip
#include "src/core/units.h"
#include "src/core/energy_calculators/qm_methods/qm_basis_embedded.h"

#include <fmt/format.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <complex>
#include <functional>
#include <cstdio>
#include <cstring>
#include <map>

namespace qmpbc {

namespace {

constexpr double kPi = 3.14159265358979323846264338327950288;

// ---------------------------------------------------------------------------------------------------------------
// 1D Hermite expansion coefficients E^{ij}_t of x_A^i x_B^j e^{-a x_A^2 - b x_B^2} (Helgaker 9.5.6/9.5.7)
// ---------------------------------------------------------------------------------------------------------------
struct Herm1D {
    int la = 0, lb = 0, tm = 0;
    std::vector<double> E;  // [(i * (lb + 1) + j) * (tm + 1) + t]
    double operator()(int i, int j, int t) const
    {
        if (i < 0 || j < 0 || t < 0 || t > i + j) return 0.0;
        return E[((size_t)i * (lb + 1) + j) * (tm + 1) + t];
    }
};

/// XAB = A - B along the axis; b = 0 gives the expansion of a single Gaussian of exponent a (mu = 0, E^{00}_0 = 1).
void hermite1D(int la, int lb, double a, double b, double XAB, Herm1D& H)
{
    H.la = la;
    H.lb = lb;
    H.tm = la + lb;
    H.E.assign((size_t)(la + 1) * (lb + 1) * (H.tm + 1), 0.0);
    const double p = a + b, mu = a * b / p, XPA = -b / p * XAB, XPB = a / p * XAB, g = 0.5 / p;
    auto ref = [&](int i, int j, int t) -> double& { return H.E[((size_t)i * (lb + 1) + j) * (H.tm + 1) + t]; };
    ref(0, 0, 0) = std::exp(-mu * XAB * XAB);
    for (int i = 1; i <= la; ++i)
        for (int t = 0; t <= i; ++t) ref(i, 0, t) = g * H(i - 1, 0, t - 1) + XPA * H(i - 1, 0, t) + (t + 1) * H(i - 1, 0, t + 1);
    for (int j = 1; j <= lb; ++j)
        for (int i = 0; i <= la; ++i)
            for (int t = 0; t <= i + j; ++t)
                ref(i, j, t) = g * H(i, j - 1, t - 1) + XPB * H(i, j - 1, t) + (t + 1) * H(i, j - 1, t + 1);
}

// Hermite index tuples t+u+v <= L (fixed order) and the cube index of (t,u,v) in an (Lc+1)^3 table.
struct Simplex {
    std::vector<std::array<int, 3>> tuv;
};
const Simplex& simplex(int L)
{
    static std::vector<Simplex> cache = [] {
        std::vector<Simplex> c(33);
        for (int l = 0; l <= 32; ++l)
            for (int t = 0; t <= l; ++t)
                for (int u = 0; u <= l - t; ++u)
                    for (int v = 0; v <= l - t - u; ++v) c[l].tuv.push_back({ t, u, v });
        return c;
    }();
    return cache.at(L);
}
inline int cube(int L, int t, int u, int v) { return (t * (L + 1) + u) * (L + 1) + v; }

/// One primitive charge distribution in Hermite form: h[c * nh + k] for component c and simplex entry k of L.
struct Dist {
    double p = 0.0;
    double P[3] = { 0.0, 0.0, 0.0 };
    int L = 0;
    int nc = 0;
    std::vector<double> h;
};

/// A home orbital shell a with the image T of shell b: its primitive distributions (coefficients folded in).
struct ShellPairImage {
    int a = 0, b = 0;
    double T[3] = { 0.0, 0.0, 0.0 };
    double M[3] = { 0.0, 0.0, 0.0 };  ///< midpoint of A and B + T
    double half = 0.0;                ///< |A - (B + T)| / 2
    double pmin = 0.0;
    std::vector<Dist> d;
};

double maxAbs(const std::vector<std::vector<double>>& coef, size_t prim)
{
    double m = 0.0;
    for (const auto& c : coef) m = std::max(m, std::abs(c[prim]));
    return m;
}

/// Distributions of shell A (home) times shell B shifted by T; primitive pairs below thr dropped.
void pairDists(const qmri::Shell& A, const qmri::Shell& B, const double T[3], double thr, std::vector<Dist>& out)
{
    const double Bx = B.x + T[0], By = B.y + T[1], Bz = B.z + T[2];
    const double X = A.x - Bx, Y = A.y - By, Z = A.z - Bz, R2 = X * X + Y * Y + Z * Z;
    const int L = A.L + B.L;
    const Simplex& sx = simplex(L);
    const int nh = (int)sx.tuv.size();
    const int na = (int)A.lmn.size(), nb = (int)B.lmn.size();
    Herm1D Ex, Ey, Ez;
    for (size_t ia = 0; ia < A.exps.size(); ++ia)
        for (size_t ib = 0; ib < B.exps.size(); ++ib) {
            const double a = A.exps[ia], b = B.exps[ib], p = a + b, mu = a * b / p;
            const double K = std::exp(-mu * R2);
            if (K * maxAbs(A.coef, ia) * maxAbs(B.coef, ib) * std::pow(kPi / p, 1.5) < thr) continue;
            hermite1D(A.L, B.L, a, b, X, Ex);
            hermite1D(A.L, B.L, a, b, Y, Ey);
            hermite1D(A.L, B.L, a, b, Z, Ez);
            Dist d;
            d.p = p;
            d.P[0] = (a * A.x + b * Bx) / p;
            d.P[1] = (a * A.y + b * By) / p;
            d.P[2] = (a * A.z + b * Bz) / p;
            d.L = L;
            d.nc = na * nb;
            d.h.assign((size_t)d.nc * nh, 0.0);
            for (int ca = 0; ca < na; ++ca)
                for (int cb = 0; cb < nb; ++cb) {
                    const double c = A.coef[ca][ia] * B.coef[cb][ib];
                    const auto& la = A.lmn[ca];
                    const auto& lb = B.lmn[cb];
                    double* h = &d.h[(size_t)(ca * nb + cb) * nh];
                    for (int k = 0; k < nh; ++k) {
                        const auto& e = sx.tuv[k];
                        h[k] = c * Ex(la[0], lb[0], e[0]) * Ey(la[1], lb[1], e[1]) * Ez(la[2], lb[2], e[2]);
                    }
                }
            out.push_back(std::move(d));
        }
}

/// Distributions of one auxiliary shell (one per primitive).
std::vector<Dist> auxDists(const qmri::Shell& C)
{
    std::vector<Dist> out;
    const Simplex& sx = simplex(C.L);
    const int nh = (int)sx.tuv.size(), nc = (int)C.lmn.size();
    Herm1D E;
    for (size_t ic = 0; ic < C.exps.size(); ++ic) {
        hermite1D(C.L, 0, C.exps[ic], 0.0, 0.0, E);  // same table for x, y, z (one centre)
        Dist d;
        d.p = C.exps[ic];
        d.P[0] = C.x;
        d.P[1] = C.y;
        d.P[2] = C.z;
        d.L = C.L;
        d.nc = nc;
        d.h.assign((size_t)nc * nh, 0.0);
        for (int c = 0; c < nc; ++c)
            for (int k = 0; k < nh; ++k) {
                const auto& e = sx.tuv[k];
                d.h[(size_t)c * nh + k] = C.coef[c][ic] * E(C.lmn[c][0], 0, e[0]) * E(C.lmn[c][1], 0, e[1]) * E(C.lmn[c][2], 0, e[2]);
            }
        out.push_back(std::move(d));
    }
    return out;
}

// ---------------------------------------------------------------------------------------------------------------
// Hermite Coulomb tables R_tuv(alpha, X, Y, Z) (Helgaker 9.9.18-9.9.20), cube layout of side L+1
// ---------------------------------------------------------------------------------------------------------------
struct RWork {
    std::vector<double> F, cur, prev;
};

/// R[cube(L,t,u,v)] for t+u+v <= L; R^n_000 = (-2 alpha)^n F_n(alpha R^2), level n from level n+1.
void hermiteR(int L, double alpha, double X, double Y, double Z, std::vector<double>& R, RWork& w)
{
    const size_t cs = (size_t)(L + 1) * (L + 1) * (L + 1);
    w.cur.assign(cs, 0.0);
    w.prev.assign(cs, 0.0);
    qmint::boysFunction(L, alpha * (X * X + Y * Y + Z * Z), w.F);
    double m2a = 1.0;
    std::vector<double> fac(L + 1);
    for (int n = 0; n <= L; ++n) {
        fac[n] = m2a * w.F[n];
        m2a *= -2.0 * alpha;
    }
    for (int n = L; n >= 0; --n) {
        std::swap(w.cur, w.prev);  // prev = level n+1
        const int lmax = L - n;
        for (const auto& e : simplex(lmax).tuv) {
            const int t = e[0], u = e[1], v = e[2];
            double r;
            if (t > 0)
                r = (t > 1 ? (t - 1) * w.prev[cube(L, t - 2, u, v)] : 0.0) + X * w.prev[cube(L, t - 1, u, v)];
            else if (u > 0)
                r = (u > 1 ? (u - 1) * w.prev[cube(L, 0, u - 2, v)] : 0.0) + Y * w.prev[cube(L, 0, u - 1, v)];
            else if (v > 0)
                r = (v > 1 ? (v - 1) * w.prev[cube(L, 0, 0, v - 2)] : 0.0) + Z * w.prev[cube(L, 0, 0, v - 1)];
            else
                r = fac[n];
            w.cur[cube(L, t, u, v)] = r;
        }
    }
    R.swap(w.cur);
    w.cur.assign(cs, 0.0);
}

enum class Kernel { Full, Erfc };

struct KWork {
    RWork rw;
    std::vector<double> R1, R2, M;
};

/// Kernel table for the pair (p, q) at separation PQ: Full: pref R(alpha); Erfc: pref [R(alpha) - s R(alpha_w)].
/// q <= 0 means a point charge (alpha = p, pref = 2 pi / p).
void kernelTable(Kernel k, double omega, double p, double q, const double PQ[3], int L, KWork& w, std::vector<double>& R)
{
    double alpha, pref;
    if (q > 0.0) {
        alpha = p * q / (p + q);
        pref = 2.0 * std::pow(kPi, 2.5) / (p * q * std::sqrt(p + q));
    } else {
        alpha = p;
        pref = 2.0 * kPi / p;
    }
    hermiteR(L, alpha, PQ[0], PQ[1], PQ[2], w.R1, w.rw);
    R.assign(w.R1.size(), 0.0);
    if (k == Kernel::Full) {
        for (size_t i = 0; i < R.size(); ++i) R[i] = pref * w.R1[i];
        return;
    }
    const double aw = alpha * omega * omega / (alpha + omega * omega), s = std::sqrt(aw / alpha);
    hermiteR(L, aw, PQ[0], PQ[1], PQ[2], w.R2, w.rw);
    for (size_t i = 0; i < R.size(); ++i) R[i] = pref * (w.R1[i] - s * w.R2[i]);
}

/// out[cb * dk.nc + ck] += (db_cb | kernel | dk_ck), ket shifted by Tk.
void distDist(Kernel k, double omega, const Dist& db, const Dist& dk, const double Tk[3], double* out, KWork& w)
{
    const double PQ[3] = { db.P[0] - dk.P[0] - Tk[0], db.P[1] - dk.P[1] - Tk[1], db.P[2] - dk.P[2] - Tk[2] };
    const int L = db.L + dk.L;
    std::vector<double> R;
    kernelTable(k, omega, db.p, dk.p, PQ, L, w, R);
    const auto& sb = simplex(db.L).tuv;
    const auto& sk = simplex(dk.L).tuv;
    const int nb = (int)sb.size(), nk = (int)sk.size();
    // M[kb][ck] = sum_k (-1)^{tau+nu+phi} hk[ck][k] R[tb + tk]
    w.M.assign((size_t)nb * dk.nc, 0.0);
    for (int ib = 0; ib < nb; ++ib) {
        const auto& eb = sb[ib];
        for (int ik = 0; ik < nk; ++ik) {
            const auto& ek = sk[ik];
            const double r = ((ek[0] + ek[1] + ek[2]) & 1 ? -1.0 : 1.0) * R[cube(L, eb[0] + ek[0], eb[1] + ek[1], eb[2] + ek[2])];
            if (r == 0.0) continue;
            for (int ck = 0; ck < dk.nc; ++ck) w.M[(size_t)ib * dk.nc + ck] += r * dk.h[(size_t)ck * nk + ik];
        }
    }
    for (int cb = 0; cb < db.nc; ++cb) {
        const double* hb = &db.h[(size_t)cb * nb];
        for (int ib = 0; ib < nb; ++ib) {
            const double x = hb[ib];
            if (x == 0.0) continue;
            const double* m = &w.M[(size_t)ib * dk.nc];
            for (int ck = 0; ck < dk.nc; ++ck) out[(size_t)cb * dk.nc + ck] += x * m[ck];
        }
    }
}

/// G2 (Claude Generated, Dec 2026): sum_ck gw_r[ck] (db_{r,d} | kernel | dk_ck) for every pair row r (nrow rows of six
/// derivative components d, db.nc = 6 nrow) without forming the full block: v_r[ib] = sum_ck M[ib][ck] gw_r[ck] first.
/// gw(r) points to the aux weights of row r (dk.nc entries); sAB[r * 6 + d] receives the sums.
void distDistContract(Kernel k, double omega, const Dist& db, const Dist& dk, const double Tk[3], int nrow,
                      const std::function<const double*(int)>& gw, double* sAB, KWork& w)
{
    const double PQ[3] = { db.P[0] - dk.P[0] - Tk[0], db.P[1] - dk.P[1] - Tk[1], db.P[2] - dk.P[2] - Tk[2] };
    const int L = db.L + dk.L;
    std::vector<double> R;
    kernelTable(k, omega, db.p, dk.p, PQ, L, w, R);
    const auto& sb = simplex(db.L).tuv;
    const auto& sk = simplex(dk.L).tuv;
    const int nb = (int)sb.size(), nk = (int)sk.size();
    w.M.assign((size_t)nb * dk.nc, 0.0);
    for (int ib = 0; ib < nb; ++ib) {
        const auto& eb = sb[ib];
        for (int ik = 0; ik < nk; ++ik) {
            const auto& ek = sk[ik];
            const double r = ((ek[0] + ek[1] + ek[2]) & 1 ? -1.0 : 1.0) * R[cube(L, eb[0] + ek[0], eb[1] + ek[1], eb[2] + ek[2])];
            if (r == 0.0) continue;
            for (int ck = 0; ck < dk.nc; ++ck) w.M[(size_t)ib * dk.nc + ck] += r * dk.h[(size_t)ck * nk + ik];
        }
    }
    std::vector<double> v(nb);
    for (int r = 0; r < nrow; ++r) {
        const double* g = gw(r);
        for (int ib = 0; ib < nb; ++ib) {
            const double* m = &w.M[(size_t)ib * dk.nc];
            double t = 0.0;
            for (int ck = 0; ck < dk.nc; ++ck) t += m[ck] * g[ck];
            v[ib] = t;
        }
        for (int d = 0; d < 6; ++d) {
            const double* hb = &db.h[(size_t)(r * 6 + d) * nb];
            double t = 0.0;
            for (int ib = 0; ib < nb; ++ib) t += hb[ib] * v[ib];
            sAB[r * 6 + d] += t;
        }
    }
}

/// out[cb] += (db_cb | kernel | point charge at C)  (unit charge)
void distPoint(Kernel k, double omega, const Dist& db, const double C[3], double* out, KWork& w)
{
    const double PQ[3] = { db.P[0] - C[0], db.P[1] - C[1], db.P[2] - C[2] };
    std::vector<double> R;
    kernelTable(k, omega, db.p, 0.0, PQ, db.L, w, R);
    const auto& sb = simplex(db.L).tuv;
    const int nb = (int)sb.size();
    for (int cb = 0; cb < db.nc; ++cb) {
        double s = 0.0;
        for (int ib = 0; ib < nb; ++ib) s += db.h[(size_t)cb * nb + ib] * R[cube(db.L, sb[ib][0], sb[ib][1], sb[ib][2])];
        out[cb] += s;
    }
}

/// Lattice vectors T (orthorhombic) with |D - T| <= R, D a displacement; fixed order (nx, ny, nz ascending).
std::vector<std::array<double, 3>> images(const Cell& cell, const double D[3], double R)
{
    std::vector<std::array<double, 3>> out;
    int lo[3], hi[3];
    for (int k = 0; k < 3; ++k) {
        lo[k] = (int)std::ceil((D[k] - R) / cell.L[k]);
        hi[k] = (int)std::floor((D[k] + R) / cell.L[k]);
    }
    for (int nx = lo[0]; nx <= hi[0]; ++nx)
        for (int ny = lo[1]; ny <= hi[1]; ++ny)
            for (int nz = lo[2]; nz <= hi[2]; ++nz) {
                const double T[3] = { nx * cell.L[0], ny * cell.L[1], nz * cell.L[2] };
                const double dx = D[0] - T[0], dy = D[1] - T[1], dz = D[2] - T[2];
                if (dx * dx + dy * dy + dz * dz <= R * R) out.push_back({ T[0], T[1], T[2] });
            }
    return out;
}

/// Number of cartesian functions and the offsets of a shell list.
int cartesianOffsets(const std::vector<qmri::Shell>& sh, std::vector<int>& off)
{
    off.resize(sh.size());
    int n = 0;
    for (size_t i = 0; i < sh.size(); ++i) {
        off[i] = n;
        n += (int)sh[i].lmn.size();
    }
    return n;
}

double minExp(const qmri::Shell& s) { return *std::min_element(s.exps.begin(), s.exps.end()); }

/// Overlap and kinetic block of shell A (home) and shell B shifted by T, added into S, Tk (cartesian, flat offsets).
void overlapKinetic(const qmri::Shell& A, const qmri::Shell& B, const double T[3], int oa, int ob, double thr, Matrix& S,
                    Matrix& Tk)
{
    const double X = A.x - B.x - T[0], Y = A.y - B.y - T[1], Z = A.z - B.z - T[2];
    const double R2 = X * X + Y * Y + Z * Z;
    Herm1D Ex, Ey, Ez;
    for (size_t ia = 0; ia < A.exps.size(); ++ia)
        for (size_t ib = 0; ib < B.exps.size(); ++ib) {
            const double a = A.exps[ia], b = B.exps[ib], p = a + b, mu = a * b / p;
            if (std::exp(-mu * R2) * maxAbs(A.coef, ia) * maxAbs(B.coef, ib) * std::pow(kPi / p, 1.5) * (1.0 + 4.0 * b * b) < thr)
                continue;
            hermite1D(A.L, B.L + 2, a, b, X, Ex);
            hermite1D(A.L, B.L + 2, a, b, Y, Ey);
            hermite1D(A.L, B.L + 2, a, b, Z, Ez);
            const double sp = std::sqrt(kPi / p);
            auto s1 = [&](const Herm1D& E, int i, int j) { return j < 0 ? 0.0 : E(i, j, 0) * sp; };
            auto t1 = [&](const Herm1D& E, int i, int j) {
                return -0.5 * (j * (j - 1) * s1(E, i, j - 2) - 2.0 * b * (2 * j + 1) * s1(E, i, j) + 4.0 * b * b * s1(E, i, j + 2));
            };
            for (size_t ca = 0; ca < A.lmn.size(); ++ca)
                for (size_t cb = 0; cb < B.lmn.size(); ++cb) {
                    const auto& la = A.lmn[ca];
                    const auto& lb = B.lmn[cb];
                    const double c = A.coef[ca][ia] * B.coef[cb][ib];
                    const double sx = s1(Ex, la[0], lb[0]), sy = s1(Ey, la[1], lb[1]), sz = s1(Ez, la[2], lb[2]);
                    S(oa + ca, ob + cb) += c * sx * sy * sz;
                    Tk(oa + ca, ob + cb) += c * (t1(Ex, la[0], lb[0]) * sy * sz + sx * t1(Ey, la[1], lb[1]) * sz + sx * sy * t1(Ez, la[2], lb[2]));
                }
        }
}

/// Reciprocal vectors of the half space (G and -G give complex conjugate terms) with |G| <= Gmax.
std::vector<std::array<double, 3>> halfSpaceG(const Cell& cell, double Gmax)
{
    std::vector<std::array<double, 3>> out;
    const double b[3] = { 2.0 * kPi / cell.L[0], 2.0 * kPi / cell.L[1], 2.0 * kPi / cell.L[2] };
    const int n[3] = { (int)std::floor(Gmax / b[0]), (int)std::floor(Gmax / b[1]), (int)std::floor(Gmax / b[2]) };
    for (int i = 0; i <= n[0]; ++i)
        for (int j = -n[1]; j <= n[1]; ++j)
            for (int k = -n[2]; k <= n[2]; ++k) {
                if (i == 0 && (j < 0 || (j == 0 && k <= 0))) continue;  // half space, G = 0 excluded
                const double G[3] = { i * b[0], j * b[1], k * b[2] };
                if (G[0] * G[0] + G[1] * G[1] + G[2] * G[2] <= Gmax * Gmax) out.push_back({ G[0], G[1], G[2] });
            }
    return out;
}

/// Fourier transform of every component of a distribution at G, added (Re, Im) into re[c], im[c].
void distFT(const Dist& d, const double G[3], double* re, double* im, int stride)
{
    const double G2 = G[0] * G[0] + G[1] * G[1] + G[2] * G[2];
    const double amp = std::pow(kPi / d.p, 1.5) * std::exp(-G2 / (4.0 * d.p));
    const double ph = -(G[0] * d.P[0] + G[1] * d.P[1] + G[2] * d.P[2]);
    const std::complex<double> base = amp * std::complex<double>(std::cos(ph), std::sin(ph));
    // (-i G)^t per axis
    std::complex<double> pw[3][17];
    for (int ax = 0; ax < 3; ++ax) {
        pw[ax][0] = 1.0;
        for (int t = 1; t <= d.L; ++t) pw[ax][t] = pw[ax][t - 1] * std::complex<double>(0.0, -G[ax]);
    }
    const auto& sx = simplex(d.L).tuv;
    const int nh = (int)sx.size();
    std::complex<double> poly[1024];
    for (int k = 0; k < nh; ++k) poly[k] = pw[0][sx[k][0]] * pw[1][sx[k][1]] * pw[2][sx[k][2]];
    for (int c = 0; c < d.nc; ++c) {
        std::complex<double> s = 0.0;
        const double* h = &d.h[(size_t)c * nh];
        for (int k = 0; k < nh; ++k) s += h[k] * poly[k];
        s *= base;
        re[(size_t)c * stride] += s.real();
        im[(size_t)c * stride] += s.imag();
    }
}

double msSince(std::chrono::steady_clock::time_point t0)
{
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
}

}  // namespace

// =================================================================================================================
// Ewald sums of point charges and the Madelung constant
// =================================================================================================================

double ewaldEnergy(const std::vector<double>& q, const Matrix& pos, const Cell& cell, double precision)
{
    const double V = cell.volume();
    const double eta = std::sqrt(kPi) / std::cbrt(V);
    const double lnp = std::log(1.0 / precision);
    const double rc = std::sqrt(lnp) / eta + 1.0, gc = 2.0 * eta * std::sqrt(lnp) + 0.5;
    const int n = (int)q.size();
    double qsum = 0.0, q2 = 0.0;
    for (double x : q) {
        qsum += x;
        q2 += x * x;
    }
    double e_real = 0.0;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            const double D[3] = { pos(i, 0) - pos(j, 0), pos(i, 1) - pos(j, 1), pos(i, 2) - pos(j, 2) };
            for (const auto& T : images(cell, D, rc)) {
                const double dx = D[0] - T[0], dy = D[1] - T[1], dz = D[2] - T[2];
                const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
                if (r < 1e-12) continue;  // the charge itself
                e_real += 0.5 * q[i] * q[j] * std::erfc(eta * r) / r;
            }
        }
    double e_rec = 0.0;
    for (const auto& G : halfSpaceG(cell, gc)) {
        const double G2 = G[0] * G[0] + G[1] * G[1] + G[2] * G[2];
        double sr = 0.0, si = 0.0;
        for (int i = 0; i < n; ++i) {
            const double ph = G[0] * pos(i, 0) + G[1] * pos(i, 1) + G[2] * pos(i, 2);
            sr += q[i] * std::cos(ph);
            si += q[i] * std::sin(ph);
        }
        e_rec += 2.0 * (2.0 * kPi / V) * std::exp(-G2 / (4.0 * eta * eta)) / G2 * (sr * sr + si * si);  // +G and -G
    }
    const double e_self = -eta / std::sqrt(kPi) * q2;
    const double e_bg = -kPi * qsum * qsum / (2.0 * eta * eta * V);
    return e_real + e_rec + e_self + e_bg;
}

double madelungConstant(const Cell& cell, double precision)
{
    Matrix origin = Matrix::Zero(1, 3);
    return -2.0 * ewaldEnergy({ 1.0 }, origin, cell, precision);
}

// =================================================================================================================
// Vacuum test hook (no images, full 1/r)
// =================================================================================================================

void vacuumBlocks(const std::vector<GTO::Orbital>& basis, const std::vector<qmri::Shell>& aux, const std::vector<int>& Z,
                  const Matrix& pos, Matrix& S, Matrix& T, Matrix& V, Matrix& j2c, Matrix& j3c)
{
    const std::vector<qmri::Shell> osh = qmri::orbitalShells(basis);
    std::vector<int> oo, ao;
    const int nc = cartesianOffsets(osh, oo), na = cartesianOffsets(aux, ao);
    S = Matrix::Zero(nc, nc);
    T = Matrix::Zero(nc, nc);
    V = Matrix::Zero(nc, nc);
    j2c = Matrix::Zero(na, na);
    j3c = Matrix::Zero(na, (Eigen::Index)nc * nc);
    const double T0[3] = { 0.0, 0.0, 0.0 };
    KWork w;
    std::vector<double> buf;
    for (size_t a = 0; a < osh.size(); ++a)
        for (size_t b = 0; b < osh.size(); ++b) {
            overlapKinetic(osh[a], osh[b], T0, oo[a], oo[b], 0.0, S, T);
            std::vector<Dist> d;
            pairDists(osh[a], osh[b], T0, 0.0, d);
            const int nA = (int)osh[a].lmn.size(), nB = (int)osh[b].lmn.size();
            for (const Dist& x : d) {
                for (size_t A = 0; A < Z.size(); ++A) {
                    const double C[3] = { pos(A, 0), pos(A, 1), pos(A, 2) };
                    buf.assign(x.nc, 0.0);
                    distPoint(Kernel::Full, 0.0, x, C, buf.data(), w);
                    for (int ca = 0; ca < nA; ++ca)
                        for (int cb = 0; cb < nB; ++cb) V(oo[a] + ca, oo[b] + cb) -= Z[A] * buf[ca * nB + cb];
                }
                for (size_t c = 0; c < aux.size(); ++c)
                    for (const Dist& y : auxDists(aux[c])) {
                        buf.assign((size_t)x.nc * y.nc, 0.0);
                        distDist(Kernel::Full, 0.0, x, y, T0, buf.data(), w);
                        for (int ca = 0; ca < nA; ++ca)
                            for (int cb = 0; cb < nB; ++cb)
                                for (int cc = 0; cc < y.nc; ++cc)
                                    j3c(ao[c] + cc, (Eigen::Index)(oo[a] + ca) * nc + oo[b] + cb) += buf[(size_t)(ca * nB + cb) * y.nc + cc];
                    }
            }
        }
    for (size_t c = 0; c < aux.size(); ++c)
        for (size_t e = 0; e < aux.size(); ++e)
            for (const Dist& x : auxDists(aux[c]))
                for (const Dist& y : auxDists(aux[e])) {
                    buf.assign((size_t)x.nc * y.nc, 0.0);
                    distDist(Kernel::Full, 0.0, x, y, T0, buf.data(), w);
                    for (int i = 0; i < x.nc; ++i)
                        for (int k = 0; k < y.nc; ++k) j2c(ao[c] + i, ao[e] + k) += buf[(size_t)i * y.nc + k];
                }
}

// =================================================================================================================
// The periodic system
// =================================================================================================================

bool buildSystem(const std::vector<GTO::Orbital>& basis, const Matrix& Q, const std::vector<qmri::Shell>& aux,
                 bool spherical_aux, const std::vector<int>& Z, const Matrix& pos, const Cell& cell, const Options& opt,
                 System& out, std::string& why, bool keep_raw)
{
    const auto t0 = std::chrono::steady_clock::now();
    out = System();
    for (int k = 0; k < 3; ++k)
        if (!(cell.L[k] > 0.0)) {
            why = "periodic QM: cell edge lengths must be positive";
            return false;
        }
    const double V = cell.volume(), thr = opt.precision, lnp = std::log(1.0 / thr);
    if (!(thr > 0.0) || thr >= 1e-4) {
        why = "periodic QM: precision must be in (0, 1e-4)";
        return false;
    }
    if (opt.packed) return buildSystemPacked(basis, Q, aux, spherical_aux, Z, pos, cell, opt, out, why, keep_raw);  // T1
    const std::vector<qmri::Shell> osh = qmri::orbitalShells(basis);
    std::vector<int> oo, ao;
    const int nc = cartesianOffsets(osh, oo), nac = cartesianOffsets(aux, ao);
    // omega <= 0: automatic. Real-space work grows like (1/omega)^3 images per pair and the aux count per cell, the
    // reciprocal work like omega^3 V; balancing both gives omega ~ (n_aux / V^2)^(1/6). The prefactor 1.7 is the
    // measured optimum of four cells (water 8 and 12 A, a water dimer in 5 x 5.5 x 6 A, a 2x2x2 water supercell,
    // docs/QM_PERIODIC_2026-11.md P2); the energy does not depend on omega.
    const double w = opt.omega > 0.0 ? opt.omega : std::clamp(1.7 * std::pow((double)nac / (V * V), 1.0 / 6.0), 0.1, 1.0);
    out.omega = w;
    const int nsh = (int)osh.size(), nash = (int)aux.size();
    const int threads = std::max(1, opt.threads);
    for (const auto& s : osh)
        if (s.L > 4) {
            why = "periodic QM: orbital shells above g are not supported";
            return false;
        }

    // ---- 1. orbital shell pairs over the lattice (home shell a, image T of shell b) ----
    // Gaussian product prefactor exp(-mu |A - B - T|^2) with the most diffuse primitives decides the images.
    std::vector<std::vector<ShellPairImage>> pairs(nsh);
    Matrix Sc = Matrix::Zero(nc, nc), Tc = Matrix::Zero(nc, nc);
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (int a = 0; a < nsh; ++a) {
        const qmri::Shell& A = osh[a];
        for (int b = 0; b < nsh; ++b) {
            const qmri::Shell& B = osh[b];
            const double amin = minExp(A), bmin = minExp(B), mu = amin * bmin / (amin + bmin);
            const double Rp = std::sqrt((lnp + 8.0) / mu);  // +8: polynomial and contraction prefactors
            const double D[3] = { A.x - B.x, A.y - B.y, A.z - B.z };
            for (const auto& T : images(cell, D, Rp)) {
                overlapKinetic(A, B, T.data(), oo[a], oo[b], thr, Sc, Tc);
                ShellPairImage sp;
                sp.a = a;
                sp.b = b;
                for (int k = 0; k < 3; ++k) sp.T[k] = T[k];
                pairDists(A, B, T.data(), thr, sp.d);
                if (sp.d.empty()) continue;
                const double Bp[3] = { B.x + T[0], B.y + T[1], B.z + T[2] };
                const double Ap[3] = { A.x, A.y, A.z };
                double h2 = 0.0;
                for (int k = 0; k < 3; ++k) {
                    sp.M[k] = 0.5 * (Ap[k] + Bp[k]);
                    h2 += 0.25 * (Ap[k] - Bp[k]) * (Ap[k] - Bp[k]);
                }
                sp.half = std::sqrt(h2);
                sp.pmin = 1e300;
                for (const Dist& d : sp.d) sp.pmin = std::min(sp.pmin, d.p);
                pairs[a].push_back(std::move(sp));
            }
        }
    }
    for (const auto& v : pairs) out.pair_images += (long)v.size();

    std::vector<std::vector<Dist>> adist(nash);
    std::vector<double> amin(nash);
    for (int c = 0; c < nash; ++c) {
        adist[c] = auxDists(aux[c]);
        amin[c] = minExp(aux[c]);
    }
    const double w2inv = 1.0 / (w * w);

    // ---- 2. real-space erfc parts: (ij|P), V_ij, (P|Q) ----
    Matrix j3c = Matrix::Zero((Eigen::Index)nc * nc, nac);  // row i*nc+j (cartesian), column aux cartesian
    Matrix Vc = Matrix::Zero(nc, nc);
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (int a = 0; a < nsh; ++a) {
        KWork kw;
        std::vector<double> buf;
        const int nA = (int)osh[a].lmn.size();
        for (const ShellPairImage& sp : pairs[a]) {
            const int nB = (int)osh[sp.b].lmn.size();
            // aux images
            for (int c = 0; c < nash; ++c) {
                const double aw = 1.0 / (1.0 / sp.pmin + 1.0 / amin[c] + w2inv);
                const double Rc = std::sqrt((lnp + 8.0) / aw) + sp.half;
                const double D[3] = { sp.M[0] - aux[c].x, sp.M[1] - aux[c].y, sp.M[2] - aux[c].z };
                for (const auto& Tk : images(cell, D, Rc))
                    for (const Dist& x : sp.d)
                        for (const Dist& y : adist[c]) {
                            buf.assign((size_t)x.nc * y.nc, 0.0);
                            distDist(Kernel::Erfc, w, x, y, Tk.data(), buf.data(), kw);
                            for (int ca = 0; ca < nA; ++ca)
                                for (int cb = 0; cb < nB; ++cb) {
                                    double* row = &j3c((Eigen::Index)(oo[a] + ca) * nc + oo[sp.b] + cb, ao[c]);
                                    const double* src = &buf[(size_t)(ca * nB + cb) * y.nc];
                                    for (int cc = 0; cc < y.nc; ++cc) row[cc] += src[cc];
                                }
                        }
            }
            // nuclei
            for (int A = 0; A < (int)Z.size(); ++A) {
                if (Z[A] == 0) continue;
                const double aw = 1.0 / (1.0 / sp.pmin + w2inv);
                const double Rc = std::sqrt((lnp + 8.0) / aw) + sp.half;
                const double D[3] = { sp.M[0] - pos(A, 0), sp.M[1] - pos(A, 1), sp.M[2] - pos(A, 2) };
                for (const auto& Tk : images(cell, D, Rc)) {
                    const double C[3] = { pos(A, 0) + Tk[0], pos(A, 1) + Tk[1], pos(A, 2) + Tk[2] };
                    for (const Dist& x : sp.d) {
                        buf.assign(x.nc, 0.0);
                        distPoint(Kernel::Erfc, w, x, C, buf.data(), kw);
                        for (int ca = 0; ca < nA; ++ca)
                            for (int cb = 0; cb < nB; ++cb) Vc(oo[a] + ca, oo[sp.b] + cb) -= Z[A] * buf[ca * nB + cb];
                    }
                }
            }
        }
    }
    Matrix j2c = Matrix::Zero(nac, nac);
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (int c = 0; c < nash; ++c) {
        KWork kw;
        std::vector<double> buf;
        for (int e = 0; e < nash; ++e) {
            const double aw = 1.0 / (1.0 / amin[c] + 1.0 / amin[e] + w2inv);
            const double Rc = std::sqrt((lnp + 8.0) / aw);
            const double D[3] = { aux[c].x - aux[e].x, aux[c].y - aux[e].y, aux[c].z - aux[e].z };
            for (const auto& Tk : images(cell, D, Rc))
                for (const Dist& x : adist[c])
                    for (const Dist& y : adist[e]) {
                        buf.assign((size_t)x.nc * y.nc, 0.0);
                        distDist(Kernel::Erfc, w, x, y, Tk.data(), buf.data(), kw);
                        for (int i = 0; i < x.nc; ++i)
                            for (int k = 0; k < y.nc; ++k) j2c(ao[c] + i, ao[e] + k) += buf[(size_t)i * y.nc + k];
                    }
        }
    }
    const double t_real = msSince(t0);

    // ---- 3. reciprocal space: erf part at G != 0 (half space, weight 2) ----
    const double Gmax = 2.0 * w * std::sqrt(lnp + 4.0);
    const std::vector<std::array<double, 3>> Gv = halfSpaceG(cell, Gmax);
    out.gvectors = (long)Gv.size();
    const long npair = (long)nc * nc;
    const int nblk = (int)std::clamp<long>(200000000L / std::max(1L, npair * 16L), 16L, 512L);
    for (size_t g0 = 0; g0 < Gv.size(); g0 += nblk) {
        const int ng = (int)std::min<size_t>(nblk, Gv.size() - g0);
        // rows: [Re(G block) | Im(G block)]
        Matrix rp = Matrix::Zero(npair, 2 * ng), ra = Matrix::Zero(nac, 2 * ng), rn = Matrix::Zero(1, 2 * ng);
        std::vector<double> wt(ng);
        for (int g = 0; g < ng; ++g) {
            const auto& G = Gv[g0 + g];
            const double G2 = G[0] * G[0] + G[1] * G[1] + G[2] * G[2];
            wt[g] = 2.0 * 4.0 * kPi / (V * G2) * std::exp(-G2 / (4.0 * w * w));
            double sr = 0.0, si = 0.0;  // nuclear structure factor sum_A Z_A e^{-iGR}
            for (int A = 0; A < (int)Z.size(); ++A) {
                const double ph = -(G[0] * pos(A, 0) + G[1] * pos(A, 1) + G[2] * pos(A, 2));
                sr += Z[A] * std::cos(ph);
                si += Z[A] * std::sin(ph);
            }
            rn(0, g) = sr;
            rn(0, ng + g) = si;
        }
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
        for (int c = 0; c < nash; ++c)
            for (const Dist& y : adist[c])
                for (int g = 0; g < ng; ++g) distFT(y, Gv[g0 + g].data(), &ra(ao[c], g), &ra(ao[c], ng + g), 2 * ng);
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
        for (int a = 0; a < nsh; ++a) {
            const int nA = (int)osh[a].lmn.size();
            std::vector<double> re, im;
            for (const ShellPairImage& sp : pairs[a]) {
                const int nB = (int)osh[sp.b].lmn.size();
                for (const Dist& x : sp.d)
                    for (int g = 0; g < ng; ++g) {
                        re.assign(x.nc, 0.0);
                        im.assign(x.nc, 0.0);
                        distFT(x, Gv[g0 + g].data(), re.data(), im.data(), 1);
                        for (int ca = 0; ca < nA; ++ca)
                            for (int cb = 0; cb < nB; ++cb) {
                                const Eigen::Index r = (Eigen::Index)(oo[a] + ca) * nc + oo[sp.b] + cb;
                                rp(r, g) += re[ca * nB + cb];
                                rp(r, ng + g) += im[ca * nB + cb];
                            }
                    }
            }
        }
        // weight the pair side; Re(x conj y) = xr yr + xi yi
        Matrix rpw = rp, raw = ra;
        for (int g = 0; g < ng; ++g) {
            rpw.col(g) *= wt[g];
            rpw.col(ng + g) *= wt[g];
            raw.col(g) *= wt[g];
            raw.col(ng + g) *= wt[g];
        }
        j3c.noalias() += rpw * ra.transpose();
        j2c.noalias() += raw * ra.transpose();
        const Matrix vlr = rpw * rn.transpose();  // npair x 1
        for (int i = 0; i < nc; ++i)
            for (int j = 0; j < nc; ++j) Vc(i, j) -= vlr((Eigen::Index)i * nc + j, 0);
    }
    const double t_rec = msSince(t0) - t_real;

    // ---- 4. G = 0 components of the erfc part: - pi/(omega^2 V) q_1 q_2 ----
    Eigen::VectorXd qa = Eigen::VectorXd::Zero(nac);
    for (int c = 0; c < nash; ++c)
        for (const Dist& y : adist[c]) {
            const int nh = (int)simplex(y.L).tuv.size();
            for (int i = 0; i < y.nc; ++i) qa(ao[c] + i) += std::pow(kPi / y.p, 1.5) * y.h[(size_t)i * nh];
        }
    double ztot = 0.0;
    for (int z : Z) ztot += z;
    const double g0 = kPi / (w * w * V);
    for (int i = 0; i < nc; ++i)
        for (int j = 0; j < nc; ++j) {
            const Eigen::Index r = (Eigen::Index)i * nc + j;
            j3c.row(r) -= g0 * Sc(i, j) * qa.transpose();
            Vc(i, j) += g0 * ztot * Sc(i, j);
        }
    j2c -= g0 * qa * qa.transpose();

    // ---- 5. active basis: orbital Q, aux harmonic transform ----
    const bool sph = Q.size() != 0;
    const int n = sph ? (int)Q.cols() : nc;
    Matrix Qo = sph ? Q : Matrix(Matrix::Identity(nc, nc));
    Matrix Qa = Matrix::Zero(nac, nac);
    int naux = 0;
    for (int c = 0; c < nash; ++c) {
        if (spherical_aux && aux[c].L >= 2) {
            const Eigen::MatrixXd H = qmri::harmonicTransform(aux[c].L);
            for (int i = 0; i < H.rows(); ++i)
                for (int k = 0; k < H.cols(); ++k) Qa(ao[c] + i, naux + k) = H(i, k);
            naux += (int)H.cols();
        } else {
            for (int i = 0; i < (int)aux[c].lmn.size(); ++i) Qa(ao[c] + i, naux + i) = 1.0;
            naux += (int)aux[c].lmn.size();
        }
    }
    Qa.conservativeResize(nac, naux);
    out.n = n;
    out.naux = naux;
    out.S = Qo.transpose() * Sc * Qo;
    out.T = Qo.transpose() * Tc * Qo;
    out.V = Qo.transpose() * Vc * Qo;
    // symmetrise (the lattice sums are symmetric up to rounding of the image cut)
    out.S = 0.5 * (out.S + Matrix(out.S.transpose()));
    out.T = 0.5 * (out.T + Matrix(out.T.transpose()));
    out.V = 0.5 * (out.V + Matrix(out.V.transpose()));
    Matrix J2 = Qa.transpose() * j2c * Qa;
    J2 = 0.5 * (J2 + Matrix(J2.transpose()));
    // (P|ij) active: per cartesian aux column, Q^T M Q, then the aux transform
    Matrix T3 = Matrix::Zero(nac, (Eigen::Index)n * n);
#pragma omp parallel for schedule(static) num_threads(threads)
    for (int Pc = 0; Pc < nac; ++Pc) {
        Matrix M(nc, nc);
        for (int i = 0; i < nc; ++i)
            for (int j = 0; j < nc; ++j) M(i, j) = j3c((Eigen::Index)i * nc + j, Pc);
        const Matrix Ma = Qo.transpose() * (0.5 * (M + Matrix(M.transpose()))) * Qo;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) T3(Pc, (Eigen::Index)i * n + j) = Ma(i, j);
    }
    Matrix J3 = Qa.transpose() * T3;  // naux x n^2

    // ---- 6. fit: B = L^-1 (P|ij), or the eigen decomposition with lindep (PySCF cholesky_decomposed_metric) ----
    Eigen::MatrixXd J2c = J2;  // column-major for the solvers
    Eigen::LLT<Eigen::MatrixXd> llt(J2c);
    if (llt.info() == Eigen::Success) {
        Eigen::MatrixXd X = J3;
        llt.matrixL().solveInPlace(X);
        out.B = X;
        Eigen::MatrixXd Li = Eigen::MatrixXd::Identity(naux, naux);
        llt.matrixL().solveInPlace(Li);
        out.fit = Li;
    } else {
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(J2c);
        const Eigen::VectorXd ev = es.eigenvalues();
        std::vector<int> keep;
        for (int i = 0; i < ev.size(); ++i)
            if (ev(i) > opt.lindep) keep.push_back(i);
        Eigen::MatrixXd W((int)keep.size(), naux);
        for (size_t k = 0; k < keep.size(); ++k) W.row(k) = es.eigenvectors().col(keep[k]).transpose() / std::sqrt(ev(keep[k]));
        out.B = W * Eigen::MatrixXd(J3);
        out.fit = W;
        out.metric_eigen = true;
        out.metric_dropped = naux - (int)keep.size();
    }
    out.Qaux = Qa;
    if (keep_raw) {
        out.j2c = J2;
        out.j3c = J3;
    }
    // ---- 7. nuclear repulsion and Madelung constant ----
    std::vector<double> qz(Z.begin(), Z.end());
    out.e_nn = ewaldEnergy(qz, pos, cell, thr);
    out.madelung = madelungConstant(cell, thr);
    out.setup_ms = msSince(t0);
    if (CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::info(fmt::format("QM periodic: {} orbital shell pairs incl. images, {} G vectors (half space), omega {:.3f}, "
                                        "real {:.0f} ms, reciprocal {:.0f} ms, total {:.0f} ms; metric {}{}",
                                        out.pair_images, out.gvectors, w, t_real, t_rec, out.setup_ms,
                                        out.metric_eigen ? "eigen" : "Cholesky",
                                        out.metric_eigen ? fmt::format(" ({} dropped)", out.metric_dropped) : std::string()));
    return true;
}

// =================================================================================================================
// T1 (Claude Generated, Nov 2026): packed, block-built periodic system
// =================================================================================================================
// Same integrals as buildSystem, but the 3-index tensor is never held dense: the shell pairs (a >= b) are processed
// one block at a time (real-space erfc part over their images, reciprocal part from the cached aux Fourier transforms,
// G = 0 term), transformed to the active basis, fitted (B = fit (P|ij)) and scattered into the packed lower triangle
// (column i(i+1)/2 + j, i >= j). Peak memory: B (naux x n(n+1)/2) plus the aux transforms (n_aux_cart x 2 N_G).
// Exact: the same quantities as the dense path, only the (ij)/(ji) symmetrisation is replaced by taking each pair once.

namespace {

inline Eigen::Index packIdx(int i, int j) { return i >= j ? (Eigen::Index)i * (i + 1) / 2 + j : (Eigen::Index)j * (j + 1) / 2 + i; }

/// Active-function range of every orbital shell (the transform must be shell local, as the engine's Q is).
bool activeShellRanges(const std::vector<qmri::Shell>& osh, const std::vector<int>& oo, const Matrix& Qo,
                       std::vector<int>& first, std::vector<int>& count, std::string& why)
{
    const int nsh = (int)osh.size();
    first.assign(nsh, -1);
    count.assign(nsh, 0);
    std::vector<int> owner(Qo.cols(), -1);
    for (int s = 0; s < nsh; ++s)
        for (int c = oo[s]; c < oo[s] + (int)osh[s].lmn.size(); ++c)
            for (int a = 0; a < Qo.cols(); ++a)
                if (Qo(c, a) != 0.0) {
                    if (owner[a] >= 0 && owner[a] != s) {
                        why = "packed periodic storage: the spherical transform mixes shells";
                        return false;
                    }
                    owner[a] = s;
                }
    for (int a = 0; a < (int)Qo.cols(); ++a) {
        const int s = owner[a];
        if (s < 0) {
            why = "packed periodic storage: an active function without a shell";
            return false;
        }
        if (first[s] < 0) first[s] = a;
        if (a != first[s] + count[s]) {
            why = "packed periodic storage: active functions of a shell are not contiguous";
            return false;
        }
        ++count[s];
    }
    return true;
}

}  // namespace

/// S2 (Claude Generated, Dec 2026): C = A * B with the columns of B in fixed chunks of 128 on OpenMP threads (sequential
/// BLAS inside); the chunks do not depend on the thread count, so neither does the result.
Matrix parallelProduct(const Matrix& A, const Matrix& B, int threads)
{
    Matrix C(A.rows(), B.cols());
    const Eigen::Index nb = (B.cols() + 127) / 128;
#pragma omp parallel for schedule(dynamic, 1) num_threads(std::max(1, threads))
    for (Eigen::Index k = 0; k < nb; ++k) {
        const Eigen::Index c0 = k * 128, nc = std::min<Eigen::Index>(128, B.cols() - c0);
        C.middleCols(c0, nc).noalias() = A * B.middleCols(c0, nc);
    }
    return C;
}

/// G2 (Claude Generated, Dec 2026): C = A * B^T, the rows of B (columns of C) in fixed chunks of 128 on OpenMP threads.
Matrix parallelProductT(const Matrix& A, const Matrix& B, int threads)
{
    Matrix C(A.rows(), B.rows());
    const Eigen::Index nb = (B.rows() + 127) / 128;
#pragma omp parallel for schedule(dynamic, 1) num_threads(std::max(1, threads))
    for (Eigen::Index k = 0; k < nb; ++k) {
        const Eigen::Index c0 = k * 128, nc = std::min<Eigen::Index>(128, B.rows() - c0);
        C.middleCols(c0, nc).noalias() = A * B.middleRows(c0, nc).transpose();
    }
    return C;
}

bool buildSystemPacked(const std::vector<GTO::Orbital>& basis, const Matrix& Q, const std::vector<qmri::Shell>& aux,
                       bool spherical_aux, const std::vector<int>& Z, const Matrix& pos, const Cell& cell, const Options& opt,
                       System& out, std::string& why, bool keep_raw)
{
    const auto t0 = std::chrono::steady_clock::now();
    out = System();
    const double V = cell.volume(), thr = opt.precision, lnp = std::log(1.0 / thr);
    const std::vector<qmri::Shell> osh = qmri::orbitalShells(basis);
    std::vector<int> oo, ao;
    const int nc = cartesianOffsets(osh, oo), nac = cartesianOffsets(aux, ao);
    const double w = opt.omega > 0.0 ? opt.omega : std::clamp(1.7 * std::pow((double)nac / (V * V), 1.0 / 6.0), 0.1, 1.0);
    out.omega = w;
    const int nsh = (int)osh.size(), nash = (int)aux.size();
    const int threads = std::max(1, opt.threads);
    const Matrix Qo = Q.size() != 0 ? Q : Matrix(Matrix::Identity(nc, nc));
    const int n = (int)Qo.cols();
    std::vector<int> act0, actn;
    if (!activeShellRanges(osh, oo, Qo, act0, actn, why)) return false;
    const Eigen::Index npk = (Eigen::Index)n * (n + 1) / 2;

    // S2 profile (Claude Generated, Dec 2026): wall time of the setup phases, and the thread-summed time of the
    // parts of the block loop; printed with CURCUMA_QM_PBC_PROFILE=1 (verbosity >= 2), no effect on the numbers
    using PClock = std::chrono::steady_clock;
    auto since = [](PClock::time_point t) { return std::chrono::duration<double, std::milli>(PClock::now() - t).count(); };
    double ph_st = 0, ph_auxft = 0, ph_j2c = 0, ph_metric = 0, ph_blocks = 0;
    double pb_pairs = 0, pb_real = 0, pb_nuc = 0, pb_ft = 0, pb_gemm = 0, pb_trans = 0, pb_fit = 0, pb_store = 0;
    auto tph = PClock::now();
    // ---- 1. S and T over the lattice; the pair distributions are built per block below (not stored) ----
    Matrix Sc = Matrix::Zero(nc, nc), Tc = Matrix::Zero(nc, nc);
    auto pairImages = [&](int a, int b) {
        const qmri::Shell& A = osh[a];
        const qmri::Shell& B = osh[b];
        const double amn = minExp(A), bmn = minExp(B), mu = amn * bmn / (amn + bmn);
        const double D[3] = { A.x - B.x, A.y - B.y, A.z - B.z };
        return images(cell, D, std::sqrt((lnp + 8.0) / mu));
    };
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (int a = 0; a < nsh; ++a)
        for (int b = 0; b < nsh; ++b)
            for (const auto& T : pairImages(a, b)) overlapKinetic(osh[a], osh[b], T.data(), oo[a], oo[b], thr, Sc, Tc);
    std::vector<std::vector<Dist>> adist(nash);
    std::vector<double> amin(nash);
    for (int c = 0; c < nash; ++c) {
        adist[c] = auxDists(aux[c]);
        amin[c] = minExp(aux[c]);
    }
    const double w2inv = 1.0 / (w * w);
    ph_st = since(tph);
    tph = PClock::now();

    // ---- 2. aux Fourier transforms at every G (cached), (P|Q) ----
    const double Gmax = 2.0 * w * std::sqrt(lnp + 4.0);
    const std::vector<std::array<double, 3>> Gv = halfSpaceG(cell, Gmax);
    const int ng = (int)Gv.size();
    out.gvectors = ng;
    std::vector<double> wt(ng);
    Matrix rn = Matrix::Zero(1, 2 * ng);
    for (int g = 0; g < ng; ++g) {
        const auto& G = Gv[g];
        const double G2 = G[0] * G[0] + G[1] * G[1] + G[2] * G[2];
        wt[g] = 2.0 * 4.0 * kPi / (V * G2) * std::exp(-G2 / (4.0 * w * w));
        for (int A = 0; A < (int)Z.size(); ++A) {
            const double ph = -(G[0] * pos(A, 0) + G[1] * pos(A, 1) + G[2] * pos(A, 2));
            rn(0, g) += Z[A] * std::cos(ph);
            rn(0, ng + g) += Z[A] * std::sin(ph);
        }
    }
    Matrix ra = Matrix::Zero(nac, 2 * ng);
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (int c = 0; c < nash; ++c)
        for (const Dist& y : adist[c])
            for (int g = 0; g < ng; ++g) distFT(y, Gv[g].data(), &ra(ao[c], g), &ra(ao[c], ng + g), 2 * ng);
    ph_auxft = since(tph);
    tph = PClock::now();
    Matrix raw = ra;
    for (int g = 0; g < ng; ++g) {
        raw.col(g) *= wt[g];
        raw.col(ng + g) *= wt[g];
    }
    Matrix j2c = parallelProduct(raw, Matrix(ra.transpose()), threads);  // S2: was one sequential GEMM
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (int c = 0; c < nash; ++c) {
        KWork kw;
        std::vector<double> buf;
        for (int e = 0; e < nash; ++e) {
            const double aw = 1.0 / (1.0 / amin[c] + 1.0 / amin[e] + w2inv);
            const double Rc = std::sqrt((lnp + 8.0) / aw);
            const double D[3] = { aux[c].x - aux[e].x, aux[c].y - aux[e].y, aux[c].z - aux[e].z };
            for (const auto& Tk : images(cell, D, Rc))
                for (const Dist& x : adist[c])
                    for (const Dist& y : adist[e]) {
                        buf.assign((size_t)x.nc * y.nc, 0.0);
                        distDist(Kernel::Erfc, w, x, y, Tk.data(), buf.data(), kw);
                        for (int i = 0; i < x.nc; ++i)
                            for (int k = 0; k < y.nc; ++k) j2c(ao[c] + i, ao[e] + k) += buf[(size_t)i * y.nc + k];
                    }
        }
    }
    Eigen::VectorXd qa = Eigen::VectorXd::Zero(nac);
    for (int c = 0; c < nash; ++c)
        for (const Dist& y : adist[c]) {
            const int nh = (int)simplex(y.L).tuv.size();
            for (int i = 0; i < y.nc; ++i) qa(ao[c] + i) += std::pow(kPi / y.p, 1.5) * y.h[(size_t)i * nh];
        }
    double ztot = 0.0;
    for (int z : Z) ztot += z;
    const double g0 = kPi / (w * w * V);
    j2c -= g0 * qa * qa.transpose();

    ph_j2c = since(tph);
    tph = PClock::now();
    // ---- 3. aux transform and the fit matrix ----
    Matrix Qa = Matrix::Zero(nac, nac);
    int naux = 0;
    for (int c = 0; c < nash; ++c) {
        if (spherical_aux && aux[c].L >= 2) {
            const Eigen::MatrixXd H = qmri::harmonicTransform(aux[c].L);
            for (int i = 0; i < H.rows(); ++i)
                for (int k = 0; k < H.cols(); ++k) Qa(ao[c] + i, naux + k) = H(i, k);
            naux += (int)H.cols();
        } else {
            for (int i = 0; i < (int)aux[c].lmn.size(); ++i) Qa(ao[c] + i, naux + i) = 1.0;
            naux += (int)aux[c].lmn.size();
        }
    }
    Qa.conservativeResize(nac, naux);
    Matrix J2 = Qa.transpose() * j2c * Qa;
    J2 = 0.5 * (J2 + Matrix(J2.transpose()));
    Eigen::MatrixXd J2c = J2;
    Eigen::LLT<Eigen::MatrixXd> llt(J2c);
    if (llt.info() == Eigen::Success) {
        Eigen::MatrixXd Li = Eigen::MatrixXd::Identity(naux, naux);
        {  // S2: L^-1 by column chunks of the identity on OpenMP threads (same triangular solve per column)
            const Eigen::Index nb = (naux + 127) / 128;
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
            for (Eigen::Index k = 0; k < nb; ++k) {
                const Eigen::Index c0 = k * 128, ncl = std::min<Eigen::Index>(128, naux - c0);
                auto blk = Li.middleCols(c0, ncl);
                llt.matrixL().solveInPlace(blk);
            }
        }
        out.fit = Li;
    } else {
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(J2c);
        const Eigen::VectorXd ev = es.eigenvalues();
        std::vector<int> keep;
        for (int i = 0; i < ev.size(); ++i)
            if (ev(i) > opt.lindep) keep.push_back(i);
        Eigen::MatrixXd Wm((int)keep.size(), naux);
        for (size_t k = 0; k < keep.size(); ++k) Wm.row(k) = es.eigenvectors().col(keep[k]).transpose() / std::sqrt(ev(keep[k]));
        out.fit = Wm;
        out.metric_eigen = true;
        out.metric_dropped = naux - (int)keep.size();
    }
    const Matrix QaT = Qa.transpose();
    const int nkept = (int)out.fit.rows();
    ph_metric = since(tph);
    // column compaction: only pairs of shell blocks with a significant lattice image are stored
    out.col.assign(npk, -1);
    Eigen::Index ncols = 0;
    long zero_blocks = 0, pair_count = 0;
    for (int a = 0; a < nsh; ++a)
        for (int b = 0; b <= a; ++b) {
            if (pairImages(a, b).empty()) {
                ++zero_blocks;
                continue;
            }
            for (int i = 0; i < actn[a]; ++i)
                for (int j = 0; j < actn[b]; ++j) {
                    const int gi = act0[a] + i, gj = act0[b] + j;
                    if (a == b && gj > gi) continue;
                    out.col[packIdx(gi, gj)] = ncols++;
                }
        }
    out.B = Matrix::Zero(nkept, ncols);
    if (keep_raw) out.j3c = Matrix::Zero(naux, ncols);
    const double t_setup2 = msSince(t0);

    // ---- 4. 3-index blocks per shell pair (a >= b) and the nuclear attraction ----
    // S2: fitted reciprocal aux transforms and G = 0 charges (see the block loop); active aux offsets per shell
    const bool fit_lower = !out.metric_eigen;              // Cholesky: L^-1 is lower triangular
    const Matrix QRa = parallelProduct(QaT, ra, threads);  // naux x 2ng
    const Matrix Arec = parallelProduct(out.fit, QRa, threads);  // nkept x 2ng
    const Eigen::VectorXd qs = QaT * qa, f0 = out.fit * qs;
    std::vector<int> aoff(nash), asz(nash);
    for (int c = 0, o = 0; c < nash; ++c) {
        asz[c] = (spherical_aux && aux[c].L >= 2) ? 2 * aux[c].L + 1 : (int)aux[c].lmn.size();
        aoff[c] = o;
        o += asz[c];
    }
    Matrix Vc = Matrix::Zero(nc, nc);
    // QM_PERIODIC GPU (Claude Generated, Dec 2026): the batch fit B = A_rec RP^T + fit J3 - g0 f0 s^T on the device
    // (A_rec and fit resident), stored by row segments; the block integrals stay on the CPU. Creation failure = counted
    // fallback; a failure during the loop is an error of the setup (no partial tensor).
    std::unique_ptr<QMGpuPbcFit> dfit;
    std::string dfit_err;
    if (!opt.gpu_backend.empty() && !keep_raw) {
        const Eigen::VectorXd gf0 = g0 * f0;
        GpuPbcFitSetup st;
        st.nkept = nkept;
        st.naux = naux;
        st.ng2 = 2 * ng;
        st.Arec = Arec.data();
        st.fit = out.fit.data();
        st.f0 = gf0.data();
        st.max_cols = 512;
        st.emulation = opt.gpu_emulation;
        st.max_device_mb = opt.gpu_max_mb;
        std::string why_dev;
        dfit = gpu_plugin::createQmPbcFit(opt.gpu_backend, st, opt.gpu_device, why_dev);
        if (!dfit)
            curcuma::reportGpuFallback("qm_pbc_setup", "periodic setup fit on the CPU (" + why_dev + ")");
        else if (CurcumaLogger::get_verbosity() >= 2)
            CurcumaLogger::info("QM periodic setup fit on the device: " + dfit->note());
    }
    tph = PClock::now();
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads) reduction(+ : pair_count, pb_pairs, pb_real, pb_nuc, pb_ft, pb_gemm, pb_trans, pb_fit, pb_store)
    for (int a = 0; a < nsh; ++a) {
        KWork kw;
        std::vector<double> buf, re, im;
        const int nA = (int)osh[a].lmn.size();
        // S2 (Dec 2026): the blocks (a, b) of this shell row are collected in batches of up to kBatch active pair
        // columns, then fitted with two GEMMs (B = A_rec RP^T + L^-1 J3 - g0 f0 s^T): the aux-sized matrices are
        // streamed once per batch instead of once per block. The batch layout depends only on the basis (no thread
        // count), so the result is thread-count independent.
        constexpr int kBatch = 512;
        Matrix RPb(2 * ng, kBatch), J3batch(naux, kBatch);
        Eigen::VectorXd Sbatch(kBatch);
        std::vector<Eigen::Index> dest;
        int ncolb = 0;
        std::vector<double> Bt;
        auto flush = [&]() {
            if (ncolb == 0) return;
            auto tf = PClock::now();
            if (dfit) {  // QM_PERIODIC GPU: device fit, stored by contiguous runs of destination columns per aux row
                Bt.resize((size_t)nkept * ncolb);
                std::string err;
                if (!dfit->flush(RPb.data(), J3batch.data(), kBatch, Sbatch.data(), ncolb, Bt.data(), err)) {
#pragma omp critical(qm_pbc_fit_err)
                    if (dfit_err.empty()) dfit_err = err;
                } else {
                    for (int k0 = 0; k0 < ncolb;) {
                        int k1 = k0 + 1;
                        while (k1 < ncolb && dest[k1] == dest[k1 - 1] + 1) ++k1;
                        for (int q = 0; q < nkept; ++q)
                            std::memcpy(&out.B(q, dest[k0]), &Bt[(size_t)q * ncolb + k0], sizeof(double) * (size_t)(k1 - k0));
                        k0 = k1;
                    }
                }
                pb_fit += since(tf);
                ncolb = 0;
                dest.clear();
                return;
            }
            Matrix Bc = Arec * RPb.leftCols(ncolb);
            Bc.noalias() -= (g0 * f0) * Sbatch.head(ncolb).transpose();
            pb_gemm += since(tf);
            tf = PClock::now();
            if (fit_lower) Bc.noalias() += out.fit.triangularView<Eigen::Lower>() * J3batch.leftCols(ncolb);
            else Bc.noalias() += out.fit * J3batch.leftCols(ncolb);
            pb_fit += since(tf);
            tf = PClock::now();
            for (int k = 0; k < ncolb; ++k) {
                out.B.col(dest[k]) = Bc.col(k);
                if (keep_raw)
                    out.j3c.col(dest[k]) = QRa * RPb.col(k) - (g0 * Sbatch(k)) * qs + J3batch.col(k);
            }
            pb_store += since(tf);
            ncolb = 0;
            dest.clear();
        };
        for (int b = 0; b <= a; ++b) {
            const int nB = (int)osh[b].lmn.size();
            const int nab = nA * nB;
            Matrix C = Matrix::Zero(nab, nac);  // S2: real-space part only (reciprocal and G = 0 go in fitted form)
            Matrix rp = Matrix::Zero(nab, 2 * ng);
            Eigen::VectorXd vb = Eigen::VectorXd::Zero(nab);
            bool any = false;
            auto tb = PClock::now();
            for (const auto& T : pairImages(a, b)) {
                tb = PClock::now();
                ShellPairImage sp;
                sp.a = a;
                sp.b = b;
                pairDists(osh[a], osh[b], T.data(), thr, sp.d);
                if (sp.d.empty()) continue;
                const double Bp[3] = { osh[b].x + T[0], osh[b].y + T[1], osh[b].z + T[2] }, Ap[3] = { osh[a].x, osh[a].y, osh[a].z };
                double h2 = 0.0;
                for (int k = 0; k < 3; ++k) {
                    sp.M[k] = 0.5 * (Ap[k] + Bp[k]);
                    h2 += 0.25 * (Ap[k] - Bp[k]) * (Ap[k] - Bp[k]);
                }
                sp.half = std::sqrt(h2);
                sp.pmin = 1e300;
                for (const Dist& d : sp.d) sp.pmin = std::min(sp.pmin, d.p);
                ++pair_count;
                any = true;
                pb_pairs += since(tb);
                tb = PClock::now();
                for (int c = 0; c < nash; ++c) {
                    const double aw = 1.0 / (1.0 / sp.pmin + 1.0 / amin[c] + w2inv);
                    const double Rc = std::sqrt((lnp + 8.0) / aw) + sp.half;
                    const double D[3] = { sp.M[0] - aux[c].x, sp.M[1] - aux[c].y, sp.M[2] - aux[c].z };
                    for (const auto& Tk : images(cell, D, Rc))
                        for (const Dist& x : sp.d)
                            for (const Dist& y : adist[c]) {
                                buf.assign((size_t)x.nc * y.nc, 0.0);
                                distDist(Kernel::Erfc, w, x, y, Tk.data(), buf.data(), kw);
                                for (int r = 0; r < nab; ++r) {
                                    double* row = &C(r, ao[c]);
                                    const double* src = &buf[(size_t)r * y.nc];
                                    for (int cc = 0; cc < y.nc; ++cc) row[cc] += src[cc];
                                }
                            }
                }
                pb_real += since(tb);
                tb = PClock::now();
                for (int A = 0; A < (int)Z.size(); ++A) {
                    if (Z[A] == 0) continue;
                    const double aw = 1.0 / (1.0 / sp.pmin + w2inv);
                    const double Rc = std::sqrt((lnp + 8.0) / aw) + sp.half;
                    const double D[3] = { sp.M[0] - pos(A, 0), sp.M[1] - pos(A, 1), sp.M[2] - pos(A, 2) };
                    for (const auto& Tk : images(cell, D, Rc)) {
                        const double Cn[3] = { pos(A, 0) + Tk[0], pos(A, 1) + Tk[1], pos(A, 2) + Tk[2] };
                        for (const Dist& x : sp.d) {
                            buf.assign(x.nc, 0.0);
                            distPoint(Kernel::Erfc, w, x, Cn, buf.data(), kw);
                            for (int r = 0; r < nab; ++r) vb(r) -= Z[A] * buf[r];
                        }
                    }
                }
                pb_nuc += since(tb);
                tb = PClock::now();
                for (const Dist& x : sp.d)
                    for (int g = 0; g < ng; ++g) {
                        re.assign(x.nc, 0.0);
                        im.assign(x.nc, 0.0);
                        distFT(x, Gv[g].data(), re.data(), im.data(), 1);
                        for (int r = 0; r < nab; ++r) {
                            rp(r, g) += re[r];
                            rp(r, ng + g) += im[r];
                        }
                    }
                pb_ft += since(tb);
            }
            if (!any) continue;  // images within the overlap reach but every primitive pair below the threshold
            tb = PClock::now();
            Matrix rpw = rp;
            for (int g = 0; g < ng; ++g) {
                rpw.col(g) *= wt[g];
                rpw.col(ng + g) *= wt[g];
            }
            vb -= rpw * rn.transpose();
            Eigen::VectorXd sb(nab);
            for (int ca = 0; ca < nA; ++ca)
                for (int cb = 0; cb < nB; ++cb) {
                    const int r = ca * nB + cb;
                    const double s = Sc(oo[a] + ca, oo[b] + cb);
                    sb(r) = s;
                    vb(r) += g0 * ztot * s;
                    Vc(oo[a] + ca, oo[b] + cb) = vb(r);
                    Vc(oo[b] + cb, oo[a] + ca) = vb(r);  // the transposed block belongs to this (a, b) only
                }
            // S2: reciprocal part and G = 0 term in the fitted aux basis, B_rec = A_rec (T rp_w)^T, B_0 = -g0 f_0 (T s)^T,
            // A_rec = L^-1 Qa^T ra, f_0 = L^-1 Qa^T q, T the cartesian -> active transform of the pair
            // (T(i mb + j, ca nB + cb) = Qa(ca, i) Qb(cb, j)); real-space part: J3 = Qa^T (T C)^T per aux shell
            const Matrix Qa_ = Qo.block(oo[a], act0[a], nA, actn[a]);
            const Matrix Qb_ = Qo.block(oo[b], act0[b], nB, actn[b]);
            const int ma = actn[a], mb = actn[b], mab = ma * mb;
            Matrix Tp(mab, nab);
            for (int i = 0; i < ma; ++i)
                for (int j = 0; j < mb; ++j)
                    for (int ca = 0; ca < nA; ++ca)
                        for (int cb = 0; cb < nB; ++cb) Tp(i * mb + j, ca * nB + cb) = Qa_(ca, i) * Qb_(cb, j);
            const Matrix rpaT = rpw.transpose() * Tp.transpose();  // 2ng x mab
            const Eigen::VectorXd sact = Tp * sb;
            pb_gemm += since(tb);
            tb = PClock::now();
            const Matrix CaT = C.transpose() * Tp.transpose();     // nac x mab (cartesian aux)
            Matrix J3r(naux, mab);
            for (int c = 0; c < nash; ++c) {
                const int nca = (int)aux[c].lmn.size();
                if (asz[c] == nca) J3r.middleRows(aoff[c], nca) = CaT.middleRows(ao[c], nca);
                else J3r.middleRows(aoff[c], asz[c]).noalias() = QaT.block(aoff[c], ao[c], asz[c], nca) * CaT.middleRows(ao[c], nca);
            }
            pb_trans += since(tb);
            tb = PClock::now();
            for (int i = 0; i < ma; ++i)
                for (int j = 0; j < mb; ++j) {
                    const int gi = act0[a] + i, gj = act0[b] + j;
                    if (a == b && gj > gi) continue;
                    if (ncolb == kBatch) flush();
                    const int k = i * mb + j;
                    RPb.col(ncolb) = rpaT.col(k);
                    J3batch.col(ncolb) = J3r.col(k);
                    Sbatch(ncolb) = sact(k);
                    dest.push_back(out.col[packIdx(gi, gj)]);
                    ++ncolb;
                }
            pb_store += since(tb);
        }
        flush();
    }
    ph_blocks = since(tph);
    if (!dfit_err.empty()) {  // QM_PERIODIC GPU: a failed device batch leaves the tensor incomplete
        why = "periodic setup on the device: " + dfit_err;
        return false;
    }
    out.zero_pair_blocks = zero_blocks;
    out.pair_images = pair_count;
    out.n = n;
    out.naux = naux;
    out.packed = true;
    out.sh0 = act0;
    out.shn = actn;
    out.k_screen = opt.k_screen;
    out.gpu_backend = opt.gpu_backend;  // QM_PERIODIC GPU: device of the factorised exchange (buildKFactorised)
    out.gpu_device = opt.gpu_device;
    out.gpu_emulation = opt.gpu_emulation;
    out.gpu_max_mb = opt.gpu_max_mb;
    if (opt.k_screen > 0.0) {  // S1: block maxima of B over all aux functions, for the screening of buildKFactorised
        out.bmax.assign((size_t)nsh * (nsh + 1) / 2, 0.0);
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
        for (int a = 0; a < nsh; ++a)
            for (int b = 0; b <= a; ++b) {
                double m = 0.0;
                for (int i = 0; i < actn[a]; ++i)
                    for (int j = 0; j < actn[b]; ++j) {
                        const int gi = act0[a] + i, gj = act0[b] + j;
                        if (a == b && gj > gi) continue;
                        const Eigen::Index c = out.col[packIdx(gi, gj)];
                        if (c >= 0) m = std::max(m, out.B.col(c).cwiseAbs().maxCoeff());
                    }
                out.bmax[(size_t)a * (a + 1) / 2 + b] = m;
            }
    }
    out.Qaux = Qa;
    out.S = Qo.transpose() * Sc * Qo;
    out.T = Qo.transpose() * Tc * Qo;
    out.V = Qo.transpose() * Vc * Qo;
    out.S = 0.5 * (out.S + Matrix(out.S.transpose()));
    out.T = 0.5 * (out.T + Matrix(out.T.transpose()));
    out.V = 0.5 * (out.V + Matrix(out.V.transpose()));
    if (keep_raw) out.j2c = J2;
    std::vector<double> qz(Z.begin(), Z.end());
    out.e_nn = ewaldEnergy(qz, pos, cell, thr);
    out.madelung = madelungConstant(cell, thr);
    out.setup_ms = msSince(t0);
    if (CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::info(fmt::format("QM periodic (packed): {} shell pairs a >= b incl. images, {} G vectors, omega {:.3f}, "
                                        "aux/metric {:.0f} ms, total {:.0f} ms; B {:.1f} MB ({} of {} shell-pair blocks without an image, not stored)",
                                        out.pair_images, ng, w, t_setup2, out.setup_ms,
                                        8.0 * out.B.size() / 1e6, zero_blocks, (long)nsh * (nsh + 1) / 2));
    if (const char* pf = std::getenv("CURCUMA_QM_PBC_PROFILE"); pf && pf[0] == '1' && CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::info(fmt::format("QM periodic setup profile (wall ms): S/T {:.0f}, aux FT {:.0f}, (P|Q) {:.0f}, metric/fit matrix {:.0f}, "
                                        "3-index blocks {:.0f}, rest {:.0f}", ph_st, ph_auxft, ph_j2c, ph_metric, ph_blocks,
                                        out.setup_ms - ph_st - ph_auxft - ph_j2c - ph_metric - ph_blocks));
        const double tot = pb_pairs + pb_real + pb_nuc + pb_ft + pb_gemm + pb_trans + pb_fit + pb_store;
        auto pc = [&](double x) { return tot > 0 ? 100.0 * x / tot : 0.0; };
        CurcumaLogger::info(fmt::format("QM periodic block loop (thread-summed ms, %): pair images {:.0f} ({:.1f}), real-space (ij|P) erfc {:.0f} ({:.1f}), "
                                        "nuclear erfc {:.0f} ({:.1f}), pair Fourier transforms {:.0f} ({:.1f}), reciprocal GEMM + G=0 {:.0f} ({:.1f}), "
                                        "cart->active + aux transform {:.0f} ({:.1f}), fit L^-1 {:.0f} ({:.1f}), store {:.0f} ({:.1f})",
                                        pb_pairs, pc(pb_pairs), pb_real, pc(pb_real), pb_nuc, pc(pb_nuc), pb_ft, pc(pb_ft), pb_gemm, pc(pb_gemm),
                                        pb_trans, pc(pb_trans), pb_fit, pc(pb_fit), pb_store, pc(pb_store)));
    }
    return true;
}

namespace {

/// QM_PERIODIC GPU (Claude Generated, Dec 2026): J and the factorised K of one build on the device, the tensor B
/// streamed once: per chunk of aux rows g = B_c w, jv += B_c^T g (J) and K += (B^Q L)(B^Q L)^T with the truncated
/// Cholesky factor of buildKFactorised (every stored column, no block skip). False = not available or failed (the caller
/// runs the CPU build; a failure is counted once and the device is not tried again for this system).
bool buildJKDevice(const System& sys, const Matrix& P, const Eigen::VectorXd& wv, Matrix& J, Matrix& K)
{
    using RowMat = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
    if (sys.gpu_backend.empty() || sys.gpu_k_failed || !sys.packed || sys.sh0.empty()) return false;
    const int n = sys.n, naux = (int)sys.B.rows(), nsh = (int)sys.sh0.size();
    std::string why;
    if (!sys.gpu_k) {
        std::vector<int> ci(sys.B.cols(), 0), cj(sys.B.cols(), 0);
        for (int i = 0; i < n; ++i)
            for (int j = 0; j <= i; ++j)
                if (const Eigen::Index c = sys.col[packIdx(i, j)]; c >= 0) {
                    ci[c] = i;
                    cj[c] = j;
                }
        GpuPbcExchangeSetup st;
        st.n = n;
        st.naux = naux;
        st.ncol = (long long)sys.B.cols();
        st.col_i = ci.data();
        st.col_j = cj.data();
        st.B = sys.B.data();
        st.emulation = sys.gpu_emulation;
        st.max_device_mb = sys.gpu_max_mb;
        std::unique_ptr<QMGpuPbcExchange> p = gpu_plugin::createQmPbcExchange(sys.gpu_backend, st, sys.gpu_device, why);
        if (!p) {
            sys.gpu_k_failed = true;
            curcuma::reportGpuFallback("qm_pbc_jk", "periodic J/K on the CPU (" + why + ")");
            return false;
        }
        sys.gpu_k = std::move(p);
        if (CurcumaLogger::get_verbosity() >= 2) CurcumaLogger::info("QM periodic J/K on the device: " + sys.gpu_k->note());
    }
    // the factor of buildKFactorised: pivoted Cholesky, entries below k_screen dropped
    Matrix Lc;
    const double pmax = std::max(1.0, P.diagonal().cwiseAbs().maxCoeff());
    if (!pivotedCholesky(P, 1e-14 * pmax, 1e-10 * pmax, Lc)) return false;  // indefinite: the CPU path decides
    const int r = (int)Lc.cols();
    RowMat L = Lc;
    for (int a = 0; a < nsh; ++a)
        for (int i = sys.sh0[a]; i < sys.sh0[a] + sys.shn[a]; ++i)
            for (int k = 0; k < r; ++k)
                if (std::abs(L(i, k)) < sys.k_screen) L(i, k) = 0.0;
    Eigen::VectorXd jv(sys.B.cols());
    Matrix Kd(n, n);
    if (!sys.gpu_k->build(wv.data(), L.data(), r, jv.data(), Kd.data(), why)) {
        sys.gpu_k_failed = true;
        curcuma::reportGpuFallback("qm_pbc_jk", "periodic J/K on the CPU (" + why + ")");
        return false;
    }
    J = Matrix(n, n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j <= i; ++j) {
            const Eigen::Index c = sys.col[packIdx(i, j)];
            J(i, j) = J(j, i) = c >= 0 ? jv(c) : 0.0;
        }
    K = Kd;
    K += sys.madelung * (sys.S * P * sys.S);
    K = 0.5 * (K + Matrix(K.transpose()));
    return true;
}

}  // namespace

void buildJKPacked(const System& sys, const Matrix& P, Matrix& J, Matrix& K, int threads)
{
    using RowMat = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
    const int n = sys.n, naux = (int)sys.B.rows();
    Eigen::VectorXd wv = Eigen::VectorXd::Zero(sys.B.cols()), jv;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j <= i; ++j)
            if (const Eigen::Index c = sys.col[packIdx(i, j)]; c >= 0) wv(c) = i == j ? P(i, i) : P(i, j) + P(j, i);
    if (sys.k_screen > 0.0 && buildJKDevice(sys, P, wv, J, K)) return;  // QM_PERIODIC GPU (-gpu cuda), else unchanged
    const Eigen::VectorXd g = sys.B * wv;
    jv = sys.B.transpose() * g;
    J = Matrix(n, n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j <= i; ++j) {
            const Eigen::Index c = sys.col[packIdx(i, j)];
            J(i, j) = J(j, i) = c >= 0 ? jv(c) : 0.0;
        }
    if (sys.k_screen > 0.0) {  // S1: factorised, screened exchange; an indefinite P falls back to the loop below
        if (buildKFactorised(sys, P, K, threads)) return;
        static bool warned = false;
        if (!warned) {
            warned = true;
            CurcumaLogger::warn("QM periodic: density not positive semidefinite, unfactorised exchange for this build (-qm.pbc_k_screen)");
        }
    }
    constexpr int kChunk = 32;
    const int nchunk = (naux + kChunk - 1) / kChunk;
    std::vector<RowMat> part(nchunk);
#pragma omp parallel for schedule(dynamic, 1) num_threads(std::max(1, threads))
    for (int c = 0; c < nchunk; ++c) {
        RowMat acc = RowMat::Zero(n, n), Bq(n, n);
        for (int q = c * kChunk; q < std::min(naux, (c + 1) * kChunk); ++q) {
            for (int i = 0; i < n; ++i)
                for (int j = 0; j <= i; ++j) {
                    const Eigen::Index c = sys.col[packIdx(i, j)];
                    Bq(i, j) = Bq(j, i) = c >= 0 ? sys.B(q, c) : 0.0;
                }
            const RowMat X = Bq * P;
            acc.noalias() += X * Bq;
        }
        part[c] = std::move(acc);
    }
    K = Matrix::Zero(n, n);
    for (int c = 0; c < nchunk; ++c) K += part[c];
    K += sys.madelung * (sys.S * P * sys.S);
    K = 0.5 * (K + Matrix(K.transpose()));
}

// =================================================================================================================
// S1 (Claude Generated, Nov 2026): factorised, screened exchange
// =================================================================================================================

bool pivotedCholesky(const Matrix& P, double tol, double check, Matrix& L)
{
    const int n = (int)P.rows();
    Eigen::VectorXd d = P.diagonal();
    Matrix Lw = Matrix::Zero(n, std::min(n, 64));
    int r = 0;
    while (r < n) {
        Eigen::Index p;
        const double dmax = d.maxCoeff(&p);
        if (dmax <= tol) break;
        if (r == Lw.cols()) Lw.conservativeResize(n, std::min<Eigen::Index>(n, 2 * Lw.cols()));
        Eigen::VectorXd c = P.col(p);
        if (r > 0) c.noalias() -= Lw.leftCols(r) * Lw.row(p).head(r).transpose();
        c /= std::sqrt(dmax);
        for (int i = 0; i < n; ++i) d(i) -= c(i) * c(i);
        d(p) = 0.0;
        Lw.col(r) = c;
        ++r;
    }
    L = Lw.leftCols(r);
    // a positive semidefinite residual is bounded by its diagonal (<= tol); anything larger means P is indefinite
    return (P - L * L.transpose()).cwiseAbs().maxCoeff() <= check;
}

bool buildKFactorised(const System& sys, const Matrix& P, Matrix& K, int threads, int* rank)
{
    using RowMat = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
    if (!sys.packed || sys.sh0.empty() || sys.bmax.empty()) return false;
    const int n = sys.n, naux = (int)sys.B.rows(), nsh = (int)sys.sh0.size();
    const double t = sys.k_screen;
    // 1. P = L L^T; an SCF density has rank n_occ (per spin) and eigenvalues 0 and 1 or 2
    Matrix Lc;
    const double pmax = std::max(1.0, P.diagonal().cwiseAbs().maxCoeff());
    if (!pivotedCholesky(P, 1e-14 * pmax, 1e-10 * pmax, Lc)) return false;
    const int r = (int)Lc.cols();
    if (rank) *rank = r;
    K = Matrix::Zero(n, n);
    if (r > 0) {
        RowMat L = Lc;
        std::vector<double> lmax(nsh, 0.0);  // screening: entries below t dropped, max |L| per shell
        for (int a = 0; a < nsh; ++a)
            for (int i = sys.sh0[a]; i < sys.sh0[a] + sys.shn[a]; ++i)
                for (int k = 0; k < r; ++k) {
                    if (std::abs(L(i, k)) < t) L(i, k) = 0.0;
                    lmax[a] = std::max(lmax[a], std::abs(L(i, k)));
                }
        auto bm = [&](int a, int b) { return a >= b ? sys.bmax[(size_t)a * (a + 1) / 2 + b] : sys.bmax[(size_t)b * (b + 1) / 2 + a]; };
        // significant partner shells b of every shell a: block stored and max|B_ab| max|L_b| >= t
        std::vector<std::vector<int>> partners(nsh);
        for (int a = 0; a < nsh; ++a)
            for (int b = 0; b < nsh; ++b) {
                const Eigen::Index c = sys.col[packIdx(sys.sh0[a], sys.sh0[b])];
                if (c >= 0 && lmax[b] > 0.0 && bm(a, b) * lmax[b] >= t) partners[a].push_back(b);
            }
        // 2. per chunk of aux functions: Y(mu, q r + k) = sum_nu B^q_{mu nu} L_{nu k}; K += Y Y^T
        const int qc = std::max(1, std::min(naux, (int)(32e6 / ((double)n * r * 8.0)) + 1));  // Y about 32 MB
        constexpr int kRows = 64;
        const int nrb = (n + kRows - 1) / kRows;
        RowMat Y;
        for (int q0 = 0; q0 < naux; q0 += qc) {
            const int nq = std::min(qc, naux - q0);
            Y = RowMat::Zero(n, (Eigen::Index)nq * r);
#pragma omp parallel for schedule(dynamic, 1) num_threads(std::max(1, threads))
            for (int a = 0; a < nsh; ++a)
                for (int i = sys.sh0[a]; i < sys.sh0[a] + sys.shn[a]; ++i) {
                    Eigen::Map<RowMat> Yi(Y.row(i).data(), nq, r);
                    for (int b : partners[a])
                        for (int j = sys.sh0[b]; j < sys.sh0[b] + sys.shn[b]; ++j) {
                            const Eigen::Index c = sys.col[packIdx(i, j)];
                            if (c < 0) continue;
                            Yi.noalias() += sys.B.col(c).segment(q0, nq) * L.row(j);
                        }
                }
#pragma omp parallel for schedule(dynamic, 1) num_threads(std::max(1, threads))
            for (int rb = 0; rb < nrb; ++rb) {
                const int r0 = rb * kRows, nr = std::min(kRows, n - r0);
                K.middleRows(r0, nr).noalias() += Y.middleRows(r0, nr) * Y.transpose();
            }
        }
    }
    K += sys.madelung * (sys.S * P * sys.S);
    K = 0.5 * (K + Matrix(K.transpose()));
    return true;
}

// =================================================================================================================
// J and K
// =================================================================================================================

void buildJK(const System& sys, const Matrix& P, Matrix& J, Matrix& K, int threads)
{
    if (sys.packed) {  // T1
        buildJKPacked(sys, P, J, K, threads);
        return;
    }
    const int n = sys.n, naux = (int)sys.B.rows();
    using RowMat = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
    Eigen::Map<const Eigen::VectorXd> p(P.data(), (Eigen::Index)n * n);  // P row-major, symmetric
    const Eigen::VectorXd g = sys.B * p;                                 // naux
    const Eigen::VectorXd jv = sys.B.transpose() * g;
    J = Matrix::Zero(n, n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) J(i, j) = jv((Eigen::Index)i * n + j);
    J = 0.5 * (J + Matrix(J.transpose()));
    // K = sum_Q B^Q P B^Q in fixed chunks of 32 aux functions (thread-count independent sum order)
    constexpr int kChunk = 32;
    const int nchunk = (naux + kChunk - 1) / kChunk;
    std::vector<RowMat> part(nchunk);
#pragma omp parallel for schedule(dynamic, 1) num_threads(std::max(1, threads))
    for (int c = 0; c < nchunk; ++c) {
        RowMat acc = RowMat::Zero(n, n);
        for (int q = c * kChunk; q < std::min(naux, (c + 1) * kChunk); ++q) {
            Eigen::Map<const RowMat> Bq(sys.B.row(q).data(), n, n);
            const RowMat X = Bq * P;
            acc.noalias() += X * Bq;
        }
        part[c] = std::move(acc);
    }
    K = Matrix::Zero(n, n);
    for (int c = 0; c < nchunk; ++c) K += part[c];
    K += sys.madelung * (sys.S * P * sys.S);
    K = 0.5 * (K + Matrix(K.transpose()));
}

// =================================================================================================================
// Analytic nuclear gradient (Claude Generated, Nov 2026, QM_PERIODIC G1)
// =================================================================================================================

namespace {

/// Derivative distributions of shell A (home) x shell B shifted by T: component (ca*nb+cb)*6 + d, d = 0..2 d/dA_xyz,
/// 3..5 d/dB_xyz. d/dA_x x_A^i e^{-a x_A^2} = 2a x_A^{i+1} - i x_A^{i-1} (Helgaker 9.2.x), same primitive skip as pairDists.
void pairDistsDeriv(const qmri::Shell& A, const qmri::Shell& B, const double T[3], double thr, std::vector<Dist>& out)
{
    const double Bx = B.x + T[0], By = B.y + T[1], Bz = B.z + T[2];
    const double X = A.x - Bx, Y = A.y - By, Z = A.z - Bz, R2 = X * X + Y * Y + Z * Z;
    const int L = A.L + B.L + 1;
    const Simplex& sx = simplex(L);
    const int nh = (int)sx.tuv.size();
    const int na = (int)A.lmn.size(), nb = (int)B.lmn.size();
    Herm1D E[3];
    for (size_t ia = 0; ia < A.exps.size(); ++ia)
        for (size_t ib = 0; ib < B.exps.size(); ++ib) {
            const double a = A.exps[ia], b = B.exps[ib], p = a + b, mu = a * b / p;
            const double K = std::exp(-mu * R2);
            if (K * maxAbs(A.coef, ia) * maxAbs(B.coef, ib) * std::pow(kPi / p, 1.5) < thr) continue;
            hermite1D(A.L + 1, B.L + 1, a, b, X, E[0]);
            hermite1D(A.L + 1, B.L + 1, a, b, Y, E[1]);
            hermite1D(A.L + 1, B.L + 1, a, b, Z, E[2]);
            Dist d;
            d.p = p;
            d.P[0] = (a * A.x + b * Bx) / p;
            d.P[1] = (a * A.y + b * By) / p;
            d.P[2] = (a * A.z + b * Bz) / p;
            d.L = L;
            d.nc = na * nb * 6;
            d.h.assign((size_t)d.nc * nh, 0.0);
            for (int ca = 0; ca < na; ++ca)
                for (int cb = 0; cb < nb; ++cb) {
                    const double c = A.coef[ca][ia] * B.coef[cb][ib];
                    const auto& la = A.lmn[ca];
                    const auto& lb = B.lmn[cb];
                    for (int k = 0; k < nh; ++k) {
                        const auto& e = sx.tuv[k];
                        double v[3], dA[3], dB[3];
                        for (int ax = 0; ax < 3; ++ax) {
                            const int i = la[ax], j = lb[ax], t = e[ax];
                            v[ax] = E[ax](i, j, t);
                            dA[ax] = 2.0 * a * E[ax](i + 1, j, t) - i * E[ax](i - 1, j, t);
                            dB[ax] = 2.0 * b * E[ax](i, j + 1, t) - j * E[ax](i, j - 1, t);
                        }
                        double* h = &d.h[(size_t)((ca * nb + cb) * 6) * nh + k];
                        h[0 * nh] = c * dA[0] * v[1] * v[2];
                        h[1 * nh] = c * v[0] * dA[1] * v[2];
                        h[2 * nh] = c * v[0] * v[1] * dA[2];
                        h[3 * nh] = c * dB[0] * v[1] * v[2];
                        h[4 * nh] = c * v[0] * dB[1] * v[2];
                        h[5 * nh] = c * v[0] * v[1] * dB[2];
                    }
                }
            out.push_back(std::move(d));
        }
}

/// Derivative distributions of one auxiliary shell w.r.t. its centre: component c*3 + d.
std::vector<Dist> auxDistsDeriv(const qmri::Shell& C)
{
    std::vector<Dist> out;
    const int L = C.L + 1;
    const Simplex& sx = simplex(L);
    const int nh = (int)sx.tuv.size(), nc = (int)C.lmn.size();
    Herm1D E;
    for (size_t ic = 0; ic < C.exps.size(); ++ic) {
        const double g = C.exps[ic];
        hermite1D(C.L + 1, 0, g, 0.0, 0.0, E);
        Dist d;
        d.p = g;
        d.P[0] = C.x;
        d.P[1] = C.y;
        d.P[2] = C.z;
        d.L = L;
        d.nc = nc * 3;
        d.h.assign((size_t)d.nc * nh, 0.0);
        for (int c = 0; c < nc; ++c)
            for (int k = 0; k < nh; ++k) {
                const auto& e = sx.tuv[k];
                double v[3], dv[3];
                for (int ax = 0; ax < 3; ++ax) {
                    const int l = C.lmn[c][ax], t = e[ax];
                    v[ax] = E(l, 0, t);
                    dv[ax] = 2.0 * g * E(l + 1, 0, t) - l * E(l - 1, 0, t);
                }
                const double cc = C.coef[c][ic];
                d.h[(size_t)(c * 3 + 0) * nh + k] = cc * dv[0] * v[1] * v[2];
                d.h[(size_t)(c * 3 + 1) * nh + k] = cc * v[0] * dv[1] * v[2];
                d.h[(size_t)(c * 3 + 2) * nh + k] = cc * v[0] * v[1] * dv[2];
            }
        out.push_back(std::move(d));
    }
    return out;
}

/// sum_ij [Ws_ij dS_ij/dA + Dt_ij dT_ij/dA] for shell A (home) and B + T (cartesian weights), added to gA; dB = -dA.
void overlapKineticDeriv(const qmri::Shell& A, const qmri::Shell& B, const double T[3], int oa, int ob, double thr,
                         const Matrix& Ws, const Matrix& Dt, double gA[3])
{
    const double X = A.x - B.x - T[0], Y = A.y - B.y - T[1], Z = A.z - B.z - T[2];
    const double R2 = X * X + Y * Y + Z * Z;
    Herm1D E[3];
    for (size_t ia = 0; ia < A.exps.size(); ++ia)
        for (size_t ib = 0; ib < B.exps.size(); ++ib) {
            const double a = A.exps[ia], b = B.exps[ib], p = a + b, mu = a * b / p;
            if (std::exp(-mu * R2) * maxAbs(A.coef, ia) * maxAbs(B.coef, ib) * std::pow(kPi / p, 1.5) * (1.0 + 4.0 * b * b) < thr)
                continue;
            hermite1D(A.L + 1, B.L + 2, a, b, X, E[0]);
            hermite1D(A.L + 1, B.L + 2, a, b, Y, E[1]);
            hermite1D(A.L + 1, B.L + 2, a, b, Z, E[2]);
            const double sp = std::sqrt(kPi / p);
            auto s1 = [&](const Herm1D& H, int i, int j) { return (i < 0 || j < 0) ? 0.0 : H(i, j, 0) * sp; };
            auto t1 = [&](const Herm1D& H, int i, int j) {
                return -0.5 * (j * (j - 1) * s1(H, i, j - 2) - 2.0 * b * (2 * j + 1) * s1(H, i, j) + 4.0 * b * b * s1(H, i, j + 2));
            };
            for (size_t ca = 0; ca < A.lmn.size(); ++ca)
                for (size_t cb = 0; cb < B.lmn.size(); ++cb) {
                    const auto& la = A.lmn[ca];
                    const auto& lb = B.lmn[cb];
                    const double c = A.coef[ca][ia] * B.coef[cb][ib];
                    const double ws = Ws(oa + ca, ob + cb), dt = Dt(oa + ca, ob + cb);
                    if (ws == 0.0 && dt == 0.0) continue;
                    double s[3], t[3], ds[3], dtk[3];
                    for (int ax = 0; ax < 3; ++ax) {
                        const int i = la[ax], j = lb[ax];
                        s[ax] = s1(E[ax], i, j);
                        t[ax] = t1(E[ax], i, j);
                        ds[ax] = 2.0 * a * s1(E[ax], i + 1, j) - i * s1(E[ax], i - 1, j);
                        dtk[ax] = 2.0 * a * t1(E[ax], i + 1, j) - i * t1(E[ax], i - 1, j);
                    }
                    for (int ax = 0; ax < 3; ++ax) {
                        const int o1 = (ax + 1) % 3, o2 = (ax + 2) % 3;
                        const double dS = ds[ax] * s[o1] * s[o2];
                        const double dT = dtk[ax] * s[o1] * s[o2] + ds[ax] * (t[o1] * s[o2] + s[o1] * t[o2]);
                        gA[ax] += c * (ws * dS + dt * dT);
                    }
                }
        }
}

struct GradPair {
    int a = 0, b = 0;
    double T[3] = { 0, 0, 0 }, M[3] = { 0, 0, 0 };
    double half = 0.0, pmin = 0.0;
    std::vector<Dist> d, dd;  ///< distributions and their derivative distributions
};

}  // namespace

Matrix ewaldGradient(const std::vector<double>& q, const Matrix& pos, const Cell& cell, double precision)
{
    const double V = cell.volume();
    const double eta = std::sqrt(kPi) / std::cbrt(V);
    const double lnp = std::log(1.0 / precision);
    const double rc = std::sqrt(lnp) / eta + 1.0, gc = 2.0 * eta * std::sqrt(lnp) + 0.5;
    const int n = (int)q.size();
    Matrix g = Matrix::Zero(n, 3);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            if (i == j) continue;  // self images do not depend on R_i
            const double D[3] = { pos(i, 0) - pos(j, 0), pos(i, 1) - pos(j, 1), pos(i, 2) - pos(j, 2) };
            for (const auto& T : images(cell, D, rc)) {
                const double r3[3] = { D[0] - T[0], D[1] - T[1], D[2] - T[2] };
                const double r = std::sqrt(r3[0] * r3[0] + r3[1] * r3[1] + r3[2] * r3[2]);
                const double fp = -std::erfc(eta * r) / (r * r) - 2.0 * eta / std::sqrt(kPi) * std::exp(-eta * eta * r * r) / r;
                for (int k = 0; k < 3; ++k) g(i, k) += q[i] * q[j] * fp * r3[k] / r;
            }
        }
    for (const auto& G : halfSpaceG(cell, gc)) {
        const double G2 = G[0] * G[0] + G[1] * G[1] + G[2] * G[2];
        const double pref = 2.0 * (2.0 * kPi / V) * std::exp(-G2 / (4.0 * eta * eta)) / G2;
        double sr = 0.0, si = 0.0;
        for (int i = 0; i < n; ++i) {
            const double ph = G[0] * pos(i, 0) + G[1] * pos(i, 1) + G[2] * pos(i, 2);
            sr += q[i] * std::cos(ph);
            si += q[i] * std::sin(ph);
        }
        for (int i = 0; i < n; ++i) {
            const double ph = G[0] * pos(i, 0) + G[1] * pos(i, 1) + G[2] * pos(i, 2);
            // d|S|^2/dR_i = -2 G q_i Im(e^{iGR_i} S*)
            const double im = std::sin(ph) * sr - std::cos(ph) * si;
            for (int k = 0; k < 3; ++k) g(i, k) += pref * (-2.0 * G[k] * q[i] * im);
        }
    }
    return g;
}

bool buildGradient(const std::vector<GTO::Orbital>& basis, const Matrix& Q, const std::vector<qmri::Shell>& aux,
                   const std::vector<int>& Z, const Matrix& pos, const Cell& cell, const Options& opt, const System& sys,
                   const Matrix& Dact, const Matrix& Wact, Matrix& grad, std::string& why, double kx, const Matrix* Da,
                   const Matrix* Db)
{
    const auto t0 = std::chrono::steady_clock::now();
    const int natoms = (int)Z.size();
    const double V = cell.volume(), w = sys.omega, thr = opt.precision, lnp = std::log(1.0 / thr);
    const int threads = std::max(1, opt.threads);
    const std::vector<qmri::Shell> osh = qmri::orbitalShells(basis);
    std::vector<int> oo, ao;
    const int nc = cartesianOffsets(osh, oo), nac = cartesianOffsets(aux, ao);
    const int nsh = (int)osh.size(), nash = (int)aux.size();
    const int n = sys.n, naux = sys.naux;
    if (Dact.rows() != n || Wact.rows() != n || sys.fit.cols() != naux || sys.Qaux.rows() != nac || (Da && !Db)) {
        why = "periodic gradient: dimensions of the density / fit do not match the system";
        return false;
    }
    using RowMat = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
    const Matrix Qo = Q.size() != 0 ? Q : Matrix(Matrix::Identity(nc, nc));

    // ---- 1. densities in the active basis (dense: naux x n^2; T1 packed: naux x n(n+1)/2) ----
    // X(A) = sum_s Ds A Ds (closed shell: D A D / 2): the exchange-type contraction of both spins
    // S1 (-qm.pbc_k_screen > 0): Ds = L_s L_s^T (pivoted Cholesky), X(A) = sum_s L_s (L_s^T A L_s) L_s^T, 4 n^2 r instead
    // of 4 n^3 per call; exact to the Cholesky residual (no screening here)
    std::vector<Matrix> Lf;
    double xs = 1.0;
    if (sys.k_screen > 0.0) {
        std::vector<const Matrix*> ds;
        if (Da) ds = { Da, Db };
        else {
            ds = { &Dact };
            xs = 0.5;
        }
        for (const Matrix* d : ds) {
            Matrix L;
            const double pmax = std::max(1.0, d->diagonal().cwiseAbs().maxCoeff());
            if (!pivotedCholesky(*d, 1e-14 * pmax, 1e-10 * pmax, L)) {
                Lf.clear();
                break;
            }
            Lf.push_back(L);
        }
    }
    auto Xop = [&](const RowMat& A) -> RowMat {
        if (!Lf.empty()) {
            RowMat out = RowMat::Zero(n, n);
            for (const Matrix& L : Lf) {
                const Matrix AL = A * L;
                const Matrix LM = L * (L.transpose() * AL);
                out.noalias() += xs * LM * L.transpose();
            }
            return out;
        }
        if (Da) return RowMat(*Da * A * *Da + *Db * A * *Db);
        return RowMat(0.5 * Dact * A * Dact);
    };
    const bool pk = sys.packed;
    const Eigen::Index ncol = sys.B.cols();
    // stored column of the active pair (i, j), -1 = not stored (zero); dense: i n + j
    auto colOf = [&](int i, int j) -> Eigen::Index { return pk ? sys.col[packIdx(i, j)] : (Eigen::Index)i * n + j; };
    auto unpack = [&](const double* row, RowMat& M) {
        if (!pk) {
            M = Eigen::Map<const RowMat>(row, n, n);
            return;
        }
        M.resize(n, n);
        for (int i = 0; i < n; ++i)
            for (int j = 0; j <= i; ++j) {
                const Eigen::Index c = colOf(i, j);
                M(i, j) = M(j, i) = c >= 0 ? row[c] : 0.0;
            }
    };
    auto pack = [&](const RowMat& M, double* row) {
        if (!pk) {
            Eigen::Map<RowMat>(row, n, n) = M;
            return;
        }
        for (int i = 0; i < n; ++i)
            for (int j = 0; j <= i; ++j)
                if (const Eigen::Index c = colOf(i, j); c >= 0) row[c] = M(i, j);
    };
    // contraction weights of a symmetric matrix in the column layout (packed: 2 off the diagonal) and its values
    Eigen::VectorXd dw = Eigen::VectorXd::Zero(ncol), dval = Eigen::VectorXd::Zero(ncol), fw = Eigen::VectorXd::Zero(ncol);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            if (pk && j > i) continue;
            const Eigen::Index p = colOf(i, j);
            if (p < 0) continue;
            dval(p) = Dact(i, j);
            dw(p) = (pk && i != j) ? 2.0 * Dact(i, j) : Dact(i, j);
            fw(p) = (pk && i != j) ? 2.0 : 1.0;
        }
    Matrix Zk(naux, ncol);                                              // Z^P = X(C^P)
    Matrix Mm;
    // QM_PERIODIC GPU (Claude Generated, Dec 2026): factorised densities on the device (Cfit, W_s^P, Z^P; qmPbcDensities),
    // the rest (M, Gamma in place) as below; failure = counted fallback to the CPU loop
    bool dens_dev = false;
    if (!opt.gpu_backend.empty() && pk && !Lf.empty()) {
        std::vector<int> ci(ncol, 0), cj(ncol, 0);
        for (int i = 0; i < n; ++i)
            for (int j = 0; j <= i; ++j)
                if (const Eigen::Index c = colOf(i, j); c >= 0) {
                    ci[c] = i;
                    cj[c] = j;
                }
        std::vector<Eigen::Index> woff(Lf.size() + 1, 0);
        for (size_t f = 0; f < Lf.size(); ++f) woff[f + 1] = woff[f] + Lf[f].cols() * Lf[f].cols();
        Matrix Cfit(naux, ncol), Wm(naux, woff.back());
        Eigen::VectorXd gB(sys.fit.rows());
        GpuPbcDensityJob job;
        job.n = n;
        job.naux = naux;
        job.nkept = (int)sys.fit.rows();
        job.ncol = (long long)ncol;
        job.col_i = ci.data();
        job.col_j = cj.data();
        job.B = sys.B.data();
        job.fit = sys.fit.data();
        job.w = dw.data();
        job.nfac = (int)Lf.size();
        for (size_t f = 0; f < Lf.size(); ++f) {
            job.L[f] = Lf[f].data();
            job.r[f] = (int)Lf[f].cols();
        }
        job.xs = xs;
        job.sx = std::sqrt(xs);
        job.g = gB.data();
        job.Cfit = Cfit.data();
        job.Zk = Zk.data();
        job.Wm = Wm.data();
        job.emulation = opt.gpu_emulation;
        job.max_device_mb = opt.gpu_max_mb;
        std::string why_dev;
        if (gpu_plugin::qmPbcDensities(opt.gpu_backend, job, opt.gpu_device, why_dev)) {
            Cfit.resize(0, 0);
            const Eigen::VectorXd cP = sys.fit.transpose() * gB;
            Mm = 0.5 * cP * cP.transpose() - (0.5 * kx) * parallelProductT(Wm, Wm, threads);
            Mm = 0.5 * (Mm + Matrix(Mm.transpose()));
            Zk *= -kx;
            Zk.noalias() += cP * dval.transpose();
            dens_dev = true;
        } else
            curcuma::reportGpuFallback("qm_pbc_grad_dens", "periodic gradient densities on the CPU (" + why_dev + ")");
    }
    if (!dens_dev) {
    Matrix Cfit = parallelProduct(Matrix(sys.fit.transpose()), sys.B, threads);  // C^P = (P|Q)^-1 (Q|.); G2: threaded
    const Eigen::VectorXd cP = sys.fit.transpose() * (sys.B * dw);      // c = (P|Q)^-1 (P|D)
    if (Lf.empty()) {
#pragma omp parallel for schedule(static) num_threads(threads)
        for (int P = 0; P < naux; ++P) {
            RowMat CP;
            unpack(Cfit.row(P).data(), CP);
            pack(Xop(CP), Zk.row(P).data());
        }
        Mm = 0.5 * cP * cP.transpose() - (0.5 * kx) * parallelProductT(Matrix(Cfit * fw.asDiagonal()), Zk, threads);
        Mm = 0.5 * (Mm + Matrix(Mm.transpose()));
        Cfit.resize(0, 0);
        Zk = cP * dval.transpose() - kx * Zk;                           // Gamma_P, in place of Z
    } else {
        // S1: W_s^P = L_s^T C^P L_s (r_s x r_s); Z^P = xs sum_s L_s W_s^P L_s^T and <C^P, X(C^Q)> = xs sum_s <W_s^P, W_s^Q>,
        // so M needs naux^2 sum r_s^2 instead of naux^2 n_col and no scaled copy of C; Gamma is formed in place
        std::vector<Eigen::Index> woff(Lf.size() + 1, 0);
        for (size_t f = 0; f < Lf.size(); ++f) woff[f + 1] = woff[f] + Lf[f].cols() * Lf[f].cols();
        Matrix Wm(naux, woff.back());
        const double sx = std::sqrt(xs);
#pragma omp parallel for schedule(static) num_threads(threads)
        for (int P = 0; P < naux; ++P) {
            RowMat CP, X = RowMat::Zero(n, n);
            unpack(Cfit.row(P).data(), CP);
            for (size_t f = 0; f < Lf.size(); ++f) {
                const Matrix& L = Lf[f];
                const Matrix W = L.transpose() * (CP * L);
                for (Eigen::Index k = 0; k < W.size(); ++k) Wm(P, woff[f] + k) = sx * W.data()[k];
                X.noalias() += xs * (L * W) * L.transpose();
            }
            pack(X, Zk.row(P).data());
        }
        Cfit.resize(0, 0);
        Mm = 0.5 * cP * cP.transpose() - (0.5 * kx) * parallelProductT(Wm, Wm, threads);
        Mm = 0.5 * (Mm + Matrix(Mm.transpose()));
        Zk *= -kx;                                                      // Gamma_P = c_P D - kx Z^P, in place
        Zk.noalias() += cP * dval.transpose();
    }
    }  // CPU densities
    const Matrix XS = Xop(RowMat(sys.S));
    const double t_dens = msSince(t0);  // S1: densities, Gamma and M (the exchange-type contractions)

    // ---- 2. aux side: Gamma with cartesian aux index, M, and the G = 0 / S' weights ----
    auto gammaCartSparse = [&]() {
        Matrix GamC;
        // QM_PERIODIC GPU: Qaux is block diagonal (one cartesian -> active block per aux shell), so only those blocks
        GamC = Matrix(nac, ncol);
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
        for (int c = 0; c < nash; ++c) {
            const int nca = (int)aux[c].lmn.size();
            int a0 = naux, a1 = -1;
            for (int i = 0; i < nca; ++i)
                for (int P = 0; P < naux; ++P)
                    if (sys.Qaux(ao[c] + i, P) != 0.0) {
                        a0 = std::min(a0, P);
                        a1 = std::max(a1, P);
                    }
            if (a1 < a0) {
                GamC.middleRows(ao[c], nca).setZero();
                continue;
            }
            GamC.middleRows(ao[c], nca).noalias() = sys.Qaux.block(ao[c], a0, nca, a1 - a0 + 1) * Zk.middleRows(a0, a1 - a0 + 1);
        }
        return GamC;
    };
    // nac x ncol (active orbital pairs); G2: threaded; QM_PERIODIC GPU: block-diagonal Qaux applied by blocks
    const Matrix GamC = dens_dev ? gammaCartSparse() : parallelProduct(sys.Qaux, Zk, threads);
    Zk.resize(0, 0);
    const Matrix Mc = sys.Qaux * Mm * sys.Qaux.transpose();
    const Matrix Dc = Qo * Dact * Qo.transpose();
    Eigen::VectorXd qa = Eigen::VectorXd::Zero(nac);
    std::vector<std::vector<Dist>> adist(nash), adder(nash);
    std::vector<double> amin(nash);
    for (int c = 0; c < nash; ++c) {
        adist[c] = auxDists(aux[c]);
        adder[c] = auxDistsDeriv(aux[c]);
        amin[c] = minExp(aux[c]);
        const int nh = (int)simplex(aux[c].L).tuv.size();
        for (const Dist& y : adist[c])
            for (int i = 0; i < y.nc; ++i) qa(ao[c] + i) += std::pow(kPi / y.p, 1.5) * y.h[(size_t)i * nh];
    }
    double ztot = 0.0;
    for (int z : Z) ztot += z;
    const double g0 = kPi / (w * w * V);
    // sum_P Gamma_P,ij q_P in the cartesian orbital basis
    RowMat gqa;
    {
        const Eigen::VectorXd v = GamC.transpose() * qa;
        unpack(v.data(), gqa);
    }
    const Matrix gq = Qo * gqa * Qo.transpose();
    const Matrix Ws = -(Qo * Wact * Qo.transpose()) - kx * sys.madelung * (Qo * XS * Qo.transpose()) + g0 * ztot * Dc - g0 * gq;
    // Gamma rows of home shell a: Ga((ca) * nc + j, Pc) = [Q Gamma^Pc Q^T]_(oo[a]+ca, j)
    std::vector<int> act0, actn;
    if (!activeShellRanges(osh, oo, Qo, act0, actn, why)) return false;
    // G2 (Dec 2026): only the rows (i in a, j in a partner shell b) are built; jpos maps a cartesian j to its compact
    // index (-1 = no partner), nj the number of partner functions. A shell b is a partner when (a, b) has a lattice
    // image within the overlap reach (the same test as the pair loop below), so the dropped rows are exactly zero.
    auto partnerRows = [&](int a, std::vector<int>& bl, std::vector<int>& jpos) {
        bl.clear();
        jpos.assign(nc, -1);
        int nj = 0;
        const qmri::Shell& A = osh[a];
        for (int b = 0; b < nsh; ++b) {
            const qmri::Shell& B = osh[b];
            const double amn = minExp(A), bmn = minExp(B), mu = amn * bmn / (amn + bmn);
            const double Dab[3] = { A.x - B.x, A.y - B.y, A.z - B.z };
            if (images(cell, Dab, std::sqrt((lnp + 8.0) / mu)).empty()) continue;
            bl.push_back(b);
            for (int cb = 0; cb < (int)B.lmn.size(); ++cb) jpos[oo[b] + cb] = nj++;
        }
        return nj;
    };
    auto gammaRows = [&](int a, const std::vector<int>& bl, const std::vector<int>& jpos, int nj, Matrix& Ga) {
        const int nA = (int)osh[a].lmn.size();
        Ga = Matrix::Zero((Eigen::Index)nA * nj, nac);
        const Matrix Qa_ = Qo.block(oo[a], act0[a], nA, actn[a]);
        for (int b : bl) {
            const int nB = (int)osh[b].lmn.size(), ma = actn[a], mb = actn[b];
            const Matrix Qb_ = Qo.block(oo[b], act0[b], nB, mb);
            Matrix g(ma, mb);
            for (int P = 0; P < nac; ++P) {
                const double* row = GamC.row(P).data();
                for (int i = 0; i < ma; ++i)
                    for (int j = 0; j < mb; ++j) {
                        const Eigen::Index c = colOf(act0[a] + i, act0[b] + j);
                        g(i, j) = c >= 0 ? row[c] : 0.0;
                    }
                const Matrix gc = Qa_ * g * Qb_.transpose();
                for (int ca = 0; ca < nA; ++ca)
                    for (int cb = 0; cb < nB; ++cb) Ga((Eigen::Index)ca * nj + jpos[oo[b] + cb], P) = gc(ca, cb);
            }
        }
    };
    const double w2inv = 1.0 / (w * w);

    // ---- 3. reciprocal-space tables (all G at once): aux transforms, nuclear phases, weights ----
    const double Gmax = 2.0 * w * std::sqrt(lnp + 4.0);
    const std::vector<std::array<double, 3>> Gv = halfSpaceG(cell, Gmax);
    const int ng = (int)Gv.size();
    Matrix ra = Matrix::Zero(nac, 2 * ng), rnA = Matrix::Zero(natoms, 2 * ng);
    std::vector<double> wt(ng);
    for (int g = 0; g < ng; ++g) {
        const auto& G = Gv[g];
        const double G2 = G[0] * G[0] + G[1] * G[1] + G[2] * G[2];
        wt[g] = 2.0 * 4.0 * kPi / (V * G2) * std::exp(-G2 / (4.0 * w * w));
        for (int A = 0; A < natoms; ++A) {
            const double ph = -(G[0] * pos(A, 0) + G[1] * pos(A, 1) + G[2] * pos(A, 2));
            rnA(A, g) = std::cos(ph);
            rnA(A, ng + g) = std::sin(ph);
        }
    }
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (int c = 0; c < nash; ++c)
        for (const Dist& y : adist[c])
            for (int g = 0; g < ng; ++g) distFT(y, Gv[g].data(), &ra(ao[c], g), &ra(ao[c], ng + g), 2 * ng);
    Eigen::VectorXd zv(natoms);
    for (int A = 0; A < natoms; ++A) zv(A) = Z[A];
    const Matrix rn = zv.transpose() * rnA;  // 1 x 2ng, sum_A Z_A e^{-iGR_A}

    // ---- QM_PERIODIC GPU (Claude Generated, Dec 2026): the reciprocal-space part of the shell loop on the device ----
    // (field Fp = Ga ra, pair FTs and their derivative contraction, aux and nuclear phases; qm_gpu_pbc_backend.h). The
    // CPU keeps S/T', the real-space and nuclear erfc derivatives. Failure to create the object = counted fallback.
    std::unique_ptr<QMGpuPbcRecip> dev;
    std::string dev_err;
    if (!opt.gpu_backend.empty()) {
        int max_rows = 0, max_l = 0;
        std::vector<int> bl0, jpos0;
        for (int a = 0; a < nsh; ++a) {
            max_rows = std::max(max_rows, (int)osh[a].lmn.size() * partnerRows(a, bl0, jpos0));
            max_l = std::max(max_l, 2 * osh[a].L + 1);
        }
        GpuPbcRecipSetup st;
        st.nac = nac;
        st.ng = ng;
        st.natoms = natoms;
        st.ra = ra.data();
        st.rn = rn.data();
        st.rnA = rnA.data();
        st.Z = zv.data();
        std::vector<double> gflat((size_t)3 * ng);
        for (int g = 0; g < ng; ++g)
            for (int k = 0; k < 3; ++k) gflat[(size_t)3 * g + k] = Gv[g][k];
        st.Gv = gflat.data();
        st.wt = wt.data();
        st.max_rows = max_rows;
        st.max_l = max_l;
        st.emulation = opt.gpu_emulation;
        st.max_device_mb = opt.gpu_max_mb;
        // real-space 3-centre derivatives: aux shells and their primitive distributions (adist)
        std::vector<GpuPbcAuxShell> gaux_sh(nash);
        std::vector<GpuPbcDist> gaux_d;
        std::vector<double> gaux_h;
        for (int c = 0; c < nash; ++c) {
            GpuPbcAuxShell& sh = gaux_sh[c];
            sh.x = aux[c].x;
            sh.y = aux[c].y;
            sh.z = aux[c].z;
            sh.amin = amin[c];
            sh.L = aux[c].L;
            sh.nc = (int)aux[c].lmn.size();
            sh.ao = ao[c];
            sh.atom = aux[c].atom;
            sh.d0 = (int)gaux_d.size();
            for (const Dist& y : adist[c]) {
                GpuPbcDist g;
                g.p = y.p;
                for (int k = 0; k < 3; ++k) g.P[k] = y.P[k];
                g.L = y.L;
                g.nc = y.nc;
                g.hoff = (long long)gaux_h.size();
                gaux_h.insert(gaux_h.end(), y.h.begin(), y.h.end());
                gaux_d.push_back(g);
            }
            sh.d1 = (int)gaux_d.size();
        }
        st.nash = nash;
        st.aux = gaux_sh.data();
        st.naux_d = (int)gaux_d.size();
        st.aux_d = gaux_d.data();
        st.aux_h = gaux_h.data();
        st.aux_nh = (long long)gaux_h.size();
        for (int k = 0; k < 3; ++k) st.cell[k] = cell.L[k];
        st.omega = w;
        st.lnp = lnp;
        std::string why_dev;
        dev = gpu_plugin::createQmPbcRecip(opt.gpu_backend, st, opt.gpu_device, why_dev);
        if (!dev)
            curcuma::reportGpuFallback("qm_pbc_grad", "periodic gradient: reciprocal part on the CPU (" + why_dev + ")");
        else if (CurcumaLogger::get_verbosity() >= 2)
            CurcumaLogger::info("QM periodic gradient on the device: " + dev->note());
    }
    const bool gpu = dev != nullptr;
    double q_dev = 0;  // thread-summed wall of the device calls
    // QM_PERIODIC GPU: the real-space 3-centre derivatives of a share of the home shells run on the device, the rest on
    // the CPU threads at the same time (the device kernel is FP64 bound and about as fast as the 16-thread CPU loop on
    // one RTX 5090). Fixed assignment from a cost estimate (images x primitive pairs x functions x Hermite terms per
    // partner shell), greedy in shell order: it does not depend on threads or timing, so the result is reproducible.
    std::vector<char> real_dev(nsh, 0);
    if (gpu && opt.gpu_real_share > 0.0) {
        std::vector<int> bl0, jpos0;
        double tot = 0.0, on_dev = 0.0;
        for (int a = 0; a < nsh; ++a) {
            partnerRows(a, bl0, jpos0);
            const qmri::Shell& A = osh[a];
            double ca = 0.0;
            for (int b : bl0) {
                const qmri::Shell& B = osh[b];
                const double amn = minExp(A), bmn = minExp(B), mu = amn * bmn / (amn + bmn);
                const double Dab[3] = { A.x - B.x, A.y - B.y, A.z - B.z };
                const int L = A.L + B.L + 1;
                ca += (double)images(cell, Dab, std::sqrt((lnp + 8.0) / mu)).size() * A.exps.size() * B.exps.size() * A.lmn.size()
                    * B.lmn.size() * (L + 1) * (L + 2) * (L + 3) / 6.0;
            }
            tot += ca;
            if (on_dev + ca <= opt.gpu_real_share * tot + 1e-12 * tot) {
                real_dev[a] = 1;
                on_dev += ca;
            }
        }
        if (CurcumaLogger::get_verbosity() >= 2)
            CurcumaLogger::info(fmt::format("QM periodic gradient: real-space 3-centre part of {} of {} home shells on the device "
                                            "(estimated share {:.2f}, -qm.gpu_pbc_real_share {:g})",
                                            std::count(real_dev.begin(), real_dev.end(), 1), nsh, tot > 0 ? on_dev / tot : 0.0,
                                            opt.gpu_real_share));
    }

    // ---- 4. per home shell a: pair images (built here, not stored), S/T', real space, reciprocal space ----
    std::vector<Matrix> gloc(nsh, Matrix::Zero(natoms, 3));
    // G2 profile (Claude Generated, Dec 2026): thread-summed ms of the parts, printed with CURCUMA_QM_PBC_PROFILE=1
    using GClock = std::chrono::steady_clock;
    auto gsince = [](GClock::time_point t) { return std::chrono::duration<double, std::milli>(GClock::now() - t).count(); };
    double q_gamma = 0, q_fp = 0, q_st = 0, q_pairs = 0, q_real = 0, q_nuc = 0, q_ft = 0, q_rphase = 0, q_2c = 0, q_2crec = 0;
    const double t_pre4 = msSince(t0);
    if (!gpu) {  // the CPU loop of G2 (unchanged; the device loop below is separate so the CPU code generation stays the same)
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads) reduction(+ : q_gamma, q_fp, q_st, q_pairs, q_real, q_nuc, q_ft, q_rphase)
        for (int a = 0; a < nsh; ++a) {
            KWork kw;
            std::vector<double> buf, re, im;
            Matrix& g = gloc[a];
            const qmri::Shell& A = osh[a];
            const int nA = (int)A.lmn.size(), atA = A.atom;
            Matrix Ga;
            auto tq = GClock::now();
            std::vector<int> bl, jpos;
            const int nj = partnerRows(a, bl, jpos);
            gammaRows(a, bl, jpos, nj, Ga);
            q_gamma += gsince(tq);
            tq = GClock::now();
            Matrix Fp = Ga * ra;  // field on the pairs (i in a, j): sum_P Gamma rho_P - D rho_N
            for (int ca = 0; ca < nA; ++ca)
                for (int j = 0; j < nc; ++j)
                    if (jpos[j] >= 0) Fp.row((Eigen::Index)ca * nj + jpos[j]) -= Dc(oo[a] + ca, j) * rn;
            q_fp += gsince(tq);
            Matrix rp = Matrix::Zero((Eigen::Index)nA * nj, 2 * ng);
            for (int b : bl) {
                const qmri::Shell& B = osh[b];
                const int nB = (int)B.lmn.size(), atB = B.atom;
                const double amn = minExp(A), bmn = minExp(B), mu = amn * bmn / (amn + bmn);
                const double Rp = std::sqrt((lnp + 8.0) / mu);
                const double Dab[3] = { A.x - B.x, A.y - B.y, A.z - B.z };
                for (const auto& T : images(cell, Dab, Rp)) {
                    double gA[3] = { 0, 0, 0 };
                    tq = GClock::now();
                    overlapKineticDeriv(A, B, T.data(), oo[a], oo[b], thr, Ws, Dc, gA);
                    q_st += gsince(tq);
                    tq = GClock::now();
                    for (int k = 0; k < 3; ++k) {
                        g(atA, k) += gA[k];
                        g(atB, k) -= gA[k];
                    }
                    GradPair sp;
                    sp.a = a;
                    sp.b = b;
                    pairDists(A, B, T.data(), thr, sp.d);
                    if (sp.d.empty()) continue;
                    pairDistsDeriv(A, B, T.data(), thr, sp.dd);
                    double h2 = 0.0;
                    const double Bp[3] = { B.x + T[0], B.y + T[1], B.z + T[2] }, Ap[3] = { A.x, A.y, A.z };
                    for (int k = 0; k < 3; ++k) {
                        sp.M[k] = 0.5 * (Ap[k] + Bp[k]);
                        h2 += 0.25 * (Ap[k] - Bp[k]) * (Ap[k] - Bp[k]);
                    }
                    sp.half = std::sqrt(h2);
                    sp.pmin = 1e300;
                    for (const Dist& d : sp.d) sp.pmin = std::min(sp.pmin, d.p);
                    q_pairs += gsince(tq);
                    tq = GClock::now();
                    // real space: 3-centre (aux centre = minus the orbital centres) and nuclear attraction
                    for (int c = 0; c < nash; ++c) {
                        const double aw = 1.0 / (1.0 / sp.pmin + 1.0 / amin[c] + w2inv);
                        const double Rc = std::sqrt((lnp + 8.0) / aw) + sp.half;
                        const double D[3] = { sp.M[0] - aux[c].x, sp.M[1] - aux[c].y, sp.M[2] - aux[c].z };
                        const auto imgs = images(cell, D, Rc);
                        if (imgs.empty()) continue;
                        const int ncc = (int)aux[c].lmn.size();
                        double sA[3] = { 0, 0, 0 }, sB[3] = { 0, 0, 0 };
                        (void)ncc;
                        buf.assign((size_t)nA * nB * 6, 0.0);
                        const std::function<const double*(int)> gwRow = [&](int r) {
                            return &Ga((Eigen::Index)(r / nB) * nj + jpos[oo[b] + r % nB], ao[c]);
                        };
                        for (const auto& Tk : imgs)
                            for (const Dist& x : sp.dd)
                                for (const Dist& y : adist[c]) distDistContract(Kernel::Erfc, w, x, y, Tk.data(), nA * nB, gwRow, buf.data(), kw);
                        for (int r = 0; r < nA * nB; ++r)
                            for (int d6 = 0; d6 < 6; ++d6) {
                                if (d6 < 3) sA[d6] += buf[(size_t)r * 6 + d6];
                                else sB[d6 - 3] += buf[(size_t)r * 6 + d6];
                            }
                        for (int k = 0; k < 3; ++k) {
                            g(atA, k) += sA[k];
                            g(atB, k) += sB[k];
                            g(aux[c].atom, k) -= sA[k] + sB[k];
                        }
                    }
                    q_real += gsince(tq);
                    tq = GClock::now();
                    for (int C = 0; C < natoms; ++C) {
                        if (Z[C] == 0) continue;
                        const double aw = 1.0 / (1.0 / sp.pmin + w2inv);
                        const double Rc = std::sqrt((lnp + 8.0) / aw) + sp.half;
                        const double D[3] = { sp.M[0] - pos(C, 0), sp.M[1] - pos(C, 1), sp.M[2] - pos(C, 2) };
                        double sA[3] = { 0, 0, 0 }, sB[3] = { 0, 0, 0 };
                        for (const auto& Tk : images(cell, D, Rc)) {
                            const double Cp[3] = { pos(C, 0) + Tk[0], pos(C, 1) + Tk[1], pos(C, 2) + Tk[2] };
                            for (const Dist& x : sp.dd) {
                                buf.assign(x.nc, 0.0);
                                distPoint(Kernel::Erfc, w, x, Cp, buf.data(), kw);
                                for (int ca = 0; ca < nA; ++ca)
                                    for (int cb = 0; cb < nB; ++cb) {
                                        const double dd = -Z[C] * Dc(oo[a] + ca, oo[b] + cb);
                                        for (int d6 = 0; d6 < 6; ++d6) {
                                            const double s3 = dd * buf[(ca * nB + cb) * 6 + d6];
                                            if (d6 < 3) sA[d6] += s3;
                                            else sB[d6 - 3] += s3;
                                        }
                                    }
                            }
                        }
                        for (int k = 0; k < 3; ++k) {
                            g(atA, k) += sA[k];
                            g(atB, k) += sB[k];
                            g(C, k) -= sA[k] + sB[k];
                        }
                    }
                    q_nuc += gsince(tq);
                    tq = GClock::now();
                    // reciprocal space: pair densities (for the aux / nuclear phases) and their derivatives
                    for (int gg = 0; gg < ng; ++gg) {
                        for (const Dist& x : sp.d) {
                            re.assign(x.nc, 0.0);
                            im.assign(x.nc, 0.0);
                            distFT(x, Gv[gg].data(), re.data(), im.data(), 1);
                            for (int ca = 0; ca < nA; ++ca)
                                for (int cb = 0; cb < nB; ++cb) {
                                    const Eigen::Index r = (Eigen::Index)ca * nj + jpos[oo[b] + cb];
                                    rp(r, gg) += re[ca * nB + cb];
                                    rp(r, ng + gg) += im[ca * nB + cb];
                                }
                        }
                        for (const Dist& x : sp.dd) {
                            re.assign(x.nc, 0.0);
                            im.assign(x.nc, 0.0);
                            distFT(x, Gv[gg].data(), re.data(), im.data(), 1);
                            for (int ca = 0; ca < nA; ++ca)
                                for (int cb = 0; cb < nB; ++cb) {
                                    const Eigen::Index r = (Eigen::Index)ca * nj + jpos[oo[b] + cb];
                                    const double fr = Fp(r, gg), fi = Fp(r, ng + gg);
                                    for (int d6 = 0; d6 < 6; ++d6) {
                                        const int q = (ca * nB + cb) * 6 + d6;
                                        const double s3 = wt[gg] * (re[q] * fr + im[q] * fi);
                                        if (d6 < 3) g(atA, d6) += s3;
                                        else g(atB, d6 - 3) += s3;
                                    }
                                }
                        }
                    }
                    q_ft += gsince(tq);
                }
            }
            // aux phases: R_P = sum_(i in a, j) Gamma_ij,P rho_ij;  dE/dC = -sum_G w G (R_im rho_re - R_re rho_im)
            tq = GClock::now();
            const Matrix R = Ga.transpose() * rp;  // nac x 2ng
            // nuclei: S_D = sum_(i in a, j) D_ij rho_ij;  dE/dR_A = Z_A sum_G w G (S_im n_re - S_re n_im)
            Eigen::VectorXd dcv((Eigen::Index)nA * nj);
            for (int ca = 0; ca < nA; ++ca)
                for (int j = 0; j < nc; ++j)
                    if (jpos[j] >= 0) dcv((Eigen::Index)ca * nj + jpos[j]) = Dc(oo[a] + ca, j);
            const Eigen::VectorXd SD = rp.transpose() * dcv;
            for (int gg = 0; gg < ng; ++gg) {
                const auto& G = Gv[gg];
                for (int c = 0; c < nash; ++c)
                    for (int i = 0; i < (int)aux[c].lmn.size(); ++i) {
                        const int P = ao[c] + i;
                        const double f3 = -wt[gg] * (R(P, ng + gg) * ra(P, gg) - R(P, gg) * ra(P, ng + gg));
                        for (int k = 0; k < 3; ++k) g(aux[c].atom, k) += f3 * G[k];
                    }
                for (int C = 0; C < natoms; ++C) {
                    const double fn = Z[C] * wt[gg] * (SD(ng + gg) * rnA(C, gg) - SD(gg) * rnA(C, ng + gg));
                    for (int k = 0; k < 3; ++k) g(C, k) += fn * G[k];
                }
            }
            q_rphase += gsince(tq);
        }
    } else {  // QM_PERIODIC GPU
        // QM_PERIODIC GPU: a thread that waits for its device job leaves its core idle; a few extra threads keep the cores busy
        // (each shell is computed by one thread, so the result does not depend on the thread count)
        constexpr int kGpuWaitThreads = 4;
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads + kGpuWaitThreads) reduction(+ : q_gamma, q_st, q_pairs, q_real, q_nuc, q_dev)
        for (int a = 0; a < nsh; ++a) {
            KWork kw;
            std::vector<double> buf;
            Matrix& g = gloc[a];
            const qmri::Shell& A = osh[a];
            const int nA = (int)A.lmn.size(), atA = A.atom;
            Matrix Ga;
            auto tq = GClock::now();
            std::vector<int> bl, jpos;
            const int nj = partnerRows(a, bl, jpos);
            gammaRows(a, bl, jpos, nj, Ga);
            q_gamma += gsince(tq);
            tq = GClock::now();
            // QM_PERIODIC GPU: distributions of every partner block (all images) collected for the device job
            std::vector<GpuPbcDist> jd, jdd;
            std::vector<double> jh;
            std::vector<int> jrow0, jnB, jdoff, jddoff, jatB;
            std::vector<GpuPbcPairImage> jsp;
            std::vector<int> jtask;  // (pair image, aux shell) pairs of the real-space part
            auto collect = [&](const std::vector<Dist>& src, std::vector<GpuPbcDist>& dst) {
                for (const Dist& x : src) {
                    GpuPbcDist y;
                    y.p = x.p;
                    for (int k = 0; k < 3; ++k) y.P[k] = x.P[k];
                    y.L = x.L;
                    y.nc = x.nc;
                    y.hoff = (long long)jh.size();
                    jh.insert(jh.end(), x.h.begin(), x.h.end());
                    dst.push_back(y);
                }
            };
            for (int b : bl) {
                const qmri::Shell& B = osh[b];
                const int nB = (int)B.lmn.size(), atB = B.atom;
                jrow0.push_back(jpos[oo[b]]);
                jnB.push_back(nB);
                jatB.push_back(atB);
                jdoff.push_back((int)jd.size());
                jddoff.push_back((int)jdd.size());
                const double amn = minExp(A), bmn = minExp(B), mu = amn * bmn / (amn + bmn);
                const double Rp = std::sqrt((lnp + 8.0) / mu);
                const double Dab[3] = { A.x - B.x, A.y - B.y, A.z - B.z };
                for (const auto& T : images(cell, Dab, Rp)) {
                    double gA[3] = { 0, 0, 0 };
                    tq = GClock::now();
                    overlapKineticDeriv(A, B, T.data(), oo[a], oo[b], thr, Ws, Dc, gA);
                    q_st += gsince(tq);
                    tq = GClock::now();
                    for (int k = 0; k < 3; ++k) {
                        g(atA, k) += gA[k];
                        g(atB, k) -= gA[k];
                    }
                    GradPair sp;
                    sp.a = a;
                    sp.b = b;
                    pairDists(A, B, T.data(), thr, sp.d);
                    if (sp.d.empty()) continue;
                    pairDistsDeriv(A, B, T.data(), thr, sp.dd);
                    double h2 = 0.0;
                    const double Bp[3] = { B.x + T[0], B.y + T[1], B.z + T[2] }, Ap[3] = { A.x, A.y, A.z };
                    for (int k = 0; k < 3; ++k) {
                        sp.M[k] = 0.5 * (Ap[k] + Bp[k]);
                        h2 += 0.25 * (Ap[k] - Bp[k]) * (Ap[k] - Bp[k]);
                    }
                    sp.half = std::sqrt(h2);
                    sp.pmin = 1e300;
                    for (const Dist& d : sp.d) sp.pmin = std::min(sp.pmin, d.p);
                    q_pairs += gsince(tq);
                    tq = GClock::now();
                    if (real_dev[a]) {  // the real-space 3-centre part of this image runs in the device job
                        GpuPbcPairImage pi;
                        for (int k = 0; k < 3; ++k) pi.M[k] = sp.M[k];
                        pi.half = sp.half;
                        pi.pmin = sp.pmin;
                        pi.b = (int)jrow0.size() - 1;
                        pi.dd0 = (int)jdd.size();
                        pi.dd1 = pi.dd0 + (int)sp.dd.size();
                        // tasks: aux shells with an image within the reach of the CPU loop below (same test as images())
                        for (int c = 0; c < nash; ++c) {
                            const double aw = 1.0 / (1.0 / sp.pmin + 1.0 / amin[c] + w2inv);
                            const double Rc = std::sqrt((lnp + 8.0) / aw) + sp.half;
                            const double D[3] = { sp.M[0] - aux[c].x, sp.M[1] - aux[c].y, sp.M[2] - aux[c].z };
                            bool any = false;
                            int lo[3], hi[3];
                            for (int k = 0; k < 3; ++k) {
                                lo[k] = (int)std::ceil((D[k] - Rc) / cell.L[k]);
                                hi[k] = (int)std::floor((D[k] + Rc) / cell.L[k]);
                            }
                            for (int nx = lo[0]; nx <= hi[0] && !any; ++nx)
                                for (int ny = lo[1]; ny <= hi[1] && !any; ++ny)
                                    for (int nz = lo[2]; nz <= hi[2] && !any; ++nz) {
                                        const double dx = D[0] - nx * cell.L[0], dy = D[1] - ny * cell.L[1], dz = D[2] - nz * cell.L[2];
                                        any = dx * dx + dy * dy + dz * dz <= Rc * Rc;
                                    }
                            if (any) {
                                jtask.push_back((int)jsp.size());
                                jtask.push_back(c);
                            }
                        }
                        jsp.push_back(pi);
                    }
                    // real space: 3-centre (aux centre = minus the orbital centres) and nuclear attraction
                    for (int c = 0; c < nash && !real_dev[a]; ++c) {
                        const double aw = 1.0 / (1.0 / sp.pmin + 1.0 / amin[c] + w2inv);
                        const double Rc = std::sqrt((lnp + 8.0) / aw) + sp.half;
                        const double D[3] = { sp.M[0] - aux[c].x, sp.M[1] - aux[c].y, sp.M[2] - aux[c].z };
                        const auto imgs = images(cell, D, Rc);
                        if (imgs.empty()) continue;
                        const int ncc = (int)aux[c].lmn.size();
                        double sA[3] = { 0, 0, 0 }, sB[3] = { 0, 0, 0 };
                        (void)ncc;
                        buf.assign((size_t)nA * nB * 6, 0.0);
                        const std::function<const double*(int)> gwRow = [&](int r) {
                            return &Ga((Eigen::Index)(r / nB) * nj + jpos[oo[b] + r % nB], ao[c]);
                        };
                        for (const auto& Tk : imgs)
                            for (const Dist& x : sp.dd)
                                for (const Dist& y : adist[c]) distDistContract(Kernel::Erfc, w, x, y, Tk.data(), nA * nB, gwRow, buf.data(), kw);
                        for (int r = 0; r < nA * nB; ++r)
                            for (int d6 = 0; d6 < 6; ++d6) {
                                if (d6 < 3) sA[d6] += buf[(size_t)r * 6 + d6];
                                else sB[d6 - 3] += buf[(size_t)r * 6 + d6];
                            }
                        for (int k = 0; k < 3; ++k) {
                            g(atA, k) += sA[k];
                            g(atB, k) += sB[k];
                            g(aux[c].atom, k) -= sA[k] + sB[k];
                        }
                    }
                    q_real += gsince(tq);
                    tq = GClock::now();
                    for (int C = 0; C < natoms; ++C) {
                        if (Z[C] == 0) continue;
                        const double aw = 1.0 / (1.0 / sp.pmin + w2inv);
                        const double Rc = std::sqrt((lnp + 8.0) / aw) + sp.half;
                        const double D[3] = { sp.M[0] - pos(C, 0), sp.M[1] - pos(C, 1), sp.M[2] - pos(C, 2) };
                        double sA[3] = { 0, 0, 0 }, sB[3] = { 0, 0, 0 };
                        for (const auto& Tk : images(cell, D, Rc)) {
                            const double Cp[3] = { pos(C, 0) + Tk[0], pos(C, 1) + Tk[1], pos(C, 2) + Tk[2] };
                            for (const Dist& x : sp.dd) {
                                buf.assign(x.nc, 0.0);
                                distPoint(Kernel::Erfc, w, x, Cp, buf.data(), kw);
                                for (int ca = 0; ca < nA; ++ca)
                                    for (int cb = 0; cb < nB; ++cb) {
                                        const double dd = -Z[C] * Dc(oo[a] + ca, oo[b] + cb);
                                        for (int d6 = 0; d6 < 6; ++d6) {
                                            const double s3 = dd * buf[(ca * nB + cb) * 6 + d6];
                                            if (d6 < 3) sA[d6] += s3;
                                            else sB[d6 - 3] += s3;
                                        }
                                    }
                            }
                        }
                        for (int k = 0; k < 3; ++k) {
                            g(atA, k) += sA[k];
                            g(atB, k) += sB[k];
                            g(C, k) -= sA[k] + sB[k];
                        }
                    }
                    q_nuc += gsince(tq);
                    tq = GClock::now();
                    // the reciprocal part of this image runs in the device job below
                    collect(sp.d, jd);
                    collect(sp.dd, jdd);
                    q_pairs += gsince(tq);
                }
            }
            {  // one device job for this home shell
                tq = GClock::now();
                jdoff.push_back((int)jd.size());
                jddoff.push_back((int)jdd.size());
                const int m = nA * nj, nbj = (int)jrow0.size();
                Eigen::VectorXd dcv(m);
                for (int ca = 0; ca < nA; ++ca)
                    for (int j = 0; j < nc; ++j)
                        if (jpos[j] >= 0) dcv((Eigen::Index)ca * nj + jpos[j]) = Dc(oo[a] + ca, j);
                std::vector<double> gb6((size_t)6 * nbj), faux((size_t)3 * nac), fnuc((size_t)3 * natoms);
                GpuPbcShellJob job;
                job.m = m;
                job.nj = nj;
                job.nA = nA;
                job.Ga = Ga.data();
                job.dcv = dcv.data();
                job.nb = nbj;
                job.b_row0 = jrow0.data();
                job.b_nB = jnB.data();
                job.d_off = jdoff.data();
                job.dd_off = jddoff.data();
                job.nd = (int)jd.size();
                job.ndd = (int)jdd.size();
                job.d = jd.data();
                job.dd = jdd.data();
                job.h = jh.data();
                job.nh = (long long)jh.size();
                job.gb6 = gb6.data();
                job.faux = faux.data();
                job.fnuc = fnuc.data();
                std::vector<double> gtask(jtask.size() * 3);
                job.nsp = (int)jsp.size();
                job.sp = jsp.data();
                job.ntask = (int)(jtask.size() / 2);
                job.task = jtask.data();
                job.gtask = gtask.data();
                std::string err;
                const bool ok_dev = dev->run(job, err);
                static const bool check = [] {
                    const char* e = std::getenv("CURCUMA_QM_PBC_GPU_CHECK");
                    return e && e[0] == '1';
                }();
                if (ok_dev && check && a < 4) {
                    // diagnostic (CURCUMA_QM_PBC_GPU_CHECK=1, first shells): the same three quantities from the collected
                    // distributions with the host kernels, printed against the device values
                    Matrix Fh = Ga * ra - dcv * rn, rph = Matrix::Zero(m, 2 * ng);
                    std::vector<double> g6h((size_t)6 * nbj, 0.0);
                    std::vector<double> rre, rim;
                    for (int ib = 0; ib < nbj; ++ib) {
                        const int nB = jnB[ib];
                        auto toDist = [&](const GpuPbcDist& y) {
                            Dist x;
                            x.p = y.p;
                            for (int k = 0; k < 3; ++k) x.P[k] = y.P[k];
                            x.L = y.L;
                            x.nc = y.nc;
                            const size_t nh = simplex(y.L).tuv.size();
                            x.h.assign(jh.begin() + y.hoff, jh.begin() + y.hoff + (long long)y.nc * nh);
                            return x;
                        };
                        for (int gg = 0; gg < ng; ++gg) {
                            for (int di = jdoff[ib]; di < jdoff[ib + 1]; ++di) {
                                const Dist x = toDist(jd[di]);
                                rre.assign(x.nc, 0.0);
                                rim.assign(x.nc, 0.0);
                                distFT(x, Gv[gg].data(), rre.data(), rim.data(), 1);
                                for (int c = 0; c < x.nc; ++c) {
                                    const Eigen::Index r = (Eigen::Index)(c / nB) * nj + jrow0[ib] + c % nB;
                                    rph(r, gg) += rre[c];
                                    rph(r, ng + gg) += rim[c];
                                }
                            }
                            for (int di = jddoff[ib]; di < jddoff[ib + 1]; ++di) {
                                const Dist x = toDist(jdd[di]);
                                rre.assign(x.nc, 0.0);
                                rim.assign(x.nc, 0.0);
                                distFT(x, Gv[gg].data(), rre.data(), rim.data(), 1);
                                for (int q = 0; q < x.nc; ++q) {
                                    const Eigen::Index r = (Eigen::Index)(q / 6 / nB) * nj + jrow0[ib] + (q / 6) % nB;
                                    g6h[(size_t)6 * ib + q % 6] += wt[gg] * (rre[q] * Fh(r, gg) + rim[q] * Fh(r, ng + gg));
                                }
                            }
                        }
                    }
                    const Matrix Rh = Ga.transpose() * rph;
                    const Eigen::VectorXd SDh = rph.transpose() * dcv;
                    double d6 = 0, m6 = 0, da = 0, ma = 0, dn = 0, mn = 0;
                    for (size_t i = 0; i < g6h.size(); ++i) {
                        d6 = std::max(d6, std::abs(g6h[i] - gb6[i]));
                        m6 = std::max(m6, std::abs(g6h[i]));
                    }
                    for (int P = 0; P < nac; ++P)
                        for (int k = 0; k < 3; ++k) {
                            double s = 0.0;
                            for (int gg = 0; gg < ng; ++gg) s += -wt[gg] * (Rh(P, ng + gg) * ra(P, gg) - Rh(P, gg) * ra(P, ng + gg)) * Gv[gg][k];
                            da = std::max(da, std::abs(s - faux[(size_t)3 * P + k]));
                            ma = std::max(ma, std::abs(s));
                        }
                    for (int C = 0; C < natoms; ++C)
                        for (int k = 0; k < 3; ++k) {
                            double s = 0.0;
                            for (int gg = 0; gg < ng; ++gg) s += Z[C] * wt[gg] * (SDh(ng + gg) * rnA(C, gg) - SDh(gg) * rnA(C, ng + gg)) * Gv[gg][k];
                            dn = std::max(dn, std::abs(s - fnuc[(size_t)3 * C + k]));
                            mn = std::max(mn, std::abs(s));
                        }
#pragma omp critical(qm_pbc_dev_err)
                    CurcumaLogger::info(fmt::format("QM periodic GPU check shell {}: gb6 max|d| {:.3e} (max {:.3e}), aux phases {:.3e} ({:.3e}), "
                                                    "nuclear phases {:.3e} ({:.3e})", a, d6, m6, da, ma, dn, mn));
                }
                if (!ok_dev) {
#pragma omp critical(qm_pbc_dev_err)
                    if (dev_err.empty()) dev_err = err;
                } else {
                    for (int ib = 0; ib < nbj; ++ib)
                        for (int k = 0; k < 3; ++k) {
                            g(atA, k) += gb6[(size_t)6 * ib + k];
                            g(jatB[ib], k) += gb6[(size_t)6 * ib + 3 + k];
                        }
                    for (int c = 0; c < nash; ++c)
                        for (int i = 0; i < (int)aux[c].lmn.size(); ++i)
                            for (int k = 0; k < 3; ++k) g(aux[c].atom, k) += faux[(size_t)3 * (ao[c] + i) + k];
                    for (int C = 0; C < natoms; ++C)
                        for (int k = 0; k < 3; ++k) g(C, k) += fnuc[(size_t)3 * C + k];
                    for (size_t t = 0; t < jtask.size() / 2; ++t) {  // real-space 3-centre part, task order
                        const int s = jtask[2 * t], c = jtask[2 * t + 1];
                        for (int k = 0; k < 3; ++k) {
                            const double sA = gtask[6 * t + k], sB = gtask[6 * t + 3 + k];
                            g(atA, k) += sA;
                            g(jatB[jsp[s].b], k) += sB;
                            g(aux[c].atom, k) -= sA + sB;
                        }
                    }
                }
                q_dev += gsince(tq);
            }
        }
    }
    if (!dev_err.empty()) {  // QM_PERIODIC GPU: a device error during the loop is an error, never a partial gradient
        why = "periodic gradient on the device: " + dev_err;
        return false;
    }
    auto tq2 = GClock::now();
    // 2-centre real space: E_2 = -sum_PQ M_PQ (P|Q); slot-1 derivative to atom(P), minus it to atom(Q)
    std::vector<Matrix> gaux(nash, Matrix::Zero(natoms, 3));
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (int c = 0; c < nash; ++c) {
        KWork kw;
        std::vector<double> buf;
        const int nci = (int)aux[c].lmn.size();
        for (int e = 0; e < nash; ++e) {
            const double aw = 1.0 / (1.0 / amin[c] + 1.0 / amin[e] + w2inv);
            const double Rc = std::sqrt((lnp + 8.0) / aw);
            const double D[3] = { aux[c].x - aux[e].x, aux[c].y - aux[e].y, aux[c].z - aux[e].z };
            double gc[3] = { 0, 0, 0 };
            for (const auto& Tk : images(cell, D, Rc))
                for (const Dist& x : adder[c])
                    for (const Dist& y : adist[e]) {
                        buf.assign((size_t)x.nc * y.nc, 0.0);
                        distDist(Kernel::Erfc, w, x, y, Tk.data(), buf.data(), kw);
                        for (int i = 0; i < nci; ++i)
                            for (int d = 0; d < 3; ++d)
                                for (int k = 0; k < y.nc; ++k) gc[d] -= Mc(ao[c] + i, ao[e] + k) * buf[(size_t)(i * 3 + d) * y.nc + k];
                    }
            for (int k = 0; k < 3; ++k) {
                gaux[c](aux[c].atom, k) += gc[k];
                gaux[c](aux[e].atom, k) -= gc[k];
            }
        }
    }
    q_2c = gsince(tq2);
    tq2 = GClock::now();
    // 2-centre reciprocal: U_P = sum_Q M_PQ rho_Q;  dE/dC_a = -2 sum_{P in a} sum_G w G (rho_im U_re - rho_re U_im)
    Matrix grec = Matrix::Zero(natoms, 3);
    {
        const Matrix U = parallelProduct(Mc, ra, threads);
        for (int gg = 0; gg < ng; ++gg) {
            const auto& G = Gv[gg];
            for (int c = 0; c < nash; ++c)
                for (int i = 0; i < (int)aux[c].lmn.size(); ++i) {
                    const int P = ao[c] + i;
                    const double f2 = -2.0 * wt[gg] * (ra(P, ng + gg) * U(P, gg) - ra(P, gg) * U(P, ng + gg));
                    for (int k = 0; k < 3; ++k) grec(aux[c].atom, k) += f2 * G[k];
                }
        }
    }
    q_2crec = gsince(tq2);
    if (const char* pf = std::getenv("CURCUMA_QM_PBC_PROFILE"); pf && pf[0] == '1' && CurcumaLogger::get_verbosity() >= 2) {
        const double tot = q_gamma + q_fp + q_st + q_pairs + q_real + q_nuc + q_ft + q_rphase;
        auto pc = [&](double x) { return tot > 0 ? 100.0 * x / tot : 0.0; };
        CurcumaLogger::info(fmt::format("QM periodic gradient profile: before the shell loop (densities, Gamma, M, tables) {:.0f} ms wall; "
                                        "shell loop {:.0f} ms wall; 2-centre real {:.0f} ms, 2-centre reciprocal {:.0f} ms wall",
                                        t_pre4, msSince(t0) - t_pre4 - q_2c - q_2crec, q_2c, q_2crec));
        CurcumaLogger::info(fmt::format("QM periodic gradient shell loop (thread-summed ms, %): gamma rows {:.0f} ({:.1f}), field Ga ra {:.0f} ({:.1f}), "
                                        "S/T' {:.0f} ({:.1f}), pair dists {:.0f} ({:.1f}), real-space 3c' {:.0f} ({:.1f}), nuclear' {:.0f} ({:.1f}), "
                                        "pair FT + contraction {:.0f} ({:.1f}), aux/nuclear phases (Ga^T rp) {:.0f} ({:.1f})",
                                        q_gamma, pc(q_gamma), q_fp, pc(q_fp), q_st, pc(q_st), q_pairs, pc(q_pairs), q_real, pc(q_real),
                                        q_nuc, pc(q_nuc), q_ft, pc(q_ft), q_rphase, pc(q_rphase)));
        if (gpu)
            CurcumaLogger::info(fmt::format("QM periodic gradient device jobs: {:.0f} ms thread-summed wait, {:.0f} ms device (serialised)",
                                            q_dev, dev->deviceMs()));
    }
    const double t_real = msSince(t0);
    (void)t_real;

    // ---- 6. sum in a fixed order, nuclear repulsion ----
    grad = Matrix::Zero(natoms, 3);
    for (int a = 0; a < nsh; ++a) grad += gloc[a];
    for (int c = 0; c < nash; ++c) grad += gaux[c];
    grad += grec;
    std::vector<double> qz(Z.begin(), Z.end());
    grad += ewaldGradient(qz, pos, cell, thr);
    if (CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::info(fmt::format("QM periodic gradient: densities/Gamma/M {:.0f} ms{}, real {:.0f} ms, total {:.0f} ms, {} G vectors",
                                        t_dens, Lf.empty() ? "" : " (factorised exchange)", t_real, msSince(t0), Gv.size()));
    return true;
}

// =================================================================================================================
// Periodic DFT grid and Bloch AO values (Claude Generated, Nov 2026, QM_PERIODIC K1)
// =================================================================================================================

namespace {

/// quintic switch 1 -> 0 between R1 and R2 and its derivative d g / d d
inline void atomSwitch(double d, double R1, double R2, double& g, double& dg)
{
    if (d <= R1) {
        g = 1.0;
        dg = 0.0;
        return;
    }
    if (d >= R2) {
        g = 0.0;
        dg = 0.0;
        return;
    }
    const double w = R2 - R1, t = (d - R1) / w;
    g = 1.0 - t * t * t * (10.0 - 15.0 * t + 6.0 * t * t);
    dg = -30.0 * t * t * (1.0 - t) * (1.0 - t) / w;
}

/// Local partition data of one point: cluster atoms within R2, their distances, unit vectors and the pair factors.
struct PointPartition {
    std::vector<int> L;             ///< cluster atom indices
    std::vector<double> d, g, dg;   ///< distance, switch and its derivative
    std::vector<double> u;          ///< (r - R_X)/d_X, 3 per atom
    std::vector<double> s, f;       ///< s_AB, f_AB = 1 - g_B (1 - s_AB), row-major n x n
    std::vector<double> P;          ///< P_A
    double Zs = 0.0;
};

void pointPartition(const double r[3], const PeriodicGridInfo& info, PointPartition& pp)
{
    const int ncl = (int)info.Z.size();
    pp.L.clear();
    pp.d.clear();
    pp.u.clear();
    for (int X = 0; X < ncl; ++X) {
        const double dx = r[0] - info.pos(X, 0), dy = r[1] - info.pos(X, 1), dz = r[2] - info.pos(X, 2);
        const double dd = std::sqrt(dx * dx + dy * dy + dz * dz);
        if (dd >= info.R2) continue;
        pp.L.push_back(X);
        pp.d.push_back(dd);
        const double inv = dd > 0.0 ? 1.0 / dd : 0.0;
        pp.u.insert(pp.u.end(), { dx * inv, dy * inv, dz * inv });
    }
    const int n = (int)pp.L.size();
    pp.g.resize(n);
    pp.dg.resize(n);
    for (int i = 0; i < n; ++i) atomSwitch(pp.d[i], info.R1, info.R2, pp.g[i], pp.dg[i]);
    pp.s.assign((size_t)n * n, 1.0);
    pp.f.assign((size_t)n * n, 1.0);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            if (i == j) continue;
            const int A = pp.L[i], B = pp.L[j];
            const double R = (info.pos.row(A) - info.pos.row(B)).norm();
            const double mu = (pp.d[i] - pp.d[j]) / R;
            const double nu = mu + info.a(A, B) * (1.0 - mu * mu);
            const double sAB = 0.5 * (1.0 - qmgrid::kern::beckeIterate(nu));
            pp.s[(size_t)i * n + j] = sAB;
            pp.f[(size_t)i * n + j] = 1.0 - pp.g[j] * (1.0 - sAB);
        }
    pp.P.assign(n, 0.0);
    pp.Zs = 0.0;
    for (int i = 0; i < n; ++i) {
        double p = pp.g[i];
        for (int j = 0; j < n; ++j)
            if (j != i) p *= pp.f[(size_t)i * n + j];
        pp.P[i] = p;
        pp.Zs += p;
    }
}

}  // namespace

bool buildPeriodicGrid(const std::vector<int>& Z, const Matrix& pos, const Cell& cell, const qmgrid::GridOptions& opt,
                       qmgrid::MolecularGrid& grid, PeriodicGridInfo& info, std::string& why, int threads)
{
    const int natoms = (int)Z.size();
    int nr = 0, na = 0;
    if (!qmgrid::parseGridLevel(opt.level, nr, na, why)) return false;
    std::string part = opt.partition;
    std::transform(part.begin(), part.end(), part.begin(), ::tolower);
    if (part != "becke") {
        why = "periodic grid: only -qm.grid_partition becke is implemented";
        return false;
    }
    Matrix ang;
    Vector angw;
    if (!qmgrid::lebedevGrid(na, ang, angw)) {
        why = "periodic grid: no Lebedev grid with " + std::to_string(na) + " points";
        return false;
    }
    info = PeriodicGridInfo();
    info.R1 = 14.0;
    info.R2 = 18.0;
    // radial grids of the home atoms and the largest radius
    std::vector<std::vector<double>> rr(natoms), wr(natoms);
    for (int A = 0; A < natoms; ++A)
        if (!qmgrid::radialGrid(opt.radial, nr, Z[A], rr[A], wr[A], why)) return false;
    // cluster: home atoms first, then every image within R2 + (cell diagonal) of a home atom (all points kept lie
    // within R2 of their owner; an atom farther than R2 from a point does not enter it)
    double span = 0.0;  // largest distance between two home atoms
    for (int A = 0; A < natoms; ++A)
        for (int B = 0; B < natoms; ++B) span = std::max(span, (pos.row(A) - pos.row(B)).norm());
    const double Rcl = 2.0 * info.R2 + span + 1e-9;
    std::vector<std::array<double, 4>> cl;  // x y z home
    for (int A = 0; A < natoms; ++A) cl.push_back({ pos(A, 0), pos(A, 1), pos(A, 2), (double)A });
    for (int A = 0; A < natoms; ++A) {
        const double D[3] = { 0.0, 0.0, 0.0 };
        for (const auto& T : images(cell, D, Rcl)) {
            if (T[0] == 0.0 && T[1] == 0.0 && T[2] == 0.0) continue;
            cl.push_back({ pos(A, 0) + T[0], pos(A, 1) + T[1], pos(A, 2) + T[2], (double)A });
        }
    }
    const int ncl = (int)cl.size();
    info.pos.resize(ncl, 3);
    info.Z.resize(ncl);
    info.home.resize(ncl);
    for (int X = 0; X < ncl; ++X) {
        for (int k = 0; k < 3; ++k) info.pos(X, k) = cl[X][k];
        info.home[X] = (int)cl[X][3];
        info.Z[X] = Z[info.home[X]];
    }
    // size adjustment per element pair (qmgrid::partitionTables of two atoms, the molecular rule)
    info.a = Matrix::Zero(ncl, ncl);
    {
        std::map<std::pair<int, int>, double> apair;
        for (int A = 0; A < natoms; ++A)
            for (int B = 0; B < natoms; ++B) {
                const auto key = std::make_pair(Z[A], Z[B]);
                if (apair.count(key)) continue;
                Matrix p2 = Matrix::Zero(2, 3);
                p2(1, 0) = 1.0;
                Matrix invd, a2;
                bool strat = false;
                if (!qmgrid::partitionTables({ Z[A], Z[B] }, p2, opt, invd, a2, strat, why)) return false;
                apair[key] = a2(0, 1);
            }
        for (int X = 0; X < ncl; ++X)
            for (int Y = 0; Y < ncl; ++Y)
                if (X != Y) info.a(X, Y) = apair[std::make_pair(info.Z[X], info.Z[Y])];
    }
    info.valid = true;
    // points and weights
    std::vector<std::vector<double>> pts(natoms), qw(natoms), ww(natoms);
#pragma omp parallel for schedule(dynamic, 1) num_threads(std::max(1, threads))
    for (int A = 0; A < natoms; ++A) {
        PointPartition pp;
        for (int i = 0; i < nr; ++i) {
            if (rr[A][i] >= info.R2) continue;
            for (int j = 0; j < na; ++j) {
                const double r[3] = { pos(A, 0) + ang(j, 0) * rr[A][i], pos(A, 1) + ang(j, 1) * rr[A][i],
                                      pos(A, 2) + ang(j, 2) * rr[A][i] };
                pointPartition(r, info, pp);
                int io = -1;
                for (size_t k = 0; k < pp.L.size(); ++k)
                    if (pp.L[k] == A) io = (int)k;
                if (io < 0 || !(pp.Zs > 0.0)) continue;
                const double W = wr[A][i] * angw(j);
                pts[A].insert(pts[A].end(), { r[0], r[1], r[2] });
                qw[A].push_back(W);
                ww[A].push_back(W * pp.P[io] / pp.Zs);
            }
        }
    }
    long npts = 0;
    for (int A = 0; A < natoms; ++A) npts += (long)qw[A].size();
    grid = qmgrid::MolecularGrid();
    grid.n_radial = nr;
    grid.n_angular = na;
    grid.points.resize(npts, 3);
    grid.weights.resize(npts);
    grid.quadrature_weights.resize(npts);
    grid.atom.assign(npts, 0);
    grid.atom_offset.assign(natoms + 1, 0);
    long p = 0;
    for (int A = 0; A < natoms; ++A) {
        grid.atom_offset[A] = (int)p;
        for (size_t k = 0; k < qw[A].size(); ++k, ++p) {
            for (int c = 0; c < 3; ++c) grid.points(p, c) = pts[A][3 * k + c];
            grid.weights(p) = ww[A][k];
            grid.quadrature_weights(p) = qw[A][k];
            grid.atom[p] = A;
        }
    }
    grid.atom_offset[natoms] = (int)npts;
    return true;
}

bool periodicWeightGradient(const qmgrid::MolecularGrid& grid, const PeriodicGridInfo& info, int natoms, const Vector& f,
                            Matrix& grad, std::string& why, int threads)
{
    const int npts = grid.size();
    if (!info.valid || f.size() != npts) {
        why = "periodic grid weight gradient: no partition data or sizes do not match";
        return false;
    }
    grad = Matrix::Zero(natoms, 3);
    const int nchunks = std::max(1, std::min(64, npts / 256));
    std::vector<Matrix> gc(nchunks, Matrix::Zero(natoms, 3));
#pragma omp parallel for schedule(dynamic, 1) num_threads(std::max(1, threads))
    for (int c = 0; c < nchunks; ++c) {
        const int p0 = (int)((long long)npts * c / nchunks), p1 = (int)((long long)npts * (c + 1) / nchunks);
        Matrix& g = gc[c];
        PointPartition pp;
        std::vector<double> excl, dsdm, dPsum, dPO;
        for (int p = p0; p < p1; ++p) {
            if (f(p) == 0.0) continue;
            const double r[3] = { grid.points(p, 0), grid.points(p, 1), grid.points(p, 2) };
            pointPartition(r, info, pp);
            const int n = (int)pp.L.size(), O = grid.atom[p];
            int io = -1;
            for (int k = 0; k < n; ++k)
                if (pp.L[k] == O) io = k;
            if (io < 0 || !(pp.Zs > 0.0)) continue;
            // excl(i, j) = g_i prod_{k != i, j} f_ik  (prefix/suffix products, no division)
            excl.assign((size_t)n * n, 0.0);
            std::vector<double> pre(n + 1), suf(n + 1);
            for (int i = 0; i < n; ++i) {
                pre[0] = 1.0;
                for (int j = 0; j < n; ++j) pre[j + 1] = pre[j] * (j == i ? 1.0 : pp.f[(size_t)i * n + j]);
                suf[n] = 1.0;
                for (int j = n - 1; j >= 0; --j) suf[j] = suf[j + 1] * (j == i ? 1.0 : pp.f[(size_t)i * n + j]);
                for (int j = 0; j < n; ++j) excl[(size_t)i * n + j] = (j == i) ? 0.0 : pp.g[i] * pre[j] * suf[j + 1];
            }
            // d s_ij / d mu_ij
            dsdm.assign((size_t)n * n, 0.0);
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j) {
                    if (i == j) continue;
                    const int A = pp.L[i], B = pp.L[j];
                    const double R = (info.pos.row(A) - info.pos.row(B)).norm();
                    const double mu = (pp.d[i] - pp.d[j]) / R;
                    const double nu = mu + info.a(A, B) * (1.0 - mu * mu);
                    dsdm[(size_t)i * n + j] = -0.5 * qmgrid::kern::beckeIterateDerivative(nu) * (1.0 - 2.0 * info.a(A, B) * mu);
                }
            const double W = grid.quadrature_weights(p), invZ = 1.0 / pp.Zs, PO = pp.P[io];
            const double fw = f(p) * W;
            double tot[3] = { 0.0, 0.0, 0.0 };
            for (int x = 0; x < n; ++x) {
                const int X = pp.L[x];
                double dPX[3] = { 0, 0, 0 }, sumC[3] = { 0, 0, 0 }, dO[3] = { 0, 0, 0 };
                const double* uX = &pp.u[3 * x];
                // P_X: g_X' (-u_X) prod f + g_X sum_B excl_X(B)/g_X ... = sum_B excl(x,b) g_B ds_xb/dR_X
                double prodX = 1.0;
                for (int b = 0; b < n; ++b)
                    if (b != x) prodX *= pp.f[(size_t)x * n + b];
                for (int k = 0; k < 3; ++k) dPX[k] = pp.dg[x] * (-uX[k]) * prodX;
                for (int b = 0; b < n; ++b) {
                    if (b == x) continue;
                    const int B = pp.L[b];
                    const double R = (info.pos.row(X) - info.pos.row(B)).norm();
                    const double mu = (pp.d[x] - pp.d[b]) / R;
                    for (int k = 0; k < 3; ++k) {
                        const double dmu = -uX[k] / R - mu * (info.pos(X, k) - info.pos(B, k)) / (R * R);
                        dPX[k] += excl[(size_t)x * n + b] * pp.g[b] * dsdm[(size_t)x * n + b] * dmu;
                    }
                }
                for (int k = 0; k < 3; ++k) sumC[k] = dPX[k];
                if (x == io)
                    for (int k = 0; k < 3; ++k) dO[k] = dPX[k];
                // P_C, C != X: g_C excl_C(X) d f_CX / d R_X,  d f_CX = g_X' u_X (1 - s_CX) + g_X ds_CX/dmu dmu_CX/dR_X
                for (int cc = 0; cc < n; ++cc) {
                    if (cc == x) continue;
                    const int C = pp.L[cc];
                    const double R = (info.pos.row(C) - info.pos.row(X)).norm();
                    const double mu = (pp.d[cc] - pp.d[x]) / R;
                    const double e = excl[(size_t)cc * n + x];
                    if (e == 0.0) continue;
                    for (int k = 0; k < 3; ++k) {
                        const double dmu = uX[k] / R + mu * (info.pos(C, k) - info.pos(X, k)) / (R * R);
                        const double df = pp.dg[x] * uX[k] * (1.0 - pp.s[(size_t)cc * n + x]) + pp.g[x] * dsdm[(size_t)cc * n + x] * dmu;
                        sumC[k] += e * df;
                        if (cc == io) dO[k] += e * df;
                    }
                }
                for (int k = 0; k < 3; ++k) {
                    const double dw = fw * (dO[k] * invZ - PO * invZ * invZ * sumC[k]);
                    g(info.home[X], k) += dw;
                    tot[k] += dw;
                }
            }
            for (int k = 0; k < 3; ++k) g(O, k) -= tot[k];  // the point moves with its owner: dw/dr = -sum_X dw/dR_X
        }
    }
    for (int c = 0; c < nchunks; ++c) grad += gc[c];
    return true;
}

qmgrid::AOEvaluator blochEvaluator(const std::vector<GTO::Orbital>& basis, const Matrix& Q, const Matrix& pos,
                                   const Cell& cell, double reach, long* nimages)
{
    const std::vector<qmri::Shell> osh = qmri::orbitalShells(basis);
    const int nc = (int)basis.size(), natoms = (int)pos.rows();
    const Matrix Qo = Q.size() != 0 ? Q : Matrix(Matrix::Identity(nc, nc));
    std::vector<GTO::Orbital> ext;
    std::vector<int> src;  // home cartesian index of every ext orbital
    long nimg = 0;
    for (const qmri::Shell& s : osh) {
        const double amin = minExp(s);
        const double R = std::sqrt(80.0 / amin) + reach;
        std::map<std::array<long, 3>, std::array<double, 3>> tset;
        for (int A = 0; A < natoms; ++A) {
            const double D[3] = { pos(A, 0) - s.x, pos(A, 1) - s.y, pos(A, 2) - s.z };
            for (const auto& T : images(cell, D, R))
                tset[{ std::lround(T[0] / cell.L[0]), std::lround(T[1] / cell.L[1]), std::lround(T[2] / cell.L[2]) }] = T;
        }
        nimg += (long)tset.size();
        for (const auto& [key, T] : tset)
            for (int c = 0; c < (int)s.lmn.size(); ++c) {
                GTO::Orbital o = basis[s.first + c];
                o.x += T[0];
                o.y += T[1];
                o.z += T[2];
                ext.push_back(o);
                src.push_back(s.first + c);
            }
    }
    Matrix Qe = Matrix::Zero((Eigen::Index)ext.size(), Qo.cols());
    for (size_t i = 0; i < ext.size(); ++i) Qe.row((Eigen::Index)i) = Qo.row(src[i]);
    if (nimages) *nimages = nimg;
    return qmgrid::AOEvaluator(ext, Qe);
}

}  // namespace qmpbc

// =================================================================================================================
// QMEngine glue (Claude Generated, Nov 2026, QM_PERIODIC P2)
// =================================================================================================================

void QMEngine::readPeriodicConfig(const json& config)
{
    if (config.contains("pbc_omega") && config["pbc_omega"].is_number()) m_pbc_omega = config["pbc_omega"].get<double>();
    if (config.contains("pbc_precision") && config["pbc_precision"].is_number())
        m_pbc_precision = config["pbc_precision"].get<double>();
    if (config.contains("pbc_virial") && config["pbc_virial"].is_boolean()) m_pbc_virial_print = config["pbc_virial"].get<bool>();
    if (config.contains("pbc_storage") && config["pbc_storage"].is_string()) {
        m_pbc_storage = config["pbc_storage"].get<std::string>();
        std::transform(m_pbc_storage.begin(), m_pbc_storage.end(), m_pbc_storage.begin(), ::tolower);
    }
    if (config.contains("pbc_k_screen") && config["pbc_k_screen"].is_number()) m_pbc_k_screen = config["pbc_k_screen"].get<double>();
    if (config.contains("gpu_pbc_real_share") && config["gpu_pbc_real_share"].is_number())
        m_gpu_pbc_real_share = std::clamp(config["gpu_pbc_real_share"].get<double>(), 0.0, 1.0);
    if (config.contains("gpu_pbc_emulation") && config["gpu_pbc_emulation"].is_string()) {
        m_gpu_pbc_emulation = config["gpu_pbc_emulation"].get<std::string>();
        std::transform(m_gpu_pbc_emulation.begin(), m_gpu_pbc_emulation.end(), m_gpu_pbc_emulation.begin(), ::tolower);
    }
    if (config.contains("pbc_virial_step") && config["pbc_virial_step"].is_number())
        m_pbc_virial_step = config["pbc_virial_step"].get<double>();
    if (config.contains("pbc_charged") && config["pbc_charged"].is_string()) {
        m_pbc_charged = config["pbc_charged"].get<std::string>();
        std::transform(m_pbc_charged.begin(), m_pbc_charged.end(), m_pbc_charged.begin(), ::tolower);
    }
}

void QMEngine::setPeriodicCell(const double edges_angstrom[3])
{
    m_pbc = true;
    for (int k = 0; k < 3; ++k) m_pbc_edges[k] = edges_angstrom[k] * CurcumaUnit::Length::ANGSTROM_TO_BOHR;
    m_pbc_sys.reset();
    m_pbc_failed = false;
    m_pbc_error.clear();
    m_integrals_ready = false;
}

void QMEngine::clearPeriodicCell()
{
    if (m_pbc) m_integrals_ready = false;
    m_pbc = false;
    m_pbc_sys.reset();
    m_pbc_failed = false;
    m_pbc_error.clear();
}

double QMEngine::periodicNuclearRepulsion() const { return m_pbc_sys ? m_pbc_sys->e_nn : 0.0; }

bool QMEngine::setupPeriodic()
{
    m_pbc_sys.reset();
    m_pbc_failed = false;
    m_pbc_error.clear();
    qmcite::periodic();
    auto fail = [&](const std::string& w) {
        m_pbc_failed = true;
        m_pbc_error = "periodic QM: " + w;
        CurcumaLogger::error(m_pbc_error);
        return false;
    };
    if (!m_ecp_centres.empty()) return fail("atoms with an ECP (Rb-Rn with def2 bases) are not implemented with a cell");
    Matrix pos(m_atomcount, 3);
    for (int i = 0; i < m_atomcount; ++i)
        for (int k = 0; k < 3; ++k) pos(i, k) = CurcumaUnit::Length::angstrom_to_bohr(m_geometry(i, k));
    std::vector<qmri::Shell> aux;
    std::string file;
    try {
        file = qmri::resolveAuxBasisFile(m_ri_aux, "jk");
        aux = qmri::auxiliaryShells(qmri::parseTurbomoleBasis(file, qmbasis::parseMaxZ(m_atoms)), m_atoms, pos);
    } catch (const std::exception& e) {
        return fail(std::string("auxiliary basis: ") + e.what());
    }
    qmpbc::Cell cell;
    for (int k = 0; k < 3; ++k) cell.L[k] = m_pbc_edges[k];
    qmpbc::Options opt;
    opt.omega = m_pbc_omega;
    opt.precision = m_pbc_precision;
    opt.threads = std::max(1, m_threads);
    opt.k_screen = m_pbc_k_screen;  // S1
    setPeriodicGpuOptions(opt);     // QM_PERIODIC GPU (-gpu cuda)
    // T1 (Nov 2026): dense unless it does not fit (estimate: cartesian j3c and two active copies of the setup, B)
    if (m_pbc_storage != "auto" && m_pbc_storage != "dense" && m_pbc_storage != "packed")
        return fail("-qm.pbc_storage '" + m_pbc_storage + "' (use auto|dense|packed)");
    {
        long ncart = (long)m_gto_basis.size(), nac = 0, naux = 0;
        for (const auto& s : aux) {
            nac += (long)s.lmn.size();
            naux += (!m_cartesian_d && s.L >= 2) ? 2 * s.L + 1 : (long)s.lmn.size();
        }
        const double n2 = (double)m_nbf * m_nbf;
        const double dense_mb = 8.0 * ((double)ncart * ncart * nac + (double)nac * n2 + 2.0 * naux * n2) / 1e6;
        if (m_pbc_k_screen < 0.0) return fail("-qm.pbc_k_screen must be >= 0 (0 = off)");
        if (m_pbc_k_screen > 0.0 && m_pbc_storage == "dense")
            return fail("-qm.pbc_k_screen needs the packed storage (-qm.pbc_storage auto or packed)");
        m_pbc_packed = m_pbc_storage == "packed" || m_pbc_k_screen > 0.0 || (m_pbc_storage == "auto" && dense_mb > riMemoryLimitMB());
        opt.packed = m_pbc_packed;
        if (CurcumaLogger::get_verbosity() >= 2)
            CurcumaLogger::info(fmt::format("QM periodic: storage {} (dense setup estimate {:.0f} MB, limit {:.0f} MB)",
                                            m_pbc_packed ? "packed" : "dense", dense_mb, riMemoryLimitMB()));
    }
    auto sys = std::make_shared<qmpbc::System>();
    std::string why;
    if (!qmpbc::buildSystem(m_gto_basis, m_Q, aux, !m_cartesian_d, m_core_charges, pos, cell, opt, *sys, why)) return fail(why);
    if (sys->n != m_nbf) return fail(fmt::format("basis dimension {} != {}", sys->n, m_nbf));
    m_S = sys->S;
    m_T = sys->T;
    m_V = sys->V;
    m_H = m_T + m_V;
    m_pbc_sys = sys;
    m_pbc_builds = 0;
    m_pbc_build_ms = 0.0;
    if (CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::info(fmt::format("QM periodic: aux {} ({} functions), E_nn(Ewald) {:.12f} Eh, Madelung constant {:.12f}",
                                        file, sys->naux, sys->e_nn, sys->madelung));
    return true;
}

bool QMEngine::periodicRefusal(bool gradient)
{
    auto refuse = [&](const std::string& w) {
        m_pbc_failed = true;
        m_pbc_error = "periodic QM: " + w;
        CurcumaLogger::error(m_pbc_error);
        return false;
    };
    if (!m_pbc_sys) {
        if (m_pbc_failed) return false;  // setupPeriodic reported it
        return refuse("periodic integrals were not built");
    }
    if (m_functional != QMFunctional::HF && m_functional != QMFunctional::LDA && m_functional != QMFunctional::PBE
        && m_functional != QMFunctional::B3LYP && m_functional != QMFunctional::TPSS && m_functional != QMFunctional::SCAN)
        return refuse("only hf, lda, pbe, b3lyp, tpss and scan are implemented with a cell (no double hybrid)");
    // U1 (Nov 2026): UHF/UKS with a cell (periodic J and per-spin K, spin XC on the periodic grid)
    if (m_pbc_charged != "refuse" && m_pbc_charged != "background")
        return refuse("-qm.pbc_charged '" + m_pbc_charged + "' (use refuse|background)");
    if (std::lround(m_charge) != 0 && m_pbc_charged != "background")
        return refuse("a charged cell needs -qm.pbc_charged background (uniform neutralising background, PySCF's convention)");
    (void)gradient;  // G1 (Nov 2026): the periodic RHF gradient exists (periodicGradient)
    if (m_ri_mode == "j") return refuse("-qm.ri j is not available with a cell (the periodic path fits J and K, use off or jk)");
    if (m_exchange_method != "exact") return refuse("-qm.exchange_method cosx is not available with a cell");
    if (m_scf_stability != "off") return refuse("-qm.scf_stability is not available with a cell");
    if (m_gpu_pbc_emulation != "off" && m_gpu_pbc_emulation != "on" && m_gpu_pbc_emulation != "auto")
        return refuse("-qm.gpu_pbc_emulation '" + m_gpu_pbc_emulation + "' (use off|on|auto)");
    if (gpuRequested()) {
        // QM_PERIODIC GPU (Dec 2026): with -gpu cuda the device runs the setup fit, the factorised J/K (-qm.pbc_k_screen > 0)
        // and the gradient (reciprocal part, part of the real-space part, factorised densities); what stays on the CPU is
        // counted once per category
        static bool reported = false;
        if (!reported) {
            reported = true;
            if (m_gpu != "cuda" && m_gpu != "sycl")
                curcuma::reportGpuFallback("qm_pbc", "periodic cell: no " + m_gpu + " device path, everything on the CPU");
            else {
                if (m_pbc_k_screen <= 0.0)
                    curcuma::reportGpuFallback("qm_pbc_jk", "periodic J/K and gradient densities on the CPU (the device path needs "
                                                            "-qm.pbc_k_screen > 0)");
                if (isKohnSham()) curcuma::reportGpuFallback("qm_pbc_xc", "periodic exchange-correlation (grid) on the CPU");
            }
        }
    }
    return true;
}

// QM_PERIODIC GPU (Claude Generated, Dec 2026): -gpu cuda|sycl (sycl since Jan 2027, the translated CUDA kernels) hands
// the device to the periodic path; other backends have
// no periodic port (their fallback is counted in periodicRefusal).
void QMEngine::setPeriodicGpuOptions(qmpbc::Options& opt) const
{
    opt.gpu_backend.clear();
    if (!gpuRequested() || (m_gpu != "cuda" && m_gpu != "sycl")) return;
    opt.gpu_backend = m_gpu;
    opt.gpu_device = m_gpu_device;
    opt.gpu_emulation = m_gpu_pbc_emulation == "off" ? 0 : m_gpu_pbc_emulation == "on" ? 1 : 2;
    opt.gpu_max_mb = m_gpu_max_memory_mb;
    opt.gpu_real_share = m_gpu_pbc_real_share;
}

void QMEngine::periodicBuildJK(const Matrix& P, Matrix& J, Matrix& K) const
{
    const auto t0 = std::chrono::steady_clock::now();
    qmpbc::buildJK(*m_pbc_sys, P, J, K, std::max(1, m_threads));
    m_pbc_build_ms += qmpbc::msSince(t0);
    ++m_pbc_builds;
}

void QMEngine::periodicGradient()
{
    m_gradient_failed = false;
    m_gradient_error.clear();
    Matrix pos(m_atomcount, 3);
    for (int i = 0; i < m_atomcount; ++i)
        for (int k = 0; k < 3; ++k) pos(i, k) = CurcumaUnit::Length::angstrom_to_bohr(m_geometry(i, k));
    std::string why;
    std::vector<qmri::Shell> aux;
    try {
        aux = qmri::auxiliaryShells(qmri::parseTurbomoleBasis(qmri::resolveAuxBasisFile(m_ri_aux, "jk"), qmbasis::parseMaxZ(m_atoms)),
                                    m_atoms, pos);
    } catch (const std::exception& e) {
        why = e.what();
    }
    qmpbc::Cell cell;
    for (int k = 0; k < 3; ++k) cell.L[k] = m_pbc_edges[k];
    qmpbc::Options opt;
    opt.omega = m_pbc_sys ? m_pbc_sys->omega : m_pbc_omega;
    opt.precision = m_pbc_precision;
    opt.threads = std::max(1, m_threads);
    setPeriodicGpuOptions(opt);  // QM_PERIODIC GPU: empty backend without -gpu cuda
    if (m_pbc_sys) m_pbc_sys->gpu_k.reset();  // QM_PERIODIC GPU: free the SCF J/K device buffers for the gradient
    Matrix g;
    const Matrix Wp = periodicEnergyWeightedDensity();
    if (!m_pbc_sys || !why.empty()
        || !qmpbc::buildGradient(m_gto_basis, m_Q, aux, m_core_charges, pos, cell, opt, *m_pbc_sys, m_density, Wp, g, why,
                                 isKohnSham() ? m_xc.exact_exchange : 1.0, m_open_shell ? &m_density_a : nullptr,
                                 m_open_shell ? &m_density_b : nullptr)) {
        m_gradient = Matrix::Zero(m_atomcount, 3);
        m_gradient_failed = true;
        m_gradient_error = "periodic QM gradient: " + (why.empty() ? std::string("no periodic system") : why);
        CurcumaLogger::error(m_gradient_error);
        return;
    }
    if (isKohnSham() && m_open_shell) {  // U1: spin XC gradient on the Bloch AOs + periodic weight derivative
        qmxc::XCGradient xg;
        qmxc::buildXCGradientSpin(m_xc_grid, m_xc_ao, m_density_a, m_density_b, m_xc, m_xc_rho_threshold, m_threads,
                                  activeFunctionAtoms(), m_atomcount, xg);
        Matrix gw = Matrix::Zero(m_atomcount, 3);
        if (m_grid_response && !periodicGridWeightGradient(xg.edens, gw, why)) {
            m_gradient = Matrix::Zero(m_atomcount, 3);
            m_gradient_failed = true;
            m_gradient_error = "periodic QM gradient (UKS XC): " + why;
            CurcumaLogger::error(m_gradient_error);
            return;
        }
        g += xg.basis + (m_grid_response ? Matrix(xg.points + gw) : Matrix(Matrix::Zero(m_atomcount, 3)));
    } else if (isKohnSham()) {  // K2 (Nov 2026): basis + point parts on the Bloch AOs, weights of the periodic grid
        Matrix gb, gr;
        if (!xcGradient(gb, gr, why)) {
            m_gradient = Matrix::Zero(m_atomcount, 3);
            m_gradient_failed = true;
            m_gradient_error = "periodic QM gradient (XC): " + why;
            CurcumaLogger::error(m_gradient_error);
            return;
        }
        g += gb + gr;
    }
    m_gradient = g;
    if (CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::info(fmt::format("QM: periodic analytic gradient |g| = {:.6e} Eh/Bohr", g.norm()));
}

bool QMEngine::periodicGrid(qmgrid::MolecularGrid& grid, std::string& why) const
{
    qmpbc::Cell cell;
    for (int k = 0; k < 3; ++k) cell.L[k] = m_pbc_edges[k];
    auto info = std::make_shared<qmpbc::PeriodicGridInfo>();
    if (!qmpbc::buildPeriodicGrid(m_atoms, atomPositionsBohr(), cell, m_grid_options, grid, *info, why, m_threads)) return false;
    m_pbc_grid = info;
    if (const char* dump = std::getenv("CURCUMA_QM_PBC_GRID_DUMP"); dump && dump[0] != '\0') {
        // x y z w (Bohr) per line, for the PySCF same-grid comparison (scripts/qm_periodic_pyscf_reference.py)
        FILE* fp = std::fopen(dump, "w");
        if (fp) {
            for (int p = 0; p < grid.size(); ++p)
                std::fprintf(fp, "%.17e %.17e %.17e %.17e\n", grid.points(p, 0), grid.points(p, 1), grid.points(p, 2), grid.weights(p));
            std::fclose(fp);
        }
    }
    if (CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::info(fmt::format("QM periodic grid: {} points, {} partition atoms (home + images), sum w = {:.10f} "
                                        "(cell volume {:.10f} Bohr^3)", grid.size(), info->Z.size(), grid.weights.sum(),
                                        cell.volume()));
    return true;
}

qmgrid::AOEvaluator QMEngine::periodicAOEvaluator() const
{
    qmpbc::Cell cell;
    for (int k = 0; k < 3; ++k) cell.L[k] = m_pbc_edges[k];
    long nimg = 0;
    const double reach = m_pbc_grid ? m_pbc_grid->R2 : 18.0;
    qmgrid::AOEvaluator ev = qmpbc::blochEvaluator(m_gto_basis, m_Q, atomPositionsBohr(), cell, reach, &nimg);
    if (CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::info(fmt::format("QM periodic: Bloch AO evaluator with {} shell images", nimg));
    return ev;
}

bool QMEngine::periodicGridWeightGradient(const Vector& edens, Matrix& g, std::string& why) const
{
    if (!m_pbc_grid) {
        why = "periodic grid weight gradient: no grid";
        return false;
    }
    return qmpbc::periodicWeightGradient(m_xc_grid, *m_pbc_grid, m_atomcount, edens, g, why, m_threads);
}

// energy-weighted density: RHF D F D / 2, UHF/UKS sum_s sum_occ eps c c^T (U1, Nov 2026)
Matrix QMEngine::periodicEnergyWeightedDensity() const
{
    if (!m_open_shell) return 0.5 * m_density * m_fock * m_density;
    Matrix W = Matrix::Zero(m_nbf, m_nbf);
    for (int i = 0; i < m_nalpha; ++i) W += m_energies(i) * (m_mo.col(i) * m_mo.col(i).transpose());
    for (int i = 0; i < m_nbeta; ++i) W += m_energies_b(i) * (m_mo_b.col(i) * m_mo_b.col(i).transpose());
    return W;
}

bool QMEngine::updateCell(const double edges_angstrom[3], std::string& why)
{
    if (!m_pbc) {
        why = "updateCell: no periodic cell";
        return false;
    }
    for (int k = 0; k < 3; ++k) {
        if (!(edges_angstrom[k] > 0.0)) {
            why = "updateCell: edge lengths must be positive";
            return false;
        }
        m_pbc_edges[k] = edges_angstrom[k] * CurcumaUnit::Length::ANGSTROM_TO_BOHR;
    }
    // everything that depends on the cell is rebuilt by the next InitialiseMolecule (integrals, grid, Bloch AOs);
    // the converged density stays as the warm start of the next SCF
    m_pbc_sys.reset();
    m_integrals_ready = false;
    m_scf_ready = false;
    m_scf_converged = false;
    m_pbc_virial_valid = false;
    invalidateXC();
    return true;
}

// V1 (Claude Generated, Nov 2026): atomic virial Xi_kk = -dE/d eps_kk of the converged periodic state.
// Homogeneous strain of axis k: every coordinate x_k (atoms, basis centres, aux centres, the cell edge L_k) is scaled by
// (1 + eps). The SCF energy is stationary in the orbitals under the orthonormality constraint, so
//   dE/d eps = dE/d eps |_(D fixed in the AO basis)  -  Tr(W dS/d eps),
// and the first term (every integral: S, T, V, the RI tensor with its metric, E_nn, Madelung constant, the XC grid with
// its images and the Bloch AO values) is the central difference of E[D] at eps = +-h with the integrals rebuilt.
// Semi-numerical on purpose: the analytic strain derivative of the erfc / reciprocal / fit / grid terms would be a
// second copy of buildGradient with lattice-vector derivatives; this uses buildSystem as it stands (error ~ h^2).
bool QMEngine::periodicVirial()
{
    const curcuma::ScopedBlasThreads blas_threads(m_threads);   // BLAS and Eigen on -threads, not on every core
    m_pbc_virial_valid = false;
    m_pbc_virial = Eigen::Matrix3d::Zero();
    if (!m_pbc_sys) {
        m_pbc_error = "no periodic system";
        return false;
    }
    const auto t0 = std::chrono::steady_clock::now();
    const double h = m_pbc_virial_step;
    const double kx = isKohnSham() ? m_xc.exact_exchange : 1.0;
    const Matrix W = periodicEnergyWeightedDensity();
    const Matrix pos0 = atomPositionsBohr();
    qmpbc::Options opt;
    opt.omega = m_pbc_sys->omega;
    opt.precision = m_pbc_precision;
    opt.threads = std::max(1, m_threads);
    opt.packed = m_pbc_sys->packed;
    opt.k_screen = m_pbc_sys->k_screen;  // S1: the same exchange as the SCF
    auto energyAt = [&](int axis, double s, double& E, Matrix& S, std::string& why) -> bool {
        const double f = 1.0 + s;
        Matrix pos = pos0;
        pos.col(axis) *= f;
        std::vector<GTO::Orbital> basis = m_gto_basis;
        for (auto& o : basis) (axis == 0 ? o.x : axis == 1 ? o.y : o.z) *= f;
        qmpbc::Cell cell;
        for (int k = 0; k < 3; ++k) cell.L[k] = m_pbc_edges[k];
        cell.L[axis] *= f;
        std::vector<qmri::Shell> aux;
        try {
            aux = qmri::auxiliaryShells(qmri::parseTurbomoleBasis(qmri::resolveAuxBasisFile(m_ri_aux, "jk"), qmbasis::parseMaxZ(m_atoms)),
                                        m_atoms, pos);
        } catch (const std::exception& e) {
            why = e.what();
            return false;
        }
        qmpbc::System sys;
        if (!qmpbc::buildSystem(basis, m_Q, aux, !m_cartesian_d, m_core_charges, pos, cell, opt, sys, why)) return false;
        const Matrix H = sys.T + sys.V;
        double e = sys.e_nn + m_density.cwiseProduct(H).sum();
        if (m_open_shell) {
            Matrix Ja, Ka, Jb, Kb;
            qmpbc::buildJK(sys, m_density_a, Ja, Ka, opt.threads);
            qmpbc::buildJK(sys, m_density_b, Jb, Kb, opt.threads);
            e += 0.5 * m_density.cwiseProduct(Ja + Jb).sum()
                - 0.5 * kx * (m_density_a.cwiseProduct(Ka).sum() + m_density_b.cwiseProduct(Kb).sum());
        } else {
            Matrix J, K;
            qmpbc::buildJK(sys, m_density, J, K, opt.threads);
            e += 0.5 * m_density.cwiseProduct(J).sum() - 0.25 * kx * m_density.cwiseProduct(K).sum();
        }
        if (isKohnSham()) {
            qmgrid::MolecularGrid grid;
            qmpbc::PeriodicGridInfo info;
            if (!qmpbc::buildPeriodicGrid(m_atoms, pos, cell, m_grid_options, grid, info, why, opt.threads)) return false;
            const qmgrid::AOEvaluator ao = qmpbc::blochEvaluator(basis, m_Q, pos, cell, info.R2);
            if (m_open_shell) {
                qmxc::XCResultSpin xs;
                qmxc::buildVxcSpin(grid, ao, m_density_a, m_density_b, m_xc, m_xc_rho_threshold, opt.threads, xs);
                e += xs.exc;
            } else {
                qmxc::XCResult xr;
                qmxc::buildVxc(grid, ao, m_density, m_xc, m_xc_rho_threshold, opt.threads, xr);
                e += xr.exc;
            }
        }
        E = e;
        S = sys.S;
        return true;
    };
    for (int axis = 0; axis < 3; ++axis) {
        double Ep, Em;
        Matrix Sp, Sm;
        std::string why;
        if (!energyAt(axis, h, Ep, Sp, why) || !energyAt(axis, -h, Em, Sm, why)) {
            m_pbc_error = "virial: " + why;
            return false;
        }
        const double dEde = (Ep - Em) / (2.0 * h) - W.cwiseProduct(Sp - Sm).sum() / (2.0 * h);
        m_pbc_virial(axis, axis) = -dEde;
    }
    m_pbc_virial_valid = true;
    if (m_pbc_virial_print || CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::result(fmt::format("QM periodic virial Xi = -dE/d eps (Eh): xx {:.12e} yy {:.12e} zz {:.12e} "
                                          "(strain step {:g}, {:.0f} ms)", m_pbc_virial(0, 0), m_pbc_virial(1, 1), m_pbc_virial(2, 2), h,
                                          qmpbc::msSince(t0)));
    return true;
}
