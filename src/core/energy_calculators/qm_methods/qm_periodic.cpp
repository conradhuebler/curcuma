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

#include "qm_engine.h"
#include "qm_integrals.hpp"  // qmint::boysFunction
#include "src/core/curcuma_logger.h"
#include "src/core/gpu_fallback.h"
#include "src/core/units.h"
#include "src/core/energy_calculators/qm_methods/qm_basis_embedded.h"

#include <fmt/format.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <complex>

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
    } else {
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(J2c);
        const Eigen::VectorXd ev = es.eigenvalues();
        std::vector<int> keep;
        for (int i = 0; i < ev.size(); ++i)
            if (ev(i) > opt.lindep) keep.push_back(i);
        Eigen::MatrixXd W((int)keep.size(), naux);
        for (size_t k = 0; k < keep.size(); ++k) W.row(k) = es.eigenvectors().col(keep[k]).transpose() / std::sqrt(ev(keep[k]));
        out.B = W * Eigen::MatrixXd(J3);
        out.metric_eigen = true;
        out.metric_dropped = naux - (int)keep.size();
    }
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
// J and K
// =================================================================================================================

void buildJK(const System& sys, const Matrix& P, Matrix& J, Matrix& K, int threads)
{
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

}  // namespace qmpbc

// =================================================================================================================
// QMEngine glue (Claude Generated, Nov 2026, QM_PERIODIC P2)
// =================================================================================================================

void QMEngine::readPeriodicConfig(const json& config)
{
    if (config.contains("pbc_omega") && config["pbc_omega"].is_number()) m_pbc_omega = config["pbc_omega"].get<double>();
    if (config.contains("pbc_precision") && config["pbc_precision"].is_number())
        m_pbc_precision = config["pbc_precision"].get<double>();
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
    if (m_functional != QMFunctional::HF) return refuse("only closed-shell hf is implemented with a cell (no Kohn-Sham)");
    if (m_open_shell) return refuse("only closed-shell RHF is implemented with a cell (no UHF, -spin 0)");
    if (std::lround(m_charge) != 0) return refuse("only a neutral cell is implemented");
    if (gradient) return refuse("no analytic gradient with a cell (energy only: -sp)");
    if (m_ri_mode == "j") return refuse("-qm.ri j is not available with a cell (the periodic path fits J and K, use off or jk)");
    if (m_exchange_method != "exact") return refuse("-qm.exchange_method cosx is not available with a cell");
    if (m_scf_stability != "off") return refuse("-qm.scf_stability is not available with a cell");
    if (gpuRequested()) {
        static bool reported = false;
        if (!reported) {
            reported = true;
            curcuma::reportGpuFallback("qm_pbc", "periodic cell: Gamma-point integrals and J/K run on the CPU");
        }
    }
    return true;
}

void QMEngine::periodicBuildJK(const Matrix& P, Matrix& J, Matrix& K) const
{
    const auto t0 = std::chrono::steady_clock::now();
    qmpbc::buildJK(*m_pbc_sys, P, J, K, std::max(1, m_threads));
    m_pbc_build_ms += qmpbc::msSince(t0);
    ++m_pbc_builds;
}
