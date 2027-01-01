/*
 * <Native QM engine -- density fitting (RI-J / RI-JK), WP10>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * See qm_ri.h for the equations and literature. Contents:
 *   1. Turbomole-format auxiliary basis parser and file resolution
 *   2. Shells, Hermite expansion, Coulomb auxiliary R, pair-pair kernel
 *   3. Harmonic (pure) transform for any L
 *   4. RIJK: 3-index tensor, metric, factorisation, J/K builds
 *   5. QMEngine glue: -qm.ri parameters, buildJK dispatch (exact path untouched)
 *
 * Claude Generated (Oct 2026, WP10). AI-generated, machine-tested.
 *
 * This program is free software under GPL-3.0
 */

#include "host_lapack.h"
#include "qm_ri.h"
#include "qm_engine.h"
#include "qm_citations.h"
#include "qm_basis_embedded.h"  // built-in fitting sets (Nov 2026)
#include "qm_elements.h"
#include "qm_gpu_ri_backend.h"

#include "src/core/blas_threads.h"
#include "src/core/curcuma_logger.h"
#include "src/core/energy_calculators/gpu_plugin.h"
#include "src/core/gpu_fallback.h"
#include "src/core/units.h"

#include <Eigen/Dense>
#include <fmt/format.h>

#include <algorithm>
#include <array>
#if defined(__AVX2__) && defined(__FMA__)
#include <immintrin.h>
#endif
#include <atomic>
#include <numeric>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <limits>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <thread>

#ifdef _OPENMP
#include <omp.h>
#endif
#ifndef _WIN32
#include <sys/resource.h>
#endif

namespace qmri {

namespace {
constexpr double PI = 3.14159265358979323846264338327950288;

double msSince(std::chrono::steady_clock::time_point t0)
{
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
}

std::string lower(std::string s)
{
    for (char& c : s) c = (char)std::tolower((unsigned char)c);
    return s;
}

bool fileExists(const std::string& p)
{
    std::ifstream f(p);
    return f.good();
}
}  // namespace

// =================================================================================
// 1. Auxiliary basis file
// =================================================================================

// Turbomole format (Basis Set Exchange export "turbomole"):
//   $jbas            (or $jkbas, $basis ...)
//   *
//   h def2-universal-JFIT
//   *
//       3   s
//        15.6752927              0.0186886
//        ...
//   *
//   he ...
//   $end
// Lines starting with '#' are comments. Coefficients refer to normalised primitives.
// Claude Generated (Nov 2026): `path` may be the pseudo path "[embedded]/<name>.turbomole" of a built-in set
// (resolveAuxBasisFile); its text goes through the same stream parser as a file.
AuxBasisMap parseTurbomoleBasis(const std::string& path, int max_z)
{
    if (qmbasis::isEmbeddedPath(path)) {
        std::string text;
        if (!qmbasis::embeddedText(path, text, max_z)) throw std::runtime_error("no built-in text for " + path);
        std::istringstream in(text);
        return parseTurbomoleStream(in, path);
    }
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open auxiliary basis file " + path);
    AuxBasisMap map = parseTurbomoleStream(in, path);
    // Claude Generated (Nov 2026): elements the file lacks (the H-Ne .turbomole files of the source directory) come
    // from the built-in set of the same name, if there is one; the file wins for every element it has.
    std::string stem = path.substr(path.find_last_of('/') == std::string::npos ? 0 : path.find_last_of('/') + 1);
    if (stem.size() > 10 && stem.compare(stem.size() - 10, 10, ".turbomole") == 0) stem.resize(stem.size() - 10);
    if (const auto* e = qmbasis::findEmbedded(stem, "turbomole"); e && max_z > 10) {
        std::istringstream bin(qmbasis::embeddedSetText(*e, max_z));
        for (auto& [el, shells] : parseTurbomoleStream(bin, path + " (built-in fill-in)"))
            if (!map.count(el)) map[el] = shells;
    }
    return map;
}

AuxBasisMap parseTurbomoleStream(std::istream& in, const std::string& path)
{
    AuxBasisMap map;
    std::string line, element;
    bool expect_element = false;
    const std::string letters = "spdfghi";
    int lineno = 0;
    while (std::getline(in, line)) {
        ++lineno;
        const auto first = line.find_first_not_of(" \t\r");
        if (first == std::string::npos || line[first] == '#') continue;
        std::string t = line.substr(first);
        if (t[0] == '$') {
            if (t.rfind("$end", 0) == 0) break;
            element.clear();
            expect_element = false;
            continue;
        }
        if (t[0] == '*') {
            // "*" closes the previous element (if any); the next header may follow
            element.clear();
            expect_element = true;
            continue;
        }
        std::istringstream ss(t);
        if (std::isalpha((unsigned char)t[0])) {
            if (!expect_element) throw std::runtime_error(fmt::format("{}:{}: element header without leading '*'", path, lineno));
            ss >> element;
            element = lower(element);
            map[element];  // create
            expect_element = false;
            // swallow the "*" that follows the header
            std::string next;
            while (std::getline(in, next)) {
                ++lineno;
                const auto f2 = next.find_first_not_of(" \t\r");
                if (f2 == std::string::npos || next[f2] == '#') continue;
                if (next[f2] != '*') throw std::runtime_error(fmt::format("{}:{}: '*' expected after element header", path, lineno));
                break;
            }
            continue;
        }
        if (element.empty()) throw std::runtime_error(fmt::format("{}:{}: shell outside an element block", path, lineno));
        expect_element = false;
        int nprim = 0;
        std::string lch;
        if (!(ss >> nprim >> lch) || lch.size() != 1 || letters.find(lch[0]) == std::string::npos || nprim <= 0)
            throw std::runtime_error(fmt::format("{}:{}: shell header 'n l' expected, got '{}'", path, lineno, t));
        AuxShellData sh;
        sh.L = (int)letters.find(lch[0]);
        for (int k = 0; k < nprim; ++k) {
            if (!std::getline(in, line)) throw std::runtime_error(path + ": file ends inside a shell");
            ++lineno;
            for (char& c : line)
                if (c == 'D' || c == 'd') c = 'E';  // Fortran exponents
            std::istringstream ps(line);
            double e = 0, c = 0;
            if (!(ps >> e >> c)) throw std::runtime_error(fmt::format("{}:{}: 'exponent coefficient' expected", path, lineno));
            sh.exps.push_back(e);
            sh.coefs.push_back(c);
        }
        map[element].push_back(sh);
    }
    if (map.empty()) throw std::runtime_error("no basis data in " + path);
    return map;
}

std::string resolveAuxBasisFile(const std::string& name_in, const std::string& mode)
{
    std::string name = name_in;
    const std::string ln = lower(name);
    if (ln.empty() || ln == "auto") name = (mode == "j") ? "def2-universal-JFIT" : "def2-universal-JKFIT";
    else if (ln == "def2/j" || ln == "def2-universal-jfit" || ln == "weigend" || ln == "def2-jfit") name = "def2-universal-JFIT";
    else if (ln == "def2/jk" || ln == "def2-universal-jkfit" || ln == "def2-jkfit") name = "def2-universal-JKFIT";
    else {
        // Claude Generated (Nov 2026): ORCA names of the RI-MP2 fitting sets, def2-<X>/C = def2-<X>-RIFIT (the same
        // numbers for H-Ne, checked by scripts/qm_basis_export_tables.py --compare-orca), def2-mTZVPP/J =
        // def2-mTZVPP-RIJ, and any built-in fitting set name in other letter case.
        static const char* const kOrcaC[][2] = {
            { "def2-svp/c", "def2-SVP-RIFIT" }, { "def2-svpd/c", "def2-SVPD-RIFIT" },
            { "def2-tzvp/c", "def2-TZVP-RIFIT" }, { "def2-tzvpp/c", "def2-TZVPP-RIFIT" },
            { "def2-tzvpd/c", "def2-TZVPD-RIFIT" }, { "def2-tzvppd/c", "def2-TZVPPD-RIFIT" },
            { "def2-qzvpp/c", "def2-QZVPP-RIFIT" }, { "def2-qzvppd/c", "def2-QZVPPD-RIFIT" },
            { "def2-mtzvpp/j", "def2-mTZVPP-RIJ" } };
        for (const auto& a : kOrcaC)
            if (ln == a[0]) name = a[1];
        if (name == name_in && name.find('/') == std::string::npos)
            if (const auto* e = qmbasis::findEmbeddedNoCase(name, "turbomole")) name = e->name;
    }
    // Claude Generated (Nov 2026): the built-in copy (qm_basis_embedded.h) comes LAST, a file always wins;
    // CURCUMA_QM_BASIS_EMBEDDED_ONLY=1 skips the file search (test hook).
    const bool verbose = CurcumaLogger::get_verbosity() >= 2;
    const std::string file = name + ".turbomole";
    std::vector<std::string> cand;
    if (!qmbasis::embeddedOnly()) {
        if (name.find('/') != std::string::npos && fileExists(name)) {
            qmcite::auxBasis(name);
            if (verbose) CurcumaLogger::info("QM: auxiliary basis " + name + ": file " + name);
            return name;
        }
        for (const char* var : { "CURCUMA_QM_BASIS", "CURCUMA_DFT_BASIS", "CURCUMA_DATA" })
            if (const char* env = std::getenv(var); env && env[0] != '\0') cand.push_back(std::string(env) + "/" + file);
#ifdef CURCUMA_SOURCE_DIR
        cand.push_back(std::string(CURCUMA_SOURCE_DIR) + "/src/core/energy_calculators/qm_methods/" + file);
#endif
        cand.push_back(file);
        for (const auto& c : cand)
            if (fileExists(c)) {
                qmcite::auxBasis(name);   // literature of the fitting basis actually loaded
                if (verbose) CurcumaLogger::info("QM: auxiliary basis " + name + ": file " + c);
                return c;
            }
    }
    if (const auto* e = qmbasis::findEmbedded(name, "turbomole")) {
        qmcite::auxBasis(name);
        if (verbose) CurcumaLogger::info("QM: auxiliary basis " + name + ": embedded copy (built into the binary)");
        return qmbasis::embeddedPath(*e, ".turbomole");
    }
    std::string looked;
    for (const auto& c : cand) looked += (looked.empty() ? "" : ", ") + c;
    throw std::runtime_error(fmt::format(
        "auxiliary basis '{}' not found: looked for {} (search path: explicit path, $CURCUMA_QM_BASIS, $CURCUMA_DATA, "
        "the source directory, the current directory){}; built in are {}",
        name_in, looked.empty() ? file : looked,
        qmbasis::embeddedOnly() ? " -- file search disabled by CURCUMA_QM_BASIS_EMBEDDED_ONLY" : "",
        qmbasis::embeddedNames("turbomole")));
}

// =================================================================================
// 2. Shells and the McMurchie-Davidson pair-pair kernel
// =================================================================================

Shell::Shell() = default;
Shell::Shell(const Shell&) = default;
Shell::Shell(Shell&&) noexcept = default;
Shell& Shell::operator=(const Shell&) = default;
Shell& Shell::operator=(Shell&&) noexcept = default;
Shell::~Shell() = default;

std::vector<Shell> orbitalShells(const std::vector<GTO::Orbital>& basis)
{
    // Same grouping rule as qm_integrals.cpp groupShells: consecutive AOs on one centre with
    // the same exponents and L form a shell (at most (L+1)(L+2)/2 components).
    std::vector<Shell> shells;
    for (size_t i = 0; i < basis.size(); ++i) {
        int l, m, k;
        GTO::orbitalTypeToComponents(basis[i].type, l, m, k);
        const int L = l + m + k;
        bool join = false;
        if (!shells.empty()) {
            const Shell& s = shells.back();
            const GTO::Orbital& prev = basis[i - 1];
            join = s.L == L && prev.atom == basis[i].atom && prev.exponents == basis[i].exponents && prev.x == basis[i].x
                && prev.y == basis[i].y && prev.z == basis[i].z && (int)s.lmn.size() < (L + 1) * (L + 2) / 2;
        }
        if (!join) {
            Shell s;
            s.first = (int)i;
            s.L = L;
            s.atom = basis[i].atom;
            s.x = basis[i].x;
            s.y = basis[i].y;
            s.z = basis[i].z;
            s.exps = basis[i].exponents;
            shells.push_back(std::move(s));
        }
        shells.back().lmn.push_back({ l, m, k });
        shells.back().coef.push_back(basis[i].coefficients);
    }
    return shells;
}

namespace {
// lower-case symbol, the key of the Turbomole aux parser (qm_elements.h; Claude Generated, Nov 2026: Z = 1..103)
std::string auxKey(int Z)
{
    std::string s = qmelem::symbol(Z);
    for (char& c : s) c = (char)std::tolower((unsigned char)c);
    return s;
}

// Cartesian components of one shell in PySCF order: x-power descending, then y-power descending.
std::vector<std::array<int, 3>> cartesianComponents(int L)
{
    std::vector<std::array<int, 3>> c;
    for (int a = L; a >= 0; --a)
        for (int b = L - a; b >= 0; --b) c.push_back({ a, b, L - a - b });
    return c;
}

// Primitive normalisation of x^L exp(-alpha r^2) (the radial factor shared by all components).
double radialNorm(double alpha, int L)
{
    double df = 1.0;  // (2L-1)!!
    for (int k = 2 * L - 1; k > 1; k -= 2) df *= k;
    return std::pow(2.0 * alpha / PI, 0.75) * std::pow(4.0 * alpha, 0.5 * L) / std::sqrt(df);
}
}  // namespace

std::vector<Shell> auxiliaryShells(const AuxBasisMap& aux, const std::vector<int>& atomZ, const Matrix& pos)
{
    std::vector<Shell> shells;
    int first = 0;
    for (size_t a = 0; a < atomZ.size(); ++a) {
        const int Z = atomZ[a];
        if (qmelem::symbol(Z) == nullptr) throw std::runtime_error(fmt::format("RI: element Z={} outside 1..103", Z));
        auto it = aux.find(auxKey(Z));
        if (it == aux.end()) throw std::runtime_error(fmt::format("RI: no auxiliary functions for element {}", qmelem::symbol(Z)));
        for (const AuxShellData& d : it->second) {
            Shell s;
            s.x = pos(a, 0);
            s.y = pos(a, 1);
            s.z = pos(a, 2);
            s.L = d.L;
            s.atom = (int)a;
            s.first = first;
            s.exps = d.exps;
            s.lmn = cartesianComponents(d.L);
            std::vector<double> c(d.exps.size());
            for (size_t k = 0; k < d.exps.size(); ++k) c[k] = d.coefs[k] * radialNorm(d.exps[k], d.L);
            s.coef.assign(s.lmn.size(), c);
            first += (int)s.lmn.size();
            shells.push_back(std::move(s));
        }
    }
    return shells;
}

namespace {

// Hermite expansion coefficients E^{ij}_t along one axis (Helgaker 9.5.5/9.5.6), flat
// [t][i][j] with i <= iA, j <= iB, t <= iA+iB; E^{00}_0 = K (Gaussian product prefactor).
std::vector<double> hermite(int iA, int iB, double PA, double PB, double p, double K)
{
    const int tmax = iA + iB, si = iB + 1, st = (iA + 1) * (iB + 1);
    std::vector<double> E((size_t)(tmax + 1) * st, 0.0);
    auto at = [&](int t, int i, int j) -> double {
        if (t < 0 || t > tmax || i < 0 || j < 0) return 0.0;
        return E[(size_t)t * st + i * si + j];
    };
    const double g2 = 0.5 / p;
    E[0] = K;
    for (int i = 1; i <= iA; ++i)
        for (int t = 0; t <= tmax; ++t)
            E[(size_t)t * st + i * si] = g2 * at(t - 1, i - 1, 0) + PA * at(t, i - 1, 0) + (t + 1) * at(t + 1, i - 1, 0);
    for (int j = 1; j <= iB; ++j)
        for (int i = 0; i <= iA; ++i)
            for (int t = 0; t <= tmax; ++t)
                E[(size_t)t * st + i * si + j] = g2 * at(t - 1, i, j - 1) + PB * at(t, i, j - 1) + (t + 1) * at(t + 1, i, j - 1);
    return E;
}

// R^0_{tuv} on the simplex t+u+v <= L (Helgaker 9.9.13 with the two-electron rho):
// R^n_000 = (-2 rho)^n F_n(T); R^n_{t+1,u,v} = t R^{n+1}_{t-1,u,v} + W_x R^{n+1}_{t,u,v}, W = P - Q.
// Layout R0[(t*(L+1) + u)*(L+1) + v]. Same recursion as qm_integrals.cpp buildR0Simplex.
void coulombR0(int L, double Wx, double Wy, double Wz, double rho, const std::vector<double>& F, std::vector<double>& R0,
               std::vector<double>& lvl)
{
    const int s = L + 1;
    const size_t sz = (size_t)s * s * s;
    R0.resize(sz);
    lvl.resize(sz);
    auto at = [s](int t, int u, int v) { return ((size_t)t * s + u) * s + v; };
    double bpow[32];
    bpow[0] = 1.0;
    for (int n = 1; n <= L; ++n) bpow[n] = bpow[n - 1] * (-2.0 * rho);
    std::vector<double>* cur = &R0;
    std::vector<double>* nxt = &lvl;
    (*cur)[0] = bpow[L] * F[L];
    for (int n = L - 1; n >= 0; --n) {
        std::vector<double>& c = *cur;
        std::vector<double>& x = *nxt;
        x[0] = bpow[n] * F[n];
        const int top = L - n;
        for (int t = 0; t <= top; ++t)
            for (int u = 0; u <= top - t; ++u)
                for (int v = 0; v <= top - t - u; ++v) {
                    if (t + u + v == 0) continue;
                    double r;
                    if (v > 0) r = (v >= 2 ? (v - 1) * c[at(t, u, v - 2)] : 0.0) + Wz * c[at(t, u, v - 1)];
                    else if (u > 0) r = (u >= 2 ? (u - 1) * c[at(t, u - 2, v)] : 0.0) + Wy * c[at(t, u - 1, v)];
                    else r = (t >= 2 ? (t - 1) * c[at(t - 2, u, v)] : 0.0) + Wx * c[at(t - 1, u, v)];
                    x[at(t, u, v)] = r;
                }
        std::swap(cur, nxt);
    }
    if (cur != &R0) R0.swap(*cur);
}

struct PrimPair {
    int ia = 0, ib = 0;
    double p = 0, Px = 0, Py = 0, Pz = 0;
    std::vector<double> Ex, Ey, Ez;  ///< flat Hermite tables, K folded into Ex
    // Special members out of line: the implicit inline ones trip -Winline (RI gradient, Oct 2026).
    PrimPair();
    PrimPair(PrimPair&&) noexcept;
    ~PrimPair();
};
PrimPair::PrimPair() = default;
PrimPair::PrimPair(PrimPair&&) noexcept = default;
PrimPair::~PrimPair() = default;

/// A shell pair (A, B). An auxiliary function is the pair (C, unit s function on C).
struct Pair {
    const Shell* A = nullptr;
    const Shell* B = nullptr;
    std::vector<PrimPair> prims;
    double schwarz = 0.0;  ///< sqrt(max_comp |(ab|ab)|)
    double omega = 0.0;    ///< > 0: the operator is erf(omega r)/r (RIOptions::omega; pairBlock reads it from the bra)
};

Pair makePair(const Shell& A, const Shell& B)
{
    Pair pr;
    pr.A = &A;
    pr.B = &B;
    for (size_t ia = 0; ia < A.exps.size(); ++ia)
        for (size_t ib = 0; ib < B.exps.size(); ++ib) {
            const double a = A.exps[ia], b = B.exps[ib];
            PrimPair pp;
            pp.ia = (int)ia;
            pp.ib = (int)ib;
            pp.p = a + b;
            pp.Px = (a * A.x + b * B.x) / pp.p;
            pp.Py = (a * A.y + b * B.y) / pp.p;
            pp.Pz = (a * A.z + b * B.z) / pp.p;
            const double ab2 = (A.x - B.x) * (A.x - B.x) + (A.y - B.y) * (A.y - B.y) + (A.z - B.z) * (A.z - B.z);
            const double K = std::exp(-a * b / pp.p * ab2);
            if (K == 0.0) continue;
            pp.Ex = hermite(A.L, B.L, pp.Px - A.x, pp.Px - B.x, pp.p, K);
            pp.Ey = hermite(A.L, B.L, pp.Py - A.y, pp.Py - B.y, pp.p, 1.0);
            pp.Ez = hermite(A.L, B.L, pp.Pz - A.z, pp.Pz - B.z, pp.p, 1.0);
            pr.prims.push_back(std::move(pp));
        }
    return pr;
}

Shell unitShell(const Shell& C)
{
    Shell u;
    u.x = C.x;
    u.y = C.y;
    u.z = C.z;
    u.L = 0;
    u.atom = C.atom;
    u.exps = { 0.0 };
    u.lmn = { { 0, 0, 0 } };
    u.coef = { { 1.0 } };
    return u;
}

/// Contracted (ab|cd) for every component quartet of the two pairs, out[(ca*nB + cb)*nCD + cc*nD + cd]:
///   (ab|cd) = sum_prim c_a c_b c_c c_d 2 pi^(5/2) / (p q sqrt(p+q))
///             sum_{tuv} E^ab_t E^ab_u E^ab_v sum_{tau nu phi} (-1)^(tau+nu+phi) E^cd_tau E^cd_nu E^cd_phi R_{t+tau,u+nu,v+phi}
/// (Helgaker 9.9.33). The ket sum is formed once per ket component pair into G_cd(t,u,v) and
/// accumulated over the ket primitives before the bra contraction.
void pairBlock(const Pair& bra, const Pair& ket, std::vector<double>& out)
{
    const Shell& A = *bra.A;
    const Shell& B = *bra.B;
    const Shell& C = *ket.A;
    const Shell& D = *ket.B;
    const int nA = (int)A.lmn.size(), nB = (int)B.lmn.size(), nC = (int)C.lmn.size(), nD = (int)D.lmn.size();
    const int nCD = nC * nD;
    out.assign((size_t)nA * nB * nCD, 0.0);
    const int LAB = A.L + B.L, LCD = C.L + D.L, Ltot = LAB + LCD;
    const int sAB_t = (A.L + 1) * (B.L + 1), sAB_i = B.L + 1;
    const int sCD_t = (C.L + 1) * (D.L + 1), sCD_i = D.L + 1;
    const int s = Ltot + 1;
    auto at = [s](int t, int u, int v) { return ((size_t)t * s + u) * s + v; };
    const int g = LAB + 1;
    const size_t gsz = (size_t)g * g * g;
    thread_local std::vector<double> F, R, lvl, G;
    G.resize((size_t)nCD * gsz);

    for (const PrimPair& pb : bra.prims) {
        std::fill(G.begin(), G.end(), 0.0);
        for (const PrimPair& pk : ket.prims) {
            const double p = pb.p, q = pk.p;
            double rho = p * q / (p + q);
            double att = 1.0;  // erf(omega r)/r: rho -> rho w^2/(w^2 + rho), prefactor times sqrt(w^2/(w^2 + rho)) (docs/GQC_RXN_3C.md)
            if (bra.omega > 0.0) {
                const double o2 = bra.omega * bra.omega, f = o2 / (o2 + rho);
                rho *= f;
                att = std::sqrt(f);
            }
            const double Wx = pb.Px - pk.Px, Wy = pb.Py - pk.Py, Wz = pb.Pz - pk.Pz;
            qmint::boysFunction(Ltot, rho * (Wx * Wx + Wy * Wy + Wz * Wz), F);
            coulombR0(Ltot, Wx, Wy, Wz, rho, F, R, lvl);
            const double pref = 2.0 * std::pow(PI, 2.5) / (p * q * std::sqrt(p + q)) * att;
            for (int cc = 0; cc < nC; ++cc) {
                const auto& lc = C.lmn[cc];
                const double wc = pref * C.coef[cc][pk.ia];
                for (int cd = 0; cd < nD; ++cd) {
                    const double w = wc * D.coef[cd][pk.ib];
                    if (w == 0.0) continue;
                    const auto& ld = D.lmn[cd];
                    const int tx = lc[0] + ld[0], ty = lc[1] + ld[1], tz = lc[2] + ld[2];
                    double ex[16], ey[16], ez[16];
                    for (int k = 0; k <= tx; ++k) ex[k] = ((k & 1) ? -1.0 : 1.0) * pk.Ex[k * sCD_t + lc[0] * sCD_i + ld[0]];
                    for (int k = 0; k <= ty; ++k) ey[k] = ((k & 1) ? -1.0 : 1.0) * pk.Ey[k * sCD_t + lc[1] * sCD_i + ld[1]];
                    for (int k = 0; k <= tz; ++k) ez[k] = ((k & 1) ? -1.0 : 1.0) * pk.Ez[k * sCD_t + lc[2] * sCD_i + ld[2]];
                    double* Gcd = &G[(size_t)(cc * nD + cd) * gsz];
                    for (int t = 0; t <= LAB; ++t)
                        for (int u = 0; u <= LAB - t; ++u)
                            for (int v = 0; v <= LAB - t - u; ++v) {
                                double acc = 0.0;
                                for (int k1 = 0; k1 <= tx; ++k1) {
                                    if (ex[k1] == 0.0) continue;
                                    double a2 = 0.0;
                                    for (int k2 = 0; k2 <= ty; ++k2) {
                                        if (ey[k2] == 0.0) continue;
                                        const double* Rr = &R[at(t + k1, u + k2, v)];
                                        double a3 = 0.0;
                                        for (int k3 = 0; k3 <= tz; ++k3) a3 += ez[k3] * Rr[k3];
                                        a2 += ey[k2] * a3;
                                    }
                                    acc += ex[k1] * a2;
                                }
                                Gcd[((size_t)t * g + u) * g + v] += w * acc;
                            }
                }
            }
        }
        for (int ca = 0; ca < nA; ++ca) {
            const auto& la = A.lmn[ca];
            const double c_a = A.coef[ca][pb.ia];
            for (int cb = 0; cb < nB; ++cb) {
                const double c_ab = c_a * B.coef[cb][pb.ib];
                if (c_ab == 0.0) continue;
                const auto& lb = B.lmn[cb];
                const int tx = la[0] + lb[0], ty = la[1] + lb[1], tz = la[2] + lb[2];
                double ex[16], ey[16], ez[16];
                for (int k = 0; k <= tx; ++k) ex[k] = pb.Ex[k * sAB_t + la[0] * sAB_i + lb[0]];
                for (int k = 0; k <= ty; ++k) ey[k] = pb.Ey[k * sAB_t + la[1] * sAB_i + lb[1]];
                for (int k = 0; k <= tz; ++k) ez[k] = pb.Ez[k * sAB_t + la[2] * sAB_i + lb[2]];
                double* o = &out[(size_t)(ca * nB + cb) * nCD];
                for (int k = 0; k < nCD; ++k) {
                    const double* Gk = &G[(size_t)k * gsz];
                    double val = 0.0;
                    for (int t = 0; t <= tx; ++t) {
                        if (ex[t] == 0.0) continue;
                        for (int u = 0; u <= ty; ++u) {
                            const double etu = ex[t] * ey[u];
                            if (etu == 0.0) continue;
                            const double* row = Gk + ((size_t)t * g + u) * g;
                            double sv = 0.0;
                            for (int v = 0; v <= tz; ++v) sv += ez[v] * row[v];
                            val += etu * sv;
                        }
                    }
                    o[k] += c_ab * val;
                }
            }
        }
    }
}

double schwarzOf(const Pair& pr)
{
    std::vector<double> buf;
    pairBlock(pr, pr, buf);
    const int nA = (int)pr.A->lmn.size(), nB = (int)pr.B->lmn.size(), nAB = nA * nB;
    double mx = 0.0;
    for (int k = 0; k < nAB; ++k) mx = std::max(mx, std::abs(buf[(size_t)k * nAB + k]));
    return std::sqrt(mx);
}

/// Contract axis k (dims d[0..2]) of a 3-index block with T (d[k] x m), in place.
void transformAxis3(std::vector<double>& blk, std::vector<double>& tmp, int d[3], int k, const Eigen::MatrixXd& T)
{
    size_t outer = 1, inner = 1;
    for (int m = 0; m < k; ++m) outer *= d[m];
    for (int m = k + 1; m < 3; ++m) inner *= d[m];
    const int nin = d[k], nout = (int)T.cols();
    tmp.assign(outer * nout * inner, 0.0);
    for (size_t o = 0; o < outer; ++o)
        for (int a = 0; a < nin; ++a)
            for (int j = 0; j < nout; ++j) {
                const double t = T(a, j);
                if (t == 0.0) continue;
                const double* x = &blk[(o * nin + a) * inner];
                double* y = &tmp[(o * nout + j) * inner];
                for (size_t r = 0; r < inner; ++r) y[r] += t * x[r];
            }
    blk.swap(tmp);
    d[k] = nout;
}

// ---------------------------------------------------------------------------------------------------------------
// 3-centre kernel with tables (Claude Generated, Nov 22 2026; -qm.ri_3c_kernel tables, docs/QM_RI_SETUP_2026-11.md
// section 7). The same McMurchie-Davidson formula as pairBlock for a ket that is one auxiliary shell,
//   (ab|P) = sum_prim 2 pi^(5/2) / (p q sqrt(p+q))  sum_{tuv} E^ab_{tuv}  sum_{k} (-1)^|k| E^P_k R_{tuv + k},
// with everything that does not depend on the partner taken out of the block loop:
//   * bra (Bra3c, once per orbital shell pair, reused for every auxiliary shell): the product of the contraction
//     coefficients and the three Hermite factors per component pair, on the simplex t+u+v <= LA+LB, already
//     transformed to the output (spherical) orbital functions. pairBlock gathered these factors again for every block.
//   * ket (Aux3c, once per auxiliary shell): the Hermite coefficients of each OUTPUT (spherical) auxiliary function as a
//     list of non-zero terms. A real solid harmonic times a Gaussian has only terms of order L, the lower orders cancel
//     in the transformation (2zz-xx-yy has no s part), so the list is short; pairBlock built all (L+1)(L+2)/2 cartesian
//     components and transformed the block afterwards.
// A block is then one gather G_m(tuv) per auxiliary function and term, and one axpy over the orbital pairs per (auxiliary
// function, Hermite index).
// No threshold is involved: only terms that are exactly zero are left out. The summation order differs from pairBlock,
// so the integrals agree to rounding (relative 1e-15), not bit for bit.
struct Bra3c {
    int LAB = 0, ntuv = 0, nab = 0;
    std::vector<int> t, u, v;     ///< the simplex t+u+v <= LAB
    std::vector<double> E;        ///< [primitive pair][tuv][ab (output functions)]
    std::vector<double> cart, tmp;  // scratch
    Bra3c();
    ~Bra3c();
};
Bra3c::Bra3c() = default;
Bra3c::~Bra3c() = default;

struct Aux3c {
    struct Prim {
        std::vector<int> start;       ///< nm + 1 offsets into the term lists
        std::vector<int> k1, k2, k3;  ///< Hermite order of the term
        std::vector<double> coef;     ///< contraction x transformation x (-1)^|k| x E^P_k
        Prim();
        Prim(Prim&&) noexcept;
        ~Prim();
    };
    int nm = 0;  ///< output functions of the shell
    std::vector<Prim> prims;  ///< in the order of the ket pair's primitives
    Aux3c();
    Aux3c(Aux3c&&) noexcept;
    ~Aux3c();
};
Aux3c::Prim::Prim() = default;
Aux3c::Prim::Prim(Prim&&) noexcept = default;
Aux3c::Prim::~Prim() = default;
Aux3c::Aux3c() = default;
Aux3c::Aux3c(Aux3c&&) noexcept = default;
Aux3c::~Aux3c() = default;

/// Ket tables of one auxiliary shell (ket = makePair(shell, unit s shell)); T: cartesian -> output functions, empty = identity.
Aux3c makeAux3c(const Pair& ket, const Eigen::MatrixXd& T)
{
    const Shell& C = *ket.A;
    const Shell& D = *ket.B;
    const int nC = (int)C.lmn.size(), s1 = C.L + 1, sCD_t = (C.L + 1) * (D.L + 1), sCD_i = D.L + 1;
    Aux3c ax;
    ax.nm = T.size() ? (int)T.cols() : nC;
    std::vector<double> dense((size_t)ax.nm * s1 * s1 * s1);
    for (const PrimPair& pk : ket.prims) {
        std::fill(dense.begin(), dense.end(), 0.0);
        for (int cc = 0; cc < nC; ++cc) {
            const auto& lc = C.lmn[cc];
            const double wc = C.coef[cc][pk.ia] * D.coef[0][pk.ib];
            for (int a1 = 0; a1 <= lc[0]; ++a1)
                for (int a2 = 0; a2 <= lc[1]; ++a2)
                    for (int a3 = 0; a3 <= lc[2]; ++a3) {
                        const double e = (((a1 + a2 + a3) & 1) ? -1.0 : 1.0) * pk.Ex[a1 * sCD_t + lc[0] * sCD_i] * pk.Ey[a2 * sCD_t + lc[1] * sCD_i] *
                                         pk.Ez[a3 * sCD_t + lc[2] * sCD_i];
                        const size_t at = ((size_t)a1 * s1 + a2) * s1 + a3;
                        if (T.size()) {
                            for (int m = 0; m < ax.nm; ++m) dense[(size_t)m * s1 * s1 * s1 + at] += T(cc, m) * (wc * e);
                        } else
                            dense[(size_t)cc * s1 * s1 * s1 + at] += wc * e;
                    }
        }
        Aux3c::Prim pr;
        pr.start.push_back(0);
        for (int m = 0; m < ax.nm; ++m) {
            for (int a1 = 0; a1 < s1; ++a1)
                for (int a2 = 0; a2 < s1; ++a2)
                    for (int a3 = 0; a3 < s1; ++a3) {
                        const double c = dense[(size_t)m * s1 * s1 * s1 + ((size_t)a1 * s1 + a2) * s1 + a3];
                        if (c == 0.0) continue;
                        pr.k1.push_back(a1);
                        pr.k2.push_back(a2);
                        pr.k3.push_back(a3);
                        pr.coef.push_back(c);
                    }
            pr.start.push_back((int)pr.coef.size());
        }
        ax.prims.push_back(std::move(pr));
    }
    return ax;
}

/// Bra tables of one orbital shell pair; TA, TB: cartesian -> output functions of the two shells, empty = identity.
void makeBra3c(const Pair& bra, const Eigen::MatrixXd& TA, const Eigen::MatrixXd& TB, Bra3c& bt)
{
    const Shell& A = *bra.A;
    const Shell& B = *bra.B;
    const int nA = (int)A.lmn.size(), nB = (int)B.lmn.size();
    const int sAB_t = (A.L + 1) * (B.L + 1), sAB_i = B.L + 1;
    bt.LAB = A.L + B.L;
    bt.t.clear();
    bt.u.clear();
    bt.v.clear();
    for (int t = 0; t <= bt.LAB; ++t)
        for (int u = 0; u <= bt.LAB - t; ++u)
            for (int v = 0; v <= bt.LAB - t - u; ++v) {
                bt.t.push_back(t);
                bt.u.push_back(u);
                bt.v.push_back(v);
            }
    bt.ntuv = (int)bt.t.size();
    const int dA = TA.size() ? (int)TA.cols() : nA, dB = TB.size() ? (int)TB.cols() : nB;
    bt.nab = dA * dB;
    bt.E.resize(bra.prims.size() * (size_t)bt.nab * bt.ntuv);
    size_t ip = 0;
    for (const PrimPair& pb : bra.prims) {
        bt.cart.assign((size_t)nA * nB * bt.ntuv, 0.0);
        for (int ca = 0; ca < nA; ++ca) {
            const auto& la = A.lmn[ca];
            for (int cb = 0; cb < nB; ++cb) {
                const auto& lb = B.lmn[cb];
                const double c_ab = A.coef[ca][pb.ia] * B.coef[cb][pb.ib];
                if (c_ab == 0.0) continue;
                const int tx = la[0] + lb[0], ty = la[1] + lb[1], tz = la[2] + lb[2];
                double* o = &bt.cart[((size_t)ca * nB + cb) * bt.ntuv];
                for (int i = 0; i < bt.ntuv; ++i) {
                    const int t = bt.t[i], u = bt.u[i], v = bt.v[i];
                    if (t > tx || u > ty || v > tz) continue;
                    o[i] = c_ab * (pb.Ex[t * sAB_t + la[0] * sAB_i + lb[0]] * pb.Ey[u * sAB_t + la[1] * sAB_i + lb[1]] *
                                   pb.Ez[v * sAB_t + la[2] * sAB_i + lb[2]]);
                }
            }
        }
        int dm[3] = { nA, nB, bt.ntuv };
        if (TA.size()) transformAxis3(bt.cart, bt.tmp, dm, 0, TA);
        if (TB.size()) transformAxis3(bt.cart, bt.tmp, dm, 1, TB);
        double* Ep = &bt.E[ip * (size_t)bt.nab * bt.ntuv];  // stored [tuv][ab]: the contraction is an axpy over ab
        for (int ab = 0; ab < bt.nab; ++ab)
            for (int i = 0; i < bt.ntuv; ++i) Ep[(size_t)i * bt.nab + ab] = bt.cart[(size_t)ab * bt.ntuv + i];
        ++ip;
    }
}

/// (ab|P) for the output functions of the orbital pair and of the auxiliary shell: out[m * nab + ab] (auxiliary function
/// first; pairBlock after its three transformAxis3 calls has out[ab * nm + m]).
void block3c(const Bra3c& bt, const Pair& bra, const Pair& ket, const Aux3c& ax, std::vector<double>& out)
{
    const int s = bt.LAB + ket.A->L + ket.B->L + 1, Ltot = s - 1, ntuv = bt.ntuv, nm = ax.nm, nab = bt.nab;
    thread_local std::vector<double> F, R, lvl, G;
    thread_local std::vector<int> roff;
    roff.resize((size_t)ntuv);
    for (int i = 0; i < ntuv; ++i) roff[(size_t)i] = (bt.t[(size_t)i] * s + bt.u[(size_t)i]) * s + bt.v[(size_t)i];
    out.assign((size_t)nab * nm, 0.0);
    G.resize((size_t)nm * ntuv);
    const int* ro = roff.data();
    size_t ip = 0;
    for (const PrimPair& pb : bra.prims) {
        std::fill(G.begin(), G.end(), 0.0);
        size_t ik = 0;
        for (const PrimPair& pk : ket.prims) {
            const double p = pb.p, q = pk.p;
            double rho = p * q / (p + q);
            double att = 1.0;  // erf(omega r)/r as in pairBlock (Dec 31, 2026, Claude Generated): rho -> rho w^2/(w^2 + rho), prefactor times sqrt(w^2/(w^2 + rho))
            if (bra.omega > 0.0) {
                const double o2 = bra.omega * bra.omega, f = o2 / (o2 + rho);
                rho *= f;
                att = std::sqrt(f);
            }
            const double Wx = pb.Px - pk.Px, Wy = pb.Py - pk.Py, Wz = pb.Pz - pk.Pz;
            qmint::boysFunction(Ltot, rho * (Wx * Wx + Wy * Wy + Wz * Wz), F);
            coulombR0(Ltot, Wx, Wy, Wz, rho, F, R, lvl);
            const double pref = 2.0 * std::pow(PI, 2.5) / (p * q * std::sqrt(p + q)) * att;
            const Aux3c::Prim& ap = ax.prims[ik++];
            for (int m = 0; m < nm; ++m) {
                double* g = &G[(size_t)m * ntuv];
                for (int j = ap.start[(size_t)m]; j < ap.start[(size_t)m + 1]; ++j) {
                    const double c = pref * ap.coef[(size_t)j];
                    const double* Rj = R.data() + ((size_t)ap.k1[(size_t)j] * s + ap.k2[(size_t)j]) * s + ap.k3[(size_t)j];
                    for (int i = 0; i < ntuv; ++i) g[i] += c * Rj[ro[i]];
                }
            }
        }
        const double* E = &bt.E[ip * (size_t)nab * ntuv];
        ++ip;
        for (int m = 0; m < nm; ++m) {
            const double* g = &G[(size_t)m * ntuv];
            double* o = &out[(size_t)m * nab];
            for (int i = 0; i < ntuv; ++i) {
                const double gi = g[i];
                const double* e = E + (size_t)i * nab;
                for (int ab = 0; ab < nab; ++ab) o[ab] += gi * e[ab];
            }
        }
    }
}

// Dense kernels on the row-major tensor (N rows of length ncol = n^2). Each thread owns a range of
// columns for all rows and runs ONE level-3 call on it (Eigen; with -DUSE_BLAS Eigen hands it to the
// linked BLAS, which is single-threaded MKL in the release build, so the threading is ours). The
// column-major view of a column chunk is X = T(:, c0:c0+w)^T (w x N, leading dimension ncol), so a left
// operation on T is a right operation on X. Up to Oct 2026 these were scalar loops (factor/B was ~half
// of the GPU RI-JK wall time); the blocked form changes only the summation order (last bits).
// Claude Generated (Oct 2026).
constexpr Eigen::Index kRowChunk = 256;
using StridedMap = Eigen::Map<Eigen::MatrixXd, 0, Eigen::OuterStride<>>;

/// User + system CPU seconds of the process (all threads), for the CURCUMA_QM_RI_PROFILE lines. Claude Generated (Nov 22 2026).
double cpuSeconds()
{
#ifndef _WIN32
    struct rusage ru;
    if (getrusage(RUSAGE_SELF, &ru) != 0) return 0.0;
    return (double)ru.ru_utime.tv_sec + 1.0e-6 * (double)ru.ru_utime.tv_usec + (double)ru.ru_stime.tv_sec + 1.0e-6 * (double)ru.ru_stime.tv_usec;
#else
    return 0.0;
#endif
}

/// Cholesky factorisation of the RI metric on one extra thread (Claude Generated, Nov 22 2026; docs/QM_RI_SETUP_2026-11.md
/// section 7). The metric (P|Q) and the 3-index integrals (P|mn) are independent, so L can be formed while the OpenMP
/// team computes the integrals. start() runs the same Eigen::LLT call the setup ran afterwards before (same input, same
/// thread-count setting, so the same bits of L); join() waits and rethrows. The destructor joins, so an early return or
/// an exception in the setup cannot leave the thread behind. The referenced matrix must outlive the object.
struct BackgroundLLT {
    std::unique_ptr<Eigen::LLT<Eigen::MatrixXd>> llt;
    double ms = 0.0;  ///< wall time of the factorisation itself
    std::thread worker;
    std::exception_ptr error;

    BackgroundLLT() = default;
    BackgroundLLT(const BackgroundLLT&) = delete;
    BackgroundLLT& operator=(const BackgroundLLT&) = delete;
    bool concurrent = false;  ///< false: factorised in start() on the calling thread (one thread requested)
    void start(const Eigen::MatrixXd& metric, int threads)
    {
        auto work = [this, &metric] {
            const auto tc = std::chrono::steady_clock::now();
            llt = std::make_unique<Eigen::LLT<Eigen::MatrixXd>>(metric);
            ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tc).count();
        };
        if (threads <= 1) {  // -threads 1 stays on one core
            work();
            return;
        }
        concurrent = true;
        worker = std::thread([this, work, threads] {
            try {
#ifdef _OPENMP
                omp_set_num_threads(threads);  // a new thread starts with the default; mirror the caller's setting
#endif
                work();
            } catch (...) {
                error = std::current_exception();
            }
        });
    }
    void join()
    {
        if (worker.joinable()) worker.join();
        if (error) {
            std::exception_ptr e = error;
            error = nullptr;
            std::rethrow_exception(e);
        }
    }
    ~BackgroundLLT()
    {
        if (worker.joinable()) worker.join();
    }
};

/// Which columns of T the setup solve touches (Claude Generated, Nov 2026; -qm.ri_fit_solve, docs/QM_RI_SETUP_2026-11.md).
/// A column of the raw 3-index tensor whose orbital shell pair fails the Schwarz screen for every auxiliary shell is
/// exactly zero, and L^-1 0 = 0, so its solve is wasted work.
enum class FitSolve {
    All,     ///< every 256-column chunk (the code up to Nov 2026)
    Skip,    ///< the same chunks on the same grid, a chunk is left out when all its columns are zero: every solved
             ///< chunk is the same dtrsm call on the same data, so the tensor keeps its bits
    Compact  ///< chunks of 256 consecutive NON-ZERO columns (gathered, solved, scattered): the least work, but a
             ///< column shares its dtrsm with other neighbours, so the last bits can differ from All/Skip
};

/// In place T := L^-1 T (L lower triangular N x N)  <=>  X := X L^-T per column chunk (dtrsm).
/// colnz (optional, ncol flags): colnz[c] == 0 marks a column of T that is exactly zero; `mode` says what is done
/// with them (FitSolve). Returns the number of columns that went through a dtrsm.
Eigen::Index lowerSolveRows(const Eigen::MatrixXd& L, Matrix& T, int threads, const unsigned char* colnz = nullptr,
                            FitSolve mode = FitSolve::All)
{
    const Eigen::Index N = T.rows(), ncol = T.cols(), nchunks = (ncol + kRowChunk - 1) / kRowChunk;
    double* base = T.data();
    if (colnz == nullptr) mode = FitSolve::All;
    if (mode == FitSolve::Compact) {
        std::vector<Eigen::Index> idx;
        for (Eigen::Index c = 0; c < ncol; ++c)
            if (colnz[c]) idx.push_back(c);
        const Eigen::Index nnz = (Eigen::Index)idx.size(), nch = (nnz + kRowChunk - 1) / kRowChunk;
#pragma omp parallel num_threads(std::max(1, threads))
        {
            Eigen::MatrixXd G;  // gathered chunk, w x N column-major (thread-private)
#pragma omp for schedule(dynamic)
            for (Eigen::Index b = 0; b < nch; ++b) {
                const Eigen::Index i0 = b * kRowChunk, w = std::min(kRowChunk, nnz - i0);
                if (idx[i0 + w - 1] - idx[i0] == w - 1) {  // a contiguous run: in place, as All does
                    StridedMap X(base + idx[i0], w, N, Eigen::OuterStride<>(ncol));
                    L.transpose().triangularView<Eigen::Upper>().solveInPlace<Eigen::OnTheRight>(X);
                    continue;
                }
                G.resize(w, N);
                for (Eigen::Index P = 0; P < N; ++P) {
                    const double* row = base + P * ncol;
                    double* g = G.data() + P * w;
                    for (Eigen::Index i = 0; i < w; ++i) g[i] = row[idx[i0 + i]];
                }
                L.transpose().triangularView<Eigen::Upper>().solveInPlace<Eigen::OnTheRight>(G);
                for (Eigen::Index P = 0; P < N; ++P) {
                    double* row = base + P * ncol;
                    const double* g = G.data() + P * w;
                    for (Eigen::Index i = 0; i < w; ++i) row[idx[i0 + i]] = g[i];
                }
            }
        }
        return nnz;
    }
    Eigen::Index solved = 0;
#pragma omp parallel for schedule(dynamic) num_threads(std::max(1, threads)) reduction(+ : solved)
    for (Eigen::Index b = 0; b < nchunks; ++b) {
        const Eigen::Index c0 = b * kRowChunk, w = std::min(kRowChunk, ncol - c0);
        if (mode == FitSolve::Skip) {
            bool any = false;
            for (Eigen::Index c = c0; c < c0 + w && !any; ++c) any = colnz[c] != 0;
            if (!any) continue;
        }
        StridedMap X(base + c0, w, N, Eigen::OuterStride<>(ncol));
        L.transpose().triangularView<Eigen::Upper>().solveInPlace<Eigen::OnTheRight>(X);
        solved += w;
    }
    return solved;
}

/// out := F T (F: r x N, T: N x ncol row-major)  <=>  Out_chunk = X F^T (dgemm).
void leftMultiplyRows(const Eigen::MatrixXd& F, const Matrix& T, Matrix& out, int threads)
{
    const Eigen::Index N = T.rows(), r = F.rows(), ncol = T.cols(), nchunks = (ncol + kRowChunk - 1) / kRowChunk;
    out.resize(r, ncol);
    const Eigen::MatrixXd Ft = F.transpose();
#pragma omp parallel for schedule(dynamic) num_threads(std::max(1, threads))
    for (Eigen::Index b = 0; b < nchunks; ++b) {
        const Eigen::Index c0 = b * kRowChunk, w = std::min(kRowChunk, ncol - c0);
        Eigen::Map<const Eigen::MatrixXd, 0, Eigen::OuterStride<>> X(T.data() + c0, w, N, Eigen::OuterStride<>(ncol));
        StridedMap O(out.data() + c0, w, r, Eigen::OuterStride<>(ncol));
        O.noalias() = X * Ft;
    }
}

/// Where each shell lands in the output basis: first index, width, transform (identity -> empty).
struct OutMap {
    int n = 0;
    std::vector<int> first, width;
    std::vector<Eigen::MatrixXd> T;  ///< empty = identity
    OutMap();
    OutMap(const OutMap&);
    OutMap& operator=(const OutMap&);
    ~OutMap();  // out of line: the implicit inline one trips -Winline
};
OutMap::OutMap() = default;
OutMap::OutMap(const OutMap&) = default;
OutMap& OutMap::operator=(const OutMap&) = default;
OutMap::~OutMap() = default;

OutMap orbitalOutMap(const std::vector<Shell>& sh, int ncart, const Matrix* Q)
{
    OutMap o;
    const bool sph = Q != nullptr && Q->size() != 0;
    o.n = sph ? (int)Q->cols() : ncart;
    for (const Shell& s : sh) {
        const int nc = (int)s.lmn.size();
        if (!sph) {
            o.first.push_back(s.first);
            o.width.push_back(nc);
            o.T.emplace_back();
            continue;
        }
        int lo = o.n, hi = -1;
        for (int j = 0; j < o.n; ++j)
            for (int a = 0; a < nc; ++a)
                if ((*Q)(s.first + a, j) != 0.0) {
                    lo = std::min(lo, j);
                    hi = std::max(hi, j);
                }
        Eigen::MatrixXd T = Eigen::MatrixXd::Zero(nc, hi - lo + 1);
        for (int a = 0; a < nc; ++a)
            for (int j = 0; j < T.cols(); ++j) T(a, j) = (*Q)(s.first + a, lo + j);
        o.first.push_back(lo);
        o.width.push_back((int)T.cols());
        if (T.rows() == T.cols() && T.isIdentity(0.0)) T.resize(0, 0);
        o.T.push_back(T);
    }
    return o;
}

OutMap auxOutMap(const std::vector<Shell>& sh, bool spherical)
{
    OutMap o;
    for (const Shell& s : sh) {
        o.first.push_back(o.n);
        if (spherical && s.L >= 2) {
            o.T.push_back(harmonicTransform(s.L));
            o.width.push_back(2 * s.L + 1);
        } else {
            o.T.emplace_back();
            o.width.push_back((int)s.lmn.size());
        }
        o.n += o.width.back();
    }
    return o;
}

}  // namespace

// =================================================================================
// 3. Harmonic transform
// =================================================================================

// The pure functions of degree L are r^L Y_lm exp(-alpha r^2) = h(x,y,z) exp(-alpha r^2) with h a
// homogeneous HARMONIC polynomial (Laplacian h = 0). With all cartesian components sharing one
// radial factor, a coefficient vector over the components is a coefficient vector of h, so the
// pure subspace is the null space of the Laplacian map from degree L to degree L-2 monomials:
//   Lap(x^a y^b z^c) = a(a-1) x^(a-2) y^b z^c + b(b-1) x^a y^(b-2) z^c + c(c-1) x^a y^b z^(c-2).
// Dimension (L+1)(L+2)/2 - L(L-1)/2 = 2L+1. The null-space basis from the SVD is orthonormal.
Eigen::MatrixXd harmonicTransform(int L)
{
    const auto comps = cartesianComponents(L);
    const int nc = (int)comps.size();
    if (L <= 1) return Eigen::MatrixXd::Identity(nc, nc);
    const auto low = cartesianComponents(L - 2);
    auto index = [&](int a, int b, int c) {
        for (size_t k = 0; k < low.size(); ++k)
            if (low[k][0] == a && low[k][1] == b && low[k][2] == c) return (int)k;
        return -1;
    };
    Eigen::MatrixXd M = Eigen::MatrixXd::Zero((int)low.size(), nc);
    for (int k = 0; k < nc; ++k) {
        const int a = comps[k][0], b = comps[k][1], c = comps[k][2];
        if (a >= 2) M(index(a - 2, b, c), k) += a * (a - 1);
        if (b >= 2) M(index(a, b - 2, c), k) += b * (b - 1);
        if (c >= 2) M(index(a, b, c - 2), k) += c * (c - 1);
    }
    Eigen::JacobiSVD<Eigen::MatrixXd> svd(M, Eigen::ComputeFullV);
    // M has full row rank L(L-1)/2; the last 2L+1 right singular vectors span its null space.
    return svd.matrixV().rightCols(2 * L + 1);
}

Matrix coulombMetric(const std::vector<Shell>& aux, bool spherical, int threads, double omega)
{
    const OutMap o = auxOutMap(aux, spherical);
    std::vector<Shell> units;
    units.reserve(aux.size());
    for (const Shell& s : aux) units.push_back(unitShell(s));
    std::vector<Pair> pairs;
    pairs.reserve(aux.size());
    for (size_t c = 0; c < aux.size(); ++c) {
        pairs.push_back(makePair(aux[c], units[c]));
        pairs.back().omega = omega;
    }
    Matrix J = Matrix::Zero(o.n, o.n);
    const int ns = (int)aux.size();
#pragma omp parallel for schedule(dynamic) num_threads(std::max(1, threads))
    for (int c = 0; c < ns; ++c) {
        std::vector<double> buf, tmp;
        for (int d = c; d < ns; ++d) {
            pairBlock(pairs[c], pairs[d], buf);
            int dims[3] = { (int)aux[c].lmn.size(), 1, (int)aux[d].lmn.size() };
            if (o.T[c].size()) transformAxis3(buf, tmp, dims, 0, o.T[c]);
            if (o.T[d].size()) transformAxis3(buf, tmp, dims, 2, o.T[d]);
            for (int i = 0; i < dims[0]; ++i)
                for (int j = 0; j < dims[2]; ++j) {
                    const double v = buf[(size_t)i * dims[2] + j];
                    J(o.first[c] + i, o.first[d] + j) = v;
                    J(o.first[d] + j, o.first[c] + i) = v;
                }
        }
    }
    return J;
}

// =================================================================================
// 4. RIJK
// =================================================================================

// Packed lower triangle -> full symmetric block (Claude Generated, Oct 2026): the lower rows are contiguous
// in the packed vector (memcpy), the upper triangle is mirrored in 32 x 32 tiles (cache-friendly transpose).
namespace {
/// Upper triangle of the row-major n x n block f := its lower triangle, in 32 x 32 tiles (the loop of unpackSymmetric).
/// Claude Generated (Nov 2026, split out of unpackSymmetric).
void mirrorLowerTriangle(int n, double* f)
{
    constexpr int bs = 32;
    for (int i0 = 0; i0 < n; i0 += bs)
        for (int j0 = 0; j0 <= i0; j0 += bs) {
            const int i1 = std::min(n, i0 + bs), j1 = std::min(n, j0 + bs);
            for (int i = i0; i < i1; ++i)
                for (int j = j0, je = std::min(j1, i); j < je; ++j) f[(size_t)j * n + i] = f[(size_t)i * n + j];
        }
}
}  // namespace

void unpackSymmetric(const double* p, int n, double* f)
{
    for (int m = 0; m < n; ++m) std::memcpy(f + (size_t)m * n, p + (size_t)m * (m + 1) / 2, sizeof(double) * (size_t)(m + 1));
    mirrorLowerTriangle(n, f);
}

void packContractionWeights(const Matrix& P, std::vector<double>& w)
{
    const int n = (int)P.rows();
    w.resize((size_t)n * (n + 1) / 2);
    for (int m = 0; m < n; ++m) {
        double* wm = w.data() + (size_t)m * (m + 1) / 2;
        for (int k = 0; k < m; ++k) wm[k] = P(m, k) + P(k, m);
        wm[m] = P(m, m);
    }
}

// Shells, pairs and out-maps of one geometry, kept by RIJK when rows have to be recomputed (batched storage, FP32
// setup in column chunks, the FP64 phase after mixed precision). The Pair objects point into osh / units, so the
// vectors are filled once (reserved) and never reallocated. Claude Generated (Oct 2026).
struct RIJK::Direct {
    std::vector<Shell> osh, units;
    OutMap oo, ao;
    std::vector<Pair> opairs;                 ///< canonical orbital shell pairs A <= B not screened for every aux shell
    std::vector<std::pair<int, int>> oidx;    ///< (A, B) of opairs
    std::vector<Pair> apairs;                 ///< (aux shell, unit s) pairs
    /// colnz[pairIndex(m, k)] = 1 when the packed column belongs to a kept shell pair, 0 = the column of the raw tensor
    /// is exactly zero (never written by fillRows). Claude Generated (Nov 2026, -qm.ri_fit_solve).
    std::vector<unsigned char> colnz;
    FitSolve fit_solve = FitSolve::Compact;
    /// Ket tables of the 3-centre kernel per auxiliary shell (Claude Generated, Nov 22 2026, -qm.ri_3c_kernel tables); empty =
    /// the reference kernel pairBlock.
    std::vector<Aux3c> aux3c;
};

// ---------------------------------------------------------------------------------
// 4f. Column-compact storage of the fitted RI-JK tensor (Claude Generated, Nov 19 2026, -qm.ri_colcompact;
//     docs/QM_RI_COLCOMPACT_2026-11.md). EXACT: no threshold beyond the Schwarz screen the tensor already has.
// ---------------------------------------------------------------------------------
// A packed column (m, k) whose orbital shell pair fails the Schwarz screen for every auxiliary shell is never written
// by fillRows: it is exactly 0.0 in (P|mk) and in B = L^-1 (P|mk). Such a column contributes exactly nothing to
//   g_Q = sum_mk B^Q_mk P_mk,   J_mk = sum_Q g_Q B^Q_mk (J_mk = 0 there),   X^Q_m. = sum_k B^Q_mk V_k.
// K = sum_Q X^Q X^Q^T itself is dense (X^Q_mi is the half-transformed integral with a delocalised orbital i), so only the
// contraction X^Q = B^Q V and the J stream shrink, not the rank update.
//
// Kernel order. In the caller's orbital order the zero pattern is scattered (the atoms of a chain need not be numbered
// along it). The compact tensor is stored in a permuted orbital order ("kernel order", perm): the shells in reverse
// Cuthill-McKee order of the graph of kept shell pairs, which makes the pattern a band, as narrow as the molecule
// allows (a chain: the reach of its most diffuse shells; a compact 3D cluster: nearly everything). Only this file sees
// the permutation: V is gathered into kernel order per build, K and J are returned in the caller's order.
//
// The compact tensor m_Tc keeps the non-zero columns of the lower triangle in kernel order: row mu owns a contiguous
// range of compact columns, as runs of consecutive kappa <= mu.
// The blocked kernel (stageBatchCompact) is the packed kernel on a band. A row block I = [m0, m0 + w) is staged as
//   A (kc x w, column-major), kc = m0 + w - klo: the columns kappa in [klo, m0 + w), klo = the first column that is
//   non-zero for at least one row of the block; the diagonal block (kappa in I) holds both halves (mirrored),
//   X[I, :]       = A^T V[klo : m0 + w, :]
//   X[klo:m0, :] += A[0 : m0 - klo, :] V[I, :]
// V and X are read and written in place, as in the packed kernel, which is the case klo = 0 for every block. A column
// inside the band that is zero for some row of the block is a zero in A (the buffer is cleared per block).
struct RIJK::ColCompact {
    int n = 0;
    Eigen::Index nnz = 0, np = 0;
    std::vector<int> perm, iperm;       ///< kernel order: perm[m] = position mu of orbital function m, iperm[mu] = m
    std::vector<int> runptr;            ///< n + 1: runs of kernel row mu are [runptr[mu], runptr[mu + 1])
    std::vector<int> run_k, run_len;    ///< first column kappa (<= mu) and length of a run of consecutive non-zero pairs
    std::vector<Eigen::Index> run_src;  ///< compact column of the run's first element
    std::vector<int> cm, ck;            ///< compact column -> the orbital pair (m, k), m >= k, in the caller's order
    struct Block {
        int m0 = 0, w = 0, klo = 0;     ///< rows [m0, m0 + w), band columns [klo, m0 + w)
    };
    std::vector<Block> blocks;
    Eigen::Index max_a = 0;             ///< largest staging block (kc w doubles)
    double fill = 0.0;                  ///< staged elements (sum kc w) / nnz: zeros inside the band per stored element
    bool band_blocks = false;           ///< row blocks cut by band start (-qm.ri_row_blocks band) instead of fixed 48-row blocks
    /// Compact row -> packed row in the caller's order (packed zeroed by the caller).
    void scatterRow(const double* c, double* packed) const
    {
        for (Eigen::Index i = 0; i < nnz; ++i) packed[(size_t)cm[i] * (cm[i] + 1) / 2 + ck[i]] = c[i];
    }
    /// Packed row -> compact row (the values of the stored columns).
    void gatherRow(const double* packed, double* c) const
    {
        for (Eigen::Index i = 0; i < nnz; ++i) c[i] = packed[(size_t)cm[i] * (cm[i] + 1) / 2 + ck[i]];
    }
};

// ---------------------------------------------------------------------------------
// 4g. Local RI-K with a selection fixed after the first builds (Claude Generated, Nov 21 2026, -qm.ri_k_local, an
//     APPROXIMATION and opt-in; docs/QM_RI_LOCALK_2026-11.md, derivation docs/QM_RI_P1_ANALYSIS_2026-11.md section 4,
//     numpy probe docs/QM_RI_P2_PROTOTYPE_2026-11.md). AI-generated, machine-tested only.
// ---------------------------------------------------------------------------------
//
// K_mn = sum_Q sum_i X^Q_mi X^Q_ni with X^Q = B^Q L holds for ANY factor P = L L^T. In local orbitals most blocks
//   X(G, M, i) = { X^Q_mi : Q in aux group G, m in AO row block M }      (i = local orbital)
// are small. The scheme (P2, section 1):
//   builds before the selection build   dense kernel, canonical orbitals
//   selection build                      dense kernel in the local orbitals W of its input density (the same K to
//                                        rounding); it records w(G, M, i) = max |X^Q_mi| and FIXES S = { w > tau }
//                                        (dense kernel of such a setup since Nov 23 2026: localKDense, the X step below
//                                        with every orbital kept and the rank update of buildStoredBlocked; exact)
//   every later build                    L(P) = V U,  U = M (M^T M)^-1/2,  M = V^T S_ao W   (V = sqrt(2) C_occ of the
//                                        build; L L^T = P exactly, L is the Loewdin projection of the frozen W onto the
//                                        occupied space, a smooth map of P);  K~ = sum over the blocks in S of X X^T.
// J is not approximated (g_Q = Tr(B^Q P) from the stored columns, J = sum_Q g_Q B^Q). The energy is that of K~: a
// functional of P for a FIXED selection and FIXED W. A moving selection (re-selected per build) does not converge
// (P2 control; the INACTIVE occ-RI-K of section 4d), so nothing here depends on the density after the selection build
// except through L(P). Only X blocks are dropped, never factor blocks (P2: dropping factor blocks breaks the SCF).
//
// Layout (K6: the column-compact tensor as it is, one triangle, no second copy). Everything in kernel order
// (ColCompact::perm), which here keeps the functions of an atom group together, sorted by their reach. AO row blocks
// I = the functions of one atom group (the unit of the selection). The stored columns are sparse INSIDE a pair of
// blocks (tight functions pair with few others; on (H2O)40 every pair of molecules has a stored column, but only
// 42 % of the columns are stored), so the X step works on row sub-blocks s of a block (rows with similar column
// sets). Orbitals are sorted by their centroid in kernel order. The kernel as of Nov 22 2026 (doc section 12):
//   compact columns   in TILE order (makeColCompactTables): the stored elements (rows of group U, columns of group
//                     V <= U) are contiguous. A stored element (k, m), k > m, is needed twice per build: in the row
//                     of k (lower part of its block) and in the row of m (upper part of that block); in tile order
//                     both are short contiguous reads.
//   per batch = up to kBatchRows fit rows of ONE aux group G, and per block I with a kept orbital:
//     Llo, Lup    the rows of L of the staged columns of I, gathered ONCE per block, columns O_GI: lower part
//                 (kappa in a block J <= I) and upper part (J > I), each ordered so that every sub-block of I uses a
//                 PREFIX (the sub-blocks sorted by their column count, each takes the union of the ones before it)
//     per c fit rows, all sub-blocks s of I staged at once:
//       Slo (kcLo x c w_s): column (q, i) = the lower part of row i of B^q, copied from its stored runs; the same
//                 loop adds g_q B^q to the J slot of the batch (every stored element passes here exactly once)
//       Sup (c w_s x kcUp): the upper part, TRANSPOSED: the stored elements (kappa, rows of s) of a later row kappa are
//                 contiguous along the rows of s, so both parts are filled by plain copies
//       T ((q, i) x O_GI) = Slo^T Llo[0 : kcLo] + Sup Lup[0 : kcUp]   (two GEMMs), copied into Z
// Z is kept per chunk of cnt fit rows (kept X of a chunk about 3 MB). Z_I of a chunk holds the kept X of block I: element
// (i; o, q) at (o cnt + q) w + i, the (w x |O| cnt) operand of the rank update:
//   K[I, I] += Z_I Z_I^T (SYRK),   K[I, J] += Z_I[:, common] Z_J[:, common]^T   for J < I, common = O_GI n O_GJ
// The common orbitals are a run in both lists (one GEMM on the columns as they lie; the usual case on a chain) or not
// (a 3D cluster: 14 runs per pair on (H2O)40); then lkPairUpdate forms the product from the columns in place, a BLAS
// call would need a copy of both operands (measured: 58 % on top of the GEMM time). The pairs are visited by tiles of J.
// Everything of a batch goes into the K and J slot of the batch (the 64 fixed slots of buildStoredBlocked, taken
// at the start of the batch in a fixed order per slot: K and J are independent of the thread count for equal inputs).
// No per-(G, i) result is scattered into an n x n accumulator (the P2 harness lost half its rate there).
//
// Lever 1 (Claude Generated, Nov 21 2026; doc section 10): how tight the selection is.
//   -qm.ri_k_loc     the rotation of the Cholesky factor in the selection build: boys (default since Nov 22 2026) |
//                    pm (coefficient populations) | pm_mulliken | cholesky (none). Fewer blocks pass tau the more local the orbitals are
//                    (measured: boys < pm_mulliken < pm in kept blocks; cholesky near pm_mulliken on (H2O)40, last on alkanes); K before the selection is the same.
//   -qm.ri_k_blocks  AO row blocks: group (default) | atom. With atom the kernel order keeps the functions of an atom
//                    together inside its group (makeColCompactTables, shell_sub) and every table below is per atom.
//                    Measured: 9-26 % fewer rank-update flops, but the rank update then fills 5 x 5 to 14 x 14 result blocks
//                    instead of 24 x 24 ones at half the rate, and the column ranges of a sub-block grow (1.38 instead of 1.20
//                    staged elements per stored one on (H2O)40): slower than group on the three systems of the doc.
struct RIJK::LocalK {
    double tau = 1.0e-6;
    int n = 0, nb = 0, ng = 0, r = 0, nfit = 0, threads = 1;
    bool allow = false, selected = false, checked = false;
    bool not_worth = false;          ///< the selection keeps so much that the dense kernel is faster: dense builds (exact)
    bool last_local = false;         ///< the last RIJK::build ran the local kernel (Nov 22 2026, -qm.ri_k_polish)
    Eigen::MatrixXd S;               ///< overlap of the active basis (caller order)
    Eigen::MatrixXd Dip[3];          ///< dipole matrices of the active basis (caller order; -qm.ri_k_loc boys only)
    std::string loc = "boys";        ///< -qm.ri_k_loc
    bool atom_blocks = false;        ///< -qm.ri_k_blocks atom
    std::vector<int> b0;             ///< nb + 1: first kernel row of each AO row block
    std::vector<int> row_block;      ///< kernel row -> block
    /// Row sub-blocks s (rows [sb0[s], sb0[s + 1]) inside one block, similar column sets) and what is staged for them:
    /// per column block J one kernel range that covers the stored partners of the rows of s in J (both triangles).
    int ns = 0;
    std::vector<int> sb0, sub_block; ///< ns + 1 first kernel rows; block of each sub-block
    std::vector<int> bsub;           ///< nb + 1: sub-blocks of each block
    std::vector<int> skc;            ///< staged columns of each sub-block (skcLo + skcUp)
    /// Staging (Nov 22 2026, doc section 12: split by triangle, the factor gathered once per block). The staged
    /// columns of the sub-blocks of a block I are ORDERED so that every sub-block uses a prefix: the sub-blocks are
    /// sorted by their column count and each takes the union of the column ranges of the ones before it (tiers). The
    /// rows of L are gathered once per batch and block in that order, in two parts:
    ///   lower part  kappa < b0[I + 1] (column blocks J <= I): the stored runs of the rows of the sub-block (contiguous
    ///               along kappa) plus, inside the diagonal block, the mirrored elements of later rows
    ///   upper part  kappa >= b0[I + 1]: the stored elements (kappa, rows of the sub-block), which are contiguous
    ///               along the ROWS of the sub-block; staged transposed, so that both parts are filled by plain copies
    /// skcLo/skcUp: prefix lengths of the sub-block; bkcLo/bkcUp: rows of the gathered factor of a block.
    std::vector<int> skcLo, skcUp, bkcLo, bkcUp;
    std::vector<Eigen::Index> bstage;  ///< per block: staged doubles of all its sub-blocks for one fit row
    /// per kernel row: its stored lower-triangle runs, cut where the position in the lower part is not consecutive
    /// (position in the lower part, source column in the compact row, length)
    std::vector<int> segptr, seg_dst, seg_len;
    std::vector<Eigen::Index> seg_src;
    /// per sub-block s: pieces of later rows k. dg (k in the same block): the len stored elements (k, row) go to the
    /// lower part, position dst of the staged rows i0 .. i0 + len (one element per staged row). us (k in a later
    /// block): the same elements go to the upper part, column dst, rows i0 .. i0 + len (one copy). Ascending in k.
    std::vector<int> dgptr, dg_dst, dg_i0, dg_len;
    std::vector<Eigen::Index> dg_src;
    std::vector<int> usptr, us_dst, us_i0, us_len;
    std::vector<Eigen::Index> us_src;
    /// us pieces of consecutive later rows with the same (i0, len) and consecutive columns form a group (the rows of
    /// one shell): ugptr CSR over s, ug_first = first piece, ug_n = pieces. The copy loop then has a constant length.
    std::vector<int> ugptr, ug_first, ug_n;
    /// CSR over the blocks: the rows of L of the lower and of the upper part as (first kernel row, length), in the
    /// order of the staged positions
    std::vector<int> glptr, gl_lo, gl_len, guptr, gu_lo, gu_len;
    double staged_per_stored = 0.0;  ///< staged elements / stored elements (both triangles)
    int max_kcLo = 0, max_kcUp = 0, max_w = 0;
    std::vector<std::vector<int>> grows;    ///< fit rows of each aux group
    std::vector<int> row_group;             ///< fit row -> group
    std::vector<std::vector<int>> atom_aos; ///< active functions per atom (localisation)
    Eigen::MatrixXd SW;              ///< S_ao W (n x r, caller order): the frozen reference orbitals in the tracking product
    struct Pair {
        int J = 0, ptr = 0, len = 0;  ///< common orbitals: posI/posJ[ptr .. ptr + len) (positions in O_GI / O_GJ)
        int cI = -1, cJ = -1;         ///< >= 0: the common set is one run of that list (first position): no gather on that side
    };
    struct Group {
        std::vector<int> optr, oidx;        ///< CSR over the blocks: kept orbitals of (G, M), ascending
        std::vector<Eigen::Index> zoff;     ///< nb + 1: offset of Z_M per fit row of the batch (doubles)
        int cnt = 1;                        ///< fit rows per chunk of the rank update
        std::vector<int> pptr;              ///< nb + 1: pairs (I, J < I) with a common orbital, per I
        std::vector<Pair> pairs;
        std::vector<int> posI, posJ;
        int max_o = 0;
        std::vector<int> tile;              ///< tiles of J in the rank update: blocks [tile[t], tile[t + 1]) (Nov 22 2026)
    };
    std::vector<Group> groups;
    std::vector<std::array<int, 3>> batches;  ///< (group, first index into grows[group], rows)
    std::vector<std::vector<float>> rec;      ///< selection build: per thread, w[(G nb + M) r + i]
    /// Accumulator slots of the local builds (64 fixed slots: K n x n, J on the stored columns), kept between the builds
    /// of a selection so that they are allocated once (Nov 22 2026)
    std::vector<Eigen::MatrixXd> Kt;
    std::vector<double> Jt;
    Eigen::Index max_z = 0;                   ///< largest Z arena of a batch (doubles)
    int max_o = 0, max_batch = 1;
    // statistics of the selection and counters since the last takeLocalKStats()
    double f_blocks = 0, f_x = 0, f_rank = 0, x_flops = 0, rank_flops = 0, table_mb = 0;
    double f_elem = 0;               ///< kept elements of X / all elements (comparable between group and atom blocks)
    double f_xdense = 0, f_rdense = 0;  ///< flops the dense kernel of this run executes (X on its band, rank update)
    int loc_sweeps = 0;
    double loc_ms = 0, sel_ms = 0, sel_build_ms = 0;
    long n_local = 0, n_select = 0, n_refused = 0, n_dense_faster = 0;
    double track_ms = 0, local_ms = 0, ev_min = 1.0;
    long n_dense_staged = 0;         ///< dense builds through the staged X step (localKDense, Nov 23 2026)
    double dense_staged_ms = 0;
    bool dense_checked = false;      ///< CURCUMA_QM_RI_LOCALK_CHECK=1: localKDense was compared with buildStoredBlocked
    bool dense_checked_neg = false;  ///< the same for a factor with negative columns (made up by the check: a density difference)
    std::string refused_why;

    /// Selection build: block maxima of the staged X of one batch (Y as stageBatchCompact leaves it: X^q(mu, k) at
    /// k cnt n + q n + mu, kernel order). Called by the thread that staged the batch, into its own table.
    void record(int tid, const Eigen::MatrixXd& Y, int Q0, int cnt)
    {
        float* t = rec[(size_t)tid].data();
        const size_t ldy = (size_t)cnt * n;
        for (int k = 0; k < r; ++k)
            for (int q = 0; q < cnt; ++q) {
                const double* x = Y.data() + (size_t)k * ldy + (size_t)q * n;
                float* out = t + (size_t)row_group[(size_t)(Q0 + q)] * nb * r + k;
                for (int M = 0; M < nb; ++M) {
                    double mx = 0.0;
                    for (int mu = b0[M]; mu < b0[M + 1]; ++mu) mx = std::max(mx, std::abs(x[mu]));
                    float& o = out[(size_t)M * r];
                    if ((float)mx > o) o = (float)mx;
                }
            }
    }

    /// Stages c fit rows (rows[0 .. c)) of the AO row block I into S: per sub-block of I, in order, the lower part
    /// (kcLo x c ws, column (q, i)) followed by the upper part (c ws x kcUp), as the two GEMMs of the X step read them;
    /// bstage[I] c doubles. The lower loop passes every stored element of the rows of I exactly once and adds
    /// g[row] B^row there to Js (the J slot of the batch, on the stored columns). Shared by localKKernel and localKDense.
    /// pr/tp (CURCUMA_QM_RI_PROFILE=1 only, else null): thread seconds added to pr[8] zero fill, pr[9] lower part, pr[1] upper part.
    void stageBlock(int I, const double* Tc, Eigen::Index nnz, const int* rows, int c, const double* g, double* Js, double* S, double* pr,
                    double* tp) const;
};

namespace {
constexpr int kBlockRows = 48;  // row block of the blocked kernel; micro-benchmark: 32-64 within 2 %, 128 and more slower (L2)

/// Kernel order and run tables of the column-compact storage (Claude Generated, Nov 19 2026). kept: the orbital shell
/// pairs (A <= B) that pass the Schwarz screen for at least one auxiliary shell (Direct::oidx); first/width: active
/// functions of each orbital shell; colnz: the non-zero mask of the packed columns built from the same list.
/// shell_unit (Nov 21 2026, local RI-K, section 4g; nullptr = as before): a unit id per orbital shell (an atom group). The
/// Cuthill-McKee order is then taken on the graph of the units and the shells of a unit stay together (index order).
/// shell_sub (Nov 21 2026, -qm.ri_k_blocks atom; nullptr = as before): a second id per shell (its atom); the shells of
/// a unit are then ordered by (sub id, reach) instead of by reach alone, so that the functions of an atom are one run.
std::shared_ptr<RIJK::ColCompact> makeColCompactTables(const std::vector<std::pair<int, int>>& kept, const std::vector<int>& first,
                                                        const std::vector<int>& width, const std::vector<unsigned char>& colnz, int n,
                                                        bool band_blocks, const std::vector<int>* shell_unit = nullptr,
                                                        const std::vector<int>* shell_sub = nullptr);
}  // namespace

// Sparse fitted tensor (Claude Generated, Nov 2026, -qm.ri_sparse_threshold; section 4c). Orbital tiles = runs of whole
// consecutive shells with at least kTileTarget functions; groups = the auxiliary functions of one atom (contiguous rows
// of B). For group g and row tile I the kept column tiles J <= I, concatenated: for each row q a row-major wI x wsum
// block, v[(q wI + a) wsum + col[j] + b] = B^(row0_g + q)_(fI + a, fJ + b), so X[I] += B_q(I, Jset) V(Jset) is ONE GEMM
// per (q, I). The diagonal tile J == I (always the last one when kept) is a full wI x wI square (both halves).
struct RIJK::SparseTensor {
    static constexpr int kTileTarget = 16;  // C32H66/def2-SVP: 16 fastest of 8, 16, 24, 32 (docs/QM_RI_SPARSE_2026-11.md)
    double thr = 0.0;
    int ntile = 0;
    std::vector<int> tfirst, twidth;   ///< first active function and width of each orbital tile
    std::vector<int> grow0, grow1;     ///< row range [grow0, grow1) of each group
    struct RowTile {
        std::vector<int> J;            ///< kept column tiles, ascending
        std::vector<int> col;          ///< first column of tile j in the concatenated block
        int wsum = 0;                  ///< columns of the concatenated block
        bool diag = false;             ///< the diagonal tile J == I is kept (the last wI columns)
        /// maximal runs of consecutive kept tiles: (first column in the block, first orbital function, width); one GEMM
        /// pair per run, no gather of V (measured: gathering V per row cost more than the GEMMs saved)
        std::vector<std::array<int, 3>> runs;
        std::vector<double> v;
        // Special members out of line: the implicit inline ones trip -Winline (as Shell).
        RowTile();
        RowTile(const RowTile&);
        RowTile(RowTile&&) noexcept;
        RowTile& operator=(const RowTile&);
        RowTile& operator=(RowTile&&) noexcept;
        ~RowTile();
    };
    std::vector<std::vector<RowTile>> rt;  ///< [group][row tile]
    size_t stored = 0;                     ///< doubles held in all v
    long kept = 0, total = 0;              ///< tiles kept / tiles of the dense tensor (groups x row tiles x (I + 1))
};

RIJK::SparseTensor::RowTile::RowTile() = default;
RIJK::SparseTensor::RowTile::RowTile(const RowTile&) = default;
RIJK::SparseTensor::RowTile::RowTile(RowTile&&) noexcept = default;
RIJK::SparseTensor::RowTile& RIJK::SparseTensor::RowTile::operator=(const RowTile&) = default;
RIJK::SparseTensor::RowTile& RIJK::SparseTensor::RowTile::operator=(RowTile&&) noexcept = default;
RIJK::SparseTensor::RowTile::~RowTile() = default;

double RIJK::sparseFraction() const
{
    if (!m_sp) return 0.0;
    return (double)m_sp->stored / ((double)m_nfit * (double)npair());
}

double RIJK::sparseMB() const { return m_sp ? (double)m_sp->stored * 8.0 / 1.0e6 : 0.0; }

void RIJK::fillRows(const std::vector<int>* pairs, int c0, int c1, double* out, Eigen::Index ld, Eigen::Index col0, long& blocks,
                    long& skipped, const double* scale, const Eigen::Index* colmap) const
{
    const Direct& d = *m_dd;
    const int threads = std::max(1, m_opt.threads);
    const int nk = pairs ? (int)pairs->size() : (int)d.opairs.size();
    const int row0 = d.ao.first[c0];
    const double scr = m_opt.screening;
    long bl = 0, sk = 0;
    const bool tables = !d.aux3c.empty();  // -qm.ri_3c_kernel tables (Nov 22 2026)
#pragma omp parallel for schedule(dynamic) num_threads(threads) reduction(+ : bl, sk)
    for (int kk = 0; kk < nk; ++kk) {
        const int k = pairs ? (*pairs)[kk] : kk;
        const int A = d.oidx[k].first, B = d.oidx[k].second;
        thread_local std::vector<double> buf, tmp;
        thread_local Bra3c bra;
        bool bra_ready = false;  // built at the first block of the pair that passes the screen
        for (int c = c0; c < c1; ++c) {
            if (d.opairs[k].schwarz * d.apairs[c].schwarz < scr) {
                ++sk;
                continue;
            }
            ++bl;
            int dm[3] = { (int)d.osh[A].lmn.size(), (int)d.osh[B].lmn.size(), (int)m_aux[c].lmn.size() };
            if (tables) {
                if (!bra_ready) {
                    makeBra3c(d.opairs[k], d.oo.T[A], d.oo.T[B], bra);
                    bra_ready = true;
                }
                block3c(bra, d.opairs[k], d.apairs[c], d.aux3c[(size_t)c], buf);
                dm[0] = d.oo.width[A];
                dm[1] = d.oo.width[B];
                dm[2] = d.ao.width[c];
            } else {
                pairBlock(d.opairs[k], d.apairs[c], buf);
                if (d.oo.T[A].size()) transformAxis3(buf, tmp, dm, 0, d.oo.T[A]);
                if (d.oo.T[B].size()) transformAxis3(buf, tmp, dm, 1, d.oo.T[B]);
                if (d.ao.T[c].size()) transformAxis3(buf, tmp, dm, 2, d.ao.T[c]);
            }
            for (int a = 0; a < dm[0]; ++a)
                for (int b = 0; b < dm[1]; ++b) {
                    const int m = d.oo.first[A] + a, nn = d.oo.first[B] + b;
                    if (A == B && m < nn) continue;
                    // value of auxiliary function p: v[p * vs]; the table kernel returns [p][ab], pairBlock [ab][p]
                    const size_t ab = (size_t)a * dm[1] + b, vs = tables ? (size_t)dm[0] * dm[1] : 1;
                    const double* v = tables ? &buf[ab] : &buf[ab * dm[2]];
                    const Eigen::Index col = colmap ? colmap[pairIndex(m, nn)] : pairIndex(m, nn) - col0;
                    double* o = out + (size_t)(d.ao.first[c] - row0) * ld + col;
                    if (scale) {  // Nov 2026: the Coulomb normalisation as the value is written (one product, as row *= dn)
                        const double* sc = scale + d.ao.first[c];
                        for (int p = 0; p < dm[2]; ++p) o[(size_t)p * ld] = v[(size_t)p * vs] * sc[p];
                    } else
                        for (int p = 0; p < dm[2]; ++p) o[(size_t)p * ld] = v[(size_t)p * vs];
                }
        }
    }
    blocks += bl;
    skipped += sk;
}

Eigen::VectorXd RIJK::metricSolve(const Eigen::VectorXd& g) const
{
    if (m_gL.size()) {
        Eigen::VectorXd y = m_gL.triangularView<Eigen::Lower>().solve(g);
        return m_gL.transpose().triangularView<Eigen::Upper>().solve(y);
    }
    if (m_gU.size()) return m_gU * (m_gw.cwiseInverse().asDiagonal() * (m_gU.transpose() * g));
    throw std::logic_error("RIJK::metricSolve: no metric factor");
}

std::string RIJK::storageUsed() const
{
    if (m_batched) return "batched";
    if (m_sp) return "stored sparse";
    if (m_cc) return "stored column-compact";
    return m_T32.empty() ? "stored" : "stored FP32";
}

bool RIJK::setup(const std::vector<GTO::Orbital>& basis, const Matrix* Q, const std::vector<Shell>& aux,
                 const RIOptions& opt, std::string& why)
{
    m_opt = opt;
    m_kernel_checked = false;
    m_aux = aux;
    m_gL.resize(0, 0);
    m_gU.resize(0, 0);
    m_gw.resize(0);
    m_T.resize(0, 0);
    m_Tc.resize(0, 0);
    m_cc.reset();
    m_cc_note.clear();
    m_lk.reset();
    m_lk_note.clear();
    std::vector<float>().swap(m_T32);
    m_batched = false;
    m_dd.reset();
    m_aux_batches.clear();
    curcuma::ScopedBlasThreads blas_guard(std::max(1, opt.threads));
    const auto t0 = std::chrono::steady_clock::now();
    auto dd = std::make_shared<Direct>();
    dd->osh = orbitalShells(basis);
    dd->oo = orbitalOutMap(dd->osh, (int)basis.size(), Q);
    dd->ao = auxOutMap(aux, opt.spherical_aux);
    const std::vector<Shell>& osh = dd->osh;
    const OutMap& oo = dd->oo;
    const OutMap& ao = dd->ao;
    m_n = oo.n;
    m_naux = ao.n;
    const int n = m_n, N = m_naux;
    const Eigen::Index np = npair();  // packed columns n(n+1)/2 (Oct 2026; before n^2)
    const int threads = std::max(1, opt.threads);
    const int naux_sh = (int)aux.size();

    // Storage (Claude Generated, Oct 2026): stored FP64 as before; FP32 (mode jk, ri_mixed_precision); batched (no
    // tensor). auto takes stored when it fits the limit, else batched.
    const bool jk = opt.mode == "jk";
    const bool eig = opt.metric == "eigen";
    const std::string storage = lower(opt.storage);
    if (storage != "stored" && storage != "batched" && storage != "auto") {
        why = "unknown -qm.ri_storage '" + opt.storage + "' (use stored|batched|auto)";
        return false;
    }
    if (opt.kernel != "classic" && opt.kernel != "blocked") {  // Claude Generated (Nov 2026)
        why = "unknown -qm.ri_kernel '" + opt.kernel + "' (use classic|blocked)";
        return false;
    }
    if (opt.schedule != "dynamic" && opt.schedule != "static") {  // Claude Generated (Nov 8 2026)
        why = "unknown -qm.ri_schedule '" + opt.schedule + "' (use dynamic|static)";
        return false;
    }
    if (opt.rank_tile < 0) {  // Claude Generated (Nov 20 2026)
        why = fmt::format("invalid -qm.ri_rank_tile {} (use 0 = one SYRK, or a tile width > 0)", opt.rank_tile);
        return false;
    }
    if (opt.row_blocks != "band" && opt.row_blocks != "fixed") {
        why = "unknown -qm.ri_row_blocks '" + opt.row_blocks + "' (use band|fixed)";
        return false;
    }
    // -qm.ri_fit_solve (Claude Generated, Nov 2026): which columns the setup solve B = L^-1 T touches
    FitSolve fit_solve = FitSolve::Compact;  // default since Nov 19 2026
    if (opt.fit_solve == "all") fit_solve = FitSolve::All;
    else if (opt.fit_solve == "skip") fit_solve = FitSolve::Skip;
    else if (opt.fit_solve != "compact") {
        why = "unknown -qm.ri_fit_solve '" + opt.fit_solve + "' (use skip|compact|all)";
        return false;
    }
    // -qm.ri_sparse_threshold (Claude Generated, Nov 2026): only the stored FP64 Cholesky-fitted RI-JK tensor
    // -qm.ri_occ_threshold (Claude Generated, Nov 2026, section 4d) needs the same tile tensor (all tiles kept at
    // ri_sparse_threshold 0), so the same restrictions apply; the messages name the option that was set.
    const bool occk = opt.occ_threshold > 0.0;
    const bool sparse = opt.sparse_threshold > 0.0 || occk;
    if (opt.sparse_threshold < 0.0 || std::isnan(opt.sparse_threshold)) {
        why = fmt::format("-qm.ri_sparse_threshold {:g} must be >= 0", opt.sparse_threshold);
        return false;
    }
    if (opt.occ_threshold < 0.0 || std::isnan(opt.occ_threshold)) {
        why = fmt::format("-qm.ri_occ_threshold {:g} must be >= 0", opt.occ_threshold);
        return false;
    }
    // -qm.ri_qcomp_threshold (Claude Generated, Nov 2026, Q-index compression; INACTIVE (2026-11): measured not
    // beneficial, switch -qm.ri_qcomp_threshold; docs/QM_RI_QCOMP_2026-11.md): stored FP64 Cholesky-fitted RI-JK only
    const bool qcomp = opt.qcomp_threshold > 0.0;
    m_qcomp_k = 0;
    if (opt.qcomp_threshold < 0.0 || std::isnan(opt.qcomp_threshold)) {
        why = fmt::format("-qm.ri_qcomp_threshold {:g} must be >= 0", opt.qcomp_threshold);
        return false;
    }
    if (qcomp) {
        std::string bad;
        if (!jk) bad = "needs -qm.ri jk";
        else if (eig) bad = "needs -qm.ri_metric cholesky";
        else if (storage == "batched") bad = "needs stored storage (-qm.ri_storage stored|auto, not batched)";
        else if (opt.fp32) bad = "does not combine with -qm.ri_mixed_precision";
        else if (opt.fit_radius > 0.0) bad = "does not combine with -qm.ri_fit_radius";
        else if (occk) bad = "does not combine with -qm.ri_occ_threshold";
        else if (opt.sparse_threshold > 0.0) bad = "does not combine with -qm.ri_sparse_threshold";
        if (!bad.empty()) {
            why = fmt::format("-qm.ri_qcomp_threshold {:g} ", opt.qcomp_threshold) + bad;
            return false;
        }
    }
    m_sp.reset();
    m_oc_sel_frozen = false;
    m_oc_U.resize(0, 0);
    m_oc_Pprev.resize(0, 0);
    m_oc_sel.clear();
    m_oc_omark.clear();
    m_oc_atom_aos.clear();
    if (sparse) {
        std::string bad;
        if (!jk) bad = "needs -qm.ri jk";
        else if (eig) bad = "needs -qm.ri_metric cholesky";
        else if (storage == "batched") bad = "needs stored storage (-qm.ri_storage stored|auto, not batched)";
        else if (opt.fp32) bad = "does not combine with -qm.ri_mixed_precision";
        else if (opt.fit_radius > 0.0) bad = "does not combine with -qm.ri_fit_radius";
        if (!bad.empty()) {
            why = (opt.sparse_threshold > 0.0 ? "-qm.ri_sparse_threshold " + fmt::format("{:g}", opt.sparse_threshold)
                                               : "-qm.ri_occ_threshold " + fmt::format("{:g}", opt.occ_threshold)) +
                  " " + bad;
            return false;
        }
    }
    // Metric (raw) and the Coulomb normalisation: every aux function scaled to (P|P) = 1. The fit is invariant to
    // it; it only puts the metric eigenvalues on a common scale for the eigen cutoff and the report.
    const auto t2 = std::chrono::steady_clock::now();
    Matrix Jraw = coulombMetric(aux, opt.spherical_aux, threads, opt.omega);
    const double t_2c = msSince(t2);
    Eigen::VectorXd dn(N);
    for (int P = 0; P < N; ++P) {
        if (!(Jraw(P, P) > 0.0)) {
            why = fmt::format("auxiliary function {} has (P|P) = {:.3e}", P, Jraw(P, P));
            return false;
        }
        dn(P) = 1.0 / std::sqrt(Jraw(P, P));
    }
    m_dn = dn;
    // Normalised metric and its Cholesky factorisation BEFORE the Schwarz factors and the 3-index integrals (Claude
    // Generated, Nov 22 2026, lever 2 of "RI-JK beyond N^4", docs/QM_RI_SETUP_2026-11.md section 7): the factorisation
    // needs only the metric, so it runs on one extra thread while the OpenMP team computes the integrals. It is the same
    // Eigen::LLT call on the same matrix as before (the bits of L do not change); only its wall time disappears behind
    // the integrals. Declared after Jn: the destructor joins before Jn goes away, also on the early returns below.
    const char* dump_env = std::getenv("CURCUMA_QM_RI_DUMP");
    const bool raw_dump = dump_env && dump_env[0] != '\0';
    Matrix Jraw_dump;  // CURCUMA_QM_RI_DUMP: the raw metric, kept when the stored setup is taken
    if (raw_dump) Jraw_dump = Jraw;
    Eigen::MatrixXd Jn = dn.asDiagonal() * Eigen::MatrixXd(Jraw) * dn.asDiagonal();
    Matrix().swap(Jraw);
    BackgroundLLT bg_llt;
    if (opt.metric == "cholesky") bg_llt.start(Jn, threads);
    const double t_metric_block = msSince(t2);

    // Pairs and Schwarz factors
    std::vector<Pair> opairs;
    std::vector<std::pair<int, int>> oidx;
    for (int A = 0; A < (int)osh.size(); ++A)
        for (int B = A; B < (int)osh.size(); ++B) {
            opairs.push_back(makePair(osh[A], osh[B]));
            opairs.back().omega = opt.omega;
            oidx.push_back({ A, B });
        }
    dd->units.reserve(aux.size());
    for (const Shell& s : aux) dd->units.push_back(unitShell(s));
    std::vector<Pair>& apairs = dd->apairs;
    apairs.reserve(aux.size());
    for (size_t c = 0; c < aux.size(); ++c) {
        apairs.push_back(makePair(m_aux[c], dd->units[c]));  // m_aux: kept with the object
        apairs.back().omega = opt.omega;
    }
    // -qm.ri_3c_kernel (Claude Generated, Nov 22 2026): ket tables of the table kernel; without them fillRows runs pairBlock
    if (opt.kernel3c != "tables" && opt.kernel3c != "reference") {
        why = "unknown -qm.ri_3c_kernel '" + opt.kernel3c + "' (use tables|reference)";
        return false;
    }
    if (opt.kernel3c == "tables") {
        dd->aux3c.reserve(aux.size());
        for (size_t c = 0; c < aux.size(); ++c) dd->aux3c.push_back(makeAux3c(apairs[c], ao.T[c]));
    }
    const int npairs = (int)opairs.size();
#pragma omp parallel for schedule(dynamic) num_threads(threads)
    for (int k = 0; k < npairs; ++k) opairs[k].schwarz = schwarzOf(opairs[k]);
    for (Pair& p : apairs) p.schwarz = schwarzOf(p);
    m_osch.resize(npairs);
    for (int k = 0; k < npairs; ++k) m_osch[k] = opairs[k].schwarz;
    m_asch.resize(naux_sh);
    for (int c = 0; c < naux_sh; ++c) m_asch[c] = apairs[c].schwarz;
    // Keep only the pairs that survive the screen for at least one aux shell (the others are skipped for every c,
    // so the tensor does not change); their count goes into the skipped blocks of the statistics.
    double amax = 0.0;
    for (const Pair& p : apairs) amax = std::max(amax, p.schwarz);
    long pre_skipped = 0;
    {
        int kept = 0;
        for (int k = 0; k < npairs; ++k)
            if (opairs[k].schwarz * amax >= opt.screening) ++kept;
        dd->opairs.reserve(kept);
        dd->oidx.reserve(kept);
        for (int k = 0; k < npairs; ++k) {
            if (opairs[k].schwarz * amax >= opt.screening) {
                dd->opairs.push_back(std::move(opairs[k]));
                dd->oidx.push_back(oidx[k]);
            } else
                pre_skipped += naux_sh;
        }
        std::vector<Pair>().swap(opairs);
    }
    // Packed columns of the kept pairs (the columns fillRows can write); every other column of the raw tensor is zero
    // and stays zero in B = L^-1 T (Claude Generated, Nov 2026, -qm.ri_fit_solve).
    dd->fit_solve = fit_solve;
    dd->colnz.assign((size_t)np, 0);
    for (const std::pair<int, int>& ab : dd->oidx)
        for (int a = 0; a < oo.width[ab.first]; ++a)
            for (int b = 0; b < oo.width[ab.second]; ++b) {
                const int m = oo.first[ab.first] + a, nn = oo.first[ab.second] + b;
                if (ab.first == ab.second && m < nn) continue;
                dd->colnz[(size_t)pairIndex(m, nn)] = 1;
            }
    m_dd = dd;
    const double t_schwarz = msSince(t0) - t_metric_block;

    // -qm.ri_colcompact (Claude Generated, Nov 19 2026; section 4f): store only the non-zero packed columns. Decided
    // here, after the Schwarz screen (the column count) and before the memory test, which then uses the compact size.
    Eigen::Index nnz = 0;
    for (unsigned char c : dd->colnz) nnz += c;
    std::vector<int> lk_group_of;  // -qm.ri_k_local: atom -> group
    int lk_ngroups = 0;
    Eigen::MatrixXd lk_xyz;
    std::string ccopt = lower(opt.colcompact);
    if (ccopt == "on" || ccopt == "yes" || ccopt == "1") ccopt = "true";  // the CLI turns true/false into on/off
    if (ccopt == "off" || ccopt == "no" || ccopt == "0") ccopt = "false";
    if (ccopt != "auto" && ccopt != "true" && ccopt != "false") {
        why = "unknown -qm.ri_colcompact '" + opt.colcompact + "' (use auto|true|false)";
        return false;
    }
    // -qm.ri_k_local (Claude Generated, Nov 21 2026; section 4g) works on the column-compact tensor: taken wherever it
    // applies, also above the 85 % of auto; -qm.ri_colcompact false contradicts it.
    if (opt.k_local) {
        if (opt.k_tau < 0.0 || std::isnan(opt.k_tau)) {
            why = fmt::format("-qm.ri_k_tau {:g} must be >= 0", opt.k_tau);
            return false;
        }
        if (ccopt == "false") {
            why = "-qm.ri_k_local needs the column-compact tensor; remove -qm.ri_colcompact false";
            return false;
        }
        if (opt.k_loc != "pm" && opt.k_loc != "pm_mulliken" && opt.k_loc != "boys" && opt.k_loc != "cholesky") {
            why = "unknown -qm.ri_k_loc '" + opt.k_loc + "' (use pm|pm_mulliken|boys|cholesky)";
            return false;
        }
        if (opt.k_blocks != "group" && opt.k_blocks != "atom") {
            why = "unknown -qm.ri_k_blocks '" + opt.k_blocks + "' (use group|atom)";
            return false;
        }
        ccopt = "true";
        // Atom groups (aux groups and AO row blocks of the local RI-K): an atom with a small fitting set (below 60 % of the
        // largest: hydrogen next to C, N, O) joins the nearest large atom within 2.6 Bohr, every other atom is its own
        // group (P2 section 3: 110-130 fit functions per group keep 4-5 percentage points more blocks than single atoms).
        int natoms = 0;
        for (const Shell& sh : aux) natoms = std::max(natoms, sh.atom + 1);
        for (const Shell& sh : osh) natoms = std::max(natoms, sh.atom + 1);
        lk_xyz = Eigen::MatrixXd::Zero(natoms, 3);
        for (const Shell& sh : aux) lk_xyz.row(sh.atom) << sh.x, sh.y, sh.z;
        for (const Shell& sh : osh) lk_xyz.row(sh.atom) << sh.x, sh.y, sh.z;
        std::vector<int> acount((size_t)natoms, 0);
        for (int c = 0; c < naux_sh; ++c) acount[(size_t)aux[c].atom] += ao.width[c];
        const int cmax = *std::max_element(acount.begin(), acount.end());
        lk_group_of.assign((size_t)natoms, -1);
        lk_ngroups = 0;
        for (int A = 0; A < natoms; ++A)
            if (10 * acount[(size_t)A] >= 6 * cmax) lk_group_of[(size_t)A] = lk_ngroups++;
        constexpr double kAttach = 2.6;  // Bohr
        for (int A = 0; A < natoms; ++A) {
            if (lk_group_of[(size_t)A] >= 0) continue;
            int best = -1;
            double dbest = kAttach;
            for (int B2 = 0; B2 < natoms; ++B2) {
                if (10 * acount[(size_t)B2] < 6 * cmax) continue;
                const double dist = (lk_xyz.row(A) - lk_xyz.row(B2)).norm();
                if (dist < dbest) {
                    dbest = dist;
                    best = B2;
                }
            }
            lk_group_of[(size_t)A] = best >= 0 ? lk_group_of[(size_t)best] : lk_ngroups++;
        }
    }
    constexpr double kColCompactAuto = 0.85;  // auto: compact up to this non-zero fraction (measured, docs/QM_RI_COLCOMPACT_2026-11.md section 4)
    bool cc = false;
    bool want_fp32 = opt.fp32 && jk;
    if (ccopt != "false") {
        if (!jk) m_cc_note = "needs -qm.ri jk";
        else if (eig) m_cc_note = "needs -qm.ri_metric cholesky";
        else if (storage == "batched" || opt.fit_radius > 0.0) m_cc_note = "batched storage holds no tensor";
        else if (sparse) m_cc_note = "the sparse tile tensor (-qm.ri_sparse_threshold / -qm.ri_occ_threshold) is used";
        else if (qcomp) m_cc_note = "does not combine with -qm.ri_qcomp_threshold";
        else if (want_fp32 && !opt.fp32_auto) m_cc_note = "the FP32 tensor (-qm.ri_mixed_precision) is used";
        else if (opt.kernel != "blocked") m_cc_note = "needs -qm.ri_kernel blocked";
        else if (opt.device_lower_solve && !opt.device_solve_compact)
            m_cc_note = "the device fit solve and device contractions (-gpu) take the packed tensor";
        else if (raw_dump) m_cc_note = "CURCUMA_QM_RI_DUMP needs the packed tensor";
        else if (nnz == 0) m_cc_note = "no non-zero column";
        else if (ccopt == "auto" && fit_solve != FitSolve::Compact)
            m_cc_note = "auto keeps the packed tensor with -qm.ri_fit_solve skip|all (the bits of that solve)";
        else if (ccopt == "auto" && (double)nnz > kColCompactAuto * (double)np &&
                 !((double)N * np * 8.0 / 1.0e6 > opt.max_memory_mb && (double)N * nnz * 8.0 / 1.0e6 <= opt.max_memory_mb))
            // (the exception: the packed tensor does not fit the memory limit and the compact one does)
            m_cc_note = fmt::format("auto: {:.1f} % of the packed columns are non-zero, above {:.0f} %", 100.0 * (double)nnz / (double)np,
                                    100.0 * kColCompactAuto);
        else
            cc = true;
    }
    if (cc && want_fp32) {  // -qm.ri_mixed_precision auto asked for FP32 because the packed FP64 tensor does not fit
        if ((double)N * nnz * 8.0 / 1.0e6 <= opt.max_memory_mb)
            want_fp32 = false;
        else {
            cc = false;
            m_cc_note = "the column-compact FP64 tensor does not fit -qm.ri_max_memory_mb either, FP32 tensor used";
        }
    }
    const Eigen::Index ncols = cc ? nnz : np;  // columns of the stored FP64 tensor
    const double need_mb = (double)N * ncols * 8.0 / 1.0e6 * (eig && jk ? 2.0 : 1.0);
    // FP32 setup in column chunks: FP32 tensor + one FP64 chunk (two with eigen)
    const Eigen::Index chunk_cols = std::max<Eigen::Index>(1, (Eigen::Index)(256.0e6 / (8.0 * std::max(1, N))));
    const double need32_mb = (double)N * np * 4.0 / 1.0e6 + (double)N * std::min(np, chunk_cols) * 8.0 / 1.0e6 * (eig ? 2.0 : 1.0);
    bool batched = storage == "batched" || (opt.fit_radius > 0.0 && jk), fp32 = false;  // local fit: always batched
    if (!batched && !sparse) {  // sparse: the size is known only after the setup (checked while the tiles are kept)
        if (want_fp32) {
            if (need32_mb <= opt.max_memory_mb)
                fp32 = true;
            else if (storage == "auto")
                batched = true;
            else {
                why = fmt::format("FP32 3-index tensor needs {:.0f} MB (naux {} x n(n+1)/2 {}, packed), above -qm.ri_max_memory_mb {:g}",
                                  need32_mb, N, (long)np, opt.max_memory_mb);
                return false;
            }
        } else if (need_mb > opt.max_memory_mb) {
            if (storage == "auto")
                batched = true;
            else {
                why = fmt::format("3-index tensor needs {:.0f} MB (naux {} x {} {}), above -qm.ri_max_memory_mb {:g}", need_mb, N,
                                  cc ? "non-zero packed columns" : "n(n+1)/2", (long)ncols, opt.max_memory_mb);
                if (cc) why += fmt::format(" (packed: {} columns)", (long)np);
                return false;
            }
        }
    }
    if (cc && (batched || fp32)) {
        cc = false;
        m_cc_note = fmt::format("the column-compact tensor ({:.0f} MB) does not fit -qm.ri_max_memory_mb", need_mb);
    }
    if (qcomp && (batched || fp32)) {  // auto storage fell back to batched: no stored tensor to project
        why = fmt::format("-qm.ri_qcomp_threshold {:g} needs the stored FP64 tensor, which needs {:.0f} MB, above -qm.ri_max_memory_mb {:g}",
                          opt.qcomp_threshold, need_mb, opt.max_memory_mb);
        return false;
    }

    // 3-index tensor T(P, pairIndex(m, nn)) = (P|m nn) in the active orbital basis, lower triangle only. In a
    // diagonal shell block (A == B) both (a,b) and (b,a) are computed; the one with m >= nn is kept, which is
    // the value the full n^2 layout kept for both entries (last write in loop order), so the packed tensor
    // holds the same numbers. Stored storage only; batched / FP32 compute the rows later (fillRows).
    if (!batched && !fp32 && !sparse && raw_dump) m_raw_metric.swap(Jraw_dump);

    const char* prof_env = std::getenv("CURCUMA_QM_RI_PROFILE");
    const bool ri_profile = prof_env && prof_env[0] == '1';
    const double cpu_t1 = cpuSeconds();
    const auto t1 = std::chrono::steady_clock::now();
    Matrix T3;
    long blocks = 0, skipped = pre_skipped;
    double t_zero = 0.0, t_solve = 0.0;  // diagnostic split of the stored setup (Nov 2026)
    Eigen::Index cols_solved = -1;
    std::shared_ptr<ColCompact> cct;
    if (!batched && !fp32 && !sparse) {
        // Column-compact (Nov 19 2026): the same values written to the compact column of their pair (colmap).
        std::vector<Eigen::Index> colmap;
        if (cc) {
            if (opt.k_local) {  // local RI-K: atom groups contiguous in kernel order (section 4g)
                std::vector<int> shell_unit(osh.size());
                for (size_t A = 0; A < osh.size(); ++A) shell_unit[A] = lk_group_of[(size_t)osh[A].atom];
                std::vector<int> shell_atom(osh.size());
                for (size_t A = 0; A < osh.size(); ++A) shell_atom[A] = osh[A].atom;
                cct = makeColCompactTables(dd->oidx, oo.first, oo.width, dd->colnz, n, opt.row_blocks == "band", &shell_unit,
                                           opt.k_blocks == "atom" ? &shell_atom : nullptr);
            } else
                cct = makeColCompactTables(dd->oidx, oo.first, oo.width, dd->colnz, n, opt.row_blocks == "band");
            if (cct->nnz != nnz) throw std::logic_error("RI column-compact: run tables and column mask disagree");
            colmap.assign((size_t)np, -1);
            for (Eigen::Index i = 0; i < nnz; ++i) colmap[(size_t)pairIndex(cct->cm[i], cct->ck[i])] = i;
        }
        // zeros written row by row in parallel (Nov 2026; Matrix::Zero filled naux x n(n+1)/2 doubles on one thread)
        T3.resize(N, ncols);
#pragma omp parallel for schedule(static) num_threads(threads)
        for (int P = 0; P < N; ++P) std::fill_n(T3.data() + (size_t)P * ncols, (size_t)ncols, 0.0);
        t_zero = msSince(t1);
        // The Coulomb normalisation is applied as the values are written (same product as the row scaling below, which
        // is kept only for the diagnostic dump of the raw integrals): one pass over the tensor less.
        fillRows(nullptr, 0, naux_sh, T3.data(), ncols, 0, blocks, skipped, raw_dump ? nullptr : dn.data(), cc ? colmap.data() : nullptr);
    }
    double t_3c = msSince(t1) - t_zero;
    // CURCUMA_QM_RI_PROFILE=1 (Claude Generated, Nov 22 2026; docs/QM_RI_SETUP_2026-11.md section 7): where the exact zeros of
    // the kept columns are. A block is zero when sqrt((mn|mn)) sqrt((P|P)) is below the screen, so the non-zero rows of a
    // column are a suffix when the aux shells are sorted by ascending Schwarz factor; the forward substitution could skip
    // the leading zero rows exactly. The line reports how many flops that would save (measured: 3 to 10 %, not built).
    const double cpu_fill = cpuSeconds() - cpu_t1;
    if (ri_profile) {
        const std::vector<Pair>& kp = dd->opairs;
        double amin = 1e300;
        for (int c = 0; c < naux_sh; ++c) amin = std::min(amin, apairs[c].schwarz);
        // ascending aux Schwarz order: the non-zero rows of a column are a suffix
        std::vector<int> ord(naux_sh);
        for (int c = 0; c < naux_sh; ++c) ord[c] = c;
        std::sort(ord.begin(), ord.end(), [&](int a, int b) { return apairs[a].schwarz < apairs[b].schwarz; });
        std::vector<double> sasc(naux_sh);
        std::vector<long> pre(naux_sh + 1, 0);
        for (int i = 0; i < naux_sh; ++i) {
            sasc[i] = apairs[ord[i]].schwarz;
            pre[i + 1] = pre[i] + ao.width[ord[i]];
        }
        double cols = 0, fl_sorted = 0, fl_cur = 0, nzrows = 0, partial_cols = 0;
        for (size_t k = 0; k < kp.size(); ++k) {
            const int A = dd->oidx[k].first, B = dd->oidx[k].second;
            const double w = A == B ? 0.5 * oo.width[A] * (oo.width[A] + 1) : (double)oo.width[A] * oo.width[B];
            const double lim = opt.screening / kp[k].schwarz;
            const int i0 = (int)(std::lower_bound(sasc.begin(), sasc.end(), lim) - sasc.begin());
            const double rs = (double)pre[i0];  // leading zero rows in the sorted order
            int cfirst = 0;
            while (cfirst < naux_sh && kp[k].schwarz * apairs[cfirst].schwarz < opt.screening) ++cfirst;
            const double rc = cfirst < naux_sh ? (double)ao.first[cfirst] : (double)N;
            cols += w;
            if (i0 > 0) partial_cols += w;
            nzrows += w * (N - rs);
            fl_sorted += w * (N - rs) * (N - rs);
            fl_cur += w * (N - rc) * (N - rc);
        }
        CurcumaLogger::result(fmt::format(
            "QM RI setup profile: kept shell pairs {}, aux shells {}, aux Schwarz {:.3e} .. {:.3e}; columns with screened aux blocks {:.2f} %, "
            "non-zero elements {:.2f} % of the kept columns; solve flops with leading-zero skip: {:.2f} % (current aux order), {:.2f} % "
            "(aux sorted by ascending Schwarz factor) of naux^2 per kept column",
            kp.size(), naux_sh, amin, amax, 100.0 * partial_cols / cols, 100.0 * nzrows / (cols * N), 100.0 * fl_cur / (cols * (double)N * N),
            100.0 * fl_sorted / (cols * (double)N * N)));
    }
    if (!batched && !fp32 && !sparse) {
        if (raw_dump) {
            m_raw_T3.resize(N, (Eigen::Index)n * n);  // full n^2 columns for the dump (diagnostic)
            for (int P = 0; P < N; ++P) unpackSymmetric(T3.data() + (size_t)P * np, n, m_raw_T3.data() + (size_t)P * n * n);
            for (int P = 0; P < N; ++P) T3.row(P) *= dn(P);
        }
    }
    m_Jn.resize(0, 0);
    m_dom_cache.clear();
    if (opt.fit_radius > 0.0 && jk) {
        // local fit: metric blocks of the domains, function -> atom maps, atom positions (from the shell centres)
        m_Jn = Jn;
        int natoms = 0;
        for (const Shell& s : aux) natoms = std::max(natoms, s.atom + 1);
        for (const Shell& s : osh) natoms = std::max(natoms, s.atom + 1);
        m_atom_xyz = Eigen::MatrixXd::Zero(natoms, 3);
        for (const Shell& s : aux) m_atom_xyz.row(s.atom) << s.x, s.y, s.z;
        for (const Shell& s : osh) m_atom_xyz.row(s.atom) << s.x, s.y, s.z;
        m_ao_atom.assign(n, 0);
        for (size_t s = 0; s < osh.size(); ++s)
            for (int j = 0; j < oo.width[s]; ++j) m_ao_atom[oo.first[s] + j] = osh[s].atom;
        m_auxfn_atom.assign(N, 0);
        for (int c = 0; c < naux_sh; ++c)
            for (int j = 0; j < ao.width[c]; ++j) m_auxfn_atom[ao.first[c] + j] = aux[c].atom;
    }

    const auto t3 = std::chrono::steady_clock::now();
    std::string metric = opt.metric;
    if (metric != "cholesky" && metric != "eigen") {
        why = "unknown -qm.ri_metric '" + metric + "' (use cholesky|eigen)";
        return false;
    }
    double wmin = std::numeric_limits<double>::quiet_NaN(), wmax = wmin;
    double t_chol = 0.0;  // Cholesky of the metric alone (diagnostic split of factor/B)
    std::string solve_where = "host";
    int dropped = 0;
    m_metric_used = metric;
    Eigen::MatrixXd Ffit;  // eigen + (batched or FP32): w^-1/2 U^T
    std::string qcomp_info;  // -qm.ri_qcomp_threshold (Nov 2026)
    if (metric == "cholesky") {
        bg_llt.join();  // rethrows what the factorisation threw
        const Eigen::LLT<Eigen::MatrixXd>& llt = *bg_llt.llt;
        if (llt.info() != Eigen::Success && qcomp) {
            why = "-qm.ri_qcomp_threshold needs the Cholesky metric, and the Cholesky factorisation of the RI metric failed";
            return false;
        }
        if (llt.info() != Eigen::Success && sparse) {
            why = std::string(opt.sparse_threshold > 0.0 ? "-qm.ri_sparse_threshold" : "-qm.ri_occ_threshold") +
                  " needs the Cholesky metric, and the Cholesky factorisation of the RI metric failed";
            return false;
        }
        if (llt.info() != Eigen::Success && cc) {
            // Column-compact needs the Cholesky factor: back to the packed layout for the eigen fallback (2x the memory)
            if (2.0 * (double)N * np * 8.0 / 1.0e6 > opt.max_memory_mb) {
                why = fmt::format("the Cholesky factorisation of the RI metric failed and the eigen fallback needs the packed tensor twice "
                                  "({:.0f} MB), above -qm.ri_max_memory_mb {:g}", 2.0 * (double)N * np * 8.0 / 1.0e6, opt.max_memory_mb);
                return false;
            }
            Matrix Tp(N, np);
#pragma omp parallel for schedule(static) num_threads(threads)
            for (int P = 0; P < N; ++P) {
                std::fill_n(Tp.data() + (size_t)P * np, (size_t)np, 0.0);
                cct->scatterRow(T3.data() + (size_t)P * nnz, Tp.data() + (size_t)P * np);
            }
            T3.swap(Tp);
            cc = false;
            cct.reset();
            m_cc_note = "the Cholesky factorisation of the metric failed (eigen metric, packed tensor)";
        }
        if (llt.info() != Eigen::Success) {
            metric = "eigen";
            m_metric_used = "eigen (Cholesky failed)";
        } else {
            m_L = llt.matrixL();
            m_gL = m_L;  // gradient: F^T = L^-T in both modes
            bg_llt.llt.reset();
            t_chol = bg_llt.ms;  // its own wall time; it ran beside the 3-index integrals
            // CURCUMA_QM_RI_KERNEL_HASH=1 (Nov 19 2026): the inputs of the fit solve, to locate a thread-count dependence
            if (const char* hs = std::getenv("CURCUMA_QM_RI_KERNEL_HASH"); hs && hs[0] == '1') {
                auto fnvb = [](const void* d, size_t bytes) {
                    const unsigned char* p = static_cast<const unsigned char*>(d);
                    unsigned long long h = 1469598103934665603ULL;
                    for (size_t i = 0; i < bytes; ++i) h = (h ^ p[i]) * 1099511628211ULL;
                    return h;
                };
                CurcumaLogger::result(fmt::format("QM RI setup hash: metric={:016x} L={:016x} T(before the solve)={:016x}",
                                                  fnvb(Jn.data(), (size_t)Jn.size() * sizeof(double)), fnvb(m_L.data(), (size_t)m_L.size() * sizeof(double)),
                                                  fnvb(T3.data(), (size_t)T3.size() * sizeof(double))));
            }
            if (opt.mode == "jk" && !batched && !fp32 && !sparse) {
                // B = L^-1 T (triangular solve, no explicit inverse): on the device if the caller asks for it
                // and it works, else on the host. Both are the same solve; only the summation order differs.
                int dev = 0;
                if (opt.device_lower_solve) {
                    std::string dwhy;
                    dev = opt.device_lower_solve(m_L, T3, dwhy);
                    if (dev < 0) {
                        why = "device metric solve failed after writing part of the tensor: " + dwhy;
                        return false;
                    }
                    solve_where = dev == 1 ? "device" : "host (device failed: " + dwhy + ")";
                }
                if (dev != 1) {
                    const auto ts = std::chrono::steady_clock::now();
                    // column-compact: every stored column is non-zero, chunks of 256 consecutive stored columns (the
                    // chunks FitSolve::Compact gathers from the packed tensor)
                    const double cpu_s0 = cpuSeconds();
                    cols_solved = cc ? lowerSolveRows(m_L, T3, threads) : lowerSolveRows(m_L, T3, threads, dd->colnz.data(), fit_solve);
                    t_solve = msSince(ts);
                    if (ri_profile && t_solve > 0.0 && t_3c + t_zero > 0.0)  // flops: naux^2 per solved column
                        CurcumaLogger::result(fmt::format(
                            "QM RI setup profile: zero-fill + 3-index integrals {:.1f} ms wall, {:.1f} thread-s ({:.1f} threads busy, "
                            "includes the metric factorisation thread); solve {:.1f} ms wall, {:.1f} thread-s ({:.1f} threads busy), "
                            "{:.3e} flops, {:.0f} GF/s",
                            t_3c + t_zero, cpu_fill, cpu_fill / ((t_3c + t_zero) * 1.0e-3), t_solve, cpuSeconds() - cpu_s0,
                            (cpuSeconds() - cpu_s0) / (t_solve * 1.0e-3), (double)N * N * (double)cols_solved,
                            (double)N * N * (double)cols_solved / (t_solve * 1.0e-3) / 1.0e9));
                }
            }
            if (opt.mode == "jk") m_L.resize(0, 0);
            if (cc) {
                m_Tc.swap(T3);
                m_cc = cct;
            } else
                m_T.swap(T3);
            m_nfit = N;
            // INACTIVE (2026-11): measured not beneficial, switch -qm.ri_qcomp_threshold (section 4e)
            if (qcomp) qcompProject(threads, qcomp_info);
        }
    }
    std::string sparse_info;
    if (sparse) {  // Claude Generated (Nov 2026): B in column chunks, only the kept tiles stored (section 4c)
        double t_int = 0.0;
        if (!setupSparse(dn, t_int, blocks, skipped, why)) {
            m_sp.reset();
            return false;
        }
        t_3c = t_int;
        if (occk) {  // active orbital functions per atom for the localisation (section 4d)
            int natoms = 0;
            for (const Shell& s : osh) natoms = std::max(natoms, s.atom + 1);
            m_oc_atom_aos.assign(natoms, {});
            for (size_t s = 0; s < osh.size(); ++s)
                for (int j = 0; j < oo.width[s]; ++j) m_oc_atom_aos[osh[s].atom].push_back(oo.first[s] + j);
        }
        sparse_info = fmt::format("stored sparse (threshold {:.1e}: {} of {} tiles of ~{} functions kept, {:.2f} % of the dense packed tensor, "
                                  "{:.1f} MB instead of {:.1f} MB){}",
                                  opt.sparse_threshold, m_sp->kept, m_sp->total, SparseTensor::kTileTarget, 100.0 * sparseFraction(), sparseMB(),
                                  (double)N * np * 8.0 / 1.0e6,
                                  occk ? fmt::format(", occ-RI-K threshold {:.1e}", opt.occ_threshold) : std::string());
    }
    if (metric == "eigen") {
        // Claude Generated (Dec 31, 2026): the singular erf metric of a range-separated hybrid (and any metric whose Cholesky factorisation
        // fails) takes this branch; Eigen's own solver needed 2.5 s for naux 1830, LAPACK dsyevd of the executable (threaded) does not.
        Eigen::MatrixXd Uall;
        Eigen::VectorXd w;
        {
            Eigen::MatrixXd A = Jn;  // dsyevd overwrites A with the eigenvectors (column major, ascending eigenvalues)
            Eigen::VectorXd wl(N);
            if (curcuma::hostlapack::syevd(N, A.data(), wl.data(), threads)) {
                Uall = std::move(A);
                w = std::move(wl);
            } else {
                Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(Jn);
                if (es.info() != Eigen::Success) {
                    why = "eigendecomposition of the RI metric failed";
                    return false;
                }
                w = es.eigenvalues();
                Uall = es.eigenvectors();
            }
        }
        wmin = w(0);
        wmax = w(N - 1);
        std::vector<int> keep;
        for (int k = 0; k < N; ++k)
            if (w(k) > opt.metric_cutoff) keep.push_back(k);
        dropped = N - (int)keep.size();
        Eigen::MatrixXd U((Eigen::Index)N, (Eigen::Index)keep.size());
        Eigen::VectorXd wk((Eigen::Index)keep.size());
        for (size_t k = 0; k < keep.size(); ++k) {
            U.col(k) = Uall.col(keep[k]);
            wk(k) = w(keep[k]);
        }
        m_nfit = (int)keep.size();
        m_gU = U;  // gradient: F^T = U w^-1/2 in both modes
        m_gw = wk;
        if (opt.mode == "jk") {
            // B = w^-1/2 U^T T  (J^-1 ~ U w^-1 U^T = (w^-1/2 U^T)^T (w^-1/2 U^T))
            const Eigen::MatrixXd F = wk.cwiseSqrt().cwiseInverse().asDiagonal() * U.transpose();
            if (!batched && !fp32) {
                leftMultiplyRows(F, T3, m_T, threads);
                Matrix().swap(T3);
            } else
                Ffit = F;
        } else {
            m_U = U;
            m_w = wk;
            m_T.swap(T3);
        }
    }
    double t_fac = msSince(t3) - (sparse ? t_3c : 0.0);  // sparse: the chunked setup runs inside, integrals counted in t_3c
    if (!bg_llt.concurrent) t_fac += t_chol;  // one thread: factorised before the integrals, counted here as before

    // Batched rows (also prepared for FP32, whose final SCF iterations run batched): aux shell batches of at most
    // batch_mb, and the memory check of the batched builds (Claude Generated, Oct 2026).
    std::string storage_info = "stored";
    if (batched || fp32) {
        const double cap_mb = opt.batch_mb > 0.0 ? opt.batch_mb : std::min(256.0, opt.max_memory_mb / 8.0);
        const double row_mb = (double)np * 8.0 / 1.0e6;
        long rows = 0, maxrows = 0;
        int c0 = 0;
        for (int c = 0; c < naux_sh; ++c) {
            const int w = ao.width[c];
            if (c > c0 && (rows + w) * row_mb > cap_mb) {
                m_aux_batches.push_back({ c0, c });
                maxrows = std::max(maxrows, rows);
                c0 = c;
                rows = 0;
            }
            rows += w;
        }
        m_aux_batches.push_back({ c0, naux_sh });
        m_batch_rows = std::max(maxrows, rows);
        // metric factor (N^2) + row batch + per-thread K (n^2) + per-thread packed J for FP32 builds
        m_fixed_mb = ((double)N * N + (double)m_batch_rows * np + (double)threads * n * n) * 8.0 / 1.0e6;
        const double ycol_mb = (double)N * n * 8.0 / 1.0e6 * (Ffit.size() ? 2.0 : 1.0);  // Y per orbital column (eigen: + X)
        double held_mb = fp32 ? need32_mb : 0.0;  // the FP32 tensor stays next to the batched buffers
        if (fp32 && storage == "auto" && m_fixed_mb + ycol_mb + held_mb > opt.max_memory_mb) {
            fp32 = false;  // FP32 tensor plus the buffers of its exact builds do not fit: batched FP64 instead
            batched = true;
            held_mb = 0.0;
        }
        if (jk && m_fixed_mb + ycol_mb + held_mb > opt.max_memory_mb) {
            why = fmt::format("batched RI-JK needs at least {:.0f} MB (metric factor, a {}-row batch of 3-index integrals, per-thread K, "
                              "one orbital column of Y = {:.0f} MB{}), above -qm.ri_max_memory_mb {:g}",
                              m_fixed_mb + ycol_mb + held_mb, m_batch_rows, ycol_mb,
                              fp32 ? fmt::format(", FP32 tensor {:.0f} MB", need32_mb) : std::string(), opt.max_memory_mb);
            return false;
        }
        storage_info = fmt::format("batched ({} batches of <= {} rows, {:.0f} MB each{})", m_aux_batches.size(), m_batch_rows,
                                   m_batch_rows * row_mb,
                                   opt.fit_radius > 0.0 && jk ? fmt::format("; local exchange fit R = {:g} Bohr", opt.fit_radius) : std::string());
        m_batched = batched;
    }
    if (sparse) storage_info = sparse_info;
    if (qcomp) storage_info += "; " + qcomp_info;
    if (m_cc)  // Nov 19 2026
        storage_info = fmt::format("stored column-compact ({} of {} packed columns, {:.1f} %, {:.1f} MB instead of {:.1f} MB; {} row blocks ({}), "
                                   "band/stored elements {:.2f})",
                                   (long)nnz, (long)np, 100.0 * (double)nnz / (double)np, (double)N * nnz * 8.0 / 1.0e6,
                                   (double)N * np * 8.0 / 1.0e6, m_cc->blocks.size(), m_cc->band_blocks ? "band" : "fixed", m_cc->fill);
    else if (jk && !m_cc_note.empty() && (ccopt == "true" || (ccopt == "auto" && CurcumaLogger::get_verbosity() >= 3)))
        storage_info += "; -qm.ri_colcompact " + ccopt + " not used: " + m_cc_note;  // text only, no numerical path

    // FP32 tensor (mode jk): column chunks of whole orbital rows m (shells B), each computed in FP64, normalised,
    // fitted (L^-1 or w^-1/2 U^T, columns are independent) and rounded to FP32. Peak = FP32 tensor + one chunk.
    if (fp32) {
        const auto tf = std::chrono::steady_clock::now();
        const int ns = (int)osh.size();
        for (int s = 0; s + 1 < ns; ++s)
            if (oo.first[s + 1] != oo.first[s] + oo.width[s]) {
                why = "FP32 RI setup needs contiguous orbital shells";
                return false;
            }
        std::vector<std::vector<int>> byB(ns);
        for (int k = 0; k < (int)dd->oidx.size(); ++k) byB[dd->oidx[k].second].push_back(k);
        m_T32.assign((size_t)m_nfit * np, 0.0f);
        Matrix C, Cf;
        double t_int = 0.0;
        for (int s0 = 0; s0 < ns;) {
            int s1 = s0;
            Eigen::Index f0 = oo.first[s0], cols = 0;
            std::vector<int> plist;
            do {
                plist.insert(plist.end(), byB[s1].begin(), byB[s1].end());
                ++s1;
                const Eigen::Index f1 = oo.first[s1 - 1] + oo.width[s1 - 1];
                cols = f1 * (f1 + 1) / 2 - f0 * (f0 + 1) / 2;
            } while (s1 < ns && cols < chunk_cols);
            const Eigen::Index col0 = f0 * (f0 + 1) / 2;
            C = Matrix::Zero(N, cols);
            const auto ti = std::chrono::steady_clock::now();
            fillRows(&plist, 0, naux_sh, C.data(), cols, col0, blocks, skipped);
            t_int += msSince(ti);
            for (int P = 0; P < N; ++P) C.row(P) *= dn(P);
            const Matrix* src = &C;
            if (m_gL.size()) {
                lowerSolveRows(m_gL, C, threads, dd->colnz.data() + col0, fit_solve);
            } else {
                leftMultiplyRows(Ffit, C, Cf, threads);
                src = &Cf;
            }
#pragma omp parallel for schedule(static) num_threads(threads)
            for (int Qr = 0; Qr < m_nfit; ++Qr) {
                const double* a = src->data() + (size_t)Qr * cols;
                float* b = m_T32.data() + (size_t)Qr * np + col0;
                for (Eigen::Index j = 0; j < cols; ++j) b[j] = (float)a[j];
            }
            s0 = s1;
        }
        t_3c = t_int;
        t_fac += msSince(tf) - t_int;
        storage_info = fmt::format("stored FP32 ({:.1f} MB; exact FP64 corrections {})", (double)m_T32.size() * 4.0 / 1.0e6, storage_info);
    }
    if (!batched && !fp32) m_dd.reset();  // stored: the pair tables are not needed after the setup
    if (CurcumaLogger::get_verbosity() >= 3 && std::isnan(wmin)) {
        // report the conditioning (diagnostic only; the numerical path does not depend on it)
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(Jn, Eigen::EigenvaluesOnly);
        wmin = es.eigenvalues()(0);
        wmax = es.eigenvalues()(N - 1);
    }
    const std::string cond = std::isnan(wmin)
        ? std::string("metric eigenvalues at verbosity 3")
        : fmt::format("eigenvalues of the Coulomb-normalised metric {:.3e} .. {:.3e}, cond {:.3e}{}", wmin, wmax, wmax / wmin,
                      dropped ? fmt::format(", {} dropped below {:.1e}", dropped, opt.metric_cutoff) : std::string());
    m_stats = fmt::format(
        "naux {} (fit rows {}), n {}, tensor {:.1f} MB; metric {} ({}); setup: Schwarz {:.1f} ms, 3-index {:.1f} ms ({} of {} shell "
        "blocks, kernel {}){}, metric {:.1f} ms, factor/B {:.1f} ms{}; storage {}",
        N, m_nfit, n, tensorMB(), m_metric_used, cond, t_schwarz, t_3c, blocks, blocks + skipped, opt.kernel3c,
        t_zero > 0.0 ? fmt::format(", tensor zero-fill {:.1f} ms", t_zero) : std::string(), t_2c, t_fac,
        t_chol > 0.0 ? fmt::format(" (Cholesky {:.1f} ms{}, solve {}{})", t_chol,
                                   bg_llt.concurrent ? " on one thread beside the 3-index integrals" : "", solve_where,
                                   cols_solved >= 0 ? fmt::format(" {:.1f} ms, -qm.ri_fit_solve {}: {} of {} columns", t_solve,
                                                                  m_cc ? std::string("compact") : opt.fit_solve, (long)cols_solved, (long)np)
                                                    : std::string())
                     : std::string(),
        storage_info);
    // -qm.ri_k_local (Claude Generated, Nov 21 2026; section 4g): row blocks and aux groups of the local exchange
    if (opt.k_local) {
        if (!m_cc)
            m_lk_note = "the column-compact tensor is not in use: " + (m_cc_note.empty() ? std::string("unknown reason") : m_cc_note);
        else {
            std::vector<int> ao_atom((size_t)n, 0), auxfn_atom((size_t)N, 0);
            for (size_t s2 = 0; s2 < osh.size(); ++s2)
                for (int j2 = 0; j2 < oo.width[s2]; ++j2) ao_atom[(size_t)(oo.first[s2] + j2)] = osh[s2].atom;
            for (int c = 0; c < naux_sh; ++c)
                for (int j2 = 0; j2 < ao.width[c]; ++j2) auxfn_atom[(size_t)(ao.first[c] + j2)] = aux[c].atom;
            setupLocalK(ao_atom, auxfn_atom, lk_group_of, lk_ngroups, opt.k_blocks == "atom");
        }
    }
    return true;
}

namespace {
std::shared_ptr<RIJK::ColCompact> makeColCompactTables(const std::vector<std::pair<int, int>>& kept, const std::vector<int>& first,
                                                        const std::vector<int>& width, const std::vector<unsigned char>& colnz, int n,
                                                        bool band_blocks, const std::vector<int>* shell_unit, const std::vector<int>* shell_sub)
{
    auto cc = std::make_shared<RIJK::ColCompact>();
    cc->n = n;
    cc->np = (Eigen::Index)n * (n + 1) / 2;
    const int nshell = (int)first.size();
    // nodes of the ordering graph: the shells (default), or the units of shell_unit (local RI-K: atom groups stay together)
    int nsh = nshell;
    if (shell_unit) {
        nsh = 0;
        for (int u : *shell_unit) nsh = std::max(nsh, u + 1);
    }
    // 1. Shell order: reverse Cuthill-McKee on the graph of kept shell pairs (George, Liu, Computer Solution of Large
    //    Sparse Positive Definite Systems, 1981, ch. 4). Per connected component: start at a pseudo-peripheral shell (the
    //    lowest-degree shell of the last level of a breadth-first search, twice), breadth-first with the neighbours in
    //    order of (degree, index), then the whole order reversed. Deterministic.
    std::vector<std::vector<int>> adj(nsh);
    if (shell_unit) {
        for (const std::pair<int, int>& ab : kept) {
            const int ua = (*shell_unit)[(size_t)ab.first], ub = (*shell_unit)[(size_t)ab.second];
            if (ua != ub) {
                adj[ua].push_back(ub);
                adj[ub].push_back(ua);
            }
        }
        for (std::vector<int>& a : adj) {
            std::sort(a.begin(), a.end());
            a.erase(std::unique(a.begin(), a.end()), a.end());
        }
    } else
        for (const std::pair<int, int>& ab : kept)
            if (ab.first != ab.second) {
                adj[ab.first].push_back(ab.second);
                adj[ab.second].push_back(ab.first);
            }
    for (std::vector<int>& a : adj)
        std::sort(a.begin(), a.end(), [&](int x, int y) { return adj[x].size() != adj[y].size() ? adj[x].size() < adj[y].size() : x < y; });
    std::vector<char> seen(nsh, 0);
    std::vector<int> order, level(nsh, 0);
    auto bfs = [&](int start, std::vector<int>& out, std::vector<char>& mark) {
        size_t head = out.size();
        out.push_back(start);
        mark[start] = 1;
        level[start] = 0;
        while (head < out.size()) {
            const int u = out[head++];
            for (int v : adj[u])
                if (!mark[v]) {
                    mark[v] = 1;
                    level[v] = level[u] + 1;
                    out.push_back(v);
                }
        }
    };
    for (;;) {
        int start = -1;
        for (int A = 0; A < nsh; ++A)
            if (!seen[A] && (start < 0 || adj[A].size() < adj[start].size())) start = A;
        if (start < 0) break;
        for (int it = 0; it < 2; ++it) {
            std::vector<char> mark = seen;
            std::vector<int> tmp;
            bfs(start, tmp, mark);
            int far = tmp.back();
            for (int v : tmp)
                if (level[v] == level[tmp.back()] && (adj[v].size() < adj[far].size() || (adj[v].size() == adj[far].size() && v < far))) far = v;
            start = far;
        }
        bfs(start, order, seen);
    }
    std::reverse(order.begin(), order.end());
    if (shell_unit) {
        // units -> their shells, ordered by reach (the number of functions the shell forms a kept pair with), so that the
        // rows of a unit with similar column sets are neighbours (the row sub-blocks of the local RI-K, section 4g)
        std::vector<long> reach((size_t)nshell, 0);
        for (const std::pair<int, int>& ab : kept) {
            reach[(size_t)ab.first] += width[(size_t)ab.second];
            if (ab.first != ab.second) reach[(size_t)ab.second] += width[(size_t)ab.first];
        }
        std::vector<std::vector<int>> members((size_t)nsh);
        for (int A = 0; A < nshell; ++A) members[(size_t)(*shell_unit)[(size_t)A]].push_back(A);
        std::vector<int> shells;
        for (int u : order) {
            std::vector<int>& mb = members[(size_t)u];
            if (shell_sub)  // -qm.ri_k_blocks atom: the atoms of the unit in index order, by reach inside an atom
                std::stable_sort(mb.begin(), mb.end(), [&](int x, int y) {
                    const int sx = (*shell_sub)[(size_t)x], sy = (*shell_sub)[(size_t)y];
                    return sx != sy ? sx < sy : reach[(size_t)x] < reach[(size_t)y];
                });
            else
                std::stable_sort(mb.begin(), mb.end(), [&](int x, int y) { return reach[(size_t)x] < reach[(size_t)y]; });
            shells.insert(shells.end(), mb.begin(), mb.end());
        }
        order.swap(shells);
    }
    // 2. Kernel order of the functions; row blocks = runs of whole shells with at least kBlockRows functions
    cc->perm.assign((size_t)n, -1);
    cc->iperm.assign((size_t)n, -1);
    int cc_last_shell = 0;
    std::vector<int> bstart{ 0 };
    // row_unit (local RI-K only): rank of the unit of each kernel row; the units are contiguous in kernel order
    std::vector<int> row_unit(shell_unit ? (size_t)n : 0), unit_row0;
    int mu = 0;
    for (int A : order) {
        if (shell_unit && (unit_row0.empty() || (*shell_unit)[(size_t)A] != (*shell_unit)[(size_t)cc_last_shell])) unit_row0.push_back(mu);
        cc_last_shell = A;
        for (int a = 0; a < width[A]; ++a) {
            if (shell_unit) row_unit[(size_t)mu] = (int)unit_row0.size() - 1;
            cc->perm[first[A] + a] = mu;
            cc->iperm[mu++] = first[A] + a;
        }
        if (mu - bstart.back() >= kBlockRows) bstart.push_back(mu);
    }
    unit_row0.push_back(n);
    bool covered = mu == n;
    for (int m = 0; m < n && covered; ++m) covered = cc->perm[m] >= 0;
    if (!covered) throw std::logic_error("RI column-compact: the orbital shells do not cover the active basis");
    if (bstart.back() != n) bstart.push_back(n);
    // 3. Non-zero mask in kernel order (lower triangle), runs per kernel row
    std::vector<unsigned char> nzk((size_t)cc->np, 0);
    for (int m = 0; m < n; ++m)
        for (int k = 0; k <= m; ++k)
            if (colnz[(size_t)m * (m + 1) / 2 + k]) nzk[(size_t)pairIndex(cc->perm[m], cc->perm[k])] = 1;
    cc->runptr.assign((size_t)n + 1, 0);
    if (!shell_unit) {
        for (int row = 0; row < n; ++row) {
            const unsigned char* nz = nzk.data() + (size_t)row * (row + 1) / 2;
            for (int k = 0; k <= row;) {
                if (!nz[k]) {
                    ++k;
                    continue;
                }
                const int k0 = k;
                while (k <= row && nz[k]) {
                    const int a = cc->iperm[row], b = cc->iperm[k];
                    cc->cm.push_back(std::max(a, b));
                    cc->ck.push_back(std::min(a, b));
                    ++k;
                }
                cc->run_k.push_back(k0);
                cc->run_len.push_back(k - k0);
                cc->run_src.push_back(cc->nnz);
                cc->nnz += k - k0;
            }
            cc->runptr[(size_t)row + 1] = (int)cc->run_k.size();
        }
    } else {
        // Local RI-K (Claude Generated, Nov 22 2026; docs/QM_RI_LOCALK_2026-11.md section 12): the same runs, cut at the
        // unit boundaries, and the compact columns in TILE order: all stored elements (rows of unit U, columns of unit
        // V <= U) are contiguous, row by row, U ascending, then V ascending. The local kernel reads the elements of a
        // tile twice (as the lower part of the rows of U and as the upper part of the rows of V); in tile order both
        // are short contiguous reads instead of one piece per row at the distance of a whole row. Every consumer
        // reads through run_src or (cm, ck), so the order is free; the values of the tensor are the same.
        for (int row = 0; row < n; ++row) {
            const unsigned char* nz = nzk.data() + (size_t)row * (row + 1) / 2;
            for (int k = 0; k <= row;) {
                if (!nz[k]) {
                    ++k;
                    continue;
                }
                const int k0 = k;
                while (k <= row && nz[k] && row_unit[(size_t)k] == row_unit[(size_t)k0]) ++k;
                cc->run_k.push_back(k0);
                cc->run_len.push_back(k - k0);
                cc->run_src.push_back(0);
            }
            cc->runptr[(size_t)row + 1] = (int)cc->run_k.size();
        }
        std::vector<int> cur((size_t)n);
        for (int U = 0; U + 1 < (int)unit_row0.size(); ++U) {
            const int u0 = unit_row0[(size_t)U], u1 = unit_row0[(size_t)U + 1];
            for (int row = u0; row < u1; ++row) cur[(size_t)row] = cc->runptr[(size_t)row];
            for (int V = 0; V <= U; ++V)
                for (int row = u0; row < u1; ++row)
                    for (int& t = cur[(size_t)row]; t < cc->runptr[(size_t)row + 1] && row_unit[(size_t)cc->run_k[(size_t)t]] == V; ++t) {
                        cc->run_src[(size_t)t] = cc->nnz;
                        cc->nnz += cc->run_len[(size_t)t];
                    }
        }
        cc->cm.resize((size_t)cc->nnz);
        cc->ck.resize((size_t)cc->nnz);
        for (int row = 0; row < n; ++row)
            for (int t = cc->runptr[(size_t)row]; t < cc->runptr[(size_t)row + 1]; ++t)
                for (int j = 0; j < cc->run_len[(size_t)t]; ++j) {
                    const int a = cc->iperm[(size_t)row], b = cc->iperm[(size_t)(cc->run_k[(size_t)t] + j)];
                    cc->cm[(size_t)(cc->run_src[(size_t)t] + j)] = std::max(a, b);
                    cc->ck[(size_t)(cc->run_src[(size_t)t] + j)] = std::min(a, b);
                }
    }
    // 3b. -qm.ri_row_blocks band (Claude Generated, Nov 20 2026; docs/QM_RI_RANKUPDATE_2026-11.md): the fixed blocks mix rows
    //     with a short band (tight shells) and rows with a long one (diffuse shells); the block is staged from the
    //     smallest band start of its rows, so the short rows carry exact zeros (C32H66/def2-SVP: 1.68 multiplied
    //     elements per useful one, the per-row limit is 1.10). The cuts are chosen instead by dynamic programming over
    //     the row index: minimise  sum over blocks of [ kc w + h w + kBandBlockCost ]  (kc w + h w = the elements the
    //     two GEMMs of a block multiply, h = m0 - klo, kc = h + w; the constant stands for the per-block overhead and
    //     for the lower GEMM rate of thin blocks) with kBandMinRows <= w <= kBandMaxRows. Blocks need not end at a
    //     shell boundary: the kernel only needs contiguous rows. Measured: constants 200-500 and minimum widths 8-12
    //     are within the noise of each other, 4 rows and constants above 3000 are slower.
    if (band_blocks && n > 0) {
        constexpr int kBandMinRows = 12, kBandMaxRows = 96;
        constexpr double kBandBlockCost = 500.0;
        std::vector<int> klo_row((size_t)n);
        for (int m = 0; m < n; ++m) klo_row[m] = cc->runptr[m] < cc->runptr[m + 1] ? cc->run_k[cc->runptr[m]] : m;
        const double inf = std::numeric_limits<double>::max();
        std::vector<double> best((size_t)n + 1, inf);
        std::vector<int> prev((size_t)n + 1, 0);
        best[0] = 0.0;
        for (int m1 = 1; m1 <= n; ++m1) {
            int kl = n;
            for (int m0 = m1 - 1; m0 >= std::max(0, m1 - kBandMaxRows); --m0) {
                kl = std::min(kl, klo_row[m0]);
                const int w = m1 - m0;
                if (best[m0] == inf || (w < kBandMinRows && !(m0 == 0 && m1 == n))) continue;
                const double c = best[m0] + (double)(m1 - kl) * w + (double)(m0 - kl) * w + kBandBlockCost;
                if (c < best[m1]) {
                    best[m1] = c;
                    prev[m1] = m0;
                }
            }
        }
        if (best[n] != inf) {  // always reachable (n < kBandMinRows: one block); otherwise the fixed blocks stay
            bstart.assign(1, n);
            while (bstart.back() > 0) bstart.push_back(prev[bstart.back()]);
            std::reverse(bstart.begin(), bstart.end());
        }
    }
    // 4. Row blocks: the band start klo of each
    double staged = 0.0;
    for (size_t bi = 0; bi + 1 < bstart.size(); ++bi) {
        RIJK::ColCompact::Block b;
        b.m0 = bstart[bi];
        b.w = bstart[bi + 1] - b.m0;
        b.klo = b.m0;
        for (int m = b.m0; m < b.m0 + b.w; ++m)
            if (cc->runptr[m] < cc->runptr[m + 1]) b.klo = std::min(b.klo, cc->run_k[cc->runptr[m]]);
        const Eigen::Index kc = b.m0 + b.w - b.klo;
        cc->max_a = std::max(cc->max_a, kc * b.w);
        staged += (double)kc * b.w;
        cc->blocks.push_back(b);
    }
    cc->fill = cc->nnz > 0 ? staged / (double)cc->nnz : 0.0;
    cc->band_blocks = band_blocks;
    return cc;
}
}  // namespace

double RIJK::colCompactFraction() const { return m_cc ? (double)m_cc->nnz / (double)m_cc->np : 1.0; }

// Device upload of the column-compact tensor (Claude Generated, Nov 2026, -qm.gpu_ri_kernel compact;
// docs/QM_RI_GPU_2026-11.md): the tables the CUDA band kernel needs, read from ColCompact without touching m_Tc.
bool RIJK::compactLayout(std::vector<int>& col_mu, std::vector<int>& col_kappa, std::vector<int>& perm) const
{
    if (!m_cc) return false;
    const ColCompact& cc = *m_cc;
    col_mu.resize((size_t)cc.nnz);
    col_kappa.resize((size_t)cc.nnz);
    for (Eigen::Index c = 0; c < cc.nnz; ++c) {
        const int a = cc.perm[cc.cm[c]], b = cc.perm[cc.ck[c]];
        col_mu[(size_t)c] = std::max(a, b);
        col_kappa[(size_t)c] = std::min(a, b);
    }
    perm = cc.perm;
    return true;
}

void RIJK::compactWeights(const Matrix& P, std::vector<double>& w) const
{
    const ColCompact& cc = *m_cc;
    w.resize((size_t)cc.nnz);
    for (Eigen::Index c = 0; c < cc.nnz; ++c) {
        const int m = cc.cm[c], k = cc.ck[c];
        w[(size_t)c] = m == k ? P(m, m) : P(m, k) + P(k, m);
    }
}

void RIJK::compactUnpackSymmetric(const double* Jc, Matrix& J) const
{
    const ColCompact& cc = *m_cc;
    J = Matrix::Zero(m_n, m_n);
    for (Eigen::Index c = 0; c < cc.nnz; ++c) {
        const int m = cc.cm[c], k = cc.ck[c];
        J(m, k) = Jc[c];
        J(k, m) = Jc[c];
    }
}

void RIJK::unpackRow(int Q, double* full) const
{
    if (!m_cc) {
        unpackSymmetric(m_T.data() + (size_t)Q * m_T.cols(), m_n, full);
        return;
    }
    // column-compact (Claude Generated, Nov 19 2026): the stored pairs into the zeroed block, both halves
    const ColCompact& cc = *m_cc;
    const int n = m_n;
    const double* c = m_Tc.data() + (size_t)Q * cc.nnz;
    std::fill_n(full, (size_t)n * n, 0.0);
    for (Eigen::Index i = 0; i < cc.nnz; ++i) {
        full[(size_t)cc.cm[i] * n + cc.ck[i]] = c[i];
        full[(size_t)cc.ck[i] * n + cc.cm[i]] = c[i];
    }
}

const Matrix& RIJK::tensor() const
{
    if (m_cc) expandColCompact();
    return m_T;
}

/// Column-compact -> packed (Claude Generated, Nov 19 2026): for a consumer that reads tensor() directly (device upload).
/// Both tensors exist during the copy; above max_memory_mb this throws instead of swapping.
void RIJK::expandColCompact() const
{
    static std::mutex mx;
    std::lock_guard<std::mutex> lock(mx);
    if (!m_cc) return;
    const ColCompact& cc = *m_cc;
    const Eigen::Index np = cc.np, nnz = cc.nnz;
    const int rows = (int)m_Tc.rows(), threads = std::max(1, m_opt.threads);
    const double both_mb = (double)rows * (double)(np + nnz) * 8.0 / 1.0e6;
    if (both_mb > m_opt.max_memory_mb)
        throw std::runtime_error(fmt::format("RI: expanding the column-compact tensor to the packed layout needs {:.0f} MB (both copies), above "
                                             "-qm.ri_max_memory_mb {:g}; run with -qm.ri_colcompact false", both_mb, m_opt.max_memory_mb));
    Matrix T(rows, np);
#pragma omp parallel for schedule(static) num_threads(threads)
    for (int Q = 0; Q < rows; ++Q) {
        std::fill_n(T.data() + (size_t)Q * np, (size_t)np, 0.0);
        cc.scatterRow(m_Tc.data() + (size_t)Q * nnz, T.data() + (size_t)Q * np);
    }
    m_T.swap(T);
    Matrix().swap(m_Tc);
    m_cc.reset();
    if (CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::info(fmt::format("QM: RI column-compact tensor expanded to the packed layout ({:.1f} MB) for a consumer of tensor()",
                                        (double)rows * np * 8.0 / 1.0e6));
}

// ---------------------------------------------------------------------------------
// 4e. Q-index compression of the fitted RI-JK tensor (Claude Generated, Nov 2026, -qm.ri_qcomp_threshold > 0, an
//     APPROXIMATION; measurements in docs/QM_RI_QCOMP_2026-11.md)
//     INACTIVE (2026-11): measured not beneficial, switch -qm.ri_qcomp_threshold (default 0 = off). Kept in the tree
//     for transparency and reproduction of the measurement only: def2-universal-JKFIT leaves 0-3 % of the rows to drop
//     at ~1e-7 Eh, and the Gram matrix plus projection cost 4-7x the dense setup.
// ---------------------------------------------------------------------------------
//
// B' = U_k^T B with U_k the eigenvectors of the Gram matrix M = B W B^T (W = 2 for the off-diagonal packed pairs, so M
// is the full-matrix Frobenius Gram of the rows) whose eigenvalues exceed the threshold. (mn|ls)' = B^T U_k U_k^T B is
// a Coulomb-metric fit in a subspace of the auxiliary space: positive semidefinite and below the RI integrals, so the
// J energy stays a lower bound (Dunlap's robust-fit argument applied to the subspace); the builds see k < naux rows.
// Determinism: per-thread Gram parts over fixed column chunks, static schedule, summed in thread order (bitwise for a
// fixed thread count; another thread count changes M by rounding only).
void RIJK::qcompProject(int threads, std::string& info)
{
    const auto tq = std::chrono::steady_clock::now();
    const double qthr = m_opt.qcomp_threshold;
    const int n = m_n, N = m_nfit;
    const Eigen::Index npc = m_T.cols();
    curcuma::ScopedBlasThreads blas_guard(1);
    std::vector<double> wq((size_t)npc, std::sqrt(2.0));
    for (int mm = 0; mm < n; ++mm) wq[(size_t)pairIndex(mm, mm)] = 1.0;
    const Eigen::Index cw = 2048;
    const Eigen::Index nch = (npc + cw - 1) / cw;
    std::vector<Eigen::MatrixXd> Mt(threads, Eigen::MatrixXd::Zero(N, N));
#pragma omp parallel for schedule(static) num_threads(threads)
    for (Eigen::Index c = 0; c < nch; ++c) {
#ifdef _OPENMP
        const int tid = omp_get_thread_num();
#else
        const int tid = 0;
#endif
        const Eigen::Index c0 = c * cw, w = std::min(cw, npc - c0);
        Eigen::MatrixXd blk = m_T.middleCols(c0, w);
        for (Eigen::Index j = 0; j < w; ++j) blk.col(j) *= wq[(size_t)(c0 + j)];
        Mt[tid].noalias() += blk * blk.transpose();
    }
    Eigen::MatrixXd M = Mt[0];
    for (int t = 1; t < threads; ++t) M += Mt[t];
    Mt.clear();
    const double t_gram = msSince(tq);
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(M);
    const double t_eig = msSince(tq) - t_gram;
    std::vector<int> keep;
    for (int kq = 0; kq < N; ++kq)
        if (es.eigenvalues()(kq) > qthr) keep.push_back(kq);
    Eigen::MatrixXd UkT((Eigen::Index)keep.size(), (Eigen::Index)N);
    for (size_t kq = 0; kq < keep.size(); ++kq) UkT.row(kq) = es.eigenvectors().col(keep[kq]).transpose();
    Matrix Bc;
    leftMultiplyRows(UkT, m_T, Bc, threads);
    m_T.swap(Bc);
    m_nfit = (int)keep.size();
    m_qcomp_k = m_nfit;
    info = fmt::format("Q-index compression (threshold {:.1e}, INACTIVE experiment): {} of {} fit rows kept ({:.3f}x fewer), smallest Gram "
                       "eigenvalue {:.3e}; Gram {:.0f} ms, eigendecomposition {:.0f} ms, projection {:.0f} ms",
                       qthr, m_nfit, N, m_nfit > 0 ? (double)N / m_nfit : 0.0, es.eigenvalues()(0), t_gram, t_eig,
                       msSince(tq) - t_gram - t_eig);
}

RIJK::~RIJK() = default;

Eigen::VectorXd RIJK::fitCoefficients(const Eigen::VectorXd& g) const
{
    if (m_L.size()) {
        Eigen::VectorXd y = m_L.triangularView<Eigen::Lower>().solve(g);
        return m_L.transpose().triangularView<Eigen::Upper>().solve(y);
    }
    if (m_U.size()) return m_U * (m_w.cwiseInverse().asDiagonal() * (m_U.transpose() * g));
    return g;  // mode jk: the tensor already carries the metric (B), c = B . D
}

// Claude Generated (Oct 2026, RI-MP2): the same metric factor as the jk setup applies to the
// n^2 columns, here applied to the (usually much shorter) transformed rows.
void RIJK::fitRows(Matrix& X) const
{
    if (!storedFP64()) throw std::logic_error("RIJK::fitRows: needs the stored FP64 tensor (ri_storage " + storageUsed() + ")");
    if (m_opt.mode == "jk") return;  // tensor already fitted
    const int threads = std::max(1, m_opt.threads);
    if (m_L.size()) {
        lowerSolveRows(m_L, X, threads);
        return;
    }
    if (m_U.size()) {
        const Eigen::MatrixXd F = m_w.cwiseSqrt().cwiseInverse().asDiagonal() * m_U.transpose();
        Matrix out;
        leftMultiplyRows(F, X, out, threads);
        X.swap(out);
    }
}

Matrix RIJK::coulomb(const Matrix& P) const
{
    if (m_batched || !m_T32.empty()) {  // Claude Generated (Oct 2026): no FP64 tensor in memory
        Matrix J;
        if (m_batched)
            buildBatched(P, J, nullptr, nullptr);
        else
            buildFP32(P, J, nullptr, nullptr);
        return J;
    }
    if (m_sp) {  // Claude Generated (Nov 2026): g_Q = sum over the kept tiles of B^Q_mn P_mn, then J = sum_Q g_Q B^Q
        const SparseTensor& sp = *m_sp;
        const int ng = (int)sp.grow0.size(), threads = std::max(1, m_opt.threads);
        std::vector<double> g((size_t)m_nfit, 0.0);
        const Eigen::MatrixXd Pc(P);
#pragma omp parallel for schedule(dynamic) num_threads(threads)
        for (int gi = 0; gi < ng; ++gi) {
            const int R = sp.grow1[gi] - sp.grow0[gi];
            for (int I = 0; I < sp.ntile; ++I) {
                const SparseTensor::RowTile& rt = sp.rt[gi][I];
                const int fI = sp.tfirst[I], wI = sp.twidth[I];
                for (size_t j = 0; j < rt.J.size(); ++j) {
                    const int Jt = rt.J[j], fJ = sp.tfirst[Jt], wJ = sp.twidth[Jt];
                    // weight of a stored element: P_mk (+ P_km for an off-diagonal tile, whose mirror is not stored)
                    Eigen::MatrixXd W = Pc.block(fI, fJ, wI, wJ);
                    if (Jt != I) W += Pc.block(fJ, fI, wJ, wI).transpose();
                    for (int q = 0; q < R; ++q) {
                        const double* t = rt.v.data() + (size_t)q * wI * rt.wsum + rt.col[j];
                        double s = 0.0;
                        for (int a = 0; a < wI; ++a)
                            for (int b = 0; b < wJ; ++b) s += t[(size_t)a * rt.wsum + b] * W(a, b);
                        g[(size_t)(sp.grow0[gi] + q)] += s;
                    }
                }
            }
        }
        Matrix J;
        sparseCoulombFromG(g, J);
        return J;
    }
    const int n = m_n, threads = std::max(1, m_opt.threads);
    std::vector<double> Pw;  // packed contraction weights (P_mm, P_mk + P_km)
    packContractionWeights(P, Pw);
    // Column-compact storage (Nov 19 2026): the same sums over the stored columns (the others are exactly zero)
    const ColCompact* cc = m_cc.get();
    const Eigen::Index ncol = cc ? cc->nnz : npair();
    const double* Td = cc ? m_Tc.data() : m_T.data();
    if (cc) {
        std::vector<double> wc((size_t)ncol);
        cc->gatherRow(Pw.data(), wc.data());
        Pw.swap(wc);
    }
    // g_Q = sum_mn T_Q,mn P_mn (one dot product per row). Rows of the tensor, not m_nfit: in mode j
    // with the eigen metric the tensor keeps all naux rows while m_nfit counts the kept eigenvalues
    // (fixed Oct 2026; before, a dropped eigenvalue in mode j read past g).
    const int rows = tensorRows();
    Eigen::VectorXd g(rows);
#pragma omp parallel for schedule(static) num_threads(threads)
    for (int Q = 0; Q < rows; ++Q) {
        const double* t = Td + (size_t)Q * ncol;
        double s = 0.0;
        for (Eigen::Index k = 0; k < ncol; ++k) s += t[k] * Pw[k];
        g(Q) = s;
    }
    const Eigen::VectorXd c = fitCoefficients(g);
    // J_p = sum_Q c_Q T_Q,p over the packed pairs (column chunks in parallel, Q summed in order), then unpacked
    std::vector<double> Jp((size_t)ncol);
    const Eigen::Index chunk = 1024, nchunks = (ncol + chunk - 1) / chunk;
#pragma omp parallel for schedule(static) num_threads(threads)
    for (Eigen::Index b = 0; b < nchunks; ++b) {
        const Eigen::Index c0 = b * chunk, w = std::min(chunk, ncol - c0);
        double* out = Jp.data() + c0;
        for (Eigen::Index k = 0; k < w; ++k) out[k] = 0.0;
        for (int Q = 0; Q < rows; ++Q) {
            const double cq = c(Q);
            const double* t = Td + (size_t)Q * ncol + c0;
            for (Eigen::Index k = 0; k < w; ++k) out[k] += cq * t[k];
        }
    }
    if (cc) {
        std::vector<double> Jfull((size_t)npair(), 0.0);
        cc->scatterRow(Jp.data(), Jfull.data());
        Jp.swap(Jfull);
    }
    Matrix J(n, n);
    unpackSymmetric(Jp.data(), n, J.data());
    return J;
}

void RIJK::factorDensity(const Matrix& P, Eigen::MatrixXd& V, int& npos)
{
    const Eigen::MatrixXd Pc(P);
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(Pc);
    const Eigen::VectorXd& w = es.eigenvalues();
    const double wmax = w.cwiseAbs().maxCoeff();
    std::vector<int> pos, neg;
    for (int k = 0; k < w.size(); ++k) {
        if (std::abs(w(k)) <= 1.0e-13 * wmax) continue;
        (w(k) > 0.0 ? pos : neg).push_back(k);
    }
    V.resize(Pc.rows(), (Eigen::Index)(pos.size() + neg.size()));
    int col = 0;
    for (int k : pos) V.col(col++) = es.eigenvectors().col(k) * std::sqrt(w(k));
    for (int k : neg) V.col(col++) = es.eigenvectors().col(k) * std::sqrt(-w(k));
    npos = (int)pos.size();
}

void RIJK::build(const Matrix& P, Matrix& J, Matrix* K, const Eigen::MatrixXd* Vocc) const
{
    if (!K) {
        J = coulomb(P);
        return;
    }
    if (m_opt.mode != "jk") throw std::logic_error("RIJK::build: exchange needs mode jk");
    if (m_batched) {  // Claude Generated (Oct 2026): recomputed integrals, K from Y = T V
        buildBatched(P, J, K, Vocc);
        return;
    }
    if (!m_T32.empty()) {  // Claude Generated (Oct 2026): FP32 tensor, FP32 GEMM/SYRK, FP64 accumulation
        buildFP32(P, J, K, Vocc);
        return;
    }
    const int n = m_n, threads = std::max(1, m_opt.threads);
    // Density factor P = V S V^T: the occupied orbitals (V = sqrt(2) C_occ, all signs +, given by the caller
    // when P = 2 C_occ C_occ^T exactly) or the eigen-factorisation of P (n^3 on the host).
    Eigen::MatrixXd Vown;
    const Eigen::MatrixXd* Vp = Vocc;
    int npos = 0;
    if (Vp && Vp->rows() == n && Vp->cols() > 0) {
        npos = (int)Vp->cols();
    } else {
        const auto tf = std::chrono::steady_clock::now();
        factorDensity(P, Vown, npos);
        m_factor_ms += msSince(tf);
        Vp = &Vown;
    }
    const Eigen::MatrixXd& V = *Vp;
    // -qm.ri_k_local (Claude Generated, Nov 21 2026; section 4g): only for a build that comes with the orbital factor of
    // its density and only while the SCF loop allows it; every other build is the dense kernel below.
    if (m_lk) m_lk->last_local = false;  // Nov 22 2026 (-qm.ri_k_polish): set by the local kernel only
    if (m_lk && m_lk->allow && Vp == Vocc && buildLocalK(P, V, J, *K)) return;
    if (m_sp) {  // -qm.ri_sparse_threshold (Claude Generated, Nov 2026): kept tiles only (section 4c)
        // INACTIVE (2026-11): measured not beneficial, switch -qm.ri_occ_threshold (docs/QM_RI_OCCK_2026-11.md; section 4d).
        // Indefinite P: buildSparse.
        if (m_opt.occ_threshold > 0.0 && buildOccK(P, npos, (int)V.cols(), J, *K)) return;
        buildSparse(V, npos, J, *K);
        return;
    }
    // -qm.ri_kernel blocked (Claude Generated, Nov 2026): same J and K, other loop order (buildStoredBlocked).
    // CURCUMA_QM_RI_KERNEL_CHECK=1 also runs the classic loop below once per setup and prints the difference.
    bool kernel_check = false;
    Matrix Jb, Kb;
    if (m_opt.kernel == "blocked") {
        // A setup with -qm.ri_k_local (Nov 23 2026, section 4g): its dense builds take the staged X step of the local kernel
        if (localKDenseUsed())
            localKDense(P, V, npos, Jb, Kb, nullptr);
        else
            buildStoredBlocked(V, npos, Jb, Kb);
        // CURCUMA_QM_RI_KERNEL_HASH=1 (Claude Generated, Nov 8 2026): FNV-1a hash of the bytes of J and K of the first build
        // of this setup, to compare runs bitwise (thread counts, schedules) without printing the matrices.
        if (const char* hs = std::getenv("CURCUMA_QM_RI_KERNEL_HASH"); hs && hs[0] == '1' && !m_kernel_hashed) {
            m_kernel_hashed = true;
            auto fnv = [](const Matrix& M) {
                const unsigned char* p = reinterpret_cast<const unsigned char*>(M.data());
                unsigned long long h = 1469598103934665603ULL;
                for (size_t i = 0; i < (size_t)M.size() * sizeof(double); ++i) h = (h ^ p[i]) * 1099511628211ULL;
                return h;
            };
            // Inputs of the build (Nov 19 2026): the density, its factor and the fitted tensor, to tell a kernel difference
            // from a difference that was already in the inputs (the density of a threaded eigensolver, the tensor).
            auto fnvb = [](const void* d, size_t bytes) {
                const unsigned char* p = static_cast<const unsigned char*>(d);
                unsigned long long h = 1469598103934665603ULL;
                for (size_t i = 0; i < bytes; ++i) h = (h ^ p[i]) * 1099511628211ULL;
                return h;
            };
            CurcumaLogger::result(fmt::format("QM RI kernel hash: n={} nfit={} r={} J={:016x} K={:016x}", n, m_nfit, (int)V.cols(), fnv(Jb), fnv(Kb)));
            CurcumaLogger::result(fmt::format("QM RI kernel hash inputs: P={:016x} V={:016x} B={:016x}", fnv(P),
                                              fnvb(V.data(), (size_t)V.size() * sizeof(double)),
                                              m_cc ? fnvb(m_Tc.data(), (size_t)m_Tc.size() * sizeof(double))
                                                   : fnvb(m_T.data(), (size_t)m_T.size() * sizeof(double))));
        }
        const char* chk = std::getenv("CURCUMA_QM_RI_KERNEL_CHECK");
        kernel_check = !m_kernel_checked && chk && chk[0] == '1';
        if (!kernel_check) {
            J = Jb;
            *K = Kb;
            return;
        }
        m_kernel_checked = true;
    }
    const int r = (int)V.cols(), nneg = r - npos;
    // One pass over B for J and K (Claude Generated, Oct 2026; before: J = coulomb(P), two more passes over the
    // naux x n^2 tensor, then K). Per batch of nq fit rows, per row q:
    //   X^q = B^q V   (n x r; B^q is stored as its packed lower triangle, copied into a full-storage buffer of
    //                  which only the triangle is valid, and multiplied as a symmetric matrix, dsymm)
    //   g_q = Tr(B^q P) = sum_k s_k v_k . X^q_{:,k}      (the Coulomb fit coefficient; mode jk: c = g)
    //   J_p += g_q B^q_p                                 (packed, while B^q is still in cache)
    // X^q is row block q of Y (nq n x r, column-major), then
    //   K  += Y+ Y+^T - Y- Y-^T                          (rank updates, dsyrk; the first npos columns of Y
    //                                                     read as one column-major n x (nq npos) matrix are
    //                                                     [.. (X^q)_{:,k} ..])
    // The same SYRK as the device (cuda/qm_gpu_ri.cu). Single-threaded BLAS calls, our own OpenMP over the
    // batches; per thread private packed J and lower-triangle K, batches statically distributed (deterministic
    // for a fixed thread count), summed in thread order. J equals coulomb(P) up to the summation order and the
    // eigenvalues factorDensity drops (|lambda| <= 1e-13 max|lambda|; none with the orbital factor).
    // Column-compact storage reaches this loop only for the kernel check: rows and J over the stored columns.
    const ColCompact* cc = m_cc.get();
    const Eigen::Index np = cc ? cc->nnz : npair();
    const double* Td = cc ? m_Tc.data() : m_T.data();
    const int nq = std::clamp(512 / std::max(1, r) + 1, 1, 64);  // SYRK depth nq * r >= 512
    const int nbatch = (m_nfit + nq - 1) / nq;
    std::vector<Eigen::MatrixXd> Kt(threads);
    std::vector<std::vector<double>> Jt(threads);
#pragma omp parallel num_threads(threads)
    {
#ifdef _OPENMP
        const int tid = omp_get_thread_num();
#else
        const int tid = 0;
#endif
        Eigen::MatrixXd& Kl = Kt[tid];
        std::vector<double>& Jl = Jt[tid];
        Kl = Eigen::MatrixXd::Zero(n, n);
        Jl.assign((size_t)np, 0.0);
        Eigen::MatrixXd Y, F = Eigen::MatrixXd::Zero(n, n);  // only the upper triangle is ever written/read
#pragma omp for schedule(static)
        for (int b = 0; b < nbatch; ++b) {
            const int Q0 = b * nq, cnt = std::min(nq, m_nfit - Q0);
            Y.resize((Eigen::Index)cnt * n, r);
            for (int q = 0; q < cnt; ++q) {
                const double* tq = Td + (size_t)(Q0 + q) * np;
                // column-major F(k, m) = B^q_mk for k <= m: the upper triangle of F holds the packed rows
                if (cc)
                    unpackRow(Q0 + q, F.data());  // the full symmetric block (only its upper triangle is read)
                else
                    for (int m = 0; m < n; ++m) std::memcpy(F.data() + (size_t)m * n, tq + (size_t)m * (m + 1) / 2, sizeof(double) * (size_t)(m + 1));
                Y.middleRows((Eigen::Index)q * n, n).noalias() = F.selfadjointView<Eigen::Upper>() * V;
                double g = 0.0;
                for (int k = 0; k < r; ++k) {
                    const double d = V.col(k).dot(Y.col(k).segment((Eigen::Index)q * n, n));
                    g += k < npos ? d : -d;
                }
                double* jl = Jl.data();
                for (Eigen::Index p = 0; p < np; ++p) jl[p] += g * tq[p];
            }
            if (npos > 0) {
                Eigen::Map<const Eigen::MatrixXd> Yp(Y.data(), n, (Eigen::Index)cnt * npos);
                Kl.selfadjointView<Eigen::Lower>().rankUpdate(Yp, 1.0);
            }
            if (nneg > 0) {
                Eigen::Map<const Eigen::MatrixXd> Yn(Y.data() + (size_t)cnt * n * npos, n, (Eigen::Index)cnt * nneg);
                Kl.selfadjointView<Eigen::Lower>().rankUpdate(Yn, -1.0);
            }
        }
    }
    Eigen::MatrixXd Ks = Eigen::MatrixXd::Zero(n, n);
    std::vector<double> Js((size_t)np, 0.0);
    for (int t = 0; t < threads; ++t) {
        if (Kt[t].size())
            for (int q = 0; q < n; ++q)
                for (int m = q; m < n; ++m) Ks(m, q) += Kt[t](m, q);
        if (!Jt[t].empty())
            for (Eigen::Index p = 0; p < np; ++p) Js[p] += Jt[t][p];
    }
    Matrix Kf(n, n), Jf(n, n);
    for (int q = 0; q < n; ++q)
        for (int m = q; m < n; ++m) {
            Kf(m, q) = Ks(m, q);
            Kf(q, m) = Ks(m, q);
        }
    if (cc) {
        std::vector<double> Jfull((size_t)npair(), 0.0);
        cc->scatterRow(Js.data(), Jfull.data());
        Js.swap(Jfull);
    }
    unpackSymmetric(Js.data(), n, Jf.data());
    if (kernel_check) {  // the result of the selected kernel (blocked) is returned
        CurcumaLogger::result(fmt::format("QM RI kernel check: n={} nfit={} r={} max|dJ|={:.3e} max|dK|={:.3e} max|J|={:.3e} max|K|={:.3e}", n,
                                          m_nfit, r, (Jb - Jf).cwiseAbs().maxCoeff(), (Kb - Kf).cwiseAbs().maxCoeff(),
                                          Jf.cwiseAbs().maxCoeff(), Kf.cwiseAbs().maxCoeff()));
        J = Jb;
        *K = Kb;
        return;
    }
    J = Jf;
    *K = Kf;
}

// ---------------------------------------------------------------------------------
// 4. (cont.) Blocked J/K kernel on the stored packed tensor (Claude Generated, Nov 2026, -qm.ri_kernel blocked, the
//    default since Nov 8 2026; measurements in docs/QM_RI_KERNEL_2026-11.md and docs/QM_RI_SPEED_2026-11.md)
// ---------------------------------------------------------------------------------
//
// The same quantities as the classic loop of build(), X^q = B^q V, g_q = sum_k s_k v_k . X^q_k, K = sum_q sum_k s_k
// X^q_k X^q_k^T, J = sum_q g_q B^q, in another order. Why: the classic loop copies each packed row into a full n x n
// buffer (larger than L2), MKL then packs that buffer again for the dsymm, and J_p += g_q B^q_p streams a thread-private
// n(n+1)/2 array once per fit row; at 24 threads that overhead dominated the build (docs/QM_EXCHANGE_BENCHMARK_2026-11.md).
//
// X^q per row block I = [m0, m1) of the lower triangle (rows m, B(m, 0..m) contiguous in the packed row):
//   A (column-major m1 x w, w = m1 - m0): A(k, i) = B(m0 + i, k) for k < m1; the upper half of the diagonal block
//   (k > m0 + i) is filled from its lower half. A is ~kBlockRows n doubles and stays in L2.
//   X[m0:m1, :]  = A^T V[0:m1, :]        (row block I and everything left of the diagonal, first write of these rows)
//   X[0:m0, :]  += A[0:m0, :] V[m0:m1, :] (the transposed half: column block I above the diagonal block)
// Every element B(m, k) enters X(m, :) and, for k < m, X(k, :) exactly once, as in the symmetric product.
// K: the classic SYRK per batch of nq rows (smaller batches than classic, nq r >= 256: measured slightly faster).
//
// Two thread schedules (-qm.ri_schedule, Nov 8 2026):
//   dynamic (default): the batches are taken in order by whichever thread is free (one atomic counter, so a P-core of a
//     hybrid CPU takes more of them than an E-core). The SYRK of batch b goes into slot s = b mod kSlots: a thread
//     holds slot s exclusively and waits (yield) until the slot has absorbed batch b - kSlots, so every slot sums its
//     batches in the fixed order b = s, s + kSlots, ...; the slots are then summed in slot order. K is therefore
//     bitwise independent of the thread count and of which thread ran which batch (J always was: one pass, Q in
//     order). Deadlock-free: the earliest unfinished batch never waits. Memory: kSlots n^2 doubles (C32H66/def2-SVP
//     0.31 GB beside the 8.7 GB tensor).
//   static: equal batch ranges per thread (omp for schedule(static)), one K per thread summed in thread order (the
//     code of Nov 6 2026, bitwise unchanged); reproducible only at a fixed thread count.
// J = B^T g in one pass after the K loop in both schedules.
namespace {
/// Monotonic seconds for the CURCUMA_QM_RI_PROFILE timers. Claude Generated (Nov 20 2026).
inline double profSeconds() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

/// X^q = B^q V for the fit rows [Q0, Q0 + cnt) into Y (row block q at Y.data() + q n, leading dimension cnt n) and
/// g_q = sum_k s_k v_k . X^q_k into g[q]. A: staging buffer of kBlockRows x n doubles. Claude Generated (Nov 2026).
void stageBatchBlocked(const double* T, Eigen::Index np, int n, const Eigen::MatrixXd& V, int npos, int Q0, int cnt,
                       Eigen::MatrixXd& Y, std::vector<double>& A, double* g)
{
    using OStride = Eigen::OuterStride<>;
    const int r = (int)V.cols();
    const Eigen::Index ldy = (Eigen::Index)cnt * n;
    Y.resize(ldy, r);
    for (int q = 0; q < cnt; ++q) {
        const double* tq = T + (size_t)(Q0 + q) * np;
        Eigen::Map<Eigen::MatrixXd, 0, OStride> X(Y.data() + (size_t)q * n, n, r, OStride(ldy));
        for (int m0 = 0; m0 < n; m0 += kBlockRows) {
            const int m1 = std::min(n, m0 + kBlockRows), w = m1 - m0;
            for (int i = 0; i < w; ++i) {
                const int m = m0 + i;
                std::memcpy(A.data() + (size_t)i * m1, tq + (size_t)m * (m + 1) / 2, sizeof(double) * (size_t)(m + 1));
            }
            for (int i = 0; i < w; ++i)
                for (int j = i + 1; j < w; ++j) A[(size_t)i * m1 + m0 + j] = A[(size_t)j * m1 + m0 + i];
            Eigen::Map<const Eigen::MatrixXd, 0, OStride> Ab(A.data(), m1, w, OStride(m1));
            X.middleRows(m0, w).noalias() = Ab.transpose() * V.topRows(m1);
            if (m0 > 0) X.topRows(m0).noalias() += Ab.topRows(m0) * V.middleRows(m0, w);
        }
        double gq = 0.0;
        for (int k = 0; k < r; ++k) {
            const double d = V.col(k).dot(X.col(k));
            gq += k < npos ? d : -d;
        }
        g[q] = gq;
    }
}

/// K_l += Y+ Y+^T - Y- Y-^T (lower triangle) for the staged batch. Claude Generated (Nov 2026).
/// tile > 0 (-qm.ri_rank_tile, Nov 20 2026; docs/QM_RI_RANKUPDATE_2026-11.md): the same update in column panels
/// J = [j0, j0 + w), w <= tile:  K[J, J] += Y[J, :] Y[J, :]^T (SYRK, lower)  and  K[j0 + w : n, J] += Y[j0 + w : n, :] Y[J, :]^T
/// (GEMM). Every element of the lower triangle receives the same k products as in the single SYRK; why it is faster
/// is a property of the BLAS (MKL 2026.0 at 24 threads: panels below 200 columns run 23-28 % faster in isolation than
/// the single dsyrk of n 778-1546, 8-9 % in the kernel; 200 and more are slower; Eigen's kernels gain too), measured,
/// not derived. tile = 0 or n <= tile: the single SYRK.
void rankUpdateBlocked(const Eigen::MatrixXd& Y, int n, int cnt, int npos, int nneg, Eigen::MatrixXd& Kl, int tile)
{
    if (tile > 0 && n > tile) {
        using OStride = Eigen::OuterStride<>;
        for (int part = 0; part < 2; ++part) {
            const Eigen::Index k = (Eigen::Index)cnt * (part == 0 ? npos : nneg);
            if (k == 0) continue;
            const double* y = Y.data() + (part == 0 ? (size_t)0 : (size_t)cnt * n * npos);  // n x k, leading dimension n
            const double sign = part == 0 ? 1.0 : -1.0;
            for (int j0 = 0; j0 < n; j0 += tile) {
                const int w = std::min(tile, n - j0), below = n - j0 - w;
                Eigen::Map<const Eigen::MatrixXd, 0, OStride> Yd(y + j0, w, k, OStride(n));
                Kl.block(j0, j0, w, w).selfadjointView<Eigen::Lower>().rankUpdate(Yd, sign);
                if (below > 0) {
                    Eigen::Map<const Eigen::MatrixXd, 0, OStride> Yb(y + j0 + w, below, k, OStride(n));
                    if (part == 0)
                        Kl.block(j0 + w, j0, below, w).noalias() += Yb * Yd.transpose();
                    else
                        Kl.block(j0 + w, j0, below, w).noalias() -= Yb * Yd.transpose();
                }
            }
        }
        return;
    }
    if (npos > 0) {
        Eigen::Map<const Eigen::MatrixXd> Yp(Y.data(), n, (Eigen::Index)cnt * npos);
        Kl.selfadjointView<Eigen::Lower>().rankUpdate(Yp, 1.0);
    }
    if (nneg > 0) {
        Eigen::Map<const Eigen::MatrixXd> Yn(Y.data() + (size_t)cnt * n * npos, n, (Eigen::Index)cnt * nneg);
        Kl.selfadjointView<Eigen::Lower>().rankUpdate(Yn, -1.0);
    }
}

/// stageBatchBlocked on the column-compact tensor (Claude Generated, Nov 19 2026; section 4f): the same X^q = B^q V and
/// g_q with each row block staged from its stored runs, on the band [klo, m0 + w) of the block instead of [0, m0 + w).
/// Everything is in kernel order (ColCompact::perm): V is the permuted density factor, X and Y come out in that order.
/// Tc: compact tensor (nnz columns); A: staging buffer of ColCompact::max_a doubles.
/// prof (CURCUMA_QM_RI_PROFILE=1 only, else null): thread seconds added to prof[0] staging copy, [1] the two GEMMs, [2] g.
void stageBatchCompact(const double* Tc, const RIJK::ColCompact& cc, const Eigen::MatrixXd& V, int npos, int Q0, int cnt,
                       Eigen::MatrixXd& Y, std::vector<double>& A, double* g, double* prof = nullptr)
{
    double tp = prof ? profSeconds() : 0.0;
    auto lap = [&](int i) {
        if (!prof) return;
        const double t = profSeconds();
        prof[i] += t - tp;
        tp = t;
    };
    using OStride = Eigen::OuterStride<>;
    const int n = cc.n, r = (int)V.cols();
    const Eigen::Index ldy = (Eigen::Index)cnt * n;
    Y.resize(ldy, r);
    for (int q = 0; q < cnt; ++q) {
        const double* tq = Tc + (size_t)(Q0 + q) * cc.nnz;
        Eigen::Map<Eigen::MatrixXd, 0, OStride> X(Y.data() + (size_t)q * n, n, r, OStride(ldy));
        for (const RIJK::ColCompact::Block& bl : cc.blocks) {
            const int m0 = bl.m0, w = bl.w, klo = bl.klo, h = m0 - klo, kc = h + w;
            std::fill_n(A.data(), (size_t)kc * w, 0.0);
            for (int i = 0; i < w; ++i) {
                double* ai = A.data() + (size_t)i * kc;  // column i of A: A(kappa - klo, i)
                for (int t = cc.runptr[m0 + i]; t < cc.runptr[m0 + i + 1]; ++t)
                    std::memcpy(ai + (cc.run_k[t] - klo), tq + cc.run_src[t], sizeof(double) * (size_t)cc.run_len[t]);
            }
            for (int i = 0; i < w; ++i)  // upper half of the diagonal block from its lower half
                for (int j = i + 1; j < w; ++j) A[(size_t)i * kc + h + j] = A[(size_t)j * kc + h + i];
            Eigen::Map<const Eigen::MatrixXd, 0, OStride> Ab(A.data(), kc, w, OStride(kc));
            lap(0);
            X.middleRows(m0, w).noalias() = Ab.transpose() * V.middleRows(klo, kc);
            if (h > 0) X.middleRows(klo, h).noalias() += Ab.topRows(h) * V.middleRows(m0, w);
            lap(1);
        }
        double gq = 0.0;
        for (int k = 0; k < r; ++k) {
            const double d = V.col(k).dot(X.col(k));
            gq += k < npos ? d : -d;
        }
        g[q] = gq;
        lap(2);
    }
}
}  // namespace

void RIJK::buildStoredBlocked(const Eigen::MatrixXd& V, int npos, Matrix& J, Matrix& K, LocalK* rec) const
{
    constexpr int kSlots = 64;  // dynamic schedule: accumulator slots, a constant so that the result is thread-count independent
    const int n = m_n, threads = std::max(1, m_opt.threads);
    const int r = (int)V.cols(), nneg = r - npos;
    const Eigen::Index np = npair();
    const int nq = std::clamp(256 / std::max(1, r) + 1, 2, 64);
    const int nbatch = (m_nfit + nq - 1) / nq;
    const bool dynamic = m_opt.schedule != "static";
    // Column-compact storage (Nov 19 2026, section 4f): the same loops, each row block staged from its stored columns.
    // Vk = V in kernel order (the compact tensor's orbital order); X, g and the K slots are formed in that order.
    const ColCompact* cc = m_cc.get();
    Eigen::MatrixXd Vk;
    if (cc) {
        Vk.resize(n, r);
#pragma omp parallel for schedule(static) num_threads(threads)
        for (int k = 0; k < r; ++k)
            for (int mu = 0; mu < n; ++mu) Vk(mu, k) = V(cc->iperm[mu], k);
    }
    const int nslot = dynamic ? std::min(kSlots, std::max(1, nbatch)) : threads;
    std::vector<Eigen::MatrixXd> Kt(nslot);
    std::vector<double> g((size_t)std::max(1, m_nfit), 0.0);  // every g_Q written exactly once, by the thread of its batch
    std::vector<std::atomic<int>> absorbed(dynamic ? nslot : 0);  // dynamic: batches summed into each slot so far
    for (auto& a : absorbed) a.store(0, std::memory_order_relaxed);
    std::atomic<int> next_batch{ 0 };
    const int tile = m_opt.rank_tile;  // -qm.ri_rank_tile (Nov 20 2026)
    // CURCUMA_QM_RI_PROFILE=1 (Claude Generated, Nov 20 2026; docs/QM_RI_RANKUPDATE_2026-11.md): per-build phase times and
    // flop counts of the dynamic schedule on stdout. Timers only, no numerical path depends on it.
    static const bool profile = [] {
        const char* e = std::getenv("CURCUMA_QM_RI_PROFILE");
        return e && e[0] == '1';
    }();
    const bool prof = profile && dynamic;
    std::vector<std::array<double, 6>> pt(prof ? (size_t)threads : 0, std::array<double, 6>{});  // copy, GEMM, g, wait, SYRK, zero
    const double tw0 = prof ? profSeconds() : 0.0;
#pragma omp parallel num_threads(threads)
    {
#ifdef _OPENMP
        const int tid = omp_get_thread_num();
#else
        const int tid = 0;
#endif
        Eigen::MatrixXd Y;
        std::vector<double> A(cc ? (size_t)cc->max_a : (size_t)std::min(kBlockRows, n) * n);
        if (dynamic) {
            double* pr = prof ? pt[(size_t)tid].data() : nullptr;
            const double tz = prof ? profSeconds() : 0.0;
#pragma omp for schedule(static)
            for (int s = 0; s < nslot; ++s) Kt[s] = Eigen::MatrixXd::Zero(n, n);  // zeroed in parallel, barrier before the batches
            if (pr) pr[5] = profSeconds() - tz;
            for (;;) {
                const int b = next_batch.fetch_add(1, std::memory_order_relaxed);
                if (b >= nbatch) break;
                const int Q0 = b * nq, cnt = std::min(nq, m_nfit - Q0);
                if (cc) {
                    stageBatchCompact(m_Tc.data(), *cc, Vk, npos, Q0, cnt, Y, A, g.data() + Q0, pr);
                    if (rec) rec->record(tid, Y, Q0, cnt);  // local RI-K selection build (section 4g); null otherwise
                } else {
                    const double ts = pr ? profSeconds() : 0.0;
                    stageBatchBlocked(m_T.data(), np, n, V, npos, Q0, cnt, Y, A, g.data() + Q0);
                    if (pr) pr[1] += profSeconds() - ts;  // packed kernel: copy, GEMMs and g in one number
                }
                const int s = b % nslot, k = b / nslot;
                const double ta = pr ? profSeconds() : 0.0;
                while (absorbed[s].load(std::memory_order_acquire) != k) std::this_thread::yield();
                const double tb = pr ? profSeconds() : 0.0;
                rankUpdateBlocked(Y, n, cnt, npos, nneg, Kt[s], tile);
                absorbed[s].store(k + 1, std::memory_order_release);
                if (pr) {
                    pr[3] += tb - ta;
                    pr[4] += profSeconds() - tb;
                }
            }
        } else {
            Eigen::MatrixXd& Kl = Kt[tid];
            Kl = Eigen::MatrixXd::Zero(n, n);
#pragma omp for schedule(static)
            for (int b = 0; b < nbatch; ++b) {
                const int Q0 = b * nq, cnt = std::min(nq, m_nfit - Q0);
                if (cc) {
                    stageBatchCompact(m_Tc.data(), *cc, Vk, npos, Q0, cnt, Y, A, g.data() + Q0);
                    if (rec) rec->record(tid, Y, Q0, cnt);
                } else
                    stageBatchBlocked(m_T.data(), np, n, V, npos, Q0, cnt, Y, A, g.data() + Q0);
                rankUpdateBlocked(Y, n, cnt, npos, nneg, Kl, tile);
            }
        }
    }
    const double tw1 = prof ? profSeconds() : 0.0;
    // K = sum over slots in slot order (dynamic: columns in parallel, each element summed sequentially; static: as before)
    Eigen::MatrixXd Ks = Eigen::MatrixXd::Zero(n, n);
    if (dynamic) {
#pragma omp parallel for schedule(static) num_threads(threads)
        for (int q = 0; q < n; ++q)
            for (int s = 0; s < nslot; ++s)
                for (int m = q; m < n; ++m) Ks(m, q) += Kt[s](m, q);
    } else {
        for (int t = 0; t < nslot; ++t)
            if (Kt[t].size())
                for (int q = 0; q < n; ++q)
                    for (int m = q; m < n; ++m) Ks(m, q) += Kt[t](m, q);
    }
    const double tw2 = prof ? profSeconds() : 0.0;
    // J_p = sum_Q g_Q B^Q_p: column chunks in parallel, Q summed in order (as coulomb()); independent of threads and schedule.
    // Fusing this contraction into the batches (J_s += g_q B^q right after the SYRK) was measured and dropped: the
    // read-modify-write of a full-length J per batch costs more than this pass (docs/QM_RI_SPEED_2026-11.md, item D).
    // Column-compact: the pass runs over the stored columns only; the others are exactly zero in B and so in J.
    const Eigen::Index ncj = cc ? cc->nnz : np;
    const double* Tj = cc ? m_Tc.data() : m_T.data();
    std::vector<double> Jp((size_t)ncj, 0.0);
    const Eigen::Index chunk = 1024, nchunks = (ncj + chunk - 1) / chunk;
#pragma omp parallel for schedule(static) num_threads(threads)
    for (Eigen::Index c = 0; c < nchunks; ++c) {
        const Eigen::Index c0 = c * chunk, cw = std::min(chunk, ncj - c0);
        double* out = Jp.data() + c0;
        for (int Q = 0; Q < m_nfit; ++Q) {
            const double gQ = g[(size_t)Q];
            const double* t = Tj + (size_t)Q * ncj + c0;
            for (Eigen::Index k = 0; k < cw; ++k) out[k] += gQ * t[k];
        }
    }
    if (cc) {
        std::vector<double> Jfull((size_t)np, 0.0);
        cc->scatterRow(Jp.data(), Jfull.data());
        Jp.swap(Jfull);
    }
    K.resize(n, n);
    if (cc) {  // Ks is in kernel order: back to the caller's order
        for (int q = 0; q < n; ++q)
            for (int m = q; m < n; ++m) {
                const int a = cc->perm[m], b = cc->perm[q];
                const double v = Ks(std::max(a, b), std::min(a, b));
                K(m, q) = v;
                K(q, m) = v;
            }
    } else
        for (int q = 0; q < n; ++q)
            for (int m = q; m < n; ++m) {
                K(m, q) = Ks(m, q);
                K(q, m) = Ks(m, q);
            }
    J.resize(n, n);
    unpackSymmetric(Jp.data(), n, J.data());
    if (prof) {
        // Flops: X = B V executed = what the two GEMMs of every row block multiply, useful = the stored elements (each
        // off-diagonal one enters two rows of X); rank update n (n + 1) r per fit row (lower triangle, X is dense).
        const double tw3 = profSeconds();
        std::array<double, 6> sum{}, mx{};
        for (const std::array<double, 6>& t : pt)
            for (int i = 0; i < 6; ++i) {
                sum[i] += t[i];
                mx[i] = std::max(mx[i], t[i]);
            }
        double x_exec = 2.0 * r * (double)n * n, x_useful = x_exec;
        if (cc) {
            x_exec = 0.0;
            for (const ColCompact::Block& bl : cc->blocks) x_exec += 2.0 * r * (double)bl.w * (2.0 * (bl.m0 - bl.klo) + bl.w);
            x_useful = 2.0 * r * (2.0 * (double)cc->nnz - n);
        }
        x_exec *= m_nfit;
        x_useful *= m_nfit;
        const double k_flop = (double)n * (n + 1) * r * m_nfit;
        fmt::print("RI profile: n {} nfit {} r {} rows/batch {} batches {} slots {} tile {} blocks {} | wall ms: batch region {:.1f}, slot sum {:.1f}, "
                   "J pass and output {:.1f}, total {:.1f} | thread s (sum/max of {}): slot zero {:.3f}/{:.3f}, staging copy {:.3f}/{:.3f}, "
                   "X GEMM {:.3f}/{:.3f}, g {:.3f}/{:.3f}, slot wait {:.3f}/{:.3f}, rank update {:.3f}/{:.3f} | flops: X executed {:.3e} "
                   "useful {:.3e} ({:.2f}x), rank update {:.3e} | GF/s (flops x threads / thread s): X {:.0f} executed, {:.0f} useful, "
                   "rank update {:.0f}; build {:.0f} executed, {:.0f} useful\n",
                   n, m_nfit, r, nq, nbatch, nslot, tile, cc ? (int)cc->blocks.size() : (n + kBlockRows - 1) / kBlockRows, (tw1 - tw0) * 1e3,
                   (tw2 - tw1) * 1e3, (tw3 - tw2) * 1e3, (tw3 - tw0) * 1e3, threads, sum[5], mx[5], sum[0], mx[0], sum[1], mx[1], sum[2], mx[2],
                   sum[3], mx[3], sum[4], mx[4], x_exec, x_useful, x_exec / x_useful, k_flop, x_exec * threads / sum[1] / 1e9,
                   x_useful * threads / sum[1] / 1e9, k_flop * threads / sum[4] / 1e9, (x_exec + k_flop) / (tw3 - tw0) / 1e9,
                   (x_useful + k_flop) / (tw3 - tw0) / 1e9);
    }
}

// ---------------------------------------------------------------------------------
// 4c. Sparse fitted tensor (Claude Generated, Nov 2026, -qm.ri_sparse_threshold > 0, an APPROXIMATION;
//     measurements in docs/QM_RI_SPARSE_2026-11.md)
// ---------------------------------------------------------------------------------
//
// B^Q_mn = sum_P (L^-1)_QP (P|mn)_n with the Cholesky factor L of the Coulomb-normalised metric. The fit makes B dense
// in Q in general, but for spatially extended molecules most of B is tiny: the row Q (a fit function on atom A) is the
// part of (Q|mn) that the fit functions before Q do not already describe, which is small for orbital pairs mn far
// from A (measured, docs). The tensor is cut into tiles (aux atom A) x (orbital tile I) x (orbital tile J <= I); a tile
// is kept when max |B^Q_mn| over it exceeds the threshold, dropped (taken as zero) otherwise. Everything else is the
// stored RI-JK of buildStoredBlocked with the dropped tiles set to zero:
//   X^Q = B^Q V = sum over kept tiles: X[I] += B_IJ V[J], X[J] += B_IJ^T V[I] (J < I), X[I] += B_II V[I]
//   g_Q = sum_k s_k v_k . X^Q_k = Tr(B^Q P),   K = sum_Q X^Q S X^Q^T (SYRK per batch, as before),   J = sum_Q g_Q B^Q.
// The setup never holds the dense tensor: column chunks of whole row tiles are computed (fillRows), normalised and
// fitted (L^-1 acts on the aux index only, so column chunks are independent), then compressed. The memory is the kept
// tiles plus one chunk; the setup flops (integrals, the N^2 per column solve) are those of the dense setup.
// Determinism: tiles selected per group in a fixed order; K batches statically distributed and summed in thread order
// (bitwise for a fixed thread count, as the dense kernels); J per row tile with groups and rows in a fixed order.

bool RIJK::setupSparse(const Eigen::VectorXd& dn, double& t_3c, long& blocks, long& skipped, std::string& why)
{
    using clk = std::chrono::steady_clock;
    const Direct& d = *m_dd;
    const int N = m_naux, threads = std::max(1, m_opt.threads);
    const int naux_sh = (int)m_aux.size(), ns = (int)d.osh.size();
    for (int s = 0; s + 1 < ns; ++s)
        if (d.oo.first[s + 1] != d.oo.first[s] + d.oo.width[s]) {
            why = "-qm.ri_sparse_threshold needs contiguous orbital shells";
            return false;
        }
    auto sp = std::make_shared<SparseTensor>();
    sp->thr = m_opt.sparse_threshold > 0.0 ? m_opt.sparse_threshold : -1.0;  // occ-RI-K alone: every tile kept
    // orbital tiles: whole consecutive shells, >= kTileTarget functions (the last tile takes the rest)
    std::vector<int> tshell0;
    for (int s = 0; s < ns;) {
        const int s0 = s;
        int w = 0;
        while (s < ns && w < SparseTensor::kTileTarget) w += d.oo.width[s++];
        tshell0.push_back(s0);
        sp->tfirst.push_back(d.oo.first[s0]);
        sp->twidth.push_back(w);
    }
    if (sp->twidth.size() > 1 && sp->twidth.back() < SparseTensor::kTileTarget / 2) {  // merge a short last tile
        sp->twidth[sp->twidth.size() - 2] += sp->twidth.back();
        sp->twidth.pop_back();
        sp->tfirst.pop_back();
        tshell0.pop_back();
    }
    sp->ntile = (int)sp->tfirst.size();
    tshell0.push_back(ns);
    // groups: auxiliary functions of one atom (contiguous)
    for (int c = 0; c < naux_sh;) {
        const int atom = m_aux[c].atom, r0 = d.ao.first[c];
        while (c < naux_sh && m_aux[c].atom == atom) ++c;
        sp->grow0.push_back(r0);
        sp->grow1.push_back(c < naux_sh ? d.ao.first[c] : N);
    }
    const int ng = (int)sp->grow0.size();
    sp->rt.assign(ng, std::vector<SparseTensor::RowTile>(sp->ntile));
    std::vector<std::vector<int>> byB(ns);
    for (int k = 0; k < (int)d.oidx.size(); ++k) byB[d.oidx[k].second].push_back(k);
    // chunks of whole row tiles, about 1 GB of FP64 columns (at least one row tile)
    const Eigen::Index chunk_cols = std::max<Eigen::Index>(1, (Eigen::Index)(1.0e9 / (8.0 * std::max(1, N))));
    const double thr = sp->thr;
    Matrix C;
    double t_int = 0.0, peak_chunk_mb = 0.0;
    for (int I0 = 0; I0 < sp->ntile;) {
        int I1 = I0;
        const Eigen::Index f0 = sp->tfirst[I0];
        Eigen::Index cols = 0;
        do {
            ++I1;
            const Eigen::Index f1 = sp->tfirst[I1 - 1] + sp->twidth[I1 - 1];
            cols = f1 * (f1 + 1) / 2 - f0 * (f0 + 1) / 2;
        } while (I1 < sp->ntile && cols < chunk_cols);
        std::vector<int> plist;
        for (int s = tshell0[I0]; s < tshell0[I1]; ++s) plist.insert(plist.end(), byB[s].begin(), byB[s].end());
        const Eigen::Index col0 = f0 * (f0 + 1) / 2;
        C = Matrix::Zero(N, cols);
        peak_chunk_mb = std::max(peak_chunk_mb, (double)N * cols * 8.0 / 1.0e6);
        const auto ti = clk::now();
        fillRows(&plist, 0, naux_sh, C.data(), cols, col0, blocks, skipped);
        t_int += msSince(ti);
        for (int P = 0; P < N; ++P) C.row(P) *= dn(P);
        lowerSolveRows(m_gL, C, threads, d.colnz.data() + col0, d.fit_solve);  // zero columns: -qm.ri_fit_solve (Nov 2026)
        // select and copy the kept tiles of these row tiles, group by group (each group writes only its own lists)
#pragma omp parallel for schedule(dynamic) num_threads(threads)
        for (int gi = 0; gi < ng; ++gi) {
            const int r0 = sp->grow0[gi], R = sp->grow1[gi] - r0;
            for (int I = I0; I < I1; ++I) {
                const int fI = sp->tfirst[I], wI = sp->twidth[I];
                SparseTensor::RowTile& rt = sp->rt[gi][I];
                std::vector<int> keep;
                for (int Jt = 0; Jt <= I; ++Jt) {
                    const int fJ = sp->tfirst[Jt], wJ = sp->twidth[Jt];
                    double mx = 0.0;
                    for (int q = 0; q < R && !(mx > thr); ++q) {
                        const double* row = C.data() + (size_t)(r0 + q) * cols;
                        for (int a = 0; a < wI; ++a) {
                            const int m = fI + a;
                            const int bend = Jt == I ? a + 1 : wJ;  // the lower triangle covers the square
                            const double* x = row + (pairIndex(m, fJ) - col0);
                            for (int b = 0; b < bend; ++b) mx = std::max(mx, std::abs(x[b]));
                        }
                    }
                    if (mx > thr) keep.push_back(Jt);
                }
                rt.J = keep;
                rt.col.resize(keep.size());
                rt.wsum = 0;
                rt.runs.clear();
                for (size_t j = 0; j < keep.size(); ++j) {
                    rt.col[j] = rt.wsum;
                    if (j > 0 && keep[j] == keep[j - 1] + 1)
                        rt.runs.back()[2] += sp->twidth[keep[j]];
                    else
                        rt.runs.push_back({ rt.wsum, sp->tfirst[keep[j]], sp->twidth[keep[j]] });
                    rt.wsum += sp->twidth[keep[j]];
                }
                rt.diag = !keep.empty() && keep.back() == I;
                rt.v.assign((size_t)R * wI * rt.wsum, 0.0);
                for (size_t j = 0; j < keep.size(); ++j) {
                    const int Jt = keep[j], fJ = sp->tfirst[Jt], wJ = sp->twidth[Jt];
                    for (int q = 0; q < R; ++q) {
                        const double* row = C.data() + (size_t)(r0 + q) * cols;
                        double* out = rt.v.data() + (size_t)q * wI * rt.wsum + rt.col[j];
                        for (int a = 0; a < wI; ++a)
                            for (int b = 0; b < wJ; ++b) out[(size_t)a * rt.wsum + b] = row[pairIndex(fI + a, fJ + b) - col0];
                    }
                }
            }
        }
        size_t stored = 0;
        long kept = 0;
        for (int gi = 0; gi < ng; ++gi)
            for (int I = 0; I < I1; ++I) {
                stored += sp->rt[gi][I].v.size();
                kept += (long)sp->rt[gi][I].J.size();
            }
        sp->stored = stored;
        sp->kept = kept;
        if ((double)stored * 8.0 / 1.0e6 + peak_chunk_mb > m_opt.max_memory_mb) {
            why = fmt::format("-qm.ri_sparse_threshold {:g}: kept tiles {:.0f} MB plus a {:.0f} MB setup chunk exceed -qm.ri_max_memory_mb {:g} "
                              "(after {} of {} orbital tiles)",
                              thr, (double)stored * 8.0 / 1.0e6, peak_chunk_mb, m_opt.max_memory_mb, I1, sp->ntile);
            return false;
        }
        I0 = I1;
    }
    sp->total = (long)ng * sp->ntile * (sp->ntile + 1) / 2;
    t_3c = t_int;
    m_sp = sp;
    return true;
}

void RIJK::sparseCoulombFromG(const std::vector<double>& g, Matrix& J) const
{
    const SparseTensor& sp = *m_sp;
    const int n = m_n, ng = (int)sp.grow0.size(), threads = std::max(1, m_opt.threads);
    J = Matrix::Zero(n, n);
    // row tile I owns J(I, 0:fI+wI) and the mirror J(0:fI, I): disjoint per I, groups and rows summed in order
#pragma omp parallel for schedule(dynamic) num_threads(threads)
    for (int I = 0; I < sp.ntile; ++I) {
        const int fI = sp.tfirst[I], wI = sp.twidth[I], wrow = fI + wI;
        Eigen::MatrixXd Jr = Eigen::MatrixXd::Zero(wI, wrow);  // rows m in I, columns k < fI + wI
        for (int gi = 0; gi < ng; ++gi) {
            const SparseTensor::RowTile& rt = sp.rt[gi][I];
            const int R = sp.grow1[gi] - sp.grow0[gi];
            for (size_t j = 0; j < rt.J.size(); ++j) {
                const int fJ = sp.tfirst[rt.J[j]], wJ = sp.twidth[rt.J[j]];
                for (int q = 0; q < R; ++q) {
                    const double gq = g[(size_t)(sp.grow0[gi] + q)];
                    const double* t = rt.v.data() + (size_t)q * wI * rt.wsum + rt.col[j];
                    for (int a = 0; a < wI; ++a)
                        for (int b = 0; b < wJ; ++b) Jr(a, fJ + b) += gq * t[(size_t)a * rt.wsum + b];
                }
            }
        }
        for (int a = 0; a < wI; ++a)
            for (int k = 0; k < wrow; ++k) {
                J(fI + a, k) = Jr(a, k);
                if (k < fI) J(k, fI + a) = Jr(a, k);
            }
    }
}

void RIJK::buildSparse(const Eigen::MatrixXd& V, int npos, Matrix& J, Matrix& K) const
{
    const SparseTensor& sp = *m_sp;
    const int n = m_n, threads = std::max(1, m_opt.threads);
    const int r = (int)V.cols(), nneg = r - npos, ng = (int)sp.grow0.size();
    const int nq = std::clamp(256 / std::max(1, r) + 1, 2, 64);  // rows per SYRK batch (as buildStoredBlocked)
    using OStride = Eigen::OuterStride<>;
    // work items: (group, first row, rows) in a fixed order, statically distributed
    std::vector<std::array<int, 3>> items;
    for (int gi = 0; gi < ng; ++gi) {
        const int R = sp.grow1[gi] - sp.grow0[gi];
        for (int q0 = 0; q0 < R; q0 += nq) items.push_back({ gi, q0, std::min(nq, R - q0) });
    }
    const int nitems = (int)items.size();
    std::vector<Eigen::MatrixXd> Kt(threads);
    std::vector<double> g((size_t)std::max(1, m_nfit), 0.0);
#pragma omp parallel num_threads(threads)
    {
#ifdef _OPENMP
        const int tid = omp_get_thread_num();
#else
        const int tid = 0;
#endif
        Eigen::MatrixXd& Kl = Kt[tid];
        Kl = Eigen::MatrixXd::Zero(n, n);
        Eigen::MatrixXd Y;
#pragma omp for schedule(static)
        for (int it = 0; it < nitems; ++it) {
            const int gi = items[it][0], q0 = items[it][1], cnt = items[it][2];
            const Eigen::Index ldy = (Eigen::Index)cnt * n;
            Y.setZero(ldy, r);
            for (int ql = 0; ql < cnt; ++ql) {  // one row at a time: its X (n x r) stays in cache over all row tiles
                const int q = q0 + ql;
                Eigen::Map<Eigen::MatrixXd, 0, OStride> X(Y.data() + (size_t)ql * n, n, r, OStride(ldy));
                for (int I = 0; I < sp.ntile; ++I) {
                    const SparseTensor::RowTile& rt = sp.rt[gi][I];
                    if (rt.J.empty()) continue;
                    const int fI = sp.tfirst[I], wI = sp.twidth[I], ws = rt.wsum;
                    // stored row-major wI x ws = column-major ws x wI matrix M = B_q(I, Jset)^T; per run of consecutive
                    // tiles (columns c0.., functions f0..): X[I] += B(I, run) V[run], X[run] += B(I, run)^T V[I] (without
                    // the diagonal tile, the last wI columns of the last run when it is kept: its square holds both halves)
                    Eigen::Map<const Eigen::MatrixXd> M(rt.v.data() + (size_t)q * wI * ws, ws, wI);
                    const int nr = (int)rt.runs.size();
                    for (int k = 0; k < nr; ++k) {
                        const int c0 = rt.runs[k][0], f0 = rt.runs[k][1], w = rt.runs[k][2];
                        X.middleRows(fI, wI).noalias() += M.middleRows(c0, w).transpose() * V.middleRows(f0, w);
                        const int wt = (rt.diag && k == nr - 1) ? w - wI : w;
                        if (wt > 0) X.middleRows(f0, wt).noalias() += M.middleRows(c0, wt) * V.middleRows(fI, wI);
                    }
                }
            }
            for (int ql = 0; ql < cnt; ++ql) {
                const int q = q0 + ql;
                Eigen::Map<Eigen::MatrixXd, 0, OStride> X(Y.data() + (size_t)ql * n, n, r, OStride(ldy));
                double gq = 0.0;
                for (int k = 0; k < r; ++k) {
                    const double dv = V.col(k).dot(X.col(k));
                    gq += k < npos ? dv : -dv;
                }
                g[(size_t)(sp.grow0[gi] + q)] = gq;
            }
            if (npos > 0) {
                Eigen::Map<const Eigen::MatrixXd> Yp(Y.data(), n, (Eigen::Index)cnt * npos);
                Kl.selfadjointView<Eigen::Lower>().rankUpdate(Yp, 1.0);
            }
            if (nneg > 0) {
                Eigen::Map<const Eigen::MatrixXd> Yn(Y.data() + (size_t)cnt * n * npos, n, (Eigen::Index)cnt * nneg);
                Kl.selfadjointView<Eigen::Lower>().rankUpdate(Yn, -1.0);
            }
        }
    }
    Eigen::MatrixXd Ks = Eigen::MatrixXd::Zero(n, n);
    for (int t = 0; t < threads; ++t)
        if (Kt[t].size())
            for (int q = 0; q < n; ++q)
                for (int m = q; m < n; ++m) Ks(m, q) += Kt[t](m, q);
    K.resize(n, n);
    for (int q = 0; q < n; ++q)
        for (int m = q; m < n; ++m) {
            K(m, q) = Ks(m, q);
            K(q, m) = Ks(m, q);
        }
    sparseCoulombFromG(g, J);
}

// ---------------------------------------------------------------------------------
// 4d. occ-RI-K: exchange from a localised occupied factor with per-(aux atom, orbital) supports (Claude Generated,
//     Nov 2026, -qm.ri_occ_threshold > 0, an APPROXIMATION; measurements in docs/QM_RI_OCCK_2026-11.md)
//     INACTIVE (2026-11): measured not beneficial, switch -qm.ri_occ_threshold (default 0 = off). Kept in the tree for
//     transparency and reproduction of the measurement only: the SCF fails to converge on C16H34/def2-TZVP, and where
//     it converges the extra iterations cancel the per-build gain up to C32H66 (doc section "Decision: no-go").
// ---------------------------------------------------------------------------------
//
// K_mn = sum_Q sum_i X^Q_mi X^Q_ni with X^Q = B^Q L for ANY factor P = L L^T: K does not change under L -> L U (U
// orthogonal), so the exchange may be built from a factor whose columns are local. First build: L = pivoted Cholesky
// factor of P (Aquilante, Bondo Pedersen, Sanchez de Meras, Koch, J. Chem. Phys. 125, 174101 (2006)), rotated by
// Pipek-Mezey with coefficient populations and sorted by the dominant atom; these columns are the reference orbitals W.
// Later builds (same rank): L = P W (W^T P W)^-1/2 (exact, L L^T = P, smooth in P, close to W); this is variant v2 of
// the doc. Two kinds of blocks are dropped:
//   (a) factor blocks: for orbital tile T and orbital i, L(T, i) is used only for the orbitals of the runs O_T
//       (maximal runs of orbitals with max |L(T, i)| > thr, short gaps merged); outside the runs L is taken as zero,
//   (b) X blocks: for one auxiliary atom (group of fit rows) and orbital i, X^Q(T, i) enters the rank update only for
//       the orbital tiles T where max over Q in the group |X^Q(T, i)| > thr.
// Then X^Q(I, O) += B^Q(I, Jrun) L(Jrun, O) and X^Q(Jrun, O') += B^Q(I, Jrun)^T L(I, O') over the kept tiles of the
// tile tensor (section 4c), and K(S, S) += G G^T per batch of 4 orbitals on the union S of their kept tiles. J is not
// approximated: g_Q = Tr(B^Q P) is contracted exactly over the kept tiles of the tensor, J = sum_Q g_Q B^Q as in
// buildSparse. The selections (a)/(b) and W are frozen once max |P - P_prev| < kOccFreezeDP after a projected build
// (smooth Fock matrix from then on; K(P) is still non-linear in P, which is what slows or stalls DIIS).
// A density with negative eigenvalues (indefinite guess, response densities) has no Cholesky factor: buildSparse.
// Determinism: work items (group, row chunk) in a fixed order, static schedule, K summed in thread order.

namespace {
/// Selection of occ-RI-K frozen once two builds with the same pivot order differ in P by less than this (max |dP|).
constexpr double kOccFreezeDP = 1.0e-2;  // measured with 1e-2 (docs/QM_RI_OCCK_2026-11.md)

/// @brief Pipek-Mezey localisation with coefficient populations (no overlap matrix): maximise
/// F = sum_A sum_s (Q^A_ss)^2, Q^A_st = sum_{mu on A} L_mu,s L_mu,t, by Jacobi rotations of the columns of L (applied to
/// U as well, so L = L0 U stays exact). Pair formula of Pipek, Mezey, J. Chem. Phys. 90, 4916 (1989), eq. 22-24, as
/// jacobiLocalize in qm_lmp2.cpp; round-robin schedule over disjoint pairs (thread-count independent). The functional
/// only decides the rotation; any orthogonal U leaves P = L L^T and K unchanged. Returns the number of sweeps
/// (negative = not converged within max_sweeps). Claude Generated (Nov 2026).
int pmCoefficientLocalize(Eigen::MatrixXd& L, Eigen::MatrixXd& U, const std::vector<std::vector<int>>& atom_aos, int threads, double tol,
                          int max_sweeps)
{
    const int o = (int)L.cols(), natm = (int)atom_aos.size();
    if (o < 2) return 0;
    Eigen::MatrixXd pop(natm, o);
    auto refresh = [&](int s) {
        for (int A = 0; A < natm; ++A) {
            double p = 0.0;
            for (int mu : atom_aos[A]) p += L(mu, s) * L(mu, s);
            pop(A, s) = p;
        }
    };
    for (int s = 0; s < o; ++s) refresh(s);
    double f = pop.squaredNorm();
    const int np = o + (o % 2);
    std::vector<int> ring(np);
    for (int k = 0; k < np; ++k) ring[k] = k;
    for (int sweep = 1; sweep <= max_sweeps; ++sweep) {
        const double f0 = f;
        for (int round = 0; round < np - 1; ++round) {
#pragma omp parallel for schedule(static) num_threads(threads)
            for (int k = 0; k < np / 2; ++k) {
                const int s = std::min(ring[k], ring[np - 1 - k]), t = std::max(ring[k], ring[np - 1 - k]);
                if (t >= o) continue;
                double A = 0.0, B = 0.0;
                for (int At = 0; At < natm; ++At) {
                    const double ps = pop(At, s), pt = pop(At, t);
                    const double d = ps - pt;
                    double q = 0.0;
                    if (ps * pt > 1.0e-28)  // |Q_st| <= sqrt(ps pt)
                        for (int mu : atom_aos[At]) q += L(mu, s) * L(mu, t);
                    A += q * q - 0.25 * d * d;
                    B += q * d;
                }
                const double rr = std::sqrt(A * A + B * B);
                if (rr < 1.0e-14) continue;
                const double g = 0.25 * std::atan2(B, -A);
                const double c = std::cos(g), si = std::sin(g);
                if (std::abs(si) < 1.0e-12) continue;
                for (Eigen::Index mu = 0; mu < L.rows(); ++mu) {
                    const double a = L(mu, s), b = L(mu, t);
                    L(mu, s) = c * a + si * b;
                    L(mu, t) = -si * a + c * b;
                }
                for (Eigen::Index q2 = 0; q2 < U.rows(); ++q2) {
                    const double a = U(q2, s), b = U(q2, t);
                    U(q2, s) = c * a + si * b;
                    U(q2, t) = -si * a + c * b;
                }
                refresh(s);
                refresh(t);
            }
            const int last = ring[np - 1];
            for (int k = np - 1; k > 1; --k) ring[k] = ring[k - 1];
            ring[1] = last;
        }
        f = pop.squaredNorm();
        if (std::abs(f - f0) < tol * std::max(1.0, std::abs(f))) return sweep;
    }
    return -max_sweeps;
}
}  // namespace

bool RIJK::buildOccK(const Matrix& P, int npos, int r_in, Matrix& J, Matrix& K) const
{
    using clk = std::chrono::steady_clock;
    using OStride = Eigen::OuterStride<>;
    ++m_oc_calls;
    if (!m_sp || npos != r_in || r_in <= 0) {  // indefinite (or empty) density: no Cholesky factor
        ++m_oc_indefinite;
        return false;
    }
    const SparseTensor& sp = *m_sp;
    const int n = m_n, threads = std::max(1, m_opt.threads), ng = (int)sp.grow0.size(), nt = sp.ntile;
    const double thr = m_opt.occ_threshold;
    const double lthr = thr;  // factor-block threshold = X-block threshold (a separate factor threshold broke the SCF, doc)
    curcuma::ScopedBlasThreads blas_guard(1);
    const auto t0 = clk::now();

    // 1. factor L of P (P = L L^T). With reference local orbitals W from an earlier build (n x r, same rank):
    //      L = P W (W^T P W)^-1/2:  L L^T = P W (W^T P W)^-1 W^T P = P for P = V V^T with V^T W invertible,
    //    a smooth function of P that stays close to W (local) while P is close to the density W came from. Else (first
    //    build, rank change, ill-conditioned W^T P W): the pivoted Cholesky factor (n r^2).
    const Eigen::MatrixXd Pd(P);
    const double dmax = Pd.diagonal().maxCoeff();
    if (!(dmax > 0.0)) {
        ++m_oc_indefinite;
        return false;
    }
    double dpmax = std::numeric_limits<double>::infinity();
    if (m_oc_Pprev.rows() == n) dpmax = (Pd - m_oc_Pprev).cwiseAbs().maxCoeff();
    m_oc_Pprev = Pd;
    Eigen::MatrixXd L;
    int r = r_in;
    bool projected = false;
    if (m_oc_U.rows() == n && m_oc_U.cols() == r_in) {
        const Eigen::MatrixXd& W = m_oc_U;
        Eigen::MatrixXd PW(n, r_in);
        const int nb = std::max(1, std::min(threads, r_in)), chunk = (r_in + nb - 1) / nb;
#pragma omp parallel for schedule(static) num_threads(nb)
        for (int b = 0; b < nb; ++b) {
            const int c0 = b * chunk, w = std::min(chunk, r_in - c0);
            if (w > 0) PW.middleCols(c0, w).noalias() = Pd * W.middleCols(c0, w);
        }
        const Eigen::MatrixXd M = W.transpose() * PW;
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(M);
        const Eigen::VectorXd& ev = es.eigenvalues();
        if (es.info() == Eigen::Success && ev(0) > 1.0e-6 * ev(r_in - 1)) {
            L.noalias() = PW * (es.eigenvectors() * ev.cwiseSqrt().cwiseInverse().asDiagonal() * es.eigenvectors().transpose());
            projected = true;
        }
    }
    if (!projected) {
        m_oc_sel_frozen = false;
        const double tol = 1.0e-12 * dmax;
        Eigen::VectorXd dg = Pd.diagonal();
        Eigen::MatrixXd Lc(n, std::min(n, r_in + 16));
        r = 0;
        for (; r < (int)Lc.cols(); ++r) {
            Eigen::Index p = 0;
            const double dp = dg.maxCoeff(&p);
            if (dp <= tol) break;
            Eigen::VectorXd col = Pd.col(p);
            if (r > 0) col.noalias() -= Lc.leftCols(r) * Lc.row(p).leftCols(r).transpose();
            col /= std::sqrt(dp);
            Lc.col(r) = col;
            dg -= col.cwiseAbs2();
            dg(p) = 0.0;
        }
        if (dg.maxCoeff() > 1.0e-10 * dmax || dg.minCoeff() < -1.0e-8 * dmax || r == 0) {  // incomplete or indefinite
            ++m_oc_indefinite;
            m_oc_U.resize(0, 0);
            return false;
        }
        L = Lc.leftCols(r);
    }
    // 2. localisation (not after the freeze): Pipek-Mezey rotations with coefficient populations (pmCoefficientLocalize;
    //    any orthogonal rotation leaves P = L L^T and K unchanged), columns sorted by their dominant atom. The result is
    //    the reference W of the next build; after the freeze W stays fixed, so L(P) is smooth in P.
    int sweeps = 0;
    if (!m_oc_sel_frozen) {
        Eigen::MatrixXd U = Eigen::MatrixXd::Identity(r, r);
        constexpr double pmtol = 1.0e-10;  // relative change of the PM functional (1e-15 did not fix the TZVP SCF, doc)
        sweeps = std::abs(pmCoefficientLocalize(L, U, m_oc_atom_aos, threads, pmtol, 200));
        // order: atom with the largest population sum_{mu on A} L_mu,k^2 (input atom order), then the population-weighted
        // mean atom index (bond orbitals between two atoms sit between their neighbours)
        const int natm = (int)m_oc_atom_aos.size();
        std::vector<std::pair<int, double>> key(r, { 0, 0.0 });
        for (int k = 0; k < r; ++k) {
            double best = -1.0, w = 0.0, c = 0.0;
            for (int A = 0; A < natm; ++A) {
                double p = 0.0;
                for (int mu : m_oc_atom_aos[A]) p += L(mu, k) * L(mu, k);
                w += p;
                c += p * A;
                if (p > best) {
                    best = p;
                    key[k].first = A;
                }
            }
            key[k].second = w > 0.0 ? c / w : 0.0;
        }
        std::vector<int> ord(r);
        for (int k = 0; k < r; ++k) ord[k] = k;
        std::stable_sort(ord.begin(), ord.end(), [&](int a, int b) { return key[a] < key[b]; });
        Eigen::MatrixXd Ls(n, r);
        for (int k = 0; k < r; ++k) Ls.col(k) = L.col(ord[k]);
        L.swap(Ls);
        m_oc_U = L;
    }
    // selections (factor blocks, X blocks) and W frozen from this build on once P changes by less than kOccFreezeDP
    const bool freeze_now = !m_oc_sel_frozen && projected && dpmax < kOccFreezeDP;
    m_oc_sweeps += sweeps;

    // 3. factor runs per orbital tile T: maximal runs of orbitals with max |L(T, i)| > lthr, gaps <= kGap merged
    constexpr int kGap = 2;
    auto toRuns = [&](const std::vector<char>& mark, std::vector<std::array<int, 2>>& runs) {
        runs.clear();
        int last = -1000;
        for (int i = 0; i < r; ++i) {
            if (!mark[i]) continue;
            if (!runs.empty() && i - last <= kGap + 1)
                runs.back()[1] = i + 1 - runs.back()[0];
            else
                runs.push_back({ i, 1 });
            last = i;
        }
    };
    std::vector<std::vector<std::array<int, 2>>> orunT(nt);
    if (!m_oc_sel_frozen) {
        m_oc_omark.assign(nt, std::vector<char>(r, 0));
        for (int T = 0; T < nt; ++T) {
            const int fT = sp.tfirst[T], wT = sp.twidth[T];
            for (int i = 0; i < r; ++i) m_oc_omark[T][i] = L.block(fT, i, wT, 1).cwiseAbs().maxCoeff() > lthr;
        }
    }
    const std::vector<std::vector<char>>& omark = m_oc_omark;
    double ofrac = 0.0;
    for (int T = 0; T < nt; ++T) {
        toRuns(omark[T], orunT[T]);
        for (const auto& ru : orunT[T]) ofrac += (double)ru[1] * sp.twidth[T];
    }
    ofrac /= (double)n * r;
    const double t_loc = msSince(t0);
    // 4. work items: (group, first row, rows) in a fixed order, statically distributed
    constexpr int kRows = 32;
    std::vector<std::array<int, 3>> items;
    for (int gi = 0; gi < ng; ++gi) {
        const int R = sp.grow1[gi] - sp.grow0[gi];
        const int nch = (R + kRows - 1) / kRows;
        for (int c = 0; c < nch; ++c) {
            const int q0 = (int)((long)c * R / nch), q1 = (int)((long)(c + 1) * R / nch);
            items.push_back({ gi, q0, q1 - q0 });
        }
    }
    const int nitems = (int)items.size();
    const bool use_frozen = m_oc_sel_frozen && (int)m_oc_sel.size() == nitems;
    if (!use_frozen) m_oc_sel.assign(nitems, {});
    std::vector<Eigen::MatrixXd> Kt(threads);
    std::vector<double> g((size_t)std::max(1, m_nfit), 0.0);
    std::vector<double> fxt(threads, 0.0), fkt(threads, 0.0), xmst(threads, 0.0), kmst(threads, 0.0);
#pragma omp parallel num_threads(threads)
    {
#ifdef _OPENMP
        const int tid = omp_get_thread_num();
#else
        const int tid = 0;
#endif
        Eigen::MatrixXd& Kl = Kt[tid];
        Kl = Eigen::MatrixXd::Zero(n, n);
        Eigen::MatrixXd Y, G, Tmp;
        std::vector<char> U((size_t)nt * r);
        std::vector<std::vector<std::array<int, 2>>> urun(nt);
        // per (row tile I, run k of kept tiles): orbital runs of the product X(I, .) += B(I, run) L(run, .)
        std::vector<std::vector<std::vector<std::array<int, 2>>>> prun(nt);
        std::vector<char> tmpmark(r);
        std::vector<int> stiles, spos;
        double fx = 0.0, fk = 0.0, xms = 0.0, kms = 0.0;
#pragma omp for schedule(static)
        for (int it = 0; it < nitems; ++it) {
            const int gi = items[it][0], q0 = items[it][1], cnt = items[it][2];
            const auto tx = clk::now();
            // structural support: U[T][i] = X^q(T, i) is written for this group
            std::fill(U.begin(), U.end(), 0);
            for (int I = 0; I < nt; ++I) {
                const SparseTensor::RowTile& rt = sp.rt[gi][I];
                prun[I].assign(rt.runs.size(), {});
                const int nr = (int)rt.runs.size();
                size_t j = 0;
                for (int k = 0; k < nr; ++k) {
                    const int c0 = rt.runs[k][0], w = rt.runs[k][2];
                    std::fill(tmpmark.begin(), tmpmark.end(), 0);
                    for (; j < rt.J.size() && rt.col[j] < c0 + w; ++j) {
                        const int Jt = rt.J[j];
                        for (int i = 0; i < r; ++i) tmpmark[i] |= omark[Jt][i];
                    }
                    toRuns(tmpmark, prun[I][k]);
                    for (const auto& ru : prun[I][k])
                        for (int i = ru[0]; i < ru[0] + ru[1]; ++i) U[(size_t)I * r + i] = 1;
                }
            }
            // the transposed products write the factor runs of tile I (with gaps), mark them as written too
            for (int I = 0; I < nt; ++I)
                for (int k = 0; k < (int)sp.rt[gi][I].runs.size(); ++k) {
                    const SparseTensor::RowTile& rt = sp.rt[gi][I];
                    size_t j = 0;
                    const int c0 = rt.runs[k][0], w = rt.runs[k][2];
                    while (j < rt.J.size() && rt.col[j] < c0) ++j;
                    for (; j < rt.J.size() && rt.col[j] < c0 + w; ++j)
                        if (rt.J[j] != I)
                            for (const auto& ru : orunT[I])
                                for (int i = ru[0]; i < ru[0] + ru[1]; ++i) U[(size_t)rt.J[j] * r + i] = 1;
                }
            for (int T = 0; T < nt; ++T) {
                std::vector<char> m(U.begin() + (size_t)T * r, U.begin() + (size_t)(T + 1) * r);
                urun[T].clear();
                for (int i = 0; i < r;) {  // exact runs (no gap merging: the zeroed set must be the written superset)
                    if (!m[i]) {
                        ++i;
                        continue;
                    }
                    int e = i;
                    while (e < r && m[e]) ++e;
                    urun[T].push_back({ i, e - i });
                    i = e;
                }
            }
            const Eigen::Index ldy = (Eigen::Index)cnt * n;
            Y.resize(ldy, r);
            for (int ql = 0; ql < cnt; ++ql) {
                const int q = q0 + ql;
                Eigen::Map<Eigen::MatrixXd, 0, OStride> X(Y.data() + (size_t)ql * n, n, r, OStride(ldy));
                for (int T = 0; T < nt; ++T)
                    for (const auto& ru : urun[T]) X.block(sp.tfirst[T], ru[0], sp.twidth[T], ru[1]).setZero();
                double gq = 0.0;
                for (int I = 0; I < nt; ++I) {
                    const SparseTensor::RowTile& rt = sp.rt[gi][I];
                    if (rt.J.empty()) continue;
                    const int fI = sp.tfirst[I], wI = sp.twidth[I], ws = rt.wsum;
                    Eigen::Map<const Eigen::MatrixXd> M(rt.v.data() + (size_t)q * wI * ws, ws, wI);
                    const int nr = (int)rt.runs.size();
                    for (int k = 0; k < nr; ++k) {
                        const int c0 = rt.runs[k][0], f0 = rt.runs[k][1], w = rt.runs[k][2];
                        const int wt = (rt.diag && k == nr - 1) ? w - wI : w;
                        for (const auto& ru : prun[I][k]) {
                            X.block(fI, ru[0], wI, ru[1]).noalias() += M.middleRows(c0, w).transpose() * L.block(f0, ru[0], w, ru[1]);
                            fx += 2.0 * wI * w * ru[1];
                        }
                        if (wt > 0) {
                            for (const auto& ru : orunT[I]) {
                                X.block(f0, ru[0], wt, ru[1]).noalias() += M.middleRows(c0, wt) * L.block(fI, ru[0], wI, ru[1]);
                                fx += 2.0 * wI * wt * ru[1];
                            }
                            gq += 2.0 * M.middleRows(c0, wt).cwiseProduct(Pd.block(f0, fI, wt, wI)).sum();
                        }
                        if (wt < w) gq += M.middleRows(c0 + wt, wI).cwiseProduct(Pd.block(fI, fI, wI, wI)).sum();
                    }
                }
                g[(size_t)(sp.grow0[gi] + q)] = gq;
            }
            const auto tk = clk::now();
            xms += std::chrono::duration<double, std::milli>(tk - tx).count();
            // selection per orbital (kept tiles of X^Q(., i) over the rows of this item), then the rank update per batch of
            // kOrbBatch consecutive orbitals on the union of their tiles (zero rows where a tile is not kept for an
            // orbital: the same sum K += sum_i G_i G_i^T, fewer and deeper SYRK calls and scatters)
            constexpr int kOrbBatch = 4;
            if (!use_frozen) {
                m_oc_sel[it].assign(r, {});
                // a tile is kept when max |X(T, i)| > thr (the product rule max |X(T, i)| max |X(., i)| > thr was measured
                // worse: C16H34/TZVP t 1e-7 off by 3.4e-5 Eh, docs/QM_RI_OCCK_2026-11.md)
                std::vector<double> tmax(nt, 0.0);
                for (int i = 0; i < r; ++i) {
                    std::vector<int>& sel = m_oc_sel[it][i];
                    for (int T = 0; T < nt; ++T) {
                        tmax[T] = 0.0;
                        if (!U[(size_t)T * r + i]) continue;
                        const int fT = sp.tfirst[T], wT = sp.twidth[T];
                        double mx = 0.0;
                        for (int ql = 0; ql < cnt; ++ql) {
                            const double* x = Y.data() + (size_t)i * ldy + (size_t)ql * n + fT;
                            for (int a = 0; a < wT; ++a) mx = std::max(mx, std::abs(x[a]));
                        }
                        tmax[T] = mx;
                    }
                    for (int T = 0; T < nt; ++T)
                        if (U[(size_t)T * r + i] && tmax[T] > thr) sel.push_back(T);
                }
            }
            for (int i0 = 0; i0 < r; i0 += kOrbBatch) {
                const int i1 = std::min(r, i0 + kOrbBatch), nb = i1 - i0;
                stiles.clear();
                for (int i = i0; i < i1; ++i) stiles.insert(stiles.end(), m_oc_sel[it][i].begin(), m_oc_sel[it][i].end());
                std::sort(stiles.begin(), stiles.end());
                stiles.erase(std::unique(stiles.begin(), stiles.end()), stiles.end());
                if (stiles.empty()) continue;
                int ns = 0;
                spos.assign(stiles.size() + 1, 0);
                for (size_t s = 0; s < stiles.size(); ++s) {
                    spos[s] = ns;
                    ns += sp.twidth[stiles[s]];
                }
                spos[stiles.size()] = ns;
                const bool contiguous = sp.tfirst[stiles.back()] + sp.twidth[stiles.back()] - sp.tfirst[stiles.front()] == ns;
                G.setZero(ns, (Eigen::Index)nb * cnt);
                for (int i = i0; i < i1; ++i) {
                    const std::vector<int>& sel = m_oc_sel[it][i];
                    size_t s = 0;
                    for (int T : sel) {
                        while (stiles[s] != T) ++s;
                        for (int ql = 0; ql < cnt; ++ql)
                            std::memcpy(G.data() + ((size_t)(i - i0) * cnt + ql) * ns + spos[s],
                                        Y.data() + (size_t)i * ldy + (size_t)ql * n + sp.tfirst[T], sizeof(double) * (size_t)sp.twidth[T]);
                    }
                }
                fk += (double)ns * ns * cnt * nb;
                if (contiguous) {
                    const int lo = sp.tfirst[stiles.front()];
                    Kl.block(lo, lo, ns, ns).selfadjointView<Eigen::Lower>().rankUpdate(G, 1.0);
                } else {
                    Tmp.setZero(ns, ns);
                    Tmp.selfadjointView<Eigen::Lower>().rankUpdate(G, 1.0);
                    for (size_t sb = 0; sb < stiles.size(); ++sb)
                        for (size_t sa = sb; sa < stiles.size(); ++sa) {
                            const int fa = sp.tfirst[stiles[sa]], wa = sp.twidth[stiles[sa]];
                            const int fb = sp.tfirst[stiles[sb]], wb = sp.twidth[stiles[sb]];
                            if (sa == sb) {
                                for (int b = 0; b < wb; ++b)
                                    for (int a2 = b; a2 < wa; ++a2) Kl(fa + a2, fb + b) += Tmp(spos[sa] + a2, spos[sb] + b);
                            } else
                                Kl.block(fa, fb, wa, wb) += Tmp.block(spos[sa], spos[sb], wa, wb);
                        }
                }
            }
            kms += std::chrono::duration<double, std::milli>(clk::now() - tk).count();
        }
        fxt[tid] = fx;
        fkt[tid] = fk;
        xmst[tid] = xms;
        kmst[tid] = kms;
    }
    Eigen::MatrixXd Ks = Eigen::MatrixXd::Zero(n, n);
    for (int t = 0; t < threads; ++t)
        if (Kt[t].size())
            for (int q = 0; q < n; ++q)
                for (int m = q; m < n; ++m) Ks(m, q) += Kt[t](m, q);
    K.resize(n, n);
    for (int q = 0; q < n; ++q)
        for (int m = q; m < n; ++m) {
            K(m, q) = Ks(m, q);
            K(q, m) = Ks(m, q);
        }
    sparseCoulombFromG(g, J);
    double fx = 0.0, fk = 0.0, xms = 0.0, kms = 0.0;
    for (int t = 0; t < threads; ++t) {
        fx += fxt[t];
        fk += fkt[t];
        xms += xmst[t];
        kms += kmst[t];
    }
    // dense RI-K reference per build: X = B V 2 n^2 r, rank update n^2 r per fit row (r = the same rank)
    const double dense_x = 2.0 * n * (double)n * r * m_nfit, dense_k = (double)n * n * r * m_nfit;
    if (freeze_now) m_oc_sel_frozen = true;
    if (use_frozen) ++m_oc_frozen_builds;
    ++m_oc_builds;
    m_oc_fx += fx / dense_x;
    m_oc_fk += fk / dense_k;
    m_oc_ofrac += ofrac;
    m_oc_loc_ms += t_loc;
    m_oc_x_ms += xms / threads;
    m_oc_k_ms += kms / threads;
    return true;
}

// ---------------------------------------------------------------------------------
// 4g. (cont.) Local RI-K: setup tables, selection, kernel (Claude Generated, Nov 21 2026; header before section 4f's tables)
// ---------------------------------------------------------------------------------
void RIJK::setLocalKOverlap(const Matrix& S) const
{
    if (m_lk) m_lk->S = Eigen::MatrixXd(S);
}

void RIJK::setLocalKDipole(const Eigen::MatrixXd D[3]) const
{
    if (m_lk)
        for (int c = 0; c < 3; ++c) m_lk->Dip[c] = D[c];
}

void RIJK::setLocalKAllow(bool allow) const
{
    if (m_lk) m_lk->allow = allow;
}

bool RIJK::localKSelected() const { return m_lk && m_lk->selected; }
bool RIJK::localKActive() const { return m_lk && m_lk->selected && !m_lk->not_worth; }
bool RIJK::localKLastLocal() const { return m_lk && m_lk->last_local; }
long RIJK::localKBuilds() const { return m_lk ? m_lk->n_local : 0; }

std::string RIJK::takeLocalKStats() const
{
    if (!m_lk) return std::string();
    LocalK& lk = *m_lk;
    std::string s = fmt::format("local RI-K tau {:.1e}: {} selection build(s), {} local build(s), {} refused", lk.tau, lk.n_select, lk.n_local,
                                lk.n_refused);
    if (lk.n_refused > 0) s += " (last reason: " + lk.refused_why + ")";
    if (lk.selected && lk.not_worth)
        s += fmt::format("; the selection keeps too much for a faster local build: {} dense build(s) instead (exact RI-JK)", lk.n_dense_faster);
    if (lk.selected)
        s += fmt::format("; selection: orbitals {}, AO blocks {}, {} aux groups x {} AO row blocks x {} orbitals, {:.1f} % of the blocks kept, X flops {:.1f} %, "
                         "rank-update flops {:.1f} % of the dense kernel, kept X elements {:.1f} %, flops per local build X {:.3e} rank {:.3e} "
                         "(dense kernel X {:.3e} rank {:.3e}), {} row sub-blocks ({:.2f} staged per stored element), tables {:.1f} MB; localisation {} sweeps {:.0f} ms, selection build "
                         "{:.0f} ms, tables {:.0f} ms; per local build {:.1f} ms (tracking {:.1f} ms), smallest eigenvalue of the tracking "
                         "overlap {:.4f}",
                         lk.loc, lk.atom_blocks ? "atom" : "group", lk.ng, lk.nb, lk.r, 100.0 * lk.f_blocks, 100.0 * lk.f_x, 100.0 * lk.f_rank,
                         100.0 * lk.f_elem, lk.x_flops, lk.rank_flops, lk.f_xdense, lk.f_rdense, lk.ns, lk.staged_per_stored, lk.table_mb, lk.loc_sweeps, lk.loc_ms,
                         lk.sel_build_ms, lk.sel_ms, lk.n_local ? lk.local_ms / lk.n_local : 0.0, lk.n_local ? lk.track_ms / lk.n_local : 0.0,
                         lk.ev_min);
    if (lk.n_dense_staged > 0)
        s += fmt::format("; {} dense build(s) through the staged X step, {:.1f} ms each", lk.n_dense_staged, lk.dense_staged_ms / lk.n_dense_staged);
    lk.n_local = lk.n_select = lk.n_refused = lk.n_dense_faster = lk.n_dense_staged = 0;
    lk.local_ms = lk.track_ms = lk.dense_staged_ms = 0.0;
    lk.ev_min = 1.0;
    return s;
}

/// Row blocks and aux groups of the local RI-K (Claude Generated, Nov 21 2026): they depend on the setup only.
/// group_of: atom -> atom group (setup(): a heavy atom with its hydrogens). The kernel order keeps the functions of a
/// group together (makeColCompactTables with shell_unit), so a row block = the functions of one group; the aux group =
/// the fit rows of the atoms of the group. Row sub-blocks and staging tables: see the section header.
void RIJK::setupLocalK(const std::vector<int>& ao_atom, const std::vector<int>& auxfn_atom, const std::vector<int>& group_of, int ngroups,
                       bool atom_blocks)
{
    const ColCompact& cc = *m_cc;
    auto lk = std::make_shared<LocalK>();
    const int n = m_n, natoms = (int)group_of.size();
    lk->tau = m_opt.k_tau;
    lk->n = n;
    lk->nfit = m_nfit;
    lk->threads = std::max(1, m_opt.threads);
    lk->loc = m_opt.k_loc;
    lk->atom_blocks = atom_blocks;
    lk->atom_aos.assign((size_t)natoms, {});
    for (int m = 0; m < n; ++m) lk->atom_aos[(size_t)ao_atom[(size_t)m]].push_back(m);
    lk->b0.assign(1, 0);
    for (int mu = 1; mu < n; ++mu) {
        const int a0 = ao_atom[(size_t)cc.iperm[(size_t)mu - 1]], a1 = ao_atom[(size_t)cc.iperm[(size_t)mu]];
        // -qm.ri_k_blocks atom (Nov 21 2026): the kernel order keeps the functions of an atom together inside its group
        if (atom_blocks ? a0 != a1 : group_of[(size_t)a0] != group_of[(size_t)a1]) lk->b0.push_back(mu);
    }
    lk->b0.push_back(n);
    lk->nb = (int)lk->b0.size() - 1;
    const int nb = lk->nb;
    lk->row_block.resize((size_t)n);
    for (int M = 0; M < nb; ++M)
        for (int mu = lk->b0[M]; mu < lk->b0[M + 1]; ++mu) lk->row_block[(size_t)mu] = M;
    // Partners of each kernel row per column block (both triangles): smallest and largest partner, or none.
    std::vector<int> plo((size_t)n * nb, n), phi((size_t)n * nb, -1);
    auto touch = [&](int row, int k) {
        const size_t e = (size_t)row * nb + lk->row_block[(size_t)k];
        plo[e] = std::min(plo[e], k);
        phi[e] = std::max(phi[e], k);
    };
    for (int m = 0; m < n; ++m)
        for (int t = cc.runptr[m]; t < cc.runptr[m + 1]; ++t)
            for (int k = cc.run_k[(size_t)t]; k < cc.run_k[(size_t)t] + cc.run_len[(size_t)t]; ++k) {
                touch(m, k);
                touch(k, m);
            }
    // Row sub-blocks: the rows of a block are sorted by reach; cuts by dynamic programming, minimising the staged
    // elements  sum_s w_s kc_s + kSubCost per sub-block (the per-sub-block overhead: two GEMM calls)
    // (kc_s here = the columns of the sub-block alone; the staged prefix of a sub-block can be longer, see below).
    // P3 (L gathered per sub-block): 0.1 n .. 2 n within 5 % of each other, 0.5 n. Since Nov 22 2026 L is gathered once
    // per block, a sub-block costs less: 0.1 n instead of 0.5 n saves 4 % of the X flops (X GEMM 13.2 -> 12.4 thread-s
    // on (H2O)40, n = 1); 0.02 n the same; sub-blocks of 2 rows are slower (GEMM rate 879 instead of 977 GF/s).
    const double kSubCost = 0.1 * n;
    constexpr int kSubMin = 4;
    lk->sb0.clear();
    lk->bsub.assign((size_t)nb + 1, 0);
    std::vector<int> lo((size_t)nb), hi((size_t)nb);
    for (int I = 0; I < nb; ++I) {
        const int m0 = lk->b0[I], w = lk->b0[I + 1] - m0;
        std::vector<double> best((size_t)w + 1, std::numeric_limits<double>::max());
        std::vector<int> prev((size_t)w + 1, 0);
        best[0] = 0.0;
        for (int e = 1; e <= w; ++e) {
            std::fill(lo.begin(), lo.end(), n);
            std::fill(hi.begin(), hi.end(), -1);
            for (int a = e - 1; a >= 0; --a) {
                long kc = 0;
                for (int J = 0; J < nb; ++J) {
                    const size_t idx = (size_t)(m0 + a) * nb + J;
                    lo[(size_t)J] = std::min(lo[(size_t)J], plo[idx]);
                    hi[(size_t)J] = std::max(hi[(size_t)J], phi[idx]);
                    if (hi[(size_t)J] >= lo[(size_t)J]) kc += hi[(size_t)J] - lo[(size_t)J] + 1;
                }
                if (best[(size_t)a] == std::numeric_limits<double>::max() || (e - a < kSubMin && !(a == 0 && e == w))) continue;
                const double c = best[(size_t)a] + (double)(e - a) * (double)kc + kSubCost;
                if (c < best[(size_t)e]) {
                    best[(size_t)e] = c;
                    prev[(size_t)e] = a;
                }
            }
        }
        std::vector<int> cuts{ w };
        while (cuts.back() > 0) cuts.push_back(prev[(size_t)cuts.back()]);
        for (int c = (int)cuts.size() - 1; c > 0; --c) {
            lk->sb0.push_back(m0 + cuts[(size_t)c]);
            lk->sub_block.push_back(I);
        }
        lk->bsub[(size_t)I + 1] = (int)lk->sb0.size();
    }
    lk->ns = (int)lk->sb0.size();
    lk->sb0.push_back(n);
    // Staged columns and staging tables (Nov 22 2026, doc section 12; the layout is described at the fields).
    lk->skc.assign((size_t)lk->ns, 0);
    lk->skcLo.assign((size_t)lk->ns, 0);
    lk->skcUp.assign((size_t)lk->ns, 0);
    lk->bkcLo.assign((size_t)nb, 0);
    lk->bkcUp.assign((size_t)nb, 0);
    lk->bstage.assign((size_t)nb, 0);
    lk->segptr.assign((size_t)n + 1, 0);
    lk->dgptr.assign((size_t)lk->ns + 1, 0);
    lk->usptr.assign((size_t)lk->ns + 1, 0);
    lk->glptr.assign((size_t)nb + 1, 0);
    lk->guptr.assign((size_t)nb + 1, 0);
    double staged = 0.0;
    std::vector<int> pos((size_t)nb * n, -1);  // block I, kernel row kappa -> position in the lower or upper part of I
    std::vector<int> row_sub((size_t)n);
    {
        std::vector<int> tier((size_t)n), cl((size_t)nb), ch((size_t)nb), order;
        for (int I = 0; I < nb; ++I) {
            const int s0 = lk->bsub[(size_t)I], s1 = lk->bsub[(size_t)I + 1], up0 = lk->b0[I + 1];
            int* pI = pos.data() + (size_t)I * n;
            // own column ranges of each sub-block per column block, and the order of the tiers
            const int nsI = s1 - s0;
            std::vector<int> ol((size_t)nsI * nb, n), oh((size_t)nsI * nb, -1), kown((size_t)nsI, 0);
            for (int sidx = s0; sidx < s1; ++sidx)
                for (int J = 0; J < nb; ++J) {
                    int l = n, h = -1;
                    for (int m = lk->sb0[sidx]; m < lk->sb0[sidx + 1]; ++m) {
                        l = std::min(l, plo[(size_t)m * nb + J]);
                        h = std::max(h, phi[(size_t)m * nb + J]);
                    }
                    ol[(size_t)(sidx - s0) * nb + J] = l;
                    oh[(size_t)(sidx - s0) * nb + J] = h;
                    if (h >= l) kown[(size_t)(sidx - s0)] += h - l + 1;
                }
            order.resize((size_t)nsI);
            std::iota(order.begin(), order.end(), 0);
            std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return kown[(size_t)a] < kown[(size_t)b]; });
            std::fill(tier.begin(), tier.end(), -1);
            std::fill(cl.begin(), cl.end(), n);
            std::fill(ch.begin(), ch.end(), -1);
            std::vector<int> nlo((size_t)nsI, 0), nup((size_t)nsI, 0);
            int clo = 0, cup = 0;
            for (int t = 0; t < nsI; ++t) {
                const int so = order[(size_t)t];
                for (int J = 0; J < nb; ++J) {
                    const int l = ol[(size_t)so * nb + J], h = oh[(size_t)so * nb + J];
                    if (h < l) continue;
                    const int nl = std::min(cl[(size_t)J], l), nh = std::max(ch[(size_t)J], h);
                    for (int k = nl; k <= nh; ++k)
                        if (tier[(size_t)k] < 0) {
                            tier[(size_t)k] = t;
                            ++(k < up0 ? clo : cup);
                        }
                    cl[(size_t)J] = nl;
                    ch[(size_t)J] = nh;
                }
                nlo[(size_t)so] = clo;
                nup[(size_t)so] = cup;
            }
            // positions: by tier, then by kernel row; the gather lists of L follow the positions
            int plow = 0, pupp = 0;
            for (int t = 0; t < nsI; ++t)
                for (int k = 0; k < n; ++k) {
                    if (tier[(size_t)k] != t) continue;
                    const bool low = k < up0;
                    std::vector<int>& glo = low ? lk->gl_lo : lk->gu_lo;
                    std::vector<int>& gln = low ? lk->gl_len : lk->gu_len;
                    const int first = low ? lk->glptr[(size_t)I] : lk->guptr[(size_t)I];
                    if ((int)glo.size() > first && glo.back() + gln.back() == k && pI[k - 1] == (low ? plow : pupp) - 1)
                        ++gln.back();
                    else {
                        glo.push_back(k);
                        gln.push_back(1);
                    }
                    pI[k] = low ? plow++ : pupp++;
                }
            lk->glptr[(size_t)I + 1] = (int)lk->gl_lo.size();
            lk->guptr[(size_t)I + 1] = (int)lk->gu_lo.size();
            lk->bkcLo[(size_t)I] = plow;
            lk->bkcUp[(size_t)I] = pupp;
            lk->max_kcLo = std::max(lk->max_kcLo, plow);
            lk->max_kcUp = std::max(lk->max_kcUp, pupp);
            lk->max_w = std::max(lk->max_w, lk->b0[I + 1] - lk->b0[I]);
            for (int sidx = s0; sidx < s1; ++sidx) {
                const int r0 = lk->sb0[sidx], r1 = lk->sb0[sidx + 1], w = r1 - r0;
                const int kl = nlo[(size_t)(sidx - s0)], ku = nup[(size_t)(sidx - s0)];
                lk->skcLo[(size_t)sidx] = kl;
                lk->skcUp[(size_t)sidx] = ku;
                lk->skc[(size_t)sidx] = kl + ku;
                staged += (double)(kl + ku) * w;
                lk->bstage[(size_t)I] += (Eigen::Index)(kl + ku) * w;
                for (int m = r0; m < r1; ++m) {
                    row_sub[(size_t)m] = sidx;
                    for (int t = cc.runptr[m]; t < cc.runptr[m + 1]; ++t) {  // lower runs, cut where the positions jump
                        int k = cc.run_k[(size_t)t];
                        const int kend = k + cc.run_len[(size_t)t];
                        while (k < kend) {
                            int e = k + 1;
                            while (e < kend && pI[e] == pI[e - 1] + 1) ++e;
                            lk->seg_dst.push_back(pI[k]);
                            lk->seg_src.push_back(cc.run_src[(size_t)t] + (k - cc.run_k[(size_t)t]));
                            lk->seg_len.push_back(e - k);
                            k = e;
                        }
                    }
                    lk->segptr[(size_t)m + 1] = (int)lk->seg_dst.size();
                }
            }
        }
    }
    // pieces of later rows: the run [k0, k0 + len) of row m, cut at the sub-block boundaries, minus the diagonal
    // element, is column m of the rows k0 .. of the sub-blocks it crosses: in the lower part (m in the same block,
    // one element per staged row) or in the upper part (m in a later block, one copy). Rows m ascending = sources ascending.
    {
        std::vector<std::vector<std::array<int, 3>>> pd((size_t)lk->ns), pu((size_t)lk->ns);
        std::vector<std::vector<Eigen::Index>> sd((size_t)lk->ns), su((size_t)lk->ns);
        for (int m = 0; m < n; ++m) {
            const int Jm = lk->row_block[(size_t)m];
            for (int t = cc.runptr[m]; t < cc.runptr[m + 1]; ++t) {
                int k = cc.run_k[(size_t)t];
                const int kend = std::min(m, k + cc.run_len[(size_t)t]);  // k < m only
                while (k < kend) {
                    const int sb = row_sub[(size_t)k], len = std::min(kend, lk->sb0[sb + 1]) - k, Ib = lk->sub_block[(size_t)sb];
                    const std::array<int, 3> e{ pos[(size_t)Ib * n + m], k - lk->sb0[sb], len };
                    (Ib == Jm ? pd : pu)[(size_t)sb].push_back(e);
                    (Ib == Jm ? sd : su)[(size_t)sb].push_back(cc.run_src[(size_t)t] + (k - cc.run_k[(size_t)t]));
                    k += len;
                }
            }
        }
        for (int sb = 0; sb < lk->ns; ++sb) {
            for (size_t e = 0; e < pd[(size_t)sb].size(); ++e) {
                lk->dg_dst.push_back(pd[(size_t)sb][e][0]);
                lk->dg_i0.push_back(pd[(size_t)sb][e][1]);
                lk->dg_len.push_back(pd[(size_t)sb][e][2]);
                lk->dg_src.push_back(sd[(size_t)sb][e]);
            }
            lk->dgptr[(size_t)sb + 1] = (int)lk->dg_dst.size();
            for (size_t e = 0; e < pu[(size_t)sb].size(); ++e) {
                lk->us_dst.push_back(pu[(size_t)sb][e][0]);
                lk->us_i0.push_back(pu[(size_t)sb][e][1]);
                lk->us_len.push_back(pu[(size_t)sb][e][2]);
                lk->us_src.push_back(su[(size_t)sb][e]);
            }
            lk->usptr[(size_t)sb + 1] = (int)lk->us_dst.size();
        }
        lk->ugptr.assign((size_t)lk->ns + 1, 0);
        for (int sb = 0; sb < lk->ns; ++sb) {
            for (int t = lk->usptr[(size_t)sb]; t < lk->usptr[(size_t)sb + 1]; ++t) {
                if (t > lk->usptr[(size_t)sb] && lk->us_i0[(size_t)t] == lk->us_i0[(size_t)t - 1] && lk->us_len[(size_t)t] == lk->us_len[(size_t)t - 1]
                    && lk->us_dst[(size_t)t] == lk->us_dst[(size_t)t - 1] + 1)
                    ++lk->ug_n.back();
                else {
                    lk->ug_first.push_back(t);
                    lk->ug_n.push_back(1);
                }
            }
            lk->ugptr[(size_t)sb + 1] = (int)lk->ug_first.size();
        }
    }
    lk->staged_per_stored = staged / (2.0 * (double)cc.nnz - n);
    lk->ng = ngroups;
    lk->grows.assign((size_t)ngroups, {});
    lk->row_group.assign((size_t)m_nfit, 0);
    for (int Q = 0; Q < m_nfit; ++Q) {
        const int g = group_of[(size_t)auxfn_atom[(size_t)Q]];
        lk->row_group[(size_t)Q] = g;
        lk->grows[(size_t)g].push_back(Q);
    }
    m_lk = lk;
}

/// After the selection build: S = { w > tau } and the tables of the local kernel. Claude Generated (Nov 21 2026).
void RIJK::localKSelect() const
{
    LocalK& lk = *m_lk;
    const ColCompact& cc = *m_cc;
    const auto t0 = std::chrono::steady_clock::now();
    const int nb = lk.nb, ng = lk.ng, r = lk.r, n = lk.n;
    const size_t tot = (size_t)ng * nb * r;
    std::vector<float>& w = lk.rec[0];
    for (size_t t = 1; t < lk.rec.size(); ++t) {
        const std::vector<float>& o = lk.rec[t];
        for (size_t i = 0; i < tot; ++i)
            if (o[i] > w[i]) w[i] = o[i];
    }
    lk.groups.assign((size_t)ng, {});
    lk.batches.clear();
    // Measured (24 threads, one machine): chunk of the rank update = the fit rows whose kept X is about 3 MB (C64H130: 2 MB
    // 28.9, 4 MB 17.9, 8 MB 19.1, 16 MB 25.4 thread-s in the rank update; (H2O)40: 2 MB 17.6, 4 MB 18.6); batch of the X
    // step = 4 rows ((H2O)40: 1 row 16.8, 2 rows 12.5, 4 rows 12.5, 8 rows 13.0, 32 rows 11.4 thread-s in staging + gather,
    // with too few batches for 24 threads at 32).
    constexpr double kZBytes = 3.0e6;
    // Nov 22 2026 (doc section 12; with the in-place pair kernel, (H2O)40, n = 1 each): chunk of 1 / 2 / 3 / 4 fit rows
    // 18.1 / 15.1 / 13.6 / 14.5 thread-s in the rank update, 6 rows per X batch 16.9: 3 MB stays. Tiles of J of the pair
    // loop: none 13.8, 0.2 MB 13.3, 0.5 MB 12.9, 1 MB 12.7 thread-s; C64H130 13.0-13.2 with and without.
    constexpr double kTileBytes = 1.0e6;
    // Lever 1 (Nov 21 2026, re-measured with Boys orbitals, n = 1): per local build 1953 ms at 4 rows, 1971 at 2, 2063 at 8,
    // 2248 at 16, 2437 at 32 on (H2O)40; C64H130 1622 / 1689 / 1912 ms at 4 / 8 / 16: larger batches gather L less often
    // but the staging of the upper triangle then reads rows that have left the cache.
    // Nov 22 2026 (L gathered once per block, tile order; (H2O)40, n = 1): 4 / 6 / 8 rows: gather of L 2.9 / 1.9 / 1.7,
    // staging 5.2 / 5.7 / 6.7 thread-s, local build 1758 / 1764 / 1853 ms; 2 rows (before the tile order) slower. 4 stays.
    constexpr int kMaxCnt = 8, kBatchRows = 4;
    const float tau = (float)lk.tau;
    double kept = 0.0, xf = 0.0, rf = 0.0, tab = 0.0, kel = 0.0;
    lk.max_z = 0;
    lk.max_batch = 1;
    lk.max_o = 0;
#pragma omp parallel for schedule(dynamic) num_threads(lk.threads) reduction(+ : kept, xf, rf, tab, kel)
    for (int g = 0; g < ng; ++g) {
        LocalK::Group& G = lk.groups[(size_t)g];
        G.optr.assign((size_t)nb + 1, 0);
        G.zoff.assign((size_t)nb + 1, 0);
        for (int M = 0; M < nb; ++M) {
            const float* wm = w.data() + ((size_t)g * nb + M) * r;
            for (int i = 0; i < r; ++i)
                if (wm[i] > tau) G.oidx.push_back(i);
            G.optr[(size_t)M + 1] = (int)G.oidx.size();
            const int no = G.optr[(size_t)M + 1] - G.optr[(size_t)M], wM = lk.b0[M + 1] - lk.b0[M];
            G.zoff[(size_t)M + 1] = G.zoff[(size_t)M] + (Eigen::Index)wM * no;
            G.max_o = std::max(G.max_o, no);
        }
        kept += (double)G.oidx.size();
        kel += (double)G.zoff[(size_t)nb] * (double)lk.grows[(size_t)g].size();
        const double zb = 8.0 * (double)G.zoff[(size_t)nb];
        G.cnt = zb > 0.0 ? std::clamp((int)(kZBytes / zb), 1, kMaxCnt) : kMaxCnt;
        G.tile.assign(1, 0);
        for (int M = 0; M < nb; ++M)
            if (8.0 * G.cnt * (double)(G.zoff[(size_t)M + 1] - G.zoff[(size_t)G.tile.back()]) >= kTileBytes || M == nb - 1) G.tile.push_back(M + 1);
        // pairs (I, J < I) with common orbitals
        G.pptr.assign((size_t)nb + 1, 0);
        const double nG = (double)lk.grows[(size_t)g].size();
        for (int I = 0; I < nb; ++I) {
            const int* oi = G.oidx.data() + G.optr[(size_t)I];
            const int ni = G.optr[(size_t)I + 1] - G.optr[(size_t)I], wI = lk.b0[I + 1] - lk.b0[I];
            for (int sb = lk.bsub[(size_t)I]; sb < lk.bsub[(size_t)I + 1]; ++sb)
                xf += nG * 2.0 * lk.skc[(size_t)sb] * (lk.sb0[sb + 1] - lk.sb0[sb]) * ni;
            rf += nG * (double)wI * (wI + 1) * ni;
            if (ni > 0)
                for (int J = 0; J < I; ++J) {
                    const int* oj = G.oidx.data() + G.optr[(size_t)J];
                    const int nj = G.optr[(size_t)J + 1] - G.optr[(size_t)J];
                    LocalK::Pair p;
                    p.J = J;
                    p.ptr = (int)G.posI.size();
                    bool runI = true, runJ = true;
                    for (int a = 0, b = 0; a < ni && b < nj;) {
                        if (oi[a] < oj[b]) ++a;
                        else if (oi[a] > oj[b]) ++b;
                        else {
                            if (p.len > 0) {
                                runI = runI && G.posI.back() + 1 == a;
                                runJ = runJ && G.posJ.back() + 1 == b;
                            }
                            G.posI.push_back(a++);
                            G.posJ.push_back(b++);
                            ++p.len;
                        }
                    }
                    if (p.len == 0) continue;
                    if (runI) p.cI = G.posI[(size_t)p.ptr];
                    if (runJ) p.cJ = G.posJ[(size_t)p.ptr];
                    if (runI && runJ) {
                        G.posI.resize((size_t)p.ptr);  // a run on both sides needs no position list
                        G.posJ.resize((size_t)p.ptr);
                    }
                    rf += nG * 2.0 * wI * (lk.b0[J + 1] - lk.b0[J]) * p.len;
                    G.pairs.push_back(p);
                }
            G.pptr[(size_t)I + 1] = (int)G.pairs.size();
        }
        tab += (double)(G.oidx.size() + G.posI.size() + G.posJ.size()) * 4.0 + (double)G.pairs.size() * sizeof(LocalK::Pair);
    }
    for (int g = 0; g < ng; ++g) {
        const LocalK::Group& G = lk.groups[(size_t)g];
        const int R = (int)lk.grows[(size_t)g].size();
        const int nqb = std::max(G.cnt, kBatchRows / G.cnt * G.cnt);  // rows per batch: whole chunks
        for (int q0 = 0; q0 < R; q0 += nqb) lk.batches.push_back({ g, q0, std::min(nqb, R - q0) });
        lk.max_z = std::max(lk.max_z, (Eigen::Index)nqb * G.zoff[(size_t)nb]);
        lk.max_batch = std::max(lk.max_batch, nqb);
        lk.max_o = std::max(lk.max_o, G.max_o);
    }
    // dense kernel of this setup for the fractions (the flop formulas of the CURCUMA_QM_RI_PROFILE line)
    double x_dense = 0.0;
    for (const ColCompact::Block& bl : cc.blocks) x_dense += 2.0 * r * (double)bl.w * (2.0 * (bl.m0 - bl.klo) + bl.w);
    x_dense *= m_nfit;
    const double k_dense = (double)n * (n + 1) * r * m_nfit;
    lk.f_blocks = kept / (double)tot;
    lk.f_elem = kel / ((double)m_nfit * n * r);
    lk.f_xdense = x_dense;
    lk.f_rdense = k_dense;
    lk.x_flops = xf;
    lk.rank_flops = rf;
    lk.f_x = xf / x_dense;
    lk.f_rank = rf / k_dense;
    lk.table_mb = tab / 1.0e6;
    // Is the local build worth it? The block-sparse kernels run at about 0.55 (X step with staging and gathers) and 0.63
    // (rank update) of the rates of the dense kernel (measured: (H2O)40, C64H130, 24 threads). When the estimated time
    // is not below 90 % of the dense build the dense kernel runs: the result is then the dense RI-JK (no approximation).
    // Nov 23 2026 (doc section 13): the dense builds of such a run now take localKDense, which is faster than the band
    // kernel this rule compares with (0.82 / 0.89 / 0.98 of its time on (H2O)40 / aaa-bglc.conf76 / C64H130). The rule
    // was NOT changed: its 90 % are 90 % of the band kernel, so a system at the limit now gains nothing against the
    // dense build that would run instead (aaa-bglc.conf76: local build 0.87 of localKDense, measured).
    // CURCUMA_QM_RI_LOCALK_FORCE=1 keeps the local kernel regardless (tests on small molecules).
    const char* force = std::getenv("CURCUMA_QM_RI_LOCALK_FORCE");
    lk.not_worth = !(force && force[0] == '1') && xf / 0.55 + rf / 0.63 >= 0.9 * (x_dense + k_dense);
    std::vector<std::vector<float>>().swap(lk.rec);
    lk.selected = true;
    lk.checked = false;
    lk.sel_ms = msSince(t0);
}

/// Claude Generated (Nov 23 2026): the staging loops of localKKernel (Nov 22 2026) as one function, see the declaration.
void RIJK::LocalK::stageBlock(int I, const double* Tc, Eigen::Index nnz, const int* rows, int c, const double* g, double* Js, double* S, double* pr,
                              double* tp) const
{
    auto lap = [&](int i) {
        if (!pr) return;
        const double t = profSeconds();
        pr[i] += t - *tp;
        *tp = t;
    };
    const int sb0I = bsub[(size_t)I], sb1I = bsub[(size_t)I + 1];
    std::fill_n(S, (size_t)bstage[(size_t)I] * c, 0.0);
    lap(8);
    size_t off = 0;
    for (int sb = sb0I; sb < sb1I; ++sb) {
        const int r0 = sb0[sb], ws = sb0[sb + 1] - r0, kcl = skcLo[(size_t)sb], kcu = skcUp[(size_t)sb];
        double* Sl = S + off;
        off += (size_t)(kcl + kcu) * ws * c;
        for (int ql = 0; ql < c; ++ql) {
            const double* tq = Tc + (size_t)rows[ql] * nnz;
            const double gq = g[(size_t)rows[ql]];
            double* Aq = Sl + (size_t)ql * ws * kcl;
            double* ai = Aq;
            for (int m = r0; m < r0 + ws; ++m, ai += kcl)
                for (int t = segptr[(size_t)m]; t < segptr[(size_t)m + 1]; ++t) {
                    const double* src = tq + seg_src[(size_t)t];
                    double* d = ai + seg_dst[(size_t)t];
                    double* js = Js + seg_src[(size_t)t];
                    for (int j2 = 0; j2 < seg_len[(size_t)t]; ++j2) {
                        d[j2] = src[j2];
                        js[j2] += gq * src[j2];
                    }
                }
            for (int t = dgptr[(size_t)sb]; t < dgptr[(size_t)sb + 1]; ++t) {
                const double* src = tq + dg_src[(size_t)t];
                double* d = Aq + (size_t)dg_i0[(size_t)t] * kcl + dg_dst[(size_t)t];
                for (int j2 = 0; j2 < dg_len[(size_t)t]; ++j2) d[(size_t)j2 * kcl] = src[j2];
            }
        }
    }
    lap(9);
    off = 0;
    for (int sb = sb0I; sb < sb1I; ++sb) {
        const int ws = sb0[sb + 1] - sb0[sb], kcl = skcLo[(size_t)sb], kcu = skcUp[(size_t)sb];
        const Eigen::Index cw = (Eigen::Index)c * ws;
        double* Su = S + off + (size_t)kcl * cw;
        off += (size_t)(kcl + kcu) * cw;
        for (int ug = ugptr[(size_t)sb]; ug < ugptr[(size_t)sb + 1]; ++ug) {
            const int t0 = ug_first[(size_t)ug], nk = ug_n[(size_t)ug], len = us_len[(size_t)t0];
            const Eigen::Index* srcs = us_src.data() + t0;
            double* d0 = Su + (size_t)us_dst[(size_t)t0] * cw + us_i0[(size_t)t0];
            for (int ql = 0; ql < c; ++ql) {
                const double* tq = Tc + (size_t)rows[ql] * nnz;
                double* d = d0 + (size_t)ql * ws;
                for (int kk = 0; kk < nk; ++kk, d += cw) {
                    const double* src = tq + srcs[kk];
                    for (int j2 = 0; j2 < len; ++j2) d[j2] = src[j2];
                }
            }
        }
    }
    lap(1);
}

namespace {
/// Rank update of one block pair of the local RI-K whose common orbitals are NOT one run in both column lists (Claude
/// Generated, Nov 22 2026; docs/QM_RI_LOCALK_2026-11.md section 12):
///   C (w x wJ, leading dimension ldc) += sum over the common columns of a_col b_col^T.
/// zi (w rows) and zj (wJ rows) are the kept X of the two blocks as they lie in the chunk, cnt consecutive columns per
/// orbital; the common orbitals are the len positions posI[] / posJ[] of the two column lists (cI / cJ >= 0: a run that
/// starts there). The columns are read in place. A BLAS call needs both operands as contiguous matrices; the copy
/// of the common columns for it took 5.4 of the 15.0 thread seconds of the rank update on (H2O)40.
/// Kernel: the common columns in slices of about kSlice (the operands of a slice stay in the L1 cache); per slice
/// the 12 x 4 tiles of C are held in registers, one pass over the slice per tile (AVX2 + FMA; plain loops with the
/// same sums otherwise). Rows are read four at a time: up to 3 doubles behind a column of zi are read and dropped, the
/// caller's buffer has that slack.
void lkPairUpdate(const double* zi, int w, const double* zj, int wJ, int cnt, int len, const int* posI, const int* posJ, int cI, int cJ,
                  double* C, Eigen::Index ldc)
{
    constexpr int kSlice = 64;
    const size_t sa = (size_t)cnt * w, sb = (size_t)cnt * wJ;
    const int ko = std::max(1, kSlice / cnt);
    for (int cb = 0; cb < len; cb += ko) {
        const int ce = std::min(len, cb + ko);
        for (int i0 = 0; i0 < w; i0 += 12) {
            const int nr = std::min(12, w - i0);
            for (int j0 = 0; j0 < wJ; j0 += 4) {
                const int nc = std::min(4, wJ - j0);
                alignas(32) double acc[4][12];
#if defined(__AVX2__) && defined(__FMA__)
                const int nv = (nr + 3) / 4;  // row vectors of the tile
                if (nc == 4 && nv == 3) {
                    __m256d c00 = _mm256_setzero_pd(), c01 = c00, c02 = c00, c10 = c00, c11 = c00, c12 = c00, c20 = c00, c21 = c00, c22 = c00,
                            c30 = c00, c31 = c00, c32 = c00;
                    for (int c = cb; c < ce; ++c) {
                        const double* pa = zi + (size_t)(cI >= 0 ? cI + c : posI[c]) * sa + i0;
                        const double* pb = zj + (size_t)(cJ >= 0 ? cJ + c : posJ[c]) * sb + j0;
                        for (int q = 0; q < cnt; ++q, pa += w, pb += wJ) {
                            const __m256d a0 = _mm256_loadu_pd(pa), a1 = _mm256_loadu_pd(pa + 4), a2 = _mm256_loadu_pd(pa + 8);
                            __m256d b = _mm256_broadcast_sd(pb);
                            c00 = _mm256_fmadd_pd(a0, b, c00);
                            c01 = _mm256_fmadd_pd(a1, b, c01);
                            c02 = _mm256_fmadd_pd(a2, b, c02);
                            b = _mm256_broadcast_sd(pb + 1);
                            c10 = _mm256_fmadd_pd(a0, b, c10);
                            c11 = _mm256_fmadd_pd(a1, b, c11);
                            c12 = _mm256_fmadd_pd(a2, b, c12);
                            b = _mm256_broadcast_sd(pb + 2);
                            c20 = _mm256_fmadd_pd(a0, b, c20);
                            c21 = _mm256_fmadd_pd(a1, b, c21);
                            c22 = _mm256_fmadd_pd(a2, b, c22);
                            b = _mm256_broadcast_sd(pb + 3);
                            c30 = _mm256_fmadd_pd(a0, b, c30);
                            c31 = _mm256_fmadd_pd(a1, b, c31);
                            c32 = _mm256_fmadd_pd(a2, b, c32);
                        }
                    }
                    _mm256_store_pd(acc[0], c00);
                    _mm256_store_pd(acc[0] + 4, c01);
                    _mm256_store_pd(acc[0] + 8, c02);
                    _mm256_store_pd(acc[1], c10);
                    _mm256_store_pd(acc[1] + 4, c11);
                    _mm256_store_pd(acc[1] + 8, c12);
                    _mm256_store_pd(acc[2], c20);
                    _mm256_store_pd(acc[2] + 4, c21);
                    _mm256_store_pd(acc[2] + 8, c22);
                    _mm256_store_pd(acc[3], c30);
                    _mm256_store_pd(acc[3] + 4, c31);
                    _mm256_store_pd(acc[3] + 8, c32);
                } else {  // edge tiles: fewer than 4 columns or at most 8 rows
                    __m256d cv[4][3];
                    for (int j = 0; j < 4; ++j)
                        for (int v = 0; v < 3; ++v) cv[j][v] = _mm256_setzero_pd();
                    for (int c = cb; c < ce; ++c) {
                        const double* pa = zi + (size_t)(cI >= 0 ? cI + c : posI[c]) * sa + i0;
                        const double* pb = zj + (size_t)(cJ >= 0 ? cJ + c : posJ[c]) * sb + j0;
                        for (int q = 0; q < cnt; ++q, pa += w, pb += wJ)
                            for (int j = 0; j < nc; ++j) {
                                const __m256d b = _mm256_broadcast_sd(pb + j);
                                for (int v = 0; v < nv; ++v) cv[j][v] = _mm256_fmadd_pd(_mm256_loadu_pd(pa + 4 * v), b, cv[j][v]);
                            }
                    }
                    for (int j = 0; j < nc; ++j)
                        for (int v = 0; v < nv; ++v) _mm256_store_pd(acc[j] + 4 * v, cv[j][v]);
                }
#else
                for (int j = 0; j < nc; ++j)
                    for (int i = 0; i < nr; ++i) acc[j][i] = 0.0;
                for (int c = cb; c < ce; ++c) {
                    const double* pa = zi + (size_t)(cI >= 0 ? cI + c : posI[c]) * sa + i0;
                    const double* pb = zj + (size_t)(cJ >= 0 ? cJ + c : posJ[c]) * sb + j0;
                    for (int q = 0; q < cnt; ++q, pa += w, pb += wJ)
                        for (int j = 0; j < nc; ++j)
                            for (int i = 0; i < nr; ++i) acc[j][i] += pa[i] * pb[j];
                }
#endif
                for (int j = 0; j < nc; ++j) {
                    double* cj = C + (size_t)(j0 + j) * ldc + i0;
                    for (int i = 0; i < nr; ++i) cj[i] += acc[j][i];
                }
            }
        }
    }
}
}  // namespace

/// One local build: J (dense fit) and K~ from the kept blocks. Lk: the tracked factor in kernel order (rows) and in
/// the orbital order of the selection (columns). Claude Generated (Nov 21 2026); the layout is in the section header.
void RIJK::localKKernel(const Matrix& P, const Eigen::MatrixXd& Lk, Matrix& J, Matrix& K) const
{
    using OStride = Eigen::OuterStride<>;
    using CMap = Eigen::Map<const Eigen::MatrixXd, 0, OStride>;
    using MMap = Eigen::Map<Eigen::MatrixXd, 0, OStride>;
    constexpr int kSlots = 64;  // as buildStoredBlocked: a constant, so that K does not depend on the thread count
    LocalK& lk = *m_lk;
    const ColCompact& cc = *m_cc;
    const int n = m_n, threads = std::max(1, m_opt.threads), nb = lk.nb;
    const Eigen::Index nnz = cc.nnz, np = npair();
    const double* Tc = m_Tc.data();
    // weights of g_Q = Tr(B^Q P) on the stored columns: P_mm on the diagonal, P_mk + P_km off it (packContractionWeights)
    std::vector<double> wc((size_t)nnz);
#pragma omp parallel for schedule(static) num_threads(threads)
    for (Eigen::Index c = 0; c < nnz; ++c) {
        const int m = cc.cm[(size_t)c], k = cc.ck[(size_t)c];
        wc[(size_t)c] = m == k ? P(m, m) : P(m, k) + P(k, m);
    }
    const int nbatch = (int)lk.batches.size();
    const int nslot = std::min(kSlots, std::max(1, nbatch));
    // K and J slots (J on the stored columns): kept between the builds of a selection, zeroed in parallel below
    const bool slots_new = (int)lk.Kt.size() != nslot || (Eigen::Index)lk.Jt.size() != (Eigen::Index)nslot * nnz;
    if (slots_new) {
        lk.Kt.assign((size_t)nslot, Eigen::MatrixXd());
        std::vector<double>().swap(lk.Jt);
        lk.Jt.resize((size_t)nslot * nnz);
    }
    std::vector<double> g((size_t)std::max(1, m_nfit), 0.0);
    std::vector<std::atomic<int>> absorbed((size_t)nslot);
    for (auto& a : absorbed) a.store(0, std::memory_order_relaxed);
    std::atomic<int> next_batch{ 0 };
    static const bool profile = [] {
        const char* e = std::getenv("CURCUMA_QM_RI_PROFILE");
        return e && e[0] == '1';
    }();
    std::vector<std::array<double, 10>> pt(profile ? (size_t)threads : 0, std::array<double, 10>{});  // g, upper staging, gather L, GEMM, copy, wait, rank update, unused, zero fill, lower staging with J
    const double tw0 = profSeconds();
    double tzero = 0.0;
#pragma omp parallel num_threads(threads)
    {
#ifdef _OPENMP
        const int tid = omp_get_thread_num();
#else
        const int tid = 0;
#endif
#pragma omp for schedule(static)
        for (int s = 0; s < nslot; ++s) {
            if (slots_new) lk.Kt[(size_t)s].resize(n, n);
            for (int q = 0; q < n; ++q) std::fill_n(lk.Kt[(size_t)s].data() + (size_t)q * n + q, (size_t)(n - q), 0.0);  // only the lower triangle is used
            std::fill_n(lk.Jt.data() + (size_t)s * nnz, (size_t)nnz, 0.0);
        }
#pragma omp single
        tzero = profSeconds() - tw0;
        constexpr size_t kStageDoubles = 125000;  // staging buffer of one GEMM (1 MB)
        std::vector<double> S1(std::max(kStageDoubles, (size_t)*std::max_element(lk.bstage.begin(), lk.bstage.end()))), Lgl((size_t)std::max(1, lk.max_kcLo) * std::max(1, lk.max_o)),
            Lgu((size_t)std::max(1, lk.max_kcUp) * std::max(1, lk.max_o)),
            Tb((size_t)lk.max_batch * lk.max_w * std::max(1, lk.max_o)), Z((size_t)std::max<Eigen::Index>(1, lk.max_z) + 8);  // + 8: lkPairUpdate reads up to 3 doubles behind a column
        std::vector<int> pcur((size_t)nb, 0);
        double* pr = profile ? pt[(size_t)tid].data() : nullptr;
        double tp = 0.0;
        auto lap = [&](int i) {
            if (!pr) return;
            const double t = profSeconds();
            pr[i] += t - tp;
            tp = t;
        };
        for (;;) {
            const int b = next_batch.fetch_add(1, std::memory_order_relaxed);
            if (b >= nbatch) break;
            const int gi = lk.batches[(size_t)b][0], q0 = lk.batches[(size_t)b][1], nq = lk.batches[(size_t)b][2];
            const LocalK::Group& G = lk.groups[(size_t)gi];
            const int* rows = lk.grows[(size_t)gi].data() + q0;
            const int cnt = G.cnt;
            const size_t zs = (size_t)G.zoff[(size_t)nb];  // doubles of the kept X of one fit row
            if (pr) tp = profSeconds();
            // The slot of the batch is taken BEFORE the work on it (Nov 22 2026, doc section 12): J is summed into the
            // slot while the fit rows are in the cache (below), which needs the fixed order per slot already here. A
            // batch waits for the batch nslot before it; with fewer threads than slots that one is long finished.
            const int s = b % nslot, kq = b / nslot;
            while (absorbed[(size_t)s].load(std::memory_order_acquire) != kq) std::this_thread::yield();
            lap(5);
            // g_q = B^q . w. J_slot += g_q B^q is added where the lower part of a block is staged (every stored element
            // is copied there exactly once), so that the separate J pass over the whole tensor (J = sum_Q g_Q B^Q, 141 ms
            // of wall time per build on (H2O)40) is not needed; blocks without a kept orbital add their rows directly.
            double* Js = lk.Jt.data() + (size_t)s * nnz;
            for (int q = 0; q < nq; ++q)
                g[(size_t)rows[q]] = Eigen::Map<const Eigen::VectorXd>(Tc + (size_t)rows[q] * nnz, nnz).dot(Eigen::Map<const Eigen::VectorXd>(wc.data(), nnz));
            lap(0);
            // X step (Nov 22 2026, doc section 12): per block I the rows of L are gathered once (lower and upper part, in
            // the order of the staged positions); per row sub-block s and c fit rows two GEMMs on prefixes of them,
            //   T = Slo^T Llo[0 : kcLo] + Sup Lup[0 : kcUp],
            // Slo (kcLo x c ws) filled from the stored runs of the rows of s, Sup (c ws x kcUp) from the stored elements of
            // later rows; the result is copied into the chunks of Z.
            for (int I = 0; I < nb; ++I) {
                const int nO = G.optr[(size_t)I + 1] - G.optr[(size_t)I];
                if (nO == 0) {  // nothing staged for this block: its part of J directly
                    for (int q = 0; q < nq; ++q) {
                        const double* tq = Tc + (size_t)rows[q] * nnz;
                        const double gq = g[(size_t)rows[q]];
                        for (int t = lk.segptr[(size_t)lk.b0[I]]; t < lk.segptr[(size_t)lk.b0[I + 1]]; ++t) {
                            const double* src = tq + lk.seg_src[(size_t)t];
                            double* js = Js + lk.seg_src[(size_t)t];
                            for (int j2 = 0; j2 < lk.seg_len[(size_t)t]; ++j2) js[j2] += gq * src[j2];
                        }
                    }
                    lap(0);
                    continue;
                }
                const int mI = lk.b0[I], wI = lk.b0[I + 1] - mI;
                const int* oi = G.oidx.data() + G.optr[(size_t)I];
                const int bl = lk.bkcLo[(size_t)I], bu = lk.bkcUp[(size_t)I];
                for (int o = 0; o < nO; ++o) {
                    const double* lc = Lk.data() + (size_t)oi[o] * n;
                    double* lg = Lgl.data() + (size_t)o * bl;
                    for (int x = lk.glptr[(size_t)I]; x < lk.glptr[(size_t)I + 1]; ++x) {
                        const int len = lk.gl_len[(size_t)x];
                        std::memcpy(lg, lc + lk.gl_lo[(size_t)x], sizeof(double) * (size_t)len);
                        lg += len;
                    }
                    lg = Lgu.data() + (size_t)o * bu;
                    for (int x = lk.guptr[(size_t)I]; x < lk.guptr[(size_t)I + 1]; ++x) {
                        const int len = lk.gu_len[(size_t)x];
                        std::memcpy(lg, lc + lk.gu_lo[(size_t)x], sizeof(double) * (size_t)len);
                        lg += len;
                    }
                }
                lap(2);
                // c fit rows at a time: all sub-blocks of the block are staged (lower parts, then upper parts: the upper
                // parts of the sub-blocks read the same tiles of the later rows), then one pair of GEMMs per sub-block
                const int sb0I = lk.bsub[(size_t)I], sb1I = lk.bsub[(size_t)I + 1];
                const int cs = std::clamp((int)(kStageDoubles / (size_t)std::max<Eigen::Index>(1, lk.bstage[(size_t)I])), 1, nq);
                for (int qa = 0; qa < nq; qa += cs) {
                    const int c = std::min(cs, nq - qa);
                    lk.stageBlock(I, Tc, nnz, rows + qa, c, g.data(), Js, S1.data(), pr, &tp);
                    size_t off = 0;
                    for (int sb = sb0I; sb < sb1I; ++sb) {
                        const int r0 = lk.sb0[sb], ws = lk.sb0[sb + 1] - r0, kcl = lk.skcLo[(size_t)sb], kcu = lk.skcUp[(size_t)sb], soff = r0 - mI;
                        const Eigen::Index cw = (Eigen::Index)c * ws;
                        const double* Sl = S1.data() + off;
                        const double* Su = Sl + (size_t)kcl * cw;
                        off += (size_t)(kcl + kcu) * cw;
                        if (kcl + kcu == 0) continue;
                        MMap Tm(Tb.data(), cw, nO, OStride(cw));
                        if (kcl > 0) {
                            CMap A(Sl, kcl, cw, OStride(kcl));
                            CMap Ll(Lgl.data(), kcl, nO, OStride(bl));
                            Tm.noalias() = A.transpose() * Ll;
                        } else
                            Tm.setZero();
                        if (kcu > 0) {
                            CMap A(Su, cw, kcu, OStride(cw));
                            CMap Lu(Lgu.data(), kcu, nO, OStride(std::max(1, bu)));
                            Tm.noalias() += A * Lu;
                        }
                        lap(3);
                        for (int ql = 0; ql < c; ++ql) {
                            const int q = qa + ql, ch = q / cnt, qq = q % cnt, cc_ = std::min(cnt, nq - ch * cnt);
                            double* zb = Z.data() + (size_t)ch * cnt * zs + (size_t)cc_ * G.zoff[(size_t)I] + (size_t)qq * wI + soff;
                            const double* tb = Tb.data() + (size_t)ql * ws;
                            for (int o = 0; o < nO; ++o)
                                std::memcpy(zb + (size_t)o * cc_ * wI, tb + (size_t)o * c * ws, sizeof(double) * (size_t)ws);
                        }
                        lap(4);
                    }
                }
            }
            // rank update into the slot of the batch (fixed order per slot, as buildStoredBlocked), chunk by chunk
            Eigen::MatrixXd& Kl = lk.Kt[(size_t)s];
            for (int ch = 0; ch * cnt < nq; ++ch) {
                const int cc_ = std::min(cnt, nq - ch * cnt);
                const double* zc = Z.data() + (size_t)ch * cnt * zs;
                // The pairs (I, J < I) are visited by tiles of J (G.tile: consecutive blocks whose kept X of a chunk is
                // about 1 MB): the Z_J of a tile stay in the cache while every I passes over them. Each K[I, J] block
                // still receives one product per chunk, so the sums do not depend on the tiles.
                const int ntile = (int)G.tile.size() - 1;
                for (int I = 0; I < nb; ++I) pcur[(size_t)I] = G.pptr[(size_t)I];
                for (int Jt = 0; Jt < ntile; ++Jt) {
                    const int jend = G.tile[(size_t)Jt + 1];
                    for (int I = G.tile[(size_t)Jt]; I < nb; ++I) {
                        const int nO = G.optr[(size_t)I + 1] - G.optr[(size_t)I];
                        if (nO == 0) continue;
                        const int m0 = lk.b0[I], w = lk.b0[I + 1] - m0;
                        const double* zi = zc + (size_t)cc_ * G.zoff[(size_t)I];
                        if (I < jend) {
                            CMap Zi(zi, w, (Eigen::Index)nO * cc_, OStride(w));
                            Kl.block(m0, m0, w, w).selfadjointView<Eigen::Lower>().rankUpdate(Zi, 1.0);
                        }
                        int& p = pcur[(size_t)I];
                        for (; p < G.pptr[(size_t)I + 1] && G.pairs[(size_t)p].J < jend; ++p) {
                            const LocalK::Pair& pp = G.pairs[(size_t)p];
                            const int j0 = lk.b0[pp.J], wJ = lk.b0[pp.J + 1] - j0;
                            const double* zj = zc + (size_t)cc_ * G.zoff[(size_t)pp.J];
                            if (pp.cI < 0 || pp.cJ < 0) {
                                // the common orbitals are not one run in both column lists: no contiguous operands
                                // for a BLAS call; the in-place kernel instead of a copy of the columns
                                lkPairUpdate(zi, w, zj, wJ, cc_, pp.len, G.posI.data() + pp.ptr, G.posJ.data() + pp.ptr, pp.cI, pp.cJ,
                                             Kl.data() + (size_t)j0 * n + m0, n);
                                continue;
                            }
                            const Eigen::Index kk = (Eigen::Index)pp.len * cc_;
                            const double* pa = zi + (size_t)pp.cI * cc_ * w;
                            const double* pb = zj + (size_t)pp.cJ * cc_ * wJ;
                            CMap A(pa, w, kk, OStride(w));
                            CMap B(pb, wJ, kk, OStride(wJ));
                            Kl.block(m0, j0, w, wJ).noalias() += A * B.transpose();
                        }
                    }
                }
            }
            absorbed[(size_t)s].store(kq + 1, std::memory_order_release);
            lap(6);
        }
    }
    const double tw1 = profSeconds();
    // K and J = their slots summed in slot order (J on the stored columns), both back to the caller's order.
    Eigen::MatrixXd Ks = Eigen::MatrixXd::Zero(n, n);
#pragma omp parallel for schedule(static) num_threads(threads)
    for (int q = 0; q < n; ++q)
        for (int s = 0; s < nslot; ++s)
            for (int m = q; m < n; ++m) Ks(m, q) += lk.Kt[(size_t)s](m, q);
    // J on the stored columns = the slots summed in slot order (column chunks in parallel)
    std::vector<double> Jp((size_t)nnz, 0.0);
    const Eigen::Index chunk = 1024, nchunks = (nnz + chunk - 1) / chunk;
#pragma omp parallel for schedule(static) num_threads(threads)
    for (Eigen::Index c = 0; c < nchunks; ++c) {
        const Eigen::Index c0 = c * chunk, cw = std::min(chunk, nnz - c0);
        double* out = Jp.data() + c0;
        for (int s = 0; s < nslot; ++s) {
            const double* js = lk.Jt.data() + (size_t)s * nnz + c0;
            for (Eigen::Index k = 0; k < cw; ++k) out[k] += js[k];
        }
    }
    const char* chk = std::getenv("CURCUMA_QM_RI_LOCALK_CHECK");
    const bool check = chk && chk[0] == '1' && !lk.checked;
    std::vector<double> Jc;  // J on the stored columns, for the check only
    if (check) Jc = Jp;
    {
        std::vector<double> Jfull((size_t)np, 0.0);
        cc.scatterRow(Jp.data(), Jfull.data());
        Jp.swap(Jfull);
    }
    K.resize(n, n);
    for (int q = 0; q < n; ++q)
        for (int m = q; m < n; ++m) {
            const int a = cc.perm[(size_t)m], b = cc.perm[(size_t)q];
            const double v = Ks(std::max(a, b), std::min(a, b));
            K(m, q) = v;
            K(q, m) = v;
        }
    J.resize(n, n);
    unpackSymmetric(Jp.data(), n, J.data());
    const double tw2 = profSeconds();
    if (profile) {
        std::array<double, 10> sum{};
        for (const std::array<double, 10>& t : pt)
            for (int i = 0; i < 10; ++i) sum[(size_t)i] += t[(size_t)i];
        const double stage = sum[1] + sum[8] + sum[9], rank = sum[6], xall = stage + sum[2] + sum[3] + sum[4];
        fmt::print("RI local-K profile: n {} nfit {} r {} blocks {} sub-blocks {} groups {} batches {} | wall ms: slot zero {:.1f}, batch region "
                   "{:.1f}, slot sums and output {:.1f}, total {:.1f} | thread s (sum of {}): g and J of unstaged blocks {:.3f}, staging {:.3f} "
                   "(zero fill {:.3f}, lower part with J {:.3f}, upper part {:.3f}), gather L {:.3f}, X GEMM {:.3f}, copy {:.3f}, slot wait {:.3f}, "
                   "rank update {:.3f} | flops: X {:.3e}, rank update {:.3e} | GF/s (flops x threads / "
                   "thread s): X GEMM {:.0f}, X all {:.0f}, rank update {:.0f}\n",
                   n, m_nfit, lk.r, nb, lk.ns, lk.ng, nbatch, tzero * 1e3, (tw1 - tw0) * 1e3, (tw2 - tw1) * 1e3, (tw2 - tw0) * 1e3, threads, sum[0],
                   stage, sum[8], sum[9], sum[1], sum[2], sum[3], sum[4], sum[5], rank, lk.x_flops, lk.rank_flops,
                   lk.x_flops * threads / sum[3] / 1e9, lk.x_flops * threads / xall / 1e9, lk.rank_flops * threads / rank / 1e9);
    }
    // CURCUMA_QM_RI_LOCALK_CHECK=1: once per selection, the kernel against a plain reference on the same factor: the dense
    // X of every fit row (stageBatchCompact), K_ref = sum of X X^T with the unselected blocks set to zero, K_dense
    // without the mask, g from the dense X. Prints max |K~ - K_ref| (kernel error), max |K~ - K_dense| (what the
    // selection drops), max |g - g_dense| and max |J - J_ref| on the stored columns (J_ref = sum_Q g_Q B^Q in one plain
    // loop with the g of the dense X; Nov 22 2026: J is summed inside the batches). Diagnostic only, no result depends on it.
    if (check) {
        lk.checked = true;
        const int r = lk.r;
        std::vector<Eigen::MatrixXd> Kr((size_t)threads), Kd((size_t)threads);
        std::vector<double> gd((size_t)m_nfit, 0.0);
#pragma omp parallel num_threads(threads)
        {
#ifdef _OPENMP
            const int tid = omp_get_thread_num();
#else
            const int tid = 0;
#endif
            Kr[(size_t)tid] = Eigen::MatrixXd::Zero(n, n);
            Kd[(size_t)tid] = Eigen::MatrixXd::Zero(n, n);
            Eigen::MatrixXd Y;
            std::vector<double> A((size_t)cc.max_a);
            std::vector<char> keep((size_t)nb * r);
#pragma omp for schedule(dynamic)
            for (int Q = 0; Q < m_nfit; ++Q) {
                stageBatchCompact(Tc, cc, Lk, r, Q, 1, Y, A, &gd[(size_t)Q]);
                Kd[(size_t)tid].selfadjointView<Eigen::Lower>().rankUpdate(Y, 1.0);
                const LocalK::Group& G = lk.groups[(size_t)lk.row_group[(size_t)Q]];
                std::fill(keep.begin(), keep.end(), 0);
                for (int M = 0; M < nb; ++M)
                    for (int t = G.optr[(size_t)M]; t < G.optr[(size_t)M + 1]; ++t) keep[(size_t)M * r + G.oidx[(size_t)t]] = 1;
                for (int k = 0; k < r; ++k)
                    for (int M = 0; M < nb; ++M)
                        if (!keep[(size_t)M * r + k]) Y.block(lk.b0[M], k, lk.b0[M + 1] - lk.b0[M], 1).setZero();
                Kr[(size_t)tid].selfadjointView<Eigen::Lower>().rankUpdate(Y, 1.0);
            }
        }
        double dref = 0.0, ddense = 0.0, kmax = 0.0, dg = 0.0;
        for (int q = 0; q < n; ++q)
            for (int m = q; m < n; ++m) {
                double a = 0.0, b = 0.0;
                for (int t = 0; t < threads; ++t) {
                    a += Kr[(size_t)t](m, q);
                    b += Kd[(size_t)t](m, q);
                }
                dref = std::max(dref, std::abs(Ks(m, q) - a));
                ddense = std::max(ddense, std::abs(Ks(m, q) - b));
                kmax = std::max(kmax, std::abs(b));
            }
        for (int Q = 0; Q < m_nfit; ++Q) dg = std::max(dg, std::abs(g[(size_t)Q] - gd[(size_t)Q]));
        double dj = 0.0, jmax = 0.0;
#if defined(_OPENMP) && _OPENMP >= 201107 // max reductions are OpenMP 3.1; MSVC (2.0) runs this check serially
#pragma omp parallel for schedule(static) num_threads(threads) reduction(max : dj, jmax)
#endif
        for (Eigen::Index c = 0; c < nnz; ++c) {
            double jr = 0.0;
            for (int Q = 0; Q < m_nfit; ++Q) jr += gd[(size_t)Q] * Tc[(size_t)Q * nnz + c];
            dj = std::max(dj, std::abs(Jc[(size_t)c] - jr));
            jmax = std::max(jmax, std::abs(jr));
        }
        CurcumaLogger::result(fmt::format("QM RI local-K check: n={} nfit={} r={} tau={:.1e} blocks_kept={:.4f} max|K~-Kref|={:.3e} "
                                          "max|K~-Kdense|={:.3e} max|K|={:.3e} max|dg|={:.3e} max|J-Jref|={:.3e} max|J|={:.3e}",
                                          n, m_nfit, r, lk.tau, lk.f_blocks, dref, ddense, kmax, dg, dj, jmax));
    }
}

/// The DENSE K and J of a setup with -qm.ri_k_local through the X step of the local kernel (Claude Generated, Nov 23
/// 2026; docs/QM_RI_LOCALK_2026-11.md section 13). Exact: every orbital and every block is kept, nothing is selected.
/// It replaces buildStoredBlocked for the dense builds of such a run (the builds before the selection, the selection
/// build, the builds of -qm.ri_k_polish and of the "not worth it" rule, builds without an orbital factor).
/// Why: the compact tensor of such a setup is stored in the group order, in which the band kernel of
/// buildStoredBlocked (stageBatchCompact: one band [klo, m0 + w) per 48-row block) multiplies 2.3 staged elements per
/// stored one; the row sub-blocks of the local kernel stage 1.2.
///   X^q = B^q V     per AO row block I and row sub-block s: T = Slo^T Vlo + Sup Vup, LocalK::stageBlock for S (it also
///                   sums J into the slot of the batch), Vlo/Vup = the rows of V in the order of the staged positions:
///                   read in place where they are one run of kernel rows, gathered once per BUILD otherwise
///   g_q             = B^q . w on the stored columns (as localKKernel; buildStoredBlocked takes it from X and V)
///   K slot         += Y+ Y+^T - Y- Y-^T  with rankUpdateBlocked on Y (cnt n x r), as buildStoredBlocked: X is dense
/// Batches of nq consecutive fit rows (at least 4); 64 fixed K and J slots (those of the local builds, taken at
/// the start of a batch): J and K do not depend on the thread count for equal inputs. V: n x r in the caller's
/// order, the first npos columns enter K with +, the others with -; P = the density of that factor.
/// rec: selection build, the block maxima of X are recorded into it (LocalK::record). Not bitwise buildStoredBlocked
/// (other summation order in X and J); CURCUMA_QM_RI_LOCALK_CHECK=1 prints the difference once per setup, also for
/// a factor with negative columns that the check makes up.
void RIJK::localKDense(const Matrix& P, const Eigen::MatrixXd& V, int npos, Matrix& J, Matrix& K, LocalK* rec) const
{
    using OStride = Eigen::OuterStride<>;
    using CMap = Eigen::Map<const Eigen::MatrixXd, 0, OStride>;
    using MMap = Eigen::Map<Eigen::MatrixXd, 0, OStride>;
    constexpr int kSlots = 64;  // as buildStoredBlocked and localKKernel
    const auto t_all = std::chrono::steady_clock::now();
    LocalK& lk = *m_lk;
    const ColCompact& cc = *m_cc;
    const int n = m_n, threads = std::max(1, m_opt.threads), nb = lk.nb;
    const int r = (int)V.cols(), nneg = r - npos;
    const Eigen::Index nnz = cc.nnz, np = npair();
    const double* Tc = m_Tc.data();
    curcuma::ScopedBlasThreads blas_guard(1);
    const double tw00 = profSeconds();
    Eigen::MatrixXd Vk(n, r);  // V in kernel order
    std::vector<double> wc((size_t)nnz);  // weights of g_Q = Tr(B^Q P) on the stored columns (packContractionWeights)
#pragma omp parallel num_threads(threads)
    {
#pragma omp for schedule(static) nowait
        for (int k = 0; k < r; ++k)
            for (int mu = 0; mu < n; ++mu) Vk(mu, k) = V(cc.iperm[(size_t)mu], k);
#pragma omp for schedule(static)
        for (Eigen::Index c = 0; c < nnz; ++c) {
            const int m = cc.cm[(size_t)c], k = cc.ck[(size_t)c];
            wc[(size_t)c] = m == k ? P(m, m) : P(m, k) + P(k, m);
        }
    }
    // Rows of V in the order of the staged positions, lower and upper part of every block: the same in every batch, so
    // they are gathered ONCE per build and shared by the threads (at most nb n r doubles; (H2O)40: 39 MB). A part that is
    // one run of kernel rows is read from Vk in place.
    std::vector<const double*> vgl((size_t)nb), vgu((size_t)nb);
    std::vector<Eigen::Index> ldgl((size_t)nb), ldgu((size_t)nb);
    std::vector<double> Vg;
    {
        std::vector<size_t> ol((size_t)nb, 0), ou((size_t)nb, 0);
        size_t tot = 0;
        for (int I = 0; I < nb; ++I) {
            ol[(size_t)I] = tot;
            if (lk.glptr[(size_t)I + 1] - lk.glptr[(size_t)I] != 1) tot += (size_t)lk.bkcLo[(size_t)I] * r;
            ou[(size_t)I] = tot;
            if (lk.guptr[(size_t)I + 1] - lk.guptr[(size_t)I] != 1) tot += (size_t)lk.bkcUp[(size_t)I] * r;
        }
        Vg.resize(std::max<size_t>(1, tot));
#pragma omp parallel for schedule(dynamic) num_threads(threads)
        for (int I = 0; I < nb; ++I)
            for (int part = 0; part < 2; ++part) {
                const std::vector<int>& ptr = part == 0 ? lk.glptr : lk.guptr;
                const std::vector<int>& glo = part == 0 ? lk.gl_lo : lk.gu_lo;
                const std::vector<int>& gln = part == 0 ? lk.gl_len : lk.gu_len;
                const int x0 = ptr[(size_t)I], x1 = ptr[(size_t)I + 1], ld = part == 0 ? lk.bkcLo[(size_t)I] : lk.bkcUp[(size_t)I];
                const double*& vp = part == 0 ? vgl[(size_t)I] : vgu[(size_t)I];
                Eigen::Index& ldp = part == 0 ? ldgl[(size_t)I] : ldgu[(size_t)I];
                if (x1 - x0 == 1) {
                    vp = Vk.data() + glo[(size_t)x0];
                    ldp = n;
                    continue;
                }
                double* buf = Vg.data() + (part == 0 ? ol[(size_t)I] : ou[(size_t)I]);
                vp = buf;
                ldp = std::max(1, ld);
                for (int o = 0; o < r; ++o) {
                    const double* lc = Vk.data() + (size_t)o * n;
                    double* lg = buf + (size_t)o * ld;
                    for (int x = x0; x < x1; ++x) {
                        const int len = gln[(size_t)x];
                        std::memcpy(lg, lc + glo[(size_t)x], sizeof(double) * (size_t)len);
                        lg += len;
                    }
                }
            }
    }
    const double tgather = profSeconds() - tw00;
    // Fit rows per batch: the rule of buildStoredBlocked, but at least 4. Measured (24 threads, n = 2 per value, wall of
    // one build): (H2O)40 (r 200) 2 rows 2723 / 2727 ms, 4 rows 2485 / 2522, 6 rows 2548, 8 rows 2619; C64H130 (r 257) 2 rows
    // 8748 / 8702 ms, 4 rows 8131 / 8085 (buildStoredBlocked of the same runs: 3100 and 8321 ms). With 2 rows the sub-block
    // GEMMs have too few rows; the rank update takes Y of 4 rows as well as of 2.
    const int nq = std::max(4, std::clamp(256 / std::max(1, r) + 1, 2, 64));
    const int nbatch = (m_nfit + nq - 1) / nq;
    const int nslot = std::min(kSlots, std::max(1, nbatch));
    const bool slots_new = (int)lk.Kt.size() != nslot || (Eigen::Index)lk.Jt.size() != (Eigen::Index)nslot * nnz;
    if (slots_new) {
        lk.Kt.assign((size_t)nslot, Eigen::MatrixXd());
        std::vector<double>().swap(lk.Jt);
        lk.Jt.resize((size_t)nslot * nnz);
    }
    std::vector<double> g((size_t)std::max(1, m_nfit), 0.0);
    std::vector<std::atomic<int>> absorbed((size_t)nslot);
    for (auto& a : absorbed) a.store(0, std::memory_order_relaxed);
    std::atomic<int> next_batch{ 0 };
    const int tile = m_opt.rank_tile;
    static const bool profile = [] {
        const char* e = std::getenv("CURCUMA_QM_RI_PROFILE");
        return e && e[0] == '1';
    }();
    std::vector<std::array<double, 10>> pt(profile ? (size_t)threads : 0, std::array<double, 10>{});  // indices as localKKernel; 7 = recording
    const double tw0 = profSeconds();
    double tzero = 0.0;
#pragma omp parallel num_threads(threads)
    {
#ifdef _OPENMP
        const int tid = omp_get_thread_num();
#else
        const int tid = 0;
#endif
#pragma omp for schedule(static)
        for (int s = 0; s < nslot; ++s) {
            if (slots_new) lk.Kt[(size_t)s].resize(n, n);
            for (int q = 0; q < n; ++q) std::fill_n(lk.Kt[(size_t)s].data() + (size_t)q * n + q, (size_t)(n - q), 0.0);  // only the lower triangle is used
            std::fill_n(lk.Jt.data() + (size_t)s * nnz, (size_t)nnz, 0.0);
        }
#pragma omp single
        tzero = profSeconds() - tw0;
        constexpr size_t kStageDoubles = 125000;  // staging buffer of one GEMM (1 MB), as localKKernel
        std::vector<double> S1(std::max(kStageDoubles, (size_t)*std::max_element(lk.bstage.begin(), lk.bstage.end()))),
            Tb((size_t)nq * lk.max_w * r);
        std::vector<int> rows((size_t)nq);
        Eigen::MatrixXd Y;
        double* pr = profile ? pt[(size_t)tid].data() : nullptr;
        double tp = 0.0;
        auto lap = [&](int i) {
            if (!pr) return;
            const double t = profSeconds();
            pr[i] += t - tp;
            tp = t;
        };
        for (;;) {
            const int b = next_batch.fetch_add(1, std::memory_order_relaxed);
            if (b >= nbatch) break;
            const int Q0 = b * nq, cnt = std::min(nq, m_nfit - Q0);
            std::iota(rows.begin(), rows.begin() + cnt, Q0);
            if (pr) tp = profSeconds();
            const int s = b % nslot, kq = b / nslot;  // the slot is taken before the work: J is summed while the rows are staged
            while (absorbed[(size_t)s].load(std::memory_order_acquire) != kq) std::this_thread::yield();
            lap(5);
            double* Js = lk.Jt.data() + (size_t)s * nnz;
            for (int q = 0; q < cnt; ++q)
                g[(size_t)(Q0 + q)] = Eigen::Map<const Eigen::VectorXd>(Tc + (size_t)(Q0 + q) * nnz, nnz).dot(Eigen::Map<const Eigen::VectorXd>(wc.data(), nnz));
            lap(0);
            const Eigen::Index ldy = (Eigen::Index)cnt * n;
            Y.resize(ldy, r);
            for (int I = 0; I < nb; ++I) {
                const double *vl = vgl[(size_t)I], *vu = vgu[(size_t)I];
                const Eigen::Index ldl = ldgl[(size_t)I], ldu = ldgu[(size_t)I];
                const int sb0I = lk.bsub[(size_t)I], sb1I = lk.bsub[(size_t)I + 1];
                const int cs = std::clamp((int)(kStageDoubles / (size_t)std::max<Eigen::Index>(1, lk.bstage[(size_t)I])), 1, cnt);
                for (int qa = 0; qa < cnt; qa += cs) {
                    const int c = std::min(cs, cnt - qa);
                    lk.stageBlock(I, Tc, nnz, rows.data() + qa, c, g.data(), Js, S1.data(), pr, &tp);
                    size_t off = 0;
                    for (int sb = sb0I; sb < sb1I; ++sb) {
                        const int r0 = lk.sb0[sb], ws = lk.sb0[sb + 1] - r0, kcl = lk.skcLo[(size_t)sb], kcu = lk.skcUp[(size_t)sb];
                        const Eigen::Index cw = (Eigen::Index)c * ws;
                        const double* Sl = S1.data() + off;
                        const double* Su = Sl + (size_t)kcl * cw;
                        off += (size_t)(kcl + kcu) * cw;
                        // one fit row: the product goes straight into its rows of Y; several: into Tb, then row by row
                        double* out = c == 1 ? Y.data() + (size_t)qa * n + r0 : Tb.data();
                        MMap Tm(out, cw, r, OStride(c == 1 ? ldy : cw));
                        if (kcl > 0) {
                            CMap A(Sl, kcl, cw, OStride(kcl));
                            CMap Ll(vl, kcl, r, OStride(ldl));
                            Tm.noalias() = A.transpose() * Ll;
                        } else
                            Tm.setZero();
                        if (kcu > 0) {
                            CMap A(Su, cw, kcu, OStride(cw));
                            CMap Lu(vu, kcu, r, OStride(ldu));
                            Tm.noalias() += A * Lu;
                        }
                        lap(3);
                        if (c > 1) {
                            for (int o = 0; o < r; ++o) {
                                const double* tb = Tb.data() + (size_t)o * cw;
                                double* y = Y.data() + (size_t)o * ldy + (size_t)qa * n + r0;
                                for (int ql = 0; ql < c; ++ql) std::memcpy(y + (size_t)ql * n, tb + (size_t)ql * ws, sizeof(double) * (size_t)ws);
                            }
                            lap(4);
                        }
                    }
                }
            }
            if (rec) {
                rec->record(tid, Y, Q0, cnt);  // selection build: block maxima of X
                lap(7);
            }
            rankUpdateBlocked(Y, n, cnt, npos, nneg, lk.Kt[(size_t)s], tile);
            absorbed[(size_t)s].store(kq + 1, std::memory_order_release);
            lap(6);
        }
    }
    const double tw1 = profSeconds();
    // K and J = their slots summed in slot order (J on the stored columns), both back to the caller's order
    Eigen::MatrixXd Ks = Eigen::MatrixXd::Zero(n, n);
    std::vector<double> Jp((size_t)nnz, 0.0);
    const Eigen::Index chunk = 1024, nchunks = (nnz + chunk - 1) / chunk;
#pragma omp parallel num_threads(threads)
    {
#pragma omp for schedule(static) nowait
        for (int q = 0; q < n; ++q)
            for (int s = 0; s < nslot; ++s)
                for (int m = q; m < n; ++m) Ks(m, q) += lk.Kt[(size_t)s](m, q);
#pragma omp for schedule(static)
        for (Eigen::Index c = 0; c < nchunks; ++c) {
            const Eigen::Index c0 = c * chunk, cw = std::min(chunk, nnz - c0);
            double* out = Jp.data() + c0;
            for (int s = 0; s < nslot; ++s) {
                const double* js = lk.Jt.data() + (size_t)s * nnz + c0;
                for (Eigen::Index k = 0; k < cw; ++k) out[k] += js[k];
            }
        }
    }
    {
        std::vector<double> Jfull((size_t)np, 0.0);
        cc.scatterRow(Jp.data(), Jfull.data());
        Jp.swap(Jfull);
    }
    K.resize(n, n);
    for (int q = 0; q < n; ++q)
        for (int m = q; m < n; ++m) {
            const int a = cc.perm[(size_t)m], b = cc.perm[(size_t)q];
            const double v = Ks(std::max(a, b), std::min(a, b));
            K(m, q) = v;
            K(q, m) = v;
        }
    J.resize(n, n);
    unpackSymmetric(Jp.data(), n, J.data());
    const double tw2 = profSeconds();
    if (profile) {
        std::array<double, 10> sum{};
        for (const std::array<double, 10>& t : pt)
            for (int i = 0; i < 10; ++i) sum[(size_t)i] += t[(size_t)i];
        double x_exec = 0.0;
        for (int sb = 0; sb < lk.ns; ++sb) x_exec += 2.0 * r * (double)(lk.sb0[(size_t)sb + 1] - lk.sb0[(size_t)sb]) * lk.skc[(size_t)sb];
        x_exec *= m_nfit;
        const double k_flop = (double)n * (n + 1) * r * m_nfit;
        const double stage = sum[1] + sum[8] + sum[9], xall = stage + sum[2] + sum[3] + sum[4];
        fmt::print("RI local-K dense profile: n {} nfit {} r {} rows/batch {} batches {} sub-blocks {} | wall ms: V order and gather {:.1f}, slot zero {:.1f}, batch region "
                   "{:.1f}, slot sums and output {:.1f}, total {:.1f} | thread s (sum of {}): g {:.3f}, staging {:.3f} (zero fill {:.3f}, lower "
                   "part with J {:.3f}, upper part {:.3f}), unused {:.3f}, X GEMM {:.3f}, copy {:.3f}, recording {:.3f}, slot wait {:.3f}, rank "
                   "update {:.3f} | flops: X {:.3e}, rank update {:.3e} | GF/s (flops x threads / thread s): X GEMM {:.0f}, X all {:.0f}, rank update {:.0f}\n",
                   n, m_nfit, r, nq, nbatch, lk.ns, tgather * 1e3, tzero * 1e3, (tw1 - tw0) * 1e3, (tw2 - tw1) * 1e3, (tw2 - tw00) * 1e3, threads, sum[0], stage,
                   sum[8], sum[9], sum[1], sum[2], sum[3], sum[4], sum[7], sum[5], sum[6], x_exec, k_flop, x_exec * threads / sum[3] / 1e9,
                   x_exec * threads / xall / 1e9, k_flop * threads / sum[6] / 1e9);
    }
    ++lk.n_dense_staged;
    lk.dense_staged_ms += msSince(t_all);
    // CURCUMA_QM_RI_LOCALK_CHECK=1: once per setup, J and K against buildStoredBlocked on the same factor (the kernel of
    // every run without -qm.ri_k_local). Diagnostic only, no result depends on it.
    if (const char* chk = std::getenv("CURCUMA_QM_RI_LOCALK_CHECK"); chk && chk[0] == '1' && !lk.dense_checked) {
        lk.dense_checked = true;
        Matrix Jr, Kr;
        buildStoredBlocked(V, npos, Jr, Kr);
        double dk = 0.0, dj = 0.0, kmax = 0.0, jmax = 0.0;
        for (int a = 0; a < n; ++a)
            for (int b = 0; b < n; ++b) {
                dk = std::max(dk, std::abs(K(a, b) - Kr(a, b)));
                dj = std::max(dj, std::abs(J(a, b) - Jr(a, b)));
                kmax = std::max(kmax, std::abs(Kr(a, b)));
                jmax = std::max(jmax, std::abs(Jr(a, b)));
            }
        CurcumaLogger::result(fmt::format("QM RI local-K dense check: n={} nfit={} r={} npos={} max|K-Kblocked|={:.3e} max|K|={:.3e} "
                                          "max|J-Jblocked|={:.3e} max|J|={:.3e}",
                                          n, m_nfit, r, npos, dk, kmax, dj, jmax));
        // The same for a factor with negative columns (the factor of a density difference; no SCF of the tests makes
        // such a build): the second half of the columns of V taken with -, P' = V+ V+^T - V- V-^T.
        if (r >= 2 && !lk.dense_checked_neg) {
            lk.dense_checked_neg = true;
            const int hp = r / 2;
            const Eigen::MatrixXd Pm = V.leftCols(hp) * V.leftCols(hp).transpose() - V.rightCols(r - hp) * V.rightCols(r - hp).transpose();
            const Matrix Ps = Pm;
            Matrix J2, K2;
            const long nd = lk.n_dense_staged;
            const double ms = lk.dense_staged_ms;
            localKDense(Ps, V, hp, J2, K2, nullptr);
            lk.n_dense_staged = nd;  // not a build of the run
            lk.dense_staged_ms = ms;
            buildStoredBlocked(V, hp, Jr, Kr);
            dk = dj = kmax = jmax = 0.0;
            for (int a = 0; a < n; ++a)
                for (int b = 0; b < n; ++b) {
                    dk = std::max(dk, std::abs(K2(a, b) - Kr(a, b)));
                    dj = std::max(dj, std::abs(J2(a, b) - Jr(a, b)));
                    kmax = std::max(kmax, std::abs(Kr(a, b)));
                    jmax = std::max(jmax, std::abs(Jr(a, b)));
                }
            CurcumaLogger::result(fmt::format("QM RI local-K dense check, signed factor: n={} nfit={} r={} npos={} max|K-Kblocked|={:.3e} "
                                              "max|K|={:.3e} max|J-Jblocked|={:.3e} max|J|={:.3e}",
                                              n, m_nfit, r, hp, dk, kmax, dj, jmax));
        }
    }
}

/// Does a dense build of this setup take localKDense? A setup with -qm.ri_k_local on the column-compact tensor with the
/// dynamic schedule (64 slots); CURCUMA_QM_RI_LOCALK_DENSE=blocked keeps buildStoredBlocked (comparisons, timing).
/// Claude Generated (Nov 23 2026).
bool RIJK::localKDenseUsed() const
{
    static const bool blocked = [] {
        const char* e = std::getenv("CURCUMA_QM_RI_LOCALK_DENSE");
        return e && std::string(e) == "blocked";
    }();
    return m_lk && m_cc && m_Tc.size() > 0 && m_opt.schedule != "static" && !blocked;
}

bool RIJK::buildLocalK(const Matrix& P, const Eigen::MatrixXd& Vocc, Matrix& J, Matrix& K) const
{
    if (!m_lk || !m_cc || !m_lk->allow) return false;
    LocalK& lk = *m_lk;
    const ColCompact& cc = *m_cc;
    const int n = m_n, r = (int)Vocc.cols(), threads = std::max(1, m_opt.threads);
    auto refuse = [&](const std::string& why) {
        ++lk.n_refused;
        lk.refused_why = why;
        return false;
    };
    if (lk.S.rows() != n) return refuse("no overlap matrix was handed to the RI builder");
    curcuma::ScopedBlasThreads blas_guard(1);
    if (!lk.selected) {
        // --- selection build ---
        // 1. local orbitals W of this density: pivoted Cholesky factor of P = V V^T (already local: each column is a
        //    column of P, Aquilante et al., J. Chem. Phys. 125, 174101 (2006)), then Pipek-Mezey rotations with
        //    coefficient populations (pmCoefficientLocalize, section 4d). Any orthogonal rotation leaves P and K unchanged.
        const auto t0 = std::chrono::steady_clock::now();
        const Eigen::MatrixXd Pd(P);
        const double dmax = Pd.diagonal().maxCoeff();
        if (!(dmax > 0.0)) return refuse("the density has no positive diagonal element");
        Eigen::VectorXd dg = Pd.diagonal();
        Eigen::MatrixXd L(n, r);
        for (int k = 0; k < r; ++k) {
            Eigen::Index p = 0;
            const double dp = dg.maxCoeff(&p);
            if (dp <= 1.0e-12 * dmax) return refuse("the pivoted Cholesky factor of the density has a lower rank than the orbital factor");
            Eigen::VectorXd col = Pd.col(p);
            if (k > 0) col.noalias() -= L.leftCols(k) * L.row(p).leftCols(k).transpose();
            col /= std::sqrt(dp);
            L.col(k) = col;
            dg -= col.cwiseAbs2();
            dg(p) = 0.0;
        }
        if (dg.maxCoeff() > 1.0e-10 * dmax || dg.minCoeff() < -1.0e-8 * dmax)
            return refuse("the density is not the product of the orbital factor (pivoted Cholesky incomplete)");
        // -qm.ri_k_loc (Claude Generated, Nov 21 2026; doc section 10): which rotation of the Cholesky factor.
        //   pm           Pipek-Mezey, coefficient populations Q^A_st = sum_{mu on A} L_mu,s L_mu,t (no overlap; P3)
        //   pm_mulliken  Pipek-Mezey, Mulliken populations Q^A_st = 1/2 sum_{mu on A} (L_mu,s (S L)_mu,t + L_mu,t (S L)_mu,s)
        //   boys         Foster-Boys: maximise sum_s |<s|r|s>|^2 (dipole matrices of the active basis)
        //   cholesky     no rotation
        // The LMP2 routines expect orbitals normalised to 1: L / sqrt(2) (L^T S L = 2 for the closed-shell density).
        // Debug hook (Claude Generated, Nov 22 2026; doc section 11.3): CURCUMA_QM_RI_LOCALK_REF=write:<file> stores the
        // reference orbitals W and the block maxima of this selection build; read:<file> takes both from the file
        // instead of localising and thresholding here: W = the Loewdin projection of the stored orbitals on the
        // occupied space of THIS density (the tracking formula of the local builds), selection = the stored one. A set
        // of displaced geometries that all read the file of the central one share one smooth truncated functional; that
        // separates the steps of the per-geometry selection from every other cause in a finite-difference test.
        // Analysis only: no numerical path of a run without the variable changes.
        std::string ref_mode, ref_file;
        if (const char* e = std::getenv("CURCUMA_QM_RI_LOCALK_REF"); e && e[0]) {
            const std::string v(e);
            const size_t c = v.find(':');
            if (c != std::string::npos) {
                ref_mode = v.substr(0, c);
                ref_file = v.substr(c + 1);
            }
            if ((ref_mode != "write" && ref_mode != "read") || ref_file.empty())
                return refuse("CURCUMA_QM_RI_LOCALK_REF must be write:<file> or read:<file>");
        }
        std::vector<float> ref_w;
        if (ref_mode == "read") {
            std::ifstream in(ref_file, std::ios::binary);
            int hd[4] = { 0, 0, 0, 0 };
            in.read(reinterpret_cast<char*>(hd), sizeof(hd));
            if (!in || hd[0] != n || hd[1] != r || hd[2] != lk.ng || hd[3] != lk.nb)
                return refuse("CURCUMA_QM_RI_LOCALK_REF: the file does not belong to this basis, occupation or block layout");
            Eigen::MatrixXd Wref(n, r);
            ref_w.resize((size_t)lk.ng * lk.nb * r);
            in.read(reinterpret_cast<char*>(Wref.data()), (std::streamsize)sizeof(double) * n * r);
            in.read(reinterpret_cast<char*>(ref_w.data()), (std::streamsize)(sizeof(float) * ref_w.size()));
            if (!in) return refuse("CURCUMA_QM_RI_LOCALK_REF: the file is truncated");
            const Eigen::MatrixXd Mr = L.transpose() * (lk.S * Wref);
            Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> er(Mr.transpose() * Mr);
            if (er.info() != Eigen::Success || !(er.eigenvalues()(0) > 1.0e-4 * er.eigenvalues()(r - 1)))
                return refuse("CURCUMA_QM_RI_LOCALK_REF: the stored orbitals do not span the occupied space of this density");
            L = L * (Mr * (er.eigenvectors() * er.eigenvalues().cwiseSqrt().cwiseInverse().asDiagonal() * er.eigenvectors().transpose()));
            lk.loc_sweeps = 0;
        } else if (lk.loc == "pm") {
            Eigen::MatrixXd U = Eigen::MatrixXd::Identity(r, r);
            lk.loc_sweeps = std::abs(pmCoefficientLocalize(L, U, lk.atom_aos, threads, 1.0e-10, 200));
        } else if (lk.loc == "pm_mulliken") {
            L *= M_SQRT1_2;
            lk.loc_sweeps = std::abs(qmint::localizePMMulliken(L, lk.S, lk.atom_aos, threads));
            L *= M_SQRT2;
        } else if (lk.loc == "boys") {
            if (lk.Dip[0].rows() != n) return refuse("no dipole matrices were handed to the RI builder (-qm.ri_k_loc boys)");
            L *= M_SQRT1_2;
            lk.loc_sweeps = std::abs(qmint::localizeBoys(L, lk.Dip, threads));
            L *= M_SQRT2;
        } else
            lk.loc_sweeps = 0;
        // 2. orbital order: centroid of |L_mu,i|^2 in kernel order, so that the orbitals kept for a row block form runs
        std::vector<std::pair<double, int>> key((size_t)r);
        for (int k = 0; k < r; ++k) {
            double wsum = 0.0, c = 0.0;
            for (int m = 0; m < n; ++m) {
                const double p2 = L(m, k) * L(m, k);
                wsum += p2;
                c += p2 * cc.perm[(size_t)m];
            }
            key[(size_t)k] = { wsum > 0.0 ? c / wsum : 0.0, k };
        }
        if (ref_mode != "read") std::stable_sort(key.begin(), key.end());  // read: the order of the stored orbitals
        Eigen::MatrixXd W(n, r);
        for (int k = 0; k < r; ++k) W.col(k) = L.col(ref_mode == "read" ? k : key[(size_t)k].second);
        // 3. S W for the tracking of the later builds
        lk.r = r;
        lk.SW.resize(n, r);
        {
            constexpr int chunk = 16;  // a constant: the products do not depend on the thread count
            const int nbk = (r + chunk - 1) / chunk;
#pragma omp parallel for schedule(static) num_threads(threads)
            for (int b = 0; b < nbk; ++b) {
                const int c0 = b * chunk, w = std::min(chunk, r - c0);
                lk.SW.middleCols(c0, w).noalias() = lk.S * W.middleCols(c0, w);
            }
        }
        lk.loc_ms = msSince(t0);
        // 4. dense build in W, recording the block maxima
        const auto t1 = std::chrono::steady_clock::now();
        lk.rec.assign((size_t)threads, std::vector<float>((size_t)lk.ng * lk.nb * r, 0.0f));
        if (localKDenseUsed())
            localKDense(P, W, r, J, K, &lk);  // Nov 23 2026: the same dense K through the staged X step
        else
            buildStoredBlocked(W, r, J, K, &lk);
        lk.sel_build_ms = msSince(t1);
        if (ref_mode == "read") {
            lk.rec.assign(1, ref_w);  // the selection of the reference geometry (debug hook above)
        } else if (ref_mode == "write") {
            std::vector<float>& w0 = lk.rec[0];
            for (size_t t = 1; t < lk.rec.size(); ++t)
                for (size_t i = 0; i < w0.size(); ++i) w0[i] = std::max(w0[i], lk.rec[t][i]);
            std::ofstream out(ref_file, std::ios::binary);
            const int hd[4] = { n, r, lk.ng, lk.nb };
            out.write(reinterpret_cast<const char*>(hd), sizeof(hd));
            out.write(reinterpret_cast<const char*>(W.data()), (std::streamsize)sizeof(double) * n * r);
            out.write(reinterpret_cast<const char*>(w0.data()), (std::streamsize)(sizeof(float) * w0.size()));
            if (!out) return refuse("CURCUMA_QM_RI_LOCALK_REF: cannot write " + ref_file);
        }
        localKSelect();
        ++lk.n_select;
        return true;
    }
    if (lk.not_worth) {  // not a refusal: the dense kernel is the faster exact path for this selection
        ++lk.n_dense_faster;
        return false;
    }
    if (r != lk.r) return refuse(fmt::format("the orbital factor has {} columns, the selection was made for {}", r, lk.r));
    // --- local build ---
    // Tracking (P2, "tracked"): M = V^T S W (r x r), U = M (M^T M)^-1/2 (the orthogonal polar factor), L = V U.
    // L L^T = V V^T = P exactly; L = W at the density of the selection build.
    const auto t0 = std::chrono::steady_clock::now();
    const Eigen::MatrixXd M = Vocc.transpose() * lk.SW;
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(M.transpose() * M);
    if (es.info() != Eigen::Success) return refuse("the eigendecomposition of the tracking overlap failed");
    const Eigen::VectorXd& ev = es.eigenvalues();
    // M^T M = 4 for V = W U^T; a small eigenvalue means that the occupied space has left the reference orbitals
    if (!(ev(0) > 1.0e-4 * ev(r - 1))) return refuse(fmt::format("the tracking overlap is nearly singular (eigenvalues {:.3e} .. {:.3e})", ev(0), ev(r - 1)));
    lk.ev_min = std::min(lk.ev_min, ev(0) / 4.0);
    const Eigen::MatrixXd Uo = M * (es.eigenvectors() * ev.cwiseSqrt().cwiseInverse().asDiagonal() * es.eigenvectors().transpose());
    Eigen::MatrixXd Lk(n, r);
    {
        const Eigen::MatrixXd L = Vocc * Uo;
#pragma omp parallel for schedule(static) num_threads(threads)
        for (int k = 0; k < r; ++k)
            for (int mu = 0; mu < n; ++mu) Lk(mu, k) = L(cc.iperm[(size_t)mu], k);
    }
    lk.track_ms += msSince(t0);
    localKKernel(P, Lk, J, K);
    lk.local_ms += msSince(t0);
    ++lk.n_local;
    lk.last_local = true;
    return true;
}

// ---------------------------------------------------------------------------------
// 4a. Resource-saving J/K builds (Claude Generated, Oct 2026; docs WP10 "RI-JK ressourcensparend")
// ---------------------------------------------------------------------------------
//
// BATCHED (no stored tensor). With T_n the Coulomb-normalised raw rows (P|mn), J_n = L L^T and P = V S V^T:
//   g_P = T_n,P . w(P),   c = J_n^-1 g,   J_mn = sum_P c_P T_n,P,mn                 (= sum_Q B^Q (B^Q . P))
//   Y^P = T_n^P V (n x r),   X = L^-1 Y (auxiliary index),   K = sum_Q sum_k s_k X^Q_k X^Q_k^T  (= sum_Q B^Q P B^Q)
// The rows are recomputed in aux-shell batches (fillRows, bitwise the stored setup's values). Pass 0 forms g and
// Y for orbital batch 0, pass 1 forms J (c is known after pass 0) and Y for orbital batch 1, and so on: max(2,
// #orbital batches) passes. The orbital batch width rb follows -qm.ri_max_memory_mb (Y is naux n rb doubles), each
// batch carries one sign. B is never formed: a forward substitution over row batches would need all earlier rows
// of B (L is a full triangle), so batching B itself saves nothing; the occupied half-transform does.
// FP32 (mixed precision): the stored B in FP32, per row X^q = B^q V in FP32 (ssymm), J and g accumulated in FP64,
// per batch K_b = sum X X^T in FP32 (ssyrk) added into an FP64 K, so the FP32 rounding does not grow with naux.

std::string RIJK::takeBuildStats() const
{
    std::string s;
    if (m_bt_builds > 0)
        s = fmt::format("batched builds {}: passes {}, orbital batches {}; 3-index {:.0f} ms, Y {:.0f} ms, L^-1 Y {:.0f} ms, SYRK {:.0f} ms, "
                        "J {:.0f} ms{}",
                        m_bt_builds, m_bt_passes, m_bt_ybatches, m_bt_int_ms, m_bt_y_ms, m_bt_solve_ms, m_bt_syrk_ms, m_bt_j_ms,
                        m_bt_dev_ms > 0 ? fmt::format(", device solve+SYRK {:.0f} ms", m_bt_dev_ms) : std::string());
    if (m_fp_builds > 0)
        s += fmt::format("{}FP32 builds {} in {:.0f} ms", s.empty() ? "" : "; ", m_fp_builds, m_fp_ms);
    if (m_loc_builds > 0)
        s += fmt::format("; local fit R = {:g} Bohr: {} builds ({} with the global fit), mean domain {:.0f} of {} aux functions, {} new "
                         "domain factors; pivoted Cholesky + domains {:.0f} ms, Y {:.0f} ms, local solves + SYRK {:.0f} ms",
                         m_opt.fit_radius, m_loc_builds, m_loc_global, m_loc_orbitals ? (double)m_loc_aux_sum / m_loc_orbitals : 0.0, m_naux,
                         m_loc_new_domains, m_loc_factor_ms, m_loc_y_ms, m_loc_solve_ms);
    if (m_oc_calls > 0) {  // -qm.ri_occ_threshold (Claude Generated, Nov 2026)
        const double nb = (double)std::max<long>(1, m_oc_builds);
        s += fmt::format("{}occ-RI-K threshold {:.1e}: {} of {} builds localised ({} on the tile tensor: indefinite density); mean X flops "
                         "{:.2f} % of dense, K flops {:.2f} % of dense, factor runs {:.2f} % of n r; pivoted Cholesky {:.0f} ms, X {:.0f} ms, "
                         "rank update {:.0f} ms (per-thread means); {} localisation sweeps, selection frozen in {} builds",
                         s.empty() ? "" : "; ", m_opt.occ_threshold, m_oc_builds, m_oc_calls, m_oc_indefinite, 100.0 * m_oc_fx / nb,
                         100.0 * m_oc_fk / nb, 100.0 * m_oc_ofrac / nb, m_oc_loc_ms, m_oc_x_ms, m_oc_k_ms, m_oc_sweeps, m_oc_frozen_builds);
        m_oc_calls = m_oc_builds = m_oc_indefinite = m_oc_sweeps = m_oc_frozen_builds = 0;
        m_oc_fx = m_oc_fk = m_oc_ofrac = m_oc_loc_ms = m_oc_x_ms = m_oc_k_ms = 0.0;
    }
    m_loc_builds = m_loc_global = m_loc_orbitals = m_loc_aux_sum = m_loc_new_domains = 0;
    m_loc_factor_ms = m_loc_y_ms = m_loc_solve_ms = 0.0;
    m_bt_builds = m_bt_passes = m_bt_ybatches = 0;
    m_bt_int_ms = m_bt_y_ms = m_bt_solve_ms = m_bt_syrk_ms = m_bt_j_ms = m_bt_dev_ms = 0.0;
    m_fp_builds = 0;
    m_fp_ms = 0.0;
    return s;
}

void RIJK::buildBatched(const Matrix& P, Matrix& J, Matrix* K, const Eigen::MatrixXd* Vocc) const
{
    using clk = std::chrono::steady_clock;
    const Direct& d = *m_dd;
    const int n = m_n, N = m_naux, threads = std::max(1, m_opt.threads);
    const int naux_sh = (int)m_aux.size();
    const Eigen::Index np = npair();
    if (K && m_opt.fit_radius > 0.0 && buildBatchedLocal(P, J, *K, Vocc)) {
        ++m_bt_builds;
        return;
    }
    if (K && m_opt.fit_radius > 0.0) ++m_loc_global;  // indefinite P or a domain metric not positive definite: global fit
    curcuma::ScopedBlasThreads blas_guard(1);  // our own OpenMP over single-threaded BLAS calls (as build())
    std::vector<double> Pw;
    packContractionWeights(P, Pw);

    // Density factor (as build()): sqrt(2) C_occ from the caller or the eigen-factorisation of P
    Eigen::MatrixXd Vown;
    const Eigen::MatrixXd* Vp = nullptr;
    int npos = 0;
    if (K) {
        if (Vocc && Vocc->rows() == n && Vocc->cols() > 0) {
            Vp = Vocc;
            npos = (int)Vocc->cols();
        } else {
            const auto tf = clk::now();
            factorDensity(P, Vown, npos);
            m_factor_ms += msSince(tf);
            Vp = &Vown;
        }
    }
    const int r = Vp ? (int)Vp->cols() : 0;
    const bool chol = m_gL.size() != 0;
    Eigen::MatrixXd F;  // eigen metric: X = F Y, F = w^-1/2 U^T
    if (K && !chol) F = m_gw.cwiseSqrt().cwiseInverse().asDiagonal() * m_gU.transpose();
    // Orbital batches with one sign each; width from the memory limit (Y: naux n rb, eigen also X: nfit n rb)
    struct OrbBatch {
        int k0, cnt;
        double sign;
    };
    std::vector<OrbBatch> obs;
    if (K && r > 0) {
        const double ycol_mb = (double)N * n * 8.0 / 1.0e6 * (chol ? 1.0 : 2.0);
        // the FP32 tensor (mixed precision) stays in memory next to Y
        const double held_mb = (double)m_T32.size() * 4.0 / 1.0e6;
        const int rb = std::clamp((int)std::floor((m_opt.max_memory_mb - m_fixed_mb - held_mb) / ycol_mb), 1, r);
        for (int k0 = 0; k0 < npos; k0 += rb) obs.push_back({ k0, std::min(rb, npos - k0), 1.0 });
        for (int k0 = npos; k0 < r; k0 += rb) obs.push_back({ k0, std::min(rb, r - k0), -1.0 });
    }
    const int nob = (int)obs.size();
    const int npass = std::max(2, nob);

    Eigen::VectorXd g = Eigen::VectorXd::Zero(N), c;
    std::vector<double> Jp((size_t)np, 0.0);
    Matrix Tb((Eigen::Index)m_batch_rows, np);
    Matrix Y, X;
    std::vector<Eigen::MatrixXd> Kt(K ? threads : 0);
    for (auto& k : Kt) k = Eigen::MatrixXd::Zero(n, n);
    Eigen::MatrixXd Kdev;  // device-accumulated part (full)
    long blocks = 0, skipped = 0;
    for (int pass = 0; pass < npass; ++pass) {
        const OrbBatch* ob = pass < nob ? &obs[pass] : nullptr;
        const bool doG = pass == 0, doJ = pass == 1;
        if (!doG && !doJ && !ob) continue;
        ++m_bt_passes;
        Eigen::MatrixXd Vb;
        if (ob) {
            Vb = Vp->middleCols(ob->k0, ob->cnt);
            Y.resize(N, (Eigen::Index)n * ob->cnt);
            ++m_bt_ybatches;
        }
        for (const auto& cb : m_aux_batches) {
            const int row0 = d.ao.first[cb.first];
            const int rows = (cb.second < naux_sh ? d.ao.first[cb.second] : N) - row0;
            const auto ti = clk::now();
            Tb.topRows(rows).setZero();
            fillRows(nullptr, cb.first, cb.second, Tb.data(), np, 0, blocks, skipped);
            for (int q = 0; q < rows; ++q) Tb.row(q) *= m_dn(row0 + q);
            m_bt_int_ms += msSince(ti);
            if (doG) {
#pragma omp parallel for schedule(static) num_threads(threads)
                for (int q = 0; q < rows; ++q) {
                    const double* t = Tb.data() + (size_t)q * np;
                    double s = 0.0;
                    for (Eigen::Index k = 0; k < np; ++k) s += t[k] * Pw[k];
                    g(row0 + q) = s;
                }
            }
            if (doJ) {
                const auto tj = clk::now();
                const Eigen::Index chunk = 1024, nchunks = (np + chunk - 1) / chunk;
#pragma omp parallel for schedule(static) num_threads(threads)
                for (Eigen::Index b = 0; b < nchunks; ++b) {
                    const Eigen::Index c0 = b * chunk, w = std::min(chunk, np - c0);
                    double* out = Jp.data() + c0;
                    for (int q = 0; q < rows; ++q) {
                        const double cq = c(row0 + q);
                        const double* t = Tb.data() + (size_t)q * np + c0;
                        for (Eigen::Index k = 0; k < w; ++k) out[k] += cq * t[k];
                    }
                }
                m_bt_j_ms += msSince(tj);
            }
            if (ob) {
                const auto ty = clk::now();
#pragma omp parallel num_threads(threads)
                {
                    Eigen::MatrixXd Fu = Eigen::MatrixXd::Zero(n, n);  // only the upper triangle is written/read
#pragma omp for schedule(static)
                    for (int q = 0; q < rows; ++q) {
                        const double* tq = Tb.data() + (size_t)q * np;
                        for (int m = 0; m < n; ++m)
                            std::memcpy(Fu.data() + (size_t)m * n, tq + (size_t)m * (m + 1) / 2, sizeof(double) * (size_t)(m + 1));
                        Eigen::Map<Eigen::MatrixXd> Yq(Y.data() + (size_t)(row0 + q) * n * ob->cnt, n, ob->cnt);
                        Yq.noalias() = Fu.selfadjointView<Eigen::Upper>() * Vb;
                    }
                }
                m_bt_y_ms += msSince(ty);
            }
        }
        if (doG) c = metricSolve(g);
        if (!ob) continue;
        // X = L^-1 Y (or F Y) and the rank updates; the device hook does both for the Cholesky metric
        if (chol && m_dev_exchange) {
            const auto td = clk::now();
            if (Kdev.size() == 0) Kdev = Eigen::MatrixXd::Zero(n, n);
            if (m_dev_exchange(Y, ob->cnt, ob->sign, Kdev)) {
                m_bt_dev_ms += msSince(td);
                continue;
            }
            m_dev_exchange = nullptr;  // device error: this batch and the rest on the CPU (the caller counted it)
            Kdev.setZero();            // a failed call may have added part of the batch
            // earlier batches done on the device are lost: redo the build on the CPU
            Kdev.resize(0, 0);
            buildBatched(P, J, K, Vocc);
            return;
        }
        const auto ts = clk::now();
        const Matrix* Xs = &Y;
        if (chol)
            lowerSolveRows(m_gL, Y, threads);
        else {
            leftMultiplyRows(F, Y, X, threads);
            Xs = &X;
        }
        m_bt_solve_ms += msSince(ts);
        const auto tk = clk::now();
        const int cnt = ob->cnt, rowsX = (int)Xs->rows();
        const int nq = std::clamp(512 / std::max(1, cnt) + 1, 1, 64);
        const int nbatch = (rowsX + nq - 1) / nq;
#pragma omp parallel num_threads(threads)
        {
#ifdef _OPENMP
            const int tid = omp_get_thread_num();
#else
            const int tid = 0;
#endif
#pragma omp for schedule(static)
            for (int b = 0; b < nbatch; ++b) {
                const int Q0 = b * nq, qn = std::min(nq, rowsX - Q0);
                Eigen::Map<const Eigen::MatrixXd> Xb(Xs->data() + (size_t)Q0 * n * cnt, n, (Eigen::Index)qn * cnt);
                Kt[tid].selfadjointView<Eigen::Lower>().rankUpdate(Xb, ob->sign);
            }
        }
        m_bt_syrk_ms += msSince(tk);
    }
    J.resize(n, n);
    unpackSymmetric(Jp.data(), n, J.data());
    if (K) {
        Eigen::MatrixXd Ks = Eigen::MatrixXd::Zero(n, n);
        for (int t = 0; t < (int)Kt.size(); ++t)
            for (int q = 0; q < n; ++q)
                for (int m = q; m < n; ++m) Ks(m, q) += Kt[t](m, q);
        if (Kdev.size())
            for (int q = 0; q < n; ++q)
                for (int m = q; m < n; ++m) Ks(m, q) += Kdev(m, q);
        K->resize(n, n);
        for (int q = 0; q < n; ++q)
            for (int m = q; m < n; ++m) {
                (*K)(m, q) = Ks(m, q);
                (*K)(q, m) = Ks(m, q);
            }
    }
    ++m_bt_builds;
}

void RIJK::buildFP32(const Matrix& P, Matrix& J, Matrix* K, const Eigen::MatrixXd* Vocc) const
{
    const auto t0 = std::chrono::steady_clock::now();
    const int n = m_n, threads = std::max(1, m_opt.threads);
    const Eigen::Index np = npair();
    curcuma::ScopedBlasThreads blas_guard(1);
    Eigen::MatrixXd Vown;
    const Eigen::MatrixXd* Vp = Vocc;
    int npos = 0;
    if (!K) {
        // Coulomb only: g_Q = B_Q . w, J = sum_Q g_Q B_Q (FP64 accumulation of FP32 rows)
        std::vector<double> Pw;
        packContractionWeights(P, Pw);
        Eigen::VectorXd g(m_nfit);
#pragma omp parallel for schedule(static) num_threads(threads)
        for (int Q = 0; Q < m_nfit; ++Q) {
            const float* t = m_T32.data() + (size_t)Q * np;
            double s = 0.0;
            for (Eigen::Index k = 0; k < np; ++k) s += (double)t[k] * Pw[k];
            g(Q) = s;
        }
        std::vector<double> Jp((size_t)np, 0.0);
        const Eigen::Index chunk = 1024, nchunks = (np + chunk - 1) / chunk;
#pragma omp parallel for schedule(static) num_threads(threads)
        for (Eigen::Index b = 0; b < nchunks; ++b) {
            const Eigen::Index c0 = b * chunk, w = std::min(chunk, np - c0);
            double* out = Jp.data() + c0;
            for (int Q = 0; Q < m_nfit; ++Q) {
                const double gq = g(Q);
                const float* t = m_T32.data() + (size_t)Q * np + c0;
                for (Eigen::Index k = 0; k < w; ++k) out[k] += gq * (double)t[k];
            }
        }
        J.resize(n, n);
        unpackSymmetric(Jp.data(), n, J.data());
        ++m_fp_builds;
        m_fp_ms += msSince(t0);
        return;
    }
    if (Vp && Vp->rows() == n && Vp->cols() > 0) {
        npos = (int)Vp->cols();
    } else {
        const auto tf = std::chrono::steady_clock::now();
        factorDensity(P, Vown, npos);
        m_factor_ms += msSince(tf);
        Vp = &Vown;
    }
    const Eigen::MatrixXf Vf = Vp->cast<float>();
    const Eigen::MatrixXd& Vd = *Vp;
    const int r = (int)Vf.cols(), nneg = r - npos;
    const int nq = std::clamp(512 / std::max(1, r) + 1, 1, 64);
    const int nbatch = (m_nfit + nq - 1) / nq;
    std::vector<Eigen::MatrixXd> Kt(threads);
    std::vector<std::vector<double>> Jt(threads);
#pragma omp parallel num_threads(threads)
    {
#ifdef _OPENMP
        const int tid = omp_get_thread_num();
#else
        const int tid = 0;
#endif
        Eigen::MatrixXd& Kl = Kt[tid];
        std::vector<double>& Jl = Jt[tid];
        Kl = Eigen::MatrixXd::Zero(n, n);
        Jl.assign((size_t)np, 0.0);
        Eigen::MatrixXf Y, Ff, Kb;
        Eigen::MatrixXd Yd, Fd;
        if (m_fp32_arith) {
            Ff = Eigen::MatrixXf::Zero(n, n);
            Kb.resize(n, n);
        } else
            Fd = Eigen::MatrixXd::Zero(n, n);
#pragma omp for schedule(static)
        for (int b = 0; b < nbatch; ++b) {
            if (!m_fp32_arith) {
                // FP32 storage, FP64 arithmetic (second phase): the rows widened to FP64, then exactly the stored build
                const int Q0 = b * nq, cnt = std::min(nq, m_nfit - Q0);
                Yd.resize((Eigen::Index)cnt * n, r);
                for (int q = 0; q < cnt; ++q) {
                    const float* tq = m_T32.data() + (size_t)(Q0 + q) * np;
                    for (int m = 0; m < n; ++m) {
                        const float* src = tq + (size_t)m * (m + 1) / 2;
                        double* dst = Fd.data() + (size_t)m * n;
                        for (int k = 0; k <= m; ++k) dst[k] = (double)src[k];
                    }
                    Yd.middleRows((Eigen::Index)q * n, n).noalias() = Fd.selfadjointView<Eigen::Upper>() * Vd;
                    double gq = 0.0;
                    for (int k = 0; k < r; ++k) {
                        const double d = Vd.col(k).dot(Yd.col(k).segment((Eigen::Index)q * n, n));
                        gq += k < npos ? d : -d;
                    }
                    double* jl = Jl.data();
                    for (Eigen::Index p = 0; p < np; ++p) jl[p] += gq * (double)tq[p];
                }
                if (npos > 0) {
                    Eigen::Map<const Eigen::MatrixXd> Yp(Yd.data(), n, (Eigen::Index)cnt * npos);
                    Kl.selfadjointView<Eigen::Lower>().rankUpdate(Yp, 1.0);
                }
                if (nneg > 0) {
                    Eigen::Map<const Eigen::MatrixXd> Yn(Yd.data() + (size_t)cnt * n * npos, n, (Eigen::Index)cnt * nneg);
                    Kl.selfadjointView<Eigen::Lower>().rankUpdate(Yn, -1.0);
                }
                continue;
            }
            const int Q0 = b * nq, cnt = std::min(nq, m_nfit - Q0);
            Y.resize((Eigen::Index)cnt * n, r);
            for (int q = 0; q < cnt; ++q) {
                const float* tq = m_T32.data() + (size_t)(Q0 + q) * np;
                for (int m = 0; m < n; ++m) std::memcpy(Ff.data() + (size_t)m * n, tq + (size_t)m * (m + 1) / 2, sizeof(float) * (size_t)(m + 1));
                Y.middleRows((Eigen::Index)q * n, n).noalias() = Ff.selfadjointView<Eigen::Upper>() * Vf;
                // g_q = Tr(B^q P) = sum_k s_k v_k . X^q_k, accumulated in FP64
                double gq = 0.0;
                for (int k = 0; k < r; ++k) {
                    const float* y = Y.data() + (size_t)k * Y.rows() + (size_t)q * n;
                    const double* v = Vd.data() + (size_t)k * n;
                    double dsum = 0.0;
                    for (int m = 0; m < n; ++m) dsum += v[m] * (double)y[m];
                    gq += k < npos ? dsum : -dsum;
                }
                double* jl = Jl.data();
                for (Eigen::Index p = 0; p < np; ++p) jl[p] += gq * (double)tq[p];
            }
            // K_b in FP32 (ssyrk), added into the FP64 K of this thread
            Kb.triangularView<Eigen::Lower>().setZero();
            if (npos > 0) {
                Eigen::Map<const Eigen::MatrixXf> Yp(Y.data(), n, (Eigen::Index)cnt * npos);
                Kb.selfadjointView<Eigen::Lower>().rankUpdate(Yp, 1.0f);
            }
            if (nneg > 0) {
                Eigen::Map<const Eigen::MatrixXf> Yn(Y.data() + (size_t)cnt * n * npos, n, (Eigen::Index)cnt * nneg);
                Kb.selfadjointView<Eigen::Lower>().rankUpdate(Yn, -1.0f);
            }
            for (int q = 0; q < n; ++q)
                for (int m = q; m < n; ++m) Kl(m, q) += (double)Kb(m, q);
        }
    }
    Eigen::MatrixXd Ks = Eigen::MatrixXd::Zero(n, n);
    std::vector<double> Js((size_t)np, 0.0);
    for (int t = 0; t < threads; ++t) {
        if (Kt[t].size())
            for (int q = 0; q < n; ++q)
                for (int m = q; m < n; ++m) Ks(m, q) += Kt[t](m, q);
        if (!Jt[t].empty())
            for (Eigen::Index p = 0; p < np; ++p) Js[p] += Jt[t][p];
    }
    J.resize(n, n);
    unpackSymmetric(Js.data(), n, J.data());
    K->resize(n, n);
    for (int q = 0; q < n; ++q)
        for (int m = q; m < n; ++m) {
            (*K)(m, q) = Ks(m, q);
            (*K)(q, m) = Ks(m, q);
        }
    ++m_fp_builds;
    m_fp_ms += msSince(t0);
}

// ---------------------------------------------------------------------------------
// 4a'. Local exchange fit (Claude Generated, Oct 2026; -qm.ri_fit_radius > 0, an APPROXIMATION)
// ---------------------------------------------------------------------------------
//
// P = L L^T with L the pivoted Cholesky factor of P (columns l_k localised around their pivot function for an
// insulator; exact factorisation, no orbital localisation iterations). K = sum_k (B l_k)(B l_k)^T is the global fit;
// the local fit replaces, per column k, the global auxiliary space by the domain F_k (auxiliary functions on atoms
// within R of the core atoms of l_k: the pivot atom plus the atoms with the largest sum_{m on A} l_mk^2 until they hold
// 99.9 % of sum_m l_mk^2):
//   Y_k(:, P) = T_n^P l_k (P in F_k),   K_k = Y_k J_F^-1 Y_k^T = X_k X_k^T,  X_k = Y_k L_F^-T,   J_F = L_F L_F^T.
// For one density the robust (Dunlap) and the symmetric local fit coincide (both sides use F_k), so the error per
// column is the Coulomb norm of the fitting residual of the densities chi_m l_k outside F_k; R -> infinity gives the
// global fit (tested). Domains follow the pivots, so the Fock matrix is only piecewise smooth in P (a pivot change
// changes a domain); J keeps the global fit (passes as in buildBatched). The metric factor of each distinct domain is
// cached for the geometry.

bool RIJK::buildBatchedLocal(const Matrix& P, Matrix& J, Matrix& K, const Eigen::MatrixXd* Vocc) const
{
    constexpr double kCoreFraction = 0.999;  // share of sum_m l_mk^2 on the core atoms of column k
    (void)Vocc;
    using clk = std::chrono::steady_clock;
    const Direct& d = *m_dd;
    const int n = m_n, N = m_naux, threads = std::max(1, m_opt.threads);
    const int naux_sh = (int)m_aux.size();
    const Eigen::Index np = npair();
    const int natoms = (int)m_atom_xyz.rows();
    curcuma::ScopedBlasThreads blas_guard(1);

    // 1. pivoted Cholesky of P (positive semidefinite for every density runSCF builds; an indefinite P falls back)
    const auto tf = clk::now();
    Eigen::MatrixXd Pd(P);
    Eigen::VectorXd dg = Pd.diagonal();
    const double dmax = dg.maxCoeff();
    if (!(dmax > 0.0)) return false;
    const double tol = 1.0e-12 * dmax;
    Eigen::MatrixXd Lc(n, n);
    std::vector<int> piv;
    int r = 0;
    const bool frozen = m_loc_frozen && (int)m_loc_piv.size() <= n;
    for (; r < n; ++r) {
        Eigen::Index p = 0;
        double dp = 0.0;
        if (frozen) {
            // fixed pivot order (Cholesky of P in a fixed permutation: smooth in P); stop where the old rank ended
            if (r >= (int)m_loc_piv.size()) break;
            p = m_loc_piv[r];
            dp = dg(p);
            if (dp <= tol) {  // rank changed: re-pivot from scratch
                m_loc_frozen = false;
                m_loc_unchanged = 0;
                return buildBatchedLocal(P, J, K, Vocc);
            }
        } else {
            dp = dg.maxCoeff(&p);
            if (dp <= tol) break;
        }
        Eigen::VectorXd col = Pd.col(p);
        if (r > 0) col.noalias() -= Lc.leftCols(r) * Lc.row(p).leftCols(r).transpose();
        col /= std::sqrt(dp);
        Lc.col(r) = col;
        dg -= col.cwiseAbs2();
        dg(p) = 0.0;
        piv.push_back((int)p);
    }
    if (dg.minCoeff() < -1.0e-8 * dmax) return false;  // indefinite
    if (frozen && dg.maxCoeff() > 1.0e-10 * dmax) {  // the frozen rank misses part of P: re-pivot
        m_loc_frozen = false;
        m_loc_unchanged = 0;
        return buildBatchedLocal(P, J, K, Vocc);
    }
    // 2. core atoms and domains (atom sets), grouped. Domains follow the pivots until two consecutive builds have the
    // same pivots and domains (or after 10 builds); from then on both stay fixed for this geometry, so the Fock matrix
    // is a smooth function of P (with moving domains the SCF did not converge at R = 4 Bohr for benzene).
    std::vector<std::vector<int>> dom(r);
    for (int k = 0; k < r && frozen; ++k) dom[k] = m_loc_dom[k];
    for (int k = 0; k < r && !frozen; ++k) {
        std::vector<double> w(natoms, 0.0);
        double tot = 0.0;
        for (int m = 0; m < n; ++m) {
            const double v = Lc(m, k) * Lc(m, k);
            w[m_ao_atom[m]] += v;
            tot += v;
        }
        // core: the pivot atom plus the atoms with the largest weights until they hold kCoreFraction of sum_m l_mk^2
        std::vector<int> order(natoms);
        for (int A = 0; A < natoms; ++A) order[A] = A;
        std::sort(order.begin(), order.end(), [&](int a, int b) { return w[a] > w[b] || (w[a] == w[b] && a < b); });
        std::vector<int> core{ m_ao_atom[piv[k]] };
        double acc = w[core[0]];
        for (int A : order) {
            if (acc >= kCoreFraction * tot) break;
            if (A == core[0]) continue;
            core.push_back(A);
            acc += w[A];
        }
        for (int B = 0; B < natoms; ++B)
            for (int A : core)
                if ((m_atom_xyz.row(A) - m_atom_xyz.row(B)).norm() <= m_opt.fit_radius) {
                    dom[k].push_back(B);
                    break;
                }
    }
    if (!frozen) {
        m_loc_unchanged = (piv == m_loc_piv && dom == m_loc_dom) ? m_loc_unchanged + 1 : 0;
        m_loc_piv = piv;
        m_loc_dom = dom;
        if (m_loc_unchanged >= 1 || m_loc_builds + 1 >= 10) m_loc_frozen = true;
    }
    // aux functions per atom (contiguous), domain function lists and offsets
    std::vector<int> afirst(natoms, -1), acount(natoms, 0);
    for (int Pi = 0; Pi < N; ++Pi) {
        const int A = m_auxfn_atom[Pi];
        if (afirst[A] < 0) afirst[A] = Pi;
        ++acount[A];
    }
    std::vector<int> fk(r, 0);
    std::vector<std::vector<int>> off(r);  // off[k][atom] = first local column of that atom in F_k, -1 if absent
    std::vector<std::shared_ptr<Eigen::MatrixXd>> LF(r);
    std::vector<std::vector<std::pair<int, int>>> byAtom(natoms);  // atom -> (orbital k, local offset)
    long new_dom = 0;
    for (int k = 0; k < r; ++k) {
        off[k].assign(natoms, -1);
        for (int B : dom[k]) {
            if (acount[B] == 0) continue;
            off[k][B] = fk[k];
            byAtom[B].push_back({ k, fk[k] });
            fk[k] += acount[B];
        }
        auto it = m_dom_cache.find(dom[k]);
        if (it == m_dom_cache.end()) {
            std::vector<int> fn;
            for (int B : dom[k])
                for (int j = 0; j < acount[B]; ++j) fn.push_back(afirst[B] + j);
            Eigen::MatrixXd JF((Eigen::Index)fn.size(), (Eigen::Index)fn.size());
            for (size_t a = 0; a < fn.size(); ++a)
                for (size_t b = 0; b < fn.size(); ++b) JF(a, b) = m_Jn(fn[a], fn[b]);
            Eigen::LLT<Eigen::MatrixXd> llt(JF);
            if (llt.info() != Eigen::Success) return false;
            it = m_dom_cache.emplace(dom[k], std::make_shared<Eigen::MatrixXd>(llt.matrixL())).first;
            ++new_dom;
        }
        LF[k] = it->second;
    }
    m_loc_factor_ms += msSince(tf);
    m_loc_new_domains += new_dom;
    // 3. passes: 0 = g and Y_k, 1 = J
    std::vector<Eigen::MatrixXd> Y(r);
    for (int k = 0; k < r; ++k) Y[k].resize(n, fk[k]);
    Eigen::VectorXd g = Eigen::VectorXd::Zero(N), c;
    std::vector<double> Jp((size_t)np, 0.0);
    Matrix Tb((Eigen::Index)m_batch_rows, np);
    std::vector<double> Pw;
    packContractionWeights(P, Pw);
    long blocks = 0, skipped = 0;
    for (int pass = 0; pass < 2; ++pass) {
        ++m_bt_passes;
        for (const auto& cb : m_aux_batches) {
            const int row0 = d.ao.first[cb.first];
            const int rows = (cb.second < naux_sh ? d.ao.first[cb.second] : N) - row0;
            const auto ti = clk::now();
            Tb.topRows(rows).setZero();
            fillRows(nullptr, cb.first, cb.second, Tb.data(), np, 0, blocks, skipped);
            for (int q = 0; q < rows; ++q) Tb.row(q) *= m_dn(row0 + q);
            m_bt_int_ms += msSince(ti);
            if (pass == 0) {
                const auto ty = clk::now();
#pragma omp parallel num_threads(threads)
                {
                    Eigen::MatrixXd Fu = Eigen::MatrixXd::Zero(n, n), Vb, Yb;
#pragma omp for schedule(dynamic)
                    for (int q = 0; q < rows; ++q) {
                        const int Pi = row0 + q, A = m_auxfn_atom[Pi];
                        const double* tq = Tb.data() + (size_t)q * np;
                        double s = 0.0;
                        for (Eigen::Index k = 0; k < np; ++k) s += tq[k] * Pw[k];
                        g(Pi) = s;
                        const auto& ks = byAtom[A];
                        if (ks.empty()) continue;
                        for (int m = 0; m < n; ++m)
                            std::memcpy(Fu.data() + (size_t)m * n, tq + (size_t)m * (m + 1) / 2, sizeof(double) * (size_t)(m + 1));
                        Vb.resize(n, (Eigen::Index)ks.size());
                        for (size_t j = 0; j < ks.size(); ++j) Vb.col(j) = Lc.col(ks[j].first);
                        Yb.noalias() = Fu.selfadjointView<Eigen::Upper>() * Vb;
                        const int jP = Pi - afirst[A];
                        for (size_t j = 0; j < ks.size(); ++j) Y[ks[j].first].col(ks[j].second + jP) = Yb.col(j);
                    }
                }
                m_loc_y_ms += msSince(ty);
            } else {
                const auto tj = clk::now();
                const Eigen::Index chunk = 1024, nchunks = (np + chunk - 1) / chunk;
#pragma omp parallel for schedule(static) num_threads(threads)
                for (Eigen::Index b = 0; b < nchunks; ++b) {
                    const Eigen::Index c0 = b * chunk, w = std::min(chunk, np - c0);
                    double* out = Jp.data() + c0;
                    for (int q = 0; q < rows; ++q) {
                        const double cq = c(row0 + q);
                        const double* t = Tb.data() + (size_t)q * np + c0;
                        for (Eigen::Index kk = 0; kk < w; ++kk) out[kk] += cq * t[kk];
                    }
                }
                m_bt_j_ms += msSince(tj);
            }
        }
        if (pass == 0) {
            c = metricSolve(g);
            // per column k: X_k = Y_k L_F^-T, K += X_k X_k^T
            const auto ts = clk::now();
            std::vector<Eigen::MatrixXd> Kt(threads, Eigen::MatrixXd());
#pragma omp parallel num_threads(threads)
            {
#ifdef _OPENMP
                const int tid = omp_get_thread_num();
#else
                const int tid = 0;
#endif
                Kt[tid] = Eigen::MatrixXd::Zero(n, n);
#pragma omp for schedule(dynamic)
                for (int k = 0; k < r; ++k) {
                    if (fk[k] == 0) continue;
                    LF[k]->transpose().triangularView<Eigen::Upper>().solveInPlace<Eigen::OnTheRight>(Y[k]);
                    Kt[tid].selfadjointView<Eigen::Lower>().rankUpdate(Y[k], 1.0);
                    Eigen::MatrixXd().swap(Y[k]);
                }
            }
            Eigen::MatrixXd Ks = Eigen::MatrixXd::Zero(n, n);
            for (int t = 0; t < threads; ++t)
                if (Kt[t].size())
                    for (int q = 0; q < n; ++q)
                        for (int m = q; m < n; ++m) Ks(m, q) += Kt[t](m, q);
            K.resize(n, n);
            for (int q = 0; q < n; ++q)
                for (int m = q; m < n; ++m) {
                    K(m, q) = Ks(m, q);
                    K(q, m) = Ks(m, q);
                }
            m_loc_solve_ms += msSince(ts);
        }
    }
    J.resize(n, n);
    unpackSymmetric(Jp.data(), n, J.data());
    ++m_loc_builds;
    m_loc_orbitals += r;
    for (int k = 0; k < r; ++k) m_loc_aux_sum += fk[k];
    return true;
}

// =================================================================================
// 4b. Integral-direct 3-index blocks (Claude Generated, Oct 2026, WP15 local fitting)
// =================================================================================
// The same helpers as RIJK::setup (makePair, unitShell, schwarzOf, pairBlock, transformAxis3, the OutMaps),
// called block by block; RIJK itself is not touched. Shell pairs are kept per first shell A in a sorted list of
// partners B >= A, so a lookup is a binary search.

struct ThreeIndexDirect::Impl {
    std::vector<Shell> osh, aux, units;
    OutMap oo, ao;
    std::vector<std::vector<int>> partner;  ///< partner[A] = sorted B >= A with a built pair
    std::vector<std::vector<int>> neigh;    ///< neigh[A] = sorted B (either order) with a built pair
    std::vector<std::vector<Pair>> pairs;   ///< pairs[A][k] = pair (A, partner[A][k])
    std::vector<Pair> apairs;
    double screening = 1e-12;
    long npairs = 0;
    const Pair* find(int A, int B) const
    {
        const std::vector<int>& p = partner[A];
        auto it = std::lower_bound(p.begin(), p.end(), B);
        if (it == p.end() || *it != B) return nullptr;
        return &pairs[A][it - p.begin()];
    }
};

ThreeIndexDirect::ThreeIndexDirect() = default;
ThreeIndexDirect::~ThreeIndexDirect() = default;

bool ThreeIndexDirect::setup(const std::vector<GTO::Orbital>& basis, const Matrix* Q, const std::vector<Shell>& aux,
                             bool spherical_aux, double screening, int threads, std::string& why)
{
    auto d = std::make_shared<Impl>();
    d->osh = orbitalShells(basis);
    d->oo = orbitalOutMap(d->osh, (int)basis.size(), Q);
    d->aux = aux;
    d->ao = auxOutMap(d->aux, spherical_aux);
    d->screening = screening;
    const int ns = (int)d->osh.size(), na = (int)d->aux.size();
    if (ns == 0 || na == 0) {
        why = "empty orbital or auxiliary basis";
        return false;
    }
    d->units.reserve(na);  // apairs point into units: no reallocation after this
    for (const Shell& s : d->aux) d->units.push_back(unitShell(s));
    d->apairs.reserve(na);
    for (int c = 0; c < na; ++c) d->apairs.push_back(makePair(d->aux[c], d->units[c]));
    for (Pair& p : d->apairs) p.schwarz = schwarzOf(p);
    d->partner.assign(ns, {});
    d->pairs.resize(ns);
    constexpr double kPrefactorCut = 1.0e-22;  // exp(-ab/(a+b) R^2) below this for every primitive pair: not built
#pragma omp parallel for schedule(dynamic) num_threads(std::max(1, threads))
    for (int A = 0; A < ns; ++A) {
        const Shell& sA = d->osh[A];
        for (int B = A; B < ns; ++B) {
            const Shell& sB = d->osh[B];
            const double R2 = (sA.x - sB.x) * (sA.x - sB.x) + (sA.y - sB.y) * (sA.y - sB.y) + (sA.z - sB.z) * (sA.z - sB.z);
            double kmax = 0.0;
            for (double a : sA.exps)
                for (double b : sB.exps) kmax = std::max(kmax, std::exp(-a * b / (a + b) * R2));
            if (kmax < kPrefactorCut) continue;
            d->partner[A].push_back(B);
            d->pairs[A].push_back(makePair(sA, sB));
            d->pairs[A].back().schwarz = schwarzOf(d->pairs[A].back());
        }
    }
    d->neigh.assign(ns, {});
    for (int A = 0; A < ns; ++A) {
        d->npairs += (long)d->partner[A].size();
        for (int B : d->partner[A]) {
            d->neigh[A].push_back(B);
            if (B != A) d->neigh[B].push_back(A);
        }
    }
    for (auto& v : d->neigh) std::sort(v.begin(), v.end());
    m_impl = d;
    return true;
}

int ThreeIndexDirect::n() const { return m_impl->oo.n; }
int ThreeIndexDirect::naux() const { return m_impl->ao.n; }
int ThreeIndexDirect::nShells() const { return (int)m_impl->osh.size(); }
int ThreeIndexDirect::shellFirst(int A) const { return m_impl->oo.first[A]; }
int ThreeIndexDirect::shellWidth(int A) const { return m_impl->oo.width[A]; }
int ThreeIndexDirect::shellAtom(int A) const { return m_impl->osh[A].atom; }
int ThreeIndexDirect::nAuxShells() const { return (int)m_impl->aux.size(); }
int ThreeIndexDirect::auxFirst(int c) const { return m_impl->ao.first[c]; }
int ThreeIndexDirect::auxWidth(int c) const { return m_impl->ao.width[c]; }
int ThreeIndexDirect::auxAtom(int c) const { return m_impl->aux[c].atom; }
double ThreeIndexDirect::auxSchwarz(int c) const { return m_impl->apairs[c].schwarz; }
long ThreeIndexDirect::nPairs() const { return m_impl->npairs; }
const std::vector<int>& ThreeIndexDirect::neighbours(int A) const { return m_impl->neigh[A]; }

double ThreeIndexDirect::pairSchwarz(int A, int B) const
{
    const Pair* p = m_impl->find(std::min(A, B), std::max(A, B));
    return p ? p->schwarz : 0.0;
}

bool ThreeIndexDirect::block(int c, int A, int B, std::vector<double>& out) const
{
    const Impl& d = *m_impl;
    const int A0 = std::min(A, B), B0 = std::max(A, B);
    const Pair* pr = d.find(A0, B0);
    if (!pr || pr->schwarz * d.apairs[c].schwarz < d.screening) return false;
    thread_local std::vector<double> buf, tmp;
    pairBlock(*pr, d.apairs[c], buf);
    int dims[3] = { (int)d.osh[A0].lmn.size(), (int)d.osh[B0].lmn.size(), (int)d.aux[c].lmn.size() };
    if (d.oo.T[A0].size()) transformAxis3(buf, tmp, dims, 0, d.oo.T[A0]);
    if (d.oo.T[B0].size()) transformAxis3(buf, tmp, dims, 1, d.oo.T[B0]);
    if (d.ao.T[c].size()) transformAxis3(buf, tmp, dims, 2, d.ao.T[c]);
    if (A == A0) {
        out.swap(buf);
        return true;
    }
    // requested (A, B) with A > B: out[(a * wB + b) * wc + p] = buf[(b * wA + a) * wc + p] with wA = dims[1]
    const int wB = dims[0], wA = dims[1], wc = dims[2];
    out.resize((size_t)wA * wB * wc);
    for (int a = 0; a < wA; ++a)
        for (int b = 0; b < wB; ++b)
            std::memcpy(&out[((size_t)a * wB + b) * wc], &buf[((size_t)b * wA + a) * wc], sizeof(double) * wc);
    return true;
}

// =================================================================================
// 6. Analytic nuclear gradient of the RI energy (Claude Generated, Oct 2026)
// =================================================================================
//
// Closed-shell RHF, spin-summed density P = 2 C_o C_o^T. Raw auxiliary basis {P}, Coulomb metric
// J_PQ = (P|Q), 3-index integrals (mn|P), g_P = sum_mn (P|mn) P_mn.
//
//   E_J = 1/2 g^T J^-1 g                                   (RI-J and RI-JK)
//   E_K = -1/4 sum_mnls P_mn P_ls sum_PQ (ml|P) [J^-1]_PQ (Q|ns)   (RI-JK only)
//
// The RI-SCF is variational for its own energy (F = H + J_RI - 1/2 K_RI with J_RI = dE_J/dP,
// K_RI = -2 dE_K/dP), so only the explicit dependence on the integrals is differentiated; the
// orbital (orthonormality) response is the -W dS term of the one-electron part, with W built from
// the RI-SCF orbital energies. With d(J^-1) = -J^-1 (dJ) J^-1:
//
//   dE_J/dx = sum_P c_P sum_mn (mn|P)^x P_mn - 1/2 sum_PQ c_P c_Q (P|Q)^x,       c = J^-1 g
//   dE_K/dx = -2 sum_P sum_mn (mn|P)^x Gam^P_mn + sum_PQ M_PQ (P|Q)^x
//     Gam^P = 1/4 sum_Q [J^-1]_PQ (P (Q|..) P),   M = 1/4 J^-1 A J^-1,  A_RS = Tr((R|..) P (S|..) P)
//
// (P = 2 C_o C_o^T turns Gam^P_mn = sum_ij C_mi C_nj d^P_ij, d^P_ij = sum_Q [J^-1]_PQ (Q|ij) and
// M_PQ = sum_ij d^P_ij d^Q_ij into AO quantities.) Weigend, Haeser, Patzelt, Ahlrichs, Chem. Phys.
// Lett. 294, 143 (1998) (RI-J gradient); Weigend, Phys. Chem. Chem. Phys. 4, 4285 (2002) (RI-JK);
// the same expressions as PySCF df/grad/rhf.py (auxbasis_response). Together:
//
//   dE/dx = sum_P sum_mn G^P_mn (mn|P)^x - sum_PQ M2_PQ (P|Q)^x,
//   G^P = c_P P - 2 Gam^P,   M2 = 1/2 c c^T - M      (mode j: G^P = c_P P, M2 = 1/2 c c^T).
//
// With the stored fitted tensor B = F T_n (T_n = D T_raw, D_PP = 1/sqrt((P|P)), F = L^-1 for the
// Cholesky metric J_n = L L^T, F = w^-1/2 U^T for the eigen metric), J_raw^-1 = D F^T F D:
//   c = D F^T (B . P),  Gam = 1/4 D F^T (P B P),  M = 1/4 D F^T Z F D,  Z_RS = Tr(B^R P B^S P),
// formed with the density factor P = V S V^T (Y^Q = V (S W^Q S) V^T, W^Q = V^T B^Q V, Z = W_s W^T).
// With the eigen metric and dropped eigenvalues J^-1 is a pseudo-inverse and the formula is not the
// exact derivative (not used by default; nothing is dropped at the default cutoff in the tests).
//
// Derivative integrals: d/dA_k of a cartesian Gaussian = 2 alpha (l+1_k) - l_k (l-1_k) (same
// normalisation), from Hermite tables raised by one on both orbital shells (as gradientTwoElectron in
// qm_integrals.cpp). (mn|P): derivatives on the centres of m and n, the one on the auxiliary centre
// from translational invariance, d/dC = -(d/dA + d/dB). (P|Q): derivative on P's centre, Q's centre
// gets the negative. Only first derivatives, so the raised orbital tables need L+1 (d -> f on the
// derivative side) and the raised auxiliary tables L+1 (g -> h) only in the 2-index part.

namespace {

/// As makePair, Hermite tables raised by one on BOTH shells (centre derivatives of either shell).
Pair makePairRaised(const Shell& A, const Shell& B)
{
    Pair pr;
    pr.A = &A;
    pr.B = &B;
    for (size_t ia = 0; ia < A.exps.size(); ++ia)
        for (size_t ib = 0; ib < B.exps.size(); ++ib) {
            const double a = A.exps[ia], b = B.exps[ib];
            PrimPair pp;
            pp.ia = (int)ia;
            pp.ib = (int)ib;
            pp.p = a + b;
            pp.Px = (a * A.x + b * B.x) / pp.p;
            pp.Py = (a * A.y + b * B.y) / pp.p;
            pp.Pz = (a * A.z + b * B.z) / pp.p;
            const double ab2 = (A.x - B.x) * (A.x - B.x) + (A.y - B.y) * (A.y - B.y) + (A.z - B.z) * (A.z - B.z);
            const double K = std::exp(-a * b / pp.p * ab2);
            if (K == 0.0) continue;
            pp.Ex = hermite(A.L + 1, B.L + 1, pp.Px - A.x, pp.Px - B.x, pp.p, K);
            pp.Ey = hermite(A.L + 1, B.L + 1, pp.Py - A.y, pp.Py - B.y, pp.p, 1.0);
            pp.Ez = hermite(A.L + 1, B.L + 1, pp.Pz - A.z, pp.Pz - B.z, pp.p, 1.0);
            pr.prims.push_back(std::move(pp));
        }
    return pr;
}

/// Derivative integrals of one bra pair against one ket pair, contracted with cartesian weights:
///   gA_k = sum_{a,b,cd} W[(a nB + b) nCD + cd] d/dA_k (ab|cd),  gB_k the same for the centre of B.
/// bra: makePairRaised; ket: makePair (not differentiated here). The ket Hermite sum G_cd(t,u,v)
/// is the one of pairBlock (bra Hermite range raised by one); per bra component pair it is first
/// contracted with the weights, H = sum_cd W_cd G_cd, so each derivative term is one E E E H sum.
void derivBlock(const Pair& bra, const Pair& ket, const double* W, bool wantB, double gA[3], double gB[3])
{
    const Shell& A = *bra.A;
    const Shell& B = *bra.B;
    const Shell& C = *ket.A;
    const Shell& D = *ket.B;
    const int nA = (int)A.lmn.size(), nB = (int)B.lmn.size(), nC = (int)C.lmn.size(), nD = (int)D.lmn.size();
    const int nCD = nC * nD;
    for (int k = 0; k < 3; ++k) gA[k] = gB[k] = 0.0;
    const int LAB = A.L + B.L + 1, LCD = C.L + D.L, Ltot = LAB + LCD;
    const int sAB_t = (A.L + 2) * (B.L + 2), sAB_i = B.L + 2;  // raised tables
    const int sCD_t = (C.L + 1) * (D.L + 1), sCD_i = D.L + 1;
    const int s = Ltot + 1;
    auto at = [s](int t, int u, int v) { return ((size_t)t * s + u) * s + v; };
    const int g = LAB + 1;
    const size_t gsz = (size_t)g * g * g;
    thread_local std::vector<double> F, R, lvl, G, H;
    G.resize((size_t)nCD * gsz);
    H.resize(gsz);

    for (const PrimPair& pb : bra.prims) {
        const double alpha = A.exps[pb.ia], beta = B.exps[pb.ib];
        std::fill(G.begin(), G.end(), 0.0);
        for (const PrimPair& pk : ket.prims) {
            const double p = pb.p, q = pk.p;
            double rho = p * q / (p + q), att = 1.0;
            if (ket.omega > 0.0) {  // erf(omega r)/r (GQC-Rxn-3c long-range fit, as pairBlock)
                const double o2 = ket.omega * ket.omega, f = o2 / (o2 + rho);
                rho *= f;
                att = std::sqrt(f);
            }
            const double Wx = pb.Px - pk.Px, Wy = pb.Py - pk.Py, Wz = pb.Pz - pk.Pz;
            qmint::boysFunction(Ltot, rho * (Wx * Wx + Wy * Wy + Wz * Wz), F);
            coulombR0(Ltot, Wx, Wy, Wz, rho, F, R, lvl);
            const double pref = 2.0 * std::pow(PI, 2.5) / (p * q * std::sqrt(p + q)) * att;
            for (int cc = 0; cc < nC; ++cc) {
                const auto& lc = C.lmn[cc];
                const double wc = pref * C.coef[cc][pk.ia];
                for (int cd = 0; cd < nD; ++cd) {
                    const double w = wc * D.coef[cd][pk.ib];
                    if (w == 0.0) continue;
                    const auto& ld = D.lmn[cd];
                    const int tx = lc[0] + ld[0], ty = lc[1] + ld[1], tz = lc[2] + ld[2];
                    double ex[16], ey[16], ez[16];
                    for (int k = 0; k <= tx; ++k) ex[k] = ((k & 1) ? -1.0 : 1.0) * pk.Ex[k * sCD_t + lc[0] * sCD_i + ld[0]];
                    for (int k = 0; k <= ty; ++k) ey[k] = ((k & 1) ? -1.0 : 1.0) * pk.Ey[k * sCD_t + lc[1] * sCD_i + ld[1]];
                    for (int k = 0; k <= tz; ++k) ez[k] = ((k & 1) ? -1.0 : 1.0) * pk.Ez[k * sCD_t + lc[2] * sCD_i + ld[2]];
                    double* Gcd = &G[(size_t)(cc * nD + cd) * gsz];
                    for (int t = 0; t <= LAB; ++t)
                        for (int u = 0; u <= LAB - t; ++u)
                            for (int v = 0; v <= LAB - t - u; ++v) {
                                double acc = 0.0;
                                for (int k1 = 0; k1 <= tx; ++k1) {
                                    if (ex[k1] == 0.0) continue;
                                    double a2 = 0.0;
                                    for (int k2 = 0; k2 <= ty; ++k2) {
                                        if (ey[k2] == 0.0) continue;
                                        const double* Rr = &R[at(t + k1, u + k2, v)];
                                        double a3 = 0.0;
                                        for (int k3 = 0; k3 <= tz; ++k3) a3 += ez[k3] * Rr[k3];
                                        a2 += ey[k2] * a3;
                                    }
                                    acc += ex[k1] * a2;
                                }
                                Gcd[((size_t)t * g + u) * g + v] += w * acc;
                            }
                }
            }
        }
        // (a'b'|H) for bra powers a, b (either one shifted by +-1 on one axis)
        auto val = [&](const int a[3], const int b[3]) {
            double sum = 0.0;
            for (int t = 0; t <= a[0] + b[0]; ++t) {
                const double et = pb.Ex[t * sAB_t + a[0] * sAB_i + b[0]];
                if (et == 0.0) continue;
                for (int u = 0; u <= a[1] + b[1]; ++u) {
                    const double etu = et * pb.Ey[u * sAB_t + a[1] * sAB_i + b[1]];
                    if (etu == 0.0) continue;
                    const double* hrow = &H[((size_t)t * g + u) * g];
                    double sv = 0.0;
                    for (int v = 0; v <= a[2] + b[2]; ++v) sv += pb.Ez[v * sAB_t + a[2] * sAB_i + b[2]] * hrow[v];
                    sum += etu * sv;
                }
            }
            return sum;
        };
        for (int ca = 0; ca < nA; ++ca) {
            const auto& la = A.lmn[ca];
            for (int cb = 0; cb < nB; ++cb) {
                const double c_ab = A.coef[ca][pb.ia] * B.coef[cb][pb.ib];
                if (c_ab == 0.0) continue;
                const double* w = W + (size_t)(ca * nB + cb) * nCD;
                bool any = false;
                for (int cd = 0; cd < nCD; ++cd) {
                    if (w[cd] == 0.0) continue;
                    const double* Gk = &G[(size_t)cd * gsz];
                    if (!any) {
                        for (size_t x = 0; x < gsz; ++x) H[x] = w[cd] * Gk[x];
                        any = true;
                    } else {
                        for (size_t x = 0; x < gsz; ++x) H[x] += w[cd] * Gk[x];
                    }
                }
                if (!any) continue;
                const auto& lb = B.lmn[cb];
                int a[3] = { la[0], la[1], la[2] }, b[3] = { lb[0], lb[1], lb[2] };
                for (int k = 0; k < 3; ++k) {
                    a[k] += 1;
                    double dA = 2.0 * alpha * val(a, b);
                    a[k] -= 2;
                    if (la[k] > 0) dA -= la[k] * val(a, b);
                    a[k] += 1;
                    gA[k] += c_ab * dA;
                    if (!wantB) continue;
                    b[k] += 1;
                    double dB = 2.0 * beta * val(a, b);
                    b[k] -= 2;
                    if (lb[k] > 0) dB -= lb[k] * val(a, b);
                    b[k] += 1;
                    gB[k] += c_ab * dB;
                }
            }
        }
    }
}

/// In place T := L^-T T (L lower triangular N x N)  <=>  X := X L^-1 per column chunk (dtrsm, see lowerSolveRows).
void upperSolveRowsLT(const Eigen::MatrixXd& L, Matrix& T, int threads)
{
    const Eigen::Index N = T.rows(), ncol = T.cols(), nchunks = (ncol + kRowChunk - 1) / kRowChunk;
    double* base = T.data();
#pragma omp parallel for schedule(dynamic) num_threads(std::max(1, threads))
    for (Eigen::Index b = 0; b < nchunks; ++b) {
        const Eigen::Index c0 = b * kRowChunk, w = std::min(kRowChunk, ncol - c0);
        StridedMap X(base + c0, w, N, Eigen::OuterStride<>(ncol));
        L.triangularView<Eigen::Lower>().solveInPlace<Eigen::OnTheRight>(X);
    }
}

}  // namespace

void RIJK::applyFitTranspose(Matrix& X) const
{
    const int threads = std::max(1, m_opt.threads);
    if (m_gL.size()) {
        upperSolveRowsLT(m_gL, X, threads);
        return;
    }
    if (m_gU.size()) {
        const Eigen::MatrixXd F2 = m_gU * m_gw.cwiseSqrt().cwiseInverse().asDiagonal();  // N x nfit
        Matrix out;
        leftMultiplyRows(F2, X, out, threads);
        X.swap(out);
        return;
    }
    throw std::logic_error("RIJK::applyFitTranspose: no metric factor (setup not run)");
}

bool RIJK::gradientDensities(const Matrix& P, double kx, Eigen::VectorXd& c, Matrix& G, Eigen::MatrixXd& M2, std::string& why) const
{
    const int n = m_n, N = m_naux, threads = std::max(1, m_opt.threads);
    const int rows = tensorRows();     // mode jk: nfit (B), mode j: naux (T_n)
    const Matrix Pc = P;               // contiguous row-major
    const Eigen::Index ncol = npair(); // packed tensor and G columns
    std::vector<double> Pw;
    packContractionWeights(Pc, Pw);
    // g_Q = sum_mn T_Q,mn P_mn = sum_p T_Q,p w_p (column-compact storage, Nov 19 2026: over the stored columns)
    Eigen::VectorXd gq(rows);
    {
        const ColCompact* cc = m_cc.get();
        const Eigen::Index nc = cc ? cc->nnz : ncol;
        const double* Td = cc ? m_Tc.data() : m_T.data();
        std::vector<double> wc;
        if (cc) {
            wc.resize((size_t)nc);
            cc->gatherRow(Pw.data(), wc.data());
        }
        const double* w = cc ? wc.data() : Pw.data();
#pragma omp parallel for schedule(static) num_threads(threads)
        for (int Q = 0; Q < rows; ++Q) {
            const double* t = Td + (size_t)Q * nc;
            double s = 0.0;
            for (Eigen::Index k = 0; k < nc; ++k) s += t[k] * w[k];
            gq(Q) = s;
        }
    }
    Eigen::VectorXd cn;
    if (m_opt.mode == "j") {
        cn = fitCoefficients(gq);  // J_n^-1 g_n
    } else {
        Matrix x(rows, 1);
        for (int Q = 0; Q < rows; ++Q) x(Q, 0) = gq(Q);
        applyFitTranspose(x);  // F^T (B . P)
        cn = x.col(0);
    }
    c = m_dn.cwiseProduct(cn);  // raw auxiliary basis
    M2 = 0.5 * c * c.transpose();
    G.resize(0, 0);
    if (m_opt.mode == "j" || kx == 0.0) return true;  // Coulomb only (RI-J, or a pure density functional)

    const double need_mb = (double)N * ncol * 8.0 / 1.0e6;
    if (need_mb + tensorMB() > m_opt.max_memory_mb) {
        why = fmt::format("RI-JK gradient needs {:.1f} MB for the 3-index densities in addition to the {:.1f} MB tensor, above "
                          "-qm.ri_max_memory_mb {:g}",
                          need_mb, tensorMB(), m_opt.max_memory_mb);
        return false;
    }
    Eigen::MatrixXd V;
    int npos = 0;
    factorDensity(P, V, npos);
    const int r = (int)V.cols(), r2 = r * r;
    std::vector<double> Vr((size_t)n * r);  // row-major n x r
    for (int l = 0; l < n; ++l)
        for (int k = 0; k < r; ++k) Vr[(size_t)l * r + k] = V(l, k);
    // Per fit row Q: X = B^Q V (n x r), W^Q = V^T X (r x r), Ws^Q = (s s^T) o W^Q, so that
    // P B^Q P = V Ws^Q V^T. F^T acts on the auxiliary index only, hence F^T (P B P) = V (F^T Ws) V^T:
    // the metric solve runs on the r^2 columns of Ws instead of the n^2 columns of P B P.
    std::vector<double> Wr((size_t)rows * r2);
    Matrix Ws(rows, r2);
#pragma omp parallel num_threads(threads)
    {
        std::vector<double> X((size_t)n * r), Bfull((size_t)n * n);
#pragma omp for schedule(static)
        for (int Q = 0; Q < rows; ++Q) {
            unpackRow(Q, Bfull.data());
            const double* B = Bfull.data();
            std::fill(X.begin(), X.end(), 0.0);
            for (int m = 0; m < n; ++m) {
                double* xm = &X[(size_t)m * r];
                const double* bm = B + (size_t)m * n;
                for (int l = 0; l < n; ++l) {
                    const double b = bm[l];
                    if (b == 0.0) continue;
                    const double* vl = &Vr[(size_t)l * r];
                    for (int k = 0; k < r; ++k) xm[k] += b * vl[k];
                }
            }
            double* W = &Wr[(size_t)Q * r2];
            std::fill(W, W + r2, 0.0);
            for (int m = 0; m < n; ++m) {
                const double* vm = &Vr[(size_t)m * r];
                const double* xm = &X[(size_t)m * r];
                for (int k = 0; k < r; ++k) {
                    const double v = vm[k];
                    if (v == 0.0) continue;
                    double* wk = W + (size_t)k * r;
                    for (int l = 0; l < r; ++l) wk[l] += v * xm[l];
                }
            }
            double* ws = Ws.data() + (size_t)Q * r2;
            for (int k = 0; k < r; ++k)
                for (int l = 0; l < r; ++l) ws[(size_t)k * r + l] = ((k < npos) == (l < npos)) ? W[(size_t)k * r + l] : -W[(size_t)k * r + l];
        }
    }
    // Z_RS = Tr(B^R P B^S P) = sum_kl Ws^R_kl W^S_kl
    Matrix Z(rows, rows);
#pragma omp parallel for schedule(dynamic) num_threads(threads)
    for (int R = 0; R < rows; ++R) {
        const double* a = Ws.data() + (size_t)R * r2;
        for (int S = 0; S <= R; ++S) {
            const double* b = &Wr[(size_t)S * r2];
            double sum = 0.0;
            for (int k = 0; k < r2; ++k) sum += a[k] * b[k];
            Z(R, S) = sum;
            Z(S, R) = sum;
        }
    }
    std::vector<double>().swap(Wr);
    // Gam = 1/4 D F^T (P B P) = 1/4 D V (F^T Ws) V^T  ->  G^P = c_P P - 1/2 D_PP V (F^T Ws)^P V^T
    applyFitTranspose(Ws);  // N rows
    G.resize(N, ncol);
#pragma omp parallel num_threads(threads)
    {
        std::vector<double> U((size_t)n * r);
#pragma omp for schedule(static)
        for (int Pi = 0; Pi < N; ++Pi) {
            const double* ws = Ws.data() + (size_t)Pi * r2;
            // U = V Ws (n x r)
            std::fill(U.begin(), U.end(), 0.0);
            for (int m = 0; m < n; ++m) {
                const double* vm = &Vr[(size_t)m * r];
                double* um = &U[(size_t)m * r];
                for (int k = 0; k < r; ++k) {
                    const double v = vm[k];
                    if (v == 0.0) continue;
                    const double* wk = ws + (size_t)k * r;
                    for (int l = 0; l < r; ++l) um[l] += v * wk[l];
                }
            }
            // G^P = c_P P - 1/2 D_PP U V^T (symmetric: packed lower triangle; P symmetrised, which changes
            // nothing for an exactly symmetric density)
            double* y = G.data() + (size_t)Pi * ncol;
            const double cp = c(Pi), dp = -0.5 * kx * m_dn(Pi);  // kx: WP8 hybrid (1 for RHF)
            for (int m = 0; m < n; ++m) {
                const double* um = &U[(size_t)m * r];
                double* ym = y + (size_t)m * (m + 1) / 2;
                for (int l = 0; l <= m; ++l) {
                    const double* vl = &Vr[(size_t)l * r];
                    double sum = 0.0;
                    for (int k = 0; k < r; ++k) sum += um[k] * vl[k];
                    ym[l] = cp * (l == m ? Pc(m, m) : 0.5 * (Pc(m, l) + Pc(l, m))) + dp * sum;
                }
            }
        }
    }
    Matrix().swap(Ws);
    // M = 1/4 D F^T Z F D  (F^T Z, transpose, F^T again; Z symmetric)
    applyFitTranspose(Z);  // N x rows
    Matrix Zt = Z.transpose();
    applyFitTranspose(Zt);  // N x N
    for (int Pi = 0; Pi < N; ++Pi)
        for (int Qi = 0; Qi < N; ++Qi) M2(Pi, Qi) -= kx * 0.25 * m_dn(Pi) * m_dn(Qi) * 0.5 * (Zt(Pi, Qi) + Zt(Qi, Pi));
    return true;
}

namespace {

/// Shell data shared by the host and the device 3-index gradient (built once per gradient).
struct GradSetup {
    std::vector<Shell> osh;
    OutMap oo, ao;
    std::vector<Eigen::MatrixXd> oT, aT;  ///< transposed transforms (active/spherical -> cartesian)
    std::vector<Shell> units;
    std::vector<Pair> apairs;              ///< (C, unit s) per auxiliary shell
    std::vector<std::pair<int, int>> oidx; ///< canonical orbital shell pairs, order of RIJK::setup
    GradSetup();
    ~GradSetup();
};
GradSetup::GradSetup() = default;
GradSetup::~GradSetup() = default;

void buildGradSetup(const std::vector<GTO::Orbital>& basis, const Matrix* Q, const std::vector<Shell>& aux, bool spherical,
                    GradSetup& gs)
{
    gs.osh = orbitalShells(basis);
    gs.oo = orbitalOutMap(gs.osh, (int)basis.size(), Q);
    gs.ao = auxOutMap(aux, spherical);
    const int nsh = (int)gs.osh.size(), naux_sh = (int)aux.size();
    gs.oT.assign(nsh, Eigen::MatrixXd());
    gs.aT.assign(naux_sh, Eigen::MatrixXd());
    for (int s = 0; s < nsh; ++s)
        if (gs.oo.T[s].size()) gs.oT[s] = gs.oo.T[s].transpose();
    for (int s = 0; s < naux_sh; ++s)
        if (gs.ao.T[s].size()) gs.aT[s] = gs.ao.T[s].transpose();
    gs.units.clear();
    gs.units.reserve(aux.size());
    for (const Shell& s : aux) gs.units.push_back(unitShell(s));
    gs.apairs.clear();
    gs.apairs.reserve(aux.size());
    for (int s = 0; s < naux_sh; ++s) gs.apairs.push_back(makePair(aux[s], gs.units[s]));
    gs.oidx.clear();
    for (int A = 0; A < nsh; ++A)
        for (int B = A; B < nsh; ++B) gs.oidx.push_back({ A, B });
}

/// Cartesian weight block W[a][b][c] of the 3-index density for orbital pair k and auxiliary shell cs
/// (G^P_mn, or c_P P_mn when G is empty), back-transformed from the active/spherical functions. False
/// when the block is skipped: one-centre block, or below the density-weighted Schwarz screen.
bool weightBlock(const GradSetup& gs, const std::vector<Shell>& aux, int k, int cs, int n, const Matrix& G, const Eigen::VectorXd& c,
                 const Matrix& Pc, double schwarz, double thr, std::vector<double>& blk, std::vector<double>& tmp)
{
    const int A = gs.oidx[k].first, B = gs.oidx[k].second;
    if (gs.osh[A].atom == gs.osh[B].atom && gs.osh[B].atom == aux[cs].atom) return false;  // no gradient
    const int wA = gs.oo.width[A], wB = gs.oo.width[B], wC = gs.ao.width[cs];
    const bool fullG = G.size() != 0;
    blk.resize((size_t)wA * wB * wC);
    double gmax = 0.0;
    for (int i = 0; i < wA; ++i)
        for (int j = 0; j < wB; ++j) {
            const int m = gs.oo.first[A] + i, l = gs.oo.first[B] + j;
            const Eigen::Index col = fullG ? pairIndex(m, l) : (Eigen::Index)m * n + l;  // G packed, P full
            double* o = &blk[((size_t)i * wB + j) * wC];
            for (int s = 0; s < wC; ++s) {
                const int Pi = gs.ao.first[cs] + s;
                const double v = fullG ? G(Pi, col) : c(Pi) * Pc.data()[col];
                o[s] = v;
                gmax = std::max(gmax, std::abs(v));
            }
        }
    if (schwarz >= 0.0 && schwarz * gmax < thr) return false;
    int d[3] = { wA, wB, wC };
    if (gs.oT[A].size()) transformAxis3(blk, tmp, d, 0, gs.oT[A]);
    if (gs.oT[B].size()) transformAxis3(blk, tmp, d, 1, gs.oT[B]);
    if (gs.aT[cs].size()) transformAxis3(blk, tmp, d, 2, gs.aT[cs]);
    return true;
}

}  // namespace

Matrix RIJK::threeIndexGradient(const std::vector<GTO::Orbital>& basis, const Matrix* Q, const Eigen::VectorXd& c, const Matrix& P,
                                const Matrix& G, int natoms) const
{
    const int threads = std::max(1, m_opt.threads);
    GradSetup gs;
    buildGradSetup(basis, Q, m_aux, m_opt.spherical_aux, gs);
    for (Pair& ap : gs.apairs) ap.omega = m_opt.omega;  // erf-attenuated fit (0 = Coulomb)
    const int n = m_n, naux_sh = (int)m_aux.size(), npairs = (int)gs.oidx.size();
    // The derivative integrals are not bounded by the Schwarz factors of the undifferentiated ones
    // (factors 2 alpha), so the density-weighted screen runs two orders below the RI screening.
    const double thr = m_opt.screening * 1.0e-2;
    const bool haveSchwarz = (int)m_osch.size() == npairs && (int)m_asch.size() == naux_sh;
    const Matrix Pc = P;
    // Oct 2026 (WP8): fixed round-robin chunks with own accumulators, added in order (thread-count independent)
    const int nchunk = std::max(1, std::min(256, npairs));
    std::vector<Matrix> gt(nchunk, Matrix::Zero(natoms, 3));
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (int ch = 0; ch < nchunk; ++ch) {
        Matrix& g = gt[ch];
        std::vector<double> blk, tmp;
        for (int k = ch; k < npairs; k += nchunk) {
            const int A = gs.oidx[k].first, B = gs.oidx[k].second;
            const int aA = gs.osh[A].atom, aB = gs.osh[B].atom;
            Pair braR;
            bool built = false;
            for (int cs = 0; cs < naux_sh; ++cs) {
                const double sch = haveSchwarz ? m_osch[k] * m_asch[cs] : -1.0;
                if (!weightBlock(gs, m_aux, k, cs, n, G, c, Pc, sch, thr, blk, tmp)) continue;
                if (!built) {
                    braR = makePairRaised(gs.osh[A], gs.osh[B]);
                    built = true;
                }
                double gA[3], gB[3];
                derivBlock(braR, gs.apairs[cs], blk.data(), true, gA, gB);
                const int aC = m_aux[cs].atom;
                const double w = (A != B) ? 2.0 : 1.0;  // (A,B) and (B,A) blocks, symmetric G
                for (int x = 0; x < 3; ++x) {
                    g(aA, x) += w * gA[x];
                    g(aB, x) += w * gB[x];
                    g(aC, x) -= w * (gA[x] + gB[x]);
                }
            }
        }
    }
    Matrix grad = Matrix::Zero(natoms, 3);
    for (int t = 0; t < nchunk; ++t) grad += gt[t];
    return grad;
}

// Claude Generated (Oct 2026): the same quantity as threeIndexGradient with the integrals on the device
// (cuda/qm_gpu_ri_grad.cu). The host builds the shells, the Hermite tables of every primitive pair
// (bra raised, kets plain), the screened task list and the cartesian weight blocks (weightBlock).
bool RIJK::threeIndexGradientDevice(const std::vector<GTO::Orbital>& basis, const Matrix* Q, const Eigen::VectorXd& c, const Matrix& P,
                                    const Matrix& G, int natoms, const std::string& backend, int device, Matrix& grad,
                                    std::string& info, std::string& why) const
{
    const auto t0 = std::chrono::steady_clock::now();
    const int threads = std::max(1, m_opt.threads);
    GradSetup gs;
    buildGradSetup(basis, Q, m_aux, m_opt.spherical_aux, gs);
    const int n = m_n, nsh = (int)gs.osh.size(), naux_sh = (int)m_aux.size(), npairs = (int)gs.oidx.size();
    const double thr = m_opt.screening * 1.0e-2;
    const bool haveSchwarz = (int)m_osch.size() == npairs && (int)m_asch.size() == naux_sh;
    const Matrix Pc = P;

    // shells: orbital then auxiliary
    std::vector<int> sh_L, sh_atom, sh_ncomp, sh_lmn_off, lmn, sh_nprim, sh_coef_off, sh_exp_off;
    std::vector<double> coef, exps;
    auto addShell = [&](const Shell& s) {
        sh_L.push_back(s.L);
        sh_atom.push_back(s.atom);
        sh_ncomp.push_back((int)s.lmn.size());
        sh_lmn_off.push_back((int)lmn.size());
        for (const auto& t : s.lmn) lmn.insert(lmn.end(), t.begin(), t.end());
        sh_nprim.push_back((int)s.exps.size());
        sh_coef_off.push_back((int)coef.size());
        for (const auto& cc : s.coef) coef.insert(coef.end(), cc.begin(), cc.end());
        sh_exp_off.push_back((int)exps.size());
        exps.insert(exps.end(), s.exps.begin(), s.exps.end());
    };
    for (const Shell& s : gs.osh) addShell(s);
    for (const Shell& s : m_aux) addShell(s);
    // primitive pairs and Hermite tables
    std::vector<int> pp_ia, pp_ib, pair_pp_off(npairs), pair_npp(npairs), aux_pp_off(naux_sh), aux_npp(naux_sh), pair_A(npairs),
        pair_B(npairs);
    std::vector<double> pp_geom, E;
    std::vector<long long> pp_E_off;
    auto addPrims = [&](const Pair& pr) {
        for (const PrimPair& pp : pr.prims) {
            pp_ia.push_back(pp.ia);
            pp_ib.push_back(pp.ib);
            pp_geom.insert(pp_geom.end(), { pp.p, pp.Px, pp.Py, pp.Pz });
            pp_E_off.push_back((long long)E.size());
            E.insert(E.end(), pp.Ex.begin(), pp.Ex.end());
            E.insert(E.end(), pp.Ey.begin(), pp.Ey.end());
            E.insert(E.end(), pp.Ez.begin(), pp.Ez.end());
        }
    };
    for (int k = 0; k < npairs; ++k) {
        pair_A[k] = gs.oidx[k].first;
        pair_B[k] = gs.oidx[k].second;
        const Pair pr = makePairRaised(gs.osh[pair_A[k]], gs.osh[pair_B[k]]);
        pair_pp_off[k] = (int)pp_ia.size();
        pair_npp[k] = (int)pr.prims.size();
        addPrims(pr);
    }
    for (int cs = 0; cs < naux_sh; ++cs) {
        aux_pp_off[cs] = (int)pp_ia.size();
        aux_npp[cs] = (int)gs.apairs[cs].prims.size();
        addPrims(gs.apairs[cs]);
    }
    const double tables_ms = msSince(t0);
    // tasks and weight blocks (per pair in parallel, concatenated in pair order)
    std::vector<std::vector<int>> taux(npairs);
    std::vector<std::vector<double>> tw(npairs);
#pragma omp parallel num_threads(threads)
    {
        std::vector<double> blk, tmp;
#pragma omp for schedule(dynamic)
        for (int k = 0; k < npairs; ++k)
            for (int cs = 0; cs < naux_sh; ++cs) {
                const double sch = haveSchwarz ? m_osch[k] * m_asch[cs] : -1.0;
                if (!weightBlock(gs, m_aux, k, cs, n, G, c, Pc, sch, thr, blk, tmp)) continue;
                taux[k].push_back(cs);
                tw[k].insert(tw[k].end(), blk.begin(), blk.end());
            }
    }
    std::vector<long long> task_start(npairs + 1, 0), task_woff;
    std::vector<int> task_aux;
    std::vector<long long> pair_woff(npairs + 1, 0);
    for (int k = 0; k < npairs; ++k) {
        const int A = pair_A[k], B = pair_B[k];
        const size_t bsz = gs.osh[A].lmn.size() * gs.osh[B].lmn.size();
        size_t off = 0;
        for (int cs : taux[k]) {
            task_aux.push_back(cs);
            task_woff.push_back(pair_woff[k] + (long long)off);
            off += bsz * m_aux[cs].lmn.size();
        }
        pair_woff[k + 1] = pair_woff[k] + (long long)tw[k].size();
        task_start[k + 1] = (long long)task_aux.size();
    }
    std::vector<double> W((size_t)pair_woff[npairs]);
#pragma omp parallel for schedule(dynamic) num_threads(threads)
    for (int k = 0; k < npairs; ++k) {
        std::copy(tw[k].begin(), tw[k].end(), W.begin() + pair_woff[k]);
        std::vector<double>().swap(tw[k]);
    }
    const double prep_ms = msSince(t0);

    qmint::QMGpuRIGradInput in;
    in.natoms = natoms;
    in.nshell = nsh + naux_sh;
    in.aux_base = nsh;
    in.sh_L = sh_L.data();
    in.sh_atom = sh_atom.data();
    in.sh_ncomp = sh_ncomp.data();
    in.sh_lmn_off = sh_lmn_off.data();
    in.lmn = lmn.data();
    in.nlmn = (int)lmn.size();
    in.sh_nprim = sh_nprim.data();
    in.sh_coef_off = sh_coef_off.data();
    in.coef = coef.data();
    in.ncoef = (int)coef.size();
    in.sh_exp_off = sh_exp_off.data();
    in.exps = exps.data();
    in.nexp = (int)exps.size();
    in.npairs = npairs;
    in.pair_A = pair_A.data();
    in.pair_B = pair_B.data();
    in.pair_pp_off = pair_pp_off.data();
    in.pair_npp = pair_npp.data();
    in.aux_pp_off = aux_pp_off.data();
    in.aux_npp = aux_npp.data();
    in.npp = (int)pp_ia.size();
    in.pp_ia = pp_ia.data();
    in.pp_ib = pp_ib.data();
    in.pp_geom = pp_geom.data();
    in.pp_E_off = pp_E_off.data();
    in.nE = (long long)E.size();
    in.E = E.data();
    in.task_start = task_start.data();
    in.ntask = (long long)task_aux.size();
    in.task_aux = task_aux.data();
    in.task_woff = task_woff.data();
    in.nW = (long long)W.size();
    in.W = W.data();
    Matrix g = Matrix::Zero(natoms, 3);  // row-major natoms x 3, as the device writes it
    qmint::QMGpuRIGradOutput out;
    if (!gpu_plugin::qmRiGrad(backend, in, g.data(), out, device, why)) return false;
    grad = g;
    info = fmt::format("device: host prep {:.1f} ms (tables {:.1f} ms; {} tasks, {:.1f} MB weights), upload {:.1f} ms, kernel {:.1f} ms",
                       prep_ms, tables_ms,
                       (long long)task_aux.size(), W.size() * 8.0 / 1.0e6, out.ms_upload, out.ms_kernel);
    return true;
}

Matrix RIJK::metricGradient(const Eigen::MatrixXd& M2, int natoms) const
{
    const int threads = std::max(1, m_opt.threads);
    const OutMap ao = auxOutMap(m_aux, m_opt.spherical_aux);
    const int ns = (int)m_aux.size();
    std::vector<Eigen::MatrixXd> aT(ns);
    for (int s = 0; s < ns; ++s)
        if (ao.T[s].size()) aT[s] = ao.T[s].transpose();
    std::vector<Shell> units;
    units.reserve(m_aux.size());
    for (const Shell& s : m_aux) units.push_back(unitShell(s));
    std::vector<Pair> apairs, apairsR;
    apairs.reserve(ns);
    apairsR.reserve(ns);
    for (int s = 0; s < ns; ++s) {
        apairs.push_back(makePair(m_aux[s], units[s]));
        apairs.back().omega = m_opt.omega;  // erf-attenuated metric (0 = Coulomb)
        apairsR.push_back(makePairRaised(m_aux[s], units[s]));
    }
    const int nchunk = std::max(1, std::min(256, ns));  // Oct 2026 (WP8): thread-count independent sum
    std::vector<Matrix> gt(nchunk, Matrix::Zero(natoms, 3));
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (int ch = 0; ch < nchunk; ++ch) {
        Matrix& g = gt[ch];
        std::vector<double> blk, tmp;
        for (int cs = ch; cs < ns; cs += nchunk) {
            const int ac = m_aux[cs].atom;
            for (int ds = cs + 1; ds < ns; ++ds) {
                const int ad = m_aux[ds].atom;
                if (ac == ad) continue;  // same centre: no gradient
                const int wc = ao.width[cs], wd = ao.width[ds];
                blk.resize((size_t)wc * wd);
                for (int i = 0; i < wc; ++i)
                    for (int j = 0; j < wd; ++j) blk[(size_t)i * wd + j] = M2(ao.first[cs] + i, ao.first[ds] + j);
                int d[3] = { wc, 1, wd };
                if (aT[cs].size()) transformAxis3(blk, tmp, d, 0, aT[cs]);
                if (aT[ds].size()) transformAxis3(blk, tmp, d, 2, aT[ds]);
                double gA[3], gB[3];
                derivBlock(apairsR[cs], apairs[ds], blk.data(), false, gA, gB);
                // (C,D) and (D,C) blocks equal (symmetric M2); d/dD = -d/dC
                for (int x = 0; x < 3; ++x) {
                    g(ac, x) += 2.0 * gA[x];
                    g(ad, x) -= 2.0 * gA[x];
                }
            }
        }
    }
    Matrix grad = Matrix::Zero(natoms, 3);
    for (int t = 0; t < nchunk; ++t) grad += gt[t];
    return grad;
}

}  // namespace qmri

// =================================================================================
// 5. QMEngine glue (Claude Generated, Oct 2026, WP10)
// =================================================================================

namespace {
std::string optString(const json& config, const char* key, const std::string& fallback)
{
    if (!config.contains(key)) return fallback;
    const json& v = config[key];
    if (v.is_string()) return v.get<std::string>();
    if (v.is_boolean()) return v.get<bool>() ? "on" : "off";
    return fallback;
}
std::string lowerStr(std::string s)
{
    for (char& c : s) c = (char)std::tolower((unsigned char)c);
    return s;
}
double msGlue(std::chrono::steady_clock::time_point t0)
{
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
}
}  // namespace

void QMEngine::readRIConfig(const json& config)
{
    m_ri_mode = lowerStr(optString(config, "ri", m_ri_mode));
    if (m_ri_mode == "on" || m_ri_mode == "true") m_ri_mode = "jk";
    if (m_ri_mode == "false" || m_ri_mode == "none") m_ri_mode = "off";
    if (m_ri_mode != "off" && m_ri_mode != "j" && m_ri_mode != "jk") {
        CurcumaLogger::warn(fmt::format("QM: unknown -qm.ri '{}' (use off|j|jk); using off", m_ri_mode));
        m_ri_mode = "off";
    }
    m_ri_aux = optString(config, "ri_aux", m_ri_aux);
    m_ri_metric = lowerStr(optString(config, "ri_metric", m_ri_metric));
    m_gpu_ri = lowerStr(optString(config, "gpu_ri", m_gpu_ri));
    m_gpu_ri_grad = lowerStr(optString(config, "gpu_ri_grad", m_gpu_ri_grad));
    m_gpu_ri_fit = lowerStr(optString(config, "gpu_ri_fit", m_gpu_ri_fit));
    if (config.contains("ri_metric_cutoff") && config["ri_metric_cutoff"].is_number())
        m_ri_metric_cutoff = config["ri_metric_cutoff"].get<double>();
    if (config.contains("ri_max_memory_mb") && config["ri_max_memory_mb"].is_number())
        m_ri_max_memory_mb = config["ri_max_memory_mb"].get<double>();
    // Resource-saving RI-JK (Claude Generated, Oct 2026)
    m_ri_storage = lowerStr(optString(config, "ri_storage", m_ri_storage));
    m_ri_kernel = lowerStr(optString(config, "ri_kernel", m_ri_kernel));  // Claude Generated (Nov 2026)
    m_ri_schedule = lowerStr(optString(config, "ri_schedule", m_ri_schedule));  // Claude Generated (Nov 8 2026)
    m_ri_fit_solve = lowerStr(optString(config, "ri_fit_solve", m_ri_fit_solve));  // Claude Generated (Nov 2026)
    m_ri_3c_kernel = lowerStr(optString(config, "ri_3c_kernel", m_ri_3c_kernel));  // Claude Generated (Nov 22 2026)
    m_ri_colcompact = lowerStr(optString(config, "ri_colcompact", m_ri_colcompact));  // Claude Generated (Nov 19 2026)
    if (m_ri_colcompact == "on" || m_ri_colcompact == "yes" || m_ri_colcompact == "1") m_ri_colcompact = "true";  // CLI spelling of true/false
    if (m_ri_colcompact == "off" || m_ri_colcompact == "no" || m_ri_colcompact == "0") m_ri_colcompact = "false";
    // Claude Generated (Nov 20 2026): rank-update tiles and row blocks of the blocked kernel (docs/QM_RI_RANKUPDATE_2026-11.md)
    if (config.contains("ri_rank_tile") && config["ri_rank_tile"].is_number()) m_ri_rank_tile = (int)config["ri_rank_tile"].get<double>();
    m_ri_row_blocks = lowerStr(optString(config, "ri_row_blocks", m_ri_row_blocks));
    m_gpu_ri_stream = lowerStr(optString(config, "gpu_ri_stream", m_gpu_ri_stream));
    // Claude Generated (Nov 2026, docs/QM_RI_GPU_2026-11.md): device tensor layout and FP64 emulation; unknown = error
    m_gpu_ri_kernel = lowerStr(optString(config, "gpu_ri_kernel", m_gpu_ri_kernel));
    if (m_gpu_ri_kernel != "packed" && m_gpu_ri_kernel != "compact")
        throw std::invalid_argument(fmt::format("gpu_ri_kernel '{}' is unknown; use packed or compact", m_gpu_ri_kernel));
    m_gpu_ri_emulation = lowerStr(optString(config, "gpu_ri_emulation", m_gpu_ri_emulation));
    if (m_gpu_ri_emulation == "true") m_gpu_ri_emulation = "on";
    if (m_gpu_ri_emulation == "false") m_gpu_ri_emulation = "off";
    if (m_gpu_ri_emulation != "off" && m_gpu_ri_emulation != "on" && m_gpu_ri_emulation != "auto")
        throw std::invalid_argument(fmt::format("gpu_ri_emulation '{}' is unknown; use off, on or auto", m_gpu_ri_emulation));
    m_ri_mixed_precision = lowerStr(optString(config, "ri_mixed_precision", m_ri_mixed_precision));
    if (m_ri_mixed_precision == "on") m_ri_mixed_precision = "true";
    if (m_ri_mixed_precision == "off") m_ri_mixed_precision = "false";
    if (m_ri_mixed_precision != "true" && m_ri_mixed_precision != "false" && m_ri_mixed_precision != "auto") {
        CurcumaLogger::warn(fmt::format("QM: unknown -qm.ri_mixed_precision '{}' (use true|false|auto); using false", m_ri_mixed_precision));
        m_ri_mixed_precision = "false";
    }
    auto num = [&](const char* key, double& v) {
        if (config.contains(key) && config[key].is_number()) v = config[key].get<double>();
    };
    num("ri_batch_mb", m_ri_batch_mb);
    num("gpu_ri_chunk_mb", m_gpu_ri_chunk_mb);
    num("ri_fp32_switch", m_ri_fp32_switch);
    num("ri_fit_radius", m_ri_fit_radius);
    num("ri_sparse_threshold", m_ri_sparse_threshold);  // Claude Generated (Nov 2026)
    num("ri_occ_threshold", m_ri_occ_threshold);        // Claude Generated (Nov 2026, occ-RI-K)
    num("ri_qcomp_threshold", m_ri_qcomp_threshold);    // Claude Generated (Nov 2026, Q-index compression)
    // Local RI-K with a fixed selection (Claude Generated, Nov 21 2026; section 4g)
    if (config.contains("ri_k_local")) {
        const auto& v = config["ri_k_local"];
        if (v.is_boolean()) m_ri_k_local = v.get<bool>();
        else if (v.is_string()) {
            const std::string t = lowerStr(v.get<std::string>());
            m_ri_k_local = t == "true" || t == "on" || t == "yes" || t == "1";
        } else if (v.is_number()) m_ri_k_local = v.get<double>() != 0.0;
    }
    num("ri_k_tau", m_ri_k_tau);
    if (config.contains("ri_k_select_iter") && config["ri_k_select_iter"].is_number()) m_ri_k_select_iter = (int)config["ri_k_select_iter"].get<double>();
    // Lever 1 (Claude Generated, Nov 21 2026): localisation and AO blocks of the selection
    if (config.contains("ri_k_loc") && config["ri_k_loc"].is_string()) m_ri_k_loc = lowerStr(config["ri_k_loc"].get<std::string>());
    if (config.contains("ri_k_blocks") && config["ri_k_blocks"].is_string()) m_ri_k_blocks = lowerStr(config["ri_k_blocks"].get<std::string>());
    // Lever 3 (Claude Generated, Nov 22 2026): dense polish
    if (config.contains("ri_k_polish")) {
        const auto& v = config["ri_k_polish"];
        if (v.is_boolean()) m_ri_k_polish = v.get<bool>();
        else if (v.is_string()) {
            const std::string t = lowerStr(v.get<std::string>());
            m_ri_k_polish = t == "true" || t == "on" || t == "yes" || t == "1";
        } else if (v.is_number()) m_ri_k_polish = v.get<double>() != 0.0;
    }
}

namespace {
/// MemAvailable of /proc/meminfo in MB, or -1 when it cannot be read (non-Linux). Claude Generated (Oct 25 2026).
double hostMemAvailableMB()
{
    std::ifstream in("/proc/meminfo");
    std::string key;
    double kb = 0.0;
    std::string unit;
    while (in >> key >> kb >> unit)
        if (key == "MemAvailable:") return kb / 1024.0;
    return -1.0;
}
}  // namespace

// Claude Generated (Oct 25 2026): -qm.ri_max_memory_mb 0 (default) = what the machine can hold now, read when the RI
// setup runs: MemAvailable minus max(8000 MB, 15 %) as margin for the rest of the process and the system. Replaces the
// fixed 16000 MB that sent C40H82 RI-JK into batched recomputation and stopped RI-MP2 (docs/QM_TIMING_ORCA_PYSCF_2026-10.md).
// The auto value is read ONCE per RI setup (cleared by resetRI) and then kept: MemAvailable shrinks by the 3-index
// tensor as soon as it is allocated, and a later check of the peak (tensor + (ia|P) factors in RI-MP2) against a
// re-read value counted the tensor twice (RI-MP2 C80H162: "needs 160572 MB, limit 100731 MB" although the setup
// limit was 209778 MB). The peak includes the tensor, so it belongs to the value measured before the tensor existed.
double QMEngine::riMemoryLimitMB() const
{
    if (m_ri_max_memory_mb > 0.0) return m_ri_max_memory_mb;
    if (m_ri_auto_limit_mb > 0.0) return m_ri_auto_limit_mb;
    const double avail = hostMemAvailableMB();
    if (avail <= 0.0) return 16000.0;
    m_ri_auto_limit_mb = std::max(1000.0, avail - std::max(8000.0, 0.15 * avail));
    m_ri_auto_avail_mb = avail;
    return m_ri_auto_limit_mb;
}

std::string QMEngine::riMemoryLimitInfo() const
{
    if (m_ri_max_memory_mb > 0.0) return fmt::format("-qm.ri_max_memory_mb {:g}", m_ri_max_memory_mb);
    const double limit = riMemoryLimitMB();   // fixes the value on the first call
    if (m_ri_auto_avail_mb <= 0.0) return "-qm.ri_max_memory_mb auto = 16000 MB (/proc/meminfo not readable)";
    return fmt::format("-qm.ri_max_memory_mb auto = {:.0f} MB (MemAvailable {:.0f} MB at the start of the RI setup minus the margin max(8000 MB, 15 %))",
                       limit, m_ri_auto_avail_mb);
}

void QMEngine::resetRI()
{
    m_ri_auto_limit_mb = -1.0;   // re-read MemAvailable for the next setup
    m_ri_auto_avail_mb = -1.0;
    m_ri.reset();
    m_ri_failed = false;
    m_ri_erf.reset();
    m_gpu_ri_erf_dev.reset();
    m_ri_erf_failed = false;
    m_gpu_ri_dev.reset();
    m_gpu_ri_dev_compact = false;
    m_gpu_ri_checked = false;
    m_ri_occ_factor.resize(0, 0);
    m_ri_occ_density.resize(0, 0);
    m_ri_lk_grad_noted = false;
    m_ri_lk_polish_now = false;  // Nov 22 2026 (-qm.ri_k_polish): a new geometry starts with local builds again
    m_ri_lk_polish_iter = 0;
    m_ri_lk_polish_builds = 0;
    m_ri_mp_stage = 0;
    m_ri_mp_refresh = m_ri_mp_last_exact = false;
    m_ri_mp_dJ.resize(0, 0);
    m_ri_mp_dK.resize(0, 0);
}

// The orbital factor stored by runSCF if P is exactly the density it belongs to (bitwise; a damped or
// extrapolated density is not), else nullptr (the J/K build then factorises P itself). Claude Generated (Oct 2026).
const Eigen::MatrixXd* QMEngine::riOccFactor(const Matrix& P) const
{
    if (m_ri_occ_factor.size() == 0 || m_ri_occ_density.rows() != P.rows() || m_ri_occ_density.cols() != P.cols()) return nullptr;
    if (!(m_ri_occ_density.array() == P.array()).all()) return nullptr;
    return &m_ri_occ_factor;
}

namespace {
// Auxiliary shells of the molecule for an auxiliary basis file (geometry in Angstrom). Claude Generated (Oct 2026).
std::vector<qmri::Shell> riAuxShells(const std::string& file, const std::vector<int>& atoms, const Matrix& geomAngstrom)
{
    const qmri::AuxBasisMap aux = qmri::parseTurbomoleBasis(file, qmbasis::parseMaxZ(atoms));
    Matrix pos = Matrix::Zero((Eigen::Index)atoms.size(), 3);
    for (int i = 0; i < (int)atoms.size(); ++i)
        for (int k = 0; k < 3; ++k) pos(i, k) = CurcumaUnit::Length::angstrom_to_bohr(geomAngstrom(i, k));
    return qmri::auxiliaryShells(aux, atoms, pos);
}

// Number of active auxiliary functions (spherical: 2L+1 for L >= 2).
long riAuxCount(const std::vector<qmri::Shell>& sh, bool spherical)
{
    long N = 0;
    for (const auto& s : sh) N += (spherical && s.L >= 2) ? 2 * s.L + 1 : (long)s.lmn.size();
    return N;
}

// Batched RI-JK exchange on the device (-gpu, batched storage, Cholesky metric): the hook creates the solver on its
// first call; any failure is a counted fallback "qm_ri" and the CPU takes over. Claude Generated (Oct 2026).
void installDeviceExchange(const std::shared_ptr<qmri::RIJK>& ri, const std::string& backend, int device, double max_dev_mb, int threads)
{
    if (!ri || !(ri->batched() || ri->fp32()) || ri->metricCholesky().size() == 0 || ri->mode() != "jk") return;
    auto solver = std::make_shared<std::shared_ptr<qmint::QMGpuRIYSolver>>();
    auto dead = std::make_shared<bool>(false);
    qmri::RIJK* raw = ri.get();
    ri->setDeviceExchange([raw, solver, dead, backend, device, max_dev_mb, threads](const Matrix& Y, int rb, double sign, Eigen::MatrixXd& K) {
        if (*dead) return false;
        if (!*solver) {
            std::string why;
            const Eigen::MatrixXd& L = raw->metricCholesky();
            auto s = gpu_plugin::createQmRIYSolver(backend, L.data(), (int)L.rows(), raw->n(), device, max_dev_mb, threads, why);
            if (!s) {
                *dead = true;
                curcuma::reportGpuFallback("qm_ri", "device batched RI exchange not possible: " + why);
                return false;
            }
            *solver = std::shared_ptr<qmint::QMGpuRIYSolver>(std::move(s));
            if (CurcumaLogger::get_verbosity() >= 2) CurcumaLogger::info("QM: batched RI exchange (L^-1 Y, SYRK) on " + (*solver)->name());
        }
        std::vector<double> Kr((size_t)K.rows() * K.cols(), 0.0);
        if (!(*solver)->exchange(Y.data(), rb, sign, Kr.data())) {
            *dead = true;
            curcuma::reportGpuFallback("qm_ri", "device batched RI exchange failed");
            return false;
        }
        K += Eigen::Map<const Eigen::MatrixXd>(Kr.data(), K.rows(), K.cols());  // symmetric: row/column major alike
        return true;
    });
}
}  // namespace

// Claude Generated (Oct 2026): two-electron part of the RI gradient (qmri::RIJK gradientDensities, threeIndexGradient[Device], metricGradient; derivation
// in section 6 above); mode j adds the exact exchange gradient (same canonical-quartet kernel as the
// exact path, exchange density only). Pc: cartesian density for the exact part.
// On failure `info` holds the reason. The gradient needs the stored FP64 tensor: after a batched or FP32 SCF a
// separate stored setup is made for it (same aux basis and options; error if it does not fit, Oct 2026).
// Long-range exchange of a range-separated hybrid (GQC-Rxn-3c, Claude Generated, Dec 2026): E = -(a_LR/4) Tr(P K_erf[P]) with
// the erf-fitted K, so its gradient is D_erf(P, a_LR) - D_erf(P, 0) (D as in riGradientTwoElectronUHF); `weight` 1 for the
// closed-shell density, 1/2 with P = 2 Ps per spin. Adds to g; no-op without a range-separated functional.
bool QMEngine::riGradientErf(const Matrix& P, double weight, Matrix& g, std::string& info) const
{
    if (!(m_ri_mode == "jk" && isKohnSham() && m_xc.omega > 0.0 && m_xc.exact_exchange_lr != 0.0)) return true;
    if (!ensureRIErf()) {
        info = "RI gradient: erf-fitted long-range exchange setup failed";
        return false;
    }
    Matrix gk, g0;
    std::string ik;
    if (!riGradientForDensity(P, m_xc.exact_exchange_lr, gk, ik, m_ri_erf) || !riGradientForDensity(P, 0.0, g0, ik, m_ri_erf)) {
        info = ik;
        return false;
    }
    g += weight * (gk - g0);
    info += ", erf-fitted long-range exchange";
    return true;
}

bool QMEngine::riGradientTwoElectron(const Matrix& Pc, Matrix& g2, std::string& info) const
{
    // WP8 (Oct 2026): Kohn-Sham weights the exchange part with a_x (0 for LDA/GGA, 0.2 for B3LYP)
    const double kx = isKohnSham() ? m_xc.exact_exchange : 1.0;
    Matrix g;
    if (!riGradientForDensity(m_density, kx, g, info)) return false;
    if (!riGradientErf(m_density, 1.0, g, info)) return false;
    if (m_ri_mode == "j" && kx != 0.0) {
        const auto tk = std::chrono::steady_clock::now();
        if (kx == 1.0)
            g += qmint::gradientTwoElectronExchange(m_gto_basis, Pc, m_atomcount, m_threads, m_eri_screening,
                                                    m_Q.size() != 0 ? &m_Q : nullptr);
        else
            g += kx * qmint::gradientTwoElectronExchange(m_gto_basis, Pc, m_atomcount, m_threads, m_eri_screening,
                                                         m_Q.size() != 0 ? &m_Q : nullptr);
        info += fmt::format(", exact exchange {:.1f} ms", msGlue(tk));
    }
    g2 = g;
    return true;
}

// Claude Generated (Nov 2026, stage 5b): unrestricted RI gradient. The RI energy is quadratic in each density, so
//   E = 1/2 Tr(Pt J[Pt]) - (kx/2) sum_s Tr(Ps K[Ps]),
// and D(P, kx) = riGradientForDensity(P, kx) is the gradient of 1/2 Tr(P J[P]) - (kx/4) Tr(P K[P]); since
// D(2 Ps, kx) - D(2 Ps, 0) = grad(-kx Tr(Ps K[Ps])),
//   grad E = D(Pt, 0) + 1/2 sum_s [ D(2 Ps, kx) - D(2 Ps, 0) ],
// five RI gradient passes on positive semidefinite densities. RI-J (mode j): Coulomb fitted (D(Pt, 0)), exchange exact
// (gradientTwoElectronUHF with the Coulomb part removed). Pac, Pbc: cartesian spin densities.
bool QMEngine::riGradientTwoElectronUHF(const Matrix& Pac, const Matrix& Pbc, Matrix& g2, std::string& info) const
{
    const double kx = isKohnSham() ? m_xc.exact_exchange : 1.0;
    const Matrix Pt = m_density_a + m_density_b;
    Matrix g;
    std::string i0;
    if (!riGradientForDensity(Pt, 0.0, g, i0)) {
        info = i0;
        return false;
    }
    info = "J: " + i0;
    for (const Matrix* Ps : { &m_density_a, &m_density_b })
        if (!riGradientErf(Matrix(2.0 * (*Ps)), 0.5, g, info)) return false;
    if (kx == 0.0) {
        g2 = g;
        return true;
    }
    if (m_ri_mode == "j") {
        // exact exchange part only: UHF weight minus its Coulomb part
        const Matrix* Qs = m_Q.size() != 0 ? &m_Q : nullptr;
        const Matrix gx = qmint::gradientTwoElectronUHF(m_gto_basis, Pac, Pbc, kx, m_atomcount, m_threads, m_eri_screening, Qs)
            - qmint::gradientTwoElectronUHF(m_gto_basis, Pac, Pbc, 0.0, m_atomcount, m_threads, m_eri_screening, Qs);
        g2 = g + gx;
        info += ", exact exchange per spin";
        return true;
    }
    for (const Matrix* Ps : { &m_density_a, &m_density_b }) {
        Matrix gk, g0;
        std::string ik;
        const Matrix P2 = 2.0 * (*Ps);
        if (!riGradientForDensity(P2, kx, gk, ik) || !riGradientForDensity(P2, 0.0, g0, ik)) {
            info = ik;
            return false;
        }
        g += 0.5 * (gk - g0);
    }
    info += ", exchange per spin (4 more RI passes)";
    g2 = g;
    return true;
}

// The RI part of the gradient of 1/2 J[P].P - (kx/4) K[P].P for the active-basis density P (mode j: Coulomb only, the
// caller adds the exact exchange). On failure `info` holds the reason. The gradient needs the stored FP64 tensor: after
// a batched or FP32 SCF a separate stored setup is made for it (same aux basis and options; error if it does not fit,
// Oct 2026). Body of the former riGradientTwoElectron (Oct 2026), split out unchanged in Nov 2026 (stage 5b).
bool QMEngine::riGradientForDensity(const Matrix& P, double kx, Matrix& g2, std::string& info, const std::shared_ptr<qmri::RIJK>& fit) const
{
    if (!fit && !ensureRI()) {
        info = "RI gradient: density fitting setup failed (-qm.ri " + m_ri_mode + ")";
        return false;
    }
    if (m_ri_fit_radius > 0.0 && m_ri_mode == "jk") {
        info = "RI gradient not implemented for the local fit (-qm.ri_fit_radius > 0): the SCF energy is not the global-fit RI energy";
        return false;
    }
    if (m_ri_sparse_threshold > 0.0 && m_ri_mode == "jk") {  // Claude Generated (Nov 2026)
        info = "RI gradient not implemented for the sparse RI tensor (-qm.ri_sparse_threshold > 0): the SCF energy is that of the "
               "truncated tensor, not the dense RI energy; run the gradient with -qm.ri_sparse_threshold 0";
        return false;
    }
    // -qm.ri_k_local (Claude Generated, Nov 21 2026, policy revised Nov 22 2026; docs/QM_RI_LOCALK_2026-11.md sections 5
    // and 11). There is no gradient of the truncated functional. Two cases:
    //   -qm.ri_k_polish true  the SCF was accepted on dense builds (m_ri_lk_polish_now): density, Fock matrix and orbital
    //                         energies are those of the dense RI-JK, what follows is its ordinary gradient. Any tau.
    //   without the polish    what follows is the gradient of the DENSE RI energy functional, evaluated with the density
    //                         and the orbital energies of the SCF with the truncated exchange K~: not the derivative of
    //                         the reported energy, and first order in the truncation. Measured against the dense RI-JK
    //                         gradient (all components, 5 systems of 48-117 atoms): <= 1.0e-7 Eh/Angstrom at tau 1e-6,
    //                         up to 7.3e-6 at tau 1e-5 (limit of the project: 1e-6); the finite-difference gate of the
    //                         reported energy fails at 1e-5 as well (steps of the per-geometry selection). So: refused
    //                         above 1e-6, returned with a warning (once per RI setup) at or below it.
    // Not applied when the selection was found not worth it and every build was dense (the energy is the dense RI energy).
    // CURCUMA_QM_RI_LOCALK_GRAD_FORCE=1 lifts the refusal: only for measuring that error (doc section 11.2).
    const char* lk_gf = std::getenv("CURCUMA_QM_RI_LOCALK_GRAD_FORCE");
    if (!fit && m_ri_k_local && m_ri_mode == "jk" && m_ri->localKActive() && !m_ri_lk_polish_now) {
        if (m_ri_k_tau > 1.0e-6 && !(lk_gf && lk_gf[0] == '1')) {
            info = fmt::format("RI gradient refused with -qm.ri_k_local true and -qm.ri_k_tau {:g} > 1e-6 without -qm.ri_k_polish true: the "
                               "gradient would be that of the dense RI energy at the density of the truncated exchange, measured up to "
                               "7.3e-6 Eh/Angstrom from the dense RI-JK gradient at tau 1e-5, and the reported energy surface has steps "
                               "(docs/QM_RI_LOCALK_2026-11.md section 11); add -qm.ri_k_polish true, or use -qm.ri_k_tau <= 1e-6 or "
                               "-qm.ri_k_local false",
                               m_ri_k_tau);
            return false;
        }
        if (!m_ri_lk_grad_noted) {
            m_ri_lk_grad_noted = true;
            CurcumaLogger::warn(fmt::format("QM: RI gradient with -qm.ri_k_local true (tau {:.1e}) and no -qm.ri_k_polish: this is the gradient of "
                                            "the dense RI energy at the density of the truncated exchange, not the exact derivative of the "
                                            "reported energy, and the selection is made anew at every geometry; -qm.ri_k_polish true removes "
                                            "both (docs/QM_RI_LOCALK_2026-11.md sections 5 and 11)", m_ri_k_tau));
        }
    }
    if (m_ri_occ_threshold > 0.0 && m_ri_mode == "jk") {  // Claude Generated (Nov 2026)
        info = "RI gradient not implemented for occ-RI-K (-qm.ri_occ_threshold > 0): the SCF energy is that of the truncated "
               "exchange, not the dense RI energy; run the gradient with -qm.ri_occ_threshold 0";
        return false;
    }
    if (m_ri_qcomp_threshold > 0.0 && m_ri_mode == "jk") {  // Claude Generated (Nov 2026)
        info = "RI gradient not implemented for the Q-index compressed tensor (-qm.ri_qcomp_threshold > 0): the SCF energy is "
               "that of the projected tensor, not the dense RI energy; run the gradient with -qm.ri_qcomp_threshold 0";
        return false;
    }
    std::shared_ptr<qmri::RIJK> ri = fit ? fit : m_ri;
    std::string rebuilt;
    if (fit && !fit->storedFP64()) {
        info = "RI gradient of the erf-fitted exchange needs the stored FP64 tensor";
        return false;
    }
    if (!fit && !m_ri->storedFP64()) {
        const auto tr = std::chrono::steady_clock::now();
        std::string why;
        try {
            qmri::RIOptions opt;
            opt.mode = m_ri_mode;
            opt.metric = m_ri_metric;
            opt.metric_cutoff = m_ri_metric_cutoff;
            opt.screening = m_eri_screening;
            opt.max_memory_mb = riMemoryLimitMB();
            opt.spherical_aux = !m_cartesian_d;
            opt.threads = m_threads;
            opt.storage = "stored";
            opt.kernel3c = m_ri_3c_kernel;  // Nov 22 2026
            auto r = std::make_shared<qmri::RIJK>();
            if (r->setup(m_gto_basis, m_Q.size() != 0 ? &m_Q : nullptr, riAuxShells(m_ri_file, m_atoms, m_geometry), opt, why)) ri = r;
        } catch (const std::exception& e) {
            why = e.what();
        }
        if (ri == m_ri) {
            info = "RI gradient not possible: the SCF ran with ri_storage " + m_ri->storageUsed() +
                   " and the gradient needs the stored FP64 tensor: " + why;
            return false;
        }
        rebuilt = fmt::format(", stored FP64 tensor rebuilt for the gradient in {:.1f} ms", msGlue(tr));
    }
    const auto t0 = std::chrono::steady_clock::now();
    std::string why;
    Eigen::VectorXd c;
    Matrix G;
    Eigen::MatrixXd M2;
    const Matrix* Q = m_Q.size() != 0 ? &m_Q : nullptr;
    if (!ri->gradientDensities(P, kx, c, G, M2, why)) {
        info = "RI gradient not possible: " + why;
        return false;
    }
    const auto t1 = std::chrono::steady_clock::now();
    // 3-index part: device (-qm.gpu_ri_grad) or CPU; any device failure is a counted fallback.
    Matrix g3;
    std::string dev_info;
    bool on_device = false;
    const std::string be = fit ? std::string() : gpuGradBackend(m_gpu_ri_grad, "gpu_ri_grad", "qm_ri_grad", m_gpu_ri_grad_failed);
    if (!be.empty()) {
        std::string dwhy;
        on_device = ri->threeIndexGradientDevice(m_gto_basis, Q, c, P, G, m_atomcount, be, m_gpu_device, g3, dev_info, dwhy);
        if (!on_device) {
            m_gpu_ri_grad_failed = true;
            curcuma::reportGpuFallback("qm_ri_grad", "device RI gradient not possible: " + dwhy);
        }
    }
    if (!on_device) g3 = ri->threeIndexGradient(m_gto_basis, Q, c, P, G, m_atomcount);
    const double t_3c = msGlue(t1);
    if (on_device) {
        if (const char* chk = std::getenv("CURCUMA_QM_GPU_RI_GRAD_CHECK"); chk && chk[0] == '1') {
            const auto c0 = std::chrono::steady_clock::now();
            const Matrix gc = ri->threeIndexGradient(m_gto_basis, Q, c, P, G, m_atomcount);
            CurcumaLogger::result(fmt::format("QM GPU RI grad check: natoms={} max|dev-cpu|={:.3e} max|cpu|={:.3e} dev_ms={:.1f} cpu_ms={:.1f}",
                                              m_atomcount, (g3 - gc).cwiseAbs().maxCoeff(), gc.cwiseAbs().maxCoeff(), t_3c, msGlue(c0)));
        }
    }
    Matrix().swap(G);
    const auto t2 = std::chrono::steady_clock::now();
    Matrix g = g3 - ri->metricGradient(M2, m_atomcount);
    const double t_2c = msGlue(t2), t_dens = std::chrono::duration<double, std::milli>(t1 - t0).count();
    const double t_ri = msGlue(t0);
    g2 = g;
    info = fmt::format("RI-{}: densities {:.1f} ms, 3-index {:.1f} ms {}, metric {:.1f} ms (total {:.1f} ms){}",
                       m_ri_mode == "j" ? "J" : "JK", t_dens, t_3c, on_device ? "(" + dev_info + ")" : std::string("(CPU)"), t_2c, t_ri,
                       rebuilt);
    return true;
}

// -qm.ri_k_local (Claude Generated, Nov 21 2026; section 4g): what the option cannot be combined with. Open shell is
// refused in runSCFUHF. A pure functional builds no exchange: the option is ignored with a warning.
bool QMEngine::riLocalKValidate() const
{
    if (!m_ri_k_local) {
        if (m_ri_k_tau != 1.0e-6 || m_ri_k_select_iter != 2 || m_ri_k_loc != "boys" || m_ri_k_blocks != "group" || m_ri_k_polish)
            CurcumaLogger::warn("QM: -qm.ri_k_tau / -qm.ri_k_select_iter / -qm.ri_k_loc / -qm.ri_k_blocks / -qm.ri_k_polish have no effect without -qm.ri_k_local true");
        return true;
    }
    if (m_ri_k_loc != "pm" && m_ri_k_loc != "pm_mulliken" && m_ri_k_loc != "boys" && m_ri_k_loc != "cholesky") {
        CurcumaLogger::error("QM: unknown -qm.ri_k_loc '" + m_ri_k_loc + "' (use pm | pm_mulliken | boys | cholesky)");
        return false;
    }
    if (m_ri_k_blocks != "group" && m_ri_k_blocks != "atom") {
        CurcumaLogger::error("QM: unknown -qm.ri_k_blocks '" + m_ri_k_blocks + "' (use group | atom)");
        return false;
    }
    if (!riActive() || m_ri_mode != "jk") {
        CurcumaLogger::error("QM: -qm.ri_k_local true needs -qm.ri jk (it is an approximation of the fitted exchange)");
        return false;
    }
    if (m_ri_k_tau < 0.0 || std::isnan(m_ri_k_tau) || m_ri_k_select_iter < 1) {
        CurcumaLogger::error(fmt::format("QM: -qm.ri_k_local: invalid -qm.ri_k_tau {:g} (must be >= 0) or -qm.ri_k_select_iter {} (must be >= 1)",
                                         m_ri_k_tau, m_ri_k_select_iter));
        return false;
    }
    if (!m_closed_shell_only.empty()) {
        CurcumaLogger::error("QM: -qm.ri_k_local true is implemented for closed-shell hf and hybrid Kohn-Sham energies only, not for " +
                             m_closed_shell_only + " (its correlation part and gradient assume the orbitals of the dense exchange); run with "
                             "-qm.ri_k_local false");
        return false;
    }
    if (isKohnSham() && m_xc.exact_exchange == 0.0)
        CurcumaLogger::warn("QM: -qm.ri_k_local true has no effect: this functional has no exact exchange");
    return true;
}

void QMEngine::riLocalKBeginIteration(int iteration) const
{
    if (m_ri_k_local && m_ri && m_ri->localK()) {
        // -qm.ri_k_polish (Nov 22 2026): after the switch every build of this geometry is the dense kernel
        m_ri->setLocalKAllow(!m_ri_lk_polish_now && (iteration >= m_ri_k_select_iter || m_ri->localKSelected()));
        if (m_ri_lk_polish_now) ++m_ri_lk_polish_builds;
    }
}

// -qm.ri_k_polish (Claude Generated, Nov 22 2026; docs/QM_RI_LOCALK_2026-11.md section 11). The SCF with the truncated
// exchange K~ converges to a density that is stationary for the K~ map, not for the dense RI-JK functional, and its
// energy surface has steps (each geometry selects its own blocks). The polish removes both at the cost of a few dense
// builds: the loop never accepts convergence on a local build (as the mixed-precision RI never accepts an FP32 build,
// riLowPrecision); when the test is met on one, the builds become dense and the loop goes on. The orbital gradient of a
// dense build is the stationarity of the DENSE functional at that density, so the accepted density meets the same test
// as a dense RI-JK run and the final energy, Fock matrix and orbital energies come from dense builds only.
bool QMEngine::riLocalKApprox() const
{
    return m_ri_k_local && m_ri_k_polish && !m_ri_lk_polish_now && m_ri && m_ri_mode == "jk" && m_ri->localKLastLocal();
}

bool QMEngine::riLocalKStartPolish(int iteration) const
{
    if (!riLocalKApprox()) return false;
    m_ri_lk_polish_now = true;
    m_ri_lk_polish_iter = iteration;
    m_ri_lk_polish_builds = 0;
    m_ri->setLocalKAllow(false);
    if (CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::info(fmt::format("QM: -qm.ri_k_polish: the SCF with the local RI-K builds met its test at iteration {}; dense RI-JK "
                                        "builds from now on", iteration));
    return true;
}

std::string QMEngine::riLocalKTrace() const
{
    if (!m_ri_k_local || !m_ri || m_ri_mode != "jk" || !m_ri->localK()) return std::string();
    return fmt::format(" local_k: selected={} local_builds={} polish_after_iteration={}", m_ri->localKSelected() ? 1 : 0, m_ri->localKBuilds(),
                       m_ri_lk_polish_iter);
}

void QMEngine::riLocalKAccepted() const
{
    if (m_ri_k_local && m_ri_k_polish && m_ri && m_ri_mode == "jk" && m_ri->localK() && !m_ri_lk_polish_now) {
        // accepted on a dense build without a switch (selection not worth it, refused local builds, or an SCF that
        // converged before the selection): the final build and every later one of this geometry are dense as well
        m_ri_lk_polish_now = true;
        m_ri->setLocalKAllow(false);
    }
}

// One line per SCF at verbosity 2: number and time of the RI J/K builds (diagnostic).
void QMEngine::riReport() const
{
    if (m_ri && CurcumaLogger::get_verbosity() >= 2 && m_ri_builds > 0) {
        std::string dev = "CPU";
        if (m_gpu_ri_dev) {
            dev = "contractions on " + m_gpu_ri_dev->name();
            if (auto* lm = dynamic_cast<qmint::QMGpuRILowMem*>(m_gpu_ri_dev.get())) dev += " (" + lm->stats() + ")";
        } else if (m_ri->sparse() && !(m_ri_sparse_threshold > 0.0)) {
            dev = fmt::format("CPU, occ-RI-K on the tile tensor (all tiles kept, threshold {:.1e})", m_ri_occ_threshold);  // Nov 2026
        } else if (m_ri->sparse()) {
            // -qm.ri_sparse_threshold (Nov 2026): the stored fraction of the dense packed tensor
            dev = fmt::format("CPU, sparse tensor (threshold {:.1e}, {:.2f} % of the dense tensor stored){}", m_ri_sparse_threshold,
                              100.0 * m_ri->sparseFraction(),
                              m_ri_occ_threshold > 0.0 ? fmt::format(", occ-RI-K threshold {:.1e}", m_ri_occ_threshold) : std::string());
        } else if (m_ri_kernel == "blocked" && m_ri_mode == "jk" && m_ri->storedFP64()) {
            dev = "CPU, kernel blocked, schedule " + m_ri_schedule;  // -qm.ri_kernel/-qm.ri_schedule (Nov 2026); classic keeps the old text
            if (m_ri->colCompact())  // -qm.ri_colcompact (Nov 19 2026)
                dev += fmt::format(", column-compact tensor ({:.1f} % of the packed columns)", 100.0 * m_ri->colCompactFraction());
        }
        CurcumaLogger::info(fmt::format("QM: RI-{} J/K builds: {} in {:.1f} ms ({:.2f} ms each; density factorisation {:.1f} ms; {}; storage {})",
                                        m_ri_mode == "j" ? "J" : "JK", m_ri_builds, m_ri_build_ms, m_ri_build_ms / m_ri_builds,
                                        m_ri_factor_ms + m_ri->takeFactorMs(), dev, m_ri->storageUsed()));
        if (m_ri_mp_exact_builds > 0)
            CurcumaLogger::info(fmt::format("QM: RI mixed precision: {} iterations on the FP32 tensor, {} exact FP64 builds (corrections)", m_ri_fp32_builds,
                                            m_ri_mp_exact_builds));
        const std::string bs = m_ri->takeBuildStats();
        if (!bs.empty()) CurcumaLogger::info("QM: RI " + bs);
        const std::string ls = m_ri->takeLocalKStats();  // -qm.ri_k_local (Nov 21 2026)
        if (!ls.empty()) CurcumaLogger::info("QM: RI " + ls);
        if (m_ri_k_local && m_ri_k_polish && m_ri_lk_polish_iter > 0)  // Nov 22 2026
            CurcumaLogger::info(fmt::format("QM: RI local RI-K polish: local builds up to iteration {}, {} dense iteration(s) after it (and the final "
                                            "build); energy, density and gradient are those of the dense RI-JK", m_ri_lk_polish_iter, m_ri_lk_polish_builds));
        m_ri_lk_polish_builds = 0;
    }
    m_ri_build_ms = 0.0;
    m_ri_factor_ms = 0.0;
    m_ri_builds = 0;
}

// QM_PERIODIC P2 (Nov 2026): with a cell the periodic path does its own fit (periodicBuildJK); no molecular RI setup
bool QMEngine::riActive() const { return !m_pbc && (m_ri_mode == "j" || m_ri_mode == "jk"); }

// Mixed precision (Claude Generated, Oct 2026). Stage 1: FP32 tensor, FP32 GEMM/SYRK (fast, noisy: ||dP|| stalls near
// 1e-5 for benzene). Stage 2: the same FP32 tensor with FP64 arithmetic (a smooth map) plus the correction
// dJ = J_exact(P_ref) - J_32(P_ref), dK likewise, from one exact batched FP64 build at P_ref. The correction depends on
// P only through the rounding of B (relative 6e-8), so F_32(P) + dF(P_ref) differs from F_exact(P) by ~6e-8 |F(P - P_ref)|.
// Convergence is accepted only on an exact build: when stage 2 reaches ||dP|| < scf_threshold the next build is exact
// (refreshing the correction), and the final build of finishConvergedSCF is exact as well. runSCF never accepts an
// iteration whose Fock matrix did not come from an exact FP64 build.
bool QMEngine::riLowPrecision() const { return m_ri && m_ri_mp_stage > 0 && !m_ri_mp_last_exact; }

void QMEngine::riRequestExactBuild() const
{
    if (m_ri_mp_stage > 0) m_ri_mp_refresh = true;
}

bool QMEngine::riEndLowPrecision(double delta_P) const
{
    if (!m_ri || m_ri_mp_stage == 0) return false;
    ++m_ri_fp32_builds;
    if (m_ri_fp32_best <= 0.0 || delta_P < 0.5 * m_ri_fp32_best) {
        m_ri_fp32_best = delta_P;
        m_ri_fp32_stall = 0;
    } else
        ++m_ri_fp32_stall;
    const bool stalled = m_ri_fp32_stall >= 3;
    if (m_ri_mp_stage == 1) {
        if (!(delta_P < m_ri_fp32_switch || delta_P < m_scf_threshold || stalled)) return false;
        m_ri_mp_stage = 2;
        m_ri_mp_refresh = true;
        m_ri->setFP32Arithmetic(false);
        if (auto* lm = dynamic_cast<qmint::QMGpuRILowMem*>(m_gpu_ri_dev.get())) lm->setFP64Arithmetic(true);
        if (CurcumaLogger::get_verbosity() >= 2)
            CurcumaLogger::info(fmt::format("QM: RI mixed precision: ||dP|| = {:.3e} after {} FP32 iterations{}; FP64 arithmetic on the FP32 tensor "
                                            "plus exact (batched) corrections from now on",
                                            delta_P, m_ri_fp32_builds, stalled ? " (stalled)" : ""));
        m_ri_fp32_best = 0.0;
        m_ri_fp32_stall = 0;
        return true;
    }
    // stage 2: verify a converged corrected map with an exact build (and refresh after a stall)
    if ((delta_P < m_scf_threshold && !m_ri_mp_last_exact) || stalled) {
        m_ri_mp_refresh = true;
        m_ri_fp32_stall = 0;
    }
    return false;
}

bool QMEngine::ensureRI() const
{
    if (m_ri) return true;
    if (m_ri_failed) return false;
    const auto t0 = std::chrono::steady_clock::now();
    std::string why;
    try {
        const std::string file = qmri::resolveAuxBasisFile(m_ri_aux, m_ri_mode);
        const std::vector<qmri::Shell> sh = riAuxShells(file, m_atoms, m_geometry);
        qmri::RIOptions opt;
        opt.mode = m_ri_mode;
        opt.metric = m_ri_metric;
        opt.metric_cutoff = m_ri_metric_cutoff;
        opt.screening = m_eri_screening;
        const double ri_limit = riMemoryLimitMB();  // -qm.ri_max_memory_mb, 0 = auto from MemAvailable (Oct 25 2026)
        opt.max_memory_mb = ri_limit;
        if (CurcumaLogger::get_verbosity() >= 2) CurcumaLogger::info("QM: RI host memory limit " + riMemoryLimitInfo());
        opt.spherical_aux = !m_cartesian_d;
        opt.threads = m_threads;
        opt.storage = m_ri_storage;
        opt.kernel = m_ri_kernel;
        opt.schedule = m_ri_schedule;
        opt.fit_solve = m_ri_fit_solve;
        opt.kernel3c = m_ri_3c_kernel;
        opt.colcompact = m_ri_colcompact;  // Claude Generated (Nov 19 2026)
        opt.rank_tile = m_ri_rank_tile;    // Claude Generated (Nov 20 2026)
        opt.row_blocks = m_ri_row_blocks;
        // The device contractions (-qm.gpu_ri) upload the packed tensor: no column-compact storage with -gpu.
        // -qm.ri_k_local (Claude Generated, Nov 21 2026; section 4g) has no device path: CPU RI builds, counted once
        opt.k_local = m_ri_k_local && m_ri_mode == "jk";
        opt.k_tau = m_ri_k_tau;
        opt.k_loc = m_ri_k_loc;        // Claude Generated (Nov 21 2026, lever 1)
        opt.k_blocks = m_ri_k_blocks;
        if (opt.k_local && gpuDeviceRequested() && m_gpu_ri != "off" && m_gpu_ri != "false" && !m_gpu_ri_failed) {
            m_gpu_ri_failed = true;
            curcuma::reportGpuFallback("qm_ri", "-qm.ri_k_local: the local RI-K has no device path, CPU RI builds");
        }
        // -qm.gpu_ri_kernel compact (Claude Generated, Nov 2026): the device takes the column-compact tensor as the CPU
        // builds it, so the setup stores it whenever it applies (as -qm.ri_colcompact true) unless it was switched off
        const bool ri_dev = gpuDeviceRequested() && m_gpu_ri != "off" && m_gpu_ri != "false" && !m_gpu_ri_failed;
        const bool cc_on_dev = ri_dev && m_gpu_ri_kernel == "compact" && m_ri_mode == "jk";
        const bool cc_dev = ri_dev && !cc_on_dev;
        if (cc_dev && m_ri_colcompact != "false") opt.colcompact = "false";
        if (cc_on_dev && m_ri_colcompact == "auto") opt.colcompact = "true";
        opt.batch_mb = m_ri_batch_mb;
        opt.fit_radius = m_ri_fit_radius;
        opt.sparse_threshold = m_ri_mode == "jk" ? m_ri_sparse_threshold : 0.0;  // Claude Generated (Nov 2026)
        if (m_ri_mode != "jk" && m_ri_sparse_threshold > 0.0)
            CurcumaLogger::warn("QM: -qm.ri_sparse_threshold applies to -qm.ri jk only; ignored for -qm.ri " + m_ri_mode);
        if (m_ri_mode == "jk" && m_ri_sparse_threshold > 1.0e-7)  // measured: 1e-5 moved C16H34/def2-TZVP by -10 Eh
            CurcumaLogger::warn(fmt::format("QM: -qm.ri_sparse_threshold {:g} is above 1e-7: the measured energy errors there reach 1e-5 Eh "
                                            "and more (an SCF on a badly truncated tensor can collapse), docs/QM_RI_SPARSE_2026-11.md",
                                            m_ri_sparse_threshold));
        opt.occ_threshold = m_ri_mode == "jk" ? m_ri_occ_threshold : 0.0;  // Claude Generated (Nov 2026, occ-RI-K)
        if (m_ri_mode != "jk" && m_ri_occ_threshold > 0.0)
            CurcumaLogger::warn("QM: -qm.ri_occ_threshold applies to -qm.ri jk only; ignored for -qm.ri " + m_ri_mode);
        opt.qcomp_threshold = m_ri_mode == "jk" ? m_ri_qcomp_threshold : 0.0;  // Claude Generated (Nov 2026, Q-index compression)
        if (m_ri_mode != "jk" && m_ri_qcomp_threshold > 0.0)
            CurcumaLogger::warn("QM: -qm.ri_qcomp_threshold applies to -qm.ri jk only; ignored for -qm.ri " + m_ri_mode);
        if (m_ri_fit_radius > 0.0 && m_ri_mode == "jk" && m_ri_mixed_precision == "true")
            CurcumaLogger::warn("QM: -qm.ri_fit_radius > 0 runs batched FP64 builds; -qm.ri_mixed_precision is ignored");
        // -qm.ri_mixed_precision (Claude Generated, Oct 2026): true = FP32 tensor; auto = FP32 only when the FP64
        // tensor does not fit (host limit, or -qm.gpu_max_memory_mb with -gpu) but the FP32 one does.
        bool fp32 = m_ri_mode == "jk" && m_ri_mixed_precision == "true" && !(m_ri_fit_radius > 0.0);
        if (m_ri_mode == "jk" && m_ri_mixed_precision == "auto" && !(m_ri_fit_radius > 0.0) && !(m_ri_sparse_threshold > 0.0) &&
            !(m_ri_occ_threshold > 0.0) && !(m_ri_qcomp_threshold > 0.0)) {
            const double np = (double)m_nbf * (m_nbf + 1) / 2.0, N = (double)riAuxCount(sh, !m_cartesian_d);
            const double mb64 = N * np * 8.0 / 1.0e6, mb32 = mb64 / 2.0;
            const bool dev_cap = gpuDeviceRequested() && m_gpu_max_memory_mb > 0.0;
            fp32 = (mb64 > ri_limit && mb32 <= ri_limit) ||
                   (dev_cap && mb64 > m_gpu_max_memory_mb && mb32 <= m_gpu_max_memory_mb && mb32 <= ri_limit);
        }
        opt.fp32 = fp32;
        // host limit only: the setup prefers the column-compact FP64 tensor when that fits (Nov 19 2026)
        opt.fp32_auto = fp32 && m_ri_mixed_precision == "auto" && !gpuDeviceRequested();
        // -qm.gpu_ri_fit (Claude Generated, Oct 2026): the B = L^-1 T solve on the device when the RI
        // contractions will run there too. Failure before any write: host solve; after a partial write:
        // setup repeated without the device. Both counted as qm_ri_fit.
        const bool off = [](const std::string& v) { return v == "off" || v == "false"; }(m_gpu_ri_fit);
        const bool ri_off = m_gpu_ri == "off" || m_gpu_ri == "false";
        std::string fit_backend;
        if (m_ri_mode == "jk" && !off && !ri_off && !m_gpu_ri_fit_failed && !m_gpu_ri_failed && gpuDeviceRequested()) {
            fit_backend = m_gpu;
            if (fit_backend == "none" || !gpu_plugin::available(fit_backend)) {
                curcuma::reportGpuFallback("qm_ri_fit", "no GPU plugin for -gpu " + m_gpu);
                fit_backend.clear();
            }
        }
        if (!fit_backend.empty()) {
            const int device = m_gpu_device, host_threads = std::max(1, m_threads);
            // -qm.gpu_ri_emulation / -qm.gpu_ri_kernel compact (Claude Generated, Nov 2026): emulated blocked solve, and the
            // solve may run on the column-compact tensor that the compact device kernel takes
            const int emu = m_gpu_ri_emulation == "on" ? 1 : m_gpu_ri_emulation == "auto" ? 2 : 0;
            opt.device_solve_compact = cc_on_dev;
            opt.device_lower_solve = [fit_backend, device, host_threads, emu](const Eigen::MatrixXd& L, Matrix& T, std::string& w) {
                bool touched = false;
                if (gpu_plugin::qmRiLowerSolve(fit_backend, T.data(), (int)T.rows(), (long)T.cols(), L.data(), device, host_threads,
                                               touched, w, emu))
                    return 1;
                return touched ? -1 : 0;
            };
        }
        auto ri = std::make_shared<qmri::RIJK>();
        bool ok = ri->setup(m_gto_basis, m_Q.size() != 0 ? &m_Q : nullptr, sh, opt, why);
        if (opt.device_lower_solve && (!ok || ri->stats().find("solve host (device failed") != std::string::npos)) {
            m_gpu_ri_fit_failed = true;
            curcuma::reportGpuFallback("qm_ri_fit", ok ? "device metric solve failed, host solve used" : why);
            if (!ok && why.rfind("device metric solve", 0) == 0) {
                opt.device_lower_solve = nullptr;
                ri = std::make_shared<qmri::RIJK>();
                ok = ri->setup(m_gto_basis, m_Q.size() != 0 ? &m_Q : nullptr, sh, opt, why);
            }
        }
        if (ok) {
            m_ri = ri;
            m_ri_file = file;
            // an explicit -qm.ri_colcompact true that cannot be honoured is said once per setup, never silently dropped
            if (m_ri_colcompact == "true" && m_ri_mode == "jk" && !ri->colCompact())
                CurcumaLogger::warn("QM: -qm.ri_colcompact true not used: " +
                                    (cc_dev ? std::string("the device contractions (-gpu) upload the packed tensor") : ri->colCompactNote()));
        }
    } catch (const std::exception& e) {
        why = e.what();
    }
    if (!m_ri) {
        m_ri_failed = true;
        CurcumaLogger::error("QM: density fitting (-qm.ri " + m_ri_mode + ") not possible: " + why + " [limit: " + riMemoryLimitInfo() + "]");
        return false;
    }
    // -qm.ri_k_local (Claude Generated, Nov 21 2026): an opt-in that cannot run is an error, never a silent dense run
    if (m_ri_k_local && m_ri_mode == "jk") {
        if (!m_ri->localK()) {
            CurcumaLogger::error("QM: -qm.ri_k_local true is not possible with this RI setup: " + m_ri->localKNote());
            m_ri.reset();
            m_ri_failed = true;
            return false;
        }
        m_ri->setLocalKOverlap(m_S);
        if (m_ri->localKNeedsDipole()) {  // -qm.ri_k_loc boys (Claude Generated, Nov 21 2026)
            Eigen::MatrixXd D[3];
            std::string dwhy;
            if (!qmint::activeDipoleMatrices(m_gto_basis, m_Q, m_S, D, dwhy)) {
                CurcumaLogger::error("QM: -qm.ri_k_loc boys is not possible: " + dwhy);
                m_ri.reset();
                m_ri_failed = true;
                return false;
            }
            m_ri->setLocalKDipole(D);
        }
    }
    m_ri_mp_stage = m_ri->fp32() ? 1 : 0;
    m_ri_mp_refresh = m_ri_mp_last_exact = false;
    m_ri_mp_exact_builds = 0;
    m_ri_fp32_best = 0.0;
    m_ri_fp32_stall = 0;
    m_ri_fp32_builds = 0;
    if ((m_ri->batched() || m_ri->fp32()) && gpuDeviceRequested() && m_gpu_ri != "off" && m_gpu_ri != "false" && !m_gpu_ri_failed) {
        const std::string backend = m_gpu;
        if (backend == "none" || !gpu_plugin::available(backend))
            curcuma::reportGpuFallback("qm_ri", "no GPU plugin for -gpu " + m_gpu);
        else
            installDeviceExchange(m_ri, backend, m_gpu_device, m_gpu_max_memory_mb, m_threads);
    }
    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::info(fmt::format("QM: RI-{} with {} ({:.1f} ms total)", m_ri_mode == "j" ? "J" : "JK", m_ri_file, msGlue(t0)));
        CurcumaLogger::info("QM: RI " + m_ri->stats());
    }
    if (const char* dump = std::getenv("CURCUMA_QM_RI_DUMP"); dump && dump[0] != '\0') riDump(dump);
    return true;
}

// Long-range exchange fit of a range-separated hybrid (Claude Generated, Dec 2026, GQC-Rxn-3c): the same auxiliary set,
// 3-index integrals (P|mn)_w and metric (P|Q)_w both of erf(w r)/r, as PySCF's DF with omega (df.py range_coulomb sets
// omega on mol and auxmol). Plain stored setup, 3-index kernel as the main fit (-qm.ri_3c_kernel); K only is used.
bool QMEngine::ensureRIErf() const
{
    if (m_ri_erf) return true;
    if (m_ri_erf_failed) return false;
    std::string why;
    try {
        const std::string file = qmri::resolveAuxBasisFile(m_ri_aux, "jk");
        const std::vector<qmri::Shell> sh = riAuxShells(file, m_atoms, m_geometry);
        qmri::RIOptions opt;
        opt.mode = "jk";
        opt.metric = m_ri_metric;
        opt.metric_cutoff = m_ri_metric_cutoff;
        opt.screening = m_eri_screening;
        opt.max_memory_mb = riMemoryLimitMB();
        opt.spherical_aux = !m_cartesian_d;
        opt.threads = m_threads;
        opt.storage = "stored";
        opt.kernel3c = m_ri_3c_kernel;  // the tables kernel handles omega since Dec 31, 2026 (block3c)
        opt.colcompact = "false";
        opt.omega = m_xc.omega;
        auto ri = std::make_shared<qmri::RIJK>();
        if (ri->setup(m_gto_basis, m_Q.size() != 0 ? &m_Q : nullptr, sh, opt, why)) m_ri_erf = ri;
    } catch (const std::exception& e) {
        why = e.what();
    }
    if (!m_ri_erf) {
        m_ri_erf_failed = true;
        CurcumaLogger::error("QM: long-range density fit (erf, -qm.ri jk with " + m_xc.name + ") not possible: " + why);
        return false;
    }
    return true;
}

// CURCUMA_QM_RI_DUMP=<prefix>: writes <prefix>_metric.txt (raw (P|Q)), <prefix>_3c.txt (raw (P|mn), active
// orbital basis, row P = n*n values), <prefix>_ovl.txt (active overlap). Diagnostic for the PySCF comparison.
void QMEngine::riDump(const std::string& prefix) const
{
    auto write = [](const std::string& path, const Matrix& M) {
        std::ofstream f(path);
        f << M.rows() << " " << M.cols() << "\n";
        f.precision(17);
        for (Eigen::Index i = 0; i < M.rows(); ++i) {
            for (Eigen::Index j = 0; j < M.cols(); ++j) f << M(i, j) << (j + 1 < M.cols() ? " " : "");
            f << "\n";
        }
    };
    write(prefix + "_metric.txt", m_ri->rawMetric());
    write(prefix + "_3c.txt", m_ri->rawThreeIndex());
    write(prefix + "_ovl.txt", m_S);
}

// J(P), K(P): exact path (stored tensor / integral-direct / device, qm_scf.cpp buildJKExact) or the RI fit.
// RI-J: Coulomb from the fit, exchange from the exact path (the exact path forms J alongside, so RI-J saves
// no time for HF; it is the Coulomb part a pure functional would need). RI-JK: both from the fit.
void QMEngine::buildJK(const Matrix& P, Matrix& J, Matrix& K) const
{
    if (m_pbc) {  // QM_PERIODIC P2 (Nov 2026): Gamma-point periodic RI-JK (qm_periodic.cpp)
        periodicBuildJK(P, J, K);
        return;
    }
    if (cosxActive()) {  // Nov 2026: seminumerical exchange, J from RI-J or the exact CPU path (qm_cosx.cpp)
        buildJKCosx(P, J, K, true);
        return;
    }
    if (!riActive()) {
        buildJKExact(P, J, K);
        return;
    }
    if (!ensureRI()) {
        // runSCF checks ensureRI() first; never return exact numbers under the RI label
        const double nan = std::numeric_limits<double>::quiet_NaN();
        J = Matrix::Constant(m_nbf, m_nbf, nan);
        K = Matrix::Constant(m_nbf, m_nbf, nan);
        return;
    }
    const auto t0 = std::chrono::steady_clock::now();
    const Eigen::MatrixXd* ErfVocc = nullptr;  // occupied factor shared with the erf fit (jk, range-separated)
    Eigen::MatrixXd Vshared;                   // storage of the shared factor
    if (m_ri_mode == "j") {
        Matrix Jx;
        buildJKExact(P, Jx, K);
        if (!gpuRIBuild(P, J, nullptr)) J = m_ri->coulomb(P);
    } else {
        const Eigen::MatrixXd* Vocc = riOccFactor(P);
        // range-separated hybrid: one factorisation of P for the main fit and the erf fit (the same bits as each build's own)
        if (!Vocc && m_xc.omega > 0.0 && m_xc.exact_exchange_lr != 0.0 && isKohnSham()) {
            int npos_s = 0;
            const auto tf = std::chrono::steady_clock::now();
            Eigen::VectorXd sg;
            if (qmxc::factorDensityRank(Eigen::MatrixXd(P), Vshared, sg))  // pivoted Cholesky: 10x cheaper than the eigensolve
                npos_s = static_cast<int>(Vshared.cols());
            else
                qmri::RIJK::factorDensity(P, Vshared, npos_s);
            m_ri_factor_ms += msGlue(tf);
            if (npos_s == static_cast<int>(Vshared.cols())) Vocc = &Vshared;
        }
        ErfVocc = Vocc;
        m_ri_mp_last_exact = false;
        if (m_ri_mp_stage == 2 && m_ri_mp_refresh) {
            // mixed precision: exact FP64 build (batched) and the new correction exact - FP32-tensor build at this P
            Matrix J32, K32;
            if (!gpuRIBuild(P, J32, &K32, Vocc)) m_ri->build(P, J32, &K32, Vocc);
            m_ri->buildExact(P, J, K, Vocc);
            m_ri_mp_dJ = J - J32;
            m_ri_mp_dK = K - K32;
            m_ri_mp_refresh = false;
            m_ri_mp_last_exact = true;
            ++m_ri_mp_exact_builds;
            if (CurcumaLogger::get_verbosity() >= 3)
                CurcumaLogger::info(fmt::format("QM: RI mixed precision: exact build {}, max|dJ| {:.3e}, max|dK| {:.3e}", m_ri_mp_exact_builds,
                                                m_ri_mp_dJ.cwiseAbs().maxCoeff(), m_ri_mp_dK.cwiseAbs().maxCoeff()));
        } else {
            if (!gpuRIBuild(P, J, &K, Vocc)) m_ri->build(P, J, &K, Vocc);
            if (m_ri_mp_stage == 2 && m_ri_mp_dJ.size()) {
                J += m_ri_mp_dJ;
                K += m_ri_mp_dK;
            }
        }
    }
    if (m_ri_mode == "jk" && isKohnSham() && m_xc.omega > 0.0 && m_xc.exact_exchange_lr != 0.0 && m_xc.exact_exchange != 0.0) {
        // range-separated hybrid: K' = K + (a_LR/a_SR) K_erf, the erf part from the erf-metric fit
        if (!ensureRIErf()) {
            K = Matrix::Constant(m_nbf, m_nbf, std::numeric_limits<double>::quiet_NaN());
            return;
        }
        Matrix Je, Ke;
        if (!gpuRIBuildErf(P, Ke, ErfVocc)) m_ri_erf->build(P, Je, &Ke, ErfVocc);
        K += (m_xc.exact_exchange_lr / m_xc.exact_exchange) * Ke;
    }
    m_ri_build_ms += msGlue(t0);
    ++m_ri_builds;
}

// -qm.gpu_ri auto|on|off: the RI contractions (J from the tensor, K as batched GEMM + SYRK) on the device.
// Any device error: counted fallback "qm_ri", CPU from then on. Since Oct 2026 the tensor may also be FP32
// (ri_mixed_precision) or streamed from host memory (-qm.gpu_ri_stream, qm_gpu_ri_lowmem.cu); batched storage
// has no tensor, there the device only takes the exchange solve (installDeviceExchange).
// Long-range exchange of a range-separated hybrid on the device (GQC-Rxn-3c, Claude Generated, Dec 30, 2026): K_erf from
// the erf-fit tensor B (stored FP64, packed, mode jk) with the same device exchange contraction as the main fit
// (QMGpuRI::exchange). False = host build (counted fallback "qm_ri" on a device error).
bool QMEngine::gpuRIBuildErf(const Matrix& P, Matrix& Ke, const Eigen::MatrixXd* Vocc) const
{
    if ((m_ri_host_only && !m_overlap_erf_dev) ||  m_gpu_ri_failed || m_gpu_ri == "off" || m_gpu_ri == "false" || !gpuDeviceRequested() || !m_ri_erf) return false;
    if (!m_ri_erf->storedFP64() || m_ri_erf->fp32() || m_ri_erf->batched() || m_ri_erf->sparse()) return false;
    auto fail = [&](const std::string& what) {
        m_gpu_ri_failed = true;
        m_gpu_ri_erf_dev.reset();
        curcuma::reportGpuFallback("qm_ri", what);
        return false;
    };
    if (!m_gpu_ri_erf_dev) {
        if (m_gpu == "none" || !gpu_plugin::available(m_gpu)) return fail("no GPU plugin for -gpu " + m_gpu);
        std::string why;
        const auto t0 = std::chrono::steady_clock::now();
        const int emu = m_gpu_ri_emulation == "on" ? 1 : m_gpu_ri_emulation == "auto" ? 2 : 0;
        if (emu == 0) {
            m_gpu_ri_erf_dev = gpu_plugin::createQmRI(m_gpu, m_ri_erf->tensor().data(), (int)m_ri_erf->tensor().rows(), m_ri_erf->n(),
                                                      m_gpu_device, why);
        } else {  // same emulation switch as the main tensor (Claude Generated, Dec 31, 2026)
            qmint::QMGpuRISetup s;
            s.T = m_ri_erf->tensor().data();
            s.nfit = (int)m_ri_erf->tensor().rows();
            s.n = m_ri_erf->n();
            s.ncols = (long long)m_ri_erf->npair();
            s.emulation = emu;
            m_gpu_ri_erf_dev = gpu_plugin::createQmRIv2(m_gpu, s, m_gpu_device, why);
        }
        if (!m_gpu_ri_erf_dev) return fail("device erf RI setup not possible: " + why);
        if (CurcumaLogger::get_verbosity() >= 2)
            CurcumaLogger::info(fmt::format("QM: erf-fitted exchange contractions on {} ({:.1f} MB tensor uploaded in {:.1f} ms)",
                                            m_gpu_ri_erf_dev->name(), m_ri_erf->tensorMB(), msGlue(t0)));
    }
    Eigen::MatrixXd Vown;
    const Eigen::MatrixXd* Vp = Vocc;
    int npos = Vocc ? (int)Vocc->cols() : 0;
    if (!Vp) {
        qmri::RIJK::factorDensity(P, Vown, npos);
        Vp = &Vown;
    }
    Matrix Kd = Matrix::Zero(m_ri_erf->n(), m_ri_erf->n());
    if (!m_gpu_ri_erf_dev->exchange(Vp->data(), (int)Vp->cols(), npos, Kd.data())) return fail("device erf exchange build failed");
    Ke = Kd;
    return true;
}

bool QMEngine::gpuRIBuild(const Matrix& P, Matrix& J, Matrix* K, const Eigen::MatrixXd* Vocc) const
{
    if (m_ri_host_only || m_gpu_ri_failed || m_gpu_ri == "off" || m_gpu_ri == "false" || !gpuDeviceRequested()) return false;
    if (m_ri->batched()) return false;
    if (m_ri->sparse()) {  // Claude Generated (Nov 2026): no device path for the sparse tensor, counted once
        m_gpu_ri_failed = true;
        curcuma::reportGpuFallback("qm_ri", m_ri_sparse_threshold > 0.0 ? "-qm.ri_sparse_threshold > 0: the sparse RI tensor has no device path, CPU builds"
                                                                         : "-qm.ri_occ_threshold > 0: occ-RI-K has no device path, CPU builds");
        return false;
    }
    if (m_ri->qcompressed()) {  // Claude Generated (Nov 2026): INACTIVE experiment, never run on a device, counted once
        m_gpu_ri_failed = true;
        curcuma::reportGpuFallback("qm_ri", "-qm.ri_qcomp_threshold > 0: the Q-index compressed tensor has no validated device path, CPU builds");
        return false;
    }
    if (m_gpu_ri != "auto" && m_gpu_ri != "on" && m_gpu_ri != "true") {
        static bool warned = false;
        if (!warned) {
            warned = true;
            CurcumaLogger::warn(fmt::format("QM: unknown -qm.gpu_ri '{}' (use auto|on|off); using auto", m_gpu_ri));
        }
    }
    auto fail = [&](const std::string& what) {
        m_gpu_ri_failed = true;
        m_gpu_ri_dev.reset();
        m_gpu_ri_dev_compact = false;
        curcuma::reportGpuFallback("qm_ri", what);
        return false;
    };
    if (!m_gpu_ri_dev) {
        const std::string backend = m_gpu;
        if (backend == "none" || !gpu_plugin::available(backend)) return fail("no GPU plugin for -gpu " + m_gpu);
        std::string why;
        const auto t0 = std::chrono::steady_clock::now();
        const int stream = (m_gpu_ri_stream == "on" || m_gpu_ri_stream == "true") ? 1
            : (m_gpu_ri_stream == "off" || m_gpu_ri_stream == "false")            ? 2
                                                                                    : 0;
        const bool fp32 = m_ri->fp32();
        const bool capped = m_gpu_max_memory_mb > 0.0 && m_ri->tensorMB() > m_gpu_max_memory_mb;
        // -qm.gpu_ri_emulation / -qm.gpu_ri_kernel compact (Claude Generated, Nov 2026; docs/QM_RI_GPU_2026-11.md)
        const int emu = m_gpu_ri_emulation == "on" ? 1 : m_gpu_ri_emulation == "auto" ? 2 : 0;
        m_gpu_ri_dev_compact = false;
        if (m_gpu_ri_kernel == "compact" && m_ri_mode == "jk") {
            std::string cwhy;
            if (!m_ri->compactTensor())
                cwhy = "the RI setup holds no column-compact tensor (" + std::string(m_ri->colCompactNote().empty() ? m_ri->storageUsed() : m_ri->colCompactNote()) + ")";
            else if (stream == 1)
                cwhy = "-qm.gpu_ri_stream on streams the packed tensor";
            else if (capped)
                cwhy = fmt::format("RI tensor {:.1f} MB above -qm.gpu_max_memory_mb {:g}", m_ri->tensorMB(), m_gpu_max_memory_mb);
            else {
                std::vector<int> cmu, cka, perm;
                m_ri->compactLayout(cmu, cka, perm);
                const Matrix& Tc = *m_ri->compactTensor();
                qmint::QMGpuRISetup s;
                s.T = Tc.data();
                s.nfit = (int)Tc.rows();
                s.n = m_ri->n();
                s.ncols = (long long)Tc.cols();
                s.col_mu = cmu.data();
                s.col_kappa = cka.data();
                s.perm = perm.data();
                s.emulation = emu;
                m_gpu_ri_dev = gpu_plugin::createQmRIv2(backend, s, m_gpu_device, cwhy);
                m_gpu_ri_dev_compact = (bool)m_gpu_ri_dev;
            }
            if (!m_gpu_ri_dev_compact)
                CurcumaLogger::warn("QM: -qm.gpu_ri_kernel compact not used: " + cwhy + "; the packed device path runs");
        }
        const int rows = m_gpu_ri_dev ? 0 : fp32 ? m_ri->nfit() : (int)m_ri->tensor().rows();
        const void* T = m_gpu_ri_dev ? nullptr : fp32 ? (const void*)m_ri->tensor32().data() : (const void*)m_ri->tensor().data();
        if (m_gpu_ri_dev) {
            // column-compact device tensor created above
        } else if (fp32 || stream == 1 || (capped && stream == 0)) {
            m_gpu_ri_dev = gpu_plugin::createQmRILowMem(backend, T, fp32, rows, m_ri->n(), m_gpu_device, stream, m_gpu_max_memory_mb,
                                                        m_gpu_ri_chunk_mb, m_threads, why);
        } else if (capped && stream == 2) {
            why = fmt::format("RI tensor {:.1f} MB above -qm.gpu_max_memory_mb {:g} and -qm.gpu_ri_stream off", m_ri->tensorMB(),
                              m_gpu_max_memory_mb);
        } else {
            if (emu == 0) {
                m_gpu_ri_dev = gpu_plugin::createQmRI(backend, m_ri->tensor().data(), rows, m_ri->n(), m_gpu_device, why);
            } else {  // -qm.gpu_ri_emulation on|auto: the same packed object through the v2 entry (Nov 2026)
                qmint::QMGpuRISetup s;
                s.T = m_ri->tensor().data();
                s.nfit = rows;
                s.n = m_ri->n();
                s.ncols = (long long)m_ri->npair();
                s.emulation = emu;
                m_gpu_ri_dev = gpu_plugin::createQmRIv2(backend, s, m_gpu_device, why);
            }
            if (!m_gpu_ri_dev && stream == 0 && why.find("does not fit") != std::string::npos) {
                std::string why2;
                m_gpu_ri_dev = gpu_plugin::createQmRILowMem(backend, T, false, rows, m_ri->n(), m_gpu_device, 1, m_gpu_max_memory_mb,
                                                            m_gpu_ri_chunk_mb, m_threads, why2);
                if (!m_gpu_ri_dev) why += "; streaming not possible: " + why2;
            }
        }
        if (!m_gpu_ri_dev) return fail("device RI setup not possible: " + why);
        if (emu != 0 && dynamic_cast<qmint::QMGpuRILowMem*>(m_gpu_ri_dev.get()))  // Claude Generated (Nov 2026)
            CurcumaLogger::warn("QM: -qm.gpu_ri_emulation applies to the tensor resident on the device; the streamed/FP32 path runs "
                                "native arithmetic (-qm.gpu_ri_kernel compact keeps a column-compact tensor resident)");
        if (CurcumaLogger::get_verbosity() >= 2) {
            auto* lm = dynamic_cast<qmint::QMGpuRILowMem*>(m_gpu_ri_dev.get());
            CurcumaLogger::info(fmt::format("QM: RI contractions on {} ({:.1f} MB {}tensor {} in {:.1f} ms)", m_gpu_ri_dev->name(),
                                            m_ri->tensorMB(), fp32 ? "FP32 " : m_gpu_ri_dev_compact ? "column-compact " : "",
                                            lm && lm->streamed() ? "kept in pinned host memory, streamed per build" : "uploaded",
                                            msGlue(t0)));
        }
    }
    const int n = m_ri->n();
    auto* lowmem = dynamic_cast<qmint::QMGpuRILowMem*>(m_gpu_ri_dev.get());
    if (lowmem && K) {
        // one pass over the (streamed or FP32) tensor for g, J and K (mode jk: c = g)
        Eigen::MatrixXd Vown;
        const Eigen::MatrixXd* Vp = Vocc;
        int npos = Vocc ? (int)Vocc->cols() : 0;
        if (!Vp) {
            const auto tf = std::chrono::steady_clock::now();
            qmri::RIJK::factorDensity(P, Vown, npos);
            m_ri_factor_ms += msGlue(tf);
            Vp = &Vown;
        }
        std::vector<double> Pw, Jp((size_t)m_ri->npair()), g((size_t)m_ri->nfit());
        qmri::packContractionWeights(P, Pw);
        Matrix Kd = Matrix::Zero(n, n);
        if (!lowmem->buildJK(Pw.data(), Vp->data(), (int)Vp->cols(), npos, g.data(), Jp.data(), Kd.data()))
            return fail("device streamed/FP32 RI J/K build failed");
        J = Matrix::Zero(n, n);
        qmri::unpackSymmetric(Jp.data(), n, J.data());
        *K = Kd;
        if (!m_gpu_ri_checked) {
            m_gpu_ri_checked = true;
            if (const char* chk = std::getenv("CURCUMA_QM_GPU_RI_CHECK"); chk && chk[0] == '1') {
                Matrix Jc, Kc;
                m_ri->build(P, Jc, &Kc);
                CurcumaLogger::result(fmt::format("QM GPU RI check: n={} naux={} max|dJ|={:.3e} max|dK|={:.3e} max|J|={:.3e} max|K|={:.3e}", n,
                                                  m_ri->nfit(), (J - Jc).cwiseAbs().maxCoeff(), (Kd - Kc).cwiseAbs().maxCoeff(),
                                                  Jc.cwiseAbs().maxCoeff(), Kc.cwiseAbs().maxCoeff()));
            }
        }
        return true;
    }
    J = Matrix::Zero(n, n);
    if (m_gpu_ri_dev_compact) {
        // column-compact device tensor (Claude Generated, Nov 2026): the same contractions on the stored columns only
        std::vector<double> Pw;
        m_ri->compactWeights(P, Pw);
        std::vector<double> g((size_t)m_ri->nfit()), Jc(Pw.size());
        if (!m_gpu_ri_dev->contract(Pw.data(), g.data())) return fail("device g = T w(P) failed (column-compact)");
        Eigen::VectorXd c = m_ri->fitCoefficients(Eigen::Map<const Eigen::VectorXd>(g.data(), (Eigen::Index)g.size()));
        if (!m_gpu_ri_dev->coulomb(c.data(), Jc.data())) return fail("device J = T^T c failed (column-compact)");
        m_ri->compactUnpackSymmetric(Jc.data(), J);
    } else {
    // Coulomb on the packed tensor: g = T . w (w = packed contraction weights of P) on the device; mode j needs
    // c = J^-1 g on the host (N^2), then J_p = T^T c, unpacked on the host
    std::vector<double> Pw, Jp((size_t)m_ri->npair());
    qmri::packContractionWeights(P, Pw);
    std::vector<double> g((size_t)(m_ri->fp32() ? m_ri->nfit() : m_ri->tensor().rows()));  // mode j: naux rows (see RIJK::coulomb)
    if (!m_gpu_ri_dev->contract(Pw.data(), g.data())) return fail("device g = T w(P) failed");
    Eigen::VectorXd c = m_ri->fitCoefficients(Eigen::Map<const Eigen::VectorXd>(g.data(), (Eigen::Index)g.size()));
    if (!m_gpu_ri_dev->coulomb(c.data(), Jp.data())) return fail("device J = T^T c failed");
    qmri::unpackSymmetric(Jp.data(), n, J.data());
    }
    if (!K) return true;
    Eigen::MatrixXd Vown;
    const Eigen::MatrixXd* Vp = Vocc;
    int npos = Vocc ? (int)Vocc->cols() : 0;
    if (!Vp) {
        const auto tf = std::chrono::steady_clock::now();
        qmri::RIJK::factorDensity(P, Vown, npos);
        m_ri_factor_ms += msGlue(tf);
        Vp = &Vown;
    }
    Matrix Kd = Matrix::Zero(n, n);
    if (!m_gpu_ri_dev->exchange(Vp->data(), (int)Vp->cols(), npos, Kd.data())) return fail("device exchange build failed");
    *K = Kd;
    if (!m_gpu_ri_checked) {
        m_gpu_ri_checked = true;
        if (const char* chk = std::getenv("CURCUMA_QM_GPU_RI_CHECK"); chk && chk[0] == '1') {
            Matrix Jc, Kc;
            m_ri->build(P, Jc, &Kc);
            CurcumaLogger::result(fmt::format("QM GPU RI check: n={} naux={} max|dJ|={:.3e} max|dK|={:.3e} max|J|={:.3e} max|K|={:.3e}", n,
                                              m_ri->nfit(), (J - Jc).cwiseAbs().maxCoeff(), (Kd - Kc).cwiseAbs().maxCoeff(),
                                              Jc.cwiseAbs().maxCoeff(), Kc.cwiseAbs().maxCoeff()));
        }
    }
    return true;
}
