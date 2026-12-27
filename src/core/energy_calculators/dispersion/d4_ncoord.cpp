/*
 * D4 electronegativity-weighted covalent coordination number — implementation
 *
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Claude Generated 2026 — exact port of dftd4's EN-weighted covalent CN.
 * The rad[] / en[] tables and the kn/k4/k5/k6 constants are copied verbatim
 * from external/cpp-d4/src/dftd_ncoord.cpp so the values are bit-identical to
 * the dftd4 reference that tblite's GFN2 D4 uses (no re-derivation, no reuse of
 * curcuma's Pyykkö COVALENT_RADII table).
 */

#include "d4_ncoord.h"
#include "src/core/math_compat.h"

#include <algorithm>
#include <array>
#include <cmath>

namespace curcuma::dispersion {

namespace {

// D3 covalent radii used to construct the coordination number, already scaled
// as rad = covalent_rad_d3 · 4/3 · Å→Bohr (Bohr), indexed by atomic number Z
// (index 0 is a dummy). Verbatim from external/cpp-d4/src/dftd_ncoord.cpp:73.
constexpr double rad[119] = {
    0.0,
    0.8062831465047213,  1.1590320231005369,  3.0235617993927044,  2.3684567428576182,
    1.9401188212769855,  1.8897261246204402,  1.7889407313073502,  1.5873699446811698,
    1.6125662930094427,  1.6881553379942602,  3.5274887659581555,  3.1495435410340673,
    2.8471873610947966,  2.6204202261403440,  2.7715983161099791,  2.5700275294837986,
    2.4944384844989811,  2.4188494395141635,  4.4345573057759662,  3.8802376425539711,
    3.3511143276602473,  3.0739544960492493,  3.0487581477209771,  2.7715983161099791,
    2.6960092711251620,  2.6204202261403440,  2.5196348328272538,  2.4944384844989811,
    2.5448311811555264,  2.7464019677817069,  2.8219910127665244,  2.7464019677817069,
    2.8975800577513415,  2.7715983161099791,  2.8723837094230693,  2.9479727544078864,
    4.7621098340435095,  4.2077901708215135,  3.7038632042560633,  3.5022924176298824,
    3.3259179793319751,  3.1243471927057946,  2.8975800577513415,  2.8471873610947966,
    2.8471873610947966,  2.7212056194534342,  2.8975800577513415,  3.0991508443775224,
    3.2251325860188853,  3.1747398893623395,  3.1747398893623395,  3.0991508443775224,
    3.3259179793319751,  3.3007216310037024,  5.2660368006089602,  4.4345573057759662,
    4.0818084291801515,  3.7038632042560633,  3.9810230358670613,  3.9558266875387886,
    3.9306303392105164,  3.9054339908822433,  3.8046485975691535,  3.8298449458974257,
    3.8046485975691535,  3.7794522492408804,  3.7542559009126082,  3.7542559009126082,
    3.7290595525843355,  3.8550412942256984,  3.6786668559277906,  3.4518997209733380,
    3.3007216310037024,  3.0991508443775224,  2.9731691027361595,  2.9227764060796142,
    2.7967946644382522,  2.8219910127665244,  2.8471873610947966,  3.3259179793319751,
    3.2755252826754302,  3.2755252826754302,  3.4267033726450653,  3.3007216310037024,
    3.4770960693016097,  3.5778814626147004,  5.0644660139827797,  4.5605390474173291,
    4.2077901708215135,  3.9810230358670613,  3.8298449458974257,  3.8550412942256984,
    3.8802376425539711,  3.9054339908822433,  3.7542559009126082,  3.7542559009126082,
    3.8046485975691535,  3.8046485975691535,  3.7290595525843355,  3.7794522492408804,
    3.9306303392105164,  3.9810230358670613,  3.6534705075995175,  3.5526851142864277,
    3.3763106759885204,  3.2503289343471575,  3.1999362376906122,  3.0487581477209771,
    2.9227764060796142,  2.8975800577513415,  2.7464019677817069,  3.0739544960492493,
    3.4267033726450653,  3.6030778109429726,  3.6786668559277906,  3.9810230358670613,
    3.7290595525843355,  3.9558266875387886};

// Pauling electronegativities, indexed by atomic number Z (index 0 dummy).
// Verbatim from external/cpp-d4/src/dftd_ncoord.cpp:195 (Fr–Og are dummies=1.5).
constexpr double en[119] = {
    0.0,
    2.20, 3.00,                                                 //  H,He
    0.98, 1.57, 2.04, 2.55, 3.04, 3.44, 3.98, 4.50,             //  Li-Ne
    0.93, 1.31, 1.61, 1.90, 2.19, 2.58, 3.16, 3.50,             //  Na-Ar
    0.82, 1.00,                                                 //  K,Ca
    1.36, 1.54, 1.63, 1.66, 1.55, 1.83, 1.88, 1.91, 1.90, 1.65, //  Sc-Zn
    1.81, 2.01, 2.18, 2.55, 2.96, 3.00,                         //  Ga-Kr
    0.82, 0.95,                                                 //  Rb,Sr
    1.22, 1.33, 1.60, 2.16, 1.90, 2.20, 2.28, 2.20, 1.93, 1.69, //  Y-Cd
    1.78, 1.96, 2.05, 2.10, 2.66, 2.60,                         //  In-Xe
    0.79, 0.89,                                                 //  Cs,Ba
    1.10, 1.12, 1.13, 1.14, 1.15, 1.17, 1.18,                   //  La-Eu
    1.20, 1.21, 1.22, 1.23, 1.24, 1.25, 1.26,                   //  Gd-Yb
    1.27, 1.30, 1.50, 2.36, 1.90, 2.20, 2.20, 2.28, 2.54, 2.00, //  Lu-Hg
    1.62, 2.33, 2.02, 2.00, 2.20, 2.20,                         //  Tl-Rn
    1.50, 1.50,                                                 //  Fr,Ra (dummy)
    1.50, 1.50, 1.50, 1.50, 1.50, 1.50, 1.50,                   //  Ac-Am (dummy)
    1.50, 1.50, 1.50, 1.50, 1.50, 1.50, 1.50,                   //  Cm-No (dummy)
    1.50, 1.50, 1.50, 1.50, 1.50, 1.50, 1.50, 1.50, 1.50, 1.50, //  Rf-Cn (dummy)
    1.50, 1.50, 1.50, 1.50, 1.50, 1.50};                        //  Nh-Og (dummy)

constexpr double kn = 7.5;
constexpr double k4 = 4.10451;
constexpr double k5 = 19.08857;
const double k6 = 2.0 * std::pow(11.28174, 2);
const double hlfosqrtpi = 1.0 / 1.7724538509055159;  // 1/sqrt(pi)

constexpr int MAX_Z = 118;

// erf counting function: 0.5·(1 + erf(−k·(rr−1)))
inline double erf_count(double k, double rr)
{
    return 0.5 * (1.0 + curcuma_erf(-k * (rr - 1.0)));
}

// d(erf_count)/d(rr) = −k/sqrt(π)·exp(−(k·(rr−1))²)
inline double derf_count(double k, double rr)
{
    return -k * hlfosqrtpi * std::exp(-std::pow(k * (rr - 1.0), 2));
}

}  // namespace

std::vector<double> computeD4CovalentCN(const std::vector<int>& atoms,
                                        const Matrix& geom_bohr,
                                        double cutoff_bohr, int threads)
{
    (void)threads;
    const int N = static_cast<int>(atoms.size());
    std::vector<double> cn(N, 0.0);

    // every atom sums over all partners in ascending order: the bits of the loop over pairs for any number of threads
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
    for (int i = 0; i < N; ++i) {
        const int zi = atoms[i];
        if (zi < 1 || zi > MAX_Z) continue;
        double sum = 0.0;
        for (int j = 0; j < N; ++j) {
            if (j == i) continue;
            const int zj = atoms[j];
            if (zj < 1 || zj > MAX_Z) continue;

            // from r = 2 rcovij on erf(-kn (rr - 1)) is -1 to the last bit and the count exactly 0
            const double rcovij = rad[zi] + rad[zj];
            const double dx = geom_bohr(i, 0) - geom_bohr(j, 0), dy = geom_bohr(i, 1) - geom_bohr(j, 1), dz = geom_bohr(i, 2) - geom_bohr(j, 2);
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (r2 > 4.0 * rcovij * rcovij) continue;
            const double r = std::sqrt(r2);
            if (r > cutoff_bohr) continue;

            const double rr = r / rcovij;
            const double den = k4 * std::exp(-std::pow(std::fabs(en[zi] - en[zj]) + k5, 2) / k6);
            sum += den * erf_count(kn, rr);
        }
        cn[i] = sum;
    }
    return cn;
}

// The images that can count: from r = 2 rcov_ij on erf_count() is exactly 0 and its derivative below 1e-24. Claude Generated (Dec 2026)
static PBCUtils::LatticeImageList countingImages(const std::vector<int>& atoms, const PBCUtils::LatticeImageList& images)
{
    double largest = 0.0;
    for (const int z : atoms) if (z >= 1 && z <= MAX_Z) largest = std::max(largest, rad[z]);
    if (!images.active() || 4.0 * largest >= images.cutoff) return images;
    PBCUtils::LatticeImageList list = PBCUtils::makeLatticeImageList(images.cell, 4.0 * largest);
    const auto reaches = [&](const std::array<double, 3>& t) {
        double gap2 = 0.0;
        for (int k = 0; k < 3; ++k) { const double g = std::max(0.0, std::abs(t[k]) - 0.5 * list.cell.L[k]); gap2 += g * g; }
        return gap2 <= list.cutoff2;
    };
    list.trans.erase(std::remove_if(list.trans.begin(), list.trans.end(), [&](const std::array<double, 3>& t) { return !reaches(t); }), list.trans.end());
    return list;
}

D4CovalentCNTables d4CovalentCNTables()
{
    return D4CovalentCNTables{ rad, en, kn, k4, k5, k6 };
}

// Claude Generated (Nov 2026, WP-PERIODIC-XTB P1): dftd4 ncoord with lattice translations
// (jat <= iat, every image; cn(iat) += countf, cn(jat) += countf when iat /= jat).
// CPU stage 2 (Claude Generated, Nov 2026): gather form (src/tools/pbc_gather.h), atoms spread over the threads
// of `run`; every cn[a] is summed in the order of the serial loop, so the result is bitwise the serial one.
std::vector<double> computeD4CovalentCNPeriodic(const std::vector<int>& atoms,
                                                const Matrix& geom_bohr,
                                                const PBCUtils::LatticeImageList& all_images,
                                                const PBCGather::StripeRunner* run)
{
    const PBCUtils::LatticeImageList images = countingImages(atoms, all_images);
    const int N = static_cast<int>(atoms.size());
    std::vector<double> cn(N, 0.0);
    std::vector<double> xyz(3 * N);
    for (int i = 0; i < N; ++i)
        for (int k = 0; k < 3; ++k) xyz[3 * i + k] = geom_bohr(i, k);

    PBCGather::gatherSymmetricPairs(run, N, true, [&](int, int i, int j, PBCGather::Side side) {
        const int zi = atoms[i];
        if (zi < 1 || zi > MAX_Z) return;
        const int zj = atoms[j];
        if (zj < 1 || zj > MAX_Z) return;
        const double rcovij = rad[zi] + rad[zj];
        const double den = k4 * std::exp(-std::pow(std::fabs(en[zi] - en[zj]) + k5, 2) / k6);
        const bool same = (i == j);
        PBCUtils::forEachImage(images, &xyz[3 * i], &xyz[3 * j], same,
            [&](double, double, double, double r2) {
                const double r = std::sqrt(r2);
                const double countf = den * erf_count(kn, r / rcovij);
                // the serial statements verbatim, the end that is not atom a writes to a scratch value: the same
                // expressions give the compiler the same FMA choices (src/tools/pbc_gather.h)
                double scr = 0.0;
                double* ci = side != PBCGather::Side::Column ? &cn[i] : &scr;
                double* cj = side != PBCGather::Side::Row ? &cn[j] : &scr;
                *ci += countf;
                if (!same) *cj += countf;
            });
    });
    return cn;
}

// CPU stage 2 (Claude Generated, Nov 2026): gather form (src/tools/pbc_gather.h). The gradient of every atom is
// summed in the serial order; the virial terms are recorded per row and replayed in the serial order, so both are
// bitwise the serial loop for any thread count.
void addD4CovalentCNGradientPeriodic(const std::vector<int>& atoms,
                                     const Matrix& geom_bohr,
                                     const Vector& dEdcn,
                                     Matrix& grad_out,
                                     const PBCUtils::LatticeImageList& all_images,
                                     Eigen::Matrix3d* virial,
                                     const PBCGather::StripeRunner* run)
{
    const PBCUtils::LatticeImageList images = countingImages(atoms, all_images);
    const int N = static_cast<int>(atoms.size());
    if (dEdcn.size() != N) return;
    std::vector<double> xyz(3 * N);
    for (int i = 0; i < N; ++i)
        for (int k = 0; k < 3; ++k) xyz[3 * i + k] = geom_bohr(i, k);
    PBCGather::RowRecords<4> vrec(N, virial != nullptr);   // (factor, dx, dy, dz)

    // self images (j == i, T != 0): both ends move together, Cartesian derivative 0, but |T| scales with the
    // cell, so they enter the virial (P4); visited only when a virial is requested
    PBCGather::gatherSymmetricPairs(run, N, virial != nullptr, [&](int, int i, int j, PBCGather::Side side) {
        const int zi = atoms[i];
        if (zi < 1 || zi > MAX_Z) return;
        const int zj = atoms[j];
        if (zj < 1 || zj > MAX_Z) return;
        const bool same = (i == j);
        const double rcovij = rad[zi] + rad[zj];
        const double den = k4 * std::exp(-std::pow(std::fabs(en[zi] - en[zj]) + k5, 2) / k6);
        PBCUtils::forEachImage(images, &xyz[3 * i], &xyz[3 * j], same,
            [&](double dx, double dy, double dz, double r2) {
                const double r = std::sqrt(r2);
                const double dcountf = den * derf_count(kn, r / rcovij) / rcovij;
                // the pair enters CN_i and (i != j) CN_j; a self image enters CN_i once per translation
                const double factor = (same ? dEdcn(i) : dEdcn(i) + dEdcn(j)) * dcountf / r;
                if (!same) {   // serial statements verbatim, the other end to a scratch row (same FMA choices)
                    double scratch[3] = { 0.0, 0.0, 0.0 };
                    double* gi = side != PBCGather::Side::Column ? &grad_out(i, 0) : scratch;
                    double* gj = side != PBCGather::Side::Row ? &grad_out(j, 0) : scratch;
                    gi[0] += factor * dx; gj[0] -= factor * dx;
                    gi[1] += factor * dy; gj[1] -= factor * dy;
                    gi[2] += factor * dz; gj[2] -= factor * dz;
                }
                if (virial && side != PBCGather::Side::Column) vrec.push(i, { factor, dx, dy, dz });
            });
    });
    if (virial)
        vrec.replay([&](const std::array<double, 4>& r) {
            const double factor = r[0];
            const double d[3] = { r[1], r[2], r[3] };
            for (int p = 0; p < 3; ++p)
                for (int q = 0; q < 3; ++q) (*virial)(p, q) -= factor * d[p] * d[q];
        });
}

void addD4CovalentCNGradient(const std::vector<int>& atoms,
                             const Matrix& geom_bohr,
                             const Vector& dEdcn,
                             Matrix& grad_out,
                             double cutoff_bohr, int threads)
{
    (void)threads;
    const int N = static_cast<int>(atoms.size());
    if (dEdcn.size() != N) return;

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
    for (int i = 0; i < N; ++i) {   // own gradient only, as computeD4CovalentCN()
        const int zi = atoms[i];
        if (zi < 1 || zi > MAX_Z) continue;
        Eigen::RowVector3d own = grad_out.row(i);
        for (int j = 0; j < N; ++j) {
            if (j == i) continue;
            const int zj = atoms[j];
            if (zj < 1 || zj > MAX_Z) continue;

            // beyond r = 2.5 rcovij the derivative is below 1e-54
            const double rcovij = rad[zi] + rad[zj];
            const Eigen::Vector3d rij(geom_bohr(i, 0) - geom_bohr(j, 0), geom_bohr(i, 1) - geom_bohr(j, 1), geom_bohr(i, 2) - geom_bohr(j, 2));
            const double r2 = rij(0) * rij(0) + rij(1) * rij(1) + rij(2) * rij(2);
            if (r2 > 6.25 * rcovij * rcovij) continue;
            const double r = std::sqrt(r2);
            if (r > cutoff_bohr || r < 1e-12) continue;

            const double rr = r / rcovij;
            const double den = k4 * std::exp(-std::pow(std::fabs(en[zi] - en[zj]) + k5, 2) / k6);
            // d(countf_ij)/dr  (rr = r/rcovij ⇒ d(rr)/dr = 1/rcovij)
            const double dcountf = den * derf_count(kn, rr) / rcovij;

            const double factor = (dEdcn(i) + dEdcn(j)) * dcountf / r;
            own += factor * rij.transpose();
        }
        grad_out.row(i) = own;
    }
}

}  // namespace curcuma::dispersion
