/*
 * D4 Dispersion Evaluator — implementation
 *
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 * Claude Generated 2026
 */

#include "d4_evaluator.h"
#include "d4_atm_kernel.h"
#include "d4_pair_kernel.h"

#include "external/CxxThreadPool/include/CxxThreadPool.hpp"

#include <algorithm>
#include <numeric>
#include <cassert>
#include <chrono>
#include <cmath>
#include <future>
#include <limits>
#include <vector>

namespace curcuma::dispersion {

// Out-of-line destructor: m_pool is a unique_ptr<CxxThreadPool> (forward-declared in the
// header); the complete type is visible here. Claude Generated.
D4Evaluator::~D4Evaluator() = default;

D4Evaluator::D4Evaluator(D4ParameterGenerator* data, const D4Params& params)
    : m_data(data)
    , m_params(params)
{
    // Defense against silent misuse: every caller must populate D4Params
    // explicitly. The PARAM defaults in d4param_generator.h (a1=0.58 etc.)
    // are GFN-FF values and would silently produce wrong GFN2 energies.
    //
    // m_data may be null when the caller (e.g. ForceFieldThread) already owns
    // the dc6dcn matrix and handles the CN chain rule itself; in that case
    // pairEnergyAndGradient returns dE_dCN_{i,j} = 0 and the caller distributes
    // the chain rule from its own dc6dcn source. computeEnergyAndGradient()
    // requires a non-null generator (asserts at call site).
    assert(m_params.s6 > 0.0 && "D4Params.s6 must be set (>0)");
    assert(m_params.s8 > 0.0 && "D4Params.s8 must be set (>0)");
    assert(m_params.a2 > 0.0 && "D4Params.a2 must be set (>0)");
}

inline double D4Evaluator::evalDispSum(double t6, double t8, double r4r2ij) const
{
    // Unified D4 BJ kernel:
    //   disp_sum = s6 · t6  +  s8 · r4r2_ij · t8
    // GFN-FF "modified BJ" is the s6=1, s8=2 instance; standard D4 BJ
    // (Caldeweyher 2019) uses functional-specific s6, s8 (e.g. GFN2: 1, 2.7).
    // Both share the same R0 = a1·sqrt(r4r2_ij) + a2 (already baked into
    // the pair's r0_squared in the per-pair entry, recomputed in the
    // whole-molecule entry).
    return m_params.s6 * t6 + m_params.s8 * r4r2ij * t8;
}

bool D4Evaluator::pairEnergyAndGradient(const GFNFFDispersion& pair,
                                        const Eigen::Vector3d& rij_bohr,
                                        bool with_gradient,
                                        double& E,
                                        Eigen::Vector3d& dE_dr_vec,
                                        double& dE_dCN_i,
                                        double& dE_dCN_j,
                                        double& disp_sum_out,
                                        std::size_t pair_index) const
{
    E = 0.0;
    dE_dr_vec.setZero();
    dE_dCN_i = 0.0;
    dE_dCN_j = 0.0;
    disp_sum_out = 0.0;

    const double rij = rij_bohr.norm();
    if (rij > pair.r_cut || rij < 1e-10) {
        return false;
    }

    // r^6, r^8 from r^2 (fewer multiplications than std::pow)
    const double r2 = rij * rij;
    const double r6 = r2 * r2 * r2;
    const double r8 = r6 * r2;

    // R0^6, R0^8 from precomputed r0_squared = (a1*sqrt(r4r2)+a2)^2
    const double r0_6 = pair.r0_squared * pair.r0_squared * pair.r0_squared;
    const double r0_8 = r0_6 * pair.r0_squared;

    const double t6 = 1.0 / (r6 + r0_6);
    const double t8 = 1.0 / (r8 + r0_8);

    const double disp_sum = evalDispSum(t6, t8, pair.r4r2ij);
    disp_sum_out = disp_sum;

    E = -pair.C6 * disp_sum * pair.zetac6;

    if (!with_gradient) return true;

    // Radial gradient — chain rule via r^2:
    //   d(t6)/d(r^2) = -3·r^4·t6^2     (since d(r^6+R0^6)/d(r^2) = 3·r^4)
    //   d(t8)/d(r^2) = -4·r^6·t8^2
    //   d(disp_sum)/d(r^2) = s6·dt6 + s8·r4r2·dt8
    //   dE/dr = -C6·ζc6 · d(disp_sum)/d(r^2) · d(r^2)/dr
    //         = -C6·ζc6 · [s6·(-3·r^4·t6^2) + s8·r4r2·(-4·r^6·t8^2)] · 2r
    //
    // Combined factors match the GFN-FF reference convention
    // (gfnff_gdisp0.f90:371-372,375); the existing pre-refactor code used
    //   d6 = -6·r^4·t6^2, d8 = -8·r^6·t8^2
    // which is the same expression up to the (·2r) absorbing the 2 from the
    // outer chain rule. We mirror that convention exactly so GFN-FF stays
    // bit-identical.
    const double d6 = -6.0 * r2 * r2 * t6 * t6;             // = -6·r^4·t6^2
    const double d8 = -8.0 * r2 * r2 * r2 * t8 * t8;         // = -8·r^6·t8^2
    const double ddisp_dr2 = m_params.s6 * d6 + m_params.s8 * pair.r4r2ij * d8;

    const double dEdr = -pair.C6 * pair.zetac6 * ddisp_dr2 * rij;
    dE_dr_vec = dEdr * rij_bohr / rij;

    // CN chain rule contribution (caller distributes via dCN/dx):
    //   E_pair = -C6 · disp_sum · ζc6
    //   dE/dCN_i (via dC6/dCN_i) = -dc6dcn(i,j) · disp_sum · ζc6
    const double dc_factor = disp_sum * pair.zetac6;
    // Oct 2026: per-pair dc6dcn of the generator (former dense-matrix cells (i,j), (j,i));
    // a pair missing from the list had zero cells, i.e. dE_dCN stays 0.
    if (m_data) {
        double dc_i, dc_j;
        std::size_t hint = pair_index;
        if (m_data->getDC6DCN().lookup(pair.i, pair.j, hint, dc_i, dc_j)) {
            dE_dCN_i = -dc_i * dc_factor;
            dE_dCN_j = -dc_j * dc_factor;
        }
    }
    return true;
}

double D4Evaluator::computeEnergyAndGradient(const std::vector<int>& atoms,
                                             const Matrix& geometry_bohr,
                                             bool with_gradient,
                                             Matrix& gradient_out,
                                             Vector& dEdCN_out,
                                             Vector& dEdq_out,
                                             bool with_dEdq)
{
    assert(m_data != nullptr && "computeEnergyAndGradient requires a D4ParameterGenerator");
    const int natoms = static_cast<int>(atoms.size());

    // The charge-response term needs the same charges that produced zetac6
    // (topology charges for GFN-FF, EEQ charges for GFN2). Disable cleanly
    // if no charge data is available for this geometry.
    const bool do_dEdq = with_gradient && with_dEdq
        && (m_data->getZetaCharges().size() == natoms);

    if (with_gradient) {
        if (gradient_out.rows() != natoms || gradient_out.cols() != 3) {
            gradient_out = Matrix::Zero(natoms, 3);
        } else {
            gradient_out.setZero();
        }
        if (dEdCN_out.size() != natoms) {
            dEdCN_out = Vector::Zero(natoms);
        } else {
            dEdCN_out.setZero();
        }
        if (dEdq_out.size() != natoms) {
            dEdq_out = Vector::Zero(natoms);
        } else {
            dEdq_out.setZero();
        }
    }

    if (m_params.per_reference_charge && m_data->getZetaCharges().size() == natoms)
        return perReferenceEnergy(atoms, geometry_bohr, with_gradient, gradient_out, dEdCN_out, do_dEdq ? &dEdq_out : nullptr);

    // GenerateDispersionPairsNative bakes in r0_squared, r4r2ij, zetac6, C6 using the parameters the generator was constructed with; R0 is
    // recomputed here from our D4Params.
    std::vector<GFNFFDispersion> pairs = m_data->GenerateDispersionPairsNative(atoms, geometry_bohr);
    double E_total = 0.0;

    // Parallel over pairs (WP2 extension, Claude Generated). Each pair contributes to
    // per-atom arrays (gradient/dEdCN/dEdq) that span thread boundaries, so threads
    // accumulate into private partials reduced afterwards (bit-identical up to FP
    // reassociation). Per-pair generator reads (getZetaCharges, dc6dcn) are const → thread-safe. m_threads is
    // pre-gated by the caller (native xTB passes its effectiveIntraThreads, =1 under
    // molecule-level parallelism).
    const int npairs = static_cast<int>(pairs.size());
    const int nthr = (m_threads > 1 && npairs >= 4 * m_threads) ? m_threads : 1;

    // Claude Generated (Nov 26, 2026): the per-thread partials are allocated and zeroed by the worker that fills
    // them and moved out at the end, and r0_squared is stored only when it changes (the same value every call
    // after the first). Partials allocated back to back by the caller and the unconditional store into the
    // shared pair array (neighbouring pairs on different threads) made cache lines bounce between the cores
    // (same pattern as in computeATM). Same operations in the same order per thread, so the same bits.
    std::vector<double> E_part(nthr, 0.0);
    std::vector<Matrix> grad_part(with_gradient ? nthr : 0);
    std::vector<Vector> dcn_part(with_gradient ? nthr : 0), dq_part(with_gradient ? nthr : 0);

    auto worker = [&](int tid, int T) {
        double Ep = 0.0;
        Matrix g_loc;
        Vector dcn_loc, dq_loc;
        if (with_gradient) {
            g_loc = Matrix::Zero(natoms, 3);
            dcn_loc = Vector::Zero(natoms);
            dq_loc = Vector::Zero(natoms);
        }
        for (int p = tid; p < npairs; p += T) {
            GFNFFDispersion& pair = pairs[p];
            // Recompute R0 from our local a1/a2 — pair.r4r2ij is method-agnostic
            // (depends only on atomic Zr4r2 values, not on damping parameters).
            const double r0 = m_params.a1 * std::sqrt(pair.r4r2ij) + m_params.a2;
            if (pair.r0_squared != r0 * r0) pair.r0_squared = r0 * r0;

            const Eigen::Vector3d ri = geometry_bohr.row(pair.i);
            const Eigen::Vector3d rj = geometry_bohr.row(pair.j);
            const Eigen::Vector3d rij = ri - rj;

            double E_pair = 0.0;
            Eigen::Vector3d dE_dr;
            double dEdCN_i = 0.0, dEdCN_j = 0.0;
            double disp_sum = 0.0;

            if (!pairEnergyAndGradient(pair, rij, with_gradient,
                                       E_pair, dE_dr, dEdCN_i, dEdCN_j, disp_sum,
                                       static_cast<std::size_t>(p))) {
                continue;
            }

            Ep += E_pair;
            if (with_gradient) {
                g_loc.row(pair.i) += dE_dr.transpose();
                g_loc.row(pair.j) -= dE_dr.transpose();
                dcn_loc(pair.i) += dEdCN_i;
                dcn_loc(pair.j) += dEdCN_j;

                // Charge-response chain rule (first half): dE_D4/dq_A = -dC6/dq · disp_sum.
                if (do_dEdq) {
                    const Vector& q = m_data->getZetaCharges();
                    const int Zi = atoms[pair.i];
                    const int Zj = atoms[pair.j];
                    const double zeta_i = m_data->getZeta(Zi, q(pair.i));
                    const double zeta_j = m_data->getZeta(Zj, q(pair.j));
                    const double dzeta_i = m_data->getZetaDerivative(Zi, q(pair.i));
                    const double dzeta_j = m_data->getZetaDerivative(Zj, q(pair.j));
                    dq_loc(pair.i) += -pair.C6 * disp_sum * dzeta_i * zeta_j;
                    dq_loc(pair.j) += -pair.C6 * disp_sum * zeta_i * dzeta_j;
                }
            }
        }
        E_part[tid] = Ep;
        if (with_gradient) {
            grad_part[tid] = std::move(g_loc);
            dcn_part[tid] = std::move(dcn_loc);
            dq_part[tid] = std::move(dq_loc);
        }
    };

    if (nthr <= 1) {
        worker(0, 1);
    } else {
        onThreads(nthr, worker);
    }

    // Reduce thread-local partials into the (already zeroed) output accumulators.
    for (int t = 0; t < nthr; ++t) {
        E_total += E_part[t];
        if (with_gradient) {
            gradient_out += grad_part[t];
            dEdCN_out    += dcn_part[t];
            dEdq_out     += dq_part[t];
        }
    }

    return E_total;
}

void D4Evaluator::setPlaces(const std::vector<int>& atoms, const Matrix& geometry_bohr)
{
    const std::vector<int>& refn = m_data->getRefN();
    std::vector<int> sorted(atoms.size());
    std::iota(sorted.begin(), sorted.end(), 0);
    std::stable_sort(sorted.begin(), sorted.end(), [&](int a, int b) { return atoms[a] < atoms[b]; });
    m_elements.clear();
    m_atom_at.clear();
    for (const int a : sorted) {
        const int Z = atoms[a];
        if (Z < 1 || Z > D4ParameterGenerator::MAX_ELEM) continue;   // no reference data: no dispersion
        if (m_elements.empty() || m_elements.back().Z != Z) {
            m_atom_at.resize((m_atom_at.size() + 7) / 8 * 8, -1);
            m_elements.push_back({ static_cast<int>(m_atom_at.size()), 0, Z, Z <= static_cast<int>(refn.size()) ? std::min<int>(refn[Z - 1], D4ParameterGenerator::MAX_REF) : 0 });
        }
        m_atom_at.push_back(a);
        m_elements.back().count = (static_cast<int>(m_atom_at.size()) - m_elements.back().first + 7) / 8 * 8;
    }
    m_atom_at.resize((m_atom_at.size() + 7) / 8 * 8, -1);
    m_xyz_at.setConstant(m_atom_at.size(), 3, 1.0e6);
    for (std::size_t s = 0; s < m_atom_at.size(); ++s)
        if (m_atom_at[s] >= 0) m_xyz_at.row(s) = geometry_bohr.row(m_atom_at[s]);
}

curcuma::d4pair::Kind D4Evaluator::kind(const Element& a, const Element& b) const
{
    const double r4r2 = 3.0 * m_data->getSqrtZr4r2(a.Z) * m_data->getSqrtZr4r2(b.Z), r0 = m_params.a1 * std::sqrt(r4r2) + m_params.a2, r02 = r0 * r0;
    const double cutoff = m_data->pairEvalCutoffBohr();
    return { m_params.s6, m_params.s8 * r4r2, r02 * r02 * r02, r02 * r02 * r02 * r02, cutoff * cutoff };
}

double D4Evaluator::perReferenceEnergy(const std::vector<int>& atoms, const Matrix& geometry_bohr, bool with_gradient, Matrix& gradient, Vector& dEdCN, Vector* dEdq)
{
    constexpr int R = D4ParameterGenerator::MAX_REF, N = D4ParameterGenerator::MAX_ELEM;
    setPlaces(atoms, geometry_bohr);
    const int n = static_cast<int>(m_atom_at.size()), blocks = std::min(n / 8, 64);
    if (n == 0) return 0.0;
    const Vector& q = m_data->getZetaCharges();
    Eigen::MatrixXd W = Eigen::MatrixXd::Zero(n, R), dWq(R, n), dWc(R, n);
    runBlocks(blocks, [&](int b) {
        for (int s = b; s < n; s += blocks) {
            const int a = m_atom_at[s];
            if (a < 0) continue;
            const D4ParameterGenerator::RefW w = m_data->buildAtomRefW(atoms[a], static_cast<std::size_t>(a), q(a), with_gradient, false);
            for (int r = 0; r < R; ++r) { W(s, r) = w.W[r]; dWq(r, s) = w.dWq[r]; dWc(r, s) = w.dWc[r]; }
        }
    });
    const std::vector<double>& c6 = m_data->getC6FlatCache();
    const double *const x = m_xyz_at.data(), *const y = x + n, *const z = y + n;
    std::vector<double> e(n, 0.0);
    runBlocks(blocks, [&](int b) {   // every atom collects its own values over all partners: the same bits for any number of threads
        for (const Element& ei : m_elements)
            for (const Element& ej : m_elements) {
                const curcuma::d4pair::Kind k = kind(ei, ej);
                const double* ref = c6.data() + (static_cast<std::size_t>(ei.Z - 1) * N + ej.Z - 1) * R * R;
                for (int s = ei.first + (b - ei.first % blocks + blocks) % blocks; s < ei.first + ei.count; s += blocks) {
                    const int a = m_atom_at[s];
                    if (a < 0) continue;
                    double u[R] = {}, uq[R] = {}, uc[R] = {}, sum[R], g[3] = {};
                    for (int i = 0; i < ei.refs; ++i)
                        for (int j = 0; j < ej.refs; ++j) {
                            u[j] += W(s, i) * ref[i * R + j];
                            if (with_gradient) { uq[j] += dWq(i, s) * ref[i * R + j]; uc[j] += dWc(i, s) * ref[i * R + j]; }
                        }
                    const double p[3] = { x[s], y[s], z[s] };
                    curcuma::d4pair::gradient(ej.count, ej.refs, x + ej.first, y + ej.first, z + ej.first, p, k, W.data() + ej.first, n, u, sum, g);
                    for (int j = 0; j < ej.refs; ++j) e[s] -= 0.5 * u[j] * sum[j];
                    if (!with_gradient) continue;
                    for (int c = 0; c < 3; ++c) gradient(a, c) += g[c];
                    for (int j = 0; j < ej.refs; ++j) {
                        dEdCN(a) -= uc[j] * sum[j];
                        if (dEdq) (*dEdq)(a) -= uq[j] * sum[j];
                    }
                }
            }
    });
    return std::accumulate(e.begin(), e.end(), 0.0);
}

void D4Evaluator::chargePotential(const std::vector<int>& atoms, const Matrix& geometry_bohr, const Vector& q, Vector& dEdq_out)
{
    assert(m_data != nullptr && m_params.per_reference_charge && q.size() == static_cast<Eigen::Index>(atoms.size()));
    constexpr int R = D4ParameterGenerator::MAX_REF, N = D4ParameterGenerator::MAX_ELEM;
    if (!m_damping_cached) setPlaces(atoms, geometry_bohr);
    const int n = static_cast<int>(m_atom_at.size()), blocks = std::min(n / 8, 64);
    dEdq_out = Vector::Zero(atoms.size());
    if (n == 0) return;
    if (!m_damping_cached) {
        m_damping.resize(n, n);
        const double *const x = m_xyz_at.data(), *const y = x + n, *const z = y + n;
        runBlocks(blocks, [&](int b) {
            for (const Element& ei : m_elements)
                for (const Element& ej : m_elements) {
                    const curcuma::d4pair::Kind k = kind(ei, ej);
                    for (int s = ei.first + (b - ei.first % blocks + blocks) % blocks; s < ei.first + ei.count; s += blocks) {
                        const double p[3] = { x[s], y[s], z[s] };
                        curcuma::d4pair::damping(ej.count, x + ej.first, y + ej.first, z + ej.first, p, k, &m_damping(ej.first, s));
                    }
                }
        });
        m_damping_cached = true;
    }
    Eigen::MatrixXd W = Eigen::MatrixXd::Zero(n, R), dW = Eigen::MatrixXd::Zero(R, n);
    runBlocks(blocks, [&](int b) {
        for (int s = b; s < n; s += blocks) {
            const int a = m_atom_at[s];
            if (a < 0) continue;
            const D4ParameterGenerator::RefW w = m_data->buildAtomRefW(atoms[a], static_cast<std::size_t>(a), q(a), true, false);
            for (int r = 0; r < R; ++r) { W(s, r) = w.W[r]; dW(r, s) = w.dWq[r]; }
        }
    });
    const std::vector<double>& c6 = m_data->getC6FlatCache();
    runBlocks(blocks, [&](int b) {
        for (const Element& ei : m_elements)
            for (int s = ei.first + (b - ei.first % blocks + blocks) % blocks; s < ei.first + ei.count; s += blocks) {
                if (m_atom_at[s] < 0) continue;
                double v = 0.0, sum[R];
                for (const Element& ej : m_elements) {
                    curcuma::d4pair::contract(ej.count, ej.refs, &m_damping(ej.first, s), W.data() + ej.first, n, sum);
                    const double* ref = c6.data() + (static_cast<std::size_t>(ei.Z - 1) * N + ej.Z - 1) * R * R;
                    for (int i = 0; i < ei.refs; ++i) {
                        double t = 0.0;
                        for (int j = 0; j < ej.refs; ++j) t += ref[i * R + j] * sum[j];
                        v -= dW(i, s) * t;
                    }
                }
                dEdq_out(m_atom_at[s]) = v;
            }
    });
}

// Stage T (Claude Generated, Nov 2026): run nblocks work blocks on up to m_threads pool workers. The block
// decomposition is fixed by the caller (independent of the thread count); worker t takes the blocks
// b = t, t + T, ... The caller reduces the per-block accumulators in block order.
void D4Evaluator::runBlocks(int nblocks, const std::function<void(int)>& f)
{
    const int nthr = (m_threads > 1 && nblocks >= 2) ? std::min(m_threads, nblocks) : 1;
    if (nthr <= 1) {
        for (int b = 0; b < nblocks; ++b) f(b);
        return;
    }
    onThreads(nthr, [&](int tid, int T) {
        for (int b = tid; b < nblocks; b += T) f(b);
    });
}

/// worker(t, n) for t = 0 .. n - 1: through setParallel() if given, else on an own pool.
void D4Evaluator::onThreads(int n, const std::function<void(int, int)>& worker)
{
    if (m_parallel) { m_parallel(n, worker); return; }
    if (!m_pool) {
        m_pool = std::make_unique<CxxThreadPool>();
        m_pool->setProgressBar(CxxThreadPool::ProgressBarType::None);
    }
    m_pool->setActiveThreadCount(n);
    std::vector<std::future<void>> fut;
    fut.reserve(n - 1);
    for (int t = 1; t < n; ++t) fut.push_back(m_pool->enqueue(worker, t, n));
    worker(0, n);
    for (auto& f : fut) f.get();
}

// Claude Generated (Nov 2026, WP-PERIODIC-XTB P1): periodic per-reference pair term, see the header.
double D4Evaluator::computeEnergyAndGradientPeriodic(const std::vector<int>& atoms,
                                                     const Matrix& geometry_bohr,
                                                     const PBCUtils::LatticeImageList& images,
                                                     bool with_gradient,
                                                     Matrix& gradient_out,
                                                     Vector& dEdCN_out,
                                                     Vector& dEdq_out,
                                                     bool with_dEdq,
                                                     Eigen::Matrix3d* virial_out)
{
    const int natoms = static_cast<int>(atoms.size());
    if (m_data == nullptr || !m_params.per_reference_charge
        || m_data->getZetaCharges().size() != natoms) {
        CurcumaLogger::error("D4Evaluator::computeEnergyAndGradientPeriodic: needs the per-reference "
                             "charge path and charges of the right length");
        return 0.0;
    }
    const bool do_dEdq = with_gradient && with_dEdq;
    if (with_gradient) {
        gradient_out = Matrix::Zero(natoms, 3);
        dEdCN_out = Vector::Zero(natoms);
        dEdq_out = Vector::Zero(natoms);
    }

    const Vector& q = m_data->getZetaCharges();
    std::vector<D4ParameterGenerator::RefW> refw(natoms);
    for (int a = 0; a < natoms; ++a)
        refw[a] = m_data->buildAtomRefW(atoms[a], static_cast<size_t>(a), q(a), with_gradient, false);
    std::vector<double> sq_r4r2(natoms);
    for (int a = 0; a < natoms; ++a) sq_r4r2[a] = m_data->getSqrtZr4r2(atoms[a]);

    std::vector<double> xyz(3 * natoms);
    for (int i = 0; i < natoms; ++i)
        for (int k = 0; k < 3; ++k) xyz[3 * i + k] = geometry_bohr(i, k);

    const double s6 = m_params.s6, s8 = m_params.s8;
    // Stage T (Claude Generated, Nov 2026): fixed blocks of rows (i % NB == b), one accumulator set per block,
    // reduced in block order -> the same numbers for every thread count (docs/WP-PERIODIC-XTB.md T).
    const int NB = periodicBlockCount(natoms);
    std::vector<double> E_b(NB, 0.0);
    std::vector<Matrix> g_b;
    std::vector<Vector> dcn_b, dq_b;
    if (with_gradient) {
        g_b.assign(NB, Matrix::Zero(natoms, 3));
        dcn_b.assign(NB, Vector::Zero(natoms));
        dq_b.assign(NB, Vector::Zero(natoms));
    }
    // P4 (virial): Xi_ab -= sum over every image pair (incl. self images) of dE/dd_a d_b, d = x_i - x_j - T
    const bool want_vir = with_gradient && virial_out != nullptr;
    std::vector<Eigen::Matrix3d> v_b(want_vir ? NB : 0, Eigen::Matrix3d::Zero());
    Matrix g_dummy;
    Vector v_dummy;
    runBlocks(NB, [&](int blk) {
        // Stage 1 (Nov 2026): energy and virial accumulate in locals and are stored once per block. As elements
        // of E_b / v_b they shared cache lines between the blocks (false sharing: every block ran 2x slower at 8
        // threads). Same operations in the same order, so the same bits.
        double Eb = 0.0;
        Eigen::Matrix3d v_loc = Eigen::Matrix3d::Zero();
        Matrix& gb = with_gradient ? g_b[blk] : g_dummy;
        Vector& dcnb = with_gradient ? dcn_b[blk] : v_dummy;
        Vector& dqb = with_gradient ? dq_b[blk] : v_dummy;
        Eigen::Matrix3d* vb = want_vir ? &v_loc : nullptr;
        for (int i = blk; i < natoms; i += NB) {
        for (int j = 0; j <= i; ++j) {
            const double rrij = 3.0 * sq_r4r2[i] * sq_r4r2[j];   // dftd4 rrij = 3 r4r2_i r4r2_j
            const double r0 = m_params.a1 * std::sqrt(rrij) + m_params.a2;
            const double r0_2 = r0 * r0;
            const double r0_6 = r0_2 * r0_2 * r0_2;
            const double r0_8 = r0_6 * r0_2;
            const D4ParameterGenerator::C6Gfn2 c6g = m_data->contractC6Gfn2(refw[i], refw[j], atoms[i], atoms[j],
                                                                             with_gradient, false);
            const bool same = (i == j);
            PBCUtils::forEachImage(images, &xyz[3 * i], &xyz[3 * j], same,
                [&](double dx, double dy, double dz, double r2) {
                    const double r6 = r2 * r2 * r2;
                    const double r8 = r6 * r2;
                    const double t6 = 1.0 / (r6 + r0_6);
                    const double t8 = 1.0 / (r8 + r0_8);
                    const double edisp = s6 * t6 + s8 * rrij * t8;
                    // dE = -c6 edisp / 2 to i and (i != j) to j
                    Eb += -c6g.c6 * edisp * (same ? 0.5 : 1.0);
                    if (!with_gradient) return;
                    const double d6 = -6.0 * r2 * r2 * t6 * t6;
                    const double d8 = -8.0 * r2 * r2 * r2 * t8 * t8;
                    const double gdisp = s6 * d6 + s8 * rrij * d8;
                    // d = x_i - (x_j + T); dftd4 dG = -c6 gdisp vec, gradient(iat) += dG, gradient(jat) -= dG
                    const double g = -c6g.c6 * gdisp;
                    if (!same) {
                        gb(i, 0) += g * dx; gb(j, 0) -= g * dx;
                        gb(i, 1) += g * dy; gb(j, 1) -= g * dy;
                        gb(i, 2) += g * dz; gb(j, 2) -= g * dz;
                    }
                    if (vb) {
                        const double gw = g * (same ? 0.5 : 1.0);
                        const double d[3] = { dx, dy, dz };
                        for (int a = 0; a < 3; ++a)
                            for (int b2 = 0; b2 < 3; ++b2) (*vb)(a, b2) -= gw * d[a] * d[b2];
                    }
                    // dftd4: dEdcn(iat) -= dc6dcn(iat,jat) edisp; (iat /= jat) dEdcn(jat) -= dc6dcn(jat,iat) edisp
                    dcnb(i) -= c6g.dc6dcni * edisp;
                    if (!same) dcnb(j) -= c6g.dc6dcnj * edisp;
                    if (do_dEdq) {
                        dqb(i) -= c6g.dc6dqi * edisp;
                        if (!same) dqb(j) -= c6g.dc6dqj * edisp;
                    }
                });
        }
        }
        E_b[blk] = Eb;
        if (want_vir) v_b[blk] = v_loc;
    });
    double E_total = 0.0;
    for (int blk = 0; blk < NB; ++blk) {
        E_total += E_b[blk];
        if (with_gradient) {
            gradient_out += g_b[blk];
            dEdCN_out += dcn_b[blk];
            dEdq_out += dq_b[blk];
        }
        if (want_vir) *virial_out += v_b[blk];
    }
    return E_total;
}

// triple_scale: distribute a triple energy to atomwise energies (dftd4 atm.f90).
static inline double atm_triple_scale(int ii, int jj, int kk)
{
    if (ii == jj) {
        return (ii == kk) ? (1.0 / 6.0) : 0.5;   // ii'i" -> 1/6 ; ii'j -> 1/2
    }
    return (ii != kk && jj != kk) ? 1.0 : 0.5;    // ijk -> 1 ; ijj'/iji' -> 1/2
}

/// Atoms along a Z curve through cells of 3 Bohr: consecutive atoms are close to each other. Claude Generated (Dec 2026).
static std::vector<int> spatialOrder(const Matrix& xyz)
{
    const int n = static_cast<int>(xyz.rows());
    const Eigen::RowVector3d low = xyz.leftCols(3).colwise().minCoeff();
    std::vector<std::pair<unsigned long long, int>> key(n);
    for (int a = 0; a < n; ++a) {
        unsigned long long k = 0;
        for (int c = 0; c < 3; ++c) {
            const unsigned long long cell = static_cast<unsigned long long>(std::min((xyz(a, c) - low(c)) / 3.0, 1048575.0));
            for (int bit = 0; bit < 20; ++bit) k |= (cell >> bit & 1ull) << (3 * bit + c);
        }
        key[a] = { k, a };
    }
    std::sort(key.begin(), key.end());
    std::vector<int> order(n);
    for (int a = 0; a < n; ++a) order[a] = key[a].second;
    return order;
}

double D4Evaluator::computeATM(const std::vector<int>& atoms_in,
                               const Matrix& geometry_in,
                               bool with_gradient,
                               Matrix& gradient_out,
                               Vector& dEdCN_out,
                               double cutoff_bohr)
{
    if (std::abs(m_params.s9) < 1e-300 || m_data == nullptr) return 0.0;
    const int nat = static_cast<int>(atoms_in.size());
    if (nat < 3) return 0.0;
    // setFastPow: the triples in the order of spatialOrder(), so that blocks of 16 neighbours are inside or outside the cutoff together
    std::vector<int> order, atoms_sorted;
    Matrix geometry_sorted, gradient_sorted;
    Vector dcn_sorted;
    if (m_fast_pow) {
        order = spatialOrder(geometry_in);
        atoms_sorted.resize(nat);
        geometry_sorted.resize(nat, 3);
        for (int a = 0; a < nat; ++a) { atoms_sorted[a] = atoms_in[order[a]]; geometry_sorted.row(a) = geometry_in.row(order[a]); }
        gradient_sorted = Matrix::Zero(nat, 3);
        dcn_sorted = Vector::Zero(nat);
    }
    const std::vector<int>& atoms = m_fast_pow ? atoms_sorted : atoms_in;
    const Matrix& geometry_bohr = m_fast_pow ? geometry_sorted : geometry_in;
    Matrix& gradient_sum = m_fast_pow ? gradient_sorted : gradient_out;
    Vector& dcn_sum = m_fast_pow ? dcn_sorted : dEdCN_out;

    const double s9  = m_params.s9;
    const double a1  = m_params.a1;
    const double a2  = m_params.a2;
    const double alp = m_params.alpha;
    const double cutoff2 = cutoff_bohr * cutoff_bohr;
    const double eps = std::numeric_limits<double>::epsilon();

    // q=0 (CN-only) reference C6 + dC6/dCN, exactly as dftd4 get_dispersion_nonsc
    // (weight_references at qat=0). c6[a][b] symmetric; dc6dcn[a][b] = dC6(a,b)/dCN_a.
    // AP2 perf (Claude Generated, 2026-06): hoist the per-atom q=0 reference weights out
    // of the N²/2 fill loop (each was rebuilt ~N times by weightedC6Gfn2); bit-identical.
    using atm_clock = std::chrono::steady_clock;   // verbosity-3 split of the ATM time (Nov 2026)
    const auto t_atm0 = atm_clock::now();
    const bool fast_pow = m_fast_pow;   // setFastPow, see below
    Matrix c6;
    Matrix dc6dcn;
    // dc6dcnT(b, a) = dc6dcn(a, b) (Nov 26, 2026): the triple loop reads every pair quantity along the rows of
    // iat and jat (c6 is symmetric bit for bit, both entries are the same g.c6), so the k index runs along a
    // row in ascending order instead of down a column of a 16 MB matrix. Measured on peo201 without a timing
    // effect of its own (n = 1); kept because the measured build contains it. Candidate for removal.
    Matrix dc6dcnT;
    // setFastPow, -xtb.fast_cpu lever atm (Claude Generated Nov 27, 2026; GFN2 default since Nov 30, 2026): the damping power factorises,
    // (r0/r)^(alpha/3) = prod over the three pairs of (r0_ab/r_ab)^(alpha/3), with r0 = r0ij r0ik r0jk and
    // r = rij rik rjk. One std::pow per neighbour pair (pw_pair) instead of one per triple; the product of three
    // table entries differs from the direct pow at rounding level.
    // The pair (a, b) is entry a nat + b of one table, b <= a only. Up to 512 MB it is kept for the next geometry: new pages cost more than the values.
    curcuma::atm::Pair* pairs = nullptr;
    if (fast_pow) {
        const std::size_t size = static_cast<std::size_t>(nat) * nat;
        if (m_atm_pairs_size < size) {
            m_atm_pairs.reset();
            m_atm_pairs.reset(static_cast<curcuma::atm::Pair*>(::operator new(size * sizeof(curcuma::atm::Pair), std::align_val_t(64))));
            m_atm_pairs_size = size;
        }
        pairs = m_atm_pairs.get();
    } else {
        c6 = Matrix::Zero(nat, nat);
        if (with_gradient) { dc6dcn = Matrix::Zero(nat, nat); dc6dcnT = Matrix::Zero(nat, nat); }
    }
    std::vector<D4ParameterGenerator::RefW> refw0(nat);
    for (int a = 0; a < nat; ++a)
        refw0[a] = m_data->buildAtomRefW(atoms[a], static_cast<size_t>(fast_pow ? order[a] : a),
                                         /*q=*/0.0, with_gradient, false);

    // Per-element r4r2 (dftd4 r4r2[Z] == curcuma getSqrtZr4r2(Z)).
    std::vector<double> r4r2(nat);
    for (int a = 0; a < nat; ++a) r4r2[a] = m_data->getSqrtZr4r2(atoms[a]);

    double E_atm = 0.0;

    // Per-iat triple work, factored so the serial path stays bit-identical and the
    // O(N^3) outer atom loop can fan out over private accumulators (Claude Generated,
    // 2026-06, ATM threading). Const reads (c6/dc6dcn/r4r2/geometry) → thread-safe;
    // writes go to the passed-in E / grad / dcn. Loops iat >= jat >= kat, degenerate
    // triples self-skip via r2 < eps. Mirrors dftd4 atm.f90 exactly.
    // Claude Generated (Sep 2026): neighbour lists for the O(N^3) triple loop. Only triples whose
    // three distances are all inside the cutoff contribute, so j and k can be taken from the
    // neighbours of i instead of from all atoms below it - the dense loop spends its time on
    // distance tests that fail (1410 atoms: 467 M triples visited, a few million kept). The lists
    // are sorted ascending and scanned in the same order as the dense loop, so the triple set and
    // the accumulation order - and therefore the result - are unchanged. This is what the CUDA
    // kernel k_d4_atm_nl already does.
    const auto t_atm1 = atm_clock::now();
    std::vector<std::vector<int>> nb(nat);
    auto fillNeighbours = [&](int iat) {
        const Eigen::Vector3d ri = geometry_bohr.row(iat);
        auto& list = nb[iat];
        for (int jat = 0; jat < iat; ++jat) {
            const double r2 = (geometry_bohr.row(jat).transpose() - ri).squaredNorm();
            if (r2 <= cutoff2 && r2 >= eps) list.push_back(jat);
        }
    };

    // Claude Generated (Nov 26, 2026): C6 and dC6/dCN only for the neighbour pairs (b in nb[a], b < a). The
    // triple loop reads c6/dc6dcn only for pairs inside the cutoff, which are exactly these (the distance
    // tests there and here are the same expressions), so the other entries stay zero unread. Every entry
    // is computed by the same call with the same arguments as the former dense N^2/2 fill, so the values
    // are bit-identical; rows a write disjoint entries (a,b) and (b,a), so the fill runs on the pool.
    // peo201 (1410 atoms, 25 Bohr): 340k of 994k pairs.
    auto fillC6 = [&](int a) {
        fillNeighbours(a);
        curcuma::atm::Pair* const row = fast_pow ? pairs + static_cast<std::size_t>(a) * nat : nullptr;
        if (fast_pow) std::fill_n(row, a + 1, curcuma::atm::Pair {});
        for (const int b : nb[a]) {
            if (fast_pow) {
                const double rab = (geometry_bohr.row(a) - geometry_bohr.row(b)).norm();
                const double r0ab = a1 * std::sqrt(3.0 * m_data->getSqrtZr4r2(atoms[a]) * m_data->getSqrtZr4r2(atoms[b])) + a2;
                row[b].pw = static_cast<float>(std::pow(r0ab / rab, alp / 3.0));
                row[b].inv = static_cast<float>(1.0 / rab);
            }
            const D4ParameterGenerator::C6Gfn2 g = m_data->contractC6Gfn2(
                refw0[a], refw0[b], atoms[a], atoms[b], with_gradient, false);
            if (fast_pow) {   // tables of curcuma::atm::triples, b < a only
                const double scale = g.c6 != 0.0 ? 1.0 / g.c6 : 0.0;
                row[b].s = static_cast<float>(std::sqrt(std::abs(g.c6)));
                if (with_gradient) {
                    row[b].own = static_cast<float>(g.dc6dcni * scale);
                    row[b].other = static_cast<float>(g.dc6dcnj * scale);
                }
                continue;
            }
            c6(a, b) = g.c6;
            c6(b, a) = g.c6;
            if (with_gradient) {
                dc6dcn(a, b) = g.dc6dcni;   // dC6(a,b)/dCN_a
                dc6dcn(b, a) = g.dc6dcnj;   // dC6(a,b)/dCN_b
                dc6dcnT(b, a) = g.dc6dcni;
                dc6dcnT(a, b) = g.dc6dcnj;
            }
        }
    };
    {
        const int NBc = std::min(nat, 64);   // fixed blocks a % NBc == blk; no reduction, so any order
        runBlocks(NBc, [&](int blk) { for (int a = blk; a < nat; a += NBc) fillC6(a); });
    }

    const auto t_atm2 = atm_clock::now();
    if (CurcumaLogger::get_verbosity() >= 3) {
        size_t tot = 0;
        for (const auto& l : nb) tot += l.size();
        CurcumaLogger::info_fmt("D4 ATM: cutoff {:.1f} Bohr, {:.1f} neighbours per atom on average "
                                "({} of {} ordered pairs)", cutoff_bohr,
                                2.0 * static_cast<double>(tot) / nat, tot,
                                static_cast<size_t>(nat) * (nat - 1) / 2);
    }

    // Claude Generated (Sep 2026): r0_ij = a1*sqrt(3*r4r2_i*r4r2_j) + a2 factorises into per-atom
    // values, so the three square roots the inner loop used to take per triple become two
    // multiplications: sqrt(3*r4r2_i*r4r2_j) = sqrt(3)*sqrt(r4r2_i)*sqrt(r4r2_j).
    std::vector<double> r4r2_sqrt(nat);
    for (int i = 0; i < nat; ++i) r4r2_sqrt[i] = std::sqrt(r4r2[i]);
    const double sqrt3 = std::sqrt(3.0);

    auto processIat = [&](int iat, double& E, Matrix& grad, Vector& dcn) {
        const Eigen::Vector3d ri = geometry_bohr.row(iat);
        const auto& nbi = nb[iat];
        const double si = sqrt3 * r4r2_sqrt[iat];
        for (size_t jj = 0; jj < nbi.size(); ++jj) {
            const int jat = nbi[jj];
            const double c6ij = c6(iat, jat);
            const double r0ij = a1 * si * r4r2_sqrt[jat] + a2;
            const Eigen::Vector3d rj = geometry_bohr.row(jat);
            const Eigen::Vector3d vij = rj - ri;
            const double r2ij = vij.squaredNorm();
            if (r2ij > cutoff2 || r2ij < eps) continue;
            // Claude Generated (Nov 26, 2026): kk == jj is k == j (r_jk = 0, skipped below anyway), and the
            // distance tests now come before the C6/R0 products, which the rejected triples never used.
            for (size_t kk = 0; kk < jj; ++kk) {
                const int kat = nbi[kk];
                const Eigen::Vector3d rk = geometry_bohr.row(kat);
                const Eigen::Vector3d vik = rk - ri;
                const double r2ik = vik.squaredNorm();
                if (r2ik > cutoff2 || r2ik < eps) continue;
                const Eigen::Vector3d vjk = rk - rj;
                const double r2jk = vjk.squaredNorm();
                if (r2jk > cutoff2 || r2jk < eps) continue;

                const double c6ik = c6(iat, kat);
                const double c6jk = c6(jat, kat);
                const double c9 = -s9 * std::sqrt(std::abs(c6ij * c6ik * c6jk));
                const double r0ik = a1 * si * r4r2_sqrt[kat] + a2;
                const double r0jk = a1 * sqrt3 * r4r2_sqrt[jat] * r4r2_sqrt[kat] + a2;
                const double r0 = r0ij * r0ik * r0jk;
                const double triple = atm_triple_scale(iat, jat, kat);

                const double r2 = r2ij * r2ik * r2jk;
                const double r1 = std::sqrt(r2);
                const double r3 = r2 * r1;
                const double r5 = r3 * r2;

                const double pw = std::pow(r0 / r1, alp / 3.0);   // energy and gradient
                const double fdmp = 1.0 / (1.0 + 6.0 * pw);
                const double ang = 0.375 * (r2ij + r2jk - r2ik) * (r2ij - r2jk + r2ik)
                                       * (-r2ij + r2jk + r2ik) / r5
                                 + 1.0 / r3;
                const double rr = ang * fdmp;
                const double dE = rr * c9 * triple;
                E -= dE;   // energy[iat,jat,kat] each -= dE/3

                if (with_gradient) {
                    const double dfdmp = -2.0 * alp * pw * fdmp * fdmp;

                    double dang = -0.375 * (r2ij*r2ij*r2ij + r2ij*r2ij*(r2jk + r2ik)
                                  + r2ij*(3.0*r2jk*r2jk + 2.0*r2jk*r2ik + 3.0*r2ik*r2ik)
                                  - 5.0*(r2jk - r2ik)*(r2jk - r2ik)*(r2jk + r2ik)) / r5;
                    const Eigen::Vector3d dGij = c9 * (-dang*fdmp + ang*dfdmp) / r2ij * vij;

                    dang = -0.375 * (r2ik*r2ik*r2ik + r2ik*r2ik*(r2jk + r2ij)
                           + r2ik*(3.0*r2jk*r2jk + 2.0*r2jk*r2ij + 3.0*r2ij*r2ij)
                           - 5.0*(r2jk - r2ij)*(r2jk - r2ij)*(r2jk + r2ij)) / r5;
                    const Eigen::Vector3d dGik = c9 * (-dang*fdmp + ang*dfdmp) / r2ik * vik;

                    dang = -0.375 * (r2jk*r2jk*r2jk + r2jk*r2jk*(r2ik + r2ij)
                           + r2jk*(3.0*r2ik*r2ik + 2.0*r2ik*r2ij + 3.0*r2ij*r2ij)
                           - 5.0*(r2ik - r2ij)*(r2ik - r2ij)*(r2ik + r2ij)) / r5;
                    const Eigen::Vector3d dGjk = c9 * (-dang*fdmp + ang*dfdmp) / r2jk * vjk;

                    // dftd4 gradient signs (atm.f90:329-331). Note vij=rj-ri here
                    // matches dftd4 (xyz[jat]-xyz[iat]); gradient() is dE/dxyz.
                    grad.row(iat) -= (dGij + dGik).transpose();
                    grad.row(jat) += (dGij - dGjk).transpose();
                    grad.row(kat) += (dGik + dGjk).transpose();

                    // CN chain rule (atm.f90:339-344): folded into dEdCN_out, which
                    // the caller contracts with this CN's own dCN/dx.
                    dcn(iat) -= dE * 0.5 * (dc6dcn(iat, jat) / c6ij + dc6dcn(iat, kat) / c6ik);
                    dcn(jat) -= dE * 0.5 * (dc6dcn(jat, iat) / c6ij + dc6dcn(jat, kat) / c6jk);
                    dcn(kat) -= dE * 0.5 * (dc6dcnT(iat, kat) / c6ik + dc6dcnT(jat, kat) / c6jk);
                }
            }
        }
    };  // processIat

    // setFastPow: the same triples 16 at a time in FP32 (d4_atm_kernel.h), everything about the neighbours k of iat in arrays of their
    // order, the values of the pairs (jat, k) from row jat of the table. Claude Generated (Dec 2026).
    auto processIatFast = [&](int iat, double& E, Matrix& grad, Vector& dcn) {
        const auto& nbi = nb[iat];
        const int n = static_cast<int>(nbi.size()), len = (n + 15) / 16 * 16;
        if (n < 2) return;
        static thread_local std::vector<float> space;
        space.assign(static_cast<std::size_t>(len) * 13, 0.0f);
        float* c[13];
        for (int m = 0; m < 13; ++m) c[m] = space.data() + static_cast<std::size_t>(m) * len;
        const curcuma::atm::Pair* const own = pairs + static_cast<std::size_t>(iat) * nat;
        for (int k = 0; k < n; ++k) {
            const int a = nbi[k];
            const double x = geometry_bohr(a, 0) - geometry_bohr(iat, 0), y = geometry_bohr(a, 1) - geometry_bohr(iat, 1), z = geometry_bohr(a, 2) - geometry_bohr(iat, 2);
            const curcuma::atm::Pair& p = own[a];
            const float v[9] = { static_cast<float>(x), static_cast<float>(y), static_cast<float>(z), static_cast<float>(x * x + y * y + z * z), p.s, p.pw, p.inv, p.own, p.other };
            for (int m = 0; m < 9; ++m) c[m][k] = v[m];
        }
        const curcuma::atm::Row ik { c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7], c[8] };
        float* const g[4] = { c[9], c[10], c[11], c[12] };
        double dcn_i = 0.0;
        for (int j = 1; j < n; ++j) {
            const float d[4] = { c[0][j], c[1][j], c[2][j], c[3][j] };
            double gj[4] = {};
            E += curcuma::atm::triples(j, ik, nbi.data(), pairs + static_cast<std::size_t>(nbi[j]) * nat, own[nbi[j]], static_cast<float>(s9), d,
                static_cast<float>(alp), g, gj, &dcn_i);
            for (int m = 0; m < 4; ++m) g[m][j] += static_cast<float>(gj[m]);
        }
        if (!with_gradient) return;
        for (int k = 0; k < n; ++k) {
            for (int m = 0; m < 3; ++m) { grad(nbi[k], m) += g[m][k]; grad(iat, m) -= g[m][k]; }
            dcn(nbi[k]) += g[3][k];
        }
        dcn(iat) += dcn_i;
    };
    const auto process = [&](int iat, double& E, Matrix& grad, Vector& dcn) {
        if (fast_pow) processIatFast(iat, E, grad, dcn); else processIat(iat, E, grad, dcn);
    };

    // The O(N^3) outer atom loop fans out over the gated intra-thread budget with the
    // same private-partial reduction as the 2-body loop (bit-identical up to FP
    // reassociation). The serial path (nthr=1) writes the outputs directly so it stays
    // byte-for-byte unchanged. m_threads is pre-gated by the caller (effectiveIntraThreads).
    const int nthr = (m_threads > 1 && nat >= 4 * m_threads) ? m_threads : 1;
    if (CurcumaLogger::get_verbosity() >= 3)
        CurcumaLogger::info_fmt("D4 ATM: {} atoms on {} threads (m_threads = {})", nat, nthr, m_threads);
    if (nthr <= 1) {
        for (int iat = 0; iat < nat; ++iat)
            process(iat, E_atm, gradient_sum, dcn_sum);
    } else {
        std::vector<double> E_part(nthr, 0.0);
        std::vector<Matrix> grad_part(nthr);
        std::vector<Vector> dcn_part(nthr);
        // Claude Generated (Nov 26, 2026): each worker allocates and zeroes its own accumulators and keeps the
        // energy in a local double, stored once at the end. With the accumulators allocated back to back by the
        // calling thread and the energy in E_part[tid] (one cache line for all threads), the triple loop ran only
        // 4.6x faster on 16 threads than on one (peo201: 1190 -> 256 ms); a build that merely shifted the heap
        // layout ran it in 90 ms. Same operations in the same order per thread, so the same bits.
        auto worker = [&](int tid, int T) {
            Matrix g_loc = Matrix::Zero(nat, 3);
            Vector d_loc = Vector::Zero(nat);
            double E_loc = 0.0;
            for (int iat = tid; iat < nat; iat += T)
                process(iat, E_loc, g_loc, d_loc);
            E_part[tid] = E_loc;
            grad_part[tid] = std::move(g_loc);
            dcn_part[tid] = std::move(d_loc);
        };
        onThreads(nthr, worker);
        for (int t = 0; t < nthr; ++t) {
            E_atm += E_part[t];
            if (with_gradient) {
                gradient_sum += grad_part[t];
                dcn_sum      += dcn_part[t];
            }
        }
    }
    if (m_atm_pairs_size * sizeof(curcuma::atm::Pair) > (std::size_t(512) << 20)) { m_atm_pairs.reset(); m_atm_pairs_size = 0; }
    if (fast_pow && with_gradient)
        for (int a = 0; a < nat; ++a) { gradient_out.row(order[a]) += gradient_sorted.row(a); dEdCN_out(order[a]) += dcn_sorted(a); }
    if (CurcumaLogger::get_verbosity() >= 3) {
        const auto t_atm3 = atm_clock::now();
        auto ms = [](auto a, auto b) { return std::chrono::duration<double, std::milli>(b - a).count(); };
        CurcumaLogger::info_fmt("D4 ATM split: setup {:.2f} ms, neighbour lists and C6 {:.2f} ms, triples {:.2f} ms",
                                ms(t_atm0, t_atm1), ms(t_atm1, t_atm2), ms(t_atm2, t_atm3));
    }

    return E_atm;
}

double D4Evaluator::atmImages(const Matrix& c6, const Matrix& dc6dcn, const std::vector<double>& r4r2, const std::vector<double>& xyz,
    const PBCUtils::LatticeImageList& images, Matrix& gradient_out, Vector& dEdCN_out, Eigen::Matrix3d* virial_out)
{
    const int nat = static_cast<int>(c6.rows()), NB = periodicBlockCount(nat);
    const double a1 = m_params.a1, a2 = m_params.a2;
    // tables of the pairs of atoms, row a: sqrt|c6|, r0^(16/3), dC6/dCN_a / C6 and dC6/dCN_b / C6
    using Table = Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
    Table s(nat, nat), r0p(nat, nat), own(nat, nat), other(nat, nat);
    runBlocks(NB, [&](int blk) {
        for (int a = blk; a < nat; a += NB)
            for (int b = 0; b < nat; ++b) {
                s(a, b) = static_cast<float>(std::sqrt(std::abs(c6(a, b))));
                r0p(a, b) = static_cast<float>(std::pow(a1 * std::sqrt(3.0 * r4r2[a] * r4r2[b]) + a2, 16.0 / 3.0));
                own(a, b) = static_cast<float>(dc6dcn(a, b) / c6(a, b));
                other(a, b) = static_cast<float>(dc6dcn(b, a) / c6(a, b));
            }
    });
    std::vector<double> E_b(NB, 0.0);
    std::vector<Matrix> g_b(NB);            // nat x 4: gradient and dE/dCN
    std::vector<std::array<double, 6>> v_b(NB, std::array<double, 6> {});
    runBlocks(NB, [&](int blk) {
        double energy = 0.0;
        std::array<double, 6> vir {};
        Matrix out = Matrix::Zero(nat, 4);
        std::vector<int> atom, partner, first;      // atom of every image; the atoms j <= i with images and where these start
        std::vector<float> data;
        std::vector<double> r;
        for (int i = blk; i < nat; i += NB) {
            atom.clear(); partner.clear(); first.clear(); r.clear();
            for (int j = 0; j <= i; ++j) {
                const std::size_t before = atom.size();
                PBCUtils::forEachImage(images, &xyz[3 * i], &xyz[3 * j], i == j,
                    [&](double dx, double dy, double dz, double r2) { atom.push_back(j); r.insert(r.end(), { -dx, -dy, -dz, r2 }); });
                if (atom.size() != before) { partner.push_back(j); first.push_back(static_cast<int>(before)); }
            }
            const int n = static_cast<int>(atom.size()), N = (n + 15) / 16 * 16;
            first.push_back(n);
            data.assign(static_cast<std::size_t>(17) * N, 0.0f);
            float* p[17];
            for (int q = 0; q < 17; ++q) p[q] = data.data() + static_cast<std::size_t>(q) * N;
            for (int k = 0; k < n; ++k) {
                const double* v = &r[4 * static_cast<std::size_t>(k)];
                const int b = atom[k];
                for (int q = 0; q < 4; ++q) p[q][k] = static_cast<float>(v[q]);
                p[4][k] = s(i, b);
                p[5][k] = static_cast<float>(r0p(i, b) * std::pow(v[3], -8.0 / 3.0));
                p[6][k] = static_cast<float>(1.0 / std::sqrt(v[3]));
                p[7][k] = own(i, b);
                p[8][k] = other(i, b);
            }
            const curcuma::atm::Row ik { p[0], p[1], p[2], p[3], p[4], p[5], p[6], p[7], p[8] };
            const curcuma::atm::Images jk { p[9], p[10], p[11], p[12] };
            float* const g[4] = { p[13], p[14], p[15], p[16] };
            double sum[4] = {};                     // of the atoms j and k, atom i gets the negative
            for (std::size_t a = 0; a < partner.size(); ++a) {
                const int j = partner[a], m = first[a + 1];
                for (int k = 0; k < m; ++k) {
                    const int b = atom[k];
                    p[9][k] = s(j, b) * static_cast<float>(atm_triple_scale(i, j, b));
                    p[10][k] = r0p(j, b);
                    p[11][k] = own(j, b);
                    p[12][k] = other(j, b);
                }
                std::fill(p[9] + m, p[9] + (m + 15) / 16 * 16, 0.0f);
                double gj[4] = {}, dcn_i = 0.0;
                for (int q = first[a]; q < m; ++q) {
                    curcuma::atm::Pair ij {};
                    ij.s = p[4][q]; ij.pw = p[5][q]; ij.inv = p[6][q]; ij.own = p[7][q]; ij.other = p[8][q];
                    const float d[4] = { p[0][q], p[1][q], p[2][q], p[3][q] };
                    energy += curcuma::atm::imageTriples(m, ik, jk, ij, static_cast<float>(m_params.s9), d, static_cast<float>(images.cutoff2), g, gj, &dcn_i,
                        virial_out ? vir.data() : nullptr);
                }
                for (int c = 0; c < 3; ++c) { out(j, c) += gj[c]; sum[c] += gj[c]; }
                out(j, 3) += gj[3];
                out(i, 3) += dcn_i;
            }
            for (int c = 0; c < 4; ++c)
                for (int k = 0; k < n; ++k) { out(atom[k], c) += g[c][k]; sum[c] += g[c][k]; }
            for (int c = 0; c < 3; ++c) out(i, c) -= sum[c];
        }
        E_b[blk] = energy;
        g_b[blk] = std::move(out);
        v_b[blk] = vir;
    });
    double E = 0.0;
    for (int blk = 0; blk < NB; ++blk) {
        E += E_b[blk];
        gradient_out += g_b[blk].leftCols(3);
        dEdCN_out += g_b[blk].col(3);
        if (virial_out) {
            static const int ia[6] = { 0, 0, 0, 1, 1, 2 }, ib[6] = { 0, 1, 2, 1, 2, 2 };
            for (int q = 0; q < 6; ++q) {
                (*virial_out)(ia[q], ib[q]) += v_b[blk][q];
                if (ia[q] != ib[q]) (*virial_out)(ib[q], ia[q]) += v_b[blk][q];
            }
        }
    }
    return E;
}

// Claude Generated (Nov 2026, WP-PERIODIC-XTB P1): periodic ATM, dftd4 damping/atm.f90 with `trans`.
double D4Evaluator::computeATMPeriodic(const std::vector<int>& atoms,
                                       const Matrix& geometry_bohr,
                                       const PBCUtils::LatticeImageList& images,
                                       bool with_gradient,
                                       Matrix& gradient_out,
                                       Vector& dEdCN_out,
                                       Eigen::Matrix3d* virial_out)
{
    if (std::abs(m_params.s9) < 1e-300 || m_data == nullptr) return 0.0;
    const int nat = static_cast<int>(atoms.size());
    if (nat < 1) return 0.0;
    const double s9 = m_params.s9, a1 = m_params.a1, a2 = m_params.a2, alp = m_params.alpha;
    const double cutoff2 = images.cutoff2;
    const double eps = std::numeric_limits<double>::epsilon();

    // q = 0 reference C6 and dC6/dCN exactly as computeATM (dftd4 get_dispersion_nonsc).
    // Stage 1 of the CPU threading pass (Claude Generated, Nov 2026): the reference weights and the C6 matrix
    // were serial (O(N^2) contractions). Both are now filled on the fixed row blocks: every element is written
    // once by a pure function of its own atoms, so the matrices are bitwise the serial ones for every thread count.
    const auto t_setup0 = std::chrono::steady_clock::now();
    Matrix c6 = Matrix::Zero(nat, nat);
    Matrix dc6dcn;
    if (with_gradient) dc6dcn = Matrix::Zero(nat, nat);
    std::vector<D4ParameterGenerator::RefW> refw0(nat);
    const int NB = periodicBlockCount(nat);
    runBlocks(NB, [&](int blk) {
        for (int a = blk; a < nat; a += NB)
            refw0[a] = m_data->buildAtomRefW(atoms[a], static_cast<size_t>(a), 0.0, with_gradient, false);
    });
    // row a writes (a, b) and (b, a) for b <= a: disjoint between rows
    runBlocks(NB, [&](int blk) {
        for (int a = blk; a < nat; a += NB)
            for (int b = 0; b <= a; ++b) {
                D4ParameterGenerator::C6Gfn2 g = m_data->contractC6Gfn2(refw0[a], refw0[b], atoms[a], atoms[b],
                                                                         with_gradient, false);
                c6(a, b) = g.c6;
                c6(b, a) = g.c6;
                if (with_gradient) {
                    dc6dcn(a, b) = g.dc6dcni;
                    dc6dcn(b, a) = g.dc6dcnj;
                }
            }
    });
    m_last_atm_setup_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_setup0).count();
    std::vector<double> r4r2(nat);
    for (int a = 0; a < nat; ++a) r4r2[a] = m_data->getSqrtZr4r2(atoms[a]);
    if (with_gradient) {
        if (gradient_out.rows() != nat || gradient_out.cols() != 3) gradient_out = Matrix::Zero(nat, 3);
        if (dEdCN_out.size() != nat) dEdCN_out = Vector::Zero(nat);
    }

    std::vector<double> xyz(3 * nat);
    for (int i = 0; i < nat; ++i)
        for (int k = 0; k < 3; ++k) xyz[3 * i + k] = geometry_bohr(i, k);

    if (m_fast_pow && with_gradient && alp == 16.0) return atmImages(c6, dc6dcn, r4r2, xyz, images, gradient_out, dEdCN_out, virial_out);

    // Images of j and k relative to i within the cutoff: vij = (x_j + T) - x_i = -(d of forEachImage).
    struct Img { double v[3]; double r2; };
    // Stage T (Claude Generated, Nov 2026): fixed row blocks with per-block accumulators, reduced in block order
    // (thread-count independent result), per-block image buffers.
    std::vector<double> E_b(NB, 0.0);
    std::vector<Matrix> g_b;
    std::vector<Vector> dcn_b;
    if (with_gradient) {
        g_b.assign(NB, Matrix::Zero(nat, 3));
        dcn_b.assign(NB, Vector::Zero(nat));
    }
    const bool want_vir = with_gradient && virial_out != nullptr;
    std::vector<Eigen::Matrix3d> v_b(want_vir ? NB : 0, Eigen::Matrix3d::Zero());
    Matrix g_dummy;
    Vector v_dummy;
    runBlocks(NB, [&](int blk) {
        // Stage 1 (Nov 2026): energy and virial in block-local accumulators, stored once at the end (as elements
        // of E_b / v_b they shared cache lines between blocks: false sharing, each block ~2x slower at 8 threads).
        double Eb = 0.0;
        Eigen::Matrix3d v_loc = Eigen::Matrix3d::Zero();
        Matrix& gb = with_gradient ? g_b[blk] : g_dummy;
        Vector& dcnb = with_gradient ? dcn_b[blk] : v_dummy;
        Eigen::Matrix3d* vb = want_vir ? &v_loc : nullptr;
        // Stage 1 (Nov 2026): the partner images live in one flat buffer per block (offsets per partner) instead
        // of one heap vector per (iat, jat); same partners, same image order.
        std::vector<int> nb_idx;                 // atoms jat <= iat with at least one image within the cutoff
        std::vector<size_t> nb_off;              // their images: flat[nb_off[a] .. nb_off[a + 1])
        std::vector<Img> flat;
        for (int iat = blk; iat < nat; iat += NB) {
        // Stage T: the images of every partner are collected once per iat (O(N) per atom) instead of once per
        // (iat, jat, kat) triple; the triple loop then runs over the partners only. Same (iat, jat, kat) order and
        // the same image order as the plain loop, so the sums are bitwise unchanged.
        nb_idx.clear();
        nb_off.clear();
        flat.clear();
        nb_off.push_back(0);
        for (int jat = 0; jat <= iat; ++jat) {
            const size_t before = flat.size();
            PBCUtils::forEachImage(images, &xyz[3 * iat], &xyz[3 * jat], iat == jat,
                [&](double dx, double dy, double dz, double r2) { flat.push_back({ { -dx, -dy, -dz }, r2 }); });
            if (flat.size() == before) continue;
            nb_idx.push_back(jat);
            nb_off.push_back(flat.size());
        }
        for (size_t a = 0; a < nb_idx.size(); ++a) {
            const int jat = nb_idx[a];
            const Img* ja_begin = flat.data() + nb_off[a];
            const Img* ja_end = flat.data() + nb_off[a + 1];
            const double c6ij = c6(jat, iat);
            const double r0ij = a1 * std::sqrt(3.0 * r4r2[jat] * r4r2[iat]) + a2;
            for (size_t b = 0; b <= a; ++b) {
                const int kat = nb_idx[b];
                const Img* k_begin = flat.data() + nb_off[b];
                const Img* k_end = flat.data() + nb_off[b + 1];
                const double c6ik = c6(kat, iat);
                const double c6jk = c6(kat, jat);
                const double c9 = -s9 * std::sqrt(std::abs(c6ij * c6ik * c6jk));
                const double r0ik = a1 * std::sqrt(3.0 * r4r2[kat] * r4r2[iat]) + a2;
                const double r0jk = a1 * std::sqrt(3.0 * r4r2[kat] * r4r2[jat]) + a2;
                const double r0 = r0ij * r0ik * r0jk;
                const double triple = atm_triple_scale(iat, jat, kat);
                // Stage 1: the dC6/dCN ratios of the triple, hoisted out of the image loops (same expressions)
                double fcn_i = 0.0, fcn_j = 0.0, fcn_k = 0.0;
                if (with_gradient) {
                    fcn_i = dc6dcn(iat, jat) / c6ij + dc6dcn(iat, kat) / c6ik;
                    fcn_j = dc6dcn(jat, iat) / c6ij + dc6dcn(jat, kat) / c6jk;
                    fcn_k = dc6dcn(kat, iat) / c6ik + dc6dcn(kat, jat) / c6jk;
                }
                for (const Img* Jp = ja_begin; Jp != ja_end; ++Jp) {
                    const Img& J = *Jp;
                    const double r2ij = J.r2;
                    for (const Img* Kp = k_begin; Kp != k_end; ++Kp) {
                        const Img& K = *Kp;
                        const double r2ik = K.r2;
                        const double vjk[3] = { K.v[0] - J.v[0], K.v[1] - J.v[1], K.v[2] - J.v[2] };
                        const double r2jk = vjk[0] * vjk[0] + vjk[1] * vjk[1] + vjk[2] * vjk[2];
                        if (r2jk > cutoff2 || r2jk < eps) continue;

                        const double r2 = r2ij * r2ik * r2jk;
                        const double r1 = std::sqrt(r2);
                        const double r3 = r2 * r1;
                        const double r5 = r3 * r2;
                        const double pw = std::pow(r0 / r1, alp / 3.0);   // Stage 1: evaluated once
                        const double fdmp = 1.0 / (1.0 + 6.0 * pw);
                        const double ang = 0.375 * (r2ij + r2jk - r2ik) * (r2ij - r2jk + r2ik)
                                               * (-r2ij + r2jk + r2ik) / r5
                                         + 1.0 / r3;
                        const double rr = ang * fdmp;
                        const double dE = rr * c9 * triple;
                        Eb -= dE;

                        if (with_gradient) {
                            // The gradient carries the same triple_scale as the energy. dftd4's
                            // get_atm_dispersion_derivs applies `triple` to dE and sigma but not to
                            // dGij/dGik/dGjk; for a molecule that is harmless (distinct atoms, triple =
                            // 1), with lattice images the self-image triples (iat == jat etc.) are then
                            // double counted in the force. Found here by the FD gate (test
                            // pbc_xtb_classical): without the factor the periodic ATM gradient was 10 %
                            // off FD on the 8 A water-dimer cell. Not a tblite energy difference.
                            const double c9t = c9 * triple;
                            const double dfdmp = -2.0 * alp * pw * fdmp * fdmp;
                            double dang = -0.375 * (r2ij*r2ij*r2ij + r2ij*r2ij*(r2jk + r2ik)
                                          + r2ij*(3.0*r2jk*r2jk + 2.0*r2jk*r2ik + 3.0*r2ik*r2ik)
                                          - 5.0*(r2jk - r2ik)*(r2jk - r2ik)*(r2jk + r2ik)) / r5;
                            const double gij = c9t * (-dang*fdmp + ang*dfdmp) / r2ij;
                            dang = -0.375 * (r2ik*r2ik*r2ik + r2ik*r2ik*(r2jk + r2ij)
                                   + r2ik*(3.0*r2jk*r2jk + 2.0*r2jk*r2ij + 3.0*r2ij*r2ij)
                                   - 5.0*(r2jk - r2ij)*(r2jk - r2ij)*(r2jk + r2ij)) / r5;
                            const double gik = c9t * (-dang*fdmp + ang*dfdmp) / r2ik;
                            dang = -0.375 * (r2jk*r2jk*r2jk + r2jk*r2jk*(r2ik + r2ij)
                                   + r2jk*(3.0*r2ik*r2ik + 2.0*r2ik*r2ij + 3.0*r2ij*r2ij)
                                   - 5.0*(r2ik - r2ij)*(r2ik - r2ij)*(r2ik + r2ij)) / r5;
                            const double gjk = c9t * (-dang*fdmp + ang*dfdmp) / r2jk;
                            for (int c = 0; c < 3; ++c) {
                                const double dGij = gij * J.v[c], dGik = gik * K.v[c], dGjk = gjk * vjk[c];
                                gb(iat, c) -= dGij + dGik;
                                gb(jat, c) += dGij - dGjk;
                                gb(kat, c) += dGik + dGjk;
                            }
                            if (vb) {
                                // P4: Xi_ab -= dE/dv_a v_b for the three edge vectors (dG = dE/dv of its edge)
                                for (int a = 0; a < 3; ++a)
                                    for (int b2 = 0; b2 < 3; ++b2)
                                        (*vb)(a, b2) -= gij * J.v[a] * J.v[b2] + gik * K.v[a] * K.v[b2] + gjk * vjk[a] * vjk[b2];
                            }
                            dcnb(iat) -= dE * 0.5 * fcn_i;
                            dcnb(jat) -= dE * 0.5 * fcn_j;
                            dcnb(kat) -= dE * 0.5 * fcn_k;
                        }
                    }
                }
            }
        }
        }
        E_b[blk] = Eb;
        if (want_vir) v_b[blk] = v_loc;
    });
    double E_atm = 0.0;
    for (int blk = 0; blk < NB; ++blk) {
        E_atm += E_b[blk];
        if (with_gradient) {
            gradient_out += g_b[blk];
            dEdCN_out += dcn_b[blk];
        }
        if (want_vir) *virial_out += v_b[blk];
    }
    return E_atm;
}

}  // namespace curcuma::dispersion
