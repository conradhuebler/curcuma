// Copy-derived variant of scripts/rocsolver_concurrency_check.cpp (Oct 2026): same matrices (n = 66, srand 7),
// same potrf / dsygvd criteria, plus ssygvd; T threads in one process, each with own stream and own rocblas handle.
// usage: check_mt <iters per thread> <threads>
#include <hip/hip_runtime.h>
#include <rocblas/rocblas.h>
#include <rocsolver/rocsolver.h>
#include <vector>
#include <cstdio>
#include <cmath>
#include <cstdlib>
#include <thread>
struct Res { long calls = 0, badp = 0, bads = 0, badf = 0; double maxp = 0, maxs = 0, maxf = 0; };
static const int n = 66; static const size_t nn = (size_t)n * n;
static std::vector<double> A, B;
static void work(int iters, Res* R) {
    hipStream_t st; hipStreamCreate(&st);
    rocblas_handle h; rocblas_create_handle(&h); rocblas_set_stream(h, st);
    double *dA, *dB, *dW, *dE; rocblas_int* dI; hipMalloc(&dA, nn * 8); hipMalloc(&dB, nn * 8); hipMalloc(&dW, n * 8); hipMalloc(&dE, n * 8); hipMalloc(&dI, 4);
    float *fA, *fB, *fW, *fE; hipMalloc(&fA, nn * 4); hipMalloc(&fB, nn * 4); hipMalloc(&fW, n * 4); hipMalloc(&fE, n * 4);
    std::vector<double> L(nn), C(nn), w(n); std::vector<float> Af(nn), Bf(nn), Cf(nn), wf(n);
    for (size_t i = 0; i < nn; ++i) { Af[i] = (float)A[i]; Bf[i] = (float)B[i]; }
    for (int it = 0; it < iters; ++it) {
        hipMemcpyAsync(dB, B.data(), nn * 8, hipMemcpyHostToDevice, st);
        rocsolver_dpotrf(h, rocblas_fill_lower, n, dB, n, dI);
        hipMemcpyAsync(L.data(), dB, nn * 8, hipMemcpyDeviceToHost, st); hipStreamSynchronize(st);
        double e = 0; for (int i = 0; i < n; ++i) for (int j = 0; j <= i; ++j) { double a = 0; for (int k = 0; k <= j; ++k) a += L[i + k * n] * L[j + k * n]; e = fmax(e, fabs(a - B[i + j * n])); }
        R->calls++; R->maxp = fmax(R->maxp, e); if (e > 1e-10) ++R->badp;
        hipMemcpyAsync(dA, A.data(), nn * 8, hipMemcpyHostToDevice, st); hipMemcpyAsync(dB, B.data(), nn * 8, hipMemcpyHostToDevice, st);
        rocsolver_dsygvd(h, rocblas_eform_ax, rocblas_evect_original, rocblas_fill_lower, n, dA, n, dB, n, dW, dE, dI);
        hipMemcpyAsync(C.data(), dA, nn * 8, hipMemcpyDeviceToHost, st); hipMemcpyAsync(w.data(), dW, n * 8, hipMemcpyDeviceToHost, st); hipStreamSynchronize(st);
        double r = 0; for (int k = 0; k < n; ++k) for (int i = 0; i < n; ++i) { double fx = 0, sx = 0; for (int j = 0; j < n; ++j) { double aij = i >= j ? A[i + j * n] : A[j + i * n]; double bij = i >= j ? B[i + j * n] : B[j + i * n]; fx += aij * C[j + k * n]; sx += bij * C[j + k * n]; } r = fmax(r, fabs(fx - w[k] * sx)); }
        R->maxs = fmax(R->maxs, r); if (r > 1e-8) ++R->bads;
        hipMemcpyAsync(fA, Af.data(), nn * 4, hipMemcpyHostToDevice, st); hipMemcpyAsync(fB, Bf.data(), nn * 4, hipMemcpyHostToDevice, st);
        rocsolver_ssygvd(h, rocblas_eform_ax, rocblas_evect_original, rocblas_fill_lower, n, fA, n, fB, n, fW, fE, dI);
        hipMemcpyAsync(Cf.data(), fA, nn * 4, hipMemcpyDeviceToHost, st); hipMemcpyAsync(wf.data(), fW, n * 4, hipMemcpyDeviceToHost, st); hipStreamSynchronize(st);
        double rf = 0; for (int k = 0; k < n; ++k) for (int i = 0; i < n; ++i) { double fx = 0, sx = 0; for (int j = 0; j < n; ++j) { double aij = i >= j ? A[i + j * n] : A[j + i * n]; double bij = i >= j ? B[i + j * n] : B[j + i * n]; fx += aij * Cf[j + k * n]; sx += bij * Cf[j + k * n]; } rf = fmax(rf, fabs(fx - wf[k] * sx)); }
        R->maxf = fmax(R->maxf, rf); if (rf > 1e-5) ++R->badf;
    }
}
int main(int argc, char** argv) {
    int iters = argc > 1 ? atoi(argv[1]) : 2000, T = argc > 2 ? atoi(argv[2]) : 1;
    srand(7);
    A.resize(nn); B.resize(nn); std::vector<double> M(nn);
    for (auto& x : M) x = (rand() / (double)RAND_MAX - 0.5);
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) { double a = 0; for (int k = 0; k < n; ++k) a += M[i + k * n] * M[j + k * n]; B[i + j * n] = a / n + (i == j ? 1.0 : 0.0); }
    for (auto& x : M) x = (rand() / (double)RAND_MAX - 0.5);
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) A[i + j * n] = 0.5 * (M[i + j * n] + M[j + i * n]);
    std::vector<Res> R(T); std::vector<std::thread> th;
    for (int t = 0; t < T; ++t) th.emplace_back(work, iters, &R[t]);
    for (auto& t : th) t.join();
    Res s; for (auto& r : R) { s.calls += r.calls; s.badp += r.badp; s.bads += r.bads; s.badf += r.badf; s.maxp = fmax(s.maxp, r.maxp); s.maxs = fmax(s.maxs, r.maxs); s.maxf = fmax(s.maxf, r.maxf); }
    printf("calls %ld potrf_bad %ld potrf_max %.3e dsygvd_bad %ld dsygvd_max %.3e ssygvd_bad %ld ssygvd_max %.3e\n", s.calls, s.badp, s.maxp, s.bads, s.maxs, s.badf, s.maxf);
}
