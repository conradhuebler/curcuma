// Variant of scripts/rocsolver_concurrency_check_mt.cpp (same matrices n = 66, srand 7, same criteria) with modes:
//   pin=1   host buffers pinned (hipHostMalloc) instead of pageable std::vector
//   lock=1  process-wide mutex around [rocSOLVER call + hipStreamSynchronize] (as CURCUMA_ROCM_SOLVER_LOCK)
//   bg=1    thread 0 runs the solver checks, threads 1..T-1 run only rocblas_dgemm + memcpy on their own streams
//   copy check: after each upload of B, it is read back (D2H) and compared bitwise (copy_bad)
// usage: check_mt2 <iters per solver thread> <threads> <pin> <lock> <bg>
#include <hip/hip_runtime.h>
#include <rocblas/rocblas.h>
#include <rocsolver/rocsolver.h>
#include <vector>
#include <cstdio>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <thread>
#include <mutex>
#include <atomic>
struct Res { long calls = 0, badp = 0, bads = 0, badf = 0, badc = 0; double maxp = 0, maxs = 0, maxf = 0; };
static const int n = 66; static const size_t nn = (size_t)n * n;
static std::vector<double> A, B;
static int PIN = 0, LOCK = 0;
static std::mutex mtx;
static std::atomic<bool> done{false};
template <class T> static T* hbuf(size_t k) { if (PIN) { void* p; hipHostMalloc(&p, k * sizeof(T)); return (T*)p; } return new T[k]; }
struct G { hipStream_t st; bool on; G(hipStream_t s) : st(s), on(LOCK) { if (on) mtx.lock(); } ~G() { if (on) { hipStreamSynchronize(st); mtx.unlock(); } } };
static void work(int iters, Res* R) {
    hipStream_t st; hipStreamCreate(&st);
    rocblas_handle h; rocblas_create_handle(&h); rocblas_set_stream(h, st);
    double *dA, *dB, *dW, *dE; rocblas_int* dI; hipMalloc(&dA, nn * 8); hipMalloc(&dB, nn * 8); hipMalloc(&dW, n * 8); hipMalloc(&dE, n * 8); hipMalloc(&dI, 4);
    float *fA, *fB, *fW, *fE; hipMalloc(&fA, nn * 4); hipMalloc(&fB, nn * 4); hipMalloc(&fW, n * 4); hipMalloc(&fE, n * 4);
    double *hA = hbuf<double>(nn), *hB = hbuf<double>(nn), *L = hbuf<double>(nn), *C = hbuf<double>(nn), *w = hbuf<double>(n), *T = hbuf<double>(nn);
    float *Af = hbuf<float>(nn), *Bf = hbuf<float>(nn), *Cf = hbuf<float>(nn), *wf = hbuf<float>(n);
    std::memcpy(hA, A.data(), nn * 8); std::memcpy(hB, B.data(), nn * 8);
    for (size_t i = 0; i < nn; ++i) { Af[i] = (float)A[i]; Bf[i] = (float)B[i]; }
    for (int it = 0; it < iters; ++it) {
        hipMemcpyAsync(dB, hB, nn * 8, hipMemcpyHostToDevice, st);
        hipMemcpyAsync(T, dB, nn * 8, hipMemcpyDeviceToHost, st); hipStreamSynchronize(st);
        if (std::memcmp(T, hB, nn * 8) != 0) ++R->badc;
        { G g(st); rocsolver_dpotrf(h, rocblas_fill_lower, n, dB, n, dI); }
        hipMemcpyAsync(L, dB, nn * 8, hipMemcpyDeviceToHost, st); hipStreamSynchronize(st);
        double e = 0; for (int i = 0; i < n; ++i) for (int j = 0; j <= i; ++j) { double a = 0; for (int k = 0; k <= j; ++k) a += L[i + k * n] * L[j + k * n]; e = fmax(e, fabs(a - B[i + j * n])); }
        R->calls++; R->maxp = fmax(R->maxp, e); if (e > 1e-10) ++R->badp;
        hipMemcpyAsync(dA, hA, nn * 8, hipMemcpyHostToDevice, st); hipMemcpyAsync(dB, hB, nn * 8, hipMemcpyHostToDevice, st);
        { G g(st); rocsolver_dsygvd(h, rocblas_eform_ax, rocblas_evect_original, rocblas_fill_lower, n, dA, n, dB, n, dW, dE, dI); }
        hipMemcpyAsync(C, dA, nn * 8, hipMemcpyDeviceToHost, st); hipMemcpyAsync(w, dW, n * 8, hipMemcpyDeviceToHost, st); hipStreamSynchronize(st);
        double r = 0; for (int k = 0; k < n; ++k) for (int i = 0; i < n; ++i) { double fx = 0, sx = 0; for (int j = 0; j < n; ++j) { double aij = i >= j ? A[i + j * n] : A[j + i * n]; double bij = i >= j ? B[i + j * n] : B[j + i * n]; fx += aij * C[j + k * n]; sx += bij * C[j + k * n]; } r = fmax(r, fabs(fx - w[k] * sx)); }
        R->maxs = fmax(R->maxs, r); if (r > 1e-8) ++R->bads;
        hipMemcpyAsync(fA, Af, nn * 4, hipMemcpyHostToDevice, st); hipMemcpyAsync(fB, Bf, nn * 4, hipMemcpyHostToDevice, st);
        { G g(st); rocsolver_ssygvd(h, rocblas_eform_ax, rocblas_evect_original, rocblas_fill_lower, n, fA, n, fB, n, fW, fE, dI); }
        hipMemcpyAsync(Cf, fA, nn * 4, hipMemcpyDeviceToHost, st); hipMemcpyAsync(wf, fW, n * 4, hipMemcpyDeviceToHost, st); hipStreamSynchronize(st);
        double rf = 0; for (int k = 0; k < n; ++k) for (int i = 0; i < n; ++i) { double fx = 0, sx = 0; for (int j = 0; j < n; ++j) { double aij = i >= j ? A[i + j * n] : A[j + i * n]; double bij = i >= j ? B[i + j * n] : B[j + i * n]; fx += aij * Cf[j + k * n]; sx += bij * Cf[j + k * n]; } rf = fmax(rf, fabs(fx - wf[k] * sx)); }
        R->maxf = fmax(R->maxf, rf); if (rf > 1e-5) ++R->badf;
    }
}
static void bgwork(long* cnt) {   // non-solver load: dgemm n = 256 plus H2D/D2H copies, own stream and handle
    const int m = 256; hipStream_t st; hipStreamCreate(&st);
    rocblas_handle h; rocblas_create_handle(&h); rocblas_set_stream(h, st);
    double *a, *b, *c; hipMalloc(&a, m * m * 8); hipMalloc(&b, m * m * 8); hipMalloc(&c, m * m * 8);
    double* ha = hbuf<double>((size_t)m * m); for (int i = 0; i < m * m; ++i) ha[i] = (i % 17) * 0.01;
    const double one = 1.0, zero = 0.0;
    while (!done) {
        hipMemcpyAsync(a, ha, (size_t)m * m * 8, hipMemcpyHostToDevice, st); hipMemcpyAsync(b, ha, (size_t)m * m * 8, hipMemcpyHostToDevice, st);
        for (int k = 0; k < 4; ++k) rocblas_dgemm(h, rocblas_operation_none, rocblas_operation_none, m, m, m, &one, a, m, b, m, &zero, c, m);
        hipMemcpyAsync(ha, c, 8, hipMemcpyDeviceToHost, st); hipStreamSynchronize(st); ++*cnt;
    }
}
int main(int argc, char** argv) {
    int iters = argc > 1 ? atoi(argv[1]) : 2000, T = argc > 2 ? atoi(argv[2]) : 1;
    PIN = argc > 3 ? atoi(argv[3]) : 0; LOCK = argc > 4 ? atoi(argv[4]) : 0; int BG = argc > 5 ? atoi(argv[5]) : 0;
    srand(7);
    A.resize(nn); B.resize(nn); std::vector<double> M(nn);
    for (auto& x : M) x = (rand() / (double)RAND_MAX - 0.5);
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) { double a = 0; for (int k = 0; k < n; ++k) a += M[i + k * n] * M[j + k * n]; B[i + j * n] = a / n + (i == j ? 1.0 : 0.0); }
    for (auto& x : M) x = (rand() / (double)RAND_MAX - 0.5);
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) A[i + j * n] = 0.5 * (M[i + j * n] + M[j + i * n]);
    const int ns = BG ? 1 : T;
    std::vector<Res> R(ns); std::vector<long> bgc(T, 0); std::vector<std::thread> th, bt;
    for (int t = 0; t < ns; ++t) th.emplace_back(work, iters, &R[t]);
    if (BG) for (int t = 1; t < T; ++t) bt.emplace_back(bgwork, &bgc[t]);
    for (auto& t : th) t.join();
    done = true; for (auto& t : bt) t.join();
    long bsum = 0; for (long c : bgc) bsum += c;
    Res s; for (auto& r : R) { s.calls += r.calls; s.badp += r.badp; s.bads += r.bads; s.badf += r.badf; s.badc += r.badc; s.maxp = fmax(s.maxp, r.maxp); s.maxs = fmax(s.maxs, r.maxs); s.maxf = fmax(s.maxf, r.maxf); }
    printf("pin %d lock %d bg %d threads %d calls %ld copy_bad %ld potrf_bad %ld potrf_max %.3e dsygvd_bad %ld dsygvd_max %.3e ssygvd_bad %ld ssygvd_max %.3e bg_loops %ld\n",
           PIN, LOCK, BG, T, s.calls, s.badc, s.badp, s.maxp, s.bads, s.maxs, s.badf, s.maxf, bsum);
}
