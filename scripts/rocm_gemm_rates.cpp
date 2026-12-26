// rocm_gemm_rates.cpp - GEMM/SYRK rates of rocBLAS per data type on one GPU.
//
// Claude Generated (Dec 1, 2026). Stand-alone measurement program, not part of the curcuma build.
//
// Build: /opt/rocm/bin/hipcc -O2 --offload-arch=gfx1200 rocm_gemm_rates.cpp -o rocm_gemm_rates -lrocblas -lrocsolver
// Run:   ./rocm_gemm_rates [n1 n2 ...]       (default n = 1024 2048 3222 4096 6222)
//        ./rocm_gemm_rates --eig n1 [n2 ...]  (generalized eigensolver comparison, see below)
//        ./rocm_gemm_rates --lt [n1 ...]      (hipBLASLt rates; needs the build with hipBLASLt below)
// Build with hipBLASLt: add -DUSE_HIPBLASLT -lhipblaslt to the line above.
//
// Square n x n x n products, column major, no transposition (NN). Per kernel: 3 warm-up calls,
// then 10 timed calls, each timed with hipEvents; the median is reported.
//   dgemm, sgemm                    : rate = 2 n^3 / t
//   dsyrk (A is n x n/3, C = A A^T) : rate = n^2 k / t with k = n/3 (the useful half)
//   gemm_ex f16 / bf16 in, f32 out, f32 compute
//   gemm_ex i8 in, i32 out, i32 compute (TOPS)
// A failing call prints its rocblas_status instead of a rate.
//
// Mode --eig n1 [n2 ...]: generalized symmetric eigenproblem F v = e S v, all eigenpairs (sygvd) against the
// lowest nocc = 0.31 n (range = index, sygvx and sygvdx), FP64 and FP32. F_ii = -1 + 2 i/n + u, F_ij = u/sqrt(n),
// S = I + 0.1 R^T R / n (u, R uniform in [-1, 1]). Median of 5 after 1 warm-up, input copy not timed.
// dE = max |e - e_dsygvd| over the nocc lowest; res = max |F v - e S v| in FP64 with the FP64 F, S.
//
// Mode --lt (only with -DUSE_HIPBLASLT): hipblasLtMatmul, square n, column major. For every type and transposition
// pair the heuristic is asked for up to 32 algorithms (workspace limit 64 MiB); each returned algorithm is timed
// (1 warm-up, median of 3), the fastest is then timed as above (3 warm-up, median of 10). An unsupported combination
// prints the hipblasStatus of the failing call (or "no algorithm" when the heuristic returns 0).
#include <hip/hip_runtime.h>
#include <rocblas/rocblas.h>
#include <rocsolver/rocsolver.h>
#include <cmath>
#include <random>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <string>
#include <vector>

#define HIPCHECK(x) do { hipError_t e_ = (x); if (e_ != hipSuccess) { \
    std::fprintf(stderr, "HIP error %s at %s:%d\n", hipGetErrorString(e_), __FILE__, __LINE__); std::exit(1);} } while (0)

static rocblas_status last_status;

// Returns the median time in ms, or -1 if the call failed.
static double time_median(const std::function<rocblas_status()>& call, int warm = 3, int reps = 10)
{
    for (int i = 0; i < warm; ++i) {
        last_status = call();
        if (last_status != rocblas_status_success) return -1.0;
    }
    HIPCHECK(hipDeviceSynchronize());
    hipEvent_t a, b;
    HIPCHECK(hipEventCreate(&a));
    HIPCHECK(hipEventCreate(&b));
    std::vector<double> t;
    for (int i = 0; i < reps; ++i) {
        HIPCHECK(hipEventRecord(a));
        last_status = call();
        HIPCHECK(hipEventRecord(b));
        HIPCHECK(hipEventSynchronize(b));
        if (last_status != rocblas_status_success) return -1.0;
        float ms = 0;
        HIPCHECK(hipEventElapsedTime(&ms, a, b));
        t.push_back(ms);
    }
    hipEventDestroy(a);
    hipEventDestroy(b);
    std::sort(t.begin(), t.end());
    return 0.5 * (t[reps / 2 - 1] + t[reps / 2]);
}

static void fill_random(void* dev, size_t bytes)
{
    std::vector<unsigned char> h(bytes);
    unsigned s = 12345u;
    for (size_t i = 0; i < bytes; ++i) { s = s * 1664525u + 1013904223u; h[i] = (unsigned char)(s >> 24); }
    HIPCHECK(hipMemcpy(dev, h.data(), bytes, hipMemcpyHostToDevice));
}

template <typename T>
static void fill_uniform(T* dev, size_t count, T scale)
{
    std::vector<T> h(count);
    unsigned s = 777u;
    for (size_t i = 0; i < count; ++i) { s = s * 1664525u + 1013904223u; h[i] = scale * (T)(((double)(s >> 8) / 16777216.0) * 2.0 - 1.0); }
    HIPCHECK(hipMemcpy(dev, h.data(), count * sizeof(T), hipMemcpyHostToDevice));
}

static void report(const char* name, int n, double ms, double ops)
{
    if (ms < 0)
        std::printf("%-12s n=%5d  FAILED rocblas_status=%d (%s)\n", name, n, (int)last_status, rocblas_status_to_string(last_status));
    else
        std::printf("%-12s n=%5d  t_ms=%9.3f  rate=%8.3f T(FL)OPS\n", name, n, ms, ops / (ms * 1e-3) / 1e12);
    std::fflush(stdout);
}

// ---------------- --eig mode ----------------
static double median_of(std::vector<double> v) { std::sort(v.begin(), v.end()); size_t h = v.size() / 2; return v.size() % 2 ? v[h] : 0.5 * (v[h - 1] + v[h]); }

__global__ void d2s(const double* a, float* b, size_t n) { size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; if (i < n) b[i] = (float)a[i]; }
__global__ void s2d(const float* a, double* b, size_t n) { size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; if (i < n) b[i] = (double)a[i]; }

// max |F V - S V diag(W)|, V n x m (FP64, device), W host
static double residual(rocblas_handle h, const double* dF, const double* dS, const double* dV, const std::vector<double>& W, int n, int m)
{
    double *FV, *SV;
    size_t nm = (size_t)n * m;
    HIPCHECK(hipMalloc(&FV, nm * 8)); HIPCHECK(hipMalloc(&SV, nm * 8));
    double al = 1, be = 0;
    rocblas_dgemm(h, rocblas_operation_none, rocblas_operation_none, n, m, n, &al, dF, n, dV, n, &be, FV, n);
    rocblas_dgemm(h, rocblas_operation_none, rocblas_operation_none, n, m, n, &al, dS, n, dV, n, &be, SV, n);
    std::vector<double> a(nm), b(nm);
    HIPCHECK(hipMemcpy(a.data(), FV, nm * 8, hipMemcpyDeviceToHost));
    HIPCHECK(hipMemcpy(b.data(), SV, nm * 8, hipMemcpyDeviceToHost));
    double r = 0;
    for (int j = 0; j < m; ++j) for (int i = 0; i < n; ++i) r = std::max(r, std::fabs(a[i + (size_t)j * n] - W[j] * b[i + (size_t)j * n]));
    hipFree(FV); hipFree(SV);
    return r;
}

static void eig_case(rocblas_handle h, int n)
{
    const int nocc = (int)std::lround(0.31 * n);
    const size_t nn = (size_t)n * n;
    std::mt19937_64 g(99ull);
    std::uniform_real_distribution<double> U(-1, 1);
    std::vector<double> F(nn), R(nn), S(nn);
    for (int j = 0; j < n; ++j) for (int i = 0; i <= j; ++i) {
        double v = (i == j) ? (-1.0 + 2.0 * i / n + U(g)) : U(g) / std::sqrt((double)n);
        F[i + (size_t)j * n] = F[j + (size_t)i * n] = v;
    }
    for (auto& x : R) x = U(g);
    double *dF, *dS, *dR, *dA, *dB, *dW, *dE, *dZ, *dV;
    float *sF, *sS, *sA, *sB, *sW, *sE, *sZ;
    rocblas_int *dinfo, *dnev, *difail;
    HIPCHECK(hipMalloc(&dF, nn * 8)); HIPCHECK(hipMalloc(&dS, nn * 8)); HIPCHECK(hipMalloc(&dR, nn * 8));
    HIPCHECK(hipMalloc(&dA, nn * 8)); HIPCHECK(hipMalloc(&dB, nn * 8)); HIPCHECK(hipMalloc(&dZ, nn * 8)); HIPCHECK(hipMalloc(&dV, nn * 8));
    HIPCHECK(hipMalloc(&dW, n * 8)); HIPCHECK(hipMalloc(&dE, n * 8));
    HIPCHECK(hipMalloc(&sF, nn * 4)); HIPCHECK(hipMalloc(&sS, nn * 4)); HIPCHECK(hipMalloc(&sA, nn * 4)); HIPCHECK(hipMalloc(&sB, nn * 4));
    HIPCHECK(hipMalloc(&sZ, nn * 4)); HIPCHECK(hipMalloc(&sW, n * 4)); HIPCHECK(hipMalloc(&sE, n * 4));
    HIPCHECK(hipMalloc(&dinfo, 4)); HIPCHECK(hipMalloc(&dnev, 4)); HIPCHECK(hipMalloc(&difail, n * 4));
    HIPCHECK(hipMemcpy(dF, F.data(), nn * 8, hipMemcpyHostToDevice));
    HIPCHECK(hipMemcpy(dR, R.data(), nn * 8, hipMemcpyHostToDevice));
    { // S = I + 0.1 R^T R / n
        double al = 0.1 / n, be = 0;
        rocblas_dgemm(h, rocblas_operation_transpose, rocblas_operation_none, n, n, n, &al, dR, n, dR, n, &be, dS, n);
        HIPCHECK(hipMemcpy(S.data(), dS, nn * 8, hipMemcpyDeviceToHost));
        for (int i = 0; i < n; ++i) S[i + (size_t)i * n] += 1.0;
        HIPCHECK(hipMemcpy(dS, S.data(), nn * 8, hipMemcpyHostToDevice));
    }
    unsigned blocks = (unsigned)((nn + 255) / 256);
    d2s<<<blocks, 256>>>(dF, sF, nn); d2s<<<blocks, 256>>>(dS, sS, nn);
    hipEvent_t a, b;
    HIPCHECK(hipEventCreate(&a)); HIPCHECK(hipEventCreate(&b));
    std::vector<double> Wfull(n);
    const char* names[6] = {"dsygvd", "dsygvx", "dsygvdx", "ssygvd", "ssygvx", "ssygvdx"};
    for (int meth = 0; meth < 6; ++meth) {
        bool dbl = meth < 3;
        std::vector<double> t;
        rocblas_status st = rocblas_status_success;
        int nev = n, info = 0;
        for (int r = 0; r < 6; ++r) {
            if (dbl) { HIPCHECK(hipMemcpy(dA, dF, nn * 8, hipMemcpyDeviceToDevice)); HIPCHECK(hipMemcpy(dB, dS, nn * 8, hipMemcpyDeviceToDevice)); }
            else { HIPCHECK(hipMemcpy(sA, sF, nn * 4, hipMemcpyDeviceToDevice)); HIPCHECK(hipMemcpy(sB, sS, nn * 4, hipMemcpyDeviceToDevice)); }
            HIPCHECK(hipDeviceSynchronize());
            HIPCHECK(hipEventRecord(a));
            switch (meth) {
            case 0: st = rocsolver_dsygvd(h, rocblas_eform_ax, rocblas_evect_original, rocblas_fill_upper, n, dA, n, dB, n, dW, dE, dinfo); break;
            case 1: st = rocsolver_dsygvx(h, rocblas_eform_ax, rocblas_evect_original, rocblas_erange_index, rocblas_fill_upper, n, dA, n, dB, n,
                                          0.0, 0.0, 1, nocc, 0.0, dnev, dW, dZ, n, difail, dinfo); break;
            case 2: st = rocsolver_dsygvdx(h, rocblas_eform_ax, rocblas_evect_original, rocblas_erange_index, rocblas_fill_upper, n, dA, n, dB, n,
                                           0.0, 0.0, 1, nocc, dnev, dW, dZ, n, dinfo); break;
            case 3: st = rocsolver_ssygvd(h, rocblas_eform_ax, rocblas_evect_original, rocblas_fill_upper, n, sA, n, sB, n, sW, sE, dinfo); break;
            case 4: st = rocsolver_ssygvx(h, rocblas_eform_ax, rocblas_evect_original, rocblas_erange_index, rocblas_fill_upper, n, sA, n, sB, n,
                                          0.0f, 0.0f, 1, nocc, 0.0f, dnev, sW, sZ, n, difail, dinfo); break;
            case 5: st = rocsolver_ssygvdx(h, rocblas_eform_ax, rocblas_evect_original, rocblas_erange_index, rocblas_fill_upper, n, sA, n, sB, n,
                                           0.0f, 0.0f, 1, nocc, dnev, sW, sZ, n, dinfo); break;
            }
            HIPCHECK(hipEventRecord(b)); HIPCHECK(hipEventSynchronize(b));
            float ms; HIPCHECK(hipEventElapsedTime(&ms, a, b));
            if (r > 0) t.push_back(ms);
            if (st != rocblas_status_success) break;
        }
        if (st != rocblas_status_success) { std::printf("EIG n=%5d %-8s FAILED rocblas_status=%s\n", n, names[meth], rocblas_status_to_string(st)); continue; }
        HIPCHECK(hipMemcpy(&info, dinfo, 4, hipMemcpyDeviceToHost));
        if (meth == 1 || meth == 2 || meth == 4 || meth == 5) HIPCHECK(hipMemcpy(&nev, dnev, 4, hipMemcpyDeviceToHost));
        std::vector<double> W(n);
        // eigenvectors: sygvd returns them in A, sygvx/sygvdx in Z
        if (dbl) {
            HIPCHECK(hipMemcpy(W.data(), dW, n * 8, hipMemcpyDeviceToHost));
            HIPCHECK(hipMemcpy(dV, meth == 0 ? dA : dZ, nn * 8, hipMemcpyDeviceToDevice));
        } else {
            std::vector<float> w(n);
            HIPCHECK(hipMemcpy(w.data(), sW, n * 4, hipMemcpyDeviceToHost));
            for (int i = 0; i < n; ++i) W[i] = w[i];
            s2d<<<blocks, 256>>>(meth == 3 ? sA : sZ, dV, nn);
        }
        if (meth == 0) Wfull = W;
        int m = std::min(nocc, nev);
        double dEmax = 0;
        for (int i = 0; i < m; ++i) dEmax = std::max(dEmax, std::fabs(W[i] - Wfull[i]));
        double res = residual(h, dF, dS, dV, W, n, m);
        std::printf("EIG n=%5d nocc=%5d %-8s t_ms=%9.2f nev=%5d info=%d dE=%.2e res=%.2e\n", n, nocc, names[meth], median_of(t), nev, info, dEmax, res);
        std::fflush(stdout);
    }
    for (void* p : {(void*)dF, (void*)dS, (void*)dR, (void*)dA, (void*)dB, (void*)dW, (void*)dE, (void*)dZ, (void*)dV, (void*)sF, (void*)sS,
                    (void*)sA, (void*)sB, (void*)sW, (void*)sE, (void*)sZ, (void*)dinfo, (void*)dnev, (void*)difail}) hipFree(p);
}

// ---------------- --lt mode (hipBLASLt) ----------------
#if defined(USE_HIPBLASLT) && __has_include(<hipblaslt/hipblaslt.h>)
#include <hipblaslt/hipblaslt.h>
#define HAVE_LT 1

struct LtType { const char* name; hipDataType ab, cd; hipblasComputeType_t comp; hipDataType scale; int abBytes; unsigned char fill; };

static void lt_case(hipblasLtHandle_t lt, int n, const LtType& ty, hipblasOperation_t ta, hipblasOperation_t tb,
                    void* A, void* B, void* C, void* ws, size_t wsBytes)
{
    char label[64];
    std::snprintf(label, sizeof label, "lt_%s_%s%s", ty.name, ta == HIPBLAS_OP_T ? "T" : "N", tb == HIPBLAS_OP_T ? "T" : "N");
    hipblasLtMatmulDesc_t desc = nullptr;
    hipblasLtMatrixLayout_t la = nullptr, lb = nullptr, lc = nullptr;
    hipblasLtMatmulPreference_t pref = nullptr;
    hipblasStatus_t st;
    auto fail = [&](const char* where) {
        std::printf("%-16s n=%5d  FAILED %s hipblasStatus=%d\n", label, n, where, (int)st);
        std::fflush(stdout);
    };
    HIPCHECK(hipMemset(A, ty.fill, (size_t)n * n * ty.abBytes));
    HIPCHECK(hipMemset(B, ty.fill, (size_t)n * n * ty.abBytes));
    if ((st = hipblasLtMatmulDescCreate(&desc, ty.comp, ty.scale)) != HIPBLAS_STATUS_SUCCESS) { fail("MatmulDescCreate"); return; }
    int32_t opa = ta, opb = tb;
    hipblasLtMatmulDescSetAttribute(desc, HIPBLASLT_MATMUL_DESC_TRANSA, &opa, sizeof opa);
    hipblasLtMatmulDescSetAttribute(desc, HIPBLASLT_MATMUL_DESC_TRANSB, &opb, sizeof opb);
    // square: stored dims equal n x n for every transposition
    if ((st = hipblasLtMatrixLayoutCreate(&la, ty.ab, n, n, n)) != HIPBLAS_STATUS_SUCCESS) { fail("LayoutCreate A"); return; }
    if ((st = hipblasLtMatrixLayoutCreate(&lb, ty.ab, n, n, n)) != HIPBLAS_STATUS_SUCCESS) { fail("LayoutCreate B"); return; }
    if ((st = hipblasLtMatrixLayoutCreate(&lc, ty.cd, n, n, n)) != HIPBLAS_STATUS_SUCCESS) { fail("LayoutCreate C"); return; }
    hipblasLtMatmulPreferenceCreate(&pref);
    uint64_t wsl = wsBytes;
    hipblasLtMatmulPreferenceSetAttribute(pref, HIPBLASLT_MATMUL_PREF_MAX_WORKSPACE_BYTES, &wsl, sizeof wsl);
    const int req = 32;
    hipblasLtMatmulHeuristicResult_t res[req];
    int got = 0;
    st = hipblasLtMatmulAlgoGetHeuristic(lt, desc, la, lb, lc, lc, pref, req, res, &got);
    if (st != HIPBLAS_STATUS_SUCCESS || got == 0) {
        if (st == HIPBLAS_STATUS_SUCCESS) std::printf("%-16s n=%5d  FAILED no algorithm (heuristic returned 0)\n", label, n);
        else fail("AlgoGetHeuristic");
    } else {
        int32_t ai = 1, bi = 0; float af = 1.f, bf = 0.f;
        const void* alpha = ty.scale == HIP_R_32I ? (const void*)&ai : (const void*)&af;
        const void* beta = ty.scale == HIP_R_32I ? (const void*)&bi : (const void*)&bf;
        int best = -1; double bestms = 1e30; size_t maxws = 0; int nok = 0;
        hipblasStatus_t lastst = HIPBLAS_STATUS_SUCCESS;
        for (int a = 0; a < got; ++a) {
            if (res[a].state != HIPBLAS_STATUS_SUCCESS || res[a].workspaceSize > wsBytes) continue;
            maxws = std::max(maxws, res[a].workspaceSize);
            auto call = [&] {
                hipblasStatus_t s2 = hipblasLtMatmul(lt, desc, alpha, A, la, B, lb, beta, C, lc, C, lc, &res[a].algo, ws, wsBytes, 0);
                lastst = s2;
                return s2 == HIPBLAS_STATUS_SUCCESS ? rocblas_status_success : rocblas_status_internal_error;
            };
            double ms = time_median(call, 1, 3);
            if (ms < 0) continue;
            ++nok;
            if (ms < bestms) { bestms = ms; best = a; }
        }
        if (best < 0) { st = lastst; fail("Matmul (all algorithms)"); }
        else {
            auto call = [&] {
                return hipblasLtMatmul(lt, desc, alpha, A, la, B, lb, beta, C, lc, C, lc, &res[best].algo, ws, wsBytes, 0) == HIPBLAS_STATUS_SUCCESS
                           ? rocblas_status_success : rocblas_status_internal_error;
            };
            double ms = time_median(call, 3, 10);
            std::printf("%-16s n=%5d  t_ms=%9.3f  rate=%8.3f T(FL)OPS  heuristics=%2d ran=%2d best=%2d ws_best=%zu ws_max=%zu\n", label, n, ms,
                        2.0 * n * (double)n * n / (ms * 1e-3) / 1e12, got, nok, best, res[best].workspaceSize, maxws);
            std::fflush(stdout);
        }
    }
    hipblasLtMatmulPreferenceDestroy(pref);
    hipblasLtMatrixLayoutDestroy(la); hipblasLtMatrixLayoutDestroy(lb); hipblasLtMatrixLayoutDestroy(lc);
    hipblasLtMatmulDescDestroy(desc);
}

static void lt_mode(const std::vector<int>& sizes)
{
    hipblasLtHandle_t lt;
    if (hipblasLtCreate(&lt) != HIPBLAS_STATUS_SUCCESS) { std::printf("hipblasLtCreate failed\n"); return; }
    std::printf("hipBLASLt %d.%d.%d\n", HIPBLASLT_VERSION_MAJOR, HIPBLASLT_VERSION_MINOR, HIPBLASLT_VERSION_PATCH);
    const size_t wsBytes = 64ull << 20;
    void* ws; HIPCHECK(hipMalloc(&ws, wsBytes));
    // fills: 0x01 int8 = 1; 0x3030 finite in f16 / bf16; 0x38 = 1.0 in OCP E4M3, 0.5 in E4M3 FNUZ
    const LtType types[] = {
        {"i8_i32", HIP_R_8I, HIP_R_32I, HIPBLAS_COMPUTE_32I, HIP_R_32I, 1, 0x01},
        {"f16_f32", HIP_R_16F, HIP_R_32F, HIPBLAS_COMPUTE_32F, HIP_R_32F, 2, 0x30},
        {"bf16_f32", HIP_R_16BF, HIP_R_32F, HIPBLAS_COMPUTE_32F, HIP_R_32F, 2, 0x30},
        {"e4m3_f32", HIP_R_8F_E4M3, HIP_R_32F, HIPBLAS_COMPUTE_32F, HIP_R_32F, 1, 0x38},
        {"e4m3fnuz_f32", HIP_R_8F_E4M3_FNUZ, HIP_R_32F, HIPBLAS_COMPUTE_32F, HIP_R_32F, 1, 0x38},
    };
    const hipblasOperation_t T = HIPBLAS_OP_T, N = HIPBLAS_OP_N;
    const hipblasOperation_t ops[4][2] = {{T, N}, {N, N}, {N, T}, {T, T}};
    for (int n : sizes) {
        void *A, *B, *C;
        size_t nn = (size_t)n * n;
        HIPCHECK(hipMalloc(&A, nn * 2)); HIPCHECK(hipMalloc(&B, nn * 2)); HIPCHECK(hipMalloc(&C, nn * 4));
        for (int t = 0; t < 5; ++t) {
            int nops = (t == 0) ? 4 : 2; // int8: all four; others TN and NN
            for (int o = 0; o < nops; ++o) lt_case(lt, n, types[t], ops[o][0], ops[o][1], A, B, C, ws, wsBytes);
        }
        hipFree(A); hipFree(B); hipFree(C);
    }
    hipFree(ws);
    hipblasLtDestroy(lt);
}
#endif

int main(int argc, char** argv)
{
    if (argc > 1 && std::string(argv[1]) == "--lt") {
#ifdef HAVE_LT
        std::vector<int> sz = {1024, 2048, 3222, 4096, 6222};
        if (argc > 2) { sz.clear(); for (int i = 2; i < argc; ++i) sz.push_back(std::atoi(argv[i])); }
        lt_mode(sz);
#else
        std::printf("built without hipBLASLt (-DUSE_HIPBLASLT -lhipblaslt)\n");
#endif
        return 0;
    }
    if (argc > 1 && std::string(argv[1]) == "--eig") {
        rocblas_handle h;
        rocblas_create_handle(&h);
        for (int i = 2; i < argc; ++i) eig_case(h, std::atoi(argv[i]));
        rocblas_destroy_handle(h);
        return 0;
    }
    std::vector<int> sizes = {1024, 2048, 3222, 4096, 6222};
    if (argc > 1) { sizes.clear(); for (int i = 1; i < argc; ++i) sizes.push_back(std::atoi(argv[i])); }
    hipDeviceProp_t prop;
    HIPCHECK(hipGetDeviceProperties(&prop, 0));
    std::printf("device: %s (%s)\n", prop.name, prop.gcnArchName);
    rocblas_handle h;
    rocblas_create_handle(&h);

    for (int n : sizes) {
        const size_t nn = (size_t)n * n;
        // one buffer set large enough for double
        void *A, *B, *C;
        HIPCHECK(hipMalloc(&A, nn * 8));
        HIPCHECK(hipMalloc(&B, nn * 8));
        HIPCHECK(hipMalloc(&C, nn * 8));
        const double n3 = 2.0 * (double)n * n * n;

        { // dgemm
            fill_uniform((double*)A, nn, 1.0); fill_uniform((double*)B, nn, 1.0);
            double al = 1, be = 0;
            double ms = time_median([&] { return rocblas_dgemm(h, rocblas_operation_none, rocblas_operation_none, n, n, n,
                                                &al, (double*)A, n, (double*)B, n, &be, (double*)C, n); });
            report("dgemm", n, ms, n3);
        }
        { // dsyrk, A n x k, C = A A^T lower
            int k = n / 3;
            double al = 1, be = 0;
            double ms = time_median([&] { return rocblas_dsyrk(h, rocblas_fill_lower, rocblas_operation_none, n, k,
                                                &al, (double*)A, n, &be, (double*)C, n); });
            report("dsyrk_k=n/3", n, ms, (double)n * n * k);
        }
        { // sgemm
            fill_uniform((float*)A, nn, 1.0f); fill_uniform((float*)B, nn, 1.0f);
            float al = 1, be = 0;
            double ms = time_median([&] { return rocblas_sgemm(h, rocblas_operation_none, rocblas_operation_none, n, n, n,
                                                &al, (float*)A, n, (float*)B, n, &be, (float*)C, n); });
            report("sgemm", n, ms, n3);
        }
        { // f16 / bf16 in, f32 out
            HIPCHECK(hipMemset(A, 0x30, nn * 2)); HIPCHECK(hipMemset(B, 0x30, nn * 2)); // constant 0x3030: finite in f16 and bf16 (rate does not depend on values)
            float al = 1, be = 0;
            rocblas_datatype ty[2] = {rocblas_datatype_f16_r, rocblas_datatype_bf16_r};
            const char* nm[2] = {"gemm_ex_f16", "gemm_ex_bf16"};
            for (int t = 0; t < 2; ++t) {
                double ms = time_median([&] { return rocblas_gemm_ex(h, rocblas_operation_none, rocblas_operation_none, n, n, n,
                                                    &al, A, ty[t], n, B, ty[t], n, &be, C, rocblas_datatype_f32_r, n,
                                                    C, rocblas_datatype_f32_r, n, rocblas_datatype_f32_r,
                                                    rocblas_gemm_algo_standard, 0, 0); });
                report(nm[t], n, ms, n3);
            }
        }
        { // int8 in, int32 out; NN and TN (A transposed, the layout used by rocm_ozaki_int8)
            fill_random(A, nn); fill_random(B, nn);
            int32_t al = 1, be = 0;
            double ms = time_median([&] { return rocblas_gemm_ex(h, rocblas_operation_none, rocblas_operation_none, n, n, n,
                                                &al, A, rocblas_datatype_i8_r, n, B, rocblas_datatype_i8_r, n, &be,
                                                C, rocblas_datatype_i32_r, n, C, rocblas_datatype_i32_r, n,
                                                rocblas_datatype_i32_r, rocblas_gemm_algo_standard, 0, 0); });
            report("gemm_ex_i8NN", n, ms, n3);
            ms = time_median([&] { return rocblas_gemm_ex(h, rocblas_operation_transpose, rocblas_operation_none, n, n, n,
                                                &al, A, rocblas_datatype_i8_r, n, B, rocblas_datatype_i8_r, n, &be,
                                                C, rocblas_datatype_i32_r, n, C, rocblas_datatype_i32_r, n,
                                                rocblas_datatype_i32_r, rocblas_gemm_algo_standard, 0, 0); });
            report("gemm_ex_i8TN", n, ms, n3);
        }
        hipFree(A); hipFree(B); hipFree(C);
    }
    rocblas_destroy_handle(h);
    return 0;
}
