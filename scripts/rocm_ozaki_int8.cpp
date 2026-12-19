// rocm_ozaki_int8.cpp - FP64 GEMM emulated by int8 slices (Ozaki scheme) on rocBLAS, accuracy and time.
//
// Claude Generated (Dec 1, 2026). Stand-alone measurement program, not part of the curcuma build.
//
// Build: /opt/rocm/bin/hipcc -O2 --offload-arch=gfx1200 rocm_ozaki_int8.cpp -o rocm_ozaki_int8 -lrocblas -lrocsolver
// Run:   ./rocm_ozaki_int8 acc        accuracy, s = 3..9, four matrix classes (n = 512 full reference,
//                                     SCF class n = 1024 full reference, n = 3222 sampled reference)
//        ./rocm_ozaki_int8 time N K   time of C(N x N) = A(N x K) B(K x N), s = 3..9, against rocblas_dgemm
//        a trailing argument "lt" runs the int8 GEMMs through hipBLASLt instead of rocblas_gemm_ex; needs the build
//        with -DUSE_HIPBLASLT -lhipblaslt. hipBLASLt: TN int8 -> int32, heuristic asked for 32 algorithms (workspace
//        limit 64 MiB), the fastest on this shape (median of 3, beta = 0) is used for all products.
//
// Scheme. Row i of A is scaled by 2^-e_i, column j of B by 2^-f_j (e_i, f_j from frexp of the row/column
// maximum, so every scaled entry lies in (-1, 1)). Each scaled entry a is split into s signed 7-bit digits:
// a = sum_t d_t 2^(-7t) + r, d_t = trunc(128 * remainder), |d_t| <= 127. The digit products A_t B_u with
// t + u <= s + 1 (s(s+1)/2 products) run as rocblas_gemm_ex int8 x int8 -> int32 (exact while
// k * s * 127^2 < 2^31). Products with the same g = t + u are summed in int32 (beta = 1), then added in FP64:
// C_ij += 2^(e_i + f_j - 7g) * Cint_ij, from the largest g down. A slices are stored transposed (op = T),
// the faster int8 layout on gfx1200 (see rocm_gemm_rates).
// Reference: long double (x87, 64-bit mantissa) dot products, all elements or 1000 random elements.
// Error metrics, all maxima over the reference elements:
//   rel  = |C - Cref| / |Cref|
//   cw   = |C - Cref| / (|A||B|)_ij        (componentwise bound scale)
//   nrm  = |C - Cref| / max|Cref|
#include <hip/hip_runtime.h>
#include <rocblas/rocblas.h>
#include <rocsolver/rocsolver.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <vector>

#define HIPCHECK(x) do { hipError_t e_ = (x); if (e_ != hipSuccess) { \
    std::fprintf(stderr, "HIP error %s at %s:%d\n", hipGetErrorString(e_), __FILE__, __LINE__); std::exit(1);} } while (0)
#define RBCHECK(x) do { rocblas_status s_ = (x); if (s_ != rocblas_status_success) { \
    std::fprintf(stderr, "rocBLAS error %s at %s:%d\n", rocblas_status_to_string(s_), __FILE__, __LINE__); std::exit(1);} } while (0)

// ---------------- device kernels ----------------
// Row exponent of A (m x k, column major): e_i with max_l |A_il| = f 2^e_i, f in [0.5, 1).
__global__ void row_exponent(const double* A, int m, int k, int* e)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= m) return;
    double mx = 0.0;
    for (int l = 0; l < k; ++l) mx = fmax(mx, fabs(A[i + (size_t)l * m]));
    int ex = 0;
    if (mx > 0.0) frexp(mx, &ex);
    e[i] = ex;
}
// Column exponent of B (k x n, column major), one block per column.
__global__ void col_exponent(const double* B, int k, int* f)
{
    __shared__ double red[256];
    int j = blockIdx.x;
    double mx = 0.0;
    for (int l = threadIdx.x; l < k; l += blockDim.x) mx = fmax(mx, fabs(B[l + (size_t)j * k]));
    red[threadIdx.x] = mx;
    __syncthreads();
    for (int w = blockDim.x / 2; w > 0; w >>= 1) {
        if (threadIdx.x < w) red[threadIdx.x] = fmax(red[threadIdx.x], red[threadIdx.x + w]);
        __syncthreads();
    }
    if (threadIdx.x == 0) { int ex = 0; if (red[0] > 0.0) frexp(red[0], &ex); f[j] = ex; }
}
// Slices of A, written transposed (k x m column major = A row major): At_t[l + i k].
__global__ void slice_A(const double* A, int m, int k, const int* e, int s, int8_t* At)
{
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    size_t mk = (size_t)m * k;
    if (idx >= mk) return;
    int l = (int)(idx % k), i = (int)(idx / k); // output-coalesced
    double a = ldexp(A[i + (size_t)l * m], -e[i]);
    for (int t = 0; t < s; ++t) {
        a *= 128.0;
        double d = trunc(a);
        a -= d;
        At[(size_t)t * mk + idx] = (int8_t)d;
    }
}
// Slices of B (k x n column major), same layout.
__global__ void slice_B(const double* B, int k, int n, const int* f, int s, int8_t* Bs)
{
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    size_t kn = (size_t)k * n;
    if (idx >= kn) return;
    int j = (int)(idx / k);
    double b = ldexp(B[idx], -f[j]);
    for (int t = 0; t < s; ++t) {
        b *= 128.0;
        double d = trunc(b);
        b -= d;
        Bs[(size_t)t * kn + idx] = (int8_t)d;
    }
}
// C_ij (+)= 2^(e_i + f_j - 7 g) * Cint_ij
__global__ void accumulate(double* C, const int32_t* Ci, int m, int n, const int* e, const int* f, int g, int first)
{
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= (size_t)m * n) return;
    int i = (int)(idx % m), j = (int)(idx / m);
    double v = ldexp((double)Ci[idx], e[i] + f[j] - 7 * g);
    C[idx] = first ? v : C[idx] + v;
}

// ---------------- optional hipBLASLt int8 GEMM ----------------
static bool g_use_lt = false;
#if defined(USE_HIPBLASLT) && __has_include(<hipblaslt/hipblaslt.h>)
#include <hipblaslt/hipblaslt.h>
#define HAVE_LT 1
#define LTCHECK(x) do { hipblasStatus_t s_ = (x); if (s_ != HIPBLAS_STATUS_SUCCESS) { \
    std::fprintf(stderr, "hipBLASLt error %d at %s:%d\n", (int)s_, __FILE__, __LINE__); std::exit(1);} } while (0)
static hipblasLtHandle_t g_lt = nullptr;
static void* g_ws = nullptr;
static const size_t g_wsBytes = 64ull << 20;
// C(m x n, int32) = beta C + A^T B, A stored k x m, B stored k x n (int8)
struct LtGemm {
    hipblasLtMatmulDesc_t desc = nullptr;
    hipblasLtMatrixLayout_t la = nullptr, lb = nullptr, lc = nullptr;
    hipblasLtMatmulAlgo_t algo;
    int m, n, k, nalgo = 0, best = -1;
    LtGemm(int m_, int n_, int k_, const int8_t* A, const int8_t* B, int32_t* C) : m(m_), n(n_), k(k_)
    {
        if (!g_lt) { LTCHECK(hipblasLtCreate(&g_lt)); HIPCHECK(hipMalloc(&g_ws, g_wsBytes)); }
        LTCHECK(hipblasLtMatmulDescCreate(&desc, HIPBLAS_COMPUTE_32I, HIP_R_32I));
        int32_t opa = HIPBLAS_OP_T, opb = HIPBLAS_OP_N;
        LTCHECK(hipblasLtMatmulDescSetAttribute(desc, HIPBLASLT_MATMUL_DESC_TRANSA, &opa, sizeof opa));
        LTCHECK(hipblasLtMatmulDescSetAttribute(desc, HIPBLASLT_MATMUL_DESC_TRANSB, &opb, sizeof opb));
        LTCHECK(hipblasLtMatrixLayoutCreate(&la, HIP_R_8I, k, m, k));
        LTCHECK(hipblasLtMatrixLayoutCreate(&lb, HIP_R_8I, k, n, k));
        LTCHECK(hipblasLtMatrixLayoutCreate(&lc, HIP_R_32I, m, n, m));
        hipblasLtMatmulPreference_t pref;
        LTCHECK(hipblasLtMatmulPreferenceCreate(&pref));
        uint64_t wsl = g_wsBytes;
        LTCHECK(hipblasLtMatmulPreferenceSetAttribute(pref, HIPBLASLT_MATMUL_PREF_MAX_WORKSPACE_BYTES, &wsl, sizeof wsl));
        hipblasLtMatmulHeuristicResult_t res[32];
        LTCHECK(hipblasLtMatmulAlgoGetHeuristic(g_lt, desc, la, lb, lc, lc, pref, 32, res, &nalgo));
        hipblasLtMatmulPreferenceDestroy(pref);
        if (nalgo == 0) { std::fprintf(stderr, "hipBLASLt: no int8 algorithm\n"); std::exit(1); }
        hipEvent_t a, b; HIPCHECK(hipEventCreate(&a)); HIPCHECK(hipEventCreate(&b));
        double bestms = 1e30;
        int32_t al = 1, be = 0;
        for (int i = 0; i < nalgo; ++i) {
            if (res[i].state != HIPBLAS_STATUS_SUCCESS || res[i].workspaceSize > g_wsBytes) continue;
            if (hipblasLtMatmul(g_lt, desc, &al, A, la, B, lb, &be, C, lc, C, lc, &res[i].algo, g_ws, g_wsBytes, 0) != HIPBLAS_STATUS_SUCCESS) continue;
            std::vector<float> t;
            for (int r = 0; r < 3; ++r) {
                HIPCHECK(hipEventRecord(a));
                hipblasLtMatmul(g_lt, desc, &al, A, la, B, lb, &be, C, lc, C, lc, &res[i].algo, g_ws, g_wsBytes, 0);
                HIPCHECK(hipEventRecord(b)); HIPCHECK(hipEventSynchronize(b));
                float ms; HIPCHECK(hipEventElapsedTime(&ms, a, b)); t.push_back(ms);
            }
            std::sort(t.begin(), t.end());
            if (t[1] < bestms) { bestms = t[1]; best = i; algo = res[i].algo; }
        }
        hipEventDestroy(a); hipEventDestroy(b);
        if (best < 0) { std::fprintf(stderr, "hipBLASLt: no int8 algorithm ran\n"); std::exit(1); }
    }
    ~LtGemm() { hipblasLtMatrixLayoutDestroy(la); hipblasLtMatrixLayoutDestroy(lb); hipblasLtMatrixLayoutDestroy(lc); hipblasLtMatmulDescDestroy(desc); }
    void run(const int8_t* A, const int8_t* B, int32_t* C, int32_t beta)
    {
        int32_t al = 1;
        LTCHECK(hipblasLtMatmul(g_lt, desc, &al, A, la, B, lb, &beta, C, lc, C, lc, &algo, g_ws, g_wsBytes, 0));
    }
};
#endif

// ---------------- emulated GEMM ----------------
struct Ozaki {
    int m, n, k, s;
    int *e = nullptr, *f = nullptr;
    int8_t *As = nullptr, *Bs = nullptr;
    int32_t* Ci = nullptr;
    size_t bytes = 0;
#ifdef HAVE_LT
    LtGemm* lt = nullptr;
#endif
    Ozaki(int m_, int n_, int k_, int s_) : m(m_), n(n_), k(k_), s(s_)
    {
        HIPCHECK(hipMalloc(&e, m * sizeof(int)));
        HIPCHECK(hipMalloc(&f, n * sizeof(int)));
        HIPCHECK(hipMalloc(&As, (size_t)s * m * k));
        HIPCHECK(hipMalloc(&Bs, (size_t)s * k * n));
        HIPCHECK(hipMalloc(&Ci, (size_t)m * n * 4));
        bytes = (size_t)s * ((size_t)m * k + (size_t)k * n) + (size_t)m * n * 4 + (m + n) * sizeof(int);
#ifdef HAVE_LT
        if (g_use_lt) { HIPCHECK(hipMemset(As, 1, (size_t)m * k)); HIPCHECK(hipMemset(Bs, 1, (size_t)k * n)); lt = new LtGemm(m, n, k, As, Bs, Ci); }
#endif
    }
    ~Ozaki() {
#ifdef HAVE_LT
        delete lt;
#endif
        hipFree(e); hipFree(f); hipFree(As); hipFree(Bs); hipFree(Ci); }
    // times (ms) of split, int8 GEMMs, FP64 accumulation, if ev != nullptr
    void run(rocblas_handle h, const double* A, const double* B, double* C, double* tms = nullptr)
    {
        hipEvent_t ev[3];
        if (tms) { for (auto& x : ev) HIPCHECK(hipEventCreate(&x)); HIPCHECK(hipEventRecord(ev[0])); }
        row_exponent<<<(m + 255) / 256, 256>>>(A, m, k, e);
        col_exponent<<<n, 256>>>(B, k, f);
        size_t mk = (size_t)m * k, kn = (size_t)k * n, mn = (size_t)m * n;
        slice_A<<<(unsigned)((mk + 255) / 256), 256>>>(A, m, k, e, s, As);
        slice_B<<<(unsigned)((kn + 255) / 256), 256>>>(B, k, n, f, s, Bs);
        if (tms) HIPCHECK(hipEventRecord(ev[1]));
        double tg = 0, ta = 0;
        hipEvent_t g0, g1, g2;
        if (tms) { HIPCHECK(hipEventCreate(&g0)); HIPCHECK(hipEventCreate(&g1)); HIPCHECK(hipEventCreate(&g2)); }
        bool first = true;
        for (int g = s + 1; g >= 2; --g) {
            if (tms) HIPCHECK(hipEventRecord(g0));
            for (int t = 1; t <= g - 1; ++t) {
                int u = g - t;
                int32_t al = 1, be = (t == 1) ? 0 : 1;
#ifdef HAVE_LT
                if (lt) { lt->run(As + (size_t)(t - 1) * mk, Bs + (size_t)(u - 1) * kn, Ci, be); continue; }
#endif
                RBCHECK(rocblas_gemm_ex(h, rocblas_operation_transpose, rocblas_operation_none, m, n, k, &al,
                                        As + (size_t)(t - 1) * mk, rocblas_datatype_i8_r, k,
                                        Bs + (size_t)(u - 1) * kn, rocblas_datatype_i8_r, k, &be,
                                        Ci, rocblas_datatype_i32_r, m, Ci, rocblas_datatype_i32_r, m,
                                        rocblas_datatype_i32_r, rocblas_gemm_algo_standard, 0, 0));
            }
            if (tms) HIPCHECK(hipEventRecord(g1));
            accumulate<<<(unsigned)((mn + 255) / 256), 256>>>(C, Ci, m, n, e, f, g, first ? 1 : 0);
            first = false;
            if (tms) {
                HIPCHECK(hipEventRecord(g2));
                HIPCHECK(hipEventSynchronize(g2));
                float a = 0, b = 0;
                HIPCHECK(hipEventElapsedTime(&a, g0, g1));
                HIPCHECK(hipEventElapsedTime(&b, g1, g2));
                tg += a; ta += b;
            }
        }
        if (tms) {
            float sp = 0;
            HIPCHECK(hipEventElapsedTime(&sp, ev[0], ev[1]));
            tms[0] = sp; tms[1] = tg; tms[2] = ta;
            for (auto& x : ev) hipEventDestroy(x);
            hipEventDestroy(g0); hipEventDestroy(g1); hipEventDestroy(g2);
        }
    }
};

// ---------------- host helpers ----------------
static std::mt19937_64 rng(20261201ull);
static double urand() { return std::uniform_real_distribution<double>(-1.0, 1.0)(rng); }

// matrix classes, column major m x k
static std::vector<double> make_matrix(const std::string& cls, int m, int k)
{
    std::vector<double> M((size_t)m * k);
    for (int l = 0; l < k; ++l)
        for (int i = 0; i < m; ++i) {
            double v = urand();
            if (cls == "decay") v *= std::exp(-std::abs(i - l) / 10.0);
            if (cls == "rowscale") v *= std::pow(10.0, -6.0 * i / m);
            M[i + (size_t)l * m] = v;
        }
    return M;
}

// P = Q diag(occ) Q^T, Q from QR of a random n x n matrix, occ = 2 for the first n/2 columns.
static std::vector<double> make_density(rocblas_handle h, int n)
{
    std::vector<double> R((size_t)n * n);
    for (auto& x : R) x = urand();
    double *dR, *dtau, *dP;
    HIPCHECK(hipMalloc(&dR, R.size() * 8));
    HIPCHECK(hipMalloc(&dtau, n * 8));
    HIPCHECK(hipMalloc(&dP, R.size() * 8));
    HIPCHECK(hipMemcpy(dR, R.data(), R.size() * 8, hipMemcpyHostToDevice));
    RBCHECK(rocsolver_dgeqrf(h, n, n, dR, n, dtau));
    RBCHECK(rocsolver_dorgqr(h, n, n, n, dR, n, dtau));
    double al = 2.0, be = 0.0;
    int nocc = n / 2;
    RBCHECK(rocblas_dgemm(h, rocblas_operation_none, rocblas_operation_transpose, n, n, nocc, &al, dR, n, dR, n, &be, dP, n));
    std::vector<double> P(R.size());
    HIPCHECK(hipMemcpy(P.data(), dP, P.size() * 8, hipMemcpyDeviceToHost));
    hipFree(dR); hipFree(dtau); hipFree(dP);
    return P;
}

struct Ref { std::vector<int> i, j; std::vector<long double> c, absab; };

static Ref reference(const std::vector<double>& A, const std::vector<double>& B, int m, int n, int k, int samples)
{
    Ref r;
    if (samples <= 0) {
        for (int j = 0; j < n; ++j) for (int i = 0; i < m; ++i) { r.i.push_back(i); r.j.push_back(j); }
    } else {
        std::mt19937_64 g(7ull);
        for (int t = 0; t < samples; ++t) { r.i.push_back((int)(g() % m)); r.j.push_back((int)(g() % n)); }
    }
    r.c.resize(r.i.size()); r.absab.resize(r.i.size());
    for (size_t t = 0; t < r.i.size(); ++t) {
        long double s = 0, a = 0;
        int i = r.i[t], j = r.j[t];
        for (int l = 0; l < k; ++l) {
            long double p = (long double)A[i + (size_t)l * m] * (long double)B[l + (size_t)j * k];
            s += p; a += fabsl(p);
        }
        r.c[t] = s; r.absab[t] = a;
    }
    return r;
}

static void errors(const Ref& r, const std::vector<double>& C, int m, double out[3])
{
    long double cmax = 0;
    for (auto c : r.c) cmax = std::max(cmax, fabsl(c));
    long double rel = 0, cw = 0, nrm = 0;
    for (size_t t = 0; t < r.c.size(); ++t) {
        long double d = fabsl((long double)C[r.i[t] + (size_t)r.j[t] * m] - r.c[t]);
        if (r.c[t] != 0) rel = std::max(rel, d / fabsl(r.c[t]));
        if (r.absab[t] != 0) cw = std::max(cw, d / r.absab[t]);
        nrm = std::max(nrm, d / cmax);
    }
    out[0] = (double)rel; out[1] = (double)cw; out[2] = (double)nrm;
}

static void accuracy_case(rocblas_handle h, const std::string& cls, int n, int samples)
{
    std::vector<double> A, B;
    if (cls == "density") { A = make_density(h, n); B = A; }
    else { A = make_matrix(cls, n, n); B = make_matrix(cls, n, n); }
    Ref r = reference(A, B, n, n, n, samples);
    double *dA, *dB, *dC;
    size_t nn = (size_t)n * n;
    HIPCHECK(hipMalloc(&dA, nn * 8)); HIPCHECK(hipMalloc(&dB, nn * 8)); HIPCHECK(hipMalloc(&dC, nn * 8));
    HIPCHECK(hipMemcpy(dA, A.data(), nn * 8, hipMemcpyHostToDevice));
    HIPCHECK(hipMemcpy(dB, B.data(), nn * 8, hipMemcpyHostToDevice));
    std::vector<double> C(nn);
    double er[3];
    double al = 1, be = 0;
    RBCHECK(rocblas_dgemm(h, rocblas_operation_none, rocblas_operation_none, n, n, n, &al, dA, n, dB, n, &be, dC, n));
    HIPCHECK(hipMemcpy(C.data(), dC, nn * 8, hipMemcpyDeviceToHost));
    errors(r, C, n, er);
    std::printf("ACC class=%-9s n=%5d ref=%-6s method=dgemm  rel=%.3e cw=%.3e nrm=%.3e\n", cls.c_str(), n,
                samples > 0 ? "sample" : "full", er[0], er[1], er[2]);
    for (int s = 3; s <= 9; ++s) {
        Ozaki oz(n, n, n, s);
        oz.run(h, dA, dB, dC);
        HIPCHECK(hipDeviceSynchronize());
        HIPCHECK(hipMemcpy(C.data(), dC, nn * 8, hipMemcpyDeviceToHost));
        errors(r, C, n, er);
        std::printf("ACC class=%-9s n=%5d ref=%-6s method=oz_s%d  rel=%.3e cw=%.3e nrm=%.3e\n", cls.c_str(), n,
                    samples > 0 ? "sample" : "full", s, er[0], er[1], er[2]);
        std::fflush(stdout);
    }
    hipFree(dA); hipFree(dB); hipFree(dC);
}

static double median(std::vector<double> v) { std::sort(v.begin(), v.end()); size_t h = v.size() / 2; return v.size() % 2 ? v[h] : 0.5 * (v[h - 1] + v[h]); }

static void timing_case(rocblas_handle h, int n, int k)
{
    std::vector<double> A = make_matrix("uniform", n, k), B = make_matrix("uniform", k, n);
    double *dA, *dB, *dC;
    HIPCHECK(hipMalloc(&dA, (size_t)n * k * 8)); HIPCHECK(hipMalloc(&dB, (size_t)k * n * 8)); HIPCHECK(hipMalloc(&dC, (size_t)n * n * 8));
    HIPCHECK(hipMemcpy(dA, A.data(), A.size() * 8, hipMemcpyHostToDevice));
    HIPCHECK(hipMemcpy(dB, B.data(), B.size() * 8, hipMemcpyHostToDevice));
    hipEvent_t a, b;
    HIPCHECK(hipEventCreate(&a)); HIPCHECK(hipEventCreate(&b));
    double al = 1, be = 0;
    std::vector<double> t;
    for (int r = 0; r < 13; ++r) {
        HIPCHECK(hipEventRecord(a));
        RBCHECK(rocblas_dgemm(h, rocblas_operation_none, rocblas_operation_none, n, n, k, &al, dA, n, dB, k, &be, dC, n));
        HIPCHECK(hipEventRecord(b)); HIPCHECK(hipEventSynchronize(b));
        float ms; HIPCHECK(hipEventElapsedTime(&ms, a, b));
        if (r >= 3) t.push_back(ms);
    }
    std::printf("TIME n=%5d k=%5d method=dgemm  total_ms=%9.3f\n", n, k, median(t));
    // sampled accuracy of this uniform case, for orientation
    Ref ref = reference(A, B, n, n, k, 1000);
    std::vector<double> C((size_t)n * n);
    for (int s = 3; s <= 9; ++s) {
        Ozaki oz(n, n, k, s);
        std::vector<double> tt, t0, t1, t2;
        for (int r = 0; r < 13; ++r) {
            double parts[3];
            HIPCHECK(hipEventRecord(a));
            oz.run(h, dA, dB, dC, parts);
            HIPCHECK(hipEventRecord(b)); HIPCHECK(hipEventSynchronize(b));
            float ms; HIPCHECK(hipEventElapsedTime(&ms, a, b));
            if (r >= 3) { tt.push_back(ms); t0.push_back(parts[0]); t1.push_back(parts[1]); t2.push_back(parts[2]); }
        }
        HIPCHECK(hipMemcpy(C.data(), dC, C.size() * 8, hipMemcpyDeviceToHost));
        double er[3];
        errors(ref, C, n, er);
        std::printf("TIME n=%5d k=%5d method=oz_s%d  total_ms=%9.3f split_ms=%8.3f gemm_ms=%9.3f accum_ms=%8.3f"
                    " n_gemm=%2d mem_MB=%7.1f nrm=%.2e\n", n, k, s, median(tt), median(t0), median(t1), median(t2),
                    s * (s + 1) / 2, oz.bytes / 1048576.0, er[2]);
        std::fflush(stdout);
    }
    hipFree(dA); hipFree(dB); hipFree(dC);
}

int main(int argc, char** argv)
{
    if (argc < 2) { std::fprintf(stderr, "usage: %s acc | time N K\n", argv[0]); return 1; }
    rocblas_handle h;
    rocblas_create_handle(&h);
    std::string mode = argv[1];
    if (std::string(argv[argc - 1]) == "lt") {
#ifdef HAVE_LT
        g_use_lt = true;
        std::printf("int8 GEMM backend: hipBLASLt %d.%d.%d\n", HIPBLASLT_VERSION_MAJOR, HIPBLASLT_VERSION_MINOR, HIPBLASLT_VERSION_PATCH);
#else
        std::fprintf(stderr, "built without hipBLASLt (-DUSE_HIPBLASLT -lhipblaslt)\n");
        return 1;
#endif
    }
    if (mode == "acc") {
        for (const char* c : {"uniform", "decay", "rowscale"}) accuracy_case(h, c, 512, 0);
        accuracy_case(h, "density", 1024, 0);
        for (const char* c : {"uniform", "rowscale"}) accuracy_case(h, c, 3222, 1000);
    } else if (mode == "time" && argc >= 4) {
        timing_case(h, std::atoi(argv[2]), std::atoi(argv[3]));
    }
    rocblas_destroy_handle(h);
    return 0;
}
