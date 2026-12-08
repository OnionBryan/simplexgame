// simplexgame: vendored from Forged-lab native/src/optimize with one change. The NEON intrinsics that were
// compiled only on Apple arm64 are replaced by sg_simd.h, which gives the same NEON loop on every ARM machine,
// SSE2 or AVX2 on x86-64, and the scalar loop elsewhere. On Apple arm64 the results are bit-identical to the
// original source.
// kkt_neon.cpp — NEON-vectorised dense LU solve and the KKT assembly for
// equality-constrained QPs (Lagrange multipliers + sensitivity). The hot loop is
// the elimination AXPY  row_i ← row_i − f·row_k, vectorised two doubles at a
// time with vfmsq_f64; a scalar tail and a non-NEON fallback keep it portable.

#include "optimize/optimize_capi.h"

#include <cmath>
#include <cstring>
#include <vector>

#include "sg_simd.h"

namespace {

// Gaussian elimination with partial pivoting on an n×n row-major system A|b,
// solving in place; b holds the solution on return. false ⇒ singular.
bool lu_solve(int n, std::vector<double> &A, std::vector<double> &b) {
    for (int k = 0; k < n; ++k) {
        // partial pivot: largest |A[i][k]| in column k
        int piv = k;
        double maxv = std::fabs(A[(size_t)k * n + k]);
        for (int i = k + 1; i < n; ++i) {
            double v = std::fabs(A[(size_t)i * n + k]);
            if (v > maxv) { maxv = v; piv = i; }
        }
        if (maxv < 1e-294) return false;
        if (piv != k) {
            for (int j = 0; j < n; ++j)
                std::swap(A[(size_t)k * n + j], A[(size_t)piv * n + j]);
            std::swap(b[k], b[piv]);
        }
        const double akk = A[(size_t)k * n + k];
        const double *rowk = &A[(size_t)k * n];
        for (int i = k + 1; i < n; ++i) {
            double *rowi = &A[(size_t)i * n];
            const double f = rowi[k] / akk;
            if (f == 0.0) continue;
            sgsimd::axpy_sub(rowi + k, rowk + k, f, n - k);
            b[i] -= f * b[k];
        }
    }
    // back substitution
    for (int i = n - 1; i >= 0; --i) {
        double s = b[i];
        const double *rowi = &A[(size_t)i * n];
        s = sgsimd::sub_dot(s, rowi + i + 1, b.data() + i + 1, n - i - 1);
        b[i] = s / rowi[i];
    }
    return true;
}

} // namespace

extern "C" {

int32_t forged_linsolve(int32_t n, const double *A, const double *b, double *x) {
    if (n <= 0) return -1;
    std::vector<double> a(A, A + (size_t)n * n);
    std::vector<double> bb(b, b + n);
    if (!lu_solve(n, a, bb)) return -1;
    std::memcpy(x, bb.data(), (size_t)n * sizeof(double));
    return 0;
}

int32_t forged_qp_kkt_solve(int32_t n, int32_t m, const double *Q,
                            const double *A, const double *c, const double *b,
                            double *x, double *lambda) {
    if (n <= 0 || m < 0) return -1;
    const int N = n + m;
    std::vector<double> K((size_t)N * N, 0.0);
    std::vector<double> rhs(N, 0.0);

    // Top-left block Q.
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            K[(size_t)i * N + j] = Q[(size_t)i * n + j];

    // Top-right −Aᵀ and bottom-left A (sign convention ⇒ λ = ∂f*/∂b).
    for (int r = 0; r < m; ++r) {
        for (int j = 0; j < n; ++j) {
            const double a = A[(size_t)r * n + j];
            K[(size_t)j * N + (n + r)] = -a;
            K[(size_t)(n + r) * N + j] = a;
        }
    }

    // rhs = [ −c ; b ].
    for (int i = 0; i < n; ++i) rhs[i] = -c[i];
    for (int r = 0; r < m; ++r) rhs[n + r] = b[r];

    if (!lu_solve(N, K, rhs)) return -1;
    std::memcpy(x, rhs.data(), (size_t)n * sizeof(double));
    if (m > 0) std::memcpy(lambda, rhs.data() + n, (size_t)m * sizeof(double));
    return 0;
}

} // extern "C"
