// simplexgame: vendored from Forged-lab native/src/optimize with one change. The NEON intrinsics that were
// compiled only on Apple arm64 are replaced by sg_simd.h, which gives the same NEON loop on every ARM machine,
// SSE2 or AVX2 on x86-64, and the scalar loop elsewhere. On Apple arm64 the results are bit-identical to the
// original source.
// lp_neon.cpp — NEON tableau simplex for the product-mix LP (item 3):
//   maximise cᵀx  subject to  A x ≤ b (b ≥ 0),  x ≥ 0.
// With b ≥ 0 the origin is feasible, so a single-phase Dantzig simplex (Bland's
// rule for anti-cycling) solves it — no artificial variables. The hot loop is
// the pivot-row elimination, vectorised two doubles at a time with vfmsq_f64.

#include "optimize/optimize_capi.h"

#include <cmath>
#include <limits>
#include <vector>

#include "sg_simd.h"

extern "C" double forged_lp_max_le(int32_t n, int32_t m, const double *c,
                                   const double *A, const double *b, double *x,
                                   int32_t *status) {
    const int cols = n + m; // structural + one slack per constraint
    const int W = cols + 1; // + RHS column
    std::vector<double> T((size_t)(m + 1) * W, 0.0);
    std::vector<int> basis(m);
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < n; ++j) T[(size_t)i * W + j] = A[(size_t)i * n + j];
        T[(size_t)i * W + (n + i)] = 1.0; // slack
        T[(size_t)i * W + cols] = b[i];
        basis[i] = n + i;
    }
    // Objective row holds −c; pivot until no negative reduced cost (⇒ max cᵀx).
    for (int j = 0; j < n; ++j) T[(size_t)m * W + j] = -c[j];

    const double eps = 1e-9;
    for (int iter = 0; iter < 100000; ++iter) {
        int enter = -1;
        for (int j = 0; j < cols; ++j) {
            if (T[(size_t)m * W + j] < -eps) { enter = j; break; } // Bland
        }
        if (enter == -1) break; // optimal

        int leave = -1;
        double best = std::numeric_limits<double>::infinity();
        for (int i = 0; i < m; ++i) {
            double a = T[(size_t)i * W + enter];
            if (a > eps) {
                double ratio = T[(size_t)i * W + cols] / a;
                if (ratio < best - eps ||
                    (std::fabs(ratio - best) <= eps && (leave == -1 || basis[i] < basis[leave]))) {
                    best = ratio;
                    leave = i;
                }
            }
        }
        if (leave == -1) { if (status) *status = -1; return 0.0; } // unbounded

        double *rowp = &T[(size_t)leave * W];
        const double piv = rowp[enter];
        for (int j = 0; j < W; ++j) rowp[j] /= piv;
        for (int i = 0; i <= m; ++i) {
            if (i == leave) continue;
            double *rowi = &T[(size_t)i * W];
            const double f = rowi[enter];
            if (f == 0.0) continue;
            sgsimd::axpy_sub(rowi, rowp, f, W);
        }
        basis[leave] = enter;
    }

    if (status) *status = 0;
    for (int j = 0; j < n; ++j) x[j] = 0.0;
    for (int i = 0; i < m; ++i)
        if (basis[i] < n) x[basis[i]] = T[(size_t)i * W + cols];
    return T[(size_t)m * W + cols]; // optimum value
}
