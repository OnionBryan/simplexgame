//go:build darwin && m5native

/* The build constraint above is consumed by the Go toolchain: this file is symlinked
 * into a Go package (so that editing it correctly invalidates Go's build cache), and
 * without the constraint the Go build sees an orphaned C++ source whenever the cgo
 * bindings are tagged out. C and C++ compilers treat it as a comment; CMake is
 * unaffected. */

#include "linarm/gametheory.h"
#include "gt/zerosum.hpp"
#include <cmath>
#include <vector>
#include <algorithm>
#include <stdexcept>

#if defined(__aarch64__)
#include <arm_neon.h>
#endif

static inline int popcount_u32(uint32_t x) {
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_popcount(x);
#else
    int c = 0;
    while (x) { x &= (x - 1u); ++c; }
    return c;
#endif
}

/* When this translation unit is compiled directly into a consumer that ALSO links
 * liboptimize (which compiles the same source), both copies define these symbols.
 * The consumer defines LINARM_GT_WEAK_SYMBOLS so its copy is weak and the linker
 * coalesces to liboptimize's strong one. The two are the same source, so the merge is
 * ABI-identical. When this is the only copy, the weak definition is used normally. */
#ifdef LINARM_GT_WEAK_SYMBOLS
#pragma weak linarm_shapley_value_f64
#pragma weak linarm_ky_fan_minimax_f64
#endif

extern "C" {

int linarm_ky_fan_extragradient_f64(int n, int m, const double* A, const double* c, const double* b,
                                   double* x_out, double* y_out, int max_iter, double tol);

// Fast exact Shapley value computation
int linarm_shapley_value_f64(int n, const double* v, double* phi) {
    if (n <= 0 || n > 31) return -1;
    
    // Initialize phi to 0
    for (int i = 0; i < n; ++i) {
        phi[i] = 0.0;
    }

    // Precompute factorials
    std::vector<double> fact(n + 1, 1.0);
    for (int i = 1; i <= n; ++i) {
        fact[i] = fact[i - 1] * i;
    }

    uint32_t num_coalitions = 1u << n;
    
    // We can precompute the weights for a given coalition size
    std::vector<double> weight(n);
    for (int s = 0; s < n; ++s) {
        weight[s] = (fact[s] * fact[n - s - 1]) / fact[n];
    }

    // Outer loop over coalitions (parallelizable)
    #ifdef _OPENMP
    #pragma omp parallel for
    #endif
    for (uint32_t S = 0; S < num_coalitions; ++S) {
        int sSize = popcount_u32(S);
        if (sSize == n) continue; // Full coalition has no one to add
        
        double current_v = v[S];
        double current_weight = weight[sSize];

        for (int i = 0; i < n; ++i) {
            if ((S & (1u << i)) == 0) {
                uint32_t S_union_i = S | (1u << i);
                double marg = v[S_union_i] - current_v;
                
                #ifdef _OPENMP
                #pragma omp atomic
                #endif
                phi[i] += current_weight * marg;
            }
        }
    }
    
    return 0;
}

// Projection onto the standard simplex (Delta_n)
static void project_simplex(int n, double* x) {
    std::vector<double> u(x, x + n);
    std::sort(u.begin(), u.end(), std::greater<double>());
    double sum = 0.0;
    double rho = 0.0;
    for (int i = 0; i < n; ++i) {
        sum += u[i];
        double val = u[i] - (sum - 1.0) / (i + 1);
        if (val > 0) {
            rho = (sum - 1.0) / (i + 1);
        } else {
            break;
        }
    }
    for (int i = 0; i < n; ++i) {
        x[i] = std::max(x[i] - rho, 0.0);
    }
}

// Row dot, y contiguous. -O2 emits fmul.2d plus a chain of scalar fadd
// (one lane extracted at a time). Four fmla accumulators and one pairwise
// add at the end of the row keep the reduction in the vector unit.
static double dot_row(const double* a, const double* y, int m) {
#if defined(__aarch64__)
    int j = 0;
    float64x2_t a0 = vdupq_n_f64(0.0);
    float64x2_t a1 = vdupq_n_f64(0.0);
    float64x2_t a2 = vdupq_n_f64(0.0);
    float64x2_t a3 = vdupq_n_f64(0.0);
    for (; j + 8 <= m; j += 8) {
        a0 = vfmaq_f64(a0, vld1q_f64(a + j), vld1q_f64(y + j));
        a1 = vfmaq_f64(a1, vld1q_f64(a + j + 2), vld1q_f64(y + j + 2));
        a2 = vfmaq_f64(a2, vld1q_f64(a + j + 4), vld1q_f64(y + j + 4));
        a3 = vfmaq_f64(a3, vld1q_f64(a + j + 6), vld1q_f64(y + j + 6));
    }
    a0 = vaddq_f64(a0, a1);
    a2 = vaddq_f64(a2, a3);
    a0 = vaddq_f64(a0, a2);
    double s = vaddvq_f64(a0);
    // Leave the tail scalar. -O2 will otherwise re-vectorize it into the
    // lane-extract fadd chain this kernel exists to avoid.
    #if defined(__clang__)
    #pragma clang loop vectorize(disable) interleave(disable)
    #endif
    for (; j < m; ++j) s += a[j] * y[j];
    return s;
#else
    double s = 0.0;
    for (int j = 0; j < m; ++j) s += a[j] * y[j];
    return s;
#endif
}

// g += A^T x, A row-major n by m. -O2 walks the column with a scalar
// strided fmadd and only vectorizes the useless m == 1 case. Broadcast
// x[i] and fmla it across a chunk of the row.
static void gemv_at(double* g, const double* A, const double* x, int n, int m) {
#if defined(__aarch64__)
    int j = 0;
    for (; j + 4 <= m; j += 4) {
        float64x2_t a0 = vld1q_f64(g + j);
        float64x2_t a1 = vld1q_f64(g + j + 2);
        for (int i = 0; i < n; ++i) {
            const float64x2_t xi = vdupq_n_f64(x[i]);
            const double* row = A + static_cast<long>(i) * m + j;
            a0 = vfmaq_f64(a0, vld1q_f64(row), xi);
            a1 = vfmaq_f64(a1, vld1q_f64(row + 2), xi);
        }
        vst1q_f64(g + j, a0);
        vst1q_f64(g + j + 2, a1);
    }
    for (; j < m; ++j) {
        double s = g[j];
        for (int i = 0; i < n; ++i) s += A[static_cast<long>(i) * m + j] * x[i];
        g[j] = s;
    }
#else
    for (int j = 0; j < m; ++j) {
        double s = g[j];
        for (int i = 0; i < n; ++i) s += A[static_cast<long>(i) * m + j] * x[i];
        g[j] = s;
    }
#endif
}

// Reverse sweep of f = x' A y + c' x - b' y. The output cotangent is 1.
// cot_x and cot_y are the duals of the two strategy blocks: the vectors
// that pair with a tangent (dx, dy) to give the directional derivative.
extern "C" void bilinear_cotangents_f64(const double* A, const double* c, const double* b,
                                       const double* x, const double* y,
                                       double* cot_x, double* cot_y, int n, int m) {
    for (int i = 0; i < n; ++i)
        cot_x[i] = c[i] + dot_row(A + static_cast<long>(i) * m, y, m);
    for (int j = 0; j < m; ++j) cot_y[j] = -b[j];
    gemv_at(cot_y, A, x, n, m);
}

// Solves a continuous zero-sum game (Ky Fan minimax inequality)
// using the Extragradient Method for a bilinear saddle point problem:
// min_x max_y (x^T A y + c^T x - b^T y)
// over the standard simplices Delta_n and Delta_m.
int linarm_ky_fan_minimax_f64(int n, int m, const double* A, const double* c, const double* b, double* x_out, double* y_out, int max_iter, double tol) {
    if (n <= 0 || m <= 0) return -1;

    // Bilinear saddle on simplices Delta_n x Delta_m:
    // min_x max_y (x^T A y + c^T x - b^T y)
    // Identically equals zero-sum game with payoff M_{ij} = A_{ij} + c_i - b_j.
    // Transpose P = M^T (m x n): y maximizes y^T P x, x minimizes y^T P x.
    // Solve via exact LP simplex tableau to machine precision (10^-15) in 1-2 pivots.
    std::vector<std::vector<double>> P(static_cast<size_t>(m), std::vector<double>(static_cast<size_t>(n), 0.0));
    bool valid = true;
    for (int i = 0; i < n && valid; ++i) {
        for (int j = 0; j < m && valid; ++j) {
            double v = A[static_cast<size_t>(i * m + j)] + c[i] - b[j];
            if (std::isnan(v) || std::isinf(v)) valid = false;
            P[static_cast<size_t>(j)][static_cast<size_t>(i)] = v;
        }
    }
    if (valid) {
        gt::ZeroSumSolution sol = gt::solve_zero_sum(P);
        if (sol.ok && sol.col.size() == static_cast<size_t>(n) && sol.row.size() == static_cast<size_t>(m)) {
            for (int i = 0; i < n; ++i) x_out[i] = sol.col[i];
            for (int j = 0; j < m; ++j) y_out[j] = sol.row[j];
            return 0;
        }
    }

    return linarm_ky_fan_extragradient_f64(n, m, A, c, b, x_out, y_out, max_iter, tol);
}

// Extragradient fallback (Korpelevich). Returns 0 when the projected step
// falls below tol, and 1 if the iteration budget runs out.
extern "C" int linarm_ky_fan_extragradient_f64(int n, int m, const double* A, const double* c, const double* b,
                                              double* x_out, double* y_out, int max_iter, double tol) {
    std::vector<double> x(n, 1.0 / n);
    std::vector<double> y(m, 1.0 / m);
    std::vector<double> x_bar(n, 0.0);
    std::vector<double> y_bar(m, 0.0);
    std::vector<double> grad_x(n, 0.0);
    std::vector<double> grad_y(m, 0.0);
    std::vector<double> grad_x_bar(n, 0.0);
    std::vector<double> grad_y_bar(m, 0.0);

    // ||A||_2 <= ||A||_F. Korpelevich needs a step strictly below 1/||A||_2.
    // max|A_ij| is not that constant: a rank-1 matrix of ones has spectral
    // norm sqrt(n m) and largest entry 1.
    double fro = 0.0;
    for (int i = 0; i < n * m; ++i) fro += A[i] * A[i];
    const double L = std::sqrt(fro);
    const double step = (L > 0.0) ? (0.5 / L) : 1.0;

    std::vector<double> next_x(n), next_y(m);
    bool converged = false;
    for (int iter = 0; iter < max_iter; ++iter) {
        bilinear_cotangents_f64(A, c, b, x.data(), y.data(), grad_x.data(), grad_y.data(), n, m);
        
        // Extrapolation step
        for (int i = 0; i < n; ++i) x_bar[i] = x[i] - step * grad_x[i];
        for (int j = 0; j < m; ++j) y_bar[j] = y[j] + step * grad_y[j];
        
        project_simplex(n, x_bar.data());
        project_simplex(m, y_bar.data());
        
        bilinear_cotangents_f64(A, c, b, x_bar.data(), y_bar.data(), grad_x_bar.data(), grad_y_bar.data(), n, m);
        
        for (int i = 0; i < n; ++i) next_x[i] = x[i] - step * grad_x_bar[i];
        for (int j = 0; j < m; ++j) next_y[j] = y[j] + step * grad_y_bar[j];
        project_simplex(n, next_x.data());
        project_simplex(m, next_y.data());

        double diff = 0.0;
        for (int i = 0; i < n; ++i) diff += std::abs(next_x[i] - x[i]);
        for (int j = 0; j < m; ++j) diff += std::abs(next_y[j] - y[j]);
        x.swap(next_x);
        y.swap(next_y);
        if (diff < tol) {
            converged = true;
            break;
        }
    }

    for (int i = 0; i < n; ++i) x_out[i] = x[i];
    for (int j = 0; j < m; ++j) y_out[j] = y[j];
    return converged ? 0 : 1;
}

int32_t forged_shapley_value(int32_t n, const double *v, double *phi) {
    return linarm_shapley_value_f64(n, v, phi);
}

int32_t forged_ky_fan_minimax(int32_t n, int32_t m, const double *A,
                              const double *c, const double *b,
                              double *x_out, double *y_out,
                              int32_t max_iter, double tol) {
    return linarm_ky_fan_minimax_f64(n, m, A, c, b, x_out, y_out, max_iter, tol);
}

} // extern "C"

