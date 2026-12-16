// optimize_capi.h: interface of the optimization kernels (lp_neon.cpp, kkt_neon.cpp, dp.cpp).
// Matrices are row-major doubles and all sizes are 32-bit integers.

#pragma once

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

// Solves the dense n x n system A x = b by LU with partial pivoting. Writes x (length n).
// Returns 0, or -1 if singular.
int32_t sgk_linsolve(int32_t n, const double *A, const double *b, double *x);

// Solves the equality-constrained quadratic program
//
//     minimise   1/2 x' Q x + c' x      subject to   A x = b
//
// from its Karush-Kuhn-Tucker system
//
//     [ Q  -A' ] [ x      ]   [ -c ]
//     [ A   0  ] [ lambda ] = [  b ]
//
// so that grad f(x*) = A' lambda and, by the envelope theorem, lambda_j = d f* / d b_j, the shadow
// price of constraint j. Q is n x n symmetric, A is m x n, c has length n and b length m. Writes x
// (length n) and lambda (length m). Returns 0, or -1 if the KKT matrix is singular.
int32_t sgk_qp_kkt_solve(int32_t n, int32_t m, const double *Q,
                         const double *A, const double *c, const double *b,
                         double *x, double *lambda);

// Solves max c'x s.t. A x <= b (b >= 0), x >= 0 by a single-phase tableau simplex. c has length n, A is
// m x n, b has length m. Writes x (length n) and returns the optimum; *status is 0 at an optimum, -1 if
// the program is unbounded and -2 if the iteration limit was reached.
double sgk_lp_max_le(int32_t n, int32_t m, const double *c, const double *A,
                     const double *b, double *x, int32_t *status);

// 0/1 knapsack over n items with nonnegative integer weights. Writes the chosen item indices
// (ascending) to take_out (length at least n) and their number to *take_count; returns the best value.
double sgk_knapsack01(int32_t n, const int32_t *weights, const double *values,
                      int32_t capacity, int32_t *take_out, int32_t *take_count);

// Stagewise allocation of an integer budget to maximise the total return, where returns[k * rowlen + x]
// is the return of giving x units to stage k. Writes the allocation to alloc_out (length stages);
// returns the best total.
double sgk_dp_allocate(int32_t stages, int32_t budget, const double *returns,
                       int32_t rowlen, int32_t *alloc_out);

#ifdef __cplusplus
}
#endif
