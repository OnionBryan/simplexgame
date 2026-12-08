// Forged-lab optimization kernels, vendored unchanged from native/src/optimize (lp_neon.cpp, kkt_neon.cpp,
// dp.cpp, optimize_capi.h): the product-mix simplex, the dense LU / KKT solve for equality-constrained
// quadratic programs with multipliers as shadow prices, and the knapsack and stagewise-allocation dynamic
// programs. Each source carries its own portable scalar loop; the NEON intrinsics are compiled only on Apple
// arm64, so the same files build and give the same results on every other platform.
// Also here: the six semirings of linarm/semiring.h in portable double precision.

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include "optimize/lp_neon.cpp"
#include "optimize/kkt_neon.cpp"
#include "optimize/dp.cpp"
#include "gt/lp.hpp"

using namespace Rcpp;

namespace {
// R matrices are column-major; the Forged C ABI is row-major.
std::vector<double> row_major(const NumericMatrix& M) {
    const int r = M.nrow(), c = M.ncol();
    std::vector<double> out(static_cast<std::size_t>(r) * static_cast<std::size_t>(c));
    for (int i = 0; i < r; ++i)
        for (int j = 0; j < c; ++j) out[static_cast<std::size_t>(i) * static_cast<std::size_t>(c) + static_cast<std::size_t>(j)] = M(i, j);
    return out;
}
}  // namespace

// max c'x s.t. Ax <= b (b >= 0), x >= 0 on forged_lp_max_le; shadow prices from the gt tableau.
// [[Rcpp::export]]
List c_forged_lp_max_le(NumericVector c, NumericMatrix A, NumericVector b) {
    const int m = A.nrow(), n = A.ncol();
    if (c.size() != n || b.size() != m) stop("dimensions of c, A and b do not agree");
    std::vector<double> a = row_major(A), cc(c.begin(), c.end()), bb(b.begin(), b.end()), x(static_cast<std::size_t>(n), 0.0);
    int32_t status = 0;
    const double opt = forged_lp_max_le(n, m, cc.data(), a.data(), bb.data(), x.data(), &status);
    std::vector<std::vector<double>> rows(static_cast<std::size_t>(m), std::vector<double>(static_cast<std::size_t>(n)));
    for (int i = 0; i < m; ++i) for (int j = 0; j < n; ++j) rows[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] = A(i, j);
    std::vector<double> y, dual; double opt2 = NA_REAL; int iters = 0;
    const bool ok2 = gt::simplex_max_le(rows, bb, cc, &opt2, &y, &dual, &iters);
    return List::create(_["status"] = static_cast<int>(status), _["objective"] = opt, _["x"] = NumericVector(x.begin(), x.end()),
                        _["dual"] = ok2 ? NumericVector(dual.begin(), dual.end()) : NumericVector(m, NA_REAL),
                        _["objective_check"] = ok2 ? opt2 : NA_REAL);
}

// min 1/2 x'Qx + c'x s.t. Ax = b on forged_qp_kkt_solve; lambda_j = d f* / d b_j.
// [[Rcpp::export]]
List c_forged_qp_kkt(NumericMatrix Q, NumericVector c, NumericMatrix A, NumericVector b) {
    const int n = Q.nrow(), m = A.nrow();
    if (Q.ncol() != n || c.size() != n || (m > 0 && A.ncol() != n) || b.size() != m) stop("dimensions of Q, c, A and b do not agree");
    std::vector<double> q = row_major(Q), a = row_major(A), cc(c.begin(), c.end()), bb(b.begin(), b.end());
    std::vector<double> x(static_cast<std::size_t>(n), 0.0), lam(static_cast<std::size_t>(std::max(m, 1)), 0.0);
    const int32_t st = forged_qp_kkt_solve(n, m, q.data(), a.data(), cc.data(), bb.data(), x.data(), lam.data());
    return List::create(_["status"] = static_cast<int>(st), _["x"] = NumericVector(x.begin(), x.end()),
                        _["lambda"] = NumericVector(lam.begin(), lam.begin() + m));
}

// [[Rcpp::export]]
List c_forged_knapsack(IntegerVector weights, NumericVector values, int capacity) {
    const int n = weights.size();
    if (values.size() != n) stop("weights and values must have the same length");
    std::vector<int32_t> w(weights.begin(), weights.end()), take(static_cast<std::size_t>(std::max(n, 1)), 0);
    std::vector<double> v(values.begin(), values.end());
    int32_t cnt = 0;
    const double best = forged_knapsack01(n, w.data(), v.data(), capacity, take.data(), &cnt);
    IntegerVector items(cnt);
    for (int k = 0; k < cnt; ++k) items[k] = take[static_cast<std::size_t>(k)] + 1;
    return List::create(_["value"] = best, _["items"] = items);
}

// [[Rcpp::export]]
List c_forged_dp_allocate(NumericMatrix returns, int budget) {
    const int stages = returns.nrow(), rowlen = returns.ncol();
    std::vector<double> r = row_major(returns);
    std::vector<int32_t> alloc(static_cast<std::size_t>(std::max(stages, 1)), 0);
    const double best = forged_dp_allocate(stages, budget, r.data(), rowlen, alloc.data());
    return List::create(_["value"] = best, _["allocation"] = IntegerVector(alloc.begin(), alloc.begin() + stages));
}

namespace {
// kind: 0 boolean (or, and), 1 tropical min (min, +), 2 max-plus (max, +), 3 bottleneck (max, min),
// 4 Viterbi (max, *), 5 log (logsumexp, +); as in linarm/semiring.h.
inline double s_add(int kind, double a, double b) {
    switch (kind) {
        case 1: return std::min(a, b);
        case 5: {
            if (a == R_NegInf) return b;
            if (b == R_NegInf) return a;
            const double hi = std::max(a, b), lo = std::min(a, b);
            return hi + std::log1p(std::exp(lo - hi));
        }
        default: return std::max(a, b);
    }
}
inline double s_mul(int kind, double a, double b) {
    switch (kind) {
        case 0: return std::min(a, b);
        case 3: return std::min(a, b);
        case 4: return a * b;
        default: return a + b;                               // 1, 2, 5
    }
}
inline double s_zero(int kind) {
    switch (kind) {
        case 0: return 0.0;
        case 1: return R_PosInf;
        case 4: return 0.0;
        default: return R_NegInf;                            // 2, 3, 5
    }
}
}  // namespace

// C(i, j) = semiring-sum over k of A(i, k) (x) B(k, j).
// [[Rcpp::export]]
NumericMatrix c_semiring_matmul(NumericMatrix A, NumericMatrix B, int kind) {
    if (kind < 0 || kind > 5) stop("unknown semiring");
    const int m = A.nrow(), k = A.ncol(), n = B.ncol();
    if (B.nrow() != k) stop("inner dimensions of A and B do not agree");
    NumericMatrix C(m, n);
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < n; ++j) {
            double acc = s_zero(kind);
            for (int l = 0; l < k; ++l) acc = s_add(kind, acc, s_mul(kind, A(i, l), B(l, j)));
            C(i, j) = acc;
        }
    return C;
}

// Floyd-Warshall closure for the idempotent semirings (0..4): W(i, j) <- W(i, j) (+) W(i, k) (x) W(k, j).
// [[Rcpp::export]]
NumericMatrix c_semiring_closure(NumericMatrix W, int kind) {
    if (kind < 0 || kind > 4) stop("the closure is defined here for the idempotent semirings only");
    const int n = W.nrow();
    if (W.ncol() != n) stop("W must be square");
    NumericMatrix D = clone(W);
    const double zero = s_zero(kind);
    for (int k = 0; k < n; ++k)
        for (int i = 0; i < n; ++i) {
            const double dik = D(i, k);
            if (dik == zero) continue;                       // dead entry: nothing passes through
            for (int j = 0; j < n; ++j) {
                const double dkj = D(k, j);
                if (dkj == zero) continue;
                D(i, j) = s_add(kind, D(i, j), s_mul(kind, dik, dkj));
            }
        }
    return D;
}

// Which vector instruction set the dense kernels were compiled for (sg_simd.h).
// [[Rcpp::export]]
std::string c_simd_backend() { return sgsimd::backend(); }
