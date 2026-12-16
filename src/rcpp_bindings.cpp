#include <Rcpp.h>
#include "kernels/gametheory.h"
#include "gt/zerosum.hpp"

using namespace Rcpp;

// [[Rcpp::export]]
NumericVector c_shapley_exact(int n, NumericVector v) {
    if (v.size() != (1 << n)) {
        stop("v must have size 2^n");
    }
    NumericVector phi(n);
    int res = sgk_shapley_value_f64(n, v.begin(), phi.begin());
    if (res != 0) {
        stop("Shapley computation failed in native kernel");
    }
    return phi;
}

// [[Rcpp::export]]
NumericVector c_replicator_rk4(NumericMatrix A, NumericVector x, double dt, int steps) {
    int n = x.size();
    if (A.nrow() != n || A.ncol() != n) {
        stop("A must be an n x n matrix matching length of x");
    }
    NumericVector x_out = clone(x);
    // Note: R matrices are column-major, A is accessed row-major in C++:
    // A[i * n + j]. Transpose or flatten as row-major:
    std::vector<double> A_row_major(n * n);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            A_row_major[i * n + j] = A(i, j);
        }
    }
    
    int res = sgk_replicator_dynamics_rk4_f64(n, A_row_major.data(), x_out.begin(), dt, steps);
    if (res != 0) {
        stop("Replicator dynamics RK4 failed in native kernel");
    }
    return x_out;
}

// [[Rcpp::export]]
List c_network_tatonnement(NumericVector p, NumericVector v,
                                  NumericVector Z, NumericMatrix L,
                                  double alpha, double beta, double gamma,
                                  double dt, int steps) {
    int n = p.size();
    if (v.size() != n || Z.size() != n || L.nrow() != n || L.ncol() != n) {
        stop("Dimension mismatch in Walrasian inputs");
    }
    NumericVector p_out = clone(p);
    NumericVector v_out = clone(v);

    std::vector<double> L_row_major(n * n);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            L_row_major[i * n + j] = L(i, j);
        }
    }

    auto quad_energy = [&](const NumericVector& vec) {
        double pe = 0.0;
        for (int i = 0; i < n; ++i) {
            double lp_i = 0.0;
            for (int j = 0; j < n; ++j) lp_i += L_row_major[i * n + j] * vec[j];
            pe += vec[i] * lp_i;
        }
        return 0.5 * pe;
    };
    auto kin_energy = [&](const NumericVector& vec) {
        double ke = 0.0;
        for (int i = 0; i < n; ++i) ke += vec[i] * vec[i];
        return 0.5 * ke;
    };

    const int stride = std::max(1, steps / 200);
    const int n_recs = 1 + (steps / stride) + ((steps % stride != 0) ? 1 : 0);
    const int n_cols = 2 * n + 4;
    NumericMatrix traj(n_recs, n_cols);

    auto record_row = [&](int row, int step_idx) {
        traj(row, 0) = static_cast<double>(step_idx);
        traj(row, 1) = static_cast<double>(step_idx) * dt;
        for (int i = 0; i < n; ++i) {
            traj(row, 2 + i) = p_out[i];
            traj(row, 2 + n + i) = v_out[i];
        }
        traj(row, 2 + 2 * n) = kin_energy(v_out);
        traj(row, 3 + 2 * n) = quad_energy(p_out);
    };

    record_row(0, 0);
    int done = 0;
    int rec = 1;
    while (done < steps) {
        int chunk = std::min(stride, steps - done);
        int res = sgk_network_tatonnement_rk4_f64(n, p_out.begin(), v_out.begin(),
                                                     Z.begin(), L_row_major.data(),
                                                     alpha, beta, gamma, dt, chunk);
        if (res != 0) {
            stop("Walrasian tatonnement failed in native kernel");
        }
        done += chunk;
        record_row(rec++, done);
    }

    return List::create(
        Named("prices") = p_out,
        Named("velocities") = v_out,
        Named("trajectory") = traj
    );
}

// [[Rcpp::export]]
List c_von_neumann_growth(NumericMatrix D, NumericMatrix M, NumericVector psi, double lr, int steps) {
    int n = psi.size();
    if (D.nrow() != n || D.ncol() != n || M.nrow() != n || M.ncol() != n) {
        stop("D and M must be n x n matching length of psi");
    }
    NumericVector psi_out = clone(psi);
    std::vector<double> D_row_major(n * n);
    std::vector<double> M_row_major(n * n);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            D_row_major[i * n + j] = D(i, j);
            M_row_major[i * n + j] = M(i, j);
        }
    }

    double alpha = 1.0;
    int res = sgk_von_neumann_dirac_growth_f64(n, D_row_major.data(), M_row_major.data(),
                                                  psi_out.begin(), &alpha, lr, steps);
    if (res != 0) {
        stop("Von Neumann growth solver failed in native kernel");
    }

    return List::create(
        Named("alpha") = alpha,
        Named("psi") = psi_out
    );
}

// [[Rcpp::export]]
List c_ky_fan_extragradient(NumericMatrix A, NumericVector c, NumericVector b, int max_iter, double tol) {
    int n = A.nrow();
    int m = A.ncol();
    if (c.size() != n || b.size() != m) {
        stop("Dimension mismatch: c must be length nrow(A) and b length ncol(A)");
    }
    NumericVector x_out(n);
    NumericVector y_out(m);

    std::vector<double> A_row_major(n * m);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < m; ++j) {
            A_row_major[i * m + j] = A(i, j);
        }
    }

    int iterations = 0;
    int res = sgk_ky_fan_minimax_f64(n, m, A_row_major.data(), c.begin(), b.begin(),
                                     x_out.begin(), y_out.begin(), max_iter, tol, &iterations);
    if (res != 0) {
        stop("Ky Fan minimax failed in native kernel");
    }

    // Compute game value: x^T A y + c^T x - b^T y
    double val = 0.0;
    for (int i = 0; i < n; ++i) {
        val += c[i] * x_out[i];
        for (int j = 0; j < m; ++j) {
            val += x_out[i] * A(i, j) * y_out[j];
        }
    }
    for (int j = 0; j < m; ++j) {
        val -= b[j] * y_out[j];
    }

    return List::create(
        Named("x") = x_out,
        Named("y") = y_out,
        Named("value") = val,
        Named("iterations") = iterations
    );
}

// [[Rcpp::export]]
List c_gt_solve_zerosum(NumericMatrix payoff) {
    int m = payoff.nrow();
    int n = payoff.ncol();
    std::vector<std::vector<double>> P(m, std::vector<double>(n));
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < n; ++j) {
            P[i][j] = payoff(i, j);
        }
    }

    gt::ZeroSumSolution sol = gt::solve_zero_sum(P);
    if (!sol.ok) {
        stop("Exact LP zero-sum solve failed: " + sol.err);
    }

    NumericVector row(sol.row.begin(), sol.row.end());
    NumericVector col(sol.col.begin(), sol.col.end());

    return List::create(
        Named("value") = sol.value,
        Named("row_strategy") = row,
        Named("col_strategy") = col,
        Named("iterations") = sol.iterations
    );
}

// [[Rcpp::export]]
List c_gt_regret_matching(NumericMatrix payoff, int iters) {
    int m = payoff.nrow();
    int n = payoff.ncol();
    std::vector<std::vector<double>> P(m, std::vector<double>(n));
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < n; ++j) {
            P[i][j] = payoff(i, j);
        }
    }

    std::vector<double> row, col;
    double val = 0.0;
    bool ok = gt::regret_matching_zero_sum(P, iters, &row, &col, &val);
    if (!ok) {
        stop("Regret matching failed in native C++ engine");
    }

    NumericVector row_out(row.begin(), row.end());
    NumericVector col_out(col.begin(), col.end());

    return List::create(
        Named("row_strategy") = row_out,
        Named("col_strategy") = col_out,
        Named("value") = val
    );
}

// Exact least core and nucleolus (gt/cooperative.hpp): linear programs on the
// package's simplex tableau (gt/lp.hpp), so the least core is the LP optimum, not a numerical search.
#include "gt/cooperative.hpp"

// [[Rcpp::export]]
NumericVector c_gt_least_core(NumericVector v, int n) {
    if (v.size() != (1 << n)) stop("v must have size 2^n");
    std::vector<double> vv(v.begin(), v.end()), alloc;
    if (!gt::nucdetail::least_core_point(n, vv, &alloc)) stop("least-core LP failed");
    return NumericVector(alloc.begin(), alloc.end());
}

// [[Rcpp::export]]
List c_gt_nucleolus(NumericVector v, int n) {
    if (v.size() != (1 << n)) stop("v must have size 2^n");
    std::vector<double> vv(v.begin(), v.end()), out;
    std::string err;
    bool complete = false;
    if (!gt::nucleolus(n, vv, &out, &complete, &err)) stop(err);
    return List::create(_["allocation"] = NumericVector(out.begin(), out.end()), _["complete"] = complete);
}

// General linear program on the package's own two-phase simplex tableau (gt/lp.hpp):
// min c'x subject to Ax = b, x >= 0. status 0 = optimal, 1 = infeasible, unbounded or stalled.
// [[Rcpp::export]]
List c_gt_lp_eq(NumericMatrix A, NumericVector b, NumericVector c) {
    const int m = A.nrow(), n = A.ncol();
    if (b.size() != m || c.size() != n) stop("dimensions of A, b and c do not agree");
    std::vector<std::vector<double>> rows(static_cast<std::size_t>(m), std::vector<double>(static_cast<std::size_t>(n)));
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < n; ++j) rows[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] = A(i, j);
    std::vector<double> bb(b.begin(), b.end()), cc(c.begin(), c.end()), x;
    double opt = 0.0;
    const bool ok = gt::simplex_eq(rows, bb, cc, &opt, &x);
    if (!ok) return List::create(_["status"] = 1, _["objective"] = NA_REAL, _["x"] = NumericVector(n, NA_REAL));
    return List::create(_["status"] = 0, _["objective"] = opt, _["x"] = NumericVector(x.begin(), x.end()));
}
