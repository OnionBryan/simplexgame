#pragma once
// Two-player zero-sum matrix games — C++ port of the Go-only remainder of
// forged/internal/gametheory: exact LP minimax (matrixgame.go), regret
// matching self-play (regret.go, Hart & Mas-Colell 2000), and the Duchi
// Euclidean simplex projection (aubin.go). The Ky Fan extragradient solver is
// already native (linarm_ky_fan_minimax_f64) and cross-checks these.
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "gt/lp.hpp"

namespace gt {

struct ZeroSumSolution {
    double value = 0;
    std::vector<double> row, col;  // optimal mixed strategies (sum to 1)
    int iterations = 0;
    bool ok = false;
    std::string err;
};

namespace zsdetail {
inline void normalise(std::vector<double>& v) {
    double sum = 0;
    for (double& x : v) {
        if (x < 0) x = 0;
        sum += x;
    }
    if (sum == 0) return;
    for (double& x : v) x /= sum;
}
}  // namespace zsdetail

// Exact minimax by LP: shift positive, solve the column player's bounded LP
// from the origin, read the row strategy from the duals (strong duality).
inline ZeroSumSolution solve_zero_sum(const std::vector<std::vector<double>>& payoff) {
    ZeroSumSolution sol;
    const int m = int(payoff.size());
    if (m == 0) {
        sol.err = "empty payoff matrix";
        return sol;
    }
    const int n = int(payoff[0].size());
    if (n == 0) {
        sol.err = "payoff rows have no columns";
        return sol;
    }
    double mn = payoff[0][0];
    double mx = payoff[0][0];
    for (const auto& row : payoff) {
        if (int(row.size()) != n) {
            sol.err = "payoff matrix is not rectangular";
            return sol;
        }
        for (double v : row) {
            if (std::isnan(v) || std::isinf(v)) {
                sol.err = "payoff matrix has a non-finite entry";
                return sol;
            }
            mn = std::fmin(mn, v);
            mx = std::fmax(mx, v);
        }
    }
    const double span = mx - mn;
    if (span == 0.0) {
        sol.row.assign(size_t(m), 1.0 / double(m));
        sol.col.assign(size_t(n), 1.0 / double(n));
        sol.value = mn;
        sol.iterations = 0;
        sol.ok = true;
        return sol;
    }
    // Affine-normalize payoffs to [1, 2] so the simplex tableau is strictly
    // invariant to arbitrary shift and scaling across all orders of magnitude.
    std::vector<std::vector<double>> a(size_t(m), std::vector<double>(size_t(n), 0.0));
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < n; ++j)
            a[size_t(i)][size_t(j)] = 1.0 + (payoff[size_t(i)][size_t(j)] - mn) / span;

    double obj = 0;
    std::vector<double> yp, duals;
    int iters = 0;
    if (!simplex_max_le(a, std::vector<double>(size_t(m), 1.0),
                        std::vector<double>(size_t(n), 1.0), &obj, &yp, &duals, &iters) ||
        obj <= 0) {
        sol.err = "LP failed";
        return sol;
    }
    const double v_prime = 1.0 / obj;
    sol.col = yp;
    sol.row = duals;
    for (double& x : sol.col) x *= v_prime;
    for (double& x : sol.row) x *= v_prime;
    zsdetail::normalise(sol.col);
    zsdetail::normalise(sol.row);
    sol.value = mn + span * (v_prime - 1.0);
    sol.iterations = iters;
    sol.ok = true;
    return sol;
}

// Duchi et al. (2008) Euclidean projection onto the probability simplex.
// Shift-invariant preprocessing (u - max(u)) prevents precision loss for |u| >> 1.
inline std::vector<double> project_simplex(const std::vector<double>& u) {
    const int n = int(u.size());
    if (n == 0) return {};
    double u_max = -std::numeric_limits<double>::infinity();
    for (double v : u) {
        if (std::isnan(v) || std::isinf(v)) return std::vector<double>(size_t(n), 1.0 / double(n));
        u_max = std::fmax(u_max, v);
    }
    std::vector<double> shifted(size_t(n), 0.0);
    for (int i = 0; i < n; ++i) shifted[size_t(i)] = u[size_t(i)] - u_max;
    std::vector<double> sorted(shifted);
    std::sort(sorted.begin(), sorted.end(), std::greater<double>());
    double cumsum = 0, theta = 0;
    int rho = 0;
    for (int j = 0; j < n; ++j) {
        cumsum += sorted[size_t(j)];
        const double t = (cumsum - 1.0) / double(j + 1);
        if (sorted[size_t(j)] - t > 0) {
            rho = j + 1;
            theta = t;
        }
    }
    std::vector<double> out(size_t(n), 0.0);
    if (rho == 0) {
        for (double& x : out) x = 1.0 / n;
        return out;
    }
    for (int i = 0; i < n; ++i) out[size_t(i)] = std::fmax(shifted[size_t(i)] - theta, 0.0);
    zsdetail::normalise(out);
    return out;
}

namespace zsdetail {
// Strategy proportional to positive cumulative regret; uniform if none.
inline std::vector<double> rm_strategy(const std::vector<double>& regret) {
    std::vector<double> s(regret.size(), 0.0);
    double sum = 0;
    for (size_t i = 0; i < regret.size(); ++i)
        if (regret[i] > 0) {
            s[i] = regret[i];
            sum += regret[i];
        }
    if (sum == 0) {
        for (double& x : s) x = 1.0 / double(s.size());
        return s;
    }
    for (double& x : s) x /= sum;
    return s;
}

inline std::vector<double> avg_strategy(const std::vector<double>& sum) {
    double tot = 0;
    for (double x : sum) tot += x;
    std::vector<double> out(sum.size(), 0.0);
    if (tot == 0) {
        for (double& x : out) x = 1.0 / double(out.size());
        return out;
    }
    for (size_t i = 0; i < sum.size(); ++i) out[i] = sum[i] / tot;
    return out;
}
}  // namespace zsdetail

// Regret-matching self-play; time-averaged strategies converge to minimax.
inline bool regret_matching_zero_sum(const std::vector<std::vector<double>>& payoff, int iters,
                                     std::vector<double>* row, std::vector<double>* col,
                                     double* value) {
    const int m = int(payoff.size());
    if (m == 0) return false;
    const int n = int(payoff[0].size());
    if (n == 0) return false;
    for (const auto& r : payoff) {
        if (int(r.size()) != n) return false;
        for (double v : r) {
            if (std::isnan(v) || std::isinf(v)) return false;
        }
    }
    if (iters <= 0) iters = 20000;

    std::vector<double> row_reg(size_t(m), 0.0), col_reg(size_t(n), 0.0);
    std::vector<double> row_sum(size_t(m), 0.0), col_sum(size_t(n), 0.0);
    std::vector<double> row_util(size_t(m), 0.0), col_util(size_t(n), 0.0);
    for (int t = 0; t < iters; ++t) {
        const auto rs = zsdetail::rm_strategy(row_reg);
        const auto cs = zsdetail::rm_strategy(col_reg);
        for (int i = 0; i < m; ++i) row_sum[size_t(i)] += rs[size_t(i)];
        for (int j = 0; j < n; ++j) col_sum[size_t(j)] += cs[size_t(j)];

        double row_ev = 0;
        for (int i = 0; i < m; ++i) {
            double u = 0;
            for (int j = 0; j < n; ++j) u += payoff[size_t(i)][size_t(j)] * cs[size_t(j)];
            row_util[size_t(i)] = u;
            row_ev += rs[size_t(i)] * u;
        }
        for (int i = 0; i < m; ++i) row_reg[size_t(i)] += row_util[size_t(i)] - row_ev;

        double col_ev = 0;
        for (int j = 0; j < n; ++j) {
            double u = 0;
            for (int i = 0; i < m; ++i) u += -payoff[size_t(i)][size_t(j)] * rs[size_t(i)];
            col_util[size_t(j)] = u;
            col_ev += cs[size_t(j)] * u;
        }
        for (int j = 0; j < n; ++j) col_reg[size_t(j)] += col_util[size_t(j)] - col_ev;
    }
    *row = zsdetail::avg_strategy(row_sum);
    *col = zsdetail::avg_strategy(col_sum);
    *value = 0;
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < n; ++j)
            *value += (*row)[size_t(i)] * payoff[size_t(i)][size_t(j)] * (*col)[size_t(j)];
    return true;
}

}  // namespace gt
