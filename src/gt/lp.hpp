#pragma once
// Dense simplex solvers: a single-phase tableau for max c'y s.t. Ay <= b (b >= 0, origin
// feasible) returning primal and duals, and a two-phase equality-form solver for min c'x s.t.
// Ax = b, x >= 0 (the least-core and nucleolus LPs, and lp_solve()).
// The tableau is one contiguous row-major buffer. Pricing is Dantzig's most negative reduced cost,
// switching to Bland's rule after a fixed number of pivots so that the method cannot cycle.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace gt {

namespace lpdetail {

struct FlatTableau {
    int rows = 0;
    int cols = 0;
    std::vector<double> data;

    FlatTableau() = default;
    FlatTableau(int r, int c, double val = 0.0)
        : rows(r), cols(c), data(static_cast<std::size_t>(r) * static_cast<std::size_t>(c), val) {}

    inline std::size_t offset(int r) const {
        return static_cast<std::size_t>(r) * static_cast<std::size_t>(cols);
    }
    inline double* row(int r) { return data.data() + offset(r); }
    inline const double* row(int r) const { return data.data() + offset(r); }
    inline double& at(int r, int c) { return data[offset(r) + static_cast<std::size_t>(c)]; }
    inline double at(int r, int c) const { return data[offset(r) + static_cast<std::size_t>(c)]; }
};

inline void pivot(FlatTableau& T, int r, int c) {
    const int rows = T.rows, cols = T.cols;
    double* __restrict__ pr = T.row(r);
    const double p = pr[c];
    const double inv_p = 1.0 / p;
    for (int j = 0; j < cols; ++j) pr[j] *= inv_p;

    for (int i = 0; i < rows; ++i) {
        if (i == r) continue;
        double* __restrict__ pi = T.row(i);
        const double f = pi[c];
        if (std::fabs(f) < 1e-15) continue;
        for (int j = 0; j < cols; ++j) {
            pi[j] -= f * pr[j];
        }
    }
}

}  // namespace lpdetail

// max c'y s.t. Ay <= b, y >= 0, b >= 0. Dantzig pricing with Bland's
// anti-cycling fallback. Returns optimum, y, duals (shadow prices), pivot count.
inline bool simplex_max_le(const std::vector<std::vector<double>>& A, const std::vector<double>& b,
                           const std::vector<double>& c, double* opt, std::vector<double>* y,
                           std::vector<double>* dual, int* iters) {
    const int m = static_cast<int>(A.size());
    const int n = static_cast<int>(c.size());
    const double eps = 1e-9;
    const int cols = n + m;  // structural + slack variables

    const int t_rows = m + 1;
    const int t_cols = cols + 1;
    lpdetail::FlatTableau T(t_rows, t_cols, 0.0);

    for (int i = 0; i < m; ++i) {
        double* pi = T.row(i);
        for (int j = 0; j < n; ++j) pi[j] = A[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)];
        pi[n + i] = 1.0;
        pi[cols] = b[static_cast<std::size_t>(i)];
    }
    double* p_obj = T.row(m);
    for (int j = 0; j < n; ++j) p_obj[j] = -c[static_cast<std::size_t>(j)];

    std::vector<int> basis(static_cast<std::size_t>(m), 0);
    for (int i = 0; i < m; ++i) basis[static_cast<std::size_t>(i)] = n + i;

    const int bland_threshold = 4 * (m + n);
    int it = 0;
    for (; it < 10000; ++it) {
        int enter = -1;
        const double* obj_ptr = T.row(m);

        if (it < bland_threshold) {
            // Dantzig's rule: most negative reduced cost
            double min_val = -eps;
            for (int j = 0; j < cols; ++j) {
                if (obj_ptr[j] < min_val) {
                    min_val = obj_ptr[j];
                    enter = j;
                }
            }
        } else {
            // Bland's rule: first negative index to break any cycling
            for (int j = 0; j < cols; ++j) {
                if (obj_ptr[j] < -eps) {
                    enter = j;
                    break;
                }
            }
        }
        if (enter == -1) break;

        int leave = -1;
        double best = std::numeric_limits<double>::infinity();
        for (int i = 0; i < m; ++i) {
            const double* pi = T.row(i);
            const double val_enter = pi[enter];
            if (val_enter > eps) {
                const double rhs = std::max(0.0, pi[cols]);
                const double ratio = rhs / val_enter;
                if (leave == -1) {
                    best = ratio;
                    leave = i;
                } else {
                    const double tie_eps = 1e-12 * std::max(ratio, best) + 1e-24;
                    if (ratio < best - tie_eps ||
                        (std::fabs(ratio - best) <= tie_eps &&
                         basis[static_cast<std::size_t>(i)] < basis[static_cast<std::size_t>(leave)])) {
                        best = std::min(best, ratio);
                        leave = i;
                    }
                }
            }
        }
        if (leave == -1) return false;  // unbounded

        lpdetail::pivot(T, leave, enter);
        for (int i = 0; i < m; ++i) {
            double* pi = T.row(i);
            if (pi[cols] < 0.0 && pi[cols] > -1e-11) {
                pi[cols] = 0.0;
            }
        }
        basis[static_cast<std::size_t>(leave)] = enter;
    }
    if (it >= 10000) return false;

    *opt = T.at(m, cols);
    y->assign(static_cast<std::size_t>(n), 0.0);
    for (int i = 0; i < m; ++i) {
        if (basis[static_cast<std::size_t>(i)] < n) {
            (*y)[static_cast<std::size_t>(basis[static_cast<std::size_t>(i)])] = T.at(i, cols);
        }
    }
    dual->assign(static_cast<std::size_t>(m), 0.0);
    const double* final_obj = T.row(m);
    for (int i = 0; i < m; ++i) {
        (*dual)[static_cast<std::size_t>(i)] = final_obj[n + i];
    }
    if (iters) *iters = it;
    return true;
}

// min c'x s.t. Ax = b, x >= 0 (rows made b >= 0 internally). Two-phase dense
// tableau with the same pricing. false when infeasible/unbounded/stalled.
inline bool simplex_eq(std::vector<std::vector<double>> A, std::vector<double> b,
                       const std::vector<double>& c, double* opt, std::vector<double>* x) {
    const int m = static_cast<int>(A.size());
    const int n = m > 0 ? static_cast<int>(A[0].size()) : 0;
    if (m == 0 || n == 0) return false;
    const double eps = 1e-9;
    for (int i = 0; i < m; ++i) {
        if (b[static_cast<std::size_t>(i)] < 0.0) {
            b[static_cast<std::size_t>(i)] = -b[static_cast<std::size_t>(i)];
            for (int j = 0; j < n; ++j) {
                A[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] =
                    -A[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)];
            }
        }
    }
    const int cols = n + m;  // structural + artificial
    const int t_rows = m + 2;
    const int t_cols = cols + 1;
    lpdetail::FlatTableau T(t_rows, t_cols, 0.0);

    for (int i = 0; i < m; ++i) {
        double* pi = T.row(i);
        for (int j = 0; j < n; ++j) pi[j] = A[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)];
        pi[n + i] = 1.0;
        pi[cols] = b[static_cast<std::size_t>(i)];
    }
    // Row m: phase-1 objective (sum of artificials, reduced); row m+1: phase-2 c.
    double* p_phase1 = T.row(m);
    for (int j = 0; j < n; ++j) {
        double s = 0.0;
        for (int i = 0; i < m; ++i) s += T.at(i, j);
        p_phase1[j] = -s;
    }
    double rhs = 0.0;
    for (int i = 0; i < m; ++i) rhs += b[static_cast<std::size_t>(i)];
    p_phase1[cols] = -rhs;

    double* p_phase2 = T.row(m + 1);
    for (int j = 0; j < n; ++j) p_phase2[j] = c[static_cast<std::size_t>(j)];

    std::vector<int> basis(static_cast<std::size_t>(m), 0);
    for (int i = 0; i < m; ++i) basis[static_cast<std::size_t>(i)] = n + i;

    const int bland_threshold = 4 * (m + n);

    auto run_phase = [&](int obj_row, bool allow_artificial) -> bool {
        for (int it = 0; it < 20000; ++it) {
            int enter = -1;
            const int limit = allow_artificial ? cols : n;
            const double* obj_ptr = T.row(obj_row);

            if (it < bland_threshold) {
                double min_val = -eps;
                for (int j = 0; j < limit; ++j) {
                    if (obj_ptr[j] < min_val) {
                        min_val = obj_ptr[j];
                        enter = j;
                    }
                }
            } else {
                for (int j = 0; j < limit; ++j) {
                    if (obj_ptr[j] < -eps) {
                        enter = j;
                        break;
                    }
                }
            }
            if (enter == -1) return true;

            int leave = -1;
            double best = std::numeric_limits<double>::infinity();
            for (int i = 0; i < m; ++i) {
                const double* pi = T.row(i);
                const double val_enter = pi[enter];
                if (val_enter > eps) {
                    const double rhs_i = std::max(0.0, pi[cols]);
                    const double ratio = rhs_i / val_enter;
                    if (leave == -1) {
                        best = ratio;
                        leave = i;
                    } else {
                        const double tie_eps = 1e-12 * std::max(ratio, best) + 1e-24;
                        if (ratio < best - tie_eps ||
                            (std::fabs(ratio - best) <= tie_eps &&
                             basis[static_cast<std::size_t>(i)] < basis[static_cast<std::size_t>(leave)])) {
                            best = std::min(best, ratio);
                            leave = i;
                        }
                    }
                }
            }
            if (leave == -1) return false;

            lpdetail::pivot(T, leave, enter);
            for (int i = 0; i < m; ++i) {
                double* pi = T.row(i);
                if (pi[cols] < 0.0 && pi[cols] > -1e-11) {
                    pi[cols] = 0.0;
                }
            }
            basis[static_cast<std::size_t>(leave)] = enter;
        }
        return false;
    };

    if (!run_phase(m, true)) return false;
    if (T.at(m, cols) < -1e-6) return false;  // infeasible

    // Drive lingering zero-valued artificial basics out where possible.
    for (int i = 0; i < m; ++i) {
        if (basis[static_cast<std::size_t>(i)] >= n && std::fabs(T.at(i, cols)) <= 1e-7) {
            T.at(i, cols) = 0.0;
            int enter = -1;
            const double* pi = T.row(i);
            for (int j = 0; j < n; ++j) {
                if (std::fabs(pi[j]) > eps) {
                    enter = j;
                    break;
                }
            }
            if (enter != -1) {
                lpdetail::pivot(T, i, enter);
                basis[static_cast<std::size_t>(i)] = enter;
            }
        }
    }
    if (!run_phase(m + 1, false)) return false;

    *opt = -T.at(m + 1, cols);
    x->assign(static_cast<std::size_t>(n), 0.0);
    for (int i = 0; i < m; ++i) {
        if (basis[static_cast<std::size_t>(i)] < n) {
            (*x)[static_cast<std::size_t>(basis[static_cast<std::size_t>(i)])] = T.at(i, cols);
        }
    }
    return true;
}

}  // namespace gt
