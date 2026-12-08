#pragma once
// Cooperative TU games — C++ port of the Go-only remainder of
// forged/internal/gametheory: prenucleolus by Maschler sequential LPs
// (nucleolus.go), Owen value under a coalition structure (owen.go), and
// weighted-voting power indices (voting.go). The Shapley value and least-core
// are already native (linarm_shapley_value_f64 / linarm_least_core_f64); this
// header calls them for the sub-pieces those solutions provide.
#include <cmath>
#include <cstddef>
#include <map>
#include <string>
#include <vector>

#include "gt/lp.hpp"
#include "linarm/gametheory.h"

namespace gt {

inline int popcount_int(int x) {
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_popcount(unsigned(x));
#else
    unsigned u = unsigned(x);
    int c = 0;
    while (u) { u &= (u - 1u); ++c; }
    return c;
#endif
}

// ── Nucleolus (Maschler-Peleg-Shapley sequential LPs) ───────────────────────

inline constexpr int kMaxNucleolusPlayers = 12;
inline constexpr double kNucTol = 1e-6;

namespace nucdetail {

inline double x_sum(const std::vector<double>& x, int S) {
    double s = 0;
    for (size_t i = 0; i < x.size(); ++i)
        if (S & (1 << i)) s += x[i];
    return s;
}

// Greedy linearly-independent subset of coalition indicator rows.
inline void reduce_independent(int n, const std::vector<int>& masks, const std::vector<double>& rhs,
                               std::vector<int>* sel_masks, std::vector<double>* sel_rhs) {
    std::vector<std::vector<double>> basis;
    sel_masks->clear();
    sel_rhs->clear();
    for (size_t k = 0; k < masks.size(); ++k) {
        std::vector<double> v(size_t(n), 0.0);
        for (int i = 0; i < n; ++i)
            if (masks[k] & (1 << i)) v[size_t(i)] = 1;
        for (const auto& br : basis) {
            int p = -1;
            for (size_t j = 0; j < br.size(); ++j)
                if (std::fabs(br[j]) > 1e-9) {
                    p = int(j);
                    break;
                }
            if (p >= 0 && std::fabs(v[size_t(p)]) > 1e-9) {
                const double f = v[size_t(p)] / br[size_t(p)];
                for (size_t j = 0; j < v.size(); ++j) v[j] -= f * br[j];
            }
        }
        bool indep = false;
        for (double x : v)
            if (std::fabs(x) > 1e-7) {
                indep = true;
                break;
            }
        if (indep) {
            basis.push_back(v);
            sel_masks->push_back(masks[k]);
            sel_rhs->push_back(rhs[k]);
        }
    }
}

// Solve the n x n system {sum_{i in mask} x_i = rhs} by Gaussian elimination.
inline bool solve_determined(int n, const std::vector<int>& masks, const std::vector<double>& rhs,
                             std::vector<double>* x) {
    if (int(masks.size()) != n) return false;
    std::vector<std::vector<double>> A(size_t(n), std::vector<double>(size_t(n + 1), 0.0));
    for (int r = 0; r < n; ++r) {
        for (int i = 0; i < n; ++i)
            if (masks[size_t(r)] & (1 << i)) A[size_t(r)][size_t(i)] = 1;
        A[size_t(r)][size_t(n)] = rhs[size_t(r)];
    }
    for (int col = 0; col < n; ++col) {
        int piv = -1;
        double best = 1e-9;
        for (int r = col; r < n; ++r)
            if (std::fabs(A[size_t(r)][size_t(col)]) > best) {
                best = std::fabs(A[size_t(r)][size_t(col)]);
                piv = r;
            }
        if (piv < 0) return false;
        std::swap(A[size_t(col)], A[size_t(piv)]);
        const double p = A[size_t(col)][size_t(col)];
        for (int j = col; j <= n; ++j) A[size_t(col)][size_t(j)] /= p;
        for (int r = 0; r < n; ++r) {
            if (r == col) continue;
            const double f = A[size_t(r)][size_t(col)];
            if (f == 0) continue;
            for (int j = col; j <= n; ++j) A[size_t(r)][size_t(j)] -= f * A[size_t(col)][size_t(j)];
        }
    }
    x->assign(size_t(n), 0);
    for (int i = 0; i < n; ++i) (*x)[size_t(i)] = A[size_t(i)][size_t(n)];
    return true;
}

// Level LP: minimise g = eps + C over active coalitions x(S)+eps >= v(S) plus
// the independent equality set. Equality-form: a[0..n) g slack[0..A).
inline bool solve_eps(int n, const std::vector<double>& vs, double C,
                      const std::vector<int>& active, const std::vector<int>& eq_masks,
                      const std::vector<double>& eq_rhs, int* lp_left, double* eps,
                      std::vector<double>* x) {
    if (*lp_left <= 0) return false;
    --*lp_left;
    const int A = int(active.size());
    const int n_var = n + 1 + A;
    std::vector<std::vector<double>> rows;
    std::vector<double> b;
    for (int k = 0; k < A; ++k) {
        std::vector<double> row(size_t(n_var), 0.0);
        for (int i = 0; i < n; ++i)
            if (active[size_t(k)] & (1 << i)) row[size_t(i)] = 1;
        row[size_t(n)] = 1;
        row[size_t(n + 1 + k)] = -1;
        rows.push_back(row);
        b.push_back(vs[size_t(active[size_t(k)])] +
                    double(popcount_int(active[size_t(k)]) + 1) * C);
    }
    for (size_t k = 0; k < eq_masks.size(); ++k) {
        std::vector<double> row(size_t(n_var), 0.0);
        for (int i = 0; i < n; ++i)
            if (eq_masks[k] & (1 << i)) row[size_t(i)] = 1;
        rows.push_back(row);
        b.push_back(eq_rhs[k] + double(popcount_int(eq_masks[k])) * C);
    }
    std::vector<double> c(size_t(n_var), 0.0);
    c[size_t(n)] = 1;
    double opt = 0;
    std::vector<double> z;
    if (!simplex_eq(rows, b, c, &opt, &z)) return false;
    x->assign(size_t(n), 0);
    for (int i = 0; i < n; ++i) (*x)[size_t(i)] = z[size_t(i)] - C;
    *eps = z[size_t(n)] - C;
    return true;
}

// Max x(S) over the level-optimal face (g fixed at eps + C).
inline bool solve_max_xs(int n, const std::vector<double>& vs, double C,
                         const std::vector<int>& active, const std::vector<int>& eq_masks,
                         const std::vector<double>& eq_rhs, double eps, int S, int* lp_left,
                         double* max_xs) {
    if (*lp_left <= 0) return false;
    --*lp_left;
    const int A = int(active.size());
    const int n_var = n + 1 + A;
    std::vector<std::vector<double>> rows;
    std::vector<double> b;
    for (int k = 0; k < A; ++k) {
        std::vector<double> row(size_t(n_var), 0.0);
        for (int i = 0; i < n; ++i)
            if (active[size_t(k)] & (1 << i)) row[size_t(i)] = 1;
        row[size_t(n)] = 1;
        row[size_t(n + 1 + k)] = -1;
        rows.push_back(row);
        b.push_back(vs[size_t(active[size_t(k)])] +
                    double(popcount_int(active[size_t(k)]) + 1) * C);
    }
    for (size_t k = 0; k < eq_masks.size(); ++k) {
        std::vector<double> row(size_t(n_var), 0.0);
        for (int i = 0; i < n; ++i)
            if (eq_masks[k] & (1 << i)) row[size_t(i)] = 1;
        rows.push_back(row);
        b.push_back(eq_rhs[k] + double(popcount_int(eq_masks[k])) * C);
    }
    {
        std::vector<double> row(size_t(n_var), 0.0);
        row[size_t(n)] = 1;
        rows.push_back(row);
        b.push_back(eps + C);
    }
    std::vector<double> c(size_t(n_var), 0.0);
    for (int i = 0; i < n; ++i)
        if (S & (1 << i)) c[size_t(i)] = -1;
    double opt = 0;
    std::vector<double> z;
    if (!simplex_eq(rows, b, c, &opt, &z)) return false;
    *max_xs = x_sum({z.begin(), z.begin() + n}, S) - double(popcount_int(S)) * C;
    return true;
}

// Least-core point (cooperative.go LeastCore): maximise the minimum coalition
// surplus. Scale to max|v|=1, shift all variables by C=4 so the equality-form
// LP stays non-negative; layout a[0..n) g surplus[0..K).
inline bool least_core_point(int n, const std::vector<double>& v, std::vector<double>* alloc) {
    const int full = (1 << n) - 1;
    double M = 0;
    for (double val : v) M = std::fmax(M, std::fabs(val));
    if (M == 0) {
        alloc->assign(size_t(n), 0.0);
        return true;
    }
    std::vector<double> vs(v.size());
    for (size_t i = 0; i < v.size(); ++i) vs[i] = v[i] / M;
    const double C = 4.0;
    std::vector<int> coals;
    for (int s = 1; s < full; ++s) coals.push_back(s);
    const int K = int(coals.size());
    const int n_var = n + 1 + K;
    std::vector<std::vector<double>> rows;
    std::vector<double> b;
    for (int r = 0; r < K; ++r) {
        std::vector<double> row(size_t(n_var), 0.0);
        for (int i = 0; i < n; ++i)
            if (coals[size_t(r)] & (1 << i)) row[size_t(i)] = 1;
        row[size_t(n)] = -1;
        row[size_t(n + 1 + r)] = -1;
        rows.push_back(row);
        b.push_back(vs[size_t(coals[size_t(r)])] +
                    double(popcount_int(coals[size_t(r)]) - 1) * C);
    }
    {
        std::vector<double> row(size_t(n_var), 0.0);
        for (int i = 0; i < n; ++i) row[size_t(i)] = 1;
        rows.push_back(row);
        b.push_back(vs[size_t(full)] + double(n) * C);
    }
    std::vector<double> c(size_t(n_var), 0.0);
    c[size_t(n)] = -1;  // maximise g
    double opt = 0;
    std::vector<double> z;
    if (!simplex_eq(rows, b, c, &opt, &z)) return false;
    alloc->assign(size_t(n), 0.0);
    for (int i = 0; i < n; ++i) (*alloc)[size_t(i)] = (z[size_t(i)] - C) * M;
    return true;
}

}  // namespace nucdetail

// Prenucleolus of the n-player game v (length 2^n, v[0]=0). LP-budgeted; on a
// hard/degenerate instance it returns the least-core point (level-1) instead.
inline bool nucleolus(int n, const std::vector<double>& v, std::vector<double>* out,
                      std::string* err) {
    if (n <= 0 || int(v.size()) != (1 << n) || v[0] != 0) {
        *err = "need v of length 2^n with v(empty)=0";
        return false;
    }
    if (n > kMaxNucleolusPlayers) {
        *err = "too many players for exact nucleolus";
        return false;
    }
    const int full = (1 << n) - 1;
    double M = 0;
    for (double val : v) M = std::fmax(M, std::fabs(val));
    if (M == 0) {
        out->assign(size_t(n), 0);
        return true;
    }
    std::vector<double> vs(v.size());
    for (size_t i = 0; i < v.size(); ++i) vs[i] = v[i] / M;
    const double C = double(n) + 4;

    // Least-core (level-1) fallback.
    std::vector<double> fallback(size_t(n), 0.0);
    const bool have_fallback = nucdetail::least_core_point(n, v, &fallback);
    int lp_left = 6000;

    std::vector<int> active;
    for (int s = 1; s < full; ++s) active.push_back(s);
    std::map<int, double> fixed;

    std::vector<double> last_x;
    bool completed = false;
    for (;;) {
        std::vector<int> masks{full};
        std::vector<double> rhs{vs[size_t(full)]};
        for (const auto& [S, e] : fixed) {
            masks.push_back(S);
            rhs.push_back(vs[size_t(S)] - e);
        }
        std::vector<int> sel_masks;
        std::vector<double> sel_rhs;
        nucdetail::reduce_independent(n, masks, rhs, &sel_masks, &sel_rhs);

        if (int(sel_masks.size()) == n) {
            std::vector<double> x;
            if (nucdetail::solve_determined(n, sel_masks, sel_rhs, &x)) {
                last_x = x;
                completed = true;
            }
            break;
        }
        if (active.empty()) {
            completed = true;
            break;
        }
        double eps = 0;
        std::vector<double> x;
        if (!nucdetail::solve_eps(n, vs, C, active, sel_masks, sel_rhs, &lp_left, &eps, &x)) break;
        last_x = x;

        std::vector<int> newly_fixed;
        for (int S : active) {
            if (std::fabs((vs[size_t(S)] - nucdetail::x_sum(x, S)) - eps) > kNucTol) continue;
            double max_xs = 0;
            if (nucdetail::solve_max_xs(n, vs, C, active, sel_masks, sel_rhs, eps, S, &lp_left,
                                        &max_xs) &&
                max_xs <= (vs[size_t(S)] - eps) + kNucTol) {
                fixed[S] = eps;
                newly_fixed.push_back(S);
            }
        }
        if (newly_fixed.empty()) break;
        std::vector<int> next;
        for (int S : active) {
            bool was_fixed = false;
            for (int F : newly_fixed)
                if (F == S) was_fixed = true;
            if (!was_fixed) next.push_back(S);
        }
        active = next;
    }

    if (!completed || last_x.empty()) {
        if (have_fallback) {
            *out = fallback;
            return true;
        }
        *err = "nucleolus: LP failed";
        return false;
    }
    out->assign(size_t(n), 0);
    for (int i = 0; i < n; ++i) (*out)[size_t(i)] = last_x[size_t(i)] * M;
    return true;
}

// ── Owen value (Shapley under a coalition structure; Owen 1977) ─────────────

inline bool owen_value(int n, const std::vector<double>& v,
                       const std::vector<std::vector<int>>& partition, std::vector<double>* phi,
                       std::string* err) {
    if (n <= 0 || int(v.size()) != (1 << n) || v[0] != 0) {
        *err = "need v of length 2^n with v(empty)=0";
        return false;
    }
    std::vector<bool> seen(size_t(n), false);
    int count = 0;
    for (const auto& B : partition)
        for (int p : B) {
            if (p < 0 || p >= n || seen[size_t(p)]) {
                *err = "partition must cover each player exactly once";
                return false;
            }
            seen[size_t(p)] = true;
            ++count;
        }
    if (count != n) {
        *err = "partition must cover all players";
        return false;
    }

    const int m = int(partition.size());
    auto factorials = [](int k) {
        std::vector<double> f(size_t(k + 1), 1.0);
        for (int i = 1; i <= k; ++i) f[size_t(i)] = f[size_t(i - 1)] * i;
        return f;
    };
    const auto fact_m = factorials(m);
    std::vector<int> union_mask(size_t(m), 0);
    for (int k = 0; k < m; ++k)
        for (int p : partition[size_t(k)]) union_mask[size_t(k)] |= 1 << p;

    phi->assign(size_t(n), 0.0);
    for (int k = 0; k < m; ++k) {
        const auto& B = partition[size_t(k)];
        const int bsz = int(B.size());
        const auto fact_b = factorials(bsz);
        std::vector<int> others;
        for (int j = 0; j < m; ++j)
            if (j != k) others.push_back(j);

        for (int rsub = 0; rsub < (1 << others.size()); ++rsub) {
            int rmask = 0, r = 0;
            for (size_t bit = 0; bit < others.size(); ++bit)
                if (rsub & (1 << bit)) {
                    rmask |= union_mask[size_t(others[bit])];
                    ++r;
                }
            const double wR = fact_m[size_t(r)] * fact_m[size_t(m - r - 1)] / fact_m[size_t(m)];

            for (int ii = 0; ii < bsz; ++ii) {
                const int i = B[size_t(ii)];
                std::vector<int> rest;
                for (int jj = 0; jj < bsz; ++jj)
                    if (jj != ii) rest.push_back(B[size_t(jj)]);
                for (int tsub = 0; tsub < (1 << rest.size()); ++tsub) {
                    int tmask = 0;
                    for (size_t bit = 0; bit < rest.size(); ++bit)
                        if (tsub & (1 << bit)) tmask |= 1 << rest[bit];
                    const int t = popcount_int(tmask);
                    const double wT =
                        fact_b[size_t(t)] * fact_b[size_t(bsz - t - 1)] / fact_b[size_t(bsz)];
                    const int base = rmask | tmask;
                    (*phi)[size_t(i)] +=
                        wR * wT * (v[size_t(base | (1 << i))] - v[size_t(base)]);
                }
            }
        }
    }
    return true;
}

// ── Weighted voting power (Shapley-Shubik + Banzhaf) ────────────────────────

struct PowerIndices {
    std::vector<double> shapley_shubik;  // sums to 1
    std::vector<double> banzhaf;         // normalised
    std::vector<double> banzhaf_abs;
    std::vector<int> swings;
    bool ok = false;
    std::string err;
};

inline PowerIndices voting_power(double quota, const std::vector<double>& weights) {
    PowerIndices out;
    const int n = int(weights.size());
    if (n == 0) {
        out.err = "no voters";
        return out;
    }
    if (n > 22) {
        out.err = "too many voters for exact enumeration (n <= 22)";
        return out;
    }
    const int full = 1 << n;
    auto wins = [&](int S) {
        double sum = 0;
        for (int i = 0; i < n; ++i)
            if (S & (1 << i)) sum += weights[size_t(i)];
        return sum >= quota;
    };
    std::vector<double> v(size_t(full), 0.0);
    for (int S = 0; S < full; ++S)
        if (wins(S)) v[size_t(S)] = 1;
    out.shapley_shubik.assign(size_t(n), 0.0);
    if (linarm_shapley_value_f64(n, v.data(), out.shapley_shubik.data()) != 0) {
        out.err = "native shapley failed";
        return out;
    }
    out.swings.assign(size_t(n), 0);
    int total = 0;
    for (int i = 0; i < n; ++i) {
        const int bit = 1 << i;
        for (int S = 0; S < full; ++S) {
            if (S & bit) continue;
            if (!wins(S) && wins(S | bit)) {
                ++out.swings[size_t(i)];
                ++total;
            }
        }
    }
    out.banzhaf.assign(size_t(n), 0.0);
    out.banzhaf_abs.assign(size_t(n), 0.0);
    const double denom = double(1 << (n - 1));
    for (int i = 0; i < n; ++i) {
        out.banzhaf_abs[size_t(i)] = double(out.swings[size_t(i)]) / denom;
        if (total > 0) out.banzhaf[size_t(i)] = double(out.swings[size_t(i)]) / double(total);
    }
    out.ok = true;
    return out;
}

}  // namespace gt
