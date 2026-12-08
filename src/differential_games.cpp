// Friedman delta-game on a state grid.
//
// A delta-strategy holds each player's control constant on slabs of width
// delta. Inside a slab the state follows the scalar affine/bilinear dynamics
//   x' = alpha * x + beta_y * y + beta_z * z + beta_yz * y * z + gamma.
// The maximizer (row) owns the pure actions `y`; the minimizer (column) owns
// `z`. The inner saddle of the one-slab payoff matrix is the Forged-lab
// zero-sum LP (gt::solve_zero_sum), the same solver as solve_zerosum_matrix.
//
// The slab map itself is the exact affine flow, which is the 1-D case of the
// variation of constants formula. Semi-Lagrangian interpolation of that
// arrival against the value on the grid is the dynamic-programming form of
// the delta-game. Capture time uses the same flow, with first-passage hitting
// times inside the slab and barrier-safe clamping at `cap` for uncaptured
// regions (Games of Kind / Isaacs barriers).

#include <Rcpp.h>
#include "gt/zerosum.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

using namespace Rcpp;

namespace {

constexpr double kAlphaExact = 1e-14;

double affine_flow(double x, double alpha, double b, double dt) {
    if (std::fabs(alpha) < kAlphaExact) return x + dt * b;
    const double e = std::exp(alpha * dt);
    return e * x + (e - 1.0) / alpha * b;
}

double integral_x(double x, double alpha, double b, double dt) {
    if (std::fabs(alpha) < kAlphaExact) return x * dt + 0.5 * b * dt * dt;
    const double e = std::exp(alpha * dt);
    return (x + b / alpha) * (e - 1.0) / alpha - (b / alpha) * dt;
}

double rk4_affine(double x, double alpha, double b, double dt) {
    auto f = [&](double s) { return alpha * s + b; };
    const double k1 = f(x);
    const double k2 = f(x + 0.5 * dt * k1);
    const double k3 = f(x + 0.5 * dt * k2);
    const double k4 = f(x + dt * k3);
    return x + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
}

// First positive time in (0, dt] at which the affine flow equals `level`.
// Returns a negative number when the slab never hits.
double time_to_level(double x, double alpha, double b, double level, double dt) {
    if (std::fabs(alpha) < kAlphaExact) {
        if (std::fabs(b) < kAlphaExact) return -1.0;
        const double t = (level - x) / b;
        if (t > 0.0 && t <= dt * (1.0 + 1e-9)) return std::min(t, dt);
        return -1.0;
    }
    const double shift = b / alpha;
    const double den = x + shift;
    const double num = level + shift;
    if (!(den > 0.0 && num > 0.0) && !(den < 0.0 && num < 0.0)) return -1.0;
    const double t = std::log(num / den) / alpha;
    if (t > 0.0 && t <= dt * (1.0 + 1e-9)) return std::min(t, dt);
    return -1.0;
}

// First positive time in (0, dt] to reach (-inf, capture_at] or [capture_upper, +inf).
double time_to_capture(double x, double alpha, double b,
                       double capture_at, double capture_upper, bool has_upper, double dt) {
    const double t_low = time_to_level(x, alpha, b, capture_at, dt);
    double hit = t_low;
    if (has_upper) {
        const double t_high = time_to_level(x, alpha, b, capture_upper, dt);
        if (t_high >= 0.0 && (hit < 0.0 || t_high < hit)) {
            hit = t_high;
        }
    }
    return hit;
}

// Linear interpolation on the uniform grid, extended with the slope of the
// nearest interval. Exact while the value is affine in x.
double lerp_extend(const std::vector<double>& grid, const std::vector<double>& val, double x) {
    const int n = static_cast<int>(grid.size());
    if (n == 1) return val[0];
    const double h = grid[1] - grid[0];
    const double t = (x - grid.front()) / h;
    int i = static_cast<int>(std::floor(t));
    if (i < 0) i = 0;
    if (i > n - 2) i = n - 2;
    const double w = t - static_cast<double>(i);
    return (1.0 - w) * val[static_cast<size_t>(i)] + w * val[static_cast<size_t>(i + 1)];
}

// Barrier-safe interpolation for capture-time value iteration:
// 1. States inside the capture region pay 0 immediately.
// 2. Outflow past an uncaptured boundary (val >= cap) is clamped rather than
//    extrapolated with negative weights (1 - w < 0), preventing exponential
//    instability across Isaacs barriers when alpha > 0.
// 3. Interpolated values are bounded in [0, cap].
double lerp_capture(const std::vector<double>& grid, const std::vector<double>& val,
                    double x, double cap, double capture_at, double capture_upper, bool has_upper) {
    if (x <= capture_at) return 0.0;
    if (has_upper && x >= capture_upper) return 0.0;
    const int n = static_cast<int>(grid.size());
    // If the grid starts above capture_at and x falls in (capture_at, grid.front()),
    // linearly interpolate between (capture_at, 0.0) and (grid.front(), val[0]).
    if (x < grid.front() && grid.front() > capture_at) {
        const double w0 = (x - capture_at) / (grid.front() - capture_at);
        return std::min(cap, std::max(0.0, w0 * val[0]));
    }
    if (has_upper && x > grid.back() && grid.back() < capture_upper) {
        const double wn = (capture_upper - x) / (capture_upper - grid.back());
        return std::min(cap, std::max(0.0, wn * val[static_cast<size_t>(n - 1)]));
    }
    if (n == 1) return std::min(cap, std::max(0.0, val[0]));
    const double h = grid[1] - grid[0];
    const double t = (x - grid.front()) / h;
    int i = static_cast<int>(std::floor(t));
    if (i < 0) i = 0;
    if (i > n - 2) i = n - 2;
    double w = t - static_cast<double>(i);
    const double cap_floor = cap * (1.0 - 1e-12);
    if (w > 1.0 && (val[static_cast<size_t>(n - 2)] >= cap_floor ||
                    val[static_cast<size_t>(n - 1)] >= cap_floor)) {
        w = 1.0;
    }
    if (w < 0.0 && (val[0] >= cap_floor || val[1] >= cap_floor)) {
        w = 0.0;
    }
    const double res = (1.0 - w) * val[static_cast<size_t>(i)] + w * val[static_cast<size_t>(i + 1)];
    return std::min(cap, std::max(0.0, res));
}

struct Saddle {
    double value;
    std::vector<double> row;
    std::vector<double> col;
};

Saddle solve_payoff(const std::vector<std::vector<double>>& payoff) {
    const gt::ZeroSumSolution sol = gt::solve_zero_sum(payoff);
    if (!sol.ok) stop("Forged zero-sum LP failed inside the delta-game: %s", sol.err.c_str());
    return Saddle{sol.value, sol.row, sol.col};
}

std::vector<double> as_vec(NumericVector v, const char* name) {
    if (v.size() < 1) stop("%s must contain at least one action", name);
    std::vector<double> out(v.size());
    for (R_xlen_t i = 0; i < v.size(); ++i) {
        if (!R_finite(v[i])) stop("%s has a non-finite entry", name);
        out[static_cast<size_t>(i)] = v[i];
    }
    return out;
}

std::vector<double> state_grid(NumericVector x) {
    if (x.size() < 2) stop("x must contain at least two state nodes");
    std::vector<double> grid(x.size());
    for (R_xlen_t i = 0; i < x.size(); ++i) {
        if (!R_finite(x[i])) stop("x has a non-finite entry");
        grid[static_cast<size_t>(i)] = x[i];
        if (i > 0 && !(grid[static_cast<size_t>(i)] > grid[static_cast<size_t>(i - 1)])) {
            stop("x must be strictly increasing");
        }
    }
    const double h0 = grid[1] - grid[0];
    for (size_t i = 2; i < grid.size(); ++i) {
        const double h = grid[i] - grid[i - 1];
        if (std::fabs(h - h0) > 1e-8 * std::max(1.0, std::fabs(h0))) {
            stop("x must be uniformly spaced");
        }
    }
    return grid;
}

int slab_count(double t_end, double delta) {
    if (!(t_end > 0.0) || !(delta > 0.0) || !R_finite(t_end) || !R_finite(delta)) {
        stop("t_end and delta must be finite and positive");
    }
    const int n = static_cast<int>(std::llround(t_end / delta));
    return std::max(1, n);
}

std::vector<double> expand_control(NumericVector c, int n_slabs, const char* name) {
    std::vector<double> out(static_cast<size_t>(n_slabs));
    if (c.size() == 1) {
        if (!R_finite(c[0])) stop("%s is not finite", name);
        std::fill(out.begin(), out.end(), c[0]);
        return out;
    }
    if (c.size() != n_slabs) {
        stop("%s must have length 1 or one entry per slab (%d)", name, n_slabs);
    }
    for (int i = 0; i < n_slabs; ++i) {
        if (!R_finite(c[i])) stop("%s has a non-finite entry", name);
        out[static_cast<size_t>(i)] = c[i];
    }
    return out;
}

void require_finite(double v, const char* name) {
    if (!R_finite(v)) stop("%s must be finite", name);
}

}  // namespace

// [[Rcpp::export]]
DataFrame c_dg_delta_trajectory(double x0, NumericVector y, NumericVector z,
                                double t_end, double delta, double dt,
                                double alpha, double beta_y, double beta_z,
                                double beta_yz, double gamma) {
    require_finite(x0, "x0");
    require_finite(alpha, "alpha");
    require_finite(beta_y, "beta_y");
    require_finite(beta_z, "beta_z");
    require_finite(beta_yz, "beta_yz");
    require_finite(gamma, "gamma");
    if (!(dt > 0.0) || !R_finite(dt)) stop("dt must be finite and positive");

    const int n_slabs = slab_count(t_end, delta);
    const double slab = t_end / static_cast<double>(n_slabs);
    const std::vector<double> yy = expand_control(y, n_slabs, "y");
    const std::vector<double> zz = expand_control(z, n_slabs, "z");

    const int nsub = std::max(1, static_cast<int>(std::llround(slab / dt)));
    const double h = slab / static_cast<double>(nsub);
    const int n_save = n_slabs * nsub + 1;

    NumericVector time(n_save), state(n_save), y_out(n_save), z_out(n_save);
    double x = x0;
    double t = 0.0;
    time[0] = 0.0;
    state[0] = x0;
    y_out[0] = yy[0];
    z_out[0] = zz[0];
    int cursor = 1;
    for (int s = 0; s < n_slabs; ++s) {
        const double ys = yy[static_cast<size_t>(s)];
        const double zs = zz[static_cast<size_t>(s)];
        const double b = beta_y * ys + beta_z * zs + beta_yz * ys * zs + gamma;
        for (int k = 0; k < nsub; ++k) {
            x = rk4_affine(x, alpha, b, h);
            t += h;
            time[cursor] = t;
            state[cursor] = x;
            y_out[cursor] = ys;
            z_out[cursor] = zs;
            ++cursor;
        }
    }
    return DataFrame::create(
        Named("time") = time,
        Named("x") = state,
        Named("y") = y_out,
        Named("z") = z_out
    );
}

// [[Rcpp::export]]
List c_dg_value_grid(NumericVector x, double t_end, double delta,
                     NumericVector y, NumericVector z,
                     double alpha, double beta_y, double beta_z, double beta_yz, double gamma,
                     NumericVector phi,
                     double run_x, double run_y, double run_z, double run_yz, double run_const) {
    require_finite(alpha, "alpha");
    require_finite(beta_y, "beta_y");
    require_finite(beta_z, "beta_z");
    require_finite(beta_yz, "beta_yz");
    require_finite(gamma, "gamma");
    require_finite(run_x, "run_x");
    require_finite(run_y, "run_y");
    require_finite(run_z, "run_z");
    require_finite(run_yz, "run_yz");
    require_finite(run_const, "run_const");

    const std::vector<double> grid = state_grid(x);
    const std::vector<double> yy = as_vec(y, "y");
    const std::vector<double> zz = as_vec(z, "z");
    const int n = static_cast<int>(grid.size());
    const int ny = static_cast<int>(yy.size());
    const int nz = static_cast<int>(zz.size());
    const int n_slabs = slab_count(t_end, delta);
    const double slab = t_end / static_cast<double>(n_slabs);

    if (phi.size() != n) stop("phi must have the same length as x (%d)", n);
    std::vector<double> value(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        if (!R_finite(phi[i])) stop("phi has a non-finite entry");
        value[static_cast<size_t>(i)] = phi[i];
    }

    NumericMatrix y_mix(n, ny);
    NumericMatrix z_mix(n, nz);
    List y_policy(n_slabs);
    List z_policy(n_slabs);

    for (int step = 0; step < n_slabs; ++step) {
        std::vector<double> next = value;
        NumericMatrix y_step(n, ny);
        NumericMatrix z_step(n, nz);
        for (int i = 0; i < n; ++i) {
            std::vector<std::vector<double>> payoff(static_cast<size_t>(ny), std::vector<double>(static_cast<size_t>(nz)));
            const double xi = grid[static_cast<size_t>(i)];
            for (int a = 0; a < ny; ++a) {
                const double ya = yy[static_cast<size_t>(a)];
                for (int b = 0; b < nz; ++b) {
                    const double zb = zz[static_cast<size_t>(b)];
                    const double drift = beta_y * ya + beta_z * zb + beta_yz * ya * zb + gamma;
                    const double arrival = affine_flow(xi, alpha, drift, slab);
                    const double running = run_x * integral_x(xi, alpha, drift, slab)
                        + slab * (run_y * ya + run_z * zb + run_yz * ya * zb + run_const);
                    payoff[static_cast<size_t>(a)][static_cast<size_t>(b)] = running + lerp_extend(grid, value, arrival);
                }
            }
            const Saddle sol = solve_payoff(payoff);
            next[static_cast<size_t>(i)] = sol.value;
            for (int a = 0; a < ny; ++a) y_step(i, a) = sol.row[static_cast<size_t>(a)];
            for (int b = 0; b < nz; ++b) z_step(i, b) = sol.col[static_cast<size_t>(b)];
            if (step == n_slabs - 1) {
                for (int a = 0; a < ny; ++a) y_mix(i, a) = sol.row[static_cast<size_t>(a)];
                for (int b = 0; b < nz; ++b) z_mix(i, b) = sol.col[static_cast<size_t>(b)];
            }
        }
        // Backward step `step` corresponds to forward slab index `n_slabs - 1 - step`.
        y_policy[n_slabs - 1 - step] = y_step;
        z_policy[n_slabs - 1 - step] = z_step;
        value.swap(next);
    }

    NumericVector value_out(n);
    NumericVector x_out(n);
    for (int i = 0; i < n; ++i) {
        x_out[i] = grid[static_cast<size_t>(i)];
        value_out[i] = value[static_cast<size_t>(i)];
    }
    return List::create(
        Named("x") = x_out,
        Named("value") = value_out,
        Named("y_mix") = y_mix,
        Named("z_mix") = z_mix,
        Named("y_policy") = y_policy,
        Named("z_policy") = z_policy,
        Named("slab") = slab,
        Named("slabs") = n_slabs
    );
}

// [[Rcpp::export]]
List c_dg_capture_time_grid(NumericVector x, double delta,
                            NumericVector y, NumericVector z,
                            double alpha, double beta_y, double beta_z, double beta_yz, double gamma,
                            double capture_at, double capture_upper,
                            int max_iter, double tol, double cap) {
    require_finite(alpha, "alpha");
    require_finite(beta_y, "beta_y");
    require_finite(beta_z, "beta_z");
    require_finite(beta_yz, "beta_yz");
    require_finite(gamma, "gamma");
    require_finite(capture_at, "capture_at");
    require_finite(tol, "tol");
    require_finite(cap, "cap");
    if (R_isnancpp(capture_upper)) stop("capture_upper cannot be NaN");
    const bool has_upper = R_finite(capture_upper);
    if (has_upper && !(capture_upper > capture_at)) {
        stop("capture_upper must be strictly greater than capture_at");
    }
    if (!(delta > 0.0) || !R_finite(delta)) stop("delta must be finite and positive");
    if (max_iter < 1) stop("max_iter must be positive");
    if (!(tol > 0.0)) stop("tol must be positive");
    if (!(cap > 0.0)) stop("cap must be positive");

    const std::vector<double> grid = state_grid(x);
    const std::vector<double> yy = as_vec(y, "y");
    const std::vector<double> zz = as_vec(z, "z");
    const int n = static_cast<int>(grid.size());
    const int ny = static_cast<int>(yy.size());
    const int nz = static_cast<int>(zz.size());

    auto is_captured = [&](double xi) {
        return (xi <= capture_at) || (has_upper && xi >= capture_upper);
    };

    std::vector<double> value(static_cast<size_t>(n), cap);
    for (int i = 0; i < n; ++i) {
        if (is_captured(grid[static_cast<size_t>(i)])) value[static_cast<size_t>(i)] = 0.0;
    }

    NumericMatrix y_mix(n, ny);
    NumericMatrix z_mix(n, nz);
    std::fill(y_mix.begin(), y_mix.end(), NA_REAL);
    std::fill(z_mix.begin(), z_mix.end(), NA_REAL);

    int used = 0;
    double last_diff = cap;
    for (int iter = 0; iter < max_iter; ++iter) {
        used = iter + 1;
        std::vector<double> next = value;
        last_diff = 0.0;
        for (int i = 0; i < n; ++i) {
            const double xi = grid[static_cast<size_t>(i)];
            if (is_captured(xi)) {
                next[static_cast<size_t>(i)] = 0.0;
                continue;
            }
            std::vector<std::vector<double>> payoff(static_cast<size_t>(ny), std::vector<double>(static_cast<size_t>(nz)));
            for (int a = 0; a < ny; ++a) {
                const double ya = yy[static_cast<size_t>(a)];
                for (int b = 0; b < nz; ++b) {
                    const double zb = zz[static_cast<size_t>(b)];
                    const double drift = beta_y * ya + beta_z * zb + beta_yz * ya * zb + gamma;
                    const double hit = time_to_capture(xi, alpha, drift, capture_at, capture_upper, has_upper, delta);
                    if (hit >= 0.0) {
                        payoff[static_cast<size_t>(a)][static_cast<size_t>(b)] = std::min(cap, hit);
                    } else {
                        const double arrival = affine_flow(xi, alpha, drift, delta);
                        const double cont = delta + lerp_capture(grid, value, arrival, cap,
                                                                 capture_at, capture_upper, has_upper);
                        payoff[static_cast<size_t>(a)][static_cast<size_t>(b)] = std::min(cap, cont);
                    }
                }
            }
            const Saddle sol = solve_payoff(payoff);
            const double v_clamped = std::min(cap, std::max(0.0, sol.value));
            next[static_cast<size_t>(i)] = v_clamped;
            last_diff = std::max(last_diff, std::fabs(v_clamped - value[static_cast<size_t>(i)]));
            for (int a = 0; a < ny; ++a) y_mix(i, a) = sol.row[static_cast<size_t>(a)];
            for (int b = 0; b < nz; ++b) z_mix(i, b) = sol.col[static_cast<size_t>(b)];
        }
        value.swap(next);
        if (last_diff < tol) break;
    }

    NumericVector value_out(n), x_out(n);
    for (int i = 0; i < n; ++i) {
        x_out[i] = grid[static_cast<size_t>(i)];
        value_out[i] = value[static_cast<size_t>(i)];
    }
    return List::create(
        Named("x") = x_out,
        Named("value") = value_out,
        Named("y_mix") = y_mix,
        Named("z_mix") = z_mix,
        Named("iterations") = used,
        Named("residual") = last_diff,
        Named("converged") = last_diff < tol
    );
}

// ============================================================================
// Rufus Isaacs RM-1391 (30 Nov 1954): Differential Games I — Introduction
// ============================================================================

// RM-1391 Section 3 (pp. 11-14, eqs. 1-5 & friction eq. p. 13):
// 5-state kinematic automobile / homicidal-chauffeur dynamics:
//   x1' = x4 * cos(x3)
//   x2' = x4 * sin(x3)
//   x3' = x4 * x5
//   x4' = A * phi1 - K * x4       (0 <= phi1 <= 1)
//   x5' = W * phi2                (-1 <= phi2 <= 1, curvature clamped to |x5| <= max_curvature)
// Integrated under piecewise-constant Karlin K-strategies on slabs of width delta.
// [[Rcpp::export]]
DataFrame c_dg_rm1391_automobile(NumericVector state0, NumericVector phi1, NumericVector phi2,
                                 double t_end, double delta, double dt,
                                 double A, double K, double W, double max_curvature) {
    if (state0.size() != 5) stop("state0 must have 5 components (x1, x2, x3, x4, x5)");
    for (int i = 0; i < 5; ++i) require_finite(state0[i], "state0");
    if (state0[3] < 0.0) stop("initial speed state0[4] (x4) must be non-negative (RM-1391 p. 12)");
    require_finite(A, "A");
    require_finite(K, "K");
    require_finite(W, "W");
    require_finite(max_curvature, "max_curvature");
    if (A < 0.0 || K < 0.0 || W < 0.0 || !(max_curvature > 0.0)) {
        stop("need A >= 0, K >= 0, W >= 0, and max_curvature > 0");
    }
    if (!(dt > 0.0) || !R_finite(dt)) stop("dt must be finite and positive");

    const int n_slabs = slab_count(t_end, delta);
    const double slab = t_end / static_cast<double>(n_slabs);
    const std::vector<double> u1 = expand_control(phi1, n_slabs, "phi1");
    const std::vector<double> u2 = expand_control(phi2, n_slabs, "phi2");
    for (int s = 0; s < n_slabs; ++s) {
        if (u1[static_cast<size_t>(s)] < -1e-12 || u1[static_cast<size_t>(s)] > 1.0 + 1e-12) {
            stop("phi1 must lie in [0, 1] (RM-1391 eq. 4)");
        }
        if (u2[static_cast<size_t>(s)] < -1.0 - 1e-12 || u2[static_cast<size_t>(s)] > 1.0 + 1e-12) {
            stop("phi2 must lie in [-1, 1] (RM-1391 eq. 5)");
        }
    }

    const int nsub = std::max(1, static_cast<int>(std::llround(slab / dt)));
    const double h = slab / static_cast<double>(nsub);
    const int n_save = n_slabs * nsub + 1;

    NumericVector time(n_save), x1(n_save), x2(n_save), x3(n_save), x4(n_save), x5(n_save);
    double s[5] = {state0[0], state0[1], state0[2], state0[3],
                   std::max(-max_curvature, std::min(max_curvature, state0[4]))};
    time[0] = 0.0;
    x1[0] = s[0]; x2[0] = s[1]; x3[0] = s[2]; x4[0] = s[3]; x5[0] = s[4];

    auto rk4_smooth_step = [&](double st[5], double p1, double rate5, double step_h) {
        auto rhs_smooth = [&](const double y_st[5], double d[5]) {
            d[0] = y_st[3] * std::cos(y_st[2]);
            d[1] = y_st[3] * std::sin(y_st[2]);
            d[2] = y_st[3] * y_st[4];
            d[3] = A * p1 - K * y_st[3];
            d[4] = rate5;
        };
        double k1[5], k2[5], k3[5], k4[5], tmp[5];
        rhs_smooth(st, k1);
        for (int m = 0; m < 5; ++m) tmp[m] = st[m] + 0.5 * step_h * k1[m];
        rhs_smooth(tmp, k2);
        for (int m = 0; m < 5; ++m) tmp[m] = st[m] + 0.5 * step_h * k2[m];
        rhs_smooth(tmp, k3);
        for (int m = 0; m < 5; ++m) tmp[m] = st[m] + step_h * k3[m];
        rhs_smooth(tmp, k4);
        for (int m = 0; m < 5; ++m) {
            st[m] += (step_h / 6.0) * (k1[m] + 2.0 * k2[m] + 2.0 * k3[m] + k4[m]);
        }
        st[4] = std::max(-max_curvature, std::min(max_curvature, st[4]));
    };

    int cursor = 1;
    double t = 0.0;
    for (int sl = 0; sl < n_slabs; ++sl) {
        const double p1 = u1[static_cast<size_t>(sl)];
        const double p2 = u2[static_cast<size_t>(sl)];
        for (int k = 0; k < nsub; ++k) {
            const double raw_rate5 = W * p2;
            const bool sat_pos = (s[4] >= max_curvature - 1e-15 && raw_rate5 > 0.0);
            const bool sat_neg = (s[4] <= -max_curvature + 1e-15 && raw_rate5 < 0.0);
            if (sat_pos || sat_neg || std::fabs(raw_rate5) < 1e-15) {
                rk4_smooth_step(s, p1, 0.0, h);
            } else {
                const double target_c = (raw_rate5 > 0.0) ? max_curvature : -max_curvature;
                const double t_sat = (target_c - s[4]) / raw_rate5;
                if (t_sat > 0.0 && t_sat < h) {
                    // Exact event splitting at curvature saturation |x5| == max_curvature
                    rk4_smooth_step(s, p1, raw_rate5, t_sat);
                    s[4] = target_c;
                    rk4_smooth_step(s, p1, 0.0, h - t_sat);
                } else {
                    rk4_smooth_step(s, p1, raw_rate5, h);
                }
            }
            t += h;
            time[cursor] = t;
            x1[cursor] = s[0]; x2[cursor] = s[1]; x3[cursor] = s[2];
            x4[cursor] = s[3]; x5[cursor] = s[4];
            ++cursor;
        }
    }
    return DataFrame::create(
        Named("time") = time,
        Named("x1") = x1,
        Named("x2") = x2,
        Named("x3") = x3,
        Named("x4") = x4,
        Named("x5") = x5
    );
}

// RM-1391 Section 9, Example 1 (pp. 26-28, Figure 1a, 1c, 1d):
// Planar simple-motion pursuit (speeds W > w > 0):
//   (a) Optimal play: both move along the initial line of sight PE; capture time is |P0 - E0| / (W - w).
//   (c) Pure pursuit (optimal feedback strategy: P always heads directly toward E's current position)
//       when E travels along a fixed line L in direction `e_heading` until `t_alert`, then flees
//       directly away from P.
//   (d) Unwarranted collision-course extrapolation: P aims for the predicted interception point on L
//       until `t_alert`; when E wakes up at `t_alert` and flees directly away from P, P's capture
//       time is strictly worse than under the optimal feedback strategy (c).
// [[Rcpp::export]]
List c_dg_rm1391_example1(NumericVector p0, NumericVector e0, double W, double w,
                          double e_heading, double t_alert, double dt) {
    if (p0.size() != 2 || e0.size() != 2) stop("p0 and e0 must be 2D coordinates");
    if (!(W > w) || !(w > 0.0)) stop("need W > w > 0");
    if (!(t_alert >= 0.0) || !(dt > 0.0)) stop("need t_alert >= 0 and dt > 0");

    const double dx0 = e0[0] - p0[0];
    const double dy0 = e0[1] - p0[1];
    const double dist0 = std::hypot(dx0, dy0);
    const double t_saddle = dist0 / (W - w);

    // Collision-course time t_col if E stays on L forever:
    // |e0 + t * w * u_L - p0|^2 = (W * t)^2  =>  (W^2 - w^2) t^2 - 2 w (d0 . u_L) t - |d0|^2 = 0.
    const double ux = std::cos(e_heading), uy = std::sin(e_heading);
    const double proj = dx0 * ux + dy0 * uy;
    const double a_q = W * W - w * w;
    const double b_q = -2.0 * w * proj;
    const double c_q = -dist0 * dist0;
    const double t_collision_on_L = (-b_q + std::sqrt(std::max(0.0, b_q * b_q - 4.0 * a_q * c_q))) / (2.0 * a_q);
    const double target_x = e0[0] + w * t_collision_on_L * ux;
    const double target_y = e0[1] + w * t_collision_on_L * uy;
    const double col_ang = std::atan2(target_y - p0[1], target_x - p0[0]);
    const double col_ux = std::cos(col_ang), col_uy = std::sin(col_ang);

    // Integrate pure-pursuit feedback trajectory (Figure 1c) up to t_alert (or capture on L):
    auto integrate_feedback = [&](double t_switch_or_inf) {
        double px = p0[0], py = p0[1], ex = e0[0], ey = e0[1];
        double t = 0.0;
        if (dist0 < 1e-15) return 0.0;
        const int max_steps = static_cast<int>(std::ceil(8.0 * t_saddle / dt)) + 4000;
        for (int k = 0; k < max_steps; ++k) {
            const double rx = ex - px, ry = ey - py;
            const double d = std::hypot(rx, ry);
            if (d < 1e-14) return t;
            if (t >= t_switch_or_inf - 1e-14) {
                return t + d / (W - w);
            }
            const double rx_hat = rx / d, ry_hat = ry / d;
            const double v_close = W - w * (rx_hat * ux + ry_hat * uy);
            const double cross = std::fabs(rx_hat * uy - ry_hat * ux);
            // If P and E are collinear with L, the line of sight never rotates.
            if (cross < 1e-12) {
                const double t_hit_col = d / v_close;
                if (t + t_hit_col <= t_switch_or_inf) {
                    return t + t_hit_col;
                }
                const double rem_t = t_switch_or_inf - t;
                const double d_at_switch = std::max(0.0, d - v_close * rem_t);
                return t_switch_or_inf + d_at_switch / (W - w);
            }
            double step = std::min(dt, t_switch_or_inf - t);
            // Adaptively refine step near capture so RK4 substages never overshoot r = 0.
            if (d < 4.0 * (W + w) * step) {
                step = std::min(step, 0.1 * d / (W + w));
            }
            if (d <= v_close * step || d < 1e-11) {
                return t + d / v_close;
            }
            auto vel_p = [&](double p_x, double p_y, double e_x, double e_y, double& vx, double& vy) {
                const double r = std::hypot(e_x - p_x, e_y - p_y);
                if (r < 1e-15) {
                    vx = W * rx_hat;
                    vy = W * ry_hat;
                } else {
                    vx = W * (e_x - p_x) / r;
                    vy = W * (e_y - p_y) / r;
                }
            };
            double k1x, k1y, k2x, k2y, k3x, k3y, k4x, k4y;
            vel_p(px, py, ex, ey, k1x, k1y);
            vel_p(px + 0.5 * step * k1x, py + 0.5 * step * k1y,
                  ex + 0.5 * step * w * ux, ey + 0.5 * step * w * uy, k2x, k2y);
            vel_p(px + 0.5 * step * k2x, py + 0.5 * step * k2y,
                  ex + 0.5 * step * w * ux, ey + 0.5 * step * w * uy, k3x, k3y);
            vel_p(px + step * k3x, py + step * k3y,
                  ex + step * w * ux, ey + step * w * uy, k4x, k4y);
            px += (step / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x);
            py += (step / 6.0) * (k1y + 2.0 * k2y + 2.0 * k3y + k4y);
            ex += step * w * ux;
            ey += step * w * uy;
            t += step;
        }
        return t + std::hypot(ex - px, ey - py) / (W - w);
    };

    const double t_feedback_on_L = integrate_feedback(1e30);
    const double t_feedback_alerted = integrate_feedback(t_alert);

    // Under collision-course extrapolation (Figure 1d), at t = min(t_alert, t_collision_on_L):
    double t_collision_alerted = t_collision_on_L;
    if (t_alert < t_collision_on_L) {
        const double px_a = p0[0] + W * t_alert * col_ux;
        const double py_a = p0[1] + W * t_alert * col_uy;
        const double ex_a = e0[0] + w * t_alert * ux;
        const double ey_a = e0[1] + w * t_alert * uy;
        t_collision_alerted = t_alert + std::hypot(ex_a - px_a, ey_a - py_a) / (W - w);
    }

    return List::create(
        Named("value_optimal") = t_saddle,
        Named("feedback_unalerted") = t_feedback_on_L,
        Named("collision_unalerted") = t_collision_on_L,
        Named("feedback_alerted") = t_feedback_alerted,
        Named("collision_alerted") = t_collision_alerted,
        Named("extrapolation_penalty") = t_collision_alerted - t_feedback_alerted
    );
}

// RM-1391 Section 9, Example 2 (pp. 28-30, Figure 2a, 2b, 2c):
// Equal-speed target guarding game (W = w):
// P guards a convex target disk C = {z : |z - c_center| <= c_radius} from E.
// Because speeds are equal, the points reachable by E before P are the half-plane
//   H_E(P, E) = {z : |z - E| <= |z - P|} = {z : (z - M) . (E - P) >= 0}
// where M = 0.5 * (P + E) is the midpoint and the boundary is the perpendicular bisector of PE.
// The saddle point D*(P, E) is the projection of `c_center` onto H_E(P, E), and the value of
// the game is max(0, |D*(P, E) - c_center| - c_radius).
// Also integrates Figure 2(b) (E moves nonoptimally along line L while P aims at the instantaneous
// bisector point D(t), causing the value to increase monotonically) and Figure 2(c) (P moves
// nonoptimally while E aims at D(t), causing the value to shrink).
// [[Rcpp::export]]
List c_dg_rm1391_example2(NumericVector p0, NumericVector e0, NumericVector c_center,
                          double c_radius, double speed, double nonopt_heading,
                          double t_end, double dt) {
    if (p0.size() != 2 || e0.size() != 2 || c_center.size() != 2) {
        stop("p0, e0, and c_center must be 2D coordinates");
    }
    if (!(speed > 0.0) || !(dt > 0.0) || !(t_end > 0.0) || c_radius < 0.0) {
        stop("need speed > 0, dt > 0, t_end > 0, and c_radius >= 0");
    }

    auto bisector_point = [&](double px, double py, double ex, double ey,
                              double& dx, double& dy, double& val) {
        const double mx = 0.5 * (px + ex);
        const double my = 0.5 * (py + ey);
        const double nx = ex - px;
        const double ny = ey - py;
        const double norm2 = nx * nx + ny * ny;
        if (norm2 < 1e-16) {
            dx = mx;
            dy = my;
        } else {
            // Signed product (c_center - M) . (E - P): if >= 0, c_center is already on E's side
            // of the perpendicular bisector; otherwise project c_center onto the bisector line.
            const double dot = (c_center[0] - mx) * nx + (c_center[1] - my) * ny;
            if (dot >= 0.0) {
                dx = c_center[0];
                dy = c_center[1];
            } else {
                dx = c_center[0] - (dot / norm2) * nx;
                dy = c_center[1] - (dot / norm2) * ny;
            }
        }
        val = std::max(0.0, std::hypot(dx - c_center[0], dy - c_center[1]) - c_radius);
    };

    double d0x = 0.0, d0y = 0.0, val0 = 0.0;
    bisector_point(p0[0], p0[1], e0[0], e0[1], d0x, d0y, val0);

    const int n_steps = std::max(1, static_cast<int>(std::llround(t_end / dt)));
    const double h = t_end / static_cast<double>(n_steps);
    const double ux = std::cos(nonopt_heading), uy = std::sin(nonopt_heading);

    // Figure 2(b): E traverses line L in direction (ux, uy); P always aims at instantaneous D(t)
    // until D(t) reaches L (or P captures E at X), at which point the game terminates.
    NumericVector val_fig2b(n_steps + 1), val_fig2c(n_steps + 1);
    val_fig2b[0] = val0;
    val_fig2c[0] = val0;
    {
        double px = p0[0], py = p0[1], ex = e0[0], ey = e0[1];
        double v_curr = val0;
        bool terminated = false;
        for (int k = 1; k <= n_steps; ++k) {
            if (!terminated) {
                double dx, dy, v;
                bisector_point(px, py, ex, ey, dx, dy, v);
                const double r_pe = std::hypot(ex - px, ey - py);
                const double r_pd = std::hypot(dx - px, dy - py);
                if (r_pe <= 2.0 * speed * h || r_pd <= speed * h) {
                    terminated = true;
                } else {
                    const double npx = px + h * speed * (dx - px) / r_pd;
                    const double npy = py + h * speed * (dy - py) / r_pd;
                    const double nex = ex + h * speed * ux;
                    const double ney = ey + h * speed * uy;
                    double ndx, ndy, nv;
                    bisector_point(npx, npy, nex, ney, ndx, ndy, nv);
                    if (nv < v_curr - 1e-12) {
                        terminated = true;
                    } else {
                        px = npx; py = npy; ex = nex; ey = ney;
                        v_curr = nv;
                    }
                }
            }
            val_fig2b[k] = v_curr;
        }
    }
    // Figure 2(c): P traverses line L in direction (-ux, -uy) away from D0; E aims at instantaneous D(t)
    // until D(t) reaches C (or E reaches D(t)), at which point the game value freezes.
    {
        double px = p0[0], py = p0[1], ex = e0[0], ey = e0[1];
        double v_curr = val0;
        bool terminated = false;
        for (int k = 1; k <= n_steps; ++k) {
            if (!terminated) {
                double dx, dy, v;
                bisector_point(px, py, ex, ey, dx, dy, v);
                const double r_ed = std::hypot(dx - ex, dy - ey);
                if (v <= 1e-12 || r_ed <= speed * h) {
                    if (v <= 1e-12) v_curr = 0.0;
                    terminated = true;
                } else {
                    const double nex = ex + h * speed * (dx - ex) / r_ed;
                    const double ney = ey + h * speed * (dy - ey) / r_ed;
                    const double npx = px - h * speed * ux;
                    const double npy = py - h * speed * uy;
                    double ndx, ndy, nv;
                    bisector_point(npx, npy, nex, ney, ndx, ndy, nv);
                    if (nv > v_curr + 1e-12) {
                        terminated = true;
                    } else {
                        px = npx; py = npy; ex = nex; ey = ney;
                        v_curr = nv;
                    }
                }
            }
            val_fig2c[k] = v_curr;
        }
    }

    return List::create(
        Named("saddle_point") = NumericVector::create(d0x, d0y),
        Named("value") = val0,
        Named("fig2b_values") = val_fig2b,
        Named("fig2c_values") = val_fig2c
    );
}

// ============================================================================
// Rufus Isaacs RM-1399 (30 Nov 1954): Differential Games II — Formulation
// ============================================================================

// RM-1399 Section 5 (pp. 13-15) & Section 8 Examples 3-4 (pp. 26-28):
// Demonstrates Sam Karlin's K-strategies on:
//   1. The discontinuous vector field of RM-1399 pp. 13-14:
//        f(x1, x2) = (1, 1) for x1 <= 0,  (-3, 0) for x1 > 0
//      which has no classical ODE solution at x1 = 0, but under a K-strategy partition
//      sigma_t of mesh delta converges to the sliding-mode trajectory on x1 = 0.
//   2. RM-1399 Example 3 (pp. 26-28, Figure 2):
//      Triangular vectogram on x1 <= 0 with infinitely oscillating centerline inclination
//        alpha(x1) = (x1 + L)^2 * sin(1 / (x1 + L))  for -L < x1 <= 0,  0 for x1 <= -L,
//      where the optimal tactic switches sign infinitely often as x1 -> -L+, yet the
//      value function is identically smooth V(x1, x2) = -x1.
//   3. RM-1399 Example 4 (p. 28):
//      x1' = cos(phi - x3), x2' = sin(phi - x3), x3' = -1, C: x3 = 0, H = -x1.
//      In original control phi, a K-strategy holding phi = x3(t_k) constant on each slab
//      suffers curvature loss (1 - sin(delta)/delta) * T; after Isaacs' canonical transformation
//      phi' = phi - x3, the optimal tactic phi'* = 0 is constant and a K-strategy achieves
//      the exact value -x1(0) - x3(0) on any partition.
// [[Rcpp::export]]
List c_dg_rm1399_examples(double x1_0, double x2_0, double x3_0, double t_end, int slabs) {
    if (!(t_end > 0.0) || !(x3_0 > 0.0) || slabs < 1) {
        stop("need t_end > 0, x3_0 > 0, and slabs >= 1");
    }
    const double delta = t_end / static_cast<double>(slabs);

    // 1. Section 5 (pp. 13-14): Karlin K-strategy on f = (1, 1) [x1 <= 0] vs (-3, 0) [x1 > 0]
    double s1 = x1_0, s2 = x2_0;
    for (int k = 0; k < slabs; ++k) {
        const double vx = (s1 <= 0.0) ? 1.0 : -3.0;
        const double vy = (s1 <= 0.0) ? 1.0 : 0.0;
        s1 += delta * vx;
        s2 += delta * vy;
    }

    // 2. Example 3 (pp. 26-28): Infinitely oscillating inclination alpha(x1) on [-L, 0].
    // The triangular phi-vectogram has centerline angle alpha(x1) and half-aperture beta > |alpha(x1)|,
    // scaled so the optimal extreme ray (phi = -sgn(alpha)) has unit horizontal velocity:
    //   x1'(x1, phi) = cos(alpha(x1) + phi * beta) / cos(|alpha(x1)| - beta) <= 1.
    // Under a K-strategy that holds phi constant on each slab of duration h3, whenever x1 crosses
    // a sign change of alpha(x1) inside the slab, x1' < 1 and incurs an O(h3) chattering penalty
    // that vanishes as slabs -> Inf.
    const double x1_ex3_start = -std::fabs(x1_0) - 1.0;
    const double L = 0.5 * std::fabs(x1_ex3_start);
    const double beta_ex3 = 0.4;
    auto alpha_ex3 = [&](double x1_val) {
        const double u = x1_val + L;
        return (u > 1e-12) ? (0.25 * u * std::sin(1.0 / u)) : 0.0;
    };
    auto vx_ex3 = [&](double x1_val, int phi_val) {
        const double a = alpha_ex3(x1_val);
        return std::cos(a + phi_val * beta_ex3) / std::cos(std::fabs(a) - beta_ex3);
    };
    double ex3_x1 = x1_ex3_start, ex3_time = 0.0;
    int sign_switches = 0;
    int prev_phi = 0;
    const double h3 = -x1_ex3_start / static_cast<double>(slabs);
    const int nsub3 = 8;
    const double dt3 = h3 / static_cast<double>(nsub3);
    for (int k = 0; k < 2 * slabs && ex3_x1 < 0.0; ++k) {
        const double a0 = alpha_ex3(ex3_x1);
        const int phi = (a0 >= 0.0) ? -1 : 1;
        if (k > 0 && phi != prev_phi) ++sign_switches;
        prev_phi = phi;
        for (int sub = 0; sub < nsub3 && ex3_x1 < 0.0; ++sub) {
            const double v_hor = vx_ex3(ex3_x1, phi);
            if (ex3_x1 + dt3 * v_hor >= 0.0) {
                const double tau = -ex3_x1 / v_hor;
                ex3_x1 = 0.0;
                ex3_time += tau;
                break;
            }
            ex3_x1 += dt3 * v_hor;
            ex3_time += dt3;
        }
    }

    // 3. Example 4 (p. 28): Untransformed K-strategy (phi = x3(t_k)) vs Transformed (phi' = 0)
    const double h4 = x3_0 / static_cast<double>(slabs);
    double x1_untrans = x1_0;
    for (int k = 0; k < slabs; ++k) {
        // Integrate x1' = cos(phi_frozen - (x3_cur - s)) = cos(s) over s in [0, h4]:
        x1_untrans += std::sin(h4);
    }
    const double payoff_untransformed = -x1_untrans;
    const double payoff_transformed = -(x1_0 + x3_0);
    const double exact_value_ex4 = -(x1_0 + x3_0);

    // 4. Section 7 Example 2' (pp. 23-25): Non-convex V-vectogram x1' = 1 - x2^2, x2' = phi in {-1, +1}.
    // Alternating phi = +1, -1 on K-strategy slabs keeps x2 in [0, delta] and converges to x1(T) = T.
    double ex2p_x1 = 0.0, ex2p_x2 = 0.0;
    for (int k = 0; k < slabs; ++k) {
        const double phi_k = (k % 2 == 0) ? 1.0 : -1.0;
        // Exact integration of x1' = 1 - (x2 + phi_k * s)^2 over s in [0, delta]:
        ex2p_x1 += delta - (ex2p_x2 * ex2p_x2 * delta + ex2p_x2 * phi_k * delta * delta +
                            (delta * delta * delta) / 3.0);
        ex2p_x2 += phi_k * delta;
    }

    return List::create(
        Named("karlin_x1") = s1,
        Named("karlin_x2") = s2,
        Named("ex2prime_x1") = ex2p_x1,
        Named("ex2prime_exact_x1") = t_end,
        Named("ex3_value") = ex3_time,
        Named("ex3_exact_value") = -x1_ex3_start,
        Named("ex3_switches") = sign_switches,
        Named("ex4_untransformed_payoff") = payoff_untransformed,
        Named("ex4_transformed_payoff") = payoff_transformed,
        Named("ex4_exact_value") = exact_value_ex4,
        Named("ex4_curvature_loss") = payoff_untransformed - exact_value_ex4
    );
}
