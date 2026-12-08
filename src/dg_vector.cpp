// Vector-state Friedman delta-games.
//
// On each slab every player holds a pure action. The lower value is the game
// in which the maximizer commits first (max_i min_j). The upper value is the
// game in which the minimizer commits first (min_j max_i). The value used as
// the Isaacs solution is the mixed saddle of that same one-slab matrix, solved
// by the Forged zero-sum LP. Ky Fan is evaluated on the witness node, where
// the stage game has no pure saddle.
//
// Slab maps are the exact flows of the dynamics below (affine, simple motion,
// or a straight segment). The grid only discretizes the state at which the
// feedback is chosen.

#include <Rcpp.h>
#include "gt/zerosum.hpp"
#include "linarm/gametheory.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

using namespace Rcpp;

namespace {

int g_lp_calls = 0;
int g_ky_calls = 0;

struct Saddle {
    double value;
    double lower;
    double upper;
    std::vector<double> row;
    std::vector<double> col;
};

Saddle solve_matrix(const std::vector<std::vector<double>>& payoff) {
    const int ny = static_cast<int>(payoff.size());
    const int nz = ny == 0 ? 0 : static_cast<int>(payoff[0].size());
    Saddle s;
    s.row.assign(static_cast<size_t>(ny), 0.0);
    s.col.assign(static_cast<size_t>(nz), 0.0);
    s.lower = -std::numeric_limits<double>::infinity();
    s.upper = std::numeric_limits<double>::infinity();
    for (int i = 0; i < ny; ++i) {
        double row_min = std::numeric_limits<double>::infinity();
        for (int j = 0; j < nz; ++j) row_min = std::min(row_min, payoff[static_cast<size_t>(i)][static_cast<size_t>(j)]);
        if (row_min > s.lower) {
            s.lower = row_min;
        }
    }
    for (int j = 0; j < nz; ++j) {
        double col_max = -std::numeric_limits<double>::infinity();
        for (int i = 0; i < ny; ++i) col_max = std::max(col_max, payoff[static_cast<size_t>(i)][static_cast<size_t>(j)]);
        if (col_max < s.upper) s.upper = col_max;
    }
    for (const auto& row : payoff) {
        for (double v : row) {
            if (!std::isfinite(v)) stop("slab payoff has a non-finite entry");
        }
    }
    const gt::ZeroSumSolution sol = gt::solve_zero_sum(payoff);
    ++g_lp_calls;
    if (!sol.ok) {
        stop("Forged zero-sum LP failed: %s", sol.err.c_str());
    }
    s.value = sol.value;
    s.row = sol.row;
    s.col = sol.col;
    return s;
}

double ky_fan_of(const std::vector<std::vector<double>>& payoff) {
    const int n = static_cast<int>(payoff.size());
    const int m = n == 0 ? 0 : static_cast<int>(payoff[0].size());
    std::vector<double> A(static_cast<size_t>(n * m)), c(static_cast<size_t>(n), 0.0), b(static_cast<size_t>(m), 0.0);
    std::vector<double> x(static_cast<size_t>(n)), y(static_cast<size_t>(m));
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < m; ++j) A[static_cast<size_t>(i * m + j)] = payoff[static_cast<size_t>(i)][static_cast<size_t>(j)];
    const int rc = linarm_ky_fan_minimax_f64(n, m, A.data(), c.data(), b.data(), x.data(), y.data(), 20000, 1e-10);
    ++g_ky_calls;
    if (rc != 0) stop("Ky Fan minimax failed");
    double val = 0.0;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < m; ++j) val += x[static_cast<size_t>(i)] * A[static_cast<size_t>(i * m + j)] * y[static_cast<size_t>(j)];
    return val;
}

struct Grid2 {
    std::vector<double> x, y;
    double hx, hy;
    int nx, ny;
    int index(int i, int j) const { return i + nx * j; }
};

Grid2 make_grid(NumericVector x, NumericVector y) {
    if (x.size() < 2 || y.size() < 2) stop("each state axis needs at least two nodes");
    Grid2 g;
    g.nx = static_cast<int>(x.size());
    g.ny = static_cast<int>(y.size());
    g.x.resize(static_cast<size_t>(g.nx));
    g.y.resize(static_cast<size_t>(g.ny));
    for (int i = 0; i < g.nx; ++i) {
        if (!R_finite(x[i])) stop("x has a non-finite node");
        g.x[static_cast<size_t>(i)] = x[i];
        if (i > 0 && !(g.x[static_cast<size_t>(i)] > g.x[static_cast<size_t>(i - 1)])) stop("x must be strictly increasing");
    }
    for (int j = 0; j < g.ny; ++j) {
        if (!R_finite(y[j])) stop("y has a non-finite node");
        g.y[static_cast<size_t>(j)] = y[j];
        if (j > 0 && !(g.y[static_cast<size_t>(j)] > g.y[static_cast<size_t>(j - 1)])) stop("y must be strictly increasing");
    }
    g.hx = g.x[1] - g.x[0];
    g.hy = g.y[1] - g.y[0];
    for (int i = 2; i < g.nx; ++i) {
        if (std::fabs((g.x[static_cast<size_t>(i)] - g.x[static_cast<size_t>(i - 1)]) - g.hx) > 1e-8 * std::max(1.0, std::fabs(g.hx)))
            stop("x must be uniformly spaced");
    }
    for (int j = 2; j < g.ny; ++j) {
        if (std::fabs((g.y[static_cast<size_t>(j)] - g.y[static_cast<size_t>(j - 1)]) - g.hy) > 1e-8 * std::max(1.0, std::fabs(g.hy)))
            stop("y must be uniformly spaced");
    }
    return g;
}

double lerp2(const Grid2& g, const std::vector<double>& val, double x, double y, bool clamp) {
    if (clamp) {
        if (x < g.x.front()) x = g.x.front();
        if (x > g.x.back()) x = g.x.back();
        if (y < g.y.front()) y = g.y.front();
        if (y > g.y.back()) y = g.y.back();
    }
    double tx = (x - g.x.front()) / g.hx;
    double ty = (y - g.y.front()) / g.hy;
    int i = static_cast<int>(std::floor(tx));
    int j = static_cast<int>(std::floor(ty));
    if (i < 0) i = 0;
    if (j < 0) j = 0;
    if (i > g.nx - 2) i = g.nx - 2;
    if (j > g.ny - 2) j = g.ny - 2;
    const double wx = tx - i;
    const double wy = ty - j;
    const double v00 = val[static_cast<size_t>(g.index(i, j))];
    const double v10 = val[static_cast<size_t>(g.index(i + 1, j))];
    const double v01 = val[static_cast<size_t>(g.index(i, j + 1))];
    const double v11 = val[static_cast<size_t>(g.index(i + 1, j + 1))];
    const double a = (1.0 - wx) * v00 + wx * v10;
    const double b = (1.0 - wx) * v01 + wx * v11;
    return (1.0 - wy) * a + wy * b;
}

int slabs_of(double t_end, int slabs) {
    if (!(t_end > 0.0) || !R_finite(t_end)) stop("t_end must be finite and positive");
    if (slabs < 1) stop("slabs must be positive");
    return slabs;
}

// RK4 for the uncontrolled double integrator x1' = x2, x2' = 0.
void rk4_nilpotent(double& x1, double& x2, double dt) {
    auto f1 = [](double, double s2) { return s2; };
    auto f2 = [](double, double) { return 0.0; };
    const double k11 = f1(x1, x2);
    const double k12 = f2(x1, x2);
    const double k21 = f1(x1 + 0.5 * dt * k11, x2 + 0.5 * dt * k12);
    const double k22 = f2(x1 + 0.5 * dt * k11, x2 + 0.5 * dt * k12);
    const double k31 = f1(x1 + 0.5 * dt * k21, x2 + 0.5 * dt * k22);
    const double k32 = f2(x1 + 0.5 * dt * k21, x2 + 0.5 * dt * k22);
    const double k41 = f1(x1 + dt * k31, x2 + dt * k32);
    const double k42 = f2(x1 + dt * k31, x2 + dt * k32);
    x1 += (dt / 6.0) * (k11 + 2.0 * k21 + 2.0 * k31 + k41);
    x2 += (dt / 6.0) * (k12 + 2.0 * k22 + 2.0 * k32 + k42);
}

struct Heading {
    double c, s;
};

std::vector<Heading> headings(int n) {
    if (n < 4) stop("n_heading must be at least 4");
    std::vector<Heading> h(static_cast<size_t>(n));
    for (int k = 0; k < n; ++k) {
        const double th = 6.283185307179586 * static_cast<double>(k) / static_cast<double>(n);
        h[static_cast<size_t>(k)] = Heading{std::cos(th), std::sin(th)};
    }
    return h;
}

bool disk_hit(double x, double y, double vx, double vy, double radius, double dt, double& t_hit) {
    const double c0 = x * x + y * y - radius * radius;
    if (c0 <= 0.0) {
        t_hit = 0.0;
        return true;
    }
    const double a = vx * vx + vy * vy;
    const double b = 2.0 * (x * vx + y * vy);
    const double disc = b * b - 4.0 * a * c0;
    if (a < 1e-14 || disc < 0.0) return false;
    const double s = std::sqrt(disc);
    const double t1 = (-b - s) / (2.0 * a);
    const double t2 = (-b + s) / (2.0 * a);
    t_hit = -1.0;
    if (t1 > 1e-12 && t1 <= dt * (1.0 + 1e-9)) t_hit = t1;
    if (t2 > 1e-12 && t2 <= dt * (1.0 + 1e-9) && (t_hit < 0.0 || t2 < t_hit)) t_hit = t2;
    return t_hit >= 0.0;
}

}  // namespace

// Fixed-horizon game on (x, y).
//   x' = u + v,   u, v in {-1, +1}
//   y' = 1
//   phi = x^2 + y
// The Isaacs value is x^2 + y + (T - t). Finite slabs leave an O(delta)
// gap between the pure upper value, the pure lower value, and the mixed
// saddle; the gap closes as the partition is refined. At x = 0 the stage
// matrix has no pure saddle and the LP mixture is (1/2, 1/2).
// [[Rcpp::export]]
List c_dg_fixed_duration(NumericVector x, NumericVector y, double t_end, int slabs) {
    const Grid2 g = make_grid(x, y);
    slabs = slabs_of(t_end, slabs);
    const double h = t_end / static_cast<double>(slabs);
    const int n = g.nx * g.ny;
    const double actions[2] = {-1.0, 1.0};
    g_lp_calls = 0;
    g_ky_calls = 0;

    auto phi = [](double xx, double yy) { return xx * xx + yy; };
    std::vector<double> value(static_cast<size_t>(n)), lower(static_cast<size_t>(n)), upper(static_cast<size_t>(n));
    for (int j = 0; j < g.ny; ++j)
        for (int i = 0; i < g.nx; ++i) {
            const double p = phi(g.x[static_cast<size_t>(i)], g.y[static_cast<size_t>(j)]);
            const int id = g.index(i, j);
            value[static_cast<size_t>(id)] = p;
            lower[static_cast<size_t>(id)] = p;
            upper[static_cast<size_t>(id)] = p;
        }

    NumericMatrix y_mix(n, 2), z_mix(n, 2);
    double witness_ky = NA_REAL;
    int witness = 0;
    double witness_dist = std::numeric_limits<double>::infinity();

    std::vector<double> next_v(static_cast<size_t>(n)), next_l(static_cast<size_t>(n)), next_u(static_cast<size_t>(n));
    std::vector<double> layer_prev = value;
    for (int step = 0; step < slabs; ++step) {
        layer_prev = value;
        for (int j = 0; j < g.ny; ++j) {
            for (int i = 0; i < g.nx; ++i) {
                const double xx = g.x[static_cast<size_t>(i)];
                const double yy = g.y[static_cast<size_t>(j)];
                std::vector<std::vector<double>> Mv(2, std::vector<double>(2)), Ml = Mv, Mu = Mv;
                for (int a = 0; a < 2; ++a) {
                    for (int b = 0; b < 2; ++b) {
                        const double rate = actions[a] + actions[b];
                        const double x2 = xx + h * rate;
                        const double y2 = yy + h * 1.0;
                        Mv[static_cast<size_t>(a)][static_cast<size_t>(b)] = lerp2(g, value, x2, y2, false);
                        Ml[static_cast<size_t>(a)][static_cast<size_t>(b)] = lerp2(g, lower, x2, y2, false);
                        Mu[static_cast<size_t>(a)][static_cast<size_t>(b)] = lerp2(g, upper, x2, y2, false);
                    }
                }
                const Saddle sv = solve_matrix(Mv);
                const Saddle sl = solve_matrix(Ml);
                const Saddle su = solve_matrix(Mu);
                const int id = g.index(i, j);
                next_v[static_cast<size_t>(id)] = sv.value;
                next_l[static_cast<size_t>(id)] = sl.lower;
                next_u[static_cast<size_t>(id)] = su.upper;
                if (step == slabs - 1) {
                    y_mix(id, 0) = sv.row[0];
                    y_mix(id, 1) = sv.row[1];
                    z_mix(id, 0) = sv.col[0];
                    z_mix(id, 1) = sv.col[1];
                    const double d = std::fabs(xx) + std::fabs(yy);
                    if (d < witness_dist) {
                        witness_dist = d;
                        witness = id;
                        witness_ky = ky_fan_of(Mv);
                    }
                }
            }
        }
        value.swap(next_v);
        lower.swap(next_l);
        upper.swap(next_u);
    }

    // Discrete Isaacs residual on the smooth set |x| >= 0.5, using the two
    // last time layers and a central gradient of the value at t = 0.
    double residual = 0.0;
    int residual_n = 0;
    const double x_max_abs = std::max(std::fabs(g.x.front()), std::fabs(g.x.back()));
    const double x_cut = (x_max_abs > 0.6) ? 0.5 : std::min(2.0 * h + g.hx, 0.25 * x_max_abs);
    for (int j = 1; j < g.ny - 1; ++j) {
        for (int i = 1; i < g.nx - 1; ++i) {
            const double xx = g.x[static_cast<size_t>(i)];
            if (std::fabs(xx) < x_cut) continue;
            const int id = g.index(i, j);
            const double gx = (value[static_cast<size_t>(g.index(i + 1, j))] - value[static_cast<size_t>(g.index(i - 1, j))]) / (2.0 * g.hx);
            const double gy = (value[static_cast<size_t>(g.index(i, j + 1))] - value[static_cast<size_t>(g.index(i, j - 1))]) / (2.0 * g.hy);
            double best = -std::numeric_limits<double>::infinity();
            for (int a = 0; a < 2; ++a) {
                double worst = std::numeric_limits<double>::infinity();
                for (int b = 0; b < 2; ++b) {
                    const double rate = actions[a] + actions[b];
                    worst = std::min(worst, gx * rate + gy * 1.0);
                }
                best = std::max(best, worst);
            }
            const double vt = -(value[static_cast<size_t>(id)] - layer_prev[static_cast<size_t>(id)]) / h;
            residual = std::max(residual, std::fabs(vt + best));
            ++residual_n;
        }
    }

    NumericVector vx(n), vy(n), vv(n), vl(n), vu(n);
    for (int j = 0; j < g.ny; ++j)
        for (int i = 0; i < g.nx; ++i) {
            const int id = g.index(i, j);
            vx[id] = g.x[static_cast<size_t>(i)];
            vy[id] = g.y[static_cast<size_t>(j)];
            vv[id] = value[static_cast<size_t>(id)];
            vl[id] = lower[static_cast<size_t>(id)];
            vu[id] = upper[static_cast<size_t>(id)];
        }
    return List::create(
        Named("x") = vx,
        Named("y") = vy,
        Named("value") = vv,
        Named("lower") = vl,
        Named("upper") = vu,
        Named("y_mix") = y_mix,
        Named("z_mix") = z_mix,
        Named("slab") = h,
        Named("slabs") = slabs,
        Named("forged_lp_calls") = g_lp_calls,
        Named("ky_fan_calls") = g_ky_calls,
        Named("ky_fan_value") = witness_ky,
        Named("witness") = witness + 1,
        Named("hji_residual") = residual,
        Named("hji_nodes") = residual_n
    );
}

// [[Rcpp::export]]
DataFrame c_dg_nilpotent_trajectory(double x1, double x2, double t_end, double dt) {
    if (!(t_end > 0.0) || !(dt > 0.0)) stop("t_end and dt must be positive");
    const int n = std::max(1, static_cast<int>(std::llround(t_end / dt)));
    const double h = t_end / static_cast<double>(n);
    NumericVector time(n + 1), a(n + 1), b(n + 1);
    double s1 = x1, s2 = x2;
    time[0] = 0.0;
    a[0] = s1;
    b[0] = s2;
    for (int k = 1; k <= n; ++k) {
        rk4_nilpotent(s1, s2, h);
        time[k] = h * k;
        a[k] = s1;
        b[k] = s2;
    }
    return DataFrame::create(Named("time") = time, Named("x1") = a, Named("x2") = b);
}

// Double integrator x1' = x2, x2' = u - v, u,v in {0,1}, terminal payoff x1.
// The saddle is u = v = 1, and the value is x1 + T x2. Under that saddle the
// acceleration vanishes, so the optimal trajectory is the nilpotent flow.
// [[Rcpp::export]]
List c_dg_integrator_game(NumericVector x1, NumericVector x2, double t_end, int slabs,
                          double x1_0, double x2_0) {
    const Grid2 g = make_grid(x1, x2);
    slabs = slabs_of(t_end, slabs);
    const double h = t_end / static_cast<double>(slabs);
    const int n = g.nx * g.ny;
    const double actions[2] = {0.0, 1.0};
    g_lp_calls = 0;
    std::vector<double> value(static_cast<size_t>(n)), lower(static_cast<size_t>(n)), upper(static_cast<size_t>(n));
    for (int j = 0; j < g.ny; ++j)
        for (int i = 0; i < g.nx; ++i) {
            const int id = g.index(i, j);
            const double p = g.x[static_cast<size_t>(i)];
            value[static_cast<size_t>(id)] = p;
            lower[static_cast<size_t>(id)] = p;
            upper[static_cast<size_t>(id)] = p;
        }
    NumericMatrix y_mix(n, 2), z_mix(n, 2);
    std::vector<double> next_v(static_cast<size_t>(n)), next_l(static_cast<size_t>(n)), next_u(static_cast<size_t>(n));
    for (int step = 0; step < slabs; ++step) {
        for (int j = 0; j < g.ny; ++j) {
            for (int i = 0; i < g.nx; ++i) {
                const double s1 = g.x[static_cast<size_t>(i)];
                const double s2 = g.y[static_cast<size_t>(j)];
                std::vector<std::vector<double>> Mv(2, std::vector<double>(2)), Ml = Mv, Mu = Mv;
                for (int a = 0; a < 2; ++a)
                    for (int b = 0; b < 2; ++b) {
                        const double acc = actions[a] - actions[b];
                        const double n2 = s2 + h * acc;
                        const double n1 = s1 + h * s2 + 0.5 * h * h * acc;
                        Mv[static_cast<size_t>(a)][static_cast<size_t>(b)] = lerp2(g, value, n1, n2, false);
                        Ml[static_cast<size_t>(a)][static_cast<size_t>(b)] = lerp2(g, lower, n1, n2, false);
                        Mu[static_cast<size_t>(a)][static_cast<size_t>(b)] = lerp2(g, upper, n1, n2, false);
                    }
                const Saddle sv = solve_matrix(Mv);
                const Saddle sl = solve_matrix(Ml);
                const Saddle su = solve_matrix(Mu);
                const int id = g.index(i, j);
                next_v[static_cast<size_t>(id)] = sv.value;
                next_l[static_cast<size_t>(id)] = sl.lower;
                next_u[static_cast<size_t>(id)] = su.upper;
                if (step == slabs - 1) {
                    y_mix(id, 0) = sv.row[0];
                    y_mix(id, 1) = sv.row[1];
                    z_mix(id, 0) = sv.col[0];
                    z_mix(id, 1) = sv.col[1];
                }
            }
        }
        value.swap(next_v);
        lower.swap(next_l);
        upper.swap(next_u);
    }
    // Saddle acceleration is the mixture expectation of u - v.
    // Locate the node nearest the requested initial state and read its mix.
    int best = 0;
    double bd = std::numeric_limits<double>::infinity();
    for (int j = 0; j < g.ny; ++j)
        for (int i = 0; i < g.nx; ++i) {
            const double d = std::fabs(g.x[static_cast<size_t>(i)] - x1_0) + std::fabs(g.y[static_cast<size_t>(j)] - x2_0);
            if (d < bd) {
                bd = d;
                best = g.index(i, j);
            }
        }
    const double u = y_mix(best, 0) * actions[0] + y_mix(best, 1) * actions[1];
    const double v = z_mix(best, 0) * actions[0] + z_mix(best, 1) * actions[1];
    const double acc = u - v;
    double s1 = x1_0, s2 = x2_0;
    const int nsub = std::max(slabs * 4, 20);
    const double hs = t_end / static_cast<double>(nsub);
    for (int k = 0; k < nsub; ++k) {
        // Exact affine step of the double integrator under frozen acceleration,
        // cross-checked by the caller against paper5 when acc = 0.
        const double n2 = s2 + hs * acc;
        const double n1 = s1 + hs * s2 + 0.5 * hs * hs * acc;
        s1 = n1;
        s2 = n2;
    }
    NumericVector vx(n), vy(n), vv(n), vl(n), vu(n);
    for (int j = 0; j < g.ny; ++j)
        for (int i = 0; i < g.nx; ++i) {
            const int id = g.index(i, j);
            vx[id] = g.x[static_cast<size_t>(i)];
            vy[id] = g.y[static_cast<size_t>(j)];
            vv[id] = value[static_cast<size_t>(id)];
            vl[id] = lower[static_cast<size_t>(id)];
            vu[id] = upper[static_cast<size_t>(id)];
        }
    return List::create(
        Named("x") = vx, Named("y") = vy, Named("value") = vv, Named("lower") = vl, Named("upper") = vu,
        Named("y_mix") = y_mix, Named("z_mix") = z_mix, Named("slab") = h, Named("forged_lp_calls") = g_lp_calls,
        Named("traj_x1") = s1, Named("traj_x2") = s2, Named("accel") = acc, Named("node") = best + 1
    );
}

// [[Rcpp::export]]
List c_dg_pursuit(NumericVector x, NumericVector y, double vp, double ve, double radius,
                  int n_heading, double delta, int max_iter, double tol) {
    if (!(vp > ve) || ve < 0.0) stop("need vp > ve >= 0");
    if (!(radius > 0.0) || !(delta > 0.0) || max_iter < 1) stop("radius, delta, and max_iter must be positive");
    const Grid2 g = make_grid(x, y);
    const auto dir = headings(n_heading);
    const int n = g.nx * g.ny;
    const double max_x = std::max(std::fabs(g.x.front()), std::fabs(g.x.back()));
    const double max_y = std::max(std::fabs(g.y.front()), std::fabs(g.y.back()));
    const double cap = 4.0 * std::hypot(max_x, max_y) / (vp - ve);
    g_lp_calls = 0;
    std::vector<double> value(static_cast<size_t>(n), cap);
    for (int j = 0; j < g.ny; ++j)
        for (int i = 0; i < g.nx; ++i) {
            const double xx = g.x[static_cast<size_t>(i)];
            const double yy = g.y[static_cast<size_t>(j)];
            if (xx * xx + yy * yy <= radius * radius) value[static_cast<size_t>(g.index(i, j))] = 0.0;
        }
    int used = 0;
    double last = cap;
    std::vector<double> row(static_cast<size_t>(n_heading)), col(static_cast<size_t>(n_heading));
    NumericMatrix y_mix(n, n_heading), z_mix(n, n_heading);
    for (int iter = 0; iter < max_iter; ++iter) {
        used = iter + 1;
        std::vector<double> next = value;
        last = 0.0;
        for (int j = 0; j < g.ny; ++j) {
            for (int i = 0; i < g.nx; ++i) {
                const double xx = g.x[static_cast<size_t>(i)];
                const double yy = g.y[static_cast<size_t>(j)];
                const int id = g.index(i, j);
                if (xx * xx + yy * yy <= radius * radius) {
                    next[static_cast<size_t>(id)] = 0.0;
                    continue;
                }
                std::vector<std::vector<double>> M(static_cast<size_t>(n_heading), std::vector<double>(static_cast<size_t>(n_heading)));
                for (int a = 0; a < n_heading; ++a) {
                    for (int b = 0; b < n_heading; ++b) {
                        const double vx = ve * dir[static_cast<size_t>(a)].c - vp * dir[static_cast<size_t>(b)].c;
                        const double vy = ve * dir[static_cast<size_t>(a)].s - vp * dir[static_cast<size_t>(b)].s;
                        double th = 0.0;
                        if (disk_hit(xx, yy, vx, vy, radius, delta, th)) M[static_cast<size_t>(a)][static_cast<size_t>(b)] = th;
                        else {
                            const double cont = lerp2(g, value, xx + delta * vx, yy + delta * vy, true);
                            // `cap` means the target has not been reached. Adding a
                            // slab to it invents a larger time and flattens the grid.
                            M[static_cast<size_t>(a)][static_cast<size_t>(b)] = cont >= cap - 1e-8 ? cap : delta + cont;
                        }
                    }
                }
                const Saddle s = solve_matrix(M);
                next[static_cast<size_t>(id)] = s.value;
                last = std::max(last, std::fabs(s.value - value[static_cast<size_t>(id)]));
                for (int a = 0; a < n_heading; ++a) y_mix(id, a) = s.row[static_cast<size_t>(a)];
                for (int b = 0; b < n_heading; ++b) z_mix(id, b) = s.col[static_cast<size_t>(b)];
            }
        }
        value.swap(next);
        if (last < tol) break;
    }
    // Isaacs residual |max_a min_b (grad T · f(a, b)) + 1| on the smooth set,
    // outside the capture disk and away from the clamped grid boundary.
    double residual = 0.0;
    int residual_n = 0;
    const double mx_span = 0.125 * (g.x.back() - g.x.front());
    const double my_span = 0.125 * (g.y.back() - g.y.front());
    const double r_outer = 0.75 * std::min(max_x, max_y);
    for (int j = 1; j < g.ny - 1; ++j) {
        for (int i = 1; i < g.nx - 1; ++i) {
            const double xx = g.x[static_cast<size_t>(i)];
            const double yy = g.y[static_cast<size_t>(j)];
            if (xx < g.x.front() + mx_span || xx > g.x.back() - mx_span) continue;
            if (yy < g.y.front() + my_span || yy > g.y.back() - my_span) continue;
            const double R = std::sqrt(xx * xx + yy * yy);
            if (R < radius + 2.0 * std::max(g.hx, g.hy)) continue;
            const int id = g.index(i, j);
            if (value[static_cast<size_t>(id)] > cap * 0.5) continue;
            if (R > r_outer) continue;
            const double gx = (value[static_cast<size_t>(g.index(i + 1, j))] - value[static_cast<size_t>(g.index(i - 1, j))]) / (2.0 * g.hx);
            const double gy = (value[static_cast<size_t>(g.index(i, j + 1))] - value[static_cast<size_t>(g.index(i, j - 1))]) / (2.0 * g.hy);
            double best = -std::numeric_limits<double>::infinity();
            for (int a = 0; a < n_heading; ++a) {
                double worst = std::numeric_limits<double>::infinity();
                for (int b = 0; b < n_heading; ++b) {
                    const double vx = ve * dir[static_cast<size_t>(a)].c - vp * dir[static_cast<size_t>(b)].c;
                    const double vy = ve * dir[static_cast<size_t>(a)].s - vp * dir[static_cast<size_t>(b)].s;
                    worst = std::min(worst, gx * vx + gy * vy);
                }
                best = std::max(best, worst);
            }
            residual = std::max(residual, std::fabs(best + 1.0));
            ++residual_n;
        }
    }
    NumericVector vx(n), vy(n), vv(n);
    for (int j = 0; j < g.ny; ++j)
        for (int i = 0; i < g.nx; ++i) {
            const int id = g.index(i, j);
            vx[id] = g.x[static_cast<size_t>(i)];
            vy[id] = g.y[static_cast<size_t>(j)];
            vv[id] = value[static_cast<size_t>(id)];
        }
    return List::create(
        Named("x") = vx, Named("y") = vy, Named("value") = vv,
        Named("y_mix") = y_mix, Named("z_mix") = z_mix,
        Named("iterations") = used, Named("residual") = last, Named("residual_iteration") = last,
        Named("converged") = last < tol,
        Named("forged_lp_calls") = g_lp_calls, Named("hji_residual") = residual, Named("hji_nodes") = residual_n,
        Named("capture_radius") = radius
    );
}

// [[Rcpp::export]]
List c_dg_aiming(NumericVector x, NumericVector y, double vp, double ve, double t_end,
                 int n_heading, int slabs) {
    if (!(vp > ve) || ve < 0.0) stop("need vp > ve >= 0");
    const Grid2 g = make_grid(x, y);
    slabs = slabs_of(t_end, slabs);
    const int min_cfl_steps = static_cast<int>(std::ceil(vp * t_end / (2.0 * std::min(g.hx, g.hy)) - 1e-9));
    const int n_steps = std::max(slabs, min_cfl_steps);
    const double h = t_end / static_cast<double>(n_steps);
    const auto dir = headings(n_heading);
    const int n = g.nx * g.ny;
    g_lp_calls = 0;
    std::vector<double> value(static_cast<size_t>(n));
    std::vector<double> r_grid(static_cast<size_t>(n));
    for (int j = 0; j < g.ny; ++j)
        for (int i = 0; i < g.nx; ++i) {
            const double r_ij = std::hypot(g.x[static_cast<size_t>(i)], g.y[static_cast<size_t>(j)]);
            value[static_cast<size_t>(g.index(i, j))] = r_ij;
            r_grid[static_cast<size_t>(g.index(i, j))] = r_ij;
        }
    std::vector<double> next(static_cast<size_t>(n));
    const double catch_r = (vp - ve) * h + 1e-9;
    auto eval_aim = [&](double x2, double y2, double captured_r) {
        const double r2 = std::hypot(x2, y2);
        if (r2 <= captured_r + 1e-9) return 0.0;
        const double xc = std::max(g.x.front(), std::min(g.x.back(), x2));
        const double yc = std::max(g.y.front(), std::min(g.y.back(), y2));
        const double vc = lerp2(g, value, xc, yc, true);
        const double rc_lerp = lerp2(g, r_grid, xc, yc, true);
        const double rc_exact = std::hypot(xc, yc);
        // Subtract the Cartesian bilinear Jensen excess (rc_lerp - rc_exact) and
        // continue radially outside the grid box.
        return std::max(0.0, vc - (rc_lerp - rc_exact) + (r2 - rc_exact));
    };
    for (int step = 0; step < n_steps; ++step) {
        const double prev_cap_r = static_cast<double>(step) * (vp - ve) * h;
        for (int j = 0; j < g.ny; ++j) {
            for (int i = 0; i < g.nx; ++i) {
                const double xx = g.x[static_cast<size_t>(i)];
                const double yy = g.y[static_cast<size_t>(j)];
                const double r0 = std::hypot(xx, yy);
                std::vector<std::vector<double>> M(static_cast<size_t>(n_heading), std::vector<double>(static_cast<size_t>(n_heading), 0.0));
                if (r0 > catch_r) {
                    const double cone_r = vp * h * std::sin(M_PI / static_cast<double>(n_heading)) + 1e-9;
                    for (int a = 0; a < n_heading; ++a)
                        for (int b = 0; b < n_heading; ++b) {
                            const double vx = ve * dir[static_cast<size_t>(a)].c - vp * dir[static_cast<size_t>(b)].c;
                            const double vy = ve * dir[static_cast<size_t>(a)].s - vp * dir[static_cast<size_t>(b)].s;
                            double th = 0.0;
                            if (r0 <= vp * h && disk_hit(xx, yy, vx, vy, cone_r, h, th) &&
                                (dir[static_cast<size_t>(a)].c * xx + dir[static_cast<size_t>(a)].s * yy <= 0.0)) {
                                M[static_cast<size_t>(a)][static_cast<size_t>(b)] = 0.0;
                            } else {
                                M[static_cast<size_t>(a)][static_cast<size_t>(b)] = eval_aim(xx + h * vx, yy + h * vy, prev_cap_r);
                            }
                        }
                }
                next[static_cast<size_t>(g.index(i, j))] = solve_matrix(M).value;
            }
        }
        value.swap(next);
    }
    NumericVector vx(n), vy(n), vv(n);
    for (int j = 0; j < g.ny; ++j)
        for (int i = 0; i < g.nx; ++i) {
            const int id = g.index(i, j);
            vx[id] = g.x[static_cast<size_t>(i)];
            vy[id] = g.y[static_cast<size_t>(j)];
            vv[id] = value[static_cast<size_t>(id)];
        }
    return List::create(Named("x") = vx, Named("y") = vy, Named("value") = vv,
                        Named("forged_lp_calls") = g_lp_calls, Named("slab") = h);
}

// Game of kind on the line. Harbor is e <= 0. Capture is |e - p| small
// before the evader reaches the harbor. Pursuer (row) maximizes the capture
// label; evader (column) minimizes it. Speeds vp > ve > 0, motions ±speed.
// The barrier is p = e * vp / ve on the side p > e: capture on the pursuer's
// side of that line, escape on the evader's side.
// [[Rcpp::export]]
List c_dg_battle(NumericVector evader, NumericVector pursuer, double vp, double ve,
                 double delta, int slabs) {
    if (!(vp > ve) || !(ve > 0.0)) stop("need vp > ve > 0");
    const Grid2 g = make_grid(evader, pursuer);
    slabs = slabs_of(delta * slabs, slabs);
    const double h = delta;
    const int n = g.nx * g.ny;
    const double radius = 1e-8;
    g_lp_calls = 0;
    auto terminal = [&](double e, double p) {
        if (std::fabs(e - p) <= radius) return 1.0;
        if (e <= 0.0) return 0.0;
        return -1.0;
    };
    // Build a Courant-matched internal grid starting at 0.0 so the harbor e = 0
    // is represented without boundary clamping and both speeds step without
    // sub-cell numerical diffusion.
    const double he = std::min(g.hx, ve * h);
    const double hp = std::min(g.hy, vp * h);
    const double e_min = std::min(0.0, g.x.front());
    const double p_min = std::min(0.0, g.y.front());
    const int ne = std::max(2, static_cast<int>(std::ceil((g.x.back() - e_min) / he - 1e-9)) + 1);
    const int np = std::max(2, static_cast<int>(std::ceil((g.y.back() - p_min) / hp - 1e-9)) + 1);
    NumericVector es(ne), ps(np);
    for (int i = 0; i < ne; ++i) es[i] = e_min + i * he;
    for (int j = 0; j < np; ++j) ps[j] = p_min + j * hp;
    const Grid2 gs = make_grid(es, ps);
    const int ns = gs.nx * gs.ny;

    // Uncaptured states default to 0.0 (Survival/Escape); ensure enough slabs so every
    // state on the grid can reach the harbor e <= 0 or be intercepted along the way.
    std::vector<double> val_s(static_cast<size_t>(ns), 0.0);
    for (int j = 0; j < gs.ny; ++j)
        for (int i = 0; i < gs.nx; ++i) {
            const double lab = terminal(gs.x[static_cast<size_t>(i)], gs.y[static_cast<size_t>(j)]);
            if (lab >= 0.0) val_s[static_cast<size_t>(gs.index(i, j))] = lab;
        }
    const double ue_set[2] = {-ve, ve};
    const double up_set[2] = {-vp, vp};
    const int min_slabs = static_cast<int>(std::ceil(std::max(0.0, gs.x.back()) / (ve * h))) + 2;
    const int n_steps = std::max(slabs, min_slabs);
    std::vector<double> next_s(static_cast<size_t>(ns));
    for (int step = 0; step < n_steps; ++step) {
        for (int j = 0; j < gs.ny; ++j) {
            for (int i = 0; i < gs.nx; ++i) {
                const double e = gs.x[static_cast<size_t>(i)];
                const double p = gs.y[static_cast<size_t>(j)];
                const double already = terminal(e, p);
                if (already >= 0.0) {
                    next_s[static_cast<size_t>(gs.index(i, j))] = already;
                    continue;
                }
                // Rows: pursuer (maximizer). Columns: evader (minimizer).
                std::vector<std::vector<double>> M(2, std::vector<double>(2));
                for (int a = 0; a < 2; ++a) {
                    for (int b = 0; b < 2; ++b) {
                        const double up = up_set[a];
                        const double ue = ue_set[b];
                        double t_esc = 1e300, t_cap = 1e300;
                        if (ue < -1e-12) t_esc = -e / ue;
                        if (std::fabs(ue - up) > 1e-12) {
                            const double t = (p - e) / (ue - up);
                            if (t > 1e-12) {
                                const double ee = e + t * ue;
                                if (ee >= -1e-9) t_cap = t;
                            }
                        }
                        double t_event = 1e300;
                        double label = -1.0;
                        if (t_esc <= h * (1.0 + 1e-9)) {
                            t_event = t_esc;
                            label = 0.0;
                        }
                        if (t_cap <= h * (1.0 + 1e-9) && t_cap <= t_event) label = 1.0;
                        if (label >= 0.0) M[static_cast<size_t>(a)][static_cast<size_t>(b)] = label;
                        else M[static_cast<size_t>(a)][static_cast<size_t>(b)] = lerp2(gs, val_s, e + h * ue, p + h * up, true);
                    }
                }
                next_s[static_cast<size_t>(gs.index(i, j))] = solve_matrix(M).value;
            }
        }
        val_s.swap(next_s);
    }
    std::vector<double> value(static_cast<size_t>(n));
    for (int j = 0; j < g.ny; ++j)
        for (int i = 0; i < g.nx; ++i)
            value[static_cast<size_t>(g.index(i, j))] = lerp2(gs, val_s, g.x[static_cast<size_t>(i)], g.y[static_cast<size_t>(j)], true);
    // Barrier nodes: a capture node (value > 0.8) adjacent to an escape node
    // (value < 0.2). Record the midpoint and which side is which.
    std::vector<double> bx, by, bside;
    for (int j = 0; j < g.ny; ++j) {
        for (int i = 0; i < g.nx; ++i) {
            const double v = value[static_cast<size_t>(g.index(i, j))];
            const int ni[2] = {i + 1, i};
            const int nj[2] = {j, j + 1};
            for (int k = 0; k < 2; ++k) {
                if (ni[k] >= g.nx || nj[k] >= g.ny) continue;
                const double w = value[static_cast<size_t>(g.index(ni[k], nj[k]))];
                if (!((v > 0.8 && w < 0.2) || (v < 0.2 && w > 0.8))) continue;
                bx.push_back(0.5 * (g.x[static_cast<size_t>(i)] + g.x[static_cast<size_t>(ni[k])]));
                by.push_back(0.5 * (g.y[static_cast<size_t>(j)] + g.y[static_cast<size_t>(nj[k])]));
                bside.push_back(v > w ? 1.0 : -1.0);
            }
        }
    }
    NumericVector vx(n), vy(n), vv(n);
    for (int j = 0; j < g.ny; ++j)
        for (int i = 0; i < g.nx; ++i) {
            const int id = g.index(i, j);
            vx[id] = g.x[static_cast<size_t>(i)];
            vy[id] = g.y[static_cast<size_t>(j)];
            vv[id] = value[static_cast<size_t>(id)];
        }
    return List::create(
        Named("x") = vx, Named("y") = vy, Named("value") = vv,
        Named("barrier_e") = NumericVector(bx.begin(), bx.end()),
        Named("barrier_p") = NumericVector(by.begin(), by.end()),
        Named("forged_lp_calls") = g_lp_calls
    );
}

// Survival on the line of sight. Separation x > 0, target x <= 0,
// x' = ve * a - vp * b with a,b in {0,1}. Running cost is the separation.
// The saddle is full speed both ways and the cost is x^2 / (2 (vp - ve)).
// [[Rcpp::export]]
List c_dg_survival(NumericVector x, double vp, double ve, int slabs) {
    if (!(vp > ve) || ve < 0.0) stop("need vp > ve >= 0");
    if (x.size() < 2) stop("x needs at least two nodes");
    std::vector<double> grid(x.size());
    for (int i = 0; i < x.size(); ++i) {
        if (!R_finite(x[i])) stop("x has a non-finite node");
        grid[static_cast<size_t>(i)] = x[i];
        if (i > 0 && !(grid[static_cast<size_t>(i)] > grid[static_cast<size_t>(i - 1)])) stop("x must be strictly increasing");
    }
    const double hx = grid[1] - grid[0];
    for (size_t i = 2; i < grid.size(); ++i) {
        if (std::fabs((grid[i] - grid[i - 1]) - hx) > 1e-8 * std::max(1.0, std::fabs(hx)))
            stop("x must be uniformly spaced");
    }
    const int n = static_cast<int>(grid.size());
    const double s_max = std::max(0.0, grid.back());
    const double c = vp - ve;
    if (slabs < 1) stop("slabs must be positive");
    const int n_int = std::max(slabs, 2);
    const double h = (s_max > 0.0) ? (s_max / (c * static_cast<double>(n_int))) : (hx / c);
    const double ds = c * h;
    g_lp_calls = 0;

    // Courant-matched internal grid gs = {0, c*h, 2*c*h, ..., n_int*c*h} so the
    // saddle characteristic s - c*h lands exactly on the preceding node without
    // sub-cell upwind numerical diffusion.
    const int ns = n_int + 1;
    std::vector<double> gs(static_cast<size_t>(ns));
    for (int k = 0; k < ns; ++k) gs[static_cast<size_t>(k)] = static_cast<double>(k) * ds;

    auto lerp1_gs = [&](const std::vector<double>& val, double s) {
        if (s <= 0.0) return 0.0;
        const double t = s / ds;
        int i = static_cast<int>(std::floor(t));
        if (i < 0) i = 0;
        if (i > ns - 2) i = ns - 2;
        const double w = t - static_cast<double>(i);
        return (1.0 - w) * val[static_cast<size_t>(i)] + w * val[static_cast<size_t>(i + 1)];
    };
    const double cap = (s_max > 0.0 ? (s_max * s_max) / c : hx * hx / c) + 1.0;
    std::vector<double> val_s(static_cast<size_t>(ns), cap);
    val_s[0] = 0.0;
    const double a_set[2] = {0.0, 1.0};
    const double b_set[2] = {0.0, 1.0};
    for (int step = 0; step < n_int; ++step) {
        std::vector<double> next_s = val_s;
        next_s[0] = 0.0;
        for (int i = 1; i < ns; ++i) {
            const double s = gs[static_cast<size_t>(i)];
            std::vector<std::vector<double>> M(2, std::vector<double>(2));
            for (int a = 0; a < 2; ++a)
                for (int b = 0; b < 2; ++b) {
                    const double vel = ve * a_set[a] - vp * b_set[b];
                    double tau = h;
                    bool hit = false;
                    if (vel < -1e-12) {
                        const double t_hit = -s / vel;
                        if (t_hit <= h * (1.0 + 1e-12)) {
                            tau = std::min(t_hit, h);
                            hit = true;
                        }
                    }
                    const double integral = s * tau + 0.5 * vel * tau * tau;
                    if (hit) M[static_cast<size_t>(a)][static_cast<size_t>(b)] = integral;
                    else M[static_cast<size_t>(a)][static_cast<size_t>(b)] = integral + lerp1_gs(val_s, s + vel * h);
                }
            next_s[static_cast<size_t>(i)] = solve_matrix(M).value;
        }
        val_s.swap(next_s);
    }
    // Evaluate on user grid via 3-point quadratic Lagrange interpolation on gs.
    auto eval_quad = [&](double s) {
        if (s <= 0.0) return 0.0;
        int k = static_cast<int>(std::floor(s / ds));
        if (k < 0) k = 0;
        if (k > ns - 3) k = ns - 3;
        const double u = (s - gs[static_cast<size_t>(k)]) / ds;
        const double v0 = val_s[static_cast<size_t>(k)];
        const double v1 = val_s[static_cast<size_t>(k + 1)];
        const double v2 = val_s[static_cast<size_t>(k + 2)];
        return 0.5 * (u - 1.0) * (u - 2.0) * v0 - u * (u - 2.0) * v1 + 0.5 * u * (u - 1.0) * v2;
    };
    NumericVector vx(n), vv(n);
    for (int i = 0; i < n; ++i) {
        vx[i] = grid[static_cast<size_t>(i)];
        vv[i] = eval_quad(grid[static_cast<size_t>(i)]);
    }
    return List::create(Named("x") = vx, Named("value") = vv, Named("forged_lp_calls") = g_lp_calls, Named("slab") = h);
}

// Time to the point (1, 0) at unit speed for a single mover (the minimizer).
// The maximizer has one null action, so the inner matrix is still a Forged LP.
// With wall = FALSE the straight segment has length 1.
// With wall = TRUE the closed half-segment x = 1/2, y < 1/2 is forbidden, and
// the shortest admissible path is (0,0) -> (1/2,1/2) -> (1,0), of length sqrt(2).
// [[Rcpp::export]]
List c_dg_restricted(int n_side, bool wall) {
    if (n_side < 3) stop("n_side must be at least 3");
    const int n_heading = 8;
    const auto dir = headings(n_heading);
    // Mesh contains (0,0), (0.5,0.5) and (1,0). Ensure an odd internal mesh count
    // so the wall diffraction corner (0.5, 0.5) is always a grid node even if the
    // caller passes an even n_side.
    const int n_mesh = (n_side % 2 == 0) ? (n_side + 1) : n_side;
    NumericVector xs(n_mesh), ys(n_mesh);
    for (int i = 0; i < n_mesh; ++i) {
        xs[i] = static_cast<double>(i) / static_cast<double>(n_mesh - 1);
        ys[i] = xs[i];
    }
    const Grid2 g = make_grid(xs, ys);
    const int n = g.nx * g.ny;
    const double leg = std::sqrt(0.5);
    const int slabs = 4;
    const double h = leg;
    g_lp_calls = 0;
    const double cap = 6.0;
    std::vector<double> value(static_cast<size_t>(n), cap);
    auto in_target = [](double x, double y) { return std::hypot(x - 1.0, y) <= 1e-8; };
    for (int j = 0; j < g.ny; ++j)
        for (int i = 0; i < g.nx; ++i)
            if (in_target(g.x[static_cast<size_t>(i)], g.y[static_cast<size_t>(j)]))
                value[static_cast<size_t>(g.index(i, j))] = 0.0;
    auto blocked = [&](double x, double y, double x2, double y2) {
        if (!wall) return false;
        if ((x - 0.5) * (x2 - 0.5) > 1e-12) return false;
        if (std::fabs(x2 - x) < 1e-12) return std::fabs(x - 0.5) <= 1e-8 && std::min(y, y2) < 0.5 - 1e-8;
        const double t = (0.5 - x) / (x2 - x);
        if (t < -1e-9 || t > 1.0 + 1e-9) return false;
        const double yc = y + t * (y2 - y);
        return yc < 0.5 - 1e-8;
    };
    for (int step = 0; step < slabs; ++step) {
        std::vector<double> next = value;
        for (int j = 0; j < g.ny; ++j) {
            for (int i = 0; i < g.nx; ++i) {
                const double xx = g.x[static_cast<size_t>(i)];
                const double yy = g.y[static_cast<size_t>(j)];
                if (in_target(xx, yy)) {
                    next[static_cast<size_t>(g.index(i, j))] = 0.0;
                    continue;
                }
                // One row (null maximizer), n_heading columns (minimizer of time).
                std::vector<std::vector<double>> M(1, std::vector<double>(static_cast<size_t>(n_heading), cap));
                for (int b = 0; b < n_heading; ++b) {
                    const double vx = dir[static_cast<size_t>(b)].c;
                    const double vy = dir[static_cast<size_t>(b)].s;
                    // Hit the target point along this ray, within the slab.
                    const double denom = vx * vx + vy * vy;
                    const double t_line = ((1.0 - xx) * vx + (0.0 - yy) * vy) / denom;
                    const double miss = std::hypot(xx + t_line * vx - 1.0, yy + t_line * vy);
                    bool hits = t_line > 1e-12 && t_line <= h * (1.0 + 1e-8) && miss <= 1e-7;
                    const double x2 = hits ? 1.0 : xx + h * vx;
                    const double y2 = hits ? 0.0 : yy + h * vy;
                    if (blocked(xx, yy, x2, y2)) continue;
                    if (x2 < -1e-8 || y2 < -1e-8 || x2 > 1.0 + 1e-8 || y2 > 1.0 + 1e-8) continue;
                    if (hits) M[0][static_cast<size_t>(b)] = t_line;
                    else M[0][static_cast<size_t>(b)] = h + lerp2(g, value, x2, y2, true);
                }
                next[static_cast<size_t>(g.index(i, j))] = solve_matrix(M).value;
            }
        }
        value.swap(next);
    }
    int id0 = -1;
    for (int j = 0; j < g.ny; ++j)
        for (int i = 0; i < g.nx; ++i)
            if (std::fabs(g.x[static_cast<size_t>(i)]) < 1e-10 && std::fabs(g.y[static_cast<size_t>(j)]) < 1e-10)
                id0 = g.index(i, j);
    if (id0 < 0) stop("origin is not on the restricted-phase grid");
    return List::create(
        Named("time") = value[static_cast<size_t>(id0)],
        Named("wall") = wall,
        Named("forged_lp_calls") = g_lp_calls,
        Named("slab") = h
    );
}

// Terminal payoff |y|, y' = u + v, u,v in {-1,+1}. The value stays |y|.
// It fails to be differentiable at 0: the left derivative is -1 and the right
// derivative is +1, and the maximizer's two headings are both optimal there
// (a dispersal point). Off zero the heading is unique and points outward.
// [[Rcpp::export]]
List c_dg_dispersal(NumericVector y, double t_end, int slabs) {
    if (y.size() < 3) stop("y needs at least three nodes");
    std::vector<double> grid(y.size());
    for (int i = 0; i < y.size(); ++i) {
        if (!R_finite(y[i])) stop("y has a non-finite node");
        grid[static_cast<size_t>(i)] = y[i];
        if (i > 0 && !(grid[static_cast<size_t>(i)] > grid[static_cast<size_t>(i - 1)])) stop("y must be strictly increasing");
    }
    const double hy = grid[1] - grid[0];
    for (size_t i = 2; i < grid.size(); ++i) {
        if (std::fabs((grid[i] - grid[i - 1]) - hy) > 1e-8 * std::max(1.0, std::fabs(hy)))
            stop("y must be uniformly spaced");
    }
    const int n = static_cast<int>(grid.size());
    slabs = slabs_of(t_end, slabs);
    const double h = t_end / static_cast<double>(slabs);
    g_lp_calls = 0;
    auto lerp1 = [&](const std::vector<double>& val, double s) {
        double t = (s - grid.front()) / hy;
        int i = static_cast<int>(std::floor(t));
        if (i < 0) i = 0;
        if (i > n - 2) i = n - 2;
        const double w = t - i;
        return (1.0 - w) * val[static_cast<size_t>(i)] + w * val[static_cast<size_t>(i + 1)];
    };
    // The classical value is the lower delta-game (maximizer commits, minimizer
    // answers). Its pure saddle cancels and the value stays |y|. The mixed LP
    // value is larger at the origin because |·| penalizes a coin-flip; that
    // mixture is still what the Forged solver returns on the dispersal node.
    std::vector<double> value(static_cast<size_t>(n)), mixed(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        value[static_cast<size_t>(i)] = std::fabs(grid[static_cast<size_t>(i)]);
        mixed[static_cast<size_t>(i)] = value[static_cast<size_t>(i)];
    }
    const double actions[2] = {-1.0, 1.0};
    NumericMatrix y_mix(n, 2);
    NumericVector pure_gap(n);
    for (int step = 0; step < slabs; ++step) {
        std::vector<double> next(static_cast<size_t>(n)), next_m(static_cast<size_t>(n));
        for (int i = 0; i < n; ++i) {
            std::vector<std::vector<double>> M(2, std::vector<double>(2));
            std::vector<std::vector<double>> Mm = M;
            for (int a = 0; a < 2; ++a)
                for (int b = 0; b < 2; ++b) {
                    const double arr = grid[static_cast<size_t>(i)] + h * (actions[a] + actions[b]);
                    M[static_cast<size_t>(a)][static_cast<size_t>(b)] = lerp1(value, arr);
                    Mm[static_cast<size_t>(a)][static_cast<size_t>(b)] = lerp1(mixed, arr);
                }
            const Saddle s = solve_matrix(M);
            const Saddle sm = solve_matrix(Mm);
            next[static_cast<size_t>(i)] = s.lower;
            next_m[static_cast<size_t>(i)] = sm.value;
            if (step == slabs - 1) {
                y_mix(i, 0) = sm.row[0];
                y_mix(i, 1) = sm.row[1];
                pure_gap[i] = s.upper - s.lower;
            }
        }
        value.swap(next);
        mixed.swap(next_m);
    }
    int i0 = 0;
    double bd = std::numeric_limits<double>::infinity();
    for (int i = 0; i < n; ++i) {
        const double d = std::fabs(grid[static_cast<size_t>(i)]);
        if (d < bd) {
            bd = d;
            i0 = i;
        }
    }
    if (i0 <= 0 || i0 >= n - 1 || std::fabs(grid[static_cast<size_t>(i0)]) > 1e-10) {
        stop("y must contain the origin 0 strictly in its interior");
    }
    const double left = (value[static_cast<size_t>(i0)] - value[static_cast<size_t>(i0 - 1)]) / hy;
    const double right = (value[static_cast<size_t>(i0 + 1)] - value[static_cast<size_t>(i0)]) / hy;
    NumericVector vy(n), vv(n), vm(n);
    for (int i = 0; i < n; ++i) {
        vy[i] = grid[static_cast<size_t>(i)];
        vv[i] = value[static_cast<size_t>(i)];
        vm[i] = mixed[static_cast<size_t>(i)];
    }
    return List::create(
        Named("y") = vy, Named("value") = vv, Named("mixed_value") = vm,
        Named("y_mix") = y_mix, Named("pure_gap") = pure_gap,
        Named("origin") = i0 + 1, Named("left_derivative") = left, Named("right_derivative") = right,
        Named("forged_lp_calls") = g_lp_calls
    );
}
