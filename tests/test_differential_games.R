# Friedman delta-grid: RK4 against the affine flow, fixed-horizon value,
# bilinear mixed-strategy saddles, Isaacs Game-of-Kind barrier, and
# Isaacs RM-1399 Example 5 (two-sided capture with mixed dispersal at x = 0).

library(simplexgame)

fails <- character()
check <- function(ok, desc) {
  if (isTRUE(ok)) {
    cat(sprintf("[PASS] %s\n", desc))
  } else {
    cat(sprintf("[FAIL] %s\n", desc))
    fails <<- c(fails, desc)
  }
}
near <- function(a, b, tol = 1e-8) max(abs(a - b)) <= tol

# --- RK4 slab trajectory against the closed-form affine flow ---
alpha <- -0.4
y <- 0.75
z <- -0.25
beta_y <- 1.2
beta_z <- -0.5
beta_yz <- 0.8
gamma <- 0.15
b <- beta_y * y + beta_z * z + beta_yz * y * z + gamma
x0 <- 0.3
traj <- dg_delta_trajectory(x0, y, z, t_end = 1, delta = 0.1, dt = 1e-3,
                            alpha = alpha, beta_y = beta_y, beta_z = beta_z,
                            beta_yz = beta_yz, gamma = gamma)
exact <- dg_affine_flow(x0, alpha, b, traj$time)
check(near(traj$x, exact, 1e-8), "RK4 delta-trajectory matches the affine/bilinear flow")
check(abs(tail(traj$time, 1) - 1) < 1e-12, "trajectory ends on the horizon")

# Switched controls, one value per slab. Exact flow is composed slab by slab.
ys <- c(1, 0, -1, 0.5)
zs <- c(0, 1, 1, -1)
traj2 <- dg_delta_trajectory(0.2, ys, zs, t_end = 1, delta = 0.25, dt = 0.01,
                             alpha = -0.2, beta_y = 1, beta_z = 0.4, gamma = 0)
x_ref <- 0.2
for (s in seq_along(ys)) {
  b_s <- 1 * ys[s] + 0.4 * zs[s]
  x_ref <- dg_affine_flow(x_ref, -0.2, b_s, 0.25)
}
check(near(tail(traj2$x, 1), x_ref, 1e-8), "switched delta-strategy matches composed affine flow")

# --- Fixed horizon, state-independent controls, Mayer payoff ---
# x' = y - 2z, y in {0,1} maximizes, z in {0,1} minimizes.
# Saddle rate is -1, so V(0,x) = x - T across the entire grid.
T <- 0.5
grid <- seq(-2, 2, length.out = 81)
g <- dg_value_grid(grid, t_end = T, delta = 0.05, y = c(0, 1), z = c(0, 1),
                   alpha = 0, beta_y = 1, beta_z = -2, gamma = 0, phi_x = 1)
check(near(g$value, grid - T, 1e-8), "fixed-horizon value equals x - T across full grid")
check(near(g$y_mix[, 2], 1, 1e-8) && near(g$y_mix[, 1], 0, 1e-8),
      "maximizer plays the pure action y = 1")
check(near(g$z_mix[, 2], 1, 1e-8), "minimizer plays the pure action z = 1")
check(length(g$y_policy) == g$slabs && length(g$z_policy) == g$slabs,
      "full slab policy tables are retained")

# One slab of width T is the same game.
g1 <- dg_value_grid(grid, t_end = T, delta = T, y = c(0, 1), z = c(0, 1),
                    alpha = 0, beta_y = 1, beta_z = -2, gamma = 0)
check(g1$slabs == 1 && near(g1$value, grid - T, 1e-8), "a single slab recovers x - T")

# Nonzero alpha across the full grid [-4, 4]: y* = 1, z* = -1, b* = 0.6.
alpha2 <- -0.3
b_star <- 1 * 1 + 0.5 * (-1) + 0.1
grid2 <- seq(-4, 4, length.out = 161)
g2 <- dg_value_grid(grid2, t_end = T, delta = 0.05, y = c(0, 1), z = c(-1, 1),
                    alpha = alpha2, beta_y = 1, beta_z = 0.5, gamma = 0.1,
                    phi_x = 1, run_const = 1)
expected2 <- dg_affine_flow(grid2, alpha2, b_star, T) + T
check(near(g2$value, expected2, 1e-7),
      "affine fixed-horizon value matches the saddle flow across full grid")

# Bilinear coupling x' = y * z with y in {-1, 1}, z in {-1, 1} (Matching Pennies drift):
# Unique minimax strategy on every slab is (1/2, 1/2) with zero expected drift, so V(0, x) = x.
g_mp <- dg_value_grid(grid, t_end = T, delta = 0.05, y = c(-1, 1), z = c(-1, 1),
                      alpha = 0, beta_y = 0, beta_z = 0, beta_yz = 1, phi_x = 1)
check(near(g_mp$value, grid, 1e-8), "bilinear Matching-Pennies drift has game value V(0,x) = x")
check(near(g_mp$y_mix, matrix(0.5, nrow = length(grid), ncol = 2), 1e-8) &&
      near(g_mp$z_mix, matrix(0.5, nrow = length(grid), ncol = 2), 1e-8),
      "bilinear coupling produces exact (1/2, 1/2) mixed strategy on the simplex")

# Non-affine terminal payoff phi(x) = |x| with z minimizing and y = 0:
# Minimizer drives x toward 0 at speed 1, so V(0, x) = max(0, |x| - T).
g_abs <- dg_value_grid(grid, t_end = T, delta = 0.05, y = 0, z = c(-1, 0, 1),
                       beta_y = 0, beta_z = 1, phi = abs)
check(near(g_abs$value, pmax(0, abs(grid) - T), 1e-8),
      "custom non-affine terminal payoff phi(x) = |x| matches exact HJI solution")

# --- Capture time. Evader y in {0,1} at speed 1, pursuer z in {0,1} at speed 2. ---
# x' = y - 2z. The saddle closes at rate 1, so the time from x > 0 is x across all of [0, 3].
cap_grid <- seq(0, 3, length.out = 301)
cap <- dg_capture_time_grid(cap_grid, delta = 0.05, y = c(0, 1), z = c(0, 1),
                            beta_y = 1, beta_z = -2, capture_at = 0, tol = 1e-10)
check(isTRUE(cap$converged), "capture-time iteration converges")
check(near(cap$value, cap_grid, 1e-8),
      "capture time equals separation over the saddle closing speed across full grid [0, 3]")
check(near(cap$y_mix[cap_grid > 0, 2], 1, 1e-8), "evader plays full speed")
check(near(cap$z_mix[cap_grid > 0, 2], 1, 1e-8), "pursuer plays full speed")

# Equal speeds: the minimizer cannot force capture, so value stays exactly at cap and converges.
stall <- dg_capture_time_grid(seq(0, 1, length.out = 21), delta = 0.1,
                              y = c(0, 1), z = c(0, 1),
                              beta_y = 1, beta_z = -1, max_iter = 50, cap = 50)
check(isTRUE(stall$converged) && near(stall$value[stall$x > 0], 50, 1e-12),
      "equal speeds converge immediately and leave capture time exactly at cap")

# --- Isaacs Game-of-Kind Barrier (alpha = 0.5 > 0): x' = 0.5 x + y - 2z ---
# Saddle drift is 0.5 x - 1: capture zone is [0, 2) with T*(x) = -2 ln(1 - x/2);
# escape zone is [2, 3] where value remains exactly at cap.
cap_barrier <- dg_capture_time_grid(cap_grid, delta = 0.05, y = c(0, 1), z = c(0, 1),
                                    alpha = 0.5, beta_y = 1, beta_z = -2,
                                    capture_at = 0, max_iter = 5000, tol = 1e-10, cap = 1e6)
check(isTRUE(cap_barrier$converged), "Isaacs barrier game converges without boundary blow-up")
in_capture <- cap_grid <= 1.5
exact_barrier <- -2 * log(1 - cap_grid[in_capture] / 2)
check(near(cap_barrier$value[in_capture], exact_barrier, 2e-3),
      "capture zone [0, 1.5] matches exact logarithmic capture time -2 ln(1 - x/2)")
check(near(cap_barrier$value[cap_grid >= 2], 1e6, 1e-9),
      "escape zone [2, 3] beyond the Isaacs barrier stays at cap")

# --- Isaacs RM-1399 Example 5 (p. 29): Two-sided termination C = {-1, +1} ---
# x' = z + v * y with z in {-1, 1} (minimizer P), y in {-1, 1} (maximizer E), v = 0.5.
# For x != 0, pure saddle gives T*(x) = (1 - |x|) / (1 - v) = 2 * (1 - |x|).
# At x = 0 (dispersal point), both players play the exact (1/2, 1/2) mixed strategy.
ex5_grid <- seq(-1, 1, length.out = 201)
ex5 <- dg_capture_time_grid(ex5_grid, delta = 0.02, y = c(-1, 1), z = c(-1, 1),
                            beta_y = 0.5, beta_z = 1.0,
                            capture_at = -1, capture_upper = 1, tol = 1e-10)
check(isTRUE(ex5$converged), "Isaacs RM-1399 Example 5 converges")
non_zero <- abs(ex5_grid) >= 0.02
check(near(ex5$value[non_zero], 2 * (1 - abs(ex5_grid[non_zero])), 1e-8),
      "Isaacs RM-1399 Example 5 value equals 2*(1 - |x|) outside the dispersal point")
idx0 <- which(abs(ex5_grid) < 1e-12)
check(near(ex5$y_mix[idx0, ], c(0.5, 0.5), 1e-8) &&
      near(ex5$z_mix[idx0, ], c(0.5, 0.5), 1e-8),
      "Isaacs RM-1399 Example 5 dispersal point x = 0 uses (1/2, 1/2) mixed strategies")

# --- Vector state: upper and lower delta-values, and the mixed saddle ---
# x' = u + v, y' = 1, u,v in {-1,1}, terminal x^2 + y.
# Isaacs value at (0, 0) with horizon 1 is 1. The pure upper value carries an
# O(delta) excess; the lower value and the mixed value close on it under refinement.
exact_fd <- function(xx, yy, T) xx^2 + yy + T
err_at <- function(obj, xx, yy, T) {
  i <- which.min(abs(obj$x - xx) + abs(obj$y - yy))
  c(value = obj$value[i] - exact_fd(obj$x[i], obj$y[i], T),
    lower = obj$lower[i] - exact_fd(obj$x[i], obj$y[i], T),
    upper = obj$upper[i] - exact_fd(obj$x[i], obj$y[i], T),
    index = i)
}
Tfd <- 1
coarse <- dg_fixed_duration(seq(-3, 3, length.out = 9), seq(0, 1, length.out = 3), Tfd, slabs = 4)
fine <- dg_fixed_duration(seq(-3, 3, length.out = 31), seq(0, 1, length.out = 5), Tfd, slabs = 80)
ec <- err_at(coarse, 0, 0, Tfd)
ef <- err_at(fine, 0, 0, Tfd)
cat(sprintf("fixed-duration forged_lp_calls %d ky_fan_calls %d ky_fan_value %.6f witness_mix %.4f %.4f\n",
            fine$forged_lp_calls, fine$ky_fan_calls, fine$ky_fan_value,
            fine$y_mix[fine$witness, 1], fine$y_mix[fine$witness, 2]))
cat(sprintf("fixed-duration errors coarse value/lower/upper %.4f %.4f %.4f fine %.4f %.4f %.4f\n",
            ec["value"], ec["lower"], ec["upper"], ef["value"], ef["lower"], ef["upper"]))
check(fine$forged_lp_calls > 1000, "vector delta-game inner saddle calls the Forged LP")
check(abs(fine$y_mix[fine$witness, 1] - 0.5) < 0.05 && abs(fine$y_mix[fine$witness, 2] - 0.5) < 0.05,
      "at x = 0 the slab game has no pure saddle and the LP mix is one half")
check(abs(ef["value"]) < abs(ec["value"]) && abs(ef["upper"]) < abs(ec["upper"]),
      "refining the partition and the mesh shrinks the upper and mixed errors")
check(abs(ef["value"]) < 0.08 && abs(ef["lower"]) < 0.08 && abs(ef["upper"]) < 0.12,
      "fine upper, lower, and mixed values sit on x^2 + y + T")
check(fine$hji_nodes > 0 && fine$hji_residual < 0.15,
      sprintf("discrete Isaacs residual on the smooth set is %.4f", fine$hji_residual))

# Double integrator. Value x1 + T x2. Saddle acceleration is zero, so the
# trajectory is the nilpotent flow the paper5 call is checked against.
ig <- dg_integrator_game(seq(-1, 2, length.out = 7), seq(-0.5, 1.5, length.out = 7),
                         t_end = 0.5, slabs = 4, x1_0 = 0.5, x2_0 = 0.5)
i_ig <- which.min(abs(ig$x - 0.5) + abs(ig$y - 0.5))
check(near(ig$value[i_ig], 0.5 + 0.5 * 0.5, 1e-6) && near(ig$lower[i_ig], 0.75, 1e-6) &&
      near(ig$upper[i_ig], 0.75, 1e-6),
      "double integrator upper and lower values equal x1 + T x2")
check(abs(ig$accel) < 1e-8 && near(ig$traj_x1, 0.75, 1e-8) && near(ig$traj_x2, 0.5, 1e-8),
      "saddle trajectory of the double integrator is the nilpotent flow")
nil <- dg_nilpotent_trajectory(0.5, 0.5, t_end = 0.5, dt = 0.01)
check(near(tail(nil$x1, 1), 0.75, 1e-8) && near(tail(nil$x2, 1), 0.5, 1e-8),
      "RK4 nilpotent trajectory matches exp(t N)")

# --- Planar simple motion ---
rel <- seq(-1.6, 1.6, length.out = 21)
pur <- dg_pursuit(rel, rel, vp = 2, ve = 1, radius = 0.3, n_heading = 8,
                  delta = 0.05, max_iter = 60, tol = 1e-3)
ip <- which.min(abs(pur$x - 1.3) + abs(pur$y - 0))
cat(sprintf("pursuit forged_lp_calls %d hji_residual %.4f time %.4f\n",
            pur$forged_lp_calls, pur$hji_residual, pur$value[ip]))
check(pur$forged_lp_calls > 1000, "planar pursuit calls the Forged LP at the grid nodes")
check(abs(pur$value[ip] - 1.0) < 0.08, "pursuit capture time is distance over the speed gap")
check(pur$hji_nodes > 0 && pur$hji_residual < 0.35,
      "pursuit Isaacs residual is small off the capture disk")

aim <- dg_aiming(rel, rel, vp = 2, ve = 1, t_end = 0.4, n_heading = 8, slabs = 8)
ia <- which.min(abs(aim$x - 1.3) + abs(aim$y - 0))
check(abs(aim$value[ia] - 0.9) < 0.08, "aiming miss is R - (vp - ve) T")
aim_long <- dg_aiming(rel, rel, vp = 2, ve = 1, t_end = 1.2, n_heading = 8, slabs = 12)
il <- which.min(abs(aim_long$x - 1.0) + abs(aim_long$y - 0))
check(aim_long$value[il] < 0.08, "aiming miss is zero once the pursuer can close the gap")

# --- Battle: capture versus escape, and the barrier between them ---
be <- seq(0.5, 4, by = 0.5)
bat <- dg_battle(be, be, vp = 2, ve = 1, delta = 0.25, slabs = 40)
at <- function(e, p) bat$value[which.min(abs(bat$x - e) + abs(bat$y - p))]
check(at(1, 4) < 0.15, "battle: evader close to the harbor escapes")
check(at(3, 4) > 0.85, "battle: pursuer close behind captures")
check(at(3, 2) > 0.85, "battle: pursuer between the evader and the harbor captures")
check(length(bat$barrier_e) > 0, "battle reports a barrier between capture and escape")
# Classical barrier on p > e is p = e * vp / ve = 2 e.
gap <- abs(bat$barrier_p - 2 * bat$barrier_e)
check(median(gap) < 0.75, "barrier samples lie on p = 2 e")

# --- Survival, restricted phase, dispersal ---
sv <- dg_survival(seq(0, 2, length.out = 81), vp = 2, ve = 1, slabs = 40)
sv_at <- function(x0) sv$value[which.min(abs(sv$x - x0))]
check(abs(sv_at(1) - 0.5) < 1e-3 && abs(sv_at(1.5) - 1.5^2 / 2) < 2e-3,
      "survival cost is x^2 / (2 (vp - ve))")

free_path <- dg_restricted(5, FALSE)
wall_path <- dg_restricted(5, TRUE)
check(abs(free_path$time - 1) < 0.05, "unconstrained path to (1, 0) has length 1")
check(abs(wall_path$time - sqrt(2)) < 0.05 && wall_path$time > free_path$time + 0.2,
      "the wall lengthens the path to sqrt(2)")

disp <- dg_dispersal(seq(-1, 1, length.out = 21), t_end = 0.5, slabs = 8)
check(near(disp$value, abs(disp$y), 1e-6), "dispersal game value stays |y|")
check(abs(disp$left_derivative + 1) < 1e-6 && abs(disp$right_derivative - 1) < 1e-6,
      "the value is not differentiable at the origin")
check(disp$pure_gap[disp$origin] > 0.05 &&
      abs(disp$y_mix[disp$origin, 1] - 0.5) < 0.05,
      "both headings are optimal at the dispersal point and the LP mixes them")

# --- Three-player linear-quadratic Nash ---
lq <- dg_lq_nash(1)
k_exact <- (-1 + sqrt(6)) / 5
cat(sprintf("lq feedback %.6f open %.6f controls %.4f %.4f\n",
            lq$feedback_value, lq$open_value, lq$feedback_control[1], lq$open_control[1]))
check(abs(lq$feedback_value - k_exact) < 1e-4, "feedback Nash value matches the algebraic Riccati root")
check(abs(lq$open_value - 5 / 18) < 1e-4, "open-loop Nash value matches the stable Hamiltonian mode")
check(abs(lq$feedback_control[1] - lq$open_control[1]) > 0.02,
      "open-loop and feedback controls differ")
check(abs(lq$simulated_feedback - k_exact) < 1e-3 && abs(lq$simulated_open - 5 / 18) < 1e-3,
      "integrating the closed-loop costs recovers both values")

# Sun and Yong, arXiv:1607.04526, citing Friedman: the zero-sum saddle has one
# gain. Open-loop and closed-loop agree. The nonzero-sum pair above does not.
zs <- dg_lq_saddle(1)
cat(sprintf("zero-sum feedback gains %.4f %.4f open %.4f %.4f value %.4f\n",
            zs$feedback_gain_u, zs$feedback_gain_v, zs$open_gain_u, zs$open_gain_v, zs$value))
check(abs(zs$value - 0.5) < 1e-3, "zero-sum value is the common Riccati root 1/2")
check(abs(zs$feedback_gain_u - zs$open_gain_u) < 1e-3 &&
      abs(zs$feedback_gain_v - zs$open_gain_v) < 1e-3,
      "zero-sum open-loop and closed-loop gains coincide")
check(abs(zs$feedback_control_u - (-0.5)) < 1e-3 && abs(zs$feedback_control_v - 0.5) < 1e-3,
      "zero-sum controls are u = -x/2 and v = x/2")

# --- paper5 C ABI, same linear flow the integrator uses ---
# State (1, 2), t = 1 = 1/1. exp(t N) sends this to (3, 2). In-process call.
p5 <- nilpotent_flow(1, 2, 1, 1)
y1 <- p5$y1
y2 <- p5$y2
eng <- dg_nilpotent_trajectory(1, 2, t_end = 1, dt = 0.002)
cat(sprintf("engine_nilpotent x1 %.8f x2 %.8f paper5[%s] x1 %.8f x2 %.8f\n",
            tail(eng$x1, 1), tail(eng$x2, 1), p5$backend, y1, y2))
check(abs(tail(eng$x1, 1) - y1) < 1e-8 && abs(tail(eng$x2, 1) - y2) < 1e-8,
      "engine nilpotent trajectory matches the live paper5 C ABI")

# --- RM-1391 (30 Nov 1954): Section 3 Automobile, Example 1, and Example 2 ---
# 1. Section 3 (pp. 11-14): 5-state automobile with friction x4' = A*phi1 - K*x4
#    and bounded curvature |x5| <= max_curvature.
auto_straight <- dg_rm1391_automobile(c(0, 0, 0, 0, 0), phi1 = 1, phi2 = 0,
                                      t_end = 25, delta = 0.5, dt = 0.01,
                                      A = 2, K = 0.5, W = 1, max_curvature = 0.4)
check(near(tail(auto_straight$x4, 1), 2 / 0.5, 1e-4) && near(tail(auto_straight$x2, 1), 0, 1e-12),
      "RM-1391 Sec. 3 automobile reaches limiting speed F(A)/K = 4 along straight trajectory")
auto_turn <- dg_rm1391_automobile(c(0, 0, 0, 2, 0), phi1 = 0.5, phi2 = 1,
                                  t_end = 4, delta = 0.5, dt = 0.01,
                                  A = 2, K = 1, W = 1, max_curvature = 0.4)
check(max(abs(auto_turn$x5)) <= 0.4 + 1e-12 && near(tail(auto_turn$x5, 1), 0.4, 1e-8),
      "RM-1391 Sec. 3 automobile curvature x5 saturates at max_curvature bound")

# 2. Section 9, Example 1 (pp. 26-28, Figure 1a, 1c, 1d):
#    Collision-course extrapolation beats feedback if E stays oblivious on L forever,
#    but loses to optimal feedback pursuit when E wakes up at t_alert = 2 and flees!
ex1 <- dg_rm1391_example1(p0 = c(0, 0), e0 = c(-1.5, 4.0), W = 1.0, w = 0.72,
                          e_heading = 0.0, t_alert = 2.0, dt = 0.001)
check(ex1$collision_unalerted < ex1$feedback_unalerted,
      "RM-1391 Ex. 1(c,d): collision course is faster only if E never leaves L")
check(ex1$feedback_alerted < ex1$collision_alerted && ex1$extrapolation_penalty > 0.2,
      "RM-1391 Ex. 1(c,d): optimal feedback pursuit strictly beats collision extrapolation when E wakes up")
check(ex1$feedback_alerted < ex1$value_optimal,
      "RM-1391 Ex. 1: E's initial nonoptimal excursion on L reduces capture time below game value")

# 3. Section 9, Example 2 (pp. 28-30, Figure 2a, 2b, 2c):
#    Equal-speed target guarding via the perpendicular bisector of PE.
ex2 <- dg_rm1391_example2(p0 = c(0, 0), e0 = c(0, 4), c_center = c(3, 1),
                          c_radius = 0.5, speed = 1.0, nonopt_heading = 2.2,
                          t_end = 1.5, dt = 0.01)
# Perpendicular bisector of (0,0)-(0,4) is y = 2; nearest point to (3,1) on y >= 2 is (3,2),
# at distance 1.0 from center (3,1), minus radius 0.5 => value = 0.5.
check(near(ex2$saddle_point, c(3, 2), 1e-12) && near(ex2$value, 0.5, 1e-12),
      "RM-1391 Ex. 2(a): equal-speed target guarding saddle point lies on perpendicular bisector")
check(all(diff(ex2$fig2b_values) >= -1e-12) && tail(ex2$fig2b_values, 1) > ex2$value + 0.5,
      "RM-1391 Ex. 2(b): E's nonoptimal play along L progressively increases P's safety margin")
check(all(diff(ex2$fig2c_values) <= 1e-12) && tail(ex2$fig2c_values, 1) < ex2$value,
      "RM-1391 Ex. 2(c): P's nonoptimal play progressively shrinks the safety margin")

# --- RM-1399 (30 Nov 1954): Section 5 K-Strategies, Example 3, and Example 4 ---
rm99_coarse <- dg_rm1399_examples(x1_0 = 0, x2_0 = 0, x3_0 = 1.5, t_end = 1.0, slabs = 20L)
rm99_fine   <- dg_rm1399_examples(x1_0 = 0, x2_0 = 0, x3_0 = 1.5, t_end = 1.0, slabs = 1000L)
# On f = (1,1) for x1 <= 0 and (-3,0) for x1 > 0, 3 steps of (1,1) balance 1 step of (-3,0),
# so sliding-mode limit as delta -> 0 is x1(T) = 0, x2(T) = (3/4)*T = 0.75.
check(abs(rm99_fine$karlin_x1) < 5e-3 && abs(rm99_fine$karlin_x2 - 0.75) < 5e-3,
      "RM-1399 Sec. 5: Karlin K-strategy on discontinuous field converges to sliding-mode limit")
check(near(rm99_fine$ex2prime_x1, rm99_fine$ex2prime_exact_x1, 1e-5),
      "RM-1399 Sec. 7 Ex. 2': K-strategy zigzagging on non-convex V-vectogram converges to convex-hull limit")
check(near(rm99_fine$ex3_value, rm99_fine$ex3_exact_value, 1e-3) &&
      rm99_coarse$ex3_value > rm99_fine$ex3_value && rm99_fine$ex3_switches > 10,
      "RM-1399 Ex. 3: infinitely oscillating vectogram converges to smooth value -x1 despite rapid switching")
check(near(rm99_coarse$ex4_transformed_payoff, rm99_coarse$ex4_exact_value, 1e-12) &&
      rm99_coarse$ex4_curvature_loss > rm99_fine$ex4_curvature_loss &&
      rm99_fine$ex4_curvature_loss < 1e-6,
      "RM-1399 Ex. 4: navigation transformation phi' = phi - x3 makes K-strategy exact on any partition")

# --- Adversarial Mathematical & Numerical Regression Checks ---
# 1. Non-square / y-dominated pursuit grid and one-sided quadrant HJI residual
p_narrow <- dg_pursuit(x = seq(-0.1, 0.1, length.out = 5), y = seq(-10, 10, length.out = 41),
                       vp = 2, ve = 1, radius = 0.5, delta = 0.1, max_iter = 200)
check(abs(max(p_narrow$value) - 9.5) < 0.05,
      "adversarial: dg_pursuit cap accounts for y-axis extent on narrow-x grids")
p_quad <- dg_pursuit(x = seq(0, 5, length.out = 21), y = seq(0, 5, length.out = 21),
                     vp = 2, ve = 1, radius = 0.5, delta = 0.1, max_iter = 200)
check(p_quad$hji_nodes > 0 && p_quad$hji_residual < 0.08,
      "adversarial: dg_pursuit evaluates interior HJI residual on one-sided quadrant grids")

# 2. Aiming game over-capture & outward boundary continuation
aim_adv1 <- dg_aiming(x = seq(-3, 3, length.out = 61), y = seq(-3, 3, length.out = 61),
                      vp = 2, ve = 1.9, t_end = 2.0, n_heading = 8, slabs = 1)
check(abs(aim_adv1$value[abs(aim_adv1$x - 1.0) < 1e-9 & abs(aim_adv1$y) < 1e-9] - 0.8) < 1e-4,
      "adversarial: dg_aiming does not over-capture when vp - ve << vp and slabs = 1")
aim_adv2 <- dg_aiming(x = seq(-1, 1, length.out = 21), y = seq(-1, 1, length.out = 21),
                      vp = 2, ve = 1, t_end = 1.0, n_heading = 8, slabs = 10)
check(abs(aim_adv2$value[abs(aim_adv2$x - 1.0) < 1e-9 & abs(aim_adv2$y) < 1e-9]) < 1e-12,
      "adversarial: dg_aiming outward radial continuation eliminates boundary clamping bias")

# 3. Harbor battle game with short slabs, survival Courant-exact convergence, and even-mesh wall path
bat_short <- dg_battle(evader = seq(0.5, 4.0, by = 0.5), pursuer = seq(0.5, 8.0, by = 0.5),
                       vp = 2, ve = 1, delta = 0.1, slabs = 8)
check(bat_short$value[bat_short$x == 1.0 & bat_short$y == 7.0] == 0,
      "adversarial: dg_battle correctly labels escape zone even when slabs * delta < e / ve")
sv_500 <- dg_survival(x = seq(0, 2, length.out = 21), vp = 2, ve = 1.5, slabs = 500)
check(near(tail(sv_500$value, 1), 4.0, 1e-12),
      "adversarial: dg_survival Courant-matched internal grid is exact at high slab counts")
check(near(dg_restricted(4, wall = TRUE)$time, sqrt(2), 1e-12) &&
      near(dg_restricted(6, wall = TRUE)$time, sqrt(2), 1e-12),
      "adversarial: dg_restricted wall shortest path is sqrt(2) for even n_side")
cap_pos <- dg_capture_time_grid(x = seq(0.5, 2.5, by = 0.5), delta = 0.2, y = c(0), z = c(-1),
                                alpha = 0, beta_y = 1, beta_z = 1, capture_at = 0)
check(near(cap_pos$value, seq(0.5, 2.5, by = 0.5), 1e-8),
      "adversarial: dg_capture_time_grid converges when grid[1] > capture_at")

# 4. RM-1391 Example 1 head-on collinear capture & Example 2 post-capture monotonicity
ex1_col1 <- dg_rm1391_example1(p0 = c(1.8, 0), e0 = c(0, 0), W = 1.0, w = 0.8, e_heading = 0, dt = 1.0)
ex1_col2 <- dg_rm1391_example1(p0 = c(0, 0), e0 = c(1, 0), W = 2.0, w = 1.0, e_heading = pi, t_alert = 10.0, dt = 0.5)
check(near(ex1_col1$feedback_unalerted, 1.0, 1e-12) && near(ex1_col2$feedback_unalerted, 1 / 3, 1e-12),
      "adversarial: dg_rm1391_example1 handles head-on collinear capture at closing speed W + w without NaN")
ex2_long <- dg_rm1391_example2(nonopt_heading = -pi / 2, t_end = 8.0)
check(all(diff(ex2_long$fig2b_values) >= -1e-12),
      "adversarial: dg_rm1391_example2 Fig. 2b value remains monotone non-decreasing after capture on L")

# 5. Affine-invariant zero-sum LP across extreme scales & LQ edge cases
zs_hi <- solve_zerosum_matrix(matrix(c(2e12, 4e12, 4e12, 2e12), 2, 2))
zs_lo <- solve_zerosum_matrix(matrix(c(1, -1, -1, 1) * 1e-10, 2, 2, byrow = TRUE))
check(near(zs_hi$value, 3e12, 1e-2) && near(zs_hi$row_strategy, c(0.5, 0.5), 1e-12) &&
      near(zs_lo$value, 0.0, 1e-22) && near(zs_lo$row_strategy, c(0.5, 0.5), 1e-12),
      "adversarial: solve_zerosum_matrix is scale- and shift-invariant from 1e-10 to 1e13")
lq_q0 <- dg_lq_nash(x0 = 1, a = 0.5, b = 1, q = 0, r = 1, n = 3)
check(lq_q0$open_value == 0 && all(lq_q0$open_control == 0),
      "adversarial: dg_lq_nash selects zero costate mode when q = 0 and a > 0")

cat(sprintf("\n%d checks failed\n", length(fails)))
if (length(fails)) stop("FAILED: ", paste(fails, collapse = "; "))
