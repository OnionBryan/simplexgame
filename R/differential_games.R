# Differential games on a Friedman delta-grid
#
# Scalar affine/bilinear dynamics under piecewise-constant controls. The
# maximizer owns the pure actions `y` and the minimizer owns `z`, the same
# row/column convention as [solve_zerosum_matrix()]. Inside each slab the inner
# saddle is that zero-sum linear program. The slab map is the exact affine flow
# (variation of constants), which is what a semi-Lagrangian step needs once
# the controls are frozen.

#' Exact flow of the scalar affine dynamics
#'
#' Solves \eqn{x' = \alpha x + b} in closed form. This is the one-dimensional
#' variation-of-constants formula used as the reference for the RK4 slab
#' integrator.
#'
#' @param x State. A numeric vector.
#' @param alpha Linear coefficient.
#' @param b Constant drift, already including the frozen controls.
#' @param t Time. A numeric vector. Recycled against `x` when both have length greater than 1.
#' @return The state at time `t`.
#' @examples
#' dg_affine_flow(x = 1, alpha = -0.5, b = 1, t = c(0, 1, 2))
#' @export
dg_affine_flow <- function(x, alpha, b, t) {
  x <- as.numeric(x)
  t <- as.numeric(t)
  if (!is.finite(alpha) || !is.finite(b)) stop("alpha and b must be finite")
  if (any(!is.finite(x)) || any(!is.finite(t))) stop("x and t must be finite")
  if (abs(alpha) < 1e-14) return(x + t * b)
  e <- exp(alpha * t)
  e * x + (e - 1) / alpha * b
}

#' RK4 trajectory under a Friedman delta-strategy
#'
#' Holds `y` and `z` constant on successive slabs of width `delta` and integrates
#' \eqn{x' = \alpha x + \beta_y y + \beta_z z + \beta_{yz} y z + \gamma} by
#' classical RK4 inside each slab.
#'
#' @param x0 Initial state.
#' @param y Maximizer control on each slab. Length 1, or one value per slab.
#' @param z Minimizer control on each slab. Length 1, or one value per slab.
#' @param t_end Horizon.
#' @param delta Requested slab width. The slab actually used is `t_end / n`,
#'   with `n` the integer nearest to `t_end / delta`.
#' @param dt Requested RK4 step inside a slab. The step actually used divides the slab.
#' @param alpha Linear coefficient.
#' @param beta_y Coefficient of the maximizer's control.
#' @param beta_z Coefficient of the minimizer's control.
#' @param beta_yz Bilinear interaction coefficient on `y * z` (default 0).
#' @param gamma Constant drift.
#' @return A data frame with columns `time`, `x`, `y`, and `z`.
#' @examples
#' tr <- dg_delta_trajectory(x0 = 0, y = c(1, -1), z = 0, t_end = 1, delta = 0.5, dt = 0.1)
#' tail(tr, 3)
#' @export
dg_delta_trajectory <- function(x0, y, z, t_end, delta, dt,
                                alpha = 0, beta_y = 1, beta_z = 1,
                                beta_yz = 0, gamma = 0) {
  c_dg_delta_trajectory(
    as.numeric(x0), as.numeric(y), as.numeric(z),
    as.numeric(t_end), as.numeric(delta), as.numeric(dt),
    as.numeric(alpha), as.numeric(beta_y), as.numeric(beta_z),
    as.numeric(beta_yz), as.numeric(gamma)
  )
}

#' Value of a fixed-horizon delta-game on a uniform state grid
#'
#' Backward dynamic programming for the Mayer/Bolza payoff. On each slab the
#' payoff matrix over pure actions is the running cost along the exact affine
#' flow plus the interpolated value at the arrival state. The zero-sum
#' LP solves that matrix. `y` maximizes and `z` minimizes.
#'
#' An arrival off the grid is continued with the slope of the nearest
#' interval. That extension is exact while the value is affine in the state,
#' and it is the wrong continuation past a kink, so a capture barrier still
#' belongs inside the grid.
#'
#' The dynamics are scalar and affine or bilinear under piecewise-constant
#' controls, with the same row/column convention as [solve_zerosum_matrix()].
#' Inside each slab the inner saddle is that zero-sum linear program, and the
#' slab map is the exact affine flow (variation of constants), which is what a
#' semi-Lagrangian step needs once the controls are frozen.
#'
#' @param x Strictly increasing, uniformly spaced state nodes.
#' @param t_end Horizon.
#' @param delta Requested slab width. See [dg_delta_trajectory()].
#' @param y Pure actions of the maximizer.
#' @param z Pure actions of the minimizer.
#' @param alpha,beta_y,beta_z,beta_yz,gamma Coefficients of
#'   \eqn{x' = \alpha x + \beta_y y + \beta_z z + \beta_{yz} y z + \gamma}.
#' @param phi_x,phi_c Terminal payoff \eqn{\phi_x x + \phi_c} used when `phi` is `NULL`.
#' @param phi Optional custom terminal payoff: either a numeric vector of length
#'   `length(x)` or a function `phi(x)` evaluated on `x`.
#' @param run_x,run_y,run_z,run_yz,run_const Running cost
#'   \eqn{r_x x + r_y y + r_z z + r_{yz} y z + r_0}.
#' @return An object of class `dg_grid`. `value` is the game value at time 0.
#'   `y_mix` and `z_mix` are the saddle mixed actions at time 0, one row per state.
#'   `y_policy` and `z_policy` are lists of mixed-strategy matrices across all slabs.
#' @examples
#' # x' = y + z with terminal payoff x: each side pushes at full speed and they cancel
#' g <- dg_value_grid(seq(-2, 2, length.out = 21), t_end = 1, delta = 0.25,
#'                    y = c(-1, 1), z = c(-1, 1))
#' g
#' round(g$value[11], 10)    # the value at x = 0
#' @export
dg_value_grid <- function(x, t_end, delta, y, z,
                          alpha = 0, beta_y = 1, beta_z = 1, beta_yz = 0, gamma = 0,
                          phi_x = 1, phi_c = 0, phi = NULL,
                          run_x = 0, run_y = 0, run_z = 0, run_yz = 0, run_const = 0) {
  x_num <- as.numeric(x)
  if (is.null(phi)) {
    phi_vec <- as.numeric(phi_x) * x_num + as.numeric(phi_c)
  } else if (is.function(phi)) {
    phi_vec <- as.numeric(phi(x_num))
  } else {
    phi_vec <- as.numeric(phi)
  }
  res <- c_dg_value_grid(
    x_num, as.numeric(t_end), as.numeric(delta),
    as.numeric(y), as.numeric(z),
    as.numeric(alpha), as.numeric(beta_y), as.numeric(beta_z),
    as.numeric(beta_yz), as.numeric(gamma),
    phi_vec,
    as.numeric(run_x), as.numeric(run_y), as.numeric(run_z),
    as.numeric(run_yz), as.numeric(run_const)
  )
  res$call <- match.call()
  class(res) <- "dg_grid"
  res
}

#' Capture time of a delta-game on a uniform state grid
#'
#' Value iteration for the time to reach the terminal set
#' \eqn{(-\infty, capture\_at] \cup [capture\_upper, \infty)}. The maximizer
#' (`y`) delays capture and the minimizer (`z`) hastens it. A pure pair that
#' hits the target inside the slab pays the hitting time. A pair that misses
#' pays one slab plus the interpolated time at the arrival state, bounded at
#' `cap`. Uncaptured nodes start at `cap` and stay at `cap` when the minimizer
#' cannot force a hit (delineating Isaacs's Game-of-Kind barrier).
#'
#' @param x Strictly increasing, uniformly spaced state nodes.
#' @param delta Slab width.
#' @param y Pure actions of the maximizer of time.
#' @param z Pure actions of the minimizer of time.
#' @param alpha,beta_y,beta_z,beta_yz,gamma Coefficients of the affine/bilinear dynamics.
#' @param capture_at States at or below this level are captured.
#' @param capture_upper Optional upper capture boundary (default `Inf`). When
#'   finite, states at or above `capture_upper` are also captured (two-sided
#'   termination surface, as in Isaacs RM-1399 Example 5).
#' @param max_iter Maximum value-iteration sweeps.
#' @param tol Stop when the largest nodal change falls below this.
#' @param cap Value assigned to a node that cannot be forced to the target.
#' @return An object of class `dg_grid`. `value` is the capture time.
#'   `converged` reports whether the nodal change fell below `tol`.
#' @examples
#' # x' = y - z with |y| <= 1/2 and |z| <= 1: the gap closes at speed 1/2
#' g <- dg_capture_time_grid(seq(0, 2, length.out = 21), delta = 0.1,
#'                           y = c(-0.5, 0.5), z = c(-1, 1))
#' g$value[c(1, 11, 21)]    # capture times from x = 0, 1, 2
#' @export
dg_capture_time_grid <- function(x, delta, y, z,
                                 alpha = 0, beta_y = 1, beta_z = -1,
                                 beta_yz = 0, gamma = 0,
                                 capture_at = 0, capture_upper = Inf,
                                 max_iter = 5000, tol = 1e-10,
                                 cap = 1e6) {
  res <- c_dg_capture_time_grid(
    as.numeric(x), as.numeric(delta), as.numeric(y), as.numeric(z),
    as.numeric(alpha), as.numeric(beta_y), as.numeric(beta_z),
    as.numeric(beta_yz), as.numeric(gamma),
    as.numeric(capture_at), as.numeric(capture_upper),
    as.integer(max_iter), as.numeric(tol), as.numeric(cap)
  )
  res$call <- match.call()
  class(res) <- "dg_grid"
  res
}

#' Fixed-horizon delta-game on a vector state
#'
#' State \eqn{(x, y)} with \eqn{x' = u + v}, \eqn{y' = 1}, \eqn{u, v \in \{-1, 1\}},
#' terminal payoff \eqn{x^2 + y}. The lower value is the game in which the
#' maximizer commits on the slab. The upper value is the game in which the
#' minimizer commits. The mixed value is the zero-sum saddle of the
#' same slab matrix. All three approach \eqn{x^2 + y + T} as the slab width
#' shrinks. At \eqn{x = 0} that matrix has no pure saddle.
#'
#' @param x,y Uniform grids for the two coordinates.
#' @param t_end Horizon.
#' @param slabs Number of slabs in the partition.
#' @return An object of class \code{dg_grid}.
#' @examples
#' g <- dg_fixed_duration(seq(-3, 3, length.out = 9), seq(0, 1, length.out = 3),
#'                        t_end = 0.5, slabs = 4)
#' g
#' @export
dg_fixed_duration <- function(x, y, t_end, slabs) {
  res <- c_dg_fixed_duration(as.numeric(x), as.numeric(y), as.numeric(t_end), as.integer(slabs))
  class(res) <- "dg_grid"
  res
}

#' RK4 trajectory of the uncontrolled double integrator
#'
#' Integrates \eqn{x_1' = x_2}, \eqn{x_2' = 0}. This is the linear system whose
#' exact flow is the nilpotent exponential \eqn{\exp(t N)} for
#' \eqn{N = [[0, 1], [0, 0]]}.
#'
#' @param x1,x2 Initial state.
#' @param t_end Horizon.
#' @param dt Requested step. The step used divides the horizon.
#' @return A data frame with columns \code{time}, \code{x1}, \code{x2}.
#' @examples
#' dg_nilpotent_trajectory(x1 = 0, x2 = 1, t_end = 2, dt = 0.5)
#' @export
dg_nilpotent_trajectory <- function(x1, x2, t_end, dt) {
  c_dg_nilpotent_trajectory(as.numeric(x1), as.numeric(x2), as.numeric(t_end), as.numeric(dt))
}

#' Double-integrator delta-game
#'
#' \eqn{x_1' = x_2}, \eqn{x_2' = u - v} with \eqn{u, v \in \{0, 1\}} and terminal
#' payoff \eqn{x_1}. The value is \eqn{x_1 + T x_2}. Under the saddle the
#' acceleration is zero, so the optimal trajectory is the nilpotent flow.
#'
#' @param x1,x2 Uniform grids for the two coordinates.
#' @param t_end Horizon.
#' @param slabs Number of slabs.
#' @param x1_0,x2_0 State whose saddle trajectory is integrated.
#' @return An object of class \code{dg_grid}.
#' @examples
#' g <- dg_integrator_game(seq(-1, 2, length.out = 7), seq(-0.5, 1.5, length.out = 7),
#'                         t_end = 1, slabs = 4, x1_0 = 0, x2_0 = 0.5)
#' g
#' @export
dg_integrator_game <- function(x1, x2, t_end, slabs, x1_0, x2_0) {
  res <- c_dg_integrator_game(as.numeric(x1), as.numeric(x2), as.numeric(t_end), as.integer(slabs),
                              as.numeric(x1_0), as.numeric(x2_0))
  class(res) <- "dg_grid"
  res
}

#' Simple-motion capture time in the plane
#'
#' Relative coordinate of an evader of speed \code{ve} and a pursuer of speed
#' \code{vp > ve}. The value iteration's inner saddle is the zero-sum LP
#' over a uniform set of headings. Away from the capture disk the time is the
#' distance to the disk divided by \code{vp - ve}.
#'
#' @param x,y Uniform grids of the relative plane.
#' @param vp,ve Speeds.
#' @param radius Capture radius.
#' @param n_heading Number of headings on the circle. A multiple of 4 includes the axes.
#' @param delta Slab width.
#' @param max_iter Value-iteration limit.
#' @param tol Stop when the largest nodal change falls below this.
#' @return An object of class \code{dg_grid}.
#' @examples
#' rel <- seq(-1.6, 1.6, length.out = 9)
#' g <- dg_pursuit(rel, rel, vp = 2, ve = 1, radius = 0.4, delta = 0.1)
#' g
#' @export
dg_pursuit <- function(x, y, vp, ve, radius, n_heading = 8, delta = 0.05,
                       max_iter = 80, tol = 1e-4) {
  res <- c_dg_pursuit(as.numeric(x), as.numeric(y), as.numeric(vp), as.numeric(ve),
                      as.numeric(radius), as.integer(n_heading), as.numeric(delta),
                      as.integer(max_iter), as.numeric(tol))
  class(res) <- "dg_grid"
  res
}

#' Miss distance at a fixed time for simple motion
#'
#' The pursuer minimizes and the evader maximizes the separation at time
#' \code{t_end}. When the pursuer is faster the miss from separation \eqn{R}
#' is \eqn{\max(0, R - (v_p - v_e) T)}.
#'
#' @param x,y Uniform grids of the relative plane.
#' @param vp,ve Speeds.
#' @param t_end Horizon.
#' @param n_heading Headings on the circle.
#' @param slabs Number of slabs.
#' @return An object of class \code{dg_grid}.
#' @examples
#' rel <- seq(-2, 2, length.out = 9)
#' g <- dg_aiming(rel, rel, vp = 1.5, ve = 1, t_end = 1, slabs = 5)
#' g
#' @export
dg_aiming <- function(x, y, vp, ve, t_end, n_heading = 8, slabs = 10) {
  res <- c_dg_aiming(as.numeric(x), as.numeric(y), as.numeric(vp), as.numeric(ve),
                     as.numeric(t_end), as.integer(n_heading), as.integer(slabs))
  class(res) <- "dg_grid"
  res
}

#' Pursuit-evasion game of kind against a harbor
#'
#' The evader, at position \code{e}, reaches safety at \code{e <= 0}. The
#' pursuer, at \code{p}, captures by meeting the evader first. Both move on the
#' line at constant speeds, choosing a sign on each slab. The capture label is
#' 1 on the pursuer's side of the barrier \eqn{p = e v_p / v_e} and 0 on the
#' evader's side. That curve is the Apollonius boundary for simple motion
#' (Weintraub, Pachter, and Garcia, arXiv:2003.05013).
#'
#' @param evader,pursuer Uniform grids of the two positions.
#' @param vp,ve Speeds.
#' @param delta Slab width.
#' @param slabs Number of slabs.
#' @return An object of class \code{dg_grid} with the barrier samples.
#' @examples
#' g <- dg_battle(evader = seq(0.5, 4, by = 0.5), pursuer = seq(0.5, 8, by = 0.5),
#'                vp = 2, ve = 1)
#' g
#' @export
dg_battle <- function(evader, pursuer, vp, ve, delta = 0.25, slabs = 40) {
  res <- c_dg_battle(as.numeric(evader), as.numeric(pursuer), as.numeric(vp), as.numeric(ve),
                     as.numeric(delta), as.integer(slabs))
  class(res) <- "dg_grid"
  res
}

#' Survival cost along the line of sight
#'
#' Separation \eqn{x > 0}, target \eqn{x <= 0}, running cost equal to the
#' separation, speeds \code{vp > ve}. The saddle cost is \eqn{x^2 / (2(v_p - v_e))}.
#'
#' @param x Uniform grid of the separation, including the target.
#' @param vp,ve Speeds.
#' @param slabs Number of slabs covering the longest time to the target.
#' @return An object of class \code{dg_grid}.
#' @examples
#' g <- dg_survival(seq(0, 2, length.out = 21), vp = 2, ve = 1)
#' g$value[21]    # close to 2^2 / (2 * (2 - 1)) = 2
#' @export
dg_survival <- function(x, vp, ve, slabs = 40) {
  res <- c_dg_survival(as.numeric(x), as.numeric(vp), as.numeric(ve), as.integer(slabs))
  class(res) <- "dg_grid"
  res
}

#' Time to a point with and without a wall
#'
#' Unit-speed motion from the origin to \eqn{(1, 0)}. Without the wall the
#' length is 1. With the wall \eqn{x = 1/2}, \eqn{y < 1/2} forbidden, the
#' shortest path has length \eqn{\sqrt{2}}.
#'
#' @param n_side Nodes on each side of the unit square. Use an odd count so
#'   \eqn{1/2} is a node.
#' @param wall Whether the wall is present.
#' @return A list with the time from the origin.
#' @examples
#' dg_restricted(n_side = 5, wall = FALSE)
#' dg_restricted(n_side = 5, wall = TRUE)
#' @export
dg_restricted <- function(n_side = 5, wall = TRUE) {
  c_dg_restricted(as.integer(n_side), as.logical(wall))
}

#' Dispersal point of a terminal absolute-value payoff
#'
#' \eqn{y' = u + v} with \eqn{u, v \in \{-1, 1\}} and terminal payoff \eqn{|y|}.
#' The lower value stays \eqn{|y|}. It is not differentiable at the origin:
#' the one-sided derivatives are \eqn{-1} and \eqn{+1}, and both of the
#' maximizer's headings are optimal there.
#'
#' @param y Uniform grid containing the origin in its interior.
#' @param t_end Horizon.
#' @param slabs Number of slabs.
#' @return An object of class \code{dg_grid}.
#' @examples
#' g <- dg_dispersal(seq(-1, 1, length.out = 21), t_end = 0.5, slabs = 8)
#' g
#' @export
dg_dispersal <- function(y, t_end = 0.5, slabs = 8) {
  res <- c_dg_dispersal(as.numeric(y), as.numeric(t_end), as.integer(slabs))
  class(res) <- "dg_grid"
  res
}

#' Two-player zero-sum linear-quadratic saddle
#'
#' Scalar dynamics \eqn{x' = a x + b_1 u + b_2 v}. The minimizer pays
#' \eqn{\int_0^\infty (q x^2 + r u^2 - s v^2)\,dt} and the maximizer receives that
#' quantity. Sun and Yong (arXiv:1607.04526), citing Friedman (1971), prove that
#' in the zero-sum case the closed-loop representation of the open-loop saddle
#' is the closed-loop saddle. The gains returned here are that common pair.
#' The nonzero-sum equilibrium from [dg_lq_nash()] is a different pair.
#'
#' @param x0 State at which the value and the controls are reported.
#' @param horizon Length of the backward Riccati integration.
#' @param dt Step of that integration.
#' @param a,b1,b2,q,r,s Drift, control coefficients, state weight, minimizer
#'   control weight, and maximizer control weight.
#' @return A list of the feedback gains, the open-loop gains, and the value.
#' @examples
#' s <- dg_lq_saddle(x0 = 1, horizon = 10, dt = 0.01, s = 2)
#' s$value
#' c(s$feedback_gain_u, s$open_gain_u)    # the same gain: the zero-sum case
#' @export
dg_lq_saddle <- function(x0 = 1, horizon = 40, dt = 0.002,
                         a = -1, b1 = 1, b2 = 1, q = 1, r = 1, s = 1) {
  if (!is.finite(x0) || !is.finite(horizon) || !is.finite(dt) || horizon <= 0 || dt <= 0) {
    stop("x0, horizon, and dt must be finite with horizon > 0 and dt > 0")
  }
  if (!is.finite(a) || !is.finite(b1) || !is.finite(b2) || !is.finite(q) ||
      !is.finite(r) || !is.finite(s) || r <= 0 || s <= 0 || q < 0) {
    stop("a, b1, b2, q, r, s must be finite with r > 0, s > 0, and q >= 0")
  }
  s_eff <- (b1^2) / r - (b2^2) / s
  disc <- a^2 + s_eff * q
  if (q > 0 && (!(disc > 0) || (a >= 0 && !(s_eff > 0)))) {
    stop("infinite-horizon zero-sum LQ saddle does not exist (conjugate point / unstable Hamiltonian)")
  }
  k <- 0
  f <- function(kk) {
    a_cl <- a - (b1^2) * kk / r + (b2^2) * kk / s
    q + (b1^2) * kk^2 / r - (b2^2) * kk^2 / s + 2 * kk * a_cl
  }
  steps <- max(1L, as.integer(round(horizon / dt)))
  h_ric <- horizon / steps
  for (i in seq_len(steps)) {
    k1 <- f(k)
    k2 <- f(k + 0.5 * h_ric * k1)
    k3 <- f(k + 0.5 * h_ric * k2)
    k4 <- f(k + h_ric * k3)
    k <- k + (h_ric / 6) * (k1 + 2 * k2 + 2 * k3 + k4)
    if (!is.finite(k)) {
      stop("Riccati integration diverged (conjugate point)")
    }
  }
  gain_u_fb <- -(b1 * k / r)
  gain_v_fb <- b2 * k / s

  # Open-loop Hamiltonian on (x, lambda). Stationarity is the same pair of
  # gains once lambda is the stable costate.
  if (q == 0 || abs(s_eff) < 1e-15) {
    if (q > 0 && a >= 0) {
      stop("infinite-horizon zero-sum LQ saddle does not exist (uncontrollable unstable plant)")
    }
    mu <- a
    lambda <- if (q == 0) 0 else (-q / a)
    gain_u_ol <- -(b1 * lambda / (2 * r))
    gain_v_ol <- b2 * lambda / (2 * s)
  } else {
    H <- matrix(c(
      a, -(b1^2) / (2 * r) + (b2^2) / (2 * s),
      -2 * q, -a
    ), nrow = 2, byrow = TRUE)
    ev <- eigen(H)
    idx <- which.min(Re(ev$values))
    vec <- Re(ev$vectors[, idx])
    vec <- vec / vec[1]
    mu <- Re(ev$values[idx])
    lambda <- vec[2]
    gain_u_ol <- -(b1 * lambda / (2 * r))
    gain_v_ol <- b2 * lambda / (2 * s)
  }
  list(
    feedback_k = k,
    value = k * x0^2,
    feedback_gain_u = gain_u_fb,
    feedback_gain_v = gain_v_fb,
    open_gain_u = gain_u_ol,
    open_gain_v = gain_v_ol,
    open_eigenvalue = mu,
    feedback_control_u = gain_u_fb * x0,
    feedback_control_v = gain_v_fb * x0,
    open_control_u = gain_u_ol * x0,
    open_control_v = gain_v_ol * x0
  )
}

#' Symmetric linear-quadratic Nash equilibrium
#'
#' Scalar state, \eqn{x' = a x + \sum_{i=1}^{n} b u_i}, each of n identical players paying
#' \eqn{\int_0^\infty (q x^2 + r u_i^2)\,dt}; by default three players with \eqn{a = -1}, \eqn{b = r = q = 1}.
#' Feedback gains solve the coupled algebraic Riccati equation by backward
#' integration. Open-loop gains are the stable eigenspace of the Hamiltonian
#' system. The two gains are not the same.
#'
#' @param x0 State at which the value and the initial control are reported.
#' @param horizon Length of the backward Riccati integration.
#' @param dt Step of that integration.
#' @param n Number of symmetric players (default 3).
#' @param a,b,q,r Scalar state drift, control coefficient, state weight, and control weight.
#' @return A list of gains, values, and costs recomputed by integrating the
#'   closed-loop trajectory.
#' @examples
#' eq <- dg_lq_nash(x0 = 1, horizon = 10, dt = 0.01)
#' eq$feedback_value
#' eq$open_value    # differs: open-loop and feedback Nash are not the same pair
#' @export
dg_lq_nash <- function(x0 = 1, horizon = 40, dt = 0.002,
                       n = 3L, a = -1, b = 1, q = 1, r = 1) {
  n <- as.integer(n)
  if (n < 1L) stop("n must be at least 1")
  if (!is.finite(x0) || !is.finite(horizon) || !is.finite(dt) || horizon <= 0 || dt <= 0) {
    stop("x0, horizon, and dt must be finite with horizon > 0 and dt > 0")
  }
  if (!is.finite(a) || !is.finite(b) || !is.finite(q) || !is.finite(r) || q < 0 || r <= 0) {
    stop("a, b, q, r must be finite with q >= 0 and r > 0")
  }
  if (q > 0 && abs(b) < 1e-15 && a >= 0) {
    stop("uncontrollable unstable system (b == 0, a >= 0, q > 0) has no finite infinite-horizon Nash equilibrium")
  }
  k <- rep(0, n)
  f <- function(kk) {
    a_cl <- a - sum(b^2 * kk / r)
    q + (b^2 * kk^2) / r + 2 * kk * a_cl
  }
  steps <- max(1L, as.integer(round(horizon / dt)))
  h_ric <- horizon / steps
  for (s in seq_len(steps)) {
    k1 <- f(k)
    k2 <- f(k + 0.5 * h_ric * k1)
    k3 <- f(k + 0.5 * h_ric * k2)
    k4 <- f(k + h_ric * k3)
    k <- k + (h_ric / 6) * (k1 + 2 * k2 + 2 * k3 + k4)
  }
  gain_fb <- -(b * k / r)
  a_fb <- a + sum(b * gain_fb)
  u_fb <- gain_fb * x0

  if (q == 0 || abs(b) < 1e-15) {
    mu <- a
    lambda <- rep(if (q == 0) 0 else (-q / a), n)
    gain_ol <- -(b * lambda / (2 * r))
    u_ol <- gain_ol * x0
    open_val <- if (q == 0) 0 else (q * x0^2 / (-2 * a))
  } else {
    H <- matrix(0, n + 1, n + 1)
    H[1, 1] <- a
    for (j in seq_len(n)) H[1, j + 1] <- -(b^2) / (2 * r)
    for (i in seq_len(n)) {
      H[i + 1, 1] <- -2 * q
      H[i + 1, i + 1] <- -a
    }
    ev <- eigen(H)
    idx <- which.min(Re(ev$values))
    vec <- Re(ev$vectors[, idx])
    vec <- vec / vec[1]
    mu <- Re(ev$values[idx])
    lambda <- vec[-1]
    gain_ol <- -(b * lambda / (2 * r))
    u_ol <- gain_ol * x0
    open_val <- (q + r * gain_ol[1]^2) * x0^2 / (-2 * mu)
  }

  simulate <- function(gain, a_cl, Tsim = horizon) {
    h_max <- min(dt, 0.002, 0.02 / max(1, abs(a_cl)))
    nstep <- max(1L, as.integer(round(Tsim / h_max)))
    hs <- Tsim / nstep
    t_grid <- seq(0, Tsim, length.out = nstep + 1L)
    x_path <- x0 * exp(a_cl * t_grid)
    integrand <- (q + r * gain^2) * x_path^2
    # Composite trapezoidal rule on the closed-loop trajectory
    hs * (sum(integrand) - 0.5 * (integrand[1] + integrand[length(integrand)]))
  }
  list(
    n = n,
    feedback_k = k,
    feedback_value = k[1] * x0^2,
    feedback_control = u_fb,
    open_value = open_val,
    open_control = u_ol,
    open_eigenvalue = mu,
    simulated_feedback = simulate(gain_fb[1], a_fb),
    simulated_open = simulate(gain_ol[1], mu)
  )
}

#' @export
print.dg_grid <- function(x, ...) {
  states <- if (!is.null(x$x)) x$x else x$y
  cat(sprintf("dg_grid: %d states, value in [%.6g, %.6g]\n",
              length(states), min(x$value), max(x$value)))
  if (!is.null(x$slabs)) cat(sprintf("slabs: %d of width %.6g\n", x$slabs, x$slab))
  if (!is.null(x$converged)) {
    res_val <- if (!is.null(x[["residual"]])) x[["residual"]] else x[["residual_iteration"]]
    cat(sprintf("converged: %s in %d iterations (residual %.3g)\n",
                x$converged, x$iterations, res_val))
  }
  invisible(x)
}

#' RM-1391 Section 3: 5-State Kinematic Automobile / Homicidal Chauffeur
#'
#' Integrates Rufus Isaacs' RM-1391 (30 Nov 1954, pp. 11--14, eqs. 1--5)
#' 5-state automobile kinematics with linear friction and bounded path curvature
#' under Karlin K-strategies:
#' \deqn{\dot{x}_1 = x_4 \cos x_3, \quad \dot{x}_2 = x_4 \sin x_3, \quad
#'       \dot{x}_3 = x_4 x_5, \quad \dot{x}_4 = A \phi_1 - K x_4, \quad
#'       \dot{x}_5 = W \phi_2}
#' with throttle \eqn{\phi_1 \in [0, 1]}, steering rate \eqn{\phi_2 \in [-1, 1]},
#' and curvature bound \eqn{|x_5| \le \kappa_{\max}}.
#'
#' @param state0 Numeric vector of length 5: \code{c(x1, x2, x3, x4, x5)}.
#' @param phi1 Throttle control in \code{[0, 1]} (scalar or one per slab).
#' @param phi2 Steering rate control in \code{[-1, 1]} (scalar or one per slab).
#' @param t_end Horizon.
#' @param delta Slab width.
#' @param dt RK4 integration step inside each slab.
#' @param A Maximum engine acceleration force per unit mass.
#' @param K Linear friction coefficient (terminal speed is \code{A * phi1 / K}).
#' @param W Maximum rate of change of path curvature.
#' @param max_curvature Maximum admissible path curvature \eqn{|x_5|}.
#' @return A data frame with columns \code{time, x1, x2, x3, x4, x5}.
#' @examples
#' path <- dg_rm1391_automobile(phi1 = 1, phi2 = 0.5, t_end = 2, delta = 0.5, dt = 0.05)
#' tail(path, 2)
#' @export
dg_rm1391_automobile <- function(state0 = c(0, 0, 0, 0, 0), phi1 = 1, phi2 = 0,
                                 t_end = 10, delta = 0.5, dt = 0.01,
                                 A = 2, K = 0.5, W = 1, max_curvature = 0.5) {
  c_dg_rm1391_automobile(
    as.numeric(state0), as.numeric(phi1), as.numeric(phi2),
    as.numeric(t_end), as.numeric(delta), as.numeric(dt),
    as.numeric(A), as.numeric(K), as.numeric(W), as.numeric(max_curvature)
  )
}

#' RM-1391 Section 9, Example 1: Optimal Feedback Pursuit vs. Collision-Course Extrapolation
#'
#' Reproduces Rufus Isaacs' RM-1391 (pp. 26--28, Figure 1a, 1c, 1d) analysis of
#' planar simple-motion pursuit (\eqn{W > w > 0}):
#' \itemize{
#'   \item \bold{(a)} Optimal saddle play along the line of sight (\eqn{T^* = \|P_0 - E_0\| / (W - w)}).
#'   \item \bold{(c)} Optimal feedback pursuit (P always steers directly toward E's current position)
#'     when E travels along a fixed line \eqn{L} until \code{t_alert} and then flees directly away from P.
#'   \item \bold{(d)} Unwarranted collision-course extrapolation (P steers toward the extrapolated
#'     interception point on \eqn{L} until \code{t_alert}), which captures faster if E never wakes up
#'     but incurs a strictly worse capture time when E wakes up at \code{t_alert} and flees.
#' }
#'
#' @param p0,e0 Initial 2D positions of Pursuer P and Evader E.
#' @param W,w Speeds of P and E (\code{W > w > 0}).
#' @param e_heading Heading angle (radians) of E's naive line \eqn{L}.
#' @param t_alert Time at which E detects P and switches to optimal direct fleeing.
#' @param dt RK4 integration step for the line-of-sight feedback curve.
#' @return A list with optimal value, unalerted/alerted capture times under (c) and (d),
#'   and \code{extrapolation_penalty}.
#' @examples
#' res <- dg_rm1391_example1()
#' str(res)
#' @export
dg_rm1391_example1 <- function(p0 = c(0, 0), e0 = c(-1.5, 4.0), W = 1.0, w = 0.72,
                               e_heading = 0.0, t_alert = 2.0, dt = 0.002) {
  c_dg_rm1391_example1(
    as.numeric(p0), as.numeric(e0), as.numeric(W), as.numeric(w),
    as.numeric(e_heading), as.numeric(t_alert), as.numeric(dt)
  )
}

#' RM-1391 Section 9, Example 2: Equal-Speed Target Guarding via Perpendicular Bisector
#'
#' Reproduces Rufus Isaacs' RM-1391 (pp. 28--30, Figure 2a, 2b, 2c) target-guarding
#' differential game where P and E have equal speed (\eqn{W = w}) and P guards a target
#' region \eqn{C}. The saddle interception point \eqn{D^*} is the point in E's half-plane
#' bounded by the perpendicular bisector of \eqn{PE} nearest to \eqn{C}. Also simulates
#' the progressive penalty when E plays nonoptimally along line \eqn{L} (Figure 2b) and
#' when P plays nonoptimally (Figure 2c).
#'
#' @param p0,e0 Initial 2D positions of P and E.
#' @param c_center 2D center of the guarded target disk \eqn{C}.
#' @param c_radius Radius of the guarded target disk \eqn{C}.
#' @param speed Common speed of P and E.
#' @param nonopt_heading Heading angle (radians) of the nonoptimal line \eqn{L}.
#' @param t_end Duration of the Figure 2(b)/(c) trajectory simulation.
#' @param dt Time step.
#' @return A list with \code{saddle_point}, \code{value}, \code{fig2b_values}, and \code{fig2c_values}.
#' @examples
#' res <- dg_rm1391_example2()
#' res$saddle_point
#' res$value
#' @export
dg_rm1391_example2 <- function(p0 = c(0, 0), e0 = c(0, 4), c_center = c(3, 1),
                               c_radius = 0.5, speed = 1.0, nonopt_heading = 2.2,
                               t_end = 1.5, dt = 0.01) {
  c_dg_rm1391_example2(
    as.numeric(p0), as.numeric(e0), as.numeric(c_center),
    as.numeric(c_radius), as.numeric(speed), as.numeric(nonopt_heading),
    as.numeric(t_end), as.numeric(dt)
  )
}

#' RM-1399 Sections 5 & 8: Karlin K-Strategies, Oscillating Vectograms, and Navigation Transformations
#'
#' Reproduces Rufus Isaacs' RM-1399 (30 Nov 1954) examples illustrating Sam Karlin's
#' K-strategies:
#' \itemize{
#'   \item \bold{Section 5 (pp. 13--15):} Discontinuous vector field \eqn{f = (1, 1)} on \eqn{x_1 \le 0}
#'     and \eqn{(-3, 0)} on \eqn{x_1 > 0}, which has no classical solution on \eqn{x_1 = 0}
#'     but under K-strategies converges to the sliding-mode trajectory \eqn{(0, 3t/4)}.
#'   \item \bold{Example 3 (pp. 26--28, Figure 2):} Triangular vectogram on \eqn{x_1 \le 0} whose
#'     centerline inclination \eqn{\alpha(x_1)} oscillates infinitely often on \eqn{[-L, 0]} so
#'     the optimal tactic switches \eqn{\pm 1} infinitely many times, while the value function
#'     remains smooth (\eqn{V(x_1, x_2) = -x_1}).
#'   \item \bold{Example 4 (p. 28):} Navigation-variable transformation \eqn{\phi' = \phi - x_3}
#'     on \eqn{\dot{x}_1 = \cos(\phi - x_3), \dot{x}_2 = \sin(\phi - x_3), \dot{x}_3 = -1},
#'     terminal payoff \eqn{H = -x_1} at \eqn{x_3 = 0}, comparing the untransformed K-strategy
#'     curvature loss against the exact single-slab optimality of \eqn{\phi'^* = 0}.
#' }
#'
#' @param x1_0,x2_0,x3_0 Initial state coordinates (\code{x3_0 > 0}).
#' @param t_end Horizon for the Section 5 sliding-mode test.
#' @param slabs Number of K-strategy slabs.
#' @return A list of results for RM-1399 Section 5, Example 3, and Example 4.
#' @examples
#' res <- dg_rm1399_examples(slabs = 100L)
#' str(res, max.level = 1)
#' @export
dg_rm1399_examples <- function(x1_0 = 0, x2_0 = 0, x3_0 = 1.5, t_end = 1.0, slabs = 400L) {
  c_dg_rm1399_examples(
    as.numeric(x1_0), as.numeric(x2_0), as.numeric(x3_0),
    as.numeric(t_end), as.integer(slabs)
  )
}
