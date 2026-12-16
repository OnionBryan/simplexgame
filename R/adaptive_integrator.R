# High-Precision Adaptive ODE Integration and Replicator-Mutator Dynamics
#
# Embedded Cash-Karp Runge-Kutta 5(4) with adaptive step size control,
# local truncation error estimation, and the Page-Nowak Replicator-Mutator model.

#' Embedded Runge-Kutta Cash-Karp 5(4) Single Step
#'
#' Evaluates 6-stage Cash-Karp Butcher tableau to compute both 4th and 5th order
#' solutions and estimate local truncation error.
#'
#' @param x State on the simplex.
#' @param dt Candidate time step.
#' @param deriv_fn Derivative function taking (x).
#' @return A list with `x5` (5th order), `x4` (4th order), `err` (embedded error estimate) and
#'   `left_simplex`: TRUE when an intermediate stage left the simplex and was projected back,
#'   which voids the tableau's order conditions (the adaptive driver rejects such steps).
#' @examples
#' A <- matrix(c(0, -1, 1, 1, 0, -1, -1, 1, 0), 3, byrow = TRUE)  # rock-paper-scissors
#' step <- cash_karp_step(c(0.5, 0.3, 0.2), dt = 0.05,
#'                        deriv_fn = function(x) replicator_deriv(x, A))
#' step$x5                # fifth-order state
#' max(abs(step$err))     # embedded error estimate
#' @export
cash_karp_step <- function(x, dt, deriv_fn) {
  # Cash-Karp coefficients
  a2 <- 1/5; b21 <- 1/5
  a3 <- 3/10; b31 <- 3/40; b32 <- 9/40
  a4 <- 3/5; b41 <- 3/10; b42 <- -9/10; b43 <- 6/5
  a5 <- 1; b51 <- -11/54; b52 <- 5/2; b53 <- -70/27; b54 <- 35/27
  a6 <- 7/8; b61 <- 1631/55296; b62 <- 175/512; b63 <- 575/13824; b64 <- 44275/110592; b65 <- 253/4096

  c1 <- 37/378; c3 <- 250/621; c4 <- 125/594; c6 <- 512/1771
  c1s <- 2825/27648; c3s <- 18575/48384; c4s <- 13525/55296; c5s <- 277/14336; c6s <- 1/4

  # Stages sum to 1 (the derivative sums to 0); project only a stage that goes negative
  left_simplex <- FALSE
  stage <- function(y) {
    if (min(y) < -1e-12) {
      left_simplex <<- TRUE
      return(project_to_simplex(y))
    }
    y
  }
  k1 <- deriv_fn(x)
  k2 <- deriv_fn(stage(x + dt * (b21 * k1)))
  k3 <- deriv_fn(stage(x + dt * (b31 * k1 + b32 * k2)))
  k4 <- deriv_fn(stage(x + dt * (b41 * k1 + b42 * k2 + b43 * k3)))
  k5 <- deriv_fn(stage(x + dt * (b51 * k1 + b52 * k2 + b53 * k3 + b54 * k4)))
  k6 <- deriv_fn(stage(x + dt * (b61 * k1 + b62 * k2 + b63 * k3 + b64 * k4 + b65 * k5)))

  # 5th order solution
  x5 <- x + dt * (c1 * k1 + c3 * k3 + c4 * k4 + c6 * k6)
  # 4th order solution
  x4 <- x + dt * (c1s * k1 + c3s * k3 + c4s * k4 + c5s * k5 + c6s * k6)

  err <- dt * ((c1 - c1s) * k1 + (c3 - c3s) * k3 + (c4 - c4s) * k4 - c5s * k5 + (c6 - c6s) * k6)

  return(list(
    x5 = x5,
    x4 = x4,
    err = err,
    left_simplex = left_simplex
  ))
}

#' Adaptive Step-Size Replicator Dynamics Trajectory
#'
#' Integrates the replicator dynamics with the Cash-Karp 5(4) pair, choosing each step so that the
#' estimated local error stays within `atol + rtol * |x|`. Steps shrink where the state changes fast or
#' a stage would leave the simplex, and grow along slow stretches. The method is explicit, so a stiff
#' game costs many small steps; a warning is given when `max_steps` ends the run before `t_max`.
#'
#' @param x0 Initial state on the simplex.
#' @param game Payoff matrix or fitness function.
#' @param t_max Maximum integration time.
#' @param atol Absolute error tolerance (default 1e-8).
#' @param rtol Relative error tolerance (default 1e-6).
#' @param dt_init Initial step size (default 0.01).
#' @param max_steps Upper bound on the number of attempted steps (default 20000).
#' @return A data.frame with columns: step, time, dt, states (p1..pn), speed, and 2D coordinates.
#' @examples
#' A <- matrix(c(0, -1, 1, 1, 0, -1, -1, 1, 0), 3, byrow = TRUE)  # rock-paper-scissors
#' traj <- adaptive_replicator_trajectory(c(0.5, 0.3, 0.2), A, t_max = 5)
#' tail(traj[, c("time", "dt", "p1", "p2", "p3")], 3)
#' @export
adaptive_replicator_trajectory <- function(x0, game, t_max = 50, atol = 1e-8, rtol = 1e-6,
                                           dt_init = 0.01, max_steps = 20000) {
  .adaptive_simplex_trajectory(x0, function(state) replicator_deriv(state, game), t_max, atol, rtol, dt_init, max_steps)
}

# Cash-Karp 5(4) with step-size control for any vector field tangent to the simplex (derivatives sum to zero).
.adaptive_simplex_trajectory <- function(x0, deriv_fn, t_max = 50, atol = 1e-8, rtol = 1e-6,
                                         dt_init = 0.01, max_steps = 20000) {
  x <- project_to_simplex(x0)
  n <- length(x)
  t <- 0.0
  dt <- dt_init

  # Preallocate storage
  records <- vector("list", 1000)
  rec_idx <- 1

  spd <- sqrt(sum(deriv_fn(x)^2))
  records[[rec_idx]] <- list(step = 0, time = 0.0, dt = dt, x = x, speed = spd)
  rec_idx <- rec_idx + 1

  step_count <- 0

  while (t < t_max && step_count < max_steps) {
    step_count <- step_count + 1

    # Clamp dt to not overshoot t_max
    if (t + dt > t_max) dt <- t_max - t

    # Compute Cash-Karp step
    ck <- cash_karp_step(x, dt, deriv_fn)

    # Scaled error norm
    scale <- atol + pmax(abs(x), abs(ck$x5)) * rtol
    err_ratio <- max(abs(ck$err) / scale)

    if (isTRUE(ck$left_simplex)) {
      # A stage left the simplex: the error estimate is not valid, so retry smaller
      dt <- dt * 0.5
    } else if (err_ratio <= 1.0) {
      # Step accepted
      t <- t + dt
      x <- project_to_simplex(ck$x5)
      spd <- sqrt(sum(deriv_fn(x)^2))

      records[[rec_idx]] <- list(step = step_count, time = t, dt = dt, x = x, speed = spd)
      rec_idx <- rec_idx + 1

      # Check convergence to fixed point
      if (spd < atol && step_count > 10) break

      # Compute optimal next step size
      fac <- 0.9 * (1.0 / max(err_ratio, 1e-10))^0.2
      fac <- min(5.0, max(0.2, fac))
      dt <- dt * fac
    } else {
      # Step rejected: shrink dt and retry
      fac <- 0.9 * (1.0 / err_ratio)^0.25
      fac <- min(0.5, max(0.1, fac))
      dt <- dt * fac
    }

    # Floor dt to prevent infinite loop
    if (dt < 1e-12) {
      warning("Adaptive step size below 1e-12; terminating integration")
      break
    }
  }

  if (step_count >= max_steps && t < t_max && spd >= atol) {
    warning("max_steps = ", max_steps, " reached at time ", signif(t, 6), " of ", t_max, "; the trajectory is incomplete",
            call. = FALSE)
  }

  valid_recs <- records[1:(rec_idx - 1)]
  n_rows <- length(valid_recs)

  mat_out <- matrix(0, nrow = n_rows, ncol = n + 4)
  colnames(mat_out) <- c("step", "time", "dt", paste0("p", seq_len(n)), "speed")

  for (i in seq_len(n_rows)) {
    r <- valid_recs[[i]]
    mat_out[i, ] <- c(r$step, r$time, r$dt, r$x, r$speed)
  }

  df <- as.data.frame(mat_out)

  # If exactly 3 strategies, compute Cartesian 2D projection
  if (n == 3) {
    p_mat <- as.matrix(df[, c("p1", "p2", "p3")])
    coords_2d <- simplex_project_2d(p_mat)
    df$x_2d <- coords_2d[, 1]
    df$y_2d <- coords_2d[, 2]
  }

  return(df)
}

#' Replicator-Mutator Dynamics Derivatives (Page & Nowak 2002)
#'
#' Evaluates dx_i/dt = sum_\{j\} (x_j * w_j(x) * Q_\{ji\}) - x_i * w_bar(x)
#' where Q is a row-stochastic mutation transition matrix (sum_i Q_\{ji\} == 1).
#'
#' @param x State vector on simplex.
#' @param game Payoff matrix A or fitness function.
#' @param Q Mutation probability matrix (dim n x n) where `Q[j, i]` is the probability that type j mutates into type i.
#' @return Numeric derivative vector dx/dt.
#' @examples
#' A <- diag(3)                           # coordination game
#' Q <- matrix(0.05, 3, 3); diag(Q) <- 0.9  # 10 percent of offspring mutate
#' replicator_mutator_deriv(c(0.5, 0.3, 0.2), A, Q)
#' @export
replicator_mutator_deriv <- function(x, game, Q) {
  x <- as.numeric(x)
  n <- length(x)

  if (is.matrix(game)) {
    w <- as.numeric(game %*% x)
  } else {
    w <- as.numeric(game(x))
  }

  w_bar <- sum(x * w)

  # Effective mutated birth rate: (Q^T %*% (x * w))_i
  xw <- x * w
  mutated_growth <- as.numeric(t(Q) %*% xw)

  dxdt <- mutated_growth - x * w_bar
  return(dxdt)
}
