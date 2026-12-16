# Continuous and Discrete Replicator Dynamics
#
# 4th-order Runge-Kutta (RK4) integration on simplices with boundary
# projection, vector field evaluations, and trajectory generation.

#' Compute Replicator Dynamics Derivatives
#'
#' Evaluates dx_i/dt = x_i * (w_i(x) - w_bar(x))
#'
#' @param x Numeric state vector on simplex (sum(x) == 1, x >= 0).
#' @param game Either a square payoff matrix A (dim n x n), or a function(x) returning fitness vector w of length n.
#' @param ... Additional arguments passed to game if it is a function.
#' @return Numeric vector of derivatives dx/dt.
#' @examples
#' A <- matrix(c(0, -1, 1, 1, 0, -1, -1, 1, 0), nrow = 3, byrow = TRUE)
#' replicator_deriv(c(0.5, 0.3, 0.2), A)
#' @export
replicator_deriv <- function(x, game, ...) {
  if (is.matrix(game)) {
    w <- as.numeric(game %*% x)
  } else if (is.function(game)) {
    w <- as.numeric(game(x, ...))
  } else {
    stop("game must be either a payoff matrix or a function returning a fitness vector")
  }

  w_bar <- sum(x * w)
  dxdt <- x * (w - w_bar)
  return(dxdt)
}

#' Runge-Kutta 4th Order Single Step for Replicator Dynamics
#'
#' @param x Numeric vector on simplex.
#' @param dt Step size (time increment).
#' @param game Payoff matrix or fitness function.
#' @param ... Extra arguments to game.
#' @return Updated state vector on simplex.
#' @examples
#' A <- matrix(c(0, -1, 1, 1, 0, -1, -1, 1, 0), 3, byrow = TRUE)  # rock-paper-scissors
#' rk4_step(c(0.5, 0.3, 0.2), dt = 0.01, game = A)
#' @export
rk4_step <- function(x, dt, game, ...) {
  n <- length(x)
  k1 <- replicator_deriv(x, game, ...)
  
  x2 <- project_to_simplex(x + 0.5 * dt * k1)
  k2 <- replicator_deriv(x2, game, ...)
  
  x3 <- project_to_simplex(x + 0.5 * dt * k2)
  k3 <- replicator_deriv(x3, game, ...)
  
  x4 <- project_to_simplex(x + dt * k3)
  k4 <- replicator_deriv(x4, game, ...)
  
  x_next <- x + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
  x_next <- project_to_simplex(x_next)
  return(x_next)
}

#' Simulate Continuous Replicator Trajectory
#'
#' Numerically integrates the replicator system from initial condition x0
#' until t_max or convergence.
#'
#' @param x0 Initial state vector on the simplex.
#' @param game Payoff matrix or fitness function.
#' @param t_max Maximum simulation time (default 50).
#' @param dt Integration step size (default 0.02).
#' @param tol Convergence tolerance: stops if ||dx/dt|| < tol (default 1e-6).
#' @param ... Additional arguments passed to game.
#' @return A data.frame with one row per step: `step`, `time`, the state `p1`, ..., `pn`, `speed` (the
#'   norm of dx/dt at that state) and, for three strategies, the plotting coordinates `x_2d` and `y_2d`.
#' @examples
#' A <- matrix(c(-1, 2, 0, 1), nrow = 2, byrow = TRUE)
#' tr <- replicator_trajectory(c(0.8, 0.2), A, t_max = 10, dt = 0.05)
#' tail(tr, 3)
#' @export
replicator_trajectory <- function(x0, game, t_max = 50, dt = 0.02, tol = 1e-6, ...) {
  x <- project_to_simplex(x0)
  n <- length(x)
  steps <- ceiling(t_max / dt)

  mat_out <- matrix(0, nrow = steps + 1, ncol = n + 3)
  colnames(mat_out) <- c("step", "time", paste0("p", seq_len(n)), "speed")

  speed <- sqrt(sum(replicator_deriv(x, game, ...)^2))
  mat_out[1, ] <- c(0, 0, x, speed)

  for (s in seq_len(steps)) {
    if (speed < tol && s > 5) {
      mat_out <- mat_out[seq_len(s), , drop = FALSE]
      break
    }

    x <- rk4_step(x, dt, game, ...)
    speed <- sqrt(sum(replicator_deriv(x, game, ...)^2))
    mat_out[s + 1, ] <- c(s, s * dt, x, speed)
  }

  df <- as.data.frame(mat_out)

  # If exactly 3 strategies, compute Cartesian equilateral projections
  if (n == 3) {
    p_mat <- as.matrix(df[, c("p1", "p2", "p3")])
    coords_2d <- simplex_project_2d(p_mat)
    df$x_2d <- coords_2d[, 1]
    df$y_2d <- coords_2d[, 2]
  }

  return(df)
}

#' Generate Simplex Vector Field Grid
#'
#' Computes directional derivatives and projected velocity vectors across an
#' equilateral ternary simplex grid.
#'
#' @param game Payoff matrix or fitness function.
#' @param n_grid Number of divisions along each simplex edge (default 30).
#' @param ... Extra arguments passed to game.
#' @return A data.frame with grid points (p1, p2, p3), projected (x, y),
#'         projected velocity derivatives (dx_2d, dy_2d), and speed.
#' @examples
#' A <- matrix(c(0, -1, 1, 1, 0, -1, -1, 1, 0), 3, byrow = TRUE)  # rock-paper-scissors
#' vf <- simplex_vector_field(A, n_grid = 10)
#' head(vf, 3)
#' @export
simplex_vector_field <- function(game, n_grid = 30, ...) {
  pts <- list()
  idx <- 1

  for (i in 0:n_grid) {
    for (j in 0:(n_grid - i)) {
      p2 <- i / n_grid
      p3 <- j / n_grid
      p1 <- 1 - p2 - p3
      if (p1 < -1e-9) next
      p1 <- max(0, p1)

      pts[[idx]] <- c(p1 = p1, p2 = p2, p3 = p3)
      idx <- idx + 1
    }
  }

  mat_pts <- do.call(rbind, pts)
  n_pts <- nrow(mat_pts)

  res <- matrix(0, nrow = n_pts, ncol = 9)
  colnames(res) <- c("p1", "p2", "p3", "x_2d", "y_2d", "dx_2d", "dy_2d", "speed_simplex", "speed_2d")

  for (k in seq_len(n_pts)) {
    p <- mat_pts[k, ]
    dp <- replicator_deriv(p, game, ...)
    speed_simplex <- sqrt(sum(dp^2))

    # Projected position in 2D
    pos_2d <- simplex_project_2d(p)

    # Projected velocity vector:
    # Since X = p2 + 0.5 * p3, dX/dt = dp2 + 0.5 * dp3
    # Since Y = (sqrt(3)/2) * p3, dY/dt = (sqrt(3)/2) * dp3
    dx_2d <- dp[2] + 0.5 * dp[3]
    dy_2d <- (sqrt(3) / 2) * dp[3]
    speed_2d <- sqrt(dx_2d^2 + dy_2d^2)

    res[k, ] <- c(p[1], p[2], p[3], pos_2d[1], pos_2d[2], dx_2d, dy_2d, speed_simplex, speed_2d)
  }

  return(as.data.frame(res))
}

#' Discrete Generational Replicator Step
#'
#' Evaluates discrete-time replicator update: x_i(t+1) = x_i(t) * w_i(x) / w_bar(x)
#'
#' @param x State vector on the simplex.
#' @param game Payoff matrix or fitness function.
#' @param ... Additional arguments passed to game.
#' @return Updated state vector on simplex.
#' @examples
#' A <- matrix(c(1, 2, 0, 0, 1, 2, 2, 0, 1), 3, byrow = TRUE)
#' discrete_replicator_step(c(0.5, 0.3, 0.2), A)
#' @export
discrete_replicator_step <- function(x, game, ...) {
  if (is.matrix(game)) {
    w <- as.numeric(game %*% x)
  } else {
    w <- as.numeric(game(x, ...))
  }
  w_bar <- sum(x * w)
  if (w_bar <= 0) {
    stop("Mean fitness is <= 0; discrete replicator dynamic undefined")
  }
  x_next <- (x * w) / w_bar
  return(project_to_simplex(x_next))
}
