# Minimax Solvers for Continuous and Matrix Zero-Sum Games
#
# Implementation of:
# 1. Exact Zero-Sum Matrix Game Minimax Solver via compiled C++ Simplex Tableau LP
#    with Bland's rule.
# 2. Ky Fan Minimax Bilinear Saddle-Point Solver via Korpelevich Extragradient Method.
# 3. Regret-Matching Self-Play (Hart & Mas-Colell 2000).

#' Ky Fan Minimax Saddle-Point Solver (Exact LP & Korpelevich Extragradient)
#'
#' Solves the continuous bilinear saddle-point minimax problem:
#' \eqn{\min_{x \in \Delta_n} \max_{y \in \Delta_m} [ x^T A y + c^T x - b^T y ]}
#' over probability simplices \eqn{\Delta_n} and \eqn{\Delta_m}. Supports exact linear programming
#' simplex tableau ("exact"), native compiled C++ ("native"), and pure R extragradient ("r").
#'
#' @param A Bilinear payoff matrix (n x m).
#' @param c Linear cost vector for row minimizer x (length n, default 0).
#' @param b Linear payoff vector for column maximizer y (length m, default 0).
#' @param max_iter Maximum iterations for iterative engines (default 10000).
#' @param tol Convergence tolerance on strategy updates (default 1e-6).
#' @param engine Execution engine: "exact" (LP simplex tableau), "native" (compiled C++), or "r".
#' @return An S3 object of class `zerosum_solution` with optimal strategies and value.
#' @examples
#' # Matching Pennies: value 0, uniform equilibrium
#' A <- matrix(c(1, -1, -1, 1), nrow = 2, byrow = TRUE)
#' ky_fan_minimax(A)
#' @export
ky_fan_minimax <- function(A, c = NULL, b = NULL, max_iter = 10000, tol = 1e-6,
                           engine = c("exact", "native", "r")) {
  engine <- match.arg(engine)
  A <- as.matrix(A)
  n <- nrow(A)
  m <- ncol(A)

  if (is.null(c)) c <- rep(0.0, n)
  if (is.null(b)) b <- rep(0.0, m)
  c <- as.numeric(c)
  b <- as.numeric(b)

  if (engine == "exact") {
    M <- matrix(0.0, nrow = n, ncol = m)
    for (i in seq_len(n)) {
      for (j in seq_len(m)) {
        M[i, j] <- A[i, j] + c[i] - b[j]
      }
    }
    sol <- solve_zerosum_matrix(t(M))
    out <- list(
      row_strategy = sol$col_strategy,
      col_strategy = sol$row_strategy,
      value = sol$value,
      iterations = sol$iterations,
      engine = "exact_lp"
    )
    class(out) <- "zerosum_solution"
    return(out)
  }

  if (engine == "native") {
    res <- c_ky_fan_extragradient(A, c, b, max_iter, tol)
    out <- list(
      row_strategy = res$x,
      col_strategy = res$y,
      value = res$value,
      iterations = max_iter,
      engine = "native_cpp"
    )
    class(out) <- "zerosum_solution"
    return(out)
  }

  x <- rep(1 / n, n)
  y <- rep(1 / m, m)

  L <- max(abs(A))
  step <- if (L > 0) (0.5 / L) else 1.0

  actual_iters <- 0

  for (iter in seq_len(max_iter)) {
    actual_iters <- iter

    grad_x <- as.numeric(A %*% y) + c
    grad_y <- as.numeric(t(A) %*% x) - b

    x_bar <- project_to_simplex(x - step * grad_x)
    y_bar <- project_to_simplex(y + step * grad_y)

    grad_x_bar <- as.numeric(A %*% y_bar) + c
    grad_y_bar <- as.numeric(t(A) %*% x_bar) - b

    x_new <- project_to_simplex(x - step * grad_x_bar)
    y_new <- project_to_simplex(y + step * grad_y_bar)

    diff <- sum(abs(x_new - x)) + sum(abs(y_new - y))
    x <- x_new
    y <- y_new

    if (diff < tol && iter > 10) break
  }

  game_val <- as.numeric(t(x) %*% A %*% y + sum(c * x) - sum(b * y))

  out <- list(
    row_strategy = x,
    col_strategy = y,
    value = game_val,
    iterations = actual_iters,
    engine = "pure_r"
  )
  class(out) <- "zerosum_solution"
  return(out)
}

#' Regret-Matching Self-Play for Zero-Sum Games (Hart & Mas-Colell 2000)
#'
#' Simulates discrete no-regret learning dynamics where both players track
#' cumulative counterfactual regrets and play proportionally to positive regret.
#' Time-averaged empirical strategy distributions strictly converge to the minimax equilibrium.
#'
#' @param payoff Payoff matrix for row player (n x m).
#' @param iters Number of self-play iterations (default 25000).
#' @param engine Execution engine: "native" (compiled C++) or "r".
#' @return An S3 object of class `zerosum_solution`.
#' @examples
#' A <- matrix(c(0, -1, 1, 1, 0, -1, -1, 1, 0), 3, byrow = TRUE)  # rock-paper-scissors
#' # Average play approaches the uniform mixed strategy and the value 0
#' regret_matching_zerosum(A, iters = 5000)
#' @export
regret_matching_zerosum <- function(payoff, iters = 25000, engine = c("native", "r")) {
  engine <- match.arg(engine)
  A <- as.matrix(payoff)
  if (any(!is.finite(A))) stop("payoff matrix has a non-finite entry")
  if (!is.finite(iters) || iters < 1) stop("iters must be a positive integer")
  iters <- as.integer(iters)

  if (engine == "native") {
    res <- c_gt_regret_matching(A, iters)
    out <- list(
      row_strategy = res$row_strategy,
      col_strategy = res$col_strategy,
      value = res$value,
      iterations = iters,
      engine = "native_cpp"
    )
    class(out) <- "zerosum_solution"
    return(out)
  }

  m <- nrow(A)
  n <- ncol(A)

  row_regret <- rep(0.0, m)
  col_regret <- rep(0.0, n)
  row_sum <- rep(0.0, m)
  col_sum <- rep(0.0, n)

  rm_strategy <- function(regret) {
    pos <- pmax(regret, 0.0)
    s <- sum(pos)
    if (s <= 1e-12) rep(1 / length(regret), length(regret)) else pos / s
  }

  for (t in seq_len(iters)) {
    rs <- rm_strategy(row_regret)
    cs <- rm_strategy(col_regret)

    row_sum <- row_sum + rs
    col_sum <- col_sum + cs

    row_util <- as.numeric(A %*% cs)
    row_ev <- sum(rs * row_util)
    row_regret <- row_regret + (row_util - row_ev)

    col_util <- as.numeric(-t(A) %*% rs)
    col_ev <- sum(cs * col_util)
    col_regret <- col_regret + (col_util - col_ev)
  }

  opt_row <- row_sum / sum(row_sum)
  opt_col <- col_sum / sum(col_sum)
  val <- as.numeric(t(opt_row) %*% A %*% opt_col)

  out <- list(
    row_strategy = opt_row,
    col_strategy = opt_col,
    value = val,
    iterations = iters,
    engine = "pure_r"
  )
  class(out) <- "zerosum_solution"
  return(out)
}

#' Exact Zero-Sum Matrix Game Minimax Solver (Native C++ Linear Programming)
#'
#' Solves two-player zero-sum matrix games by formulating von Neumann's minimax
#' theorem as a linear program using Bland's anti-cycling rule.
#'
#' @param payoff Payoff matrix for row player (m x n).
#' @return An S3 object of class `zerosum_solution` with optimal strategies and value.
#' @examples
#' # Matching Pennies: value 0, uniform equilibrium
#' A <- matrix(c(1, -1, -1, 1), nrow = 2, byrow = TRUE)
#' solve_zerosum_matrix(A)
#' @export
solve_zerosum_matrix <- function(payoff) {
  res <- c_gt_solve_zerosum(as.matrix(payoff))
  out <- list(
    row_strategy = res$row_strategy,
    col_strategy = res$col_strategy,
    value = res$value,
    iterations = res$iterations,
    engine = "native_lp_simplex"
  )
  class(out) <- "zerosum_solution"
  return(out)
}
