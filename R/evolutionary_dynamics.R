# Evolutionary dynamics beyond the replicator equation, Nash gaps, Lyapunov functions, and bimatrix equilibria.

.payoff_vector <- function(x, game, ...) {
  if (is.matrix(game)) {
    if (nrow(game) != length(x) || ncol(game) != length(x)) stop("The payoff matrix must be n x n for a state of length n")
    return(as.numeric(game %*% x))
  }
  if (is.function(game)) {
    w <- as.numeric(game(x, ...))
    if (length(w) != length(x)) stop("The fitness function must return one payoff per strategy")
    return(w)
  }
  stop("game must be either a payoff matrix or a function returning a fitness vector")
}

#' Evolutionary Dynamics on the Simplex
#'
#' The mean dynamic of a population game F under four revision protocols (Sandholm 2010, Chapters 5-6):
#' \itemize{
#'   \item "replicator" (Taylor and Jonker 1978): dx_i/dt = x_i (F_i - x.F); imitation, so strategies
#'     that are absent stay absent and every vertex is a rest point;
#'   \item "bnn" (Brown and von Neumann 1950): dx_i/dt = k_i - x_i sum(k), with k_i = max(F_i - x.F, 0)
#'     the excess payoff over the population average;
#'   \item "smith" (Smith 1984): dx_i/dt = sum_j x_j max(F_i - F_j, 0) - x_i sum_j max(F_j - F_i, 0),
#'     pairwise comparison of payoffs;
#'   \item "logit" (Fudenberg and Levine 1998): dx/dt = softmax(F / eta) - x, perturbed best response
#'     with noise level eta.
#' }
#' The rest points of "bnn" and "smith" are exactly the Nash equilibria of F (Nash stationarity); the
#' replicator dynamic also rests at every state whose support earns equal payoffs; the rest points of
#' "logit" are the logit equilibria, which approach Nash equilibria as eta goes to zero.
#'
#' @param x State on the simplex.
#' @param game Square payoff matrix A (F(x) = A x) or a function F(x) returning the payoff vector.
#' @param dynamic One of "replicator", "bnn", "smith", "logit".
#' @param eta Noise level of the logit dynamic (> 0).
#' @param ... Additional arguments passed to `game` when it is a function.
#' @return Numeric vector dx/dt, summing to zero.
#' @references Sandholm, W. H. (2010). Population Games and Evolutionary Dynamics. MIT Press.
#'   Taylor, P. D., and Jonker, L. B. (1978). Evolutionarily stable strategies and game dynamics.
#'   Mathematical Biosciences 40, 145-156. Brown, G. W., and von Neumann, J. (1950). Solutions of games by
#'   differential equations. In Contributions to the Theory of Games I, 73-79. Smith, M. J. (1984). The
#'   stability of a dynamic model of traffic assignment. Transportation Science 18, 245-252.
#'   Fudenberg, D., and Levine, D. K. (1998). The Theory of Learning in Games. MIT Press.
#' @examples
#' A <- matrix(c(0, -1, 1, 1, 0, -1, -1, 1, 0), 3, byrow = TRUE)  # rock-paper-scissors
#' x <- c(0.5, 0.3, 0.2)
#' evolutionary_deriv(x, A, dynamic = "smith")
#' evolutionary_deriv(x, A, dynamic = "logit", eta = 0.2)
#' @export
evolutionary_deriv <- function(x, game, dynamic = c("replicator", "bnn", "smith", "logit"), eta = 0.1, ...) {
  dynamic <- match.arg(dynamic)
  x <- as.numeric(x)
  Fx <- .payoff_vector(x, game, ...)
  switch(dynamic,
    replicator = x * (Fx - sum(x * Fx)),
    bnn = { k <- pmax(Fx - sum(x * Fx), 0); k - x * sum(k) },
    smith = {
      gain <- pmax(outer(Fx, Fx, "-"), 0)                 # gain[i, j] = max(F_i - F_j, 0)
      as.numeric(gain %*% x) - x * colSums(gain)
    },
    logit = {
      if (!is.numeric(eta) || length(eta) != 1 || eta <= 0) stop("eta must be one positive number")
      z <- (Fx - max(Fx)) / eta
      exp(z) / sum(exp(z)) - x
    })
}

#' Adaptive Trajectory of an Evolutionary Dynamic
#'
#' Integrates [evolutionary_deriv()] from x0 with the Cash-Karp 5(4) pair and step-size control of
#' [adaptive_replicator_trajectory()].
#'
#' @param x0 Initial state on the simplex.
#' @param game Payoff matrix or fitness function.
#' @param dynamic One of "replicator", "bnn", "smith", "logit".
#' @param t_max Maximum integration time.
#' @param eta Noise level of the logit dynamic.
#' @param atol Absolute error tolerance.
#' @param rtol Relative error tolerance.
#' @param dt_init Initial step size.
#' @param max_steps Upper bound on the number of steps.
#' @return A data.frame with columns step, time, dt, the states p1..pn, speed, and 2D coordinates when n = 3.
#' @examples
#' A <- matrix(c(0, -1, 1, 1, 0, -1, -1, 1, 0), 3, byrow = TRUE)  # rock-paper-scissors
#' traj <- evolutionary_trajectory(c(0.5, 0.3, 0.2), A, dynamic = "bnn", t_max = 5)
#' tail(traj[, c("time", "p1", "p2", "p3")], 2)
#' @export
evolutionary_trajectory <- function(x0, game, dynamic = c("replicator", "bnn", "smith", "logit"), t_max = 50,
                                    eta = 0.1, atol = 1e-8, rtol = 1e-6, dt_init = 0.01, max_steps = 20000) {
  dynamic <- match.arg(dynamic)
  .adaptive_simplex_trajectory(x0, function(state) evolutionary_deriv(state, game, dynamic, eta),
                               t_max, atol, rtol, dt_init, max_steps)
}

#' Nash Gap of a Population State
#'
#' max_i F_i(x) - x.F(x): what the best pure strategy earns over the population average. It is zero
#' exactly at the Nash equilibria of the population game and positive elsewhere.
#'
#' @param x State on the simplex.
#' @param game Payoff matrix or fitness function.
#' @param ... Additional arguments passed to `game` when it is a function.
#' @return The gap, a nonnegative number.
#' @examples
#' A <- matrix(c(0, -1, 1, 1, 0, -1, -1, 1, 0), 3, byrow = TRUE)  # rock-paper-scissors
#' nash_gap(rep(1/3, 3), A)         # the barycentre is the Nash equilibrium
#' nash_gap(c(0.5, 0.3, 0.2), A)
#' @export
nash_gap <- function(x, game, ...) {
  x <- as.numeric(x)
  Fx <- .payoff_vector(x, game, ...)
  max(Fx) - sum(x * Fx)
}

#' Relative-Entropy Lyapunov Function of the Replicator Dynamic
#'
#' H(x) = sum over the support of x_star of x_star_i log(x_star_i / x_i), the Kullback-Leibler
#' divergence of the state from x_star. Along replicator trajectories dH/dt = -(x_star - x).F(x), so H
#' decreases strictly near an evolutionarily stable state (Hofbauer, Schuster and Sigmund 1979;
#' Zeeman 1980) and is a constant of motion around the interior equilibrium of a zero-sum game. Its
#' drift along a computed trajectory is therefore a direct measure of integration error in zero-sum games.
#'
#' @param x State on the simplex, or a matrix with one state per row.
#' @param x_star Reference state on the simplex.
#' @return H(x) for each state; Inf when x lacks a strategy in the support of x_star.
#' @references Hofbauer, J., Schuster, P., and Sigmund, K. (1979). A note on evolutionary stable
#'   strategies and game dynamics. Journal of Theoretical Biology 81, 609-612. Zeeman, E. C. (1980).
#'   Population dynamics from game theory. In Global Theory of Dynamical Systems, 471-497.
#' @examples
#' replicator_lyapunov(c(0.5, 0.3, 0.2), x_star = rep(1/3, 3))
#' @export
replicator_lyapunov <- function(x, x_star) {
  x_star <- as.numeric(x_star)
  X <- if (is.matrix(x)) x else matrix(as.numeric(x), nrow = 1)
  if (ncol(X) != length(x_star)) stop("x and x_star must have the same number of strategies")
  sup <- x_star > 0
  apply(X, 1, function(r) if (any(r[sup] <= 0)) Inf else sum(x_star[sup] * log(x_star[sup] / r[sup])))
}

#' Nash Equilibria of a Bimatrix Game by Support Enumeration
#'
#' Enumerates pairs of equal-sized supports, solves the indifference conditions on each, and keeps the
#' solutions that are probability vectors and mutual best responses. In a nondegenerate game every
#' equilibrium has supports of equal size, so the enumeration is complete and returns all of them (an
#' odd number, Lemke and Howson 1964; Wilson 1971). In a degenerate game it returns the equilibria
#' with equal-sized supports on which the indifference system is nonsingular, which are the extreme
#' points of the equilibrium components reachable this way, and `nondegenerate` is FALSE when a
#' singular support system or an equilibrium with extra best responses is met.
#'
#' @param A Payoff matrix of the row player (m x n).
#' @param B Payoff matrix of the column player (m x n); default -A, the zero-sum game.
#' @param tol Tolerance for nonnegativity and best-response checks.
#' @return A list with `equilibria` (each a list of `row_strategy`, `col_strategy`, `row_payoff`,
#'   `col_payoff`), `n_equilibria` and `nondegenerate`.
#' @references Nash, J. (1951). Non-cooperative games. Annals of Mathematics 54, 286-295.
#'   Lemke, C. E., and Howson, J. T. (1964). Equilibrium points of bimatrix games. SIAM Journal on
#'   Applied Mathematics 12, 413-423. von Stengel, B. (2007). Equilibrium computation for two-player
#'   games in strategic and extensive form. In Algorithmic Game Theory, 53-78.
#' @examples
#' # Battle of the sexes: two pure equilibria and one mixed
#' A <- matrix(c(2, 0, 0, 1), 2, byrow = TRUE)
#' B <- matrix(c(1, 0, 0, 2), 2, byrow = TRUE)
#' eq <- bimatrix_nash(A, B)
#' eq$n_equilibria
#' eq$equilibria[[eq$n_equilibria]]$row_strategy
#' @export
bimatrix_nash <- function(A, B = -A, tol = 1e-9) {
  A <- as.matrix(A); B <- as.matrix(B)
  if (!identical(dim(A), dim(B))) stop("A and B must have the same dimensions")
  m <- nrow(A); n <- ncol(A)
  if (m > 12 || n > 12) stop("Support enumeration is exponential; at most 12 strategies per player")
  scale <- max(1, max(abs(A)), max(abs(B)))
  eq <- list(); nondegenerate <- TRUE
  solve_indiff <- function(M) {
    # weights p >= 0 on k strategies making the opponent's k supported strategies earn the same u
    k <- nrow(M)
    S <- rbind(cbind(M, -1), c(rep(1, k), 0))
    if (rcond(S) < 1e-12) return(NULL)
    solve(S, c(rep(0, k), 1))
  }
  for (k in seq_len(min(m, n))) {
    rows <- utils::combn(m, k, simplify = FALSE); cols <- utils::combn(n, k, simplify = FALSE)
    for (I in rows) for (J in cols) {
      sy <- solve_indiff(A[I, J, drop = FALSE])           # y on J: rows in I indifferent
      sx <- solve_indiff(t(B[I, J, drop = FALSE]))        # x on I: columns in J indifferent
      if (is.null(sy) || is.null(sx)) { nondegenerate <- FALSE; next }
      y <- numeric(n); y[J] <- sy[seq_len(k)]; x <- numeric(m); x[I] <- sx[seq_len(k)]
      if (any(x < -tol) || any(y < -tol)) next
      if (any(x[I] <= tol) || any(y[J] <= tol)) next      # the support is smaller: found at that size
      x <- pmax(x, 0); y <- pmax(y, 0); x <- x / sum(x); y <- y / sum(y)
      u <- as.numeric(A %*% y); w <- as.numeric(t(B) %*% x)
      if (max(u) - sum(x * u) > tol * scale || max(w) - sum(y * w) > tol * scale) next
      if (sum(u >= max(u) - tol * scale) > k || sum(w >= max(w) - tol * scale) > k) nondegenerate <- FALSE
      eq[[length(eq) + 1]] <- list(row_strategy = x, col_strategy = y, row_payoff = sum(x * u), col_payoff = sum(y * w))
    }
  }
  list(equilibria = eq, n_equilibria = length(eq), nondegenerate = nondegenerate)
}
