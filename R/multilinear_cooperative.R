# Multilinear Extensions, Banzhaf Power Indices, and Least-Core Solutions
#
# Continuous calculus for cooperative games via Owen's Multilinear Extension,
# Penrose-Banzhaf voting power indices, and Least-Core minimal subsidy solvers.

#' Penrose-Banzhaf Power Index
#'
#' Computes the non-normalized and normalized Banzhaf power index:
#' beta_i = (1 / 2^\{n-1\}) * sum_\{S subset N \\ \{i\}\} (v(S u \{i\}) - v(S))
#'
#' @param v Characteristic vector of length 2^n or function v(S).
#' @param n Number of players.
#' @param player_names Character vector of length n.
#' @return A list with raw Banzhaf indices and normalized Banzhaf shares.
#' @examples
#' v <- weighted_voting_game(quota = 3, weights = c(2, 1, 1))
#' game_banzhaf(v)
#' @export
game_banzhaf <- function(v, n = NULL, player_names = NULL) {
  if (is.function(v)) {
    if (is.null(n) || n <= 0) stop("n must be specified when v is a function")
    .check_exact_n(n)
    total_coalitions <- bitwShiftL(1, n)
    v_vec <- numeric(total_coalitions)
    for (mask in 0:(total_coalitions - 1)) {
      players <- which(as.logical(intToBits(mask)[seq_len(n)]))
      v_vec[mask + 1] <- v(players)
    }
  } else if (is.numeric(v)) {
    total_coalitions <- length(v)
    n <- round(log2(total_coalitions))
    if (2^n != total_coalitions) stop("Length of numeric characteristic vector v must be exactly 2^n")
    .check_exact_n(n)
    v_vec <- v
  } else {
    stop("Invalid v specification")
  }

  if (is.null(player_names)) player_names <- paste0("Player_", seq_len(n))

  raw_beta <- numeric(n)
  names(raw_beta) <- player_names
  denom <- 2^(n - 1)

  for (i in 0:(n - 1)) {
    i_bit <- bitwShiftL(1, i)
    swing_count <- 0

    for (mask in 0:(total_coalitions - 1)) {
      if (bitwAnd(mask, i_bit) == 0) {
        with_i_mask <- bitwOr(mask, i_bit)
        marginal <- v_vec[with_i_mask + 1] - v_vec[mask + 1]
        swing_count <- swing_count + marginal
      }
    }
    raw_beta[i + 1] <- swing_count / denom
  }

  sum_raw <- sum(raw_beta)
  norm_beta <- if (sum_raw > 0) raw_beta / sum_raw else raw_beta

  return(list(
    raw = raw_beta,
    normalized = norm_beta
  ))
}

#' Owen's Multilinear Extension of a Cooperative Game
#'
#' Evaluates
#' \deqn{f(t_1, \ldots, t_n) = \sum_{S \subseteq N} \Big[ \prod_{i \in S} t_i \prod_{j \notin S} (1 - t_j) \Big] v(S)}
#' for continuous participation intensities \eqn{t \in [0, 1]^n}.
#'
#' @param t Numeric vector of length n with intensities in \eqn{[0, 1]}.
#' @param v Characteristic vector of length 2^n or function v(S).
#' @param n Number of players.
#' @return Scalar value of the multilinear extension at t.
#' @examples
#' # v is indexed by coalition mask: empty, {1}, {2}, {1,2}, {3}, {1,3}, {2,3}, {1,2,3}
#' v <- c(0, 0, 0, 4, 0, 3, 2, 6)
#' multilinear_extension(c(1, 1, 1), v)          # v(N)
#' multilinear_extension(c(0.5, 0.5, 0.5), v)    # expected worth of a random coalition
#' @export
multilinear_extension <- function(t, v, n = NULL) {
  t <- as.numeric(t)
  if (is.null(n)) n <- length(t)
  if (length(t) != n) stop("t must have one entry per player")
  .check_exact_n(n)
  total_coalitions <- 2^n

  if (is.function(v)) {
    v_vec <- numeric(total_coalitions)
    for (mask in 0:(total_coalitions - 1)) {
      players <- which(as.logical(intToBits(mask)[1:n]))
      v_vec[mask + 1] <- v(players)
    }
  } else {
    if (length(v) != total_coalitions) stop("v must have length 2^n, one value per coalition")
    v_vec <- v
  }

  val <- 0.0
  for (mask in 0:(total_coalitions - 1)) {
    prob <- 1.0
    for (i in 0:(n - 1)) {
      i_in_s <- bitwAnd(mask, bitwShiftL(1, i)) != 0
      prob <- prob * (if (i_in_s) t[i + 1] else (1 - t[i + 1]))
    }
    val <- val + prob * v_vec[mask + 1]
  }

  return(val)
}

#' Least-Core Computation (Minimal Coalition Subsidy)
#'
#' Solves for the minimal epsilon such that the epsilon-core is non-empty:
#' min epsilon s.t. x(S) + epsilon >= v(S) for all non-trivial S, and sum(x) = v(N),
#' as a linear program on the compiled simplex tableau, for n <= 12. The allocation is the
#' LP's optimal point; epsilon* is its largest coalition excess.
#'
#' @param v Characteristic vector of length 2^n (v(empty) = 0) or function v(S).
#' @param n Number of players.
#' @return A list with `epsilon_star` (the least-core bound; NA for one player, who has no proper
#'   coalition) and `least_core_allocation` x*.
#' @examples
#' # Three-player majority game: the core is empty, so epsilon is positive
#' v <- weighted_voting_game(quota = 2, weights = c(1, 1, 1))
#' game_least_core(v)
#' @export
game_least_core <- function(v, n = NULL) {
  v_vec <- .coalition_vector(v, n)
  n <- round(log2(length(v_vec)))
  if (n > 12) stop("One constraint per coalition on a dense tableau; n <= 12")
  if (n == 1) return(list(epsilon_star = NA_real_, least_core_allocation = v_vec[2] - v_vec[1]))
  x <- c_gt_least_core(v_vec, n)
  list(epsilon_star = .max_excess(x, v_vec), least_core_allocation = x)
}

#' Nucleolus
#'
#' Among the allocations of v(N), the one that lexicographically minimizes the ordered vector of
#' coalition excesses v(S) - x(S) (Schmeidler 1969), computed by the Maschler-Peleg-Shapley sequence of
#' linear programs for n <= 12. Individual rationality, x_i >= v(i), is not imposed, so this is the
#' prenucleolus; it is the nucleolus whenever it is individually rational, which holds in every
#' superadditive game. [game_kohlberg_check()] verifies either one.
#'
#' The LPs run on the game scaled to max |v(S)| = 1 with a
#' tolerance of 1e-6, so the result is accurate to about 1e-8 relative to that scale (the Talmud-rule bankruptcy
#' games of Aumann and Maschler 1985 are reproduced to 4e-9). If the sequence cannot be completed, a
#' least-core point is returned with a warning, and `concept` says so.
#'
#' @param v Characteristic vector of length 2^n (v(empty) = 0) or function v(S).
#' @param n Number of players.
#' @param player_names Character vector of length n.
#' @return An S3 object of class `coop_solution`.
#' @references Schmeidler, D. (1969). The nucleolus of a characteristic function game. SIAM Journal on
#'   Applied Mathematics 17, 1163-1170. Maschler, M., Peleg, B., and Shapley, L. S. (1979). Geometric
#'   properties of the kernel, nucleolus, and related solution concepts. Mathematics of Operations
#'   Research 4, 303-338.
#' @examples
#' # v is indexed by coalition mask: empty, {1}, {2}, {1,2}, {3}, {1,3}, {2,3}, {1,2,3}
#' v <- c(0, 0, 0, 4, 0, 3, 2, 6)
#' game_nucleolus(v, player_names = c("A", "B", "C"))
#' @export
game_nucleolus <- function(v, n = NULL, player_names = NULL) {
  v_vec <- .coalition_vector(v, n)
  n <- round(log2(length(v_vec)))
  sol <- c_gt_nucleolus(v_vec, n)
  x <- sol$allocation
  if (!sol$complete) {
    warning("the sequence of linear programs stopped early; the allocation is a least-core point, not the nucleolus",
            call. = FALSE)
  }
  if (is.null(player_names)) player_names <- paste0("Player_", seq_len(n))
  names(x) <- player_names
  out <- list(concept = if (sol$complete) "Nucleolus (Maschler-Peleg-Shapley LPs)" else "Least Core (nucleolus LPs stopped early)",
              allocations = x,
              grand_value = v_vec[length(v_vec)], n_players = n)
  class(out) <- "coop_solution"
  out
}

.coalition_vector <- function(v, n) {
  if (is.function(v)) {
    if (is.null(n)) stop("n must be specified when v is a function")
    .check_exact_n(n)
    return(vapply(0:(2^n - 1), function(m) v(which(as.logical(intToBits(m)[1:n]))), 0))
  }
  v <- as.numeric(v)
  if (2^round(log2(length(v))) != length(v)) stop("Length of v must be exactly 2^n")
  v
}

.max_excess <- function(x, v_vec) {
  n <- length(x)
  max(vapply(1:(2^n - 2), function(m) v_vec[m + 1] - sum(x[as.logical(intToBits(m)[1:n])]), 0))
}
