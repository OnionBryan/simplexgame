# Weighted voting games [q; w_1, ..., w_n]: a coalition wins when its weights sum to at least the quota.

.check_voting <- function(quota, weights) {
  if (!is.numeric(weights) || length(weights) < 1 || anyNA(weights)) stop("weights must be a numeric vector")
  if (any(weights < 0) || any(weights != round(weights))) stop("weights must be nonnegative whole numbers")
  if (length(quota) != 1 || is.na(quota) || quota != round(quota)) stop("quota must be one whole number")
  if (quota < 1 || quota > sum(weights)) stop("quota must lie between 1 and the sum of the weights")
  invisible(TRUE)
}

#' Characteristic Function of a Weighted Voting Game
#'
#' The simple game \[q; w_1, ..., w_n\]: v(S) = 1 when the weights of S sum to at least q, and 0 otherwise.
#'
#' @param quota Whole number q, 1 <= q <= sum(weights).
#' @param weights Nonnegative whole-number voting weights, one per player.
#' @return Characteristic vector of length 2^n, indexed by coalition mask (bit i - 1 = player i).
#' @examples
#' v <- weighted_voting_game(quota = 4, weights = c(3, 2, 1))
#' game_shapley(v)
#' @export
weighted_voting_game <- function(quota, weights) {
  .check_voting(quota, weights)
  n <- length(weights); .check_exact_n(n)
  masks <- seq_len(2^n) - 1
  total <- numeric(2^n)
  for (i in seq_len(n)) total <- total + weights[i] * (masks %/% 2^(i - 1) %% 2)
  as.numeric(total >= quota)
}

#' Exact Power Indices of a Weighted Voting Game by Generating Functions
#'
#' Shapley-Shubik and Penrose-Banzhaf indices of \[q; w_1, ..., w_n\] without enumerating the 2^n
#' coalitions. The number of coalitions of each total weight (and, for Shapley-Shubik, each size) is the
#' coefficient array of the generating function prod_j (1 + x^(w_j) y) (Mann and Shapley 1962;
#' Brams and Affuso 1976); the counts that exclude player i are obtained by dividing the product by
#' player i's factor. The cost is of order n^2 * sum(weights), so games far beyond the reach of
#' enumeration are exact. Coalition counts are held in double precision and are exact while they stay
#' below 2^53, which holds for every game with n <= 53; beyond that the indices are accurate to
#' rounding error rather than exact.
#'
#' @param quota Whole number q, 1 <= q <= sum(weights).
#' @param weights Nonnegative whole-number voting weights, one per player.
#' @param player_names Character vector of length n.
#' @return A list with `shapley_shubik` (sums to 1), `banzhaf_raw` (the probability that a player is
#'   decisive when the others vote independently with probability 1/2), `banzhaf_normalized` (raw
#'   shares), `swings` (the number of coalitions of the others that the player turns from losing to
#'   winning) and `exact` (whether every count is below 2^53).
#' @references Shapley, L. S., and Shubik, M. (1954). A method for evaluating the distribution of power
#'   in a committee system. American Political Science Review 48, 787-792. Banzhaf, J. F. (1965).
#'   Weighted voting doesn't work: a mathematical analysis. Rutgers Law Review 19, 317-343.
#'   Mann, I., and Shapley, L. S. (1962). Values of large games VI. RAND RM-3158.
#'   Brams, S. J., and Affuso, P. J. (1976). Power and size: a new paradox. Theory and Decision 7, 29-56.
#' @examples
#' # [51; 50, 49, 1]: the one-vote player is as powerful as the 49-vote player
#' voting_power(quota = 51, weights = c(50, 49, 1))$shapley_shubik
#' @export
voting_power <- function(quota, weights, player_names = NULL) {
  .check_voting(quota, weights)
  n <- length(weights); W <- sum(weights); q <- quota
  if (is.null(player_names)) player_names <- paste0("Player_", seq_len(n))
  # C[w + 1, k + 1] = number of coalitions of all n players with total weight w and k members
  C <- matrix(0, W + 1, n + 1); C[1, 1] <- 1
  for (j in seq_len(n)) {
    wj <- weights[j]
    C[(wj + 1):(W + 1), 2:(n + 1)] <- C[(wj + 1):(W + 1), 2:(n + 1)] + C[1:(W + 1 - wj), 1:n]
  }
  exact <- max(C) < 2^53
  lw <- lgamma(seq_len(n)) + lgamma(n - seq_len(n) + 1) - lgamma(n + 1)   # log of k!(n-1-k)!/n!, k = 0..n-1
  ss <- numeric(n); swings <- numeric(n)
  for (i in seq_len(n)) {
    wi <- weights[i]
    if (wi == 0) next
    # coalitions without i: D[w, k] = C[w, k] - D[w - wi, k - 1], filled in increasing weight
    D <- C
    if (W >= wi) for (w in wi:W) D[w + 1, 2:(n + 1)] <- C[w + 1, 2:(n + 1)] - D[w - wi + 1, 1:n]
    lo <- max(q - wi, 0); hi <- q - 1
    piv <- colSums(D[(lo + 1):(hi + 1), 1:n, drop = FALSE])              # by size k = 0..n-1
    swings[i] <- sum(piv)
    ss[i] <- sum(exp(lw) * piv)
  }
  raw <- swings / 2^(n - 1)
  names(ss) <- names(raw) <- names(swings) <- player_names
  list(shapley_shubik = ss, banzhaf_raw = raw, banzhaf_normalized = if (sum(raw) > 0) raw / sum(raw) else raw,
       swings = swings, quota = q, weights = weights, exact = exact)
}
