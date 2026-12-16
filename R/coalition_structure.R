# Games with a coalition structure: the Aumann-Dreze value, the welfare-optimal structure by dynamic
# programming, stability of a given structure by linear programming, and linear programs on the core.

# A partition of 1..n as a list of player vectors, from such a list or from a membership vector.
.as_partition <- function(partition, n) {
  if (is.list(partition)) blocks <- lapply(partition, function(b) sort(as.integer(b)))
  else {
    if (length(partition) != n) stop("a membership vector needs one label per player")
    blocks <- unname(split(seq_len(n), match(partition, unique(partition))))
  }
  all_p <- unlist(blocks)
  if (length(all_p) != n || !identical(sort(all_p), seq_len(n))) stop("partition must partition 1:n exactly")
  blocks
}
.mask_of <- function(players) sum(2^(players - 1))

# Coalition-membership matrix (2^n x n, 0/1), rows by mask.
.member_matrix <- function(n) {
  masks <- seq_len(2^n) - 1
  vapply(seq_len(n), function(i) masks %/% 2^(i - 1) %% 2, numeric(2^n))
}

#' Aumann-Dreze Value of a Game with a Coalition Structure
#'
#' Given a partition of the players into coalitions that actually form, each coalition divides its own
#' worth among its members by the Shapley value of the game restricted to that coalition (Aumann and
#' Dreze 1974). It is the unique value that is efficient within every block, symmetric within blocks,
#' additive and gives null players nothing. Unlike the Owen value, in which the blocks bargain with one
#' another over v(N), nothing passes between blocks here.
#'
#' @param v Characteristic vector of length 2^n, or a function v(S).
#' @param partition List of player vectors partitioning 1..n, or a membership vector of length n.
#' @param n Number of players (required when v is a function).
#' @param player_names Character vector of length n.
#' @return An S3 object of class `coop_solution`; `grand_value` is the sum of the blocks' worths, and
#'   `partition` and `block_values` are returned with it.
#' @references Aumann, R. J., and Dreze, J. H. (1974). Cooperative games with coalition structures.
#'   International Journal of Game Theory 3, 217-237.
#' @examples
#' # v is indexed by coalition mask: empty, {1}, {2}, {1,2}, {3}, {1,3}, {2,3}, {1,2,3}
#' v <- c(0, 0, 0, 4, 0, 3, 2, 6)
#' game_aumann_dreze(v, partition = list(c(1, 2), 3))
#' @export
game_aumann_dreze <- function(v, partition, n = NULL, player_names = NULL) {
  g <- .game_vector(v, n); v <- g$v; n <- g$n
  blocks <- .as_partition(partition, n)
  phi <- numeric(n)
  for (b in blocks) {
    k <- length(b); bits <- 2^(b - 1)
    sub <- vapply(seq_len(2^k) - 1, function(t) v[sum(bits[as.logical(intToBits(t)[seq_len(k)])]) + 1], 0)
    phi[b] <- game_shapley(sub, engine = "r")$allocations
  }
  if (is.null(player_names)) player_names <- paste0("Player_", seq_len(n))
  names(phi) <- player_names
  bv <- vapply(blocks, function(b) v[.mask_of(b) + 1], 0)
  out <- list(concept = "Aumann-Dreze Value (Shapley value within each block)", allocations = phi, grand_value = sum(bv),
              n_players = n, partition = blocks, block_values = bv)
  class(out) <- "coop_solution"
  out
}

#' Welfare-Optimal Coalition Structure by Dynamic Programming
#'
#' Finds the partition of the players that maximizes the sum of the blocks' worths. With f(S) the best
#' total a set S can reach when partitioned, f(S) = max of v(S) and f(T) + f(S minus T) over the proper
#' subsets T of S that contain the lowest-numbered player of S, filled in increasing order of S; the
#' number of evaluations is of order 3^n (Yeh 1986; Rothkopf, Pekec and Harstad 1998). The function f is
#' the superadditive cover of v, the smallest superadditive game that is at least v, and the game is
#' superadditive at the grand coalition exactly when f(N) = v(N). When several partitions are optimal
#' the coarsest split found first is returned (a coalition is kept whole on ties).
#'
#' @param v Characteristic vector of length 2^n, or a function v(S).
#' @param n Number of players (required when v is a function).
#' @return A list with `value` (the optimal total), `partition` (list of player vectors),
#'   `block_values`, and `superadditive_cover` (the vector f, indexed by coalition mask).
#' @references Yeh, D. Y. (1986). A dynamic programming approach to the complete set partitioning
#'   problem. BIT 26, 467-474. Rothkopf, M. H., Pekec, A., and Harstad, R. M. (1998). Computationally
#'   manageable combinational auctions. Management Science 44, 1131-1147. Sandholm, T., Larson, K.,
#'   Andersson, M., Shehory, O., and Tohme, F. (1999). Coalition structure generation with worst case
#'   guarantees. Artificial Intelligence 111, 209-238.
#' @examples
#' # {1,2} and {3} apart are worth 4 + 1 = 5, more than the grand coalition (4)
#' v <- c(0, 1, 1, 4, 1, 2, 2, 4)
#' cs <- coalition_structure_optimal(v)
#' cs$value
#' cs$partition
#' @export
coalition_structure_optimal <- function(v, n = NULL) {
  g <- .game_vector(v, n); v <- g$v; n <- g$n
  if (n > 15) stop("The recursion visits 3^n splits; n <= 15")
  N <- 2^n
  f <- v; split <- numeric(N)                              # split[S + 1] = the part T of the best split, 0 = keep whole
  f[1] <- 0
  bits <- 2^(seq_len(n) - 1)
  combos <- vector("list", n)
  for (k in seq_len(n)) combos[[k]] <- if (k == 1) matrix(0, 1, 0) else as.matrix(expand.grid(rep(list(0:1), k - 1)))
  eps <- 1e-12 * max(1, max(abs(v)))
  for (S in seq_len(N - 1)) {
    pl <- .players_of(S, n)
    if (length(pl) < 2) next
    low <- bits[pl[1]]; rest <- bits[pl[-1]]
    sub <- low + as.numeric(combos[[length(pl)]] %*% rest)
    sub <- sub[sub != S]
    cand <- f[sub + 1] + f[S - sub + 1]
    k <- which.max(cand)
    if (cand[k] > f[S + 1] + eps) { f[S + 1] <- cand[k]; split[S + 1] <- sub[k] }
  }
  blocks <- list()
  stack <- N - 1
  while (length(stack)) {
    S <- stack[1]; stack <- stack[-1]
    if (split[S + 1] == 0) blocks[[length(blocks) + 1]] <- .players_of(S, n)
    else stack <- c(split[S + 1], S - split[S + 1], stack)
  }
  blocks <- blocks[order(vapply(blocks, function(b) b[1], 0))]
  list(value = f[N], partition = blocks, block_values = vapply(blocks, function(b) v[.mask_of(b) + 1], 0),
       superadditive_cover = f)
}

#' Stability of a Coalition Structure
#'
#' Asks whether a given partition of the players can be sustained by some division of each block's
#' worth. The core of the game with coalition structure B (Aumann and Dreze 1974) is the set of
#' allocations x with x(C) = v(C) for every block C of B and x(S) >= v(S) for every coalition S. The
#' linear program  min epsilon  subject to x(C) = v(C) for the blocks and x(S) + epsilon >= v(S) for all
#' other coalitions  measures how far the partition is from stable: the core is nonempty exactly when
#' the optimum is at most zero, and otherwise epsilon is the smallest amount by which some coalition
#' must be left short. A partition with a nonempty core is always welfare-optimal (the sum of its
#' blocks' worths equals the best achievable over all partitions), so `welfare_gap` > 0 already rules
#' stability out. The program is solved on the package's own simplex ([lp_solve()]).
#'
#' @param v Characteristic vector of length 2^n, or a function v(S).
#' @param partition List of player vectors partitioning 1..n, or a membership vector of length n.
#' @param n Number of players (required when v is a function).
#' @param tol Tolerance on epsilon, relative to max(1, max |v|).
#' @return A list with `stable` (the core of (v, B) is nonempty), `epsilon` (the LP optimum),
#'   `allocation` (the LP's point), `blocking` (labels of the coalitions whose excess equals epsilon,
#'   when epsilon > 0), `welfare` (sum of block worths), `optimal_welfare` and `optimal_partition`
#'   (from [coalition_structure_optimal()]), `welfare_gap`, and `aumann_dreze_in_core`.
#' @references Aumann, R. J., and Dreze, J. H. (1974). Cooperative games with coalition structures.
#'   International Journal of Game Theory 3, 217-237. Greenberg, J. (1994). Coalition structures. In
#'   Handbook of Game Theory with Economic Applications 2, 1305-1337.
#' @examples
#' v <- c(0, 1, 1, 4, 1, 2, 2, 4)
#' game_partition_stability(v, partition = list(c(1, 2), 3))$stable
#' @export
game_partition_stability <- function(v, partition, n = NULL, tol = 1e-7) {
  g <- .game_vector(v, n); v <- g$v; n <- g$n
  if (n > 11) stop("One constraint per coalition on a dense tableau; n <= 11")
  blocks <- .as_partition(partition, n)
  N <- 2^n; scale <- max(1, max(abs(v)))
  M <- .member_matrix(n)
  bmask <- vapply(blocks, .mask_of, 0)
  other <- setdiff(seq_len(N - 1), bmask)
  if (!length(other)) stop("the game needs at least two players")
  # variables: x_1..x_n (free), epsilon (free)
  A <- rbind(cbind(M[bmask + 1, , drop = FALSE], 0), cbind(M[other + 1, , drop = FALSE], 1))
  dir <- c(rep("=", length(bmask)), rep(">=", length(other)))
  rhs <- c(v[bmask + 1], v[other + 1])
  sol <- lp_solve(c(rep(0, n), 1), A, dir, rhs, maximize = FALSE, free = rep(TRUE, n + 1))
  opt <- coalition_structure_optimal(v)
  welfare <- sum(v[bmask + 1])
  out <- list(stable = NA, epsilon = NA_real_, allocation = rep(NA_real_, n), blocking = character(0),
              welfare = welfare, optimal_welfare = opt$value, optimal_partition = opt$partition,
              welfare_gap = opt$value - welfare, aumann_dreze_in_core = NA)
  if (sol$status != 0) return(out)
  x <- sol$solution[seq_len(n)]; eps <- sol$solution[n + 1]
  out$epsilon <- eps; out$allocation <- x; out$stable <- eps <= tol * scale
  excess <- v - as.numeric(M %*% x)
  if (!out$stable) out$blocking <- vapply(other[excess[other + 1] >= eps - tol * scale], .coalition_label, "", n = n)
  ad <- game_aumann_dreze(v, blocks)$allocations
  out$aumann_dreze_in_core <- max((v - as.numeric(M %*% ad))[other + 1]) <= tol * scale
  out
}

#' Range of Each Player's Payoff over the Core
#'
#' For every player, the smallest and the largest payoff among core allocations, by two linear
#' programs per player on the package's simplex. The bounds are NA when the core is empty.
#'
#' @param v Characteristic vector of length 2^n, or a function v(S).
#' @param n Number of players (required when v is a function).
#' @return A list with `nonempty` and an n x 2 matrix `bounds` (columns `min`, `max`).
#' @examples
#' # v is indexed by coalition mask: empty, {1}, {2}, {1,2}, {3}, {1,3}, {2,3}, {1,2,3}
#' v <- c(0, 0, 0, 4, 0, 3, 2, 6)
#' game_core_bounds(v)$bounds
#' @export
game_core_bounds <- function(v, n = NULL) {
  g <- .game_vector(v, n); v <- g$v; n <- g$n
  if (n > 11) stop("One constraint per coalition on a dense tableau; n <= 11")
  N <- 2^n; M <- .member_matrix(n)
  proper <- seq_len(N - 2) + 1                             # rows of the proper nonempty coalitions (none for n = 1)
  A <- rbind(M[N, , drop = FALSE], M[proper, , drop = FALSE])
  dir <- c("=", rep(">=", N - 2)); rhs <- c(v[N], v[proper])
  b <- matrix(NA_real_, n, 2, dimnames = list(paste0("Player_", seq_len(n)), c("min", "max")))
  for (i in seq_len(n)) for (mx in c(FALSE, TRUE)) {
    s <- lp_solve(as.numeric(seq_len(n) == i), A, dir, rhs, maximize = mx, free = rep(TRUE, n))
    if (s$status == 0) b[i, 1 + mx] <- s$objective
  }
  list(nonempty = !anyNA(b), bounds = b)
}

#' Cost of Stability
#'
#' The smallest outside payment Delta >= 0 that, added to v(N), lets the grand coalition be divided so
#' that no coalition can do better alone: min Delta subject to x(N) = v(N) + Delta and x(S) >= v(S) for
#' every coalition S (Bachrach et al. 2009). It is zero exactly when the core is nonempty.
#'
#' @param v Characteristic vector of length 2^n, or a function v(S).
#' @param n Number of players (required when v is a function).
#' @return A list with `cost` and the stabilizing `allocation` (which sums to v(N) + cost).
#' @references Bachrach, Y., Elkind, E., Meir, R., Pasechnik, D., Zuckerman, M., Rothe, J., and
#'   Rosenschein, J. S. (2009). The cost of stability in coalitional games. In Algorithmic Game Theory
#'   (SAGT 2009), 122-134.
#' @examples
#' # Three-player majority game: the core is empty
#' v <- weighted_voting_game(quota = 2, weights = c(1, 1, 1))
#' game_cost_of_stability(v)$cost
#' @export
game_cost_of_stability <- function(v, n = NULL) {
  g <- .game_vector(v, n); v <- g$v; n <- g$n
  if (n > 11) stop("One constraint per coalition on a dense tableau; n <= 11")
  N <- 2^n; M <- .member_matrix(n)
  # variables x (free), Delta >= 0
  proper <- seq_len(N - 2) + 1                             # rows of the proper nonempty coalitions (none for n = 1)
  A <- rbind(c(rep(1, n), -1), cbind(M[proper, , drop = FALSE], rep(0, N - 2)))
  s <- lp_solve(c(rep(0, n), 1), A, c("=", rep(">=", N - 2)), c(v[N], v[proper]), free = c(rep(TRUE, n), FALSE))
  if (s$status != 0) return(list(cost = NA_real_, allocation = rep(NA_real_, n)))
  list(cost = s$solution[n + 1], allocation = s$solution[seq_len(n)])
}

#' Correlated Equilibrium of a Bimatrix Game by Linear Programming
#'
#' A distribution p over action pairs is a correlated equilibrium (Aumann 1974) when no player gains
#' by deviating from a recommended action: for every pair of row actions i, i',
#' sum_j p_ij (A_ij - A_i'j) >= 0, and likewise for the column player. These conditions are linear, so
#' the equilibrium that maximizes a linear objective is a linear program, solved here on the package's
#' simplex. Every Nash equilibrium is a correlated equilibrium, so the optimum is at least the best
#' Nash value of the objective.
#'
#' @param A Payoff matrix of the row player (m x n).
#' @param B Payoff matrix of the column player (m x n); default -A.
#' @param objective "welfare" (sum of payoffs), "row" or "col": the payoff to maximize.
#' @return A list with `distribution` (m x n matrix p), `row_payoff`, `col_payoff` and `status`.
#' @references Aumann, R. J. (1974). Subjectivity and correlation in randomized strategies. Journal of
#'   Mathematical Economics 1, 67-96. Hart, S., and Schmeidler, D. (1989). Existence of correlated
#'   equilibria. Mathematics of Operations Research 14, 18-25.
#' @examples
#' # Chicken: the welfare-maximizing correlated equilibrium avoids (Dare, Dare)
#' A <- matrix(c(6, 2, 7, 0), 2, byrow = TRUE)
#' ce <- correlated_equilibrium(A, t(A))
#' round(ce$distribution, 3)
#' @export
correlated_equilibrium <- function(A, B = -A, objective = c("welfare", "row", "col")) {
  objective <- match.arg(objective)
  A <- as.matrix(A); B <- as.matrix(B)
  if (!identical(dim(A), dim(B))) stop("A and B must have the same dimensions")
  m <- nrow(A); n <- ncol(A)
  idx <- function(i, j) (j - 1) * m + i                    # column-major position of p_ij
  rows <- list()
  for (i in seq_len(m)) for (i2 in seq_len(m)) if (i != i2) {
    r <- numeric(m * n); r[idx(i, seq_len(n))] <- A[i, ] - A[i2, ]; rows[[length(rows) + 1]] <- r
  }
  for (j in seq_len(n)) for (j2 in seq_len(n)) if (j != j2) {
    r <- numeric(m * n); r[idx(seq_len(m), j)] <- B[, j] - B[, j2]; rows[[length(rows) + 1]] <- r
  }
  con <- rbind(rep(1, m * n), if (length(rows)) do.call(rbind, rows))
  obj <- switch(objective, welfare = as.numeric(A + B), row = as.numeric(A), col = as.numeric(B))
  s <- lp_solve(obj, con, c("=", rep(">=", length(rows))), c(1, rep(0, length(rows))), maximize = TRUE)
  if (s$status != 0) return(list(distribution = matrix(NA_real_, m, n), row_payoff = NA_real_, col_payoff = NA_real_, status = 1L))
  p <- matrix(pmax(s$solution, 0), m, n); p <- p / sum(p)
  list(distribution = p, row_payoff = sum(p * A), col_payoff = sum(p * B), status = 0L)
}
