# Structure of a Cooperative Game: Dividends, Properties, Graph Restriction, Tau-Value, Prekernel
#
# Coalitions are indexed by bitmask throughout the package: bit i - 1 of the mask is player i and the
# value of the coalition with mask m is element m + 1 of the characteristic vector, so the empty
# coalition is element 1 and the grand coalition element 2^n.

# Characteristic vector of length 2^n from a vector or a function v(S), with the size limit of exact enumeration.
.game_vector <- function(v, n = NULL) {
  v_vec <- .coalition_vector(v, n)
  n <- round(log2(length(v_vec)))
  if (n < 1) stop("The game needs at least one player")
  .check_exact_n(n)
  if (anyNA(v_vec)) stop("The characteristic function has missing values")
  list(v = v_vec, n = n)
}

# Number of players in each coalition, by mask 0 .. 2^n - 1.
.coalition_sizes <- function(n) {
  size <- integer(2^n)
  for (i in seq_len(n)) {
    bit <- 2^(i - 1)
    has <- (seq_len(2^n) - 1) %/% bit %% 2 == 1
    size[has] <- size[has] + 1L
  }
  size
}

.players_of <- function(mask, n) which(as.logical(intToBits(mask)[seq_len(n)]))
.coalition_label <- function(mask, n) paste0("{", paste(.players_of(mask, n), collapse = ","), "}")

#' Harsanyi Dividends (Moebius Transform of the Characteristic Function)
#'
#' The dividends d(S) of Harsanyi (1959) are the unique coefficients of the game in the basis of
#' unanimity games, v = sum_S d(S) u_S, given by d(S) = sum over T subset of S of (-1)^(|S| - |T|) v(T)
#' (Shapley 1953, Lemma 3). They are computed by the subset-sum (zeta/Moebius) recursion in n 2^n
#' operations rather than the 3^n of the defining sum.
#'
#' @param v Characteristic vector of length 2^n, or a function v(S) of a sorted integer vector of players.
#' @param n Number of players (required when v is a function).
#' @return Numeric vector of length 2^n of dividends, indexed by coalition mask like v.
#' @references Harsanyi, J. C. (1959). A bargaining model for the cooperative n-person game. In
#'   Contributions to the Theory of Games IV, 325-355. Shapley, L. S. (1953). A value for n-person games.
#'   In Contributions to the Theory of Games II, 307-317.
#' @seealso [game_from_dividends()]
#' @examples
#' # v is indexed by coalition mask: empty, {1}, {2}, {1,2}, {3}, {1,3}, {2,3}, {1,2,3}
#' v <- c(0, 0, 0, 4, 0, 3, 2, 6)
#' d <- harsanyi_dividends(v)
#' d
#' all.equal(game_from_dividends(d), v)
#' @export
harsanyi_dividends <- function(v, n = NULL) {
  g <- .game_vector(v, n)
  d <- g$v
  masks <- seq_len(2^g$n) - 1
  for (i in seq_len(g$n)) {
    bit <- 2^(i - 1)
    idx <- which(masks %/% bit %% 2 == 1)
    d[idx] <- d[idx] - d[idx - bit]
  }
  d
}

#' Characteristic Function from Harsanyi Dividends
#'
#' The inverse of [harsanyi_dividends()]: v(S) = sum of d(T) over T subset of S.
#'
#' @param d Numeric vector of dividends of length 2^n, indexed by coalition mask.
#' @return Characteristic vector of length 2^n.
#' @examples
#' # Unanimity game on {1, 2}: one unit of dividend on that coalition
#' game_from_dividends(c(0, 0, 0, 1, 0, 0, 0, 0))
#' @export
game_from_dividends <- function(d) {
  g <- .game_vector(d, NULL)
  v <- g$v
  masks <- seq_len(2^g$n) - 1
  for (i in seq_len(g$n)) {
    bit <- 2^(i - 1)
    idx <- which(masks %/% bit %% 2 == 1)
    v[idx] <- v[idx] + v[idx - bit]
  }
  v
}

#' Properties of a Cooperative Game, Each with a Witness When It Fails
#'
#' Tests the game for the standard structural properties and, for each one that fails, reports the
#' coalitions at which the defining inequality is violated most:
#' \itemize{
#'   \item zero_normalized: v(empty) = 0 and v(\{i\}) = 0 for every player;
#'   \item monotone: v(S) <= v(T) whenever S is a subset of T;
#'   \item superadditive: v(S union T) >= v(S) + v(T) for disjoint S, T;
#'   \item convex (supermodular, Shapley 1971): v(S + i + j) - v(S + j) >= v(S + i) - v(S) for every S and i, j outside S;
#'   \item essential: v(N) > sum of v(\{i\});
#'   \item balanced: the core is nonempty (Bondareva 1963; Shapley 1967), decided by the least-core
#'     linear program: the core is nonempty exactly when the least-core epsilon is at most zero.
#' }
#' Superadditivity is checked over all 3^n ordered pairs of disjoint coalitions, so it is limited to
#' n <= 16; the other checks cost at most n^2 2^n.
#'
#' @param v Characteristic vector of length 2^n, or a function v(S).
#' @param n Number of players (required when v is a function).
#' @param tol Tolerance on each inequality, relative to max(1, max |v|).
#' @return A list of class `game_properties` with one logical per property (NA where a check could not
#'   be run), `violations` (a named list of the worst violation of each failed property) and
#'   `least_core_epsilon`.
#' @references Shapley, L. S. (1971). Cores of convex games. International Journal of Game Theory 1, 11-26.
#'   Bondareva, O. N. (1963). Some applications of linear programming methods to the theory of cooperative
#'   games. Problemy Kibernetiki 10, 119-139. Shapley, L. S. (1967). On balanced sets and cores. Naval
#'   Research Logistics Quarterly 14, 453-460.
#' @examples
#' # v is indexed by coalition mask: empty, {1}, {2}, {1,2}, {3}, {1,3}, {2,3}, {1,2,3}
#' v <- c(0, 0, 0, 4, 0, 3, 2, 6)
#' game_properties(v)
#' @export
game_properties <- function(v, n = NULL, tol = 1e-9) {
  g <- .game_vector(v, n); v <- g$v; n <- g$n
  N <- 2^n; masks <- seq_len(N) - 1
  eps <- tol * max(1, max(abs(v)))
  bits <- 2^(seq_len(n) - 1)
  has <- lapply(bits, function(b) masks %/% b %% 2 == 1)
  viol <- list()

  singles <- v[bits + 1]
  zero_normalized <- abs(v[1]) <= eps && all(abs(singles) <= eps)

  # monotone: adding one player never lowers the value
  worst <- 0; monotone <- TRUE
  for (i in seq_len(n)) {
    S <- masks[!has[[i]]]
    gap <- v[S + 1] - v[S + bits[i] + 1]
    k <- which.max(gap)
    if (gap[k] > eps && gap[k] > worst) {
      worst <- gap[k]; monotone <- FALSE
      viol$monotone <- list(S = .coalition_label(S[k], n), added_player = i, v_S = v[S[k] + 1],
                            v_S_plus_i = v[S[k] + bits[i] + 1], shortfall = gap[k])
    }
  }

  # convex: marginal contributions are nondecreasing in the coalition (pairwise form)
  worst <- 0; convex <- TRUE
  if (n >= 2) for (i in seq_len(n - 1)) for (j in (i + 1):n) {
    S <- masks[!has[[i]] & !has[[j]]]
    gap <- (v[S + bits[i] + 1] - v[S + 1]) - (v[S + bits[i] + bits[j] + 1] - v[S + bits[j] + 1])
    k <- which.max(gap)
    if (gap[k] > eps && gap[k] > worst) {
      worst <- gap[k]; convex <- FALSE
      viol$convex <- list(S = .coalition_label(S[k], n), i = i, j = j, shortfall = gap[k])
    }
  }

  # superadditive: every split of every coalition into two disjoint parts
  superadditive <- NA
  if (n <= 16) {
    superadditive <- TRUE; worst <- 0
    size <- .coalition_sizes(n)
    combos <- vector("list", n + 1)                      # all 0/1 rows of length k, for each k
    for (k in 0:n) combos[[k + 1]] <- if (k == 0) matrix(0, 1, 0) else as.matrix(expand.grid(rep(list(0:1), k)))
    for (U in masks[size >= 2]) {
      ub <- bits[.players_of(U, n)]
      sub <- as.numeric(combos[[length(ub) + 1]] %*% ub)
      sub <- sub[sub > 0 & sub < U - sub]                # each unordered split once
      gap <- v[sub + 1] + v[U - sub + 1] - v[U + 1]
      k <- which.max(gap)
      if (length(k) && gap[k] > eps && gap[k] > worst) {
        worst <- gap[k]; superadditive <- FALSE
        viol$superadditive <- list(S = .coalition_label(sub[k], n), T = .coalition_label(U - sub[k], n),
                                   v_S = v[sub[k] + 1], v_T = v[U - sub[k] + 1], v_union = v[U + 1], shortfall = gap[k])
      }
    }
  }

  essential <- v[N] - sum(singles) > eps

  lc_eps <- NA_real_; balanced <- NA
  if (n == 1) { balanced <- TRUE; lc_eps <- 0 }
  else {
    lc <- tryCatch(game_least_core(v), error = function(e) NULL)
    if (!is.null(lc) && is.finite(lc$epsilon_star)) {
      lc_eps <- lc$epsilon_star
      balanced <- lc_eps <= 1e-7 * max(1, max(abs(v)))   # the LP's own accuracy, not the caller's tol
    }
  }

  out <- list(n_players = n, zero_normalized = zero_normalized, monotone = monotone, superadditive = superadditive,
              convex = convex, essential = essential, balanced = balanced, least_core_epsilon = lc_eps,
              violations = viol)
  class(out) <- "game_properties"
  out
}

#' @export
print.game_properties <- function(x, ...) {
  cat(sprintf("--- Cooperative Game Properties (n = %d) ---\n", x$n_players))
  for (p in c("zero_normalized", "monotone", "superadditive", "convex", "essential", "balanced")) {
    cat(sprintf("%-16s %s\n", p, if (is.na(x[[p]])) "not checked" else if (x[[p]]) "yes" else "no"))
  }
  if (is.finite(x$least_core_epsilon)) cat(sprintf("least-core epsilon: %.6g\n", x$least_core_epsilon))
  for (p in names(x$violations)) {
    w <- x$violations[[p]]
    cat(sprintf("  %s fails by %.6g at %s\n", p, w$shortfall,
                paste(sprintf("%s = %s", names(w)[names(w) != "shortfall"], format(unlist(w[names(w) != "shortfall"]))), collapse = ", ")))
  }
  invisible(x)
}

#' Graph-Restricted Game and Myerson Value
#'
#' With cooperation possible only along the links of a graph g, a coalition S is worth the sum of the
#' values of its connected components in the subgraph induced by S (Myerson 1977):
#' v^g(S) = sum of v(C) over the components C of S in g. The Myerson value is the Shapley value of v^g,
#' the unique allocation rule that is component efficient and fair (deleting a link changes the payoffs
#' of its two endpoints by the same amount).
#'
#' @param v Characteristic vector of length 2^n, or a function v(S).
#' @param edges Two-column matrix (or list of pairs) of undirected links between players 1..n, or an
#'   n x n adjacency matrix (nonzero = linked; its symmetric closure is used).
#' @param n Number of players (required when v is a function).
#' @param player_names Character vector of length n.
#' @return An S3 object of class `coop_solution` with the Myerson value in `allocations`, the restricted
#'   characteristic vector in `restricted_game`, and the graph's `components` (a list of player vectors).
#' @references Myerson, R. B. (1977). Graphs and cooperation in games. Mathematics of Operations
#'   Research 2, 225-229.
#' @examples
#' # v is indexed by coalition mask: empty, {1}, {2}, {1,2}, {3}, {1,3}, {2,3}, {1,2,3}
#' v <- c(0, 0, 0, 4, 0, 3, 2, 6)
#' # Players 1 and 3 can cooperate only through player 2
#' game_myerson(v, edges = rbind(c(1, 2), c(2, 3)))
#' @export
game_myerson <- function(v, edges, n = NULL, player_names = NULL) {
  g <- .game_vector(v, n); v <- g$v; n <- g$n
  if (n > 16) stop("The graph-restricted game is enumerated coalition by coalition; n <= 16")
  A <- .adjacency(edges, n)
  N <- 2^n
  nbr <- as.numeric(A %*% 2^(seq_len(n) - 1))            # neighbour set of each player, as a mask
  vg <- numeric(N)
  for (S in seq_len(N - 1)) {
    left <- S; total <- 0
    while (left > 0) {
      comp <- bitwAnd(left, -left)                       # lowest player still unassigned
      repeat {
        grow <- comp
        for (p in .players_of(comp, n)) grow <- bitwOr(grow, bitwAnd(nbr[p], S))
        if (grow == comp) break
        comp <- grow
      }
      total <- total + v[comp + 1]
      left <- left - comp
    }
    vg[S + 1] <- total
  }
  vg[1] <- v[1]
  phi <- game_shapley(vg, engine = "r")$allocations
  if (is.null(player_names)) player_names <- paste0("Player_", seq_len(n))
  names(phi) <- player_names
  comps <- list(); left <- N - 1
  while (left > 0) {
    comp <- bitwAnd(left, -left)
    repeat {
      grow <- comp
      for (p in .players_of(comp, n)) grow <- bitwOr(grow, nbr[p])
      if (grow == comp) break
      comp <- grow
    }
    comps[[length(comps) + 1]] <- .players_of(comp, n); left <- left - comp
  }
  out <- list(concept = "Myerson Value (Shapley value of the graph-restricted game)", allocations = phi,
              grand_value = vg[N], n_players = n, restricted_game = vg, components = comps)
  class(out) <- "coop_solution"
  out
}

.adjacency <- function(edges, n) {
  # an n x n matrix of 0/1 (or logical) entries is an adjacency matrix; anything else is a list of links
  if (is.matrix(edges) && nrow(edges) == n && ncol(edges) == n && all(edges %in% c(0, 1))) {
    A <- (edges != 0) | (t(edges) != 0)
  } else {
    if (is.list(edges) && !is.data.frame(edges)) edges <- do.call(rbind, edges)
    edges <- as.matrix(edges)
    A <- matrix(FALSE, n, n)
    if (length(edges)) {
      if (ncol(edges) != 2) stop("edges must have two columns (one link per row) or be an n x n adjacency matrix")
      if (any(edges < 1 | edges > n | edges != round(edges))) stop("edges must name players 1..n")
      A[edges] <- TRUE; A[edges[, 2:1, drop = FALSE]] <- TRUE
    }
  }
  diag(A) <- FALSE
  A * 1
}

#' Tau-Value (Tijs 1981)
#'
#' The compromise between the utopia payoffs M_i = v(N) - v(N minus i) and the minimal rights
#' m_i = max over S containing i of v(S) - sum of M_j over the other members of S: the efficient point
#' on the segment from m to M. It is defined for quasi-balanced games (m <= M and
#' sum m <= v(N) <= sum M), which include every game with a nonempty core.
#'
#' @param v Characteristic vector of length 2^n, or a function v(S).
#' @param n Number of players (required when v is a function).
#' @param player_names Character vector of length n.
#' @return An S3 object of class `coop_solution` with `utopia`, `minimal_rights` and `quasi_balanced`;
#'   the allocations are NA when the game is not quasi-balanced.
#' @references Tijs, S. H. (1981). Bounds for the core and the tau-value. In Game Theory and
#'   Mathematical Economics, 123-132. Curiel, I. J., Maschler, M., and Tijs, S. H. (1987). Bankruptcy
#'   games. Zeitschrift fuer Operations Research 31, A143-A159.
#' @examples
#' # v is indexed by coalition mask: empty, {1}, {2}, {1,2}, {3}, {1,3}, {2,3}, {1,2,3}
#' v <- c(0, 0, 0, 4, 0, 3, 2, 6)
#' game_tau_value(v)
#' @export
game_tau_value <- function(v, n = NULL, player_names = NULL) {
  g <- .game_vector(v, n); v <- g$v; n <- g$n
  N <- 2^n; masks <- seq_len(N) - 1
  bits <- 2^(seq_len(n) - 1)
  M <- v[N] - v[N - bits]                                # mask of N minus i is (N - 1) - bit, element N - bit
  member <- vapply(bits, function(b) masks %/% b %% 2 == 1, logical(N))
  M_of <- as.numeric(member %*% M)                       # sum of utopia payoffs over each coalition
  m <- vapply(seq_len(n), function(i) max((v - M_of + M[i])[member[, i]]), 0)
  scale <- max(1, max(abs(v)))
  qb <- all(m <= M + 1e-9 * scale) && sum(m) <= v[N] + 1e-9 * scale && v[N] <= sum(M) + 1e-9 * scale
  tau <- rep(NA_real_, n)
  if (qb) {
    span <- sum(M) - sum(m)
    tau <- if (span <= 1e-12 * scale) m else m + (v[N] - sum(m)) / span * (M - m)
  }
  if (is.null(player_names)) player_names <- paste0("Player_", seq_len(n))
  names(tau) <- names(M) <- names(m) <- player_names
  out <- list(concept = "Tau-Value (Tijs 1981)", allocations = tau, grand_value = v[N], n_players = n,
              utopia = M, minimal_rights = m, quasi_balanced = qb)
  class(out) <- "coop_solution"
  out
}

#' Prekernel Membership: Maximum Surpluses
#'
#' The maximum surplus of player i over player j at the allocation x is
#' s_ij(x) = max of the excess v(S) - x(S) over the coalitions S that contain i and not j
#' (Davis and Maschler 1965). x is in the prekernel when s_ij(x) = s_ji(x) for every pair. The
#' prenucleolus always lies in the prekernel, which gives a check of a computed nucleolus that does not
#' pass through a linear program.
#'
#' @param x Allocation of length n.
#' @param v Characteristic vector of length 2^n, or a function v(S).
#' @param tol Tolerance on |s_ij - s_ji|, relative to max(1, max |v|).
#' @return A list with `in_prekernel`, `max_imbalance` (the largest |s_ij - s_ji|), `surplus` (the n x n
#'   matrix s_ij, NA on the diagonal) and `efficiency_error`.
#' @references Davis, M., and Maschler, M. (1965). The kernel of a cooperative game. Naval Research
#'   Logistics Quarterly 12, 223-259.
#' @examples
#' # v is indexed by coalition mask: empty, {1}, {2}, {1,2}, {3}, {1,3}, {2,3}, {1,2,3}
#' v <- c(0, 0, 0, 4, 0, 3, 2, 6)
#' nuc <- game_nucleolus(v)
#' game_prekernel_check(nuc$allocations, v)$in_prekernel
#' @export
game_prekernel_check <- function(x, v, tol = 1e-6) {
  x <- as.numeric(x); n <- length(x)
  g <- .game_vector(v, n); v <- g$v
  if (g$n != n) stop("x must have one entry per player")
  if (n < 2) stop("The prekernel needs at least two players")
  N <- 2^n; masks <- seq_len(N) - 1
  bits <- 2^(seq_len(n) - 1)
  member <- vapply(bits, function(b) masks %/% b %% 2 == 1, logical(N))
  excess <- v - as.numeric(member %*% x)
  s <- matrix(NA_real_, n, n)
  for (i in seq_len(n)) for (j in seq_len(n)) if (i != j) s[i, j] <- max(excess[member[, i] & !member[, j]])
  imb <- max(abs(s - t(s)), na.rm = TRUE)
  list(in_prekernel = imb <= tol * max(1, max(abs(v))), max_imbalance = imb, surplus = s,
       efficiency_error = abs(sum(x) - v[N]))
}

#' Kohlberg Criterion for the (Pre)nucleolus
#'
#' Kohlberg (1971): an efficient allocation x is the prenucleolus exactly when, for every level t, the
#' collection D_t of proper coalitions with excess v(S) - x(S) >= t is empty or balanced, i.e. there
#' are strictly positive weights on its members under which every player is covered with total weight
#' one. For the nucleolus (the lexicographic minimizer among imputations) the singletons \{i\} with
#' x_i = v(\{i\}) may be added to D_t with nonnegative weights. Each collection is tested by a linear
#' program that maximizes the smallest weight, solved on the package's own simplex tableau ([lp_solve()]). The criterion is a certificate that does not depend on
#' how x was computed.
#'
#' @param x Allocation of length n.
#' @param v Characteristic vector of length 2^n, or a function v(S).
#' @param type "prenucleolus" or "nucleolus".
#' @param tol Tolerance, relative to max(1, max |v|): excesses closer than this share a level.
#' @return A list with `satisfied`, `levels` (the number of distinct excess levels tested),
#'   `failed_level` and `failed_collection` (coalition labels) when the criterion fails, and
#'   `efficiency_error`.
#' @references Kohlberg, E. (1971). On the nucleolus of a characteristic function game. SIAM Journal on
#'   Applied Mathematics 20, 62-66. Schmeidler, D. (1969). The nucleolus of a characteristic function
#'   game. SIAM Journal on Applied Mathematics 17, 1163-1170.
#' @examples
#' # v is indexed by coalition mask: empty, {1}, {2}, {1,2}, {3}, {1,3}, {2,3}, {1,2,3}
#' v <- c(0, 0, 0, 4, 0, 3, 2, 6)
#' nuc <- game_nucleolus(v)
#' game_kohlberg_check(nuc$allocations, v, type = "nucleolus")$satisfied
#' @export
game_kohlberg_check <- function(x, v, type = c("prenucleolus", "nucleolus"), tol = 1e-6) {
  type <- match.arg(type)
  x <- as.numeric(x); n <- length(x)
  g <- .game_vector(v, n); v <- g$v
  if (g$n != n) stop("x must have one entry per player")
  if (n < 2) stop("The criterion needs at least two players")
  if (n > 12) stop("One linear program per excess level over up to 2^n coalitions; n <= 12")
  N <- 2^n; masks <- seq_len(N) - 1
  scale <- max(1, max(abs(v))); eps <- tol * scale
  bits <- 2^(seq_len(n) - 1)
  member <- vapply(bits, function(b) masks %/% b %% 2 == 1, logical(N)) * 1
  proper <- 2:(N - 1)
  excess <- (v - as.numeric(member %*% x))[proper]
  eff <- abs(sum(x) - v[N])
  out <- list(satisfied = FALSE, levels = 0L, failed_level = NA_real_, failed_collection = character(0),
              efficiency_error = eff)
  if (eff > eps) { out$failed_collection <- "x is not efficient"; return(out) }
  tight <- integer(0)
  if (type == "nucleolus") {
    if (any(x < v[bits + 1] - eps)) { out$failed_collection <- "x is not individually rational"; return(out) }
    tight <- which(abs(x - v[bits + 1]) <= eps)
  }
  # distinct excess levels, highest first
  ord <- order(excess, decreasing = TRUE); lev <- excess[ord]
  cuts <- c(which(diff(lev) < -eps), length(lev))
  balanced <- function(rows) {
    # maximise delta with weights delta + mu_S (mu >= 0) on the collection and nu_i >= 0 on tight singletons
    A <- t(member[rows, , drop = FALSE])                 # players x coalitions
    k <- ncol(A)
    con <- cbind(rowSums(A), A, if (length(tight)) diag(n)[, tight, drop = FALSE])
    sol <- lp_solve(c(1, rep(0, ncol(con) - 1)), con, rep("=", n), rep(1, n), maximize = TRUE)
    sol$status == 0 && sol$objective > 1e-9
  }
  for (c in cuts) {
    out$levels <- out$levels + 1L
    rows <- proper[ord[seq_len(c)]]
    if (!balanced(rows)) {
      out$failed_level <- lev[c]
      out$failed_collection <- vapply(rows - 1, .coalition_label, "", n = n)
      return(out)
    }
  }
  out$satisfied <- TRUE
  out
}
