# Cooperative Game Theory Solvers
#
# Exact combinatorial evaluation of the Shapley value, Owen value
# (coalitional structures / a priori unions), Monte Carlo Shapley approximation
# for large games (Castro et al. 2009), and Core / Excess stability.

#' Exact Shapley Value Computation
#'
#' Computes the unique efficient, symmetric, and additive allocation
#' phi_i(v) using bitmask representation (C++ or R).
#'
#' @param v Numeric vector of coalition values of length 2^n, or a function v(S).
#' @param n Number of players.
#' @param player_names Character vector of length n.
#' @param engine "auto", "native" (compiled C++ for n <= 20), or "r".
#' @return An S3 object of class `coop_solution` with allocations and properties.
#' @examples
#' # 3-player glove game: player 1 has a left glove, players 2 and 3 have right gloves
#' v <- c(0, 0, 0, 1, 0, 1, 0, 1)
#' game_shapley(v)
#' @export
game_shapley <- function(v, n = NULL, player_names = NULL, engine = c("auto", "native", "r")) {
  engine <- match.arg(engine)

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
    n_calc <- round(log2(total_coalitions))
    if (2^n_calc != total_coalitions) {
      stop("Length of numeric characteristic vector v must be exactly 2^n")
    }
    n <- n_calc
    .check_exact_n(n)
    v_vec <- v
  } else {
    stop("v must be a numeric vector of length 2^n or a function v(S)")
  }

  if (is.null(player_names)) {
    player_names <- paste0("Player_", seq_len(n))
  }

  if ((engine == "native" || engine == "auto") && n <= 20) {
    phi <- c_shapley_exact(n, v_vec)
    names(phi) <- player_names
    out <- list(
      concept = "Shapley Value (Native C++)",
      allocations = phi,
      grand_value = v_vec[total_coalitions],
      n_players = n
    )
    class(out) <- "coop_solution"
    return(out)
  }

  # R bitmask fallback
  phi <- numeric(n)
  names(phi) <- player_names
  weights <- numeric(n)
  n_fact <- factorial(n)
  for (s in 0:(n - 1)) {
    weights[s + 1] <- (factorial(s) * factorial(n - s - 1)) / n_fact
  }

  for (i in 0:(n - 1)) {
    i_bit <- bitwShiftL(1, i)
    val_i <- 0
    for (mask in 0:(total_coalitions - 1)) {
      if (bitwAnd(mask, i_bit) == 0) {
        s_size <- sum(as.numeric(intToBits(mask)[seq_len(n)]))
        w <- weights[s_size + 1]
        with_i_mask <- bitwOr(mask, i_bit)
        marginal_contrib <- v_vec[with_i_mask + 1] - v_vec[mask + 1]
        val_i <- val_i + w * marginal_contrib
      }
    }
    phi[i + 1] <- val_i
  }

  out <- list(
    concept = "Shapley Value (Exact Combinatorial)",
    allocations = phi,
    grand_value = v_vec[total_coalitions],
    n_players = n
  )
  class(out) <- "coop_solution"
  return(out)
}

#' Monte Carlo Permutation Sampling Shapley Approximation (Castro et al. 2009)
#'
#' Polynomial-time unbiased approximation of Shapley values for large cooperative
#' games (e.g. n >= 15) where exact 2^n combinatorial enumeration is intractable.
#' Each sampled permutation gives one draw of every player's marginal contribution, so the estimate
#' comes with a standard error and a normal confidence interval (Castro et al. 2009, Section 3).
#' With `antithetic = TRUE` each permutation is paired with its reverse and the pair's mean is the
#' sampling unit, which lowers the variance when early and late arrivals have negatively related
#' marginal contributions and never biases the estimate.
#'
#' @param v Function v(S) taking a sorted integer vector of the players in S
#'   (as in game_shapley()); v(integer(0)) need not be 0.
#' @param n Number of players.
#' @param n_samples Number of random player permutations to sample (default 10000).
#' @param player_names Character vector of length n.
#' @param antithetic If TRUE, sample permutations in pairs (a permutation and its reverse);
#'   `n_samples` is then rounded up to an even number.
#' @param conf_level Coverage of the reported confidence intervals.
#' @return An S3 object of class `coop_solution`, with `std_error`, `conf_int` (n x 2) and
#'   `n_units` (the number of independent sampling units: permutations, or pairs when antithetic).
#' @references Castro, J., Gomez, D., and Tejada, J. (2009). Polynomial calculation of the Shapley
#'   value based on sampling. Computers and Operations Research 36, 1726-1730.
#' @examples
#' # Symmetric three-player majority game: every Shapley value is 1/3
#' v <- function(S) if (length(S) >= 2) 1 else 0
#' set.seed(1)
#' game_shapley_mc(v, n = 3, n_samples = 2000)
#' @export
game_shapley_mc <- function(v, n, n_samples = 10000, player_names = NULL, antithetic = FALSE, conf_level = 0.95) {
  if (!is.function(v)) stop("v must be a characteristic function v(S)")
  if (length(n) != 1 || n < 1 || n != round(n)) stop("n must be a positive whole number")
  if (n_samples < 2) stop("n_samples must be at least 2")
  if (is.null(player_names)) player_names <- paste0("Player_", seq_len(n))

  v_empty <- v(integer(0))
  in_s <- logical(n)
  marginals <- function(perm) {
    out <- numeric(n)
    in_s[] <- FALSE
    v_prev <- v_empty
    for (p in perm) {
      in_s[p] <- TRUE
      v_curr <- v(which(in_s))
      out[p] <- v_curr - v_prev
      v_prev <- v_curr
    }
    out
  }

  n_units <- if (antithetic) ceiling(n_samples / 2) else n_samples
  # running mean and sum of squared deviations (Welford 1962): exact zero variance stays zero
  est_phi <- numeric(n); ssd <- numeric(n)
  for (s in seq_len(n_units)) {
    perm <- sample.int(n)
    u <- if (antithetic) (marginals(perm) + marginals(rev(perm))) / 2 else marginals(perm)
    delta <- u - est_phi
    est_phi <- est_phi + delta / s
    ssd <- ssd + delta * (u - est_phi)
  }

  # Each permutation's marginals sum to v(N) - v(empty), so the estimate is
  # efficient exactly; no correction is needed.
  se <- sqrt(pmax(ssd, 0) / (n_units - 1) / n_units)
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  ci <- cbind(lower = est_phi - z * se, upper = est_phi + z * se)
  names(est_phi) <- names(se) <- rownames(ci) <- player_names
  grand_v <- v(seq_len(n))
  n_perm <- if (antithetic) 2 * n_units else n_units

  out <- list(
    concept = sprintf("Shapley Value (Monte Carlo %d Samples%s)", n_perm, if (antithetic) ", antithetic pairs" else ""),
    allocations = est_phi,
    grand_value = grand_v,
    n_players = n,
    std_error = se,
    conf_int = ci,
    conf_level = conf_level,
    n_units = n_units
  )
  class(out) <- "coop_solution"
  return(out)
}

#' Owen Value for Games with Coalition Structures (A Priori Unions)
#'
#' Evaluates the Owen value when players are partitioned into strategic unions.
#'
#' @param v Characteristic vector of length 2^n or function v(S).
#' @param partition List of player vectors that together name every player in 1:n exactly once, or a
#'   membership vector of length n.
#' @param n Number of players.
#' @param player_names Character vector of length n.
#' @return An S3 object of class `coop_solution`.
#' @references Owen, G. (1977). Values of games with a priori unions. In Mathematical Economics and Game
#'   Theory, 76-88. Springer.
#' @examples
#' # v is indexed by coalition mask: empty, {1}, {2}, {1,2}, {3}, {1,3}, {2,3}, {1,2,3}
#' v <- c(0, 0, 0, 4, 0, 3, 2, 6)
#' # Players 1 and 2 bargain as an a priori union against player 3
#' game_owen(v, partition = list(c(1, 2), 3))
#' @export
game_owen <- function(v, partition, n = NULL, player_names = NULL) {
  if (is.numeric(v)) {
    n <- round(log2(length(v)))
    if (2^n != length(v)) stop("Length of numeric characteristic vector v must be exactly 2^n")
    v_vec <- v
    v_fn <- function(s) v_vec[sum(2^(s - 1)) + 1]
  } else if (is.function(v)) {
    if (is.null(n)) stop("n must be provided when v is a function")
    v_fn <- v
  } else {
    stop("Invalid v specification")
  }

  .check_exact_n(n)
  if (is.null(player_names)) player_names <- paste0("Player_", seq_len(n))

  partition <- .as_partition(partition, n)
  m <- length(partition)
  owen_val <- numeric(n)
  names(owen_val) <- player_names
  m_fact <- factorial(m)

  for (k in seq_len(m)) {
    b_k <- partition[[k]]
    size_bk <- length(b_k)
    bk_fact <- factorial(size_bk)

    for (i in b_k) {
      val_i <- 0
      other_bk <- setdiff(b_k, i)
      size_other_bk <- length(other_bk)

      other_unions <- setdiff(seq_len(m), k)
      n_other_unions <- length(other_unions)
      total_r <- 2^n_other_unions
      total_t <- 2^size_other_bk

      for (mask_r in 0:(total_r - 1)) {
        r_unions <- other_unions[which(as.logical(intToBits(mask_r)[seq_len(n_other_unions)]))]
        r_size <- length(r_unions)
        w_r <- (factorial(r_size) * factorial(m - r_size - 1)) / m_fact
        players_in_r <- if (r_size > 0) unlist(partition[r_unions]) else integer(0)

        for (mask_t in 0:(total_t - 1)) {
          t_players <- other_bk[which(as.logical(intToBits(mask_t)[seq_len(size_other_bk)]))]
          t_size <- length(t_players)
          w_t <- (factorial(t_size) * factorial(size_bk - t_size - 1)) / bk_fact

          coalition_base <- sort.int(c(players_in_r, t_players))
          coalition_with_i <- sort.int(c(coalition_base, i))

          marginal <- v_fn(coalition_with_i) - v_fn(coalition_base)
          val_i <- val_i + (w_r * w_t * marginal)
        }
      }
      owen_val[i] <- val_i
    }
  }

  out <- list(
    concept = "Owen Value (A Priori Unions)",
    allocations = owen_val,
    grand_value = v_fn(seq_len(n)),
    partition = partition,
    n_players = n
  )
  class(out) <- "coop_solution"
  return(out)
}

#' Check Core Inclusion and Compute Coalition Excesses
#'
#' An imputation x is in the core iff e(S, x) = v(S) - x(S) <= 0 for all S.
#'
#' @param x Imputation vector of length n summing to v(N).
#' @param v Characteristic vector of length 2^n or function v(S).
#' @return A list with in_core, max_excess, and excesses table.
#' @examples
#' # v is indexed by coalition mask: empty, {1}, {2}, {1,2}, {3}, {1,3}, {2,3}, {1,2,3}
#' v <- c(0, 0, 0, 4, 0, 3, 2, 6)
#' game_core_check(c(3, 2, 1), v)$in_core
#' @export
game_core_check <- function(x, v) {
  n <- length(x)
  .check_exact_n(n)
  total_coalitions <- 2^n

  if (is.function(v)) {
    v_vec <- numeric(total_coalitions)
    for (mask in 0:(total_coalitions - 1)) {
      players <- which(as.logical(intToBits(mask)[seq_len(n)]))
      v_vec[mask + 1] <- v(players)
    }
  } else {
    if (length(v) != total_coalitions) stop("v must have length 2^length(x), one value per coalition")
    v_vec <- v
  }

  eff_error <- abs(sum(x) - v_vec[total_coalitions])
  if (n == 1) {
    # No proper nonempty coalition: the core is the efficient allocation
    return(list(in_core = eff_error <= 1e-8, max_excess = NA_real_,
                efficiency_error = eff_error, excesses = data.frame()))
  }

  res <- vector("list", total_coalitions - 2)
  idx <- 1

  for (mask in seq_len(total_coalitions - 2)) {
    players <- which(as.logical(intToBits(mask)[seq_len(n)]))
    v_s <- v_vec[mask + 1]
    x_s <- sum(x[players])
    excess <- v_s - x_s
    res[[idx]] <- list(
      mask = mask,
      size = length(players),
      coalition = paste(players, collapse = ","),
      v_s = v_s,
      x_s = x_s,
      excess = excess
    )
    idx <- idx + 1
  }

  df_excess <- do.call(rbind.data.frame, res)
  max_ex <- max(df_excess$excess)

  return(list(
    in_core = (max_ex <= 1e-8 && eff_error <= 1e-8),
    max_excess = max_ex,
    efficiency_error = eff_error,
    excesses = df_excess[order(df_excess$excess, decreasing = TRUE), ]
  ))
}

# Exact 2^n enumeration: bitwShiftL() returns NA from n = 31 and intToBits() silently
# drops bits beyond 31, and the R loops are impractical well before that.
.check_exact_n <- function(n) {
  if (n > 25) stop("Exact 2^n enumeration requires n <= 25; use game_shapley_mc() for larger games")
  invisible(n)
}
