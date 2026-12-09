# Regression tests for the v0.1.0 pre-release review fixes

library(simplexgame)

check <- function(cond, msg) {
  if (!isTRUE(cond)) stop("Assertion failed: ", msg)
  cat("[PASS] ", msg, "\n", sep = "")
}

cat("=== Zero replacement on unclosed input (Martin-Fernandez et al. 2003) ===\n")
r_counts <- multiplicative_zero_replacement(c(0, 10, 20))
r_closed <- multiplicative_zero_replacement(c(0, 1 / 3, 2 / 3))
check(all(r_counts > 0) && abs(sum(r_counts) - 1) < 1e-12, "counts give a positive closed composition")
check(max(abs(r_counts - r_closed)) < 1e-12, "counts and their closure give the same replacement")
check(abs(log(r_counts[3] / r_counts[2]) - log(2)) < 1e-12, "log-ratio among nonzero parts preserved")
check(all(is.finite(clr_transform(c(0, 10, 20)))), "clr_transform of counts with a zero is finite")
m <- multiplicative_zero_replacement(rbind(c(0, 3, 7), c(5, 0, 0)))
check(all(m > 0) && max(abs(rowSums(m) - 1)) < 1e-12, "matrix rows replaced and closed")

cat("\n=== Owen value and core check on degenerate structures ===\n")
v <- c(0, 1, 2, 4, 3, 5, 6, 10)
sh <- game_shapley(v)$allocations
check(max(abs(game_owen(v, list(1, 2, 3))$allocations - sh)) < 1e-12, "Owen with singleton unions = Shapley")
check(max(abs(game_owen(v, list(1:3))$allocations - sh)) < 1e-12, "Owen with one grand union = Shapley")
ow <- game_owen(v, list(1:2, 3))$allocations
check(abs(sum(ow) - v[8]) < 1e-12, "Owen value is efficient")
c1 <- game_core_check(5, c(0, 5))
check(isTRUE(c1$in_core) && nrow(c1$excesses) == 0, "one-player core: efficient allocation, no proper coalitions")
check(!isTRUE(game_core_check(4, c(0, 5))$in_core), "one-player core rejects an inefficient allocation")

cat("\n=== Exact 2^n enumeration guard ===\n")
check(inherits(tryCatch(game_shapley(function(S) length(S), n = 26), error = function(e) e), "error"),
      "game_shapley refuses n > 25 instead of overflowing")
check(inherits(tryCatch(game_core_check(rep(1, 26), function(S) 0), error = function(e) e), "error"),
      "game_core_check refuses n > 25")

cat("\n=== Monte Carlo Shapley ===\n")
vf <- function(S) if (length(S) == 0) 0 else v[sum(2^(S - 1)) + 1]
v_sorted_only <- function(S) { if (is.unsorted(S)) stop("unsorted coalition"); vf(S) }
set.seed(1)
mc <- game_shapley_mc(v_sorted_only, 3, n_samples = 4000)$allocations
check(TRUE, "v(S) always receives sorted coalitions")
check(max(abs(mc - sh)) < 0.1, "MC estimate close to the exact Shapley value")
v_shift <- function(S) vf(S) + 1   # v(empty) = 1: Shapley value unchanged
set.seed(1)
mc_shift <- game_shapley_mc(v_shift, 3, n_samples = 4000)$allocations
check(abs(sum(mc_shift) - (v_shift(1:3) - v_shift(integer(0)))) < 1e-12,
      "MC estimate is exactly efficient: sums to v(N) - v(empty)")
check(max(abs(mc_shift - mc)) < 1e-12, "MC estimate invariant to a constant added to v")

cat("\n=== Continuum of rest points in support enumeration ===\n")
B <- matrix(c(1, 1, 0, 1, 1, 0, 0, 0, 1), 3, byrow = TRUE)  # strategies 1 and 2 identical
warned <- FALSE
eq <- withCallingHandlers(find_simplex_equilibria(B), warning = function(w) {
  warned <<- grepl("Continuum", conditionMessage(w)); invokeRestart("muffleWarning")
})
cont <- Filter(function(e) e$continuum_dim > 0, eq)
check(warned, "continuum faces are reported with a warning")
check(any(vapply(cont, function(e) max(abs(e$state - c(0.5, 0.5, 0))) < 1e-9, logical(1))),
      "edge {1,2} continuum represented by its minimum-norm point (1/2, 1/2, 0)")
check(any(vapply(cont, function(e) max(abs(e$state - c(0.25, 0.25, 0.5))) < 1e-9, logical(1))),
      "interior continuum x3 = 1/2 represented by (1/4, 1/4, 1/2)")
check(all(vapply(eq, function(e) sqrt(sum(replicator_deriv(e$state, B)^2)) < 1e-12, logical(1))),
      "every reported point is a rest point")
rps <- matrix(c(0, -1, 1, 1, 0, -1, -1, 1, 0), 3, byrow = TRUE)
check(all(vapply(suppressWarnings(find_simplex_equilibria(rps)), function(e) e$continuum_dim == 0, logical(1))),
      "isolated rest points carry continuum_dim 0")

cat("\n=== ESS verification ===\n")
neg <- -diag(3)   # interior ESS: x*Ay - yAy = |y - x*|^2 on the face
e_int <- check_ess(rep(1 / 3, 3), neg)
check(isTRUE(e_int$is_ess) && e_int$min_invasion_margin > 0, "interior ESS of -I confirmed by the exact test")
check(!isTRUE(check_ess(rep(1 / 3, 3), diag(3))$is_ess), "coordination game: centroid is Nash but not ESS")
pd <- matrix(c(3, 0, 5, 1), 2, byrow = TRUE)   # prisoner's dilemma payoffs to row player
e_pure <- check_ess(c(0, 1), pd)
check(isTRUE(e_pure$is_ess) && abs(e_pure$min_invasion_margin - 1) < 1e-12,
      "strict pure ESS reports its best-response gap (1)")

cat("\n=== Cash-Karp stages that leave the simplex ===\n")
fast <- matrix(c(0, 0, 0, 30, 30, 30, 0, 0, 0), 3, byrow = TRUE)  # strategy 2 dominates strongly
ck <- cash_karp_step(c(0.01, 0.98, 0.01), 1.0, function(s) replicator_deriv(s, fast))
check(isTRUE(ck$left_simplex), "an oversized step whose stage leaves the simplex is flagged")
ck_small <- cash_karp_step(c(0.3, 0.4, 0.3), 1e-3, function(s) replicator_deriv(s, fast))
check(identical(ck_small$left_simplex, FALSE), "a small interior step is not flagged")
tr <- adaptive_replicator_trajectory(c(0.45, 0.1, 0.45), fast, t_max = 5, dt_init = 1)
pcols <- tr[, c("p1", "p2", "p3")]
check(min(pcols) >= 0 && max(abs(rowSums(pcols) - 1)) < 1e-9 && tail(tr$p2, 1) > 0.999,
      "adaptive trajectory from a large first step stays on the simplex and reaches the dominant vertex")

cat("\n=== Walrasian plot method ===\n")
A_net <- matrix(c(0, 1, 0, 1, 0, 1, 0, 1, 0), 3)
wsim <- walrasian_tatonnement_rk4(p_init = c(1, 1, 1),
                                  Z = function(p) c(3 - 1.5 * p[1], 2 - p[2], 1 - 0.5 * p[3]),
                                  L = A_net - diag(rowSums(A_net)), alpha = 1, beta = 0.4, gamma = 0.5, steps = 200)
wplots <- plot(wsim)
built <- tryCatch(ggplot2::ggplot_build(wplots$energy_plot), warning = function(w) w)
check(!inherits(built, "warning"), "energy panel builds without warnings")
check(all(vapply(built$data, function(d) sum(is.finite(d$y)) > 100, logical(1))),
      "both energy series are drawn on the log axis (network energy is non-positive for L = A - D)")

cat("\n=== Exported names and syndicate loader ===\n")
new <- c("ec_frobenius_trace", "bruhat_tits_tree", "ihara_zeta", "nilpotent_flow",
         "critical_group", "smith_normal_form", "homology_profile", "dec_exterior")
check(all(new %in% getNamespaceExports("simplexgame")), "descriptive names exported")
check(identical(smith_normal_form(matrix(c(2, 4, 4, 6, 6, 12, 10, 4, 16), 3))$invariant_factors,
                smith_normal_form(t(matrix(c(2, 4, 4, 6, 6, 12, 10, 4, 16), 3)))$invariant_factors),
      "smith_normal_form invariant under transpose")
check(inherits(tryCatch(syndicate_load_panel(), error = function(e) e), "error"),
      "syndicate_load_panel() requires adviser data")
synth <- data.frame(cik = c(1, 1, 2, 2, 2), crd = c(10, 11, 10, 12, 13),
                    adviser_hq_area = c("A", "B", "A", "A", "C"))
comp <- data.frame(cik = c(1, 2), csa_or_msa = c("A", "A"), listed = c(1, 0))
pan <- syndicate_load_panel(synth, comp)
check(nrow(pan) == 5 && identical(pan$is_local, c(1L, 0L, 1L, 1L, 0L)), "synthetic panel merges and classifies locality")

cat("\n=== Walrasian tatonnement: engines, sparse Laplacian, ESS without RNG side effects ===\n")
Aw <- matrix(c(0, 1, 0, 1, 0, 1, 0, 1, 0), nrow = 3, byrow = TRUE)
Lw <- Aw - diag(rowSums(Aw))
Zf <- function(p) c(3 - 1.5 * p[1], 2 - p[2], 1 - 0.5 * p[3])
err <- tryCatch(walrasian_tatonnement_rk4(c(1, 1, 1), Z = Zf, L = Lw, steps = 5, engine = "native"),
                error = function(e) e)
check(inherits(err, "error") && grepl("static excess-demand vector", conditionMessage(err)),
      "native engine with a demand function gives an informative error")
Zv <- c(0.5, -0.2, 0.1)
s_nat <- walrasian_tatonnement_rk4(c(1, 1, 1), Z = Zv, L = Lw, steps = 200, engine = "native")
s_r <- walrasian_tatonnement_rk4(c(1, 1, 1), Z = Zv, L = Lw, steps = 200, engine = "r")
check(max(abs(s_nat$final_prices - s_r$final_prices)) < 1e-8, "native and R engines agree on a static demand vector")
if (requireNamespace("Matrix", quietly = TRUE)) {
  Ls <- Matrix::Matrix(Lw, sparse = TRUE)
  s_sp <- walrasian_tatonnement_rk4(c(1, 1, 1), Z = Zf, L = Ls, steps = 200)
  s_de <- walrasian_tatonnement_rk4(c(1, 1, 1), Z = Zf, L = Lw, steps = 200)
  check(max(abs(s_sp$final_prices - s_de$final_prices)) < 1e-12, "sparse Matrix Laplacian matches the dense one")
}
set.seed(99); before <- .Random.seed
hd <- check_ess(c(0.5, 0.5), matrix(c(-1, 2, 0, 1), nrow = 2, byrow = TRUE))
check(identical(before, .Random.seed), "check_ess leaves the caller's RNG state untouched")
check(isTRUE(hd$is_nash) && isTRUE(hd$is_ess), "Hawk-Dove mixed strategy is an ESS")
rps <- check_ess(rep(1 / 3, 3), matrix(c(0, -1, 1, 1, 0, -1, -1, 1, 0), nrow = 3, byrow = TRUE))
check(isTRUE(rps$is_nash) && !isTRUE(rps$is_ess), "rock-paper-scissors centre is Nash but not an ESS")
check(identical(check_ess(c(0.5, 0.5), matrix(c(-1, 2, 0, 1), nrow = 2, byrow = TRUE)), hd),
      "check_ess is deterministic")

cat("\nALL REVIEW-FIX REGRESSION TESTS PASSED\n")
