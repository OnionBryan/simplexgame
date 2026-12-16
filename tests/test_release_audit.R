# Regression tests for the 0.1.0 release audit: each block reproduces a case that used to give a
# wrong or silent answer and compares it with a value obtained independently of the code under test.

library(simplexgame)

fails <- character()
check <- function(ok, desc) {
  if (isTRUE(ok)) cat(sprintf("[PASS] %s\n", desc))
  else {
    cat(sprintf("[FAIL] %s\n", desc))
    fails <<- c(fails, desc)
  }
}
near <- function(a, b, tol = 1e-10) max(abs(a - b)) <= tol
fails_with <- function(expr, pattern) {
  msg <- tryCatch({ expr; NA_character_ }, error = function(e) conditionMessage(e))
  !is.na(msg) && grepl(pattern, msg)
}
warns_with <- function(expr, pattern) {
  seen <- FALSE
  withCallingHandlers(expr, warning = function(w) {
    if (grepl(pattern, conditionMessage(w))) seen <<- TRUE
    invokeRestart("muffleWarning")
  })
  seen
}

cat("=== Trajectories ===\n")
A <- matrix(c(-1, 2, 0, 1), 2, byrow = TRUE)
tr <- replicator_trajectory(c(0.8, 0.2), A, t_max = 1, dt = 0.1)
speed_at <- apply(tr[, c("p1", "p2")], 1, function(p) {
  f <- as.numeric(A %*% p); sqrt(sum((p * (f - sum(p * f)))^2))
})
check(near(tr$speed, speed_at, 1e-12), "replicator_trajectory: speed belongs to the state in the same row")
check(warns_with(adaptive_replicator_trajectory(c(0.8, 0.2), A, t_max = 50, max_steps = 5), "max_steps"),
      "adaptive_replicator_trajectory warns when max_steps ends the run early")
check(!warns_with(adaptive_replicator_trajectory(c(0.8, 0.2), A, t_max = 5), "."),
      "a run that reaches t_max, or converges, gives no warning")

cat("\n=== Rest points close to one another ===\n")
for (C in c(100, 1e4)) {
  hd <- matrix(c((2 - C) / 2, 2, 0, 1), 2, byrow = TRUE)    # Hawk-Dove, V = 2: mixed ESS at V / C
  eq <- find_simplex_equilibria(hd)
  p <- sort(vapply(eq, function(e) e$state[1], 0))
  check(length(eq) == 3 && near(p, c(0, 2 / C, 1), 1e-9),
        sprintf("Hawk-Dove with V/C = %g: both vertices and the mixed ESS are found", 2 / C))
}

cat("\n=== Cooperative games ===\n")
v <- c(0, 0, 0, 4, 0, 3, 2, 6)
check(fails_with(game_owen(v, list(c(1, 2), c(2, 3))), "partition"), "game_owen refuses unions that share a player")
check(fails_with(game_owen(v, list(c(1, 2))), "partition"), "game_owen refuses unions that leave a player out")
check(fails_with(game_owen(v[-1], list(1, 2, 3)), "2\\^n"), "game_owen refuses a vector that is not of length 2^n")
check(near(game_owen(v, c("a", "a", "b"))$allocations, game_owen(v, list(c(1, 2), 3))$allocations, 1e-12),
      "game_owen accepts a membership vector")
cost <- as.data.frame(game_shapley(-v))
check(near(cost$share, -game_shapley(v)$allocations / -6, 1e-12) && near(sum(cost$share), 1),
      "shares of a cost game are shares of v(N) < 0")
check(all(is.na(as.data.frame(game_shapley(c(0, 1, 1, 0)))$share)), "shares are undefined when v(N) = 0")
check(fails_with(game_core_check(c(1, 2), c(0, 1, 2)), "2\\^length"), "game_core_check needs one value per coalition")
check(fails_with(multilinear_extension(c(0.5, 0.5), c(0, 1, 2)), "2\\^n"), "multilinear_extension needs one value per coalition")

one <- c(0, 5)
check(near(game_core_bounds(one)$bounds, c(5, 5)) && near(game_cost_of_stability(one)$cost, 0) &&
        near(game_nucleolus(one)$allocations, 5) && game_least_core(one)$least_core_allocation == 5,
      "one-player games have the obvious solution")
check(fails_with(game_least_core(function(S) length(S), n = 13), "n <= 12"), "game_least_core refuses n > 12")
set.seed(4)
ok <- TRUE
for (n in 3:6) for (k in 1:5) {
  g <- c(0, round(runif(2^n - 1) * 100))
  nu <- game_nucleolus(g)
  ok <- ok && grepl("^Nucleolus", nu$concept) && game_kohlberg_check(nu$allocations, g, tol = 1e-5)$satisfied
}
check(ok, "the nucleolus is completed and passes Kohlberg's criterion on random games")

cat("\n=== Bilinear saddle points ===\n")
set.seed(1)
worst <- 0
for (k in 1:10) {
  M <- matrix(runif(400), 20); cc <- runif(20); bb <- runif(20)
  e <- ky_fan_minimax(M, cc, bb); r <- ky_fan_minimax(M, cc, bb, engine = "r", max_iter = 50000)
  nat <- ky_fan_minimax(M, cc, bb, engine = "native")
  worst <- max(worst, abs(r$value - e$value), abs(nat$value - e$value))
}
check(worst < 1e-4, "the extragradient and compiled engines reach the value of the linear program (20 x 20)")
check(nat$iterations < 1000, "engine = \"native\" reports the iterations it used")
# duality gap: both players' best replies to the returned strategies give the same value
f_x <- as.numeric(M %*% e$col_strategy) + cc - sum(bb * e$col_strategy)
f_y <- as.numeric(t(M) %*% e$row_strategy) - bb + sum(cc * e$row_strategy)
check(near(max(f_y), min(f_x), 1e-9) && near(e$value, min(f_x), 1e-9), "no player gains by deviating from the exact solution")
check(warns_with(ky_fan_minimax(M, engine = "r", max_iter = 12), "did not reach"), "an unfinished extragradient run gives a warning")
check(fails_with(ky_fan_minimax(M, c = 1:3), "length"), "ky_fan_minimax checks the length of c and b")

cat("\n=== Compositions ===\n")
check(fails_with(multiplicative_zero_replacement(c(0.2, NA, 0.8)), "finite"), "a missing part is an error, not a zero")
check(fails_with(multiplicative_zero_replacement(c(0.5, -0.1, 0.6)), "non-negative"), "a negative part is an error, not a zero")
check(fails_with(multiplicative_zero_replacement(c(0, 0, 1), delta = 0.5), "smaller delta"), "a delta that uses up the unit is an error")
r <- multiplicative_zero_replacement(c(0, 0, 3, 1), delta = 0.01)
check(near(r, c(0.01, 0.01, 0.98 * 0.75, 0.98 * 0.25), 1e-15), "delta is used as given")

cat("\n=== Von Neumann growth ===\n")
set.seed(3)
D <- diag(4) + 0.1; M4 <- matrix(runif(16), 4); M4 <- M4 + t(M4)
g <- von_neumann_dirac_growth(D, M4, steps = 25)            # stops well before convergence
Dp <- as.numeric(D %*% g$psi); Mp <- as.numeric(M4 %*% g$psi)
check(near(g$alpha, sum(Dp * Mp) / sum(Dp^2), 1e-12) && near(g$residual_norm, sqrt(sum((Mp - g$alpha * Dp)^2)), 1e-12),
      "alpha and the residual belong to the psi that is returned")

cat("\n=== Ihara zeta beyond 64-bit integers ===\n")
bass_numeric <- function(n, edges, u) {
  adj <- matrix(0, n, n)
  for (e in seq_len(nrow(edges))) {
    adj[edges[e, 1], edges[e, 2]] <- adj[edges[e, 1], edges[e, 2]] + 1
    adj[edges[e, 2], edges[e, 1]] <- adj[edges[e, 2], edges[e, 1]] + 1
  }
  (1 - u^2)^(nrow(edges) - n) * det(diag(n) - u * adj + u^2 * (diag(rowSums(adj)) - diag(n)))
}
horner <- function(co, u) { s <- 0; for (a in rev(co)) s <- s * u + a; s }
ok <- TRUE; ok_num <- TRUE
for (n in c(3:8, 14)) {
  kn <- t(combn(n, 2)); z <- ihara_zeta(n, kn)
  ok <- ok && identical(z$coefficients, ihara_from_spectrum(n))
  for (u in c(0.01, -0.02)) ok_num <- ok_num && near(horner(z$coefficients, u) / bass_numeric(n, kn, u), 1, 1e-9)
}
check(ok, "elimination and the Laplacian spectrum give the same polynomial for K_3 to K_8 and K_14")
check(ok_num, "and both agree with the determinant evaluated in floating point")
big <- ihara_zeta(14, t(combn(14, 2)))
check(max(abs(big$coefficients)) > 2^63, "K_14 has coefficients beyond 64-bit integers")
small <- ihara_zeta(6, t(combn(6, 2)))
check(identical(small$coefficients_str, format(small$coefficients, scientific = FALSE, trim = TRUE)),
      "the decimal strings are the coefficients")
set.seed(5)
mg <- cbind(sample.int(7, 14, TRUE), sample.int(7, 14, TRUE))   # multigraph with loops
zm <- ihara_zeta(7, mg)$coefficients
check(near(vapply(c(0.05, -0.1), function(u) horner(zm, u) / bass_numeric(7, mg, u), 0), 1, 1e-9),
      "a random multigraph with loops agrees with the determinant")
check(near(ihara_zeta(5, cbind(1:4, 2:5))$coefficients, c(1, rep(0, 8))), "a tree has no cycles: the reciprocal zeta is 1")
check(fails_with(ihara_from_spectrum(90), "largest double"), "coefficients beyond the largest double are an error")

cat("\n=== Moments, primes and trees ===\n")
catalan <- function(m) exp(lchoose(2 * m, m) - log(m + 1))
check(identical(sato_tate_moment(40), 6564120420) && identical(sato_tate_moment(60), 3814986502092304),
      "Sato-Tate moments are exact beyond 32-bit integers")
check(near(sato_tate_moment(400) / catalan(200), 1, 1e-11) && sato_tate_moment(401) == 0 && sato_tate_moment(1200) == Inf,
      "large moments follow the Catalan numbers up to the largest double")
check(all(vapply(c(1, 4, 9, 15, 21, 561), function(p) fails_with(ec_frobenius_trace(1, 1, p), "prime") &&
                   fails_with(newton_slopes(0, p), "prime") && fails_with(bruhat_tits_tree(p, 1, 1, 1), "prime"), TRUE)),
      "composite moduli are refused")
count <- function(a, b, p) { x <- 0:(p - 1); 1 + sum(outer((x^2) %% p, (x^3 + a * x + b) %% p, "==")) }
primes <- c(3, 5, 7, 11, 13, 31, 61)
check(all(vapply(primes, function(p) ec_point_count(2, 3, p) == count(2, 3, p) &&
                   abs(ec_frobenius_trace(2, 3, p)$ap) <= 2 * sqrt(p), TRUE)),
      "point counts equal direct enumeration and obey Hasse's bound")
check(ec_frobenius_trace(0, 0, 7)$ap == 0 && abs(ec_frobenius_trace(-3, 2, 7)$ap) == 1,
      "singular reductions give the trace 0 (cusp) or +-1 (node)")
bt <- bruhat_tits_tree(2, 80, 1, 1)
check(bt$sphere == 3 * 2^79 && bt$ball == 3 * 2^80 - 2, "Bruhat-Tits spheres and balls beyond 64-bit integers")
b <- simplex_betti(65536)
check(b$edges == 65536 * 65535 / 2 && b$b1 == b$edges - 65535 && fails_with(simplex_betti(65537), "65536"),
      "edge counts of large complete graphs do not overflow")

cat("\n=== Input checks ===\n")
check(fails_with(smith_normal_form(matrix(c(0.5, 1, 1, 1), 2)), "whole numbers") &&
        fails_with(ec_point_count(1, 1, 5.5), "whole numbers") && fails_with(nilpotent_flow(NA, 1, 1), "whole numbers") &&
        fails_with(homology_profile(list(c(1, 2.5)), 0), "whole numbers"),
      "fractions and missing values are refused by the integer kernels")
check(fails_with(critical_group(3, cbind(1:2, 2:3, 1)), "two-column") && fails_with(ihara_zeta(3, 1:6), "two-column"),
      "edges must be a two-column matrix")
check(fails_with(ihara_zeta(2, cbind(1, 3)), "1\\.\\.nv"), "edges must name existing vertices")
check(fails_with(dp_knapsack(c(1, NA), c(1, 1), 2), "missing") && fails_with(dp_knapsack(1, 1, -1), "nonnegative") &&
        fails_with(lp_max_le(c(1, NA), diag(2), c(1, 1)), "missing") && fails_with(dp_allocate(matrix(NA_real_, 1, 2), 1), "missing"),
      "the optimizers refuse missing values and a negative capacity")
unb <- lp_max_le(c(1, 1), matrix(c(1, -1), 1), 1)
check(unb$status == -1 && is.na(unb$objective) && all(is.na(unb$solution)), "an unbounded program returns no solution")

cat(sprintf("\n%d checks failed\n", length(fails)))
if (length(fails)) stop("FAILED: ", paste(fails, collapse = "; "))
