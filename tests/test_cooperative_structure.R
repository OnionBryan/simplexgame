# Dividends, game properties, the Myerson value, the tau-value, the prekernel and the Monte Carlo
# Shapley standard errors, each against a closed form, a theorem or an independent computation.

library(simplexgame)

fails <- character(0)
check <- function(ok, desc) {
  cat(sprintf("[%s] %s\n", if (isTRUE(ok)) "PASS" else "FAIL", desc))
  if (!isTRUE(ok)) fails <<- c(fails, desc)
}
near <- function(a, b, tol = 1e-9) isTRUE(all(abs(as.numeric(a) - as.numeric(b)) <= tol))
vec_of <- function(n, f) vapply(0:(2^n - 1), function(m) f(which(as.logical(intToBits(m)[1:n]))), 0)
mask_of <- function(S) sum(2^(S - 1))

glove <- vec_of(3, function(S) as.numeric(1 %in% S && any(c(2, 3) %in% S)))
maj <- vec_of(3, function(S) as.numeric(length(S) >= 2))
set.seed(11)
rnd <- function(n) { v <- c(0, runif(2^n - 1, 0, 10)); v }

## Harsanyi dividends
d <- harsanyi_dividends(glove)
want <- numeric(8); want[mask_of(c(1, 2)) + 1] <- 1; want[mask_of(c(1, 3)) + 1] <- 1; want[mask_of(1:3) + 1] <- -1
check(near(d, want), "dividends of the glove game: d(12) = d(13) = 1, d(123) = -1")
# the defining alternating sum, coalition by coalition, on a random 5-player game
v5 <- rnd(5)
brute <- vapply(0:31, function(S) {
  sub <- Filter(function(T) bitwAnd(T, S) == T, 0:31)
  sum(vapply(sub, function(T) (-1)^(sum(as.integer(intToBits(S)[1:5])) - sum(as.integer(intToBits(T)[1:5]))) * v5[T + 1], 0))
}, 0)
check(near(harsanyi_dividends(v5), brute, 1e-9), "dividends equal the alternating subset sum (random 5-player game)")
check(near(game_from_dividends(harsanyi_dividends(v5)), v5, 1e-9), "game_from_dividends inverts harsanyi_dividends")
# Shapley value = each coalition's dividend shared equally among its members (Harsanyi 1959)
d5 <- harsanyi_dividends(v5)
phi_div <- vapply(1:5, function(i) sum(vapply(1:31, function(S) {
  mem <- which(as.logical(intToBits(S)[1:5])); if (i %in% mem) d5[S + 1] / length(mem) else 0 }, 0)), 0)
check(near(phi_div, game_shapley(v5, engine = "r")$allocations, 1e-9), "Shapley value = equal division of dividends")
# a unanimity game u_T has the single dividend d(T) = 1
uT <- vec_of(4, function(S) as.numeric(all(c(2, 4) %in% S)))
check(near(harsanyi_dividends(uT), replace(numeric(16), mask_of(c(2, 4)) + 1, 1)), "unanimity game has one unit dividend")
check(near(harsanyi_dividends(function(S) length(S)^2, n = 4), harsanyi_dividends(vec_of(4, function(S) length(S)^2))),
      "dividends accept a function v(S)")

## Properties
pc <- game_properties(vec_of(4, function(S) length(S)^2))
check(pc$convex && pc$superadditive && pc$monotone && pc$balanced && pc$essential && !pc$zero_normalized,
      "v(S) = |S|^2: convex, superadditive, monotone, balanced, essential, not zero-normalized")
pm <- game_properties(maj)
check(pm$superadditive && pm$monotone && !pm$convex && !pm$balanced && pm$zero_normalized,
      "three-player majority: superadditive and monotone, not convex, empty core")
check(near(pm$least_core_epsilon, 1/3, 1e-6), "majority game: least-core epsilon 1/3")
pg <- game_properties(glove)
check(pg$balanced && !pg$convex && pg$superadditive, "glove game: nonempty core, superadditive, not convex")
check(near(pg$violations$convex$shortfall, 1), "glove game: convexity fails by 1, reported as a witness")
# a game that is not superadditive: v(1) = v(2) = 1, v(12) = 1
ns <- game_properties(c(0, 1, 1, 1))
check(!ns$superadditive && near(ns$violations$superadditive$shortfall, 1) && ns$monotone,
      "v(1) = v(2) = v(12) = 1: superadditivity fails by 1")
nm <- game_properties(c(0, 2, 0, 1))
check(!nm$monotone && near(nm$violations$monotone$shortfall, 1), "v(1) = 2, v(12) = 1: monotonicity fails by 1")
# Shapley (1971): the Shapley value of a convex game is in its core
set.seed(3)
w <- runif(5, 1, 4); vconv <- vec_of(5, function(S) sum(w[S])^2)
check(game_properties(vconv)$convex, "v(S) = (sum of weights)^2 is convex")
check(game_core_check(game_shapley(vconv)$allocations, vconv)$in_core, "Shapley value of a convex game lies in the core")
# convexity by the definition on all nested pairs agrees with the pairwise test (random 4-player games)
conv_def <- function(v, n) {
  for (S in 0:(2^n - 1)) for (T in 0:(2^n - 1)) if (bitwAnd(S, T) == S) for (i in 0:(n - 1)) {
    b <- 2^i; if (bitwAnd(T, b) == 0 && v[S + b + 1] - v[S + 1] > v[T + b + 1] - v[T + 1] + 1e-9) return(FALSE) }
  TRUE
}
agree <- TRUE
for (r in 1:30) { v4 <- if (r %% 2) rnd(4) else vec_of(4, function(S) sum(runif(1) + S)^1.5 * 0 + length(S)^(1 + r / 30)); agree <- agree && (game_properties(v4)$convex == conv_def(v4, 4)) }
check(agree, "pairwise convexity test = definition on nested coalitions (30 games)")
# superadditivity by brute force over disjoint pairs
sup_def <- function(v, n) { for (S in 1:(2^n - 1)) for (T in 1:(2^n - 1)) if (bitwAnd(S, T) == 0 && v[S + T + 1] < v[S + 1] + v[T + 1] - 1e-9) return(FALSE); TRUE }
agree <- TRUE
for (r in 1:30) { v4 <- if (r %% 2) rnd(4) else vec_of(4, function(S) length(S)^(0.6 + r / 20)); agree <- agree && (game_properties(v4)$superadditive == sup_def(v4, 4)) }
check(agree, "superadditivity test = brute force over disjoint pairs (30 games)")

## Myerson value
my <- game_myerson(maj, rbind(c(1, 2), c(2, 3)))
check(near(my$allocations, c(1/6, 2/3, 1/6)), "Myerson value, majority game on the line 1-2-3: (1/6, 2/3, 1/6)")
check(near(my$restricted_game[mask_of(c(1, 3)) + 1], 0), "restricted game: the unlinked pair {1,3} is worth v(1) + v(3) = 0")
full <- which(upper.tri(matrix(0, 5, 5)), arr.ind = TRUE)
check(near(game_myerson(v5, full)$allocations, game_shapley(v5)$allocations, 1e-9), "complete graph: Myerson value = Shapley value")
check(near(game_myerson(v5, matrix(0, 0, 2))$allocations, v5[2^(0:4) + 1]), "empty graph: each player gets v({i})")
A <- matrix(0, 5, 5); A[1, 2] <- A[2, 3] <- A[4, 5] <- 1
mA <- game_myerson(v5, A)
check(near(sum(mA$allocations[1:3]), v5[mask_of(1:3) + 1]) && near(sum(mA$allocations[4:5]), v5[mask_of(4:5) + 1]),
      "component efficiency: each component of the graph shares exactly its own value")
check(identical(lapply(mA$components, as.integer), list(1:3, 4:5)), "components of the graph are reported")
# fairness (Myerson 1977): deleting a link changes its two endpoints' payoffs equally
g1 <- rbind(c(1, 2), c(2, 3), c(3, 4), c(1, 4), c(2, 5)); g0 <- g1[-2, ]
dlt <- game_myerson(v5, g1)$allocations - game_myerson(v5, g0)$allocations
check(near(dlt[2], dlt[3], 1e-9), "fairness: deleting link 2-3 changes players 2 and 3 by the same amount")
check(near(game_myerson(v5, g1)$allocations, game_myerson(v5, g1[, 2:1])$allocations), "links are undirected")

## Tau-value
# bankruptcy game, estate 200, claims (100, 200, 300): the tau-value is the adjusted proportional rule
# (Curiel, Maschler and Tijs 1987): minimal rights 0, claims truncated at the estate (100, 200, 200), so (40, 80, 80)
cl <- c(100, 200, 300); E <- 200
bank <- vec_of(3, function(S) max(0, E - sum(cl[setdiff(1:3, S)])))
tv <- game_tau_value(bank)
check(near(tv$allocations, c(40, 80, 80)) && tv$quasi_balanced, "tau-value of a bankruptcy game = adjusted proportional rule (40, 80, 80)")
check(near(tv$utopia, c(100, 200, 200)) && near(tv$minimal_rights, c(0, 0, 0)), "bankruptcy game: utopia payoffs and minimal rights")
check(near(game_tau_value(glove)$allocations, c(1, 0, 0)), "tau-value of the glove game is its core point (1, 0, 0)")
check(near(game_tau_value(c(0, 1, 2, 7))$allocations, c(3, 4)), "two players: tau-value = standard solution, equal split of the surplus")
check(!game_tau_value(maj)$quasi_balanced || near(game_tau_value(maj)$allocations, rep(1/3, 3)), "majority game: symmetric tau-value when defined")
check(near(sum(game_tau_value(vconv)$allocations), vconv[32], 1e-9), "tau-value is efficient (convex game)")

## Prekernel
# the nucleolus lies in the prekernel (bankruptcy games: nucleolus = Talmud rule, Aumann and Maschler 1985)
for (E2 in c(100, 200, 300)) {
  b2 <- vec_of(3, function(S) max(0, E2 - sum(cl[setdiff(1:3, S)])))
  pk <- game_prekernel_check(game_nucleolus(b2)$allocations, b2)
  check(pk$in_prekernel, sprintf("nucleolus of the bankruptcy game (estate %d) is in the prekernel", E2))
}
pk5 <- game_prekernel_check(game_nucleolus(vconv)$allocations, vconv)
check(pk5$in_prekernel, "nucleolus of a convex 5-player game is in the prekernel")
check(!game_prekernel_check(c(1, 0, 0) * bank[8], bank)$in_prekernel, "giving one claimant the whole estate is not in the prekernel")
# symmetric game: the equal split balances every pair
check(near(game_prekernel_check(rep(1/3, 3), maj)$max_imbalance, 0), "majority game: equal split has s_ij = s_ji")
s <- game_prekernel_check(c(0.5, 0.3, 0.2), maj)$surplus
check(near(s[1, 2], max(0 - 0.5, 1 - 0.7)) && near(s[2, 1], max(0 - 0.3, 1 - 0.5)), "maximum surpluses match the definition by hand")

## Monte Carlo Shapley: standard errors and antithetic pairs
set.seed(42)
vf <- function(S) sum(w[S])^2
exact <- game_shapley(vconv)$allocations
mc <- game_shapley_mc(vf, 5, n_samples = 4000)
check(near(sum(mc$allocations), vconv[32], 1e-8), "Monte Carlo estimate is exactly efficient")
check(all(abs(mc$allocations - exact) <= 4 * mc$std_error), "Monte Carlo estimate within 4 standard errors of the exact value")
check(all(mc$conf_int[, 1] < mc$allocations & mc$allocations < mc$conf_int[, 2]) && mc$n_units == 4000, "confidence intervals bracket the estimate")
# the reported standard error matches the spread of repeated estimates
reps <- t(replicate(200, game_shapley_mc(vf, 5, n_samples = 200)$allocations))
se200 <- colMeans(t(replicate(40, game_shapley_mc(vf, 5, n_samples = 200)$std_error)))
check(all(abs(apply(reps, 2, sd) / se200 - 1) < 0.2), "reported standard error = spread of repeated estimates (within 20%)")
an <- game_shapley_mc(vf, 5, n_samples = 4000, antithetic = TRUE)
check(an$n_units == 2000 && near(sum(an$allocations), vconv[32], 1e-8) && all(abs(an$allocations - exact) <= 4 * an$std_error + 1e-9),
      "antithetic pairs: efficient and within 4 standard errors of the exact value")
# a game with additive values has zero sampling variance; a quadratic one is exact under antithetic pairs
add <- game_shapley_mc(function(S) sum(w[S]), 5, n_samples = 50)
check(near(add$allocations, w) && near(add$std_error, 0), "additive game: every permutation gives the exact value")
qa <- game_shapley_mc(vf, 5, n_samples = 10, antithetic = TRUE)
check(near(qa$allocations, exact, 1e-9) && near(qa$std_error, 0, 1e-9), "quadratic game: one antithetic pair is exact (zero variance)")

## Input checks
check(inherits(try(game_banzhaf(c(0, 1, 1)), silent = TRUE), "try-error"), "Banzhaf rejects a vector whose length is not 2^n")
check(inherits(try(game_myerson(maj, rbind(c(1, 4))), silent = TRUE), "try-error"), "Myerson rejects a link to a player outside 1..n")
check(inherits(try(game_prekernel_check(c(1, 0), maj), silent = TRUE), "try-error"), "prekernel check rejects an allocation of the wrong length")

cat(sprintf("\n%d checks failed\n", length(fails)))
if (length(fails)) stop("FAILED: ", paste(fails, collapse = "; "))
