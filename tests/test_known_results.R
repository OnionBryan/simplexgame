# Every exported solver against a result known independently of the package (closed form or textbook).

library(simplexgame)

fails <- character(0)
check <- function(ok, desc) {
  cat(sprintf("[%s] %s\n", if (isTRUE(ok)) "PASS" else "FAIL", desc))
  if (!isTRUE(ok)) fails <<- c(fails, desc)
}
near <- function(a, b, tol = 1e-6) isTRUE(all(abs(as.numeric(a) - as.numeric(b)) <= tol))

# characteristic vector from v(S), bit i-1 of the mask is player i
vec_of <- function(n, f) vapply(0:(2^n - 1), function(m) f(which(as.logical(intToBits(m)[1:n]))), 0)

## Cooperative games
# glove game: player 1 holds a left glove, players 2 and 3 right gloves; a pair is worth 1
glove <- vec_of(3, function(S) as.numeric(1 %in% S && any(c(2, 3) %in% S)))
for (eng in c("native", "r")) {
  check(near(game_shapley(glove, engine = eng)$allocations, c(2/3, 1/6, 1/6)), paste("Shapley, glove game (", eng, ")"))
}
# majority game [2; 1, 1, 1]: Shapley 1/3 each, Banzhaf raw 1/2 each
maj <- vec_of(3, function(S) as.numeric(length(S) >= 2))
check(near(game_shapley(maj)$allocations, rep(1/3, 3)), "Shapley, three-player majority")
check(near(game_banzhaf(maj)$raw, rep(1/2, 3)), "Banzhaf raw index, three-player majority")
# weighted voting [3; 2, 1, 1]: Shapley (2/3, 1/6, 1/6); Banzhaf swings 3, 1, 1 of 4 -> raw (3/4, 1/4, 1/4)
wv <- vec_of(3, function(S) as.numeric(sum(c(2, 1, 1)[S]) >= 3))
check(near(game_shapley(wv)$allocations, c(2/3, 1/6, 1/6)), "Shapley, weighted voting [3; 2,1,1]")
check(near(game_banzhaf(wv)$raw, c(3/4, 1/4, 1/4)), "Banzhaf raw, weighted voting [3; 2,1,1]")
# Owen value: with every player its own union, and with one union of all, it equals the Shapley value
check(near(game_owen(glove, list(1, 2, 3))$allocations, c(2/3, 1/6, 1/6)), "Owen with singleton unions = Shapley")
check(near(game_owen(glove, list(1:3))$allocations, c(2/3, 1/6, 1/6)), "Owen with one union = Shapley")
# Owen, unions {1,2} and {3} on the glove game: unions play a 2-player game (each 1/2), player 3 alone gets 1/2;
# inside {1,2}: 1 gets (v(1)-0 + v(12)-v(2))/2 averaged over the union order -> computed by brute force below
owen_bf <- function(v, P) {  # average marginal contribution over union-compatible orders
  n <- length(unlist(P)); orders <- list()
  perm <- function(x) if (length(x) <= 1) list(x) else do.call(c, lapply(seq_along(x), function(i) lapply(perm(x[-i]), function(p) c(x[i], p))))
  for (uo in perm(seq_along(P))) {
    inner <- lapply(P[uo], perm)
    grid <- expand.grid(lapply(inner, seq_along))
    for (r in seq_len(nrow(grid))) orders[[length(orders) + 1]] <- unlist(mapply(function(l, k) l[[k]], inner, as.list(unlist(grid[r, ])), SIMPLIFY = FALSE))
  }
  phi <- numeric(n)
  for (o in orders) { S <- integer(0); for (p in o) { m0 <- sum(2^(S - 1)); S <- c(S, p); phi[p] <- phi[p] + v[sum(2^(S - 1)) + 1] - v[m0 + 1] } }
  phi / length(orders)
}
P <- list(c(1, 2), 3)
check(near(game_owen(glove, P)$allocations, owen_bf(glove, P)), "Owen value, unions {1,2},{3}, against enumeration of orders")
v4 <- vec_of(4, function(S) length(S)^2 + 3 * (1 %in% S) * (4 %in% S))
P4 <- list(c(1, 3), c(2, 4))
check(near(game_owen(v4, P4)$allocations, owen_bf(v4, P4)), "Owen value, 4 players, against enumeration of orders")
# multilinear extension: at t = 1/2 its gradient is the Banzhaf index; at the corners it is v(S)
check(near(multilinear_extension(c(1, 0, 1), wv), wv[1 + 1 + 4]), "multilinear extension at a corner = v(S)")
h <- 1e-6
grad <- sapply(1:3, function(i) { e <- rep(0, 3); e[i] <- h; (multilinear_extension(0.5 + e, wv) - multilinear_extension(0.5 - e, wv)) / (2 * h) })
check(near(grad, game_banzhaf(wv)$raw, 1e-5), "gradient of the multilinear extension at 1/2 = Banzhaf index")
# least core: the three-player majority game has an empty core; least core x = (1/3,1/3,1/3), epsilon* = 1/3
lc <- game_least_core(maj)
check(near(lc$epsilon_star, 1/3, 1e-6), "least core epsilon*, three-player majority")
check(near(lc$least_core_allocation, rep(1/3, 3), 1e-6), "least core allocation, three-player majority")
# glove game: the core is the single point (1, 0, 0), so epsilon* = 0
lcg <- game_least_core(glove)
check(near(lcg$epsilon_star, 0, 1e-6) && near(lcg$least_core_allocation, c(1, 0, 0), 1e-6), "least core of the glove game = its core (1,0,0)")
# nucleolus: the bankruptcy games of Aumann and Maschler (1985), claims (100, 200, 300); the nucleolus is the
# Talmud rule: estate 100 -> (33.3, 33.3, 33.3), 200 -> (50, 75, 75), 300 -> (50, 100, 150)
claims <- c(100, 200, 300)
for (case in list(list(E = 100, x = rep(100 / 3, 3)), list(E = 200, x = c(50, 75, 75)), list(E = 300, x = c(50, 100, 150)))) {
  bk <- vec_of(3, function(S) max(0, case$E - sum(claims[setdiff(1:3, S)])))
  # the LPs work on the game scaled to max |v| = 1 with tolerance 1e-6, so the accuracy is relative to the scale
  check(near(game_nucleolus(bk)$allocations, case$x, 1e-8 * max(abs(bk)) * 10), sprintf("nucleolus = Talmud rule, estate %d", case$E))
}
check(near(game_nucleolus(glove)$allocations, c(1, 0, 0), 1e-6), "nucleolus of the glove game = its core point")
check(near(game_nucleolus(maj)$allocations, rep(1/3, 3), 1e-6), "nucleolus of the majority game")
# a four-player game where the least core has to be found exactly: the LP's epsilon* is the nucleolus's
# largest excess, and no allocation does better than epsilon* on a fine random search
set.seed(7)
v4b <- vec_of(4, function(S) if (length(S) == 0) 0 else round(10 * length(S)^1.5 + 7 * (2 %in% S) * (3 %in% S) + 5 * (1 %in% S)))
lc4 <- game_least_core(v4b)
nu4 <- game_nucleolus(v4b)$allocations
mx <- function(x) max(vapply(1:14, function(m) v4b[m + 1] - sum(x[as.logical(intToBits(m)[1:4])]), 0))
check(near(lc4$epsilon_star, mx(nu4), 1e-6), "least-core epsilon* equals the nucleolus's largest excess, 4 players")
rand <- replicate(20000, { z <- rexp(4); z / sum(z) * v4b[16] })
check(min(apply(rand, 2, mx)) >= lc4$epsilon_star - 1e-9, "no random efficient allocation beats epsilon*, 4 players")
check(game_core_check(c(1, 0, 0), glove)$in_core && !game_core_check(c(1/3, 1/3, 1/3), glove)$in_core, "core check, glove game")

## Matrix games
rps <- matrix(c(0, -1, 1, 1, 0, -1, -1, 1, 0), 3, byrow = TRUE)
s <- solve_zerosum_matrix(rps)
check(near(s$value, 0) && near(s$row_strategy, rep(1/3, 3)) && near(s$col_strategy, rep(1/3, 3)), "LP solver, rock-paper-scissors")
# 2x2 without a saddle point: value (ad - bc)/(a + d - b - c), p = (d - c)/(a + d - b - c)
A2 <- matrix(c(3, -1, -2, 4), 2, byrow = TRUE)
den <- 3 + 4 + 1 + 2
s2 <- solve_zerosum_matrix(A2)
check(near(s2$value, (3 * 4 - (-1) * (-2)) / den) && near(s2$row_strategy, c((4 + 2) / den, (3 + 1) / den)), "LP solver, 2x2 mixed closed form")
# saddle point: row 1, column 2 (value 2)
A3 <- matrix(c(3, 2, 4, 1, 0, 5), 2, byrow = TRUE)
s3 <- solve_zerosum_matrix(A3)
check(near(s3$value, 2) && near(s3$row_strategy, c(1, 0)) && near(s3$col_strategy, c(0, 1, 0)), "LP solver, pure saddle point")
for (eng in c("native", "r")) {
  rm <- regret_matching_zerosum(A2, iters = 50000, engine = eng)
  check(near(rm$value, (12 - 2) / den, 0.02), paste("regret matching value converges, 2x2 (", eng, ")"))
  # Ky Fan: min_x max_y x'Ay is the column player's... the row minimizer's value equals -(value of the game -A')
  kf <- ky_fan_minimax(A2, engine = eng, max_iter = 20000, tol = 1e-10)
  # x minimizes x'Ay: the value is the minimax of the game where the row player pays A
  check(near(kf$value, s2$value, 1e-10), paste("Ky Fan bilinear saddle value equals the LP game value (", eng, ")"))
}

## Replicator dynamics
# two strategies, A = diag(a, b): x1' = x1 x2 (a x1 - b x2); compare RK4 with a fine reference and check the
# interior rest point x1 = b / (a + b) is unstable (coordination game)
A <- diag(c(2, 1))
x <- c(0.4, 0.6)
check(near(replicator_deriv(x, A), c(0.4 * 0.6 * (2 * 0.4 - 1 * 0.6), -0.4 * 0.6 * (2 * 0.4 - 1 * 0.6))), "replicator derivative, 2x2 closed form")
# Hawk-Dove V = 2, C = 4: the mixed ESS is p(hawk) = V/C = 1/2
HD <- matrix(c((2 - 4) / 2, 2, 0, 1), 2, byrow = TRUE)
check(isTRUE(check_ess(c(0.5, 0.5), HD)$is_ess), "Hawk-Dove: (1/2, 1/2) is an ESS")
check(!isTRUE(check_ess(c(1, 0), HD)$is_ess), "Hawk-Dove: pure hawk is not an ESS")
tr <- replicator_trajectory(c(0.9, 0.1), HD, t_max = 60, dt = 0.01)
last <- as.numeric(tr[nrow(tr), grep("^p[0-9]", names(tr))])
check(near(last, c(0.5, 0.5), 1e-3), "Hawk-Dove trajectory converges to the ESS")
# rock-paper-scissors: x'.. the product x1 x2 x3 is a constant of motion
tr2 <- replicator_trajectory(c(0.5, 0.3, 0.2), rps, t_max = 20, dt = 0.005, tol = 0)
xs <- as.matrix(tr2[, grep("^p[0-9]", names(tr2))])
H <- apply(xs, 1, prod)
check(diff(range(H)) < 1e-6, sprintf("RPS: x1 x2 x3 conserved along the RK4 trajectory (range %.2e)", diff(range(H))))
# adaptive integrator against the same invariant
at <- adaptive_replicator_trajectory(c(0.5, 0.3, 0.2), rps, t_max = 20)
xa <- as.matrix(at[, grep("^p[0-9]", names(at))])
check(diff(range(apply(xa, 1, prod))) < 1e-5, "RPS: invariant conserved by the Cash-Karp integrator")
# stability: the RPS interior point has purely imaginary eigenvalues on the tangent space
st <- analyze_equilibrium_stability(rep(1/3, 3), rps)
ev <- st$eigenvalues
check(near(Re(ev), 0, 1e-6) && near(sort(abs(Im(ev))), rep(1 / sqrt(3), 2), 1e-4), "RPS: tangent eigenvalues are +/- i/sqrt(3)")

## Compositional geometry
x <- c(0.2, 0.3, 0.5); y <- c(0.6, 0.1, 0.3)
check(near(clr_inverse(clr_transform(x, zero_handling = "none")), x), "clr inverse round trip")
check(near(ilr_inverse(ilr_transform(x)), x), "ilr inverse round trip")
check(near(sqrt(sum((ilr_transform(x) - ilr_transform(y))^2)), aitchison_distance(x, y)), "ilr is an isometry for the Aitchison distance")
d_def <- sqrt(sum((log(x / exp(mean(log(x)))) - log(y / exp(mean(log(y)))))^2))
check(near(aitchison_distance(x, y), d_def), "Aitchison distance equals its clr definition")
check(near(aitchison_perturbation(x, y), x * y / sum(x * y)), "perturbation is closed componentwise product")
check(near(aitchison_powering(2, x), x^2 / sum(x^2)), "powering is closed componentwise power")
check(near(aitchison_distance(aitchison_perturbation(x, y), aitchison_perturbation(y, y)), aitchison_distance(x, y)), "Aitchison distance is perturbation invariant")
B <- helmert_ilr_basis(4)
check(near(tcrossprod(B), diag(3)) && near(B %*% rep(1, 4), rep(0, 3)), "Helmert ilr basis: 3 orthonormal rows orthogonal to 1")
# projection onto the simplex: KKT, the result is v - tau clipped at zero
v <- c(0.9, 0.6, -0.2, 0.1)
p <- project_to_simplex(v)
tau <- (sum(v[p > 0]) - 1) / sum(p > 0)
check(near(sum(p), 1) && all(p >= 0) && near(p[p > 0], v[p > 0] - tau), "Euclidean projection onto the simplex satisfies KKT")

## Von Neumann growth and tatonnement
# with D = I and M diagonal, max alpha with M psi >= alpha psi, psi >= 0 is the largest diagonal entry
g <- von_neumann_dirac_growth(diag(3), diag(c(2.5, 1.8, 1.2)), steps = 5000)
check(near(g$alpha, 2.5, 1e-10), "von Neumann growth rate, D = I, M diagonal")
# non-symmetric M: the growth rate is the Perron root of D^-1 M (Perron-Frobenius), not the largest eigenvalue of
# the symmetric part; M = [1 2; 3 1]: 1 + sqrt(6), Perron vector (0.6325, 0.7746); with D = diag(2, 1): 2.5
Mn <- matrix(c(1, 2, 3, 1), 2, byrow = TRUE)
for (md in c("rayleigh_ascent", "lagrangian_descent")) {
  gn <- von_neumann_dirac_growth(diag(2), Mn, steps = 20000, mode = md)
  check(near(gn$alpha, 1 + sqrt(6), 1e-7) && near(abs(gn$psi), c(sqrt(0.4), sqrt(0.6)), 1e-7),
        paste("von Neumann growth, non-symmetric M: Perron root and vector (", md, ")"))
  gd <- von_neumann_dirac_growth(diag(c(2, 1)), Mn, steps = 20000, mode = md)
  check(near(gd$alpha, 2.5, 1e-7), paste("von Neumann growth, D = diag(2,1): Perron root of D^-1 M (", md, ")"))
}
# tatonnement under Jost's Laplacian (L = A - D, negative semidefinite): linear demand Z(p) = a - p, uniform
# equilibrium p = a on a connected graph; the damped system must settle there
Ladj <- matrix(c(0, 1, 0, 1, 0, 1, 0, 1, 0), 3); Lj <- Ladj - diag(rowSums(Ladj))
wt <- walrasian_tatonnement_rk4(c(1, 3, 2), Z = function(p) 2 - p, L = Lj, alpha = 1, beta = 0.4, gamma = 1, dt = 0.01, steps = 4000, engine = "r")
check(near(wt$final_prices, rep(2, 3), 1e-3), "tatonnement settles at the Walrasian equilibrium (Jost Laplacian)")

cat(sprintf("\n%d checks failed\n", length(fails)))
if (length(fails)) stop("FAILED: ", paste(fails, collapse = "; "))
