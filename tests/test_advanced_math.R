# Advanced Mathematical and Theoretical Rigor Verification Suite

library(simplexgame)

pass_count <- 0
fail_count <- 0

assert_almost_equal <- function(actual, expected, tol = 1e-5, desc = "") {
  diff <- max(abs(actual - expected))
  if (diff <= tol) {
    pass_count <<- pass_count + 1
    cat(sprintf("[PASS] %s\n", desc))
  } else {
    fail_count <<- fail_count + 1
    cat(sprintf("[FAIL] %s: max diff %.8f > tol %.8f\n", desc, diff, tol))
  }
}

assert_true <- function(condition, desc = "") {
  if (isTRUE(condition)) {
    pass_count <<- pass_count + 1
    cat(sprintf("[PASS] %s\n", desc))
  } else {
    fail_count <<- fail_count + 1
    cat(sprintf("[FAIL] %s\n", desc))
  }
}

cat("=== SECTION 1: JACOBIAN & EIGENSPECTRUM STABILITY ===\n")

# Test 1.1: Analytical vs Numerical Jacobian on Random Payoff Matrix
set.seed(99)
A_rand <- matrix(stats::rnorm(9), nrow = 3, ncol = 3)
x_test <- c(0.2, 0.5, 0.3)

jac_analytic <- replicator_jacobian(x_test, A_rand)
# Numerical Jacobian check via central difference
jac_num <- matrix(0, 3, 3)
h <- 1e-6
for (j in 1:3) {
  xp <- x_test; xp[j] <- xp[j] + h
  xm <- x_test; xm[j] <- xm[j] - h
  jac_num[, j] <- (replicator_deriv(xp, A_rand) - replicator_deriv(xm, A_rand)) / (2 * h)
}
assert_almost_equal(jac_analytic, jac_num, tol = 1e-10, desc = "Analytical Jacobian matches numerical central difference")

# Test 1.2: Rock-Paper-Scissors Hamiltonian Center (Pure Imaginary Spectrum)
rps <- matrix(c(
   0, -1,  1,
   1,  0, -1,
  -1,  1,  0
), nrow = 3, byrow = TRUE)

rps_stab <- analyze_equilibrium_stability(c(1/3, 1/3, 1/3), rps)
assert_almost_equal(max(abs(Re(rps_stab$eigenvalues))), 0.0, tol = 1e-6, desc = "RPS center has zero real part eigenvalues")
assert_true(grepl("Center/Neutral", rps_stab$stability), desc = "RPS center classified as Conservative/Hamiltonian Center")

# Test 1.3: Coordination Game Sink vs Saddle
coord_game <- matrix(c(
  2, 0,
  0, 1
), nrow = 2, byrow = TRUE)
# Equilibrium 1: (1, 0)
stab_pure1 <- analyze_equilibrium_stability(c(1, 0), coord_game)
assert_true(grepl("Attractor", stab_pure1$stability), desc = "Coordination pure strategy is an Asymptotically Stable Attractor")

cat("\n=== SECTION 2: MAYNARD SMITH ESS CONDITIONS ===\n")

# Hawk-Dove Game: V = 2, C = 4
# A = [-1, 2; 0, 1]
# Mixed ESS is x* = (0.5, 0.5)
A_hd <- matrix(c(
  -1, 2,
   0, 1
), nrow = 2, byrow = TRUE)

ess_mixed <- check_ess(c(0.5, 0.5), A_hd)
assert_true(ess_mixed$is_nash, desc = "Hawk-Dove mixed strategy (0.5, 0.5) satisfies Nash condition")
assert_true(ess_mixed$is_ess, desc = "Hawk-Dove mixed strategy satisfies Maynard Smith ESS condition")

ess_pure_dove <- check_ess(c(0, 1), A_hd)
assert_true(!ess_pure_dove$is_ess, desc = "Pure Dove is strictly invaded by Hawk (not ESS)")

cat("\n=== SECTION 3: ADAPTIVE ODE INTEGRATION & MUTATION ===\n")

# Test 3.1: Adaptive Cash-Karp RK45 Trajectory
traj_adapt <- adaptive_replicator_trajectory(c(0.7, 0.2, 0.1), rps, t_max = 5.0, atol = 1e-8)
row_sums_adapt <- rowSums(traj_adapt[, c("p1", "p2", "p3")])
assert_almost_equal(row_sums_adapt, rep(1.0, nrow(traj_adapt)), tol = 1e-7, desc = "Adaptive RK45 strictly preserves simplex constraint")

# Test 3.2: Replicator-Mutator Invariant sum(dxdt) == 0
# Transition matrix Q with 10% mutation rate between all strategies
Q_mut <- matrix(c(
  0.8, 0.1, 0.1,
  0.1, 0.8, 0.1,
  0.1, 0.1, 0.8
), nrow = 3, byrow = TRUE)

mut_deriv <- replicator_mutator_deriv(c(0.3, 0.4, 0.3), rps, Q_mut)
assert_almost_equal(sum(mut_deriv), 0.0, tol = 1e-12, desc = "Replicator-Mutator dynamics conserves probability mass (sum dxdt = 0)")

cat("\n=== SECTION 4: ISOMETRIC LOG-RATIO (ILR) HILBERT SPACE ===\n")

d_dim <- 4
psi <- helmert_ilr_basis(d_dim)

# Test 4.1: Helmert Orthonormality
assert_almost_equal(psi %*% t(psi), diag(d_dim - 1), desc = "Helmert matrix satisfies Psi * Psi^T = I_{D-1}")
proj_tangent <- diag(d_dim) - matrix(1 / d_dim, d_dim, d_dim)
assert_almost_equal(t(psi) %*% psi, proj_tangent, desc = "Helmert matrix satisfies Psi^T * Psi = P_tangent")

# Test 4.2: ILR Round-trip Identity
comp_4d <- c(0.1, 0.4, 0.2, 0.3)
ilr_4d <- ilr_transform(comp_4d, psi = psi)
inv_ilr_4d <- ilr_inverse(ilr_4d, psi = psi)
assert_almost_equal(as.numeric(inv_ilr_4d), comp_4d, desc = "ILR forward-inverse roundtrip identity")

# Test 4.3: Aitchison Inner Product Isometry
comp_4d_b <- c(0.25, 0.25, 0.25, 0.25)
inner_simplex <- aitchison_inner_product(comp_4d, comp_4d_b)
ilr_b <- ilr_transform(comp_4d_b, psi = psi)
inner_euclidean <- sum(ilr_4d * ilr_b)
assert_almost_equal(inner_simplex, inner_euclidean, desc = "Aitchison inner product is isometric to Euclidean dot product in ILR space")

# Test 4.4: Simplex Confidence Ellipse strictly within Simplex
set.seed(42)
fake_broker_data <- simplex_closure(matrix(stats::rgamma(150 * 3, shape = 2), ncol = 3))
ellipse_res <- simplex_confidence_ellipse(fake_broker_data, level = 0.95)
assert_true(all(ellipse_res$contour_simplex > 0), desc = "95% ILR confidence ellipse strictly strictly inside interior of simplex")
assert_almost_equal(rowSums(ellipse_res$contour_simplex), rep(1.0, nrow(ellipse_res$contour_simplex)), desc = "Confidence ellipse contour points sum to 1.0")

cat("\n=== SECTION 5: COOPERATIVE EXTENSIONS (BANZHAF, MULTILINEAR, LEAST-CORE) ===\n")

# Weighted Majority Game [3; 2, 1, 1]: Players 1 (wt 2), 2 (wt 1), 3 (wt 1), Quota 3
v_maj <- function(s) {
  weights <- c(2, 1, 1)
  if (sum(weights[s]) >= 3) 1 else 0
}

# Test 5.1: Banzhaf Power Index
banzhaf_res <- game_banzhaf(v_maj, n = 3, player_names = c("P1_2wt", "P2_1wt", "P3_1wt"))
# Analytical Banzhaf: P1 = 3/4 = 0.75, P2 = 1/4 = 0.25, P3 = 1/4 = 0.25
assert_almost_equal(banzhaf_res$raw["P1_2wt"], 0.75, desc = "Banzhaf raw power P1 = 0.75 in [3; 2, 1, 1]")
assert_almost_equal(banzhaf_res$raw["P2_1wt"], 0.25, desc = "Banzhaf raw power P2 = 0.25 in [3; 2, 1, 1]")
assert_almost_equal(banzhaf_res$normalized["P1_2wt"], 0.60, desc = "Banzhaf normalized share P1 = 0.60")

# Test 5.2: Multilinear Extension (MLE) Consistency
# MLE at (1, 1, 0) should equal v({1, 2}) = 1
mle_12 <- multilinear_extension(c(1, 1, 0), v_maj)
assert_almost_equal(mle_12, 1.0, desc = "Multilinear extension at vertex equals discrete characteristic function")

# Test 5.3: Least Core Solver
least_core_res <- game_least_core(v_maj, n = 3)
assert_almost_equal(sum(least_core_res$least_core_allocation), 1.0, desc = "Least core allocation satisfies grand coalition efficiency sum(x*) = 1")
assert_true(is.finite(least_core_res$epsilon_star), desc = "Least core subsidy epsilon* is finite and solved")

cat("\n===================================================\n")
cat(sprintf("TOTAL TESTS: %d | PASSED: %d | FAILED: %d\n", pass_count + fail_count, pass_count, fail_count))
if (fail_count == 0) {
  cat("ALL ADVANCED MATHEMATICAL THEOREMS AND ALGORITHMS VERIFIED 100% CLEAN.\n")
} else {
  stop("FAILURES DETECTED IN ADVANCED MATH SUITE.")
}
