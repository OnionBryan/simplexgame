# Compiled solvers against closed forms: Walrasian tatonnement, von Neumann-Dirac growth,
# Ky Fan minimax (exact and extragradient) and regret matching.

library(simplexgame)

pass_count <- 0
fail_count <- 0

assert_almost_equal <- function(actual, expected, tol = 1e-4, desc = "") {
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

cat("=== SECTION 1: NETWORKED WALRASIAN TATONNEMENT (DAMPED WAVE EQUATION) ===\n")

# 3-node broker network path: 1 - 2 - 3
# Laplacian in Jost's sign, L = A - D (the sign the model's + beta L p needs to even prices out)
L_net <- -matrix(c(
   1, -1,  0,
  -1,  2, -1,
   0, -1,  1
), nrow = 3, byrow = TRUE)

# Linear excess demand: Z(p) = demand_intercept - slope * p
demand_fn <- function(p) {
  c(3.0 - 1.5 * p[1], 2.0 - p[2], 1.0 - 0.5 * p[3])
}

p0 <- c(1.0, 1.0, 1.0)
v0 <- c(0.5, -0.5, 0.0)

walras_res <- walrasian_tatonnement_rk4(
  p_init = p0, v_init = v0,
  Z = demand_fn, L = L_net,
  alpha = 1.0, beta = 0.4, gamma = 0.5,
  dt = 0.02, steps = 1500
)

# Test 1.1: Non-negative price boundary condition holds at all steps
all_prices <- as.matrix(walras_res$trajectory[, c("p_1", "p_2", "p_3")])
assert_true(all(all_prices >= 0.0), desc = "Walrasian prices strictly satisfy non-negative boundary constraint p_i >= 0")

# Test 1.2: Damping dissipation - price velocities decay to equilibrium (ke -> 0)
final_ke <- walras_res$trajectory$kinetic_energy[nrow(walras_res$trajectory)]
assert_almost_equal(final_ke, 0.0, tol = 1e-3, desc = "Network friction damps momentum: kinetic energy decays to equilibrium")

cat("\n=== SECTION 2: SPATIAL VON NEUMANN-DIRAC EXPANDING GROWTH ===\n")

# Dirac operator D (identity or square root Laplacian), Mass multiplier M
# Sector 1 has 2.5x multiplier, Sector 2 has 1.8x, Sector 3 has 1.2x
D_mat <- diag(3)
M_mat <- diag(c(2.5, 1.8, 1.2))

growth_res <- von_neumann_dirac_growth(D = D_mat, M = M_mat, lr = 0.05, steps = 1200)

# Test 2.1: Maximal growth rate alpha converges to maximal eigenvalue 2.5
assert_almost_equal(growth_res$alpha, 2.5, tol = 1e-10, desc = "Optimal Von Neumann expansion rate alpha converges to 2.5")

# Test 2.2: Activity ray psi aligns with highest-productivity sector (Sector 1)
assert_almost_equal(growth_res$psi, c(1.0, 0.0, 0.0), tol = 1e-6, desc = "Spinor activity ray concentrates on maximal expansion sector")

# Test 2.3: Residual norm vanishes
assert_almost_equal(growth_res$residual_norm, 0.0, tol = 1e-6, desc = "Euler-Lagrange growth equation residual norm ||M psi - alpha D psi|| = 0")

cat("\n=== SECTION 3: KY FAN MINIMAX (EXACT & EXTRAGRADIENT) ===\n")

# Matching Pennies (symmetric zero-sum game)
# Row wants to match, Column wants to mismatch
A_mp <- matrix(c(
   1, -1,
  -1,  1
), nrow = 2, byrow = TRUE)

kf_res <- ky_fan_minimax(A_mp, max_iter = 10000, tol = 1e-6)

# Test 3.1: Optimal strategies are uniform (0.5, 0.5)
assert_almost_equal(kf_res$row_strategy, c(0.5, 0.5), tol = 1e-10, desc = "Ky Fan minimax row strategy = (0.5, 0.5)")
assert_almost_equal(kf_res$col_strategy, c(0.5, 0.5), tol = 1e-10, desc = "Ky Fan minimax col strategy = (0.5, 0.5)")
assert_almost_equal(kf_res$value, 0.0, tol = 1e-10, desc = "Matching Pennies minimax game value = 0.0")

cat("\n=== SECTION 4: REGRET-MATCHING NO-REGRET SELF-PLAY ===\n")

# Hart & Mas-Colell (2000) Regret Matching on Rock-Paper-Scissors
A_rps <- matrix(c(
   0, -1,  1,
   1,  0, -1,
  -1,  1,  0
), nrow = 3, byrow = TRUE)

rm_res <- regret_matching_zerosum(A_rps, iters = 25000)

# Test 4.1: Empirical distribution converges to (1/3, 1/3, 1/3)
assert_almost_equal(rm_res$row_strategy, c(1/3, 1/3, 1/3), tol = 0.03, desc = "Regret-matching empirical row strategy converges to Nash equilibrium (1/3, 1/3, 1/3)")
assert_almost_equal(rm_res$col_strategy, c(1/3, 1/3, 1/3), tol = 0.03, desc = "Regret-matching empirical col strategy converges to Nash equilibrium (1/3, 1/3, 1/3)")
assert_almost_equal(rm_res$value, 0.0, tol = 0.01, desc = "RPS minimax value = 0.0")

cat("\n===================================================\n")
cat(sprintf("TOTAL TESTS: %d | PASSED: %d | FAILED: %d\n", pass_count + fail_count, pass_count, fail_count))
if (fail_count == 0) {
  cat("ALL COMPILED SOLVER CHECKS PASSED.\n")
} else {
  stop("FAILURES DETECTED IN PARITY SUITE.")
}
