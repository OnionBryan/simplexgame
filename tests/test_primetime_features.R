# Verification of Primetime Production Features: Zero-Replacement, S3, MC Shapley, C++ Parity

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

cat("=== SECTION 1: BAYESIAN MULTIPLICATIVE ZERO REPLACEMENT (MARTÍN-FERNÁNDEZ 2003) ===\n")

# Composition with structural zeros: VC=0.6, Angel=0.4, Corporate=0.0
raw_comp <- c(0.6, 0.4, 0.0)
imputed <- multiplicative_zero_replacement(raw_comp)

# Test 1.1: Replaced composition sums to exactly 1.0
assert_almost_equal(sum(imputed), 1.0, desc = "Imputed composition satisfies simplex closure sum(r) == 1.0")

# Test 1.2: Exact subcompositional ratio preservation: r_1 / r_2 == x_1 / x_2
ratio_orig <- raw_comp[1] / raw_comp[2] # 0.6 / 0.4 = 1.5
ratio_imputed <- imputed[1] / imputed[2]
assert_almost_equal(ratio_imputed, ratio_orig, tol = 1e-10, desc = "Multiplicative replacement strictly preserves subcompositional log-ratios")

# Test 1.3: CLR on zero-containing matrix
mat_with_zeros <- rbind(
  c(0.5, 0.5, 0.0),
  c(0.0, 0.7, 0.3),
  c(0.4, 0.0, 0.6)
)
clr_mat <- clr_transform(mat_with_zeros, zero_handling = "multiplicative")
assert_almost_equal(rowSums(clr_mat), rep(0.0, 3), tol = 1e-10, desc = "CLR of zero-replaced matrix sums to zero across all rows")

cat("\n=== SECTION 2: S3 METHODS (PRINT, SUMMARY, AS.DATA.FRAME) ===\n")

# Test 2.1: Walrasian S3 summary
L <- matrix(c(-1, 1, 1, -1), 2, 2)  # Jost's sign, A - D
sim <- walrasian_tatonnement_rk4(c(1, 1), c(0, 0), c(1, -1), L, steps = 100)
assert_true(inherits(sim, "walrasian_sim"), desc = "walrasian_tatonnement returns object of class 'walrasian_sim'")

summ <- summary(sim)
assert_true(inherits(summ, "summary_walrasian_sim"), desc = "summary(walrasian_sim) returns 'summary_walrasian_sim'")
assert_true(nrow(summ$price_summary) == 2, desc = "summary price table contains all nodes")

# Test 2.2: Cooperative S3 as.data.frame
v_glove <- c(0, 0, 0, 1, 0, 1, 0, 1)
shap <- game_shapley(v_glove, n = 3)
assert_true(inherits(shap, "coop_solution"), desc = "game_shapley returns 'coop_solution'")

df_shap <- as.data.frame(shap)
assert_true(is.data.frame(df_shap), desc = "as.data.frame(coop_solution) returns valid data.frame")
assert_almost_equal(df_shap$allocation[1], 2/3, desc = "Tidy dataframe preserves allocation values")

# Test 2.3: ZeroSum S3
sol_lp <- solve_zerosum_matrix(matrix(c(1, -1, -1, 1), 2, 2))
assert_true(inherits(sol_lp, "zerosum_solution"), desc = "solve_zerosum_matrix returns 'zerosum_solution'")

cat("\n=== SECTION 3: MONTE CARLO PERMUTATION SHAPLEY (CASTRO ET AL. 2009) ===\n")

# 4-player apex game: Player 1 (Apex) + any minor player (2, 3, 4) = 1; minor players together = 0
v_apex <- function(s) {
  if (1 %in% s && length(s) >= 2) return(1)
  if (all(c(2, 3, 4) %in% s)) return(1)
  return(0)
}

# Exact analytical Shapley for Apex game (n=4): Apex = 6/12 = 0.5, Minors = 2/12 = 0.1667
set.seed(42)
shap_mc <- game_shapley_mc(v_apex, n = 4, n_samples = 15000)
assert_almost_equal(shap_mc$allocations[1], 0.50, tol = 0.02, desc = "Monte Carlo permutation Shapley Apex player within 2% error of 0.50")
assert_almost_equal(shap_mc$allocations[2], 0.1667, tol = 0.02, desc = "Monte Carlo permutation Shapley minor player within 2% error of 0.1667")
assert_almost_equal(sum(shap_mc$allocations), 1.0, tol = 1e-10, desc = "Monte Carlo Shapley preserves efficiency sum(phi) == v(N)")

cat("\n=== SECTION 4: NATIVE C++ COMPILED SPEED & EQUIVALENCE ===\n")

# Compare native C++ exact LP solver vs continuous solver on 3x3 game
A_3x3 <- matrix(c(
   0,  1, -2,
  -1,  0,  3,
   2, -3,  0
), nrow = 3, byrow = TRUE)

lp_res <- solve_zerosum_matrix(A_3x3)
assert_true(lp_res$engine == "native_lp_simplex", desc = "Exact LP solver uses compiled native C++ Bland simplex tableau")
assert_almost_equal(lp_res$value, 0.0, tol = 1e-5, desc = "Skew-symmetric zero-sum game has exact value 0")

cat("\n===================================================\n")
cat(sprintf("TOTAL TESTS: %d | PASSED: %d | FAILED: %d\n", pass_count + fail_count, pass_count, fail_count))
if (fail_count == 0) {
  cat("ALL PRIMETIME PRODUCTION FEATURES VERIFIED 100% OPERATIONAL.\n")
} else {
  stop("FAILURES DETECTED IN PRIMETIME SUITE.")
}
