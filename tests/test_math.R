# Comprehensive Mathematical Verification Test Suite

library(simplexgame)

pass_count <- 0
fail_count <- 0

assert_almost_equal <- function(actual, expected, tol = 1e-6, desc = "") {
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

cat("=== SECTION 1: SIMPLEX GEOMETRY & PROJECTION ===\n")

# Test 1.1: Vertex Projections
v1_2d <- simplex_project_2d(c(1, 0, 0))
assert_almost_equal(v1_2d, c(x = 0, y = 0), desc = "Vertex 1 maps to (0,0)")

v2_2d <- simplex_project_2d(c(0, 1, 0))
assert_almost_equal(v2_2d, c(x = 1, y = 0), desc = "Vertex 2 maps to (1,0)")

v3_2d <- simplex_project_2d(c(0, 0, 1))
assert_almost_equal(v3_2d, c(x = 0.5, y = sqrt(3)/2), desc = "Vertex 3 maps to (0.5, sqrt(3)/2)")

# Test 1.2: Centroid
c_2d <- simplex_project_2d(c(1/3, 1/3, 1/3))
assert_almost_equal(c_2d, c(x = 0.5, y = sqrt(3)/6), desc = "Centroid maps to (0.5, sqrt(3)/6)")

# Test 1.3: Round-trip Invert
pt_orig <- c(0.2, 0.5, 0.3)
pt_proj <- simplex_project_2d(pt_orig)
pt_inv <- simplex_invert_2d(pt_proj[1], pt_proj[2])
assert_almost_equal(as.numeric(pt_inv), pt_orig, desc = "2D Inversion roundtrip identity")

# Test 1.4: Euclidean Projection onto Simplex
noisy_pt <- c(-0.2, 0.8, 0.7) # Out of bounds
proj_pt <- project_to_simplex(noisy_pt)
assert_almost_equal(sum(proj_pt), 1.0, desc = "Simplex projection sums to exactly 1")
assert_true(all(proj_pt >= 0), desc = "Simplex projection non-negative")

# Test 1.5: Cluster Reduce from 5D to 3D
mat_5d <- matrix(c(
  0.2, 0.1, 0.3, 0.2, 0.2,
  0.5, 0.0, 0.1, 0.1, 0.3
), nrow = 2, byrow = TRUE)
clusters <- list(
  Institutional = c(1, 4),
  Early = c(2, 3),
  Knowledge = 5
)
reduced <- simplex_cluster_reduce(mat_5d, clusters)
assert_almost_equal(rowSums(reduced), c(1.0, 1.0), desc = "Cluster reduction row sums to 1")
assert_almost_equal(reduced[1, 1], 0.4, desc = "Cluster reduction aggregates correct elements")

cat("\n=== SECTION 2: REPLICATOR DYNAMICS & RK4 ===\n")

# Test 2.1: Replicator Invariant sum(dxdt) == 0
rps_matrix <- matrix(c(
   0, -1,  1,
   1,  0, -1,
  -1,  1,  0
), nrow = 3, byrow = TRUE)

arb_x <- c(0.15, 0.60, 0.25)
deriv <- replicator_deriv(arb_x, rps_matrix)
assert_almost_equal(sum(deriv), 0.0, desc = "Replicator derivatives sum to zero (invariant manifold)")

# Test 2.2: RPS Center is Fixed Point
center_deriv <- replicator_deriv(c(1/3, 1/3, 1/3), rps_matrix)
assert_almost_equal(center_deriv, c(0, 0, 0), desc = "RPS center has zero velocity (equilibrium)")

# Test 2.3: RK4 Trajectory Preservation of Simplex
traj <- replicator_trajectory(c(0.2, 0.5, 0.3), rps_matrix, t_max = 2.0, dt = 0.05)
row_sums_traj <- rowSums(traj[, c("p1", "p2", "p3")])
assert_almost_equal(row_sums_traj, rep(1.0, nrow(traj)), desc = "RK4 trajectory remains on simplex Delta^2")
assert_true(all(traj[, c("p1", "p2", "p3")] >= 0), desc = "RK4 trajectory bounds stay >= 0")

cat("\n=== SECTION 3: AITCHISON COMPOSITIONAL GEOMETRY ===\n")

comp_x <- c(0.2, 0.5, 0.3)
comp_y <- c(0.4, 0.1, 0.5)

# Test 3.1: CLR - Inverse CLR Roundtrip
clr_x <- clr_transform(comp_x)
assert_almost_equal(sum(clr_x), 0.0, desc = "CLR coordinates sum to zero")
inv_x <- clr_inverse(clr_x)
assert_almost_equal(as.numeric(inv_x), comp_x, desc = "Inverse CLR restores original composition")

# Test 3.2: Perturbation Identity with Simplex Neutral Element
neutral <- rep(1/3, 3)
assert_almost_equal(aitchison_perturbation(comp_x, neutral), comp_x, desc = "Aitchison perturbation neutral identity")

# Test 3.3: Powering Identity
assert_almost_equal(aitchison_powering(1, comp_x), comp_x, desc = "Aitchison powering by 1 is identity")
assert_almost_equal(aitchison_powering(0, comp_x), neutral, desc = "Aitchison powering by 0 is barycenter")

# Test 3.4: Aitchison Center (Fréchet Geometric Mean)
sample_mat <- rbind(
  c(0.1, 0.6, 0.3),
  c(0.2, 0.4, 0.4),
  c(0.15, 0.55, 0.3)
)
center_a <- aitchison_center(sample_mat)
assert_almost_equal(sum(center_a), 1.0, desc = "Aitchison center sums to 1")

cat("\n=== SECTION 4: COOPERATIVE GAME SOLVERS ===\n")

# Test 4.1: Glove Game (1 left glove, 2 right gloves)
# Players 1 (L), 2 (R1), 3 (R2)
# v(S) = 1 if S contains {1, 2} or {1, 3} or {1, 2, 3}, else 0
v_glove <- function(s) {
  has_l <- 1 %in% s
  has_r <- any(c(2, 3) %in% s)
  if (has_l && has_r) 1 else 0
}

shap_glove <- game_shapley(v_glove, n = 3, player_names = c("Left", "Right1", "Right2"))
# Analytical Shapley: Left = 4/6 = 2/3, Right1 = 1/6, Right2 = 1/6
assert_almost_equal(shap_glove$allocations["Left"], 2/3, desc = "Glove game Shapley value Player 1 (Left) = 2/3")
assert_almost_equal(shap_glove$allocations["Right1"], 1/6, desc = "Glove game Shapley value Player 2 (Right 1) = 1/6")
assert_almost_equal(sum(shap_glove$allocations), 1.0, desc = "Shapley efficiency: sum(phi) == v(N)")

# Test 4.2: Owen Value with Partition
# Partition: {Left}, {Right1, Right2} (rights form a syndicate)
owen_glove <- game_owen(v_glove, partition = list(1, c(2, 3)), n = 3, player_names = c("Left", "Right1", "Right2"))
# With union between rights, Right syndicate bargains 50-50 with Left!
# So Left = 1/2, Right syndicate = 1/2 split evenly to 1/4 and 1/4
assert_almost_equal(owen_glove$allocations["Left"], 0.5, desc = "Owen value Left = 0.5 under Right syndicate union")
assert_almost_equal(owen_glove$allocations["Right1"], 0.25, desc = "Owen value Right1 = 0.25 under Right syndicate union")
assert_almost_equal(sum(owen_glove$allocations), 1.0, desc = "Owen value efficiency: sum(owen) == v(N)")

# Test 4.3: Core check
core_eval <- game_core_check(c(1, 0, 0), v_glove) # Left gets 1, Rights get 0
assert_true(core_eval$in_core, desc = "Imputation (1, 0, 0) is in the core of Glove game")

cat("\n===================================================\n")
cat(sprintf("TOTAL TESTS: %d | PASSED: %d | FAILED: %d\n", pass_count + fail_count, pass_count, fail_count))
if (fail_count == 0) {
  cat("ALL MATHEMATICAL TESTS PASSED WITH 100% PRECISION.\n")
} else {
  stop("SOME TESTS FAILED.")
}
