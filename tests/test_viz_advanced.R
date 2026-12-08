# Test Advanced Visualization with Confidence Ellipse and Equilibria Markers

library(simplexgame)

# 1. Define Funding Landscape Game with nonlinear diversity reward
funding_game <- function(p) {
  w1 <- 0.8 + 0.2 * p[2] + 0.1 * p[3] - 0.3 * p[1]^2
  w2 <- 0.9 + 0.1 * p[1] + 0.2 * p[3] - 0.2 * p[2]^2
  w3 <- 0.7 + 0.3 * p[1] + 0.3 * p[2] - 0.1 * p[3]^2
  c(w1, w2, w3)
}

cat("Calculating vector field...\n")
vf <- simplex_vector_field(funding_game, n_grid = 25)

cat("Finding equilibria and calculating local stability on tangent space...\n")
eqs <- find_simplex_equilibria(funding_game, grid_res = 15)
for (e in eqs) {
  cat(sprintf("Equilibrium at (%.3f, %.3f, %.3f): %s\n", e$state[1], e$state[2], e$state[3], e$stability))
}

cat("Integrating adaptive RK45 trajectories...\n")
starts <- list(
  c(0.85, 0.10, 0.05),
  c(0.05, 0.85, 0.10),
  c(0.10, 0.05, 0.85)
)
trajs <- lapply(starts, function(s) {
  adaptive_replicator_trajectory(s, funding_game, t_max = 25, atol = 1e-7)
})

cat("Generating synthetic empirical broker data and 95% ILR confidence ellipse...\n")
set.seed(42)
n_obs <- 100
raw_gamma <- matrix(stats::rgamma(n_obs * 3, shape = c(3.5, 4.2, 2.5)), ncol = 3, byrow = TRUE)
emp_data <- simplex_closure(raw_gamma)

cat("Rendering publication-grade ggplot2 figure...\n")
p <- plot_simplex_phase(
  vector_field = vf,
  trajectories = trajs,
  empirical_data = emp_data,
  confidence_level = 0.95,
  equilibria = eqs,
  labels = c("Institutional (VC+Corp)", "Early (Angel+Accel)", "Knowledge (Uni)"),
  arrow_scale = 0.03
)

pdf_out <- file.path(tempdir(), "demo_advanced_phase_plot.pdf")
ggplot2::ggsave(pdf_out, plot = p, width = 7.5, height = 6.5, dpi = 300)
cat(sprintf("Successfully generated advanced phase portrait: %s\n", pdf_out))

# --- Assertions: equilibria are rest points, adaptive trajectories stay on the simplex ---
check <- function(cond, msg) { if (!isTRUE(cond)) stop("Assertion failed: ", msg); cat("[PASS] ", msg, "\n", sep = "") }
check(length(eqs) >= 1, "at least one rest point found")
check(all(vapply(eqs, function(e) sqrt(sum(replicator_deriv(e$state, funding_game)^2)) < 1e-5, logical(1))),
      "every reported equilibrium is a rest point of the replicator field")
check(all(vapply(trajs, function(tr) max(abs(rowSums(tr[, c("p1", "p2", "p3")]) - 1)) < 1e-9 &&
                   min(tr[, c("p1", "p2", "p3")]) >= 0 && max(tr$time) <= 25 + 1e-9, logical(1))),
      "adaptive trajectories stay on the simplex within [0, t_max]")
check(inherits(p, "ggplot"), "plot_simplex_phase returns a ggplot")
check(file.exists(pdf_out) && file.size(pdf_out) > 10000, "figure PDF written")
