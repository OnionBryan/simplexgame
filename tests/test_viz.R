# Test Simplex Visualization Generation

library(simplexgame)

# 1. Define Game (Funding landscape with diversity reward and crowding penalty)
bary_game_funding <- function(p) {
  w1 <- 0.8 + 0.2 * p[2] + 0.1 * p[3] - 0.3 * p[1]^2
  w2 <- 0.9 + 0.1 * p[1] + 0.2 * p[3] - 0.2 * p[2]^2
  w3 <- 0.7 + 0.3 * p[1] + 0.3 * p[2] - 0.1 * p[3]^2
  c(w1, w2, w3)
}

cat("Generating vector field grid...\n")
vf <- simplex_vector_field(bary_game_funding, n_grid = 25)

cat("Generating trajectories from 4 extreme points...\n")
starts <- list(
  c(0.85, 0.10, 0.05),
  c(0.05, 0.85, 0.10),
  c(0.10, 0.05, 0.85),
  c(0.33, 0.33, 0.33)
)

trajs <- lapply(starts, function(s) {
  replicator_trajectory(s, bary_game_funding, t_max = 20, dt = 0.05)
})

cat("Generating synthetic empirical broker observations...\n")
set.seed(42)
n_obs <- 120
raw_dirichlet <- matrix(stats::rgamma(n_obs * 3, shape = c(3, 4, 2)), ncol = 3, byrow = TRUE)
emp_data <- simplex_closure(raw_dirichlet)

cat("Rendering ggplot2 figure...\n")
p <- plot_simplex_phase(
  vector_field = vf,
  trajectories = trajs,
  empirical_data = emp_data,
  labels = c("Institutional (VC+Corp)", "Early (Angel+Accel)", "Knowledge (Uni)"),
  arrow_scale = 0.035
)

pdf_path <- file.path(tempdir(), "demo_phase_plot.pdf")
ggplot2::ggsave(pdf_path, plot = p, width = 7, height = 6.2, dpi = 300)
cat(sprintf("Successfully saved figure to %s\n", pdf_path))

# --- Assertions: the figure's inputs are valid simplex objects and the file is written ---
check <- function(cond, msg) { if (!isTRUE(cond)) stop("Assertion failed: ", msg); cat("[PASS] ", msg, "\n", sep = "") }
check(nrow(vf) == 26 * 27 / 2, "vector field has one row per grid point of the 25-step simplex lattice")
check(max(abs(rowSums(vf[, c("p1", "p2", "p3")]) - 1)) < 1e-12, "vector field points lie on the simplex")
check(all(vapply(trajs, function(tr) max(abs(rowSums(tr[, c("p1", "p2", "p3")]) - 1)) < 1e-9 &&
                   min(tr[, c("p1", "p2", "p3")]) >= 0, logical(1))), "trajectories stay on the simplex")
check(max(abs(rowSums(emp_data) - 1)) < 1e-12, "closed empirical compositions sum to 1")
check(inherits(p, "ggplot"), "plot_simplex_phase returns a ggplot")
check(file.exists(pdf_path) && file.size(pdf_path) > 10000, "figure PDF written")
