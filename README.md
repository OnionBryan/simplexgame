# simplexgame

<!-- badges: start -->
[![R-CMD-check](https://github.com/OnionBryan/simplexgame/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/OnionBryan/simplexgame/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

Evolutionary, cooperative and differential games on the probability simplex, with Aitchison
compositional geometry, exact optimization, community detection and publication-ready `ggplot2`
phase portraits. The numerical kernels are compiled C++17 (with NEON, AVX2 or SSE2 vector paths
chosen at build time and a portable scalar path everywhere else); the only runtime dependencies are
`Rcpp`, `ggplot2` and `rlang`.

For a compact machine-readable index of all 131 exported functions and their signatures, see
[`llms.txt`](llms.txt). For a longer guided walkthrough, see `vignette("simplexgame-intro")`.

## Installation

```r
# Development version from GitHub
# install.packages("remotes")
remotes::install_github("OnionBryan/simplexgame")
```

A C++17 compiler is required to build from source (Rtools on Windows, the Xcode command line tools
on macOS).

## Which Function Should I Use?

| Task | Function(s) | Key return fields |
| :--- | :--- | :--- |
| Simulate replicator dynamics (fixed RK4 or adaptive Cash-Karp) | `replicator_trajectory()`, `adaptive_replicator_trajectory()` | `data.frame` (`time`, `p1..pn`, `speed`) / `$trajectory` |
| Simulate BNN, Smith, or logit revision dynamics | `evolutionary_trajectory()`, `evolutionary_deriv()` | `$trajectory`, `$converged` |
| Find all equilibria & check Maynard Smith ESS | `find_simplex_equilibria()`, `analyze_equilibrium_stability()`, `check_ess()` | `$state`, `$stability`, `$is_ess`, `$min_invasion_margin` |
| Impute zeros & transform compositions (CLR / ILR) | `multiplicative_zero_replacement()`, `clr_transform()`, `ilr_transform()` | closed composition / coordinates |
| Plot ternary phase portrait + confidence ellipse | `simplex_vector_field()`, `plot_simplex_phase()` | `ggplot2` object |
| Compute exact or MC Shapley, Owen, Banzhaf, Least-Core, Nucleolus | `game_shapley()`, `game_shapley_mc()`, `game_owen()`, `game_least_core()`, `game_nucleolus()` | `coop_solution` (`$allocations`, `$grand_value`) |
| Check core membership, convexity, Kohlberg criterion | `game_core_check()`, `game_properties()`, `game_kohlberg_check()` | `$in_core`, `$convex`, `$balanced` |
| Compute weighted voting power indices `[q; w]` | `weighted_voting_game()`, `voting_power()` | `$shapley_shubik`, `$banzhaf_normalized`, `$swings` |
| Solve zero-sum, bimatrix Nash, or correlated equilibria | `solve_zerosum_matrix()`, `ky_fan_minimax()`, `bimatrix_nash()`, `correlated_equilibrium()` | `$row_strategy`, `$col_strategy`, `$value` |
| Simulate networked Walrasian tatonnement | `walrasian_tatonnement_rk4()` | `$trajectory`, `$final_prices`, `$laplacian_energy` |
| Solve Von Neumann-Dirac spatial growth | `von_neumann_dirac_growth()` | `$alpha`, `$psi`, `$residual_norm` |
| Solve Friedman delta-grid or LQ differential games | `dg_value_grid()`, `dg_capture_time_grid()`, `dg_lq_saddle()`, `dg_lq_nash()` | `$value`, `$saddle`, `$nash` |
| Solve LP, equality-constrained QP, knapsack, semiring closure | `lp_solve()`, `lp_max_le()`, `qp_equality()`, `dp_knapsack()`, `semiring_closure()` | `$status`, `$objective`, `$solution` |
| Detect communities or find exact modularity optimum | `graph_communities()`, `graph_modularity()`, `graph_modularity_exact()` | `$membership`, `$modularity`, `$connected` |
| Compute simplicial homology, DEC Hodge Laplacian, sandpile group | `homology_profile()`, `dec_complex()`, `dec_persistent_betti()`, `critical_group()` | `$betti`, `$L_k`, `$jacobian_order_str` |

## Conventions & Common Gotchas

1. **Coalition bitmask indexing (`v`):** For an `n`-player cooperative TU game (`n <= 25` for exact enumeration, `n <= 12` for nucleolus and least-core), `v` is a numeric vector of length `2^n` indexed by `mask + 1`, where `mask = sum(2^(S - 1))` for coalition `S` (`v[1] = v(∅) = 0`, `v[2^n] = v(N)`). You can also pass a function `v(S)` taking 1-based player indices, or build `v` with `weighted_voting_game()` / `game_from_dividends()`.
2. **Graph Laplacian sign (`L`):** `walrasian_tatonnement_rk4()` uses Jost's negative-semidefinite convention `L = A - D` (adjacency minus degree, zero row sums, non-positive diagonal), so `+ beta * L %*% p` diffuses prices across links. Passing `D - A` reverses diffusion and triggers a warning.
3. **Engine selection (`walrasian_tatonnement_rk4`, `ky_fan_minimax`):**
   - `walrasian_tatonnement_rk4(engine = "native")` requires a static numeric excess-demand vector `Z`; use `engine = "auto"` (default) or `"r"` when `Z` is a function `Z(p)` or `L` is a sparse `Matrix::dgCMatrix`.
   - `ky_fan_minimax(engine = "exact")` solves via exact simplex LP; `"native"` and `"r"` run Korpelevich extragradient.
4. **Matrix vs function `game`:** Evolutionary ODE functions accept either an `n x n` payoff matrix `A` (`F(x) = A %*% x`) or a fitness function `function(x, ...)`. `check_ess()` requires a payoff matrix `A`, and uses deterministic Halton quasi-random sampling (never touching `.Random.seed`).

## Examples

### 1. Evolutionary Dynamics, Equilibria & ESS

```r
library(simplexgame)

# Hawk-Dove game (V = 2, C = 4): unique mixed ESS at (0.5, 0.5)
A_hd <- matrix(c(-1, 2,
                  0, 1), nrow = 2, byrow = TRUE)
check_ess(c(0.5, 0.5), A_hd)

# Rock-Paper-Scissors: interior equilibrium (1/3, 1/3, 1/3) is Nash but not ESS
A_rps <- matrix(c( 0, -1,  1,
                   1,  0, -1,
                  -1,  1,  0), nrow = 3, byrow = TRUE)
check_ess(c(1/3, 1/3, 1/3), A_rps)
analyze_equilibrium_stability(c(1/3, 1/3, 1/3), A_rps)$stability

# Compare revision protocols (Smith converges to Nash where replicator cycles)
smith <- evolutionary_trajectory(c(0.6, 0.3, 0.1), A_rps, dynamic = "smith", t_max = 15)
tail(smith$trajectory, 3)
```

### 2. Phase Portrait with an Aitchison Confidence Ellipse

```r
funding_game <- function(p) {
  c(0.8 + 0.2 * p[2] + 0.1 * p[3] - 0.3 * p[1]^2,
    0.9 + 0.1 * p[1] + 0.2 * p[3] - 0.2 * p[2]^2,
    0.7 + 0.3 * p[1] + 0.3 * p[2] - 0.1 * p[3]^2)
}

vf <- simplex_vector_field(funding_game, n_grid = 25)
trajs <- list(
  adaptive_replicator_trajectory(c(0.85, 0.10, 0.05), funding_game),
  adaptive_replicator_trajectory(c(0.05, 0.85, 0.10), funding_game)
)
eqs <- find_simplex_equilibria(funding_game)

# Simulated compositions standing in for observed shares
set.seed(1)
observed <- t(apply(matrix(rgamma(150, shape = c(4, 3, 2)), ncol = 3, byrow = TRUE), 1,
                    function(r) r / sum(r)))

p <- plot_simplex_phase(vector_field = vf, trajectories = trajs, equilibria = eqs,
                        empirical_data = observed, confidence_level = 0.95,
                        labels = c("Institutional", "Early support", "Knowledge"))
p
# ggplot2::ggsave("figure_phase.pdf", plot = p, width = 7.5, height = 6.5)
```

### 3. Cooperative Games & Weighted Voting

```r
# Three-player glove game: player 1 holds a left glove, players 2 and 3 right gloves.
v <- c(0, 0, 0, 1, 0, 1, 0, 1)        # indexed by coalition bitmask
sh <- game_shapley(v)
nuc <- game_nucleolus(v)
game_core_check(nuc$allocations, v)
game_properties(v)

# Coalition structure (Owen value) with a priori unions {{1, 2}, {3}}
game_owen(v, partition = list(c(1, 2), c(3)))

# Weighted voting game [4; 3, 2, 1] via exact generating functions
voting_power(quota = 4, weights = c(3, 2, 1))
```

### 4. Zero-Sum, Bimatrix & Correlated Equilibria

```r
# Matching Pennies
A <- matrix(c(1, -1, -1, 1), nrow = 2, byrow = TRUE)
ky_fan_minimax(A)

# Battle of the Sexes: bimatrix Nash and welfare-maximizing correlated equilibrium
A_bos <- matrix(c(3, 0, 0, 2), nrow = 2, byrow = TRUE)
B_bos <- matrix(c(2, 0, 0, 3), nrow = 2, byrow = TRUE)
bimatrix_nash(A_bos, B_bos)
correlated_equilibrium(A_bos, B_bos, objective = "welfare")
```

### 5. Networked Walrasian Tatonnement & Von Neumann-Dirac Growth

```r
# Path graph 1-2-3 with Jost's sign L = A - D (negative semidefinite)
A_net <- matrix(c(0, 1, 0,
                  1, 0, 1,
                  0, 1, 0), nrow = 3, byrow = TRUE)
L <- A_net - diag(rowSums(A_net))
demand <- function(p) c(3.0 - 1.5 * p[1], 2.0 - p[2], 1.0 - 0.5 * p[3])

res <- walrasian_tatonnement_rk4(p_init = c(1, 1, 1), Z = demand, L = L,
                                 alpha = 1.0, beta = 0.4, gamma = 0.5, steps = 500)
res$final_prices
plot(res)

# Spatial Von Neumann-Dirac growth
growth <- von_neumann_dirac_growth(diag(3), diag(c(2.5, 1.8, 1.2)), steps = 500)
growth$alpha
```

### 6. Optimization, Semirings, Community Detection & Differential Games

```r
# Linear and quadratic programming
A_lp <- matrix(c(1, 1, 2, 1), nrow = 2, byrow = TRUE)
lp_solve(c(3, 2), A_lp, c("<=", "<="), c(4, 5), maximize = TRUE)
qp_equality(diag(2), c(0, 0), matrix(c(1, 1), nrow = 1), 1)

# Shortest paths via min-plus tropical semiring closure (Inf = no edge)
W <- matrix(c(0, 3, Inf, 2, 0, 1, Inf, Inf, 0), nrow = 3, byrow = TRUE)
semiring_closure(W, semiring = "min_plus")

# Community detection (Leiden guarantees connected communities)
G <- matrix(0, 6, 6)
G[1:3, 1:3] <- 1; G[4:6, 4:6] <- 1; G[3, 4] <- G[4, 3] <- 1; diag(G) <- 0
graph_communities(G, method = "leiden")

# Linear-quadratic differential game saddle point
lq <- dg_lq_saddle(x0 = 1, horizon = 10, dt = 0.01)
lq$value_riccati

# Discrete exterior calculus and sandpile group on a triangle
dec_complex(list(c(1L, 2L, 3L)), k = 0L)
critical_group(3, matrix(c(1, 2, 2, 3, 3, 1), ncol = 2, byrow = TRUE))
```

## Verification

The test suite (`R CMD check`, or `Rscript tests/<file>.R` on an installed package) checks every
solver against results known independently of the package: Shapley and Banzhaf values of the glove,
majority and weighted-voting games; the Owen value against enumeration of union-compatible orders;
the nucleolus against the Talmud rule for the bankruptcy games of Aumann and Maschler (1985); the
least core; zero-sum games in closed form (rock-paper-scissors, a 2x2 mixed game, a saddle point);
the Hawk-Dove ESS; the rock-paper-scissors invariant $x_1 x_2 x_3$ (RK4 error falls as $dt^4$); the
tangent eigenvalues $\pm i/\sqrt{3}$; the Aitchison isometry of the ILR; the Perron root for von
Neumann growth; and the Walrasian equilibrium of the damped tatonnement.

## Optional native backends

On Apple silicon the package can link an external FNEON kernel archive named by the environment
variable `SIMPLEXGAME_FNEON_ARCHIVE` at install time, and can open an external exact-arithmetic
library named by `SIMPLEXGAME_PAPER5_DYLIB` at run time (macOS and Linux). Neither is needed: without
them every function uses its built-in exact C++ implementation, and `native_status()` reports which
backend answered.

## License

MIT, see [LICENSE.md](LICENSE.md).
