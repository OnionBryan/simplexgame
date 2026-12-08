# simplexgame

<!-- badges: start -->
[![R-CMD-check](https://github.com/OnionBryan/simplexgame/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/OnionBryan/simplexgame/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

Evolutionary, cooperative and differential games on the probability simplex, with Aitchison
compositional geometry and publication-ready `ggplot2` phase portraits. The numerical kernels are
compiled C++ (with NEON, AVX2 or SSE2 vector paths chosen at build time and a portable scalar path
everywhere else); the only R dependencies are `Rcpp`, `ggplot2` and `rlang`.

## Installation

```r
# Development version from GitHub
# install.packages("remotes")
remotes::install_github("OnionBryan/simplexgame")
```

A C++17 compiler is required to build from source (Rtools on Windows, the Xcode command line tools
on macOS).

## Capabilities

| Domain | Formulation | Functions |
| :--- | :--- | :--- |
| **Replicator dynamics (RK4)** | $\dot{x}_i = x_i \left((Ax)_i - x^T A x\right)$ | `replicator_trajectory()`, `rk4_step()` |
| **Adaptive ODE (Cash-Karp 5(4))** | Embedded Runge-Kutta with $\mathcal{O}(h^5)$ local error control | `adaptive_replicator_trajectory()` |
| **Revision protocols** | Replicator, Brown-von Neumann-Nash, Smith, logit (Sandholm 2010) | `evolutionary_deriv()`, `evolutionary_trajectory()` |
| **Replicator-mutator** | $\dot{x}_i = \sum_j x_j w_j(x) Q_{ji} - x_i \bar{w}(x)$ | `replicator_mutator_deriv()` |
| **Tangent stability and ESS** | $J_{\text{tan}} = V^T J V$, Maynard Smith ESS conditions | `analyze_equilibrium_stability()`, `check_ess()`, `find_simplex_equilibria()` |
| **Networked Walrasian tatonnement** | $\ddot{p} + \gamma \dot{p} = \alpha Z(p) + \beta L p$ on broker graphs | `walrasian_tatonnement_rk4()` |
| **Von Neumann-Dirac growth** | $\max_\psi \alpha$ s.t. $M \psi \ge \alpha D \psi$ | `von_neumann_dirac_growth()` |
| **Zero-sum and bimatrix games** | Exact LP, Ky Fan minimax, regret matching, Nash and correlated equilibria | `solve_zerosum_matrix()`, `ky_fan_minimax()`, `regret_matching_zerosum()`, `bimatrix_nash()`, `correlated_equilibrium()` |
| **Aitchison geometry** | Perturbation, powering, CLR, ILR isometry, zero replacement | `aitchison_perturbation()`, `clr_transform()`, `ilr_transform()`, `aitchison_center()` |
| **Simplex confidence ellipses** | $\chi^2_2$ contours in ILR space pulled back to $\Delta^2$ | `simplex_confidence_ellipse()` |
| **Cooperative solutions** | Shapley, Owen, Banzhaf, Myerson, tau value, least core, nucleolus | `game_shapley()`, `game_owen()`, `game_banzhaf()`, `game_least_core()`, `game_nucleolus()` |
| **Weighted voting** | Exact Shapley-Shubik and Banzhaf indices by generating functions | `weighted_voting_game()`, `voting_power()` |
| **Differential games** | Friedman delta-grids, Isaacs' RM-1391 and RM-1399 examples, LQ saddle and Nash | `dg_value_grid()`, `dg_capture_time_grid()`, `dg_lq_saddle()`, `dg_lq_nash()` |
| **Optimization** | Two-phase simplex LP, KKT quadratic programs, dynamic programming, semirings | `lp_solve()`, `qp_equality()`, `dp_knapsack()`, `semiring_closure()` |
| **Networks** | Louvain and Leiden communities, exact modularity | `graph_communities()`, `graph_modularity_exact()` |
| **Visualization** | `ggplot2` ternary phase portraits and vector fields | `plot_simplex_phase()` |

## Examples

### Networked Walrasian tatonnement on a broker graph

```r
library(simplexgame)

# Path graph 1-2-3 with Jost's sign L = A - D (negative semidefinite),
# under which beta * L p evens prices out across links.
A <- matrix(c(0, 1, 0,
              1, 0, 1,
              0, 1, 0), nrow = 3, byrow = TRUE)
L <- A - diag(rowSums(A))
demand <- function(p) c(3.0 - 1.5 * p[1], 2.0 - p[2], 1.0 - 0.5 * p[3])

res <- walrasian_tatonnement_rk4(p_init = c(1, 1, 1), Z = demand, L = L,
                                 alpha = 1.0, beta = 0.4, gamma = 0.5, steps = 1000)
res$final_prices
plot(res)
```

### Von Neumann-Dirac growth

```r
D <- diag(3)
M <- diag(c(2.5, 1.8, 1.2))
growth <- von_neumann_dirac_growth(D, M, steps = 1000)
growth$alpha
growth$psi
```

### Zero-sum games

```r
A <- matrix(c(1, -1, -1, 1), nrow = 2, byrow = TRUE)   # matching pennies
sol <- ky_fan_minimax(A)
sol$value
sol$row_strategy
sol$col_strategy
```

### Cooperative games

```r
# Three-player glove game: player 1 holds a left glove, players 2 and 3 right gloves.
v <- c(0, 0, 0, 1, 0, 1, 0, 1)        # indexed by coalition bitmask
game_shapley(v)
game_nucleolus(v)

# Weighted voting game [4; 3, 2, 1]
voting_power(quota = 4, weights = c(3, 2, 1))
```

### Phase portrait with an Aitchison confidence ellipse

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
