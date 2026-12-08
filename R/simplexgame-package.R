#' simplexgame: Simplex Dynamics, Compositional Geometry, and Game Theoretic Solutions
#'
#' High-precision continuous replicator dynamics (RK4, Cash-Karp 5(4)),
#' equilateral simplex projection, Aitchison compositional geometry (ILR/CLR),
#' dynamical stability / ESS verification, differential games on Friedman
#' delta-grids, and cooperative game solutions (Shapley, Owen, Banzhaf,
#' Least-Core, Nucleolus) for evolutionary and network economics.
#'
#' @docType package
#' @name simplexgame-package
#' @aliases simplexgame
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @useDynLib simplexgame, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom rlang .data
## usethis namespace: end
NULL
