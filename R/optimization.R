# Optimization kernels (src/optimize/) and semiring algebra.

#' Product-Mix Linear Program with Shadow Prices
#'
#' max c'x subject to A x <= b, x >= 0, with b >= 0 so the origin is feasible, by a compiled
#' single-phase tableau simplex (vectorized where the processor allows, see [simd_backend()]). The shadow
#' prices (the optimal dual variables, d objective / d b_i) come from the
#' package's second tableau and its optimum is returned as a cross-check. For general programs
#' (equalities, >= rows, free variables) use [lp_solve()].
#'
#' @param objective Coefficients c (length n).
#' @param A Constraint matrix (m x n).
#' @param rhs Right-hand side b >= 0 (length m).
#' @return A list with `status` (0 optimal, -1 unbounded, -2 iteration limit), `objective`, `solution`,
#'   `shadow_prices` and `objective_check`; the objective and the solution are NA unless `status` is 0.
#' @examples
#' # Maximize 3*x1 + 2*x2 s.t. x1 + x2 <= 4, 2*x1 + x2 <= 5, x >= 0
#' lp_max_le(c(3, 2), matrix(c(1, 1, 2, 1), nrow = 2, byrow = TRUE), c(4, 5))
#' @export
lp_max_le <- function(objective, A, rhs) {
  A <- as.matrix(A)
  if (anyNA(A) || anyNA(rhs) || anyNA(objective)) stop("the linear program has missing values")
  if (any(rhs < 0)) stop("rhs must be nonnegative; use lp_solve() for a general program")
  r <- c_lp_max_le(as.numeric(objective), A, as.numeric(rhs))
  ok <- r$status == 0
  list(status = r$status, objective = if (ok) r$objective else NA_real_, solution = if (ok) r$x else rep(NA_real_, ncol(A)),
       shadow_prices = r$dual, objective_check = r$objective_check)
}

#' Equality-Constrained Quadratic Program with Multipliers
#'
#' min 1/2 x'Qx + c'x subject to A x = b, solved from the Karush-Kuhn-Tucker system by a compiled
#' dense LU with partial pivoting. The multipliers are returned in the sign
#' convention in which lambda_j is the sensitivity of the optimal value to b_j (the shadow price of
#' constraint j). A single Newton step of a nonlinear equality-constrained problem is this solve with Q
#' the Hessian of the Lagrangian and A the constraint Jacobian.
#'
#' @param Q Symmetric n x n matrix.
#' @param c Linear term (length n).
#' @param A Constraint matrix (m x n); may have zero rows.
#' @param b Right-hand side (length m).
#' @return A list with `status` (0, or -1 when the KKT matrix is singular), `solution`, `multipliers`
#'   and `objective`.
#' @examples
#' # Minimum-norm point on x1 + x2 = 1
#' qp_equality(diag(2), c(0, 0), matrix(c(1, 1), nrow = 1), 1)
#' @export
qp_equality <- function(Q, c, A = matrix(0, 0, length(c)), b = numeric(0)) {
  Q <- as.matrix(Q); A <- as.matrix(A); c <- as.numeric(c)
  r <- c_qp_kkt(Q, c, A, as.numeric(b))
  if (r$status != 0) return(list(status = -1L, solution = rep(NA_real_, length(c)), multipliers = rep(NA_real_, nrow(A)), objective = NA_real_))
  list(status = 0L, solution = r$x, multipliers = r$lambda, objective = as.numeric(0.5 * crossprod(r$x, Q %*% r$x) + sum(c * r$x)))
}

#' 0/1 Knapsack by Dynamic Programming
#'
#' The most valuable set of items whose whole-number weights fit the capacity, by the recursion over
#' capacities (Bellman 1957).
#'
#' @param weights Nonnegative whole-number weights.
#' @param values Item values.
#' @param capacity Whole-number capacity.
#' @return A list with `value` and `items` (indices of the chosen items, ascending).
#' @references Bellman, R. (1957). Dynamic Programming. Princeton University Press.
#' @examples
#' dp_knapsack(c(2, 3, 4, 5), c(3, 4, 5, 6), capacity = 5)
#' @export
dp_knapsack <- function(weights, values, capacity) {
  if (anyNA(weights) || anyNA(values) || anyNA(capacity)) stop("weights, values and capacity must not be missing")
  if (any(weights < 0) || any(weights != round(weights)) || capacity < 0 || capacity != round(capacity)) stop("weights and capacity must be nonnegative whole numbers")
  c_dp_knapsack(as.integer(weights), as.numeric(values), as.integer(capacity))
}

#' Stagewise Allocation of a Budget by Dynamic Programming
#'
#' Divides a whole-number budget among stages to maximize the total return, where `returns[k, x + 1]`
#' is the return from giving x units to stage k (Bellman 1957).
#'
#' @param returns Matrix with one row per stage and one column per allocation 0, 1, 2, ...
#' @param budget Whole-number budget.
#' @return A list with `value` and `allocation` (units given to each stage).
#' @examples
#' R <- matrix(c(0, 2, 4, 5, 0, 3, 5, 6), nrow = 2, byrow = TRUE)
#' dp_allocate(R, budget = 3)
#' @export
dp_allocate <- function(returns, budget) {
  returns <- as.matrix(returns)
  if (anyNA(returns) || anyNA(budget)) stop("returns and budget must not be missing")
  if (budget < 0 || budget != round(budget)) stop("budget must be a nonnegative whole number")
  c_dp_allocate(returns, as.integer(budget))
}

.semiring_kind <- function(semiring) match(semiring, c("boolean", "min_plus", "max_plus", "bottleneck", "viterbi", "log")) - 1L

#' Matrix Product and Closure over a Semiring
#'
#' Many dynamic programs are a matrix product in which (+, x) is replaced by another pair of
#' operations. The semirings, all in double precision, are:
#' \itemize{
#'   \item "min_plus" (tropical): (min, +), shortest paths;
#'   \item "max_plus": (max, +), longest or critical paths;
#'   \item "bottleneck": (max, min), widest paths;
#'   \item "viterbi": (max, x), most probable paths;
#'   \item "boolean": (or, and) on 0/1, reachability;
#'   \item "log": (logsumexp, +), sums of path probabilities in logs (the forward recursion).
#' }
#' `semiring_closure()` runs the Floyd-Warshall recursion (Floyd 1962; Warshall 1962), which gives the
#' best value over all paths for the idempotent semirings when no cycle improves on staying put (no
#' negative cycle for "min_plus", no positive cycle for "max_plus", weights at most 1 for "viterbi");
#' it stops with an error if a diagonal entry improves, which signals such a cycle. Put the semiring's
#' identity on the diagonal of W (0 for "min_plus" and "max_plus", Inf for "bottleneck", 1 for "viterbi"
#' and "boolean") and its zero (Inf for "min_plus", -Inf for "max_plus" and "bottleneck", 0 for
#' "viterbi" and "boolean") where there is no edge.
#'
#' @param A,B Numeric matrices with conforming dimensions.
#' @param W Square numeric matrix of edge values.
#' @param semiring One of "min_plus", "max_plus", "bottleneck", "viterbi", "boolean", "log".
#' @return The semiring product, or the closure matrix of best path values.
#' @references Floyd, R. W. (1962). Algorithm 97: shortest path. Communications of the ACM 5, 345.
#'   Warshall, S. (1962). A theorem on Boolean matrices. Journal of the ACM 9, 11-12.
#'   Gondran, M., and Minoux, M. (2008). Graphs, Dioids and Semirings. Springer.
#' @examples
#' # W[i, j] is the length of the edge i -> j; Inf where there is none
#' W <- matrix(Inf, 3, 3); diag(W) <- 0
#' W[1, 2] <- 1; W[2, 3] <- 2; W[1, 3] <- 5
#' semiring_matmul(W, W, "min_plus")    # best paths of at most two edges
#' semiring_closure(W, "min_plus")      # all-pairs shortest paths
#' @export
semiring_matmul <- function(A, B, semiring = c("min_plus", "max_plus", "bottleneck", "viterbi", "boolean", "log")) {
  semiring <- match.arg(semiring)
  c_semiring_matmul(as.matrix(A) + 0, as.matrix(B) + 0, .semiring_kind(semiring))
}

#' @rdname semiring_matmul
#' @export
semiring_closure <- function(W, semiring = c("min_plus", "max_plus", "bottleneck", "viterbi", "boolean")) {
  semiring <- match.arg(semiring)
  W <- as.matrix(W) + 0
  D <- c_semiring_closure(W, .semiring_kind(semiring))
  better <- switch(semiring, min_plus = diag(D) < diag(W) - 1e-12, diag(D) > diag(W) + 1e-12)
  if (any(better)) stop("a cycle improves on the diagonal (negative cycle for min_plus, positive for max_plus, gain above 1 for viterbi): no finite closure")
  D
}

#' Vector Instruction Set of the Compiled Kernels
#'
#' The dense elimination loops of the linear-program and KKT solvers run on NEON on ARM, on AVX2 with
#' fused multiply-add or SSE2 on x86-64, and on a plain C++ loop anywhere else (or when the package is
#' built with -DSIMPLEXGAME_NO_SIMD). The choice is made when the package is compiled. Results agree
#' across backends to rounding error, about 1e-15 relative.
#'
#' @return One of "neon", "avx2-fma", "sse2", "scalar".
#' @examples
#' simd_backend()
#' @export
simd_backend <- function() c_simd_backend()
