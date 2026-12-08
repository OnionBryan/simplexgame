# Linear programming on the package's own simplex tableau (src/gt/lp.hpp); no outside solver.

#' Linear Program on the Package's Simplex Tableau
#'
#' Solves min or max of c'x subject to rows of A x (<=, =, >=) b, with each variable either
#' nonnegative or free, on the compiled two-phase dense simplex with Bland's anti-cycling rule. The
#' problem is put in equality form internally: a slack or surplus variable per inequality and a
#' difference of two nonnegative variables per free variable. Dense tableaus suit the problems of this
#' package (a few thousand rows at most); it is not a sparse large-scale solver.
#'
#' @param objective Coefficient vector c (length n).
#' @param A Constraint matrix (m x n).
#' @param dir Character vector of length m with entries "<=", "=" or ">=".
#' @param rhs Right-hand side b (length m).
#' @param maximize TRUE to maximize, FALSE to minimize.
#' @param free Logical vector of length n (or indices) of variables that may be negative.
#' @return A list with `status` (0 = optimal; 1 = infeasible, unbounded, or the iteration limit),
#'   `objective` and `solution` (length n).
#' @references Dantzig, G. B. (1963). Linear Programming and Extensions. Princeton University Press.
#'   Bland, R. G. (1977). New finite pivoting rules for the simplex method. Mathematics of Operations
#'   Research 2, 103-107.
#' @examples
#' # Maximize 3*x1 + 2*x2 s.t. x1 + x2 <= 4, 2*x1 + x2 <= 5, x >= 0
#' A <- matrix(c(1, 1, 2, 1), nrow = 2, byrow = TRUE)
#' lp_solve(c(3, 2), A, c("<=", "<="), c(4, 5), maximize = TRUE)
#' @export
lp_solve <- function(objective, A, dir, rhs, maximize = FALSE, free = NULL) {
  A <- as.matrix(A); m <- nrow(A); n <- ncol(A)
  objective <- as.numeric(objective); rhs <- as.numeric(rhs)
  if (length(objective) != n || length(rhs) != m || length(dir) != m) stop("dimensions of objective, A, dir and rhs do not agree")
  if (!all(dir %in% c("<=", "=", ">=", "=="))) stop("dir entries must be \"<=\", \"=\" or \">=\"")
  if (anyNA(A) || anyNA(rhs) || anyNA(objective)) stop("the linear program has missing values")
  is_free <- logical(n)
  if (!is.null(free)) { if (is.logical(free)) is_free <- rep_len(free, n) else is_free[free] <- TRUE }
  nf <- sum(is_free)
  slack <- which(dir %in% c("<=", ">="))
  S <- matrix(0, m, length(slack))
  if (length(slack)) S[cbind(slack, seq_along(slack))] <- ifelse(dir[slack] == "<=", 1, -1)
  Aeq <- cbind(A, -A[, is_free, drop = FALSE], S)
  cost <- c(objective, -objective[is_free], rep(0, length(slack)))
  if (maximize) cost <- -cost
  res <- c_gt_lp_eq(Aeq, rhs, cost)
  if (res$status != 0) return(list(status = 1L, objective = NA_real_, solution = rep(NA_real_, n)))
  x <- res$x[seq_len(n)]
  if (nf) x[is_free] <- x[is_free] - res$x[n + seq_len(nf)]
  list(status = 0L, objective = sum(objective * x), solution = x)
}
