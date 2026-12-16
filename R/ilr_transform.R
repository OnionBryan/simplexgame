# Isometric Log-Ratio (ILR) Geometry and Simplex Confidence Regions
#
# Implementation of the Egozcue et al. (2003) Isometric Log-Ratio (ILR)
# coordinate system, Aitchison Hilbert space inner products, and statistically
# rigorous compositional confidence regions.

#' Construct Orthonormal Helmert Contrast Matrix
#'
#' Builds the (D-1) x D matrix Psi such that `Psi %*% t(Psi)` is the identity of order D-1
#' and `t(Psi) %*% Psi` is the centring matrix `I - (1/D) * J`, with J the all-ones matrix.
#'
#' @param d Dimension of the composition (number of parts).
#' @return (d-1) x d orthonormal contrast matrix.
#' @examples
#' psi <- helmert_ilr_basis(3)
#' psi
#' round(psi %*% t(psi), 12)    # orthonormal rows
#' @export
helmert_ilr_basis <- function(d) {
  if (d < 2) stop("Dimension d must be >= 2")
  psi <- matrix(0, nrow = d - 1, ncol = d)
  for (i in seq_len(d - 1)) {
    factor <- 1 / sqrt(i * (i + 1))
    psi[i, seq_len(i)] <- factor
    psi[i, i + 1] <- -i * factor
  }
  return(psi)
}

#' Isometric Log-Ratio (ILR) Transformation
#'
#' Isometrically maps the simplex S^D to unconstrained Euclidean space R^\{D-1\}:
#' `ilr(x) = Psi %*% clr(x)`.
#'
#' @param x Vector or matrix of compositions on S^D (strictly positive).
#' @param psi Optional custom orthonormal contrast matrix.
#' @return Numeric vector (length D-1) or matrix (N x (D-1)) of unconstrained ILR coordinates.
#' @examples
#' y <- ilr_transform(c(0.2, 0.3, 0.5))
#' y
#' ilr_inverse(y)
#' @export
ilr_transform <- function(x, psi = NULL) {
  if (is.vector(x)) {
    d <- length(x)
    if (is.null(psi)) psi <- helmert_ilr_basis(d)
    clr_x <- clr_transform(x)
    return(as.numeric(psi %*% clr_x))
  }

  if (is.matrix(x) || is.data.frame(x)) {
    m <- as.matrix(x)
    d <- ncol(m)
    if (is.null(psi)) psi <- helmert_ilr_basis(d)
    clr_m <- clr_transform(m)
    return(t(psi %*% t(clr_m)))
  }

  stop("Input must be a vector, matrix, or data.frame")
}

#' Inverse Isometric Log-Ratio (Inverse ILR) Transformation
#'
#' Maps Euclidean coordinates in R^\{D-1\} back to S^D:
#' `x = C(exp(t(Psi) %*% y))`, where C is the closure.
#'
#' @param y Vector or matrix in ILR space.
#' @param psi Optional contrast matrix matching the forward transform.
#' @return Vector or matrix on the simplex S^D.
#' @examples
#' ilr_inverse(c(0.5, -0.25))
#' @export
ilr_inverse <- function(y, psi = NULL) {
  if (is.vector(y)) {
    d_minus_1 <- length(y)
    d <- d_minus_1 + 1
    if (is.null(psi)) psi <- helmert_ilr_basis(d)
    clr_coord <- as.numeric(t(psi) %*% y)
    return(simplex_closure(exp(clr_coord)))
  }

  if (is.matrix(y) || is.data.frame(y)) {
    m <- as.matrix(y)
    d_minus_1 <- ncol(m)
    d <- d_minus_1 + 1
    if (is.null(psi)) psi <- helmert_ilr_basis(d)
    clr_coords <- t(t(psi) %*% t(m))
    return(simplex_closure(exp(clr_coords)))
  }

  stop("Input must be vector, matrix, or data.frame")
}

#' Aitchison Inner Product and Norm
#'
#' Computes Hilbert space inner product <x, y>_a = sum(clr(x) * clr(y))
#' on the simplex S^D.
#'
#' @param x Composition on S^D.
#' @param y Composition on S^D (optional; if omitted, computes ||x||_a^2).
#' @return Scalar inner product or squared norm.
#' @examples
#' x <- c(0.2, 0.3, 0.5)
#' aitchison_inner_product(x, c(0.1, 0.6, 0.3))
#' aitchison_inner_product(x)    # squared Aitchison norm
#' @export
aitchison_inner_product <- function(x, y = NULL) {
  cx <- clr_transform(x)
  if (is.null(y)) {
    return(sum(cx^2))
  }
  cy <- clr_transform(y)
  return(sum(cx * cy))
}

#' Simplex Compositional Confidence Ellipse
#'
#' Draws the region expected to contain a given share of a population of three-part compositions, the
#' ellipse of constant Mahalanobis distance from the sample mean in ILR coordinates, mapped back to
#' the simplex and to the plotting plane. It assumes that the ILR coordinates are bivariate normal and takes
#' the sample mean and covariance as if they were known (radius from the chi-squared distribution with 2
#' degrees of freedom), so in small samples it is somewhat too narrow. It describes the spread of the
#' compositions; a confidence region for their mean would be smaller by a factor of the square root of
#' the sample size.
#'
#' @param data Matrix or data.frame with 3 columns representing empirical compositions.
#' @param level Share of the population the ellipse is to contain (default 0.95).
#' @param n_points Number of perimeter points along the ellipse boundary (default 120).
#' @return A list with `ilr_mean` and `ilr_cov` (sample mean and covariance in ILR coordinates),
#'   `contour_simplex` (the ellipse as compositions) and `contour_2d` (its plotting coordinates).
#' @examples
#' set.seed(1)
#' X <- simplex_closure(matrix(rexp(90, rate = rep(c(1, 2, 3), each = 30)), 30, 3))
#' ell <- simplex_confidence_ellipse(X, level = 0.9)
#' head(ell$contour_2d, 3)
#' @export
simplex_confidence_ellipse <- function(data, level = 0.95, n_points = 120) {
  m <- as.matrix(data)
  if (ncol(m) != 3) stop("Confidence ellipse visualization requires a 3-part composition (Delta^2)")

  # 1. Transform to unconstrained R^2 via ILR
  psi <- helmert_ilr_basis(3)
  y_ilr <- ilr_transform(m, psi = psi)

  # 2. Compute sample mean and covariance in ILR space
  y_mean <- colMeans(y_ilr)
  y_cov <- stats::cov(y_ilr)

  # 3. Generate circle in standard normal space
  theta <- seq(0, 2 * pi, length.out = n_points)
  circle <- rbind(cos(theta), sin(theta))

  # Critical radius from Chi-squared distribution with 2 degrees of freedom
  radius <- sqrt(stats::qchisq(level, df = 2))

  # Cholesky decomposition of covariance for affine transformation
  # Cov = R^T R
  chol_cov <- t(chol(y_cov))
  ellipse_ilr <- t(y_mean + radius * (chol_cov %*% circle))

  # 4. Pull back to simplex via inverse ILR
  ellipse_simplex <- ilr_inverse(ellipse_ilr, psi = psi)

  # 5. Project to Cartesian equilateral 2D screen coordinates
  coords_2d <- simplex_project_2d(ellipse_simplex)

  df_2d <- data.frame(
    x = coords_2d[, 1],
    y = coords_2d[, 2]
  )

  return(list(
    ilr_mean = y_mean,
    ilr_cov = y_cov,
    contour_simplex = ellipse_simplex,
    contour_2d = df_2d
  ))
}
