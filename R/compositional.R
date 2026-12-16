# Compositional Zero Replacement and Log-Ratio Transformations
#
# Implementation of the multiplicative replacement of Martin-Fernandez et al. (2003)
# for compositions containing zeros, which preserves the log-ratios among the
# non-zero parts.

#' Multiplicative Zero Replacement
#'
#' Replaces zeros in a compositional vector or matrix while preserving all pairwise
#' log-ratios between non-zero components (Martin-Fernandez, Barcelo-Vidal and
#' Pawlowsky-Glahn 2003). The composition is closed to sum to one; each of its z zero parts becomes
#' `delta`, and each positive part x_j becomes `x_j * (1 - z * delta)`.
#'
#' @param x Compositional vector or matrix (one composition per row) of finite, non-negative values.
#' @param delta Positive replacement value on the closed (proportion) scale; the number of zeros times
#'   `delta` must stay below 1. The default is half the smallest closed positive part of each
#'   composition, or a tenth of that part divided by the number of zeros when the zeros would
#'   otherwise take the whole unit.
#' @return Composition summing to 1 with zeros replaced and the log-ratios of the positive parts kept.
#' @references Martin-Fernandez, J. A., Barcelo-Vidal, C., and Pawlowsky-Glahn, V. (2003). Dealing with
#'   zeros and missing values in compositional data sets using nonparametric imputation. Mathematical
#'   Geology 35, 253-278.
#' @examples
#' multiplicative_zero_replacement(c(0, 0.4, 0.6))
#' @export
multiplicative_zero_replacement <- function(x, delta = NULL) {
  if (!is.null(delta) && !(is.numeric(delta) && length(delta) == 1 && is.finite(delta) && delta > 0)) {
    stop("delta must be one positive number")
  }
  replace_vec <- function(v) {
    v <- as.numeric(v)
    if (any(!is.finite(v)) || any(v < 0)) stop("compositions must be finite and non-negative", call. = FALSE)
    d <- length(v)
    is_zero <- v == 0
    n_zeros <- sum(is_zero)
    if (n_zeros == 0) return(v / sum(v))
    if (n_zeros == d) stop("Composition contains only zeros; cannot impute")

    # The replacement is defined on the closed composition (Martin-Fernandez et al.
    # 2003): close the positive parts first, so counts and unclosed inputs work.
    v_pos <- v[!is_zero] / sum(v[!is_zero])
    min_pos <- min(v_pos)
    if (is.null(delta)) {
      d_val <- 0.5 * min_pos
      if (d_val * n_zeros >= 1) d_val <- 0.1 * min_pos / n_zeros
    } else {
      d_val <- delta
      if (d_val * n_zeros >= 1) {
        stop("delta = ", delta, " for ", n_zeros, " zeros leaves nothing for the positive parts; use a smaller delta",
             call. = FALSE)
      }
    }

    out <- numeric(d)
    out[is_zero] <- d_val
    out[!is_zero] <- v_pos * (1 - d_val * n_zeros)
    return(out / sum(out))
  }

  if (is.vector(x)) {
    return(replace_vec(x))
  }

  if (is.matrix(x) || is.data.frame(x)) {
    m <- as.matrix(x)
    for (i in seq_len(nrow(m))) {
      m[i, ] <- replace_vec(m[i, ])
    }
    return(m)
  }

  stop("Input must be a numeric vector, matrix, or data.frame")
}

#' Closure Operation
#'
#' Rescales a positive vector or rows of a matrix to sum to 1.
#'
#' @param x Numeric vector or matrix with non-negative entries.
#' @return Closed composition summing to 1.
#' @examples
#' simplex_closure(c(2, 3, 5))
#' @export
simplex_closure <- function(x) {
  if (is.vector(x)) {
    s <- sum(x)
    if (s <= 0) stop("Sum of vector must be strictly positive")
    return(x / s)
  }
  if (is.matrix(x) || is.data.frame(x)) {
    m <- as.matrix(x)
    rs <- rowSums(m)
    if (any(rs <= 0)) stop("All row sums must be strictly positive")
    return(m / rs)
  }
  stop("Input must be a numeric vector, matrix, or data.frame")
}

#' Aitchison Perturbation (Simplex Addition)
#'
#' Computes the perturbation of x by y, `C(x1 * y1, ..., xD * yD)`, where C is the closure.
#'
#' @param x First composition on S^D.
#' @param y Second composition on S^D.
#' @return Perturbed composition on S^D.
#' @examples
#' aitchison_perturbation(c(0.2, 0.3, 0.5), c(0.5, 0.25, 0.25))
#' @export
aitchison_perturbation <- function(x, y) {
  if (length(x) != length(y)) stop("Compositions must have the same dimension")
  simplex_closure(x * y)
}

#' Aitchison Powering (Simplex Scalar Multiplication)
#'
#' Computes the power transformation of x by alpha, `C(x1^alpha, ..., xD^alpha)`, where C is the closure.
#'
#' @param alpha Scalar real number.
#' @param x Composition on S^D.
#' @return Powered composition on S^D.
#' @examples
#' aitchison_powering(2, c(0.2, 0.3, 0.5))
#' @export
aitchison_powering <- function(alpha, x) {
  simplex_closure(x^alpha)
}

#' Centered Log-Ratio (CLR) Transformation
#'
#' Maps S^D to the hyperplane \{ z in R^D : sum(z) == 0 \}
#' clr(x)_i = ln(x_i / g(x)), where g(x) is the geometric mean.
#'
#' @param x Vector or matrix of compositions.
#' @param zero_handling Character string: "multiplicative" (see [multiplicative_zero_replacement()]) or
#'   "none".
#' @param delta Replacement value for zeros, passed to [multiplicative_zero_replacement()].
#' @return Vector or matrix in CLR coordinates.
#' @examples
#' z <- clr_transform(c(0.2, 0.3, 0.5))
#' z
#' sum(z)    # CLR coordinates sum to zero
#' @export
clr_transform <- function(x, zero_handling = c("multiplicative", "none"), delta = NULL) {
  zero_handling <- match.arg(zero_handling)
  if (zero_handling == "multiplicative") {
    x <- multiplicative_zero_replacement(x, delta = delta)
  } else {
    x <- simplex_closure(x)
  }

  if (is.vector(x)) {
    geom_mean <- exp(mean(log(x)))
    return(log(x / geom_mean))
  }
  if (is.matrix(x) || is.data.frame(x)) {
    m <- as.matrix(x)
    log_m <- log(m)
    geom_means <- rowMeans(log_m)
    return(log_m - geom_means)
  }
  stop("Input must be vector, matrix, or data.frame")
}

#' Inverse Centered Log-Ratio (Inverse CLR / Softmax)
#'
#' Maps CLR coordinates back onto the simplex S^D.
#'
#' @param z Vector or matrix with sum of elements equal to 0.
#' @return Composition on the simplex.
#' @examples
#' clr_inverse(clr_transform(c(0.2, 0.3, 0.5)))
#' @export
clr_inverse <- function(z) {
  if (is.vector(z)) {
    return(simplex_closure(exp(z)))
  }
  if (is.matrix(z) || is.data.frame(z)) {
    return(simplex_closure(exp(as.matrix(z))))
  }
  stop("Input must be vector, matrix, or data.frame")
}

#' Aitchison Center (Geometric Mean Barycenter)
#'
#' Computes the mean of a sample of compositions in the Aitchison geometry, the closed vector of
#' geometric means:
#' x_bar_A = C( exp( mean(log(x_1)) ), ..., exp( mean(log(x_D)) ) )
#'
#' @param data Matrix or data.frame with D columns where each row is an observation.
#' @param zero_handling Character string for zero strategy ("multiplicative" or "none").
#' @return Compositional mean vector of length D.
#' @examples
#' X <- rbind(c(0.2, 0.3, 0.5), c(0.1, 0.6, 0.3), c(0.3, 0.3, 0.4))
#' aitchison_center(X)
#' @export
aitchison_center <- function(data, zero_handling = c("multiplicative", "none")) {
  zero_handling <- match.arg(zero_handling)
  m <- as.matrix(data)
  if (zero_handling == "multiplicative") {
    m <- multiplicative_zero_replacement(m)
  } else {
    m <- simplex_closure(m)
  }
  log_m <- log(m)
  means <- colMeans(log_m)
  return(simplex_closure(exp(means)))
}

#' Aitchison Distance
#'
#' Computes the Euclidean distance in CLR space between two compositions:
#' d_A(x, y) = || clr(x) - clr(y) ||_2
#'
#' @param x Composition vector on S^D.
#' @param y Composition vector on S^D.
#' @return Non-negative scalar distance.
#' @examples
#' aitchison_distance(c(0.2, 0.3, 0.5), c(0.1, 0.6, 0.3))
#' @export
aitchison_distance <- function(x, y) {
  cx <- clr_transform(x)
  cy <- clr_transform(y)
  sqrt(sum((cx - cy)^2))
}

#' Compositional Variation Matrix
#'
#' Computes the matrix of log-ratio variances tau_ij = Var(ln(x_i / x_j)), the measure of
#' dependence between parts that Aitchison (1982) proposes in place of the covariances of the raw
#' proportions, which the unit-sum constraint distorts.
#'
#' @param data Matrix or data.frame of compositional observations.
#' @return D x D symmetric matrix of pairwise log-ratio variances.
#' @references Aitchison, J. (1982). The statistical analysis of compositional data. Journal of the Royal
#'   Statistical Society Series B 44, 139-177.
#' @examples
#' X <- rbind(c(0.2, 0.3, 0.5), c(0.1, 0.6, 0.3), c(0.3, 0.3, 0.4), c(0.25, 0.25, 0.5))
#' compositional_variation_matrix(X)
#' @export
compositional_variation_matrix <- function(data) {
  m <- multiplicative_zero_replacement(data)
  d <- ncol(m)
  tau <- matrix(0, nrow = d, ncol = d)
  col_names <- colnames(data)
  if (is.null(col_names)) col_names <- paste0("V", seq_len(d))
  rownames(tau) <- col_names
  colnames(tau) <- col_names

  for (i in seq_len(d)) {
    for (j in seq_len(d)) {
      if (i != j) {
        log_ratio <- log(m[, i] / m[, j])
        tau[i, j] <- stats::var(log_ratio)
      }
    }
  }
  return(tau)
}
