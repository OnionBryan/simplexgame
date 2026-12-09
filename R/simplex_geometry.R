# Simplex Geometry and Coordinate Projections
#
# Exact equilateral isometric projection between 2-simplex (ternary)
# space and 2D Cartesian screen coordinates, with Euclidean projection
# onto the probability simplex.

#' Project Barycentric Coordinates to 2D Equilateral Cartesian Coordinates
#'
#' @param p A vector of length 3, or a matrix or data frame with 3 columns summing to 1:
#'   `p[, 1]` is the bottom-left vertex (strategy 1), `p[, 2]` the bottom-right vertex
#'   (strategy 2) and `p[, 3]` the top vertex (strategy 3).
#' @return A matrix or numeric vector of length 2 with Cartesian coordinates (X, Y).
#' @examples
#' simplex_project_2d(c(1, 0, 0))     # bottom-left vertex
#' simplex_project_2d(rep(1/3, 3))    # barycentre
#' @export
simplex_project_2d <- function(p) {
  if (is.vector(p) && length(p) == 3) {
    p <- p / sum(p)
    x <- p[2] + 0.5 * p[3]
    y <- (sqrt(3) / 2) * p[3]
    return(c(x = as.numeric(x), y = as.numeric(y)))
  }

  if (is.matrix(p) || is.data.frame(p)) {
    if (ncol(p) != 3) stop("p must have exactly 3 columns")
    p_mat <- as.matrix(p)
    row_sums <- rowSums(p_mat)
    row_sums[row_sums == 0] <- 1
    p_norm <- p_mat / row_sums

    x <- p_norm[, 2] + 0.5 * p_norm[, 3]
    y <- (sqrt(3) / 2) * p_norm[, 3]
    return(cbind(x = x, y = y))
  }

  stop("Input must be a numeric vector of length 3 or matrix/data.frame with 3 columns")
}

#' Invert 2D Cartesian Coordinates to Barycentric Coordinates
#'
#' @param x Numeric X coordinate or 2-column matrix/data.frame of (X, Y).
#' @param y Numeric Y coordinate (if x is scalar or vector).
#' @param clamp Logical, if TRUE projects any out-of-bounds point onto the closed simplex.
#' @return A matrix or vector of length 3 with barycentric coordinates (p1, p2, p3).
#' @examples
#' xy <- simplex_project_2d(c(0.2, 0.3, 0.5))
#' simplex_invert_2d(xy[1], xy[2])
#' @export
simplex_invert_2d <- function(x, y = NULL, clamp = TRUE) {
  if (is.matrix(x) || is.data.frame(x)) {
    coords <- as.matrix(x)
    x_val <- coords[, 1]
    y_val <- coords[, 2]
  } else {
    x_val <- x
    y_val <- y
  }

  if (is.null(y_val)) stop("Y coordinate must be supplied")

  p3 <- (2 / sqrt(3)) * y_val
  p2 <- x_val - (y_val / sqrt(3))
  p1 <- 1 - x_val - (y_val / sqrt(3))

  res <- cbind(p1 = p1, p2 = p2, p3 = p3)

  if (clamp) {
    for (i in seq_len(nrow(res))) {
      res[i, ] <- project_to_simplex(res[i, ])
    }
  }

  if (nrow(res) == 1) {
    return(drop(res))
  }
  return(res)
}

#' Euclidean Projection of an Arbitrary Real Vector onto the Probability Simplex
#'
#' Exact orthogonal projection onto Delta^\{K-1\} = \{ x >= 0 : sum(x) == 1 \}
#' using the sorting algorithm (Wang & Carreira-Perpinan 2013 / Duchi et al. 2008).
#'
#' @param v Numeric vector of length K.
#' @return Projected vector of length K on the simplex.
#' @examples
#' project_to_simplex(c(0.8, 0.6, -0.1))
#' @export
project_to_simplex <- function(v) {
  k <- length(v)
  if (k == 0) return(v)
  if (any(!is.finite(v))) stop("v must contain finite values")
  v_shifted <- v - max(v)
  u <- sort(v_shifted, decreasing = TRUE)
  css <- cumsum(u)
  rho_idx <- which(u + (1 - css) / seq_len(k) > 0)
  if (length(rho_idx) == 0) {
    # Fallback to uniform distribution
    return(rep(1 / k, k))
  }
  rho <- max(rho_idx)
  theta <- (1 - css[rho]) / rho
  w <- pmax(v_shifted + theta, 0)
  # Normalize defensively against float imprecision
  return(w / sum(w))
}

#' Cluster / Reduce High-Dimensional Simplex Data to 2-Simplex (Ternary)
#'
#' @param data Matrix or data.frame with K columns where rows represent compositions.
#' @param clusters Named list of 3 integer vectors or character vectors specifying column membership.
#' @return A matrix with 3 columns (summing to 1 per row) named after the cluster list.
#' @examples
#' X <- rbind(c(0.1, 0.2, 0.3, 0.4), c(0.4, 0.3, 0.2, 0.1))
#' simplex_cluster_reduce(X, clusters = list(low = 1, mid = c(2, 3), high = 4))
#' @export
simplex_cluster_reduce <- function(data, clusters) {
  if (length(clusters) != 3) {
    stop("clusters must be a list of length 3 defining strategic groupings for the 2-simplex")
  }
  df <- as.data.frame(data)
  res <- matrix(0, nrow = nrow(df), ncol = 3)
  c_names <- names(clusters)
  if (is.null(c_names)) c_names <- c("Cluster1", "Cluster2", "Cluster3")
  colnames(res) <- c_names

  for (i in 1:3) {
    cols <- clusters[[i]]
    if (is.character(cols)) {
      sub_mat <- as.matrix(df[, cols, drop = FALSE])
    } else {
      sub_mat <- as.matrix(df[, cols, drop = FALSE])
    }
    res[, i] <- rowSums(sub_mat)
  }

  # Normalize rows
  r_sums <- rowSums(res)
  r_sums[r_sums == 0] <- 1
  res <- res / r_sums
  return(as.data.frame(res))
}
