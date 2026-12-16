#' Spatial Von Neumann Growth Equilibrium via Dirac Operator
#'
#' Computes the economic expansion rate alpha and activity ray psi
#' over a broker network using the Dirac operator D (square root of graph Laplacian)
#' and mass/production matrix M via:
#' 1. Rayleigh quotient gradient ascent (mode = "rayleigh_ascent") for maximal expansion rate.
#' 2. Gradient descent on the squared residual ||M psi - alpha D psi||^2 / 2 (mode =
#'    "lagrangian_descent"), which stops at whichever growth ray is near the starting point.
#'
#' @param D Dirac operator matrix (n x n) representing spatial diffusion / square root of Laplacian.
#' @param M Mass / production multiplier matrix (n x n) representing local economic transformations.
#' @param psi_init Initial state spinor / activity ray (length n). Defaults to uniform 1/sqrt(n).
#' @param lr Learning rate / gradient step size (default 0.02).
#' @param steps Number of iterations (default 1000).
#' @param tol Convergence tolerance on residual norm (default 1e-7).
#' @param mode Optimization mode: "rayleigh_ascent" (default, maximizes growth rate)
#'             or "lagrangian_descent" (minimizes the squared residual).
#' @return A list containing:
#'         - alpha: The Von Neumann expansion rate (growth factor) at the returned psi.
#'         - psi: The normalized equilibrium production activity ray (sum(psi^2) == 1, psi >= 0).
#'         - residual_norm: || M * psi - alpha * D * psi ||_2.
#'         - convergence_history: data.frame of step, alpha, and residual_norm.
#' @examples
#' res <- von_neumann_dirac_growth(diag(3), diag(c(2.5, 1.8, 1.2)), steps = 100)
#' res$alpha
#' @export
von_neumann_dirac_growth <- function(D, M, psi_init = NULL, lr = 0.02, steps = 1000,
                                     tol = 1e-7, mode = c("rayleigh_ascent", "lagrangian_descent")) {
  mode <- match.arg(mode)
  D <- as.matrix(D)
  M <- as.matrix(M)
  n <- nrow(D)

  if (ncol(D) != n || nrow(M) != n || ncol(M) != n) {
    stop("Matrices D and M must both be square n x n matrices of identical dimension")
  }

  if (is.null(psi_init)) {
    psi <- rep(1 / sqrt(n), n)
  } else {
    psi <- as.numeric(psi_init)
    norm_init <- sqrt(sum(psi^2))
    if (norm_init <= 0) stop("Initial psi must have non-zero norm")
    psi <- psi / norm_init
  }

  alpha <- 1.0
  history <- vector("list", steps)
  rec_count <- 0

  for (step in seq_len(steps)) {
    # Matrix-vector products
    D_psi <- as.numeric(D %*% psi)
    M_psi <- as.numeric(M %*% psi)

    # Rayleigh quotient for alpha: (psi^T D^T M psi) / (psi^T D^T D psi)
    num <- sum(D_psi * M_psi)
    den <- sum(D_psi * D_psi)

    if (den > 1e-12) {
      alpha <- num / den
    }

    # Residual r = M*psi - alpha*D*psi
    residual <- M_psi - alpha * D_psi
    res_norm <- sqrt(sum(residual^2))

    rec_count <- rec_count + 1
    history[[rec_count]] <- list(step = step, alpha = alpha, residual_norm = res_norm)

    if (res_norm < tol && step > 20) {
      break
    }

    if (mode == "rayleigh_ascent") {
      # Gradient of Rayleigh quotient alpha(psi) w.r.t psi:
      # grad proportional to (D^T M + M^T D) psi / 2 - alpha * D^T D psi
      # For symmetric D, M: D^T (M psi - alpha D psi)
      grad_asc <- as.numeric(t(D) %*% residual) / max(den, 1e-12)
      psi <- psi + lr * grad_asc
    } else {
      # Squared residual: grad = (M - alpha*D)^T * residual
      M_alpha_D <- M - alpha * D
      grad_desc <- as.numeric(t(M_alpha_D) %*% residual)
      psi <- psi - lr * grad_desc
    }

    # Economic non-negativity constraint (production cannot be negative)
    psi <- pmax(psi, 0.0)

    # L2 spinor normalization
    norm_val <- sqrt(sum(psi^2))
    if (norm_val > 0) {
      psi <- psi / norm_val
    } else {
      psi <- rep(1 / sqrt(n), n)
    }
  }

  df_hist <- do.call(rbind.data.frame, history[1:rec_count])

  # Final evaluations, with alpha the Rayleigh quotient of the psi that is returned
  D_psi <- as.numeric(D %*% psi)
  M_psi <- as.numeric(M %*% psi)
  if (sum(D_psi^2) > 1e-12) alpha <- sum(D_psi * M_psi) / sum(D_psi^2)
  final_res <- sqrt(sum((M_psi - alpha * D_psi)^2))

  return(list(
    alpha = alpha,
    psi = psi,
    residual_norm = final_res,
    convergence_history = df_hist
  ))
}
