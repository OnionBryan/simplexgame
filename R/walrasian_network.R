#' Walrasian Tâtonnement Phase Derivative
#'
#' Evaluates (dp/dt, dv/dt) for the coupled price-momentum system.
#'
#' The model is spatial general-equilibrium price dynamics over a broker network,
#' written as a damped wave equation on the graph:
#' \deqn{dp/dt = v, \qquad dv/dt = \alpha Z(p) + \beta L p - \gamma v.}
#' [walrasian_tatonnement_rk4()] integrates it by fourth-order Runge-Kutta, with
#' sparse graph support and non-negative price reflection.
#'
#' @param state Combined vector of length `2 * n`: `state[1:n]` holds the prices p and
#'   `state[(n + 1):(2 * n)]` the velocities v.
#' @param n Dimension (number of commodities / broker nodes).
#' @param Z Excess demand vector (length n) or function Z(p) returning length n.
#' @param L Network graph Laplacian in Jost's sign, L = A - D (adjacency minus degree; negative semidefinite), n x n,
#'   dense or Matrix::dgCMatrix. With this sign beta * L p evens prices out across links; passing D - A instead
#'   reverses the network term and pushes neighbouring prices apart.
#' @param alpha Coupling strength for excess demand Z (price elasticity of demand).
#' @param beta Network spatial diffusion coefficient (arbitrage transmission across graph L).
#' @param gamma Damping / friction coefficient (viscous market drag).
#' @return Derivative vector dstate of length 2*n.
#' @examples
#' # Path graph on three nodes, Laplacian in the sign L = A - D
#' L <- matrix(c(-1, 1, 0, 1, -2, 1, 0, 1, -1), 3, byrow = TRUE)
#' state <- c(1, 2, 4, 0, 0, 0)    # prices, then velocities
#' walrasian_deriv(state, n = 3, Z = c(0, 0, 0), L = L, alpha = 1, beta = 0.5, gamma = 0.3)
#' @export
walrasian_deriv <- function(state, n, Z, L, alpha, beta, gamma) {
  p <- state[1:n]
  v <- state[(n + 1):(2 * n)]

  dpdt <- v

  if (is.function(Z)) {
    z_val <- as.numeric(Z(p))
  } else {
    z_val <- as.numeric(Z)
  }

  lp <- as.numeric(L %*% p)
  dvdt <- alpha * z_val + beta * lp - gamma * v

  return(c(dpdt, dvdt))
}

#' Networked Walrasian Price Tâtonnement Simulator (RK4)
#'
#' Simulates the continuous second-order price adjustment process on a broker network.
#' Supports sparse Laplacian matrices (`Matrix::dgCMatrix`) and compiled C++ acceleration.
#'
#' @param p_init Initial price vector (length n, non-negative).
#' @param v_init Initial price momentum vector (length n, defaults to zero).
#' @param Z Excess demand vector (length n) or demand function Z(p).
#' @param L Network graph Laplacian in Jost's sign, L = A - D (adjacency minus degree; negative semidefinite), n x n,
#'   dense or Matrix::dgCMatrix. With this sign beta * L p evens prices out across links; passing D - A instead
#'   reverses the network term and pushes neighbouring prices apart.
#' @param alpha Excess demand acceleration factor (default 1.0).
#' @param beta Network diffusion factor across graph Laplacian (default 0.5).
#' @param gamma Market friction / damping factor (default 0.3).
#' @param dt Integration step size (default 0.02).
#' @param steps Number of RK4 integration steps (default 500).
#' @param engine Execution engine: "auto", "native" (compiled C++), or "r".
#' @return An S3 object of class `walrasian_sim` containing trajectory, final prices, energies.
#' @examples
#' A <- matrix(c(0, 1, 0, 1, 0, 1, 0, 1, 0), nrow = 3, byrow = TRUE)
#' L <- A - diag(rowSums(A))
#' Z <- function(p) c(3 - 1.5 * p[1], 2 - p[2], 1 - 0.5 * p[3])
#' sim <- walrasian_tatonnement_rk4(c(1, 1, 1), Z = Z, L = L, steps = 50)
#' sim$final_prices
#' @export
walrasian_tatonnement_rk4 <- function(p_init, v_init = NULL, Z, L,
                                      alpha = 1.0, beta = 0.5, gamma = 0.3,
                                      dt = 0.02, steps = 500,
                                      engine = c("auto", "native", "r")) {
  engine <- match.arg(engine)
  p_init <- as.numeric(p_init)
  n <- length(p_init)
  if (is.null(v_init)) v_init <- rep(0.0, n)
  v_init <- as.numeric(v_init)

  if (nrow(L) != n || ncol(L) != n) {
    stop("Laplacian matrix L must be n x n matching length of price vector")
  }
  if (any(diag(as.matrix(L)) > 0)) {
    warning("L has a positive diagonal (the D - A sign); the model's + beta * L p expects Jost's L = A - D, ",
            "under which prices even out across links. Pass -L if L was built as D - A.")
  }

  if (engine == "native" && !is.numeric(Z)) {
    stop("engine = \"native\" needs a static excess-demand vector Z; use engine = \"r\" or \"auto\" for a function Z(p)")
  }
  if (engine == "native" && !is.matrix(L)) L <- as.matrix(L)

  # Fast C++ path if Z is a static vector and engine is auto or native
  if ((engine == "native" || (engine == "auto" && is.numeric(Z))) && is.matrix(L)) {
    cpp_res <- c_network_tatonnement(
      p = p_init, v = v_init, Z = as.numeric(Z), L = as.matrix(L),
      alpha = alpha, beta = beta, gamma = gamma, dt = dt, steps = steps
    )
    final_p <- cpp_res$prices
    final_v <- cpp_res$velocities
    final_pe <- 0.5 * sum(final_p * (L %*% final_p))

    traj_mat <- cpp_res$trajectory
    cnames <- c("step", "time", paste0("p_", seq_len(n)), paste0("v_", seq_len(n)), "kinetic_energy", "potential_energy")
    colnames(traj_mat) <- cnames
    df_traj <- as.data.frame(traj_mat)

    res <- list(
      trajectory = df_traj,
      final_prices = final_p,
      final_velocities = final_v,
      laplacian_energy = final_pe
    )
    class(res) <- "walrasian_sim"
    return(res)
  }

  # Standard RK4 in R (supporting sparse Matrix and functional Z(p))
  state <- c(p_init, v_init)
  traj_mat <- matrix(0, nrow = steps + 1, ncol = 2 * n + 4)
  cnames <- c("step", "time", paste0("p_", seq_len(n)), paste0("v_", seq_len(n)), "kinetic_energy", "potential_energy")
  colnames(traj_mat) <- cnames

  traj_mat[1, ] <- c(0, 0, p_init, v_init, 0.5 * sum(v_init^2), 0.5 * sum(p_init * as.numeric(L %*% p_init)))

  for (s in seq_len(steps)) {
    k1 <- walrasian_deriv(state, n, Z, L, alpha, beta, gamma)
    k2 <- walrasian_deriv(state + 0.5 * dt * k1, n, Z, L, alpha, beta, gamma)
    k3 <- walrasian_deriv(state + 0.5 * dt * k2, n, Z, L, alpha, beta, gamma)
    k4 <- walrasian_deriv(state + dt * k3, n, Z, L, alpha, beta, gamma)

    state <- state + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

    for (i in seq_len(n)) {
      if (state[i] < 0.0) {
        state[i] <- 0.0
        if (state[n + i] < 0.0) state[n + i] <- 0.0
      }
    }

    p_curr <- state[1:n]
    v_curr <- state[(n + 1):(2 * n)]
    ke <- 0.5 * sum(v_curr^2)
    pe <- 0.5 * sum(p_curr * as.numeric(L %*% p_curr))

    traj_mat[s + 1, ] <- c(s, s * dt, p_curr, v_curr, ke, pe)
  }

  df_traj <- as.data.frame(traj_mat)
  final_p <- state[1:n]
  final_v <- state[(n + 1):(2 * n)]
  final_pe <- 0.5 * sum(final_p * as.numeric(L %*% final_p))

  res <- list(
    trajectory = df_traj,
    final_prices = final_p,
    final_velocities = final_v,
    laplacian_energy = final_pe
  )
  class(res) <- "walrasian_sim"
  return(res)
}
