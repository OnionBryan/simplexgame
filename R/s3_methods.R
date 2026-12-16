# S3 Methods and Classes for Simplex Game Objects
#
# Provides idiomatic print, summary, plot, and conversion methods for
# research objects produced by simplexgame (registered in NAMESPACE).

# ==============================================================================
# 1. Walrasian Simulation Methods
# ==============================================================================

#' @export
print.walrasian_sim <- function(x, ...) {
  n <- length(x$final_prices)
  steps <- nrow(x$trajectory) - 1
  t_end <- max(x$trajectory$time)
  ke_end <- x$trajectory$kinetic_energy[nrow(x$trajectory)]

  cat("--- Networked Walrasian T\u00e2tonnement Simulation ---\n")
  cat(sprintf("Nodes: %d | Total Steps: %d | Simulated Time: %.2f\n", n, steps, t_end))
  cat(sprintf("Terminal Kinetic Energy: %.6e (Equilibrium stability)\n", ke_end))
  cat(sprintf("Terminal Laplacian Energy: %.6e\n", x$laplacian_energy))
  cat("Terminal Equilibrium Prices:\n")
  print(round(x$final_prices, 4))
  invisible(x)
}

#' @export
summary.walrasian_sim <- function(object, ...) {
  tr <- object$trajectory
  p_cols <- grep("^p_", colnames(tr), value = TRUE)
  p_mat <- as.matrix(tr[, p_cols])

  volatility <- apply(p_mat, 2, stats::sd)
  initial_p <- p_mat[1, ]
  final_p <- p_mat[nrow(p_mat), ]
  pct_change <- (final_p - initial_p) / pmax(initial_p, 1e-6) * 100

  summ_df <- data.frame(
    Node = seq_along(initial_p),
    Initial_Price = initial_p,
    Final_Price = final_p,
    Pct_Change = pct_change,
    Price_Volatility = volatility
  )

  res <- list(
    price_summary = summ_df,
    kinetic_energy_decay = tr$kinetic_energy[nrow(tr)] / max(tr$kinetic_energy[1], 1e-6),
    laplacian_potential = object$laplacian_energy
  )
  class(res) <- "summary_walrasian_sim"
  return(res)
}

#' @export
print.summary_walrasian_sim <- function(x, ...) {
  cat("=== Walrasian T\u00e2tonnement Summary ===\n")
  print(round(x$price_summary, 4))
  cat(sprintf("\nKinetic Energy Decay Ratio: %.6e\n", x$kinetic_energy_decay))
  cat(sprintf("Network Laplacian Potential: %.6e\n", x$laplacian_potential))
  invisible(x)
}

#' @export
plot.walrasian_sim <- function(x, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("ggplot2 required for plotting")
  }

  tr <- x$trajectory
  n <- length(x$final_prices)

  # Reshape prices to long format
  price_dfs <- list()
  for (i in seq_len(n)) {
    price_dfs[[i]] <- data.frame(
      time = tr$time,
      price = tr[[paste0("p_", i)]],
      node = paste0("Node_", i)
    )
  }
  df_long <- do.call(rbind, price_dfs)

  # Price convergence plot
  p1 <- ggplot2::ggplot(df_long, ggplot2::aes(x = .data$time, y = .data$price, color = .data$node)) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::labs(title = "Networked Walrasian Price T\u00e2tonnement", x = "Time", y = "Price", color = "Commodity") +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = "bottom")

  # Energy dissipation plot. With L = A - D the network energy p'Lp / 2 is non-positive and the
  # kinetic energy starts at zero, so the log axis shows magnitudes and skips exact zeros.
  log_magnitude <- function(e) {
    e <- abs(e)
    e[e <= 0] <- NA_real_
    e
  }
  df_energy <- data.frame(
    time = tr$time,
    kinetic = log_magnitude(tr$kinetic_energy),
    potential = log_magnitude(tr$potential_energy)
  )

  p2 <- ggplot2::ggplot(df_energy, ggplot2::aes(x = .data$time)) +
    ggplot2::geom_line(ggplot2::aes(y = .data$kinetic, color = "Kinetic (Momentum)"), linewidth = 0.7, na.rm = TRUE) +
    ggplot2::geom_line(ggplot2::aes(y = .data$potential, color = "Laplacian (Potential, magnitude)"),
                       linewidth = 0.7, linetype = "dashed", na.rm = TRUE) +
    ggplot2::scale_y_log10() +
    ggplot2::labs(title = "Market Lyapunov Energy Dissipation", x = "Time", y = "Energy magnitude (log scale)", color = "Energy Type") +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = "bottom")

  return(list(prices_plot = p1, energy_plot = p2))
}

# ==============================================================================
# 2. Zero-Sum Game Solution Methods
# ==============================================================================

#' @export
print.zerosum_solution <- function(x, ...) {
  cat("--- Two-Player Zero-Sum Minimax Solution ---\n")
  cat(sprintf("Game Value (v*): %.6f\n", x$value))
  cat("Row Player Optimal Mixed Strategy (x*):\n")
  print(round(x$row_strategy, 4))
  cat("Column Player Optimal Mixed Strategy (y*):\n")
  print(round(x$col_strategy, 4))
  if (!is.null(x$iterations)) {
    cat(sprintf("Iterations to Convergence: %d\n", x$iterations))
  }
  invisible(x)
}

# ==============================================================================
# 3. Cooperative Game Solution Methods
# ==============================================================================

#' @export
print.coop_solution <- function(x, ...) {
  cat("--- Cooperative Game Allocation Solution ---\n")
  cat(sprintf("Solution Concept: %s\n", x$concept))
  cat(sprintf("Grand Coalition Value v(N): %.4f\n", x$grand_value))
  cat("Allocations:\n")
  print(round(x$allocations, 4))
  if (!is.null(x$std_error)) {
    cat(sprintf("Standard errors (%d sampling units):\n", x$n_units))
    print(signif(x$std_error, 3))
  }
  if (!is.null(x$in_core)) {
    cat(sprintf("Core Stability: %s (Max Excess: %.4e)\n",
                if (x$in_core) "IN CORE" else "OUTSIDE CORE", x$max_excess))
  }
  invisible(x)
}

#' @export
as.data.frame.coop_solution <- function(x, ...) {
  alloc <- as.numeric(x$allocations)
  # Shares of v(N), also when it is negative (a cost game); undefined when it is zero
  has_shares <- isTRUE(abs(x$grand_value) > 1e-12 * max(abs(alloc)))
  df <- data.frame(
    player = names(x$allocations),
    allocation = alloc,
    share = if (has_shares) alloc / x$grand_value else NA_real_,
    concept = x$concept,
    stringsAsFactors = FALSE
  )
  if (!is.null(x$banzhaf)) {
    df$banzhaf_power <- as.numeric(x$banzhaf)
  }
  return(df)
}
