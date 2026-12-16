# Publication-Quality Simplex Visualizations (ggplot2)
#
# Functions to generate camera-ready equilateral ternary simplex frames,
# vector field phase portraits, continuous trajectory streamlines,
# Aitchison confidence ellipses, and equilibria markers.

#' Generate Simplex Frame and Internal Coordinate Grid Lines
#'
#' @param labels Character vector of length 3 for the vertices (bottom-left, bottom-right, top).
#' @param grid_intervals Numeric intervals for interior grid guidelines (default seq(0.2, 0.8, by = 0.2)).
#' @return A list containing data frames for triangle boundary, grid lines, and vertex labels.
#' @examples
#' frame <- simplex_frame_data(labels = c("Rock", "Paper", "Scissors"))
#' names(frame)
#' @export
simplex_frame_data <- function(labels = c("Strategy 1", "Strategy 2", "Strategy 3"),
                               grid_intervals = seq(0.2, 0.8, by = 0.2)) {
  h <- sqrt(3) / 2
  boundary <- data.frame(
    x = c(0, 1, 0.5, 0),
    y = c(0, 0, h, 0)
  )

  lbl_df <- data.frame(
    x = c(-0.02, 1.02, 0.5),
    y = c(-0.04, -0.04, h + 0.04),
    label = labels,
    hjust = c(1, 0, 0.5),
    vjust = c(1, 1, 0)
  )

  grid_lines <- list()
  idx <- 1

  for (g in grid_intervals) {
    # Constant p3 = g (horizontal lines)
    p3_left <- c(1 - g, 0, g)
    p3_right <- c(0, 1 - g, g)
    xy_l <- simplex_project_2d(p3_left)
    xy_r <- simplex_project_2d(p3_right)
    grid_lines[[idx]] <- data.frame(x = xy_l[1], y = xy_l[2], xend = xy_r[1], yend = xy_r[2], type = "p3")
    idx <- idx + 1

    # Constant p2 = g
    p2_bot <- c(1 - g, g, 0)
    p2_top <- c(0, g, 1 - g)
    xy_b <- simplex_project_2d(p2_bot)
    xy_t <- simplex_project_2d(p2_top)
    grid_lines[[idx]] <- data.frame(x = xy_b[1], y = xy_b[2], xend = xy_t[1], yend = xy_t[2], type = "p2")
    idx <- idx + 1

    # Constant p1 = g
    p1_right <- c(g, 1 - g, 0)
    p1_top <- c(g, 0, 1 - g)
    xy_pr <- simplex_project_2d(p1_right)
    xy_pt <- simplex_project_2d(p1_top)
    grid_lines[[idx]] <- data.frame(x = xy_pr[1], y = xy_pr[2], xend = xy_pt[1], yend = xy_pt[2], type = "p1")
    idx <- idx + 1
  }

  df_grid <- do.call(rbind, grid_lines)

  return(list(
    boundary = boundary,
    labels = lbl_df,
    grid = df_grid
  ))
}

#' Simplex ggplot2 Theme
#'
#' Minimalist publication theme: no axes or background, narrow margins and a small legend on the right.
#' The equal scales an equilateral triangle needs are a coordinate setting, which [plot_simplex_phase()]
#' adds with `ggplot2::coord_fixed()`.
#'
#' @return A `ggplot2` theme object.
#' @examples
#' p <- plot_simplex_phase() + theme_simplex()
#' @export
theme_simplex <- function() {
  ggplot2::theme_void() +
    ggplot2::theme(
      plot.margin = ggplot2::margin(15, 15, 15, 15),
      legend.position = "right",
      legend.title = ggplot2::element_text(size = 9, face = "bold"),
      legend.text = ggplot2::element_text(size = 8)
    )
}

#' Plot Simplex Phase Portrait with Vector Field, Trajectories, and Confidence Regions
#'
#' @param vector_field Output of simplex_vector_field().
#' @param trajectories Single data.frame or list of data.frames from replicator_trajectory().
#' @param empirical_data Optional data.frame or matrix of compositions (3 columns) to overlay.
#' @param confidence_level Optional numeric (e.g. 0.95) to draw the ellipse of [simplex_confidence_ellipse()],
#'   the region expected to hold that share of the compositions, around the empirical data.
#' @param equilibria Optional list of equilibria from find_simplex_equilibria() to plot.
#' @param labels Vertex labels for bottom-left, bottom-right, top.
#' @param arrow_scale Scaling factor for vector field arrows (default 0.025).
#' @param show_grid Logical, whether to display internal dashed simplex guidelines (default TRUE).
#' @return A ggplot2 plot object.
#' @examples
#' A <- matrix(c(0, -1, 1, 1, 0, -1, -1, 1, 0), nrow = 3, byrow = TRUE)
#' vf <- simplex_vector_field(A, n_grid = 8)
#' tr <- replicator_trajectory(c(0.6, 0.3, 0.1), A, t_max = 5, dt = 0.05)
#' p <- plot_simplex_phase(vector_field = vf, trajectories = tr)
#' @export
plot_simplex_phase <- function(vector_field = NULL,
                               trajectories = NULL,
                               empirical_data = NULL,
                               confidence_level = NULL,
                               equilibria = NULL,
                               labels = c("Strategy 1", "Strategy 2", "Strategy 3"),
                               arrow_scale = 0.025,
                               show_grid = TRUE) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("ggplot2 is required for plotting")
  }

  geom_data <- simplex_frame_data(labels = labels)
  p <- ggplot2::ggplot() +
    ggplot2::coord_fixed(ratio = 1, xlim = c(-0.15, 1.15), ylim = c(-0.1, 1.0)) +
    theme_simplex()

  # 1. Guidelines
  if (show_grid) {
    p <- p + ggplot2::geom_segment(
      data = geom_data$grid,
      ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend),
      color = "gray85", linetype = "dotted", linewidth = 0.4
    )
  }

  # 2. Boundary Triangle
  p <- p + ggplot2::geom_path(
    data = geom_data$boundary,
    ggplot2::aes(x = .data$x, y = .data$y),
    color = "gray30", linewidth = 0.7
  )

  # 3. Vertex Labels
  p <- p + ggplot2::geom_text(
    data = geom_data$labels,
    ggplot2::aes(x = .data$x, y = .data$y, label = .data$label, hjust = .data$hjust, vjust = .data$vjust),
    fontface = "bold", size = 3.8
  )

  # 4. Vector Field
  if (!is.null(vector_field)) {
    vf <- vector_field
    max_sp <- max(vf$speed_2d)
    if (max_sp > 0) {
      vf$scale_factor <- arrow_scale * (vf$speed_2d / max_sp)
      vf$xend <- vf$x_2d + vf$dx_2d * (arrow_scale / max_sp)
      vf$yend <- vf$y_2d + vf$dy_2d * (arrow_scale / max_sp)

      vf <- vf[vf$speed_2d > 1e-6, ]

      p <- p + ggplot2::geom_segment(
        data = vf,
        ggplot2::aes(x = .data$x_2d, y = .data$y_2d, xend = .data$xend, yend = .data$yend, color = .data$speed_2d),
        arrow = ggplot2::arrow(length = ggplot2::unit(0.10, "cm"), type = "closed"),
        alpha = 0.8, linewidth = 0.45
      ) +
        ggplot2::scale_color_viridis_c(option = "plasma", name = "Velocity")
    }
  }

  # 5. Continuous Trajectories
  if (!is.null(trajectories)) {
    if (is.data.frame(trajectories)) trajectories <- list(trajectories)
    for (i in seq_along(trajectories)) {
      tr <- trajectories[[i]]
      if (!all(c("x_2d", "y_2d") %in% colnames(tr))) {
        coords <- simplex_project_2d(as.matrix(tr[, c("p1", "p2", "p3")]))
        tr$x_2d <- coords[, 1]
        tr$y_2d <- coords[, 2]
      }

      p <- p + ggplot2::geom_path(
        data = tr,
        ggplot2::aes(x = .data$x_2d, y = .data$y_2d),
        color = "black", linewidth = 0.85, alpha = 0.95
      )

      # Start Point
      p <- p + ggplot2::geom_point(
        data = tr[1, ],
        ggplot2::aes(x = .data$x_2d, y = .data$y_2d),
        color = "black", fill = "white", shape = 21, size = 2.5, stroke = 1.2
      )
    }
  }

  # 6. Empirical Data & Aitchison Confidence Ellipse
  if (!is.null(empirical_data)) {
    emp_coords <- simplex_project_2d(as.matrix(empirical_data))
    df_emp <- data.frame(x = emp_coords[, 1], y = emp_coords[, 2])

    p <- p + ggplot2::geom_point(
      data = df_emp,
      ggplot2::aes(x = .data$x, y = .data$y),
      color = "#2b5c8f", fill = "#4d90cd", alpha = 0.35, shape = 21, size = 1.8
    )

    # Confidence Ellipse in ILR space
    if (!is.null(confidence_level) && confidence_level > 0 && confidence_level < 1) {
      ellipse_res <- simplex_confidence_ellipse(empirical_data, level = confidence_level)
      p <- p + ggplot2::geom_path(
        data = ellipse_res$contour_2d,
        ggplot2::aes(x = .data$x, y = .data$y),
        color = "#1f4b7a", linewidth = 1.0, linetype = "dashed"
      )
    }

    # Aitchison Center (Diamond)
    center_p <- aitchison_center(empirical_data)
    center_xy <- simplex_project_2d(center_p)
    df_center <- data.frame(x = center_xy[1], y = center_xy[2])

    p <- p + ggplot2::geom_point(
      data = df_center,
      ggplot2::aes(x = .data$x, y = .data$y),
      color = "darkred", fill = "yellow", shape = 23, size = 3.6, stroke = 1.4
    )
  }

  # 7. Equilibria Fixed-Point Markers
  if (!is.null(equilibria) && length(equilibria) > 0) {
    for (eq in equilibria) {
      xy_eq <- simplex_project_2d(eq$state)
      df_eq <- data.frame(x = xy_eq[1], y = xy_eq[2], stab = eq$stability)

      col_eq <- if (grepl("Attractor", eq$stability)) "darkgreen" else if (grepl("Saddle", eq$stability)) "purple" else "red"
      p <- p + ggplot2::geom_point(
        data = df_eq,
        ggplot2::aes(x = .data$x, y = .data$y),
        color = col_eq, fill = col_eq, shape = 21, size = 3.2, stroke = 1.2
      )
    }
  }

  return(p)
}
