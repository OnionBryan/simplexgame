#' Modular Empirical VC Syndicate Panel & Coalition Stability Analysis
#'
#' Connects empirical venture capital co-investment syndicates (from Form D / Form ADV panels)
#' directly to simplexgame's compiled cooperative game theoretic solvers (Shapley value,
#' Least-Core, Nucleolus) and Aitchison compositional geometry (ILR/CLR).
#'
#' @name syndicate_analysis
NULL

#' Load and Prepare Empirical Syndicate Panel Data
#'
#' Reads and joins empirical VC adviser co-investments and company outcomes from Form D
#' and Form ADV derived files or user-supplied data frames.
#'
#' @param adv_data File path or data.frame of VC advisers, one row per adviser-company
#'   pair, with columns `cik` and `crd` (optionally `adviser_hq_area`).
#' @param comp_data Optional file path or data.frame of VC-backed companies keyed by `cik`
#'   (optionally `csa_or_msa`, `listed`, `listed_year`, `year_incorporated`).
#' @param min_size Minimum syndicate size (default 2 for co-investment syndicates).
#' @param max_size Maximum syndicate size to include (default 10).
#' @return A data.frame of merged syndicate observations.
#' @examples
#' adv <- data.frame(cik = c(1, 1, 1, 2, 2), crd = c(11, 12, 13, 11, 14),
#'                   adviser_hq_area = c("Denver", "Boston", "Denver", "Austin", "Austin"))
#' comp <- data.frame(cik = c(1, 2), csa_or_msa = c("Denver", "Boston"))
#' panel <- syndicate_load_panel(adv, comp)
#' panel
#' @export
syndicate_load_panel <- function(adv_data, comp_data = NULL, min_size = 2L, max_size = 10L) {
  if (missing(adv_data) || is.null(adv_data)) stop("adv_data (file path or data.frame) is required")
  if (is.character(adv_data)) adv_data <- utils::read.csv(adv_data, stringsAsFactors = FALSE)
  if (is.character(comp_data)) comp_data <- utils::read.csv(comp_data, stringsAsFactors = FALSE)

  df <- as.data.frame(adv_data)
  if (!all(c("cik", "crd") %in% colnames(df))) {
    stop("Adviser data must contain 'cik' and 'crd' columns")
  }

  if (!is.null(comp_data)) {
    comp_cols <- c("cik", intersect(c("csa_or_msa", "listed", "listed_year", "year_incorporated"), colnames(comp_data)))
    comp_sub <- comp_data[, comp_cols, drop = FALSE]
    comp_sub <- comp_sub[!duplicated(comp_sub$cik), ]
    df <- merge(df, comp_sub, by = "cik", all.x = TRUE)
  }

  # Local vs Non-Local Classification
  if ("adviser_hq_area" %in% colnames(df) && "csa_or_msa" %in% colnames(df)) {
    df$is_local <- ifelse(!is.na(df$adviser_hq_area) & !is.na(df$csa_or_msa) &
                           df$adviser_hq_area != "" & df$csa_or_msa != "",
                         as.integer(df$adviser_hq_area == df$csa_or_msa), 0L)
  } else if (!"is_local" %in% colnames(df)) {
    df$is_local <- 0L
  }

  # Compute syndicate size per company
  counts <- stats::aggregate(crd ~ cik, data = df, FUN = length)
  colnames(counts)[2] <- "syndicate_size"
  df <- merge(df, counts, by = "cik")

  df <- df[df$syndicate_size >= min_size & df$syndicate_size <= max_size, ]
  df <- df[order(df$cik, df$crd), ]
  rownames(df) <- NULL
  return(df)
}

#' Construct Characteristic Function for an Empirical Syndicate
#'
#' Generates the 2^n characteristic value vector for all coalitions in a syndicate,
#' incorporating capital returns to scale and network broker diversity bonuses.
#'
#' @param n Number of syndicate members.
#' @param is_local Integer/logical vector of length n indicating whether each VC is local.
#' @param weights Optional numeric vector of length n representing VC weights (experience/capital).
#' @param model Valuation model: "diversity" (mixed local/non-local bonus) or "scale".
#' @param alpha Concavity parameter for returns to coalition size (default 0.8).
#' @param diversity_bonus Proportional bonus if coalition contains both local and non-local VCs (default 0.25).
#' @return A numeric vector of length 2^n.
#' @examples
#' # Three members, the first one local: mixed coalitions earn the diversity bonus
#' syndicate_characteristic_values(3, is_local = c(1, 0, 0))
#' @export
syndicate_characteristic_values <- function(n, is_local = rep(0L, n), weights = NULL,
                                            model = c("diversity", "scale"),
                                            alpha = 0.8, diversity_bonus = 0.25) {
  model <- match.arg(model)
  if (is.null(weights)) weights <- rep(1.0, n)
  weights <- as.numeric(weights)
  is_local <- as.integer(is_local)

  num_coalitions <- 2^n
  v <- numeric(num_coalitions)

  for (S in seq_len(num_coalitions - 1)) {
    members <- which(as.logical(intToBits(S)[seq_len(n)]))
    w_sum <- sum(weights[members])
    base_val <- (w_sum)^alpha

    mult <- 1.0
    if (model == "diversity" && diversity_bonus > 0) {
      has_loc <- any(is_local[members] == 1L)
      has_nonloc <- any(is_local[members] == 0L)
      if (has_loc && has_nonloc) {
        mult <- 1.0 + diversity_bonus
      }
    }

    v[S + 1] <- base_val * mult
  }

  return(v)
}

#' Solve Cooperative Game for a Single Empirical Syndicate
#'
#' Evaluates the Shapley value, Least Core excess, Nucleolus, and Aitchison ILR coordinates
#' for an empirical syndicate.
#'
#' @param syndicate_df Data frame containing rows for one syndicate (same CIK).
#' @param weights Optional numeric vector of member weights.
#' @param model Valuation model: "diversity" or "scale".
#' @param alpha Returns to scale concavity (default 0.8).
#' @param diversity_bonus Diversity synergy multiplier (default 0.25).
#' @return An S3 object of class `syndicate_solution`.
#' @examples
#' adv <- data.frame(cik = c(1, 1, 1, 2, 2), crd = c(11, 12, 13, 11, 14),
#'                   adviser_hq_area = c("Denver", "Boston", "Denver", "Austin", "Austin"))
#' comp <- data.frame(cik = c(1, 2), csa_or_msa = c("Denver", "Boston"))
#' panel <- syndicate_load_panel(adv, comp)
#' syndicate_solve(panel[panel$cik == 1, ])
#' @export
syndicate_solve <- function(syndicate_df, weights = NULL, model = "diversity",
                            alpha = 0.8, diversity_bonus = 0.25) {
  syndicate_df <- as.data.frame(syndicate_df)
  n <- nrow(syndicate_df)
  if (n < 2) stop("Syndicate must contain at least 2 members")

  is_local <- if ("is_local" %in% colnames(syndicate_df)) syndicate_df$is_local else rep(0L, n)
  member_names <- if ("crd" %in% colnames(syndicate_df)) paste0("CRD_", syndicate_df$crd) else paste0("VC_", seq_len(n))

  v <- syndicate_characteristic_values(n, is_local = is_local, weights = weights,
                                       model = model, alpha = alpha, diversity_bonus = diversity_bonus)

  sh <- game_shapley(v, n)
  names(sh$allocations) <- member_names

  lc <- game_least_core(v, n)
  names(lc$least_core_allocation) <- member_names

  nuc <- game_nucleolus(v, n)
  names(nuc$allocations) <- member_names

  # Simplex shares
  sh_share <- sh$allocations / max(sum(sh$allocations), 1e-12)
  nuc_share <- nuc$allocations / max(sum(nuc$allocations), 1e-12)

  ilr_sh <- ilr_transform(sh_share)
  clr_sh <- clr_transform(sh_share)

  res <- list(
    cik = if ("cik" %in% colnames(syndicate_df)) syndicate_df$cik[1] else NA,
    n_members = n,
    members = syndicate_df,
    grand_value = v[length(v)],
    shapley = sh$allocations,
    shapley_share = sh_share,
    least_core_epsilon = lc$epsilon_star,
    least_core_allocation = lc$least_core_allocation,
    in_core = (lc$epsilon_star <= 1e-7),
    nucleolus = nuc$allocations,
    nucleolus_share = nuc_share,
    ilr_shapley = ilr_sh,
    clr_shapley = clr_sh
  )
  class(res) <- "syndicate_solution"
  return(res)
}

#' @export
print.syndicate_solution <- function(x, ...) {
  cat(sprintf("=== Venture Capital Syndicate Analysis [CIK: %s] ===\n", as.character(x$cik)))
  cat(sprintf("Syndicate Members: %d | Grand Coalition Value v(N): %.4f\n", x$n_members, x$grand_value))
  cat(sprintf("Core Stability: %s (Least-Core Epsilon*: %.4e)\n\n",
              if (x$in_core) "STABLE (In Core)" else "UNSTABLE (Requires Subsidy)",
              x$least_core_epsilon))

  cat("Shapley Value Allocations & Simplex Shares:\n")
  sh_df <- data.frame(
    Allocation = round(x$shapley, 4),
    Share = sprintf("%.2f%%", x$shapley_share * 100),
    Nucleolus = round(x$nucleolus, 4)
  )
  print(sh_df)

  cat(sprintf("\nILR Coordinates (Isometric Log-Ratio, D-1 = %d):\n", length(x$ilr_shapley)))
  print(round(x$ilr_shapley, 4))
  invisible(x)
}

#' Batch-Process Syndicate Panel for Econometric Analysis
#'
#' Computes coalition stability, Shapley allocations, and Aitchison ILR coordinates
#' across all syndicates in a panel dataset, producing an analysis-ready data frame.
#'
#' @param panel_data Cleaned syndicate panel from `syndicate_load_panel`.
#' @param model Valuation model: "diversity" or "scale".
#' @param alpha Concavity parameter (default 0.8).
#' @param diversity_bonus Local/non-local broker diversity premium (default 0.25).
#' @return A data.frame with one row per syndicate deal.
#' @examples
#' adv <- data.frame(cik = c(1, 1, 1, 2, 2), crd = c(11, 12, 13, 11, 14),
#'                   adviser_hq_area = c("Denver", "Boston", "Denver", "Austin", "Austin"))
#' comp <- data.frame(cik = c(1, 2), csa_or_msa = c("Denver", "Boston"))
#' panel <- syndicate_load_panel(adv, comp)
#' syndicate_panel_metrics(panel)
#' @export
syndicate_panel_metrics <- function(panel_data, model = "diversity", alpha = 0.8, diversity_bonus = 0.25) {
  ciks <- unique(panel_data$cik)
  results <- vector("list", length(ciks))

  for (idx in seq_along(ciks)) {
    c <- ciks[idx]
    sub <- panel_data[panel_data$cik == c, ]
    n <- nrow(sub)
    if (n < 2 || n > 10) next

    is_loc <- if ("is_local" %in% colnames(sub)) sub$is_local else rep(0L, n)
    n_loc <- sum(is_loc == 1L)
    n_nonloc <- sum(is_loc == 0L)

    sol <- syndicate_solve(sub, model = model, alpha = alpha, diversity_bonus = diversity_bonus)

    # Local vs non-local Shapley share
    loc_share <- if (n_loc > 0) sum(sol$shapley_share[is_loc == 1L]) else 0.0
    nonloc_share <- if (n_nonloc > 0) sum(sol$shapley_share[is_loc == 0L]) else 0.0

    row <- list(
      cik = c,
      year = if ("first_vc_year" %in% colnames(sub)) sub$first_vc_year[1] else NA_integer_,
      syndicate_size = n,
      num_local_vcs = n_loc,
      num_nonlocal_vcs = n_nonloc,
      has_mixed_diversity = as.integer(n_loc > 0 && n_nonloc > 0),
      grand_value = sol$grand_value,
      least_core_epsilon = sol$least_core_epsilon,
      core_stable = as.integer(sol$in_core),
      local_shapley_share = loc_share,
      nonlocal_shapley_share = nonloc_share,
      listed = if ("listed" %in% colnames(sub)) sub$listed[1] else NA_integer_,
      ilr_1 = if (length(sol$ilr_shapley) >= 1) sol$ilr_shapley[1] else NA_real_,
      ilr_2 = if (length(sol$ilr_shapley) >= 2) sol$ilr_shapley[2] else NA_real_
    )

    results[[idx]] <- row
  }

  valid_results <- results[!vapply(results, is.null, logical(1))]
  do.call(rbind, lapply(valid_results, as.data.frame, stringsAsFactors = FALSE))
}
