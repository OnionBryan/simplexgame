# Test Suite for Modular Empirical VC Syndicate Panel & Coalition Stability Analysis
# Verifies integration between Form D / Form ADV empirical data and simplexgame solvers.

library(simplexgame)

check <- function(cond, msg) {
  if (!cond) stop("Assertion failed: ", msg)
  cat("[PASS] ", msg, "\n", sep = "")
}

assert_almost_equal <- function(a, b, tol = 1e-7, desc = "") {
  diff <- max(abs(a - b))
  if (diff > tol) {
    stop(sprintf("Assertion failed: %s (diff = %.4e, tol = %.4e)", desc, diff, tol))
  }
  cat("[PASS] ", desc, "\n", sep = "")
}

cat("=== SECTION 1: EMPIRICAL SYNDICATE DATA LOADING & CLASSIFICATION ===\n")

# Empirical panel when SIMPLEXGAME_SYNDICATE_DIR points at the derived Form D files,
# otherwise a synthetic panel
panel_dir <- Sys.getenv("SIMPLEXGAME_SYNDICATE_DIR")
adv_path <- file.path(panel_dir, "formd_vc_backed_advisers.csv")
comp_path <- file.path(panel_dir, "formd_vc_backed_companies.csv")

check(inherits(tryCatch(syndicate_load_panel(), error = function(e) e), "error"),
      "syndicate_load_panel() without adviser data is an error, not a hidden default path")

if (nzchar(panel_dir) && file.exists(adv_path)) {
  panel <- syndicate_load_panel(adv_path, comp_path, min_size = 2L, max_size = 6L)
  check(nrow(panel) > 1000, "Loaded empirical syndicate panel with > 1000 co-investment observations")
  check("is_local" %in% colnames(panel), "Advisers classified into local vs non-local brokers")
  check(all(panel$syndicate_size >= 2 & panel$syndicate_size <= 6), "Filtered correctly by syndicate size")
} else {
  # Synthetic panel: 30 companies, 2 to 6 investors each, mixed local and outside advisers
  set.seed(2005)
  areas <- c("Denver", "Austin", "Boston", "SF")
  sizes <- sample(2:6, 30, replace = TRUE)
  comp_area <- sample(areas, 30, replace = TRUE)
  synthetic_adv <- do.call(rbind, lapply(seq_len(30), function(j) data.frame(
    cik = 1000 + j,
    crd = sort(sample(1:200, sizes[j])),
    adviser_hq_area = sample(areas, sizes[j], replace = TRUE),
    stringsAsFactors = FALSE
  )))
  synthetic_comp <- data.frame(cik = 1000 + seq_len(30), csa_or_msa = comp_area,
                               listed = rbinom(30, 1, 0.2), stringsAsFactors = FALSE)
  panel <- syndicate_load_panel(synthetic_adv, synthetic_comp, min_size = 2L, max_size = 6L)
  check(nrow(panel) == sum(sizes) && length(unique(panel$cik)) == 30, "Loaded synthetic 30-company panel")
  check(all(panel$is_local == as.integer(panel$adviser_hq_area == panel$csa_or_msa)),
        "Advisers classified into local vs non-local brokers")
}

cat("\n=== SECTION 2: COALITION CHARACTERISTIC FUNCTION & DIVERSITY PREMIUM ===\n")

# 3-member syndicate: 1 local, 2 non-local
n <- 3
is_local <- c(1L, 0L, 0L)
v_div <- syndicate_characteristic_values(n, is_local = is_local, model = "diversity",
                                         alpha = 0.8, diversity_bonus = 0.25)

check(length(v_div) == 8, "Characteristic function length equals 2^3 = 8")
check(v_div[1] == 0.0, "Empty coalition has value 0")

# Coalition {1, 2} has 1 local and 1 non-local -> receives 25% diversity bonus
# Base = 2^0.8 = 1.741101, with bonus = 1.741101 * 1.25 = 2.176377
v_12 <- v_div[3 + 1] # mask for {1, 2} is 1 + 2 = 3 -> index 4
assert_almost_equal(v_12, (2^0.8) * 1.25, tol = 1e-10, desc = "Diverse coalition {1, 2} receives exact 25% bonus")

# Coalition {2, 3} has 2 non-local -> no diversity bonus
v_23 <- v_div[6 + 1] # mask for {2, 3} is 2 + 4 = 6 -> index 7
assert_almost_equal(v_23, 2^0.8, tol = 1e-10, desc = "Homogeneous coalition {2, 3} receives standard scale value")

cat("\n=== SECTION 3: SYNDICATE COOPERATIVE GAME SOLUTION ===\n")

# Single syndicate solve
sample_synd <- panel[panel$cik == panel$cik[1], ]
sol <- syndicate_solve(sample_synd, model = "diversity", alpha = 0.8, diversity_bonus = 0.25)

check(inherits(sol, "syndicate_solution"), "syndicate_solve returns class 'syndicate_solution'")
check(sol$n_members == nrow(sample_synd), "Member count matches syndicate size")
assert_almost_equal(sum(sol$shapley), sol$grand_value, tol = 1e-10, desc = "Shapley allocation satisfies grand coalition efficiency")
assert_almost_equal(sum(sol$shapley_share), 1.0, tol = 1e-10, desc = "Shapley shares sum to 1 on the simplex")
assert_almost_equal(sum(sol$nucleolus_share), 1.0, tol = 1e-10, desc = "Nucleolus shares sum to 1 on the simplex")
check(is.numeric(sol$least_core_epsilon), "Least-core subsidy epsilon* computed")

# Verify S3 print output
out_txt <- utils::capture.output(print(sol))
check(any(grepl("Venture Capital Syndicate Analysis", out_txt)), "S3 print method displays header")
check(any(grepl("Core Stability", out_txt)), "S3 print method displays Core Stability")

cat("\n=== SECTION 4: BATCH PANEL METRICS & ECONOMETRIC DATA PREPARATION ===\n")

# Batch process first 100 observations of the panel
sub_panel <- panel[panel$cik %in% unique(panel$cik)[1:25], ]
metrics_df <- syndicate_panel_metrics(sub_panel, model = "diversity", alpha = 0.8, diversity_bonus = 0.25)

check(nrow(metrics_df) == 25, "Computed metrics for all 25 syndicate deals")
check(all(c("cik", "syndicate_size", "least_core_epsilon", "core_stable",
            "local_shapley_share", "nonlocal_shapley_share", "ilr_1") %in% colnames(metrics_df)),
      "Metrics table includes all econometric variables and Aitchison ILR coordinates")
check(all(metrics_df$local_shapley_share + metrics_df$nonlocal_shapley_share <= 1.0001),
      "Shapley shares partition grand coalition value across investor types")

cat("\n===================================================\n")
cat("TOTAL TESTS PASSED CLEANLY. SYNDICATE COOPERATIVE PIPELINE VERIFIED.\n")
