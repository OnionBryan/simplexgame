#!/usr/bin/env Rscript
# Comprehensive Microbenchmark Suite for simplexgame
# Compares native C++ Simplex Tableau LP against:
# 1. R's lpSolve (ANSI C lp_solve 5.5)
# 2. Python's scipy.optimize.linprog (HiGHS C++ dual simplex)

suppressPackageStartupMessages({
  library(simplexgame)
  library(lpSolve)
})

solve_lpsolve <- function(A) {
  n <- nrow(A)
  m <- ncol(A)
  shift <- min(A) - 1.0
  A_shift <- A - shift
  res <- lp("min", rep(1, n), t(A_shift), rep(">=", m), rep(1, m))
  if (res$status != 0) stop("lpSolve failed")
  p <- res$solution
  v_prime <- 1.0 / sum(p)
  val <- v_prime + shift
  x <- p * v_prime
  list(value = val, row = x)
}

dimensions <- c(3, 5, 10, 15, 20, 30, 40, 50)
reps <- 100

cat("=========================================================================================\n")
cat("  1. Simplexgame vs lpSolve (R): Zero-Sum Game LP Tableau Benchmark\n")
cat("=========================================================================================\n")
cat(sprintf("%-4s | %-12s | %-12s | %-10s | %-12s | %-12s\n",
            "N", "simplexgame", "lpSolve", "Speedup", "Diff Value", "Diff Strategy"))
cat("-----------------------------------------------------------------------------------------\n")

tmp_dir <- tempdir()
timing_df <- data.frame()

for (n in dimensions) {
  set.seed(42 + n)
  A <- matrix(runif(n * n, -10, 10), nrow = n, ncol = n)
  
  mat_file <- file.path(tmp_dir, sprintf("matrix_%d.csv", n))
  write.table(A, mat_file, sep = ",", row.names = FALSE, col.names = FALSE)

  # Warmup
  s_sg <- solve_zerosum_matrix(A)
  s_lp <- solve_lpsolve(A)

  # Export simplexgame solution for Python comparison
  sg_file <- file.path(tmp_dir, sprintf("sg_sol_%d.csv", n))
  write.table(matrix(c(s_sg$value, s_sg$row_strategy), nrow = 1),
              sg_file, sep = ",", row.names = FALSE, col.names = FALSE)

  # simplexgame timing
  t0 <- Sys.time()
  for (i in seq_len(reps)) s_sg <- solve_zerosum_matrix(A)
  t_sg <- as.numeric(Sys.time() - t0) / reps * 1e6

  # lpSolve timing
  t0 <- Sys.time()
  for (i in seq_len(reps)) s_lp <- solve_lpsolve(A)
  t_lp <- as.numeric(Sys.time() - t0) / reps * 1e6

  diff_val <- abs(s_sg$value - s_lp$value)
  diff_row <- max(abs(s_sg$row_strategy - s_lp$row))
  speedup <- t_lp / t_sg

  cat(sprintf("%-4d | %8.1f \u00b5s | %8.1f \u00b5s | %8.1fx  | %12.2e | %12.2e\n",
              n, t_sg, t_lp, speedup, diff_val, diff_row))

  timing_df <- rbind(timing_df, data.frame(n = n, t_sg = t_sg))
}

write.table(timing_df, file.path(tmp_dir, "sg_timings.csv"), sep = ",", row.names = FALSE)
cat("=========================================================================================\n\n")

# Run Python SciPy HiGHS comparison
py_script <- sprintf('
import os, time
import numpy as np
from scipy.optimize import linprog

dims = [%s]
reps = %d
tmp_dir = "%s"

sg_timings = {}
with open(os.path.join(tmp_dir, "sg_timings.csv")) as f:
    lines = f.readlines()[1:]
    for line in lines:
        parts = line.strip().split(",")
        sg_timings[int(parts[0])] = float(parts[1])

print("=========================================================================================")
print("  2. Simplexgame vs SciPy HiGHS (Python): Cross-Language Benchmark")
print("=========================================================================================")
print(f"{\'N\':<4} | {\'simplexgame\':<12} | {\'SciPy HiGHS\':<12} | {\'Speedup\':<10} | {\'Diff Value\':<12} | {\'Diff Strategy\':<12}")
print("-----------------------------------------------------------------------------------------")

for n in dims:
    mat_file = os.path.join(tmp_dir, f"matrix_{n}.csv")
    A = np.loadtxt(mat_file, delimiter=",")
    shift = np.min(A) - 1.0
    A_shift = A - shift
    c = np.ones(n)
    A_ub = -A_shift.T
    b_ub = -np.ones(n)

    sg_file = os.path.join(tmp_dir, f"sg_sol_{n}.csv")
    sg_data = np.loadtxt(sg_file, delimiter=",")
    val_sg = sg_data[0]
    row_sg = sg_data[1:]

    # Warmup
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=(0, None), method="highs")
    p = res.x
    val_scipy = 1.0 / np.sum(p) + shift
    row_scipy = p / np.sum(p)

    t0 = time.perf_counter()
    for _ in range(reps):
        res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=(0, None), method="highs")
    t_scipy = (time.perf_counter() - t0) / reps * 1e6

    t_sg = sg_timings[n]
    speedup = t_scipy / t_sg
    diff_val = abs(val_sg - val_scipy)
    diff_row = np.max(np.abs(row_sg - row_scipy))

    print(f"{n:<4} | {t_sg:8.1f} \u00b5s | {t_scipy:8.1f} \u00b5s | {speedup:8.1f}x  | {diff_val:12.2e} | {diff_row:12.2e}")
print("=========================================================================================")
', paste(dimensions, collapse = ", "), reps, tmp_dir)

py_file <- file.path(tmp_dir, "run_scipy_bench.py")
writeLines(py_script, py_file)
system2("python3", py_file)
