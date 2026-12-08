# The dylib R loads, and the libraries it reaches in-process.
#
# 1. simplexgame.so has no link-time dependency on GHC or Forged-lab (portable).
# 2. paper5cat answers inside this R process when present; the portable C++
#    path gives the same numbers when it is not (checked in a child R with
#    SIMPLEXGAME_DISABLE_PAPER5=1).
# 3. LinARM DEC and the FNEON exterior kernel agree with closed forms.

library(simplexgame)

fails <- character()
check <- function(ok, desc) {
  if (isTRUE(ok)) cat(sprintf("[PASS] %s\n", desc))
  else {
    cat(sprintf("[FAIL] %s\n", desc))
    fails <<- c(fails, desc)
  }
}

st <- native_status()
cat(sprintf("paper5cat loaded: %s  fneon archive: %s\n", st$paper5cat_loaded, st$fneon_hardware_archive))

so <- getLoadedDLLs()[["simplexgame"]][["path"]]
if (Sys.info()[["sysname"]] == "Darwin" && nzchar(Sys.which("otool"))) {
  deps <- system2("otool", c("-L", shQuote(so)), stdout = TRUE)
  check(!any(grepl("libHSrts|libpaper5cat|libm5_", deps)),
        "simplexgame.so links no GHC RTS, paper5cat or m5 dylib")
}

# --- Exact objects, checked against closed forms ---
k4 <- t(combn(0:3, 2))
jac <- critical_group(4, k4)
check(identical(jac$invariant_factors, c(4L, 4L)) && jac$jacobian_order == 16,
      "Jac(K_4) = Z/4 + Z/4 and its order is Cayley's 4^(4-2) = 16")
check(identical(as.numeric(ihara_zeta(4, k4)$coefficients), ihara_from_spectrum(4)),
      "Bass determinant on K_4 equals the reciprocal from the Laplacian spectrum")
snf <- smith_normal_form(matrix(c(2, 4, 4, 6, 6, 12, 10, 4, 16), 3))
check(identical(snf$invariant_factors, c(2L, 2L, 12L)), "Smith normal form d1 | d2 | d3")
loop <- list(c(0, 1), c(1, 2), c(0, 2))
hp <- homology_profile(loop, 1)
check(hp$betti == 1 && length(hp$torsion) == 0, "H_1 of the hollow triangle is Z")
rp2 <- list(c(1,2,4), c(2,3,5), c(1,3,6), c(1,5,6), c(2,4,6), c(3,4,5),
            c(1,2,5), c(2,3,6), c(1,3,4), c(4,5,6))
hp2 <- homology_profile(rp2, 1)
check(hp2$betti == 0 && identical(hp2$torsion, 2L), "H_1 of the 6-vertex RP^2 is Z/2")

dc <- dec_complex(loop, 1)
check(identical(dc$betti, c(1L, 1L)) && all(dc$dd_max == 0), "DEC Betti numbers and d o d = 0")
check(dec_persistent_betti(loop, list(c(0, 1, 2)), 1) == 0,
      "the loop dies when the triangle is filled: persistent beta_1 = 0")
sk <- dec_stokes(list(c(0, 1, 2)), 0, c(1, 2, 4), c(1, 0, 0))
check(abs(sk$stokes_residual) < 1e-12, "Stokes: <omega, boundary c> = <d omega, c>")
d0 <- fneon_exterior(c(1, 2, 4, 8), 0, 4)
check(identical(d0, c(1, 3, 2, 7, 6, 4)), "FNEON d_0 on the colex edge basis of the 3-simplex")
d1 <- fneon_exterior(d0, 1, 4)
check(all(d1 == 0), "FNEON d_1 o d_0 = 0")

# --- Same numbers from the portable path (no paper5cat) ---
if (isTRUE(st$paper5cat_loaded)) {
  probe <- tempfile(fileext = ".R")
  writeLines(c(
    "library(simplexgame)",
    "k4 <- t(combn(0:3, 2))",
    "disc_cyc <- rbind(c(1L,2L), c(2L,3L), c(1L,3L), c(4L,5L), c(5L,6L), c(6L,7L), c(4L,7L))",
    "big_snf_mat <- matrix(c(2000000000L, 0L, 0L, 1L, 2000000000L, 0L, 0L, 1L, 2000000000L), 3, 3)",
    "x <- list(native_status()$paper5cat_loaded, ec_frobenius_trace(1, 1, 5)$ap,",
    "  unlist(bruhat_tits_tree(3, 2, 9, 1, 2)[1:6]), ihara_zeta(4, k4)$coefficients,",
    "  unlist(nilpotent_flow(3, -2, 5, 7)[1:4]), critical_group(4, k4)$invariant_factors,",
    "  critical_group(8, disc_cyc)[c('invariant_factors', 'invariant_factors_str', 'jacobian_order_str', 'torsion_bits', 'two_torsion_rank', 'torsion_rank')],",
    "  smith_normal_form(matrix(c(2, 4, 4, 6, 6, 12, 10, 4, 16), 3))$invariant_factors,",
    "  smith_normal_form(big_snf_mat)[c('invariant_factors', 'invariant_factors_str', 'rank')])",
    "dput(x)"), probe)
  rscript <- file.path(R.home("bin"), "Rscript")
  child <- system2(rscript, shQuote(probe), stdout = TRUE,
                   env = "SIMPLEXGAME_DISABLE_PAPER5=1")
  portable <- eval(parse(text = paste(child, collapse = "\n")))
  k4 <- t(combn(0:3, 2))
  disc_cyc <- rbind(c(1L,2L), c(2L,3L), c(1L,3L), c(4L,5L), c(5L,6L), c(6L,7L), c(4L,7L))
  big_snf_mat <- matrix(c(2000000000L, 0L, 0L, 1L, 2000000000L, 0L, 0L, 1L, 2000000000L), 3, 3)
  live <- list(ec_frobenius_trace(1, 1, 5)$ap,
               unlist(bruhat_tits_tree(3, 2, 9, 1, 2)[1:6]), ihara_zeta(4, k4)$coefficients,
               unlist(nilpotent_flow(3, -2, 5, 7)[1:4]), critical_group(4, k4)$invariant_factors,
               critical_group(8, disc_cyc)[c("invariant_factors", "invariant_factors_str", "jacobian_order_str", "torsion_bits", "two_torsion_rank", "torsion_rank")],
               smith_normal_form(matrix(c(2, 4, 4, 6, 6, 12, 10, 4, 16), 3))$invariant_factors,
               smith_normal_form(big_snf_mat)[c("invariant_factors", "invariant_factors_str", "rank")])
  check(identical(portable[[1]], FALSE), "child R runs without paper5cat")
  check(isTRUE(all.equal(portable[-1], live, check.attributes = FALSE)),
        "portable C++ path reproduces every paper5cat answer (including disconnected torsion & >int64 SNF)")
}

# --- Arbitrary-precision sandpile critical group & SNF: edge cases & >int64 analytic oracles ---
cg1 <- critical_group(1, matrix(integer(0), 0, 2))
check(cg1$jacobian_order_str == "1" && length(cg1$invariant_factors_str) == 0 && cg1$torsion_bits == 0,
      "Jac(K_1): trivial group of order 1 and 0 torsion bits")

cg_disc <- critical_group(4, rbind(c(1L, 2L), c(3L, 4L)))
check(cg_disc$jacobian_order_str == "0" && length(cg_disc$invariant_factors_str) == 0 && cg_disc$torsion_bits == 0,
      "Disconnected forest K_2 u K_2 has Jacobian order 0 and empty torsion")

# Disconnected graph with nontrivial cyclic components: K_3 u C_4 u K_1 -> T(coker L_red) = Z/3 (+) Z/4 = Z/12
cg_disc_cyc <- critical_group(8, rbind(c(1L,2L), c(2L,3L), c(1L,3L), c(4L,5L), c(5L,6L), c(6L,7L), c(4L,7L)))
check(cg_disc_cyc$jacobian_order_str == "0" &&
        identical(cg_disc_cyc$invariant_factors, 12L) &&
        identical(cg_disc_cyc$invariant_factors_str, "12") &&
        cg_disc_cyc$torsion_rank == 1L &&
        cg_disc_cyc$two_torsion_rank == 1L &&
        abs(cg_disc_cyc$torsion_bits - log2(12)) < 1e-12,
      "Disconnected K_3 u C_4 u K_1 preserves T(coker L_red) = Z/12 and torsion_bits = log2(12)")

# General Smith Normal Form exceeding int64 on 32-bit R IntegerMatrix: diag(1, 1, 8e27)
snf_big <- smith_normal_form(matrix(c(2000000000L, 0L, 0L, 1L, 2000000000L, 0L, 0L, 1L, 2000000000L), 3, 3))
check(snf_big$rank == 3L &&
        identical(snf_big$invariant_factors[1:2], c(1L, 1L)) &&
        is.na(snf_big$invariant_factors[3L]) &&
        identical(snf_big$invariant_factors_str, c("1", "1", "8000000000000000000000000000")),
      "smith_normal_form handles >int64 invariant factor 8e27 without error or signed overflow")

cg_tree <- critical_group(5, cbind(1:4, 2:5))
check(cg_tree$jacobian_order_str == "1" && cg_tree$torsion_rank == 0L && cg_tree$two_torsion_rank == 0L,
      "Tree P_5 has trivial critical group (order 1, torsion_rank 0)")

cg_multi <- critical_group(2, rbind(c(1L, 2L), c(1L, 2L), c(1L, 2L), c(1L, 1L)))
check(identical(cg_multi$invariant_factors, 3L) && cg_multi$jacobian_order_str == "3" && cg_multi$two_torsion_rank == 0L,
      "3-bond multigraph with self-loop has Jac = Z/3 (self-loop ignored)")

# Oracle 1: K_20 — |Jac(K_20)| = 20^18 = 262144000000000000000000 (> 2^63-1), Jac(K_20) = (Z/20)^18
k20 <- t(combn(1:20, 2))
jac20 <- critical_group(20, k20)
check(jac20$jacobian_order_str == "262144000000000000000000" &&
        identical(jac20$invariant_factors, rep(20L, 18)) &&
        identical(jac20$invariant_factors_str, rep("20", 18)) &&
        jac20$two_torsion_rank == 18L &&
        abs(jac20$torsion_bits - 18 * log2(20)) < 1e-10,
      "Jac(K_20) = (Z/20)^18: exact >int64 order 20^18 and 77.79 torsion bits")

# Oracle 2: Wedge of prime cycles/bonds p in {2..53} — single cyclic invariant factor 53# > 2^64
primes16 <- c(2L, 3L, 5L, 7L, 11L, 13L, 17L, 19L, 23L, 29L, 31L, 37L, 41L, 43L, 47L, 53L)
wedge_edges <- list()
nxt <- 2L
for (p in primes16) {
  if (p <= 7L && p > 2L) {
    vs <- c(1L, seq.int(nxt, length.out = p - 1L))
    nxt <- nxt + (p - 1L)
    wedge_edges[[length(wedge_edges) + 1L]] <- cbind(vs, c(vs[-1L], vs[1L]))
  } else {
    wedge_edges[[length(wedge_edges) + 1L]] <- cbind(rep(1L, p), rep(nxt, p))
    nxt <- nxt + 1L
  }
}
wedge_mat <- do.call(rbind, wedge_edges)
jac_primorial <- critical_group(nxt - 1L, wedge_mat)
check(jac_primorial$jacobian_order_str == "32589158477190044730" &&
        identical(jac_primorial$invariant_factors_str, "32589158477190044730") &&
        length(jac_primorial$invariant_factors) == 1L &&
        is.na(jac_primorial$invariant_factors[1L]) &&
        jac_primorial$torsion_rank == 1L &&
        jac_primorial$two_torsion_rank == 1L,
      "Prime-cycle wedge 53# (> 2^64): exact decimal string factor and NA_integer_ sentinel (no 32-bit wrap)")

# Disconnected >2^64 graph: (53# wedge) u K_1 — trees=0 fits int64 while 53# overflows int64
jac_prim_disc <- critical_group(nxt, wedge_mat)
check(jac_prim_disc$jacobian_order_str == "0" &&
        identical(jac_prim_disc$invariant_factors_str, "32589158477190044730") &&
        jac_prim_disc$torsion_rank == 1L,
      "Disconnected (53# wedge) u K_1 preserves >2^64 cokernel torsion factor on -2 FFI fallthrough")

# Oracle 3: 3-fold wedge H v H v H of 93-bit prime-order fan graph (C_shared = P^3, Z/P^4 BigUInt SNF)
fan_ds <- c(4L,5L,5L,5L,6L,4L,3L,4L,6L,5L,6L,5L,6L,3L,5L,5L,4L,6L,4L,6L,3L,
            4L,5L,3L,6L,5L,6L,5L,6L,5L,6L,4L,5L,5L,4L,6L,5L,4L,6L,5L,5L,6L)
m_fan <- length(fan_ds)
fan_blocks <- list()
v_off <- 2L
for (copy_idx in 1:3) {
  vs <- seq.int(v_off, length.out = m_fan)
  v_off <- v_off + m_fan
  # Path edges along vs (contributing +1 to endpoints and +2 to interior degrees)
  path_e <- cbind(vs[-m_fan], vs[-1L])
  # Apex edges to vertex 1 so total degree of vs[i] equals fan_ds[i]
  base_deg <- c(1L, rep(2L, m_fan - 2L), 1L)
  apex_mult <- fan_ds - base_deg
  apex_e <- cbind(rep(1L, sum(apex_mult)), rep(vs, times = apex_mult))
  fan_blocks[[copy_idx]] <- rbind(path_e, apex_e)
}
wedge3_p93 <- do.call(rbind, fan_blocks)
jac_p93 <- critical_group(v_off - 1L, wedge3_p93)
p93_str <- "5741819249175389996238862051"
p93_cube_str <- "189299100680889768650169995300776267451770042431922104292631882475040396001572318651"
check(jac_p93$jacobian_order_str == p93_cube_str &&
        identical(jac_p93$invariant_factors_str, rep(p93_str, 3)) &&
        all(is.na(jac_p93$invariant_factors)) &&
        jac_p93$torsion_rank == 3L &&
        jac_p93$two_torsion_rank == 0L,
      "3-fold 93-bit prime fan wedge: exact C_shared = P^3 cube root & BigUInt Z/P^4 SNF -> (Z/P)^3")

cat(sprintf("\n%d checks failed\n", length(fails)))
if (length(fails)) stop("FAILED: ", paste(fails, collapse = "; "))
