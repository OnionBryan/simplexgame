# Spectrum of the simplex 1-skeleton, Sato-Tate moments, and the live
# paper5 Langlands shadow: Hecke trace a_p and the Bruhat-Tits tree.

library(simplexgame)

fails <- character()
check <- function(ok, desc) {
  if (isTRUE(ok)) cat(sprintf("[PASS] %s\n", desc))
  else {
    cat(sprintf("[FAIL] %s\n", desc))
    fails <<- c(fails, desc)
  }
}
near <- function(a, b, tol = 1e-10) max(abs(a - b)) <= tol

spec <- simplex_spectrum(4)
check(all(spec$kernel_residual == 0), "constants are the Laplacian kernel")
check(max(abs(spec$helmert_residual)) < 1e-10, "Helmert columns are eigenvectors of eigenvalue n")
check(spec$eigenvalue == 4 && spec$multiplicity == 3, "the tangent space is the multiplicity-(n-1) eigenspace")

# Trace of L is n(n-1): one 0 and (n-1) copies of n.
L <- simplex_laplacian(4)
check(sum(diag(L)) == 4 * 3, "the spectrum 0, n, ..., n accounts for the trace")

check(sato_tate_moment(0) == 1 && sato_tate_moment(1) == 0 &&
      sato_tate_moment(2) == 1 && sato_tate_moment(4) == 2 &&
      sato_tate_moment(3) == 0,
      "Sato-Tate moments are Catalan on even order and zero on odd order")

# Independent point count of y^2 = x^3 + 1 over F_5.
nE <- ec_point_count(0, 1, 5)
ap <- 5 + 1 - nE
slopes <- newton_slopes(ap, 5)
check(nE == 6 && ap == 0 && near(slopes, c(0.5, 0.5)),
      "y^2 = x^3 + 1 over F_5 is supersingular of slopes (1/2, 1/2)")
# y^2 = x^3 + x + 1 over F_5 has nine points, so a_p = -3, ordinary slopes (0, 1).
ap2 <- 5 + 1 - ec_point_count(1, 1, 5)
check(ap2 == -3 && near(newton_slopes(ap2, 5), c(0, 1)),
      "y^2 = x^3 + x + 1 over F_5 is ordinary of slopes (0, 1)")

# Live paper5 inside this R process (portable C++ fallback when the dylib is absent).
paper_ap <- ec_frobenius_trace(0, 1, 5)$ap
bt_l <- bruhat_tits_tree(3, 1, 3, 1, 1)
bt <- c(bt_l$valence, bt_l$sphere, bt_l$ball, bt_l$translation_length, bt_l$genus, bt_l$prime)
cat(sprintf("paper5 backend: %s\n", bt_l$backend))
check(paper_ap == ap, "live c_ec_ap matches the independent point count")
# Tree of valence p+1. Sphere and ball are the closed forms, not the driver.
p <- 3; r <- 1
sphere <- (p + 1) * p^(r - 1)
ball <- 1 + (p + 1) * (p^r - 1) / (p - 1)
check(bt[1] == p + 1 && bt[2] == sphere && bt[3] == ball && bt[4] == 1 && bt[5] == 1,
      "live Bruhat-Tits tree matches valence, sphere, ball, and translation length")

# Cohomology is the kernel. The dual split of the edge space is cycles plus cuts.
bet <- simplex_betti(4)
check(bet$b0 == 1 && bet$b1 == 3 && bet$cut_dimension == 3 && isTRUE(bet$splits_edges),
      "H^0 and the cycle space split the edges against the cut space")
poles <- laplacian_poles(4)
check(identical(poles$poles, c(0, 4)) && identical(poles$residue_rank, c(1L, 3L)),
      "resolvent poles sit on the spectrum and the residue ranks are the split")
parts <- hodge_split(c(3, 0, 0))
check(near(parts$harmonic, c(1, 1, 1)) && near(parts$coexact, c(2, -1, -1)) &&
      near(parts$harmonic + parts$coexact, c(3, 0, 0)) && abs(sum(parts$coexact)) < 1e-12,
      "Hodge split writes a function as harmonic cohomology plus a tangent vector")

# The zeta pole at u = 1 is the Laplacian kernel. Spectrum produces the same
# reciprocal as paper5's Bass determinant on the triangle.
zeta <- ihara_from_spectrum(3)
check(sum(zeta) == 0, "Z(u) has a pole at u = 1, the cohomology pole")
coeffs <- as.integer(ihara_zeta(3, rbind(c(0, 1), c(1, 2), c(0, 2)))$coefficients)
check(identical(as.integer(zeta), coeffs),
      "Ihara reciprocal from the Laplacian spectrum matches live c_ihara_zeta")
check(isTRUE(isocrystal_splits(ap2, 5)) && !isTRUE(isocrystal_splits(ap, 5)),
      "ordinary Bun point splits into two slopes and the supersingular point does not")

cat(sprintf("\n%d checks failed\n", length(fails)))
if (length(fails)) stop("FAILED: ", paste(fails, collapse = "; "))
