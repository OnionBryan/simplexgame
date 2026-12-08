# Topology that grants a saddle, and the control bundle it is a section of.

library(simplexgame)

fails <- character()
check <- function(ok, desc) {
  if (isTRUE(ok)) {
    cat(sprintf("[PASS] %s\n", desc))
  } else {
    cat(sprintf("[FAIL] %s\n", desc))
    fails <<- c(fails, desc)
  }
}
near <- function(a, b, tol = 1e-6) max(abs(a - b)) <= tol

top <- saddle_topology(2, 2)
check(isTRUE(top$compact) && isTRUE(top$convex) && isTRUE(top$sion_applies) &&
      isTRUE(top$weak_equals_norm) && !isTRUE(top$alaoglu_needed),
      "finite simplices are norm-compact and Sion applies")
banach <- saddle_topology(2, 2, "banach_unbounded")
check(!isTRUE(banach$sion_applies) && isTRUE(banach$alaoglu_needed) &&
      identical(banach$topology, "weak_star"),
      "an L-infinity ball needs Alaoglu and is not granted a computed saddle")

# Matching pennies on the simplices. The Ky Fan value is 0 and the mix is uniform.
# That is the saddle the compact convex topology produces.
penny <- matrix(c(1, -1, -1, 1), 2, byrow = TRUE)
sol <- ky_fan_minimax(penny, max_iter = 20000, tol = 1e-10)
check(near(sol$value, 0, 1e-10) && near(sol$row_strategy, c(0.5, 0.5), 1e-10),
      "Ky Fan saddle on the simplices is the matching-pennies mixture")

# Tangent bundle of the simplex: Helmert columns sum to 0 and are orthonormal.
V <- helmert_tangent_basis(3)
check(near(colSums(V), c(0, 0), 1e-12) && near(t(V) %*% V, diag(2), 1e-12),
      "Helmert basis is an orthonormal frame of the tangent space")

# Cotangent in the dual of that tangent space, identified by the Euclidean metric.
# Pure velocities are differences of the frame, hence tangent.
p <- V[, 1]
velocity <- array(0, dim = c(3, 2, 2))
for (i in 1:2) {
  for (j in 1:2) velocity[, i, j] <- V[, i] - V[, j]
}
H <- fiber_hamiltonian(p, velocity)
# p · (V[,i] - V[,j]) = delta_{1i} - V[,1]·V[,j]
expected <- outer(c(1, 0), c(1, 0), function(a, b) a - b)
check(near(H, expected, 1e-12), "the Hamiltonian is the cotangent-velocity pairing")

# Bilinear pairing H = [[0, 1], [-1, 0]] has exact Ky Fan minimax value 0.
sad <- fiber_saddle(p, velocity, tangent = TRUE)
check(near(sad$value, 0, 1e-10), "fibrewise Ky Fan value is the saddle of the pairing")

off <- velocity
off[1, 1, 1] <- off[1, 1, 1] + 1
blew <- tryCatch(fiber_saddle(p, off, tangent = TRUE), error = function(e) e)
check(inherits(blew, "error"), "a velocity off the tangent space is rejected")

base <- rbind(c(0.5, 0.3, 0.2), c(0.2, 0.2, 0.6))
bundle <- control_bundle(base, 2, 2)
check(bundle$trivial && identical(bundle$category, "slice") && nrow(bundle$base) == 2,
      "the control bundle is the trivial slice over the base")
cot <- rbind(V[, 1], V[, 2])
section <- equilibrium_section(bundle, cot, velocity, tangent = TRUE)
check(length(section) == 2 && near(section[[1]]$value, 0, 1e-10),
      "an equilibrium section picks a Ky Fan saddle in every fibre")

cat(sprintf("\n%d checks failed\n", length(fails)))
if (length(fails)) stop("FAILED: ", paste(fails, collapse = "; "))
