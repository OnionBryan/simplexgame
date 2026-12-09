#' Topological hypotheses that grant a bilinear saddle
#'
#' A saddle of a bilinear payoff on two simplices exists because those sets
#' are compact and convex in a finite-dimensional Banach space, where the
#' norm topology and the weak topology coincide. Sion's theorem then equates
#' the upper and lower values. In an infinite-dimensional space such as
#' L^infinity the norm ball is not norm-compact; Alaoglu supplies weak-star
#' compactness, and this solver does not pretend to compute that saddle.
#'
#' The controls of a differential game are not tangent vectors. They are a
#' fibre of a trivial bundle over the state. A strategy is a section of that
#' bundle. The Hamiltonian is the pairing of a cotangent vector with the
#' velocity of a pair of pure controls, and the fibrewise saddle is the
#' Ky Fan minimax of that pairing. When the state lies on a simplex, an
#' admissible velocity lies in the tangent space, the kernel of the sum,
#' which is the image of the Helmert basis.
#'
#' @param n,m Dimensions of the two strategy simplices.
#' @param ambient `finite_simplex` or `banach_unbounded`.
#' @return A list recording the Banach spaces, the topology, and whether
#'   Sion's theorem applies.
#' @examples
#' saddle_topology(3, 3)$sion_applies
#' saddle_topology(3, 3, ambient = "banach_unbounded")$sion_applies
#' @export
saddle_topology <- function(n, m, ambient = c("finite_simplex", "banach_unbounded")) {
  ambient <- match.arg(ambient)
  if (n < 1 || m < 1) stop("n and m must be at least 1")
  if (ambient == "finite_simplex") {
    list(
      banach = c(sprintf("R^%d", n), sprintf("R^%d", m)),
      topology = "euclidean_norm",
      weak_equals_norm = TRUE,
      strategy_sets = c("simplex", "simplex"),
      compact = TRUE,
      convex = TRUE,
      payoff_class = "bilinear_continuous",
      sion_applies = TRUE,
      alaoglu_needed = FALSE
    )
  } else {
    list(
      banach = c("L^infinity", "L^infinity"),
      topology = "weak_star",
      weak_equals_norm = FALSE,
      strategy_sets = c("unit_ball", "unit_ball"),
      compact = FALSE,
      convex = TRUE,
      payoff_class = "unspecified",
      sion_applies = FALSE,
      alaoglu_needed = TRUE
    )
  }
}

#' Trivial control bundle over a base of states
#'
#' The bundle is an object of the slice category of spaces over the base:
#' the projection forgets the fibre, and a section is a map from the base
#' back into the fibre of mixed controls.
#'
#' @param base A matrix whose rows are states, or a numeric vector of one coordinate.
#' @param fiber_n,fiber_m Dimensions of the two control simplices.
#' @return An object of class `control_bundle`.
#' @examples
#' bundle <- control_bundle(base = c(0, 0.5, 1), fiber_n = 2, fiber_m = 2)
#' bundle$fiber
#' nrow(bundle$base)
#' @export
control_bundle <- function(base, fiber_n, fiber_m) {
  if (fiber_n < 1 || fiber_m < 1) stop("fibre dimensions must be at least 1")
  if (is.null(dim(base))) base <- matrix(base, ncol = 1)
  base <- as.matrix(base)
  structure(
    list(
      base = base,
      fiber = c(fiber_n, fiber_m),
      trivial = TRUE,
      category = "slice",
      projection = "forget the fibre"
    ),
    class = "control_bundle"
  )
}

#' Cotangent-velocity pairing on one fibre
#'
#' @param cotangent Numeric cotangent vector.
#' @param velocity Array of dimension `c(length(cotangent), n, m)`.
#'   `velocity[, i, j]` is the state velocity of pure controls `(i, j)`.
#' @return The `n` by `m` Hamiltonian matrix.
#' @examples
#' # One state coordinate; velocity[1, i, j] is the drift under pure controls (i, j)
#' velocity <- array(c(1, -1, -1, 1), dim = c(1, 2, 2))
#' fiber_hamiltonian(cotangent = 2, velocity)
#' @export
fiber_hamiltonian <- function(cotangent, velocity) {
  cotangent <- as.numeric(cotangent)
  velocity <- as.array(velocity)
  if (length(dim(velocity)) != 3L) stop("velocity must be a 3-way array")
  if (dim(velocity)[1] != length(cotangent)) stop("cotangent length must match the velocity rows")
  storage.mode(velocity) <- "double"
  c_sg_fiber_hamiltonian(cotangent, velocity, dim(velocity))
}

#' Fibrewise saddle of the Hamiltonian
#'
#' Runs the Ky Fan solver on the pairing. If `tangent` is `TRUE`, every
#' pure velocity must lie in the tangent space of a simplex, the kernel of
#' the sum of coordinates.
#'
#' @param cotangent Cotangent vector.
#' @param velocity Three-way array of pure velocities.
#' @param tangent Whether to require the velocities to be tangent.
#' @param tol Tolerance for the tangency test.
#' @return The Ky Fan `zerosum_solution`.
#' @examples
#' # One state coordinate; velocity[1, i, j] is the drift under pure controls (i, j)
#' velocity <- array(c(1, -1, -1, 1), dim = c(1, 2, 2))
#' fiber_saddle(cotangent = 2, velocity)    # matching pennies, scaled by the cotangent
#' @export
fiber_saddle <- function(cotangent, velocity, tangent = FALSE, tol = 1e-8) {
  velocity <- as.array(velocity)
  if (isTRUE(tangent)) {
    sums <- apply(velocity, c(2, 3), sum)
    if (max(abs(sums)) > tol) stop("a pure velocity leaves the tangent space of the simplex")
    if (abs(sum(cotangent)) > tol) stop("the cotangent is not conormal to the all-ones vector")
  }
  ky_fan_minimax(fiber_hamiltonian(cotangent, velocity))
}

#' Equilibrium section of a control bundle
#'
#' The same fibre of velocities is paired with a cotangent at each base
#' point. Each value of the section is the Ky Fan saddle in that fibre.
#'
#' @param bundle A `control_bundle`. The base must have as many rows as `cotangents`.
#' @param cotangents Matrix of cotangent vectors, one row per base point.
#' @param velocity Three-way array of pure velocities, common to every fibre.
#' @param tangent Passed to [fiber_saddle()].
#' @return A list of `zerosum_solution` objects, one per base point.
#' @examples
#' # One state coordinate; velocity[1, i, j] is the drift under pure controls (i, j)
#' velocity <- array(c(1, -1, -1, 1), dim = c(1, 2, 2))
#' bundle <- control_bundle(base = c(0, 1), fiber_n = 2, fiber_m = 2)
#' sec <- equilibrium_section(bundle, cotangents = matrix(c(1, 2), ncol = 1), velocity)
#' sapply(sec, function(s) s$value)
#' @export
equilibrium_section <- function(bundle, cotangents, velocity, tangent = FALSE) {
  if (!inherits(bundle, "control_bundle")) stop("bundle must be a control_bundle")
  cotangents <- as.matrix(cotangents)
  if (nrow(cotangents) != nrow(bundle$base)) stop("one cotangent row per base point")
  if (ncol(cotangents) != dim(velocity)[1]) stop("cotangent width must match the velocity")
  lapply(seq_len(nrow(cotangents)), function(k) {
    fiber_saddle(cotangents[k, ], velocity, tangent = tangent)
  })
}
