# Dynamical Stability and Equilibrium Analysis for Replicator Systems
#
# Rigorous local stability analysis on the tangent bundle T Delta^\{n-1\},
# projected Jacobian computation, eigenvalue classification, and Evolutionarily
# Stable Strategy (ESS) verification (Maynard Smith conditions).

#' Replicator Dynamics Jacobian Matrix
#'
#' Computes the n x n Jacobian \eqn{J_{ij} = \partial \dot{x}_i / \partial x_j} on \eqn{R^n}:
#' \deqn{J_{ij} = \delta_{ij} \big((Ax)_i - x^T A x\big) + x_i \big(A_{ij} - (Ax)_j - (x^T A)_j\big)}
#'
#' @param x State vector on the simplex.
#' @param game Payoff matrix A (n x n). For nonlinear fitness functions,
#'             a central-difference numerical Jacobian is computed.
#' @param eps Step size of the central differences.
#' @return n x n Jacobian matrix.
#' @examples
#' A <- matrix(c(0, -1, 1, 1, 0, -1, -1, 1, 0), 3, byrow = TRUE)  # rock-paper-scissors
#' replicator_jacobian(rep(1/3, 3), A)
#' @export
replicator_jacobian <- function(x, game, eps = 1e-7) {
  x <- as.numeric(x)
  n <- length(x)

  if (is.matrix(game)) {
    a <- game
    ax <- as.numeric(a %*% x)
    xt_a_x <- sum(x * ax)
    xt_a <- as.numeric(t(x) %*% a)

    # Analytical Jacobian
    jac <- matrix(0, nrow = n, ncol = n)
    for (i in seq_len(n)) {
      for (j in seq_len(n)) {
        delta_ij <- if (i == j) 1.0 else 0.0
        jac[i, j] <- delta_ij * (ax[i] - xt_a_x) + x[i] * (a[i, j] - ax[j] - xt_a[j])
      }
    }
    return(jac)
  }

  # Numerical Jacobian for general nonlinear games via high-precision central difference
  jac <- matrix(0, nrow = n, ncol = n)
  for (j in seq_len(n)) {
    xp <- x; xp[j] <- xp[j] + eps
    xm <- x; xm[j] <- xm[j] - eps
    jac[, j] <- (replicator_deriv(xp, game) - replicator_deriv(xm, game)) / (2 * eps)
  }
  return(jac)
}

#' Tangent Space Projection Matrix for the Simplex
#'
#' Constructs the orthogonal projection onto T Delta^\{n-1\} = \{ v in R^n : sum(v) == 0 \}:
#' P = I_n - (1/n) * 1_n * 1_n^T
#'
#' @param n Dimension of the ambient space.
#' @return n x n symmetric idempotent projection matrix.
#' @examples
#' tangent_projection(3)
#' @export
tangent_projection <- function(n) {
  diag(n) - matrix(1 / n, nrow = n, ncol = n)
}

#' Helmert Orthonormal Basis for Tangent Space
#'
#' Constructs an n x (n-1) matrix whose columns form an orthonormal basis
#' for the tangent space of the simplex: V^T V = I_\{n-1\}, V V^T = P.
#'
#' @param n Dimension of the simplex state space.
#' @return n x (n-1) orthonormal basis matrix.
#' @examples
#' V <- helmert_tangent_basis(3)
#' round(crossprod(V), 12)    # the columns are orthonormal
#' round(colSums(V), 12)      # and tangent to the simplex
#' @export
helmert_tangent_basis <- function(n) {
  if (n <= 1) stop("n must be >= 2")
  c_sg_helmert_basis(.as_whole(n, "n"))
}

#' Classify Local Stability of a Simplex Equilibrium
#'
#' Projects the Jacobian onto the (n-1)-dimensional tangent manifold
#' and computes its spectrum (eigenvalues):
#' J_tan = V^T * J * V
#'
#' @param x_eq Equilibrium vector on the simplex (where ||dx/dt|| approx 0).
#' @param game Payoff matrix or fitness function.
#' @return A list containing:
#'         - eigenvalues: Complex eigenvalues on the tangent space.
#'         - max_real_part: Real part of the dominant eigenvalue.
#'         - stability: Character string: "Attractor/Sink", "Unstable/Source",
#'                      "Saddle", "Center/Neutral", or "Non-hyperbolic".
#'         - jacobian_tangent: (n-1) x (n-1) projected Jacobian.
#' @examples
#' A <- matrix(c(0, -1, 1, 1, 0, -1, -1, 1, 0), 3, byrow = TRUE)  # rock-paper-scissors
#' st <- analyze_equilibrium_stability(rep(1/3, 3), A)
#' st$eigenvalues
#' st$stability
#' @export
analyze_equilibrium_stability <- function(x_eq, game) {
  x_eq <- as.numeric(x_eq)
  n <- length(x_eq)
  if (n < 2) stop("Analysis requires at least 2 dimensions")

  # Full Jacobian
  jac <- replicator_jacobian(x_eq, game)

  # Restrict to tangent space via orthonormal basis V
  v <- helmert_tangent_basis(n)
  jac_tan <- t(v) %*% jac %*% v

  ev <- eigen(jac_tan)$values
  real_parts <- Re(ev)
  max_re <- max(real_parts)
  min_re <- min(real_parts)

  tol <- 1e-6
  if (all(real_parts < -tol)) {
    stability <- "Attractor/Sink (Asymptotically Stable)"
  } else if (all(real_parts > tol)) {
    stability <- "Unstable/Source"
  } else if (any(real_parts > tol) && any(real_parts < -tol)) {
    stability <- "Saddle (Hyperbolic)"
  } else if (all(abs(real_parts) <= tol)) {
    stability <- "Center/Neutral (Conservative/Hamiltonian)"
  } else {
    stability <- "Non-hyperbolic / Degenerate"
  }

  return(list(
    eigenvalues = ev,
    max_real_part = max_re,
    min_real_part = min_re,
    stability = stability,
    jacobian_tangent = jac_tan
  ))
}

# Deterministic van der Corput radical inverse in prime base b for index k >= 1
.halton_1d <- function(k, b) {
  f <- 1.0
  r <- 0.0
  i <- k
  while (i > 0L) {
    f <- f / b
    r <- r + f * (i %% b)
    i <- i %/% b
  }
  r
}

# First m prime numbers (deterministic low-discrepancy bases for simplex sampling)
.first_primes <- function(m) {
  primes <- integer(m)
  count <- 0L
  cand <- 2L
  while (count < m) {
    is_p <- TRUE
    if (count > 0L) {
      lim <- floor(sqrt(cand))
      for (j in seq_len(count)) {
        pj <- primes[j]
        if (pj > lim) break
        if (cand %% pj == 0L) { is_p <- FALSE; break }
      }
    }
    if (is_p) {
      count <- count + 1L
      primes[count] <- cand
    }
    cand <- cand + 1L
  }
  primes
}

#' Evolutionarily Stable Strategy (ESS) Verification
#'
#' Tests Maynard Smith & Price (1973) conditions for a candidate strategy x*:
#' 1. Equilibrium / Nash: x*^T A x* >= y^T A x* for all y in Delta^\{n-1\}
#' 2. Stability against invasion: If x*^T A x* == y^T A x* (for y != x*),
#'    then x*^T A y > y^T A y.
#'
#' The second condition concerns the mutants y on the face of best responses to x*. When x* gives
#' positive weight to all of them, it holds exactly when the payoff form is negative definite on the
#' tangent space of that face (Haigh 1975), and that eigenvalue test decides. Otherwise it is tested
#' on the pure best responses and on `n_perturbations` sampled mutants: `is_ess = FALSE` then comes
#' with a mutant that invades, while `is_ess = TRUE` means that none of the mutants tried does.
#'
#' @param x_candidate Numeric vector on the simplex.
#' @param game Payoff matrix A (dim n x n).
#' @param n_perturbations Number of interior mutations y to test on the
#'   best-response face (default 500, generated by a deterministic Halton
#'   quasi-random sequence mapped uniformly onto the face without altering R's RNG).
#' @param tol Numerical tolerance.
#' @return A list with `is_nash`, `is_ess` and `min_invasion_margin`: the smallest value of
#'   x*^T A y - y^T A y over the mutants tried or, when x* is a strict pure equilibrium, the payoff gap
#'   to the next best reply.
#' @references Maynard Smith, J., and Price, G. R. (1973). The logic of animal conflict. Nature 246,
#'   15-18. Haigh, J. (1975). Game theory and evolution. Advances in Applied Probability 7, 8-11.
#' @examples
#' # Hawk-Dove game (V = 2, C = 4): mixed ESS at (0.5, 0.5)
#' A <- matrix(c(-1, 2, 0, 1), nrow = 2, byrow = TRUE)
#' check_ess(c(0.5, 0.5), A)
#' @export
check_ess <- function(x_candidate, game, n_perturbations = 500, tol = 1e-6) {
  if (!is.matrix(game)) stop("ESS verification currently requires a linear payoff matrix A")
  x_star <- as.numeric(project_to_simplex(x_candidate))
  n <- length(x_star)
  a <- game

  fit_star_star <- sum(x_star * (a %*% x_star))

  # Test Nash condition against pure strategies
  ax_star <- as.numeric(a %*% x_star)
  is_nash <- all(ax_star - fit_star_star <= tol)

  # Best-response support face F = { i : (A x*)_i == x*^T A x* }
  eq_face <- which(abs(ax_star - fit_star_star) <= tol)

  is_ess <- is_nash
  min_margin <- Inf

  if (is_nash && length(eq_face) >= 2) {
    # If x_star has full support on eq_face, the ESS condition is exactly negative
    # definiteness of V^T ((A_F + A_F^T)/2) V on the tangent space of the face
    # (Haigh 1975); that test then decides, and the sampled mutants only report a margin.
    exact <- all(x_star[eq_face] > tol)
    if (exact) {
      af <- a[eq_face, eq_face, drop = FALSE]
      vf <- helmert_tangent_basis(length(eq_face))
      sym_tan <- t(vf) %*% (0.5 * (af + t(af))) %*% vf
      max_eig <- max(eigen(sym_tan, symmetric = TRUE, only.values = TRUE)$values)
      is_ess <- max_eig < -tol
    }

    # Test pure strategies in eq_face and deterministic Halton-Dirichlet(1,...,1)
    # perturbations restricted to eq_face (does not touch .Random.seed or .GlobalEnv).
    m_face <- length(eq_face)
    bases <- .first_primes(m_face)
    candidates <- vector("list", m_face + n_perturbations)
    for (idx in seq_len(m_face)) {
      y <- rep(0, n)
      y[eq_face[idx]] <- 1
      candidates[[idx]] <- y
    }
    for (k in seq_len(n_perturbations)) {
      y_sub <- numeric(m_face)
      for (j in seq_len(m_face)) {
        u <- .halton_1d(k, bases[j])
        y_sub[j] <- -log(max(u, 1e-12))
      }
      y_sub <- y_sub / sum(y_sub)
      y <- rep(0, n)
      y[eq_face] <- y_sub
      candidates[[m_face + k]] <- y
    }

    for (y in candidates) {
      dist2 <- sum((y - x_star)^2)
      if (dist2 < 1e-8) next
      fit_star_y <- sum(x_star * (a %*% y))
      fit_y_y <- sum(y * (a %*% y))
      invasion_margin <- fit_star_y - fit_y_y
      min_margin <- min(min_margin, invasion_margin)
      # The ESS margin vanishes like |y - x*|^2 near x*, so compare it on that scale
      if (!exact && invasion_margin <= tol * dist2) {
        is_ess <- FALSE
        break
      }
    }
  } else if (is_nash && length(eq_face) == 1) {
    # Strict pure Nash equilibrium (always an ESS): report the best-response gap
    min_margin <- min(fit_star_star - ax_star[-eq_face])
  }

  return(list(
    is_nash = is_nash,
    is_ess = is_ess,
    min_invasion_margin = if (is.finite(min_margin)) min_margin else NA_real_
  ))
}

#' Locate Interior and Boundary Equilibria (Rest Points)
#'
#' Finds the states where dx/dt = 0 under the replicator dynamics. For a payoff matrix with at most ten
#' strategies every face of the simplex is examined: the rest points supported on a face solve a linear
#' system, so all isolated rest points are found, to rounding error. For a fitness function, or more than
#' ten strategies, the squared speed is minimized numerically from a grid of starting points (with more
#' than three strategies, from random ones drawn with R's random number generator); that search can
#' miss rest points and merges those closer than 0.03 to each other.
#'
#' @param game Payoff matrix or fitness function.
#' @param grid_res Resolution of the starting points of the numerical search.
#' @param tol A candidate is kept when its speed, the norm of dx/dt, is below this tolerance.
#' @param n_dim Strategy dimension when `game` is a function (default 3).
#' @return A list of equilibria with their states, stability classifications, eigenvalues and
#'   `continuum_dim`: 0 for an isolated rest point; d > 0 when the point is the minimum-norm
#'   representative of a d-dimensional continuum of rest points on its face (a warning names
#'   those faces).
#' @examples
#' # Coordination game: three pure attractors and the unstable mixed rest points
#' eq <- find_simplex_equilibria(diag(3), grid_res = 8)
#' length(eq)
#' t(sapply(eq, function(e) round(e$state, 3)))
#' @export
find_simplex_equilibria <- function(game, grid_res = 20, tol = 1e-5, n_dim = 3) {
  is_mat <- is.matrix(game)
  n <- if (is_mat) nrow(game) else as.integer(n_dim)
  if (n < 2) stop("Game dimension must be at least 2")
  exact <- is_mat && n <= 10

  candidates <- list()
  cont_dims <- integer(0)
  continuum_faces <- character(0)

  if (exact) {
    # Exact algebraic support enumeration via linear system solves
    for (k in seq_len(2^n - 1)) {
      S <- which(as.logical(intToBits(k)[seq_len(n)]))
      m <- length(S)
      if (m == 1) {
        cand <- numeric(n)
        cand[S] <- 1.0
        candidates[[length(candidates) + 1]] <- cand
        cont_dims <- c(cont_dims, 0L)
      } else {
        M <- matrix(0, m + 1, m + 1)
        M[1:m, 1:m] <- game[S, S]
        M[1:m, m + 1] <- -1.0
        M[m + 1, 1:m] <- 1.0
        b <- c(rep(0, m), 1.0)
        # SVD solve: a rank-deficient but consistent system is a continuum of rest
        # points on face S, represented by its minimum-norm solution.
        sv <- svd(M)
        rank_tol <- max(dim(M)) * max(sv$d) * 1e-12
        keep <- sv$d > rank_tol
        nullity <- sum(!keep)
        sol <- sv$v[, keep, drop = FALSE] %*% (crossprod(sv$u[, keep, drop = FALSE], b) / sv$d[keep])
        consistent <- max(abs(M %*% sol - b)) < 1e-9
        x_S <- sol[seq_len(m)]
        if (consistent && all(x_S > 1e-12) && abs(sum(x_S) - 1.0) < 1e-9) {
          cand <- numeric(n)
          cand[S] <- x_S
          candidates[[length(candidates) + 1]] <- cand
          cont_dims <- c(cont_dims, as.integer(nullity))
          if (nullity > 0) continuum_faces <- c(continuum_faces, paste0("{", paste(S, collapse = ","), "}"))
        }
      }
    }
  } else {
    seeds <- list()
    idx <- 1
    if (n == 2) {
      for (i in 0:grid_res) {
        p1 <- i / grid_res
        seeds[[idx]] <- c(p1, 1 - p1)
        idx <- idx + 1
      }
    } else if (n == 3) {
      for (i in 0:grid_res) {
        for (j in 0:(grid_res - i)) {
          p2 <- i / grid_res
          p3 <- j / grid_res
          p1 <- 1 - p2 - p3
          seeds[[idx]] <- c(p1, p2, p3)
          idx <- idx + 1
        }
      }
    } else {
      for (i in seq_len(n)) {
        e_i <- rep(0, n)
        e_i[i] <- 1
        seeds[[idx]] <- e_i
        idx <- idx + 1
      }
      seeds[[idx]] <- rep(1 / n, n)
      idx <- idx + 1
      for (k in seq_len(grid_res * n)) {
        z <- stats::rgamma(n, shape = 1)
        seeds[[idx]] <- z / sum(z)
        idx <- idx + 1
      }
    }

    # Pre-screen seeds by velocity norm to only optimize from basin candidates
    d_norms <- vapply(seeds, function(s) {
      d <- replicator_deriv(s, game)
      sqrt(sum(d^2))
    }, numeric(1))

    thresh <- stats::quantile(d_norms, probs = min(0.18, 25 / length(seeds)))
    promising_indices <- unique(c(1, n, length(seeds), which(d_norms <= thresh)))
    promising_seeds <- seeds[promising_indices]

    objective <- function(x) {
      x_s <- project_to_simplex(x)
      d <- replicator_deriv(x_s, game)
      sum(d^2)
    }

    for (s in promising_seeds) {
      res <- stats::optim(s, objective, method = "L-BFGS-B", lower = rep(0, n), upper = rep(1, n))
      candidates[[length(candidates) + 1]] <- project_to_simplex(res$par)
      cont_dims <- c(cont_dims, 0L)
    }
  }

  if (length(continuum_faces) > 0) {
    warning("Continuum of rest points on face(s) ", paste(continuum_faces, collapse = " "),
            "; each is reported by its minimum-norm point (continuum_dim > 0)", call. = FALSE)
  }

  # The linear solves are accurate to rounding error, so distinct rest points stay distinct however
  # close they are; the points optim() returns scatter around a rest point and are merged.
  merge_tol <- if (exact) 1e-7 else 0.03

  found <- list()
  for (ci in seq_along(candidates)) {
    candidate <- candidates[[ci]]
    d_val <- sqrt(sum(replicator_deriv(candidate, game)^2))

    if (d_val < tol) {
      is_duplicate <- FALSE
      for (f in found) {
        if (max(abs(f$state - candidate)) < merge_tol) {
          is_duplicate <- TRUE
          break
        }
      }
      if (!is_duplicate) {
        stab <- analyze_equilibrium_stability(candidate, game)
        found[[length(found) + 1]] <- list(
          state = candidate,
          velocity_norm = d_val,
          stability = stab$stability,
          eigenvalues = stab$eigenvalues,
          continuum_dim = cont_dims[ci]
        )
      }
    }
  }

  return(found)
}
