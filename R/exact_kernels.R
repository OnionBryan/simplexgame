# Whole numbers as integers; anything else is an error, not a silent truncation or NA.
.as_whole <- function(x, name) {
  ok <- (is.numeric(x) || is.logical(x)) && !anyNA(x) && all(x == round(x)) && all(abs(x) <= .Machine$integer.max)
  if (!ok) stop(name, " must be whole numbers of absolute value below 2^31", call. = FALSE)
  storage.mode(x) <- "integer"
  x
}

# A two-column integer matrix of edge endpoints.
.edge_pairs <- function(edges) {
  if (is.data.frame(edges)) edges <- as.matrix(edges)
  if (is.null(dim(edges)) && length(edges) %in% c(0, 2)) edges <- matrix(edges, ncol = 2)
  if (!is.matrix(edges) || ncol(edges) != 2) stop("edges must be a two-column matrix of endpoints", call. = FALSE)
  .as_whole(edges, "edges")
}

# A list of simplices, each an integer vector of vertex labels.
.simplex_list <- function(simplices, name) {
  if (!is.list(simplices)) stop(name, " must be a list of vertex vectors", call. = FALSE)
  lapply(simplices, .as_whole, name = name)
}

#' Frobenius trace a_p of y^2 = x^3 + a x + b over F_p
#'
#' The trace is p + 1 minus the number of projective points, found by direct counting in time
#' proportional to p. When the curve is singular modulo p (p divides 4 a^3 + 27 b^2) it is not an
#' elliptic curve, and the value is the trace of its bad reduction, -1, 0 or 1.
#'
#' @param a,b Weierstrass coefficients, whole numbers.
#' @param p An odd prime.
#' @return A list with `ap` (the integer Frobenius trace) and `point_count`
#'   (the number of projective points, `p + 1 - ap`).
#' @examples
#' ec_frobenius_trace(-1, 0, 5)
#' @export
ec_frobenius_trace <- function(a, b, p) {
  c_sg_ec_frobenius_trace(.as_whole(a, "a"), .as_whole(b, "b"), .as_whole(p, "p"))
}

#' Bruhat-Tits tree of PGL_2(Q_p): valence, sphere, ball, translation length
#' @param p Prime.
#' @param r Radius.
#' @param q_num Numerator of eigenvalue ratio.
#' @param q_den Denominator of eigenvalue ratio.
#' @param g Schottky rank.
#' @return A list containing `valence`, `sphere` and `ball` (the number of vertices
#'   at distance exactly `r` and at most `r` from a base vertex, exact up to 2^53 and rounded to
#'   double precision beyond), `translation_length`, `genus` and `prime`.
#' @examples
#' bruhat_tits_tree(3, 2, 9, 1, g = 1L)
#' @export
bruhat_tits_tree <- function(p, r, q_num, q_den, g = 1L) {
  c_sg_bruhat_tits_tree(.as_whole(p, "p"), .as_whole(r, "r"), .as_whole(q_num, "q_num"),
                        .as_whole(q_den, "q_den"), .as_whole(g, "g"))
}

#' Reciprocal Ihara zeta of a graph (Bass determinant)
#'
#' Bass's formula \eqn{Z(u)^{-1} = (1 - u^2)^{m - n} \det(I - A u + (D - I) u^2)} for a graph with n
#' vertices, m edges, adjacency matrix A and degree matrix D, by fraction-free elimination in exact
#' integer arithmetic.
#'
#' @param nv Number of vertices.
#' @param edges Two-column integer matrix of endpoints (0- or 1-based).
#' @return A list with the integer coefficients of \eqn{Z(u)^{-1}}, low degree first: `coefficients`
#'   (double precision, so exact up to 2^53) and `coefficients_str` (exact decimal strings).
#' @examples
#' # Triangle K_3
#' edges <- matrix(c(1, 2, 2, 3, 3, 1), ncol = 2, byrow = TRUE)
#' ihara_zeta(3, edges)
#' @export
ihara_zeta <- function(nv, edges) {
  c_sg_ihara_zeta(.as_whole(nv, "nv"), .edge_pairs(edges))
}

#' Exact flow exp(tN)(x1, x2) of the nilpotent Jordan block
#' @param x1 First component of integer state.
#' @param x2 Second component of integer state.
#' @param t_num Numerator of rational time.
#' @param t_den Denominator of rational time.
#' @return A list with the exact rational state (`y1_num`, `y1_den`, `y2_num`,
#'   `y2_den`) and its floating-point values `y1` and `y2`.
#' @examples
#' nilpotent_flow(1, 2, 3, 2)
#' @export
nilpotent_flow <- function(x1, x2, t_num, t_den = 1L) {
  c_sg_nilpotent_flow(.as_whole(x1, "x1"), .as_whole(x2, "x2"), .as_whole(t_num, "t_num"), .as_whole(t_den, "t_den"))
}

#' Critical (sandpile) group Jac(G) and its order, the spanning-tree count
#' @param n Number of vertices.
#' @param edges Two-column integer matrix of endpoints.
#' @return A list with `invariant_factors` (32-bit integer vector, `NA_integer_` if a factor exceeds `2^31 - 1`),
#'   `invariant_factors_str` (exact arbitrary-precision decimal strings of all invariant factors `d_i > 1`),
#'   `jacobian_order` (double) and `jacobian_order_str` (exact decimal string of `|Jac(G)|`),
#'   `torsion_bits` (`sum(log2(d_i))`), `two_torsion_rank` and `torsion_rank`.
#' @examples
#' edges <- matrix(c(1, 2, 2, 3, 3, 1), ncol = 2, byrow = TRUE)
#' critical_group(3, edges)
#' @export
critical_group <- function(n, edges) {
  c_sg_critical_group(.as_whole(n, "n"), .edge_pairs(edges))
}

#' Smith normal form invariant factors of an integer matrix
#' @param mat Integer matrix.
#' @return A list with `invariant_factors` (the positive diagonal entries of the
#'   Smith normal form, `NA_integer_` where an entry exceeds `2^31 - 1`),
#'   `invariant_factors_str` (the same entries as exact decimal strings) and `rank`.
#' @examples
#' smith_normal_form(matrix(c(2L, 4L, 4L, -6L, 6L, 12L), nrow = 2, byrow = TRUE))
#' @export
smith_normal_form <- function(mat) {
  c_sg_smith_normal_form(.as_whole(as.matrix(mat), "the entries of mat"))
}

#' Integral homology H_k of the complex generated by the given faces
#' @param faces List of integer vertex vectors (maximal faces).
#' @param k Degree.
#' @return A list with `chain_dim`, `boundary_rank`, `cycle_dim`, `betti` (the Betti
#'   number) and `torsion` (the torsion invariant factors).
#' @examples
#' # Hollow triangle (circle S^1): b_1 = 1
#' homology_profile(list(c(1L, 2L), c(2L, 3L), c(3L, 1L)), 1L)
#' @export
homology_profile <- function(faces, k) {
  c_sg_homology_profile(.simplex_list(faces, "faces"), .as_whole(k, "k"))
}

#' Discrete exterior calculus on an explicit simplicial complex
#' @param simplices List of integer vertex vectors; faces are closed downward.
#' @param k Degree of the Hodge Laplacian returned.
#' @return A list with `dimension`, `counts` (simplices per degree), `betti` (real
#'   Betti numbers, the Laplacian nullities), `dd_max` (the \eqn{d \circ d = 0}
#'   residual per degree) and `hodge_laplacian` (the dense Hodge Laplacian of degree `k`).
#' @examples
#' dec_complex(list(c(1L, 2L, 3L)), k = 0L)
#' @export
dec_complex <- function(simplices, k = 0L) {
  c_sg_dec_complex_summary(.simplex_list(simplices, "simplices"), .as_whole(k, "k"))
}

#' Persistent Betti number \eqn{\beta_q^{K,L}} (Memoli-Wan-Wang persistent Laplacian)
#' @param K Simplex list for subcomplex.
#' @param L Simplex list for larger complex.
#' @param q Degree.
#' @return The persistent Betti number, an integer.
#' @examples
#' K <- list(c(1L, 2L), c(2L, 3L), c(3L, 1L))
#' L <- list(c(1L, 2L, 3L))
#' dec_persistent_betti(K, L, 1L)
#' @export
dec_persistent_betti <- function(K, L, q) {
  c_sg_dec_persistent_betti(.simplex_list(K, "K"), .simplex_list(L, "L"), .as_whole(q, "q"))
}

#' Stokes pairing <omega, boundary c> = <d omega, c> on a labelled complex
#' @param simplices Simplex list.
#' @param k Degree of the cochain.
#' @param cochain Values on k-simplices.
#' @param chain Values on (k+1)-simplices.
#' @return A list with `exterior_cochain` (\eqn{d \omega}), `boundary_chain`
#'   (\eqn{\partial c}), `lhs_boundary_integral`
#'   (\eqn{\langle \omega, \partial c \rangle}), `rhs_interior_integral`
#'   (\eqn{\langle d \omega, c \rangle}) and `stokes_residual` (their difference).
#' @examples
#' dec_stokes(list(c(1L, 2L, 3L)), 0L, c(1, 2, 4), c(1, -1, 1))
#' @export
dec_stokes <- function(simplices, k, cochain, chain) {
  c_sg_dec_stokes(.simplex_list(simplices, "simplices"), .as_whole(k, "k"),
                  as.numeric(cochain), as.numeric(chain))
}

#' Exterior derivative on the complete colex basis (single precision)
#'
#' Applies the coboundary of the full simplex on `n_vertices` vertices to values
#' on its k-simplices, listed in colexicographic order. The arithmetic is single
#' precision.
#'
#' @param x Values on the k-simplices of the full simplex on `n_vertices`.
#' @param k Degree, 0 to 3.
#' @param n_vertices Number of vertices.
#' @return Numeric vector of values on the `(k + 1)`-simplices, in colexicographic order.
#' @examples
#' d0 <- dec_exterior(c(1, 2, 4), 0L, 3L)
#' d0
#' dec_exterior(d0, 1L, 3L)    # d o d = 0
#' @export
dec_exterior <- function(x, k, n_vertices) {
  c_sg_dec_complete_exterior(as.numeric(x), .as_whole(k, "k"), .as_whole(n_vertices, "n_vertices"))
}
