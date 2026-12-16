#' Combinatorial Laplacian of the simplex 1-skeleton
#'
#' The 1-skeleton of the (n-1)-simplex is the complete graph K_n. Its
#' combinatorial Laplacian is L = n I - J. The kernel is the constants.
#' The eigenvalue n has multiplicity n-1, and its eigenspace is the tangent
#' space of the simplex, the image of the Helmert frame. Replicator motion
#' and fibrewise velocities live in that eigenspace.
#'
#' The Langlands dual of GL_2 has compact form SU(2). Sato-Tate measure is
#' the pushforward of Haar measure under the trace, a probability measure on
#' \eqn{[-2, 2]} whose even moments are Catalan numbers. An elliptic curve supplies
#' a Hecke eigenvalue a_p, and the Newton slopes of its Dieudonne isocrystal
#' are a point of \eqn{\mathrm{Bun}_{\mathrm{GL}_2}}: (0, 1) when ordinary and
#' (1/2, 1/2) when supersingular. The Bruhat-Tits tree is the building those
#' local parameters act on.
#'
#' @param n Number of vertices, at least 2.
#' @return The n by n integer matrix L = n I - J.
#' @examples
#' simplex_laplacian(4)
#' @export
simplex_laplacian <- function(n) {
  c_sg_simplex_laplacian(.as_whole(n, "n"))
}

#' Spectral decomposition of the simplex Laplacian
#'
#' @param n Number of vertices.
#' @return A list with the Laplacian, the zero eigenvalue on the constants,
#'   and the eigenvalue n on each Helmert column.
#' @examples
#' str(simplex_spectrum(3))
#' @export
simplex_spectrum <- function(n) {
  c_sg_simplex_spectrum(.as_whole(n, "n"))
}

#' Moments of the Sato-Tate measure on \[-2, 2\]
#'
#' The k-th moment is 0 when k is odd, and the Catalan number \eqn{C_{k/2}} when
#' k is even. C_0 = 1 is the total mass.
#'
#' @param k Moment order, a nonnegative integer.
#' @return The moment, a whole number in double precision: exact up to 2^53 (k <= 60), rounded beyond,
#'   and Inf when it exceeds the largest double.
#' @examples
#' sapply(0:8, sato_tate_moment)    # Catalan numbers at even orders
#' @export
sato_tate_moment <- function(k) {
  c_sg_sato_tate_moment(.as_whole(k, "k"))
}

#' Newton slopes of an elliptic curve over a prime field
#'
#' Ordinary curves give slopes (0, 1). Supersingular curves, those with
#' p dividing a_p, give the basic isocrystal of slope 1/2.
#'
#' @param ap Frobenius trace.
#' @param p The prime.
#' @return A length-2 numeric vector of slopes.
#' @examples
#' newton_slopes(ap = -3, p = 5)    # ordinary
#' newton_slopes(ap = 0, p = 5)     # supersingular
#' @export
newton_slopes <- function(ap, p) {
  c_sg_newton_slopes(.as_whole(ap, "ap"), .as_whole(p, "p"))
}

#' Hodge split of a function on the vertices
#'
#' The Laplacian is self-adjoint, so vertex functions split orthogonally as
#' the kernel plus the image. The kernel is the harmonic functions, which
#' are the cohomology H^0. The image is the sum-zero complement, the tangent
#' space, which is the image of the coboundary adjoint.
#'
#' @param x A numeric vector, one value per vertex.
#' @return A list with `harmonic`, `coexact`, and the original `value`.
#' @examples
#' hodge_split(c(1, 2, 6))
#' @export
hodge_split <- function(x) {
  c_sg_hodge_split(as.numeric(x))
}

#' Betti numbers of the simplex 1-skeleton
#'
#' K_n is connected, so b_0 = 1. The cycle space is the dual of the cut
#' space: b_1 = |E| - |V| + 1 = (n-1)(n-2)/2, and the cut space has
#' dimension n-1. These two subspaces split the edge space.
#'
#' @param n Number of vertices.
#' @return A list of Betti numbers and the dimensions of the split.
#' @examples
#' simplex_betti(4)
#' @export
simplex_betti <- function(n) {
  c_sg_simplex_betti(.as_whole(n, "n"))
}

#' Poles of the Laplacian resolvent
#'
#' \eqn{(L - z I)^{-1}} has a simple pole at each eigenvalue. The residue at 0 is
#' minus the projection onto the cohomology. The residue at n is minus the
#' projection onto the tangent space.
#'
#' @param n Number of vertices.
#' @return The two poles and the ranks of their residues.
#' @examples
#' laplacian_poles(4)
#' @export
laplacian_poles <- function(n) {
  c_sg_laplacian_poles(.as_whole(n, "n"))
}

#' Reciprocal Ihara zeta of the complete graph, from the Laplacian spectrum
#'
#' Bass's formula writes \eqn{Z(u)^{-1}} from the adjacency eigenvalues. Those are
#' \eqn{d - \mu} where \eqn{\mu} runs over the Laplacian spectrum and \eqn{d = n - 1} is the degree.
#' The factor (1 - u)^2 coming from the kernel is the pole of Z at u = 1,
#' the cohomology pole. Marcolli identifies this determinant with an L-factor
#' of the dual graph.
#'
#' @param n Number of vertices, at least 3 so the graph has a cycle and at most 41.
#' @return The integer coefficients of \eqn{Z(u)^{-1}}, low degree first, in double precision: exact up
#'   to 2^53 and rounded beyond. Some exceed the largest double when n > 41, which is an error;
#'   [ihara_zeta()] gives exact decimal strings for any graph.
#' @examples
#' ihara_from_spectrum(4)
#' @export
ihara_from_spectrum <- function(n) {
  c_sg_ihara_from_spectrum(.as_whole(n, "n"))
}

#' Whether the Newton polygon of an elliptic curve splits into two slopes
#'
#' An ordinary curve splits as the sum of isocrystals of slopes 0 and 1.
#' A supersingular curve is basic, one slope, and does not split.
#'
#' @param ap,p Frobenius trace and the prime.
#' @return TRUE when the isocrystal splits.
#' @examples
#' isocrystal_splits(ap = -3, p = 5)
#' isocrystal_splits(ap = 0, p = 5)
#' @export
isocrystal_splits <- function(ap, p) {
  c_sg_isocrystal_splits(.as_whole(ap, "ap"), .as_whole(p, "p"))
}

#' Point count of y^2 = x^3 + a x + b over F_p
#'
#' Includes the point at infinity. This is the independent count the Hecke
#' trace a_p = p + 1 - #E(F_p) is checked against. The time is proportional to p.
#'
#' @param a,b Weierstrass coefficients, whole numbers.
#' @param p An odd prime.
#' @return The number of projective points.
#' @examples
#' # y^2 = x^3 + x + 1 over F_5 has 9 points, so a_5 = 5 + 1 - 9 = -3
#' ec_point_count(1, 1, 5)
#' @export
ec_point_count <- function(a, b, p) {
  c_sg_ec_point_count(.as_whole(a, "a"), .as_whole(b, "b"), .as_whole(p, "p"))
}
