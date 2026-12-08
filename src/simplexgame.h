#ifndef SIMPLEXGAME_H
#define SIMPLEXGAME_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * 1. Simplex 1-Skeleton Spectrum, Cohomology & Langlands Shadow (C ABI)
 * ========================================================================== */

/* Combinatorial Laplacian L = n I - J of the complete graph K_n (n x n row/col-major).
 * Returns 0 on success, -1 if n < 2. */
int32_t sg_simplex_laplacian(int32_t n, int32_t *out);

/* Orthonormal Helmert frame V (n x (n-1) column-major) spanning T Delta^{n-1}.
 * Returns 0 on success, -1 if n < 2. */
int32_t sg_helmert_basis(int32_t n, double *out);

/* Full spectral check on K_n: L (n x n), kernel_residual = L * 1_n (length n),
 * helmert_residual = L * V - n * V (n x (n-1) column-major), eigenvalue = n,
 * multiplicity = n - 1. Returns 0 on success, -1 if n < 2. */
int32_t sg_simplex_spectrum(int32_t n, int32_t *L_out, double *kernel_res,
                            double *helmert_res, int32_t *eigenvalue,
                            int32_t *multiplicity);

/* Orthogonal Hodge decomposition x = harmonic + coexact on K_n vertices.
 * Returns 0 on success, -1 if n < 2. */
int32_t sg_hodge_split(int32_t n, const double *x, double *harmonic,
                       double *coexact);

/* Betti numbers of the 1-skeleton K_n and edge cycle/cut split dimensions.
 * Returns 0 on success, -1 if n < 2. */
int32_t sg_simplex_betti(int32_t n, int32_t *b0, int32_t *b1, int32_t *edges,
                         int32_t *cut_dim, int32_t *splits_edges);

/* Poles {0, n} and residue ranks {1, n-1} of the resolvent (L - z I)^{-1}.
 * Returns 0 on success, -1 if n < 2. */
int32_t sg_laplacian_poles(int32_t n, double *poles, int32_t *residue_rank);

/* Bass reciprocal Ihara zeta Z_{K_n}(u)^{-1} from the Laplacian spectrum.
 * Writes degree + 1 integer coefficients (low degree first) to out_coeffs
 * (capacity >= n*(n-1) + 1) and sets *out_len. Returns 0 on success, -1 if n < 3. */
int32_t sg_ihara_from_spectrum(int32_t n, int32_t *out_len, int64_t *out_coeffs);

/* Sato-Tate k-th moment on [-2, 2]: 0 for odd k, Catalan number C_{k/2} for even k.
 * Returns 0 on success, -1 if k < 0. */
int32_t sg_sato_tate_moment(int32_t k, int64_t *out);

/* Newton slopes of a Dieudonne isocrystal on Bun_{GL_2} from Frobenius trace ap mod p:
 * (0, 1) when ordinary (splits = 1), (1/2, 1/2) when supersingular (splits = 0).
 * Returns 0 on success, -1 if p < 2. */
int32_t sg_newton_slopes(int64_t ap, int64_t p, double *slopes_out,
                         int32_t *splits_out);

/* Projective point count #E(F_p) of y^2 = x^3 + a x + b over F_p (including infinity).
 * Returns 0 on success, -1 if p < 3. */
int32_t sg_ec_point_count(int64_t a, int64_t b, int64_t p, int64_t *out);

/* Cotangent-velocity pairing H_{ij} = <cotangent, velocity[, i, j]> on a control fibre.
 * velocity is d x n x m in R column-major layout; H_out is n x m column-major.
 * Returns 0 on success, -1 on invalid dimensions. */
int32_t sg_fiber_hamiltonian(int32_t d, int32_t n, int32_t m,
                             const double *cotangent, const double *velocity,
                             double *H_out);

/* ==========================================================================
 * 2. In-Process paper5cat Bridge (Runtime dlopen + Portable Exact Fallback)
 * ========================================================================== */

/* Returns 1 if libpaper5cat.dylib is loaded in-process (GHC RTS initialized with
 * --install-signal-handlers=no -xb0x20000000000), 0 if using portable C++ fallback. */
int32_t sg_paper5_is_loaded(void);

int64_t sg_paper5_ec_ap(int64_t a, int64_t b, int64_t p, int32_t *used_dylib);
int32_t sg_paper5_bruhat_tits(int64_t p, int64_t r, int64_t q_num, int64_t q_den,
                              int64_t g, int64_t *out6, int32_t *used_dylib);
int32_t sg_paper5_ihara_zeta(int32_t nv, int32_t ne, const int64_t *edges,
                             int64_t *out_coeffs, int32_t *used_dylib);
int32_t sg_paper5_nilpotent_flow(int64_t x1, int64_t x2, int64_t t_num,
                                 int64_t t_den, int64_t *out4, int32_t *used_dylib);
int32_t sg_paper5_critical_group(int32_t n, int32_t ne, const int64_t *edges,
                                 int64_t *invariant_factors, int64_t *tree_count,
                                 int32_t *used_dylib);
int32_t sg_paper5_snf(int32_t rows, int32_t cols, const int64_t *mat,
                      int64_t *factors_out, int32_t *rank_out, int32_t *used_dylib);

#ifdef __cplusplus
}
#endif

#endif /* SIMPLEXGAME_H */
