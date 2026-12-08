// optimize_capi.h — C ABI for the Forged optimization kernels (cgo-ready).
//
// Item 1 of the optimization backbone: equality-constrained optimization by
// Lagrange multipliers, with the multipliers doubling as the SENSITIVITY of the
// optimum to the constraint right-hand side (the shadow prices ∂f*/∂b). The
// numeric core is a NEON-vectorised dense LU solve of the Karush-Kuhn-Tucker
// system.
//
// Conventions: matrices are row-major double; all sizes are int. A negative
// return means the system is singular / no unique solution.

#pragma once

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

// forged_linsolve solves the dense n×n system A x = b (A row-major) by NEON
// LU with partial pivoting. Writes x (length n). Returns 0, or -1 if singular.
int32_t forged_linsolve(int32_t n, const double *A, const double *b, double *x);

// forged_qp_kkt_solve solves the equality-constrained quadratic program
//
//     minimise   1/2 xᵀ Q x + cᵀ x      subject to   A x = b
//
// by the KKT system, using the sign convention that makes the multipliers the
// economic sensitivities:
//
//     [ Q  -Aᵀ ] [ x ]   [ -c ]
//     [ A   0  ] [ λ ] = [  b ]
//
// so that ∇f(x*) = Aᵀλ and, by the envelope theorem, λ_j = ∂f*/∂b_j — the
// shadow price of constraint j. Q is n×n symmetric (row-major), A is m×n
// (row-major), c length n, b length m. Writes x (length n) and lambda (length
// m). Returns 0, or -1 if the KKT matrix is singular.
//
// A single Newton step of a general nonlinear equality-constrained problem is
// exactly this solve with Q = ∇²L (Hessian of the Lagrangian) and A = ∇g
// (constraint Jacobian), so this kernel is also the inner step of nonlinear
// constrained optimisation.
int32_t forged_qp_kkt_solve(int32_t n, int32_t m, const double *Q,
                            const double *A, const double *c, const double *b,
                            double *x, double *lambda);

// ── Item 2: replacement analysis (Terborgh MAPI / dynamic equipment policy) ──
// Scalar recurrences (an asset's EUAC curve is a sequential running sum, so this
// is not SIMD-vectorised); kept in the optimization lib for one cgo surface. See
// the Go reference in internal/engecon/replacement.go.

// forged_economic_life fills euac_out[k] = EUAC for keeping the asset k+1 years
// (k=0..n-1), writes the 1-based economic life to *economic_life_out, and
// returns the adverse minimum (the minimum EUAC). salvage[k] is the market value
// at the end of year k+1; operating[k] is the operating/inferiority cost during
// year k+1.
double forged_economic_life(double i, double first_cost, const double *salvage,
                            const double *operating, int32_t n,
                            double *euac_out, int32_t *economic_life_out);

// forged_marginal_cost_keep returns the cost of keeping a defender one more year:
// (salvage_start − salvage_end) + i·salvage_start + operating.
double forged_marginal_cost_keep(double i, double salvage_start,
                                 double salvage_end, double operating);

// ── Item 3: production allocation by linear programming ──
// forged_lp_max_le solves the product-mix LP  max cᵀx  s.t.  A x ≤ b (b ≥ 0),
// x ≥ 0, by a NEON single-phase tableau simplex. c length n, A is m×n row-major,
// b length m. Writes x (length n) and returns the optimum value; *status is 0 on
// success, -1 if the LP is unbounded.
double forged_lp_max_le(int32_t n, int32_t m, const double *c, const double *A,
                        const double *b, double *x, int32_t *status);

// ── Item 4: dynamic programming (scalar — sequential, argmax-bound) ──
// forged_knapsack01: 0/1 knapsack over n items with integer weights and values,
// capacity W. Writes the chosen item indices (ascending) to take_out (size ≥ n)
// and their count to *take_count; returns the best total value.
double forged_knapsack01(int32_t n, const int32_t *weights, const double *values,
                         int32_t capacity, int32_t *take_out, int32_t *take_count);

// forged_dp_allocate: stagewise allocation of an integer `budget` across `stages`
// stages to maximise total return. returns is stages×rowlen row-major, where
// returns[k*rowlen + x] is the return of allocating x units to stage k. Writes
// the optimal per-stage allocation to alloc_out[stages]; returns the best total.
double forged_dp_allocate(int32_t stages, int32_t budget, const double *returns,
                          int32_t rowlen, int32_t *alloc_out);

// ── Item 5: geometric programming (zero-DoF posynomial, via the GP dual) ──
// forged_geometric_program minimises Σ_i c_i ∏_j t_j^{a_ij} (c length T=n+1, a is
// T×n row-major). Writes the dual weights delta_out (length T) and optimiser
// t_out (length n); returns the optimal value. *status is 0 on success, -1 if
// the dual is infeasible/singular. Composes forged_linsolve.
double forged_geometric_program(int32_t n, const double *c, const double *a,
                                double *delta_out, double *t_out,
                                int32_t *status);

// ── Item 6: probabilistic modelling (decision under uncertainty) ──
// forged_evpi: expected value of perfect information for a payoff table
// payoffs[n_alt × n_state] row-major under state probabilities probs[n_state].
// Writes the best expected value to *best_ev_out and its alternative index to
// *best_alt_out; returns the EVPI (≥ 0).
double forged_evpi(int32_t n_alt, int32_t n_state, const double *probs,
                   const double *payoffs, double *best_ev_out,
                   int32_t *best_alt_out);

// forged_mc_npv: Monte-Carlo NPV with period-t cash flow uniform on [lo[t],
// hi[t]] (t = 0..T−1, discounted at `rate` from time t), over `trials` draws of a
// splitmix64 stream seeded by `seed`. Writes the sample std-dev and P(NPV>0) to
// *std_out / *ppos_out; returns the sample mean. Reproducible (bit-exact) given
// the same seed.
double forged_mc_npv(double rate, const double *lo, const double *hi, int32_t T,
                     int32_t trials, uint64_t seed, double *std_out,
                     double *ppos_out);

// ── Item 7: cyclic / variocyclic process optimization ──
// forged_optimal_cycle_linear minimises the average cost per unit time
// avg(τ) = setup_cost/τ + op_a + op_b·τ/2 over [tau_min, tau_max] by
// golden-section search. Writes the optimal cycle length to *tau_star and the
// minimum average cost to *avg_cost_out; returns the optimal cycle length.
double forged_optimal_cycle_linear(double setup_cost, double op_a, double op_b,
                                   double tau_min, double tau_max,
                                   double *tau_star, double *avg_cost_out);

// ── Item 8: constructability scoring (AHP priority weights) ──
// forged_ahp_weights derives priority weights from an n×n reciprocal
// pairwise-comparison matrix A (row-major) by power iteration on the principal
// eigenvector (NEON matrix-vector), writing the weights to w_out (length n) and
// the Saaty consistency ratio to *cr_out. Returns 0, or -1 on a degenerate
// matrix.
int32_t forged_ahp_weights(int32_t n, const double *A, double *w_out,
                           double *cr_out);

// ── Variational step 1: discrete-action extremizer (Euler–Lagrange) ──
// forged_action_extremal_quadratic returns the stationary-action path
// q_out[0..N] for L = ½m q̇² − ½k q² with fixed endpoints q0, qN on N intervals
// of width dt, by solving the discrete Euler–Lagrange tridiagonal system via
// forged_linsolve. Returns 0, or -1 on a singular system. The path satisfies the
// discrete m q̈ = −k q (Yourgrau & Mandelstam §4 eq. 20).
int32_t forged_action_extremal_quadratic(double m, double k, double q0,
                                         double qN, int32_t N, double dt,
                                         double *q_out);

// ── Variational step 2: the Legendre transform L↔H (§5 eq. 46–47) ──
// forged_legendre_quadratic: forward transform for L = ½q̇ᵀMq̇ − V — writes the
// conjugate momentum p = M q̇ (NEON matvec) to p_out and returns the Hamiltonian
// H = T + V. M is n×n row-major.
double forged_legendre_quadratic(int32_t n, const double *M, const double *qdot,
                                 double V, double *p_out);

// forged_legendre_inverse: inverse transform — writes q̇ = M⁻¹ p (via
// forged_linsolve) to qdot_out and returns the Lagrangian L = T − V. *status is
// 0 on success, -1 if M is singular.
double forged_legendre_inverse(int32_t n, const double *M, const double *p,
                               double V, double *qdot_out, int32_t *status);

// ── Variational step 3: Hamilton's principal function / Hamilton–Jacobi (§6) ──
// forged_hamilton_principal_function returns W = ∫L dt along the stationary path
// for L = ½m q̇² − ½k q² between (q0,0) and (qN, N·dt) — Hamilton's principal
// function, which solves the Hamilton–Jacobi equation and is Bellman's value
// function. Composes forged_action_extremal_quadratic. *status: 0 ok, -1 fail.
double forged_hamilton_principal_function(double m, double k, double q0,
                                          double qN, int32_t N, double dt,
                                          int32_t *status);

// ── Variational step 4: Noether conserved quantities (§5 eq. 37) ──
// forged_noether_conservation evaluates, along the stationary path, the energy
// E = ½m q̇² + ½k q² and momentum p = m q̇ on each of the N intervals
// (energy_out, momentum_out, length N) and writes their conservation defects
// (max − min) to *energy_defect / *momentum_defect. Returns 0, or -1 on failure.
int32_t forged_noether_conservation(double m, double k, double q0, double qN,
                                    int32_t N, double dt, double *energy_out,
                                    double *momentum_out, double *energy_defect,
                                    double *momentum_defect);

// ── Variational step 5: brachistochrone (Fermat least time, §2 eq. 6) ──
// forged_cycloid_brachistochrone writes the curve of fastest descent — the
// cycloid through (0,0) and (x1,y1) — sampled on the uniform grid x_j=j·x1/N to
// y_out[0..N]. forged_brachistochrone_time returns the discrete descent time
// ∫√((1+y'²)/(2gy))dx of a path y[0..N].
void forged_cycloid_brachistochrone(double x1, double y1, int32_t N,
                                    double *y_out);
double forged_brachistochrone_time(const double *y, int32_t N, double x1,
                                   double g);

// ── Field theory: the Klein-Gordon operator (Paugam Def 15.1.1 / Prop 14.3.1) ──
// The field-theory generalization of the variational action core (step 1) from a
// trajectory q(t) to a scalar field φ(t,x). forged_klein_gordon_operator
// assembles the dense (T·X)×(T·X) row-major operator K = □ − m² on a regular
// (T time)×(X space) Lorentzian lattice. The d'Alembertian □ = ∂₁ diag(w) ∂₁ᵀ is
// the Hodge-Laplacian assembly with a LORENTZIAN Hodge star: timelike weight
// +1/(c²Δt²), spacelike weight −1/Δx² (so □ = −(1/c²)∂_t² + ∂_x²). Its Euclidean
// sibling is geom.ChainComplex's ∂₁∂₁ᵀ. Writes K (length (T·X)²). Returns 0, or
// -1 on a degenerate grid.
int32_t forged_klein_gordon_operator(int32_t T, int32_t X, double dt, double dx,
                                     double c, double mass, double *K_out);

// forged_klein_gordon_discrete_omega solves the discrete dispersion relation for
// the temporal frequency ω given a spatial wavenumber k:
//   (4/(c²Δt²)) sin²(ωΔt/2) = (4/Δx²) sin²(kΔx/2) + m²,
// whose continuum limit is the Klein-Gordon relation ω² = c²(k² + m²). Returns
// ω, or NaN if the mode is above the temporal Nyquist limit of the grid.
double forged_klein_gordon_discrete_omega(double dt, double dx, double c,
                                          double mass, double k);

// ── Field theory: the Dirac operator = √(Klein-Gordon) (Paugam §15.2) ──
// The Dirac Lagrangian step. With the Clifford relation {γ^μ,γ^ν}=2η^{μν}, the
// principal symbol ̸D̂(ω,k)=γ⁰ω−γ¹k squares to the massless Klein-Gordon symbol:
// ̸D̂²=(ω²−k²)I, and −det(̸D̂−mI)=(ω²−k²)−m² (so KG=−det(Dirac); the Dirac operator
// factors the second-order d'Alembertian). Cl(1,1) 2×2 real gammas; matrices are
// row-major {a,b,c,d}. The 1+3 case uses the 4×4 Dirac gammas in geom's ga_engine.

// forged_dirac_gammas1p1 writes γ⁰ (=σ_x) and γ¹ (=iσ_y), each 2×2 row-major.
void forged_dirac_gammas1p1(double *g0_out, double *g1_out);

// forged_dirac_symbol writes the 2×2 principal symbol ̸D̂(ω,k) = γ⁰ω − γ¹k.
void forged_dirac_symbol(double omega, double k, double *out);

// forged_dirac_symbol_square_scalar returns the scalar s with ̸D̂(ω,k)²=s·I,
// s = ω²−k² (the massless Klein-Gordon symbol) — THE SQUARE.
double forged_dirac_symbol_square_scalar(double omega, double k);

// forged_kg_as_neg_det_dirac returns −det(̸D̂(ω,k)−m·I) = (ω²−k²)−m², the full
// Klein-Gordon operator symbol (KG = −det of the Dirac operator).
double forged_kg_as_neg_det_dirac(double omega, double k, double mass);

// forged_dirac_dispersion returns ω = √(k²+m²) from det(̸D̂−mI)=0 — the
// Klein-Gordon dispersion shared with forged_klein_gordon_*.
double forged_dirac_dispersion(double k, double mass);



// ── Discrete Exterior Calculus (DEC) Formulations ──
// These functions implement the purely geometric representation of variational mechanics.

// 1D Mechanics (Hamilton-Jacobi / Noether)
// Evaluates the exterior derivative 'd' on a 0-form 'q' to yield a 1-form 'dq'
void exterior_derivative_1d(const double* q, int n_nodes, double* dq_out);

// Geometric interpolation from 0-forms (nodes) to 1-forms (edges)
void form_interpolate_0_to_1(const double* q, int n_edges, double* q_mid_out);

// Computes the total action W using Discrete Exterior Calculus
double forged_exterior_action_W(double m, double k, const double* q_0form, 
                                           int32_t N_edges, double dt);

// 2D Lattice Gauge Theory (Electrodynamics / Yang-Mills)
// Evaluates the 2D exterior derivative 'd_1' on 1-forms A_x, A_y to yield the 2-form F
void exterior_derivative_2d(int32_t Nx, int32_t Ny, 
                                       const double* Ax, const double* Ay, 
                                       double* F_out);

// Computes the Maxwell Action W = ½ ∫ F ∧ ⋆ F natively on the lattice
double forged_gauge_action_maxwell_2d(int32_t Nx, int32_t Ny, 
                                                 const double* Ax, const double* Ay);

// Computes the Wilson Loop Lattice Gauge Action W = Σ (1 - cos(F))
double forged_gauge_action_wilson_2d(int32_t Nx, int32_t Ny, 
                                                const double* Ax, const double* Ay);

// 3D/4D Spacetime Algebra (STA) Dirac Physics using GA Engine
// Evaluates the square of the 1+3D Dirac symbol natively via the geometric product
double forged_dirac_symbol_square_ga_3p1(double omega, double kx, double ky, double kz);

// Applies the 1+3D Dirac operator to a 16D Cl(3,1) Spinor wavefunction
void forged_dirac_apply_spinor_3p1(double omega, double kx, double ky, double kz,
                                              const double* psi_16, double* d_psi_out_16);

// Evaluates the exact Lorentzian Klein-Gordon Feynman Propagator between two spacetime points
void forged_klein_gordon_propagator_3p1(const double* x_4, const double* y_4, 
                                                   double mass, double epsilon,
                                                   double* out_real, double* out_imag);

// Performs a smooth Geometric Ricci Flow step on a 3D moving frame using Cl(3,0) Pauli algebra
void forged_ricci_flow_frame_step_3p0(const double* frame_in_24,
                                                 const double* curvature_in_24,
                                                 double dt,
                                                 double* frame_out_24);

// Kitaev D(Q8) Lattice Gauge Theory: compute plaquette holonomies on a 2D square lattice
void forged_kitaev_q8_holonomy_2d(int32_t Nx, int32_t Ny,
                                             const int8_t* h_sign, const uint8_t* h_basis,
                                             const int8_t* v_sign, const uint8_t* v_basis,
                                             int8_t* out_sign, uint8_t* out_basis);

// Kitaev D(Q8): non-abelian Wilson action S = Σ (1 - Re[χ_2(U_p)] / 2)
double forged_kitaev_q8_wilson_action_2d(int32_t Nx, int32_t Ny,
                                                    const int8_t* h_sign, const uint8_t* h_basis,
                                                    const int8_t* v_sign, const uint8_t* v_basis);

// Kitaev D(Q8): count flat plaquettes (U_p = identity)
int32_t forged_kitaev_q8_flatness_2d(int32_t Nx, int32_t Ny,
                                                const int8_t* h_sign, const uint8_t* h_basis,
                                                const int8_t* v_sign, const uint8_t* v_basis);

// --- Anderson 1967 Principles of Relativity Physics ---

// Bargmann-Michel-Telegdi (BMT) Equation for Spin Precession (Anderson Sec 7-20)
// Computes the rate of change of the spin vector ds/dtau for a particle with
// charge e, mass m, anomalous magnetic moment g, moving with velocity u in EM field E, B.
void forged_bmt_spin_precession(
    double e, double m, double g,
    const double* u_3vec, const double* s_3vec,
    const double* E_3vec, const double* B_3vec,
    double* ds_dtau_out);

// Lorentz-Dirac Radiation Reaction Force (Anderson Sec 7-18)
// Computes the self-force on an accelerating charge e, with velocity u and acceleration a.
void forged_lorentz_dirac_force(
    double e, double m,
    const double* u_4vec, const double* a_4vec, const double* a_dot_4vec,
    double* force_4vec_out);

// Schwarzschild Geodesic Orbit and Perihelion Advance (Anderson Sec 12-1)
// Calculates the exact general relativistic perihelion advance per revolution.
double forged_schwarzschild_perihelion_advance(
    double G, double M_source, double semimajor_axis, double eccentricity);

// Friedmann-Robertson-Walker Cosmological Expansion (Anderson Sec 14-1)
// Computes the square of the expansion rate (R_dot^2) given the scale factor R,
// mass parameter M, cosmological constant Lambda, and curvature parameter epsilon (-1, 0, +1).
double forged_friedmann_expansion_rate(
    double R, double M_mass, double Lambda, double epsilon);

// ── Compendium Duality: Shapley Value and Ky Fan Minimax ──
int32_t forged_shapley_value(int32_t n, const double *v, double *phi);
int32_t forged_ky_fan_minimax(int32_t n, int32_t m, const double *A,
                              const double *c, const double *b,
                              double *x_out, double *y_out,
                              int32_t max_iter, double tol);

// ── Evolutionary Games (Aubin Ch 12.8) ──
int32_t forged_replicator_dynamics_rk4(int32_t n, const double* A, double* x_inout, double dt, int32_t steps);

// ── Networked Walrasian Tatonnement (Aubin Ch 10.3 + Jost Ch 4-5) ──
int32_t forged_network_tatonnement_rk4(int32_t n, double* p_inout, double* v_inout, const double* Z, const double* L, double alpha, double beta, double gamma, double dt, int32_t steps);

// ── Spatial Von Neumann Expanding Economy (Geometric Lagrangian) ──
int32_t forged_von_neumann_dirac_growth(int32_t n, const double* D, const double* M, double* psi_inout, double* alpha_out, double lr, int32_t steps);

#ifdef __cplusplus
}
#endif

