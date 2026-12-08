#ifndef LINARM_GAMETHEORY_H
#define LINARM_GAMETHEORY_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

// Computes the Shapley Value for an n-player cooperative game.
// v is an array of size 2^n representing the characteristic function.
// phi is the output array of size n.
// Returns 0 on success, non-zero on failure.
int linarm_shapley_value_f64(int n, const double* v, double* phi);

// Computes the Aubin Core (Fuzzy Core) / Least Core minimum surplus.
// Returns the epsilon value.
double linarm_least_core_f64(int n, const double* v, double* alloc_out);

// Solves a continuous zero-sum game (Ky Fan minimax inequality)
// using the Extragradient Method for a bilinear saddle point problem:
// min_x max_y (x^T A y + c^T x - b^T y)
// over the standard simplices Delta_n and Delta_m (the same convention as the
// pure-Go reference gametheory.AubinKyFanMinimax).
// A is a flattened n x m matrix in row-major order.
int linarm_ky_fan_minimax_f64(int n, int m, const double* A, const double* c, const double* b, double* x_out, double* y_out, int max_iter, double tol);

// Simulates the Replicator Dynamics ODE using explicit Runge-Kutta 4 (RK4).
// dx_i/dt = x_i * ((Ax)_i - x^T A x)
// x_inout is the initial population state (in the standard simplex Delta_n) and will be updated.
// n is the number of strategies (size of x). A is the n x n payoff matrix.
// dt is the time step, and steps is the number of RK4 integration steps to perform.
int linarm_replicator_dynamics_rk4_f64(int n, const double* A, double* x_inout, double dt, int steps);

// Simulates a Networked Walrasian Tatonnement step using a damped wave equation (Jost Ch 4 & 5).
// dp/dt = v
// dv/dt = alpha * Z + beta * (L * p) - gamma * v
// p_inout: price vector (size n).
// v_inout: price velocity/momentum vector (size n).
// Z: excess demand vector (size n) evaluated at current state.
// L: graph Laplacian matrix (flattened n x n) representing the broker network.
// dt: time step for the RK4 integration.
int linarm_network_tatonnement_rk4_f64(int n, double* p_inout, double* v_inout, const double* Z, const double* L, double alpha, double beta, double gamma, double dt, int steps);

// Computes the Spatial Von Neumann Growth equilibrium over a broker network
// using the Dirac operator (D) and Lagrangian action minimization.
// D: The Dirac operator matrix (flattened n x n) representing the square root of the graph Laplacian.
// M: The mass/production matrix (flattened n x n) representing local economic multipliers.
// psi_inout: The economic state spinor (size n), updated to the equilibrium growth path.
// alpha_out: The optimal Von Neumann expansion rate (eigenvalue of the Lagrangian).
int linarm_von_neumann_dirac_growth_f64(int n, const double* D, const double* M, double* psi_inout, double* alpha_out, double lr, int steps);

#ifdef __cplusplus
}
#endif

#endif // LINARM_GAMETHEORY_H
