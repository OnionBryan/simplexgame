#include "linarm/gametheory.h"
#include <vector>

#if defined(__aarch64__)
#include <arm_neon.h>
#endif

// Evaluates the derivative for the Networked Walrasian Tatonnement (Damped Wave Equation)
// state is [p, v] of size 2n.
// dstate is [dp/dt, dv/dt] of size 2n.
// dp/dt = v
// dv/dt = alpha * Z + beta * (L * p) - gamma * v
static inline void walrasian_deriv(int n, const double* __restrict__ state, double* __restrict__ dstate,
                                   const double* __restrict__ Z, const double* __restrict__ L,
                                   double alpha, double beta, double gamma) {
    const double* __restrict__ p = state;
    const double* __restrict__ v = state + n;
    double* __restrict__ dpdt = dstate;
    double* __restrict__ dvdt = dstate + n;
    
    // dp/dt = v
    for (int i = 0; i < n; ++i) {
        dpdt[i] = v[i];
    }
    
    // dv/dt = alpha * Z + beta * (L * p) - gamma * v
    for (int i = 0; i < n; ++i) {
        double Lp_i = 0.0;
        const double* __restrict__ L_row = L + i * n;
        for (int j = 0; j < n; ++j) {
            Lp_i += L_row[j] * p[j];
        }
        dvdt[i] = alpha * Z[i] + beta * Lp_i - gamma * v[i];
    }
}

extern "C" {

int linarm_network_tatonnement_rk4_f64(int n, double* p_inout, double* v_inout, const double* Z, const double* L, double alpha, double beta, double gamma, double dt, int steps) {
    if (n <= 0) return -1;
    
    std::vector<double> state(2 * n);
    for (int i = 0; i < n; ++i) {
        state[i] = p_inout[i];
        state[n + i] = v_inout[i];
    }
    
    std::vector<double> k1(2 * n), k2(2 * n), k3(2 * n), k4(2 * n);
    std::vector<double> tmp(2 * n);
    
    const double dt_half = 0.5 * dt;
    const double dt_6 = dt / 6.0;

    for (int step = 0; step < steps; ++step) {
        walrasian_deriv(n, state.data(), k1.data(), Z, L, alpha, beta, gamma);
        for (int i = 0; i < 2 * n; ++i) tmp[i] = state[i] + dt_half * k1[i];
        
        walrasian_deriv(n, tmp.data(), k2.data(), Z, L, alpha, beta, gamma);
        for (int i = 0; i < 2 * n; ++i) tmp[i] = state[i] + dt_half * k2[i];
        
        walrasian_deriv(n, tmp.data(), k3.data(), Z, L, alpha, beta, gamma);
        for (int i = 0; i < 2 * n; ++i) tmp[i] = state[i] + dt * k3[i];
        
        walrasian_deriv(n, tmp.data(), k4.data(), Z, L, alpha, beta, gamma);
        
        for (int i = 0; i < 2 * n; ++i) {
            state[i] += dt_6 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
        }
        
        // Non-negativity constraint on prices
        for (int i = 0; i < n; ++i) {
            if (state[i] < 0.0) {
                state[i] = 0.0;
                // If price hits 0, nullify its downward velocity to prevent oscillation below zero
                if (state[n + i] < 0.0) {
                    state[n + i] = 0.0;
                }
            }
        }
    }
    
    for (int i = 0; i < n; ++i) {
        p_inout[i] = state[i];
        v_inout[i] = state[n + i];
    }
    
    return 0;
}

int32_t forged_network_tatonnement_rk4(int32_t n, double* p_inout, double* v_inout, const double* Z, const double* L, double alpha, double beta, double gamma, double dt, int32_t steps) {
    return linarm_network_tatonnement_rk4_f64(n, p_inout, v_inout, Z, L, alpha, beta, gamma, dt, steps);
}

} // extern "C"
