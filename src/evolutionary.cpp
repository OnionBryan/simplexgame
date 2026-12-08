#include "linarm/gametheory.h"
#include <vector>

#if defined(__aarch64__)
#include <arm_neon.h>
#endif

// Helper to compute Replicator Dynamics derivative: dx/dt = x_i * ((Ax)_i - x^T A x)
// Ax buffer is passed in to eliminate dynamic heap allocations in inner loops.
static inline void replicator_deriv(int n, const double* A, const double* x, double* dxdt, double* Ax) {
    double x_T_A_x = 0.0;
    
    for (int i = 0; i < n; ++i) {
        double ax_i = 0.0;
        const double* __restrict__ A_row = A + i * n;
        for (int j = 0; j < n; ++j) {
            ax_i += A_row[j] * x[j];
        }
        Ax[i] = ax_i;
        x_T_A_x += x[i] * ax_i;
    }
    
    for (int i = 0; i < n; ++i) {
        dxdt[i] = x[i] * (Ax[i] - x_T_A_x);
    }
}

extern "C" {

int linarm_replicator_dynamics_rk4_f64(int n, const double* A, double* x_inout, double dt, int steps) {
    if (n <= 0) return -1;
    
    // Preallocate all scratch vectors outside the time-stepping loop
    std::vector<double> k1(n), k2(n), k3(n), k4(n);
    std::vector<double> tmp(n);
    std::vector<double> Ax(n);
    
    const double dt_half = 0.5 * dt;
    const double dt_6 = dt / 6.0;

    for (int step = 0; step < steps; ++step) {
        // k1 = f(x)
        replicator_deriv(n, A, x_inout, k1.data(), Ax.data());
        
        // tmp = x + 0.5 * dt * k1
        for (int i = 0; i < n; ++i) tmp[i] = x_inout[i] + dt_half * k1[i];
        
        // k2 = f(tmp)
        replicator_deriv(n, A, tmp.data(), k2.data(), Ax.data());
        
        // tmp = x + 0.5 * dt * k2
        for (int i = 0; i < n; ++i) tmp[i] = x_inout[i] + dt_half * k2[i];
        
        // k3 = f(tmp)
        replicator_deriv(n, A, tmp.data(), k3.data(), Ax.data());
        
        // tmp = x + dt * k3
        for (int i = 0; i < n; ++i) tmp[i] = x_inout[i] + dt * k3[i];
        
        // k4 = f(tmp)
        replicator_deriv(n, A, tmp.data(), k4.data(), Ax.data());
        
        // x = x + (dt/6) * (k1 + 2*k2 + 2*k3 + k4)
        for (int i = 0; i < n; ++i) {
            x_inout[i] += dt_6 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
            // Projection back onto non-negative orthant
            if (x_inout[i] < 0.0) x_inout[i] = 0.0;
        }
        
        // Re-normalize to ensure exact simplex membership
        double sum = 0.0;
        for (int i = 0; i < n; ++i) sum += x_inout[i];
        if (sum > 0.0) {
            const double inv_sum = 1.0 / sum;
            for (int i = 0; i < n; ++i) x_inout[i] *= inv_sum;
        }
    }
    
    return 0;
}

int32_t forged_replicator_dynamics_rk4(int32_t n, const double* A, double* x_inout, double dt, int32_t steps) {
    return linarm_replicator_dynamics_rk4_f64(n, A, x_inout, dt, steps);
}

} // extern "C"
