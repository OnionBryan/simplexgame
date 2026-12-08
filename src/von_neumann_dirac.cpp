#include "linarm/gametheory.h"
#include <vector>
#include <cmath>
#include <algorithm>

extern "C" {

int linarm_von_neumann_dirac_growth_f64(int n, const double* D, const double* M, double* psi_inout, double* alpha_out, double lr, int steps) {
    if (n <= 0) return -1;
    
    std::vector<double> psi(n);
    for (int i = 0; i < n; ++i) psi[i] = psi_inout[i];
    
    double alpha = 1.0;

    // Preallocate all scratch vectors outside the loop to eliminate heap thrashing
    std::vector<double> D_psi(n, 0.0);
    std::vector<double> M_psi(n, 0.0);
    std::vector<double> residual(n, 0.0);
    std::vector<double> grad(n, 0.0);
    
    for (int step = 0; step < steps; ++step) {
        std::fill(D_psi.begin(), D_psi.end(), 0.0);
        std::fill(M_psi.begin(), M_psi.end(), 0.0);
        
        for (int i = 0; i < n; ++i) {
            const double* __restrict__ D_row = D + i * n;
            const double* __restrict__ M_row = M + i * n;
            double d_acc = 0.0;
            double m_acc = 0.0;
            for (int j = 0; j < n; ++j) {
                d_acc += D_row[j] * psi[j];
                m_acc += M_row[j] * psi[j];
            }
            D_psi[i] = d_acc;
            M_psi[i] = m_acc;
        }
        
        // Rayleigh quotient for alpha: (psi^T D^T M psi) / (psi^T D^T D psi)
        double num = 0.0;
        double den = 0.0;
        for (int i = 0; i < n; ++i) {
            num += D_psi[i] * M_psi[i];
            den += D_psi[i] * D_psi[i];
        }
        
        if (den > 1e-12) {
            alpha = num / den;
        }
        
        // Gradient of Lagrangian action L(psi) = 0.5 * || M psi - alpha D psi ||^2
        for (int i = 0; i < n; ++i) {
            residual[i] = M_psi[i] - alpha * D_psi[i];
        }
        
        std::fill(grad.begin(), grad.end(), 0.0);
        for (int i = 0; i < n; ++i) {
            double g_i = 0.0;
            for (int j = 0; j < n; ++j) {
                // (M - alpha D)^T * residual: M[j * n + i] - alpha * D[j * n + i]
                const double M_T_ji = M[j * n + i];
                const double D_T_ji = D[j * n + i];
                g_i += (M_T_ji - alpha * D_T_ji) * residual[j];
            }
            grad[i] = g_i;
        }
        
        // Apply Dirac/Lagrangian gradient descent step
        double norm = 0.0;
        for (int i = 0; i < n; ++i) {
            psi[i] -= lr * grad[i];
            // Ensure economic production remains strictly non-negative
            if (psi[i] < 0.0) psi[i] = 0.0;
            norm += psi[i] * psi[i];
        }
        
        // Normalize the spinor field
        if (norm > 0.0) {
            const double inv_norm = 1.0 / std::sqrt(norm);
            for (int i = 0; i < n; ++i) psi[i] *= inv_norm;
        }
    }
    
    for (int i = 0; i < n; ++i) psi_inout[i] = psi[i];
    *alpha_out = alpha;
    
    return 0;
}

int32_t forged_von_neumann_dirac_growth(int32_t n, const double* D, const double* M, double* psi_inout, double* alpha_out, double lr, int32_t steps) {
    return linarm_von_neumann_dirac_growth_f64(n, D, M, psi_inout, alpha_out, lr, steps);
}

} // extern "C"
