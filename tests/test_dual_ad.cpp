// The directional derivative from dual-number arithmetic must equal the
// pairing of the reverse-sweep cotangents with the same tangent.
#include "dual_number.h"
#include <cmath>
#include <cstdio>
#include <vector>

extern "C" void bilinear_cotangents_f64(const double* A, const double* c, const double* b,
                                       const double* x, const double* y,
                                       double* cot_x, double* cot_y, int n, int m);

int main() {
    const int n = 5, m = 4;
    std::vector<double> A(n * m), c(n), b(m), x(n), y(m), dx(n), dy(m);
    std::vector<double> cot_x(n), cot_y(m);
    std::vector<Dual> xd(n), yd(m);
    for (int i = 0; i < n * m; ++i) A[i] = std::sin(0.3 * i + 0.1);
    for (int i = 0; i < n; ++i) {
        c[i] = 0.2 * i - 0.3;
        x[i] = 0.1 * (i + 1);
        dx[i] = std::cos(0.4 * i);
        xd[i] = Dual{x[i], dx[i]};
    }
    for (int j = 0; j < m; ++j) {
        b[j] = 0.15 * j;
        y[j] = 0.05 * (j + 2);
        dy[j] = std::sin(0.2 * j);
        yd[j] = Dual{y[j], 0.0};
    }
    bilinear_cotangents_f64(A.data(), c.data(), b.data(), x.data(), y.data(),
                            cot_x.data(), cot_y.data(), n, m);
    const Dual fx = bilinear_dual(n, m, A.data(), c.data(), b.data(), xd.data(), yd.data());
    double pair = 0.0;
    for (int i = 0; i < n; ++i) pair += cot_x[i] * dx[i];
    const double err_x = std::fabs(fx.d - pair);

    for (int i = 0; i < n; ++i) xd[i].d = 0.0;
    for (int j = 0; j < m; ++j) yd[j].d = dy[j];
    const Dual fy = bilinear_dual(n, m, A.data(), c.data(), b.data(), xd.data(), yd.data());
    pair = 0.0;
    for (int j = 0; j < m; ++j) pair += cot_y[j] * dy[j];
    const double err_y = std::fabs(fy.d - pair);

    std::printf("dual_vs_cotangent dx %.3e dy %.3e\n", err_x, err_y);
    if (err_x > 1e-9 || err_y > 1e-9) return 1;
    return 0;
}
