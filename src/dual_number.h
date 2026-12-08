#pragma once
// Forward-mode AD for one scalar. The extra unit e satisfies e^2 = 0, so the
// second slot is the directional derivative. This is the cotangent pairing
// written in the tangent picture: seed a direction, read the dual part.
#include <cstddef>

struct Dual {
    double v;
    double d;
};

inline Dual operator+(Dual a, Dual b) { return {a.v + b.v, a.d + b.d}; }
inline Dual operator-(Dual a, Dual b) { return {a.v - b.v, a.d - b.d}; }
inline Dual operator*(Dual a, Dual b) { return {a.v * b.v, a.v * b.d + a.d * b.v}; }
inline Dual operator*(double a, Dual b) { return {a * b.v, a * b.d}; }

// f = x' A y + c' x - b' y, A row-major n by m.
// x[i].d and y[j].d are the direction. f.d is the directional derivative.
inline Dual bilinear_dual(int n, int m, const double* A, const double* c, const double* b,
                          const Dual* x, const Dual* y) {
    Dual acc{0.0, 0.0};
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < m; ++j) {
            acc = acc + x[i] * ((A[static_cast<std::size_t>(i * m + j)]) * y[j]);
        }
        acc = acc + c[i] * x[i];
    }
    for (int j = 0; j < m; ++j) acc = acc - b[j] * y[j];
    return acc;
}
