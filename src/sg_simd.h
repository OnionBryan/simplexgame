// Two vector kernels behind every dense elimination in the package, with one implementation per
// instruction set chosen at compile time and a plain C++ loop that is always available:
//   axpy_sub(y, x, f, n):  y[j] -= f * x[j]
//   sub_dot(s, x, y, n):   s - sum of x[j] * y[j]
// ARM (any aarch64, Apple or Linux): NEON, two doubles per step, fused multiply-subtract.
// x86-64 with AVX2 and FMA enabled by the compiler flags: four doubles per step, fused.
// x86-64 otherwise: SSE2 (part of the x86-64 baseline), two doubles per step.
// Anything else, or -DSIMPLEXGAME_NO_SIMD: the scalar loop.
// The backends agree to rounding (about 1e-15 relative); fused and unfused multiply-subtract differ in the
// last bit, which is why results are not bit-identical across machines.
#pragma once

#if !defined(SIMPLEXGAME_NO_SIMD)
#if defined(__aarch64__)
#include <arm_neon.h>
#define SG_SIMD_NEON 1
#elif (defined(__x86_64__) || defined(_M_X64)) && defined(__AVX2__) && defined(__FMA__)
#include <immintrin.h>
#define SG_SIMD_AVX2 1
#elif defined(__x86_64__) || defined(_M_X64) || defined(__SSE2__)
#include <emmintrin.h>
#define SG_SIMD_SSE2 1
#endif
#endif

namespace sgsimd {

inline const char* backend() {
#if defined(SG_SIMD_NEON)
    return "neon";
#elif defined(SG_SIMD_AVX2)
    return "avx2-fma";
#elif defined(SG_SIMD_SSE2)
    return "sse2";
#else
    return "scalar";
#endif
}

inline void axpy_sub(double* y, const double* x, double f, int n) {
    int j = 0;
#if defined(SG_SIMD_NEON)
    const float64x2_t vf = vdupq_n_f64(f);
    for (; j + 2 <= n; j += 2) vst1q_f64(&y[j], vfmsq_f64(vld1q_f64(&y[j]), vf, vld1q_f64(&x[j])));
#elif defined(SG_SIMD_AVX2)
    const __m256d vf = _mm256_set1_pd(f);
    for (; j + 4 <= n; j += 4) _mm256_storeu_pd(&y[j], _mm256_fnmadd_pd(vf, _mm256_loadu_pd(&x[j]), _mm256_loadu_pd(&y[j])));
#elif defined(SG_SIMD_SSE2)
    const __m128d vf = _mm_set1_pd(f);
    for (; j + 2 <= n; j += 2) _mm_storeu_pd(&y[j], _mm_sub_pd(_mm_loadu_pd(&y[j]), _mm_mul_pd(vf, _mm_loadu_pd(&x[j]))));
#endif
    for (; j < n; ++j) y[j] -= f * x[j];
}

// s minus the dot product of x and y. The vector part is subtracted as one sum and the tail term by term,
// which is the order of operations of the Forged-lab source this replaces.
inline double sub_dot(double s, const double* x, const double* y, int n) {
    int j = 0;
#if defined(SG_SIMD_NEON)
    float64x2_t acc = vdupq_n_f64(0.0);
    for (; j + 2 <= n; j += 2) acc = vfmaq_f64(acc, vld1q_f64(&x[j]), vld1q_f64(&y[j]));
    s -= (vgetq_lane_f64(acc, 0) + vgetq_lane_f64(acc, 1));
#elif defined(SG_SIMD_AVX2)
    __m256d acc = _mm256_setzero_pd();
    for (; j + 4 <= n; j += 4) acc = _mm256_fmadd_pd(_mm256_loadu_pd(&x[j]), _mm256_loadu_pd(&y[j]), acc);
    double t[4]; _mm256_storeu_pd(t, acc);
    s -= ((t[0] + t[1]) + (t[2] + t[3]));
#elif defined(SG_SIMD_SSE2)
    __m128d acc = _mm_setzero_pd();
    for (; j + 2 <= n; j += 2) acc = _mm_add_pd(acc, _mm_mul_pd(_mm_loadu_pd(&x[j]), _mm_loadu_pd(&y[j])));
    double t[2]; _mm_storeu_pd(t, acc);
    s -= (t[0] + t[1]);
#endif
    for (; j < n; ++j) s -= x[j] * y[j];
    return s;
}

}  // namespace sgsimd
