#ifndef M5_FNEON_REFERENCE_H
#define M5_FNEON_REFERENCE_H

// Stable C ABI shared by the native reference target and the FNEON kernels.
// Every routine is pure numerical code over contiguous float arrays; no F90
// module state or compiler-specific name mangling crosses this boundary.

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* xyzw unit quaternion; FP64 norm/products, FP32 output. Zero/NaN norm -> +0.
   Supports output equal to or overlapping input at the native C ABI. */
void squat_normalize(const float *q, float *qout);

void scross3(const float* a, const float* b, float* c);
void sfft_butterfly_radix2(float* a_re, float* a_im, float* b_re, float* b_im,
                           float w_re, float w_im);
void sfft_cmul(int32_t n, const float* a, const float* b, float* c);
void sfft_stage_vector(int32_t m, float* a, float* b, const float* w);
void shamiltonian_energy(int32_t n, const float* q, const float* p,
                         const float* k, const float* inv_m, float* h_out);
void shamiltonian_harmonic_step(int32_t n, float dt, float* q, float* p,
                                const float* k, const float* inv_m);
void shodge_diag(int32_t n, const float* x, const float* h, float* y);
// Zero-based valid CSR; signed byte coefficients; component i is input[i*batch+b].
void fneon_dec_csr_apply(const int32_t* row_ptr, const int32_t* col_idx,
                        const int8_t* values, const float* input, float* output,
                        int64_t nrows, int64_t batch);
// Weighted CSR: output = w_out * A * (w_in * input). No scratch or allocation.
void fneon_dec_codiff_apply(const int32_t*,const int32_t*,const int8_t*,
                          const float*,float*,int64_t,int64_t,const float*,const float*);
void fneon_dec_csr_scale_apply(const int32_t*,const int32_t*,const int8_t*,
                             const float*,float*,int64_t,int64_t,const float*);
// Complete colex simplicial basis, alternating boundary orientation, FP32.
// Input has choose(nvertices,k+1) elements and output choose(nvertices,k+2).
void fneon_dec_complete_exterior0_apply(const float*,float*,int64_t nvertices);
void fneon_dec_complete_exterior1_apply(const float*,float*,int64_t nvertices);
void fneon_dec_complete_exterior2_apply(const float*,float*,int64_t nvertices);
void fneon_dec_complete_exterior3_apply(const float*,float*,int64_t nvertices);
void fneon_dec_hodge_scale(const float*,const float*,float*,int64_t,int64_t);
void fneon_dec_add_to(int64_t,const float*,float*);
void fneon_dec_codiff_cached_apply(const int32_t*,const int32_t*,const int8_t*,
                                 const float*,float*,int64_t,int64_t,const float*,
                                 const float*,int64_t,float*);
void fneon_dec_dirac_apply(int64_t,int64_t,const int32_t*,const int32_t*,const int8_t*,
                         const int32_t*,const int32_t*,const int8_t*,const float*,
                         const float*,const float*,float*,float*);
void fneon_dec_laplacian_apply(int64_t,int64_t,const int32_t*,const int32_t*,const int8_t*,
                             const int32_t*,const int32_t*,const int8_t*,const float*,
                             const float*,const float*,float*,float*,float*);
void slagrangian_action(int32_t n, const float* q, const float* v,
                        const float* k, const float* m, float* l_out);
void svec_sin_poly(int32_t n, const float* x, float* y);

#ifdef __cplusplus
}
#endif

#endif
