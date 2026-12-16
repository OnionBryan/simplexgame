#ifndef SG_DEC_KERNELS_H
#define SG_DEC_KERNELS_H

// Single-precision kernels of the discrete exterior calculus (dec.cpp): plain numerical code over
// contiguous float arrays.

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

// Zero-based valid CSR; signed byte coefficients; component i is input[i*batch+b].
void sg_dec_csr_apply(const int32_t* row_ptr, const int32_t* col_idx,
                      const int8_t* values, const float* input, float* output,
                      int64_t nrows, int64_t batch);
// Weighted CSR: output = w_out * A * (w_in * input).
void sg_dec_codiff_apply(const int32_t* row_ptr, const int32_t* col_idx,
                         const int8_t* values, const float* input, float* output,
                         int64_t nrows, int64_t batch, const float* w_in, const float* w_out);
// Complete colex simplicial basis, alternating boundary orientation.
// Input has choose(nvertices, k+1) elements and output choose(nvertices, k+2).
void sg_dec_complete_exterior0_apply(const float* x, float* y, int64_t nvertices);
void sg_dec_complete_exterior1_apply(const float* x, float* y, int64_t nvertices);
void sg_dec_complete_exterior2_apply(const float* x, float* y, int64_t nvertices);
void sg_dec_complete_exterior3_apply(const float* x, float* y, int64_t nvertices);
void sg_dec_hodge_scale(const float* w, const float* x, float* y, int64_t n, int64_t batch);
void sg_dec_add_to(int64_t n, const float* x, float* y);
// Dirac operator d + codifferential, and Hodge Laplacian, from the CSR coboundary and its transpose.
void sg_dec_dirac_apply(int64_t n, int64_t batch,
                        const int32_t* d_row, const int32_t* d_col, const int8_t* d_val,
                        const int32_t* t_row, const int32_t* t_col, const int8_t* t_val,
                        const float* w, const float* w_inv, const float* x, float* y, float* work);
void sg_dec_laplacian_apply(int64_t n, int64_t batch,
                            const int32_t* d_row, const int32_t* d_col, const int8_t* d_val,
                            const int32_t* t_row, const int32_t* t_col, const int8_t* t_val,
                            const float* w, const float* w_inv, const float* x,
                            float* y, float* work1, float* work2);

#ifdef __cplusplus
}
#endif

#endif
