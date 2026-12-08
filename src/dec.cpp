// dec.cpp — explicit-complex DEC: boundary maps, Hodge Laplacian, harmonics,
// persistent Hodge Laplacian (Mémoli-Wan-Wang), and portable fallback for
// m5/fneon_reference.h when the AArch64 fneonc archive is not linked.

#include "linarm/dec.hpp"
#include "m5/fneon_reference.h"

#include <algorithm>
#include <cmath>

namespace linarm {

int SimplicialComplex::idx(int k, const std::vector<int>& s) const {
    if (k < 0 || k > dim()) return -1;
    auto it = _index[k].find(s);
    return it == _index[k].end() ? -1 : it->second;
}

SimplicialComplex SimplicialComplex::from_simplices(const std::vector<std::vector<int>>& input) {
    SimplicialComplex C;
    int maxdim = 0;
    for (auto& s : input) maxdim = std::max(maxdim, (int)s.size() - 1);
    C._bydim.assign(maxdim + 1, {});
    C._index.assign(maxdim + 1, {});

    // Downward closure: insert every face of every input simplex.
    std::vector<std::vector<int>> work = input;
    for (auto& s0 : work) {
        std::vector<int> s = s0;
        std::sort(s.begin(), s.end());
        s.erase(std::unique(s.begin(), s.end()), s.end());
        std::vector<std::vector<int>> stack{ s };
        while (!stack.empty()) {
            std::vector<int> t = stack.back();
            stack.pop_back();
            int k = (int)t.size() - 1;
            if (k < 0) continue;
            if (C._index[k].count(t)) continue;
            int id = (int)C._bydim[k].size();
            C._index[k][t] = id;
            C._bydim[k].push_back(t);
            if (k >= 1)
                for (int i = 0; i <= k; ++i) {
                    std::vector<int> f;
                    f.reserve(k);
                    for (int j = 0; j <= k; ++j) if (j != i) f.push_back(t[j]);
                    stack.push_back(std::move(f));
                }
        }
    }
    return C;
}

Boundary SimplicialComplex::boundary(int k) const {
    Boundary B;
    if (k < 0) return B;
    B.rows = count(k - 1);
    B.cols = count(k);
    B.col.assign(B.cols, {});
    if (k == 0 || k > dim()) return B;
    for (int j = 0; j < B.cols; ++j) {
        const std::vector<int>& s = _bydim[k][j];
        for (int i = 0; i <= k; ++i) {
            std::vector<int> f;
            f.reserve(k);
            for (int t = 0; t <= k; ++t) if (t != i) f.push_back(s[t]);
            int r = idx(k - 1, f);
            B.col[j].push_back({ r, (i & 1) ? -1 : 1 });
        }
    }
    return B;
}

long long SimplicialComplex::dd_max(int k) const {
    if (k < 2 || k > dim()) return 0;
    Boundary Bk = boundary(k), Bk1 = boundary(k - 1);
    long long worst = 0;
    std::vector<long long> acc(Bk1.rows, 0);
    for (int c = 0; c < Bk.cols; ++c) {
        std::fill(acc.begin(), acc.end(), 0);
        for (auto& [b, sgn_bc] : Bk.col[c])
            for (auto& [a, sgn_ab] : Bk1.col[b])
                acc[a] += (long long)sgn_ab * sgn_bc;
        for (long long v : acc) worst = std::max(worst, std::llabs(v));
    }
    return worst;
}

std::vector<double> SimplicialComplex::hodge_laplacian(int k) const {
    const int n = count(k);
    std::vector<double> L((size_t)n * n, 0.0);
    if (n == 0) return L;
    if (k + 1 <= dim()) {
        Boundary Bup = boundary(k + 1);
        for (int c = 0; c < Bup.cols; ++c)
            for (auto& [r1, s1] : Bup.col[c])
                for (auto& [r2, s2] : Bup.col[c])
                    L[(size_t)r1 * n + r2] += (double)s1 * s2;
    }
    if (k >= 1) {
        Boundary Bd = boundary(k);
        std::vector<std::vector<std::pair<int,int>>> byrow(Bd.rows);
        for (int c = 0; c < Bd.cols; ++c)
            for (auto& [r, s] : Bd.col[c]) byrow[r].push_back({c, s});
        for (int r = 0; r < Bd.rows; ++r)
            for (auto& [c1, s1] : byrow[r])
                for (auto& [c2, s2] : byrow[r])
                    L[(size_t)c1 * n + c2] += (double)s1 * s2;
    }
    return L;
}

int SimplicialComplex::betti(int k) const {
    const int n = count(k);
    if (n == 0) return 0;
    std::vector<double> ev = symeig_jacobi(hodge_laplacian(k), n);
    double maxev = 0.0;
    for (double e : ev) maxev = std::max(maxev, std::fabs(e));
    double tol = 1e-9 * std::max(1.0, maxev) + 1e-12;
    int nul = 0;
    for (double e : ev) if (std::fabs(e) <= tol) ++nul;
    return nul;
}

static std::vector<double> symeig_vec(std::vector<double> A, int n, std::vector<double>& V) {
    V.assign((size_t)n * n, 0.0);
    for (int i = 0; i < n; ++i) V[(size_t)i * n + i] = 1.0;
    for (int sweep = 0; sweep < 200; ++sweep) {
        double off = 0.0;
        for (int p = 0; p < n; ++p) for (int q = p + 1; q < n; ++q) off += A[(size_t)p*n+q]*A[(size_t)p*n+q];
        if (off <= 1e-30) break;
        for (int p = 0; p < n; ++p) for (int q = p + 1; q < n; ++q) {
            double apq = A[(size_t)p*n+q];
            if (std::fabs(apq) < 1e-300) continue;
            double app = A[(size_t)p*n+p], aqq = A[(size_t)q*n+q];
            double phi = 0.5 * std::atan2(2.0*apq, aqq - app);
            double c = std::cos(phi), s = std::sin(phi);
            for (int i = 0; i < n; ++i) { double aip=A[(size_t)i*n+p], aiq=A[(size_t)i*n+q];
                A[(size_t)i*n+p]=c*aip-s*aiq; A[(size_t)i*n+q]=s*aip+c*aiq; }
            for (int i = 0; i < n; ++i) { double api=A[(size_t)p*n+i], aqi=A[(size_t)q*n+i];
                A[(size_t)p*n+i]=c*api-s*aqi; A[(size_t)q*n+i]=s*api+c*aqi; }
            for (int i = 0; i < n; ++i) { double vip=V[(size_t)i*n+p], viq=V[(size_t)i*n+q];
                V[(size_t)i*n+p]=c*vip-s*viq; V[(size_t)i*n+q]=s*vip+c*viq; }
        }
    }
    std::vector<double> ev(n);
    std::vector<int> ord(n);
    for (int i = 0; i < n; ++i) { ev[i] = A[(size_t)i*n+i]; ord[i] = i; }
    std::sort(ord.begin(), ord.end(), [&](int a, int b){ return ev[a] < ev[b]; });
    std::vector<double> evs(n), Vs((size_t)n*n);
    for (int j = 0; j < n; ++j) { evs[j] = ev[ord[j]];
        for (int i = 0; i < n; ++i) Vs[(size_t)i*n+j] = V[(size_t)i*n+ord[j]]; }
    V.swap(Vs);
    return evs;
}

static std::vector<double> pseudo_inverse_sym(const std::vector<double>& D, int n) {
    std::vector<double> V; std::vector<double> ev = symeig_vec(D, n, V);
    double maxev = 0.0; for (double e : ev) maxev = std::max(maxev, std::fabs(e));
    double tol = 1e-9 * std::max(1.0, maxev);
    std::vector<double> P((size_t)n * n, 0.0);
    for (int k = 0; k < n; ++k) {
        if (std::fabs(ev[k]) <= tol) continue;
        double inv = 1.0 / ev[k];
        for (int i = 0; i < n; ++i) { double vik = V[(size_t)i*n+k];
            for (int j = 0; j < n; ++j) P[(size_t)i*n+j] += inv * vik * V[(size_t)j*n+k]; }
    }
    return P;
}

int persistent_betti(const std::vector<std::vector<int>>& Ks,
                     const std::vector<std::vector<int>>& Ls, int q) {
    SimplicialComplex K = SimplicialComplex::from_simplices(Ks);
    SimplicialComplex L = SimplicialComplex::from_simplices(Ls);
    for (int k = 0; k <= K.dim(); ++k) {
        if (k > L.dim()) return -1;
        for (const auto& s : K.simplices(k)) {
            if (L.index_of(k, s) < 0) return -1;
        }
    }
    const int nL = L.count(q), nK = K.count(q);
    if (nL == 0) return 0;

    std::vector<double> upL((size_t)nL * nL, 0.0);
    if (q + 1 <= L.dim()) {
        Boundary Bup = L.boundary(q + 1);
        for (int c = 0; c < Bup.cols; ++c)
            for (auto& [r1, s1] : Bup.col[c])
                for (auto& [r2, s2] : Bup.col[c]) upL[(size_t)r1*nL+r2] += (double)s1*s2;
    }
    std::vector<double> downK((size_t)nK * nK, 0.0);
    if (q >= 1 && nK > 0) {
        Boundary Bd = K.boundary(q);
        std::vector<std::vector<std::pair<int,int>>> byrow(Bd.rows);
        for (int c = 0; c < Bd.cols; ++c) for (auto& [r, s] : Bd.col[c]) byrow[r].push_back({c, s});
        for (int r = 0; r < Bd.rows; ++r)
            for (auto& [c1, s1] : byrow[r]) for (auto& [c2, s2] : byrow[r])
                downK[(size_t)c1*nK+c2] += (double)s1*s2;
    }

    std::vector<int> KinL(nK);
    std::vector<char> inK(nL, 0);
    for (int p = 0; p < nK; ++p) {
        int li = L.index_of(q, K.simplices(q)[p]);
        if (li < 0) return -1;
        KinL[p] = li; inK[li] = 1;
    }
    std::vector<int> Lonly;
    for (int i = 0; i < nL; ++i) if (!inK[i]) Lonly.push_back(i);
    const int nLK = (int)Lonly.size();

    std::vector<double> upKL((size_t)nK * nK, 0.0);
    for (int i = 0; i < nK; ++i) for (int j = 0; j < nK; ++j)
        upKL[(size_t)i*nK+j] = upL[(size_t)KinL[i]*nL + KinL[j]];
    if (nLK > 0) {
        std::vector<double> D((size_t)nLK*nLK), Bm((size_t)nK*nLK);
        for (int i = 0; i < nLK; ++i) for (int j = 0; j < nLK; ++j) D[(size_t)i*nLK+j] = upL[(size_t)Lonly[i]*nL+Lonly[j]];
        for (int i = 0; i < nK; ++i) for (int j = 0; j < nLK; ++j) Bm[(size_t)i*nLK+j] = upL[(size_t)KinL[i]*nL+Lonly[j]];
        std::vector<double> Dp = pseudo_inverse_sym(D, nLK);
        std::vector<double> BD((size_t)nK*nLK, 0.0);
        for (int i = 0; i < nK; ++i) for (int j = 0; j < nLK; ++j){ double s=0;
            for (int k = 0; k < nLK; ++k) s += Bm[(size_t)i*nLK+k]*Dp[(size_t)k*nLK+j]; BD[(size_t)i*nLK+j]=s; }
        for (int i = 0; i < nK; ++i) for (int j = 0; j < nK; ++j){ double s=0;
            for (int k = 0; k < nLK; ++k) s += BD[(size_t)i*nLK+k]*Bm[(size_t)j*nLK+k]; upKL[(size_t)i*nK+j] -= s; }
    }
    std::vector<double> M((size_t)nK*nK);
    for (size_t i = 0; i < (size_t)nK*nK; ++i) M[i] = upKL[i] + downK[i];
    if (nK == 0) return 0;
    std::vector<double> ev = symeig_jacobi(M, nK);
    double maxev = 0.0; for (double e : ev) maxev = std::max(maxev, std::fabs(e));
    double tol = 1e-9 * std::max(1.0, maxev) + 1e-12;
    int nul = 0; for (double e : ev) if (std::fabs(e) <= tol) ++nul;
    return nul;
}

std::vector<double> symeig_jacobi(std::vector<double> A, int n) {
    std::vector<double> vals, vecs;
    symeig_jacobi_full(std::move(A), n, vals, vecs);
    return vals;
}

void symeig_jacobi_full(std::vector<double> A, int n,
                        std::vector<double>& vals, std::vector<double>& vecs) {
    std::vector<double> V((size_t)n * n, 0.0);
    for (int i = 0; i < n; ++i) V[(size_t)i * n + i] = 1.0;
    for (int sweep = 0; sweep < 100; ++sweep) {
        double off = 0.0;
        for (int p = 0; p < n; ++p)
            for (int q = p + 1; q < n; ++q) off += A[(size_t)p * n + q] * A[(size_t)p * n + q];
        if (off <= 1e-30) break;
        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                double apq = A[(size_t)p * n + q];
                if (std::fabs(apq) < 1e-300) continue;
                double app = A[(size_t)p * n + p], aqq = A[(size_t)q * n + q];
                double phi = 0.5 * std::atan2(2.0 * apq, aqq - app);
                double c = std::cos(phi), s = std::sin(phi);
                for (int i = 0; i < n; ++i) {
                    double aip = A[(size_t)i * n + p], aiq = A[(size_t)i * n + q];
                    A[(size_t)i * n + p] = c * aip - s * aiq;
                    A[(size_t)i * n + q] = s * aip + c * aiq;
                }
                for (int i = 0; i < n; ++i) {
                    double api = A[(size_t)p * n + i], aqi = A[(size_t)q * n + i];
                    A[(size_t)p * n + i] = c * api - s * aqi;
                    A[(size_t)q * n + i] = s * api + c * aqi;
                }
                for (int i = 0; i < n; ++i) {
                    double vip = V[(size_t)i * n + p], viq = V[(size_t)i * n + q];
                    V[(size_t)i * n + p] = c * vip - s * viq;
                    V[(size_t)i * n + q] = s * vip + c * viq;
                }
            }
        }
    }
    std::vector<int> order(n);
    for (int i = 0; i < n; ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](int x, int y) {
        return A[(size_t)x * n + x] < A[(size_t)y * n + y];
    });
    vals.assign(n, 0.0);
    vecs.assign((size_t)n * n, 0.0);
    for (int i = 0; i < n; ++i) {
        const int c = order[i];
        vals[i] = A[(size_t)c * n + c];
        for (int j = 0; j < n; ++j) vecs[(size_t)i * n + j] = V[(size_t)j * n + c];
    }
}

} // namespace linarm

// Portable C fallback when libm5_fneon_reference.a is not linked.
// Implements the exact Pascal-recurrence colex exterior derivatives and CSR DEC operators.
#ifndef SIMPLEXGAME_HAVE_FNEON_ARCHIVE
extern "C" {

void fneon_dec_complete_exterior0_apply(const float* x, float* y, int64_t nv) {
    if (nv <= 1) return;
    int64_t r = 0;
    for (int64_t j = 1; j <= nv - 1; ++j) {
        for (int64_t i = 0; i <= j - 1; ++i) {
            float total = 0.0f;
            total += x[j];
            total -= x[i];
            y[r++] = total;
        }
    }
}

void fneon_dec_complete_exterior1_apply(const float* x, float* y, int64_t nv) {
    if (nv <= 2) return;
    int64_t r = 0, bk = 1, ck = 0;
    for (int64_t k = 2; k <= nv - 1; ++k) {
        int64_t bj = 0;
        for (int64_t j = 1; j <= k - 1; ++j) {
            for (int64_t i = 0; i <= j - 1; ++i) {
                float total = 0.0f;
                total += x[bk + j];
                total -= x[bk + i];
                total += x[bj + i];
                y[r++] = total;
            }
            bj += j;
        }
        ck += bk;
        bk += k;
    }
}

void fneon_dec_complete_exterior2_apply(const float* x, float* y, int64_t nv) {
    if (nv <= 3) return;
    int64_t r = 0, cl = 1, dl = 0, el = 3;
    for (int64_t l = 3; l <= nv - 1; ++l) {
        int64_t bk = 1, ck = 0;
        for (int64_t k = 2; k <= l - 1; ++k) {
            int64_t bj = 0;
            for (int64_t j = 1; j <= k - 1; ++j) {
                for (int64_t i = 0; i <= j - 1; ++i) {
                    float total = 0.0f;
                    total += x[cl + bk + j];
                    total -= x[cl + bk + i];
                    total += x[cl + bj + i];
                    total -= x[ck + bj + i];
                    y[r++] = total;
                }
                bj += j;
            }
            ck += bk;
            bk += k;
        }
        dl += cl;
        cl += el;
        el += l;
    }
}

void fneon_dec_complete_exterior3_apply(const float* x, float* y, int64_t nv) {
    if (nv <= 4) return;
    int64_t r = 0, dm = 1, em = 4, fm = 6;
    for (int64_t m = 4; m <= nv - 1; ++m) {
        int64_t cl = 1, dl = 0, el = 3;
        for (int64_t l = 3; l <= m - 1; ++l) {
            int64_t bk = 1, ck = 0;
            for (int64_t k = 2; k <= l - 1; ++k) {
                int64_t bj = 0;
                for (int64_t j = 1; j <= k - 1; ++j) {
                    for (int64_t i = 0; i <= j - 1; ++i) {
                        float total = 0.0f;
                        total += x[dm + cl + bk + j];
                        total -= x[dm + cl + bk + i];
                        total += x[dm + cl + bj + i];
                        total -= x[dm + ck + bj + i];
                        total += x[dl + ck + bj + i];
                        y[r++] = total;
                    }
                    bj += j;
                }
                ck += bk;
                bk += k;
            }
            dl += cl;
            cl += el;
            el += l;
        }
        dm += em;
        em += fm;
        fm += m;
    }
}

void fneon_dec_csr_apply(const int32_t* row_ptr, const int32_t* col_idx,
                         const int8_t* values, const float* input, float* output,
                         int64_t nrows, int64_t batch) {
    if (nrows <= 0 || batch <= 0) return;
    for (int64_t i = 0; i < nrows; ++i) {
        for (int64_t b = 0; b < batch; ++b) {
            float acc = 0.0f;
            for (int32_t p = row_ptr[i]; p < row_ptr[i + 1]; ++p) {
                acc += static_cast<float>(values[p]) * input[static_cast<int64_t>(col_idx[p]) * batch + b];
            }
            output[i * batch + b] = acc;
        }
    }
}

void fneon_dec_codiff_apply(const int32_t* row_ptr, const int32_t* col_idx,
                            const int8_t* values, const float* input, float* output,
                            int64_t nrows, int64_t batch, const float* w_in, const float* w_out) {
    if (nrows <= 0 || batch <= 0) return;
    for (int64_t i = 0; i < nrows; ++i) {
        float wo = w_out[i];
        for (int64_t b = 0; b < batch; ++b) {
            float acc = 0.0f;
            for (int32_t p = row_ptr[i]; p < row_ptr[i + 1]; ++p) {
                int32_t c = col_idx[p];
                acc += static_cast<float>(values[p]) * (w_in[c] * input[static_cast<int64_t>(c) * batch + b]);
            }
            output[i * batch + b] = wo * acc;
        }
    }
}

void fneon_dec_hodge_scale(const float* w, const float* x, float* y, int64_t n, int64_t b) {
    if (n <= 0 || b <= 0) return;
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j = 0; j < b; ++j) {
            y[i * b + j] = w[i] * x[i * b + j];
        }
    }
}

void fneon_dec_add_to(int64_t n, const float* x, float* y) {
    for (int64_t i = 0; i < n; ++i) y[i] += x[i];
}

void fneon_dec_dirac_apply(int64_t n, int64_t b,
                           const int32_t* dr, const int32_t* dc, const int8_t* dv,
                           const int32_t* tr, const int32_t* tc, const int8_t* tv,
                           const float* w, const float* iw, const float* x,
                           float* y, float* work) {
    if (n <= 0 || b <= 0) return;
    fneon_dec_csr_apply(dr, dc, dv, x, y, n, b);
    fneon_dec_codiff_apply(tr, tc, tv, x, work, n, b, w, iw);
    fneon_dec_add_to(n * b, work, y);
}

void fneon_dec_laplacian_apply(int64_t n, int64_t b,
                               const int32_t* dr, const int32_t* dc, const int8_t* dv,
                               const int32_t* tr, const int32_t* tc, const int8_t* tv,
                               const float* w, const float* iw, const float* x,
                               float* y, float* work1, float* work2) {
    if (n <= 0 || b <= 0) return;
    fneon_dec_csr_apply(dr, dc, dv, x, work1, n, b);
    fneon_dec_codiff_apply(tr, tc, tv, work1, y, n, b, w, iw);
    fneon_dec_codiff_apply(tr, tc, tv, x, work1, n, b, w, iw);
    fneon_dec_csr_apply(dr, dc, dv, work1, work2, n, b);
    fneon_dec_add_to(n * b, work2, y);
}

} // extern "C"
#endif // SIMPLEXGAME_HAVE_FNEON_ARCHIVE
