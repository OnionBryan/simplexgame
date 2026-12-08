#include <Rcpp.h>
#include "simplexgame.h"
#include "linarm/dec.hpp"
#include "linarm/dec_space.hpp"
#include "m5/fneon_reference.h"

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#if !defined(_WIN32)
#include <dlfcn.h>
#endif
#include <mutex>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

using namespace Rcpp;

/* ==========================================================================
 * Part 1: Extern "C" Spectral, Cohomology, Langlands & Bundle C ABI
 * ========================================================================== */

namespace {

int64_t gcd_i64(int64_t a, int64_t b) {
    a = std::llabs(a);
    b = std::llabs(b);
    while (b != 0) {
        int64_t t = a % b;
        a = b;
        b = t;
    }
    return a == 0 ? 1 : a;
}

int64_t mod_pos(int64_t x, int64_t p) {
    int64_t r = x % p;
    return r < 0 ? r + p : r;
}

int64_t legendre_mod(int64_t a, int64_t p) {
    int64_t t = mod_pos(a, p);
    if (t == 0) return 0;
    int64_t ls = 1;
    int64_t base = t;
    int64_t expn = (p - 1) / 2;
    while (expn > 0) {
        if (expn & 1) ls = static_cast<int64_t>((__int128(ls) * base) % p);
        base = static_cast<int64_t>((__int128(base) * base) % p);
        expn >>= 1;
    }
    return (ls == p - 1) ? -1 : ls;
}

std::vector<int64_t> poly_mul_i64(const std::vector<int64_t>& a,
                                  const std::vector<int64_t>& b) {
    if (a.empty() || b.empty()) return {};
    std::vector<int64_t> out(a.size() + b.size() - 1, 0);
    for (size_t i = 0; i < a.size(); ++i) {
        for (size_t j = 0; j < b.size(); ++j) {
            out[i + j] += a[i] * b[j];
        }
    }
    return out;
}

std::vector<int64_t> poly_pow_i64(const std::vector<int64_t>& p, int32_t k) {
    std::vector<int64_t> acc = {1};
    for (int32_t i = 0; i < k; ++i) {
        acc = poly_mul_i64(acc, p);
    }
    return acc;
}

} // namespace

extern "C" {

int32_t sg_simplex_laplacian(int32_t n, int32_t *out) {
    if (n < 2 || !out) return -1;
    for (int32_t j = 0; j < n; ++j) {
        for (int32_t i = 0; i < n; ++i) {
            out[j * n + i] = (i == j) ? (n - 1) : -1;
        }
    }
    return 0;
}

int32_t sg_helmert_basis(int32_t n, double *out) {
    if (n < 2 || !out) return -1;
    std::fill(out, out + static_cast<size_t>(n) * (n - 1), 0.0);
    for (int32_t col = 0; col < n - 1; ++col) {
        int32_t k = col + 1;
        double factor = 1.0 / std::sqrt(static_cast<double>(k) * (k + 1));
        for (int32_t row = 0; row < k; ++row) {
            out[col * n + row] = factor;
        }
        out[col * n + k] = -static_cast<double>(k) * factor;
    }
    return 0;
}

int32_t sg_simplex_spectrum(int32_t n, int32_t *L_out, double *kernel_res,
                            double *helmert_res, int32_t *eigenvalue,
                            int32_t *multiplicity) {
    if (n < 2 || !L_out || !kernel_res || !helmert_res || !eigenvalue || !multiplicity)
        return -1;
    if (sg_simplex_laplacian(n, L_out) != 0) return -1;
    std::vector<double> V(static_cast<size_t>(n) * (n - 1), 0.0);
    if (sg_helmert_basis(n, V.data()) != 0) return -1;

    for (int32_t i = 0; i < n; ++i) {
        double s = 0.0;
        for (int32_t j = 0; j < n; ++j) {
            s += static_cast<double>(L_out[j * n + i]);
        }
        kernel_res[i] = s;
    }
    for (int32_t col = 0; col < n - 1; ++col) {
        for (int32_t i = 0; i < n; ++i) {
            double lv = 0.0;
            for (int32_t j = 0; j < n; ++j) {
                lv += static_cast<double>(L_out[j * n + i]) * V[col * n + j];
            }
            helmert_res[col * n + i] = lv - static_cast<double>(n) * V[col * n + i];
        }
    }
    *eigenvalue = n;
    *multiplicity = n - 1;
    return 0;
}

int32_t sg_hodge_split(int32_t n, const double *x, double *harmonic,
                       double *coexact) {
    if (n < 2 || !x || !harmonic || !coexact) return -1;
    double sum = 0.0;
    for (int32_t i = 0; i < n; ++i) sum += x[i];
    double mean = sum / static_cast<double>(n);
    for (int32_t i = 0; i < n; ++i) {
        harmonic[i] = mean;
        coexact[i] = x[i] - mean;
    }
    return 0;
}

int32_t sg_simplex_betti(int32_t n, int32_t *b0, int32_t *b1, int32_t *edges,
                         int32_t *cut_dim, int32_t *splits_edges) {
    if (n < 2 || !b0 || !b1 || !edges || !cut_dim || !splits_edges) return -1;
    int32_t e = n * (n - 1) / 2;
    int32_t beta1 = e - n + 1;
    int32_t cut = n - 1;
    *b0 = 1;
    *b1 = beta1;
    *edges = e;
    *cut_dim = cut;
    *splits_edges = (beta1 + cut == e) ? 1 : 0;
    return 0;
}

int32_t sg_laplacian_poles(int32_t n, double *poles, int32_t *residue_rank) {
    if (n < 2 || !poles || !residue_rank) return -1;
    poles[0] = 0.0;
    poles[1] = static_cast<double>(n);
    residue_rank[0] = 1;
    residue_rank[1] = n - 1;
    return 0;
}

int32_t sg_ihara_from_spectrum(int32_t n, int32_t *out_len, int64_t *out_coeffs) {
    if (n < 3 || !out_len || !out_coeffs) return -1;
    int64_t d = n - 1;
    int32_t chi = n * (n - 1) / 2 - n;
    std::vector<int64_t> kernel_factor = {1, -d, d - 1};
    std::vector<int64_t> tangent_factor = {1, 1, d - 1};
    std::vector<int64_t> det_poly = kernel_factor;
    for (int32_t i = 0; i < n - 1; ++i) {
        det_poly = poly_mul_i64(det_poly, tangent_factor);
    }
    std::vector<int64_t> cycle_factor = poly_pow_i64({1, 0, -1}, chi);
    std::vector<int64_t> full = poly_mul_i64(cycle_factor, det_poly);
    *out_len = static_cast<int32_t>(full.size());
    for (size_t i = 0; i < full.size(); ++i) {
        out_coeffs[i] = full[i];
    }
    return 0;
}

int32_t sg_sato_tate_moment(int32_t k, int64_t *out) {
    if (k < 0 || !out) return -1;
    if (k % 2 == 1) {
        *out = 0;
        return 0;
    }
    int32_t m = k / 2;
    __int128 c = 1;
    for (int32_t i = 1; i <= m; ++i) {
        c = (c * (m + i)) / i;
    }
    c /= (m + 1);
    *out = static_cast<int64_t>(c);
    return 0;
}

int32_t sg_newton_slopes(int64_t ap, int64_t p, double *slopes_out,
                         int32_t *splits_out) {
    if (p < 2 || !slopes_out || !splits_out) return -1;
    if (mod_pos(ap, p) == 0) {
        slopes_out[0] = 0.5;
        slopes_out[1] = 0.5;
        *splits_out = 0;
    } else {
        slopes_out[0] = 0.0;
        slopes_out[1] = 1.0;
        *splits_out = 1;
    }
    return 0;
}

int32_t sg_ec_point_count(int64_t a, int64_t b, int64_t p, int64_t *out) {
    if (p < 3 || (p % 2 == 0) || !out) return -1;
    int64_t s = 1; // Point at infinity
    for (int64_t x = 0; x < p; ++x) {
        int64_t x2 = static_cast<int64_t>((__int128(x) * x) % p);
        int64_t x3 = static_cast<int64_t>((__int128(x2) * x) % p);
        int64_t ax = static_cast<int64_t>((__int128(mod_pos(a, p)) * x) % p);
        int64_t rhs = mod_pos(x3 + ax + mod_pos(b, p), p);
        s += 1 + legendre_mod(rhs, p);
    }
    *out = s;
    return 0;
}

int32_t sg_fiber_hamiltonian(int32_t d, int32_t n, int32_t m,
                             const double *cotangent, const double *velocity,
                             double *H_out) {
    if (d < 1 || n < 1 || m < 1 || !cotangent || !velocity || !H_out) return -1;
    for (int32_t j = 0; j < m; ++j) {
        for (int32_t i = 0; i < n; ++i) {
            const double *v_ij = velocity + (static_cast<size_t>(j) * n + i) * d;
            double acc = 0.0;
            for (int32_t k = 0; k < d; ++k) {
                acc += cotangent[k] * v_ij[k];
            }
            H_out[j * n + i] = acc;
        }
    }
    return 0;
}

} // extern "C"

/* ==========================================================================
 * Part 2: In-Process libpaper5cat.dylib Loader + Portable C++ Exact Fallback
 * ========================================================================== */

namespace {

struct Paper5Runtime {
    void *handle = nullptr;
    bool loaded = false;
    std::string dylib_path;

    void (*fn_my_hs_init)(void) = nullptr;
    int64_t (*fn_ec_ap)(int64_t, int64_t, int64_t) = nullptr;
    int32_t (*fn_bruhat_tits)(int64_t, int64_t, int64_t, int64_t, int64_t, int64_t*) = nullptr;
    int32_t (*fn_ihara_zeta)(int32_t, int32_t, const int64_t*, int64_t*) = nullptr;
    int64_t (*fn_nilpotent_flow)(int64_t, int64_t, int64_t, int64_t, int64_t*) = nullptr;
    int32_t (*fn_critical_group)(int32_t, int32_t, const int64_t*, int64_t*) = nullptr;
    int64_t (*fn_jacobian_order)(int32_t, int32_t, const int64_t*) = nullptr;
    int32_t (*fn_snf_factors)(int32_t, int32_t, const int64_t*, int64_t*) = nullptr;
    int32_t (*fn_snf_rank)(int32_t, int32_t, const int64_t*) = nullptr;
    int32_t (*fn_homology_profile)(int32_t, const int32_t*, const int64_t*, int32_t, int64_t*) = nullptr;
};

std::once_flag g_paper5_once;
Paper5Runtime g_paper5;

void init_paper5_runtime() {
#if !defined(_WIN32)
    const char *disable = std::getenv("SIMPLEXGAME_DISABLE_PAPER5");
    if (disable && std::string(disable) == "1") return;

    std::vector<std::string> candidates;
    if (const char *env_p = std::getenv("SIMPLEXGAME_PAPER5_DYLIB")) {
        if (*env_p) candidates.emplace_back(env_p);
    }

    for (const auto &path : candidates) {
        void *h = dlopen(path.c_str(), RTLD_LAZY | RTLD_LOCAL);
        if (!h) continue;
        g_paper5.handle = h;
        g_paper5.dylib_path = path;
        g_paper5.fn_my_hs_init = reinterpret_cast<void (*)(void)>(dlsym(h, "my_hs_init"));
        if (g_paper5.fn_my_hs_init) {
            // b2_init.c configures --install-signal-handlers=no -xb0x20000000000
            // so GHC RTS coexists cleanly inside R without signal or heap conflicts.
            g_paper5.fn_my_hs_init();
        }
        g_paper5.fn_ec_ap = reinterpret_cast<int64_t (*)(int64_t, int64_t, int64_t)>(dlsym(h, "c_ec_ap"));
        g_paper5.fn_bruhat_tits = reinterpret_cast<int32_t (*)(int64_t, int64_t, int64_t, int64_t, int64_t, int64_t*)>(dlsym(h, "c_bruhat_tits"));
        g_paper5.fn_ihara_zeta = reinterpret_cast<int32_t (*)(int32_t, int32_t, const int64_t*, int64_t*)>(dlsym(h, "c_ihara_zeta"));
        g_paper5.fn_nilpotent_flow = reinterpret_cast<int64_t (*)(int64_t, int64_t, int64_t, int64_t, int64_t*)>(dlsym(h, "c_paper5_nilpotent_flow"));
        g_paper5.fn_critical_group = reinterpret_cast<int32_t (*)(int32_t, int32_t, const int64_t*, int64_t*)>(dlsym(h, "c_critical_group"));
        g_paper5.fn_jacobian_order = reinterpret_cast<int64_t (*)(int32_t, int32_t, const int64_t*)>(dlsym(h, "c_jacobian_order"));
        g_paper5.fn_snf_factors = reinterpret_cast<int32_t (*)(int32_t, int32_t, const int64_t*, int64_t*)>(dlsym(h, "c_snf_invariant_factors"));
        g_paper5.fn_snf_rank = reinterpret_cast<int32_t (*)(int32_t, int32_t, const int64_t*)>(dlsym(h, "c_snf_rank"));
        g_paper5.fn_homology_profile = reinterpret_cast<int32_t (*)(int32_t, const int32_t*, const int64_t*, int32_t, int64_t*)>(dlsym(h, "c_homology_profile"));
        g_paper5.loaded = (g_paper5.fn_ec_ap != nullptr);
        break;
    }
#endif
}

const Paper5Runtime& get_paper5() {
    std::call_once(g_paper5_once, init_paper5_runtime);
    return g_paper5;
}

int64_t padic_val_i64(int64_t p, int64_t n) {
    n = std::llabs(n);
    if (n == 0 || p < 2) return 0;
    int64_t v = 0;
    while (n % p == 0) {
        n /= p;
        ++v;
    }
    return v;
}

/* ==========================================================================
 * Exact Arbitrary-Precision Sandpile / Integer SNF Engine (BigUInt +
 * Bareiss + Determinantal Minor Split + Local Chain-Ring Z/p^{E+1} Pivoting)
 * ========================================================================== */

struct BigUInt {
    static constexpr uint64_t BASE = 1000000000ULL;
    std::vector<uint32_t> d; // little-endian base 10^9

    void trim() {
        while (!d.empty() && d.back() == 0) d.pop_back();
    }
    bool is_zero() const { return d.empty(); }
    bool is_one() const { return d.size() == 1 && d[0] == 1; }
    bool is_even() const { return d.empty() || ((d[0] & 1u) == 0u); }

    static BigUInt zero() { return BigUInt{}; }
    static BigUInt from_u64(uint64_t v) {
        BigUInt x;
        while (v > 0) {
            x.d.push_back(static_cast<uint32_t>(v % BASE));
            v /= BASE;
        }
        return x;
    }

    bool fits_u64() const {
        if (d.size() > 3) return false;
        __uint128_t acc = 0;
        for (std::ptrdiff_t i = static_cast<std::ptrdiff_t>(d.size()) - 1; i >= 0; --i) {
            acc = acc * BASE + d[i];
        }
        return acc <= static_cast<__uint128_t>(UINT64_MAX);
    }
    uint64_t to_u64() const {
        uint64_t acc = 0;
        for (std::ptrdiff_t i = static_cast<std::ptrdiff_t>(d.size()) - 1; i >= 0; --i) {
            acc = acc * BASE + d[i];
        }
        return acc;
    }
    bool fits_i64() const {
        return fits_u64() && to_u64() <= static_cast<uint64_t>(INT64_MAX);
    }
    bool fits_i32() const {
        return fits_u64() && to_u64() <= static_cast<uint64_t>(INT_MAX);
    }

    static int cmp(const BigUInt& a, const BigUInt& b) {
        if (a.d.size() != b.d.size()) return a.d.size() < b.d.size() ? -1 : 1;
        for (std::ptrdiff_t i = static_cast<std::ptrdiff_t>(a.d.size()) - 1; i >= 0; --i) {
            if (a.d[i] != b.d[i]) return a.d[i] < b.d[i] ? -1 : 1;
        }
        return 0;
    }

    static BigUInt add(const BigUInt& a, const BigUInt& b) {
        BigUInt out;
        size_t n = std::max(a.d.size(), b.d.size());
        out.d.resize(n, 0);
        uint64_t carry = 0;
        for (size_t i = 0; i < n; ++i) {
            uint64_t s = carry + (i < a.d.size() ? a.d[i] : 0ULL) + (i < b.d.size() ? b.d[i] : 0ULL);
            out.d[i] = static_cast<uint32_t>(s % BASE);
            carry = s / BASE;
        }
        if (carry) out.d.push_back(static_cast<uint32_t>(carry));
        return out;
    }

    // Assumes a >= b
    static BigUInt sub(const BigUInt& a, const BigUInt& b) {
        BigUInt out;
        out.d.resize(a.d.size(), 0);
        int64_t borrow = 0;
        for (size_t i = 0; i < a.d.size(); ++i) {
            int64_t cur = static_cast<int64_t>(a.d[i]) - (i < b.d.size() ? static_cast<int64_t>(b.d[i]) : 0LL) - borrow;
            if (cur < 0) {
                cur += static_cast<int64_t>(BASE);
                borrow = 1;
            } else {
                borrow = 0;
            }
            out.d[i] = static_cast<uint32_t>(cur);
        }
        out.trim();
        return out;
    }

    static BigUInt mul_u64(const BigUInt& a, uint64_t m) {
        if (a.is_zero() || m == 0) return zero();
        if (m >= BASE) return mul(a, from_u64(m));
        BigUInt out;
        out.d.resize(a.d.size(), 0);
        uint64_t carry = 0;
        for (size_t i = 0; i < a.d.size(); ++i) {
            uint64_t p = static_cast<uint64_t>(a.d[i]) * m + carry;
            out.d[i] = static_cast<uint32_t>(p % BASE);
            carry = p / BASE;
        }
        while (carry > 0) {
            out.d.push_back(static_cast<uint32_t>(carry % BASE));
            carry /= BASE;
        }
        return out;
    }

    static BigUInt mul(const BigUInt& a, const BigUInt& b) {
        if (a.is_zero() || b.is_zero()) return zero();
        BigUInt out;
        out.d.assign(a.d.size() + b.d.size(), 0);
        for (size_t i = 0; i < a.d.size(); ++i) {
            uint64_t carry = 0;
            uint64_t ai = a.d[i];
            for (size_t j = 0; j < b.d.size(); ++j) {
                uint64_t cur = out.d[i + j] + ai * static_cast<uint64_t>(b.d[j]) + carry;
                out.d[i + j] = static_cast<uint32_t>(cur % BASE);
                carry = cur / BASE;
            }
            size_t k = i + b.d.size();
            while (carry > 0) {
                uint64_t cur = out.d[k] + carry;
                out.d[k] = static_cast<uint32_t>(cur % BASE);
                carry = cur / BASE;
                ++k;
            }
        }
        out.trim();
        return out;
    }

    static std::pair<BigUInt, uint64_t> divmod_u64(const BigUInt& a, uint64_t b) {
        BigUInt q;
        q.d.resize(a.d.size(), 0);
        __uint128_t rem = 0;
        for (std::ptrdiff_t i = static_cast<std::ptrdiff_t>(a.d.size()) - 1; i >= 0; --i) {
            __uint128_t cur = rem * BASE + a.d[i];
            q.d[i] = static_cast<uint32_t>(cur / b);
            rem = cur % b;
        }
        q.trim();
        return {q, static_cast<uint64_t>(rem)};
    }

    // Knuth Algorithm D over base 10^9
    static std::pair<BigUInt, BigUInt> divmod(const BigUInt& a, const BigUInt& b) {
        int c = cmp(a, b);
        if (c < 0) return {zero(), a};
        if (c == 0) return {from_u64(1), zero()};
        if (b.d.size() == 1) {
            auto [q, r] = divmod_u64(a, b.d[0]);
            return {q, from_u64(r)};
        }
        uint64_t norm = BASE / (static_cast<uint64_t>(b.d.back()) + 1ULL);
        BigUInt an = (norm == 1ULL) ? a : mul_u64(a, norm);
        BigUInt bn = (norm == 1ULL) ? b : mul_u64(b, norm);
        size_t k = bn.d.size();
        BigUInt q;
        q.d.assign(an.d.size(), 0);
        BigUInt r;
        for (std::ptrdiff_t i = static_cast<std::ptrdiff_t>(an.d.size()) - 1; i >= 0; --i) {
            if (!r.is_zero() || an.d[i] != 0) {
                r.d.insert(r.d.begin(), an.d[i]);
                r.trim();
            }
            if (cmp(r, bn) < 0) {
                q.d[i] = 0;
                continue;
            }
            uint64_t r_hi = (k < r.d.size()) ? r.d[k] : 0ULL;
            uint64_t r_lo = (k - 1 < r.d.size()) ? r.d[k - 1] : 0ULL;
            uint64_t r_top = r_hi * BASE + r_lo;
            uint64_t qhat = std::min<uint64_t>(BASE - 1ULL, r_top / bn.d[k - 1]);
            BigUInt prod = mul_u64(bn, qhat);
            while (cmp(r, prod) < 0) {
                --qhat;
                prod = sub(prod, bn);
            }
            r = sub(r, prod);
            q.d[i] = static_cast<uint32_t>(qhat);
        }
        q.trim();
        BigUInt rem = (norm == 1ULL) ? r : divmod_u64(r, norm).first;
        return {q, rem};
    }

    static BigUInt gcd(BigUInt a, BigUInt b) {
        while (!b.is_zero()) {
            BigUInt r = divmod(a, b).second;
            a = std::move(b);
            b = std::move(r);
        }
        return a;
    }

    static BigUInt pow_int(BigUInt base, int exp) {
        BigUInt res = from_u64(1);
        while (exp > 0) {
            if (exp & 1) res = mul(res, base);
            exp >>= 1;
            if (exp > 0) base = mul(base, base);
        }
        return res;
    }

    static BigUInt mod_mul(const BigUInt& a, const BigUInt& b, const BigUInt& m) {
        return divmod(mul(a, b), m).second;
    }

    static BigUInt mod_pow(BigUInt base, BigUInt exp, const BigUInt& m) {
        BigUInt res = from_u64(1);
        base = divmod(base, m).second;
        while (!exp.is_zero()) {
            if (!exp.is_even()) res = mod_mul(res, base, m);
            exp = divmod_u64(exp, 2).first;
            if (!exp.is_zero()) base = mod_mul(base, base, m);
        }
        return res;
    }

    std::string to_string() const {
        if (d.empty()) return "0";
        std::string s = std::to_string(d.back());
        char buf[16];
        for (std::ptrdiff_t i = static_cast<std::ptrdiff_t>(d.size()) - 2; i >= 0; --i) {
            std::snprintf(buf, sizeof(buf), "%09u", d[i]);
            s += buf;
        }
        return s;
    }

    double log2_val() const {
        if (d.empty()) return 0.0;
        size_t k = d.size();
        double head = static_cast<double>(d[k - 1]);
        size_t used = 1;
        if (k >= 2) { head = head * 1e9 + static_cast<double>(d[k - 2]); used = 2; }
        if (k >= 3) { head = head * 1e9 + static_cast<double>(d[k - 3]); used = 3; }
        size_t rem_limbs = k - used;
        return std::log2(head) + static_cast<double>(rem_limbs) * std::log2(1e9);
    }

    double to_double() const {
        if (d.empty()) return 0.0;
        double acc = 0.0;
        for (std::ptrdiff_t i = static_cast<std::ptrdiff_t>(d.size()) - 1; i >= 0; --i) {
            acc = acc * 1e9 + static_cast<double>(d[i]);
        }
        return acc;
    }
};

struct BigInt {
    int sign = 0; // -1, 0, +1
    BigUInt mag;

    void normalize() {
        mag.trim();
        if (mag.is_zero()) sign = 0;
    }
    bool is_zero() const { return sign == 0 || mag.is_zero(); }

    static BigInt zero() { return BigInt{0, BigUInt::zero()}; }
    static BigInt from_i64(int64_t v) {
        if (v == 0) return zero();
        uint64_t u = (v < 0) ? (static_cast<uint64_t>(-(v + 1)) + 1ULL) : static_cast<uint64_t>(v);
        return BigInt{v < 0 ? -1 : 1, BigUInt::from_u64(u)};
    }
    static BigInt from_uint(const BigUInt& u, int s = 1) {
        if (u.is_zero() || s == 0) return zero();
        return BigInt{s < 0 ? -1 : 1, u};
    }

    static BigInt neg(BigInt a) {
        if (!a.is_zero()) a.sign = -a.sign;
        return a;
    }

    static BigInt add(const BigInt& a, const BigInt& b) {
        if (a.is_zero()) return b;
        if (b.is_zero()) return a;
        if (a.sign == b.sign) return BigInt{a.sign, BigUInt::add(a.mag, b.mag)};
        int c = BigUInt::cmp(a.mag, b.mag);
        if (c == 0) return zero();
        if (c > 0) return BigInt{a.sign, BigUInt::sub(a.mag, b.mag)};
        return BigInt{b.sign, BigUInt::sub(b.mag, a.mag)};
    }

    static BigInt sub(const BigInt& a, const BigInt& b) {
        return add(a, neg(b));
    }

    static BigInt mul(const BigInt& a, const BigInt& b) {
        if (a.is_zero() || b.is_zero()) return zero();
        return BigInt{a.sign * b.sign, BigUInt::mul(a.mag, b.mag)};
    }

    static BigInt div_exact(const BigInt& a, const BigInt& b) {
        if (a.is_zero()) return zero();
        auto [q, r] = BigUInt::divmod(a.mag, b.mag);
        (void)r;
        return from_uint(q, a.sign * b.sign);
    }

    static std::pair<BigInt, BigInt> divmod_trunc(const BigInt& a, const BigInt& b) {
        if (a.is_zero()) return {zero(), zero()};
        auto [q, r] = BigUInt::divmod(a.mag, b.mag);
        return {from_uint(q, a.sign * b.sign), from_uint(r, a.sign)};
    }
};

// Portable exact Smith Normal Form over arbitrary-precision BigInt.
int32_t portable_snf_big(int32_t rows, int32_t cols, const int64_t *mat,
                         std::vector<BigUInt>& factors_out, int32_t *rank_out) {
    factors_out.clear();
    if (rows < 0 || cols < 0) return -1;
    std::vector<BigInt> A(static_cast<size_t>(rows) * cols);
    for (int32_t i = 0; i < rows * cols; ++i) A[i] = BigInt::from_i64(mat[i]);
    auto at = [&](int32_t r, int32_t c) -> BigInt& { return A[static_cast<size_t>(r) * cols + c]; };

    int32_t piv = 0;
    int32_t lim = std::min(rows, cols);
    while (piv < lim) {
        int32_t best_r = -1, best_c = -1;
        BigUInt best_v;
        for (int32_t r = piv; r < rows; ++r) {
            for (int32_t c = piv; c < cols; ++c) {
                if (!at(r, c).is_zero() && (best_r < 0 || BigUInt::cmp(at(r, c).mag, best_v) < 0)) {
                    best_v = at(r, c).mag;
                    best_r = r;
                    best_c = c;
                    if (best_v.is_one()) break;
                }
            }
            if (best_r >= 0 && best_v.is_one()) break;
        }
        if (best_r < 0) break;

        if (best_r != piv) {
            for (int32_t c = piv; c < cols; ++c) std::swap(at(piv, c), at(best_r, c));
        }
        if (best_c != piv) {
            for (int32_t r = piv; r < rows; ++r) std::swap(at(r, piv), at(r, best_c));
        }

        if (at(piv, piv).mag.is_one()) {
            if (at(piv, piv).sign < 0) {
                for (int32_t c = piv; c < cols; ++c) at(piv, c) = BigInt::neg(at(piv, c));
            }
            for (int32_t r = piv + 1; r < rows; ++r) {
                if (!at(r, piv).is_zero()) {
                    BigInt q = at(r, piv);
                    at(r, piv) = BigInt::zero();
                    for (int32_t c = piv + 1; c < cols; ++c) {
                        if (!at(piv, c).is_zero()) {
                            at(r, c) = BigInt::sub(at(r, c), BigInt::mul(q, at(piv, c)));
                        }
                    }
                }
            }
            for (int32_t c = piv + 1; c < cols; ++c) at(piv, c) = BigInt::zero();
            ++piv;
            continue;
        }

        bool changed = false;
        for (int32_t r = piv + 1; r < rows; ++r) {
            if (!at(r, piv).is_zero()) {
                auto [q, rem] = BigInt::divmod_trunc(at(r, piv), at(piv, piv));
                for (int32_t c = piv; c < cols; ++c) {
                    at(r, c) = BigInt::sub(at(r, c), BigInt::mul(q, at(piv, c)));
                }
                if (!rem.is_zero()) changed = true;
            }
        }
        for (int32_t c = piv + 1; c < cols; ++c) {
            if (!at(piv, c).is_zero()) {
                auto [q, rem] = BigInt::divmod_trunc(at(piv, c), at(piv, piv));
                for (int32_t r = piv; r < rows; ++r) {
                    at(r, c) = BigInt::sub(at(r, c), BigInt::mul(q, at(r, piv)));
                }
                if (!rem.is_zero()) changed = true;
            }
        }
        if (changed) continue;

        const BigUInt& pmag = at(piv, piv).mag;
        bool divisible = true;
        for (int32_t r = piv + 1; r < rows && divisible; ++r) {
            for (int32_t c = piv + 1; c < cols; ++c) {
                if (!at(r, c).is_zero() && !BigUInt::divmod(at(r, c).mag, pmag).second.is_zero()) {
                    for (int32_t k = piv; k < cols; ++k) at(piv, k) = BigInt::add(at(piv, k), at(r, k));
                    divisible = false;
                    break;
                }
            }
        }
        if (!divisible) continue;

        if (at(piv, piv).sign < 0) {
            for (int32_t c = piv; c < cols; ++c) at(piv, c) = BigInt::neg(at(piv, c));
        }
        ++piv;
    }
    if (rank_out) *rank_out = piv;
    factors_out.reserve(piv);
    for (int32_t i = 0; i < piv; ++i) {
        factors_out.push_back(at(i, i).mag);
    }
    std::sort(factors_out.begin(), factors_out.end(), [](const BigUInt& a, const BigUInt& b) {
        return BigUInt::cmp(a, b) < 0;
    });
    return piv;
}

// Portable int64 C ABI wrapper: returns -2 if any invariant factor overflows int64.
int32_t portable_snf(int32_t rows, int32_t cols, const int64_t *mat,
                     int64_t *factors_out, int32_t *rank_out) {
    std::vector<BigUInt> fac;
    int32_t r = 0;
    int32_t rc = portable_snf_big(rows, cols, mat, fac, &r);
    if (rc < 0) return rc;
    if (rank_out) *rank_out = r;
    for (const auto& d : fac) {
        if (!d.fits_i64()) return -2;
    }
    if (factors_out) {
        for (int32_t i = 0; i < r; ++i) {
            factors_out[i] = static_cast<int64_t>(fac[i].to_u64());
        }
    }
    return r;
}

// Modular inverse u^{-1} mod m (gcd(u, m) == 1) via extended Euclidean algorithm.
BigUInt mod_inv_big(const BigUInt& u, const BigUInt& m) {
    BigInt t = BigInt::zero();
    BigInt new_t = BigInt::from_i64(1);
    BigUInt r = m;
    BigUInt new_r = BigUInt::divmod(u, m).second;
    while (!new_r.is_zero()) {
        auto [q, rem] = BigUInt::divmod(r, new_r);
        BigInt next_t = BigInt::sub(t, BigInt::mul(BigInt::from_uint(q, 1), new_t));
        t = std::move(new_t);
        new_t = std::move(next_t);
        r = std::move(new_r);
        new_r = std::move(rem);
    }
    BigUInt mag_mod = BigUInt::divmod(t.mag, m).second;
    if (t.sign < 0 && !mag_mod.is_zero()) {
        return BigUInt::sub(m, mag_mod);
    }
    return mag_mod;
}

uint64_t mod_inv_u64(uint64_t u, uint64_t m) {
    int64_t t = 0, new_t = 1;
    uint64_t r = m, new_r = u % m;
    while (new_r != 0) {
        uint64_t q = r / new_r;
        int64_t next_t = t - static_cast<int64_t>(q) * new_t;
        t = new_t;
        new_t = next_t;
        uint64_t next_r = r - q * new_r;
        r = new_r;
        new_r = next_r;
    }
    if (t < 0) t += static_cast<int64_t>(m);
    return static_cast<uint64_t>(t);
}

bool is_probable_prime_big(const BigUInt& n) {
    if (n.fits_u64()) {
        uint64_t x = n.to_u64();
        if (x < 2) return false;
        for (uint64_t p : {2ULL, 3ULL, 5ULL, 7ULL, 11ULL, 13ULL, 17ULL, 19ULL, 23ULL, 29ULL, 31ULL, 37ULL}) {
            if (x == p) return true;
            if (x % p == 0) return false;
        }
        uint64_t d = x - 1;
        int s = 0;
        while ((d & 1ULL) == 0) { d >>= 1; ++s; }
        auto powm = [](uint64_t a, uint64_t e, uint64_t m) {
            uint64_t res = 1;
            a %= m;
            while (e > 0) {
                if (e & 1ULL) res = static_cast<uint64_t>((__uint128_t(res) * a) % m);
                a = static_cast<uint64_t>((__uint128_t(a) * a) % m);
                e >>= 1;
            }
            return res;
        };
        for (uint64_t a : {2ULL, 325ULL, 9375ULL, 28178ULL, 450775ULL, 9780504ULL, 1795265022ULL}) {
            if (a % x == 0) continue;
            uint64_t v = powm(a, d, x);
            if (v == 1 || v == x - 1) continue;
            bool comp = true;
            for (int r = 1; r < s; ++r) {
                v = static_cast<uint64_t>((__uint128_t(v) * v) % x);
                if (v == x - 1) { comp = false; break; }
            }
            if (comp) return false;
        }
        return true;
    }
    if (n.is_even()) return false;
    BigUInt n_minus_1 = BigUInt::sub(n, BigUInt::from_u64(1));
    BigUInt d = n_minus_1;
    int s = 0;
    while (d.is_even()) {
        d = BigUInt::divmod_u64(d, 2).first;
        ++s;
    }
    for (uint64_t a : {2ULL, 3ULL, 5ULL, 7ULL, 11ULL, 13ULL, 17ULL, 19ULL, 23ULL, 29ULL, 31ULL, 37ULL}) {
        BigUInt v = BigUInt::mod_pow(BigUInt::from_u64(a), d, n);
        if (v.is_one() || BigUInt::cmp(v, n_minus_1) == 0) continue;
        bool comp = true;
        for (int r = 1; r < s; ++r) {
            v = BigUInt::mod_mul(v, v, n);
            if (BigUInt::cmp(v, n_minus_1) == 0) { comp = false; break; }
        }
        if (comp) return false;
    }
    return true;
}

bool exact_isqrt_big(const BigUInt& n, BigUInt& root_out) {
    if (n.is_zero() || n.is_one()) { root_out = n; return true; }
    // Newton's method for integer sqrt
    BigUInt x = BigUInt::from_u64(1);
    x.d.assign((n.d.size() + 1) / 2 + 1, 0);
    x.d.back() = 1;
    while (true) {
        BigUInt q = BigUInt::divmod(n, x).first;
        BigUInt nx = BigUInt::divmod_u64(BigUInt::add(x, q), 2).first;
        if (BigUInt::cmp(nx, x) >= 0) break;
        x = std::move(nx);
    }
    if (BigUInt::cmp(BigUInt::mul(x, x), n) == 0) {
        root_out = x;
        return true;
    }
    return false;
}

bool exact_iroot_big(const BigUInt& n, int k, BigUInt& root_out) {
    if (k == 2) return exact_isqrt_big(n, root_out);
    if (n.is_zero() || n.is_one()) { root_out = n; return true; }
    size_t max_limbs = (n.d.size() + static_cast<size_t>(k) - 1) / static_cast<size_t>(k);
    BigUInt lo = BigUInt::from_u64(2);
    BigUInt hi;
    hi.d.assign(max_limbs + 1, 0);
    hi.d.back() = 1;
    while (BigUInt::cmp(lo, hi) <= 0) {
        BigUInt mid = BigUInt::divmod_u64(BigUInt::add(lo, hi), 2).first;
        BigUInt pw = BigUInt::pow_int(mid, k);
        int c = BigUInt::cmp(pw, n);
        if (c == 0) {
            root_out = std::move(mid);
            return true;
        }
        if (c < 0) {
            lo = BigUInt::add(mid, BigUInt::from_u64(1));
        } else {
            hi = BigUInt::sub(mid, BigUInt::from_u64(1));
        }
    }
    return false;
}

BigUInt pollard_rho_big(const BigUInt& n) {
    if (n.is_even()) return BigUInt::from_u64(2);
    // Check exact k-th roots so pure prime powers P^k (e.g. P^2, P^3, P^5 for >64-bit P)
    // split immediately in O((bits/k)^2) instead of stalling Pollard-rho.
    int max_k = static_cast<int>(n.log2_val() / 9.0) + 2;
    for (int k = 2; k <= max_k; ++k) {
        bool k_prime = true;
        for (int f = 2; f * f <= k; ++f) {
            if (k % f == 0) { k_prime = false; break; }
        }
        if (!k_prime) continue;
        BigUInt rt;
        if (exact_iroot_big(n, k, rt)) return rt;
    }
    for (uint64_t c_val = 1; ; ++c_val) {
        BigUInt c = BigUInt::from_u64(c_val);
        BigUInt x = BigUInt::from_u64(2);
        BigUInt y = x;
        BigUInt d = BigUInt::from_u64(1);
        while (d.is_one()) {
            x = BigUInt::divmod(BigUInt::add(BigUInt::mul(x, x), c), n).second;
            y = BigUInt::divmod(BigUInt::add(BigUInt::mul(y, y), c), n).second;
            y = BigUInt::divmod(BigUInt::add(BigUInt::mul(y, y), c), n).second;
            BigUInt diff = (BigUInt::cmp(x, y) >= 0) ? BigUInt::sub(x, y) : BigUInt::sub(y, x);
            d = BigUInt::gcd(diff, n);
        }
        if (BigUInt::cmp(d, n) != 0) return d;
    }
}

void factor_distinct_primes_big(BigUInt n, std::vector<BigUInt>& out) {
    if (n.is_zero() || n.is_one()) return;
    for (uint64_t p = 2; p <= 1009ULL && !n.is_one(); p += (p == 2 ? 1 : 2)) {
        auto [q0, r0] = BigUInt::divmod_u64(n, p);
        if (r0 != 0) continue;
        out.push_back(BigUInt::from_u64(p));
        n = std::move(q0);
        while (true) {
            auto [q, r] = BigUInt::divmod_u64(n, p);
            if (r != 0) break;
            n = std::move(q);
        }
    }
    if (n.is_zero() || n.is_one()) return;
    if (is_probable_prime_big(n)) {
        out.push_back(n);
        return;
    }
    BigUInt d = pollard_rho_big(n);
    while (!n.is_zero() && BigUInt::divmod(n, d).second.is_zero()) {
        n = BigUInt::divmod(n, d).first;
    }
    factor_distinct_primes_big(d, out);
    factor_distinct_primes_big(n, out);
}

// Fraction-free Bareiss determinant |det(A)| plus an exact (m-1)x(m-1) minor.
BigUInt bareiss_det_and_minor(int32_t m, const std::vector<int64_t>& A, BigUInt& minor_m1_out) {
    minor_m1_out = BigUInt::zero();
    if (m <= 0) return BigUInt::from_u64(1);
    if (m == 1) {
        minor_m1_out = BigUInt::from_u64(1);
        return BigInt::from_i64(A[0]).mag;
    }
    std::vector<BigInt> M(static_cast<size_t>(m) * m);
    for (size_t i = 0; i < M.size(); ++i) M[i] = BigInt::from_i64(A[i]);
    auto at = [&](int32_t r, int32_t c) -> BigInt& { return M[static_cast<size_t>(r) * m + c]; };

    BigInt prev_piv = BigInt::from_i64(1);
    for (int32_t k = 0; k < m - 1; ++k) {
        if (at(k, k).is_zero()) {
            int32_t swap_r = -1;
            for (int32_t r = k + 1; r < m; ++r) {
                if (!at(r, k).is_zero()) { swap_r = r; break; }
            }
            if (swap_r < 0) return BigUInt::zero();
            for (int32_t c = k; c < m; ++c) std::swap(at(k, c), at(swap_r, c));
        }
        if (k == m - 2) {
            minor_m1_out = at(k, k).mag; // exact (m-1)x(m-1) principal minor of row-permuted A
        }
        for (int32_t i = k + 1; i < m; ++i) {
            for (int32_t j = k + 1; j < m; ++j) {
                BigInt num = BigInt::sub(BigInt::mul(at(k, k), at(i, j)),
                                         BigInt::mul(at(i, k), at(k, j)));
                at(i, j) = BigInt::div_exact(num, prev_piv);
            }
        }
        prev_piv = at(k, k);
    }
    return at(m - 1, m - 1).mag;
}

// One-pass minimum-valuation complete pivoting over local chain ring Z/p^{E+1}.
std::vector<int> local_ring_snf_exponents(int32_t m, const std::vector<int64_t>& A_in,
                                          const BigUInt& p, int E) {
    BigUInt mod_big = BigUInt::pow_int(p, E + 1);
    std::vector<int> exps;
    exps.reserve(m);

    if (mod_big.fits_u64() && mod_big.to_u64() <= (1ULL << 62)) {
        uint64_t p64 = p.to_u64();
        uint64_t m64 = mod_big.to_u64();
        std::vector<uint64_t> M(static_cast<size_t>(m) * m, 0);
        for (size_t i = 0; i < M.size(); ++i) {
            int64_t r = A_in[i] % static_cast<int64_t>(m64);
            if (r < 0) r += static_cast<int64_t>(m64);
            M[i] = static_cast<uint64_t>(r);
        }
        auto at = [&](int32_t r, int32_t c) -> uint64_t& { return M[static_cast<size_t>(r) * m + c]; };
        auto val_unit = [&](uint64_t x) -> std::pair<int, uint64_t> {
            if (x == 0) return {E + 1, 0ULL};
            int e = 0;
            while (e <= E && x % p64 == 0) { x /= p64; ++e; }
            return {e, x};
        };

        for (int32_t k = 0; k < m; ++k) {
            int best_e = E + 2;
            int32_t best_r = k, best_c = k;
            for (int32_t r = k; r < m; ++r) {
                for (int32_t c = k; c < m; ++c) {
                    auto [ev, u] = val_unit(at(r, c));
                    (void)u;
                    if (ev < best_e) {
                        best_e = ev;
                        best_r = r;
                        best_c = c;
                        if (ev == 0) break;
                    }
                }
                if (best_e == 0) break;
            }
            if (best_e >= E + 1) {
                exps.push_back(E + 1);
                continue;
            }
            if (best_r != k) {
                for (int32_t c = k; c < m; ++c) std::swap(at(k, c), at(best_r, c));
            }
            if (best_c != k) {
                for (int32_t r = k; r < m; ++r) std::swap(at(r, k), at(r, best_c));
            }
            exps.push_back(best_e);
            auto [ev, unit] = val_unit(at(k, k));
            uint64_t u_inv = mod_inv_u64(unit, m64);
            for (int32_t c = k; c < m; ++c) {
                at(k, c) = static_cast<uint64_t>((__uint128_t(at(k, c)) * u_inv) % m64);
            }
            uint64_t pk = 1;
            for (int i = 0; i < ev; ++i) pk *= p64;
            for (int32_t r = k + 1; r < m; ++r) {
                if (at(r, k) == 0) continue;
                uint64_t q = at(r, k) / pk;
                uint64_t neg_q = (m64 - (q % m64)) % m64;
                for (int32_t c = k; c < m; ++c) {
                    at(r, c) = static_cast<uint64_t>((at(r, c) + (__uint128_t(neg_q) * at(k, c)) % m64) % m64);
                }
            }
        }
        std::sort(exps.begin(), exps.end());
        return exps;
    }

    // Arbitrary-precision BigUInt fallback when p^{E+1} > 2^62
    std::vector<BigUInt> M(static_cast<size_t>(m) * m);
    for (size_t i = 0; i < M.size(); ++i) {
        BigInt bi = BigInt::from_i64(A_in[i]);
        BigUInt rem = BigUInt::divmod(bi.mag, mod_big).second;
        M[i] = (bi.sign < 0 && !rem.is_zero()) ? BigUInt::sub(mod_big, rem) : rem;
    }
    auto at = [&](int32_t r, int32_t c) -> BigUInt& { return M[static_cast<size_t>(r) * m + c]; };
    auto val_unit = [&](BigUInt x) -> std::pair<int, BigUInt> {
        if (x.is_zero()) return {E + 1, BigUInt::zero()};
        int e = 0;
        while (e <= E) {
            auto [q, rem] = BigUInt::divmod(x, p);
            if (!rem.is_zero()) break;
            x = std::move(q);
            ++e;
        }
        return {e, x};
    };

    for (int32_t k = 0; k < m; ++k) {
        int best_e = E + 2;
        int32_t best_r = k, best_c = k;
        for (int32_t r = k; r < m; ++r) {
            for (int32_t c = k; c < m; ++c) {
                auto [ev, u] = val_unit(at(r, c));
                (void)u;
                if (ev < best_e) {
                    best_e = ev;
                    best_r = r;
                    best_c = c;
                    if (ev == 0) break;
                }
            }
            if (best_e == 0) break;
        }
        if (best_e >= E + 1) {
            exps.push_back(E + 1);
            continue;
        }
        if (best_r != k) {
            for (int32_t c = k; c < m; ++c) std::swap(at(k, c), at(best_r, c));
        }
        if (best_c != k) {
            for (int32_t r = k; r < m; ++r) std::swap(at(r, k), at(r, best_c));
        }
        exps.push_back(best_e);
        auto [ev, unit] = val_unit(at(k, k));
        BigUInt u_inv = mod_inv_big(unit, mod_big);
        for (int32_t c = k; c < m; ++c) {
            at(k, c) = BigUInt::mod_mul(at(k, c), u_inv, mod_big);
        }
        BigUInt pk = BigUInt::pow_int(p, ev);
        for (int32_t r = k + 1; r < m; ++r) {
            if (at(r, k).is_zero()) continue;
            BigUInt q = BigUInt::divmod(at(r, k), pk).first;
            BigUInt q_mod = BigUInt::divmod(q, mod_big).second;
            BigUInt neg_q = q_mod.is_zero() ? BigUInt::zero() : BigUInt::sub(mod_big, q_mod);
            for (int32_t c = k; c < m; ++c) {
                BigUInt prod = BigUInt::mod_mul(neg_q, at(k, c), mod_big);
                at(r, c) = BigUInt::divmod(BigUInt::add(at(r, c), prod), mod_big).second;
            }
        }
    }
    std::sort(exps.begin(), exps.end());
    return exps;
}

struct ExactCriticalGroupResult {
    bool valid = true;
    BigUInt jacobian_order;
    std::vector<BigUInt> invariant_factors; // strictly > 1, ascending d_1 | d_2 | ...
    double torsion_bits = 0.0;
    int two_torsion_rank = 0;
};

// Solves exact nonsingular m x m integer block SNF (det > 0), appending d_i > 1 to factors_out.
BigUInt solve_nonsingular_snf_block(int32_t m, const std::vector<int64_t>& Lred,
                                    std::vector<BigUInt>& factors_out) {
    if (m <= 0) return BigUInt::from_u64(1);
    if (m == 1) {
        BigUInt d = BigInt::from_i64(Lred[0]).mag;
        if (!d.is_zero() && !d.is_one()) factors_out.push_back(d);
        return d;
    }

    BigUInt minor_m1;
    BigUInt det = bareiss_det_and_minor(m, Lred, minor_m1);
    if (det.is_zero() || det.is_one()) return det;

    // Any prime p not dividing minor_gcd cannot divide Delta_{m-1} = prod_{i=1}^{m-1} d_i,
    // so its entire p-part sits in d_m without requiring matrix elimination or factoring.
    BigUInt minor_gcd = BigUInt::gcd(det, minor_m1);
    std::vector<BigUInt> all_d(m, BigUInt::from_u64(1));

    BigUInt rem = det;
    auto process_prime = [&](const BigUInt& p, int E) {
        if (E == 1 || BigUInt::gcd(p, minor_gcd).is_one()) {
            all_d[m - 1] = BigUInt::mul(all_d[m - 1], BigUInt::pow_int(p, E));
        } else {
            std::vector<int> exps = local_ring_snf_exponents(m, Lred, p, E);
            for (int32_t k = 0; k < m; ++k) {
                if (exps[k] > 0) {
                    all_d[k] = BigUInt::mul(all_d[k], BigUInt::pow_int(p, exps[k]));
                }
            }
        }
    };

    // 1. Small primes <= 100000 via fast single-limb division
    for (uint64_t p = 2; p <= 100000ULL && !rem.is_one(); p += (p == 2 ? 1 : 2)) {
        auto [q0, r0] = BigUInt::divmod_u64(rem, p);
        if (r0 != 0) continue;
        int E = 1;
        rem = std::move(q0);
        while (true) {
            auto [q, r] = BigUInt::divmod_u64(rem, p);
            if (r != 0) break;
            rem = std::move(q);
            ++E;
        }
        process_prime(BigUInt::from_u64(p), E);
    }

    // 2. Remaining cofactor > 100000: peel off C_top coprime to minor_gcd directly into d_m
    if (!rem.is_one()) {
        BigUInt C_shared = BigUInt::from_u64(1);
        BigUInt C_top = rem;
        while (true) {
            BigUInt g = BigUInt::gcd(C_top, minor_gcd);
            if (g.is_one()) break;
            C_top = BigUInt::divmod(C_top, g).first;
            C_shared = BigUInt::mul(C_shared, g);
        }
        if (!C_top.is_one()) {
            all_d[m - 1] = BigUInt::mul(all_d[m - 1], C_top);
        }
        if (!C_shared.is_one()) {
            std::vector<BigUInt> primes;
            BigUInt g_hint = BigUInt::gcd(C_shared, minor_gcd);
            BigUInt q_hint = BigUInt::divmod(C_shared, g_hint).first;
            if (!q_hint.is_one() && BigUInt::cmp(q_hint, C_shared) < 0) {
                factor_distinct_primes_big(q_hint, primes);
                factor_distinct_primes_big(g_hint, primes);
            } else {
                factor_distinct_primes_big(C_shared, primes);
            }
            std::sort(primes.begin(), primes.end(), [](const BigUInt& a, const BigUInt& b) {
                return BigUInt::cmp(a, b) < 0;
            });
            primes.erase(std::unique(primes.begin(), primes.end(), [](const BigUInt& a, const BigUInt& b) {
                return BigUInt::cmp(a, b) == 0;
            }), primes.end());
            for (const auto& p : primes) {
                int E = 0;
                while (true) {
                    auto [q, r] = BigUInt::divmod(C_shared, p);
                    if (!r.is_zero()) break;
                    C_shared = std::move(q);
                    ++E;
                }
                if (E > 0) process_prime(p, E);
            }
        }
    }

    for (int32_t k = 0; k < m; ++k) {
        if (!all_d[k].is_one()) {
            factors_out.push_back(std::move(all_d[k]));
        }
    }
    return det;
}

ExactCriticalGroupResult compute_exact_critical_group(int32_t n, int32_t ne, const int64_t *edges) {
    ExactCriticalGroupResult res;
    if (n < 1 || ne < 0 || (!edges && ne > 0)) {
        res.valid = false;
        return res;
    }
    if (n == 1) {
        res.jacobian_order = BigUInt::from_u64(1);
        return res;
    }
    std::vector<int64_t> L(static_cast<size_t>(n) * n, 0);
    std::vector<std::vector<int32_t>> adj(n);
    for (int32_t e = 0; e < ne; ++e) {
        int64_t u = edges[2 * e];
        int64_t v = edges[2 * e + 1];
        if (u < 0 || u >= n || v < 0 || v >= n) {
            res.valid = false;
            return res;
        }
        if (u == v) continue;
        L[u * n + u] += 1;
        L[v * n + v] += 1;
        L[u * n + v] -= 1;
        L[v * n + u] -= 1;
        adj[static_cast<size_t>(u)].push_back(static_cast<int32_t>(v));
        adj[static_cast<size_t>(v)].push_back(static_cast<int32_t>(u));
    }

    // Decompose G into connected components C_1, ..., C_c:
    // L(C_j) ~_{SNF} L_red(C_j) (+) [0], so T(coker L_red(G)) = (+)_{j=1}^c Jac(C_j),
    // while |Jac(G)| = det L_red(G) = 0 whenever c > 1.
    std::vector<uint8_t> seen(n, 0);
    std::vector<std::vector<int32_t>> comps;
    for (int32_t s = 0; s < n; ++s) {
        if (seen[s]) continue;
        std::vector<int32_t> comp;
        comp.push_back(s);
        seen[s] = 1;
        for (size_t head = 0; head < comp.size(); ++head) {
            int32_t cur = comp[head];
            for (int32_t nb : adj[cur]) {
                if (!seen[nb]) {
                    seen[nb] = 1;
                    comp.push_back(nb);
                }
            }
        }
        comps.push_back(std::move(comp));
    }

    std::vector<BigUInt> raw_factors;
    BigUInt single_det = BigUInt::zero();
    for (const auto& comp : comps) {
        int32_t sz = static_cast<int32_t>(comp.size());
        if (sz <= 1) continue;
        int32_t m = sz - 1;
        std::vector<int64_t> Lred(static_cast<size_t>(m) * m, 0);
        for (int32_t i = 0; i < m; ++i) {
            int32_t u = comp[i + 1];
            for (int32_t j = 0; j < m; ++j) {
                int32_t v = comp[j + 1];
                Lred[static_cast<size_t>(i) * m + j] = L[static_cast<size_t>(u) * n + v];
            }
        }
        single_det = solve_nonsingular_snf_block(m, Lred, raw_factors);
    }

    if (comps.size() == 1) {
        res.jacobian_order = (comps[0].size() <= 1) ? BigUInt::from_u64(1) : single_det;
        res.invariant_factors = std::move(raw_factors);
    } else {
        res.jacobian_order = BigUInt::zero();
        // Canonicalize direct sum (+) Z/f_i Z into Smith order d_1 | d_2 | ... via pairwise (gcd, lcm)
        for (size_t i = 0; i < raw_factors.size(); ++i) {
            for (size_t j = i + 1; j < raw_factors.size(); ++j) {
                BigUInt g = BigUInt::gcd(raw_factors[i], raw_factors[j]);
                BigUInt l = BigUInt::mul(BigUInt::divmod(raw_factors[i], g).first, raw_factors[j]);
                raw_factors[i] = std::move(g);
                raw_factors[j] = std::move(l);
            }
        }
        for (auto& d : raw_factors) {
            if (!d.is_one()) res.invariant_factors.push_back(std::move(d));
        }
    }

    for (const auto& d : res.invariant_factors) {
        res.torsion_bits += d.log2_val();
        if (d.is_even()) ++res.two_torsion_rank;
    }
    return res;
}

// Portable Bass determinant Z_G(u)^{-1} = (1 - u^2)^{ne - nv} det(I - A u + (D - I) u^2)
// via exact integer polynomial Bareiss elimination.
int32_t portable_ihara_zeta(int32_t nv, int32_t ne, const int64_t *edges,
                            int64_t *out_coeffs) {
    if (nv < 1 || ne < 0 || (!edges && ne > 0) || !out_coeffs) return -1;
    std::vector<int64_t> deg(nv, 0);
    std::vector<int64_t> adj(static_cast<size_t>(nv) * nv, 0);
    for (int32_t e = 0; e < ne; ++e) {
        int64_t u = edges[2 * e];
        int64_t v = edges[2 * e + 1];
        if (u < 0 || u >= nv || v < 0 || v >= nv) return -1;
        if (u == v) {
            deg[u] += 2;
            adj[u * nv + u] += 2;
        } else {
            deg[u] += 1;
            deg[v] += 1;
            adj[u * nv + v] += 1;
            adj[v * nv + u] += 1;
        }
    }
    // Evaluate det(I - A u + (D - I) u^2) by exact Bareiss over polynomials in u.
    auto poly_trim = [](std::vector<int64_t>& p) {
        while (p.size() > 1 && p.back() == 0) p.pop_back();
        if (p.empty()) p.push_back(0);
    };
    auto poly_sub = [&](const std::vector<int64_t>& a, const std::vector<int64_t>& b) {
        std::vector<int64_t> res(std::max(a.size(), b.size()), 0);
        for (size_t i = 0; i < a.size(); ++i) res[i] += a[i];
        for (size_t i = 0; i < b.size(); ++i) res[i] -= b[i];
        poly_trim(res);
        return res;
    };
    auto poly_div_exact = [&](std::vector<int64_t> a, const std::vector<int64_t>& b) {
        poly_trim(a);
        std::vector<int64_t> bb = b;
        poly_trim(bb);
        if (bb.size() == 1 && bb[0] == 1) return a;
        if (bb.size() == 1 && bb[0] == -1) {
            for (auto &x : a) x = -x;
            return a;
        }
        if (a.size() < bb.size()) return std::vector<int64_t>{0};
        size_t qlen = a.size() - bb.size() + 1;
        std::vector<int64_t> q(qlen, 0);
        for (std::ptrdiff_t k = static_cast<std::ptrdiff_t>(qlen) - 1; k >= 0; --k) {
            int64_t coeff = a[k + bb.size() - 1] / bb.back();
            q[k] = coeff;
            for (size_t j = 0; j < bb.size(); ++j) {
                a[k + j] -= coeff * bb[j];
            }
        }
        poly_trim(q);
        return q;
    };

    std::vector<std::vector<int64_t>> M(static_cast<size_t>(nv) * nv);
    for (int32_t i = 0; i < nv; ++i) {
        for (int32_t j = 0; j < nv; ++j) {
            int64_t a_ij = adj[i * nv + j];
            if (i == j) {
                M[i * nv + j] = {1, -a_ij, deg[i] - 1};
            } else {
                M[i * nv + j] = {0, -a_ij, 0};
            }
            poly_trim(M[i * nv + j]);
        }
    }
    std::vector<int64_t> prev_piv = {1};
    int64_t sign = 1;
    for (int32_t k = 0; k < nv - 1; ++k) {
        if (M[k * nv + k].size() == 1 && M[k * nv + k][0] == 0) {
            int32_t swap_r = -1;
            for (int32_t r = k + 1; r < nv; ++r) {
                if (!(M[r * nv + k].size() == 1 && M[r * nv + k][0] == 0)) {
                    swap_r = r;
                    break;
                }
            }
            if (swap_r < 0) break;
            for (int32_t c = k; c < nv; ++c) std::swap(M[k * nv + c], M[swap_r * nv + c]);
            sign = -sign;
        }
        for (int32_t i = k + 1; i < nv; ++i) {
            for (int32_t j = k + 1; j < nv; ++j) {
                auto num = poly_sub(poly_mul_i64(M[k * nv + k], M[i * nv + j]),
                                    poly_mul_i64(M[i * nv + k], M[k * nv + j]));
                M[i * nv + j] = poly_div_exact(num, prev_piv);
            }
        }
        prev_piv = M[k * nv + k];
    }
    std::vector<int64_t> det_poly = M[(nv - 1) * nv + (nv - 1)];
    if (sign < 0) {
        for (auto &x : det_poly) x = -x;
    }
    int32_t chi = ne - nv;
    std::vector<int64_t> full = (chi >= 0)
        ? poly_mul_i64(poly_pow_i64({1, 0, -1}, chi), det_poly)
        : poly_div_exact(det_poly, poly_pow_i64({1, 0, -1}, -chi));
    int32_t target_len = 2 * ne + 1;
    for (int32_t i = 0; i < target_len; ++i) {
        out_coeffs[i] = (i < static_cast<int32_t>(full.size())) ? full[i] : 0;
    }
    return target_len;
}

} // namespace

extern "C" {

int32_t sg_paper5_is_loaded(void) {
    return get_paper5().loaded ? 1 : 0;
}

int64_t sg_paper5_ec_ap(int64_t a, int64_t b, int64_t p, int32_t *used_dylib) {
    const auto &rt = get_paper5();
    if (rt.loaded && rt.fn_ec_ap) {
        if (used_dylib) *used_dylib = 1;
        return rt.fn_ec_ap(a, b, p);
    }
    if (used_dylib) *used_dylib = 0;
    int64_t pts = 0;
    if (sg_ec_point_count(a, b, p, &pts) != 0) return 0;
    return p + 1 - pts;
}

int32_t sg_paper5_bruhat_tits(int64_t p, int64_t r, int64_t q_num, int64_t q_den,
                              int64_t g, int64_t *out6, int32_t *used_dylib) {
    if (!out6 || p < 2 || r < 0 || q_num == 0 || q_den == 0 || g < 0) return -1;
    const auto &rt = get_paper5();
    if (rt.loaded && rt.fn_bruhat_tits) {
        if (used_dylib) *used_dylib = 1;
        return rt.fn_bruhat_tits(p, r, q_num, q_den, g, out6);
    }
    if (used_dylib) *used_dylib = 0;
    int64_t pr_minus_1 = 1;
    for (int64_t i = 0; i < r - 1; ++i) pr_minus_1 *= p;
    int64_t pr = (r == 0) ? 1 : pr_minus_1 * p;
    int64_t sphere = (r == 0) ? 1 : (p + 1) * pr_minus_1;
    int64_t ball = 1 + (p + 1) * (pr - 1) / (p - 1);
    int64_t trans = std::llabs(padic_val_i64(p, q_num) - padic_val_i64(p, q_den));
    out6[0] = p + 1;
    out6[1] = sphere;
    out6[2] = ball;
    out6[3] = trans;
    out6[4] = g;
    out6[5] = p;
    return 0;
}

int32_t sg_paper5_ihara_zeta(int32_t nv, int32_t ne, const int64_t *edges,
                             int64_t *out_coeffs, int32_t *used_dylib) {
    if (nv < 1 || ne < 0 || !out_coeffs) return -1;
    const auto &rt = get_paper5();
    if (rt.loaded && rt.fn_ihara_zeta) {
        if (used_dylib) *used_dylib = 1;
        return rt.fn_ihara_zeta(nv, ne, edges, out_coeffs);
    }
    if (used_dylib) *used_dylib = 0;
    return portable_ihara_zeta(nv, ne, edges, out_coeffs);
}

int32_t sg_paper5_nilpotent_flow(int64_t x1, int64_t x2, int64_t t_num,
                                 int64_t t_den, int64_t *out4, int32_t *used_dylib) {
    if (!out4 || t_den == 0) return 0;
    const auto &rt = get_paper5();
    if (rt.loaded && rt.fn_nilpotent_flow) {
        if (used_dylib) *used_dylib = 1;
        return static_cast<int32_t>(rt.fn_nilpotent_flow(x1, x2, t_num, t_den, out4));
    }
    if (used_dylib) *used_dylib = 0;
    if (t_den < 0) {
        t_num = -t_num;
        t_den = -t_den;
    }
    int64_t num1 = x1 * t_den + x2 * t_num;
    int64_t den1 = t_den;
    int64_t g1 = gcd_i64(num1, den1);
    out4[0] = num1 / g1;
    out4[1] = den1 / g1;
    out4[2] = x2;
    out4[3] = 1;
    return 1;
}

int32_t sg_paper5_critical_group(int32_t n, int32_t ne, const int64_t *edges,
                                 int64_t *invariant_factors, int64_t *tree_count,
                                 int32_t *used_dylib) {
    if (n < 1 || ne < 0 || !invariant_factors || !tree_count) return -1;
    const auto &rt = get_paper5();
    if (rt.loaded && rt.fn_critical_group && rt.fn_jacobian_order) {
        if (used_dylib) *used_dylib = 1;
        *tree_count = rt.fn_jacobian_order(n, ne, edges);
        return rt.fn_critical_group(n, ne, edges, invariant_factors);
    }
    if (used_dylib) *used_dylib = 0;
    ExactCriticalGroupResult cg = compute_exact_critical_group(n, ne, edges);
    if (!cg.valid) return -1;
    *tree_count = cg.jacobian_order.fits_i64()
        ? static_cast<int64_t>(cg.jacobian_order.to_u64())
        : -2;
    for (const auto& d : cg.invariant_factors) {
        if (!d.fits_i64()) return -2;
    }
    int32_t count = static_cast<int32_t>(cg.invariant_factors.size());
    for (int32_t i = 0; i < count; ++i) {
        invariant_factors[i] = static_cast<int64_t>(cg.invariant_factors[i].to_u64());
    }
    return count;
}

int32_t sg_paper5_snf(int32_t rows, int32_t cols, const int64_t *mat,
                      int64_t *factors_out, int32_t *rank_out, int32_t *used_dylib) {
    if (rows < 1 || cols < 1 || !mat || !factors_out || !rank_out) return -1;
    const auto &rt = get_paper5();
    if (rt.loaded && rt.fn_snf_factors && rt.fn_snf_rank) {
        if (used_dylib) *used_dylib = 1;
        int32_t r = rt.fn_snf_factors(rows, cols, mat, factors_out);
        *rank_out = r;
        return r;
    }
    if (used_dylib) *used_dylib = 0;
    return portable_snf(rows, cols, mat, factors_out, rank_out);
}

} // extern "C"

/* ==========================================================================
 * Part 3: Rcpp Exports for R Wrapper Surface
 * ========================================================================== */

// [[Rcpp::export]]
IntegerMatrix c_sg_simplex_laplacian(int n) {
    if (n < 2) stop("n must be at least 2");
    IntegerMatrix L(n, n);
    if (sg_simplex_laplacian(n, L.begin()) != 0) stop("sg_simplex_laplacian failed");
    return L;
}

// [[Rcpp::export]]
NumericMatrix c_sg_helmert_basis(int n) {
    if (n < 2) stop("n must be >= 2");
    NumericMatrix V(n, n - 1);
    if (sg_helmert_basis(n, V.begin()) != 0) stop("sg_helmert_basis failed");
    return V;
}

// [[Rcpp::export]]
List c_sg_simplex_spectrum(int n) {
    if (n < 2) stop("n must be at least 2");
    IntegerMatrix L(n, n);
    NumericVector kernel_res(n);
    NumericMatrix helmert_res(n, n - 1);
    int32_t eig = 0, mult = 0;
    if (sg_simplex_spectrum(n, L.begin(), kernel_res.begin(),
                            helmert_res.begin(), &eig, &mult) != 0) {
        stop("sg_simplex_spectrum failed");
    }
    return List::create(
        Named("laplacian") = L,
        Named("kernel_residual") = kernel_res,
        Named("helmert_residual") = helmert_res,
        Named("eigenvalue") = eig,
        Named("multiplicity") = mult
    );
}

// [[Rcpp::export]]
List c_sg_hodge_split(NumericVector x) {
    int n = x.size();
    if (n < 2) stop("x needs at least two vertices");
    NumericVector harmonic(n), coexact(n);
    if (sg_hodge_split(n, x.begin(), harmonic.begin(), coexact.begin()) != 0) {
        stop("sg_hodge_split failed");
    }
    return List::create(
        Named("harmonic") = harmonic,
        Named("coexact") = coexact,
        Named("value") = x
    );
}

// [[Rcpp::export]]
List c_sg_simplex_betti(int n) {
    if (n < 2) stop("n must be at least 2");
    int32_t b0 = 0, b1 = 0, edges = 0, cut_dim = 0, splits = 0;
    if (sg_simplex_betti(n, &b0, &b1, &edges, &cut_dim, &splits) != 0) {
        stop("sg_simplex_betti failed");
    }
    return List::create(
        Named("b0") = b0,
        Named("b1") = b1,
        Named("edges") = edges,
        Named("cut_dimension") = cut_dim,
        Named("splits_edges") = (splits != 0)
    );
}

// [[Rcpp::export]]
List c_sg_laplacian_poles(int n) {
    if (n < 2) stop("n must be at least 2");
    NumericVector poles(2);
    IntegerVector ranks(2);
    if (sg_laplacian_poles(n, poles.begin(), ranks.begin()) != 0) {
        stop("sg_laplacian_poles failed");
    }
    return List::create(
        Named("poles") = poles,
        Named("residue_rank") = ranks
    );
}

// [[Rcpp::export]]
NumericVector c_sg_ihara_from_spectrum(int n) {
    if (n < 3) stop("n must be at least 3");
    std::vector<int64_t> coeffs(static_cast<size_t>(n) * (n - 1) + 1, 0);
    int32_t len = 0;
    if (sg_ihara_from_spectrum(n, &len, coeffs.data()) != 0) {
        stop("sg_ihara_from_spectrum failed");
    }
    NumericVector out(len);
    for (int32_t i = 0; i < len; ++i) out[i] = static_cast<double>(coeffs[i]);
    return out;
}

// [[Rcpp::export]]
int c_sg_sato_tate_moment(int k) {
    if (k < 0) stop("k must be nonnegative");
    int64_t val = 0;
    if (sg_sato_tate_moment(k, &val) != 0) stop("sg_sato_tate_moment failed");
    return static_cast<int>(val);
}

// [[Rcpp::export]]
NumericVector c_sg_newton_slopes(int ap, int p) {
    if (p < 2) stop("p must be a prime");
    NumericVector slopes(2);
    int32_t splits = 0;
    if (sg_newton_slopes(ap, p, slopes.begin(), &splits) != 0) {
        stop("sg_newton_slopes failed");
    }
    return slopes;
}

// [[Rcpp::export]]
bool c_sg_isocrystal_splits(int ap, int p) {
    if (p < 2) stop("p must be a prime");
    double slopes[2] = {0.0, 0.0};
    int32_t splits = 0;
    if (sg_newton_slopes(ap, p, slopes, &splits) != 0) {
        stop("sg_newton_slopes failed");
    }
    return splits != 0;
}

// [[Rcpp::export]]
int c_sg_ec_point_count(int a, int b, int p) {
    if (p < 3 || (p % 2 == 0)) stop("p must be an odd prime");
    int64_t out = 0;
    if (sg_ec_point_count(a, b, p, &out) != 0) stop("sg_ec_point_count failed");
    return static_cast<int>(out);
}

// [[Rcpp::export]]
NumericMatrix c_sg_fiber_hamiltonian(NumericVector cotangent, NumericVector velocity,
                                     IntegerVector dims) {
    if (dims.size() != 3) stop("velocity must be a 3-way array");
    int d = dims[0], n = dims[1], m = dims[2];
    if (d != cotangent.size()) stop("cotangent length must match the velocity rows");
    NumericMatrix H(n, m);
    if (sg_fiber_hamiltonian(d, n, m, cotangent.begin(), velocity.begin(), H.begin()) != 0) {
        stop("sg_fiber_hamiltonian failed");
    }
    return H;
}

// [[Rcpp::export]]
List c_sg_native_status() {
    const auto &rt = get_paper5();
#ifdef SIMPLEXGAME_HAVE_FNEON_ARCHIVE
    const bool fneon_hw = true;
#else
    const bool fneon_hw = false;
#endif
    return List::create(
        Named("paper5cat_loaded") = rt.loaded,
        Named("paper5cat_path") = rt.dylib_path,
        Named("fneon_hardware_archive") = fneon_hw,
        Named("dec_engine") = "linarm::SimplicialComplex + DecSpace"
    );
}

// [[Rcpp::export]]
List c_sg_ec_frobenius_trace(int a, int b, int p) {
    if (p < 3 || (p % 2 == 0)) stop("p must be an odd prime");
    int32_t used_dylib = 0;
    int64_t ap = sg_paper5_ec_ap(a, b, p, &used_dylib);
    return List::create(
        Named("ap") = static_cast<int>(ap),
        Named("point_count") = static_cast<int>(p + 1 - ap),
        Named("backend") = used_dylib ? "paper5cat_in_process" : "cpp_portable"
    );
}

// [[Rcpp::export]]
List c_sg_bruhat_tits_tree(int p, int r, int q_num, int q_den, int g) {
    if (p < 2 || r < 0 || q_num == 0 || q_den == 0 || g < 0)
        stop("invalid Bruhat-Tits parameters");
    int64_t out6[6] = {0};
    int32_t used_dylib = 0;
    if (sg_paper5_bruhat_tits(p, r, q_num, q_den, g, out6, &used_dylib) != 0) {
        stop("sg_paper5_bruhat_tits failed");
    }
    return List::create(
        Named("valence") = static_cast<int>(out6[0]),
        Named("sphere") = static_cast<double>(out6[1]),
        Named("ball") = static_cast<double>(out6[2]),
        Named("translation_length") = static_cast<int>(out6[3]),
        Named("genus") = static_cast<int>(out6[4]),
        Named("prime") = static_cast<int>(out6[5]),
        Named("backend") = used_dylib ? "paper5cat_in_process" : "cpp_portable"
    );
}

// [[Rcpp::export]]
List c_sg_ihara_zeta(int nv, IntegerMatrix edges) {
    if (nv < 1) stop("nv must be at least 1");
    int ne = edges.nrow();
    if (edges.ncol() != 2) stop("edges must be a 2-column matrix of 0-based or 1-based vertex pairs");
    std::vector<int64_t> flat(static_cast<size_t>(2) * ne, 0);
    int min_v = (ne > 0) ? edges(0, 0) : 0;
    for (int i = 0; i < ne; ++i) {
        min_v = std::min({min_v, edges(i, 0), edges(i, 1)});
    }
    int offset = (min_v >= 1) ? 1 : 0;
    for (int i = 0; i < ne; ++i) {
        flat[2 * i] = edges(i, 0) - offset;
        flat[2 * i + 1] = edges(i, 1) - offset;
    }
    std::vector<int64_t> coeffs(static_cast<size_t>(2) * ne + 1, 0);
    int32_t used_dylib = 0;
    int32_t n_written = sg_paper5_ihara_zeta(nv, ne, flat.data(), coeffs.data(), &used_dylib);
    if (n_written < 0) stop("sg_paper5_ihara_zeta failed");
    NumericVector out(n_written);
    for (int32_t i = 0; i < n_written; ++i) out[i] = static_cast<double>(coeffs[i]);
    return List::create(
        Named("coefficients") = out,
        Named("backend") = used_dylib ? "paper5cat_in_process" : "cpp_portable"
    );
}

// [[Rcpp::export]]
List c_sg_nilpotent_flow(int x1, int x2, int t_num, int t_den) {
    if (t_den == 0) stop("t_den must be nonzero");
    int64_t out4[4] = {0};
    int32_t used_dylib = 0;
    if (sg_paper5_nilpotent_flow(x1, x2, t_num, t_den, out4, &used_dylib) != 1) {
        stop("sg_paper5_nilpotent_flow failed");
    }
    return List::create(
        Named("y1_num") = static_cast<double>(out4[0]),
        Named("y1_den") = static_cast<double>(out4[1]),
        Named("y2_num") = static_cast<double>(out4[2]),
        Named("y2_den") = static_cast<double>(out4[3]),
        Named("y1") = static_cast<double>(out4[0]) / static_cast<double>(out4[1]),
        Named("y2") = static_cast<double>(out4[2]) / static_cast<double>(out4[3]),
        Named("backend") = used_dylib ? "paper5cat_in_process" : "cpp_portable"
    );
}

// [[Rcpp::export]]
List c_sg_critical_group(int n, IntegerMatrix edges) {
    if (n < 1) stop("n must be at least 1");
    int ne = edges.nrow();
    if (edges.ncol() != 2) stop("edges must be a 2-column matrix");
    int min_v = (ne > 0) ? edges(0, 0) : 0;
    for (int i = 0; i < ne; ++i) min_v = std::min({min_v, edges(i, 0), edges(i, 1)});
    int offset = (min_v >= 1) ? 1 : 0;
    std::vector<int64_t> flat(static_cast<size_t>(2) * ne, 0);
    for (int i = 0; i < ne; ++i) {
        flat[2 * i] = edges(i, 0) - offset;
        flat[2 * i + 1] = edges(i, 1) - offset;
    }
    std::vector<int64_t> factors(std::max(1, n), 0);
    int64_t trees = 0;
    int64_t dummy_edge = 0;
    const int64_t *edge_ptr = (ne > 0) ? flat.data() : &dummy_edge;
    const auto &rt = get_paper5();
    if (rt.loaded && rt.fn_critical_group && rt.fn_jacobian_order) {
        trees = rt.fn_jacobian_order(n, ne, edge_ptr);
        int32_t nf = rt.fn_critical_group(n, ne, edge_ptr, factors.data());
        if (nf == -1 || trees == -1) stop("sg_paper5_critical_group failed: invalid vertex index");
        if (nf >= 0 && trees >= 0) {
            IntegerVector inv(nf);
            CharacterVector inv_str(nf);
            double bits = 0.0;
            int two_rank = 0;
            for (int32_t i = 0; i < nf; ++i) {
                inv[i] = (factors[i] <= static_cast<int64_t>(INT_MAX))
                    ? static_cast<int>(factors[i])
                    : NA_INTEGER;
                inv_str[i] = std::to_string(factors[i]);
                bits += std::log2(static_cast<double>(factors[i]));
                if ((factors[i] & 1LL) == 0LL) ++two_rank;
            }
            return List::create(
                Named("invariant_factors") = inv,
                Named("invariant_factors_str") = inv_str,
                Named("jacobian_order") = static_cast<double>(trees),
                Named("jacobian_order_str") = std::to_string(trees),
                Named("torsion_bits") = bits,
                Named("two_torsion_rank") = two_rank,
                Named("torsion_rank") = static_cast<int>(nf),
                Named("backend") = "paper5cat_in_process"
            );
        }
        // nf == -2 or trees == -2: int64 FFI wire overflow; fall through to exact arbitrary-precision C++ engine
    }

    ExactCriticalGroupResult cg = compute_exact_critical_group(n, ne, edge_ptr);
    if (!cg.valid) stop("sg_paper5_critical_group failed: invalid vertex index");
    int32_t nf = static_cast<int32_t>(cg.invariant_factors.size());
    IntegerVector inv(nf);
    CharacterVector inv_str(nf);
    for (int32_t i = 0; i < nf; ++i) {
        inv[i] = cg.invariant_factors[i].fits_i32()
            ? static_cast<int>(cg.invariant_factors[i].to_u64())
            : NA_INTEGER;
        inv_str[i] = cg.invariant_factors[i].to_string();
    }
    return List::create(
        Named("invariant_factors") = inv,
        Named("invariant_factors_str") = inv_str,
        Named("jacobian_order") = cg.jacobian_order.to_double(),
        Named("jacobian_order_str") = cg.jacobian_order.to_string(),
        Named("torsion_bits") = cg.torsion_bits,
        Named("two_torsion_rank") = cg.two_torsion_rank,
        Named("torsion_rank") = static_cast<int>(nf),
        Named("backend") = "cpp_portable"
    );
}

// [[Rcpp::export]]
List c_sg_smith_normal_form(IntegerMatrix mat) {
    int rows = mat.nrow(), cols = mat.ncol();
    if (rows < 1 || cols < 1) stop("matrix must be nonempty");
    std::vector<int64_t> flat(static_cast<size_t>(rows) * cols, 0);
    for (int i = 0; i < rows; ++i) {
        for (int j = 0; j < cols; ++j) {
            flat[static_cast<size_t>(i) * cols + j] = mat(i, j);
        }
    }
    const auto &rt = get_paper5();
    if (rt.loaded && rt.fn_snf_factors && rt.fn_snf_rank) {
        std::vector<int64_t> factors(std::min(rows, cols), 0);
        int32_t rc = rt.fn_snf_factors(rows, cols, flat.data(), factors.data());
        if (rc == -1) stop("sg_paper5_snf failed");
        if (rc >= 0) {
            IntegerVector inv(rc);
            CharacterVector inv_str(rc);
            for (int32_t i = 0; i < rc; ++i) {
                inv[i] = (factors[i] <= static_cast<int64_t>(INT_MAX))
                    ? static_cast<int>(factors[i])
                    : NA_INTEGER;
                inv_str[i] = std::to_string(factors[i]);
            }
            return List::create(
                Named("invariant_factors") = inv,
                Named("invariant_factors_str") = inv_str,
                Named("rank") = rc,
                Named("backend") = "paper5cat_in_process"
            );
        }
        // rc == -2: int64 FFI wire overflow; fall through to arbitrary-precision BigInt C++ SNF
    }

    std::vector<BigUInt> fac_big;
    int32_t rank = 0;
    if (portable_snf_big(rows, cols, flat.data(), fac_big, &rank) < 0) {
        stop("sg_paper5_snf failed");
    }
    IntegerVector inv(rank);
    CharacterVector inv_str(rank);
    for (int32_t i = 0; i < rank; ++i) {
        inv[i] = fac_big[i].fits_i32()
            ? static_cast<int>(fac_big[i].to_u64())
            : NA_INTEGER;
        inv_str[i] = fac_big[i].to_string();
    }
    return List::create(
        Named("invariant_factors") = inv,
        Named("invariant_factors_str") = inv_str,
        Named("rank") = rank,
        Named("backend") = "cpp_portable"
    );
}

// [[Rcpp::export]]
List c_sg_homology_profile(List faces, int k) {
    if (k < 0) stop("k must be nonnegative");
    int nf = faces.size();
    if (nf < 1) stop("faces must be a nonempty list of integer vertex vectors");
    std::vector<std::vector<int>> cpp_faces;
    std::vector<int32_t> lens(nf, 0);
    std::vector<int64_t> verts;
    for (int i = 0; i < nf; ++i) {
        IntegerVector f = as<IntegerVector>(faces[i]);
        if (f.size() < 1) stop("each face must have at least 1 vertex");
        lens[i] = f.size();
        std::vector<int> vf(f.begin(), f.end());
        cpp_faces.push_back(vf);
        for (int v : vf) verts.push_back(static_cast<int64_t>(v));
    }

    const auto &rt = get_paper5();
    if (rt.loaded && rt.fn_homology_profile) {
        // Capacity >= 4 + #(k+1)-faces; each maximal face of size L has at most choose(L, k+2).
        double cap = 4.0;
        for (int32_t L : lens) {
            double c = 1.0;
            for (int i = 1; i <= k + 2; ++i) c = c * (L - k - 2 + i) / i;
            if (L >= k + 2) cap += c;
        }
        std::vector<int64_t> out(static_cast<size_t>(cap) + 16, 0);
        int32_t n_torsion = rt.fn_homology_profile(nf, lens.data(), verts.data(), k, out.data());
        if (n_torsion >= 0) {
            IntegerVector torsion(n_torsion);
            for (int32_t i = 0; i < n_torsion; ++i) {
                torsion[i] = (out[4 + i] <= static_cast<int64_t>(INT_MAX))
                    ? static_cast<int>(out[4 + i])
                    : NA_INTEGER;
            }
            return List::create(
                Named("chain_dim") = static_cast<int>(out[0]),
                Named("boundary_rank") = static_cast<int>(out[1]),
                Named("cycle_dim") = static_cast<int>(out[2]),
                Named("betti") = static_cast<int>(out[3]),
                Named("torsion") = torsion,
                Named("backend") = "paper5cat_in_process"
            );
        }
    }

    // Portable fallback via linarm::SimplicialComplex + exact BigInt SNF on boundary matrices B_k and B_{k+1}
    linarm::SimplicialComplex sc = linarm::SimplicialComplex::from_simplices(cpp_faces);
    int ck = sc.count(k);
    linarm::Boundary Bk = sc.boundary(k);
    linarm::Boundary Bk1 = sc.boundary(k + 1);

    int32_t rank_bk = 0;
    if (Bk.rows > 0 && Bk.cols > 0) {
        std::vector<int64_t> M(static_cast<size_t>(Bk.rows) * Bk.cols, 0);
        for (int c = 0; c < Bk.cols; ++c) {
            for (auto [r, s] : Bk.col[c]) M[static_cast<size_t>(r) * Bk.cols + c] = s;
        }
        std::vector<BigUInt> fac;
        portable_snf_big(Bk.rows, Bk.cols, M.data(), fac, &rank_bk);
    }

    int32_t rank_bk1 = 0;
    std::vector<int> torsion_vec;
    if (Bk1.rows > 0 && Bk1.cols > 0) {
        std::vector<int64_t> M1(static_cast<size_t>(Bk1.rows) * Bk1.cols, 0);
        for (int c = 0; c < Bk1.cols; ++c) {
            for (auto [r, s] : Bk1.col[c]) M1[static_cast<size_t>(r) * Bk1.cols + c] = s;
        }
        std::vector<BigUInt> fac1;
        portable_snf_big(Bk1.rows, Bk1.cols, M1.data(), fac1, &rank_bk1);
        for (int32_t i = 0; i < rank_bk1; ++i) {
            if (!fac1[i].is_one()) {
                torsion_vec.push_back(fac1[i].fits_i32()
                    ? static_cast<int>(fac1[i].to_u64())
                    : NA_INTEGER);
            }
        }
    }
    int cycle_dim = ck - rank_bk;
    int betti = cycle_dim - rank_bk1;
    return List::create(
        Named("chain_dim") = ck,
        Named("boundary_rank") = rank_bk1,
        Named("cycle_dim") = cycle_dim,
        Named("betti") = betti,
        Named("torsion") = IntegerVector(torsion_vec.begin(), torsion_vec.end()),
        Named("backend") = "cpp_portable"
    );
}

// [[Rcpp::export]]
List c_sg_dec_complex_summary(List simplices, int k) {
    int nf = simplices.size();
    if (nf < 1) stop("simplices must be a nonempty list of integer vertex vectors");
    std::vector<std::vector<int>> cpp_s;
    for (int i = 0; i < nf; ++i) {
        IntegerVector s = as<IntegerVector>(simplices[i]);
        cpp_s.emplace_back(s.begin(), s.end());
    }
    linarm::SimplicialComplex sc = linarm::SimplicialComplex::from_simplices(cpp_s);
    int d = sc.dim();
    IntegerVector counts(d + 1), bettis(d + 1), dd_checks(d + 1);
    for (int q = 0; q <= d; ++q) {
        counts[q] = sc.count(q);
        bettis[q] = sc.betti(q);
        dd_checks[q] = static_cast<int>(sc.dd_max(q));
    }
    int nk = sc.count(k);
    std::vector<double> L_vec = sc.hodge_laplacian(k);
    NumericMatrix L_mat(nk, nk);
    for (int i = 0; i < nk; ++i) {
        for (int j = 0; j < nk; ++j) {
            L_mat(i, j) = L_vec[static_cast<size_t>(i) * nk + j];
        }
    }
    return List::create(
        Named("dimension") = d,
        Named("counts") = counts,
        Named("betti") = bettis,
        Named("dd_max") = dd_checks,
        Named("hodge_laplacian") = L_mat
    );
}

// [[Rcpp::export]]
int c_sg_dec_persistent_betti(List K_simplices, List L_simplices, int q) {
    std::vector<std::vector<int>> Ks, Ls;
    for (int i = 0; i < K_simplices.size(); ++i) {
        IntegerVector s = as<IntegerVector>(K_simplices[i]);
        Ks.emplace_back(s.begin(), s.end());
    }
    for (int i = 0; i < L_simplices.size(); ++i) {
        IntegerVector s = as<IntegerVector>(L_simplices[i]);
        Ls.emplace_back(s.begin(), s.end());
    }
    int pb = linarm::persistent_betti(Ks, Ls, q);
    if (pb < 0) stop("K must be a valid subcomplex of L");
    return pb;
}

// [[Rcpp::export]]
List c_sg_dec_stokes(List simplices, int k, NumericVector cochain_vals, NumericVector chain_vals) {
    std::vector<std::vector<int>> cpp_s;
    for (int i = 0; i < simplices.size(); ++i) {
        IntegerVector s = as<IntegerVector>(simplices[i]);
        cpp_s.emplace_back(s.begin(), s.end());
    }
    linarm::DecSpace space(linarm::SimplicialComplex::from_simplices(cpp_s));
    auto omega = space.cochain(k, std::vector<double>(cochain_vals.begin(), cochain_vals.end()));
    auto c = space.chain(k + 1, std::vector<double>(chain_vals.begin(), chain_vals.end()));
    auto d_omega = space.exterior(omega);
    auto bd_c = space.boundary(c);
    auto st = space.stokes(omega, c);
    return List::create(
        Named("exterior_cochain") = NumericVector(d_omega.values().begin(), d_omega.values().end()),
        Named("boundary_chain") = NumericVector(bd_c.values().begin(), bd_c.values().end()),
        Named("lhs_boundary_integral") = st.boundary,
        Named("rhs_interior_integral") = st.interior,
        Named("stokes_residual") = st.residual
    );
}

// [[Rcpp::export]]
NumericVector c_sg_fneon_complete_exterior(NumericVector x, int k, int n_vertices) {
    if (k < 0 || k > 3) stop("k must be in 0..3 for fneon_dec_complete_exterior{0..3}_apply");
    if (n_vertices <= k + 1) return NumericVector(0);
    auto binom = [](int n, int r) -> int64_t {
        if (r < 0 || r > n) return 0;
        int64_t res = 1;
        for (int i = 1; i <= r; ++i) res = (res * (n - i + 1)) / i;
        return res;
    };
    int64_t n_in = binom(n_vertices, k + 1);
    int64_t n_out = binom(n_vertices, k + 2);
    if (x.size() != n_in) stop("x length must equal choose(n_vertices, k + 1)");
    std::vector<float> xf(n_in), yf(n_out, 0.0f);
    for (int64_t i = 0; i < n_in; ++i) xf[i] = static_cast<float>(x[i]);
    if (k == 0) fneon_dec_complete_exterior0_apply(xf.data(), yf.data(), n_vertices);
    else if (k == 1) fneon_dec_complete_exterior1_apply(xf.data(), yf.data(), n_vertices);
    else if (k == 2) fneon_dec_complete_exterior2_apply(xf.data(), yf.data(), n_vertices);
    else if (k == 3) fneon_dec_complete_exterior3_apply(xf.data(), yf.data(), n_vertices);
    NumericVector out(n_out);
    for (int64_t i = 0; i < n_out; ++i) out[i] = static_cast<double>(yf[i]);
    return out;
}
