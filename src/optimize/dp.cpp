// dp.cpp — dynamic programming (item 4): 0/1 knapsack and stagewise resource
// allocation. The DP recurrence is sequential and argmax-bound (each state's
// value depends on earlier states, and we must recover WHICH choice attained the
// max), so this is scalar rather than NEON-vectorised — kept in liboptimize for
// one cgo surface. Mirrors the Go reference internal/optimize/dp.go exactly.

#include "optimize/optimize_capi.h"

#include <algorithm>
#include <limits>
#include <vector>

extern "C" {

double forged_knapsack01(int32_t n, const int32_t *weights, const double *values,
                         int32_t capacity, int32_t *take_out,
                         int32_t *take_count) {
    if (capacity < 0) {
        if (take_count) *take_count = 0;
        return 0.0;
    }
    std::vector<double> dp((size_t)capacity + 1, 0.0);
    std::vector<std::vector<char>> keep(n, std::vector<char>((size_t)capacity + 1, 0));
    for (int i = 0; i < n; ++i) {
        const int w = weights[i];
        const double v = values[i];
        for (int c = capacity; c >= w; --c) { // high→low: each item used once
            if (dp[c - w] + v > dp[c]) {
                dp[c] = dp[c - w] + v;
                keep[i][c] = 1;
            }
        }
    }
    int c = capacity;
    std::vector<int> tmp;
    for (int i = n - 1; i >= 0; --i) {
        if (keep[i][c]) {
            tmp.push_back(i);
            c -= weights[i];
        }
    }
    std::reverse(tmp.begin(), tmp.end());
    for (size_t k = 0; k < tmp.size(); ++k) take_out[k] = tmp[k];
    if (take_count) *take_count = (int32_t)tmp.size();
    return dp[capacity];
}

double forged_dp_allocate(int32_t stages, int32_t budget, const double *returns,
                          int32_t rowlen, int32_t *alloc_out) {
    if (stages <= 0 || budget < 0) return 0.0;
    std::vector<double> f((size_t)budget + 1, 0.0); // f_0 ≡ 0
    std::vector<std::vector<int>> choice(stages, std::vector<int>((size_t)budget + 1, 0));
    for (int k = 0; k < stages; ++k) {
        std::vector<double> nf((size_t)budget + 1, -std::numeric_limits<double>::infinity());
        const double *rk = returns + (size_t)k * rowlen;
        for (int s = 0; s <= budget; ++s) {
            double bestv = -std::numeric_limits<double>::infinity();
            int bestx = 0;
            const int xmax = std::min(s, rowlen - 1);
            for (int x = 0; x <= xmax; ++x) {
                double v = rk[x] + f[s - x];
                if (v > bestv) { bestv = v; bestx = x; }
            }
            nf[s] = bestv;
            choice[k][s] = bestx;
        }
        f.swap(nf);
    }
    int s = budget;
    for (int k = stages - 1; k >= 0; --k) {
        alloc_out[k] = choice[k][s];
        s -= choice[k][s];
    }
    return f[budget];
}

} // extern "C"
