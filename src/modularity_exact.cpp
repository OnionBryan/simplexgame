// Exact modularity maximum of a small graph by branch and bound.
//
// With B_ij = A_ij - gamma k_i k_j / (2m) the modularity of a partition is
//   Q = (1 / 2m) [ sum_i B_ii + 2 sum_{i<j in the same community} B_ij ].
// Nodes are assigned one at a time in a fixed order; a node joins one of the communities already opened or
// opens the next one (restricted growth, so each partition is generated once). At a partial assignment the
// remaining nodes can add at most
//   sum_u [ B_uu + 2 max(0, max_c S_uc) ] + 2 sum_{u<w unassigned} max(B_uw, 0),
// where S_uc is the sum of B_uj over the assigned members j of community c: each remaining node joins at most
// one existing community, and each remaining pair contributes at most its positive part. A branch is cut
// when current + bound cannot exceed the incumbent. The search is exhaustive unless the node limit is hit,
// so a completed run proves optimality (Brandes et al. 2008 show the problem is NP-hard, so the limit matters).

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

using namespace Rcpp;

namespace {

struct Search {
    int n = 0;
    std::vector<double> B;            // n x n, in search order
    std::vector<double> rest_pos;     // rest_pos[t] = sum over t <= u < w of max(B_uw, 0)
    std::vector<double> diag_rest;    // diag_rest[t] = sum over u >= t of B_uu
    std::vector<int> assign, best_assign;
    std::vector<double> S;            // S[u * n + c]
    double best = 0.0;
    double nodes = 0.0, node_limit = 0.0;
    bool complete = true;

    double b(int i, int j) const { return B[static_cast<std::size_t>(i) * static_cast<std::size_t>(n) + static_cast<std::size_t>(j)]; }
    double& s(int u, int c) { return S[static_cast<std::size_t>(u) * static_cast<std::size_t>(n) + static_cast<std::size_t>(c)]; }

    void run(int t, int k, double cur) {
        if (!complete) return;
        if (t == n) {
            if (cur > best + 1e-13) { best = cur; best_assign = assign; }
            return;
        }
        nodes += 1.0;
        if (nodes > node_limit) { complete = false; return; }
        if (std::fmod(nodes, 262144.0) == 0.0) checkUserInterrupt();
        double bound = cur + diag_rest[static_cast<std::size_t>(t)] + 2.0 * rest_pos[static_cast<std::size_t>(t)];
        for (int u = t; u < n; ++u) {
            double mx = 0.0;
            for (int c = 0; c < k; ++c) mx = std::max(mx, s(u, c));
            bound += 2.0 * mx;
        }
        if (bound <= best + 1e-13) return;
        // children: existing communities by decreasing gain, then a new one
        std::vector<std::pair<double, int>> order;
        order.reserve(static_cast<std::size_t>(k) + 1);
        for (int c = 0; c < k; ++c) order.push_back({s(t, c), c});
        order.push_back({0.0, k});
        std::stable_sort(order.begin(), order.end(), [](const std::pair<double, int>& x, const std::pair<double, int>& y) { return x.first > y.first; });
        for (const auto& ch : order) {
            const int c = ch.second;
            const double gain = b(t, t) + (c < k ? 2.0 * s(t, c) : 0.0);
            assign[static_cast<std::size_t>(t)] = c;
            for (int u = t + 1; u < n; ++u) s(u, c) += b(u, t);
            run(t + 1, c < k ? k : k + 1, cur + gain);
            for (int u = t + 1; u < n; ++u) s(u, c) -= b(u, t);
            if (!complete) return;
        }
    }
};

}  // namespace

// Bmat: the n x n modularity matrix (symmetric), start: an initial partition (labels 0..) used as the
// incumbent, order: the search order (0-based permutation). Returns the best assignment in original node
// order, the best value of sum_i B_ii + 2 sum_{i<j same} B_ij, whether the search completed, and its size.
// [[Rcpp::export]]
List c_modularity_exact(NumericMatrix Bmat, IntegerVector start, IntegerVector order, double node_limit) {
    const int n = Bmat.nrow();
    if (Bmat.ncol() != n || start.size() != n || order.size() != n) stop("dimensions do not agree");
    Search sr;
    sr.n = n;
    sr.B.assign(static_cast<std::size_t>(n) * static_cast<std::size_t>(n), 0.0);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) sr.B[static_cast<std::size_t>(i) * static_cast<std::size_t>(n) + static_cast<std::size_t>(j)] = Bmat(order[i], order[j]);
    sr.rest_pos.assign(static_cast<std::size_t>(n) + 1, 0.0);
    sr.diag_rest.assign(static_cast<std::size_t>(n) + 1, 0.0);
    for (int t = n - 1; t >= 0; --t) {
        double add = 0.0;
        for (int w = t + 1; w < n; ++w) add += std::max(sr.b(t, w), 0.0);
        sr.rest_pos[static_cast<std::size_t>(t)] = sr.rest_pos[static_cast<std::size_t>(t) + 1] + add;
        sr.diag_rest[static_cast<std::size_t>(t)] = sr.diag_rest[static_cast<std::size_t>(t) + 1] + sr.b(t, t);
    }
    // incumbent from the starting partition
    double val = 0.0;
    for (int i = 0; i < n; ++i) {
        val += sr.b(i, i);
        for (int j = i + 1; j < n; ++j) if (start[order[i]] == start[order[j]]) val += 2.0 * sr.b(i, j);
    }
    sr.best = val;
    sr.best_assign.assign(static_cast<std::size_t>(n), 0);
    for (int i = 0; i < n; ++i) sr.best_assign[static_cast<std::size_t>(i)] = start[order[i]];
    sr.assign.assign(static_cast<std::size_t>(n), 0);
    sr.S.assign(static_cast<std::size_t>(n) * static_cast<std::size_t>(n), 0.0);
    sr.node_limit = node_limit;
    sr.run(0, 0, 0.0);
    IntegerVector out(n);
    for (int i = 0; i < n; ++i) out[order[i]] = sr.best_assign[static_cast<std::size_t>(i)];
    return List::create(_["membership"] = out, _["value"] = sr.best, _["complete"] = sr.complete, _["nodes"] = sr.nodes);
}
