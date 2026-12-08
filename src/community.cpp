// Community detection by modularity optimization.
//
// One-level local moving is a line-for-line port of Forged-lab forged/internal/analysis/community/community.go
// (Louvain and LouvainDirected): nodes are visited in index order, candidate communities in increasing label
// order, and a node moves only on a strict gain, so the result is identical to the Go reference on the same
// edge list. On top of it: the aggregation phase of Blondel et al. (2008), which the Go version leaves out
// ("one level suffices for v1"), and the refinement phase of Traag, Waltman and van Eck (2019) that turns
// Louvain into Leiden and guarantees connected communities.
//
// Undirected modularity (Newman and Girvan 2004; resolution gamma of Reichardt and Bornholdt 2006):
//   Q = sum_c [ L_c / m - gamma (D_c / 2m)^2 ]
// Directed modularity (Leicht and Newman 2008):
//   Q = (1/m) sum_ij [ A_ij - gamma kout_i kin_j / m ] delta(c_i, c_j)

#include <Rcpp.h>
#include <map>
#include <utility>
#include <vector>

using namespace Rcpp;

namespace {

struct WEdge { int u, v; double w; };

struct UGraph {
    int n = 0;
    std::vector<WEdge> edges;
    std::vector<std::vector<std::pair<int, double>>> adj;   // a self-loop appears twice, as in the Go reference
    std::vector<double> deg;
    double m2 = 0.0;                                        // 2m
    void build(int n_, const std::vector<WEdge>& e) {
        n = n_; edges = e;
        adj.assign(static_cast<std::size_t>(n), {});
        deg.assign(static_cast<std::size_t>(n), 0.0);
        m2 = 0.0;
        for (const WEdge& x : edges) {
            adj[static_cast<std::size_t>(x.u)].push_back({x.v, x.w});
            adj[static_cast<std::size_t>(x.v)].push_back({x.u, x.w});
            deg[static_cast<std::size_t>(x.u)] += x.w;
            deg[static_cast<std::size_t>(x.v)] += x.w;
            m2 += 2 * x.w;
        }
    }
};

// Greedy local moving from the partition in comm (labels are node indices). Returns whether any node moved.
bool local_move(const UGraph& G, std::vector<int>& comm, double gamma) {
    const std::size_t n = static_cast<std::size_t>(G.n);
    std::vector<double> sigma(n, 0.0);
    for (std::size_t v = 0; v < n; ++v) sigma[static_cast<std::size_t>(comm[v])] += G.deg[v];
    bool any = false, improved = true;
    while (improved) {
        improved = false;
        for (std::size_t v = 0; v < n; ++v) {
            const int cv = comm[v];
            sigma[static_cast<std::size_t>(cv)] -= G.deg[v];
            std::map<int, double> k_in;
            for (const auto& e : G.adj[v])
                if (static_cast<std::size_t>(e.first) != v) k_in[comm[static_cast<std::size_t>(e.first)]] += e.second;
            const auto own = k_in.find(cv);
            int best_c = cv;
            double best_gain = (own == k_in.end() ? 0.0 : own->second) - gamma * sigma[static_cast<std::size_t>(cv)] * G.deg[v] / G.m2;
            for (const auto& kv : k_in) {
                const double gain = kv.second - gamma * sigma[static_cast<std::size_t>(kv.first)] * G.deg[v] / G.m2;
                if (gain > best_gain) { best_gain = gain; best_c = kv.first; }
            }
            sigma[static_cast<std::size_t>(best_c)] += G.deg[v];
            if (best_c != cv) { comm[v] = best_c; improved = true; any = true; }
        }
    }
    return any;
}

// Leiden refinement: inside each community of comm, start from singletons and merge a node only into a
// sub-community of its own community, only when both the node and the sub-community are well connected to
// the rest of the community (Traag, Waltman and van Eck 2019, Algorithm A.2, greedy selection).
std::vector<int> refine(const UGraph& G, const std::vector<int>& comm, double gamma) {
    const std::size_t n = static_cast<std::size_t>(G.n);
    std::vector<double> k_comm(n, 0.0), k_sub(G.deg), ext(n, 0.0);
    std::vector<int> ref(n), size(n, 1);
    for (std::size_t v = 0; v < n; ++v) {
        ref[v] = static_cast<int>(v);
        k_comm[static_cast<std::size_t>(comm[v])] += G.deg[v];
        for (const auto& e : G.adj[v])
            if (static_cast<std::size_t>(e.first) != v && comm[static_cast<std::size_t>(e.first)] == comm[v]) ext[v] += e.second;
    }
    std::vector<double> ext_sub(ext);                       // weight from a sub-community to the rest of its community
    for (std::size_t v = 0; v < n; ++v) {
        if (size[static_cast<std::size_t>(ref[v])] != 1) continue;               // already merged with others
        const double kc = k_comm[static_cast<std::size_t>(comm[v])];
        if (ext[v] < gamma * G.deg[v] * (kc - G.deg[v]) / G.m2) continue;        // v not well connected
        std::map<int, double> w_sub;
        for (const auto& e : G.adj[v]) {
            const std::size_t u = static_cast<std::size_t>(e.first);
            if (u != v && comm[u] == comm[v]) w_sub[ref[u]] += e.second;
        }
        int best = -1; double best_gain = 0.0;
        for (const auto& kv : w_sub) {
            const std::size_t s = static_cast<std::size_t>(kv.first);
            if (kv.first == ref[v]) continue;
            if (ext_sub[s] < gamma * k_sub[s] * (kc - k_sub[s]) / G.m2) continue;  // sub-community not well connected
            const double gain = kv.second - gamma * G.deg[v] * k_sub[s] / G.m2;
            if (gain >= 0.0 && (best < 0 || gain > best_gain)) { best = kv.first; best_gain = gain; }
        }
        if (best < 0) continue;
        const std::size_t s = static_cast<std::size_t>(best);
        ext_sub[s] += ext[v] - 2 * w_sub[best];
        k_sub[s] += G.deg[v];
        size[s] += 1;
        size[v] = 0;
        ref[v] = best;
    }
    return ref;
}

// Collapse each group of `part` to one node; `index` receives each node's new index (groups in label order).
UGraph aggregate(const UGraph& G, const std::vector<int>& part, std::vector<int>& index) {
    std::map<int, int> id;
    for (int c : part) id.emplace(c, 0);
    int k = 0;
    for (auto& kv : id) kv.second = k++;
    index.resize(part.size());
    for (std::size_t v = 0; v < part.size(); ++v) index[v] = id[part[v]];
    std::map<std::pair<int, int>, double> acc;
    for (const WEdge& e : G.edges) {
        int a = index[static_cast<std::size_t>(e.u)], b = index[static_cast<std::size_t>(e.v)];
        if (a > b) std::swap(a, b);
        acc[{a, b}] += e.w;
    }
    std::vector<WEdge> ne;
    ne.reserve(acc.size());
    for (const auto& kv : acc) ne.push_back({kv.first.first, kv.first.second, kv.second});
    UGraph H; H.build(k, ne);
    return H;
}

double modularity_undirected(const UGraph& G, const std::vector<int>& comm, double gamma) {
    if (G.m2 == 0) return 0.0;
    std::map<int, double> inside, deg_sum;
    for (const WEdge& e : G.edges)
        if (comm[static_cast<std::size_t>(e.u)] == comm[static_cast<std::size_t>(e.v)]) inside[comm[static_cast<std::size_t>(e.u)]] += e.w;
    for (std::size_t v = 0; v < comm.size(); ++v) deg_sum[comm[v]] += G.deg[v];
    const double m = G.m2 / 2;
    double q = 0.0;
    for (const auto& kv : deg_sum) {
        const auto it = inside.find(kv.first);
        q += (it == inside.end() ? 0.0 : it->second) / m - gamma * (kv.second / G.m2) * (kv.second / G.m2);
    }
    return q;
}

struct DGraph {
    int n = 0;
    std::vector<WEdge> edges;
    std::vector<std::vector<std::pair<int, double>>> out_adj, in_adj;
    std::vector<double> kout, kin;
    double m = 0.0;
    void build(int n_, const std::vector<WEdge>& e) {
        n = n_; edges = e;
        out_adj.assign(static_cast<std::size_t>(n), {}); in_adj.assign(static_cast<std::size_t>(n), {});
        kout.assign(static_cast<std::size_t>(n), 0.0); kin.assign(static_cast<std::size_t>(n), 0.0);
        m = 0.0;
        for (const WEdge& x : edges) {
            kout[static_cast<std::size_t>(x.u)] += x.w;
            kin[static_cast<std::size_t>(x.v)] += x.w;
            m += x.w;
            out_adj[static_cast<std::size_t>(x.u)].push_back({x.v, x.w});
            in_adj[static_cast<std::size_t>(x.v)].push_back({x.u, x.w});
        }
    }
};

bool local_move_directed(const DGraph& G, std::vector<int>& comm, double gamma) {
    const std::size_t n = static_cast<std::size_t>(G.n);
    std::vector<double> s_in(n, 0.0), s_out(n, 0.0);
    for (std::size_t v = 0; v < n; ++v) {
        s_in[static_cast<std::size_t>(comm[v])] += G.kin[v];
        s_out[static_cast<std::size_t>(comm[v])] += G.kout[v];
    }
    bool any = false, improved = true;
    while (improved) {
        improved = false;
        for (std::size_t v = 0; v < n; ++v) {
            const int cv = comm[v];
            s_in[static_cast<std::size_t>(cv)] -= G.kin[v];
            s_out[static_cast<std::size_t>(cv)] -= G.kout[v];
            std::map<int, std::pair<double, double>> link;   // community -> (weight v->c, weight c->v)
            link[cv];
            for (const auto& e : G.out_adj[v])
                if (static_cast<std::size_t>(e.first) != v) link[comm[static_cast<std::size_t>(e.first)]].first += e.second;
            for (const auto& e : G.in_adj[v])
                if (static_cast<std::size_t>(e.first) != v) link[comm[static_cast<std::size_t>(e.first)]].second += e.second;
            auto gain = [&](int c) {
                const auto& l = link[c];
                const std::size_t cs = static_cast<std::size_t>(c);
                return (l.first + l.second) - gamma * (G.kout[v] * s_in[cs] + G.kin[v] * s_out[cs]) / G.m;
            };
            int best_c = cv;
            double best_gain = gain(cv);
            for (const auto& kv : link) {
                const double g = gain(kv.first);
                if (g > best_gain) { best_gain = g; best_c = kv.first; }
            }
            s_in[static_cast<std::size_t>(best_c)] += G.kin[v];
            s_out[static_cast<std::size_t>(best_c)] += G.kout[v];
            if (best_c != cv) { comm[v] = best_c; improved = true; any = true; }
        }
    }
    return any;
}

DGraph aggregate_directed(const DGraph& G, const std::vector<int>& part, std::vector<int>& index) {
    std::map<int, int> id;
    for (int c : part) id.emplace(c, 0);
    int k = 0;
    for (auto& kv : id) kv.second = k++;
    index.resize(part.size());
    for (std::size_t v = 0; v < part.size(); ++v) index[v] = id[part[v]];
    std::map<std::pair<int, int>, double> acc;
    for (const WEdge& e : G.edges) acc[{index[static_cast<std::size_t>(e.u)], index[static_cast<std::size_t>(e.v)]}] += e.w;
    std::vector<WEdge> ne;
    for (const auto& kv : acc) ne.push_back({kv.first.first, kv.first.second, kv.second});
    DGraph H; H.build(k, ne);
    return H;
}

double modularity_directed(const DGraph& G, const std::vector<int>& comm, double gamma) {
    if (G.m == 0) return 0.0;
    double intra = 0.0;
    for (const WEdge& e : G.edges)
        if (comm[static_cast<std::size_t>(e.u)] == comm[static_cast<std::size_t>(e.v)]) intra += e.w;
    std::map<int, double> out_sum, in_sum;
    for (std::size_t v = 0; v < comm.size(); ++v) { out_sum[comm[v]] += G.kout[v]; in_sum[comm[v]] += G.kin[v]; }
    double null = 0.0;
    for (const auto& kv : out_sum) null += kv.second * in_sum[kv.first];
    return intra / G.m - gamma * null / (G.m * G.m);
}

}  // namespace

// method: 0 = one level of local moving (the Go reference), 1 = Louvain (with aggregation), 2 = Leiden.
// U, V are 0-based node indices. Returns community labels (node indices, not renumbered), Q, and the level count.
// [[Rcpp::export]]
List c_community(int n, IntegerVector U, IntegerVector V, NumericVector W, bool directed, int method, double gamma) {
    if (n < 1) stop("the graph needs at least one node");
    if (U.size() != V.size() || U.size() != W.size()) stop("U, V and W must have the same length");
    if (method < 0 || method > 2) stop("unknown method");
    if (directed && method == 2) stop("Leiden refinement is implemented for undirected graphs");
    std::vector<WEdge> edges;
    edges.reserve(static_cast<std::size_t>(U.size()));
    for (R_xlen_t i = 0; i < U.size(); ++i) {
        if (U[i] < 0 || U[i] >= n || V[i] < 0 || V[i] >= n) stop("edge endpoints must lie in 0..n-1");
        if (!(W[i] >= 0)) stop("edge weights must be nonnegative");
        edges.push_back({U[i], V[i], W[i]});
    }
    std::vector<int> member(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) member[static_cast<std::size_t>(i)] = i;
    int levels = 0;
    double q = 0.0;

    if (directed) {
        DGraph G0; G0.build(n, edges);
        if (G0.m > 0) {
            DGraph G = G0;
            std::vector<int> node_of(member);               // original node -> node of the current level
            for (;;) {
                std::vector<int> comm(static_cast<std::size_t>(G.n));
                for (int i = 0; i < G.n; ++i) comm[static_cast<std::size_t>(i)] = i;
                const bool moved = local_move_directed(G, comm, gamma);
                ++levels;
                if (!moved && levels > 1) break;
                if (method == 0) {
                    for (std::size_t v = 0; v < member.size(); ++v) member[v] = comm[static_cast<std::size_t>(node_of[v])];
                    break;
                }
                std::vector<int> index;
                DGraph H = aggregate_directed(G, comm, index);
                for (std::size_t v = 0; v < member.size(); ++v) node_of[v] = index[static_cast<std::size_t>(node_of[v])];
                member = node_of;
                if (!moved || H.n == G.n) break;
                G = H;
            }
            q = modularity_directed(G0, member, gamma);
        }
    } else {
        UGraph G0; G0.build(n, edges);
        if (G0.m2 > 0) {
            UGraph G = G0;
            std::vector<int> node_of(member);
            std::vector<int> comm(member);                  // partition of the current level's nodes
            for (;;) {
                const bool moved = local_move(G, comm, gamma);
                ++levels;
                if (method == 0) {
                    for (std::size_t v = 0; v < member.size(); ++v) member[v] = comm[static_cast<std::size_t>(node_of[v])];
                    break;
                }
                const std::vector<int> part = (method == 2) ? refine(G, comm, gamma) : comm;
                std::vector<int> index;
                UGraph H = aggregate(G, part, index);
                // each aggregate node starts in the (unrefined) community of its members
                std::vector<int> next(static_cast<std::size_t>(H.n), 0);
                std::map<int, int> first_node;              // community label -> an aggregate node inside it
                for (std::size_t v = 0; v < part.size(); ++v) {
                    const int a = index[v];
                    const auto it = first_node.find(comm[v]);
                    if (it == first_node.end()) first_node[comm[v]] = a;
                    else if (a < it->second) it->second = a;
                }
                for (std::size_t v = 0; v < part.size(); ++v) next[static_cast<std::size_t>(index[v])] = first_node[comm[v]];
                for (std::size_t v = 0; v < member.size(); ++v) {
                    const std::size_t cur = static_cast<std::size_t>(node_of[v]);
                    member[v] = comm[cur];
                    node_of[v] = index[cur];
                }
                (void)moved;
                if (H.n == G.n) break;                      // nothing was merged: the partition is final
                G = H;
                comm = next;
            }
            q = modularity_undirected(G0, member, gamma);
        }
    }
    return List::create(_["membership"] = IntegerVector(member.begin(), member.end()), _["modularity"] = q, _["levels"] = levels);
}
