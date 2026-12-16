// dec.hpp — Discrete Exterior Calculus over an EXPLICIT simplicial complex.
//
// Cochains C^k are an Abelian group (a real vector space); the operators are
// composable LINEAR maps:
//   d_k : C^k -> C^{k+1}   exterior derivative (signed coboundary), d∘d = 0
//   *_k : C^k -> C^k       Hodge star (diagonal mass matrix, dual/primal vol)
//   δ_k : C^k -> C^{k-1}   codifferential = *_{k-1}^{-1} d_{k-1}^T *_k  (adjoint of d)
//   Δ_k = δ_{k+1}d_k + d_{k-1}δ_k   Hodge Laplacian
// With a positive metric, harmonic cochains represent H^k(complex; R).
// Floating nullity estimates free Betti numbers; it does not certify integral
// homology or retain torsion. Green/Stokes observations also retain curl.

#ifndef SG_DEC_HPP
#define SG_DEC_HPP

#include <cstddef>
#include <cstdint>
#include <map>
#include <utility>
#include <vector>

namespace sgdec {

// A signed sparse boundary matrix B_k : C_k -> C_{k-1} (rows = (k-1)-simplices,
// cols = k-simplices). entries[col] = list of (row, sign).
struct Boundary {
    int rows = 0, cols = 0;
    std::vector<std::vector<std::pair<int, int>>> col; // col[j] = {(row,sign)}
};

class SimplicialComplex {
public:
    // Build from a set of (top-level or any) simplices; the downward closure
    // (all faces) is added automatically. Each simplex is a vertex list (will
    // be sorted). dim = max simplex dimension.
    static SimplicialComplex from_simplices(const std::vector<std::vector<int>>& simplices);

    int dim() const { return (int)_bydim.size() - 1; }
    int count(int k) const { return (k >= 0 && k <= dim()) ? (int)_bydim[k].size() : 0; }

    // Boundary B_k. Preserve zero-map domains: B_0 is 0 x count(0),
    // and B_(dim+1) is count(dim) x 0. Negative degrees are 0 x 0.
    Boundary boundary(int k) const;

    // Combinatorial Hodge Laplacian L_k = B_{k+1} B_{k+1}^T + B_k^T B_k, dense
    // row-major (count(k) x count(k)). Unit metric (the topological Laplacian
    // whose nullity = beta_k). A weighted variant scales by Hodge weights.
    std::vector<double> hodge_laplacian(int k) const;

    // Betti number beta_k = dim ker(L_k) = nullity, from the Laplacian spectrum.
    int betti(int k) const;

    // Verify d_k ∘ d_{k-1} == 0 (equivalently ∂∂=0): returns max |entry| of the
    // composed operator (should be 0). A correctness invariant of the complex.
    long long dd_max(int k) const;

    // The k-simplex list (each sorted vertex vector), in index order.
    const std::vector<std::vector<int>>& simplices(int k) const { return _bydim[k]; }

    // Index of a k-simplex (given as a sorted vertex vector), or -1 if absent.
    int index_of(int k, const std::vector<int>& sorted_verts) const { return idx(k, sorted_verts); }

private:
    std::vector<std::vector<std::vector<int>>> _bydim;          // _bydim[k] = simplices
    std::vector<std::map<std::vector<int>, int>> _index;        // sorted-verts -> index
    int idx(int k, const std::vector<int>& s) const;
};

// Dense symmetric eigenvalues (Jacobi), ascending. A is n x n row-major,
// overwritten. Returns eigenvalues.
std::vector<double> symeig_jacobi(std::vector<double> A, int n);

// Same rotation, keeping the eigenvectors: vals ascending, vecs row-major
// n x n with vecs[i*n + j] = component j of eigenvector i, paired with
// vals[i]. Needed for spectral projectors P_i = v_i v_i^T; symeig_jacobi
// delegates here and drops the vectors.
void symeig_jacobi_full(std::vector<double> A, int n,
                        std::vector<double>& vals, std::vector<double>& vecs);

// Persistent Hodge Laplacian (Mémoli-Wan-Wang 2022, arXiv:2012.02808): for a
// simplicial PAIR K ⊆ L, the q-persistent Laplacian's nullity equals the
// q-persistent Betti number beta_q^{K,L} = rank(H_q(K) -> H_q(L)).
int persistent_betti(const std::vector<std::vector<int>>& K,
                     const std::vector<std::vector<int>>& L, int q);

} // namespace sgdec

#endif // SG_DEC_HPP
