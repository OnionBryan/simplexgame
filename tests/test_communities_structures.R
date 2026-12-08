# Community detection (parity with the Forged-lab Go reference, known optima, guarantees), and games with
# coalition structures: Aumann-Dreze value, optimal structure by dynamic programming, stability and the
# other linear programs, each against hand-worked values, brute force or a theorem.

library(simplexgame)

fails <- character(0)
check <- function(ok, desc) {
  cat(sprintf("[%s] %s\n", if (isTRUE(ok)) "PASS" else "FAIL", desc))
  if (!isTRUE(ok)) fails <<- c(fails, desc)
}
near <- function(a, b, tol = 1e-9) isTRUE(all(abs(as.numeric(a) - as.numeric(b)) <= tol))
vec_of <- function(n, f) vapply(0:(2^n - 1), function(m) f(which(as.logical(intToBits(m)[1:n]))), 0)
same_partition <- function(a, b) identical(match(a, unique(a)), match(b, unique(b)))

## ---- Community detection ----
# Zachary's karate club (Zachary 1977), 34 nodes, 78 edges
kar <- matrix(c(1,2,1,3,1,4,1,5,1,6,1,7,1,8,1,9,1,11,1,12,1,13,1,14,1,18,1,20,1,22,1,32,2,3,2,4,2,8,2,14,2,18,2,20,2,22,2,31,
  3,4,3,8,3,9,3,10,3,14,3,28,3,29,3,33,4,8,4,13,4,14,5,7,5,11,6,7,6,11,6,17,7,17,9,31,9,33,9,34,10,34,14,34,15,33,15,34,16,33,16,34,
  19,33,19,34,20,34,21,33,21,34,23,33,23,34,24,26,24,28,24,30,24,33,24,34,25,26,25,28,25,32,26,32,27,30,27,34,28,34,29,32,29,34,
  30,33,30,34,31,33,31,34,32,33,32,34,33,34), ncol = 2, byrow = TRUE)
check(nrow(kar) == 78 && max(kar) == 34 && sum(kar == 34) == 17 && sum(kar == 1) == 16, "karate club: 78 edges, degrees 16 and 17 at the two hubs")

# Parity with Forged-lab forged/internal/analysis/community/community.go (go run on the unmodified source, 2026-11-17)
go_kar <- c(17,17,12,12,10,16,16,12,32,12,10,17,12,12,32,32,16,17,32,17,32,17,32,25,25,25,32,25,25,32,32,25,32,32)
r <- graph_communities(kar, "louvain_one_level")
check(same_partition(r$membership, go_kar) && near(r$modularity, 0.361357659435, 1e-11), "one-level Louvain = Go reference on the karate club (partition and Q)")
ii <- rep(0:39, each = 40); jj <- rep(0:39, times = 40)
keep <- ii < jj & (ii * 7 + jj * 13 + ii * jj) %% 11 < 2
w40 <- cbind(ii[keep] + 1, jj[keep] + 1, 1 + (ii[keep] + 2 * jj[keep]) %% 3)
go_w40 <- c(22,31,24,31,32,36,36,24,22,31,29,22,31,24,18,34,36,36,18,23,31,36,22,23,24,36,34,24,22,29,29,31,32,22,34,24,36,37,24,22)
r <- graph_communities(w40, "louvain_one_level", n = 40)
check(same_partition(r$membership, go_w40) && near(r$modularity, 0.360336303711, 1e-11), "one-level Louvain = Go reference on a weighted 40-node graph")
keepd <- ii != jj & (ii * 5 + jj * 3 + ii * jj) %% 13 < 2
d40 <- cbind(ii[keepd] + 1, jj[keepd] + 1, 1 + (2 * ii[keepd] + jj[keepd]) %% 4)
go_d40 <- c(39,17,24,17,27,31,27,20,39,39,31,24,17,39,27,24,20,17,31,24,20,20,31,31,24,17,39,27,24,20,27,31,27,20,39,39,31,24,27,39)
r <- graph_communities(d40, "louvain_one_level", directed = TRUE, n = 40)
check(same_partition(r$membership, go_d40) && near(r$modularity, 0.361063100137, 1e-11), "one-level directed Louvain = Go LouvainDirected on a 40-node digraph")
cl <- rbind(t(combn(5, 2)), t(combn(5, 2)) + 5, c(5, 6))
r <- graph_communities(cl, "louvain_one_level")
check(same_partition(r$membership, rep(1:2, each = 5)) && near(r$modularity, 0.452380952381, 1e-11), "one-level Louvain = Go reference on two 5-cliques joined by an edge")

# Modularity from the definition
tri2 <- rbind(c(1,2), c(2,3), c(1,3), c(4,5), c(5,6), c(4,6), c(3,4))
check(near(graph_modularity(tri2, c(1,1,1,2,2,2)), 2 * (3/7 - (7/14)^2)), "two triangles and a bridge: Q = 2 (3/7 - 1/4) = 5/14 by hand")
check(near(graph_modularity(tri2, rep(1, 6)), 0), "one community has modularity zero")
opt <- integer(34); opt[c(1,2,3,4,8,12,13,14,18,20,22)] <- 1; opt[c(5,6,7,11,17)] <- 2
opt[c(9,10,15,16,19,21,23,27,30,31,33,34)] <- 3; opt[c(24,25,26,28,29,32)] <- 4
q_opt <- graph_modularity(kar, opt)
check(near(q_opt, 0.4198, 5e-5), "karate club: the optimal four-community partition has Q = 0.4198 (Brandes et al. 2008)")
A <- matrix(0, 34, 34); A[kar] <- 1; A <- A + t(A)
check(near(graph_modularity(A, opt), q_opt), "adjacency matrix and edge list give the same modularity")

# Louvain, Leiden
for (m in c("louvain_one_level", "louvain", "leiden")) for (gname in c("kar", "w40")) {
  G <- if (gname == "kar") kar else w40; nn <- if (gname == "kar") 34 else 40
  r <- graph_communities(G, m, n = nn)
  check(near(r$modularity, graph_modularity(G, r$membership, n = nn), 1e-10), paste(m, gname, ": reported Q = Q recomputed from the definition"))
}
check(graph_communities(kar, "louvain")$modularity >= graph_communities(kar, "louvain_one_level")$modularity &&
      graph_communities(w40, "louvain", n = 40)$modularity >= graph_communities(w40, "louvain_one_level", n = 40)$modularity,
      "aggregation never lowers modularity below the one-level result")
check(near(graph_communities(kar, "louvain")$modularity, 0.4188, 5e-5), "karate club: Louvain reaches Q = 0.4188 (Blondel et al. 2008)")
set.seed(1)
best <- graph_communities(kar, "leiden", n_orders = 30)
check(near(best$modularity, q_opt, 1e-9) && same_partition(best$membership, opt), "karate club: Leiden over 30 node orders finds the known optimum")
check(all(best$modularity_runs <= q_opt + 1e-9) && best$agreement > 0.5 && best$agreement <= 1, "no run exceeds the known optimum; agreement index reported")
set.seed(6); conn <- TRUE; agree_q <- TRUE
for (rep in 1:25) {
  n <- 30; E <- t(combn(n, 2)); E <- E[runif(nrow(E)) < 0.12, , drop = FALSE]
  r <- graph_communities(E, "leiden", n = n)
  conn <- conn && all(r$connected); agree_q <- agree_q && near(r$modularity, graph_modularity(E, r$membership, n = n), 1e-10)
}
check(conn, "Leiden communities are internally connected (25 random graphs)")
check(agree_q, "Leiden reported Q = Q from the definition (25 random graphs)")
two <- rbind(c(1,2), c(2,3), c(1,3), c(4,5), c(5,6), c(4,6))
for (m in c("louvain", "leiden")) {
  r <- graph_communities(two, m)
  check(r$n_communities == 2 && near(r$modularity, 0.5) && same_partition(r$membership, c(1,1,1,2,2,2)), paste(m, ": two disjoint triangles are two communities, Q = 1/2"))
}
check(graph_communities(matrix(0, 4, 4))$n_communities == 4, "a graph with no edges: every node its own community")
# resolution limit (Fortunato and Barthelemy 2007): a ring of 30 five-cliques. Merging adjacent cliques in pairs
# has higher modularity than the 30 cliques themselves, so modularity at resolution 1 does not resolve them.
ring <- do.call(rbind, lapply(0:29, function(k) rbind(t(combn(5, 2)) + 5 * k, c(5 * k + 5, (5 * (k + 1)) %% 150 + 1))))
q_single <- graph_modularity(ring, rep(1:30, each = 5)); q_pairs <- graph_modularity(ring, rep(1:15, each = 10))
check(q_pairs > q_single, "ring of 30 cliques: pairs of cliques have higher modularity than the cliques (resolution limit)")
r1 <- graph_communities(ring, "leiden"); r4 <- graph_communities(ring, "leiden", resolution = 4)
check(r1$n_communities < 30 && r1$modularity >= q_single, "resolution 1 merges cliques")
check(r4$n_communities == 30 && same_partition(r4$membership, rep(1:30, each = 5)), "resolution 4 recovers the 30 cliques")
rd <- graph_communities(d40, "louvain", directed = TRUE, n = 40)
check(near(rd$modularity, graph_modularity(d40, rd$membership, directed = TRUE, n = 40), 1e-10) && rd$modularity >= 0.361063100137 - 1e-12,
      "directed Louvain with aggregation: Q from the Leicht-Newman definition, not below one level")
check(near(partition_agreement(c(1,1,2,2), c(5,5,9,9)), 1) && near(partition_agreement(c(1,1,2,2), c(1,2,1,2)), -0.5), "adjusted Rand index: 1 for a relabeling, -1/2 by hand for the crossed partition")
check(inherits(try(graph_communities(matrix(c(0, 1, 0, 0), 2)), silent = TRUE), "try-error"), "an asymmetric adjacency matrix is rejected for an undirected graph")
check(inherits(try(graph_communities(kar, "leiden", directed = TRUE), silent = TRUE), "try-error"), "directed Leiden is refused, not silently symmetrized")

## ---- Coalition structures ----
glove4 <- vec_of(4, function(S) min(sum(S <= 2), sum(S >= 3)))           # players 1, 2 hold left gloves; 3, 4 right
maj <- vec_of(3, function(S) as.numeric(length(S) >= 2))
set.seed(12); w <- runif(5, 1, 3); vconv <- vec_of(5, function(S) sum(w[S])^2)
rnd <- function(n) c(0, runif(2^n - 1, 0, 10))

# Aumann-Dreze
check(near(game_aumann_dreze(vconv, list(1:5))$allocations, game_shapley(vconv)$allocations), "Aumann-Dreze with the grand coalition = Shapley value")
check(near(game_aumann_dreze(vconv, as.list(1:5))$allocations, vconv[2^(0:4) + 1]), "Aumann-Dreze with singletons: each player gets v({i})")
check(near(game_aumann_dreze(glove4, list(c(1, 3), c(2, 4)))$allocations, rep(0.5, 4)), "glove game, matched pairs: 1/2 each")
check(near(game_aumann_dreze(glove4, c(1, 1, 2, 2))$allocations, rep(0, 4)), "glove game, same-hand blocks (membership vector): nothing to divide")
v6 <- rnd(6); ad <- game_aumann_dreze(v6, list(c(1, 4, 6), c(2, 3), 5))
check(near(sum(ad$allocations[c(1, 4, 6)]), v6[1 + 8 + 32 + 1]) && near(sum(ad$allocations[2:3]), v6[2 + 4 + 1]) && near(ad$allocations[5], v6[16 + 1]),
      "Aumann-Dreze is efficient within every block (random 6-player game)")
sub <- vec_of(3, function(T) v6[sum(2^(c(1, 4, 6)[T] - 1)) + 1])
check(near(ad$allocations[c(1, 4, 6)], game_shapley(sub)$allocations), "within a block it is the Shapley value of the restricted game")

# Optimal coalition structure
check(near(coalition_structure_optimal(vconv)$value, vconv[32]) && length(coalition_structure_optimal(vconv)$partition) == 1, "superadditive game: the grand coalition is optimal")
pairs4 <- vec_of(4, function(S) as.numeric(length(S) == 2))
o <- coalition_structure_optimal(pairs4)
check(near(o$value, 2) && all(lengths(o$partition) == 2), "v(S) = 1 for pairs only: two pairs, total 2")
all_partitions <- function(items) {
  if (length(items) == 1) return(list(list(items)))
  rest <- all_partitions(items[-1]); out <- list()
  for (p in rest) {
    out[[length(out) + 1]] <- c(list(items[1]), p)
    for (k in seq_along(p)) { q <- p; q[[k]] <- c(items[1], q[[k]]); out[[length(out) + 1]] <- q }
  }
  out
}
check(length(all_partitions(1:6)) == 203, "brute-force enumerator: Bell(6) = 203 partitions")
okv <- TRUE; okp <- TRUE
for (rep in 1:10) {
  v <- rnd(6); o <- coalition_structure_optimal(v)
  bf <- max(vapply(all_partitions(1:6), function(p) sum(vapply(p, function(b) v[sum(2^(b - 1)) + 1], 0)), 0))
  okv <- okv && near(o$value, bf, 1e-9); okp <- okp && near(sum(o$block_values), o$value, 1e-9) && identical(sort(unlist(o$partition)), 1:6)
}
check(okv, "dynamic program = brute force over all 203 partitions (10 random 6-player games)")
check(okp, "the returned partition attains the optimal value")
cover <- coalition_structure_optimal(rnd(5))$superadditive_cover
check(game_properties(cover)$superadditive, "the recursion's f is superadditive (the superadditive cover)")
check(near(coalition_structure_optimal(vconv)$superadditive_cover, vconv), "the cover of a superadditive game is the game itself")

# Stability of a partition
s1 <- game_partition_stability(glove4, list(c(1, 3), c(2, 4)))
check(s1$stable && near(s1$epsilon, 0, 1e-7) && near(s1$welfare_gap, 0) && s1$aumann_dreze_in_core, "glove game: matched pairs are stable, epsilon 0, Aumann-Dreze value in the core")
s2 <- game_partition_stability(glove4, list(c(1, 2), c(3, 4)))
check(!s2$stable && near(s2$epsilon, 2, 1e-7) && near(s2$welfare_gap, 2) && "{1,2,3,4}" %in% s2$blocking, "glove game: same-hand blocks are unstable by epsilon = 2; the grand coalition blocks")
s3 <- game_partition_stability(maj, list(c(1, 2), 3))
check(!s3$stable && near(s3$epsilon, 0.5, 1e-7) && near(s3$welfare_gap, 0), "majority game: the welfare-optimal partition {12},{3} is still unstable, epsilon 1/2 by hand")
s4 <- game_partition_stability(vconv, list(1:5))
check(s4$stable && s4$aumann_dreze_in_core, "convex game: the grand coalition is stable and the Shapley value is in the core")
set.seed(21); thm <- TRUE; nst <- 0
for (rep in 1:40) {
  n <- 4; v <- c(0, runif(2^n - 1, 0, 1) * vapply(1:(2^n - 1), function(m) sum(as.integer(intToBits(m)[1:n])), 0)^1.2)
  p <- sample(1:2, n, replace = TRUE); s <- game_partition_stability(v, p)
  if (isTRUE(s$stable)) { nst <- nst + 1; thm <- thm && s$welfare_gap <= 1e-6 }
  o <- coalition_structure_optimal(v); so <- game_partition_stability(v, o$partition)
  if (isTRUE(so$stable)) nst <- nst + 1
}
check(thm && nst > 0, "a stable partition is welfare-optimal (Aumann and Dreze 1974), on 40 random games")

# Core bounds and cost of stability
glove3 <- vec_of(3, function(S) as.numeric(1 %in% S && any(c(2, 3) %in% S)))
cb <- game_core_bounds(glove3)
check(cb$nonempty && near(cb$bounds, cbind(c(1, 0, 0), c(1, 0, 0)), 1e-7), "glove game: the core is the single point (1, 0, 0)")
cb5 <- game_core_bounds(vconv)
check(near(cb5$bounds[, "min"], vconv[2^(0:4) + 1], 1e-6) && near(cb5$bounds[, "max"], vconv[32] - vconv[32 - 2^(0:4)], 1e-6),
      "convex game: core payoffs range from v({i}) to v(N) - v(N minus i) (Shapley 1971)")
check(!game_core_bounds(maj)$nonempty, "majority game: empty core reported")
check(near(game_cost_of_stability(maj)$cost, 0.5, 1e-7), "majority game: cost of stability 1/2")
check(near(game_cost_of_stability(vec_of(4, function(S) as.numeric(length(S) >= 2)))$cost, 1, 1e-7), "four players, any pair wins: cost of stability 1")
check(near(game_cost_of_stability(vconv)$cost, 0, 1e-7) && near(game_cost_of_stability(glove3)$cost, 0, 1e-7), "balanced games need no subsidy")
set.seed(30); okc <- TRUE
for (rep in 1:15) { v <- rnd(4); cs <- game_cost_of_stability(v); lc <- game_least_core(v)$epsilon_star
  okc <- okc && ((cs$cost <= 1e-7) == (lc <= 1e-7)) && near(sum(cs$allocation), v[16] + cs$cost, 1e-6) }
check(okc, "cost of stability is zero exactly when the least-core epsilon is nonpositive (15 random games)")

# Correlated equilibrium
chA <- matrix(c(6, 2, 7, 0), 2, byrow = TRUE); chB <- t(chA)
ce <- correlated_equilibrium(chA, chB)
check(near(ce$distribution, matrix(c(1/2, 1/4, 1/4, 0), 2, byrow = TRUE), 1e-7) && near(c(ce$row_payoff, ce$col_payoff), c(5.25, 5.25), 1e-7),
      "chicken: the welfare-best correlated equilibrium is (1/2, 1/4; 1/4, 0), 5.25 each")
ne_best <- max(vapply(bimatrix_nash(chA, chB)$equilibria, function(e) e$row_payoff + e$col_payoff, 0))
check(ce$row_payoff + ce$col_payoff > ne_best + 1, "chicken: correlation beats every Nash equilibrium in total payoff")
mp <- correlated_equilibrium(matrix(c(1, -1, -1, 1), 2))
check(near(mp$distribution, matrix(0.25, 2, 2), 1e-7) && near(mp$row_payoff, 0, 1e-7), "matching pennies: the only correlated equilibrium is uniform")
pd <- matrix(c(3, 0, 5, 1), 2, byrow = TRUE)
check(near(correlated_equilibrium(pd, t(pd))$distribution, matrix(c(0, 0, 0, 1), 2), 1e-7), "prisoner's dilemma: all mass on defect, defect")
set.seed(33); okn <- TRUE
for (rep in 1:15) { A2 <- matrix(rnorm(9), 3); B2 <- matrix(rnorm(9), 3)
  best_ne <- max(vapply(bimatrix_nash(A2, B2)$equilibria, function(e) e$row_payoff + e$col_payoff, 0))
  c2 <- correlated_equilibrium(A2, B2); okn <- okn && c2$status == 0 && c2$row_payoff + c2$col_payoff >= best_ne - 1e-7 }
check(okn, "the welfare-best correlated equilibrium is at least as good as the best Nash equilibrium (15 random 3 x 3 games)")
set.seed(34); Z <- matrix(rnorm(12), 3)
check(near(correlated_equilibrium(Z, objective = "row")$row_payoff, solve_zerosum_matrix(Z)$value, 1e-6), "zero-sum game: correlated-equilibrium payoff = minimax value")

# The linear-program solver itself
r <- lp_solve(c(3, 5), rbind(c(1, 0), c(0, 2), c(3, 2)), rep("<=", 3), c(4, 12, 18), maximize = TRUE)
check(r$status == 0 && near(r$objective, 36, 1e-9) && near(r$solution, c(2, 6), 1e-9), "lp_solve: the Wyndor problem, optimum 36 at (2, 6) (Hillier and Lieberman)")
check(near(lp_solve(1, matrix(1), ">=", -3, free = TRUE)$objective, -3), "lp_solve: a free variable may be negative")
check(lp_solve(c(1, 1), rbind(c(1, 1), c(1, 1)), c("<=", ">="), c(1, 2))$status == 1, "lp_solve: an infeasible program is reported")
check(lp_solve(c(1, 0), matrix(c(1, -1), 1), ">=", 0, maximize = TRUE)$status == 1, "lp_solve: an unbounded program is reported")
r <- lp_solve(c(2, 3), rbind(c(1, 1), c(1, 2)), c(">=", ">="), c(4, 6))
check(near(r$objective, 10, 1e-9) && near(r$solution, c(2, 2), 1e-9), "lp_solve: a minimization with >= rows, optimum 10 at (2, 2)")

cat(sprintf("\n%d checks failed\n", length(fails)))
if (length(fails)) stop("FAILED: ", paste(fails, collapse = "; "))
