# The exact modularity search, the Forged-lab optimization kernels (linear program, KKT quadratic program,
# dynamic programs) and the semiring algebra, each against brute force, a textbook value or a theorem.

library(simplexgame)

fails <- character(0)
check <- function(ok, desc) {
  cat(sprintf("[%s] %s\n", if (isTRUE(ok)) "PASS" else "FAIL", desc))
  if (!isTRUE(ok)) fails <<- c(fails, desc)
}
near <- function(a, b, tol = 1e-9) isTRUE(all(abs(as.numeric(a) - as.numeric(b)) <= tol))
same_partition <- function(a, b) identical(match(a, unique(a)), match(b, unique(b)))

check(simd_backend() %in% c("neon", "avx2-fma", "sse2", "scalar"), paste("vector backend reported:", simd_backend()))

## ---- Exact modularity ----
all_memberships <- function(n) {                         # restricted growth strings: every partition once
  out <- list(1L)
  for (i in 2:n) out <- unlist(lapply(out, function(m) lapply(seq_len(max(m) + 1), function(c) c(m, c))), recursive = FALSE)
  out
}
check(length(all_memberships(7)) == 877, "brute-force enumerator: Bell(7) = 877 partitions")
set.seed(101); ok <- TRUE; okp <- TRUE
for (rep in 1:12) {
  n <- 8; E <- t(combn(n, 2)); E <- E[runif(nrow(E)) < 0.4, , drop = FALSE]; if (nrow(E) < 3) next
  E <- cbind(E, if (rep %% 2) 1 else sample(1:3, nrow(E), replace = TRUE)); gam <- if (rep %% 3 == 0) 1.7 else 1
  bf <- max(vapply(all_memberships(n), function(m) graph_modularity(E, m, gam, n = n), 0))
  ex <- graph_modularity_exact(E, resolution = gam, n = n)
  ok <- ok && near(ex$modularity, bf, 1e-10); okp <- okp && ex$proven
}
check(ok, "exact search = brute force over all 4,140 partitions (12 graphs of 8 nodes, weighted and at resolution 1.7)")
check(okp, "each of those searches completed, so the optimum is proven")
kar <- matrix(c(1,2,1,3,1,4,1,5,1,6,1,7,1,8,1,9,1,11,1,12,1,13,1,14,1,18,1,20,1,22,1,32,2,3,2,4,2,8,2,14,2,18,2,20,2,22,2,31,
  3,4,3,8,3,9,3,10,3,14,3,28,3,29,3,33,4,8,4,13,4,14,5,7,5,11,6,7,6,11,6,17,7,17,9,31,9,33,9,34,10,34,14,34,15,33,15,34,16,33,16,34,
  19,33,19,34,20,34,21,33,21,34,23,33,23,34,24,26,24,28,24,30,24,33,24,34,25,26,25,28,25,32,26,32,27,30,27,34,28,34,29,32,29,34,
  30,33,30,34,31,33,31,34,32,33,32,34,33,34), ncol = 2, byrow = TRUE)
opt <- integer(34); opt[c(1,2,3,4,8,12,13,14,18,20,22)] <- 1; opt[c(5,6,7,11,17)] <- 2
opt[c(9,10,15,16,19,21,23,27,30,31,33,34)] <- 3; opt[c(24,25,26,28,29,32)] <- 4
set.seed(1); exk <- graph_modularity_exact(kar)
check(exk$proven && near(exk$modularity, 0.4197896, 1e-7) && same_partition(exk$membership, opt),
      "karate club: Q = 0.4198 with the four known communities is proven optimal (Brandes et al. 2008)")
set.seed(55); never <- TRUE; proved <- TRUE
for (rep in 1:15) { n <- 14; E <- t(combn(n, 2)); E <- E[runif(nrow(E)) < 0.25, , drop = FALSE]
  ex <- graph_modularity_exact(E, n = n); proved <- proved && ex$proven
  for (m in c("louvain", "leiden")) never <- never && graph_communities(E, m, n = n)$modularity <= ex$modularity + 1e-10 }
check(never && proved, "Louvain and Leiden never exceed the proven optimum (15 random 14-node graphs)")
lim <- graph_modularity_exact(kar, max_nodes = 20)
check(!lim$proven && lim$modularity >= lim$heuristic_modularity - 1e-12, "a search cut off by the node limit says so and keeps the best partition found")
check(graph_modularity_exact(matrix(0, 3, 3))$proven, "a graph with no edges is handled")

## ---- Linear program with shadow prices ----
A <- rbind(c(1, 0), c(0, 2), c(3, 2)); b <- c(4, 12, 18)
r <- lp_max_le(c(3, 5), A, b)
check(r$status == 0 && near(r$objective, 36) && near(r$solution, c(2, 6)), "Wyndor problem: optimum 36 at (2, 6) (Hillier and Lieberman)")
check(near(r$shadow_prices, c(0, 1.5, 1)) && near(r$objective_check, 36), "Wyndor problem: shadow prices (0, 3/2, 1); both tableaus agree")
h <- 1e-3; r2 <- lp_max_le(c(3, 5), A, b + c(0, h, 0))
check(near((r2$objective - r$objective) / h, r$shadow_prices[2], 1e-7), "a shadow price is the change in the optimum per unit of its right-hand side")
check(near(sum(r$shadow_prices * b), r$objective), "strong duality: b'y = c'x at the optimum")
check(lp_max_le(c(1, 1), matrix(c(1, -1), 1), 1)$status == -1, "an unbounded product-mix program is reported")
set.seed(7); okl <- TRUE
for (rep in 1:30) { n <- sample(2:6, 1); m <- sample(2:6, 1); Ar <- matrix(runif(m * n, 0.1, 4), m); br <- runif(m, 1, 20); cr <- runif(n, 0, 5)
  a1 <- lp_max_le(cr, Ar, br); a2 <- lp_solve(cr, Ar, rep("<=", m), br, maximize = TRUE)
  okl <- okl && near(a1$objective, a2$objective, 1e-7) && near(a1$objective, a1$objective_check, 1e-7) && all(Ar %*% a1$solution <= br + 1e-7) }
check(okl, "Forged single-phase simplex, the gt tableau and the two-phase solver agree (30 random programs)")

## ---- Quadratic program by the KKT system ----
q <- qp_equality(2 * diag(2), c(0, 0), matrix(1, 1, 2), 1)
check(q$status == 0 && near(q$solution, c(0.5, 0.5)) && near(q$objective, 0.5) && near(q$multipliers, 1), "min x^2 + y^2 on x + y = 1: (1/2, 1/2), value 1/2, multiplier 1")
qh <- qp_equality(2 * diag(2), c(0, 0), matrix(1, 1, 2), 1 + 1e-4)
check(near((qh$objective - q$objective) / 1e-4, q$multipliers, 1e-3), "the multiplier is the sensitivity of the optimal value to the right-hand side")
set.seed(8); okq <- TRUE
for (rep in 1:20) { n <- sample(2:8, 1); m <- sample(0:min(2, n - 1), 1); G <- matrix(rnorm(n * n), n); Q <- crossprod(G) + diag(n); cc <- rnorm(n)
  Am <- matrix(rnorm(m * n), m, n); bm <- rnorm(m); s <- qp_equality(Q, cc, Am, bm)
  K <- rbind(cbind(Q, -t(Am)), cbind(Am, matrix(0, m, m))); ref <- solve(K, c(-cc, bm))
  okq <- okq && near(c(s$solution, s$multipliers), ref, 1e-8) && (m == 0 || near(Am %*% s$solution, bm, 1e-8)) }
check(okq, "KKT solve = R's solve on the same system; constraints hold (20 random programs)")
check(near(qp_equality(diag(c(2, 4)), c(-2, -8))$solution, c(1, 2)), "unconstrained: Q x = -c")
check(qp_equality(matrix(0, 2, 2), c(1, 1), matrix(1, 1, 2), 1)$status == -1, "a singular KKT matrix is reported")

## ---- Dynamic programs ----
k <- dp_knapsack(c(1, 3, 4, 5), c(1, 4, 5, 7), 7)
check(near(k$value, 9) && identical(as.integer(k$items), c(2L, 3L)), "knapsack: weights (1,3,4,5), values (1,4,5,7), capacity 7 -> 9 with items 2 and 3")
set.seed(9); okk <- TRUE
for (rep in 1:25) { n <- sample(3:10, 1); w <- sample(1:9, n, replace = TRUE); v <- runif(n, 1, 10); cap <- sample(5:25, 1)
  bf <- max(vapply(0:(2^n - 1), function(m) { s <- as.logical(intToBits(m)[1:n]); if (sum(w[s]) <= cap) sum(v[s]) else -Inf }, 0))
  r <- dp_knapsack(w, v, cap); okk <- okk && near(r$value, bf) && sum(w[r$items]) <= cap && near(sum(v[r$items]), r$value) }
check(okk, "knapsack = brute force over all subsets; the chosen items fit and attain the value (25 instances)")
ret <- rbind(c(0, 5, 9, 12), c(0, 4, 9, 13), c(0, 6, 8, 9))
al <- dp_allocate(ret, 3)
check(near(al$value, 15) && sum(al$allocation) <= 3, "allocation of 3 units over three stages: best total 15 by hand (1 + 2 + 0 or 0 + 2 + 1)")
set.seed(10); oka <- TRUE
for (rep in 1:20) { st <- sample(2:4, 1); bud <- sample(2:6, 1); R <- cbind(0, t(apply(matrix(runif(st * bud, 0, 5), st), 1, cumsum)))
  grid <- as.matrix(expand.grid(rep(list(0:bud), st))); grid <- grid[rowSums(grid) <= bud, , drop = FALSE]
  bf <- max(apply(grid, 1, function(x) sum(R[cbind(seq_len(st), x + 1)])))
  r <- dp_allocate(R, bud); oka <- oka && near(r$value, bf) && near(sum(R[cbind(seq_len(st), r$allocation + 1)]), r$value) }
check(oka, "allocation = brute force over all splits of the budget (20 instances)")

## ---- Semirings ----
W <- matrix(Inf, 4, 4); diag(W) <- 0; W[1, 2] <- 3; W[2, 3] <- 1; W[1, 3] <- 7; W[3, 4] <- 2; W[4, 1] <- 1
D <- semiring_closure(W, "min_plus")
check(near(D[1, 3], 4) && near(D[1, 4], 6) && near(D[3, 1], 3) && near(D[2, 1], 4), "min-plus closure: shortest paths on a 4-node digraph by hand")
set.seed(11); n <- 7; Wr <- matrix(runif(n * n, 1, 9), n); Wr[runif(n * n) < 0.4] <- Inf; diag(Wr) <- 0
P <- Wr; for (s in 1:n) P <- semiring_matmul(P, Wr, "min_plus")
check(near(semiring_closure(Wr, "min_plus")[is.finite(P)], P[is.finite(P)]), "closure = repeated min-plus squaring of the weight matrix (paths of at most n edges)")
bf <- Wr; for (kk in 1:n) for (i in 1:n) for (j in 1:n) bf[i, j] <- min(bf[i, j], bf[i, kk] + bf[kk, j])
check(identical(semiring_closure(Wr, "min_plus"), bf), "closure = Floyd-Warshall written out in R")
dag <- matrix(-Inf, 5, 5); diag(dag) <- 0; dag[1, 2] <- 3; dag[1, 3] <- 2; dag[2, 4] <- 4; dag[3, 4] <- 6; dag[4, 5] <- 1
check(near(semiring_closure(dag, "max_plus")[1, 5], 9), "max-plus closure: the critical path 1-3-4-5 has length 9")
cap <- matrix(-Inf, 4, 4); diag(cap) <- Inf; cap[1, 2] <- 5; cap[2, 4] <- 3; cap[1, 3] <- 4; cap[3, 4] <- 4
check(near(semiring_closure(cap, "bottleneck")[1, 4], 4), "bottleneck closure: the widest path 1-3-4 has width 4")
pr <- matrix(0, 3, 3); diag(pr) <- 1; pr[1, 2] <- 0.9; pr[2, 3] <- 0.5; pr[1, 3] <- 0.4
check(near(semiring_closure(pr, "viterbi")[1, 3], 0.45), "Viterbi closure: the most probable path 1-2-3 has probability 0.45")
adj <- matrix(0, 4, 4); diag(adj) <- 1; adj[1, 2] <- adj[2, 3] <- 1
check(identical(semiring_closure(adj, "boolean"), rbind(c(1, 1, 1, 0), c(0, 1, 1, 0), c(0, 0, 1, 0), c(0, 0, 0, 1)) + 0), "boolean closure: reachability")
X <- matrix(rnorm(12), 3); Y <- matrix(rnorm(8), 4)
check(near(semiring_matmul(X, Y, "max_plus"), outer(1:3, 1:2, Vectorize(function(i, j) max(X[i, ] + Y[, j])))), "max-plus product from the definition")
check(near(semiring_matmul(X, Y, "log"), log(exp(X) %*% exp(Y)), 1e-10), "log-semiring product = log of the ordinary product of exponentials")
neg <- matrix(Inf, 2, 2); diag(neg) <- 0; neg[1, 2] <- 1; neg[2, 1] <- -3
check(inherits(try(semiring_closure(neg, "min_plus"), silent = TRUE), "try-error"), "a negative cycle is refused, not silently returned")

cat(sprintf("\n%d checks failed\n", length(fails)))
if (length(fails)) stop("FAILED: ", paste(fails, collapse = "; "))
