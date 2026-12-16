# Community detection on the package's own C++ (src/community.cpp), partitions, and their comparison.

# Edge list (0-based u, v and weight w) from an adjacency matrix or a 2- or 3-column edge matrix.
.graph_edges <- function(graph, n = NULL, directed = FALSE) {
  if (is.data.frame(graph)) graph <- as.matrix(graph)
  if (!is.matrix(graph) || !is.numeric(graph)) stop("graph must be a numeric adjacency matrix or an edge matrix (u, v[, weight])")
  square <- nrow(graph) == ncol(graph) && (ncol(graph) > 3 || is.null(n) || n == nrow(graph))
  if (square && !(ncol(graph) %in% 2:3 && !is.null(n) && n != nrow(graph))) {
    A <- graph; n <- nrow(A)
    if (anyNA(A) || any(A < 0)) stop("adjacency weights must be nonnegative and not missing")
    if (!directed) {
      if (!isTRUE(all.equal(A, t(A), check.attributes = FALSE))) stop("an undirected graph needs a symmetric adjacency matrix; set directed = TRUE otherwise")
      idx <- which(A != 0 & upper.tri(A, diag = TRUE), arr.ind = TRUE)
    } else idx <- which(A != 0, arr.ind = TRUE)
    idx <- idx[order(idx[, 1], idx[, 2]), , drop = FALSE]
    return(list(n = n, u = idx[, 1] - 1L, v = idx[, 2] - 1L, w = A[idx]))
  }
  if (!(ncol(graph) %in% 2:3)) stop("an edge matrix has two columns (u, v) or three (u, v, weight)")
  u <- graph[, 1]; v <- graph[, 2]; w <- if (ncol(graph) == 3) graph[, 3] else rep(1, nrow(graph))
  if (is.null(n)) n <- max(u, v)
  if (anyNA(graph) || any(u != round(u)) || any(v != round(v)) || any(u < 1 | u > n | v < 1 | v > n)) stop("edges must name nodes 1..n")
  if (any(w < 0)) stop("edge weights must be nonnegative")
  list(n = as.integer(n), u = as.integer(u) - 1L, v = as.integer(v) - 1L, w = as.numeric(w))
}

# Relabel a membership vector 1..k in order of first appearance.
.relabel <- function(m) match(m, unique(m))

#' Modularity of a Partition
#'
#' Undirected: Q = sum over communities of L_c / m - gamma (D_c / 2m)^2, with L_c the weight inside
#' community c, D_c its total degree and m the total edge weight (Newman and Girvan 2004; the resolution
#' gamma of Reichardt and Bornholdt 2006). Directed: Q = (1/m) sum_ij (A_ij - gamma kout_i kin_j / m)
#' over pairs in the same community (Leicht and Newman 2008). Computed directly from the definition, in R,
#' independently of the optimizer.
#'
#' @param graph Numeric adjacency matrix, or an edge matrix with columns (u, v) or (u, v, weight), nodes 1..n.
#'   A 2 x 2 or 3 x 3 matrix is read as an adjacency matrix unless `n` is given and differs from its size.
#' @param membership Community label of each node.
#' @param resolution Resolution parameter gamma (1 = standard modularity).
#' @param directed Treat the graph as directed.
#' @param n Number of nodes when `graph` is an edge matrix (default: the largest node named).
#' @return Q.
#' @references Newman, M. E. J., and Girvan, M. (2004). Finding and evaluating community structure in
#'   networks. Physical Review E 69, 026113. Reichardt, J., and Bornholdt, S. (2006). Statistical mechanics
#'   of community detection. Physical Review E 74, 016110. Leicht, E. A., and Newman, M. E. J. (2008).
#'   Community structure in directed networks. Physical Review Letters 100, 118703.
#' @examples
#' # Two triangles connected by a single bridge edge
#' A <- matrix(0, 6, 6)
#' A[1:3, 1:3] <- 1; A[4:6, 4:6] <- 1; A[3, 4] <- A[4, 3] <- 1; diag(A) <- 0
#' graph_modularity(A, c(1, 1, 1, 2, 2, 2))
#' @export
graph_modularity <- function(graph, membership, resolution = 1, directed = FALSE, n = NULL) {
  g <- .graph_edges(graph, n, directed)
  if (length(membership) != g$n) stop("membership must have one entry per node")
  cu <- membership[g$u + 1]; cv <- membership[g$v + 1]
  m <- sum(g$w)
  if (m == 0) return(0)
  if (directed) {
    kout <- tapply(g$w, factor(g$u + 1, levels = seq_len(g$n)), sum); kout[is.na(kout)] <- 0
    kin <- tapply(g$w, factor(g$v + 1, levels = seq_len(g$n)), sum); kin[is.na(kin)] <- 0
    out_c <- tapply(as.numeric(kout), membership, sum); in_c <- tapply(as.numeric(kin), membership, sum)
    return(sum(g$w[cu == cv]) / m - resolution * sum(out_c * in_c) / m^2)
  }
  deg <- numeric(g$n)
  for (k in seq_along(g$w)) { deg[g$u[k] + 1] <- deg[g$u[k] + 1] + g$w[k]; deg[g$v[k] + 1] <- deg[g$v[k] + 1] + g$w[k] }
  sum(g$w[cu == cv]) / m - resolution * sum((tapply(deg, membership, sum) / (2 * m))^2)
}

#' Community Detection: Louvain and Leiden
#'
#' Maximizes modularity by greedy local moving of nodes (Blondel et al. 2008), optionally followed by
#' aggregation of communities into nodes and repetition ("louvain"), and by the refinement step of
#' Traag, Waltman and van Eck (2019) before each aggregation ("leiden"), which guarantees that every
#' community is connected; Louvain alone can return a community that is internally disconnected.
#' "louvain_one_level" is the local-moving phase only. The procedure is deterministic for a given node order; `n_orders` > 1 reruns it on
#' random relabelings of the nodes, keeps the partition with the highest modularity, and reports how much
#' the partitions agree, since modularity has many near-optimal partitions (Good, de Montjoye and
#' Clauset 2010). Modularity also has a resolution limit (Fortunato and Barthelemy 2007): at
#' resolution 1 it merges small groups in large networks, so partitions should be compared across
#' values of `resolution`.
#'
#' @param graph Numeric adjacency matrix, or an edge matrix with columns (u, v) or (u, v, weight), nodes 1..n.
#'   A 2 x 2 or 3 x 3 matrix is read as an adjacency matrix unless `n` is given and differs from its size.
#' @param method "leiden", "louvain" or "louvain_one_level".
#' @param resolution Resolution parameter gamma (> 0); larger values give more, smaller communities.
#' @param directed Use Leicht-Newman directed modularity ("louvain" and "louvain_one_level" only).
#' @param n Number of nodes when `graph` is an edge matrix.
#' @param n_orders Number of node orders to try (1 = the given order only).
#' @return A list of class `graph_communities`: `membership` (labels 1..k in order of first appearance),
#'   `modularity`, `n_communities`, `sizes`, `connected` (whether each community is connected inside;
#'   weakly, for a directed graph), `levels`, and for `n_orders` > 1 `modularity_runs` and `agreement`
#'   (the mean adjusted Rand index between the best partition and the others).
#' @references Blondel, V. D., Guillaume, J.-L., Lambiotte, R., and Lefebvre, E. (2008). Fast unfolding of
#'   communities in large networks. Journal of Statistical Mechanics P10008. Traag, V. A., Waltman, L., and
#'   van Eck, N. J. (2019). From Louvain to Leiden: guaranteeing well-connected communities. Scientific
#'   Reports 9, 5233. Fortunato, S., and Barthelemy, M. (2007). Resolution limit in community detection.
#'   PNAS 104, 36-41. Good, B. H., de Montjoye, Y.-A., and Clauset, A. (2010). Performance of modularity
#'   maximization in practical contexts. Physical Review E 81, 046106.
#' @examples
#' # Two triangles joined by the edge 3 -- 4
#' edges <- rbind(c(1, 2), c(2, 3), c(1, 3), c(4, 5), c(5, 6), c(4, 6), c(3, 4))
#' cm <- graph_communities(edges, method = "leiden", n = 6)
#' cm$membership
#' cm$modularity
#' @export
graph_communities <- function(graph, method = c("leiden", "louvain", "louvain_one_level"), resolution = 1,
                              directed = FALSE, n = NULL, n_orders = 1) {
  method <- match.arg(method)
  if (!is.numeric(resolution) || length(resolution) != 1 || resolution <= 0) stop("resolution must be one positive number")
  if (directed && method == "leiden") stop("Leiden refinement is implemented for undirected graphs; use method = \"louvain\" with directed = TRUE")
  g <- .graph_edges(graph, n, directed)
  code <- c(louvain_one_level = 0L, louvain = 1L, leiden = 2L)[[method]]
  run <- function(perm) {
    # perm[i] = position of node i in the visiting order
    u <- perm[g$u + 1] - 1L; v <- perm[g$v + 1] - 1L
    if (!directed) { sw <- u > v; tmp <- u[sw]; u[sw] <- v[sw]; v[sw] <- tmp }
    o <- order(u, v)
    r <- c_community(g$n, u[o], v[o], g$w[o], directed, code, resolution)
    list(membership = .relabel(r$membership[perm]), modularity = r$modularity, levels = r$levels)
  }
  first <- c_community(g$n, g$u, g$v, g$w, directed, code, resolution)
  best <- list(membership = .relabel(first$membership), modularity = first$modularity, levels = first$levels)
  out_extra <- list()
  if (n_orders > 1) {
    runs <- c(list(best), lapply(seq_len(n_orders - 1), function(i) run(sample.int(g$n))))
    q <- vapply(runs, function(r) r$modularity, 0)
    best <- runs[[which.max(q)]]
    others <- runs[-which.max(q)]
    out_extra <- list(modularity_runs = q, agreement = mean(vapply(others, function(r) partition_agreement(best$membership, r$membership), 0)))
  }
  k <- max(best$membership)
  nb <- vector("list", g$n)
  for (e in seq_along(g$w)) if (g$w[e] > 0) { a <- g$u[e] + 1; b <- g$v[e] + 1; nb[[a]] <- c(nb[[a]], b); nb[[b]] <- c(nb[[b]], a) }
  connected <- vapply(seq_len(k), function(c) {
    nodes <- which(best$membership == c); seen <- nodes[1]; frontier <- nodes[1]
    while (length(frontier)) {
      nxt <- setdiff(intersect(unlist(nb[frontier]), nodes), seen)
      seen <- c(seen, nxt); frontier <- nxt
    }
    length(seen) == length(nodes)
  }, TRUE)
  out <- c(list(membership = best$membership, modularity = best$modularity, n_communities = k,
                sizes = as.integer(table(best$membership)), connected = connected, levels = best$levels,
                method = method, resolution = resolution, directed = directed), out_extra)
  class(out) <- "graph_communities"
  out
}

#' @export
print.graph_communities <- function(x, ...) {
  cat(sprintf("--- Communities (%s%s, resolution %g) ---\n", x$method, if (x$directed) ", directed" else "", x$resolution))
  cat(sprintf("%d communities of sizes %s\n", x$n_communities, paste(x$sizes, collapse = ", ")))
  cat(sprintf("modularity %.6f%s\n", x$modularity, if (all(x$connected)) "" else "; some communities are internally disconnected"))
  if (!is.null(x$agreement)) cat(sprintf("%d node orders: modularity %.4f to %.4f, agreement with the best (adjusted Rand) %.3f\n",
                                         length(x$modularity_runs), min(x$modularity_runs), max(x$modularity_runs), x$agreement))
  invisible(x)
}

#' Agreement of Two Partitions: Adjusted Rand Index
#'
#' The Rand index corrected for chance (Hubert and Arabie 1985): 1 for identical partitions, expected
#' value 0 for independent ones, from the contingency table of the two labelings.
#'
#' @param a Community labels of the first partition.
#' @param b Community labels of the second partition, same length.
#' @return The adjusted Rand index; 1 when both partitions are trivial in the same way.
#' @references Hubert, L., and Arabie, P. (1985). Comparing partitions. Journal of Classification 2, 193-218.
#' @examples
#' # The same partition under different labels
#' partition_agreement(c(1, 1, 2, 2, 3, 3), c(2, 2, 1, 1, 3, 3))
#' @export
partition_agreement <- function(a, b) {
  if (length(a) != length(b)) stop("the two partitions must label the same nodes")
  n <- length(a)
  tab <- table(a, b)
  c2 <- function(x) x * (x - 1) / 2
  s <- sum(c2(tab)); sa <- sum(c2(rowSums(tab))); sb <- sum(c2(colSums(tab)))
  expected <- sa * sb / c2(n); maxi <- (sa + sb) / 2
  if (maxi == expected) return(1)
  (s - expected) / (maxi - expected)
}

#' Exact Modularity Maximum of a Small Graph
#'
#' Finds the partition with the highest modularity by branch and bound and, when the search completes,
#' proves that no partition does better, which the heuristics (Louvain, Leiden) cannot do. Nodes are
#' assigned one at a time, each to an open community or to a new one; a branch is abandoned when the
#' modularity already secured plus an upper bound on what the remaining nodes can add (each remaining
#' node's best attachment, and the positive part of every remaining pair) cannot beat the best partition
#' found. The search starts from the best Leiden partition, so most branches are cut early. Modularity
#' maximization is NP-hard (Brandes et al. 2008): the search is practical for graphs of a few dozen
#' nodes with clear structure and can exhaust `max_nodes` on larger or structureless ones, in which case
#' `proven` is FALSE and the result is the best partition found, not a certified optimum.
#'
#' @param graph Numeric symmetric adjacency matrix, or an edge matrix with columns (u, v) or (u, v, weight).
#'   A 2 x 2 or 3 x 3 matrix is read as an adjacency matrix unless `n` is given and differs from its size.
#' @param resolution Resolution parameter gamma.
#' @param n Number of nodes when `graph` is an edge matrix.
#' @param max_nodes Limit on the number of search nodes.
#' @param n_orders Number of node orders for the Leiden starting partition.
#' @return A list with `membership`, `modularity`, `proven` (TRUE when the search was exhaustive),
#'   `search_nodes`, and `heuristic_modularity` (the Leiden value it started from).
#' @references Brandes, U., Delling, D., Gaertler, M., Goerke, R., Hoefer, M., Nikoloski, Z., and Wagner, D.
#'   (2008). On modularity clustering. IEEE Transactions on Knowledge and Data Engineering 20, 172-188.
#' @examples
#' # Two triangles joined by the edge 3 -- 4
#' edges <- rbind(c(1, 2), c(2, 3), c(1, 3), c(4, 5), c(5, 6), c(4, 6), c(3, 4))
#' opt <- graph_modularity_exact(edges, n = 6)
#' opt$membership
#' opt$proven
#' @export
graph_modularity_exact <- function(graph, resolution = 1, n = NULL, max_nodes = 5e7, n_orders = 10) {
  g <- .graph_edges(graph, n, FALSE)
  nn <- g$n
  A <- matrix(0, nn, nn)
  for (e in seq_along(g$w)) {
    a <- g$u[e] + 1; b <- g$v[e] + 1
    if (a == b) A[a, a] <- A[a, a] + 2 * g$w[e] else { A[a, b] <- A[a, b] + g$w[e]; A[b, a] <- A[b, a] + g$w[e] }
  }
  k <- rowSums(A); m2 <- sum(k)
  if (m2 == 0) return(list(membership = seq_len(nn), modularity = 0, proven = TRUE, search_nodes = 0, heuristic_modularity = 0))
  B <- A - resolution * outer(k, k) / m2
  start <- graph_communities(graph, "leiden", resolution = resolution, n = n, n_orders = n_orders)
  # search order: start at the highest degree, then always the node most strongly tied to those already placed
  ord <- which.max(k); left <- setdiff(seq_len(nn), ord)
  while (length(left)) {
    tie <- rowSums(abs(B[left, ord, drop = FALSE]))
    nxt <- left[which.max(tie)]; ord <- c(ord, nxt); left <- setdiff(left, nxt)
  }
  r <- c_modularity_exact(B, start$membership - 1L, ord - 1L, max_nodes)
  mem <- .relabel(r$membership)
  list(membership = mem, modularity = graph_modularity(graph, mem, resolution, n = n), proven = r$complete,
       search_nodes = r$nodes, heuristic_modularity = start$modularity)
}
