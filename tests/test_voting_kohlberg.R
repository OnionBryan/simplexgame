# Weighted voting power by generating functions and the Kohlberg criterion, against published values,
# enumeration and the package's own nucleolus.

library(simplexgame)

fails <- character(0)
check <- function(ok, desc) {
  cat(sprintf("[%s] %s\n", if (isTRUE(ok)) "PASS" else "FAIL", desc))
  if (!isTRUE(ok)) fails <<- c(fails, desc)
}
near <- function(a, b, tol = 1e-9) isTRUE(all(abs(as.numeric(a) - as.numeric(b)) <= tol))
vec_of <- function(n, f) vapply(0:(2^n - 1), function(m) f(which(as.logical(intToBits(m)[1:n]))), 0)

## Weighted voting
# UN Security Council as [39; 7 x 5, 1 x 10] (Shapley and Shubik 1954): a permanent member has 421/2145,
# a nonpermanent member 4/2145. Banzhaf swings: a permanent member is decisive with the other four
# permanent members and at least 4 of the 10 others (848 coalitions); a nonpermanent member with all five
# permanent members and exactly 3 of the other 9 (84 coalitions).
un <- voting_power(39, c(rep(7, 5), rep(1, 10)))
check(near(un$shapley_shubik, c(rep(421 / 2145, 5), rep(4 / 2145, 10)), 1e-12), "UN Security Council: Shapley-Shubik 421/2145 and 4/2145")
check(near(un$swings, c(rep(848, 5), rep(84, 10))), "UN Security Council: Banzhaf swings 848 and 84")
check(near(sum(un$shapley_shubik), 1, 1e-12) && un$exact, "Shapley-Shubik indices sum to one; counts exact")
# EEC Council 1958, [12; 4, 4, 4, 2, 2, 1]: Luxembourg has no power; Shapley-Shubik (14, 14, 14, 9, 9, 0)/60
eec <- voting_power(12, c(4, 4, 4, 2, 2, 1))
check(near(eec$shapley_shubik, c(14, 14, 14, 9, 9, 0) / 60, 1e-12), "EEC 1958: Shapley-Shubik (14, 14, 14, 9, 9, 0)/60")
check(near(eec$banzhaf_raw[6], 0) && near(eec$swings[1:5], c(10, 10, 10, 6, 6)), "EEC 1958: Luxembourg is a dummy; swings 10, 10, 10, 6, 6")
# against enumeration of all coalitions, random games
set.seed(5); ok_ss <- TRUE; ok_bz <- TRUE
for (r in 1:25) {
  n <- sample(2:9, 1); w <- sample(0:9, n, replace = TRUE); if (sum(w) == 0) w[1] <- 1
  q <- sample(seq_len(sum(w)), 1)
  vp <- voting_power(q, w); g <- weighted_voting_game(q, w)
  ok_ss <- ok_ss && near(vp$shapley_shubik, game_shapley(g, engine = "r")$allocations, 1e-10)
  ok_bz <- ok_bz && near(vp$banzhaf_raw, game_banzhaf(g)$raw, 1e-12)
}
check(ok_ss, "generating-function Shapley-Shubik = Shapley value of the enumerated game (25 random games)")
check(ok_bz, "generating-function Banzhaf = enumerated Banzhaf index (25 random games)")
check(near(weighted_voting_game(3, c(2, 1, 1)), vec_of(3, function(S) as.numeric(sum(c(2, 1, 1)[S]) >= 3))), "weighted_voting_game builds [3; 2, 1, 1]")
# a game too large to enumerate: 51 equal voters, simple majority; by symmetry each has 1/51,
# and a voter is decisive when exactly 25 of the other 50 vote yes
big <- voting_power(26, rep(1, 51))
check(near(big$shapley_shubik, rep(1 / 51, 51), 1e-12), "51 equal voters: Shapley-Shubik 1/51 each")
check(near(big$swings, rep(choose(50, 25), 51), 0) && big$exact, "51 equal voters: swings = C(50, 25), exact")
check(near(voting_power(2, c(1, 1, 0))$shapley_shubik, c(1/2, 1/2, 0)), "a zero-weight voter has no power")
check(inherits(try(voting_power(10, c(1, 2)), silent = TRUE), "try-error"), "a quota above the total weight is rejected")
check(inherits(try(voting_power(2, c(1.5, 2)), silent = TRUE), "try-error"), "fractional weights are rejected")

## Kohlberg criterion
cl <- c(100, 200, 300)
for (E in c(100, 200, 300, 400)) {
  b <- vec_of(3, function(S) max(0, E - sum(cl[setdiff(1:3, S)])))
  nu <- game_nucleolus(b)$allocations
  check(game_kohlberg_check(nu, b)$satisfied, sprintf("bankruptcy game, estate %d: the computed nucleolus satisfies Kohlberg's criterion", E))
}
# Talmud rule by hand (Aumann and Maschler 1985): estate 200 -> (50, 75, 75)
b200 <- vec_of(3, function(S) max(0, 200 - sum(cl[setdiff(1:3, S)])))
check(game_kohlberg_check(c(50, 75, 75), b200)$satisfied, "Talmud division (50, 75, 75) is certified as the nucleolus")
check(!game_kohlberg_check(c(40, 80, 80), b200)$satisfied, "the proportional-type division (40, 80, 80) is not the nucleolus")
k <- game_kohlberg_check(c(60, 70, 70), b200)
check(!k$satisfied && length(k$failed_collection) > 0 && is.finite(k$failed_level), "a failed criterion reports the unbalanced collection")
maj <- vec_of(3, function(S) as.numeric(length(S) >= 2))
check(game_kohlberg_check(rep(1/3, 3), maj)$satisfied, "majority game: the equal split is the prenucleolus")
check(!game_kohlberg_check(c(0.5, 0.25, 0.25), maj)$satisfied, "majority game: an unequal split is not")
glove <- vec_of(3, function(S) as.numeric(1 %in% S && any(c(2, 3) %in% S)))
check(game_kohlberg_check(c(1, 0, 0), glove, type = "nucleolus")$satisfied, "glove game: (1, 0, 0) is the nucleolus")
check(game_kohlberg_check(c(1, 0, 0), glove)$satisfied, "glove game: (1, 0, 0) is also the prenucleolus")
check(!game_kohlberg_check(c(0.9, 0.1, 0), glove)$satisfied, "glove game: (0.9, 0.1, 0) fails")
check(!game_kohlberg_check(c(1, 0, 0.5), glove)$satisfied, "an allocation that is not efficient fails")
# random convex and random superadditive-ish games: the LP nucleolus passes, and a perturbation of it fails
set.seed(8); okn <- TRUE; okp <- TRUE
for (r in 1:12) {
  n <- sample(3:5, 1); w <- runif(n, 1, 3)
  v <- vec_of(n, function(S) sum(w[S])^(1 + runif(1, 0, 0) + 0.3 * (r %% 3)))
  nu <- game_nucleolus(v)$allocations
  okn <- okn && game_kohlberg_check(nu, v, tol = 1e-5)$satisfied
  pert <- nu; pert[1] <- pert[1] + 0.05 * v[2^n]; pert[2] <- pert[2] - 0.05 * v[2^n]
  okp <- okp && !game_kohlberg_check(pert, v, tol = 1e-5)$satisfied
}
check(okn, "the LP nucleolus satisfies Kohlberg's criterion (12 random games, 3 to 5 players)")
check(okp, "a transfer between two players away from the nucleolus breaks the criterion (12 games)")
# v(1) = 5, v(N) = 6, all else 0: by the symmetry of players 2 and 3 the prenucleolus equalizes the excesses of
# {1} and of {2}, 5 - a = -b with a + 2b = 6, so it is (16/3, 1/3, 1/3), which is individually rational
vd <- vec_of(3, function(S) if (length(S) == 3) 6 else if (identical(as.numeric(S), 1)) 5 else 0)
check(game_kohlberg_check(c(16/3, 1/3, 1/3), vd)$satisfied && game_kohlberg_check(c(16/3, 1/3, 1/3), vd, type = "nucleolus")$satisfied,
      "v(1) = 5, v(N) = 6: (16/3, 1/3, 1/3) is the prenucleolus and the nucleolus")
check(!game_kohlberg_check(c(5, 0.5, 0.5), vd)$satisfied, "v(1) = 5, v(N) = 6: (5, 1/2, 1/2) is not")
# nucleolus and prenucleolus differ when a sub-coalition is worth more than the grand coalition:
# v(12) = 4, v(N) = 1, all else 0. The complementary coalitions {12} and {3} have excesses summing to 3, so the
# prenucleolus equalizes them at 1.5: (1.25, 1.25, -1.5), which gives player 3 less than v(3) = 0. Among
# imputations the largest excess 4 - x1 - x2 is least at x3 = 0, and symmetry gives (1/2, 1/2, 0).
vs <- vec_of(3, function(S) if (length(S) == 3) 1 else if (identical(as.numeric(S), c(1, 2))) 4 else 0)
check(game_kohlberg_check(c(1.25, 1.25, -1.5), vs)$satisfied, "prenucleolus certified where it leaves a player below v({i})")
check(!game_kohlberg_check(c(1.25, 1.25, -1.5), vs, type = "nucleolus")$satisfied, "that point is not individually rational, so it is not the nucleolus")
check(game_kohlberg_check(c(0.5, 0.5, 0), vs, type = "nucleolus")$satisfied, "the nucleolus (1/2, 1/2, 0) is certified with player 3 held at v({3})")
check(!game_kohlberg_check(c(0.5, 0.5, 0), vs)$satisfied, "and (1/2, 1/2, 0) is not the prenucleolus")

cat(sprintf("\n%d checks failed\n", length(fails)))
if (length(fails)) stop("FAILED: ", paste(fails, collapse = "; "))
