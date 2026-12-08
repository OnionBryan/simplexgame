# BNN, Smith and logit dynamics, the Nash gap, the relative-entropy Lyapunov function and bimatrix
# equilibria, against closed-form solutions and the theorems that characterize each.

library(simplexgame)

fails <- character(0)
check <- function(ok, desc) {
  cat(sprintf("[%s] %s\n", if (isTRUE(ok)) "PASS" else "FAIL", desc))
  if (!isTRUE(ok)) fails <<- c(fails, desc)
}
near <- function(a, b, tol = 1e-9) isTRUE(all(abs(as.numeric(a) - as.numeric(b)) <= tol))
dyns <- c("replicator", "bnn", "smith", "logit")
last <- function(tr) as.numeric(tr[nrow(tr), grep("^p[0-9]+$", names(tr))])
states <- function(tr) as.matrix(tr[, grep("^p[0-9]+$", names(tr))])

rps <- matrix(c(0, -1, 1, 1, 0, -1, -1, 1, 0), 3, byrow = TRUE)          # zero-sum
good <- matrix(c(0, -1, 2, 2, 0, -1, -1, 2, 0), 3, byrow = TRUE)         # win 2, lose 1: strictly stable
pd <- matrix(c(3, 0, 5, 1), 2, byrow = TRUE)                            # prisoner's dilemma
u3 <- rep(1/3, 3)

## The vector fields
set.seed(2); ok <- TRUE
for (r in 1:40) { A <- matrix(rnorm(16), 4); x <- rexp(4); x <- x / sum(x)
  for (d in dyns) ok <- ok && abs(sum(evolutionary_deriv(x, A, d))) < 1e-12 }
check(ok, "every dynamic is tangent to the simplex: derivatives sum to zero (40 random games)")
check(near(evolutionary_deriv(c(0.5, 0.3, 0.2), good, "replicator"), replicator_deriv(c(0.5, 0.3, 0.2), good)), "replicator branch = replicator_deriv")
check(all(vapply(dyns, function(d) near(evolutionary_deriv(u3, rps, d), rep(0, 3), 1e-12), TRUE)), "all four dynamics rest at the interior equilibrium of rock-paper-scissors")
# Nash stationarity: the cooperate vertex of the prisoner's dilemma is a replicator rest point but not a Nash
# equilibrium, so BNN and Smith move away from it; all rest at defect
check(near(evolutionary_deriv(c(1, 0), pd, "replicator"), c(0, 0)), "replicator rests at the non-Nash cooperate vertex")
check(evolutionary_deriv(c(1, 0), pd, "bnn")[2] > 0 && evolutionary_deriv(c(1, 0), pd, "smith")[2] > 0, "BNN and Smith leave the non-Nash cooperate vertex")
check(near(evolutionary_deriv(c(0, 1), pd, "bnn"), c(0, 0)) && near(evolutionary_deriv(c(0, 1), pd, "smith"), c(0, 0)), "BNN and Smith rest at the Nash vertex")
# by hand at x = (1, 0) in the prisoner's dilemma: F = (3, 5), average 3; BNN k = (0, 2), dx = (0, 2) - (1, 0) * 2;
# Smith: dx_2 = x_1 * max(5 - 3, 0) = 2
check(near(evolutionary_deriv(c(1, 0), pd, "bnn"), c(-2, 2)) && near(evolutionary_deriv(c(1, 0), pd, "smith"), c(-2, 2)), "BNN and Smith derivatives by hand at (1, 0)")
# logit: softmax(F / eta) - x; with F = (3, 5) and eta = 2, softmax = (1, e) / (1 + e)
check(near(evolutionary_deriv(c(1, 0), pd, "logit", eta = 2), c(1, exp(1)) / (1 + exp(1)) - c(1, 0)), "logit derivative by hand")
check(near(evolutionary_deriv(c(0.2, 0.8), function(x) c(1, 0), "smith"), c(0.8, -0.8)), "a fitness function is accepted in place of a matrix")

## Closed-form trajectories (constant payoffs F = (1, 0))
cst <- function(x) c(1, 0); x0 <- c(0.2, 0.8); T1 <- 3
sm <- evolutionary_trajectory(x0, cst, "smith", t_max = T1)
check(near(last(sm)[1], 1 - 0.8 * exp(-T1), 1e-6), "Smith, constant payoffs: x1(t) = 1 - (1 - x1(0)) exp(-t)")
bn <- evolutionary_trajectory(x0, cst, "bnn", t_max = T1)
check(near(last(bn)[2], 0.8 / (1 + 0.8 * T1), 1e-6), "BNN, constant payoffs: x2(t) = x2(0) / (1 + x2(0) t)")
lg <- evolutionary_trajectory(c(0.7, 0.2, 0.1), matrix(0, 3, 3), "logit", t_max = 2)
check(near(last(lg), u3 + (c(0.7, 0.2, 0.1) - u3) * exp(-2), 1e-6), "logit, zero payoffs: exponential relaxation to the uniform state")
rp <- evolutionary_trajectory(x0, cst, "replicator", t_max = T1)
check(near(last(rp)[1], 0.2 * exp(T1) / (0.2 * exp(T1) + 0.8), 1e-6), "replicator, constant payoffs: logistic growth of the fitter strategy")

## Convergence and Lyapunov functions
for (d in c("replicator", "bnn", "smith")) {
  tr <- evolutionary_trajectory(c(0.6, 0.3, 0.1), good, d, t_max = 400)
  check(near(last(tr), u3, 1e-4), paste("good rock-paper-scissors (a strictly stable game):", d, "converges to (1/3, 1/3, 1/3)"))
}
tr <- evolutionary_trajectory(c(0.6, 0.3, 0.1), good, "replicator", t_max = 60)
H <- replicator_lyapunov(states(tr), u3)
check(all(diff(H) <= 1e-9) && H[length(H)] < 0.01 * H[1], "relative entropy to the ESS decreases along the replicator trajectory")
# zero-sum rock-paper-scissors: the relative entropy to (1/3, 1/3, 1/3) is a constant of motion
tz <- evolutionary_trajectory(c(0.6, 0.3, 0.1), rps, "replicator", t_max = 40, atol = 1e-10, rtol = 1e-9)
Hz <- replicator_lyapunov(states(tz), u3)
check(max(abs(Hz - Hz[1])) < 1e-6, "zero-sum game: relative entropy is conserved along the replicator orbit (drift < 1e-6)")
check(near(replicator_lyapunov(u3, u3), 0) && replicator_lyapunov(c(0.5, 0.5, 0), u3) == Inf, "relative entropy: zero at x_star, infinite off its support")
check(near(replicator_lyapunov(c(0.5, 0.25, 0.25), u3), log(1/3) - (log(0.5) + 2 * log(0.25)) / 3), "relative entropy by hand")
# potential game (symmetric payoffs): the potential x'Ax / 2 does not decrease under any of the three dynamics
P <- matrix(c(2, 0, 0, 0, 1, 0, 0, 0, 3), 3)
for (d in c("replicator", "bnn", "smith")) {
  tp <- evolutionary_trajectory(c(0.3, 0.4, 0.3), P, d, t_max = 30)
  pot <- apply(states(tp), 1, function(x) sum(x * (P %*% x)) / 2)
  check(all(diff(pot) >= -1e-9), paste("potential game: the potential is nondecreasing under", d))
  if (d != "bnn") check(nash_gap(last(tp), P) < 1e-4, paste("potential game:", d, "ends at a Nash equilibrium"))
}
# BNN approaches a strict equilibrium only at rate 1/t: the excess payoff of the equilibrium strategy is proportional
# to the remaining mass y of the others, so dy/dt is of order -y^2. The Nash gap times t is then constant.
gap_at <- function(T) nash_gap(last(evolutionary_trajectory(c(0.3, 0.4, 0.3), P, "bnn", t_max = T, max_steps = 200000)), P)
g3 <- gap_at(300); g4 <- gap_at(3000)
check(g4 < 1e-3 && abs(g4 * 3000 / (g3 * 300) - 1) < 0.02, "potential game: the BNN Nash gap falls as 1/t toward the equilibrium")

## Nash gap
check(near(nash_gap(u3, rps), 0) && near(nash_gap(c(1, 0), pd), 2) && near(nash_gap(c(0, 1), pd), 0), "Nash gap: zero at equilibria, 2 at the cooperate vertex")
check(nash_gap(c(0.5, 0.3, 0.2), good) > 0, "Nash gap positive off equilibrium")

## Bimatrix equilibria
is_nash <- function(e, A, B) max(A %*% e$col_strategy) - e$row_payoff < 1e-8 && max(t(B) %*% e$row_strategy) - e$col_payoff < 1e-8
mp <- bimatrix_nash(matrix(c(1, -1, -1, 1), 2))
check(mp$n_equilibria == 1 && near(mp$equilibria[[1]]$row_strategy, c(0.5, 0.5)) && near(mp$equilibria[[1]]$row_payoff, 0), "matching pennies: one equilibrium, (1/2, 1/2), value 0")
bA <- matrix(c(2, 0, 0, 1), 2); bB <- matrix(c(1, 0, 0, 2), 2)
bs <- bimatrix_nash(bA, bB)
mixed <- Filter(function(e) all(e$row_strategy > 0), bs$equilibria)[[1]]
check(bs$n_equilibria == 3 && near(mixed$row_strategy, c(2/3, 1/3)) && near(mixed$col_strategy, c(1/3, 2/3)) && near(mixed$row_payoff, 2/3),
      "battle of the sexes: two pure equilibria and the mixed one (2/3, 1/3), (1/3, 2/3)")
pdn <- bimatrix_nash(pd, t(pd))
check(pdn$n_equilibria == 1 && near(pdn$equilibria[[1]]$row_strategy, c(0, 1)) && near(pdn$equilibria[[1]]$row_payoff, 1), "prisoner's dilemma: defect, defect")
# von Stengel (2007), the 3 x 2 example: equilibria ((1,0,0),(1,0)), ((4/5,1/5,0),(2/3,1/3)), ((0,1/3,2/3),(1/3,2/3))
vA <- matrix(c(3, 3, 2, 5, 0, 6), 3, byrow = TRUE); vB <- matrix(c(3, 2, 2, 6, 3, 1), 3, byrow = TRUE)
vs <- bimatrix_nash(vA, vB)
found <- function(x, y) any(vapply(vs$equilibria, function(e) near(e$row_strategy, x, 1e-9) && near(e$col_strategy, y, 1e-9), TRUE))
check(vs$n_equilibria == 3 && found(c(1, 0, 0), c(1, 0)) && found(c(4/5, 1/5, 0), c(2/3, 1/3)) && found(c(0, 1/3, 2/3), c(1/3, 2/3)),
      "von Stengel's 3 x 2 game: its three equilibria")
check(all(vapply(vs$equilibria, is_nash, TRUE, A = vA, B = vB)) && vs$nondegenerate, "each returned point is a mutual best response; game nondegenerate")
# random nondegenerate games: an odd number of equilibria (Lemke and Howson 1964), all verified
set.seed(9); odd <- TRUE; allnash <- TRUE
for (r in 1:30) { A <- matrix(rnorm(12), 3); B <- matrix(rnorm(12), 3); e <- bimatrix_nash(A, B)
  odd <- odd && e$n_equilibria %% 2 == 1; allnash <- allnash && all(vapply(e$equilibria, is_nash, TRUE, A = A, B = B)) }
check(odd, "random 3 x 4 games: the number of equilibria is odd (30 games)")
check(allnash, "random 3 x 4 games: every returned point is a Nash equilibrium")
# zero-sum: the equilibrium payoff is the minimax value of the LP solver
set.seed(4); Z <- matrix(rnorm(16), 4); zs <- bimatrix_nash(Z)
check(zs$n_equilibria >= 1 && near(zs$equilibria[[1]]$row_payoff, solve_zerosum_matrix(Z)$value, 1e-7), "zero-sum game: support enumeration and the simplex LP give the same value")
# symmetric games: a symmetric bimatrix equilibrium is a rest point of every dynamic with zero Nash gap
sg <- bimatrix_nash(good, t(good)); e1 <- sg$equilibria[[1]]
check(near(e1$row_strategy, u3) && near(nash_gap(e1$row_strategy, good), 0), "good rock-paper-scissors as a bimatrix game: the interior equilibrium")
co <- bimatrix_nash(diag(2), diag(2))
check(co$n_equilibria == 3, "2 x 2 coordination game: three equilibria")
check(inherits(try(bimatrix_nash(diag(2), diag(3)), silent = TRUE), "try-error"), "mismatched payoff matrices are rejected")

cat(sprintf("\n%d checks failed\n", length(fails)))
if (length(fails)) stop("FAILED: ", paste(fails, collapse = "; "))
