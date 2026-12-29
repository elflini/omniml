# Markov decision processes: definition, exact planning, simulation

.cum_rows <- function(M) { C <- M; if (ncol(M) > 1) for (j in 2:ncol(M)) C[, j] <- C[, j - 1] + M[, j]; C }
.draw_rows <- function(C, i) { u <- stats::runif(length(i)); pmin(rowSums(C[i, , drop = FALSE] < u * C[i, ncol(C)]) + 1L, ncol(C)) }

#' Markov decision processes
#'
#' `mdp()` defines a finite Markov decision process. `random_mdp()` draws one at random, `chain_mdp()` is a random walk with an absorbing state at both ends, `grid_world()` a grid with walls, pits and random slips, and `treatment_mdp()` a clinical example: severity of a disease and toxicity under three treatment intensities.
#'
#' States and actions are numbered from 1. Terminal states have value 0; what happens when they are entered belongs to the reward of the transition. In `grid_world()` the cells are numbered row by row from the top left and the actions are up, right, down and left.
#'
#' @param P Array of transition probabilities `[state, action, next state]`.
#' @param R Rewards: matrix `[state, action]` or array `[state, action, next state]`.
#' @param gamma Discount factor in `[0, 1]`.
#' @param terminal Logical vector, or the numbers of the terminal states.
#' @param start Probabilities of the initial states, or the number of one state; default: uniform on the non-terminal states.
#' @param sd Standard deviation of normal noise of the rewards in simulations (number or matrix `[state, action]`).
#' @param states,actions Names.
#' @return Object of class `omniml_mdp` with the elements `P`, `R` (array), `r` (expected rewards, `[state, action]`), `gamma`, `terminal`, `start` and `sd`.
#' @examples
#' m <- grid_world(4, 4); m; value_iteration(m)$policy
#' treatment_mdp()
#' @export
mdp <- function(P, R, gamma = 0.95, terminal = NULL, start = NULL, sd = 0, states = NULL, actions = NULL) {
  d <- dim(P); if (length(d) != 3 || d[1] != d[3]) stop("'P' must be an array [state, action, next state]")
  S <- d[1]; A <- d[2]
  if (anyNA(P) || any(P < -1e-12) || any(abs(rowSums(P, dims = 2) - 1) > 1e-8)) stop("the transition probabilities must be nonnegative and sum to one")
  if (length(gamma) != 1 || gamma < 0 || gamma > 1) stop("'gamma' must be between 0 and 1")
  if (length(dim(R)) == 2 && all(dim(R) == c(S, A))) R <- array(as.vector(R), d)
  if (!identical(as.integer(dim(R)), as.integer(d))) stop("'R' must be a matrix [state, action] or an array [state, action, next state]")
  te <- logical(S); if (is.logical(terminal)) te[] <- terminal else te[terminal] <- TRUE
  for (s in which(te)) { P[s, , ] <- 0; P[s, , s] <- 1; R[s, , ] <- 0 }
  if (is.null(start)) start <- (!te) / sum(!te) else if (length(start) == 1 && S > 1) start <- as.numeric(seq_len(S) == start)
  if (length(start) != S || any(start < 0) || abs(sum(start) - 1) > 1e-8) stop("'start' must be a distribution on the states")
  dimnames(P) <- dimnames(R) <- NULL; r <- rowSums(P * R, dims = 2); sd <- matrix(sd, S, A); sd[te, ] <- 0
  structure(list(P = P, R = R, r = r, gamma = gamma, terminal = te, start = start, sd = sd, states = if (is.null(states)) as.character(seq_len(S)) else states,
                 actions = if (is.null(actions)) as.character(seq_len(A)) else actions), class = "omniml_mdp")
}

#' @export
print.omniml_mdp <- function(x, ...) {
  cat("Markov decision process with ", length(x$start), " states (", sum(x$terminal), " terminal), ", length(x$actions), " actions, gamma = ", format(x$gamma), "\n", sep = "")
  invisible(x)
}

#' @rdname mdp
#' @param n_states,n_actions Numbers of states and actions.
#' @param branch Number of possible successors of every state-action pair.
#' @param seed Random seed.
#' @export
random_mdp <- function(n_states = 10, n_actions = 3, branch = 3, gamma = 0.95, seed = NULL) .with_seed(seed, {
  S <- n_states; A <- n_actions; if (branch > S) stop("'branch' is larger than the number of states")
  P <- array(0, c(S, A, S))
  for (s in seq_len(S)) for (a in seq_len(A)) { w <- stats::rexp(branch); P[s, a, sample.int(S, branch)] <- w / sum(w) }
  mdp(P, matrix(stats::runif(S * A), S), gamma)
})

#' @rdname mdp
#' @param n Number of non-terminal states of the chain.
#' @param left,right Rewards for leaving the chain at the left and at the right end.
#' @export
chain_mdp <- function(n = 19, left = -1, right = 1, gamma = 1) {
  S <- n + 2; P <- R <- array(0, c(S, 2, S))
  for (s in 2:(n + 1)) { P[s, 1, s - 1] <- 1; P[s, 2, s + 1] <- 1 }
  P[1, , 1] <- 1; P[S, , S] <- 1; R[2, 1, 1] <- left; R[n + 1, 2, S] <- right
  mdp(P, R, gamma, c(1, S), start = (n + 3) %/% 2, actions = c("left", "right"))
}

#' @rdname mdp
#' @param nrow,ncol Size of the grid.
#' @param goal,walls,pits Numbers of the cells.
#' @param slip Probability that the move goes to one of the two perpendicular directions.
#' @param step,goal_reward,pit_reward Rewards of an ordinary step, of entering the goal and of entering a pit.
#' @param restart If `TRUE`, a pit sends the agent back to the start instead of ending the episode.
#' @export
grid_world <- function(nrow = 5, ncol = 5, goal = nrow * ncol, walls = NULL, pits = NULL, slip = 0, step = -1, goal_reward = 10, pit_reward = -10, restart = FALSE, gamma = 0.95, start = 1) {
  S <- nrow * ncol; mv <- rbind(c(-1, 0), c(0, 1), c(1, 0), c(0, -1)); P <- R <- array(0, c(S, 4, S))
  go <- function(s, a) { r <- (s - 1) %/% ncol + 1 + mv[a, 1]; k <- (s - 1) %% ncol + 1 + mv[a, 2]; if (r < 1 || r > nrow || k < 1 || k > ncol) return(s); t <- (r - 1) * ncol + k; if (t %in% walls) s else t }
  for (s in setdiff(seq_len(S), walls)) for (a in 1:4) for (h in 1:3) {
    pr <- c(1 - slip, slip / 2, slip / 2)[h]; if (pr == 0) next
    t <- go(s, c(a, a %% 4 + 1, (a + 2) %% 4 + 1)[h]); rw <- if (t %in% goal) goal_reward else if (t %in% pits) pit_reward else step
    if (restart && t %in% pits) t <- start
    if (R[s, a, t] != rw && P[s, a, t] > 0) R[s, a, t] <- (R[s, a, t] * P[s, a, t] + rw * pr) / (P[s, a, t] + pr) else R[s, a, t] <- rw
    P[s, a, t] <- P[s, a, t] + pr
  }
  for (s in walls) P[s, , s] <- 1
  m <- mdp(P, R, gamma, c(goal, walls, if (!restart) pits), start = start, actions = c("up", "right", "down", "left"))
  m$grid <- list(nrow = nrow, ncol = ncol, goal = goal, walls = walls, pits = pits); m
}

#' @rdname mdp
#' @export
treatment_mdp <- function(gamma = 0.95) {
  # severity 1-4 x toxicity 0-2, then remission and death
  st <- expand.grid(sev = 1:4, tox = 0:2); S <- 14; P <- array(0, c(S, 3, S)); R <- array(0, c(S, 3, S)); id <- function(v, x) (x * 4) + v
  up <- c(0.35, 0.18, 0.10); down <- c(0.10, 0.35, 0.55); tup <- c(0, 0.25, 0.55); tdn <- c(0.6, 0.2, 0.05)
  for (i in 1:12) for (a in 1:3) {
    v <- st$sev[i]; x <- st$tox[i]; pd <- c(0.005, 0.015, 0.04, 0.12)[v] * rbind(c(1, 1, 1.2), c(1.2, 1.5, 2), c(1.5, 2.5, 5))[x + 1, a]; dn <- down[a] * c(1, 0.8, 0.4)[x + 1]
    P[i, a, 14] <- pd; ps <- c(dn, 1 - dn - up[a], up[a]); px <- c(tdn[a], 1 - tdn[a] - tup[a], tup[a])
    for (j in 1:3) for (k in 1:3) {
      v2 <- min(v + j - 2, 4); x2 <- min(max(x + k - 2, 0), 2); t <- if (v2 == 0) 13 else id(v2, x2)
      P[i, a, t] <- P[i, a, t] + (1 - pd) * ps[j] * px[k]
    }
    R[i, a, ] <- -(v - 1) - 1.5 * x - c(0, 0.3, 0.8)[a]; R[i, a, 13] <- R[i, a, 13] + 10; R[i, a, 14] <- R[i, a, 14] - 40
  }
  P[13, , 13] <- 1; P[14, , 14] <- 1
  mdp(P, R, gamma, 13:14, start = c(0, 0.5, 0.35, 0.15, rep(0, 10)), states = c(paste0("sev", st$sev, "_tox", st$tox), "remission", "death"), actions = c("none", "standard", "intensive"))
}

.pol <- function(m, policy) {
  S <- length(m$start); A <- length(m$actions)
  if (is.null(policy)) return(matrix(1 / A, S, A))
  if (is.matrix(policy)) { if (!all(dim(policy) == c(S, A)) || any(policy < -1e-12) || any(abs(rowSums(policy) - 1) > 1e-6)) stop("'policy' must be a matrix [state, action] of probabilities"); return(unname(policy)) }
  if (length(policy) != S) stop("'policy' must give one action for every state"); policy[is.na(policy)] <- 1
  M <- matrix(0, S, A); M[cbind(seq_len(S), as.integer(policy))] <- 1; M
}
.backup <- function(m, v) { d <- dim(m$P); m$r + m$gamma * matrix(matrix(m$P, d[1] * d[2]) %*% v, d[1]) }
.greedy <- function(q, old = NULL, tol = 1e-9) { b <- q[cbind(seq_len(nrow(q)), max.col(q, "first"))]; g <- max.col(q >= b - tol, "first"); if (!is.null(old)) { k <- q[cbind(seq_len(nrow(q)), old)] >= b - tol; g[k] <- old[k] }; g }
.rowmax <- function(q) q[cbind(seq_len(nrow(q)), max.col(q, "first"))]

#' Dynamic programming
#'
#' `policy_eval()` calculates the value of a policy by solving the Bellman equations or by iteration, `greedy_policy()` returns the greedy policy for a value function, `policy_iteration()` and `value_iteration()` calculate an optimal policy, `lookahead()` applies the optimal Bellman operator `depth` times to a value function (planning with a limited horizon as in model predictive control), and `occupancy()` returns the discounted distribution of the state-action pairs.
#'
#' @param m Object of class `omniml_mdp`.
#' @param policy Action for every state, or matrix `[state, action]` of probabilities; `NULL`: all actions with equal probability.
#' @param method `policy_eval()`: `"exact"` or `"iterative"`. `value_iteration()`: `"sync"`, `"gauss_seidel"` (updates in place) or `"prioritized"` (always the state with the largest residual).
#' @param tol Tolerance for the largest change of a value.
#' @param maxit Largest number of sweeps.
#' @param v0 Initial values.
#' @return `policy_eval()`: list with the values `v` and `q`, the `advantage`, the expected return `J` from the initial distribution and the number of `sweeps`. `policy_iteration()`, `value_iteration()`: list with `v`, `q`, the `policy`, the number of `sweeps` and of updates of single states (`updates`), and the `history` (policy iteration: J of every policy; value iteration: largest change of every sweep). `greedy_policy()`: vector of actions. `lookahead()`: list with `v`, `q` and `policy`. `occupancy()`: matrix `[state, action]`; it sums to one unless `normalize = FALSE`.
#' @examples
#' m <- treatment_mdp(); f <- policy_iteration(m); f$policy; policy_eval(m, f$policy)$J; policy_eval(m)$J
#' @export
policy_eval <- function(m, policy = NULL, method = c("exact", "iterative"), tol = 1e-10, maxit = 1e5, v0 = NULL) {
  method <- match.arg(method); p <- .pol(m, policy); S <- length(m$start); A <- ncol(p); k <- which(!m$terminal); it <- 0
  Pp <- matrix(0, S, S); for (a in seq_len(A)) Pp <- Pp + p[, a] * m$P[, a, ]; rp <- rowSums(p * m$r); v <- numeric(S)
  if (method == "exact") {
    v[k] <- tryCatch(solve(diag(length(k)) - m$gamma * Pp[k, k, drop = FALSE], rp[k]), error = function(e) stop("the values are not finite: with gamma = 1 every policy has to reach a terminal state"))
  } else { if (!is.null(v0)) v <- v0; v[m$terminal] <- 0; repeat { it <- it + 1; w <- rp + m$gamma * drop(Pp %*% v); d <- max(abs(w - v)); v <- w; if (d < tol || it >= maxit) break } }
  q <- .backup(m, v); list(v = v, q = q, advantage = q - v, J = sum(m$start * v), sweeps = it)
}

#' @rdname policy_eval
#' @param v Values of the states.
#' @export
greedy_policy <- function(m, v) .greedy(.backup(m, v))

#' @rdname policy_eval
#' @export
policy_iteration <- function(m, policy = NULL, maxit = 1000) {
  S <- length(m$start); pi <- if (is.null(policy)) rep(1L, S) else if (is.matrix(policy)) max.col(policy, "first") else as.integer(policy); h <- NULL
  for (it in seq_len(maxit)) { e <- policy_eval(m, pi); h <- c(h, e$J); new <- .greedy(e$q, pi); if (all(new == pi)) break; pi <- new }
  list(v = e$v, q = e$q, policy = pi, sweeps = it, updates = it * sum(!m$terminal), history = h)
}

#' @rdname policy_eval
#' @export
value_iteration <- function(m, method = c("sync", "gauss_seidel", "prioritized"), tol = 1e-8, maxit = 1e5, v0 = NULL) {
  method <- match.arg(method); S <- length(m$start); v <- if (is.null(v0)) numeric(S) else v0; v[m$terminal] <- 0; h <- NULL; up <- 0; k <- which(!m$terminal); it <- 0
  if (method == "sync") {
    repeat { it <- it + 1; w <- .rowmax(.backup(m, v)); d <- max(abs(w - v)); v <- w; h <- c(h, d); up <- up + length(k); if (d < tol || it >= maxit) break }
  } else {
    A <- length(m$actions); Ps <- lapply(seq_len(S), function(s) matrix(m$P[s, , ], A)); one <- function(s) max(m$r[s, ] + m$gamma * Ps[[s]] %*% v)
    if (method == "gauss_seidel") {
      repeat { it <- it + 1; d <- 0; for (s in k) { w <- one(s); d <- max(d, abs(w - v[s])); v[s] <- w }; h <- c(h, d); up <- up + length(k); if (d < tol || it >= maxit) break }
    } else {
      pre <- lapply(seq_len(S), function(t) which(rowSums(matrix(m$P[, , t], S)) > 0 & !m$terminal)); res <- numeric(S); for (s in k) res[s] <- abs(one(s) - v[s]); up <- length(k)
      while (max(res) >= tol && it < maxit * length(k)) { it <- it + 1; s <- which.max(res); h <- c(h, res[s]); v[s] <- one(s); for (z in union(s, pre[[s]])) res[z] <- abs(one(z) - v[z]); up <- up + length(union(s, pre[[s]])) }
    }
  }
  q <- .backup(m, v); list(v = v, q = q, policy = .greedy(q), sweeps = it, updates = up, history = h)
}

#' @rdname policy_eval
#' @param depth Number of planning steps.
#' @export
lookahead <- function(m, v = 0, depth = 1) {
  v <- rep_len(v, length(m$start)); v[m$terminal] <- 0; for (h in seq_len(depth)) { q <- .backup(m, v); v <- .rowmax(q) }
  list(v = v, q = q, policy = .greedy(q))
}

#' @rdname policy_eval
#' @param normalize Multiply by `1 - gamma`? Requires `gamma < 1`; otherwise the expected discounted numbers of visits are returned.
#' @export
occupancy <- function(m, policy = NULL, normalize = m$gamma < 1) {
  p <- .pol(m, policy); S <- length(m$start); k <- if (normalize) seq_len(S) else which(!m$terminal); Pp <- matrix(0, S, S); for (a in seq_len(ncol(p))) Pp <- Pp + p[, a] * m$P[, a, ]
  d <- numeric(S); d[k] <- solve(diag(length(k)) - m$gamma * t(Pp[k, k, drop = FALSE]), m$start[k]); if (normalize) d <- d * (1 - m$gamma); pmax(d, 0) * p
}

#' Constrained Markov decision processes
#'
#' Maximizes the expected discounted reward subject to an upper limit for the expected discounted cost. The Lagrange multiplier is found by bisection; if no deterministic policy meets the limit exactly, the solution mixes two deterministic policies, which gives a policy that is random in a few states.
#'
#' @param m Object of class `omniml_mdp` with `gamma < 1`.
#' @param cost Matrix `[state, action]` of costs.
#' @param limit Largest expected discounted cost from the initial distribution.
#' @param tol Tolerance of the bisection.
#' @return List with the `policy` (matrix), the multiplier `lambda`, the expected `reward` and `cost`.
#' @examples
#' m <- treatment_mdp(); tox <- matrix(rep(c(0, 1, 2, 0), c(4, 4, 4, 2)), 14, 3)
#' constrained_mdp(m, tox, limit = 3)[-1]
#' @export
constrained_mdp <- function(m, cost, limit, tol = 1e-10) {
  if (m$gamma >= 1) stop("gamma must be smaller than 1"); cost <- matrix(cost, nrow(m$r), ncol(m$r)); cost[m$terminal, ] <- 0
  f <- function(l) { z <- m; z$r <- m$r - l * cost; p <- policy_iteration(z)$policy; o <- occupancy(m, p) / (1 - m$gamma); list(o = o, r = sum(o * m$r), c = sum(o * cost)) }
  a <- f(0); if (a$c <= limit) return(list(policy = .occ_policy(a$o), lambda = 0, reward = a$r, cost = a$c))
  z <- m; z$r <- -cost; p <- policy_iteration(z)$policy; b <- sum(occupancy(m, p) * cost) / (1 - m$gamma); if (b > limit + 1e-9) stop("no policy meets the limit; the smallest cost is ", signif(b, 5))
  lo <- 0; hi <- 1; repeat { h <- f(hi); if (h$c <= limit) break; lo <- hi; a <- h; hi <- hi * 2; if (hi > 1e12) stop("no multiplier found") }
  while (hi - lo > tol * max(1, hi)) { mid <- (lo + hi) / 2; g <- f(mid); if (g$c <= limit) { hi <- mid; h <- g } else { lo <- mid; a <- g } }
  w <- if (a$c > h$c) (limit - h$c) / (a$c - h$c) else 0; o <- w * a$o + (1 - w) * h$o
  list(policy = .occ_policy(o), lambda = hi, reward = sum(o * m$r), cost = sum(o * cost))
}
.occ_policy <- function(o) { s <- rowSums(o); p <- o / ifelse(s > 0, s, 1); p[s <= 0, ] <- 1 / ncol(o); p }

#' Partially observed Markov decision processes
#'
#' `belief_update()` calculates the distribution of the hidden state after an action and an observation. `belief_iteration()` solves a problem with two hidden states by value iteration on a grid of beliefs with linear interpolation.
#'
#' @param belief Current distribution of the state.
#' @param action,obs Numbers of the action and of the observation.
#' @param m Object of class `omniml_mdp` that describes the hidden process.
#' @param Z Array `[next state, action, observation]` of observation probabilities.
#' @param n_grid Number of points of the grid.
#' @param tol Tolerance.
#' @return `belief_update()`: the new distribution, with the probability of the observation as attribute `prob`. `belief_iteration()`: list with the `belief` in state 1, the value `v`, the action values `q` and the `policy`.
#' @examples
#' # tiger problem: listen (1), open left (2), open right (3)
#' P <- array(0, c(2, 3, 2)); P[1, 1, 1] <- P[2, 1, 2] <- 1; P[, 2:3, ] <- 0.5
#' m <- mdp(P, rbind(c(-1, -100, 10), c(-1, 10, -100)), 0.95)
#' Z <- array(0.5, c(2, 3, 2)); Z[, 1, ] <- c(0.85, 0.15, 0.15, 0.85)
#' b <- belief_update(c(0.5, 0.5), 1, 1, m, Z); belief_update(b, 1, 1, m, Z)
#' @export
belief_update <- function(belief, action, obs, m, Z) {
  p <- drop(as.vector(belief) %*% m$P[, action, ]) * Z[, action, obs]; s <- sum(p); if (s <= 0) stop("the observation is impossible"); structure(p / s, prob = s)
}

#' @rdname belief_update
#' @export
belief_iteration <- function(m, Z, n_grid = 501, tol = 1e-8) {
  if (length(m$start) != 2) stop("two hidden states are required"); b <- seq(0, 1, length.out = n_grid); B <- cbind(b, 1 - b); A <- length(m$actions); K <- dim(Z)[3]
  J <- lapply(seq_len(A), function(a) lapply(seq_len(K), function(o) { u <- (B %*% m$P[, a, ]) * rep(Z[, a, o], each = n_grid); s <- rowSums(u); list(p = s, x = ifelse(s > 0, u[, 1] / ifelse(s > 0, s, 1), 0)) }))
  v <- numeric(n_grid); repeat { q <- vapply(seq_len(A), function(a) drop(B %*% m$r[, a]) + m$gamma * Reduce(`+`, lapply(J[[a]], function(j) j$p * stats::approx(b, v, j$x, rule = 2)$y)), numeric(n_grid)); w <- .rowmax(q); d <- max(abs(w - v)); v <- w; if (d < tol) break }
  list(belief = b, v = v, q = q, policy = .greedy(q))
}

#' Simulation of episodes and estimation of the model
#'
#' `rollout()` simulates episodes of a Markov decision process. `estimate_mdp()` estimates the transition probabilities and rewards from transitions by relative frequencies. `episode_returns()` calculates the discounted return of every episode.
#'
#' @param m Object of class `omniml_mdp`.
#' @param policy Policy, see [policy_eval()].
#' @param n Number of episodes.
#' @param horizon Largest number of steps.
#' @param start Initial state, or `NULL`: drawn from `m$start`.
#' @param seed Random seed.
#' @return `rollout()`: data frame with the columns `episode`, `t`, `s`, `a`, `r`, `s2`, `done` and `prob`, the probability of the action under the policy. `estimate_mdp()`: object of class `omniml_mdp` with the additional element `count`. `episode_returns()`: numeric vector.
#' @examples
#' m <- treatment_mdp(); d <- rollout(m, n = 200, seed = 1); head(d)
#' h <- estimate_mdp(d, 14, 3, m$gamma, terminal = 13:14); max(abs(h$P - m$P)[h$count > 0])
#' @export
rollout <- function(m, policy = NULL, n = 1, horizon = 1000, start = NULL, seed = NULL) .with_seed(seed, {
  p <- .pol(m, policy); S <- length(m$start); A <- ncol(p); Cp <- .cum_rows(p); CP <- .cum_rows(matrix(m$P, S * A)); id <- seq_len(n); s <- if (is.null(start)) .draw_rows(matrix(cumsum(m$start), 1), rep(1L, n)) else rep(as.integer(start), n); out <- vector("list", 64); t <- 0L
  while (length(id) && t < horizon) {
    a <- .draw_rows(Cp, s); k <- s + (a - 1L) * S; s2 <- .draw_rows(CP, k); r <- m$R[k + (s2 - 1) * S * A]; e <- m$sd[k]; if (any(e > 0)) r <- r + stats::rnorm(length(r), 0, e)
    dn <- m$terminal[s2]; t <- t + 1L; out[[t]] <- list(id, rep(t - 1L, length(id)), s, a, r, s2, dn, p[k]); id <- id[!dn]; s <- s2[!dn]
  }
  g <- lapply(1:8, function(j) unlist(lapply(out[seq_len(t)], `[[`, j))); names(g) <- c("episode", "t", "s", "a", "r", "s2", "done", "prob"); d <- as.data.frame(g); d <- d[order(d$episode, d$t), ]; rownames(d) <- NULL; d
})

#' @rdname rollout
#' @param data Data frame of transitions with the columns `s`, `a`, `r`, `s2`.
#' @param n_states,n_actions Numbers of states and actions.
#' @param gamma Discount factor.
#' @param terminal Numbers of the terminal states.
#' @param prior Number of pseudo-observations that are spread uniformly over the next states.
#' @param optimism `NULL`: pairs that were never observed stay in their state without reward. A number: such pairs give this reward in every step, which makes them attractive.
#' @export
estimate_mdp <- function(data, n_states, n_actions, gamma = 0.95, terminal = NULL, prior = 0, optimism = NULL) {
  S <- n_states; A <- n_actions; k <- data$s + (data$a - 1) * S + (data$s2 - 1) * S * A; N <- array(tabulate(k, S * A * S), c(S, A, S)); g <- rowsum(data$r, k); Rs <- array(0, c(S, A, S)); Rs[as.numeric(rownames(g))] <- g; n <- rowSums(N, dims = 2)
  R <- Rs / pmax(N, 1); P <- (N + prior / S) / as.vector(pmax(n + prior, 1e-300)); if (prior > 0) { rm <- rowSums(Rs, dims = 2) / pmax(n, 1); i <- which(N == 0); R[i] <- array(rm, c(S, A, S))[i] }
  for (i in which(n == 0)) { s <- (i - 1) %% S + 1; a <- (i - 1) %/% S + 1; if (prior == 0 || !is.null(optimism)) { P[s, a, ] <- 0; P[s, a, s] <- 1 }; R[s, a, ] <- if (is.null(optimism)) 0 else optimism }
  m <- mdp(P, R, gamma, terminal, start = if ("t" %in% names(data)) tabulate(data$s[data$t == 0], S) / sum(data$t == 0)); m$count <- n; m
}

#' @rdname rollout
#' @export
episode_returns <- function(data, gamma = 1) as.vector(rowsum(gamma^data$t * data$r, data$episode))

#' Plot of a grid world
#'
#' @param m Object of [grid_world()].
#' @param v Values of the states that are shown as colours and numbers, or `NULL`.
#' @param policy Actions that are shown as arrows, or `NULL`.
#' @param digits Number of digits.
#' @param col Colours from low to high values.
#' @param ... Passed to `plot()`.
#' @return No value.
#' @examples
#' m <- grid_world(5, 5, walls = c(8, 13)); f <- value_iteration(m); plot_grid(m, f$v, f$policy)
#' @export
plot_grid <- function(m, v = NULL, policy = NULL, digits = 1, col = grDevices::hcl.colors(50, "Blues", rev = TRUE)[1:35], ...) {
  g <- m$grid; if (is.null(g)) stop("not a grid world"); S <- g$nrow * g$ncol; x <- (seq_len(S) - 1) %% g$ncol + 0.5; y <- g$nrow - (seq_len(S) - 1) %/% g$ncol - 0.5; plot(NA, xlim = c(0, g$ncol), ylim = c(0, g$nrow), axes = FALSE, xlab = "", ylab = "", asp = 1, ...)
  sp <- c(g$goal, g$pits); f <- rep("white", S); k <- setdiff(seq_len(S), c(sp, g$walls)); if (!is.null(v)) { z <- v[k]; f[k] <- col[1 + round((length(col) - 1) * (z - min(z)) / max(diff(range(z)), 1e-12))] }
  f[g$goal] <- "#CFE8CF"; f[g$pits] <- "#F2C4BD"; f[g$walls] <- "grey45"; graphics::rect(x - 0.5, y - 0.5, x + 0.5, y + 0.5, col = f, border = "grey60"); graphics::text(x[g$goal], y[g$goal], "G", font = 2); if (length(g$pits)) graphics::text(x[g$pits], y[g$pits], "X", font = 2)
  if (!is.null(policy)) { d <- rbind(c(0, 1), c(1, 0), c(0, -1), c(-1, 0))[policy[k], , drop = FALSE] * 0.17; o <- if (is.null(v)) 0 else 0.12; graphics::arrows(x[k] - d[, 1], y[k] + o - d[, 2], x[k] + d[, 1], y[k] + o + d[, 2], length = 0.06, lwd = 1.5) }
  if (!is.null(v)) graphics::text(x[k], y[k] - 0.3, formatC(v[k], format = "f", digits = digits), cex = 0.75); invisible()
}

#' Bound for the effect of an estimated model
#'
#' Largest possible difference of the values of any policy in two Markov decision processes with the same states and actions (simulation lemma), and the largest loss of the policy that is optimal in the second one.
#'
#' @param m,m2 Objects of class `omniml_mdp`; `m2` is the approximation.
#' @return List with the largest error of the expected rewards `eps_r`, the largest L1 distance of the transition probabilities `eps_p`, the `bound` for the values, the bound of the `loss` and the `actual_loss`.
#' @examples
#' m <- treatment_mdp(); d <- rollout(m, n = 2000, seed = 1); h <- estimate_mdp(d, 14, 3, m$gamma, 13:14)
#' unlist(model_error(m, h))
#' @export
model_error <- function(m, m2) {
  if (m$gamma != m2$gamma || m$gamma >= 1) stop("the same gamma < 1 is required"); f <- value_iteration(m2, tol = 1e-10); v <- value_iteration(m, tol = 1e-10)$v
  er <- max(abs(m$r - m2$r)); ep <- max(rowSums(abs(m$P - m2$P), dims = 2)); vm <- max(abs(m2$r)) / (1 - m$gamma); b <- (er + m$gamma * ep * vm) / (1 - m$gamma); list(eps_r = er, eps_p = ep, bound = b, loss = 2 * b, actual_loss = max(v - policy_eval(m, f$policy)$v))
}
