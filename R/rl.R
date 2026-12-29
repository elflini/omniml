# Learning from experience: prediction, control, linear value functions, off-policy evaluation

.one_draw <- function(cum, u) { j <- 1L; while (cum[j] < u && j < length(cum)) j <- j + 1L; j }
.sim_step <- function(m) {
  S <- length(m$start); A <- length(m$actions); nx <- cu <- vector("list", S * A); rw <- nx
  for (a in seq_len(A)) for (s in seq_len(S)) { k <- s + (a - 1) * S; p <- m$P[s, a, ]; j <- which(p > 0); nx[[k]] <- j; cu[[k]] <- cumsum(p[j]); rw[[k]] <- m$R[s, a, j] }
  noise <- any(m$sd > 0)
  function(s, a) { k <- s + (a - 1) * S; j <- if (length(nx[[k]]) == 1) 1L else .one_draw(cu[[k]], stats::runif(1)); r <- rw[[k]][j]; if (noise && m$sd[k] > 0) r <- r + stats::rnorm(1, 0, m$sd[k]); c(nx[[k]][j], r) }
}
.eps_greedy <- function(q, eps) { if (stats::runif(1) < eps) return(sample.int(length(q), 1)); b <- which(q >= max(q) - 1e-12); if (length(b) > 1) b[sample.int(length(b), 1)] else b }

#' Model-free prediction
#'
#' Estimates the values of the states under a policy from simulated episodes. All replications are calculated at the same time.
#'
#' `"mc"` uses the returns of the complete episodes (every visit or first visit), `"td"` the one-step target, `"nstep"` the n-step return, and `"lambda"` the lambda-return: with `online = TRUE` by eligibility traces during the episode, otherwise by the forward view at the end of the episode. `"mc"` and `"nstep"` are always applied at the end of the episode.
#'
#' @param m Object of class `omniml_mdp`.
#' @param policy Policy, see [policy_eval()].
#' @param method Target of the update.
#' @param episodes Number of episodes.
#' @param alpha Step size; `NULL`: one divided by the number of visits.
#' @param n Number of steps of `"nstep"`.
#' @param lambda Weight of the lambda-return.
#' @param online Update during the episode (`"td"` and `"lambda"`)?
#' @param first_visit Use only the first visit of a state in an episode (`"mc"`)?
#' @param v0 Initial values.
#' @param reps Number of replications.
#' @param horizon Largest length of an episode.
#' @param seed Random seed.
#' @return List with the average estimate `v`, the matrix `values` `[replication, state]`, and `rmse`, the root mean squared error over the non-terminal states after every episode, averaged over the replications.
#' @examples
#' m <- chain_mdp(5, left = 0); value_predict(m, method = "td", episodes = 50, alpha = 0.1, seed = 1)$v
#' @export
value_predict <- function(m, policy = NULL, method = c("td", "mc", "nstep", "lambda"), episodes = 100, alpha = 0.1, n = 3, lambda = 0.8, online = TRUE, first_visit = FALSE, v0 = 0, reps = 1, horizon = 1000, seed = NULL) .with_seed(seed, {
  method <- match.arg(method); S <- length(m$start); true <- policy_eval(m, policy)$v; k <- which(!m$terminal); g <- m$gamma; V <- matrix(rep_len(v0, S), reps, S, byrow = TRUE); V[, m$terminal] <- 0; cnt <- matrix(0, reps, S); err <- numeric(episodes)
  if (method == "td") lambda <- 0; on <- online && method %in% c("td", "lambda")
  for (e in seq_len(episodes)) {
    d <- rollout(m, policy, reps, horizon); L <- max(d$t) + 1; ix <- cbind(d$episode, d$t + 1L); fill <- function(x, z = NA) { M <- matrix(z, reps, L); M[ix] <- x; M }; Sm <- fill(d$s); Rm <- fill(d$r); Nm <- fill(d$s2)
    if (on) {
      E <- matrix(0, reps, S)
      for (t in seq_len(L)) { i <- which(!is.na(Sm[, t])); a <- cbind(i, Sm[i, t]); del <- Rm[i, t] + g * V[cbind(i, Nm[i, t])] - V[a]
        if (lambda == 0) { cnt[a] <- cnt[a] + 1; V[a] <- V[a] + (if (is.null(alpha)) 1 / cnt[a] else alpha) * del } else { E <- E * g * lambda; E[a] <- E[a] + 1; if (is.null(alpha)) { cnt[a] <- cnt[a] + 1; V[i, ] <- V[i, ] + del * E[i, , drop = FALSE] / pmax(cnt[i, , drop = FALSE], 1) } else V[i, ] <- V[i, ] + alpha * del * E[i, , drop = FALSE] } }
    } else {
      G <- matrix(NA_real_, reps, L); nx <- numeric(reps); vb <- function(t) { i <- !is.na(Nm[, t]); z <- numeric(reps); z[i] <- V[cbind(which(i), Nm[i, t])]; z }
      if (method == "nstep") {
        for (t in seq_len(L)) { h <- min(t + n - 1, L); z <- numeric(reps); for (u in t:h) z <- z + ifelse(is.na(Rm[, u]), 0, g^(u - t) * Rm[, u]); if (t + n - 1 <= L) z <- z + g^n * vb(h); G[, t] <- z }
      } else { l <- if (method == "mc") 1 else lambda; for (t in L:1) { i <- !is.na(Rm[, t]); last <- if (t == L) rep(TRUE, reps) else is.na(Rm[, t + 1]); b <- vb(t); nx <- ifelse(i, Rm[, t] + g * ifelse(last, b, (1 - l) * b + l * nx), 0); G[, t] <- nx } }
      use <- !is.na(Sm); if (first_visit && method == "mc") for (r in seq_len(reps)) use[r, ] <- use[r, ] & !duplicated(Sm[r, ])
      w <- which(use); key <- row(Sm)[w] + (Sm[w] - 1) * reps; dl <- if (is.null(alpha)) NULL else G[w] - V[key]
      if (is.null(alpha)) { sg <- rowsum(G[w], key); kk <- as.numeric(rownames(sg)); nn <- tabulate(key, reps * S)[kk]; V[kk] <- (V[kk] * cnt[kk] + sg) / (cnt[kk] + nn); cnt[kk] <- cnt[kk] + nn } else { sg <- rowsum(dl, key); kk <- as.numeric(rownames(sg)); V[kk] <- V[kk] + alpha * sg }
    }
    err[e] <- mean(sqrt(rowMeans((V[, k, drop = FALSE] - rep(true[k], each = reps))^2)))
  }
  list(v = colMeans(V), values = V, rmse = err)
})

#' Model-free control
#'
#' Learns action values from simulated episodes with an epsilon-greedy policy: Monte Carlo control, SARSA, expected SARSA, Q-learning and double Q-learning. With `planning > 0` every real step is followed by updates with transitions from the memory (Dyna-Q).
#'
#' @param m Object of class `omniml_mdp`.
#' @param method Algorithm.
#' @param episodes Number of episodes.
#' @param alpha Step size, or a function of the number of visits of the state-action pair.
#' @param epsilon Probability of a random action, or a function of the number of the episode.
#' @param planning Number of simulated updates after every real step: a state-action pair that has been observed is drawn, then one of its transitions.
#' @param q0 Initial action values.
#' @param max_steps Largest length of an episode.
#' @param seed Random seed.
#' @return List with the action values `q`, the greedy `policy`, and for every episode the sum of the rewards (`returns`) and the number of `steps`; `visits` counts the state-action pairs.
#' @examples
#' m <- grid_world(4, 4); f <- td_control(m, "q", episodes = 100, seed = 1); policy_eval(m, f$policy, "iterative", maxit = 1000)$J
#' @export
td_control <- function(m, method = c("q", "sarsa", "expected_sarsa", "double_q", "mc"), episodes = 500, alpha = 0.1, epsilon = 0.1, planning = 0, q0 = 0, max_steps = 1000, seed = NULL) .with_seed(seed, {
  method <- match.arg(method); S <- length(m$start); A <- length(m$actions); g <- m$gamma; Q <- matrix(q0, S, A); Q[m$terminal, ] <- 0; Q2 <- Q; N <- matrix(0, S, A); step <- .sim_step(m); te <- m$terminal; cs <- cumsum(m$start); ret <- len <- numeric(episodes)
  af <- if (is.function(alpha)) alpha else function(n) alpha; ef <- if (is.function(epsilon)) epsilon else function(i) epsilon; mem <- if (planning > 0) vector("list", S * A); seen <- integer(0)
  if (planning > 0 && method != "q") stop("planning is available for method = \"q\"")
  for (e in seq_len(episodes)) {
    s <- if (length(cs) == 1) 1L else .one_draw(cs, stats::runif(1)); eps <- ef(e); tot <- 0; t <- 0; a <- .eps_greedy(if (method == "double_q") Q[s, ] + Q2[s, ] else Q[s, ], eps); hs <- ha <- hr <- NULL; if (method == "mc") { hs <- ha <- integer(max_steps); hr <- numeric(max_steps) }
    while (!te[s] && t < max_steps) {
      z <- step(s, a); s2 <- z[1]; r <- z[2]; t <- t + 1; tot <- tot + r; end <- te[s2]
      if (method == "mc") { hs[t] <- s; ha[t] <- a; hr[t] <- r; b <- if (end) 1L else .eps_greedy(Q[s2, ], eps)
      } else {
        N[s, a] <- N[s, a] + 1; al <- af(N[s, a]); b <- 1L
        if (method == "double_q") {
          if (stats::runif(1) < 0.5) { y <- if (end) r else r + g * Q2[s2, .eps_greedy(Q[s2, ], 0)]; Q[s, a] <- Q[s, a] + al * (y - Q[s, a]) } else { y <- if (end) r else r + g * Q[s2, .eps_greedy(Q2[s2, ], 0)]; Q2[s, a] <- Q2[s, a] + al * (y - Q2[s, a]) }
          if (!end) b <- .eps_greedy(Q[s2, ] + Q2[s2, ], eps)
        } else if (method == "sarsa") { if (!end) b <- .eps_greedy(Q[s2, ], eps); Q[s, a] <- Q[s, a] + al * (r + (if (end) 0 else g * Q[s2, b]) - Q[s, a])
        } else {
          q2 <- Q[s2, ]; nxt <- if (end) 0 else if (method == "q") max(q2) else { w <- q2 >= max(q2) - 1e-12; eps * mean(q2) + (1 - eps) * mean(q2[w]) }; Q[s, a] <- Q[s, a] + al * (r + g * nxt - Q[s, a])
          if (planning > 0) { k <- s + (a - 1) * S; if (is.null(mem[[k]])) seen <- c(seen, k); mem[[k]] <- rbind(mem[[k]], c(s2, r))
            for (j in seq_len(planning)) { k <- seen[sample.int(length(seen), 1)]; M <- mem[[k]]; w <- M[sample.int(nrow(M), 1), ]; Q[k] <- Q[k] + al * (w[2] + (if (te[w[1]]) 0 else g * max(Q[w[1], ])) - Q[k]) } }
          if (!end) b <- .eps_greedy(Q[s2, ], eps)
        }
      }
      s <- s2; a <- b
    }
    if (method == "mc" && t > 0) { G <- 0; for (j in t:1) { G <- hr[j] + g * G; k <- hs[j] + (ha[j] - 1) * S; N[k] <- N[k] + 1; Q[k] <- Q[k] + af(N[k]) * (G - Q[k]) } }
    ret[e] <- tot; len[e] <- t
  }
  if (method == "double_q") Q <- (Q + Q2) / 2; list(q = Q, policy = .greedy(Q), returns = ret, steps = len, visits = N)
})

#' Monte Carlo tree search
#'
#' Plans the action for one state with simulated episodes. Nodes (state and depth) are selected by the upper confidence bound UCT; new nodes are evaluated by a random continuation.
#'
#' @param m Object of class `omniml_mdp`, used as simulator.
#' @param s Current state.
#' @param sims Number of simulations.
#' @param depth Largest number of steps.
#' @param c Width of the bonus; it is multiplied by the range of the returns observed so far.
#' @param rollout_policy Policy of the continuation; `NULL`: random.
#' @param seed Random seed.
#' @return List with the `action`, the estimated values `q` and the `visits` of the actions, and the number of `nodes`.
#' @examples
#' m <- grid_world(4, 4); mcts(m, 1, sims = 300, seed = 1)
#' @export
mcts <- function(m, s, sims = 1000, depth = 30, c = 1, rollout_policy = NULL, seed = NULL) .with_seed(seed, {
  S <- length(m$start); A <- length(m$actions); step <- .sim_step(m); p <- .cum_rows(.pol(m, rollout_policy)); N <- W <- array(0, c(depth, S, A)); g <- m$gamma; lo <- Inf; hi <- -Inf
  for (i in seq_len(sims)) {
    x <- s; pt <- pa <- ps <- integer(depth); rw <- numeric(depth); t <- 0; tree <- TRUE; last <- 0
    while (t < depth && !m$terminal[x]) {
      t <- t + 1
      if (tree) { n <- N[t, x, ]; a <- if (any(n == 0)) { z <- which(n == 0); tree <- FALSE; z[sample.int(length(z), 1)] } else { u <- W[t, x, ] / n + c * max(hi - lo, 1e-8) * sqrt(log(sum(n)) / n); which.max(u) }; last <- t } else a <- .one_draw(p[x, ], stats::runif(1))
      ps[t] <- x; pa[t] <- a; z <- step(x, a); rw[t] <- z[2]; x <- z[1]
    }
    G <- 0; if (t > 0) for (j in t:1) { G <- rw[j] + g * G; if (j <= last) { N[j, ps[j], pa[j]] <- N[j, ps[j], pa[j]] + 1; W[j, ps[j], pa[j]] <- W[j, ps[j], pa[j]] + G } }; lo <- min(lo, G); hi <- max(hi, G)
  }
  n <- N[1, s, ]; list(action = which.max(n), q = ifelse(n > 0, W[1, s, ] / n, NA), visits = n, nodes = sum(rowSums(N, dims = 2) > 0))
})

#' Basis functions for values of continuous states
#'
#' @param x Matrix of states (rows), or a vector for one dimension.
#' @param type `"rbf"`: normal kernels on a grid; `"fourier"`: cosines; `"poly"`: monomials; `"tile"`: indicators of overlapping grids.
#' @param k Number of centres, largest frequency, degree, or number of tiles per dimension.
#' @param range Matrix with the smallest and the largest value of every dimension in its rows.
#' @param width Standard deviation of the kernels as a multiple of the distance of the centres.
#' @param tilings Number of shifted grids.
#' @param normalize Divide the kernels by their sum?
#' @return Matrix with one row per state. The basis `"rbf"` starts with the constant 1 unless `normalize = TRUE`.
#' @examples
#' dim(rl_basis(seq(0, 1, 0.1), "rbf", k = 5)); dim(rl_basis(cbind(runif(5), runif(5)), "tile", k = 4))
#' @export
rl_basis <- function(x, type = c("rbf", "fourier", "poly", "tile"), k = 5, range = NULL, width = 0.7, tilings = 4, normalize = FALSE) {
  type <- match.arg(type); x <- as.matrix(x); D <- ncol(x); if (is.null(range)) range <- t(apply(x, 2, base::range)); range <- matrix(range, D); z <- t((t(x) - range[, 1]) / (range[, 2] - range[, 1])); if (type != "rbf") z <- pmin(pmax(z, 0), 1); gr <- function(v) as.matrix(expand.grid(rep(list(v), D)))
  switch(type, fourier = cos(pi * z %*% t(gr(0:k))), poly = { E <- gr(0:k); E <- E[rowSums(E) <= k, , drop = FALSE]; vapply(seq_len(nrow(E)), function(j) apply(z, 1, function(u) prod(u^E[j, ])), numeric(nrow(z))) },
    rbf = { C <- gr(seq(0, 1, length.out = k)); s <- width / (k - 1); d <- outer(rowSums(z^2), rowSums(C^2), "+") - 2 * z %*% t(C); B <- exp(-pmax(d, 0) / (2 * s^2)); if (normalize) B / rowSums(B) else cbind(1, B) },
    tile = do.call(cbind, lapply(seq_len(tilings) - 1, function(j) { i <- pmin(floor(z * k + j / tilings), k); id <- drop(i %*% (k + 1)^(seq_len(D) - 1)) + 1; M <- matrix(0, nrow(z), (k + 1)^D); M[cbind(seq_len(nrow(z)), id)] <- 1; M })))
}

#' Linear approximation of values
#'
#' `lstd()` solves the fixed-point equation of temporal-difference learning with linear features from transitions (least-squares TD). `lspi()` alternates least-squares TD for action values and policy improvement. `td_linear()` updates the coefficients with semi-gradient TD, in the order of the rows. `td_fixed_point()` calculates the exact fixed point, the projection of the true values and the error bound for a Markov decision process with known transitions, and tells whether the expected update is stable.
#'
#' @param X,X2 Matrices of features of the states before and after the transition; the rows of `X2` for terminal states are ignored.
#' @param r Rewards.
#' @param done Is the state after the transition terminal?
#' @param gamma Discount factor.
#' @param lambda Weight of the traces; `episode` has to give the episode of every row if `lambda > 0`.
#' @param ridge Penalty.
#' @param episode Number of the episode.
#' @param w Importance weights of the transitions.
#' @return `lstd()`: list with the coefficients `w`, the matrix `A` and the vector `b`. `td_linear()`: list with `w` and the matrix `path` of the coefficients. `lspi()`: list with `w`, the greedy actions in the last iteration and the number of iterations. `td_fixed_point()`: list with the matrix `A`, `b`, the fixed point `w`, the values `v_td` and `v_proj`, the errors `err_td` and `err_proj` in the norm weighted by `d`, the `bound` for `err_td`, the smallest real part of the eigenvalues of `A` and `stable`.
#' @examples
#' m <- chain_mdp(19); d <- rollout(m, n = 200, seed = 1); X <- rl_basis(1:21, "rbf", 5)
#' f <- lstd(X[d$s, ], X[d$s2, ], d$r, d$done, gamma = 1); round(X %*% f$w, 2)[c(2, 11, 20)]
#' @export
lstd <- function(X, X2, r, done = rep(FALSE, length(r)), gamma = 0.95, lambda = 0, ridge = 0, episode = NULL, w = NULL) {
  .same_length(X = X, X2 = X2, r = r, done = done); X <- as.matrix(X); X2 <- as.matrix(X2) * !done; Z <- X; if (lambda > 0) { if (is.null(episode)) stop("'episode' is required"); for (i in seq_len(nrow(X))[-1]) if (episode[i] == episode[i - 1]) Z[i, ] <- Z[i, ] + gamma * lambda * Z[i - 1, ] }
  if (!is.null(w)) Z <- Z * w; A <- crossprod(Z, X - gamma * X2); b <- drop(crossprod(Z, r)); list(w = drop(solve(A + diag(ridge, ncol(X)), b)), A = A, b = b)
}

#' @rdname lstd
#' @param alpha Step size, or a function of the number of the update.
#' @param w0 Initial coefficients.
#' @param record Number of updates between two stored vectors of coefficients.
#' @export
td_linear <- function(X, X2, r, done = rep(FALSE, length(r)), gamma = 0.95, alpha = 0.01, w = NULL, w0 = 0, record = 100) {
  .same_length(X = X, X2 = X2, r = r, done = done); X <- as.matrix(X); X2 <- as.matrix(X2) * !done; b <- rep_len(w0, ncol(X)); n <- nrow(X); P <- matrix(NA, n %/% record, ncol(X)); D <- t(gamma * X2 - X); X <- t(X); af <- if (is.function(alpha)) alpha else function(i) alpha; if (is.null(w)) w <- rep(1, n)
  for (i in seq_len(n)) { b <- b + af(i) * w[i] * (r[i] + sum(D[, i] * b)) * X[, i]; if (i %% record == 0) P[i / record, ] <- b }; list(w = b, path = P)
}

#' @rdname lstd
#' @param feature Function of a matrix of states that returns the features.
#' @param S,S2 Matrices of the states before and after the transition.
#' @param a Actions.
#' @param n_actions Number of actions.
#' @param maxit Largest number of iterations.
#' @param tol Tolerance for the coefficients.
#' @export
lspi <- function(feature, S, a, r, S2, done, n_actions, gamma = 0.95, ridge = 1e-3, maxit = 30, tol = 1e-4) {
  F <- feature(S); F2 <- feature(S2) * !done; p <- ncol(F); n <- nrow(F); b <- rep(0, p * n_actions); ex <- function(Z, a) { M <- matrix(0, n, p * n_actions); for (j in seq_len(n_actions)) { i <- a == j; M[i, (j - 1) * p + seq_len(p)] <- Z[i, ] }; M }; X <- ex(F, a); XX <- crossprod(X); y <- drop(crossprod(X, r))
  for (it in seq_len(maxit)) { g <- max.col(F2 %*% matrix(b, p), "first"); X2 <- ex(F2, g); w <- drop(solve(XX - gamma * crossprod(X, X2) + diag(ridge, length(b)), y)); d <- max(abs(w - b)) / max(1, max(abs(w))); b <- w; if (d < tol) break }
  list(w = matrix(b, p), action = max.col(F %*% matrix(b, p), "first"), iterations = it)
}

#' @rdname lstd
#' @param m Object of class `omniml_mdp`.
#' @param policy Policy whose values are approximated.
#' @param d Weights of the states; `NULL`: stationary distribution of the policy (on-policy).
#' @export
td_fixed_point <- function(m, X, policy = NULL, d = NULL) {
  p <- .pol(m, policy); S <- length(m$start); Pp <- matrix(0, S, S); for (a in seq_len(ncol(p))) Pp <- Pp + p[, a] * m$P[, a, ]; r <- rowSums(p * m$r); g <- m$gamma; X <- as.matrix(X); on <- is.null(d); if (on) { E <- rbind(t(diag(S) - Pp), 1); d <- pmax(qr.solve(E, c(numeric(S), 1)), 0) }
  A <- crossprod(X, d * (X - g * Pp %*% X)); b <- drop(crossprod(X, d * r)); w <- drop(solve(A, b)); v <- policy_eval(m, policy)$v; pj <- drop(X %*% solve(crossprod(X, d * X), crossprod(X, d * v))); nr <- function(z) sqrt(sum(d * z^2)); ev <- min(Re(eigen(A, only.values = TRUE)$values))
  list(A = A, b = b, w = w, v_td = drop(X %*% w), v_proj = pj, err_td = nr(X %*% w - v), err_proj = nr(pj - v), bound = if (on) nr(pj - v) / sqrt(1 - g^2) else NA, min_eigen = ev, stable = ev > 0)
}

#' Off-policy evaluation
#'
#' Estimates the expected return of a policy from episodes that were generated by another policy.
#'
#' `"is"`: importance sampling with the ratio of the complete episode, `"wis"`: the same with weights that are normalized to sum one, `"pdis"`: ratios up to the time of every reward, `"wpdis"`: the same with normalized weights, `"dm"`: direct method, the value of the policy in a model, `"dr"`: doubly robust estimator with the model as control variate.
#'
#' @param data Data frame of [rollout()]; the column `prob` holds the probabilities of the actions under the behaviour policy (known, or estimated with [behavior_clone()]).
#' @param policy Matrix `[state, action]` of the probabilities under the target policy, or the action of every state.
#' @param model Object of class `omniml_mdp` for `"dm"` and `"dr"`, usually from [estimate_mdp()].
#' @param gamma Discount factor.
#' @param n_states,n_actions Numbers of states and actions (needed if no `model` is given).
#' @param q Matrix of action values that is used instead of the values in the model.
#' @return Data frame with the `estimate`, the standard error `se` (not for `"dm"`) and the effective sample size `ess` of the weights of the complete episodes.
#' @examples
#' m <- treatment_mdp(); d <- rollout(m, n = 500, seed = 1); p <- rep(2, 14)
#' h <- estimate_mdp(d, 14, 3, m$gamma, 13:14); off_policy_eval(d, p, h); policy_eval(m, p)$J
#' @export
off_policy_eval <- function(data, policy, model = NULL, gamma = model$gamma, n_states = nrow(model$r), n_actions = ncol(model$r), q = NULL) {
  p <- if (is.matrix(policy)) policy else { z <- matrix(0, n_states, n_actions); z[cbind(seq_len(n_states), policy)] <- 1; z }
  d <- data[order(data$episode, data$t), ]; e <- match(d$episode, unique(d$episode)); n <- max(e); L <- max(d$t) + 1; ix <- cbind(e, d$t + 1L); rho <- matrix(1, n, L); rho[ix] <- p[cbind(d$s, d$a)] / d$prob; r <- matrix(0, n, L); r[ix] <- d$r; W <- .cum_prod(rho); gt <- rep(gamma^(seq_len(L) - 1), each = n); G <- rowSums(gt * r); w <- W[, L]
  se <- function(x) stats::sd(x) / sqrt(length(x)); ess <- sum(w)^2 / sum(w^2); ws <- if (sum(w) > 0) sum(w * G) / sum(w) else NA; Wn <- W / rep(pmax(colMeans(W), 1e-300), each = n); pd <- rowSums(gt * W * r); wp <- rowSums(gt * Wn * r)
  out <- data.frame(estimate = c(mean(w * G), ws, mean(pd), mean(wp)), se = c(se(w * G), sqrt(sum(w^2 * (G - ws)^2)) / sum(w), se(pd), NA), row.names = c("is", "wis", "pdis", "wpdis"))
  if (!is.null(model) || !is.null(q)) {
    f <- if (is.null(q)) policy_eval(model, p)$q else q; v <- rowSums(p * f); s0 <- d$s[!duplicated(e)]; Q <- V <- matrix(0, n, L); Q[ix] <- f[cbind(d$s, d$a)]; V[ix] <- v[d$s]; Wl <- cbind(1, W[, -L, drop = FALSE]); dr <- rowSums(gt * (W * (r - Q) + Wl * V)); out <- rbind(out, dm = data.frame(estimate = mean(v[s0]), se = NA), dr = data.frame(estimate = mean(dr), se = se(dr)))
  }
  out$ess <- ess; out
}
.cum_prod <- function(M) { if (ncol(M) > 1) for (j in 2:ncol(M)) M[, j] <- M[, j] * M[, j - 1]; M }

#' Policies from a fixed set of transitions
#'
#' Value iteration in the estimated model without further interaction with the environment. `"naive"` trusts all estimates, `"pessimistic"` subtracts `penalty / sqrt(n)` from the reward of a state-action pair with n observations and excludes pairs that were never observed, `"support"` allows only pairs with at least `min_count` observations.
#'
#' @param data Data frame of transitions, see [rollout()].
#' @param n_states,n_actions,gamma,terminal See [estimate_mdp()].
#' @param method Treatment of rare actions.
#' @param penalty Size of the penalty; as a guide, the standard deviation of a one-step target.
#' @param min_count Smallest number of observations for `"support"`.
#' @param unseen Value of pairs without observations for `"naive"`.
#' @return List with the `policy`, the estimated action values `q`, the values `v` and the `count` of the pairs.
#' @examples
#' m <- treatment_mdp(); d <- rollout(m, n = 50, seed = 1)
#' sapply(c("naive", "pessimistic"), function(k) policy_eval(m, offline_policy(d, 14, 3, 0.95, 13:14, k)$policy)$J)
#' @export
offline_policy <- function(data, n_states, n_actions, gamma = 0.95, terminal = NULL, method = c("naive", "pessimistic", "support"), penalty = 5, min_count = 10, unseen = 0) {
  method <- match.arg(method); m <- estimate_mdp(data, n_states, n_actions, gamma, terminal); n <- m$count; bad <- switch(method, naive = n == 0, pessimistic = n == 0, support = n < min_count); for (s in which(rowSums(!bad) == 0)) bad[s, ] <- n[s, ] < max(n[s, ]); r <- m$r; if (method == "pessimistic") r <- r - penalty / sqrt(pmax(n, 1)); r[m$terminal, ] <- 0; m$r <- r; v <- numeric(n_states)
  for (i in 1:1e5) { q <- .backup(m, v); q[bad] <- if (method == "naive") unseen else -Inf; w <- .rowmax(q); w[!is.finite(w)] <- 0; w[m$terminal] <- 0; d <- max(abs(w - v)); v <- w; if (d < 1e-8) break }
  list(policy = max.col(ifelse(is.finite(q), q, -1e300), "first"), q = q, v = v, count = n)
}

#' Distribution of the return
#'
#' Calculates the distribution of the discounted return of a policy on a grid of values by the distributional Bellman operator with projection (categorical representation).
#'
#' @param m Object of class `omniml_mdp` without noise of the rewards.
#' @param policy Policy, see [policy_eval()].
#' @param atoms Number of support points.
#' @param range Smallest and largest return; `NULL`: bounds from the rewards.
#' @param tol Tolerance for the largest change of a probability.
#' @return List with the support `z`, the matrix `prob` `[state, atom]` and the means `v`.
#' @examples
#' m <- treatment_mdp(); f <- return_distribution(m, rep(2, 14), atoms = 201); max(abs(f$v - policy_eval(m, rep(2, 14))$v))
#' @export
return_distribution <- function(m, policy = NULL, atoms = 201, range = NULL, tol = 1e-8) {
  if (any(m$sd > 0)) stop("rewards with noise are not supported"); p <- .pol(m, policy); S <- length(m$start); if (is.null(range)) { if (m$gamma >= 1) stop("'range' is required for gamma = 1"); range <- base::range(0, m$R) / (1 - m$gamma) }; z <- seq(range[1], range[2], length.out = atoms); dz <- z[2] - z[1]
  P <- matrix(0, S, atoms); i0 <- pmin(pmax((0 - z[1]) / dz, 0), atoms - 1); put <- function(b, w) { l <- floor(b + 1e-12); f <- b - l; f[f < 1e-10] <- 0; k <- c(l + 1, pmin(l + 2, atoms)); o <- numeric(atoms); g <- rowsum(c(w * (1 - f), w * f), k); o[as.integer(rownames(g))] <- g; o }; P[, ] <- rep(put(i0, 1), each = S); tr <- which(array(rep(p, S), dim(m$P)) * m$P > 0, arr.ind = TRUE); tr <- tr[!m$terminal[tr[, 1]], , drop = FALSE]; w <- p[tr[, 1:2, drop = FALSE]] * m$P[tr]; B <- lapply(seq_len(nrow(tr)), function(i) { b <- pmin(pmax((m$R[tr[i, , drop = FALSE]] + m$gamma * z - z[1]) / dz, 0), atoms - 1); l <- floor(b + 1e-12); f <- b - l; f[f < 1e-10] <- 0; M <- matrix(0, atoms, atoms); M[cbind(seq_len(atoms), l + 1)] <- 1 - f; j <- f > 0; M[cbind(which(j), l[j] + 2)] <- M[cbind(which(j), l[j] + 2)] + f[j]; M })
  key <- vapply(seq_along(B), function(i) paste(tr[i, 1], tr[i, 3]), ""); s1 <- tr[, 1]; s2 <- tr[, 3]
  repeat { Q <- P; Q[unique(s1), ] <- 0; for (i in seq_along(B)) Q[s1[i], ] <- Q[s1[i], ] + w[i] * drop(P[s2[i], ] %*% B[[i]]); d <- max(abs(Q - P)); P <- Q; if (d < tol) break }
  list(z = z, prob = P, v = drop(P %*% z))
}
