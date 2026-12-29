# Policy gradients, deep reinforcement learning, imitation learning

#' Policy gradients for finite Markov decision processes
#'
#' For the softmax policy with one parameter for every state-action pair, `pg_exact()` calculates the expected return and its gradient, `pg_estimate()` returns the estimated gradient of every single episode for different weights of the score, and `pg_learn()` maximizes the expected return by gradient ascent.
#'
#' Weights of the score at time t: `"return"`: return of the complete episode, `"togo"`: return from time t (REINFORCE), `"baseline"`: return from time t minus the value of the state, `"td"`: one-step TD error (actor-critic), `"gae"`: generalized advantage estimate.
#'
#' @param m Object of class `omniml_mdp`.
#' @param theta Matrix `[state, action]` of parameters; `0`: uniform policy.
#' @return `pg_exact()`: list with the expected return `J`, the `gradient`, the `policy` and the `fisher`-preconditioned (natural) direction `natural`. `pg_estimate()`: matrix with one row per episode. `pg_learn()`: list with `theta`, the `policy` and the `history` of the exact expected return.
#' @examples
#' m <- treatment_mdp(); pg_exact(m, 0)$J
#' h <- pg_learn(m, "baseline", iterations = 50, batch = 20, seed = 1)$history; h[c(1, 50)]
#' @export
pg_exact <- function(m, theta = 0) {
  p <- .softmax(matrix(theta, nrow(m$r), ncol(m$r))); e <- policy_eval(m, p); d <- rowSums(occupancy(m, p, normalize = FALSE)); d[m$terminal] <- 0; A <- e$advantage; A[m$terminal, ] <- 0
  list(J = e$J, gradient = d * p * A, policy = p, natural = A)
}

#' @rdname pg_exact
#' @param n Number of episodes.
#' @param weight Weight of the score.
#' @param v Values of the states for `"baseline"`, `"td"` and `"gae"`; `NULL`: exact values.
#' @param lambda Parameter of `"gae"`.
#' @param horizon Largest length of an episode.
#' @param seed Random seed.
#' @export
pg_estimate <- function(m, theta = 0, n = 100, weight = c("togo", "return", "baseline", "td", "gae"), v = NULL, lambda = 0.95, horizon = 1000, seed = NULL) .with_seed(seed, {
  weight <- match.arg(weight); p <- .softmax(matrix(theta, nrow(m$r), ncol(m$r))); if (is.null(v) && weight %in% c("baseline", "td", "gae")) v <- policy_eval(m, p)$v; .pg_rows(m, p, rollout(m, p, n, horizon), n, weight, v, lambda)
})
.pg_rows <- function(m, p, d, n, weight, v, lambda) {
  S <- nrow(p); A <- ncol(p); g <- m$gamma; w <- .pg_weight(d, g, weight, v, lambda) * g^d$t; G <- matrix(0, n, S * A); f <- function(k, x) { a <- rowsum(x, k); i <- as.numeric(rownames(a)); G[i] <<- G[i] + a }
  f(d$episode + (d$s + (d$a - 1) * S - 1) * n, w); for (b in seq_len(A)) f(d$episode + (d$s + (b - 1) * S - 1) * n, -w * p[cbind(d$s, b)]); G
}
.pg_weight <- function(d, g, weight, v, lambda) {
  last <- c(d$episode[-1] != d$episode[-nrow(d)], TRUE); if (weight %in% c("td", "gae")) return(gae(d$r, v[d$s], ifelse(d$done, 0, v[d$s2]), last, g, if (weight == "td") 0 else lambda))
  G <- gae(d$r, numeric(nrow(d)), numeric(nrow(d)), last, g, 1); if (weight == "return") G[match(d$episode, d$episode)] else if (weight == "baseline") G - v[d$s] else G
}

#' @rdname pg_exact
#' @param method `"exact"` gradient, `"natural"` gradient, or the weights of the score with estimated gradients: `"togo"`, `"baseline"` (values: running averages of the returns) or `"td"` (values learned by TD).
#' @param iterations Number of updates.
#' @param batch Number of episodes per update.
#' @param alpha Step size of the policy.
#' @param beta Step size of the values.
#' @export
pg_learn <- function(m, method = c("baseline", "togo", "td", "exact", "natural"), iterations = 100, batch = 10, alpha = 0.1, beta = 0.1, theta = 0, horizon = 1000, seed = NULL) .with_seed(seed, {
  method <- match.arg(method); th <- matrix(theta, nrow(m$r), ncol(m$r)); v <- numeric(nrow(th)); h <- numeric(iterations)
  for (i in seq_len(iterations)) {
    if (method %in% c("exact", "natural")) { e <- pg_exact(m, th); th <- th + alpha * (if (method == "exact") e$gradient else e$natural) } else {
      p <- .softmax(th); d <- rollout(m, p, batch, horizon); y <- if (method == "td") d$r + m$gamma * ifelse(d$done, 0, v[d$s2]) else .pg_weight(d, m$gamma, "togo"); th <- th + alpha * colMeans(.pg_rows(m, p, d, batch, method, v, 0))
      if (method != "togo") { a <- rowsum(y - v[d$s], d$s); k <- as.integer(rownames(a)); nk <- tabulate(d$s, length(v))[k]; v[k] <- v[k] + (1 - (1 - beta)^nk) * a / nk }
    }
    h[i] <- policy_eval(m, .softmax(th))$J
  }
  list(theta = th, policy = .softmax(th), history = h)
})

#' Generalized advantage estimation
#'
#' @param r Rewards in the order of time.
#' @param v,v2 Values of the states before and after the transition; `v2` has to be 0 for terminal states.
#' @param last Is this the last transition of an episode or of a truncated segment?
#' @param gamma,lambda Discount factor and weight of the longer returns.
#' @return Vector of advantages; `lambda = 0` gives the TD errors, `lambda = 1` the returns minus the values.
#' @examples
#' gae(c(1, 1, 1), c(0, 0, 0), c(0, 0, 0), c(FALSE, FALSE, TRUE), 1, 1)
#' @export
gae <- function(r, v, v2, last, gamma = 0.99, lambda = 0.95) { .same_length(r = r, v = v, v2 = v2, last = last); d <- r + gamma * v2 - v; o <- d; k <- gamma * lambda; if (k > 0 && length(d) > 1) for (i in (length(d) - 1):1) if (!last[i]) o[i] <- d[i] + k * o[i + 1]; o }

#' Environments with continuous states
#'
#' `"cartpole"`: a pole on a cart is balanced by a push to the left or to the right; the reward is 1 in every step. `"dosing"`: a marker with drift is kept near its target by a dose that acts with delay (linear system with quadratic costs, continuous action); the optimal policy is known from [lqr()].
#'
#' @param name Name of the environment.
#' @param max_steps Time limit.
#' @return List with the functions `reset(n)` (initial states in rows) and `step(S, A)` (list with the new states `S`, the rewards `r` and `done`), the number of state variables `dim`, the number of actions `n_actions` (`NA` for a continuous action), `gamma` and `max_steps`; for `"dosing"` also the matrices `A`, `B`, `Q`, `R` and the noise `sd`.
#' @examples
#' e <- rl_env("cartpole"); s <- e$reset(2); e$step(s, c(1, 2))
#' @export
rl_env <- function(name = c("cartpole", "dosing"), max_steps = NULL) {
  name <- match.arg(name)
  if (name == "cartpole") list(name = name, dim = 4, n_actions = 2, gamma = 0.99, max_steps = max_steps %||% 200, reset = function(n) matrix(stats::runif(4 * n, -0.05, 0.05), n),
    step = function(S, A) { f <- ifelse(A == 2, 10, -10); cs <- cos(S[, 3]); sn <- sin(S[, 3]); tp <- (f + 0.05 * S[, 4]^2 * sn) / 1.1; th <- (9.8 * sn - cs * tp) / (0.5 * (4 / 3 - 0.1 * cs^2 / 1.1)); xa <- tp - 0.05 * th * cs / 1.1
      N <- cbind(S[, 1] + 0.02 * S[, 2], S[, 2] + 0.02 * xa, S[, 3] + 0.02 * S[, 4], S[, 4] + 0.02 * th); list(S = N, r = rep(1, nrow(S)), done = abs(N[, 1]) > 2.4 | abs(N[, 3]) > 12 * pi / 180) })
  else { A <- rbind(c(1, 0.5), c(0, 0.6)); B <- c(0, 0.5); Q <- diag(c(1, 0)); R <- 0.1; sd <- c(0.15, 0.05)
    list(name = name, dim = 2, n_actions = NA, gamma = 0.95, max_steps = max_steps %||% 40, A = A, B = B, Q = Q, R = R, sd = sd, reset = function(n) cbind(stats::rnorm(n, 0, 1.5), 0),
      step = function(S, a) { r <- -(rowSums((S %*% Q) * S) + R * a^2); N <- S %*% t(A) + outer(a, B); N <- N + cbind(stats::rnorm(nrow(S), 0, sd[1]), stats::rnorm(nrow(S), 0, sd[2])); list(S = N, r = r, done = rep(FALSE, nrow(S))) }) }
}

#' Linear quadratic control
#'
#' Solves the discounted Riccati equation for the system `s' = A s + B a + noise` with the reward `-(s'Qs + a'Ra)`.
#'
#' @param A,B,Q,R Matrices of the system and of the costs.
#' @param gamma Discount factor.
#' @param tol Tolerance.
#' @return List with the matrix `P` of the value function `-s'Ps - constant` and the gain `K` of the optimal action `a = -K s`.
#' @examples
#' e <- rl_env("dosing"); lqr(e$A, e$B, e$Q, e$R, e$gamma)$K
#' @export
lqr <- function(A, B, Q, R, gamma = 1, tol = 1e-12) { B <- as.matrix(B); R <- as.matrix(R); P <- Q; repeat { K <- solve(R + gamma * t(B) %*% P %*% B, gamma * t(B) %*% P %*% A); N <- Q + gamma * t(A) %*% P %*% (A - B %*% K); d <- max(abs(N - P)); P <- (N + t(N)) / 2; if (d < tol * max(1, max(abs(P)))) break }; list(P = P, K = K) }

.qnet <- function(size, out = 0.01) lapply(seq_len(length(size) - 1), function(l) { W <- matrix(stats::rnorm(size[l] * size[l + 1]), size[l]); W <- W / rep(sqrt(colSums(W^2)), each = size[l]) * (if (l == length(size) - 1) out else 1); list(W = W, b = numeric(size[l + 1])) })
.qnet_fwd <- function(w, X) { L <- length(w); H <- vector("list", L + 1); H[[1]] <- X; for (l in seq_len(L)) { Z <- H[[l]] %*% w[[l]]$W; Z <- Z + rep(w[[l]]$b, each = nrow(X)); H[[l + 1]] <- if (l < L) tanh(Z) else Z }; H }
.qnet_out <- function(w, X) { H <- .qnet_fwd(w, X); H[[length(H)]] }
.qnet_grad <- function(w, H, D) { g <- w; for (l in length(w):1) { g[[l]] <- list(W = crossprod(H[[l]], D), b = colSums(D)); if (l > 1) D <- tcrossprod(D, w[[l]]$W) * (1 - H[[l]]^2) }; g }
.qnet_adam <- function(lr) { m <- v <- NULL; t <- 0; function(w, g, clip = Inf, lr2 = lr) { u <- unlist(g); n <- sqrt(sum(u^2)); if (n > clip) u <- u * clip / n; if (is.null(m)) m <<- v <<- numeric(length(u)); t <<- t + 1; m <<- 0.9 * m + 0.1 * u; v <<- 0.999 * v + 0.001 * u^2; utils::relist(unlist(w) - lr2 * (m / (1 - 0.9^t)) / (sqrt(v / (1 - 0.999^t)) + 1e-8), w) } }

#' Deep Q-network
#'
#' Learns action values with a neural network, an epsilon-greedy policy, a replay memory and a target network. Several copies of the environment run at the same time.
#'
#' @param env Environment, see [rl_env()], with a finite number of actions.
#' @param hidden Sizes of the hidden layers.
#' @param steps Number of updates; in every update each of the `n_env` copies makes one step.
#' @param n_env Number of copies.
#' @param batch Size of the minibatch.
#' @param buffer Size of the replay memory; `0`: only the newest transitions are used.
#' @param target Number of updates between two copies of the target network; `0`: no target network.
#' @param double Select the action of the target with the online network (double DQN)?
#' @param lr Learning rate.
#' @param epsilon Final probability of a random action; it decreases linearly from 1 during the first 20 percent of the updates.
#' @param evaluate Number of updates between two evaluations of the greedy policy.
#' @param n_eval Number of episodes per evaluation.
#' @param seed Random seed.
#' @return Object of class `omniml_rl` with the network, `history` (update, average return of the greedy policy, average largest action value of the visited states) and the environment. `predict()` returns the actions, or the outputs of the network with `type = "value"`.
#' @examples
#' f <- dqn(rl_env("cartpole", 50), hidden = 16, steps = 200, evaluate = 100, n_eval = 3, seed = 1); f$history
#' @export
dqn <- function(env, hidden = c(64, 64), steps = 5000, n_env = 8, batch = 64, buffer = 20000, target = 200, double = TRUE, lr = 1e-3, epsilon = 0.05, evaluate = 500, n_eval = 20, seed = NULL) .with_seed(seed, {
  A <- env$n_actions; if (is.na(A)) stop("a finite number of actions is required"); w <- .qnet(c(env$dim, hidden, A)); wt <- w; opt <- .qnet_adam(lr); cap <- max(buffer, n_env); BS <- B2 <- matrix(0, cap, env$dim); Ba <- integer(cap); Br <- numeric(cap); Bd <- logical(cap); n <- pos <- 0; S <- env$reset(n_env); t <- integer(n_env); h <- NULL
  for (i in seq_len(steps)) {
    e <- max(epsilon, 1 - (1 - epsilon) * i / (0.2 * steps)); Q <- .qnet_out(w, S); a <- max.col(Q, "random"); u <- stats::runif(n_env) < e; a[u] <- sample.int(A, sum(u), TRUE); z <- env$step(S, a); t <- t + 1L
    k <- (pos + seq_len(n_env) - 1) %% cap + 1; BS[k, ] <- S; B2[k, ] <- z$S; Ba[k] <- a; Br[k] <- z$r; Bd[k] <- z$done; pos <- (pos + n_env) %% cap; n <- min(n + n_env, cap); S <- z$S; o <- z$done | t >= env$max_steps; if (any(o)) { S[o, ] <- env$reset(sum(o)); t[o] <- 0L }
    j <- if (buffer > 0) sample.int(n, min(batch, n), n < batch) else k; N <- B2[j, , drop = FALSE]; Qt <- .qnet_out(if (target > 0) wt else w, N); b <- if (double) max.col(.qnet_out(w, N), "first") else max.col(Qt, "first"); y <- Br[j] + env$gamma * Qt[cbind(seq_along(j), b)] * !Bd[j]
    H <- .qnet_fwd(w, BS[j, , drop = FALSE]); O <- H[[length(H)]]; ix <- cbind(seq_along(j), Ba[j]); D <- matrix(0, length(j), A); D[ix] <- pmin(pmax(O[ix] - y, -1), 1) / length(j); w <- opt(w, .qnet_grad(w, H, D), 10); if (target > 0 && i %% target == 0) wt <- w
    if (i %% evaluate == 0) h <- rbind(h, data.frame(update = i, return = mean(.env_run(env, function(s) max.col(.qnet_out(w, s), "first"), n_eval)), max_q = mean(.rowmax(.qnet_out(w, BS[sample.int(n, min(n, 500)), , drop = FALSE])))))
  }
  structure(list(net = w, history = h, env = env, type = "dqn", scale = 1), class = "omniml_rl")
})
.env_run <- function(env, act, n, discount = 1) { S <- env$reset(n); on <- rep(TRUE, n); G <- numeric(n); for (t in seq_len(env$max_steps)) { z <- env$step(S, act(S)); G <- G + on * discount^(t - 1) * z$r; on <- on & !z$done; S <- z$S; if (!any(on)) break }; G }

#' Actor-critic methods with neural networks
#'
#' Learns a stochastic policy and the values of the states with two networks. `"ppo"`: proximal policy optimization with the clipped ratio of the probabilities; `"a2c"`: one step with the ordinary policy gradient per batch; `"unclipped"`: several epochs without clipping. For a continuous action the policy is a normal distribution with a standard deviation that does not depend on the state.
#'
#' @param env Environment, see [rl_env()].
#' @param method Algorithm.
#' @param hidden Sizes of the hidden layers.
#' @param iterations Number of iterations; every iteration collects `n_env * steps` transitions.
#' @param n_env,steps Number of copies of the environment and of steps per iteration.
#' @param epochs,batch Number of passes through the data and size of the minibatches.
#' @param clip Largest relative change of the probabilities.
#' @param lambda Parameter of the generalized advantage estimate.
#' @param entropy Weight of the entropy of the policy.
#' @param lr Learning rate.
#' @param n_eval Number of episodes for the final evaluation.
#' @param seed Random seed.
#' @return Object of class `omniml_rl` with the networks and `history` (iteration, average return per finished episode, average Kullback-Leibler divergence between the old and the new policy, share of clipped ratios, entropy). `predict()` returns the most probable action, or the mean of the normal distribution.
#' @examples
#' f <- actor_critic(rl_env("cartpole", 50), hidden = 16, iterations = 5, steps = 32, seed = 1); f$history
#' @export
actor_critic <- function(env, method = c("ppo", "a2c", "unclipped"), hidden = c(64, 64), iterations = 50, n_env = 16, steps = 128, epochs = 10, batch = 256, clip = 0.2, lambda = 0.95, entropy = 0, lr = 1e-3, n_eval = 20, seed = NULL) .with_seed(seed, {
  method <- match.arg(method); A <- env$n_actions; cont <- is.na(A); if (method == "a2c") { epochs <- 1; batch <- n_env * steps }; pw <- .qnet(c(env$dim, hidden, if (cont) 1 else A)); vw <- .qnet(c(env$dim, hidden, 1), 1); ls <- list(list(b = 0)); op <- .qnet_adam(lr); ov <- .qnet_adam(lr); os <- .qnet_adam(lr); S <- env$reset(n_env); t <- integer(n_env); G <- numeric(n_env); H <- NULL; n <- n_env * steps; sc <- 1
  logp <- function(O, a) if (cont) stats::dnorm(a, O[, 1], exp(ls[[1]]$b), log = TRUE) else log(pmax(.softmax(O)[cbind(seq_along(a), a)], 1e-30))
  ent <- function(O) if (cont) ls[[1]]$b + 0.5 * log(2 * pi * exp(1)) else { P <- .softmax(O); -mean(rowSums(P * log(pmax(P, 1e-30)))) }
  for (it in seq_len(iterations)) {
    X <- N <- array(0, c(n_env, steps, env$dim)); a <- r <- lp <- matrix(0, n_env, steps); dn <- cut <- matrix(FALSE, n_env, steps); fin <- NULL
    for (j in seq_len(steps)) {
      O <- .qnet_out(pw, S); b <- if (cont) O[, 1] + exp(ls[[1]]$b) * stats::rnorm(n_env) else .draw_rows(.cum_rows(.softmax(O)), seq_len(n_env)); z <- env$step(S, b); t <- t + 1L; X[, j, ] <- S; N[, j, ] <- z$S; a[, j] <- b; r[, j] <- z$r; lp[, j] <- logp(O, b); dn[, j] <- z$done; G <- G + z$r; o <- z$done | t >= env$max_steps; cut[, j] <- o | j == steps; S <- z$S
      if (any(o)) { fin <- c(fin, G[o]); G[o] <- 0; t[o] <- 0L; S[o, ] <- env$reset(sum(o)) }
    }
    by <- function(M) as.vector(t(M)); X <- matrix(aperm(X, c(2, 1, 3)), n); N <- matrix(aperm(N, c(2, 1, 3)), n); a <- by(a); r <- by(r); lp <- by(lp); dn <- by(dn); cut <- by(cut); if (it == 1) sc <- 1 / max(stats::sd(r), 0.1 * mean(abs(r)), 1e-8); v <- .qnet_out(vw, X)[, 1]; v2 <- .qnet_out(vw, N)[, 1] * !dn
    ad <- gae(r * sc, v, v2, cut, env$gamma, lambda); y <- ad + v; ad <- (ad - mean(ad)) / (stats::sd(ad) + 1e-8); O0 <- .qnet_out(pw, X); s0 <- ls[[1]]$b
    for (ep in seq_len(epochs)) { q <- sample.int(n); for (b0 in seq(1, n, batch)) {
      i <- q[b0:min(b0 + batch - 1, n)]; nb <- length(i); Hp <- .qnet_fwd(pw, X[i, , drop = FALSE]); O <- Hp[[length(Hp)]]; ra <- exp(pmin(logp(O, a[i]) - lp[i], 20)); g <- ra * ad[i]; if (method == "ppo") g <- g * !((ra > 1 + clip & ad[i] > 0) | (ra < 1 - clip & ad[i] < 0)); if (method == "a2c") g <- ad[i]
      if (cont) { s <- exp(ls[[1]]$b); e <- (a[i] - O[, 1]) / s; D <- matrix(-g * e / s / nb); gs <- -mean(g * (e^2 - 1)) - entropy; ls <- os(ls, list(list(b = gs))) } else { P <- .softmax(O); D <- P * g; k <- cbind(seq_len(nb), a[i]); D[k] <- D[k] - g; if (entropy > 0) { L <- log(pmax(P, 1e-30)); D <- D + entropy * P * (L - rowSums(P * L)) }; D <- D / nb }
      pw <- op(pw, .qnet_grad(pw, Hp, D), 0.5); Hv <- .qnet_fwd(vw, X[i, , drop = FALSE]); vw <- ov(vw, .qnet_grad(vw, Hv, (Hv[[length(Hv)]] - y[i]) / nb), 0.5) } }
    O1 <- .qnet_out(pw, X); kl <- if (cont) { s1 <- exp(ls[[1]]$b); s2 <- exp(s0); mean(log(s1 / s2) + (s2^2 + (O0[, 1] - O1[, 1])^2) / (2 * s1^2) - 0.5) } else { P0 <- .softmax(O0); mean(rowSums(P0 * (log(pmax(P0, 1e-30)) - log(pmax(.softmax(O1), 1e-30))))) }
    H <- rbind(H, data.frame(iteration = it, return = if (is.null(fin)) NA else mean(fin), kl = kl, clipped = mean(abs(exp(logp(O1, a) - lp) - 1) > clip), entropy = ent(O1)))
  }
  f <- structure(list(net = pw, value = vw, sd = if (cont) exp(ls[[1]]$b), history = H, env = env, type = "policy", scale = sc), class = "omniml_rl"); f$final <- mean(.env_run(env, function(s) predict(f, s), n_eval)); f
})

#' @rdname dqn
#' @param object Fitted object.
#' @param newdata Matrix of states.
#' @param type `"action"` or `"value"`.
#' @param ... Not used.
#' @export
predict.omniml_rl <- function(object, newdata, type = c("action", "value"), ...) { type <- match.arg(type); X <- matrix(newdata, ncol = object$env$dim); O <- .qnet_out(object$net, X); if (type == "value") return(if (object$type == "dqn") O else .qnet_out(object$value, X)[, 1] / object$scale); if (is.na(object$env$n_actions)) O[, 1] else max.col(O, "first") }

#' @export
print.omniml_rl <- function(x, ...) { cat(if (x$type == "dqn") "Q-network" else "Policy network", " for the environment '", x$env$name, "', last average return ", format(round(utils::tail(x$history$return, 1), 1)), "\n", sep = ""); invisible(x) }

#' @rdname rl_env
#' @param env Environment.
#' @param policy Function of a matrix of states that returns the actions, or an object of [dqn()] or [actor_critic()].
#' @param n Number of episodes.
#' @param gamma Discount factor of the returns.
#' @param seed Random seed.
#' @export
env_returns <- function(env, policy, n = 100, gamma = 1, seed = NULL) .with_seed(seed, .env_run(env, if (is.function(policy)) policy else function(s) stats::predict(policy, s), n, gamma))

#' Imitation of an expert
#'
#' `behavior_clone()` estimates the policy of an expert from observed actions by relative frequencies in every state. `dagger()` lets the learned policy act, asks the expert for the action in every visited state, and repeats the estimation with all data.
#'
#' @param data Data frame of transitions with the columns `s` and `a`.
#' @param n_states,n_actions Numbers of states and actions.
#' @param smooth Number of pseudo-observations that are spread uniformly over the actions.
#' @return `behavior_clone()`: matrix `[state, action]`; states without data get equal probabilities. `dagger()`: list with the final `policy`, the exact expected return `J` and the number of labels after every iteration.
#' @examples
#' m <- grid_world(5, 5, slip = 0.2); e <- policy_iteration(m)$policy
#' d <- rollout(m, e, n = 2, seed = 1); policy_eval(m, behavior_clone(d, 25, 4))$J
#' dagger(m, e, iterations = 5, seed = 1)$J
#' @export
behavior_clone <- function(data, n_states, n_actions, smooth = 0) { N <- matrix(tabulate(data$s + (data$a - 1) * n_states, n_states * n_actions), n_states) + smooth / n_actions; k <- rowSums(N); N[k == 0, ] <- 1; N / rowSums(N) }

#' @rdname behavior_clone
#' @param m Object of class `omniml_mdp`.
#' @param expert Policy of the expert.
#' @param iterations Number of rounds.
#' @param episodes Number of episodes per round.
#' @param beta Probability that the expert acts, as a function of the round (from 1).
#' @param horizon Largest length of an episode.
#' @param seed Random seed.
#' @export
dagger <- function(m, expert, iterations = 10, episodes = 1, beta = function(i) as.numeric(i == 1), horizon = 100, seed = NULL) .with_seed(seed, {
  S <- length(m$start); A <- length(m$actions); E <- .pol(m, expert); C <- .cum_rows(E); p <- matrix(1 / A, S, A); D <- NULL; J <- n <- numeric(iterations)
  for (i in seq_len(iterations)) { b <- beta(i); d <- rollout(m, b * E + (1 - b) * p, episodes, horizon)[c("s", "a")]; d$a <- .draw_rows(C, d$s); D <- rbind(D, d); p <- behavior_clone(D, S, A); J[i] <- policy_eval(m, p)$J; n[i] <- nrow(D) }; list(policy = p, J = J, labels = n)
})

#' Inverse reinforcement learning and distribution matching
#'
#' `maxent_irl()` estimates a reward that is linear in features such that the maximum-entropy policy has the same discounted feature expectations as the demonstrations. `soft_policy()` calculates this policy for a given reward. `gail()` matches the discounted distribution of the state-action pairs by alternating the optimal discriminator and a policy update. `shape_reward()` adds the potential-based term `gamma * phi(s') - phi(s)` to the rewards.
#'
#' @param m Object of class `omniml_mdp` (the rewards are not used by `maxent_irl()` and `gail()`).
#' @param data Demonstrations, see [rollout()], or the matrix `[state, action]` of discounted visits (sum `1 / (1 - gamma)`).
#' @param features Matrix `[state, feature]` or array `[state, action, feature]`.
#' @param l2 Penalty of the coefficients.
#' @param temperature Weight of the entropy.
#' @param maxit Largest number of iterations.
#' @return `maxent_irl()`: list with the coefficients `w`, the estimated `reward`, the `policy`, the feature expectations of the demonstrations (`mu_expert`) and of the model (`mu`). `soft_policy()`: list with the soft values `v`, `q` and the `policy`. `gail()`: list with the `policy` and the Jensen-Shannon divergence in every iteration (`divergence`). `shape_reward()`: object of class `omniml_mdp`.
#' @examples
#' m <- grid_world(4, 4, slip = 0.1, gamma = 0.9); d <- rollout(m, soft_policy(m)$policy, 200, seed = 1)
#' X <- cbind(goal = seq_len(16) == 16 - 1, step = 1); f <- maxent_irl(m, d, X); round(f$mu - f$mu_expert, 4)
#' @export
maxent_irl <- function(m, data, features, l2 = 0, temperature = 1, maxit = 500) {
  S <- length(m$start); A <- length(m$actions); F <- if (length(dim(features)) == 3) matrix(features, S * A) else { features <- as.matrix(features); features[rep(seq_len(S), A), , drop = FALSE] }; F[rep(m$terminal, A), ] <- 0
  O <- if (is.data.frame(data)) .visits(data, S, A, m$gamma) else data; m0 <- m; if (is.data.frame(data)) m0$start <- tabulate(data$s[data$t == 0], S) / sum(data$t == 0); muE <- drop(crossprod(F, as.vector(O))); sol <- function(w) { m0$r <- matrix(F %*% w, S); soft_policy(m0, temperature) }
  fn <- function(w) sum(m0$start * sol(w)$v) - sum(w * muE) + l2 * sum(w^2) / 2; gr <- function(w) { mu <- drop(crossprod(F, as.vector(occupancy(m0, sol(w)$policy, normalize = FALSE)))); mu - muE + l2 * w }
  o <- stats::optim(rep(0, ncol(F)), fn, gr, method = "BFGS", control = list(maxit = maxit, reltol = 1e-12)); w <- o$par; names(w) <- colnames(F); p <- sol(w); list(w = w, reward = matrix(F %*% w, S), policy = p$policy, mu_expert = muE, mu = drop(crossprod(F, as.vector(occupancy(m0, p$policy, normalize = FALSE)))), loss = o$value)
}
.visits <- function(d, S, A, g) { v <- rowsum(g^d$t, d$s + (d$a - 1) * S); O <- matrix(0, S, A); O[as.integer(rownames(v))] <- v; O / length(unique(d$episode)) }

#' @rdname maxent_irl
#' @export
soft_policy <- function(m, temperature = 1, maxit = 1e5) { v <- numeric(length(m$start)); for (i in seq_len(maxit)) { q <- .backup(m, v); w <- temperature * .lse(q / temperature); w[m$terminal] <- 0; d <- max(abs(w - v)); v <- w; if (d < 1e-10) break }; list(v = v, q = q, policy = .softmax(q / temperature)) }

#' @rdname maxent_irl
#' @param iterations Number of iterations.
#' @param step Step size of the policy update.
#' @export
gail <- function(m, data, iterations = 100, step = 0.5, temperature = 0) {
  S <- length(m$start); A <- length(m$actions); O <- if (is.data.frame(data)) .visits(data, S, A, m$gamma) else data; O[m$terminal, ] <- 0; O <- O / sum(O); L <- matrix(0, S, A); m0 <- m; h <- numeric(iterations); nt <- !m$terminal
  for (i in seq_len(iterations)) { p <- .softmax(L); R <- occupancy(m, p, normalize = FALSE); R[m$terminal, ] <- 0; R <- R / sum(R); M <- (O + R) / 2; kl <- function(a) sum(ifelse(a > 0, a * log(a / M), 0)); h[i] <- (kl(O) + kl(R)) / 2; D <- (O + 1e-8) / (O + R + 2e-8); m0$r <- (log(D) - log1p(-D)) * nt; m0$r <- pmin(pmax(m0$r, -10), 10); if (temperature > 0) m0$r <- m0$r - temperature * log(p) * nt; q <- policy_eval(m0, p)$q; q <- q - rowMeans(q); L <- L + step * q * nt; L <- L - .rowmax(L); L <- pmax(L, -30) }
  list(policy = .softmax(L), divergence = h)
}

#' @rdname maxent_irl
#' @param phi Potential of every state; it should be 0 in terminal states.
#' @export
shape_reward <- function(m, phi) { S <- length(phi); phi[m$terminal] <- 0; d <- dim(m$R); m$R <- m$R + m$gamma * array(rep(phi, each = d[1] * d[2]), d) - array(phi, d); m$R[m$terminal, , ] <- 0; m$r <- rowSums(m$P * m$R, dims = 2); m }
