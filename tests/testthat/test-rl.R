chk <- function(m, f) { b <- m$r + m$gamma * apply(m$P, 2, function(p) p %*% f$v); expect_equal(f$v[!m$terminal], apply(b, 1, max)[!m$terminal], tolerance = 1e-7) }

test_that("dynamic programming solves the Bellman equations", {
  for (s in 1:4) { m <- random_mdp(8, 3, 3, 0.9, seed = s); f <- policy_iteration(m); chk(m, f); for (k in c("sync", "gauss_seidel", "prioritized")) expect_equal(value_iteration(m, k, tol = 1e-10)$v, f$v, tolerance = 1e-7)
    p <- matrix(runif(24), 8); p <- p / rowSums(p); e <- policy_eval(m, p); expect_equal(policy_eval(m, p, "iterative")$v, e$v, tolerance = 1e-7); expect_equal(rowSums(p * e$q), e$v); expect_true(all(f$v >= e$v - 1e-10)); expect_true(all(diff(f$history) >= -1e-10))
    o <- occupancy(m, p); expect_equal(sum(o), 1); expect_equal(sum(o * m$r) / 0.1, e$J); expect_equal(o / rowSums(o), p, tolerance = 1e-8) }
  # brute force over all deterministic policies
  m <- random_mdp(4, 3, 2, 0.8, seed = 9); G <- as.matrix(expand.grid(rep(list(1:3), 4))); expect_equal(max(apply(G, 1, function(p) policy_eval(m, p)$J)), policy_iteration(m)$v %*% m$start |> drop())
  l <- lookahead(m, 0, 3); expect_equal(l$v, { v <- numeric(4); for (i in 1:3) v <- apply(m$r + 0.8 * apply(m$P, 2, function(p) p %*% v), 1, max); v })
  g <- grid_world(5, 5, walls = c(8, 13)); expect_equal(value_iteration(g)$v[c(24, 19, 1)], c(10, 8.5, 0.9508), tolerance = 1e-3); w <- grid_world(4, 4, slip = 0.3, pits = 7); expect_equal(range(rowSums(w$P, dims = 2)), c(1, 1))
  expect_equal(policy_eval(chain_mdp(19))$v[2:20], (1:19) / 10 - 1); expect_error(policy_eval(grid_world(3, 3, gamma = 1), rep(1, 9))); expect_error(mdp(array(1, c(2, 2, 2)), matrix(0, 2, 2)))
  s <- shape_reward(m, c(1, -2, 3, 0.5)); expect_equal(policy_iteration(s)$policy, policy_iteration(m)$policy); expect_equal(policy_iteration(s)$v, policy_iteration(m)$v - c(1, -2, 3, 0.5))
})

test_that("constraints and beliefs", {
  m <- treatment_mdp(); tox <- matrix(rep(c(0, 1, 2, 0), c(4, 4, 4, 2)), 14, 3); a <- constrained_mdp(m, tox, 100); expect_equal(a$lambda, 0); expect_equal(a$reward, policy_eval(m, policy_iteration(m)$policy)$J)
  b <- constrained_mdp(m, tox, 1.5); expect_equal(b$cost, 1.5, tolerance = 1e-6); expect_equal(sum(occupancy(m, b$policy) * tox) / 0.05, 1.5, tolerance = 1e-6); expect_equal(policy_eval(m, b$policy)$J, b$reward, tolerance = 1e-6); expect_lt(b$reward, a$reward); expect_equal(sum(rowSums(b$policy > 1e-9) > 1 & rowSums(occupancy(m, b$policy)) > 1e-9), 1); expect_error(constrained_mdp(m, tox + 1, 0.01))
  P <- array(0, c(2, 3, 2)); P[1, 1, 1] <- P[2, 1, 2] <- 1; P[, 2:3, ] <- 0.5; h <- mdp(P, rbind(c(-1, -100, 10), c(-1, 10, -100)), 0.95); Z <- array(0.5, c(2, 3, 2)); Z[, 1, ] <- c(0.85, 0.15, 0.15, 0.85)
  u <- belief_update(c(0.5, 0.5), 1, 1, h, Z); expect_equal(as.vector(u), c(0.85, 0.15)); expect_equal(attr(u, "prob"), 0.5); f <- belief_iteration(h, Z); expect_equal(f$v, rev(f$v), tolerance = 1e-6); expect_equal(f$policy[251], 1L); expect_equal(f$policy[c(1, 501)], c(2L, 3L)); expect_equal(f$v[251], 19.37, tolerance = 0.01)
})

test_that("bandits", {
  p <- c(0.3, 0.5, 0.6); for (k in c("greedy", "egreedy", "ucb", "kl_ucb", "thompson", "gradient", "random")) { b <- bandit_sim(p, k, 200, 20, seed = 1); expect_equal(sum(b$pulls), 200); expect_equal(mean(b$final), sum(b$pulls * (0.6 - p))); expect_equal(b$regret[200], mean(b$final)) }
  expect_equal(bandit_sim(p, "random", 300, 400, seed = 2)$regret[300], 300 * mean(0.6 - p), tolerance = 0.05); expect_equal(bandit_sim(c(0, 1), "ucb", 100, 5, "gaussian", sd = 1e-9, c = 0, seed = 1)$final, rep(1, 5)); u <- omniml:::.kl_up(0.3, 0.2); expect_equal(omniml:::.kl_bern(0.3, u), 0.2, tolerance = 1e-6)
  expect_equal(unname(bandit_bound(c(0.5, 0.6), 100)["lower"]), 0.1 / (0.5 * log(0.5 / 0.6) + 0.5 * log(0.5 / 0.4)) * log(100)); th <- cbind(c(0, 1), c(0, -1)); r <- sapply(c("linucb", "random"), function(k) mean(contextual_sim(th, k, 300, 5, seed = 1)$final)); expect_lt(r[1], r[2] / 5)
})

test_that("simulation and estimation of the model", {
  m <- treatment_mdp(); d <- rollout(m, rep(2, 14), 4000, seed = 1); g <- episode_returns(d, m$gamma); expect_lt(abs(mean(g) - policy_eval(m, rep(2, 14))$J), 4 * sd(g) / sqrt(4000)); expect_true(all(d$s2[-nrow(d)][d$episode[-1] == d$episode[-nrow(d)]] == d$s[-1][d$episode[-1] == d$episode[-nrow(d)]]))
  h <- estimate_mdp(d, 14, 3, m$gamma, 13:14); i <- which(d$s == 6 & d$a == 2); expect_equal(h$P[6, 2, ], tabulate(d$s2[i], 14) / length(i)); expect_equal(h$r[6, 2], mean(d$r[i])); expect_equal(h$count[6, 2], length(i)); z <- unlist(model_error(m, estimate_mdp(rollout(m, n = 3000, seed = 2), 14, 3, m$gamma, 13:14))); expect_lt(z["actual_loss"], z["loss"])
  n <- mdp(m$P, m$r, 0.95, 13:14, sd = 2); e <- rollout(n, n = 2000, seed = 1); expect_equal(sd(e$r - n$r[cbind(e$s, e$a)]), 2, tolerance = 0.05)
})

test_that("temporal-difference learning", {
  m <- chain_mdp(7); f <- function(...) value_predict(m, episodes = 4, reps = 3, seed = 1, ...)$values
  expect_equal(f(method = "lambda", online = FALSE, lambda = 1), f(method = "mc")); expect_equal(f(method = "nstep", n = 1), f(method = "td", online = FALSE)); expect_equal(f(method = "nstep", n = 1000), f(method = "mc")); expect_equal(f(method = "lambda", lambda = 0), f(method = "td"))
  # forward view equals backward view for offline updates
  d <- rollout(m, n = 1, seed = 3); v <- c(0, seq(-0.5, 0.4, length.out = 7), 0); del <- d$r + v[d$s2] - v[d$s]; e <- numeric(9); u <- e; for (t in seq_len(nrow(d))) { e <- 0.7 * e; e[d$s[t]] <- e[d$s[t]] + 1; u <- u + 0.1 * del[t] * e }
  expect_equal(value_predict(m, method = "lambda", online = FALSE, lambda = 0.7, episodes = 1, v0 = v, seed = 3)$v, v + u)
  a <- value_predict(m, method = "mc", alpha = NULL, first_visit = TRUE, episodes = 3000, seed = 1); expect_lt(max(abs(a$v - policy_eval(m)$v)), 0.08); b <- value_predict(m, method = "td", alpha = 0.02, episodes = 3000, seed = 1); expect_lt(tail(b$rmse, 1), 0.08)
  g <- grid_world(4, 4, slip = 0.1); o <- policy_iteration(g); for (k in c("q", "sarsa", "expected_sarsa", "double_q", "mc")) { z <- td_control(g, k, 1500, alpha = 0.05, seed = 2); expect_gt(policy_eval(g, z$policy, "iterative", maxit = 500)$J, o$v[1] - 0.8) }
  q <- td_control(g, "q", 5000, alpha = function(n) 1 / n^0.7, epsilon = 0.5, seed = 1); expect_lt(abs(max(q$q[1, ]) - o$v[1]), 0.35); w <- td_control(g, "q", 40, planning = 20, seed = 1); expect_lt(sum(w$steps), sum(td_control(g, "q", 40, seed = 1)$steps)); expect_true(mcts(grid_world(4, 4), 1, 800, seed = 1)$action %in% 2:3)
})

test_that("linear value functions", {
  m <- random_mdp(12, 2, 3, 0.9, seed = 4); X <- diag(12); f <- td_fixed_point(m, X); expect_equal(f$v_td, policy_eval(m)$v, tolerance = 1e-6); B <- rl_basis(1:12, "poly", 2); u <- td_fixed_point(m, B); expect_lt(u$err_td, u$bound); expect_gte(u$err_td, u$err_proj - 1e-10); expect_true(u$stable)
  d <- rollout(m, n = 1, horizon = 30000, seed = 1); l <- lstd(B[d$s, ], B[d$s2, ], d$r, gamma = 0.9); expect_equal(drop(B %*% l$w), u$v_td, tolerance = 0.03); h <- estimate_mdp(d, 12, 2, 0.9); p <- matrix(tabulate(d$s + 12 * (d$a - 1), 24), 12); expect_equal(unname(lstd(X[d$s, ], X[d$s2, ], d$r, gamma = 0.9)$w), policy_eval(h, p / rowSums(p))$v, tolerance = 1e-8)
  e <- rollout(chain_mdp(5), n = 50, seed = 1); Y <- diag(7)[, 2:6]; a <- lstd(Y[e$s, ], Y[e$s2, ], e$r, e$done, gamma = 1, lambda = 1, episode = e$episode)$w; G <- omniml:::.pg_weight(e, 1, "togo"); expect_equal(a, unname(tapply(G, e$s, mean))[1:5], ignore_attr = TRUE)
  t <- td_linear(B[d$s, ], B[d$s2, ], d$r, gamma = 0.9, alpha = 0.05); expect_equal(dim(t$path), c(300, 3)); expect_equal(drop(B %*% t$w), u$v_td, tolerance = 0.15); z <- lspi(function(s) diag(12)[s[, 1], ], matrix(d$s), d$a, d$r, matrix(d$s2), d$done, 2, 0.9, ridge = 1e-8); expect_equal(max.col(z$w, "first"), policy_iteration(h)$policy)
  T1 <- rl_basis(cbind(runif(20), runif(20)), "tile", 4, range = rbind(0:1, 0:1)); expect_equal(rowSums(T1), rep(4, 20)); expect_equal(rowSums(rl_basis(runif(5), "rbf", 6, normalize = TRUE)), rep(1, 5)); expect_equal(rl_basis(c(0, 0.5, 1), "fourier", 1), cbind(1, c(1, 0, -1)), ignore_attr = TRUE)
})

test_that("evaluation with data of another policy", {
  # all episodes of a small problem are enumerated: the estimators are unbiased
  P <- array(0, c(3, 2, 3)); P[1, 1, 2] <- 1; P[1, 2, 2] <- 0.5; P[1, 2, 3] <- 0.5; P[2, , 3] <- 1; P[3, , 3] <- 1; m <- mdp(P, rbind(c(1, 2), c(0, 3), 0), 0.9, 3, start = 1); b <- rbind(c(0.4, 0.6), c(0.7, 0.3), 0.5); p <- rbind(c(0.8, 0.2), c(0.1, 0.9), 0.5)
  E <- list(); pr <- NULL; k <- 0; for (a in 1:2) for (s2 in 2:3) if (P[1, a, s2] > 0) for (a2 in if (s2 == 2) 1:2 else 0) { k <- k + 1; q <- data.frame(episode = k, t = 0, s = 1, a = a, r = m$r[1, a], s2 = s2, done = s2 == 3, prob = b[1, a]); w <- b[1, a] * P[1, a, s2]; if (a2) { q <- rbind(q, data.frame(episode = k, t = 1, s = 2, a = a2, r = m$r[2, a2], s2 = 3, done = TRUE, prob = b[2, a2])); w <- w * b[2, a2] }; E[[k]] <- q; pr <- c(pr, w) }
  expect_equal(sum(pr), 1); Q <- matrix(c(0.5, 1, 0, 2, -1, 0), 3); v <- sapply(E, function(e) { e$episode <- 1; off_policy_eval(e, p, gamma = 0.9, n_states = 3, n_actions = 2, q = Q)[c("is", "pdis", "dr"), "estimate"] }); expect_equal(drop(v %*% pr), rep(policy_eval(m, p)$J, 3))
  o <- treatment_mdp(); d <- rollout(o, n = 3000, seed = 1); u <- off_policy_eval(d, matrix(1 / 3, 14, 3), estimate_mdp(d, 14, 3, 0.95, 13:14)); expect_equal(u["is", "estimate"], mean(episode_returns(d, 0.95))); expect_equal(u["is", "ess"], 3000); expect_equal(u["wis", "estimate"], u["is", "estimate"])
  expect_equal(offline_policy(d, 14, 3, 0.95, 13:14)$policy[1:12], policy_iteration(estimate_mdp(d, 14, 3, 0.95, 13:14))$policy[1:12]); f <- return_distribution(o, rep(2, 14), atoms = 401); expect_equal(f$v, policy_eval(o, rep(2, 14))$v, tolerance = 1e-5); g <- episode_returns(rollout(o, rep(2, 14), 4000, start = 2, seed = 5), 0.95); expect_equal(sum(f$prob[2, f$z <= -20]), mean(g <= -20), tolerance = 0.05)
})

test_that("policy gradients", {
  m <- treatment_mdp(); set.seed(1); th <- matrix(rnorm(42), 14); e <- pg_exact(m, th); num <- th; for (i in 1:42) { a <- b <- th; a[i] <- a[i] + 1e-5; b[i] <- b[i] - 1e-5; num[i] <- (pg_exact(m, a)$J - pg_exact(m, b)$J) / 2e-5 }; expect_equal(e$gradient, num, tolerance = 1e-6)
  tr <- sapply(c("return", "togo", "baseline", "td", "gae"), function(w) { G <- pg_estimate(m, th, 4000, w, seed = 1); z <- (colMeans(G) - as.vector(e$gradient)) / (apply(G, 2, sd) / sqrt(4000) + 1e-9); expect_lt(max(abs(z)), 5); sum(apply(G, 2, var)) }); expect_lt(tr["togo"], tr["return"]); expect_lt(tr["baseline"], tr["togo"]); expect_lt(tr["td"], tr["baseline"])
  expect_true(all(diff(pg_learn(m, "exact", 30, alpha = 0.05)$history) > 0)); expect_gt(tail(pg_learn(m, "baseline", 100, 20, seed = 1)$history, 1), policy_eval(m)$J + 1); r <- rnorm(6); v <- rnorm(7); expect_equal(gae(r, v[1:6], c(v[2:6], 0), 1:6 == 6, 0.9, 1), rev(Reduce(function(a, b) b + 0.9 * a, rev(r), accumulate = TRUE)) - v[1:6])
  w <- omniml:::.qnet(c(3, 5, 2), 1); X <- matrix(rnorm(12), 4); Y <- matrix(rnorm(8), 4); L <- function(w) sum((omniml:::.qnet_out(w, X) - Y)^2) / 2; H <- omniml:::.qnet_fwd(w, X); g <- unlist(omniml:::.qnet_grad(w, H, H[[3]] - Y)); u <- unlist(w); n <- sapply(seq_along(u), function(i) { a <- b <- u; a[i] <- a[i] + 1e-5; b[i] <- b[i] - 1e-5; (L(relist(a, w)) - L(relist(b, w))) / 2e-5 }); expect_equal(unname(g), n, tolerance = 1e-6)
  s <- cbind(0.1, 0.2, 0.05, -0.1); q <- rl_env("cartpole")$step(s, 2); expect_equal(q$S[1:2], c(0.104, 0.2 + 0.02 * 9.7097), tolerance = 1e-3); en <- rl_env("dosing"); k <- lqr(en$A, en$B, en$Q, en$R, en$gamma)$K; J <- function(k) mean(env_returns(en, function(s) -drop(s %*% t(k)), 4000, 0.95, 1)); expect_gt(J(k), J(k * 1.4)); expect_gt(J(k), J(k * 0.6))
  f <- dqn(rl_env("cartpole", 50), 16, 100, evaluate = 100, n_eval = 2, seed = 1); expect_true(all(predict(f, matrix(0, 3, 4)) %in% 1:2)); expect_equal(dim(predict(f, matrix(0, 3, 4), "value")), c(3L, 2L)); for (k in c("ppo", "a2c", "unclipped")) expect_equal(nrow(actor_critic(en, k, 8, 3, 4, 20, 2, 40, seed = 1)$history), 3)
})

test_that("imitation", {
  m <- grid_world(4, 4, slip = 0.2, gamma = 0.9); e <- policy_iteration(m); d <- rollout(m, e$policy, 500, seed = 1); b <- behavior_clone(d, 16, 4); expect_equal(policy_eval(m, b)$J, e$v[1], tolerance = 0.02); expect_equal(max.col(b)[unique(d$s)], e$policy[unique(d$s)]); g <- dagger(m, e$policy, 30, 5, seed = 1); expect_equal(tail(g$J, 1), e$v[1], tolerance = 0.03)
  s <- soft_policy(m); expect_equal(s$v[-16], log(rowSums(exp(s$q)))[-16], tolerance = 1e-7); F <- array(0, c(16, 4, 2)); F[, , 1] <- m$P[, , 16]; F[, , 2] <- 1 - F[, , 1]; o <- occupancy(m, s$policy, FALSE); f <- maxent_irl(m, o, F); expect_equal(f$policy, s$policy, tolerance = 1e-4); expect_equal(f$mu, f$mu_expert, tolerance = 1e-4)
  z <- gail(m, o, 150); expect_lt(tail(z$divergence, 1), 1e-3); expect_lt(tail(z$divergence, 1), z$divergence[1] / 10)
})
