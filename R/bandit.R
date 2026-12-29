# Bandit problems

#' Simulation of bandit algorithms
#'
#' `bandit_sim()` runs an algorithm for the k-armed bandit in `reps` independent replications and records the regret. `bandit_bound()` returns the asymptotic lower bound of Lai and Robbins and the upper bound of the regret of UCB1. `contextual_sim()` does the same for bandits with linear rewards that depend on a context.
#'
#' Methods of `bandit_sim()`: `"greedy"`, `"egreedy"`, `"ucb"` (estimate plus `c * sqrt(log(t) / n)`), `"kl_ucb"` (Bernoulli rewards), `"thompson"` (Beta prior for Bernoulli rewards, normal prior with standard deviation 10 for normal rewards), `"gradient"` (softmax of preferences with the average reward as baseline) and `"random"`.
#'
#' @param means Vector of the expected rewards, or a matrix `[time, arm]` for rewards that change.
#' @param method Algorithm.
#' @param steps Number of time points.
#' @param reps Number of replications.
#' @param rewards `"bernoulli"` or `"gaussian"`.
#' @param sd Standard deviation of normal rewards.
#' @param epsilon Probability of a random arm.
#' @param decay If positive, epsilon at time t is `min(1, decay / t)`.
#' @param c Width of the confidence bonus.
#' @param alpha Step size: `NULL` for the sample mean, a constant for exponential forgetting. `"gradient"`: step size of the preferences (default 0.1).
#' @param init Initial value of the estimates; with `alpha = NULL` it is replaced by the first reward.
#' @param seed Random seed.
#' @return `bandit_sim()`, `contextual_sim()`: list with the average cumulative `regret` and its standard error `se` for every time point, the share of the best arm `optimal`, the regret of every replication at the end (`final`) and the average numbers of `pulls`.
#' @examples
#' p <- c(0.3, 0.5, 0.6)
#' sapply(c("egreedy", "ucb", "thompson"), function(m) mean(bandit_sim(p, m, 500, 50, seed = 1)$final))
#' bandit_bound(p, 500)
#' @export
bandit_sim <- function(means, method = c("egreedy", "greedy", "ucb", "kl_ucb", "thompson", "gradient", "random"), steps = 1000, reps = 100, rewards = c("bernoulli", "gaussian"), sd = 1, epsilon = 0.1, decay = 0, c = sqrt(2), alpha = NULL, init = 0, seed = NULL) .with_seed(seed, {
  method <- match.arg(method); rewards <- match.arg(rewards); M <- if (is.matrix(means)) means else matrix(means, steps, length(means), byrow = TRUE); if (nrow(M) < steps) stop("'means' needs one row for every time point"); K <- ncol(M)
  if (rewards == "bernoulli" && any(M < 0 | M > 1)) stop("Bernoulli rewards need means between 0 and 1"); if (method == "kl_ucb" && rewards != "bernoulli") stop("'kl_ucb' is defined for Bernoulli rewards")
  Q <- matrix(init, reps, K); N <- W <- matrix(0, reps, K); H <- matrix(0, reps, K); base <- numeric(reps); cum <- numeric(reps); reg <- se <- opt <- numeric(steps); i <- seq_len(reps); g <- if (is.null(alpha)) 0.1 else alpha
  pick <- function(X) max.col(X, "random")
  for (t in seq_len(steps)) {
    a <- switch(method, random = sample.int(K, reps, TRUE), greedy = pick(Q), thompson = pick(if (rewards == "bernoulli") matrix(stats::rbeta(reps * K, 1 + W, 1 + N - W), reps) else { v <- 1 / (N / sd^2 + 0.01); matrix(stats::rnorm(reps * K, v * W / sd^2, sqrt(v)), reps) }),
      egreedy = { e <- if (decay > 0) min(1, decay / t) else epsilon; b <- pick(Q); r <- stats::runif(reps) < e; b[r] <- sample.int(K, sum(r), TRUE); b },
      ucb = pick(ifelse(N == 0, Inf, Q + c * sqrt(log(t) / pmax(N, 1)))), kl_ucb = pick(matrix(ifelse(N == 0, Inf, .kl_up(Q, log(max(t, 2)) / pmax(N, 1))), reps)),
      gradient = { P <- .softmax(H); .draw_rows(.cum_rows(P), i) })
    k <- cbind(i, a); mu <- M[t, a]; r <- if (rewards == "bernoulli") as.numeric(stats::runif(reps) < mu) else mu + stats::rnorm(reps, 0, sd); N[k] <- N[k] + 1; W[k] <- W[k] + r; Q[k] <- Q[k] + (r - Q[k]) * (if (is.null(alpha) || method == "gradient") 1 / N[k] else alpha)
    if (method == "gradient") { base <- base + (r - base) / t; D <- -P; D[k] <- D[k] + 1; H <- H + g * (r - base) * D }
    b <- max(M[t, ]); cum <- cum + b - mu; reg[t] <- mean(cum); se[t] <- stats::sd(cum) / sqrt(reps); opt[t] <- mean(mu >= b - 1e-12)
  }
  list(regret = reg, se = se, optimal = opt, final = cum, pulls = colMeans(N))
})
.kl_bern <- function(p, q) { a <- ifelse(p > 0, p * log(p / q), 0); b <- ifelse(p < 1, (1 - p) * log((1 - p) / (1 - q)), 0); a + b }
.kl_up <- function(p, d) { lo <- p; hi <- p; hi[] <- 1; for (j in 1:30) { m <- (lo + hi) / 2; u <- .kl_bern(p, m) > d; hi[u] <- m[u]; lo[!u] <- m[!u] }; lo }

#' @rdname bandit_sim
#' @export
bandit_bound <- function(means, steps) { b <- max(means); d <- b - means; k <- d > 0; c(lower = sum(d[k] / .kl_bern(means[k], b)) * log(steps), ucb1 = 8 * sum(1 / d[k]) * log(steps) + (1 + pi^2 / 3) * sum(d)) }

#' @rdname bandit_sim
#' @param theta Matrix of coefficients `[covariate, arm]`; the first covariate is the constant 1, the others are standard normal.
#' @param ridge Penalty of the ridge regression in every arm.
#' @export
contextual_sim <- function(theta, method = c("linucb", "thompson", "egreedy", "greedy", "no_context", "random"), steps = 1000, reps = 20, sd = 1, epsilon = 0.1, c = 1, ridge = 1, seed = NULL) .with_seed(seed, {
  method <- match.arg(method); p <- nrow(theta); K <- ncol(theta); R <- matrix(0, steps, reps); O <- numeric(steps); pulls <- numeric(K)
  for (j in seq_len(reps)) {
    V <- rep(list(diag(p) / ridge), K); b <- matrix(0, p, K); th <- matrix(0, p, K); n <- w <- numeric(K); X <- cbind(1, matrix(stats::rnorm(steps * (p - 1)), steps)); U <- stats::runif(steps); E <- stats::rnorm(steps, 0, sd)
    for (t in seq_len(steps)) {
      x <- X[t, ]; mu <- drop(x %*% theta); sc <- switch(method, no_context = ifelse(n == 0, Inf, w / pmax(n, 1) + c * sd * sqrt(2 * log(t) / pmax(n, 1))), random = stats::runif(K), {
        m <- drop(x %*% th); if (method %in% c("linucb", "thompson")) { v <- vapply(V, function(B) sqrt(sum(x * (B %*% x))), 0); m <- if (method == "linucb") m + c * sd * v else m + c * sd * v * stats::rnorm(K) }; m })
      a <- if (method == "egreedy" && U[t] < epsilon) sample.int(K, 1) else { z <- which(sc == max(sc)); if (length(z) > 1) z[sample.int(length(z), 1)] else z }
      r <- mu[a] + E[t]; n[a] <- n[a] + 1; w[a] <- w[a] + r; if (!method %in% c("no_context", "random")) { Bx <- V[[a]] %*% x; V[[a]] <- V[[a]] - tcrossprod(Bx) / (1 + sum(x * Bx)); b[, a] <- b[, a] + r * x; th[, a] <- V[[a]] %*% b[, a] }
      d <- max(mu) - mu[a]; R[t, j] <- d; O[t] <- O[t] + (d < 1e-12)
    }
    pulls <- pulls + n
  }
  G <- apply(R, 2, cumsum); list(regret = rowMeans(G), se = apply(G, 1, stats::sd) / sqrt(reps), optimal = O / reps, final = G[steps, ], pulls = pulls / reps)
})
