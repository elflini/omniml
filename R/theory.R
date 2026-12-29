# ---- risk bounds ----------------------------------------------------------------------

.log_sum_exp <- function(a) { m <- max(a); m + log(sum(exp(a - m))) }
.check_delta <- function(delta) if (any(delta <= 0 | delta >= 1)) stop("'delta' must be between 0 and 1")

#' Kullback-Leibler divergence between Bernoulli distributions and its inverse
#'
#' `kl_bernoulli()` is `q log(q/p) + (1-q) log((1-q)/(1-p))`; `kl_upper()` is the largest `p` with `kl_bernoulli(q, p) <= bound`.
#'
#' @param q,p Probabilities.
#' @param bound Nonnegative values.
#' @return Numeric vector.
#' @examples
#' kl_upper(0.1, 0.02); kl_bernoulli(0.1, kl_upper(0.1, 0.02))
#' @export
kl_bernoulli <- function(q, p) {
  if (any(q < 0 | q > 1 | p < 0 | p > 1, na.rm = TRUE)) stop("'q' and 'p' must be probabilities")
  k <- if (length(q) && length(p)) max(length(q), length(p)) else 0; q <- rep_len(q, k); p <- rep_len(p, k)
  a <- ifelse(q == 0, 0, q * log(q / p))
  a + ifelse(q == 1, 0, (1 - q) * log((1 - q) / (1 - p)))
}

#' @rdname kl_bernoulli
#' @export
kl_upper <- function(q, bound) {
  z <- cbind(q, bound); lo <- z[, 1]; hi <- rep(1, nrow(z))
  for (i in 1:60) {
    m <- (lo + hi) / 2; ok <- kl_bernoulli(z[, 1], m) <= z[, 2]
    lo <- ifelse(ok, m, lo); hi <- ifelse(ok, hi, m)
  }
  unname(ifelse(z[, 1] >= 1, 1, lo))
}

#' Upper bounds for the risk of a fixed hypothesis or of all hypotheses of a finite class
#'
#' Every bound holds with probability `1 - delta` for independent losses between 0 and 1. With `log_size = log(M)` it holds simultaneously for `M`
#' hypotheses that were fixed before seeing the data (union bound); a hypothesis-specific code length `L log 2` gives the Occam bound.
#'
#' @param risk Empirical risk.
#' @param n Sample size.
#' @param delta Probability of failure.
#' @param method `"hoeffding"`; `"kl"` (Chernoff bound, inverted); `"exact"` (binomial distribution, only for the 0-1 loss) or `"bernstein"`
#'   (empirical Bernstein bound of Maurer and Pontil, needs `var`).
#' @param log_size Logarithm of the number of hypotheses, or a code length in nats.
#' @param var Sample variance of the loss.
#' @return Numeric vector of upper bounds, not larger than 1.
#' @examples
#' risk_bound(0.05, 200)
#' risk_bound(0.05, 200, method = "exact")
#' risk_bound(0.05, 200, log_size = log(1000))
#' @export
risk_bound <- function(risk, n, delta = 0.05, method = c("hoeffding", "kl", "exact", "bernstein"), log_size = 0, var = NULL) {
  method <- match.arg(method); .check_delta(delta)
  if (any(risk < 0 | risk > 1)) stop("'risk' must be between 0 and 1")
  cost <- log_size - log(delta)
  if (method == "bernstein" && is.null(var)) stop("'var' is needed for the empirical Bernstein bound")
  b <- switch(method,
    hoeffding = risk + sqrt(cost / (2 * n)),
    kl = kl_upper(risk, cost / n),
    exact = {
      k <- risk * n; if (any(abs(k - round(k)) > 1e-6)) stop("'risk * n' must be the number of errors")
      k <- round(k); ifelse(k == n, 1, stats::qbeta(-cost, k + 1, pmax(n - k, 1), lower.tail = FALSE, log.p = TRUE))
    },
    bernstein = risk + sqrt(2 * var * (cost + log(2)) / n) + 7 * (cost + log(2)) / (3 * (n - 1)))
  pmin(b, 1)
}

#' Generalization bounds from complexity and stability
#'
#' All bounds hold with probability `1 - delta` for losses between 0 and 1. `vc_bound()` holds for all classifiers of a class with VC dimension `d`:
#' `"rademacher"` uses `risk + sqrt(2 log(growth(n)) / n) + sqrt(log(1/delta) / (2n))`, `"vapnik"` uses
#' `risk + sqrt(8 log(4 growth(2n) / delta) / n)`, where the growth function is replaced by Sauer's bound. `rademacher_bound()` is
#' `risk + 2 rad + 3 sqrt(log(2/delta) / (2n))` for an empirical Rademacher complexity `rad` of the class of losses. `stability_bound()` is
#' `risk + beta + (2 n beta + M) sqrt(log(1/delta) / (2n))` for an algorithm with uniform (replace-one) stability `beta` and losses between 0 and `M`.
#' `pac_bayes_bound()` is for the average risk of a hypothesis drawn from a posterior distribution (`"kl"`: Maurer; `"mcallester"`: square root form derived from it by Pinsker's inequality).
#'
#' @inheritParams risk_bound
#' @param d VC dimension.
#' @param type Form of the bound.
#' @param rad Empirical Rademacher complexity.
#' @param beta Uniform stability.
#' @param M Upper limit of the loss.
#' @param kl Kullback-Leibler divergence of the posterior from the prior distribution.
#' @return Numeric vector. Only `stability_bound()` with `M > 1` can exceed 1.
#' @examples
#' vc_bound(0.05, n = c(100, 1000, 10000), d = 3)
#' rademacher_bound(0.05, 0.02, 1000)
#' stability_bound(0.05, beta = 1e-3, n = 1000)
#' pac_bayes_bound(0.05, kl = 5, n = 1000)
#' @export
vc_bound <- function(risk, n, d, delta = 0.05, type = c("rademacher", "vapnik")) {
  type <- match.arg(type); .check_delta(delta)
  b <- if (type == "rademacher") risk + sqrt(2 * growth_bound(n, d, log = TRUE) / n) + sqrt(-log(delta) / (2 * n)) else
    risk + sqrt(8 * (log(4 / delta) + growth_bound(2 * n, d, log = TRUE)) / n)
  pmin(b, 1)
}

#' @rdname vc_bound
#' @export
rademacher_bound <- function(risk, rad, n, delta = 0.05) {
  .check_delta(delta); pmin(risk + 2 * rad + 3 * sqrt(log(2 / delta) / (2 * n)), 1)
}

#' @rdname vc_bound
#' @export
stability_bound <- function(risk, beta, n, delta = 0.05, M = 1) {
  .check_delta(delta); pmin(risk + beta + (2 * n * beta + M) * sqrt(-log(delta) / (2 * n)), M)
}

#' @rdname vc_bound
#' @export
pac_bayes_bound <- function(risk, kl, n, delta = 0.05, type = c("kl", "mcallester")) {
  type <- match.arg(type); .check_delta(delta); cost <- (kl + log(2 * sqrt(n) / delta)) / n
  if (type == "kl") kl_upper(risk, cost) else pmin(risk + sqrt(cost / 2), 1)
}

#' Gibbs posterior distribution over a finite class
#'
#' Probabilities proportional to `prior * exp(-lambda * risk)`; the distribution minimises `mean risk + KL / lambda`.
#'
#' @param risk Empirical risks of the hypotheses.
#' @param lambda Inverse temperature, for example the sample size.
#' @param prior Prior probabilities (default: equal).
#' @return List with `prob`, the average empirical `risk` and the divergence `kl` from the prior.
#' @examples
#' g <- gibbs_posterior(c(0.1, 0.12, 0.4), lambda = 50); g
#' pac_bayes_bound(g$risk, g$kl, n = 100)
#' @export
gibbs_posterior <- function(risk, lambda, prior = rep(1 / length(risk), length(risk))) {
  if (length(prior) != length(risk) || any(prior < 0)) stop("invalid 'prior'")
  prior <- prior / sum(prior); a <- log(prior) - lambda * risk; p <- exp(a - .log_sum_exp(a)); i <- p > 0
  list(prob = p, risk = sum(p * risk), kl = sum(p[i] * log(p[i] / prior[i])))
}

#' Sample size for PAC learning
#'
#' Smallest sample size for which the bounds guarantee, with probability `1 - delta`, a risk of at most `eps` (realizable case, consistent hypothesis) or an excess risk of at most `eps`
#' (agnostic case, empirical risk minimisation). Finite classes: `log(M/delta) / eps` and `2 log(2M/delta) / eps^2`. Classes with VC dimension `d`: `2 growth(2n) 2^(-n eps / 2) <= delta`
#' (Blumer and others) and `sqrt(2 log(growth(n)) / n) + 2 sqrt(log(2/delta) / (2n)) <= eps`.
#'
#' @param eps Accuracy.
#' @param delta Probability of failure.
#' @param size Number of hypotheses.
#' @param d VC dimension (instead of `size`).
#' @param setting `"realizable"` or `"agnostic"`.
#' @return Integer-valued vector.
#' @examples
#' pac_size(0.1, 0.05, size = 1000)
#' pac_size(0.1, 0.05, size = 1000, setting = "agnostic")
#' pac_size(0.1, 0.05, d = 3)
#' @export
pac_size <- function(eps, delta, size = NULL, d = NULL, setting = c("realizable", "agnostic")) {
  setting <- match.arg(setting); .check_delta(delta); if (any(eps <= 0 | eps >= 1)) stop("'eps' must be between 0 and 1")
  if (is.null(size) == is.null(d)) stop("give either 'size' or 'd'")
  if (!is.null(size)) return(ceiling(if (setting == "realizable") log(size / delta) / eps else 2 * log(2 * size / delta) / eps^2))
  one <- function(eps, delta, d) {
    ok <- if (setting == "realizable") function(n) n * eps >= 8 && log(2) + growth_bound(2 * n, d, log = TRUE) - n * eps / 2 * log(2) <= log(delta) else
      function(n) sqrt(2 * growth_bound(n, d, log = TRUE) / n) + 2 * sqrt(log(2 / delta) / (2 * n)) <= eps
    hi <- max(2 * d, 2); while (!ok(hi)) hi <- 2 * hi; lo <- hi / 2
    while (hi - lo > 1) { m <- floor((lo + hi) / 2); if (ok(m)) hi <- m else lo <- m }; hi
  }
  mapply(one, eps, delta, d, USE.NAMES = FALSE)
}

#' Structural risk minimisation
#'
#' Adds a penalty to the training risk of the best hypothesis of each class. The failure probability is divided among the classes, by default in proportion to `1 / m^2`, so that the bounds hold simultaneously.
#'
#' @inheritParams risk_bound
#' @param risk Training risk for each class.
#' @param log_size Logarithms of the numbers of hypotheses.
#' @param d VC dimensions (instead of `log_size`).
#' @param weights Positive weights with a sum of at most 1.
#' @return Data frame with `class`, `risk`, `penalty`, `bound` and `selected`.
#' @examples
#' srm(c(0.3, 0.12, 0.1, 0.1), n = 500, d = 2:5)
#' @export
srm <- function(risk, n, log_size = NULL, d = NULL, delta = 0.05, weights = 6 / (pi * seq_along(risk))^2) {
  if (is.null(log_size) == is.null(d)) stop("give either 'log_size' or 'd'")
  if (any(weights <= 0) || sum(weights) > 1 + 1e-12) stop("'weights' must be positive with a sum of at most 1")
  pen <- if (is.null(d)) sqrt((log_size - log(delta * weights)) / (2 * n)) else
    sqrt(2 * growth_bound(n, d, log = TRUE) / n) + sqrt(-log(delta * weights) / (2 * n))
  b <- risk + pen; data.frame(class = seq_along(risk), risk = risk, penalty = pen, bound = b, selected = seq_along(b) == which.min(b))
}

# ---- VC dimension ---------------------------------------------------------------------

#' Growth function
#'
#' `growth_bound()` is Sauer's bound `choose(m, 0) + ... + choose(m, d)`; `linear_dichotomies()` is Cover's number of labellings of `m` points in
#' general position by linear classifiers.
#'
#' @param m Number of points.
#' @param d VC dimension.
#' @param log Return the natural logarithm?
#' @param p Number of variables.
#' @param intercept Is there an intercept?
#' @return Numeric vector.
#' @examples
#' growth_bound(1:6, 3); linear_dichotomies(1:6, 2)
#' @export
growth_bound <- function(m, d, log = FALSE) {
  v <- mapply(function(m, d) if (d >= m) m * base::log(2) else .log_sum_exp(lchoose(m, 0:d)), m, d, USE.NAMES = FALSE)
  if (log) v else round(exp(v), 6)
}

#' @rdname growth_bound
#' @export
linear_dichotomies <- function(m, p, intercept = TRUE) vapply(m, function(m) 2 * sum(choose(m - 1, 0:(p + intercept - 1))), 0)

.runs_of_one <- function(x, y) {              # number of runs of label 1 along x; Inf if equal points have different labels
  if (any(tapply(y, x, function(v) any(v != v[1])))) return(Inf)
  sum(rle(y[order(x)])$values == 1)
}

#' Can a class of classifiers realise given labels?
#'
#' `realizable()` checks one labelling, `dichotomies()` lists all labellings of the points that the class can produce and `shatters()` tests whether these are
#' all `2^m`. `vc_search()` looks for shattered sets among random points; the largest size found is a lower bound for the VC dimension.
#'
#' @param x Matrix or data frame of points in rows (a vector for one variable).
#' @param y Labels 0 and 1.
#' @param class `"threshold"` (1 for `x >= t`), `"stump"` (thresholds in both directions for any variable), `"interval"`, `"intervals"` (union of `k` intervals),
#'   `"rectangle"` (axis-parallel), `"linear"`, `"linear0"` (without intercept), or a function `(x, y)` that returns `TRUE` if the labels can be realised.
#' @param k Number of intervals.
#' @param p Number of variables.
#' @param m_max Largest number of points.
#' @param tries Number of random sets for each size.
#' @param seed Random seed.
#' @return `realizable()` and `shatters()`: logical value. `dichotomies()`: matrix with one labelling per row. `vc_search()`: data frame with the size `m`,
#'   the largest number of labellings found, `2^m` and `shattered`.
#' @details Linear classifiers are checked exactly for strict separation (no point on the boundary): the labels can be realised if and only if the origin is not in the convex hull of the signed points (nonnegative least squares).
#'   The labellings are built point by point, so that the cost depends on their number and not on `2^m`.
#' @examples
#' X <- cbind(c(0, 1, 0, 1), c(0, 0, 1, 1))
#' realizable(X, c(1, 0, 0, 1), "linear")
#' nrow(dichotomies(X, "linear"))
#' vc_search("interval", m_max = 4, seed = 1)
#' @export
realizable <- function(x, y, class = c("linear", "linear0", "threshold", "stump", "interval", "intervals", "rectangle"), k = 1) {
  x <- as.matrix(x); if (length(y) != nrow(x)) stop("'x' and 'y' have different sizes")
  if (is.function(class)) return(isTRUE(as.logical(class(x, y))))
  class <- match.arg(class); y <- .y01(y)
  if (class %in% c("threshold", "interval", "intervals") && ncol(x) != 1) stop("this class has one variable")
  a <- x[y == 1, , drop = FALSE]; b <- x[y == 0, , drop = FALSE]; one <- !nrow(a) || !nrow(b)
  if (class == "linear0" || !one) return(switch(class,
    threshold = min(a) > max(b),
    stump = any(vapply(seq_len(ncol(x)), function(j) min(a[, j]) > max(b[, j]) || max(a[, j]) < min(b[, j]), NA)),
    interval = .runs_of_one(x[, 1], y) <= 1, intervals = .runs_of_one(x[, 1], y) <= k,
    rectangle = !any(colSums(t(b) < apply(a, 2, min) | t(b) > apply(a, 2, max)) == 0),
    linear = .separable(cbind(1, x), y), linear0 = .separable(x, y)))
  TRUE
}

.separable <- function(Z, y) {
  s <- sqrt(rowSums(Z^2)); if (any(s == 0 & y == 0)) return(FALSE); Z <- Z[s > 0, , drop = FALSE] / s[s > 0]; y <- y[s > 0]
  if (!length(y)) return(TRUE); Z <- Z * (2 * y - 1); a <- .nnls(rbind(t(Z), 1), c(numeric(ncol(Z)), 1))$x
  w <- drop(crossprod(Z, a)); sum(w^2) > 1e-16 && all(Z %*% w > 0)
}

#' @rdname realizable
#' @export
dichotomies <- function(x, class = "linear", k = 1) {
  x <- as.matrix(x); L <- matrix(0L, 1, 0)
  for (i in seq_len(nrow(x))) {
    G <- rbind(cbind(L, 0L), cbind(L, 1L)); xi <- x[seq_len(i), , drop = FALSE]
    L <- G[apply(G, 1, function(y) realizable(xi, y, class, k)), , drop = FALSE]
    if (!nrow(L)) break
  }
  L
}

#' @rdname realizable
#' @export
shatters <- function(x, class = "linear", k = 1) { x <- as.matrix(x); nrow(dichotomies(x, class, k)) == 2^nrow(x) }

#' @rdname realizable
#' @export
vc_search <- function(class = "linear", p = 1, m_max = p + 3, tries = 20, k = 1, seed = NULL) .with_seed(seed, {
  r <- vapply(seq_len(m_max), function(m) {
    b <- 0; for (t in seq_len(tries)) { b <- max(b, nrow(dichotomies(matrix(stats::rnorm(m * p), m), class, k))); if (b == 2^m) break }; b }, 0)
  data.frame(m = seq_len(m_max), labellings = r, all = 2^seq_len(m_max), shattered = r == 2^seq_len(m_max))
})

# ---- Rademacher complexity ------------------------------------------------------------

#' Empirical Rademacher complexity
#'
#' Monte Carlo estimate of `E sup_f mean(sigma_i f(x_i))` for random signs `sigma`.
#'
#' @param x Matrix of points in rows (or vector). For `class = "finite"` the matrix of function values, one column per function; for `"kernel"` the kernel matrix.
#' @param class `"l2"` and `"l1"`: linear functions without intercept whose coefficients have a norm of at most `B`; `"kernel"`: functions in the kernel space with norm at most `B`;
#'   `"finite"`; `"threshold"`, `"interval"` and `"stump"`: indicator functions of one variable (values 0 and 1); or a function that returns the supremum for a vector of signs.
#' @param B Bound of the norm.
#' @param reps Number of random sign vectors.
#' @param seed Random seed.
#' @return Object of class `omniml_rademacher`: list with the `estimate`, its Monte Carlo standard error `se`, the theoretical upper `bound` (`NA` for a user-defined class) and the values `sup`.
#' @examples
#' X <- matrix(rnorm(200), 50)
#' rademacher(X, "l2", B = 2, seed = 1)
#' rademacher(X[, 1], "interval", seed = 1)
#' @export
rademacher <- function(x, class = c("l2", "l1", "kernel", "finite", "threshold", "interval", "stump"), B = 1, reps = 1000, seed = NULL) {
  X <- as.matrix(x); n <- nrow(X); f <- is.function(class); if (!f) class <- match.arg(class)
  if (!f && class %in% c("threshold", "interval", "stump")) {
    if (ncol(X) != 1) stop("this class has one variable")
    if (anyDuplicated(X)) stop("the points must be different"); o <- order(X[, 1])
  }
  sup <- if (f) class else switch(class,
    l2 = function(s) B * sqrt(sum(crossprod(X, s)^2)) / n, l1 = function(s) B * max(abs(crossprod(X, s))) / n,
    kernel = function(s) B * sqrt(max(sum(s * (X %*% s)), 0)) / n, finite = function(s) max(crossprod(X, s)) / n,
    threshold = function(s) max(cumsum(rev(s[o])), 0) / n, stump = function(s) { c <- cumsum(s[o]); max(c, c[n] - c, 0, c[n]) / n },
    interval = function(s) { c <- cumsum(s[o]); max(c - cummin(c(0, c))[seq_len(n)], 0) / n })
  v <- .with_seed(seed, vapply(seq_len(reps), function(i) { s <- sample(c(-1, 1), n, TRUE); sup(s) }, 0))
  massart <- function(N) sqrt(2 * log(N) / n)
  bound <- if (f) NA_real_ else switch(class, l2 = B * sqrt(sum(X^2)) / n, l1 = B * sqrt(max(colSums(X^2))) * sqrt(2 * log(2 * ncol(X))) / n, kernel = B * sqrt(sum(diag(X))) / n,
    finite = sqrt(max(colSums(X^2))) * sqrt(2 * log(ncol(X))) / n, threshold = massart(n + 1), stump = massart(2 * n), interval = massart(1 + n * (n + 1) / 2))
  structure(list(estimate = mean(v), se = stats::sd(v) / sqrt(reps), bound = bound, sup = v, n = n), class = "omniml_rademacher")
}

#' @export
print.omniml_rademacher <- function(x, digits = 4, ...) {
  cat("Empirical Rademacher complexity (n = ", x$n, "): ", signif(x$estimate, digits), " (Monte Carlo SE ", signif(x$se, 2), ")",
    if (!is.na(x$bound)) paste0(", bound ", signif(x$bound, digits)), "\n", sep = ""); invisible(x)
}

#' Can a learner fit random labels?
#'
#' Replaces the binary outcome by fair coin flips and records the training accuracy. `2 * accuracy - 1` is the correlation with the random signs that the learner attains, a lower
#' bound for the Rademacher complexity of its class of classifiers with values -1 and 1.
#'
#' @inheritParams cv_evaluate
#' @param reps Number of random label vectors.
#' @param seed Random seed.
#' @return Vector with the mean training `accuracy`, `correlation` and its Monte Carlo standard error `se`.
#' @examples
#' d <- sim_moons(100, seed = 1)
#' noise_fit(learner_logistic(), y ~ ., d, reps = 10, seed = 1)
#' noise_fit(learner_tree(), y ~ ., d, reps = 10, seed = 1)
#' @export
noise_fit <- function(learner, formula, data, reps = 50, seed = NULL) {
  y <- .outcome(formula, data); if (length(unique(y)) != 2) stop("the outcome must be binary"); v <- if (is.factor(y)) factor(levels(droplevels(y))) else sort(unique(y))
  if (!is.name(formula[[2]])) stop("the outcome must be a variable of 'data'"); nm <- as.character(formula[[2]]); n <- nrow(data)
  a <- .with_seed(seed, vapply(seq_len(reps), function(r) {
    s <- sample(1:2, n, TRUE); if (length(unique(s)) == 1) return(1)
    data[[nm]] <- v[s]; p <- predict(ml_fit(learner, formula, data), data); p <- if (is.numeric(p)) p >= 0.5 else as.character(p) == as.character(v[2]); mean(p == (s == 2)) }, 0))
  c(accuracy = mean(a), correlation = 2 * mean(a) - 1, se = 2 * stats::sd(a) / sqrt(reps))
}

# ---- stability ------------------------------------------------------------------------

#' Stability of a learner
#'
#' Refits the learner after removing single observations, or after replacing them by observations from `pool`, and records how much the loss changes.
#'
#' @inheritParams cv_evaluate
#' @param newdata Evaluation points.
#' @param loss Metric with a loss per observation (see [metric_names()]) or a function `(y, p)` that returns one loss per observation.
#' @param index Observations to be changed (default: all).
#' @param pool Data frame with replacements; row `i` replaces observation `index[i]`. By default the observations are removed.
#' @param clip Upper limit of the loss.
#' @return Object of class `omniml_sensitivity` with `uniform` (largest change over observations and evaluation points; for these data only, not a uniform bound), `hypothesis` (mean change), `pointwise`
#'   (mean change at the observation itself), `error` (mean change of the average loss) and the matrix `change` (changed observations in rows, evaluation points in columns).
#' @examples
#' d <- sim_moons(80, seed = 1); e <- sim_moons(200, seed = 2)
#' stability(learner_logistic(), y ~ ., d, e, loss = "error")
#' stability(learner_tree(), y ~ ., d, e, loss = "error")
#' @export
stability <- function(learner, formula, data, newdata, loss = "mse", index = seq_len(nrow(data)), pool = NULL, clip = Inf) {
  f <- if (is.function(loss)) loss else .metric(loss)$loss; if (is.null(f)) stop("this metric has no loss per observation")
  if (!is.null(pool) && nrow(pool) < length(index)) stop("'pool' needs one row for each changed observation")
  yn <- .outcome(formula, newdata); y <- .outcome(formula, data)
  if (!is.numeric(y) && is.character(loss) && loss %in% c("brier", "logloss", "error")) { v <- levels(droplevels(factor(y))); if (length(v) != 2) stop("the outcome must be binary"); y <- match(y, v) - 1L; yn <- match(yn, v) - 1L }
  L <- function(m, d, y) pmin(as.numeric(f(y, predict(m, d))), clip)
  m0 <- ml_fit(learner, formula, data); l0 <- L(m0, newdata, yn); s0 <- L(m0, data, y); ch <- matrix(0, length(index), nrow(newdata)); own <- er <- numeric(length(index))
  for (k in seq_along(index)) {
    i <- index[k]; d <- if (is.null(pool)) data[-i, , drop = FALSE] else { d <- data; d[i, ] <- pool[k, names(data), drop = FALSE]; d }
    m <- ml_fit(learner, formula, d); l <- L(m, newdata, yn); ch[k, ] <- abs(l - l0); er[k] <- abs(mean(l) - mean(l0)); own[k] <- abs(L(m, data[i, , drop = FALSE], y[i]) - s0[i])
  }
  structure(list(uniform = max(ch), hypothesis = mean(ch), pointwise = mean(own), error = mean(er), change = ch, n = nrow(data), type = if (is.null(pool)) "delete" else "replace"), class = "omniml_sensitivity")
}

#' @export
print.omniml_sensitivity <- function(x, digits = 3, ...) {
  cat("Change of the loss when one observation is ", if (x$type == "delete") "removed" else "replaced", " (n = ", x$n, ")\n", sep = "")
  print(signif(c(uniform = x$uniform, hypothesis = x$hypothesis, pointwise = x$pointwise, error = x$error), digits)); invisible(x)
}

#' Expected generalization gap by simulation
#'
#' @inheritParams cv_evaluate
#' @param learner A learner or a named list of learners.
#' @param sampler Function `(n)` that returns a data frame with `n` independent observations.
#' @param n Training set sizes.
#' @param metric Metric name or function `(y, p)`.
#' @param R Number of training sets.
#' @param n_test Number of observations for the evaluation of the risk.
#' @param seed Random seed.
#' @return Data frame with the mean training risk, risk and their difference `gap`, and the Monte Carlo standard error `se` of the gap.
#' @examples
#' gen_gap(learner_lm(), y ~ ., function(n) data.frame(x = u <- rnorm(n), y = u + rnorm(n)),
#'         n = c(20, 80), R = 20, seed = 1)
#' @export
gen_gap <- function(learner, formula, sampler, n, metric = "mse", R = 100, n_test = 2000, seed = NULL) {
  if (inherits(learner, "omniml_learner")) learner <- list(learner); m <- .metric(metric)
  nm <- names(learner); if (is.null(nm)) nm <- vapply(learner, .learner_label, "")
  .with_seed(seed, { te <- sampler(n_test); yt <- .outcome(formula, te)
    do.call(rbind, lapply(n, function(k) {
      a <- array(0, c(R, length(learner), 2))
      for (r in seq_len(R)) { d <- sampler(k); y <- .outcome(formula, d); for (j in seq_along(learner)) { f <- ml_fit(learner[[j]], formula, d); a[r, j, ] <- c(m$f(y, predict(f, d)), m$f(yt, predict(f, te))) } }
      g <- matrix(a[, , 2] - a[, , 1], R); data.frame(learner = nm, n = k, train = colMeans(matrix(a[, , 1], R)), risk = colMeans(matrix(a[, , 2], R)), gap = colMeans(g), se = apply(g, 2, stats::sd) / sqrt(R))
    })) })
}

# ---- surrogate losses, overparameterized regression, distribution shift ---------------

#' Surrogate losses for classification
#'
#' `surrogate_loss()` evaluates a loss at the margin `y f(x)`. `psi_transform()` is the function of Bartlett, Jordan and McAuliffe with
#' `psi(excess 0-1 risk) <= excess surrogate risk`.
#'
#' @param margin Values of `y f(x)` with `y` equal to -1 or 1.
#' @param loss `"zero_one"`, `"hinge"`, `"logistic"`, `"exponential"` or `"squared"`.
#' @param theta Values between 0 and 1.
#' @return Numeric vector.
#' @examples
#' surrogate_loss(c(-1, 0, 2), "hinge")
#' psi_transform(0.2, "exponential")
#' @export
surrogate_loss <- function(margin, loss = c("zero_one", "hinge", "logistic", "exponential", "squared")) switch(match.arg(loss),
  zero_one = as.numeric(margin <= 0), hinge = pmax(1 - margin, 0), logistic = ifelse(margin > 0, log1p(exp(-margin)), -margin + log1p(exp(margin))), exponential = exp(-margin), squared = (1 - margin)^2)

#' @rdname surrogate_loss
#' @export
psi_transform <- function(theta, loss = c("hinge", "logistic", "exponential", "squared")) {
  t <- abs(theta); if (any(t > 1)) stop("'theta' must be between -1 and 1"); h <- function(u) ifelse(u <= 0, 0, u * log(u))
  switch(match.arg(loss), hinge = t, logistic = (h(1 + t) + h(1 - t)) / 2, exponential = 1 - sqrt(1 - t^2), squared = t^2)
}

#' Least squares with minimum norm
#'
#' @param x Numeric matrix.
#' @param y Outcome.
#' @return Coefficients: the ordinary least squares solution, or the interpolating solution with the smallest Euclidean norm if there are more variables than observations.
#' @examples
#' X <- matrix(rnorm(50), 5); b <- min_norm_ls(X, 1:5); range(X %*% b - 1:5)
#' @export
min_norm_ls <- function(x, y) { X <- as.matrix(x); s <- svd(X); k <- s$d > max(dim(X)) * .Machine$double.eps * s$d[1]; drop(s$v[, k, drop = FALSE] %*% (crossprod(s$u[, k, drop = FALSE], y) / s$d[k])) }

#' Double descent of least squares
#'
#' The outcome is `x' beta + error` with independent standard normal variables. The first `p` variables are used for (minimum norm) least squares. The mean squared prediction error of a new observation is simulated and compared
#' with the exact expectation (Belkin, Hsu and Xu), which is infinite for `p` between `n - 1` and `n + 1`.
#'
#' @param n Sample size.
#' @param p Numbers of variables used.
#' @param beta Coefficients of all variables.
#' @param sigma Standard deviation of the error.
#' @param reps Number of training sets.
#' @param seed Random seed.
#' @return Data frame with `p`, the mean training error, the median and mean prediction error, and the expectation `theory`.
#' @examples
#' double_descent(20, c(5, 15, 40), rep(0.2, 60), 0.5, reps = 50, seed = 1)
#' @export
double_descent <- function(n, p, beta, sigma = 1, reps = 100, seed = NULL) {
  D <- length(beta); if (any(p < 1 | p > D)) stop("'p' must be between 1 and the number of coefficients"); s2 <- sum(beta^2) + sigma^2
  a <- .with_seed(seed, vapply(seq_len(reps), function(r) { X <- matrix(stats::rnorm(n * D), n); y <- drop(X %*% beta) + stats::rnorm(n, sd = sigma)
    vapply(p, function(k) { Z <- X[, seq_len(k), drop = FALSE]; b <- min_norm_ls(Z, y); c(mean((y - Z %*% b)^2), sum((b - beta[seq_len(k)])^2) + s2 - sum(beta[seq_len(k)]^2)) }, c(0, 0)) }, matrix(0, 2, length(p))))
  a <- array(a, c(2, length(p), reps)); inn <- vapply(p, function(k) sum(beta[seq_len(k)]^2), 0); out <- s2 - inn
  th <- ifelse(p <= n - 2, out * (1 + p / (n - p - 1)), ifelse(p >= n + 2, inn * (1 - n / p) + out * (1 + n / (p - n - 1)), Inf))
  data.frame(p = p, train = rowMeans(a[1, , , drop = FALSE], dims = 2)[1, ], median = apply(a[2, , , drop = FALSE], 2, stats::median), mean = rowMeans(a[2, , , drop = FALSE], dims = 2)[1, ], theory = th)
}

#' Importance weighting for covariate shift
#'
#' `density_ratio()` estimates the ratio of the target density to the training density from a logistic regression that separates the two samples. `weighted_risk()` estimates the risk in the target population.
#'
#' @param train,target Data frames or matrices with the predictors.
#' @param degree Degree of the polynomial terms (without interactions).
#' @param clip Upper limit of the ratio.
#' @param loss Losses of the training observations.
#' @param w Weights.
#' @return `density_ratio()`: one ratio per training observation. `weighted_risk()`: vector with the self-normalised `estimate`, its standard error `se` and the effective sample size `ess`.
#' @examples
#' set.seed(1); x <- rnorm(500); z <- rnorm(500, 1); l <- (x - 1)^2
#' w <- density_ratio(x, z); weighted_risk(l, w)
#' @export
density_ratio <- function(train, target, degree = 1, clip = Inf) {
  a <- as.matrix(train); b <- as.matrix(target); Z <- rbind(a, b); m <- colMeans(Z); s <- apply(Z, 2, stats::sd); Z <- sweep(sweep(Z, 2, m), 2, s, "/")
  P <- do.call(cbind, lapply(seq_len(degree), function(k) Z^k)); y <- rep(0:1, c(nrow(a), nrow(b)))
  f <- suppressWarnings(stats::glm.fit(cbind(1, P), y, family = stats::binomial())); if (max(abs(f$linear.predictors)) > 25) warning("the samples are nearly separated; the ratios are unreliable")
  pmin(exp(f$linear.predictors[seq_len(nrow(a))]) * nrow(a) / nrow(b), clip)
}

#' @rdname density_ratio
#' @export
weighted_risk <- function(loss, w) {
  if (length(w) != length(loss) || any(w < 0) || sum(w) == 0) stop("invalid weights"); w <- w / sum(w); r <- sum(w * loss)
  c(estimate = r, se = sqrt(sum(w^2 * (loss - r)^2)), ess = 1 / sum(w^2))
}
