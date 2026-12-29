# Uncertainty, fairness, monitoring and privacy

.ceil_q <- function(s, alpha, w = NULL) { # conformal quantile, optionally weighted (weights of the scores and of the new point)
  if (is.null(w)) { k <- ceiling((length(s) + 1) * (1 - alpha)); return(if (k > length(s)) Inf else sort(s)[k]) }
  o <- order(s); W <- cumsum(w$cal[o]); T <- W[length(W)]; vapply(w$new, function(a) { i <- which(W >= (1 - alpha) * (T + a) - 1e-12)[1]; if (is.na(i)) Inf else s[o][i] }, 0)
}

#' Conformal prediction
#'
#' `conformal()` calculates prediction intervals with guaranteed marginal coverage from the residuals of data that were not used for fitting. `conformal_sets()` calculates sets of classes from predicted probabilities.
#'
#' Methods of `conformal()`: `"split"`: absolute residuals, constant width; `"normalized"`: residuals divided by a second model for the absolute residual; `"cqr"`: conformalized quantile regression with a quantile forest; `"cv+"`: cross-validation instead of a split (guarantee `1 - 2 alpha`). With `group` the calibration is done within every group. With `ratio` the calibration residuals are weighted by the density ratio between the new population and the calibration data.
#'
#' @param learner Learner for the mean, see [ml_learner()].
#' @param formula,data Model formula and data.
#' @param alpha One minus the coverage.
#' @param method See details.
#' @param calib Share of the data for the calibration.
#' @param scale_learner Learner for the absolute residuals.
#' @param group Name of a variable that defines the groups.
#' @param ratio Function of a data frame that returns the density ratio.
#' @param folds Number of folds for `"cv+"`.
#' @param trees Number of trees of the quantile forest.
#' @param seed Random seed.
#' @return `conformal()`: object of class `omniml_conformal`; `predict()` returns a data frame with `fit`, `lower` and `upper`. `conformal_sets()`: logical matrix `[observation, class]`, the thresholds as attribute.
#' @examples
#' d <- sim_friedman(400, 5, seed = 1); f <- conformal(learner_lm(), y ~ ., d[1:300, ], seed = 1)
#' p <- predict(f, d[301:400, ]); mean(d$y[301:400] >= p$lower & d$y[301:400] <= p$upper)
#' @export
conformal <- function(learner, formula, data, alpha = 0.1, method = c("split", "normalized", "cqr", "cv+"), calib = 0.5, scale_learner = learner, group = NULL, ratio = NULL, folds = 10, trees = 300, seed = NULL) .with_seed(seed, {
  method <- match.arg(method); if (alpha <= 0 || alpha >= 1) stop("'alpha' must lie in (0, 1)"); n <- nrow(data); y <- .outcome(formula, data); if (method == "cv+") { if (!is.null(group) || !is.null(ratio)) stop("not available for \"cv+\""); k <- sample(rep_len(seq_len(folds), n)); fits <- lapply(seq_len(folds), function(j) ml_fit(learner, formula, data[k != j, ])); r <- numeric(n); for (j in seq_len(folds)) r[k == j] <- abs(y[k == j] - predict(fits[[j]], data[k == j, ])); return(structure(list(method = method, alpha = alpha, fits = fits, fold = k, score = r), class = "omniml_conformal")) }
  i <- sample.int(n, round(n * (1 - calib))); a <- data[i, ]; b <- data[-i, ]; yb <- y[-i]; sfit <- NULL
  if (method == "cqr") { f <- random_forest(formula, a, trees = trees, min_leaf = 5); q <- predict(f, b, "quantile", probs = c(alpha / 2, 1 - alpha / 2)); s <- pmax(q[, 1] - yb, yb - q[, 2]) } else {
    f <- ml_fit(learner, formula, a); s <- abs(yb - predict(f, b)); if (method == "normalized") { a$.r <- abs(y[i] - .oof_cv(learner, formula, a)); sfit <- ml_fit(scale_learner, stats::reformulate(.pred_vars(f, a), ".r"), a[setdiff(names(a), all.vars(formula)[1])]); s <- s / .pos_scale(predict(sfit, b), mean(a$.r)) ; sfit$m <- mean(a$.r) } }
  structure(list(method = method, alpha = alpha, fit = f, scale = sfit, score = s, group = group, cal_group = if (!is.null(group)) as.character(b[[group]]), ratio = ratio, cal_w = if (!is.null(ratio)) ratio(b)), class = "omniml_conformal")
})
.pos_scale <- function(s, m) pmax(s, 0.05 * m)
.oof_cv <- function(learner, formula, data, folds = 5) { k <- sample(rep_len(seq_len(folds), nrow(data))); p <- numeric(nrow(data)); for (j in seq_len(folds)) p[k == j] <- predict(ml_fit(learner, formula, data[k != j, ]), data[k == j, ]); p }

#' @rdname conformal
#' @param object Fitted object.
#' @param newdata Data frame.
#' @param ... Not used.
#' @export
predict.omniml_conformal <- function(object, newdata, ...) {
  a <- object$alpha; n <- nrow(newdata)
  if (object$method == "cv+") { P <- vapply(object$fits, function(f) as.numeric(predict(f, newdata)), numeric(n)); P <- matrix(P, n); M <- P[, object$fold, drop = FALSE]; m <- length(object$score); R <- matrix(object$score, n, m, byrow = TRUE); k <- ceiling((1 - a) * (m + 1)); if (k > m) return(data.frame(fit = rowMeans(P), lower = -Inf, upper = Inf)); return(data.frame(fit = rowMeans(P), lower = -apply(-(M - R), 1, function(v) sort(v)[k]), upper = apply(M + R, 1, function(v) sort(v)[k]))) }
  q <- if (!is.null(object$group)) { g <- as.character(newdata[[object$group]]); u <- vapply(unique(g), function(h) .ceil_q(object$score[object$cal_group == h], a), 0); unname(u[g]) } else if (!is.null(object$ratio)) .ceil_q(object$score, a, list(cal = object$cal_w, new = object$ratio(newdata))) else .ceil_q(object$score, a)
  if (object$method == "cqr") { p <- predict(object$fit, newdata, "quantile", probs = c(a / 2, 0.5, 1 - a / 2)); return(data.frame(fit = p[, 2], lower = pmin(p[, 1] - q, p[, 2]), upper = pmax(p[, 3] + q, p[, 2]))) }
  f <- predict(object$fit, newdata); s <- if (object$method == "normalized") .pos_scale(predict(object$scale, newdata), object$scale$m) else 1; data.frame(fit = f, lower = f - q * s, upper = f + q * s)
}

#' @rdname conformal
#' @param P,Pnew Matrices of predicted probabilities for the calibration data and the new data, with the classes as column names.
#' @param y Classes of the calibration data.
#' @param score `"lac"`: one minus the probability of the class (smallest sets); `"aps"`: cumulative probability of the classes that are at least as probable (sets adapt to difficult cases; randomized for exact coverage).
#' @param by_class Calibrate every class separately (coverage within every class)?
#' @export
conformal_sets <- function(P, y, Pnew, alpha = 0.1, score = c("lac", "aps"), by_class = FALSE, seed = NULL) .with_seed(seed, {
  score <- match.arg(score); y <- match(as.character(y), colnames(P)); if (anyNA(y)) stop("classes of 'y' must be column names of 'P'"); S <- function(P) if (score == "lac") 1 - P else t(apply(P, 1, function(p) { o <- order(-p); z <- numeric(length(p)); z[o] <- cumsum(p[o]); z - stats::runif(1) * p })); s <- S(P)[cbind(seq_along(y), y)]; q <- if (by_class) vapply(seq_len(ncol(P)), function(k) .ceil_q(s[y == k], alpha), 0) else rep(.ceil_q(s, alpha), ncol(P)); out <- t(t(S(Pnew)) <= q + 1e-12); dimnames(out) <- list(NULL, colnames(P)); structure(out, threshold = q)
})

#' Decomposition of the predictive uncertainty and selective prediction
#'
#' `uncertainty_split()` splits the entropy of the averaged probability of several models into the average entropy (aleatoric part) and the mutual information (epistemic part). `selective_risk()` calculates the risk of the cases that are decided automatically when the most uncertain cases are referred to a person.
#'
#' @param P Matrix `[observation, model]` of probabilities of one class, or array `[observation, class, model]`.
#' @param loss Loss of every observation.
#' @param uncertainty Uncertainty of every observation.
#' @return `uncertainty_split()`: data frame with `total`, `aleatoric`, `epistemic` (in nats) and the mean probability for two classes. `selective_risk()`: list with the data frame `curve` (`coverage`, `risk`, `threshold`), the area `aurc`, and the area for the best possible order `oracle`.
#' @examples
#' P <- cbind(c(0.5, 0.05, 0.5), c(0.5, 0.05, 0.02), c(0.5, 0.05, 0.98)); uncertainty_split(P)
#' @export
uncertainty_split <- function(P) { if (any(P < 0 | P > 1, na.rm = TRUE)) stop("'P' must contain probabilities"); h <- function(p) ifelse(p > 0, -p * log(p), 0); if (length(dim(P)) == 2) { m <- rowMeans(P); t <- h(m) + h(1 - m); a <- rowMeans(h(P) + h(1 - P)); return(data.frame(total = t, aleatoric = a, epistemic = pmax(t - a, 0), prob = m)) }; M <- rowMeans(P, dims = 2); t <- rowSums(h(M)); a <- rowMeans(apply(h(P), c(1, 3), sum)); data.frame(total = t, aleatoric = a, epistemic = pmax(t - a, 0)) }

#' @rdname uncertainty_split
#' @export
selective_risk <- function(loss, uncertainty) { .same_length(loss = loss, uncertainty = uncertainty); n <- length(loss); a <- function(o) cumsum(loss[o]) / seq_len(n); o <- order(uncertainty); r <- a(o); list(curve = data.frame(coverage = seq_len(n) / n, risk = r, threshold = uncertainty[o]), aurc = mean(r), oracle = mean(a(order(loss)))) }

#' Fairness of classifications
#'
#' `fairness_metrics()` compares selection rates, error rates, predictive values and calibration between groups. `fair_thresholds()` finds thresholds per group that satisfy a criterion with the smallest cost. `fair_weights()` returns weights that make group and outcome independent. `fair_logistic()` fits a logistic regression with a penalty for the difference between the groups. `pool_rates()` shrinks rates of small groups towards the common rate (beta-binomial model, averaged over the unknown mean and heterogeneity); `weight` is the weight of the own data.
#'
#' @param y Outcome 0/1.
#' @param p Predicted probabilities.
#' @param group Group of every person.
#' @param threshold Threshold, or a named vector with one threshold per group.
#' @param B Number of bootstrap samples for the confidence intervals of the differences.
#' @param conf Confidence level.
#' @param seed Random seed.
#' @return `fairness_metrics()`: list with the table `groups` and the table `gaps` (largest minus smallest value, for `selection_ratio` smallest divided by largest). `fair_thresholds()`: list with the `rules` (two thresholds and the probability `mix` of the first one per group), the `cost` per person and the function `decide(p, group)`. `fair_logistic()`: list with the `coefficients` and the function `predict(data)`. `pool_rates()`: data frame.
#' @examples
#' d <- sim_screening(3000, seed = 1); p <- attr(d, "risk")
#' fairness_metrics(d$event, p, d$group, 0.2)$gaps
#' fair_thresholds(d$event, p, d$group, "opportunity", cost = 4)$rules
#' @export
fairness_metrics <- function(y, p, group, threshold = 0.5, B = 0, conf = 0.95, seed = NULL) .with_seed(seed, {
  z <- .check_yp(y, p); .same_length(y = y, group = group); y <- z$y; p <- z$p; group <- factor(group); th <- if (length(threshold) == 1 && is.null(names(threshold))) stats::setNames(rep(threshold, nlevels(group)), levels(group)) else threshold[levels(group)]; if (anyNA(th)) stop("'threshold' must have the names of the groups")
  one <- function(y, p, group) t(vapply(levels(group), function(g) { i <- group == g; a <- y[i]; h <- p[i] >= th[[g]]; c(n = sum(i), prevalence = mean(a), selection = mean(h), tpr = mean(h[a == 1]), fpr = mean(h[a == 0]), ppv = mean(a[h]), npv = mean(1 - a[!h]), mean_p = mean(p[i]), brier = mean((a - p[i])^2)) }, numeric(9)))
  gap <- function(T) { r <- function(v) diff(range(T[, v])); c(selection = r("selection"), selection_ratio = min(T[, "selection"]) / max(T[, "selection"]), tpr = r("tpr"), fpr = r("fpr"), ppv = r("ppv"), calibration = diff(range(T[, "prevalence"] - T[, "mean_p"]))) }
  T <- one(y, p, group); g <- data.frame(gap = gap(T)); if (B > 0) { S <- replicate(B, { i <- unlist(lapply(split(seq_along(y), group), function(k) k[sample.int(length(k), replace = TRUE)])); gap(one(y[i], p[i], group[i])) }); q <- apply(S, 1, stats::quantile, c((1 - conf) / 2, (1 + conf) / 2), na.rm = TRUE); g$lower <- q[1, ]; g$upper <- q[2, ] }
  list(groups = as.data.frame(T), gaps = g)
})

#' @rdname fairness_metrics
#' @param criterion `"none"`: one common rule without restriction; `"separate"`: best threshold in every group; `"demographic"`: equal selection rates; `"opportunity"`: equal true positive rates; `"odds"`: equal true and false positive rates (uses random decisions between two thresholds).
#' @param cost Cost of a false negative relative to a false positive.
#' @param grid Number of values of the common rate that are compared.
#' @export
fair_thresholds <- function(y, p, group, criterion = c("none", "separate", "demographic", "opportunity", "odds"), cost = 1, grid = 200) {
  criterion <- match.arg(criterion); z <- .check_yp(y, p); y <- z$y; p <- z$p; group <- factor(group); G <- levels(group); w <- as.numeric(table(group)) / length(y); prev <- as.numeric(tapply(y, group, mean))
  R <- lapply(G, function(g) { i <- group == g; o <- order(-p[i]); s <- p[i][o]; a <- y[i][o]; k <- c(which(diff(s) != 0), length(s)); data.frame(t = c(Inf, s[k]), tpr = c(0, cumsum(a)[k] / sum(a)), fpr = c(0, cumsum(1 - a)[k] / sum(1 - a)), sel = c(0, k / length(s))) })
  loss <- function(g, tpr, fpr) cost * prev[g] * (1 - tpr) + (1 - prev[g]) * fpr; rule <- function(t1, t2, mix) data.frame(group = G, t1 = t1, t2 = t2, mix = mix)
  if (criterion == "none") { u <- sort(unique(p)); if (length(u) > 2000) u <- u[round(seq(1, length(u), length.out = 2000))]; L <- vapply(c(u, Inf), function(t) mean(cost * (y == 1 & p < t) + (y == 0 & p >= t)), 0); t <- c(u, Inf)[which.min(L)]; ru <- rule(t, t, 1); val <- min(L) }
  else if (criterion == "separate") { k <- vapply(seq_along(G), function(g) which.min(loss(g, R[[g]]$tpr, R[[g]]$fpr)), 1L); t <- vapply(seq_along(G), function(g) R[[g]]$t[k[g]], 0); ru <- rule(t, t, 1); val <- sum(w * vapply(seq_along(G), function(g) loss(g, R[[g]]$tpr[k[g]], R[[g]]$fpr[k[g]]), 0)) }
  else if (criterion != "odds") { by <- if (criterion == "demographic") "sel" else "tpr"; at <- function(g, r) { d <- R[[g]]; j <- which(d[[by]] >= r - 1e-12)[1]; if (j == 1 || abs(d[[by]][j] - r) < 1e-12) return(c(d$t[j], d$t[j], 1, d$tpr[j], d$fpr[j])); m <- (r - d[[by]][j - 1]) / (d[[by]][j] - d[[by]][j - 1]); c(d$t[j], d$t[j - 1], m, m * d$tpr[j] + (1 - m) * d$tpr[j - 1], m * d$fpr[j] + (1 - m) * d$fpr[j - 1]) }
    r <- seq(0, 1, length.out = grid + 1); A <- lapply(r, function(q) vapply(seq_along(G), function(g) at(g, q), numeric(5))); L <- vapply(A, function(a) sum(w * vapply(seq_along(G), function(g) loss(g, a[4, g], a[5, g]), 0)), 0); a <- A[[which.min(L)]]; ru <- rule(a[1, ], a[2, ], a[3, ]); val <- min(L) }
  else { H <- lapply(R, function(d) { h <- grDevices::chull(d$fpr, d$tpr); h <- h[order(d$fpr[h], d$tpr[h])]; q <- d[h, ]; q <- q[q$tpr >= q$fpr - 1e-12, ]; q[!duplicated(q$fpr, fromLast = TRUE) | q$fpr == 0 & q$tpr == 0, ] }); up <- function(g, f) max(stats::approx(H[[g]]$fpr, H[[g]]$tpr, f, ties = max)$y); r <- sort(unique(c(seq(0, 1, length.out = grid + 1), unlist(lapply(H, `[[`, "fpr"))))); T <- vapply(r, function(f) min(vapply(seq_along(G), up, 0, f = f)), 0); L <- vapply(seq_along(r), function(i) sum(w * vapply(seq_along(G), function(g) loss(g, T[i], r[i]), 0)), 0); b <- which.min(L); f <- r[b]; tp <- T[b]; val <- L[b]
    ru <- do.call(rbind, lapply(seq_along(G), function(g) { h <- H[[g]]; j <- findInterval(f, h$fpr, rightmost.closed = TRUE, all.inside = TRUE); d <- h$fpr[j + 1] - h$fpr[j]; m <- if (d > 0) (f - h$fpr[j]) / d else 1; u <- up(g, f); k <- if (u - f > 1e-9) (tp - f) / (u - f) else 1; data.frame(group = G[g], t1 = h$t[j + 1], t2 = h$t[j], mix = m, use = k, base = f) })) }
  if (is.null(ru$use)) { ru$use <- 1; ru$base <- 0 }; decide <- function(p, group, seed = NULL) .with_seed(seed, { k <- match(as.character(group), ru$group); u <- stats::runif(length(p)); v <- stats::runif(length(p)); h <- ifelse(u < ru$mix[k], p >= ru$t1[k], p >= ru$t2[k]); as.integer(ifelse(v < ru$use[k], h, stats::runif(length(p)) < ru$base[k])) }); list(rules = ru, cost = val, decide = decide)
}

#' @rdname fairness_metrics
#' @export
fair_weights <- function(y, group) { n <- length(y); T <- table(y, group); as.numeric((rowSums(T)[as.character(y)] * colSums(T)[as.character(group)]) / (n * T[cbind(as.character(y), as.character(group))])) }

#' @rdname fairness_metrics
#' @param formula,data Model formula and data; the group should not be a predictor.
#' @param lambda Penalty for the squared difference of the average scores between two groups.
#' @param within `"all"`: persons of both classes (demographic parity); `"events"`: only persons with an event (equal opportunity).
#' @param ridge Penalty of the standardized coefficients.
#' @export
fair_logistic <- function(formula, data, group, lambda = 1, within = c("all", "events"), ridge = 1e-3) {
  within <- match.arg(within); tt <- stats::delete.response(stats::terms(formula, data = data)); X <- stats::model.matrix(tt, data)[, -1, drop = FALSE]; y <- .y01(.outcome(formula, data)); m <- colMeans(X); s <- apply(X, 2, stats::sd); Z <- cbind(1, t((t(X) - m) / s)); g <- factor(if (length(group) == 1 && is.character(group)) data[[group]] else group); if (nlevels(g) != 2) stop("two groups are required"); u <- if (within == "all") rep(TRUE, length(y)) else y == 1; d <- colMeans(Z[u & g == levels(g)[2], ]) - colMeans(Z[u & g == levels(g)[1], ]); D <- c(0, rep(ridge, ncol(X)))
  b <- numeric(ncol(Z)); for (i in 1:200) { e <- drop(Z %*% b); q <- stats::plogis(e); gr <- drop(crossprod(Z, q - y)) / length(y) + D * b + lambda * sum(d * b) * d; H <- crossprod(Z, q * (1 - q) * Z) / length(y) + diag(D, ncol(Z)) + lambda * tcrossprod(d); st <- drop(solve(H, gr)); b <- b - st; if (max(abs(st)) < 1e-9) break }
  cf <- c(b[1] - sum(b[-1] * m / s), b[-1] / s); names(cf) <- c("(Intercept)", colnames(X)); list(coefficients = cf, gap = sum(d * b), predict = function(data) stats::plogis(drop(cbind(1, stats::model.matrix(tt, data)[, -1, drop = FALSE]) %*% cf)))
}

#' @rdname fairness_metrics
#' @param events,n Numbers of events and of persons in every group.
#' @export
pool_rates <- function(events, n, conf = 0.95) {
  if (length(events) != length(n) || any(events > n)) stop("invalid counts"); u <- (seq_len(60) - 0.5) / 60; k <- 1 / u - 1; k <- k * stats::median(n); m <- (seq_len(199)) / 200; m0 <- sum(events) / sum(n); s0 <- max(sqrt(m0 * (1 - m0) / sum(n)), 0.005); m <- sort(unique(c(m, pmin(pmax(m0 + s0 * seq(-6, 6, 0.25), 1e-4), 1 - 1e-4)))); dm <- diff(c(0, (m[-1] + m[-length(m)]) / 2, 1))
  G <- expand.grid(m = m, k = k); l <- rep(log(dm), length(k)); for (j in seq_along(n)) l <- l + lbeta(events[j] + G$m * G$k, n[j] - events[j] + (1 - G$m) * G$k) - lbeta(G$m * G$k, (1 - G$m) * G$k); w <- exp(l - max(l)); w <- w / sum(w); i <- w > 1e-7; w <- w[i] / sum(w[i]); G <- G[i, ]; q <- (1 - conf) / 2
  one <- function(e, n) { a <- e + G$m * G$k; b <- n - e + (1 - G$m) * G$k; f <- function(x, t) sum(w * stats::pbeta(x, a, b)) - t; c(sum(w * a / (a + b)), stats::uniroot(f, c(0, 1), t = q, tol = 1e-6)$root, stats::uniroot(f, c(0, 1), t = 1 - q, tol = 1e-6)$root, sum(w * n / (n + G$k))) }
  T <- t(mapply(one, events, n)); data.frame(n = n, raw = events / n, pooled = T[, 1], lower = T[, 2], upper = T[, 3], weight = T[, 4])
}

#' Comparison of the distributions of two samples
#'
#' `drift_table()` compares every variable of a reference sample and a new sample. `drift_test()` tests the equality of the joint distributions with the maximum mean discrepancy or with a classifier that separates the samples.
#'
#' @param reference,new Data frames with the same variables.
#' @param bins Number of quantile bins for the divergences of numeric variables.
#' @param method `"mmd"` or `"classifier"`.
#' @param learner Learner for `"classifier"`.
#' @param R Number of permutations for `"mmd"`.
#' @param gamma Parameter of the Gaussian kernel; default: median heuristic.
#' @param seed Random seed.
#' @return `drift_table()`: data frame with the standardized difference of the means `smd`, the Kolmogorov-Smirnov distance `ks`, the Wasserstein distance in standard deviations `wasserstein`, the Jensen-Shannon divergence `js` (nats), the population stability index `psi`, the p-value (Kolmogorov-Smirnov or chi-squared) and the Holm-adjusted p-value. `drift_test()`: list with the `statistic` (squared MMD, or the cross-validated AUC) and the `p_value`.
#' @examples
#' a <- sim_screening(500, seed = 1)[1:7]; b <- sim_screening(500, "covariate", seed = 2)[1:7]
#' drift_table(a, b); drift_test(a, b, "classifier", seed = 1)
#' @export
drift_table <- function(reference, new, bins = 10) {
  v <- names(reference); if (!all(v %in% names(new))) stop("the samples must have the same variables"); one <- function(j) { a <- reference[[j]]; b <- new[[j]]
    if (is.numeric(a) && length(unique(a)) > 2) { s <- stats::sd(a); q <- unique(stats::quantile(a, seq(0, 1, length.out = bins + 1))); q[1] <- -Inf; q[length(q)] <- Inf; P <- tabulate(findInterval(a, q, left.open = TRUE), length(q) - 1); Q <- tabulate(findInterval(b, q, left.open = TRUE), length(q) - 1); u <- sort(c(a, b)); D <- abs(stats::ecdf(a)(u) - stats::ecdf(b)(u)); z <- c((mean(b) - mean(a)) / s, max(D), sum(D[-length(u)] * diff(u)) / s, suppressWarnings(stats::ks.test(a, b)$p.value)) }
    else { l <- union(unique(as.character(a)), unique(as.character(b))); P <- table(factor(as.character(a), l)); Q <- table(factor(as.character(b), l)); d <- if (is.numeric(a)) (mean(b) - mean(a)) / stats::sd(a) else NA; z <- c(d, sum(abs(P / sum(P) - Q / sum(Q))) / 2, NA, suppressWarnings(stats::chisq.test(rbind(P, Q), correct = FALSE)$p.value)) }
    p <- as.numeric(P) / sum(P); q <- as.numeric(Q) / sum(Q); m <- (p + q) / 2; kl <- function(x) sum(ifelse(x > 0, x * log(x / m), 0)); e <- 0.5 / length(a); pe <- pmax(p, e); qe <- pmax(q, e); c(z[1:3], (kl(p) + kl(q)) / 2, sum((qe - pe) * log(qe / pe)), z[4]) }
  T <- t(vapply(v, one, numeric(6))); d <- as.data.frame(T); names(d) <- c("smd", "ks", "wasserstein", "js", "psi", "p_value"); d$p_holm <- stats::p.adjust(d$p_value, "holm"); d
}

#' @rdname drift_table
#' @export
drift_test <- function(reference, new, method = c("mmd", "classifier"), learner = learner_logistic(), R = 200, gamma = NULL, seed = NULL) .with_seed(seed, {
  method <- match.arg(method); Z <- rbind(reference, new); y <- rep(0:1, c(nrow(reference), nrow(new))); n <- length(y)
  if (method == "classifier") { Z$.new <- y; k <- integer(n); for (g in 0:1) k[y == g] <- sample(rep_len(1:5, sum(y == g))); r <- vapply(1:5, function(j) { f <- ml_fit(learner, .new ~ ., Z[k != j, ]); p <- predict(f, Z[k == j, ]); a <- p[y[k == j] == 1]; b <- p[y[k == j] == 0]; u <- (mean(rank(c(a, b))[seq_along(a)]) - (length(a) + 1) / 2) / length(b); c(u, (length(a) + length(b) + 1) / (12 * length(a) * length(b))) }, numeric(2)); s <- mean(r[1, ]); return(list(statistic = c(auc = s), p_value = stats::pnorm((s - 0.5) / sqrt(sum(r[2, ]) / 25), lower.tail = FALSE))) }
  X <- scale(stats::model.matrix(~ ., Z)[, -1, drop = FALSE]); D <- as.matrix(stats::dist(X))^2; if (is.null(gamma)) gamma <- 1 / stats::median(D[upper.tri(D)]); K <- exp(-gamma * D); f <- function(y) { a <- y == 0; m <- sum(a); q <- n - m; Kd <- rowSums(K[, a]); sa <- sum(Kd[a]); sab <- sum(Kd[!a]); sb <- sum(K) - sa - 2 * sab; (sa - m) / (m * (m - 1)) + (sb - q) / (q * (q - 1)) - 2 * sab / (m * q) }
  s <- f(y); p <- replicate(R, f(sample(y))); list(statistic = c(mmd2 = s), p_value = (1 + sum(p >= s)) / (R + 1))
})

#' Control charts and risk-adjusted CUSUM
#'
#' `control_chart()` monitors a series with a Shewhart chart, an exponentially weighted moving average, or a two-sided CUSUM. `run_length()` calculates the average run length until the first signal for independent normal observations by simulation. `risk_cusum()` accumulates the log-likelihood ratio for a change of the odds of an event, given the predicted risks.
#'
#' @param x Series.
#' @param target,sd Mean and standard deviation in control.
#' @param method Type of the chart.
#' @param lambda Weight of the newest value (EWMA).
#' @param L Width of the limits in standard deviations (EWMA, Shewhart).
#' @param k,h Reference value and decision limit of the CUSUM in standard deviations.
#' @return `control_chart()`: list with the `statistic` (matrix with two columns for the CUSUM), the `lower` and `upper` limits, the `signal`s and the `first` signal. `run_length()`: vector with the average run length and quantiles. `risk_cusum()`: list with the `path`, the `limit` and the `first` signal.
#' @examples
#' set.seed(1); x <- c(rnorm(30), rnorm(30, 1)); control_chart(x)$first; run_length(shift = 1, reps = 200, seed = 1)
#' @export
control_chart <- function(x, target = 0, sd = 1, method = c("ewma", "shewhart", "cusum"), lambda = 0.2, L = 2.86, k = 0.5, h = 5) {
  method <- match.arg(method); z <- (x - target) / sd; n <- length(z)
  if (method == "cusum") { S <- matrix(0, n, 2, dimnames = list(NULL, c("up", "down"))); a <- b <- 0; for (t in seq_len(n)) { a <- max(0, a + z[t] - k); b <- max(0, b - z[t] - k); S[t, ] <- c(a, b) }; s <- S[, 1] > h | S[, 2] > h; return(list(statistic = S, lower = rep(0, n), upper = rep(h, n), signal = s, first = which(s)[1])) }
  if (method == "shewhart") lambda <- 1; e <- as.numeric(stats::filter(lambda * z, 1 - lambda, "recursive")); w <- L * sqrt(lambda / (2 - lambda) * (1 - (1 - lambda)^(2 * seq_len(n)))); s <- abs(e) > w; list(statistic = target + sd * e, lower = target - sd * w, upper = target + sd * w, signal = s, first = which(s)[1])
}

#' @rdname control_chart
#' @param shift Shift of the mean in standard deviations.
#' @param reps Number of simulated series.
#' @param max_n Largest length of a series.
#' @param seed Random seed.
#' @export
run_length <- function(shift = 0, method = c("ewma", "shewhart", "cusum"), lambda = 0.2, L = 2.86, k = 0.5, h = 5, reps = 1000, max_n = 5000, seed = NULL) .with_seed(seed, {
  method <- match.arg(method); if (method == "shewhart") lambda <- 1; e <- a <- b <- numeric(reps); r <- rep(max_n, reps); on <- seq_len(reps)
  for (t in seq_len(max_n)) { z <- stats::rnorm(length(on), shift); if (method == "cusum") { a[on] <- pmax(0, a[on] + z - k); b[on] <- pmax(0, b[on] - z - k); s <- a[on] > h | b[on] > h } else { e[on] <- lambda * z + (1 - lambda) * e[on]; s <- abs(e[on]) > L * sqrt(lambda / (2 - lambda) * (1 - (1 - lambda)^(2 * t))) }; r[on[s]] <- t; on <- on[!s]; if (!length(on)) break }
  c(mean = mean(r), median = stats::median(r), q05 = unname(stats::quantile(r, 0.05)), q95 = unname(stats::quantile(r, 0.95)))
})

#' @rdname control_chart
#' @param y Outcomes 0/1 in the order of time.
#' @param p Predicted risks.
#' @param odds_ratio Change of the odds that should be detected.
#' @param limit Limit; `NULL`: chosen by simulation such that a series of the same length without change gives a false alarm with probability `alpha`.
#' @param alpha Probability of a false alarm.
#' @export
risk_cusum <- function(y, p, odds_ratio = 2, limit = NULL, alpha = 0.05, reps = 1000, seed = NULL) .with_seed(seed, {
  .same_length(y = y, p = p); l0 <- -log(1 - p + odds_ratio * p); lr <- log(odds_ratio); run <- function(w) { s <- cumsum(w); s - pmin(0, cummin(s)) }; path <- run(y * lr + l0); if (is.null(limit)) limit <- unname(stats::quantile(replicate(reps, max(run((stats::runif(length(p)) < p) * lr + l0))), 1 - alpha)); list(path = path, limit = limit, first = which(path > limit)[1])
})

#' Choice of the update of a prediction model
#'
#' Compares the original predictions, a new intercept, a new intercept and slope, and new coefficients in new data by likelihood-ratio tests (closed testing procedure). The simplest update that is not rejected in favour of new coefficients is chosen.
#'
#' @param y Outcome 0/1 of the new data.
#' @param p Predicted probabilities of the original model.
#' @param X Matrix or data frame of the predictors for new coefficients.
#' @param alpha Level of the tests.
#' @return List with the `choice`, the table of the `tests` and the function `update(p, X)`.
#' @examples
#' d <- sim_screening(800, "label", seed = 1); f <- ml_fit(learner_logistic(), event ~ . - group, sim_screening(2000, seed = 2))
#' update_test(d$event, predict(f, d), d[1:7])$tests
#' @export
update_test <- function(y, p, X, alpha = 0.05) {
  X <- as.matrix(X); .same_length(y = y, p = p, X = X); lp <- stats::qlogis(pmin(pmax(p, 1e-8), 1 - 1e-8)); d0 <- -2 * sum(stats::dbinom(y, 1, stats::plogis(lp), log = TRUE)); a <- stats::glm.fit(rep(1, length(y)), y, offset = lp, family = stats::binomial()); b <- stats::glm.fit(cbind(1, lp), y, family = stats::binomial()); r <- stats::glm.fit(cbind(1, X), y, family = stats::binomial()); k <- ncol(X) + 1; dv <- c(none = d0, intercept = a$deviance, slope = b$deviance, refit = r$deviance); df <- c(k, k - 1, k - 2, NA); pv <- stats::pchisq(dv - dv[4], df, lower.tail = FALSE); T <- data.frame(deviance = dv, df = df, p_value = pv); T$p_value[4] <- NA; ch <- names(dv)[which(c(pv[1:3] > alpha, TRUE))[1]]
  list(choice = ch, tests = T, update = function(p, X) { l <- stats::qlogis(pmin(pmax(p, 1e-8), 1 - 1e-8)); stats::plogis(switch(ch, none = l, intercept = l + a$coefficients, slope = b$coefficients[1] + b$coefficients[2] * l, refit = drop(cbind(1, as.matrix(X)) %*% r$coefficients))) })
}

#' Privacy of the training data
#'
#' `dp_release()` publishes counts or means with the Laplace mechanism, which gives epsilon-differential privacy. `membership_attack()` measures how well the loss of a model tells whether a person belonged to the training data.
#'
#' @param x Numeric vector.
#' @param epsilon Privacy parameter.
#' @param stat `"mean"` or `"count"` (sum of a 0/1 variable).
#' @param lower,upper Bounds of the values for the mean; values outside are clipped.
#' @param n Number of releases.
#' @param seed Random seed.
#' @return `dp_release()`: vector of released values, the scale of the noise as attribute. `membership_attack()`: vector with the `auc` and the `advantage` (largest difference between true and false positive rate).
#' @examples
#' dp_release(rbinom(100, 1, 0.3), 1, "count", seed = 1); membership_attack(rexp(100, 2), rexp(100))
#' @export
dp_release <- function(x, epsilon, stat = c("mean", "count"), lower = 0, upper = 1, n = 1, seed = NULL) .with_seed(seed, { stat <- match.arg(stat); if (epsilon <= 0) stop("'epsilon' must be positive"); if (stat == "count") { if (!all(x %in% 0:1)) stop("a 0/1 variable is required"); v <- sum(x); b <- 1 / epsilon } else { v <- mean(pmin(pmax(x, lower), upper)); b <- (upper - lower) / (length(x) * epsilon) }; u <- stats::runif(n, -0.5, 0.5); structure(v - b * sign(u) * log(1 - 2 * abs(u)), scale = b) })

#' @rdname dp_release
#' @param train_loss,other_loss Losses of the training observations and of other observations.
#' @export
membership_attack <- function(train_loss, other_loss) { r <- rank(c(-train_loss, -other_loss)); a <- length(train_loss); b <- length(other_loss); u <- sort(unique(c(train_loss, other_loss))); c(auc = (mean(r[seq_len(a)]) - (a + 1) / 2) / b, advantage = max(stats::ecdf(train_loss)(u) - stats::ecdf(other_loss)(u))) }
