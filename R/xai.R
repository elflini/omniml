# Explanation of prediction models

.pred_fun <- function(fit, class = NULL) {
  if (is.function(fit)) return(function(data) as.numeric(fit(data)))
  function(data) { p <- if (inherits(fit, "omniml_boost")) predict(fit, data, "link") else if (inherits(fit, "omniml_forest") && !is.null(fit$levels)) predict(fit, data, "prob") else predict(fit, data); if (is.matrix(p)) p[, if (!is.null(class)) class else if (ncol(p) == 2) 2 else 1] else as.numeric(p) }
}
.xvars <- function(fit, data, variables = NULL) { if (!is.null(variables)) return(variables); if (!is.function(fit) && !is.null(fit$formula)) .pred_vars(fit, data) else names(data) }

#' Simulated screening data for explanations, fairness and monitoring
#'
#' Persons with correlated risk factors and an event with known risk. `marker` is correlated with the blood pressure but has no effect. Group B has a higher risk through its covariates only; with `label_bias` a part of its events is not recorded.
#'
#' @param n Number of persons.
#' @param shift Change of the population: `"covariate"` (older persons with higher blood pressure), `"label"` (more events, same distribution of the predictors given the outcome) or `"concept"` (other effects of the predictors).
#' @param size Size of the change.
#' @param label_bias Probability that an event in group B is not recorded.
#' @param seed Random seed.
#' @return Data frame with `age`, `bmi`, `sbp`, `hba1c`, `activity`, `smoke`, `marker`, `group` and the recorded outcome `event`; attributes `risk` (true risk) and `truth` (true events).
#' @examples
#' d <- sim_screening(1000, seed = 1); tapply(attr(d, "risk"), d$group, mean)
#' @export
sim_screening <- function(n = 1000, shift = c("none", "covariate", "label", "concept"), size = 1, label_bias = 0, seed = NULL) .with_seed(seed, {
  shift <- match.arg(shift); m <- if (shift == "label") ceiling(n * (2 + 6 * size)) else n; g <- factor(ifelse(stats::runif(m) < 0.3, "B", "A"), c("A", "B")); b <- g == "B"
  age <- pmin(pmax(stats::rnorm(m, 55, 10), 25), 90); if (shift == "covariate") age <- pmin(age + 8 * size, 95)
  bmi <- 26 + 0.03 * (age - 55) + stats::rnorm(m, 0, 3.5); act <- stats::rnorm(m, ifelse(b, -0.4, 0.17)) - 0.08 * (bmi - 26)
  sbp <- 130 + 0.6 * (age - 55) + 1.2 * (bmi - 26) + stats::rnorm(m, 0, 11) + if (shift == "covariate") 6 * size else 0; hba1c <- 5.7 + 0.05 * (bmi - 26) + 0.4 * b + stats::rnorm(m, 0, 0.5); smoke <- stats::rbinom(m, 1, 0.25); marker <- (sbp - 130) / 14 * 0.9 + stats::rnorm(m, 0, 0.44)
  d <- data.frame(age = round(age, 1), bmi = round(bmi, 1), sbp = round(sbp), hba1c = round(hba1c, 2), activity = round(act, 2), smoke = smoke, marker = round(marker, 2), group = g)
  p <- screening_risk(d, if (shift == "concept") size else 0); y <- stats::rbinom(m, 1, p)
  if (shift == "label") { k <- min(sum(y), round(n * min(mean(y) * (1 + size), 0.9))); i <- c(sample(which(y == 1), k), sample(which(y == 0), n - k)); i <- i[sample.int(n)]; d <- d[i, ]; p <- p[i]; y <- y[i]; rownames(d) <- NULL }
  z <- y; if (label_bias > 0) z[d$group == "B" & y == 1 & stats::runif(length(y)) < label_bias] <- 0; d$event <- z; structure(d, risk = p, truth = y)
})

#' @rdname sim_screening
#' @param data Data frame with the predictors.
#' @param concept Size of the change of the effects.
#' @export
screening_risk <- function(data, concept = 0) with(data, stats::plogis(-2.6 + 0.4 * concept + 0.05 * (age - 55) + 0.9 * (hba1c - 5.7) + 0.035 * (1 - 0.7 * concept) * (sbp - 130) + smoke * (0.5 + 0.06 * (age - 55)) + 0.18 * pmax(bmi - 28, 0) - 0.35 * activity))

#' Conditional and refitting importance of variables
#'
#' `cond_importance()` replaces a variable by draws from its conditional distribution given the other variables (regression plus a permuted residual; draws from a logistic model for 0/1 variables) and compares the increase of the loss with ordinary permutation. `drop_importance()` refits the model without the variable. `importance_boot()` repeats the fit and the permutation importance in bootstrap samples and measures the stability of the ranking.
#'
#' @param fit Object of [ml_fit()].
#' @param data Evaluation data.
#' @param metric Name of a metric, see [metric_names()].
#' @param R Number of permutations.
#' @param variables Names of the variables; default: all predictors.
#' @param seed Random seed.
#' @return `cond_importance()`: data frame with `marginal` and `conditional` importance and `r2`, the share of the variance of the variable that is explained by the others. `drop_importance()`: data frame with the `importance`, its standard error and a confidence interval from the paired losses. `importance_boot()`: list with the matrix `importance`, the `ranks`, a `summary` and the average Jaccard index of the `top` variables.
#' @examples
#' d <- sim_screening(1500, seed = 1); f <- ml_fit(learner_logistic(), event ~ . - group, d[1:1000, ])
#' cond_importance(f, d[1001:1500, ], "logloss", R = 5, seed = 1)
#' @export
cond_importance <- function(fit, data, metric, R = 20, variables = NULL, seed = NULL) .with_seed(seed, {
  m <- .metric(metric); y <- .outcome(fit$formula, data); v <- .pred_vars(fit, data); if (is.null(variables)) variables <- v; base <- m$f(y, predict(fit, data)); sg <- if (m$max) -1 else 1; n <- nrow(data)
  out <- t(vapply(variables, function(j) {
    o <- setdiff(v, j); x <- data[[j]]; if (is.factor(x)) stop("factors are not supported: ", j); bin <- all(x %in% 0:1); fm <- stats::reformulate(o, "..x"); z <- data[o]; z$..x <- x; g <- if (bin) suppressWarnings(stats::glm(fm, stats::binomial(), z)) else stats::lm(fm, z); mu <- stats::fitted(g)
    I <- vapply(seq_len(R), function(i) { a <- b <- data; a[[j]] <- x[sample.int(n)]; b[[j]] <- if (bin) stats::rbinom(n, 1, mu) else mu + (x - mu)[sample.int(n)]; c(m$f(y, predict(fit, a)), m$f(y, predict(fit, b))) }, numeric(2))
    c(sg * (rowMeans(I) - base), stats::cor(x, mu)^2)
  }, numeric(3))); d <- data.frame(variable = variables, marginal = out[, 1], conditional = out[, 2], r2 = out[, 3], row.names = NULL); d[order(-d$marginal), ]
})

#' @rdname cond_importance
#' @param learner Learner, see [ml_learner()].
#' @param formula Model formula.
#' @param train,test Data for fitting and for evaluation.
#' @param groups Optional named list of variables that are left out together.
#' @param conf Confidence level.
#' @export
drop_importance <- function(learner, formula, train, test, metric, groups = NULL, conf = 0.95) {
  m <- .metric(metric); f <- ml_fit(learner, formula, train); if (is.null(groups)) { v <- .pred_vars(f, train); groups <- stats::setNames(as.list(v), v) }; resp <- all.vars(formula)[1]; all <- .pred_vars(f, train); y <- .outcome(formula, test); L <- function(p) m$f(y, p); p0 <- predict(f, test)
  pt <- function(p) tryCatch(vapply(seq_along(y), function(i) m$f(y[i], if (is.matrix(p)) p[i, , drop = FALSE] else p[i]), 0), error = function(e) rep(NA_real_, length(y))); l0 <- pt(p0); sg <- if (m$max) -1 else 1; q <- stats::qnorm(1 - (1 - conf) / 2)
  out <- t(vapply(groups, function(g) { k <- setdiff(all, g); p <- predict(ml_fit(learner, if (length(k)) stats::reformulate(k, resp) else stats::as.formula(paste(resp, "~ 1")), train), test); d <- pt(p) - l0; c(sg * (L(p) - L(p0)), if (metric == "rmse") NA else stats::sd(d) / sqrt(length(d))) }, numeric(2)))
  d <- data.frame(variable = names(groups), importance = out[, 1], se = out[, 2], lower = out[, 1] - q * out[, 2], upper = out[, 1] + q * out[, 2], row.names = NULL); d[order(-d$importance), ]
}

#' @rdname cond_importance
#' @param B Number of bootstrap samples.
#' @param top Number of variables in the compared sets.
#' @export
importance_boot <- function(learner, formula, train, test, metric, B = 20, R = 5, top = 3, seed = NULL) .with_seed(seed, {
  I <- t(vapply(seq_len(B), function(b) { i <- sample.int(nrow(train), replace = TRUE); f <- ml_fit(learner, formula, train[i, ]); v <- .pred_vars(f, train); z <- permutation_importance(f, test, metric, R); z$importance[match(v, z$variable)] }, numeric(length(.pred_vars(list(formula = formula), train)))))
  colnames(I) <- .pred_vars(list(formula = formula), train); K <- t(apply(-I, 1, rank)); S <- K <= top; J <- mean(utils::combn(B, 2, function(i) sum(S[i[1], ] & S[i[2], ]) / sum(S[i[1], ] | S[i[2], ])))
  s <- data.frame(mean = colMeans(I), sd = apply(I, 2, stats::sd), rank_lo = apply(K, 2, stats::quantile, 0.05), rank_hi = apply(K, 2, stats::quantile, 0.95), in_top = colMeans(S)); list(importance = I, ranks = K, summary = s[order(-s$mean), ], jaccard = J)
})

#' Accumulated local effects and interaction strength
#'
#' `ale()` accumulates the average differences of the prediction within small intervals of a variable, which avoids predictions far away from the data when variables are correlated. `h_statistic()` calculates the share of the variance of the two-dimensional partial dependence that is not explained by the sum of the one-dimensional functions (Friedman and Popescu).
#'
#' @param fit Object of [ml_fit()], another fitted model with a `predict()` method, or a function of a data frame.
#' @param data Data frame.
#' @param variable Name of a numeric variable.
#' @param bins Number of intervals (quantiles).
#' @param class Class whose probability is used for more than two classes.
#' @return `ale()`: data frame with `x`, the centred effect `ale` and the number of observations `n` of the interval that ends at `x`. `h_statistic()`: list with `h2`, the `pd` surface, the grids, and the `interaction` surface.
#' @examples
#' d <- sim_screening(1000, seed = 1); f <- function(d) with(d, sbp / 10 + smoke * age / 20)
#' a <- ale(f, d, "sbp", 10); diff(range(a$ale)) / diff(range(a$x)); h_statistic(f, d, c("smoke", "age"))$h2
#' @export
ale <- function(fit, data, variable, bins = 20, class = NULL) {
  f <- .pred_fun(fit, class); x <- data[[variable]]; if (!is.numeric(x)) stop("a numeric variable is required"); b <- unique(as.numeric(stats::quantile(x, seq(0, 1, length.out = bins + 1), type = 1))); if (length(b) < 2) stop("the variable is constant")
  k <- pmax(findInterval(x, b, left.open = TRUE), 1); lo <- hi <- data; lo[[variable]] <- b[k]; hi[[variable]] <- b[k + 1]; d <- f(hi) - f(lo); n <- tabulate(k, length(b) - 1); m <- numeric(length(n)); s <- rowsum(d, k); m[as.integer(rownames(s))] <- s; m <- m / pmax(n, 1)
  g <- c(0, cumsum(m)); g <- g - sum(n * (g[-1] + g[-length(g)]) / 2) / sum(n); data.frame(x = b, ale = g, n = c(0, n))
}

#' @rdname ale
#' @param variables Names of two variables.
#' @param grid Number of grid points per variable.
#' @param n_max Largest number of observations over which the predictions are averaged.
#' @export
h_statistic <- function(fit, data, variables, grid = 12, n_max = 200, class = NULL) {
  f <- .pred_fun(fit, class); if (nrow(data) > n_max) data <- data[round(seq(1, nrow(data), length.out = n_max)), ]; g <- lapply(variables, function(v) { x <- data[[v]]; u <- sort(unique(x)); if (length(u) <= grid) u else unique(as.numeric(stats::quantile(x, seq(0.02, 0.98, length.out = grid), type = 1))) })
  E <- expand.grid(i = seq_along(g[[1]]), j = seq_along(g[[2]])); n <- nrow(data); Z <- data[rep(seq_len(n), nrow(E)), ]; Z[[variables[1]]] <- rep(g[[1]][E$i], each = n); Z[[variables[2]]] <- rep(g[[2]][E$j], each = n); P <- matrix(colMeans(matrix(f(Z), n)), length(g[[1]]))
  near <- function(x, u) vapply(x, function(a) which.min(abs(u - a)), 1L); w1 <- tabulate(near(data[[variables[1]]], g[[1]]), length(g[[1]])) / n; w2 <- tabulate(near(data[[variables[2]]], g[[2]]), length(g[[2]])) / n; W <- outer(w1, w2); mu <- sum(W * P); a <- drop(P %*% w2) - mu; b <- drop(w1 %*% P) - mu
  I <- P - mu - outer(a, b, "+"); list(h2 = sum(W * I^2) / sum(W * (P - mu)^2), pd = P, grid = stats::setNames(g, variables), interaction = I)
}

#' Surrogate models
#'
#' `surrogate_fit()` approximates the predictions of a model by an interpretable model and reports how faithful it is on other data. `lime()` fits a weighted sparse linear model in the neighbourhood of one observation.
#'
#' @param fit Model or function, see [ale()].
#' @param data Data frame of the predictors.
#' @param learner Interpretable learner for a numeric outcome.
#' @param variables Names of the predictors.
#' @param test Data for the evaluation; default: `data`.
#' @param threshold Threshold at which classes are compared.
#' @param class Class whose probability is used.
#' @return `surrogate_fit()`: list with the `model`, `r2` (share of the variance of the predictions), `rmse`, and the `agreement` of the classes. `lime()`: list with the `coefficients` per standard deviation of the predictors, the `intercept`, the local weighted `r2`, the prediction and its local approximation.
#' @examples
#' d <- sim_screening(1500, seed = 1); f <- ml_fit(learner_forest(trees = 50), event ~ . - group, d)
#' surrogate_fit(f, d, learner_tree(maxdepth = 3), names(d)[1:7])[2:4]
#' lime(f, d, d[1, ], variables = names(d)[1:7], seed = 1)$coefficients
#' @export
surrogate_fit <- function(fit, data, learner = learner_tree(maxdepth = 3), variables = NULL, test = data, threshold = 0.5, class = NULL) {
  f <- .pred_fun(fit, class); v <- .xvars(fit, data, variables); z <- data[v]; z$.pred <- f(data); g <- ml_fit(learner, .pred ~ ., z); a <- f(test); b <- as.numeric(predict(g, test)); list(model = g, r2 = 1 - sum((a - b)^2) / sum((a - mean(a))^2), rmse = sqrt(mean((a - b)^2)), agreement = mean((a > threshold) == (b > threshold)))
}

#' @rdname surrogate_fit
#' @param x0 Data frame with one row.
#' @param n Number of simulated points.
#' @param width Width of the kernel, in standard deviations and per square root of the number of variables.
#' @param k Largest number of variables in the explanation (forward selection).
#' @param sampling `"normal"`: independent normal deviations around `x0`; `"data"`: independent draws from the marginal distributions of the data.
#' @param seed Random seed.
#' @export
lime <- function(fit, data, x0, variables = NULL, n = 2000, width = 0.75, k = Inf, sampling = c("data", "normal"), class = NULL, seed = NULL) .with_seed(seed, {
  sampling <- match.arg(sampling); f <- .pred_fun(fit, class); v <- .xvars(fit, data, variables); if (!all(vapply(data[v], is.numeric, NA))) stop("numeric variables are required"); s <- vapply(data[v], stats::sd, 0); c0 <- unlist(x0[1, v]); Z <- data[rep(1, n), ]
  D <- vapply(seq_along(v), function(j) if (sampling == "normal" && !all(data[[v[j]]] %in% 0:1)) stats::rnorm(n, 0, width) else (sample(data[[v[j]]], n, TRUE) - c0[j]) / s[j], numeric(n)); D <- rbind(0, D[-1, , drop = FALSE]); colnames(D) <- v; for (j in seq_along(v)) Z[[v[j]]] <- c0[j] + s[j] * D[, j]
  o <- setdiff(names(data), v); for (j in o) Z[[j]] <- x0[[j]][1]; y <- f(Z); w <- exp(-rowSums(D^2) / (width^2 * length(v))); sse <- function(S) { q <- stats::lm.wfit(cbind(1, D[, S, drop = FALSE]), y, w); list(e = sum(w * q$residuals^2), b = q$coefficients) }
  S <- integer(0); while (length(S) < min(k, length(v))) { r <- setdiff(seq_along(v), S); S <- c(S, r[which.min(vapply(r, function(j) sse(c(S, j))$e, 0))]) }; q <- sse(S); m <- sum(w * y) / sum(w); b <- q$b[-1]; names(b) <- v[S]
  list(coefficients = b[order(-abs(b))], intercept = unname(q$b[1]), r2 = 1 - q$e / sum(w * (y - m)^2), prediction = y[1], local = unname(q$b[1]), ess = sum(w)^2 / sum(w^2))
})

#' Influence of training observations, prototypes and criticisms
#'
#' `influence_values()` approximates the change of the coefficients and of the loss of other observations when a training observation is left out of a (ridge-penalized) linear or logistic regression. `prototypes()` selects observations that represent the distribution (greedy minimization of the maximum mean discrepancy) and criticisms, where the prototypes fit worst.
#'
#' @param X Matrix of predictors without intercept.
#' @param y Outcome: numeric, or 0/1 for `family = "binomial"`.
#' @param family `"gaussian"` or `"binomial"`.
#' @param ridge Penalty `ridge / 2 * sum(beta^2)` added to the sum of the losses (not for the intercept).
#' @param Xnew,ynew Observations whose loss is explained.
#' @return `influence_values()`: list with the `coefficients`, the matrix `dbeta` of the approximate changes of the coefficients when an observation is removed, and `dloss`, the approximate change of the total loss of the new observations. `prototypes()`: list with the row numbers `prototypes` and `criticisms`, and the squared discrepancy after every step.
#' @examples
#' d <- sim_screening(300, seed = 1); f <- influence_values(scale(d[1:6]), d$event, "binomial")
#' head(order(-abs(f$dbeta[, 2]))); prototypes(scale(d[1:6]), 3, 2)$prototypes
#' @export
influence_values <- function(X, y, family = c("gaussian", "binomial"), ridge = 0, Xnew = NULL, ynew = NULL) {
  family <- match.arg(family); Z <- cbind(`(Intercept)` = 1, as.matrix(X)); p <- ncol(Z); D <- diag(c(0, rep(ridge, p - 1)), p); mu <- function(e) if (family == "gaussian") e else stats::plogis(e); b <- numeric(p)
  for (i in 1:100) { m <- mu(drop(Z %*% b)); w <- if (family == "gaussian") rep(1, length(y)) else m * (1 - m); H <- crossprod(Z, w * Z) + D; s <- drop(solve(H, crossprod(Z, y - m) - D %*% b)); b <- b + s; if (max(abs(s)) < 1e-10) break }
  m <- mu(drop(Z %*% b)); w <- if (family == "gaussian") rep(1, length(y)) else m * (1 - m); H <- crossprod(Z, w * Z) + D; dB <- -t(solve(H, t(Z * (y - m)))); colnames(dB) <- colnames(Z); names(b) <- colnames(Z); out <- list(coefficients = b, dbeta = dB)
  if (!is.null(Xnew)) { N <- cbind(1, as.matrix(Xnew)); g <- colSums(N * (mu(drop(N %*% b)) - ynew)); out$dloss <- drop(dB %*% g) }; out
}

#' @rdname influence_values
#' @param m Number of prototypes.
#' @param criticisms Number of criticisms.
#' @param gamma Parameter of the Gaussian kernel; default: median heuristic.
#' @export
prototypes <- function(X, m = 5, criticisms = 3, gamma = NULL) {
  D <- as.matrix(stats::dist(X))^2; if (is.null(gamma)) gamma <- 1 / stats::median(D[upper.tri(D)]); K <- exp(-gamma * D); mk <- colMeans(K); k0 <- mean(K); S <- integer(0); h <- NULL
  for (i in seq_len(m)) { s0 <- if (length(S)) colSums(K[S, , drop = FALSE]) else 0; base <- if (length(S)) sum(K[S, S]) else 0; q <- length(S) + 1; v <- (base + 2 * s0 + diag(K)) / q^2 - 2 * (sum(mk[S]) + mk) / q; v[S] <- Inf; j <- which.min(v); S <- c(S, j); h <- c(h, v[j] + k0) }
  w <- abs(mk - colMeans(K[S, , drop = FALSE])); C <- integer(0); for (i in seq_len(criticisms)) { z <- w * if (length(C)) 1 - apply(K[C, , drop = FALSE], 2, max) else 1; z[c(S, C)] <- -Inf; C <- c(C, which.max(z)) }; list(prototypes = unname(S), criticisms = unname(C), mmd2 = unname(h))
}

#' Shapley values of predictions
#'
#' Splits the difference between a prediction and the average prediction into contributions of the variables.
#'
#' Methods: `"auto"` uses `"tree"` for forests and boosting with the marginal value function, `"exact"` for at most 10 variables, and `"permutation"` otherwise;
#' `"exact"` evaluates all subsets (at most 14 variables); `"permutation"` averages the contributions over random orders and their reversals; `"kernel"` solves the weighted least-squares problem for sampled subsets; `"tree"` is exact for [random_forest()], [boosting()] and their learners with the marginal value function and any number of variables (boosting: all methods use the scale of the linear predictor). The value of a subset is the average prediction when the other variables follow their joint distribution in the background data (`"marginal"`) or their conditional distribution given the known variables (`"conditional"`, normal approximation, numeric variables only).
#'
#' @param fit Model or function, see [ale()].
#' @param newdata Observations that are explained.
#' @param background Data frame that represents the population.
#' @param variables Names of the variables.
#' @param method,value See details.
#' @param R Number of orders (`"permutation"`), or of subsets (`"kernel"`).
#' @param draws Number of draws from the conditional distribution.
#' @param class Class whose probability is used.
#' @param seed Random seed.
#' @return Object of class `omniml_shap`: list with the matrix `phi`, the average prediction `base`, the predictions `pred`, the explained values `x` and, for `"permutation"`, the standard errors `se`.
#' @examples
#' d <- sim_screening(500, seed = 1); f <- ml_fit(learner_logistic(), event ~ . - group, d)
#' s <- shap_values(f, d[1:3, ], d[1:50, ]); s; rowSums(s$phi) + s$base - s$pred
#' @export
shap_values <- function(fit, newdata, background, variables = NULL, method = c("auto", "exact", "permutation", "kernel", "tree"), value = c("marginal", "conditional"), R = 100, draws = 200, class = NULL, seed = NULL) .with_seed(seed, {
  method <- match.arg(method); value <- match.arg(value); m <- .tree_model(fit); if (inherits(m, "omniml_boost")) fit <- m; if (method == "auto") method <- if (!is.null(m) && value == "marginal") "tree" else if (length(.xvars(fit, background, variables)) <= 10) "exact" else "permutation"
  if (method == "tree") { if (is.null(m) || value != "marginal") stop("method = \"tree\" needs a forest or boosting model and the marginal value function"); return(.tree_shap(m, newdata, background)) }
  f <- .pred_fun(fit, class); v <- .xvars(fit, background, variables); p <- length(v); n <- nrow(newdata); if (method == "exact" && p > 14) stop("too many variables for the exact calculation"); if (value == "conditional") { if (!all(vapply(background[v], is.numeric, NA))) stop("numeric variables are required"); mu <- colMeans(background[v]); Sg <- stats::cov(background[v]) }
  val <- function(i, S) { # values of the subsets (rows of the logical matrix S) for observation i
    x <- newdata[i, , drop = FALSE]; if (value == "marginal") { b <- nrow(background); Z <- background[rep(seq_len(b), nrow(S)), , drop = FALSE]; for (j in seq_len(p)) { k <- rep(S[, j], each = b); if (any(k)) Z[[v[j]]][k] <- x[[v[j]]] }; return(colMeans(matrix(f(Z), b))) }
    x0 <- unlist(x[v]); W <- E; Z <- background[rep(1, draws * nrow(S)), , drop = FALSE]; M <- matrix(0, draws * nrow(S), p); for (r in seq_len(nrow(S))) { s <- which(S[r, ]); u <- which(!S[r, ]); q <- matrix(x0, draws, p, byrow = TRUE); if (length(u)) { if (length(s)) { B <- Sg[u, s, drop = FALSE] %*% solve(Sg[s, s, drop = FALSE]); m0 <- mu[u] + drop(B %*% (x0[s] - mu[s])); C <- Sg[u, u, drop = FALSE] - B %*% Sg[s, u, drop = FALSE] } else { m0 <- mu[u]; C <- Sg[u, u, drop = FALSE] }; q[, u] <- rep(m0, each = draws) + W[, u, drop = FALSE] %*% chol(C + diag(1e-10, length(u))) }; M[(r - 1) * draws + seq_len(draws), ] <- q }
    for (j in seq_len(p)) Z[[v[j]]] <- M[, j]; colMeans(matrix(f(Z), draws)) }
  E <- if (value == "conditional") { q <- matrix(stats::rnorm(ceiling(draws / 2) * p), ncol = p); rbind(q, -q)[seq_len(draws), , drop = FALSE] }
  phi <- matrix(0, n, p, dimnames = list(NULL, v)); se <- NULL; pred <- f(newdata)
  if (method == "exact") { S <- .subsets(p); W <- .shap_weights(p); base <- NULL; for (i in seq_len(n)) { a <- val(i, S); phi[i, ] <- drop(W %*% a); base <- a[1] } }
  else if (method == "permutation") { se <- phi; for (i in seq_len(n)) { O <- lapply(seq_len(ceiling(R / 2)), function(r) sample.int(p)); L <- do.call(rbind, lapply(O, function(o) { k <- match(seq_len(p), o); rbind(outer(0:p, k, ">="), outer(0:p, p + 1 - k, ">=")) })); u <- !duplicated(L %*% 2^(seq_len(p) - 1)); key <- match(L %*% 2^(seq_len(p) - 1), (L %*% 2^(seq_len(p) - 1))[u]); a <- val(i, L[u, , drop = FALSE])[key]
      A <- array(a, c(p + 1, 2, length(O))); C <- vapply(seq_along(O), function(r) { o <- O[[r]]; z <- numeric(p); z[o] <- diff(A[, 1, r]) / 2; z[rev(o)] <- z[rev(o)] + diff(A[, 2, r]) / 2; z }, numeric(p)); C <- matrix(C, p); phi[i, ] <- rowMeans(C); se[i, ] <- apply(C, 1, stats::sd) / sqrt(ncol(C)); base <- A[1] } }
  else { for (i in seq_len(n)) { s <- seq_len(p - 1); q <- (p - 1) / (s * (p - s)); if (2^p - 2 <= R) { S <- .subsets(p); S <- S[!rowSums(S) %in% c(0, p), , drop = FALSE]; w <- (p - 1) / (choose(p, rowSums(S)) * rowSums(S) * (p - rowSums(S))) } else { k <- if (p == 2) rep(1, ceiling(R / 2)) else sample(s, ceiling(R / 2), TRUE, q); S <- t(vapply(k, function(h) seq_len(p) %in% sample.int(p, h), logical(p))); S <- rbind(S, !S); w <- rep(1, nrow(S)) }
      a <- val(i, rbind(FALSE, TRUE, S)); base <- a[1]; T <- a[2] - a[1]; y <- a[-(1:2)] - base - T * S[, p]; Z <- S[, -p, drop = FALSE] - S[, p]; b <- qr.coef(qr(sqrt(w) * Z, LAPACK = FALSE), sqrt(w) * y); b[is.na(b)] <- 0; phi[i, ] <- c(b, T - sum(b)) } }
  structure(list(phi = phi, base = unname(base), pred = pred, x = newdata[v], se = se, method = method, value = value), class = "omniml_shap")
})
.subsets <- function(p) { S <- vapply(seq_len(p), function(j) (seq_len(2^p) - 1) %/% 2^(j - 1) %% 2 == 1, logical(2^p)); matrix(S, 2^p) }
.shap_weights <- function(p) { S <- .subsets(p); s <- rowSums(S); t(vapply(seq_len(p), function(j) { k <- S[, j]; w <- numeric(2^p); w[k] <- exp(lfactorial(s[k] - 1) + lfactorial(p - s[k]) - lfactorial(p)); w[!k] <- -exp(lfactorial(s[!k]) + lfactorial(p - s[!k] - 1) - lfactorial(p)); w }, numeric(2^p))) }
.tree_model <- function(fit) { if (inherits(fit, "omniml_fit")) fit <- fit$model$model; if (inherits(fit, "omniml_forest") && length(fit$levels) <= 2) return(fit); if (inherits(fit, "omniml_boost") && fit$K == 1) fit }
.tree_shap <- function(m, newdata, background) {
  X <- .ens_new(m, newdata); Z <- .ens_new(m, background); tr <- m$trees; g <- m$group; nm <- names(m$info); gi <- if (is.character(g)) match(g, nm) else as.integer(g); p <- length(nm); n <- nrow(X); nb <- nrow(Z); phi <- matrix(0, n, p, dimnames = list(NULL, nm)); boost <- inherits(m, "omniml_boost"); vc <- if (!boost && length(m$levels) == 2) 2 else 1; root <- if (boost) tr$root[seq_len(m$best)] else tr$root; sc <- if (boost) 1 else 1 / length(root); base <- 0
  fw <- exp(outer(0:30, 0:30, function(a, b) lfactorial(pmax(a - 1, 0)) + lfactorial(b) - lfactorial(a + b))); bw <- t(fw)
  walk <- function(nd, C, V) { j <- tr$var[nd]; if (j == 0) { leaf(tr$value[nd, vc] * sc, C); return(invisible()) }; k <- as.character(gi[j]); l <- X[, j] <= tr$cut[nd]; z <- Z[, j] <= tr$cut[nd]; for (side in 0:1) { D <- C; a <- if (side == 0) l else !l; b <- if (side == 0) z else !z; if (!is.null(D[[k]])) { a <- a & D[[k]]$x; b <- b & D[[k]]$z }; D[[k]] <- list(x = a, z = b); U <- V & outer(a, b, "|"); if (any(U)) walk(tr$left[nd] + side, D, U) } }
  leaf <- function(val, C) { d <- length(C); if (d == 0) { base <<- base + val; return() }; pw <- 2^(seq_len(d) - 1); kx <- kz <- 0; for (i in seq_len(d)) { kx <- kx + C[[i]]$x * pw[i]; kz <- kz + C[[i]]$z * pw[i] }; ux <- unique(kx); tz <- table(kz); uz <- as.numeric(names(tz)); cz <- as.numeric(tz) / nb; bit <- function(u) matrix(outer(u, pw, function(a, b) (a %/% b) %% 2 == 1), length(u)); A <- bit(ux); B <- bit(uz); if (any(k <- rowSums(!B) == 0)) base <<- base + val * sum(cz[k]); P <- matrix(0, length(ux), d)
    for (i in seq_along(ux)) { x <- rep(A[i, ], each = length(uz)); xo <- x & !B; zo <- !x & B; dead <- rowSums(matrix(!x & !B, length(uz))) > 0; xo <- matrix(xo, length(uz)); zo <- matrix(zo, length(uz)); na <- rowSums(xo); no <- rowSums(zo); w <- cz * !dead; P[i, ] <- colSums(xo * w * fw[cbind(na + 1, no + 1)]) - colSums(zo * w * bw[cbind(na + 1, no + 1)]) }
    phi[, as.integer(names(C))] <<- phi[, as.integer(names(C)), drop = FALSE] + val * P[match(kx, ux), , drop = FALSE] }
  all1 <- matrix(TRUE, n, nb); for (r in root) walk(r, list(), all1); pred <- .pred_fun(m)(newdata); if (boost) base <- base + m$init; structure(list(phi = phi, base = unname(base), pred = pred, x = newdata[nm], se = NULL, method = "tree", value = "marginal"), class = "omniml_shap")
}

#' @export
print.omniml_shap <- function(x, digits = 3, ...) { cat("Shapley values (", x$method, ", ", x$value, "), average prediction ", format(x$base, digits = digits), "\n", sep = ""); print(utils::head(round(cbind(x$phi, prediction = x$pred), digits), 10)); invisible(x) }

#' @rdname shap_values
#' @param x Object of `shap_values()`.
#' @param type `"waterfall"` for one observation, `"summary"`: all values, coloured by the value of the variable, `"dependence"`: values of one variable.
#' @param row Number of the observation.
#' @param variable Name of the variable for `"dependence"`.
#' @param color Name of a variable that defines the colour in `"dependence"`.
#' @param ... Graphical parameters.
#' @export
plot.omniml_shap <- function(x, type = c("waterfall", "summary", "dependence"), row = 1, variable = NULL, color = NULL, ...) {
  type <- match.arg(type); cl <- function(v) { v <- as.numeric(v); k <- (rank(v, ties.method = "average") - 0.5) / length(v); grDevices::hcl.colors(100, "Blue-Red 2")[pmin(100, 1 + floor(100 * k))] }
  if (type == "waterfall") {
    f <- x$phi[row, ]; o <- order(abs(f)); f <- f[o]; e <- x$base + cumsum(f); s <- c(x$base, e[-length(e)]); lb <- paste0(names(f), " = ", vapply(x$x[row, names(f), drop = FALSE], function(v) format(v, digits = 3), "")); i <- seq_along(f); old <- par(mar = c(4, max(6, 0.55 * max(nchar(lb))), 1, 1)); on.exit(par(old)); a <- .arg(list(...), list(xlab = .lab("prediction"), ylab = "", xlim = grDevices::extendrange(c(s, e), f = 0.15), ylim = c(0.4, length(f) + 0.8)))
    do.call(plot, c(list(NA, yaxt = "n"), a)); graphics::rect(s, i - 0.32, e, i + 0.32, col = ifelse(f > 0, .pal[2], .pal[1]), border = NA); segments(e[-length(e)], i[-length(i)] + 0.32, e[-length(e)], i[-1] - 0.32, col = "gray60"); axis(2, i, lb, las = 1, cex.axis = 0.85); abline(v = c(x$base, x$pred[row]), lty = c(2, 3)); graphics::text(pmax(s, e), i, formatC(f, format = "f", digits = 3, flag = "+"), pos = 4, cex = 0.75)
  } else if (type == "summary") {
    o <- order(colMeans(abs(x$phi))); p <- length(o); old <- par(mar = c(4, 0.6 * max(nchar(colnames(x$phi))) + 1.5, 1, 1)); on.exit(par(old)); a <- .arg(list(...), list(xlab = "SHAP", ylab = "", xlim = range(x$phi), ylim = c(0.5, p + 0.5), cex = 0.6, pch = 16)); do.call(plot, c(list(NA, yaxt = "n"), a)); abline(v = 0, col = "gray60"); axis(2, seq_len(p), colnames(x$phi)[o], las = 1)
    for (k in seq_len(p)) { v <- x$phi[, o[k]]; j <- ((seq_along(v) * 0.618) %% 1 - 0.5) * 0.6; graphics::points(v, k + j, pch = a$pch, cex = a$cex, col = cl(x$x[[colnames(x$phi)[o[k]]]])) }
  } else { if (is.null(variable)) stop("'variable' is required"); a <- .arg(list(...), list(xlab = variable, ylab = paste("SHAP", variable), pch = 16, cex = 0.7, col = if (is.null(color)) .pal[1] else cl(x$x[[color]]))); do.call(plot, c(list(x$x[[variable]], x$phi[, variable]), a)); abline(h = 0, lty = 3) }
  invisible(x)
}

#' @rdname shap_values
#' @export
shap_interaction <- function(fit, newdata, background, variables = NULL, class = NULL) {
  m <- .tree_model(fit); if (inherits(m, "omniml_boost")) fit <- m; f <- .pred_fun(fit, class); v <- .xvars(fit, background, variables); p <- length(v); if (p > 12) stop("too many variables"); if (nrow(newdata) != 1) stop("one observation is required"); S <- .subsets(p); b <- nrow(background); Z <- background[rep(seq_len(b), nrow(S)), , drop = FALSE]; for (j in seq_len(p)) { k <- rep(S[, j], each = b); Z[[v[j]]][k] <- newdata[[v[j]]] }; a <- colMeans(matrix(f(Z), b)); id <- S %*% 2^(seq_len(p) - 1); phi <- drop(.shap_weights(p) %*% a); M <- matrix(0, p, p, dimnames = list(v, v))
  if (p > 1) for (j in seq_len(p - 1)) for (k in (j + 1):p) { r <- which(!S[, j] & !S[, k]); s <- rowSums(S[r, , drop = FALSE]); w <- exp(lfactorial(s) + lfactorial(p - s - 2) - lfactorial(p - 1)) / 2; M[j, k] <- M[k, j] <- sum(w * (a[r + 2^(j - 1) + 2^(k - 1)] - a[r + 2^(j - 1)] - a[r + 2^(k - 1)] + a[r])) }
  diag(M) <- phi - rowSums(M); M
}

#' Counterfactual explanations
#'
#' Finds changes of an observation that move the prediction to the other side of a threshold. All combinations of at most `max_vars` variables are searched on a grid of observed values; the cost is the sum of the changes divided by the median absolute deviations.
#'
#' @param fit Model or function, see [ale()].
#' @param data Data frame that defines the possible values and the scales.
#' @param x0 Data frame with one row.
#' @param target Threshold for the prediction.
#' @param side `"below"` or `"above"`: wanted side of the threshold.
#' @param variables Names of the variables that may change.
#' @param direction Named vector with 1 (may only increase) or -1 (may only decrease).
#' @param max_vars Largest number of changed variables.
#' @param grid Number of values per variable.
#' @param k Number of counterfactuals; they change different sets of variables.
#' @param plausible Weight of the distance to the nearest observations, which are measured in the space of all numeric variables.
#' @param class Class whose probability is used.
#' @return Data frame with the counterfactuals: the values of the variables, the `prediction`, the `cost`, the number of changes `changed`, the distance to the nearest neighbours `neighbour` and the text `change`.
#' @examples
#' d <- sim_screening(1000, seed = 1); f <- ml_fit(learner_logistic(), event ~ . - group, d)
#' i <- which.max(predict(f, d)); v <- c("sbp", "hba1c", "bmi", "activity", "smoke")
#' counterfactual(f, d, d[i, ], 0.4, "below", v, max_vars = 2, k = 2)$change
#' @export
counterfactual <- function(fit, data, x0, target = 0.5, side = c("below", "above"), variables = NULL, direction = NULL, max_vars = 2, grid = 15, k = 1, plausible = 0, class = NULL) {
  side <- match.arg(side); f <- .pred_fun(fit, class); v <- .xvars(fit, data, variables); x0 <- x0[1, , drop = FALSE]; if (!all(vapply(data[v], is.numeric, NA))) stop("numeric variables are required"); md <- vapply(data[v], function(x) { s <- stats::mad(x); if (s > 0) s else if (stats::sd(x) > 0) stats::sd(x) else 1 }, 0)
  G <- lapply(v, function(j) { u <- unique(data[[j]]); g <- if (length(u) <= grid) sort(u) else unique(as.numeric(stats::quantile(data[[j]], seq(0.01, 0.99, length.out = grid), type = 1))); s <- if (j %in% names(direction)) direction[[j]] else 0; g <- g[if (s > 0) g > x0[[j]] else if (s < 0) g < x0[[j]] else g != x0[[j]]]; g }); names(G) <- v
  num <- names(data)[vapply(data, is.numeric, NA)]; num <- intersect(num, if (is.function(fit) || is.null(fit$formula)) num else .pred_vars(fit, data)); sdv <- vapply(data[num], stats::sd, 0); ref <- t(t(as.matrix(data[num])) / sdv); if (nrow(ref) > 2000) ref <- ref[round(seq(1, nrow(ref), length.out = 2000)), ]
  near <- function(Z) { A <- t(t(as.matrix(Z[num])) / sdv); D <- outer(rowSums(A^2), rowSums(ref^2), "+") - 2 * A %*% t(ref); apply(D, 1, function(d) mean(sqrt(pmax(sort(d, partial = 5)[1:5], 0)))) }; out <- NULL
  ok <- v[lengths(G) > 0]; for (h in seq_len(min(max_vars, length(ok)))) for (S in utils::combn(ok, h, simplify = FALSE)) { E <- expand.grid(G[S]); Z <- x0[rep(1, nrow(E)), , drop = FALSE]; Z[S] <- E; p <- f(Z); i <- which(if (side == "below") p < target else p > target); if (!length(i)) next; cost <- rowSums(abs(t((t(as.matrix(E[i, , drop = FALSE])) - unlist(x0[S])) / md[S]))); if (plausible > 0) { o <- order(cost)[seq_len(min(200, length(cost)))]; i <- i[o]; nb <- near(Z[i, , drop = FALSE]); b <- which.min(cost[o] + plausible * nb); cost <- cost[o] } else b <- which.min(cost)
    z <- Z[i[b], , drop = FALSE]; out <- rbind(out, data.frame(z[v], prediction = p[i[b]], cost = cost[b], changed = h, neighbour = near(z), change = paste0(S, ": ", vapply(S, function(j) format(x0[[j]]), ""), " -> ", vapply(S, function(j) format(z[[j]]), ""), collapse = ", "))) }
  if (is.null(out)) stop("no counterfactual was found; allow more variables"); out <- out[order(out$cost + plausible * out$neighbour), ]; keep <- 1; sets <- lapply(strsplit(out$change, ", "), function(s) sub(":.*", "", s)); for (i in seq_len(nrow(out))[-1]) { if (length(keep) >= k) break; if (!any(vapply(keep, function(j) all(sets[[j]] %in% sets[[i]]), NA))) keep <- c(keep, i) }; out <- out[keep, ]; rownames(out) <- NULL; out
}
