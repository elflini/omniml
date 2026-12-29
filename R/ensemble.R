# ---- bagging of any learner -----------------------------------------------------------

#' Bagging of a learner
#'
#' Fits a learner to bootstrap samples (or subsamples) and averages the predictions.
#'
#' @param learner A learner, see [ml_learner()].
#' @param formula,data Model formula and data frame.
#' @param B Number of samples.
#' @param replace,sample_frac Sampling with replacement and relative sample size.
#' @param seed Random seed.
#' @param object,x A fitted object.
#' @param newdata Data frame with the predictors; `NULL`: out-of-bag predictions.
#' @param type `"response"` (average) or `"members"` (matrix with the predictions of the single models).
#' @param ... Not used.
#' @return Object of class `omniml_bagging` with the list `fits`, the matrix `inbag` and
#'   the out-of-bag predictions `oob`.
#' @examples
#' b <- bagging(learner_tree(cp = 0), sbp ~ ., sim_bp(200), B = 20, seed = 1)
#' head(predict(b, sim_bp(200)))
#' @export
bagging <- function(learner, formula, data, B = 50, replace = TRUE, sample_frac = if (replace) 1 else 0.632, seed = NULL) .with_seed(seed, {
  n <- nrow(data); m <- max(1, round(sample_frac * n)); I <- vapply(seq_len(B), function(b) tabulate(sample.int(n, m, replace), n), integer(n))
  fits <- lapply(seq_len(B), function(b) ml_fit(learner, formula, data[rep(seq_len(n), I[, b]), , drop = FALSE])); P <- lapply(fits, predict, data); K <- if (is.matrix(P[[1]])) ncol(P[[1]]) else 1
  A <- array(unlist(P), c(n, K, B)); O <- I == 0L; k <- rowSums(O); oob <- vapply(seq_len(K), function(j) rowSums(matrix(A[, j, ], n) * O) / ifelse(k > 0, k, NA), numeric(n)); if (K > 1) colnames(oob) <- colnames(P[[1]])
  structure(list(fits = fits, inbag = I, oob = oob, learner = learner, formula = formula), class = "omniml_bagging") })

#' @rdname bagging
#' @export
predict.omniml_bagging <- function(object, newdata = NULL, type = c("response", "members"), ...) { type <- match.arg(type); if (is.null(newdata)) return(object$oob); P <- lapply(object$fits, predict, newdata); if (type == "members") { if (is.matrix(P[[1]])) stop("not available for more than two classes"); return(matrix(unlist(P), nrow(newdata))) }; p <- Reduce(`+`, P) / length(P); if (is.matrix(p)) p else unname(p) }

#' @rdname bagging
#' @export
print.omniml_bagging <- function(x, ...) { cat("Bagging:", length(x$fits), "x", .learner_label(x$learner), "\n"); invisible(x) }

#' @rdname bagging
#' @export
learner_bagging <- function(learner, B = 50, ...) { a <- list(...); ml_learner(paste("bagged", learner$name), function(formula, data) do.call(bagging, c(list(learner, formula, data, B = B), a)), function(object, newdata) predict(object, newdata), params = list(B = B)) }

# ---- combination of predictions -------------------------------------------------------

#' Combination of the predictions of several models
#'
#' `combine_weights()` estimates the weights of a linear combination, `pool_prob()` averages
#' probabilities linearly or on the log scale, `greedy_ensemble()` adds models one after
#' the other with replacement, `ambiguity()` decomposes the squared error of an average into the
#' average error of the members minus their diversity.
#'
#' Constraints of the weights: `"convex"` (non-negative with sum one), `"nonneg"`,
#' `"linear"` (intercept and unrestricted weights), `"logit"` (logistic regression on the logits)
#' and `"equal"`. For a binary outcome with `loss = "logloss"`, convex weights maximise the
#' likelihood of the mixture by the EM algorithm; otherwise the squared error is minimised.
#' With `lambda > 0` the convex weights minimise
#' `sum((y - Z a)^2) + lambda * t(a) C a`, where `C` is the matrix `similarity`
#' (default: mean products of the errors of two members).
#'
#' @param Z Matrix of predictions, one column per model.
#' @param y Outcome (0/1 for probabilities).
#' @param type Constraint of the weights.
#' @param loss `"squared"` or `"logloss"`.
#' @param lambda,similarity Diversity penalty.
#' @param P List of vectors of probabilities or of matrices with one column per class.
#' @param weights Weights of the models; default: equal weights.
#' @param metric Name of a metric or a function `(y, p)`.
#' @param steps Number of steps.
#' @param maximize Is a larger value of a metric function better?
#' @return `combine_weights()`: named vector; `pool_prob()`: probabilities in the format of the
#'   members; `greedy_ensemble()`: list with `weights`, the `path` of the metric and the
#'   `order` of the selected models; `ambiguity()`: vector with `ensemble`, `members` and `ambiguity`.
#' @examples
#' set.seed(1); y <- rnorm(200); Z <- cbind(a = y + rnorm(200), b = y + rnorm(200), c = y + rnorm(200, sd = 3))
#' combine_weights(Z, y)
#' ambiguity(Z, y)
#' greedy_ensemble(Z, y, "mse", 10)$weights
#' @export
combine_weights <- function(Z, y, type = c("convex", "nonneg", "linear", "logit", "equal"), loss = c("squared", "logloss"), lambda = 0, similarity = NULL) {
  type <- match.arg(type); loss <- match.arg(loss); Z <- as.matrix(Z); if (is.null(colnames(Z))) colnames(Z) <- paste0("m", seq_len(ncol(Z))); M <- ncol(Z); nm <- colnames(Z)
  if (is.factor(y) || is.logical(y) || is.character(y)) y <- .y01(y); if (length(y) != nrow(Z)) stop("'y' and 'Z' have different sizes"); if (anyNA(Z)) stop("missing predictions")
  if (type == "equal") return(setNames(rep(1 / M, M), nm))
  if (type == "linear") { b <- stats::lm.fit(cbind("(Intercept)" = 1, Z), y)$coefficients; b[is.na(b)] <- 0; return(b) }
  if (type == "logit") { if (!all(y %in% 0:1)) stop("a binary outcome is required"); L <- qlogis(pmin(pmax(Z, 1e-6), 1 - 1e-6)); b <- suppressWarnings(glm.fit(cbind("(Intercept)" = 1, L), y, family = binomial()))$coefficients; b[is.na(b)] <- 0; return(b) }
  if (type == "nonneg") return(setNames(.nnls(Z, y)$x, nm))
  if (loss == "logloss") { if (!all(y %in% 0:1)) stop("a binary outcome is required"); P <- y * Z + (1 - y) * (1 - Z); a <- rep(1 / M, M); P <- pmax(P, 1e-15); old <- -Inf
    for (it in seq_len(20000)) { q <- drop(P %*% a); a <- a * colMeans(P / q); l <- mean(log(q)); if (l - old < 1e-12) break; old <- l }; return(setNames(a / sum(a), nm)) }
  A <- crossprod(Z); b <- drop(crossprod(Z, y)); if (lambda > 0) { E <- Z - y; if (is.null(similarity)) similarity <- crossprod(E) / nrow(Z); A <- A + lambda * similarity }
  setNames(.simplex_qp(A, b), nm)
}

# minimise a'Aa / 2 - b'a over the simplex: active set method
.simplex_qp <- function(A, b, tol = 1e-9) { M <- length(b); s <- max(abs(A)); A <- A / s + diag(1e-10, M); b <- b / s; obj <- diag(A) / 2 - b; a <- numeric(M); a[which.min(obj)] <- 1; P <- a > 0
  for (it in seq_len(50 * M)) { g <- drop(A %*% a) - b; nu <- min(g[P]); j <- which(!P & g < nu - tol); if (!length(j)) { if (it > 1) break }; if (length(j)) P[j[which.min(g[j])]] <- TRUE
    repeat { k <- which(P); z <- numeric(M); K <- rbind(cbind(A[k, k, drop = FALSE], 1), c(rep(1, length(k)), 0)); z[k] <- solve(K, c(b[k], 1))[seq_along(k)]
      if (all(z[k] > 1e-12)) { a <- z; break }; q <- k[z[k] <= 1e-12]; t <- min(a[q] / pmax(a[q] - z[q], 1e-300)); a <- a + t * (z - a); a[a < 1e-12] <- 0; d <- P & a == 0; if (!any(d)) break; P <- P & a > 0 } }
  a / sum(a) }

#' @rdname combine_weights
#' @export
pool_prob <- function(P, weights = NULL, type = c("linear", "log")) { type <- match.arg(type); if (is.matrix(P)) P <- lapply(seq_len(ncol(P)), function(j) P[, j]); M <- length(P); if (is.null(weights)) weights <- rep(1 / M, M); if (length(weights) != M) stop("one weight per model is required")
  if (type == "linear") return(Reduce(`+`, Map(`*`, P, weights))); if (!is.matrix(P[[1]])) return(plogis(Reduce(`+`, Map(function(p, w) w * qlogis(p), P, weights))))
  L <- Reduce(`+`, Map(function(p, w) w * log(p), P, weights)); .softmax(L) }

#' @rdname combine_weights
#' @export
greedy_ensemble <- function(Z, y, metric = "mse", steps = 50, maximize = FALSE) { Z <- as.matrix(Z); if (is.null(colnames(Z))) colnames(Z) <- paste0("m", seq_len(ncol(Z))); m <- .metric(metric, maximize); s <- if (m$max) -1 else 1; F <- numeric(nrow(Z)); o <- integer(steps); v <- numeric(steps)
  for (t in seq_len(steps)) { r <- vapply(seq_len(ncol(Z)), function(j) s * m$f(y, ((t - 1) * F + Z[, j]) / t), 0); o[t] <- which.min(r); v[t] <- s * min(r); F <- ((t - 1) * F + Z[, o[t]]) / t }
  k <- which.min(s * v); w <- tabulate(o[seq_len(k)], ncol(Z)) / k; list(weights = setNames(w, colnames(Z)), path = v, order = colnames(Z)[o], best = k) }

#' @rdname combine_weights
#' @export
ambiguity <- function(Z, y, weights = NULL) { Z <- as.matrix(Z); if (is.null(weights)) weights <- rep(1 / ncol(Z), ncol(Z)); if (abs(sum(weights) - 1) > 1e-8) stop("the weights must sum to one"); F <- drop(Z %*% weights); c(ensemble = mean((y - F)^2), members = sum(weights * colMeans((y - Z)^2)), ambiguity = sum(weights * colMeans((Z - F)^2))) }

#' Diversity of classifiers
#'
#' @param pred Matrix or data frame of predicted classes, one column per classifier.
#' @param y Observed classes.
#' @return List of class `omniml_diversity` with the data frame `pairs` (number of
#'   observations classified correctly by both, `n11`, only the first, `n10`, only the second, `n01`,
#'   and neither, `n00`; disagreement, double fault, Q statistic, correlation) and the vector
#'   `overall` with the averages over the pairs, the Kohavi-Wolpert variance `kw`, the `entropy` measure, the
#'   average error of the members and the error of the majority vote.
#' @examples
#' set.seed(1); y <- rbinom(100, 1, 0.5); p <- sapply(1:3, function(i) ifelse(runif(100) < 0.7, y, 1 - y))
#' diversity(p, y)
#' @export
diversity <- function(pred, y) { P <- vapply(as.data.frame(pred, stringsAsFactors = FALSE), as.character, character(length(y))); C <- P == as.character(y); M <- ncol(C); n <- nrow(C); if (M < 2) stop("at least two classifiers are required"); if (is.null(colnames(C))) colnames(C) <- paste0("h", seq_len(M))
  k <- utils::combn(M, 2); D <- C * 1; n11 <- crossprod(D)[t(k)]; n00 <- crossprod(1 - D)[t(k)]; n10 <- crossprod(D, 1 - D)[t(k)]; n01 <- crossprod(1 - D, D)[t(k)]; num <- n11 * n00 - n10 * n01
  pr <- data.frame(a = colnames(C)[k[1, ]], b = colnames(C)[k[2, ]], n11, n10, n01, n00, disagreement = (n10 + n01) / n, double_fault = n00 / n, Q = num / (n11 * n00 + n10 * n01), rho = num / sqrt((n11 + n10) * (n01 + n00) * (n11 + n01) * (n10 + n00)))
  l <- rowSums(D); lv <- unique(c(P)); V <- vapply(lv, function(u) rowSums(P == u), numeric(n)); vote <- lv[max.col(matrix(V, n), "first")]
  structure(list(pairs = pr, overall = c(colMeans(pr[7:10], na.rm = TRUE), kw = sum(l * (M - l)) / (n * M^2), entropy = mean(pmin(l, M - l)) / (M - ceiling(M / 2)), member_error = 1 - mean(D), vote_error = mean(vote != as.character(y)))), class = "omniml_diversity") }

#' @rdname diversity
#' @param x Object returned by the function.
#' @param digits Number of digits.
#' @param ... Not used.
#' @export
print.omniml_diversity <- function(x, digits = 3, ...) { print(round(x$overall, digits)); invisible(x) }

# ---- stacking -------------------------------------------------------------------------

#' Stacking and super learner
#'
#' Combines the predictions of several learners with weights that are estimated from out-of-fold
#' predictions. All learners are then fitted again to the complete data.
#'
#' @param learners Named list of learners for a numeric or binary outcome.
#' @param formula,data Model formula and data frame.
#' @param folds Number of folds, a resampling object from [rs_cv()] without repeats, or, for blending, a
#'   proportion below one that is set aside for the weights.
#' @param combine Type of the weights, see [combine_weights()], or `"best"` for the learner with the smallest
#'   cross-validated loss.
#' @param loss `"auto"` (log loss for a binary outcome), `"squared"` or `"logloss"`.
#' @param refit Fit the learners again to all data? For blending only.
#' @param seed Random seed.
#' @param object,x A fitted object.
#' @param newdata Data frame with the predictors.
#' @param type `"response"` or `"members"` (matrix with the predictions of the learners).
#' @param digits Number of digits printed.
#' @param ... Not used.
#' @return Object of class `omniml_stack` with `weights`, the out-of-fold predictions `oof` and the
#'   cross-validated `risk` of the learners and of the combination. The risk of the combination
#'   is computed with weights estimated from the same predictions and is slightly optimistic.
#' @examples
#' d <- sim_patients(400, noise = 3, seed = 1)
#' s <- stacking(list(logistic = learner_logistic(), tree = learner_tree(), nb = learner_nb()),
#'   event5y ~ ., d, seed = 1); s
#' @export
stacking <- function(learners, formula, data, folds = 5, combine = c("convex", "nonneg", "linear", "logit", "equal", "best"), loss = c("auto", "squared", "logloss"), refit = TRUE, seed = NULL) .with_seed(seed, {
  combine <- match.arg(combine); loss <- match.arg(loss); if (is.null(names(learners))) names(learners) <- vapply(learners, .learner_label, ""); y0 <- .outcome(formula, data); if (anyNA(y0)) stop("missing values in the outcome"); bin <- .is_class(y0); y <- if (bin) .y01(y0) else as.numeric(y0); if (loss == "auto") loss <- if (bin) "logloss" else "squared"
  n <- nrow(data); hold <- is.numeric(folds) && folds < 1
  if (inherits(folds, "omniml_resample") || is.list(folds)) { te <- folds$test; if (length(unlist(te)) != n || anyDuplicated(unlist(te))) stop("every observation must be tested exactly once") } else if (hold) te <- list(sort(if (bin) unlist(lapply(split(seq_len(n), y), function(i) .resample_vec(i, round(folds * length(i))))) else sample.int(n, round(folds * n)))) else te <- unname(split(seq_len(n), .fold_id(n, folds, if (bin) y)))
  Z <- matrix(NA_real_, n, length(learners), dimnames = list(NULL, names(learners))); fits <- NULL
  for (i in te) { fits <- lapply(learners, ml_fit, formula, data[-i, , drop = FALSE]); Z[i, ] <- vapply(fits, function(f) as.numeric(predict(f, data[i, , drop = FALSE])), numeric(length(i))) }
  if (anyNA(Z[unlist(te), ])) stop("missing out-of-fold predictions: impute the missing predictor values first, see step_impute()")
  u <- sort(unlist(te)); L <- function(p) if (loss == "logloss") .logloss(y[u], p) else mean((y[u] - p)^2); rk <- apply(Z[u, , drop = FALSE], 2, L)
  w <- if (combine == "best") setNames((seq_along(rk) == which.min(rk)) * 1, names(rk)) else combine_weights(Z[u, , drop = FALSE], y[u], combine, loss)
  if (!hold || refit) fits <- lapply(learners, ml_fit, formula, data)
  out <- structure(list(fits = fits, weights = w, oof = Z, y = y, combine = combine, loss = loss, formula = formula), class = "omniml_stack"); out$risk <- c(rk, combination = L(.stack_apply(out, Z[u, , drop = FALSE]))); out })
.stack_apply <- function(s, Z) { w <- s$weights; if (s$combine == "logit") return(plogis(drop(cbind(1, qlogis(pmin(pmax(Z, 1e-6), 1 - 1e-6))) %*% w))); p <- if (s$combine == "linear") drop(cbind(1, Z) %*% w) else drop(Z %*% w); if (all(s$y %in% 0:1)) pmin(pmax(p, 0), 1) else p }

#' @rdname stacking
#' @export
predict.omniml_stack <- function(object, newdata, type = c("response", "members"), ...) { type <- match.arg(type); Z <- matrix(vapply(object$fits, function(f) as.numeric(predict(f, newdata)), numeric(nrow(newdata))), nrow(newdata), dimnames = list(NULL, names(object$fits))); if (type == "members") Z else .stack_apply(object, Z) }

#' @rdname stacking
#' @export
print.omniml_stack <- function(x, digits = 3, ...) { cat("Stacking (", x$combine, ", ", x$loss, " loss)\n", sep = ""); k <- names(x$fits); print(round(rbind(risk = x$risk, weight = c(x$weights[k], NA)), digits)); if ("(Intercept)" %in% names(x$weights)) cat("Intercept:", signif(x$weights[["(Intercept)"]], digits), "\n"); invisible(x) }

#' @rdname stacking
#' @export
learner_stack <- function(learners, combine = "convex", folds = 5, seed = 1) ml_learner("stacking", function(formula, data) stacking(learners, formula, data, folds, combine, seed = seed), function(object, newdata) predict(object, newdata), params = list(combine = combine))

#' Dynamic selection of ensemble members
#'
#' For every new observation the members are weighted by their accuracy among the `k` nearest
#' observations of the validation data.
#'
#' @param fits Named list of objects returned by [ml_fit()] for a binary outcome.
#' @param valid Validation data that were not used to fit the members.
#' @param k Number of neighbours.
#' @param select Number of members with the highest local accuracy that vote; ties are included.
#' @param object A fitted object.
#' @param newdata Data frame with the predictors.
#' @param type `"response"` (probability: average of the selected members) or `"competence"` (matrix of the local accuracies).
#' @param ... Not used.
#' @return Object of class `omniml_dynamic`.
#' @examples
#' d <- sim_moons(300, 0.25, seed = 1); f <- y ~ x1 + x2
#' m <- list(lda = ml_fit(learner_lda(), f, d[1:200, ]), nb = ml_fit(learner_nb(), f, d[1:200, ]))
#' head(predict(dynamic_ensemble(m, d[201:300, ]), d))
#' @export
dynamic_ensemble <- function(fits, valid, k = 15, select = 1) { f <- fits[[1]]$formula; y <- .y01(.outcome(f, valid)); d <- .ens_data(f, valid); s <- .center_scale(d$X, TRUE); C <- vapply(fits, function(m) ((predict(m, valid) > 0.5) == (y == 1)) * 1, numeric(length(y)))
  structure(list(fits = fits, X = sweep(sweep(d$X, 2, s$center), 2, s$scale, "/"), x_scale = s, correct = C, k = min(k, length(y)), select = select, info = d$info, terms = d$terms), class = "omniml_dynamic") }

#' @rdname dynamic_ensemble
#' @export
predict.omniml_dynamic <- function(object, newdata, type = c("response", "competence"), ...) { type <- match.arg(type); X <- .ens_new(object, newdata); X <- sweep(sweep(X, 2, object$x_scale$center), 2, object$x_scale$scale, "/"); D <- .sqdist(X, object$X)
  Q <- t(apply(D, 1, function(d) colMeans(object$correct[order(d)[seq_len(object$k)], , drop = FALSE]))); Q <- matrix(Q, nrow(X), dimnames = list(NULL, names(object$fits))); if (type == "competence") return(Q)
  P <- vapply(object$fits, function(m) as.numeric(predict(m, newdata)), numeric(nrow(X))); P <- matrix(P, nrow(X)); th <- apply(Q, 1, function(q) sort(q, decreasing = TRUE)[object$select]); W <- (Q >= th - 1e-12) * 1; rowSums(W * P) / rowSums(W) }

# ---- model averaging, mixture of experts, negative correlation learning ---------------

#' Bayesian model averaging of linear and logistic regressions
#'
#' Averages the models with all subsets of the predictors. The marginal likelihoods are
#' approximated by `exp(-BIC / 2)`.
#'
#' @param formula,data Model formula and data frame with at most 15 columns of predictors.
#' @param family `"gaussian"` or `"binomial"`.
#' @param prior_inclusion Prior probability that a variable belongs to the model.
#' @param object,x A fitted object.
#' @param newdata Data frame with the predictors.
#' @param type `"response"` or `"se"` (standard deviation between and within the models of the mean, numeric outcome).
#' @param digits Number of digits printed.
#' @param ... Not used.
#' @return Object of class `omniml_bma` with the data frame `models` (posterior probabilities) and the vectors
#'   `inclusion` (posterior inclusion probabilities) and `coefficients` (averages).
#' @examples
#' b <- bma(sbp ~ ., sim_bp(200)); b
#' @export
bma <- function(formula, data, family = c("gaussian", "binomial"), prior_inclusion = 0.5) { family <- match.arg(family); d <- .xy(formula, data); X <- d$X; p <- ncol(X); if (p > 15) stop("at most 15 columns are supported"); n <- nrow(X); y <- if (family == "binomial") .y01(d$y) else as.numeric(d$y)
  G <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), p))); dimnames(G) <- list(NULL, colnames(X)); B <- matrix(0, nrow(G), p + 1, dimnames = list(NULL, c("(Intercept)", colnames(X)))); bic <- numeric(nrow(G)); V <- vector("list", nrow(G))
  for (i in seq_len(nrow(G))) { Z <- cbind(1, X[, G[i, ], drop = FALSE]); k <- c(TRUE, G[i, ]); if (family == "gaussian") { q <- stats::lm.fit(Z, y); b <- q$coefficients; s2 <- sum(q$residuals^2); bic[i] <- n * log(s2 / n) + ncol(Z) * log(n); V[[i]] <- chol2inv(chol(crossprod(Z))) * s2 / (n - ncol(Z)) } else { q <- glm.fit(Z, y, family = binomial()); b <- q$coefficients; bic[i] <- q$deviance + ncol(Z) * log(n) }; b[is.na(b)] <- 0; B[i, k] <- b }
  s <- rowSums(G); l <- -bic / 2 + s * log(prior_inclusion) + (p - s) * log(1 - prior_inclusion); w <- exp(l - max(l)); w <- w / sum(w); o <- order(-w); lab <- apply(G, 1, function(g) if (any(g)) paste(colnames(X)[g], collapse = " + ") else "1")
  structure(c(list(models = data.frame(model = lab[o], bic = bic[o], prob = w[o]), inclusion = colSums(G * w), coefficients = colSums(B * w), beta = B[o, , drop = FALSE], include = G[o, , drop = FALSE], vcov = V[o], family = family), d[c("terms", "xlev")]), class = "omniml_bma") }

#' @rdname bma
#' @export
predict.omniml_bma <- function(object, newdata, type = c("response", "se"), ...) { type <- match.arg(type); X <- cbind(1, .newx(object, newdata)); E <- X %*% t(object$beta); w <- object$models$prob; if (object$family == "binomial") E <- plogis(E); m <- drop(E %*% w); if (type == "response") return(unname(m)); if (object$family == "binomial") stop("standard errors are available for a numeric outcome")
  k <- which(w > 1e-6); v <- Reduce(`+`, lapply(k, function(i) { Z <- X[, c(TRUE, object$include[i, ]), drop = FALSE]; w[i] * (rowSums((Z %*% object$vcov[[i]]) * Z) + (E[, i] - m)^2) })); unname(sqrt(v)) }

#' @rdname bma
#' @export
print.omniml_bma <- function(x, digits = 3, ...) { cat("Bayesian model averaging of ", nrow(x$models), " models\n", sep = ""); m <- head(x$models, 5); m$bic <- round(m$bic, 1); m$prob <- round(m$prob, digits); print(m, row.names = FALSE); cat("Inclusion probabilities:\n"); print(round(x$inclusion, digits)); invisible(x) }

#' Mixture of experts
#'
#' Linear regressions whose weights depend on the predictors through a multinomial
#' logistic gate, fitted by the EM algorithm.
#'
#' @param formula,data Model formula and data frame, numeric outcome.
#' @param experts Number of experts.
#' @param gate One-sided formula of the gate; default: the predictors of `formula`.
#' @param nstart Number of random starts.
#' @param maxit,tol Largest number of iterations and tolerance of the log-likelihood per observation.
#' @param seed Random seed.
#' @param object,x A fitted object.
#' @param newdata Data frame with the predictors.
#' @param type `"response"` (mean), `"gate"` (weights of the experts) or `"experts"` (means of the experts).
#' @param digits Number of digits printed.
#' @param ... Not used.
#' @return Object of class `omniml_moe` with the coefficients `beta` of the experts, `sigma`, the
#'   coefficients `gamma` of the gate, `loglik` and its `history`.
#' @examples
#' set.seed(1); x <- runif(200, -3, 3); d <- data.frame(x, y = ifelse(x < 0, -x, 2 * x) + rnorm(200, 0, 0.3))
#' m <- mixture_experts(y ~ x, d, 2, seed = 1); m$beta
#' @export
mixture_experts <- function(formula, data, experts = 2, gate = NULL, nstart = 5, maxit = 500, tol = 1e-8, seed = NULL) .with_seed(seed, {
  d <- .xy(formula, data); y <- as.numeric(d$y); X <- cbind("(Intercept)" = 1, d$X); g <- if (is.null(gate)) d else .xy(stats::update(formula, gate), data); s <- .center_scale(g$X, TRUE); W <- cbind("(Intercept)" = 1, sweep(sweep(g$X, 2, s$center), 2, s$scale, "/")); n <- length(y); K <- experts; best <- NULL
  gate_step <- function(R, G) { for (it in 1:20) { P <- .softmax(cbind(0, W %*% G)); q <- ncol(W); gr <- as.vector(crossprod(W, (R - P)[, -1, drop = FALSE])) - 1e-6 * as.vector(G); H <- matrix(0, q * (K - 1), q * (K - 1)); for (a in seq_len(K - 1)) for (b in seq_len(K - 1)) H[(a - 1) * q + 1:q, (b - 1) * q + 1:q] <- crossprod(W * (P[, a + 1] * ((a == b) - P[, b + 1])), W)
      f <- function(G) { E <- cbind(0, W %*% G); m <- apply(E, 1, max); sum(R * E) - sum(m + log(rowSums(exp(E - m)))) - 5e-7 * sum(G^2) }; st <- solve(H + diag(1e-6, nrow(H)), gr); t <- 1; f0 <- f(G); while (f(G + t * matrix(st, q)) < f0 - 1e-12 && t > 1e-8) t <- t / 2; G <- G + t * matrix(st, q); if (sum(gr * st) < 1e-10) break }; G }
  for (r in seq_len(nstart)) { c0 <- W[sample.int(n, K), -1, drop = FALSE]; D <- .sqdist(W[, -1, drop = FALSE], c0); R <- 0.9 * outer(max.col(-D), seq_len(K), "==") + 0.1 / K; G <- matrix(0, ncol(W), K - 1); h <- numeric(0)
    for (it in seq_len(maxit)) { B <- vapply(seq_len(K), function(k) { q <- stats::lm.wfit(X, y, R[, k] + 1e-10)$coefficients; q[is.na(q)] <- 0; q }, numeric(ncol(X))); B <- matrix(B, ncol(X)); M <- X %*% B; sg <- pmax(sqrt(colSums(R * (y - M)^2) / colSums(R)), 1e-3 * sd(y)); if (K > 1) G <- gate_step(R, G)
      L <- log(.softmax(cbind(0, W %*% G))) + stats::dnorm(y, M, rep(sg, each = n), log = TRUE); m <- apply(L, 1, max); l <- m + log(rowSums(exp(L - m))); R <- exp(L - l); h[it] <- sum(l); if (it > 1 && h[it] - h[it - 1] < tol * n) break }
    if (is.null(best) || h[it] > best$loglik) best <- list(beta = B, sigma = sg, gamma = G, loglik = h[it], history = h, resp = R) }
  dimnames(best$beta) <- list(colnames(X), paste0("expert", seq_len(K))); rownames(best$gamma) <- colnames(W)
  structure(c(best, list(K = K, gate = list(terms = g$terms, xlev = g$xlev), x_scale = s, n = n), d[c("terms", "xlev")]), class = "omniml_moe") })

#' @rdname mixture_experts
#' @export
predict.omniml_moe <- function(object, newdata, type = c("response", "gate", "experts"), ...) { type <- match.arg(type); X <- cbind(1, .newx(object, newdata)); W <- .newx(object$gate, newdata); W <- cbind(1, sweep(sweep(W, 2, object$x_scale$center), 2, object$x_scale$scale, "/")); P <- unname(.softmax(cbind(0, W %*% object$gamma))); M <- unname(X %*% object$beta); switch(type, response = rowSums(P * M), gate = P, experts = M) }

#' @rdname mixture_experts
#' @export
print.omniml_moe <- function(x, digits = 3, ...) { cat("Mixture of ", x$K, " linear experts, n = ", x$n, ", log-likelihood = ", signif(x$loglik, 6), "\n", sep = ""); print(round(rbind(x$beta, sigma = x$sigma), digits)); invisible(x) }

#' Negative correlation learning
#'
#' Ensemble of small neural networks (one hidden layer, tanh) for a numeric outcome that are trained at the same time. The
#' loss of member m is `sum((y - h_m)^2) - lambda * sum((h_m - F)^2)`, where F is the average.
#'
#' @param formula,data Model formula and data frame.
#' @param members,hidden Number of networks and of hidden units.
#' @param lambda Strength of the penalty in \[0, 1\]: 0: independent training, 1: training of the average as one network.
#' @param epochs,lr Number of full-batch steps of Adam and learning rate.
#' @param weight_decay Penalty of the squared weights.
#' @param seed Random seed.
#' @param object A fitted object.
#' @param newdata Data frame with the predictors.
#' @param type `"response"` or `"members"`.
#' @param ... Not used.
#' @return Object of class `omniml_ncl`.
#' @examples
#' d <- sim_friedman(100, p = 5, seed = 1); f <- ncl_ensemble(y ~ ., d, 5, epochs = 200, seed = 1)
#' ambiguity(predict(f, d, "members"), d$y)
#' @export
ncl_ensemble <- function(formula, data, members = 10, hidden = 5, lambda = 0.5, epochs = 1000, lr = 0.02, weight_decay = 0, seed = NULL) .with_seed(seed, { if (lambda < 0 || lambda > 1) stop("'lambda' must lie in [0, 1]")
  d <- .xy(formula, data); s <- .center_scale(d$X, TRUE); X <- cbind(1, sweep(sweep(d$X, 2, s$center), 2, s$scale, "/")); my <- mean(d$y); sy <- sd(d$y); y <- (d$y - my) / sy; n <- length(y); M <- members; q <- hidden * M; id <- rep(seq_len(M), each = hidden)
  P <- list(matrix(rnorm(ncol(X) * q, sd = 1 / sqrt(ncol(X))), ncol(X)), rnorm(q, sd = 1 / sqrt(hidden)), numeric(M)); m1 <- m2 <- lapply(P, function(z) z * 0)
  for (t in seq_len(epochs)) { A <- tanh(X %*% P[[1]]); H <- t(rowsum(t(A) * P[[2]], id)); H <- sweep(H, 2, P[[3]], "+"); F <- rowMeans(H); E <- 2 * (H - y) - 2 * lambda * (H - F)                          # F is treated as a constant
    E <- E / n; Eh <- E[, id, drop = FALSE]; g <- list(crossprod(X, sweep(Eh * (1 - A^2), 2, P[[2]], "*")) + 2 * weight_decay * P[[1]], colSums(A * Eh) + 2 * weight_decay * P[[2]], colSums(E))
    for (k in 1:3) { m1[[k]] <- 0.9 * m1[[k]] + 0.1 * g[[k]]; m2[[k]] <- 0.999 * m2[[k]] + 0.001 * g[[k]]^2; P[[k]] <- P[[k]] - lr * (m1[[k]] / (1 - 0.9^t)) / (sqrt(m2[[k]] / (1 - 0.999^t)) + 1e-8) } }
  structure(list(P = P, id = id, x_scale = s, y_scale = c(my, sy), lambda = lambda, terms = d$terms, xlev = d$xlev), class = "omniml_ncl") })

#' @rdname ncl_ensemble
#' @export
predict.omniml_ncl <- function(object, newdata, type = c("response", "members"), ...) { type <- match.arg(type); X <- .newx(object, newdata); X <- cbind(1, sweep(sweep(X, 2, object$x_scale$center), 2, object$x_scale$scale, "/")); P <- object$P; H <- t(rowsum(t(tanh(X %*% P[[1]])) * P[[2]], object$id)); H <- unname(sweep(H, 2, P[[3]], "+")) * object$y_scale[2] + object$y_scale[1]; if (type == "members") H else rowMeans(H) }

#' Simulated data with interactions and nonlinear effects
#'
#' `y = 10 sin(pi x1 x2) + 20 (x3 - 0.5)^2 + 10 x4 + 5 x5 + error`, uniform predictors
#' (Friedman's first benchmark problem).
#'
#' @param n Number of observations.
#' @param p Number of predictors, at least 5; the others are noise.
#' @param sd Standard deviation of the error.
#' @param seed Random seed.
#' @return Data frame; the attribute `mean` contains the true means.
#' @examples
#' head(sim_friedman(5))
#' @export
sim_friedman <- function(n = 300, p = 10, sd = 1, seed = NULL) .with_seed(seed, { if (p < 5) stop("'p' must be at least 5"); X <- matrix(runif(n * p), n, dimnames = list(NULL, paste0("x", seq_len(p)))); m <- 10 * sin(pi * X[, 1] * X[, 2]) + 20 * (X[, 3] - 0.5)^2 + 10 * X[, 4] + 5 * X[, 5]; structure(data.frame(X, y = m + rnorm(n, 0, sd)), mean = m) })
