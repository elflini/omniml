# outcome only, so that rows with missing predictors can reach step_impute()
.outcome <- function(formula, data) {
  y <- eval(formula[[2]], data, environment(formula))
  if (anyNA(y)) stop("missing values in the outcome")
  y
}

# predictions of several classes are stored in columns p.<class>
.pred_frame <- function(set, row, y, p) {
  out <- data.frame(set = set, row = row, y = y)
  if (is.matrix(p)) { q <- as.data.frame(p); names(q) <- paste0("p.", colnames(p)); cbind(out, q) } else
    cbind(out, pred = p)
}
.pred_get <- function(d) {
  if (!is.null(d$pred)) return(d$pred)
  v <- grep("^p[.]", names(d)); P <- as.matrix(d[v]); colnames(P) <- sub("^p[.]", "", names(d)[v]); P
}
.check_pred <- function(p, n) if (NROW(p) != n || anyNA(p))
  stop("missing predictions; add step_impute() for incomplete predictors")

.score <- function(ms, y, p) vapply(ms, function(m) m$f(y, p), 0)

#' Evaluate a learner by resampling
#'
#' The learner, including every preprocessing step of a pipeline, is refitted in
#' each training set and evaluated on the corresponding evaluation set.
#'
#' @param learner An `omniml_learner`.
#' @param formula Model formula.
#' @param data Data frame.
#' @param resamples Object created by an `rs_*()` function; default 10-fold CV.
#' @param metrics Metric names, see [metric_names()], or a named list of
#'   functions `(y, p)`.
#' @return Object of class `omniml_eval` with `predictions` (one row per
#'   evaluated observation; for several classes one column `p.<class>` per class), `by_set` (metrics per evaluation set) and
#'   `summary`. The column `pooled` is computed from all evaluated predictions
#'   together, `mean`, `sd`, `min` and `max` from the evaluation sets.
#' @examples
#' cv_evaluate(learner_lm(), mpg ~ wt + hp, mtcars, rs_cv(32, 8, seed = 1),
#'             metrics = c("rmse", "mae"))
#' @export
cv_evaluate <- function(learner, formula, data, resamples = rs_cv(data, 10),
                        metrics = "mse") {
  if (resamples$n != nrow(data)) stop("'resamples' and 'data' have different sizes")
  ms <- if (is.list(metrics)) lapply(metrics, .metric) else
    setNames(lapply(metrics, .metric), metrics)
  y <- .outcome(formula, data)
  pr <- lapply(seq_along(resamples$train), function(i) {
    te <- resamples$test[[i]]; if (!length(te)) return(NULL)
    f <- ml_fit(learner, formula, data[resamples$train[[i]], , drop = FALSE])
    p <- predict(f, data[te, , drop = FALSE])
    .check_pred(p, length(te)); .pred_frame(i, te, y[te], p)
  })
  pr <- do.call(rbind, pr)
  by <- t(vapply(split(pr, pr$set), function(d) .score(ms, d$y, .pred_get(d)), numeric(length(ms))))
  if (length(ms) == 1) by <- t(by)
  dimnames(by) <- list(NULL, names(ms))
  st <- function(f) apply(by, 2, function(v) if (all(is.na(v))) NA else f(v, na.rm = TRUE))
  structure(list(predictions = pr, by_set = by, resamples = resamples,
    learner = .learner_label(learner), summary = data.frame(metric = names(ms),
      pooled = .score(ms, pr$y, .pred_get(pr)), mean = st(mean), sd = st(sd), min = st(min),
      max = st(max), row.names = NULL)), class = "omniml_eval")
}

#' @export
print.omniml_eval <- function(x, digits = 3, ...) {
  cat(x$learner, "\n", x$resamples$type, ", ", nrow(x$by_set), " evaluation sets\n", sep = "")
  print(.fmt(x$summary, digits), row.names = FALSE)
  invisible(x)
}

#' Leave-one-out predictions of linear smoothers from a single fit
#'
#' For least squares and for ridge regression with a fixed penalty the
#' leave-one-out residual equals `e / (1 - h)`, where `h` is the leverage.
#'
#' @param formula,data Model formula and data frame.
#' @param lambda Ridge penalty on the scale of [learner_ridge()]: the penalised
#'   criterion is the residual sum of squares plus `n * lambda * sum(beta^2)`.
#'   Predictors are used as supplied, without standardisation.
#' @return List with `loo_pred`, `leverage`, `df` (effective degrees of
#'   freedom), `loocv` and `gcv` (generalised cross-validation), both mean
#'   squared errors.
#' @details For `lambda > 0` the penalty `n * lambda` is held fixed when an
#'   observation is removed.
#' @examples
#' loo_linear(mpg ~ wt + hp, mtcars)[c("df", "loocv", "gcv")]
#' @export
loo_linear <- function(formula, data, lambda = 0) {
  d <- .xy(formula, data); Z <- cbind(1, d$X); n <- nrow(Z)
  A <- crossprod(Z) + n * lambda * diag(c(0, rep(1, ncol(d$X))), ncol(Z))
  H <- Z %*% solve(A, t(Z)); h <- diag(H); e <- drop(d$y - H %*% d$y)
  if (any(h > 1 - 1e-10)) stop("an observation has leverage one")
  loo <- d$y - e / (1 - h)
  list(loo_pred = unname(loo), leverage = unname(h), df = sum(h), loocv = mean((d$y - loo)^2),
       gcv = mean(e^2) / (1 - sum(h) / n)^2)
}

#' Bootstrap internal validation
#'
#' Reports the apparent performance, the optimism-corrected performance
#' (Harrell) and, for metrics that average a loss per observation, the
#' leave-one-out bootstrap error, the .632 and the .632+ estimators (Efron and
#' Tibshirani 1997).
#'
#' @inheritParams cv_evaluate
#' @param metric Metric name or function `(y, p)`.
#' @param B Number of bootstrap samples.
#' @param group Vector or column name; whole groups are resampled.
#' @param seed Random seed.
#' @return Object of class `omniml_boot`.
#' @examples
#' boot_validate(learner_lm(), mpg ~ ., mtcars, metric = "mse", B = 50, seed = 1)
#' @export
boot_validate <- function(learner, formula, data, metric = "mse", B = 200, group = NULL,
                          seed = NULL) {
  .with_seed(seed, .boot_validate(learner, formula, data, metric, B, group, seed))
}
.boot_validate <- function(learner, formula, data, metric, B, group, seed) {
  m <- .metric(metric); y <- .outcome(formula, data); n <- nrow(data)
  rs <- rs_boot(data, B, group, seed)
  p0 <- predict(ml_fit(learner, formula, data), data); app <- m$f(y, p0)
  loss <- m$loss; lsum <- lcnt <- numeric(n); opt <- numeric(B)
  for (b in seq_len(B)) {
    i <- rs$train[[b]]; o <- rs$test[[b]]
    p <- predict(ml_fit(learner, formula, data[i, , drop = FALSE]), data)
    opt[b] <- m$f(y[i], p[i]) - m$f(y, p)
    if (!is.null(loss)) { lsum[o] <- lsum[o] + loss(y[o], p[o]); lcnt[o] <- lcnt[o] + 1 }
  }
  opt <- opt[is.finite(opt)]
  est <- c(apparent = app, optimism = mean(opt), corrected = app - mean(opt))
  if (!is.null(loss)) {
    e1 <- mean((lsum / lcnt)[lcnt > 0])
    # no-information error rate: every outcome paired with every prediction
    gam <- mean(vapply(seq_len(n), function(j) mean(loss(y, rep(p0[j], n))), 0))
    e1c <- min(e1, gam)
    R <- if (e1c > app && gam > app) (e1c - app) / (gam - app) else 0
    w <- 0.632 / (1 - 0.368 * R)
    est <- c(est, oob = e1, boot632 = 0.368 * app + 0.632 * e1,
             boot632plus = (1 - w) * app + w * e1c, no_information = gam, overfitting = R)
  }
  structure(list(estimates = est, metric = m$name, B = B, learner = .learner_label(learner)),
            class = "omniml_boot")
}

#' @export
print.omniml_boot <- function(x, digits = 3, ...) {
  cat(x$learner, "\nBootstrap validation, B = ", x$B, ", metric: ", x$metric, "\n", sep = "")
  print(round(x$estimates, digits)); invisible(x)
}

#' Bootstrap confidence interval of a performance measure
#'
#' Resamples the evaluation data with the model held fixed.
#'
#' @inheritParams boot_validate
#' @param y Observed outcome.
#' @param p Predictions.
#' @param conf Confidence level.
#' @return Named vector with the estimate, bootstrap standard error and
#'   percentile limits.
#' @examples
#' d <- sim_patients(500, seed = 1)
#' metric_ci(d$event5y, attr(d, "risk"), "auc", B = 200, seed = 1)
#' @export
metric_ci <- function(y, p, metric = "auc", B = 1000, group = NULL, conf = 0.95, seed = NULL) {
  m <- .metric(metric); n <- length(y); .same_length(y = y, p = p)
  if (!is.null(group) && length(group) != n) stop("'group' has the wrong length")
  b <- .with_seed(seed, replicate(B, { i <- .boot_index(n, group); m$f(y[i], p[i]) }))
  b <- b[is.finite(b)]; a <- (1 - conf) / 2
  c(estimate = m$f(y, p), se = sd(b), lower = quantile(b, a, names = FALSE),
    upper = quantile(b, 1 - a, names = FALSE))
}

#' Learning curve
#'
#' @inheritParams boot_validate
#' @param sizes Training set sizes.
#' @param R Number of random subsets per size.
#' @param prop_test Proportion of the data reserved for evaluation.
#' @param x Object returned by the function.
#' @param ... Graphical parameters.
#' @return Object of class `omniml_lc`: data frame with the mean training and
#'   test performance and their standard deviations over the subsets.
#' @examples
#' d <- sim_patients(1500, noise = 10, seed = 1)
#' learning_curve(learner_logistic(), event5y ~ ., d, c(100, 300), "logloss",
#'                R = 5, seed = 1)
#' @export
learning_curve <- function(learner, formula, data, sizes, metric = "mse", R = 30,
                           prop_test = 0.4, seed = NULL) {
  m <- .metric(metric); y <- .outcome(formula, data); n <- nrow(data)
  if (max(sizes) > floor(n * (1 - prop_test))) stop("'sizes' exceed the available training data")
  res <- .with_seed(seed, lapply(sizes, function(s) t(vapply(seq_len(R), function(r) {
    o <- sample.int(n); te <- o[seq_len(ceiling(n * prop_test))]
    tr <- o[length(te) + seq_len(s)]
    f <- ml_fit(learner, formula, data[tr, , drop = FALSE])
    c(m$f(y[tr], predict(f, data[tr, , drop = FALSE])),
      m$f(y[te], predict(f, data[te, , drop = FALSE])))
  }, numeric(2)))))
  out <- data.frame(size = sizes, train = vapply(res, function(z) mean(z[, 1]), 0),
    test = vapply(res, function(z) mean(z[, 2]), 0),
    train_sd = vapply(res, function(z) sd(z[, 1]), 0),
    test_sd = vapply(res, function(z) sd(z[, 2]), 0))
  structure(out, class = c("omniml_lc", "data.frame"), metric = m$name)
}

#' @rdname learning_curve
#' @export
plot.omniml_lc <- function(x, ...) {
  lo <- cbind(x$train - x$train_sd, x$test - x$test_sd)
  hi <- cbind(x$train + x$train_sd, x$test + x$test_sd)
  a <- .arg(list(...), list(xlab = .lab("size"), ylab = attr(x, "metric"), main = "",
                            ylim = range(lo, hi, na.rm = TRUE)))
  do.call(plot, c(list(x$size, x$test, type = "n"), a))
  for (j in 1:2) {
    v <- if (j == 1) x$train else x$test
    polygon(c(x$size, rev(x$size)), c(lo[, j], rev(hi[, j])), border = NA,
            col = adjustcolor(.pal[j], 0.15))
    lines(x$size, v, type = "b", pch = 15 + j, col = .pal[j], lwd = 2)
  }
  legend("topright", c(.lab("train"), .lab("test")), col = .pal[1:2], pch = 16:17, lwd = 2,
         bty = "n")
  invisible(x)
}

#' Bias-variance decomposition by simulation
#'
#' Draws `R` training sets from a known data-generating process, refits the
#' learner and decomposes the expected squared prediction error.
#'
#' @param learner An `omniml_learner`, or a list of learners.
#' @param f True regression function of one variable.
#' @param sigma Standard deviation of the noise.
#' @param n Training set size.
#' @param rx Function `(n)` generating the predictor.
#' @param x0 Evaluation points; the default is a sample of 200 points from `rx`.
#' @param R Number of training sets.
#' @param seed Random seed.
#' @return Data frame of class `omniml_bv` with the squared bias, variance,
#'   irreducible error and their sum, averaged over `x0`, for each learner.
#' @examples
#' bias_variance(learner_poly(3), sin, 0.3, n = 50,
#'               rx = function(n) runif(n, -3, 3), R = 50, seed = 1)
#' @export
bias_variance <- function(learner, f, sigma, n, rx, x0 = NULL, R = 500, seed = NULL) {
  if (inherits(learner, "omniml_learner")) learner <- list(learner)
  .with_seed(seed, {
    if (is.null(x0)) x0 <- sort(rx(200))
    acc <- lapply(learner, function(l) matrix(0, length(x0), R))
    new <- data.frame(x = x0)
    for (r in seq_len(R)) {
      x <- rx(n); d <- data.frame(x = x, y = f(x) + rnorm(n, sd = sigma))
      for (j in seq_along(learner)) acc[[j]][, r] <- predict(ml_fit(learner[[j]], y ~ x, d), new)
    }
  })
  out <- do.call(rbind, lapply(seq_along(learner), function(j) {
    m <- rowMeans(acc[[j]]); v <- rowSums((acc[[j]] - m)^2) / (R - 1)
    b <- mean((m - f(x0))^2) - mean(v) / R           # remove the Monte Carlo part of the bias
    data.frame(learner = .learner_label(learner[[j]]), bias2 = max(b, 0), variance = mean(v),
               noise = sigma^2, total = max(b, 0) + mean(v) + sigma^2)
  }))
  structure(out, class = c("omniml_bv", "data.frame"))
}

#' @export
print.omniml_bv <- function(x, digits = 4, ...) {
  y <- as.data.frame(unclass(x)); num <- vapply(y, is.numeric, NA)
  y[num] <- lapply(y[num], round, digits)
  print(y, row.names = FALSE)
  invisible(x)
}

#' Plot a bias-variance decomposition
#'
#' @param x Object returned by [bias_variance()].
#' @param complexity Values on the horizontal axis, one per learner.
#' @param ... Graphical parameters.
#' @return `x`, invisibly.
#' @export
plot.omniml_bv <- function(x, complexity = seq_len(nrow(x)), ...) {
  a <- .arg(list(...), list(xlab = .lab("complexity"), ylab = .lab("err"), main = ""))
  y <- as.matrix(as.data.frame(unclass(x)[c("total", "bias2", "variance", "noise")]))
  a <- .arg(a, list(ylim = if (is.null(a$ylim)) c(0, max(y)) else a$ylim))
  do.call(matplot, c(list(complexity, y, type = "b", pch = c(16, 1, 2, NA), lty = c(1, 2, 3, 4),
                          lwd = 2, col = c("black", .pal[c(1, 2)], "gray50")), a))
  legend("top", c(.lab("total"), .lab("bias2"), .lab("var"), .lab("noise")), bty = "n",
         pch = c(16, 1, 2, NA), lty = 1:4, lwd = 2, col = c("black", .pal[c(1, 2)], "gray50"))
  invisible(x)
}
