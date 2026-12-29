#' Hyperparameter candidates
#'
#' `param_grid()` returns all combinations, `param_random()` draws `n` random
#' combinations from the supplied generators.
#'
#' @param ... Named vectors (`param_grid`) or named functions of `n`
#'   (`param_random`).
#' @param n Number of random candidates.
#' @param seed Random seed.
#' @return Data frame with one candidate per row.
#' @examples
#' param_grid(lambda = 10^(-3:1))
#' param_random(5, lambda = function(n) 10^runif(n, -4, 1), seed = 1)
#' @export
param_grid <- function(...) expand.grid(..., KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)

#' @rdname param_grid
#' @export
param_random <- function(n, ..., seed = NULL) .with_seed(seed, {
  g <- list(...)
  if (!length(g) || !all(vapply(g, is.function, NA))) stop("supply named generator functions")
  as.data.frame(lapply(g, function(f) f(n)))
})

.complexity <- function(complexity, grid) {
  if (is.null(complexity)) stop("rule = \"1se\" needs 'complexity', for example ~ -lambda")
  eval(complexity[[2]], grid, environment(complexity))
}

#' Tune hyperparameters by resampling
#'
#' Every candidate is evaluated on the same resamples. The rule `"1se"` selects
#' the least complex candidate whose mean performance is within one standard
#' error of the best candidate.
#'
#' The standard error treats the evaluation sets as independent. It is a
#' heuristic, not a valid standard error of the cross-validation estimate.
#'
#' @inheritParams cv_evaluate
#' @param learner Function that maps hyperparameters to a learner, for example
#'   `learner_ridge` or `function(k) ml_pipeline(step_select(k), learner_lm())`.
#' @param grid Data frame of candidates, see [param_grid()].
#' @param metric Metric name or function `(y, p)`.
#' @param maximize Direction when `metric` is a function.
#' @param rule `"best"` or `"1se"`.
#' @param complexity One-sided formula evaluated in `grid`; smaller values are
#'   simpler, for example `~ -lambda`.
#' @param x Object returned by the function.
#' @param param Hyperparameter shown on the horizontal axis.
#' @param log Use a logarithmic (base 10) axis?
#' @param ... Fixed arguments of `learner`; for the plot, graphical parameters.
#' @return Object of class `omniml_tune` with the `results`, the selected row
#'   `best`, the `selected` hyperparameters and the corresponding `learner`.
#' @examples
#' d <- sim_patients(600, noise = 20, seed = 1)
#' t <- tune(learner_ridge, param_grid(lambda = 10^seq(-3, 0, 0.5)), event5y ~ ., d,
#'           rs_cv(d, 5, strata = "event5y", seed = 1), "logloss",
#'           rule = "1se", complexity = ~ -lambda, family = "binomial")
#' t
#' plot(t)
#' @export
tune <- function(learner, grid, formula, data, resamples = rs_cv(data, 10), metric = "mse",
                 maximize = FALSE, rule = c("best", "1se"), complexity = NULL, ...) {
  rule <- match.arg(rule); m <- .metric(metric, maximize); fixed <- list(...)
  mk <- function(i) do.call(learner, c(as.list(grid[i, , drop = FALSE]), fixed))
  y <- .outcome(formula, data)
  val <- vapply(seq_len(nrow(grid)), function(i) {
    l <- mk(i)
    vapply(seq_along(resamples$train), function(s) {
      te <- resamples$test[[s]]
      f <- ml_fit(l, formula, data[resamples$train[[s]], , drop = FALSE])
      m$f(y[te], predict(f, data[te, , drop = FALSE]))
    }, 0)
  }, numeric(length(resamples$train)))
  val <- matrix(val, ncol = nrow(grid))
  mu <- colMeans(val, na.rm = TRUE); se <- apply(val, 2, sd, na.rm = TRUE) / sqrt(nrow(val))
  sgn <- if (m$max) -1 else 1
  b <- which.min(sgn * mu); limit <- mu[b] + sgn * se[b]; sel <- b
  if (rule == "1se") {
    ok <- which(sgn * mu <= sgn * limit)
    sel <- ok[which.min(.complexity(complexity, grid)[ok])]
  }
  structure(list(results = data.frame(grid, mean = mu, se = se), best = b, chosen = sel,
    limit = limit, rule = rule, metric = m$name, maximize = m$max, by_set = val,
    selected = grid[sel, , drop = FALSE], learner = mk(sel), type = resamples$type),
    class = "omniml_tune")
}

#' @export
print.omniml_tune <- function(x, digits = 3, ...) {
  cat("Tuning by ", x$type, ", metric: ", x$metric, " (", if (x$maximize) "larger" else "smaller",
      " is better), ", nrow(x$results), " candidates\n", sep = "")
  i <- unique(c(x$best, x$chosen)); r <- .fmt(x$results[i, , drop = FALSE], digits)
  r <- cbind(rule = c("best", if (x$rule == "1se") "1se")[seq_along(i)], r)
  if (x$rule == "1se" && x$best == x$chosen) r$rule <- "best = 1se"
  print(r, row.names = FALSE)
  invisible(x)
}

#' @rdname tune
#' @export
plot.omniml_tune <- function(x, param = names(x$selected)[1], log = is.numeric(x$results[[param]]) &&
                               all(x$results[[param]] > 0) &&
                               diff(range(log10(x$results[[param]]))) > 2, ...) {
  r <- x$results; h <- r[[param]]; if (log) h <- log10(h); o <- order(h)
  lx <- if (log) bquote(log[10](.(param))) else param
  if (log && param == "lambda") lx <- expression(log[10](lambda))
  a <- .arg(list(...), list(xlab = lx, ylab = .lab("cverr"), main = "",
                            ylim = range(r$mean - r$se, r$mean + r$se)))
  do.call(plot, c(list(h[o], r$mean[o], type = "n"), a))
  segments(h, r$mean - r$se, h, r$mean + r$se, col = "gray65")
  lines(h[o], r$mean[o], type = "b", pch = 16, col = .pal[1])
  abline(v = h[x$best], lty = 2, col = .pal[2])
  one <- x$rule == "1se"
  if (one) { abline(v = h[x$chosen], lty = 4, col = .pal[3]); abline(h = x$limit, lty = 3) }
  legend("topleft", c(.lab("cverr"), .lab("min"), if (one) c(.lab("1se"), .lab("limit"))),
         lty = c(1, 2, 4, 3)[seq_len(2 + 2 * one)], pch = c(16, NA, NA, NA)[seq_len(2 + 2 * one)],
         col = c(.pal[1], .pal[2], .pal[3], "black")[seq_len(2 + 2 * one)], bty = "n")
  invisible(x)
}

#' Nested cross-validation
#'
#' The inner loop tunes the hyperparameters inside each outer training set; the
#' outer loop evaluates the whole procedure. For comparison the performance
#' obtained by reusing the tuning resamples is reported as `non_nested`.
#'
#' @inheritParams tune
#' @param outer Outer resamples.
#' @param inner_K Number of inner folds.
#' @param strata,group Column names passed to the inner [rs_cv()].
#' @param seed Seed for the inner folds.
#' @return Object of class `omniml_nested` with the outer `predictions`, the
#'   performance `by_set`, the `selected` hyperparameters, the pooled `nested`
#'   estimate and the mean inner performance `inner` of the selected candidates.
#' @examples
#' d <- sim_patients(400, noise = 10, seed = 1)
#' nested_cv(learner_ridge, param_grid(lambda = 10^(-3:0)), event5y ~ ., d,
#'           rs_cv(d, 5, strata = "event5y", seed = 1), inner_K = 5, metric = "logloss",
#'           strata = "event5y", seed = 2, family = "binomial")
#' @export
nested_cv <- function(learner, grid, formula, data, outer = rs_cv(data, 5), inner_K = 5,
                      metric = "mse", maximize = FALSE, rule = c("best", "1se"),
                      complexity = NULL, strata = NULL, group = NULL, seed = NULL, ...) {
  rule <- match.arg(rule); m <- .metric(metric, maximize); y <- .outcome(formula, data)
  inner <- .with_seed(seed, lapply(outer$train, function(i)
    rs_cv(data[i, , drop = FALSE], inner_K, strata = strata, group = group)))
  res <- lapply(seq_along(outer$train), function(s) {
    d <- data[outer$train[[s]], , drop = FALSE]; te <- outer$test[[s]]
    t <- tune(learner, grid, formula, d, inner[[s]], metric, maximize, rule, complexity, ...)
    list(sel = t$selected, inner = t$results$mean[t$chosen],
         pred = .pred_frame(s, te, y[te],
                            predict(ml_fit(t$learner, formula, d), data[te, , drop = FALSE])))
  })
  pr <- do.call(rbind, lapply(res, `[[`, "pred"))
  by <- vapply(res, function(r) m$f(r$pred$y, .pred_get(r$pred)), 0)
  structure(list(predictions = pr, by_set = by,
    selected = do.call(rbind, lapply(res, `[[`, "sel")), nested = m$f(pr$y, .pred_get(pr)),
    inner = mean(vapply(res, `[[`, 0, "inner")), metric = m$name), class = "omniml_nested")
}

#' @export
print.omniml_nested <- function(x, digits = 3, ...) {
  cat("Nested resampling, metric:", x$metric, "\n")
  tab <- data.frame(set = seq_along(x$by_set), x$selected, outer = x$by_set, row.names = NULL)
  print(.fmt(tab, digits), row.names = FALSE)
  cat("outer (pooled) =", round(x$nested, digits), "  outer (mean) =",
      round(mean(x$by_set), digits), "  inner (mean) =", round(x$inner, digits), "\n")
  invisible(x)
}

#' Selection frequency over resamples
#'
#' @param select Function `(data)` returning a character vector of selected
#'   variables (or any labels, such as the chosen hyperparameter).
#' @param data Data frame.
#' @param resamples Resampling object; default 100 bootstrap samples.
#' @param x Object returned by the function.
#' @param top Number of bars.
#' @param ... Graphical parameters.
#' @return Object of class `omniml_stability`: `frequency` and the mean pairwise
#'   Jaccard similarity `jaccard` of the selected sets.
#' @examples
#' d <- sim_patients(300, noise = 15, seed = 1)
#' pick <- function(z) {
#'   r <- abs(cor(z[names(z) != "event5y"], z$event5y))[, 1]
#'   names(sort(r, decreasing = TRUE))[1:5]
#' }
#' selection_stability(pick, d, rs_boot(d, 50, seed = 1))
#' @export
selection_stability <- function(select, data, resamples = rs_boot(data, 100)) {
  S <- lapply(resamples$train, function(i) unique(as.character(select(data[i, , drop = FALSE]))))
  freq <- sort(table(unlist(S)), decreasing = TRUE) / length(S)
  pairs <- utils::combn(length(S), 2)
  if (ncol(pairs) > 5000) pairs <- pairs[, round(seq(1, ncol(pairs), length.out = 5000))]
  jac <- mean(apply(pairs, 2, function(k) {
    u <- length(union(S[[k[1]]], S[[k[2]]]))
    if (u == 0) 1 else length(intersect(S[[k[1]]], S[[k[2]]])) / u }))
  structure(list(frequency = setNames(as.numeric(freq), names(freq)), jaccard = jac,
                 sets = S), class = "omniml_stability")
}

#' @export
print.omniml_stability <- function(x, top = 10, digits = 2, ...) {
  cat("Selection over", length(x$sets), "resamples, mean Jaccard similarity",
      round(x$jaccard, digits), "\n")
  print(round(head(x$frequency, top), digits)); invisible(x)
}

#' @rdname selection_stability
#' @export
plot.omniml_stability <- function(x, top = 15, ...) {
  v <- rev(head(x$frequency, top))
  a <- .arg(list(...), list(xlab = .lab("freq"), main = "", xlim = c(0, 1), col = .pal[1]))
  do.call(graphics::barplot, c(list(v, horiz = TRUE, las = 1, border = NA), a))
  invisible(x)
}
