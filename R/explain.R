#' Permutation importance
#'
#' Increase of the loss when the values of a variable are shuffled among the
#' evaluation data.
#'
#' @param fit An object returned by [ml_fit()].
#' @param data Evaluation data, preferably not used for fitting.
#' @param metric Name of a metric, see [metric_names()], or a function `(y, p)`.
#' @param R Number of permutations.
#' @param groups Optional named list of variable names that are shuffled together.
#' @param seed Random seed.
#' @param x Object returned by the function.
#' @param ... Graphical parameters.
#' @return Data frame with the mean `importance` and its standard deviation
#'   over the permutations; positive values mean that the variable is useful.
#' @examples
#' d <- sim_triage(600, seed = 1); f <- ml_fit(learner_tree(), death30 ~ . - los, d[1:400, ])
#' permutation_importance(f, d[401:600, ], "auc", R = 5, seed = 1)
#' @export
permutation_importance <- function(fit, data, metric, R = 20, groups = NULL, seed = NULL) .with_seed(seed, {
  m <- .metric(metric); y <- .outcome(fit$formula, data)
  if (is.null(groups)) { v <- .pred_vars(fit, data); groups <- setNames(as.list(v), v) }
  base <- m$f(y, predict(fit, data)); sgn <- if (m$max) -1 else 1
  I <- vapply(groups, function(g) vapply(seq_len(R), function(i) { z <- data; z[g] <- data[sample.int(nrow(data)), g]
    sgn * (m$f(y, predict(fit, z)) - base) }, 0), numeric(R)); I <- matrix(I, R)
  out <- data.frame(variable = names(groups), importance = colMeans(I), sd = if (R > 1) apply(I, 2, sd) else NA)
  structure(out[order(-out$importance), ], class = c("omniml_perm", "data.frame"), row.names = seq_along(groups), baseline = base)
})
.pred_vars <- function(fit, data) unique(unlist(lapply(attr(terms(fit$formula, data = data), "term.labels"),
  function(s) all.vars(str2lang(s)))))

#' @rdname permutation_importance
#' @export
plot.omniml_perm <- function(x, ...) {
  d <- x[rev(seq_len(nrow(x))), ]; i <- seq_len(nrow(d)); s <- ifelse(is.na(d$sd), 0, d$sd)
  old <- par(mar = c(4, max(4, 0.6 * max(nchar(d$variable)) + 1), 1, 1)); on.exit(par(old))
  a <- .arg(list(...), list(xlab = .lab("importance"), ylab = "", pch = 16, col = .pal[1]))
  do.call(plot, c(list(d$importance, i, yaxt = "n", xlim = range(0, d$importance - s, d$importance + s)), a))
  segments(d$importance - s, i, d$importance + s, i, col = .pal[1]); axis(2, i, d$variable, las = 1); abline(v = 0, lty = 3)
  invisible(x)
}

#' Partial dependence and individual conditional expectation
#'
#' @param fit An object returned by [ml_fit()].
#' @param data Data over which the predictions are averaged.
#' @param variable Name of the variable.
#' @param grid Values of the variable; default: 40 values between the 2.5% and
#'   97.5% quantiles, or all levels.
#' @param class For more than two classes: the class whose probability is used.
#' @param n_ice Number of individual curves drawn.
#' @param x Object returned by the function.
#' @param ... Graphical parameters.
#' @return Object of class `omniml_pd` with `grid`, the average `pd` and the
#'   matrix `ice` (one row per observation).
#' @examples
#' d <- sim_triage(400, seed = 1); f <- ml_fit(learner_tree(), death30 ~ . - los, d)
#' plot(partial_dependence(f, d, "lactate"))
#' @export
partial_dependence <- function(fit, data, variable, grid = NULL, class = NULL, n_ice = 50) {
  x <- data[[variable]]; if (is.null(x)) stop("'variable' not found in 'data'")
  if (is.null(grid)) grid <- if (is.numeric(x) && length(unique(x)) > 10) seq(quantile(x, 0.025, na.rm = TRUE), quantile(x, 0.975, na.rm = TRUE), length.out = 40) else
    if (is.factor(x)) factor(levels(x), levels(x), ordered = is.ordered(x)) else sort(unique(x))
  I <- vapply(seq_along(grid), function(i) { z <- data; z[[variable]] <- rep(grid[i], nrow(data)); p <- predict(fit, z)
    if (is.matrix(p)) p[, if (is.null(class)) 1 else class] else p }, numeric(nrow(data)))
  structure(list(grid = grid, pd = colMeans(I), ice = I, variable = variable, x = x, n_ice = min(n_ice, nrow(data))), class = "omniml_pd")
}

#' @rdname partial_dependence
#' @export
plot.omniml_pd <- function(x, ...) {
  g <- if (is.factor(x$grid)) seq_along(x$grid) else x$grid; i <- round(seq(1, nrow(x$ice), length.out = x$n_ice))
  a <- .arg(list(...), list(xlab = x$variable, ylab = .lab("prediction"), ylim = range(x$ice[i, ], x$pd)))
  do.call(matplot, c(list(g, t(x$ice[i, , drop = FALSE]), type = "l", lty = 1, col = "gray78", xaxt = if (is.factor(x$grid)) "n" else "s"), a))
  if (is.factor(x$grid)) axis(1, g, as.character(x$grid)) else graphics::rug(quantile(x$x, seq(0.05, 0.95, 0.05), na.rm = TRUE))
  lines(g, x$pd, lwd = 3, col = .pal[2]); invisible(x)
}
