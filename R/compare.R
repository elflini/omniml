.verdict <- function(lo, hi, margin, larger_better) {
  if (is.null(margin)) return(NULL)
  s <- if (larger_better) c("A superior", "B superior") else c("B superior", "A superior")
  if (lo > margin) s[1] else if (hi < -margin) s[2] else
    if (lo >= -margin && hi <= margin) "practically equivalent" else "inconclusive"
}

.new_cmp <- function(...) structure(list(...), class = "omniml_compare")

#' @export
print.omniml_compare <- function(x, digits = 4, ...) {
  cat(x$method, "\n", sep = "")
  tab <- c(A = x$a, B = x$b, difference = x$diff, se = x$se, lower = x$ci[1], upper = x$ci[2],
           statistic = x$statistic, p.value = x$p.value)
  print(round(tab, digits))
  if (!is.null(x$margin)) cat("Margin ", x$margin, ": ", x$verdict, "\n", sep = "")
  invisible(x)
}

#' Compare two models on the same observations
#'
#' * `compare_loss()`: paired comparison of a loss per observation with a t
#'   interval for the mean difference.
#' * `compare_boot()`: paired bootstrap for any metric (percentile interval).
#' * `compare_auc()`: difference of two correlated AUCs (DeLong et al. 1988).
#' * `compare_mcnemar()`: McNemar test for the accuracy of two classifiers.
#' * `compare_resampled()`: corrected resampled t test (Nadeau and Bengio 2003)
#'   for differences obtained from repeated random splits.
#'
#' Differences are A minus B. With a `margin` the confidence interval is
#' compared with `(-margin, margin)`.
#'
#' @param y Observed outcome.
#' @param p_a,p_b Predictions of model A and B for the same observations.
#' @param loss Pointwise metric name, see [metric_names()], or a function
#'   `(y, p)` returning one loss per observation.
#' @param metric Metric name or function.
#' @param margin Smallest difference of practical importance.
#' @param B Number of bootstrap samples.
#' @param group Cluster identifier; whole clusters are resampled.
#' @param conf Confidence level.
#' @param seed Random seed.
#' @param class_a,class_b Predicted classes (0/1).
#' @param exact Use the exact binomial test? Default: fewer than 25 discordant pairs.
#' @param diff Performance differences, one per random split.
#' @param n_train,n_test Sizes of the training and evaluation sets.
#' @param maximize Direction when `metric` is a function.
#' @return Object of class `omniml_compare`. `compare_boot()` stores the
#'   bootstrap differences in `boot`.
#' @examples
#' d <- sim_patients(1000, seed = 1); p <- attr(d, "risk")
#' q <- plogis(qlogis(p) + rnorm(1000, sd = 0.8))
#' compare_loss(d$event5y, p, q, "brier")
#' compare_auc(d$event5y, p, q)
#' compare_boot(d$event5y, p, q, "auc", B = 200, seed = 1)
#' compare_mcnemar(d$event5y, p >= 0.2, q >= 0.2)
#' @export
compare_loss <- function(y, p_a, p_b, loss = "brier", margin = NULL, conf = 0.95) {
  f <- if (is.function(loss)) loss else .metric(loss)$loss
  if (is.null(f)) stop("this metric has no loss per observation; use compare_boot()")
  .check_yhat(y, p_a); .check_yhat(y, p_b)
  la <- f(y, p_a); lb <- f(y, p_b); d <- la - lb; n <- length(d); s <- sd(d) / sqrt(n)
  t <- mean(d) / s; ci <- mean(d) + c(-1, 1) * qt(1 - (1 - conf) / 2, n - 1) * s
  .new_cmp(method = "Paired comparison of mean loss (A - B, negative favours A)", a = mean(la),
    b = mean(lb), diff = mean(d), se = s, ci = ci, statistic = t,
    p.value = 2 * pt(-abs(t), n - 1), margin = margin,
    verdict = .verdict(ci[1], ci[2], margin, FALSE),
    se_unpaired = sqrt(var(la) / n + var(lb) / n))
}

#' @rdname compare_loss
#' @export
compare_boot <- function(y, p_a, p_b, metric = "auc", B = 2000, group = NULL, margin = NULL,
                         conf = 0.95, seed = NULL, maximize = FALSE) {
  m <- .metric(metric, maximize); n <- length(y)
  .check_yhat(y, p_a); .check_yhat(y, p_b)
  bt <- .with_seed(seed, replicate(B, { i <- .boot_index(n, group)
    m$f(y[i], p_a[i]) - m$f(y[i], p_b[i]) }))
  bt <- bt[is.finite(bt)]; q <- (1 - conf) / 2
  ci <- quantile(bt, c(q, 1 - q), names = FALSE); a <- m$f(y, p_a); b <- m$f(y, p_b)
  .new_cmp(method = paste0("Paired bootstrap, metric ", m$name, " (A - B)"), a = a, b = b,
    diff = a - b, se = sd(bt), ci = ci, margin = margin,
    verdict = .verdict(ci[1], ci[2], margin, m$max), boot = bt)
}

#' @rdname compare_loss
#' @export
compare_auc <- function(y, p_a, p_b, margin = NULL, conf = 0.95) {
  za <- .check_yp(y, p_a, FALSE); zb <- .check_yp(y, p_b, FALSE)
  a <- .delong_comp(za$y, za$p); b <- .delong_comp(zb$y, zb$p); d <- a$auc - b$auc
  s <- sqrt(var(a$v10 - b$v10) / length(a$v10) + var(a$v01 - b$v01) / length(a$v01))
  if (s == 0) stop("the two predictions rank the observations identically")
  z <- d / s; ci <- d + c(-1, 1) * qnorm(1 - (1 - conf) / 2) * s
  .new_cmp(method = "DeLong test for two correlated AUCs (A - B)", a = a$auc, b = b$auc, diff = d,
    se = s, ci = ci, statistic = z, p.value = 2 * pnorm(-abs(z)), margin = margin,
    verdict = .verdict(ci[1], ci[2], margin, TRUE))
}

#' @rdname compare_loss
#' @export
compare_mcnemar <- function(y, class_a, class_b, exact = NULL, conf = 0.95) {
  .same_length(y = y, class_a = class_a, class_b = class_b); y <- .y01(y); ra <- .y01(class_a) == y; rb <- .y01(class_b) == y; n <- length(y)
  n10 <- sum(ra & !rb); n01 <- sum(!ra & rb); k <- n10 + n01
  if (k == 0) stop("the two classifiers never disagree")
  if (is.null(exact)) exact <- k < 25
  st <- if (exact) NULL else max(abs(n10 - n01) - 1, 0)^2 / k
  pv <- if (exact) min(1, 2 * pbinom(min(n10, n01), k, 0.5)) else
    pchisq(st, 1, lower.tail = FALSE)
  d <- (n10 - n01) / n; s <- sqrt(k - (n10 - n01)^2 / n) / n
  .new_cmp(method = paste0("McNemar test (", if (exact) "exact binomial" else
    "continuity corrected", "), discordant pairs: ", n10, " and ", n01),
    a = mean(ra), b = mean(rb), diff = d, se = s,
    ci = d + c(-1, 1) * qnorm(1 - (1 - conf) / 2) * s, statistic = st, p.value = pv,
    table = matrix(c(sum(ra & rb), n01, n10, sum(!ra & !rb)), 2,
                   dimnames = list(A = c("correct", "wrong"), B = c("correct", "wrong"))))
}

#' @rdname compare_loss
#' @export
compare_resampled <- function(diff, n_train, n_test, conf = 0.95) {
  R <- length(diff); if (R < 2) stop("at least two splits are required")
  m <- mean(diff); s <- sqrt((1 / R + n_test / n_train) * var(diff)); t <- m / s
  .new_cmp(method = paste0("Corrected resampled t test, ", R, " splits (A - B)"), a = NULL,
    b = NULL, diff = m, se = s, ci = m + c(-1, 1) * qt(1 - (1 - conf) / 2, R - 1) * s,
    statistic = t, p.value = 2 * pt(-abs(t), R - 1), se_naive = sd(diff) / sqrt(R))
}
