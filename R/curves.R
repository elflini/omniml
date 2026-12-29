# ---- DeLong components --------------------------------------------------------
.delong_comp <- function(y, p) {
  x1 <- p[y == 1]; x0 <- p[y == 0]; m <- length(x1); n <- length(x0)
  if (m < 2 || n < 2) stop("at least two events and two non-events are required")
  r <- rank(c(x1, x0)); r1 <- rank(x1); r0 <- rank(x0)
  v10 <- (r[seq_len(m)] - r1) / n; v01 <- 1 - (r[m + seq_len(n)] - r0) / m
  list(auc = mean(v10), v10 = v10, v01 = v01)
}
.delong_ci <- function(y, p, conf = 0.95) {
  d <- .delong_comp(y, p); s <- sqrt(var(d$v10) / length(d$v10) + var(d$v01) / length(d$v01))
  z <- qnorm(1 - (1 - conf) / 2)
  c(d$auc, max(0, d$auc - z * s), min(1, d$auc + z * s), s)
}

#' ROC and precision-recall curves
#'
#' `roc_curve()` evaluates every distinct threshold. The confidence interval of
#' the area uses the variance of DeLong et al. (1988). `pr_curve()` summarises
#' the curve by the average precision (a step sum without interpolation).
#'
#' @inheritParams class_metrics
#' @param fpr_max Upper limit of the false positive rate for the partial area;
#'   `pauc_std` rescales it so that 0.5 is chance and 1 is perfect (McClish).
#' @param x Object returned by the function.
#' @param add Add to an existing plot?
#' @param ... Graphical parameters.
#' @return Object of class `omniml_roc` or `omniml_pr`; `curve` holds the
#'   coordinates.
#' @examples
#' d <- sim_patients(1000, seed = 1)
#' r <- roc_curve(d$event5y, attr(d, "risk")); r
#' plot(r)
#' pr_curve(d$event5y, attr(d, "risk"))
#' @export
roc_curve <- function(y, p, fpr_max = 1, conf = 0.95) {
  z <- .check_yp(y, p, prob = FALSE)
  if (length(unique(z$y)) < 2) stop("both classes are required")
  r <- .cum_counts(z$y, z$p); n1 <- sum(z$y); n0 <- length(z$y) - n1
  cur <- data.frame(threshold = c(Inf, r$threshold), fpr = c(0, r$fp / n0), tpr = c(0, r$tp / n1))
  ci <- if (min(n1, n0) > 1) .delong_ci(z$y, z$p, conf) else c(.auc(z$y, z$p), NA, NA, NA)
  pa <- NULL
  if (fpr_max < 1) {
    k <- cur$fpr <= fpr_max
    x <- c(cur$fpr[k], fpr_max)
    j <- sum(k)
    t_end <- if (cur$fpr[j] == fpr_max) cur$tpr[j] else cur$tpr[j] +
      (cur$tpr[j + 1] - cur$tpr[j]) * (fpr_max - cur$fpr[j]) / (cur$fpr[j + 1] - cur$fpr[j])
    v <- c(cur$tpr[k], t_end)
    area <- sum(diff(x) * (head(v, -1) + v[-1]) / 2); lo <- fpr_max^2 / 2
    pa <- c(pauc = area, pauc_std = 0.5 * (1 + (area - lo) / (fpr_max - lo)))
  }
  structure(list(curve = cur, auc = ci[1], se = ci[4], ci = ci[2:3], partial = pa,
                 fpr_max = fpr_max, n1 = n1, n0 = n0, conf = conf), class = "omniml_roc")
}

#' @export
print.omniml_roc <- function(x, digits = 3, ...) {
  f <- function(v) formatC(v, digits = digits, format = "f")
  cat("ROC curve:", x$n1, "events,", x$n0, "non-events\n")
  cat("AUC = ", f(x$auc), ", SE = ", f(x$se), ", ", 100 * x$conf, "% CI ", f(x$ci[1]), " to ",
      f(x$ci[2]), " (DeLong)\n", sep = "")
  if (!is.null(x$partial))
    cat("Partial AUC (FPR <= ", x$fpr_max, ") = ", f(x$partial[1]), ", standardised ",
        f(x$partial[2]), "\n", sep = "")
  invisible(x)
}

#' @rdname roc_curve
#' @export
plot.omniml_roc <- function(x, add = FALSE, ...) {
  a <- .arg(list(...), list(col = .pal[1], lwd = 2, lty = 1))
  if (!add) {
    b <- .arg(a[!names(a) %in% c("col", "lwd", "lty")],
              list(xlab = .lab("fpr"), ylab = .lab("tpr"), main = ""))
    do.call(plot, c(list(0:1, 0:1, type = "n", asp = 1), b))
    abline(0, 1, lty = 3, col = "gray50")
  }
  do.call(lines, c(list(x$curve$fpr, x$curve$tpr), a[c("col", "lwd", "lty")]))
  invisible(x)
}

#' @rdname roc_curve
#' @export
pr_curve <- function(y, p) {
  z <- .check_yp(y, p, prob = FALSE)
  if (!any(z$y == 1)) stop("no events")
  r <- .cum_counts(z$y, z$p)
  structure(list(curve = data.frame(threshold = r$threshold, recall = r$tp / sum(z$y),
                                    precision = r$tp / (r$tp + r$fp)),
                 ap = .ap(z$y, z$p), prevalence = mean(z$y)), class = "omniml_pr")
}

#' @export
print.omniml_pr <- function(x, digits = 3, ...) {
  cat("Precision-recall curve: average precision = ", round(x$ap, digits),
      " (prevalence ", round(x$prevalence, digits), ")\n", sep = "")
  invisible(x)
}

#' @rdname roc_curve
#' @export
plot.omniml_pr <- function(x, add = FALSE, ...) {
  a <- .arg(list(...), list(col = .pal[1], lwd = 2, lty = 1))
  if (!add) {
    b <- .arg(a[!names(a) %in% c("col", "lwd", "lty")],
              list(xlab = .lab("recall"), ylab = .lab("precision"), main = ""))
    do.call(plot, c(list(0:1, 0:1, type = "n"), b))
    abline(h = x$prevalence, lty = 3, col = "gray50")
  }
  do.call(lines, c(list(x$curve$recall, x$curve$precision, type = "s"),
                   a[c("col", "lwd", "lty")]))
  invisible(x)
}

#' Choose a classification threshold
#'
#' Use development data only; the performance at the chosen threshold must be
#' assessed on other data.
#'
#' @inheritParams class_metrics
#' @param method `"cost"` minimises the empirical cost, `"youden"` maximises
#'   sensitivity + specificity - 1, `"f1"` maximises the F1 score and
#'   `"sensitivity"` takes the largest threshold with at least `target`
#'   sensitivity.
#' @param cost_fp,cost_fn Costs of a false positive and a false negative.
#' @param target Required sensitivity.
#' @return List with the `threshold`, its `value` and, for costs, the
#'   `theoretical` threshold `cost_fp / (cost_fp + cost_fn)`, optimal for
#'   perfectly calibrated probabilities.
#' @examples
#' d <- sim_patients(1000, seed = 1)
#' choose_threshold(d$event5y, attr(d, "risk"), "cost", cost_fn = 4)
#' @export
choose_threshold <- function(y, p, method = c("cost", "youden", "f1", "sensitivity"),
                             cost_fp = 1, cost_fn = 1, target = 0.9) {
  method <- match.arg(method); z <- .check_yp(y, p, prob = FALSE)
  r <- .cum_counts(z$y, z$p); n1 <- sum(z$y); n0 <- length(z$y) - n1
  thr <- c(Inf, r$threshold); tp <- c(0, r$tp); fp <- c(0, r$fp)
  v <- switch(method,
    cost = -(cost_fp * fp + cost_fn * (n1 - tp)) / length(z$y),
    youden = tp / n1 - fp / n0, f1 = 2 * tp / (tp + fp + n1),
    sensitivity = ifelse(tp / n1 >= target, 1 - fp / n0, -Inf))
  i <- which.max(v)
  out <- list(method = method, threshold = thr[i],
              value = if (method == "cost") -v[i] else v[i])
  if (method == "cost") out$theoretical <- cost_fp / (cost_fp + cost_fn)
  out
}

#' Expected cost of a decision threshold
#'
#' @inheritParams choose_threshold
#' @param threshold Vector of thresholds.
#' @return Mean cost per observation at each threshold.
#' @examples
#' d <- sim_patients(1000, seed = 1)
#' decision_cost(d$event5y, attr(d, "risk"), c(0.2, 0.5), cost_fn = 4)
#' @export
decision_cost <- function(y, p, threshold, cost_fp = 1, cost_fn = 1) {
  z <- .check_yp(y, p, prob = FALSE)
  vapply(threshold, function(c)
    mean(cost_fp * (z$y == 0 & z$p >= c) + cost_fn * (z$y == 1 & z$p < c)), 0)
}

# ---- calibration ---------------------------------------------------------------
.cal_coef <- function(y, p, eps = 1e-12) {
  l <- qlogis(pmin(pmax(p, eps), 1 - eps))
  a <- suppressWarnings(glm(y ~ offset(l), family = binomial()))
  s <- if (length(unique(l)) > 1) suppressWarnings(glm(y ~ l, family = binomial())) else NULL
  c(intercept = unname(coef(a)[1]), intercept_se = sqrt(stats::vcov(a)[1, 1]),
    slope = if (is.null(s)) NA else unname(coef(s)[2]),
    slope_se = if (is.null(s)) NA else sqrt(stats::vcov(s)[2, 2]),
    joint_intercept = if (is.null(s)) NA else unname(coef(s)[1]))
}
.cal_bins <- function(y, p, bins = 10) {
  br <- unique(quantile(p, seq(0, 1, length.out = bins + 1), names = FALSE))
  g <- if (length(br) < 2) factor(rep(1, length(p))) else cut(p, br, include.lowest = TRUE)
  k <- tapply(y, g, length); keep <- !is.na(k)
  e <- tapply(y, g, sum)[keep]; k <- k[keep]
  ci <- t(mapply(.wilson, e, k))
  data.frame(n = as.vector(k), pred = as.vector(tapply(p, g, mean)[keep]),
             obs = as.vector(e / k), lower = ci[, 1], upper = ci[, 2])
}

#' Calibration of predicted probabilities
#'
#' Calibration-in-the-large is the intercept of a logistic model with the logit
#' of the prediction as an offset (target 0). The slope is the coefficient of
#' the logit of the prediction (target 1); a slope below one indicates
#' predictions that are too extreme.
#'
#' @inheritParams prob_metrics
#' @param smooth Add a loess estimate of the calibration curve?
#' @param span Span of the loess smoother.
#' @param x Object returned by `calibration()`.
#' @param add Add the curve to an existing plot?
#' @param ... Graphical parameters.
#' @return Object of class `omniml_calibration`.
#' @examples
#' d <- sim_patients(2000, seed = 1); p <- attr(d, "risk")
#' plot(calibration(d$event5y, plogis(1.7 * qlogis(p))))
#' @export
calibration <- function(y, p, bins = 10, smooth = TRUE, span = 0.75) {
  z <- .check_yp(y, p); b <- .cal_bins(z$y, z$p, bins)
  s <- NULL
  if (smooth && length(unique(z$p)) > 10) {
    f <- suppressWarnings(loess(y ~ p, data = data.frame(y = z$y, p = z$p), span = span,
                                control = loess.control(statistics = "approximate")))
    g <- seq(min(z$p), max(z$p), length.out = 100)
    s <- data.frame(p = g, obs = pmin(pmax(predict(f, data.frame(p = g)), 0), 1))
  }
  structure(list(coef = .cal_coef(z$y, z$p), bins = b, smooth = s,
                 ece = sum(b$n / sum(b$n) * abs(b$obs - b$pred)),
                 observed = mean(z$y), predicted = mean(z$p)), class = "omniml_calibration")
}

#' @export
print.omniml_calibration <- function(x, digits = 3, ...) {
  q <- qnorm(0.975); k <- x$coef
  tab <- rbind(`calibration-in-the-large` = c(k[1], k[1] - q * k[2], k[1] + q * k[2], 0),
               `calibration slope` = c(k[3], k[3] - q * k[4], k[3] + q * k[4], 1))
  colnames(tab) <- c("estimate", "lower", "upper", "ideal")
  cat("Observed event rate", round(x$observed, digits), " mean prediction",
      round(x$predicted, digits), "\n")
  print(round(tab, digits)); cat("ECE (", nrow(x$bins), " bins) = ", round(x$ece, digits), "\n",
                                 sep = "")
  invisible(x)
}

#' @rdname calibration
#' @export
plot.omniml_calibration <- function(x, add = FALSE, ...) {
  a <- .arg(list(...), list(col = .pal[1], pch = 16, lty = 1, lwd = 2))
  own <- c("col", "pch", "lty", "lwd", "legend"); leg <- !identical(a$legend, FALSE)
  if (!add) {
    lim <- c(0, min(1, 1.05 * max(x$bins$upper, x$bins$pred)))
    b <- .arg(a[!names(a) %in% own],
              list(xlab = .lab("pred"), ylab = .lab("obsrate"), main = "", xlim = lim, ylim = lim))
    do.call(plot, c(list(NA), b)); abline(0, 1, lty = 3, col = "gray40")
  }
  segments(x$bins$pred, x$bins$lower, x$bins$pred, x$bins$upper, col = a$col)
  points(x$bins$pred, x$bins$obs, pch = a$pch, col = a$col)
  if (!is.null(x$smooth)) lines(x$smooth$p, x$smooth$obs, col = a$col, lty = a$lty, lwd = a$lwd)
  if (!add && leg)
    legend("topleft", c(.lab("ideal"), .lab("binned"), if (!is.null(x$smooth)) .lab("smooth")),
           lty = c(3, 1, a$lty), pch = c(NA, a$pch, NA), lwd = c(1, 1, a$lwd),
           col = c("gray40", a$col, a$col), bty = "n")
  invisible(x)
}

#' Recalibrate probabilities
#'
#' Fits a logistic recalibration model on validation data and returns a
#' function that transforms new predictions.
#'
#' @inheritParams prob_metrics
#' @param method `"intercept"` updates the intercept only; `"logistic"` updates
#'   intercept and slope.
#' @return A function of a probability vector with attribute `"coef"`.
#' @examples
#' d <- sim_patients(2000, seed = 1); p <- plogis(1.7 * qlogis(attr(d, "risk")))
#' f <- recalibrate(d$event5y, p)
#' prob_metrics(d$event5y, f(p))[c("cal_intercept", "cal_slope")]
#' @export
recalibrate <- function(y, p, method = c("logistic", "intercept")) {
  method <- match.arg(method); z <- .check_yp(y, p); k <- .cal_coef(z$y, z$p)
  cf <- if (method == "intercept") c(k[["intercept"]], 1) else c(k[["joint_intercept"]], k[["slope"]])
  f <- function(p) plogis(cf[1] + cf[2] * qlogis(p))
  attr(f, "coef") <- setNames(cf, c("intercept", "slope"))
  f
}

#' Decomposition of the Brier score
#'
#' Murphy's decomposition over groups with a common prediction:
#' Brier = reliability - resolution + uncertainty. For binned predictions the
#' bin mean replaces the prediction, and the remainder due to variation within
#' bins is reported as `within`.
#'
#' @inheritParams prob_metrics
#' @param bins Number of equal-frequency bins, or `NULL` to group identical
#'   predictions.
#' @return Named vector.
#' @examples
#' d <- sim_patients(2000, seed = 1)
#' brier_decomp(d$event5y, attr(d, "risk"))
#' @export
brier_decomp <- function(y, p, bins = 10) {
  z <- .check_yp(y, p); y <- z$y; p <- z$p
  g <- if (is.null(bins)) factor(p) else {
    br <- unique(quantile(p, seq(0, 1, length.out = bins + 1), names = FALSE))
    if (length(br) < 2) factor(rep(1, length(p))) else cut(p, br, include.lowest = TRUE)
  }
  pb <- ave(p, g); yb <- ave(as.numeric(y), g); m <- mean(y)
  rel <- mean((pb - yb)^2); res <- mean((yb - m)^2); unc <- m * (1 - m); b <- mean((y - p)^2)
  c(brier = b, reliability = rel, resolution = res, uncertainty = unc,
    within = b - (rel - res + unc))
}

#' Decision curve analysis
#'
#' Net benefit of intervening when the predicted risk is at least the threshold
#' probability, compared with treating all or nobody.
#'
#' @inheritParams class_metrics
#' @param p Probability vector or a named list of probability vectors.
#' @param thresholds Threshold probabilities in (0, 1).
#' @param x Object returned by the function.
#' @param ... Graphical parameters.
#' @return Object of class `omniml_dca`: a data frame with the net benefit of
#'   every strategy.
#' @examples
#' d <- sim_patients(2000, seed = 1)
#' plot(decision_curve(d$event5y, attr(d, "risk")))
#' @export
decision_curve <- function(y, p, thresholds = seq(0.01, 0.5, by = 0.01)) {
  if (any(thresholds <= 0 | thresholds >= 1)) stop("'thresholds' must lie in (0, 1)")
  if (!is.list(p)) p <- list(model = p)
  if (is.null(names(p))) names(p) <- paste0("model", seq_along(p))
  y <- .y01(y); n <- length(y); w <- thresholds / (1 - thresholds)
  nb <- function(q) vapply(seq_along(thresholds), function(j) {
    h <- q >= thresholds[j]; sum(h & y == 1) / n - sum(h & y == 0) / n * w[j] }, 0)
  out <- data.frame(threshold = thresholds,
                    lapply(p, function(q) nb(.check_yp(y, q)$p)),
                    treat_all = mean(y) - (1 - mean(y)) * w, treat_none = 0, check.names = FALSE)
  structure(out, class = c("omniml_dca", "data.frame"), models = names(p))
}

#' @rdname decision_curve
#' @export
plot.omniml_dca <- function(x, ...) {
  m <- attr(x, "models"); prev <- max(unlist(x[m]), x$treat_all)
  a <- .arg(list(...), list(xlab = .lab("thr"), ylab = .lab("nb"), main = "",
                            ylim = c(-0.15, 1.1) * prev))
  do.call(plot, c(list(x$threshold, x$treat_all, type = "l", col = "gray50", lty = 2, lwd = 1.5), a))
  abline(h = 0, lty = 3, col = "gray50")
  for (j in seq_along(m)) lines(x$threshold, x[[m[j]]], col = .pal[j], lwd = 2)
  lab <- if (identical(m, "model")) .lab("model") else m
  legend("topright", c(lab, .lab("all"), .lab("none")), bty = "n",
         col = c(.pal[seq_along(m)], "gray50", "gray50"), lty = c(rep(1, length(m)), 2, 3),
         lwd = c(rep(2, length(m)), 1.5, 1))
  invisible(x)
}
