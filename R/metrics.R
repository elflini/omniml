#' Performance measures for continuous outcomes
#'
#' @param y Observed values.
#' @param yhat Predicted values.
#' @param reference Reference prediction for `R2`; the default is the mean of
#'   `y`. Use the training mean to mimic deployment.
#' @param history Training series in time order; when given, the mean absolute
#'   scaled error (`MASE`) relative to the one-step naive forecast is added.
#' @return Named numeric vector. `ME` is `mean(y - yhat)`: positive values
#'   indicate underprediction. `MAPE` is `NA` when some `y` equals zero and
#'   `MSLE` is `NA` when a value is below or equal to -1.
#' @examples
#' f <- lm(mpg ~ wt, mtcars)
#' reg_metrics(mtcars$mpg, fitted(f))
#' @export
reg_metrics <- function(y, yhat, reference = mean(y), history = NULL) {
  .check_yhat(y, yhat)
  e <- y - yhat; den <- abs(y) + abs(yhat)
  out <- c(ME = mean(e), MAE = mean(abs(e)), MSE = mean(e^2), RMSE = sqrt(mean(e^2)),
    MedAE = median(abs(e)), R2 = 1 - sum(e^2) / sum((y - reference)^2),
    MAPE = if (any(y == 0)) NA else 100 * mean(abs(e / y)),
    sMAPE = 100 * mean(ifelse(den == 0, 0, 2 * abs(e) / den)),
    MSLE = if (any(y <= -1) || any(yhat <= -1)) NA else mean((log1p(y) - log1p(yhat))^2))
  if (!is.null(history)) out <- c(out, MASE = mean(abs(e)) / mean(abs(diff(history))))
  out
}

#' Quantile and interval predictions
#'
#' `pinball_loss()` is the mean check loss at level `tau`. `interval_metrics()`
#' reports the coverage with a Wilson interval, the mean width and the mean
#' interval score of central prediction intervals.
#'
#' @param y Observed values.
#' @param q Predicted quantiles.
#' @param tau Quantile level in (0, 1).
#' @param lower,upper Interval limits.
#' @param level Nominal coverage.
#' @return A number or a named vector.
#' @examples
#' set.seed(1); y <- rnorm(200)
#' interval_metrics(y, -1.96, 1.96, 0.95)
#' @export
pinball_loss <- function(y, q, tau) {
  if (tau <= 0 || tau >= 1) stop("'tau' must lie in (0, 1)")
  if (length(q) != 1) .same_length(y = y, q = q, na = TRUE)
  mean(ifelse(y >= q, tau * (y - q), (1 - tau) * (q - y)))
}

#' @rdname pinball_loss
#' @export
interval_metrics <- function(y, lower, upper, level = 0.95) {
  .same_length(y = y, na = TRUE); for (b in list(lower, upper)) if (length(b) != 1) .same_length(y = y, bound = b, na = TRUE)
  if (any(lower > upper)) stop("'lower' exceeds 'upper'")
  a <- 1 - level; inside <- y >= lower & y <= upper
  ci <- .wilson(sum(inside), length(y))
  c(nominal = level, coverage = mean(inside), cover_lo = ci[1], cover_hi = ci[2],
    width = mean(rep_len(upper - lower, length(y))),
    score = mean((upper - lower) + 2 / a * (lower - y) * (y < lower) +
                   2 / a * (y - upper) * (y > upper)))
}

#' Confusion matrix and threshold-based measures
#'
#' @param y Binary outcome (0/1, logical or two-level factor).
#' @param p Predicted probability or score.
#' @param threshold Observations with `p >= threshold` are classified positive.
#' @param prevalence Optional target prevalence at which `PPV` and `NPV` are
#'   recomputed with Bayes' theorem.
#' @param beta Weight of recall in the F-beta score.
#' @param conf Confidence level of the Wilson intervals.
#' @return Object of class `omniml_confusion` with the `table`, a named vector
#'   `metrics` and a matrix `ci`.
#' @examples
#' d <- sim_patients(1000, seed = 1)
#' class_metrics(d$event5y, attr(d, "risk"), threshold = 0.2)
#' @export
class_metrics <- function(y, p, threshold = 0.5, prevalence = NULL, beta = 1, conf = 0.95) {
  z <- .check_yp(y, p, prob = FALSE)
  hat <- as.integer(z$p >= threshold)
  tp <- sum(hat & z$y); fp <- sum(hat & !z$y); fn <- sum(!hat & z$y); tn <- sum(!hat & !z$y)
  n <- length(z$y); se <- .div(tp, tp + fn); sp <- .div(tn, tn + fp)
  ppv <- .div(tp, tp + fp); npv <- .div(tn, tn + fn); acc <- (tp + tn) / n
  if (!is.null(prevalence)) {
    ppv <- .div(se * prevalence, se * prevalence + (1 - sp) * (1 - prevalence))
    npv <- .div(sp * (1 - prevalence), sp * (1 - prevalence) + (1 - se) * prevalence)
  }
  pe <- ((tp + fp) / n) * ((tp + fn) / n) + ((tn + fn) / n) * ((tn + fp) / n)
  md <- sqrt(as.numeric(tp + fp) * (tp + fn)) * sqrt(as.numeric(tn + fp) * (tn + fn))
  m <- c(accuracy = acc, sensitivity = se, specificity = sp, PPV = ppv, NPV = npv,
         balanced_accuracy = (se + sp) / 2,
         F = .div((1 + beta^2) * tp, (1 + beta^2) * tp + beta^2 * fn + fp),
         MCC = .div(as.numeric(tp) * tn - as.numeric(fp) * fn, md),
         kappa = .div(acc - pe, 1 - pe))
  names(m)[7] <- if (beta == 1) "F1" else paste0("F", beta)
  ci <- rbind(accuracy = .wilson(tp + tn, n, conf), sensitivity = .wilson(tp, tp + fn, conf),
              specificity = .wilson(tn, tn + fp, conf), PPV = .wilson(tp, tp + fp, conf),
              NPV = .wilson(tn, tn + fn, conf))
  if (!is.null(prevalence)) ci[c("PPV", "NPV"), ] <- NA
  colnames(ci) <- c("lower", "upper")
  structure(list(table = matrix(c(tp, fn, fp, tn), 2, dimnames = list(
    predicted = c("1", "0"), observed = c("1", "0"))), metrics = m, ci = ci,
    threshold = threshold, prevalence = prevalence), class = "omniml_confusion")
}

#' @export
print.omniml_confusion <- function(x, digits = 3, ...) {
  cat("Threshold:", format(x$threshold, digits = digits), "\n")
  print(x$table)
  out <- cbind(estimate = x$metrics, lower = NA, upper = NA)
  out[rownames(x$ci), 2:3] <- x$ci
  if (!is.null(x$prevalence))
    cat("PPV and NPV at prevalence", format(x$prevalence), "\n")
  cat("\n"); print(round(out, digits), na.print = "")
  invisible(x)
}

#' Probability predictions for a binary outcome
#'
#' @inheritParams class_metrics
#' @param p Predicted probabilities.
#' @param reference Reference probability for the Brier skill score; the
#'   default is the event rate of `y`.
#' @param bins Number of equal-frequency bins for the expected calibration error.
#' @return Named vector with the log loss, Brier score, Brier skill score, area
#'   under the ROC curve, average precision, calibration-in-the-large
#'   (`cal_intercept`, offset model), calibration slope and the binned expected
#'   calibration error.
#' @examples
#' d <- sim_patients(1000, seed = 1)
#' prob_metrics(d$event5y, attr(d, "risk"))
#' @export
prob_metrics <- function(y, p, reference = mean(.y01(y)), bins = 10) {
  z <- .check_yp(y, p); y <- z$y; p <- z$p
  cal <- .cal_coef(y, p); b <- .cal_bins(y, p, bins)
  br <- mean((y - p)^2)
  c(logloss = .logloss(y, p), brier = br, brier_skill = 1 - br / mean((y - reference)^2),
    auc = .auc(y, p), ap = .ap(y, p), cal_intercept = cal[["intercept"]],
    cal_slope = cal[["slope"]], ece = sum(b$n / sum(b$n) * abs(b$obs - b$pred)))
}

.logloss <- function(y, p) -mean(ifelse(y == 1, log(p), log1p(-p)))

.auc <- function(y, p) {
  n1 <- sum(y == 1); n0 <- length(y) - n1
  if (n1 == 0 || n0 == 0) return(NA_real_)
  (sum(rank(p)[y == 1]) - n1 * (n1 + 1) / 2) / n1 / n0
}

.ap <- function(y, p) {
  if (!any(y == 1)) return(NA_real_)
  r <- .cum_counts(y, p)
  sum(diff(c(0, r$tp)) * r$tp / (r$tp + r$fp)) / sum(y)
}

.cum_counts <- function(y, p) {
  o <- order(-p); last <- !duplicated(p[o], fromLast = TRUE)
  list(threshold = p[o][last], tp = cumsum(y[o])[last], fp = cumsum(1 - y[o])[last])
}

# ---- registry used by resampling, tuning and comparison ----------------------

.metric_table <- list(
  mse = list(f = function(y, p) mean((y - p)^2), max = FALSE, loss = function(y, p) (y - p)^2),
  rmse = list(f = function(y, p) sqrt(mean((y - p)^2)), max = FALSE),
  mae = list(f = function(y, p) mean(abs(y - p)), max = FALSE, loss = function(y, p) abs(y - p)),
  r2 = list(f = function(y, p) 1 - sum((y - p)^2) / sum((y - mean(y))^2), max = TRUE),
  brier = list(f = function(y, p) mean((.y01(y) - p)^2), max = FALSE,
               loss = function(y, p) (.y01(y) - p)^2),
  logloss = list(f = function(y, p) .logloss(.y01(y), p), max = FALSE,
                 loss = function(y, p) -ifelse(.y01(y) == 1, log(p), log1p(-p))),
  error = list(f = function(y, p) mean((p >= 0.5) != .y01(y)), max = FALSE,
               loss = function(y, p) as.numeric((p >= 0.5) != .y01(y))),
  accuracy = list(f = function(y, p) mean((p >= 0.5) == .y01(y)), max = TRUE),
  auc = list(f = function(y, p) .auc(.y01(y), p), max = TRUE),
  ap = list(f = function(y, p) .ap(.y01(y), p), max = TRUE),
  mlogloss = list(f = function(y, p) mean(.mll(y, p)), max = FALSE, loss = function(y, p) .mll(y, p)),
  mbrier = list(f = function(y, p) mean(.mbs(y, p)), max = FALSE, loss = function(y, p) .mbs(y, p)),
  error_rate = list(f = function(y, p) mean(.mcl(p) != as.character(y)), max = FALSE,
                    loss = function(y, p) as.numeric(.mcl(p) != as.character(y))),
  macro_f1 = list(f = function(y, p) multiclass_metrics(factor(as.character(y), colnames(p)),
                                                        .mcl(p))$average["macro", "F1"], max = TRUE)
)
# class probability matrices with column names
.mcheck <- function(y, p) {
  if (!is.matrix(p) || is.null(colnames(p))) stop("this metric needs a matrix of class probabilities")
  i <- match(as.character(y), colnames(p)); if (anyNA(i)) stop("observed class without a predicted probability")
  i
}
.mll <- function(y, p) -log(p[cbind(seq_along(y), .mcheck(y, p))])
.mbs <- function(y, p) rowSums((p - outer(.mcheck(y, p), seq_len(ncol(p)), "=="))^2)
.mcl <- function(p) colnames(p)[max.col(p, "first")]

#' Metrics available by name
#'
#' Names accepted by the `metric` and `metrics` arguments. A function
#' `(y, p)` can be used instead of a name. `mlogloss`, `mbrier`, `error_rate`
#' and `macro_f1` are for matrices of class probabilities.
#'
#' @return Data frame with the name, the direction and whether the metric is an
#'   average of losses per observation.
#' @examples
#' metric_names()
#' @export
metric_names <- function() data.frame(
  metric = names(.metric_table),
  better = ifelse(vapply(.metric_table, `[[`, NA, "max"), "larger", "smaller"),
  pointwise = vapply(.metric_table, function(m) !is.null(m$loss), NA), row.names = NULL)

.metric <- function(m, maximize = FALSE) {
  if (is.function(m)) return(list(f = m, max = maximize, name = "custom"))
  if (!is.character(m) || length(m) != 1 || !m %in% names(.metric_table))
    stop("unknown metric; see metric_names()")
  c(.metric_table[[m]], name = m)
}

#' Multiclass classification measures
#'
#' @param y True classes.
#' @param pred Predicted classes, or a matrix of class probabilities with
#'   column names.
#' @return Object of class `omniml_multiclass`: confusion `table` (rows are
#'   predictions), `by_class` measures, `average` (macro, weighted, micro),
#'   `overall` accuracy, kappa and, for probabilities, the Brier score and log
#'   loss.
#' @examples
#' multiclass_metrics(iris$Species, sample(iris$Species))
#' @export
multiclass_metrics <- function(y, pred) {
  prob <- NULL
  if (is.matrix(pred) || is.data.frame(pred)) {
    prob <- as.matrix(pred)
    if (is.null(colnames(prob))) stop("the probability matrix needs column names")
    if (any(abs(rowSums(prob) - 1) > 1e-6)) stop("class probabilities must sum to one")
    pred <- colnames(prob)[max.col(prob, ties.method = "first")]
  }
  lev <- if (is.factor(y)) levels(y) else sort(unique(c(as.character(y), as.character(pred))))
  if (!all(as.character(pred) %in% lev)) stop("predicted class not among the true classes")
  tab <- table(predicted = factor(pred, lev), observed = factor(y, lev))
  tp <- diag(tab); np <- rowSums(tab); nt <- colSums(tab); n <- sum(tab)
  prec <- ifelse(np == 0, 0, tp / np); rec <- ifelse(nt == 0, NA, tp / nt)
  f1 <- 2 * tp / (np + nt)
  by <- cbind(n = nt, precision = prec, recall = rec, F1 = f1)
  w <- nt / n; micro <- sum(tp) / n; pe <- sum(np * nt) / n^2
  avg <- rbind(macro = colMeans(by[, -1], na.rm = TRUE),
               weighted = colSums(by[, -1] * w, na.rm = TRUE), micro = rep(micro, 3))
  ov <- c(accuracy = micro, kappa = (micro - pe) / (1 - pe))
  if (!is.null(prob))
    ov <- c(ov, brier = mean(.mbs(y, prob)), logloss = -mean(log(prob[cbind(seq_along(y), match(as.character(y), colnames(prob)))])))
  structure(list(table = tab, by_class = by, average = avg, overall = ov),
            class = "omniml_multiclass")
}

#' @export
print.omniml_multiclass <- function(x, digits = 3, ...) {
  print(x$table); cat("\n"); print(round(x$by_class, digits)); cat("\n")
  print(round(x$average, digits)); cat("\n"); print(round(x$overall, digits))
  invisible(x)
}

#' Ranking measures
#'
#' @param relevance Non-negative relevance (0/1 or graded).
#' @param score Score; items are ranked by decreasing score.
#' @param k Vector of cut-offs.
#' @return Data frame with precision, recall, DCG and NDCG at each `k`.
#'   An item counts as relevant for precision and recall when `relevance > 0`.
#' @examples
#' rank_metrics(c(3, 2, 0, 1, 0), c(0.9, 0.4, 0.8, 0.3, 0.1), k = c(1, 3, 5))
#' @export
rank_metrics <- function(relevance, score, k = c(5, 10)) {
  if (any(relevance < 0)) stop("'relevance' must be non-negative")
  if (any(k > length(score))) stop("'k' exceeds the number of items")
  r <- relevance[order(-score)]; ideal <- sort(relevance, decreasing = TRUE)
  dcg <- function(v, k) sum((2^v[seq_len(k)] - 1) / log2(seq_len(k) + 1))
  data.frame(k = k, precision = vapply(k, function(j) mean(r[seq_len(j)] > 0), 0),
    recall = vapply(k, function(j) sum(r[seq_len(j)] > 0) / sum(r > 0), 0),
    DCG = vapply(k, dcg, 0, v = r),
    NDCG = vapply(k, function(j) .div(dcg(r, j), dcg(ideal, j)), 0))
}

#' Basic measures for right-censored outcomes
#'
#' `harrell_c()` is the proportion of usable pairs whose predicted risks are
#' ordered like the observed times (ties in the prediction count one half).
#' `brier_surv()` is the Brier score at time `t` weighted by the inverse
#' probability of censoring, estimated with the Kaplan-Meier method.
#'
#' @param time Follow-up time.
#' @param event Event indicator (1 = event, 0 = censored).
#' @param risk Risk score; larger values mean earlier events.
#' @param surv Predicted probability of surviving beyond `t`.
#' @param t Evaluation time.
#' @return A number.
#' @examples
#' set.seed(1); x <- rnorm(100)
#' t <- rexp(100, exp(x)); c <- rexp(100, 0.5)
#' harrell_c(pmin(t, c), t <= c, x)
#' @export
harrell_c <- function(time, event, risk) {
  .same_length(time = time, event = event, risk = risk); event <- as.integer(event); conc <- 0; use <- 0
  for (i in which(event == 1)) {
    j <- time > time[i] | (time == time[i] & event == 0)
    use <- use + sum(j)
    conc <- conc + sum(risk[i] > risk[j]) + 0.5 * sum(risk[i] == risk[j])
  }
  .div(conc, use)
}

#' @rdname harrell_c
#' @export
brier_surv <- function(time, event, surv, t) {
  if (length(surv) != 1) .same_length(time = time, surv = surv); .same_length(time = time, event = event)
  event <- as.integer(event); surv <- rep_len(surv, length(time))
  G <- .km_censor(time, event)
  dead <- time <= t & event == 1; alive <- time > t
  Gt <- G(t); if (any(alive) && Gt == 0) stop("no follow-up beyond 't'")
  w <- numeric(length(time))
  w[dead] <- 1 / G(time[dead], left = TRUE); w[alive] <- 1 / Gt
  mean(w * (as.numeric(alive) - surv)^2)
}

.km_censor <- function(time, event) {
  cens <- sort(time[event == 0]); tt <- unique(cens)
  d <- tabulate(match(cens, tt))
  # events precede censorings at tied times
  risk <- length(time) - findInterval(tt, sort(time)) + d
  S <- cumprod(1 - d / risk)
  function(t, left = FALSE) {
    k <- if (left) findInterval(t, tt, left.open = TRUE) else findInterval(t, tt)
    c(1, S)[k + 1]
  }
}

#' Performance by subgroup or period
#'
#' @inheritParams class_metrics
#' @param group Grouping variable, for example sex, hospital or calendar period.
#' @param threshold Classification threshold.
#' @return Data frame with one row per group and one for the whole sample:
#'   sizes, observed and mean predicted risk, AUC with DeLong limits, Brier
#'   score, calibration intercept, sensitivity and specificity.
#' @examples
#' d <- sim_patients(1000, seed = 1)
#' subgroup_metrics(d$event5y, attr(d, "risk"), d$smoke, threshold = 0.2)
#' @export
subgroup_metrics <- function(y, p, group, threshold = 0.5, conf = 0.95) {
  z <- .check_yp(y, p); .same_length(y = y, group = group); group <- factor(group)
  one <- function(i, g) {
    y <- z$y[i]; p <- z$p[i]; both <- length(unique(y)) == 2
    r <- if (both && min(table(y)) > 1) .delong_ci(y, p, conf) else c(.auc(y, p), NA, NA)
    c <- class_metrics(y, p, threshold)$metrics
    data.frame(group = g, n = length(y), events = sum(y), observed = mean(y),
      predicted = mean(p), auc = r[1], auc_lo = r[2], auc_hi = r[3],
      brier = mean((y - p)^2),
      cal_intercept = if (both) .cal_coef(y, p)[["intercept"]] else NA,
      sensitivity = c[["sensitivity"]], specificity = c[["specificity"]])
  }
  out <- do.call(rbind, c(lapply(levels(group), function(g) one(which(group == g), g)),
                          list(one(seq_along(z$y), "(all)"))))
  rownames(out) <- NULL
  out
}
