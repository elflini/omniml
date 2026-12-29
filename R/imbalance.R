#' Rebalance the classes of a training set
#'
#' * `"under"`: random undersampling of the majority class.
#' * `"over"`: random oversampling (with replacement) of the minority class.
#' * `"smote"`: synthetic minority observations between a minority observation
#'   and one of its `k` nearest minority neighbours (standardised predictors).
#'   Numeric predictors only; values of binary predictors become fractional.
#'
#' `step_balance()` is the corresponding pipeline step. It changes the training
#' rows only; new data are never resampled. Rebalancing changes the event rate
#' of the training data, so that predicted probabilities have to be corrected
#' with [prior_correct()] or recalibrated.
#'
#' @param data Data frame.
#' @param outcome Name of the binary outcome.
#' @param method `"under"`, `"over"` or `"smote"`.
#' @param ratio Desired number of minority observations per majority observation.
#' @param k Number of neighbours for `"smote"`.
#' @param seed Random seed.
#' @return A data frame with changed class frequencies, or a pipeline step.
#' @examples
#' d <- sim_patients(1000, noise = 0, seed = 1)
#' table(balance_classes(d, "event5y", "under", seed = 1)$event5y)
#' p <- ml_pipeline(step_balance("smote"), learner_logistic())
#' cv_evaluate(p, event5y ~ ., d, rs_cv(d, 5, strata = "event5y", seed = 1), "auc")
#' @export
balance_classes <- function(data, outcome, method = c("under", "over", "smote"), ratio = 1,
                            k = 5, seed = NULL) {
  method <- match.arg(method); y <- .y01(data[[outcome]]); n1 <- sum(y); n0 <- length(y) - n1
  if (min(n0, n1) == 0) stop("both classes are required")
  if (ratio <= 0 || ratio > 1) stop("'ratio' must lie in (0, 1]")
  mino <- which(y == as.integer(n1 <= n0)); majo <- setdiff(seq_along(y), mino)
  if (length(mino) / length(majo) >= ratio) return(data)
  .with_seed(seed, {
    if (method == "under") {
      keep <- .resample_vec(majo, round(length(mino) / ratio))
      return(data[sort(c(mino, keep)), , drop = FALSE])
    }
    add <- round(ratio * length(majo)) - length(mino)
    if (method == "over")
      return(data[c(seq_along(y), .resample_vec(mino, add, replace = TRUE)), , drop = FALSE])
    v <- setdiff(names(data), outcome)
    if (!all(vapply(data[v], is.numeric, NA))) stop("SMOTE needs numeric predictors")
    if (length(mino) < 2) stop("SMOTE needs at least two minority observations")
    X <- as.matrix(data[mino, v, drop = FALSE]); Z <- .center_scale(as.matrix(data[v]))$Z[mino, , drop = FALSE]
    D <- as.matrix(stats::dist(Z)); diag(D) <- Inf; k <- min(k, length(mino) - 1)
    N <- t(apply(D, 1, function(r) order(r)[seq_len(k)])); N <- matrix(N, ncol = k)
    i <- sample.int(length(mino), add, replace = TRUE)
    j <- N[cbind(i, sample.int(k, add, replace = TRUE))]
    S <- data[rep(mino[1], add), , drop = FALSE]
    S[v] <- X[i, , drop = FALSE] + runif(add) * (X[j, , drop = FALSE] - X[i, , drop = FALSE])
    out <- rbind(data, S); rownames(out) <- NULL
    out
  })
}

#' @rdname balance_classes
#' @export
step_balance <- function(method = c("under", "over", "smote"), ratio = 1, k = 5) {
  method <- match.arg(method)
  ml_step(paste0("balance:", method), fit = function(data, outcome) NULL,
          apply = function(params, data) data,
          sample = function(data, outcome) balance_classes(data, outcome, method, ratio, k))
}

#' Correct probabilities for a changed class ratio
#'
#' When events and non-events were sampled with different probabilities (or
#' weighted differently), only the intercept of the log odds changes. The
#' function moves probabilities from the event rate `from` of the training data
#' to the event rate `to` of the target population.
#'
#' @param p Predicted probabilities.
#' @param from Event rate in the training data after sampling or weighting.
#' @param to Event rate in the target population.
#' @return Corrected probabilities.
#' @examples
#' prior_correct(0.5, from = 0.5, to = 0.02)
#' @export
prior_correct <- function(p, from, to) {
  if (any(c(from, to) <= 0 | c(from, to) >= 1)) stop("event rates must lie in (0, 1)")
  plogis(qlogis(p) + qlogis(to) - qlogis(from))
}
