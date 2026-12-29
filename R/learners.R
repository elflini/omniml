#' Learners
#'
#' A learner bundles a fitting function and a prediction function so that the
#' whole procedure can be refitted inside every resample. `ml_learner()`
#' creates a custom learner; the other functions are ready-made learners.
#'
#' Predictions are numeric: the conditional mean for a continuous outcome and
#' the probability of the event for a binary outcome (0/1, logical or a
#' two-level factor whose second level is the event).
#'
#' `learner_ridge()` minimises the mean loss plus `lambda * sum(beta^2)`. The
#' loss is the squared error (gaussian) or the negative Bernoulli
#' log-likelihood (binomial). The intercept is never penalised, and predictors
#' are standardised with the mean and standard deviation of the training data.
#' In terms of 'glmnet' (alpha = 0) the same solution is obtained with
#' `lambda` for the gaussian and `2 * lambda` for the binomial family when the
#' predictors are supplied already standardised (`standardize = FALSE`).
#'
#' @param name Label of the learner.
#' @param fit Function `(formula, data)` returning a fitted object.
#' @param predict Function `(object, newdata)` returning numeric predictions.
#' @param params Named list of hyperparameters, used for printing.
#' @param family `"gaussian"` or `"binomial"`.
#' @param lambda Penalty strength (non-negative).
#' @param standardize Standardise predictors inside the fit?
#' @param class_weight Optional weights `c(w0, w1)` of non-events and events.
#' @param firth Use Firth's penalised likelihood, see [logreg()].
#' @param k Number of neighbours.
#' @param degree Polynomial degree, applied to every numeric predictor.
#' @return An object of class `omniml_learner`.
#' @examples
#' d <- sim_patients(400, noise = 5, seed = 1)
#' fit <- ml_fit(learner_ridge(0.05, "binomial"), event5y ~ ., d)
#' head(predict(fit, d))
#' @export
ml_learner <- function(name, fit, predict, params = list()) {
  stopifnot(is.function(fit), is.function(predict))
  structure(list(name = name, fit = fit, predict = predict, params = params),
            class = "omniml_learner")
}

#' @export
print.omniml_learner <- function(x, ...) {
  cat("<omniml learner>", .learner_label(x), "\n")
  invisible(x)
}

.learner_label <- function(x) {
  if (!length(x$params)) return(x$name)
  paste0(x$name, " (", paste(names(x$params),
    vapply(x$params, function(v) format(v, digits = 3), ""),
    sep = " = ", collapse = ", "), ")")
}

#' Fit a learner and predict
#'
#' @param learner An `omniml_learner`.
#' @param formula Model formula.
#' @param data Data frame.
#' @param object An object returned by `ml_fit()`.
#' @param newdata Data frame with the predictors.
#' @param ... Not used.
#' @return `ml_fit()` returns an object of class `omniml_fit`; its `predict()`
#'   method returns a numeric vector.
#' @examples
#' fit <- ml_fit(learner_lm(), mpg ~ wt + hp, mtcars)
#' head(predict(fit, mtcars))
#' @export
ml_fit <- function(learner, formula, data) {
  if (!inherits(learner, "omniml_learner"))
    stop("'learner' must be created by ml_learner() or a learner_*() function")
  structure(list(learner = learner, formula = formula,
                 model = learner$fit(formula, data)), class = "omniml_fit")
}

#' @rdname ml_fit
#' @export
predict.omniml_fit <- function(object, newdata, ...)
  object$learner$predict(object$model, newdata)

#' @export
print.omniml_fit <- function(x, ...) {
  cat("<omniml fit>", .learner_label(x$learner), "\n")
  invisible(x)
}

.xy <- function(formula, data) {
  mf <- model.frame(formula, data)
  tt <- terms(mf)
  X <- model.matrix(tt, mf)
  list(y = model.response(mf), X = X[, colnames(X) != "(Intercept)", drop = FALSE],
       terms = delete.response(tt), xlev = stats::.getXlevels(tt, mf))
}
# rows with missing predictors are kept, their predictions are missing
.newx <- function(obj, newdata) {
  mf <- model.frame(obj$terms, newdata, xlev = obj$xlev, na.action = stats::na.pass)
  X <- model.matrix(obj$terms, mf)
  X[, colnames(X) != "(Intercept)", drop = FALSE]
}
# applies a prediction function to the complete rows of X and fills the other rows with NA
.na_rows <- function(X, f) {
  ok <- stats::complete.cases(X); if (all(ok)) return(f(X))
  i <- rep(NA_integer_, nrow(X)); i[ok] <- seq_len(sum(ok))
  if (!any(ok)) { X[] <- 0; p <- f(X); return(if (is.matrix(p)) p[i, , drop = FALSE] else p[i]) }
  p <- f(X[ok, , drop = FALSE]); if (is.matrix(p)) p[i, , drop = FALSE] else p[i]
}

#' @rdname ml_learner
#' @export
learner_mean <- function(family = c("gaussian", "binomial")) {
  family <- match.arg(family)
  ml_learner("baseline mean",
    function(formula, data) {
      y <- model.response(model.frame(formula, data))
      mean(if (family == "binomial") .y01(y) else y)
    },
    function(object, newdata) rep(object, nrow(newdata)))
}

#' @rdname ml_learner
#' @export
learner_lm <- function()
  ml_learner("linear regression",
    function(formula, data) {
      d <- .xy(formula, data); Z <- cbind("(Intercept)" = 1, d$X)
      b <- qr.coef(qr(Z), d$y); b[is.na(b)] <- 0
      c(list(coef = b), d[c("terms", "xlev")])
    },
    function(object, newdata) drop(cbind(1, .newx(object, newdata)) %*% object$coef))

#' @rdname ml_learner
#' @export
learner_logistic <- function(class_weight = NULL, firth = FALSE) {
  if (!is.null(class_weight) && (length(class_weight) != 2 || any(class_weight <= 0)))
    stop("'class_weight' must contain two positive weights")
  ml_learner(paste0(if (!is.null(class_weight)) "weighted ", "logistic regression", if (firth) " (Firth)"),
    function(formula, data) {
      d <- .xy(formula, data); y <- .y01(d$y)
      w <- if (is.null(class_weight)) rep(1, length(y)) else class_weight[y + 1]
      if (firth) {
        f <- logreg(formula, data, weights = w, firth = TRUE)
        return(c(list(coef = f$coefficients, converged = f$converged), d[c("terms", "xlev")]))
      }
      f <- suppressWarnings(glm.fit(cbind("(Intercept)" = 1, d$X), y, weights = w, family = binomial()))
      b <- f$coefficients; b[is.na(b)] <- 0
      c(list(coef = b, converged = f$converged), d[c("terms", "xlev")])
    },
    function(object, newdata)
      plogis(drop(cbind(1, .newx(object, newdata)) %*% object$coef)))
}

#' @rdname ml_learner
#' @export
learner_ridge <- function(lambda = 0.1, family = c("gaussian", "binomial"),
                          standardize = TRUE) {
  family <- match.arg(family)
  if (length(lambda) != 1 || !is.finite(lambda) || lambda < 0)
    stop("'lambda' must be a single non-negative number")
  ml_learner(paste("ridge", family),
    function(formula, data) {
      d <- .xy(formula, data)
      y <- if (family == "binomial") .y01(d$y) else d$y
      ctr <- if (standardize) colMeans(d$X) else rep(0, ncol(d$X))
      scl <- if (standardize) apply(d$X, 2, sd) else rep(1, ncol(d$X))
      scl[scl == 0] <- 1
      b <- .ridge_solve(sweep(sweep(d$X, 2, ctr), 2, scl, "/"), y, lambda, family)
      c(list(coef = b, center = ctr, scale = scl), d[c("terms", "xlev")])
    },
    function(object, newdata) {
      X <- .newx(object, newdata)
      eta <- drop(cbind(1, sweep(sweep(X, 2, object$center), 2, object$scale, "/")) %*%
                    object$coef)
      if (family == "binomial") plogis(eta) else eta
    }, params = list(lambda = lambda))
}

.ridge_solve <- function(X, y, lambda, family, tol = 1e-9, maxit = 100) {
  Z <- cbind(1, X); n <- nrow(Z)
  D <- diag(c(0, rep(1, ncol(X))), ncol(Z))
  if (family == "gaussian")
    return(drop(solve(crossprod(Z) / n + lambda * D, crossprod(Z, y) / n)))
  nll <- function(b) {
    eta <- drop(Z %*% b)
    mean(pmax(eta, 0) + log1p(exp(-abs(eta))) - y * eta) + lambda * sum(b[-1]^2)
  }
  pbar <- min(max(mean(y), 1 / (2 * n)), 1 - 1 / (2 * n))
  b <- c(qlogis(pbar), rep(0, ncol(X))); obj <- nll(b)
  for (it in seq_len(maxit)) {
    p <- plogis(drop(Z %*% b))
    g <- crossprod(Z, p - y) / n + 2 * lambda * D %*% b
    H <- crossprod(Z * pmax(p * (1 - p), 1e-10), Z) / n + 2 * lambda * D
    step <- drop(solve(H, g)); s <- 1
    repeat {                                   # step halving keeps Newton monotone
      nb <- b - s * step; no <- nll(nb)
      if (no <= obj + 1e-12 || s < 1e-6) break
      s <- s / 2
    }
    b <- nb; obj <- no
    if (max(abs(s * step)) < tol) return(b)
  }
  warning("ridge logistic regression did not converge")
  b
}

#' @rdname ml_learner
#' @export
learner_poly <- function(degree = 1) {
  if (length(degree) != 1 || degree < 1 || degree != round(degree))
    stop("'degree' must be a positive integer")
  basis <- function(X, lo, hi) do.call(cbind, lapply(seq_len(ncol(X)), function(j) {
    u <- if (hi[j] > lo[j]) (2 * X[, j] - lo[j] - hi[j]) / (hi[j] - lo[j]) else 0 * X[, j]   # training range -> [-1, 1]
    out <- matrix(u, length(u), degree)                      # Chebyshev recursion
    if (degree >= 2) out[, 2] <- 2 * u^2 - 1
    if (degree >= 3) for (m in 3:degree) out[, m] <- 2 * u * out[, m - 1] - out[, m - 2]
    out
  }))
  ml_learner("polynomial regression",
    function(formula, data) {
      d <- .xy(formula, data)
      lo <- apply(d$X, 2, min); hi <- apply(d$X, 2, max)
      b <- qr.coef(qr(cbind(1, basis(d$X, lo, hi))), d$y); b[is.na(b)] <- 0
      c(list(coef = b, lo = lo, hi = hi), d[c("terms", "xlev")])
    },
    function(object, newdata)
      drop(cbind(1, basis(.newx(object, newdata), object$lo, object$hi)) %*% object$coef),
    params = list(degree = degree))
}

#' @rdname ml_learner
#' @export
learner_knn <- function(k = 5, standardize = TRUE) {
  if (length(k) != 1 || k < 1 || k != round(k)) stop("'k' must be a positive integer")
  ml_learner("k-nearest neighbours",
    function(formula, data) {
      d <- .xy(formula, data)
      lev <- NULL
      y <- if (is.numeric(d$y)) d$y else if (nlevels(factor(d$y)) > 2) {
        f <- droplevels(factor(d$y)); lev <- levels(f); as.integer(f)
      } else .y01(d$y)
      ctr <- if (standardize) colMeans(d$X) else rep(0, ncol(d$X))
      scl <- if (standardize) apply(d$X, 2, sd) else rep(1, ncol(d$X))
      scl[scl == 0] <- 1
      if (k > length(y)) stop("'k' exceeds the training set size")
      c(list(X = sweep(sweep(d$X, 2, ctr), 2, scl, "/"), y = y, levels = lev,
             center = ctr, scale = scl), d[c("terms", "xlev")])
    },
    function(object, newdata) .na_rows(.newx(object, newdata), function(X) {
      X <- sweep(sweep(X, 2, object$center), 2, object$scale, "/")
      D <- outer(rowSums(X^2), rowSums(object$X^2), "+") - 2 * tcrossprod(X, object$X)
      if (!is.null(object$levels)) {
        N <- matrix(apply(D, 1, function(r) order(r)[seq_len(k)]), ncol = nrow(D))
        P <- vapply(seq_along(object$levels), function(l)
          colMeans(matrix(object$y[N] == l, nrow = k)), numeric(nrow(D)))
        return(.class_prob(matrix(P, nrow(D)), object$levels))
      }
      if (k == 1) return(object$y[max.col(-D, ties.method = "first")])
      vapply(seq_len(nrow(D)), function(i)
        mean(object$y[order(D[i, ])[seq_len(k)]]), 0)
    }), params = list(k = k))
}

#' Leakage-safe preprocessing pipelines
#'
#' A step learns its parameters from the training rows only and applies the
#' same transformation to new rows. `ml_pipeline()` chains steps and a learner
#' into a new learner, so that resampling functions refit every step in every
#' training set.
#'
#' `step_select()` ranks numeric predictors by the absolute correlation with
#' the outcome and keeps the first `k`.
#'
#' @param ... Steps followed by one learner.
#' @param name Label of the step.
#' @param fit Function `(data, outcome)` returning the learned parameters;
#'   `outcome` is the name of the outcome column.
#' @param apply Function `(params, data)` returning the transformed data.
#' @param k Number of predictors to keep.
#' @param sample Optional function `(data, outcome)` that changes the training
#'   rows, for example by resampling the classes. It is not applied to new data.
#' @return A learner (`ml_pipeline`) or a step object.
#' @examples
#' d <- sim_patients(300, noise = 20, seed = 1)
#' pipe <- ml_pipeline(step_impute(), step_scale(), step_select(5),
#'                     learner_logistic())
#' cv_evaluate(pipe, event5y ~ ., d, rs_cv(d, 5, strata = "event5y", seed = 1),
#'             metrics = "auc")
#' @export
ml_pipeline <- function(...) {
  parts <- list(...)
  learner <- parts[[length(parts)]]; steps <- parts[-length(parts)]
  if (!inherits(learner, "omniml_learner") ||
      !all(vapply(steps, inherits, NA, "omniml_step")))
    stop("supply zero or more steps followed by one learner")
  ml_learner(paste(c(vapply(steps, `[[`, "", "name"), learner$name), collapse = " > "),
    function(formula, data) {
      outcome <- all.vars(formula)[1]
      pars <- vector("list", length(steps))
      for (j in seq_along(steps)) {
        if (!is.null(steps[[j]]$sample)) data <- steps[[j]]$sample(data, outcome)
        p <- steps[[j]]$fit(data, outcome); if (!is.null(p)) pars[[j]] <- p
        data <- steps[[j]]$apply(pars[[j]], data)
      }
      list(pars = pars, model = learner$fit(formula, data))
    },
    function(object, newdata) {
      for (j in seq_along(steps))
        newdata <- steps[[j]]$apply(object$pars[[j]], newdata)
      learner$predict(object$model, newdata)
    }, params = learner$params)
}

#' @rdname ml_pipeline
#' @export
ml_step <- function(name, fit, apply, sample = NULL)
  structure(list(name = name, fit = fit, apply = apply, sample = sample), class = "omniml_step")

#' @rdname ml_pipeline
#' @export
step_impute <- function() ml_step("impute",
  function(data, outcome) lapply(data[setdiff(names(data), outcome)], function(v)
    if (is.numeric(v)) median(v, na.rm = TRUE) else names(which.max(table(v)))),
  function(params, data) {
    for (v in intersect(names(params), names(data))) data[[v]][is.na(data[[v]])] <- params[[v]]
    data
  })

#' @rdname ml_pipeline
#' @export
step_scale <- function() ml_step("scale",
  function(data, outcome) {
    v <- setdiff(names(data)[vapply(data, is.numeric, NA)], outcome)
    s <- vapply(data[v], sd, 0); s[s == 0] <- 1
    list(mean = vapply(data[v], mean, 0), sd = s)
  },
  function(params, data) {
    for (v in names(params$mean)) data[[v]] <- (data[[v]] - params$mean[[v]]) / params$sd[[v]]
    data
  })

#' @rdname ml_pipeline
#' @export
step_select <- function(k) ml_step(paste0("select", k),
  function(data, outcome) {
    y <- data[[outcome]]; if (!is.numeric(y)) y <- .y01(y)
    v <- setdiff(names(data)[vapply(data, is.numeric, NA)], outcome)
    r <- abs(drop(cor(as.matrix(data[v]), y)))
    list(outcome = outcome, numeric = v, keep = v[order(-r)[seq_len(min(k, length(v)))]])
  },
  function(params, data)
    data[setdiff(names(data), setdiff(params$numeric, params$keep))])
