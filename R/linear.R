# ---- linear regression ---------------------------------------------------------

#' Linear regression with classical and robust standard errors
#'
#' Least squares by QR decomposition. `summary()` accepts classical standard
#' errors and the heteroskedasticity-consistent versions HC0 to HC3.
#'
#' @param formula,data Model formula and data frame. Rows with missing values
#'   are removed.
#' @param weights Optional positive weights (weighted least squares).
#' @param object A fitted model.
#' @param se Type of standard error: `"classical"`, `"HC0"`, `"HC1"`, `"HC2"` or `"HC3"`.
#' @param newdata Data frame with the predictors.
#' @param interval `"none"`, `"confidence"` (mean response) or `"prediction"`
#'   (new observation).
#' @param conf Confidence level.
#' @param ... Not used.
#' @return `linreg()` returns an object of class `omniml_lm`; `summary()` a list
#'   with the coefficient table `coefficients`; `predict()` a vector or, with an
#'   interval, a matrix with the columns `fit`, `lower` and `upper`.
#' @examples
#' f <- linreg(mpg ~ wt + hp, mtcars)
#' summary(f, se = "HC3")
#' predict(f, data.frame(wt = 3, hp = 110), interval = "prediction")
#' @export
linreg <- function(formula, data, weights = NULL) {
  data <- .complete(formula, data, weights); w <- data$w; d <- .xy(formula, data$data)
  X <- cbind("(Intercept)" = 1, d$X); y <- d$y; n <- nrow(X)
  if (!is.numeric(y)) stop("the outcome must be numeric")
  sw <- sqrt(w); q <- qr(X * sw)
  if (q$rank < ncol(X)) stop("the design matrix is rank deficient: remove redundant columns")
  b <- qr.coef(q, y * sw); fit <- drop(X %*% b); e <- y - fit
  XtXi <- chol2inv(qr.R(q)); XtXi <- XtXi[order(q$pivot), order(q$pivot), drop = FALSE]
  dimnames(XtXi) <- list(colnames(X), colnames(X))
  df <- n - ncol(X)
  structure(list(coefficients = setNames(b, colnames(X)), fitted = fit, residuals = e,
    X = X, y = y, weights = w, XtXi = XtXi, sigma = sqrt(sum(w * e^2) / df), df = df,
    leverage = rowSums((X %*% XtXi) * X) * w, terms = d$terms, xlev = d$xlev,
    formula = formula), class = "omniml_lm")
}

.complete <- function(formula, data, weights = NULL) {
  keep <- stats::complete.cases(model.frame(formula, data, na.action = stats::na.pass))
  w <- if (is.null(weights)) rep(1, nrow(data)) else weights
  if (length(w) != nrow(data) || anyNA(w) || any(w <= 0)) stop("'weights' must be positive")
  list(data = data[keep, , drop = FALSE], w = w[keep])
}

.vcov_lm <- function(object, se) {
  if (se == "classical") return(object$sigma^2 * object$XtXi)
  n <- length(object$y); p <- ncol(object$X); h <- object$leverage; e2 <- object$residuals^2
  om <- switch(se, HC0 = e2, HC1 = e2 * n / (n - p), HC2 = e2 / (1 - h), HC3 = e2 / (1 - h)^2)
  object$XtXi %*% crossprod(object$X * (object$weights * sqrt(om))) %*% object$XtXi
}

#' @rdname linreg
#' @export
summary.omniml_lm <- function(object, se = c("classical", "HC0", "HC1", "HC2", "HC3"),
                              conf = 0.95, ...) {
  se <- match.arg(se); V <- .vcov_lm(object, se); s <- sqrt(diag(V)); b <- object$coefficients
  t <- b / s; q <- qt(1 - (1 - conf) / 2, object$df)
  w <- object$weights; y <- object$y; rss <- sum(w * object$residuals^2)
  tss <- sum(w * (y - weighted.mean(y, w))^2); n <- length(y)
  structure(list(coefficients = cbind(estimate = b, se = s, lower = b - q * s, upper = b + q * s,
      statistic = t, p.value = 2 * pt(-abs(t), object$df)), vcov = V, se_type = se,
    sigma = object$sigma, df = object$df, r.squared = 1 - rss / tss,
    adj.r.squared = 1 - (rss / object$df) / (tss / (n - 1)), n = n), class = "omniml_lm_summary")
}

#' @export
print.omniml_lm_summary <- function(x, digits = 4, ...) {
  cat("Linear regression, n = ", x$n, ", standard errors: ", x$se_type, "\n", sep = "")
  print(round(x$coefficients, digits))
  cat("Residual SD ", format(x$sigma, digits = digits), " on ", x$df, " df, R2 ",
      round(x$r.squared, digits), ", adjusted R2 ", round(x$adj.r.squared, digits), "\n", sep = "")
  invisible(x)
}

#' @export
print.omniml_lm <- function(x, digits = 4, ...) {
  cat("<omniml linear regression>\n"); print(round(x$coefficients, digits)); invisible(x)
}

.newX <- function(object, newdata) cbind("(Intercept)" = 1, .newx(object, newdata))

#' @rdname linreg
#' @export
predict.omniml_lm <- function(object, newdata, interval = c("none", "confidence", "prediction"),
                              conf = 0.95, ...) {
  interval <- match.arg(interval)
  X <- if (missing(newdata)) object$X else .newX(object, newdata)
  f <- drop(X %*% object$coefficients); if (interval == "none") return(unname(f))
  v <- object$sigma^2 * rowSums((X %*% object$XtXi) * X)
  if (interval == "prediction") v <- v + object$sigma^2
  q <- qt(1 - (1 - conf) / 2, object$df) * sqrt(v)
  out <- cbind(fit = f, lower = f - q, upper = f + q); rownames(out) <- NULL
  out
}

#' Regression diagnostics
#'
#' `lm_diagnostics()` returns leverage, standardised and studentised residuals,
#' DFFITS and Cook's distance. `vif()` returns variance inflation factors
#' `1 / (1 - R2)` from the regression of each column of the design matrix on
#' the others.
#'
#' @param fit An object returned by [linreg()].
#' @param x Object returned by `lm_diagnostics()`.
#' @param label Number of influential observations labelled in the plot.
#' @param ... Graphical parameters.
#' @return A data frame of class `omniml_diag` with one row per observation, or
#'   a named vector of variance inflation factors.
#' @examples
#' f <- linreg(mpg ~ wt + hp + disp, mtcars)
#' vif(f)
#' plot(lm_diagnostics(f))
#' @export
lm_diagnostics <- function(fit) {
  if (!inherits(fit, "omniml_lm")) stop("'fit' must be created by linreg()")
  h <- fit$leverage; p <- ncol(fit$X); e <- fit$residuals * sqrt(fit$weights); s2 <- fit$sigma^2
  r <- e / sqrt(s2 * (1 - h))
  t <- r * sqrt((fit$df - 1) / (fit$df - r^2))
  out <- data.frame(row = if (is.null(rownames(fit$X))) seq_along(h) else rownames(fit$X),
    fitted = fit$fitted, residual = fit$residuals, leverage = h, standardized = r,
    studentized = t, dffits = t * sqrt(h / (1 - h)), cook = r^2 * h / ((1 - h) * p),
    row.names = NULL)
  structure(out, class = c("omniml_diag", "data.frame"), p = p)
}

#' @rdname lm_diagnostics
#' @export
vif <- function(fit) {
  X <- fit$X[, -1, drop = FALSE]
  if (ncol(X) < 2) stop("at least two predictors are required")
  w <- fit$weights / sum(fit$weights)
  Z <- sweep(X, 2, colSums(X * w)); C <- crossprod(Z * sqrt(w)); s <- sqrt(diag(C))
  diag(solve(C / tcrossprod(s)))
}

#' @rdname lm_diagnostics
#' @export
plot.omniml_diag <- function(x, label = 3, ...) {
  old <- par(mfrow = c(1, 2), mar = c(4, 4, 2, 1)); on.exit(par(old))
  a <- .arg(list(...), list(pch = 16, col = .pal[1]))
  do.call(plot, c(list(x$fitted, x$studentized, xlab = .lab("fitted"), ylab = .lab("studres")), a))
  abline(h = c(-2, 0, 2), lty = c(3, 2, 3), col = "gray50")
  k <- order(-x$cook)[seq_len(label)]
  text(x$fitted[k], x$studentized[k], x$row[k], pos = 4, cex = 0.8, xpd = NA)
  a <- .arg(a, list(xlim = c(0, 1.08 * max(x$leverage)), ylim = extendrange(x$studentized, f = 0.08)))
  a <- .arg(list(...), a)
  do.call(plot, c(list(x$leverage, x$studentized, xlab = .lab("leverage"), ylab = .lab("studres"),
                       cex = 0.7 + 3 * sqrt(x$cook / max(x$cook))), a))
  abline(h = c(-2, 0, 2), lty = c(3, 2, 3), col = "gray50")
  abline(v = 2 * attr(x, "p") / nrow(x), lty = 3, col = "gray50")
  text(x$leverage[k], x$studentized[k], x$row[k], pos = 2, cex = 0.8, xpd = NA)
  invisible(x)
}

# ---- logistic regression -------------------------------------------------------

#' Logistic regression
#'
#' Maximum likelihood by iteratively reweighted least squares, optionally with
#' Firth's bias-reducing penalty. The predictors are used as supplied.
#'
#' @param formula,data Model formula and data frame. Rows with missing values
#'   are removed.
#' @param weights Optional positive case weights.
#' @param firth Use Firth's penalised likelihood? It gives finite estimates
#'   under separation.
#' @param maxit,tol Iteration limit and convergence tolerance (largest
#'   coefficient change).
#' @param object A fitted model.
#' @param conf Confidence level of the Wald intervals.
#' @param newdata Data frame with the predictors.
#' @param type `"response"` (probability) or `"link"` (log odds).
#' @param ... Not used.
#' @return Object of class `omniml_logreg`; `trace` stores the deviance and the
#'   largest coefficient change of every iteration. `summary()` adds odds ratios
#'   with Wald intervals. A warning is issued when the maximum likelihood
#'   iterations diverge; see [check_separation()].
#' @examples
#' d <- sim_patients(1000, noise = 0, seed = 1)
#' f <- logreg(event5y ~ age + smoke, d)
#' summary(f)
#' f$trace
#' @export
logreg <- function(formula, data, weights = NULL, firth = FALSE, maxit = 50, tol = 1e-8) {
  data <- .complete(formula, data, weights); w <- data$w; d <- .xy(formula, data$data)
  X <- cbind("(Intercept)" = 1, d$X); y <- .y01(d$y); p <- ncol(X)
  if (qr(X)$rank < p) stop("the design matrix is rank deficient: remove redundant columns")
  ll <- function(b) {
    eta <- drop(X %*% b); v <- sum(w * (y * eta - pmax(eta, 0) - log1p(exp(-abs(eta)))))
    if (firth) v <- v + 0.5 * as.numeric(determinant(crossprod(X * sqrt(w * .pq(eta))))$modulus)
    v
  }
  b <- rep(0, p); obj <- ll(b); trace <- NULL; ok <- FALSE
  for (it in seq_len(maxit)) {
    eta <- drop(X %*% b); m <- plogis(eta); W <- w * .pq(eta)
    I <- crossprod(X * sqrt(W)); r <- w * (y - m)
    if (firth) {
      h <- rowSums((X %*% solve(I)) * X) * W; r <- r + h * (0.5 - m)
    }
    step <- tryCatch(drop(solve(I, crossprod(X, r))), error = function(e) NULL)
    if (is.null(step)) break
    if (firth) step <- step * min(1, 5 / max(abs(step)))
    s <- 1
    repeat { nb <- b + s * step; no <- ll(nb); if (no >= obj - 1e-10 || s < 1e-4) break; s <- s / 2 }
    b <- nb; obj <- no
    trace <- rbind(trace, data.frame(iteration = it, deviance = -2 * obj, max_change = max(abs(s * step))))
    if (max(abs(s * step)) < tol) { ok <- TRUE; break }
  }
  eta <- drop(X %*% b)
  if (!ok) warning("the iterations did not converge; check separation with check_separation()")
  I <- crossprod(X * sqrt(w * .pq(eta))); b <- setNames(b, colnames(X))
  structure(list(coefficients = b, vcov = tryCatch(solve(I), error = function(e) I * NA),
    fitted = plogis(eta), linear = eta, X = X, y = y, weights = w, deviance = -2 * obj,
    converged = ok, firth = firth, trace = trace, terms = d$terms, xlev = d$xlev,
    formula = formula), class = "omniml_logreg")
}
.pq <- function(eta) pmax(plogis(eta) * plogis(-eta), 1e-300)

#' @rdname logreg
#' @export
summary.omniml_logreg <- function(object, conf = 0.95, ...) {
  b <- object$coefficients; s <- sqrt(diag(object$vcov)); q <- qnorm(1 - (1 - conf) / 2)
  structure(list(coefficients = cbind(estimate = b, se = s, OR = exp(b), OR_lower = exp(b - q * s),
      OR_upper = exp(b + q * s), statistic = b / s, p.value = 2 * pnorm(-abs(b / s))),
    deviance = object$deviance, n = length(object$y), events = sum(object$y),
    firth = object$firth, converged = object$converged), class = "omniml_logreg_summary")
}

#' @export
print.omniml_logreg_summary <- function(x, digits = 4, ...) {
  cat("Logistic regression", if (x$firth) " (Firth)", ", n = ", x$n, ", events = ", x$events,
      if (!x$converged) ", NOT CONVERGED", "\n", sep = "")
  print(round(x$coefficients, digits))
  cat(if (x$firth) "Penalised deviance " else "Deviance ", round(x$deviance, 2), "\n", sep = "")
  invisible(x)
}

#' @export
print.omniml_logreg <- function(x, digits = 4, ...) {
  cat("<omniml logistic regression>\n"); print(round(x$coefficients, digits)); invisible(x)
}

#' @rdname logreg
#' @export
predict.omniml_logreg <- function(object, newdata, type = c("response", "link"), ...) {
  type <- match.arg(type)
  eta <- drop((if (missing(newdata)) object$X else .newX(object, newdata)) %*% object$coefficients)
  unname(if (type == "link") eta else plogis(eta))
}

#' Average effects on the probability scale
#'
#' Standardises over the observed covariates: every person's risk is predicted
#' with the variable set to each of two values and the predictions are averaged.
#' For a continuous variable without `values` the average derivative is
#' returned. Standard errors use the delta method. The effects are contrasts of
#' the fitted model; a causal reading needs further assumptions.
#'
#' @param fit An object returned by [logreg()].
#' @param variable Name of a variable in the data.
#' @param data Data over which the predictions are averaged.
#' @param values Two values to compare, for example `c(0, 1)`.
#' @param conf Confidence level.
#' @return Data frame with estimates, standard errors and limits: the two
#'   average risks, the risk difference and the risk ratio (interval on the log scale), or
#'   the average marginal effect.
#' @examples
#' d <- sim_patients(2000, noise = 0, seed = 1)
#' f <- logreg(event5y ~ age + smoke, d)
#' average_effect(f, "smoke", d, c(0, 1))
#' average_effect(f, "age", d)
#' @export
average_effect <- function(fit, variable, data, values = NULL, conf = 0.95) {
  if (!inherits(fit, "omniml_logreg")) stop("'fit' must be created by logreg()")
  if (!variable %in% names(data)) stop("'variable' not found in 'data'")
  q <- qnorm(1 - (1 - conf) / 2); V <- fit$vcov; b <- fit$coefficients
  row <- function(name, est, g, log = FALSE) {
    s <- sqrt(drop(t(g) %*% V %*% g))
    if (log) data.frame(quantity = name, estimate = exp(est), se = NA, lower = exp(est - q * s), upper = exp(est + q * s))
    else data.frame(quantity = name, estimate = est, se = s, lower = est - q * s, upper = est + q * s)
  }
  if (is.null(values)) {
    x <- data[[variable]]; if (!is.numeric(x)) stop("'values' is needed for a categorical variable")
    h <- 1e-5 * max(sd(x), 1e-8); up <- dn <- data; up[[variable]] <- x + h; dn[[variable]] <- x - h
    Xu <- .newX(fit, up); Xd <- .newX(fit, dn); D <- (Xu - Xd) / (2 * h); X0 <- .newX(fit, data)
    m <- plogis(drop(X0 %*% b)); v <- m * (1 - m); de <- drop(D %*% b)
    g <- colMeans(v * D + v * (1 - 2 * m) * de * X0)
    return(row("average marginal effect", mean(v * de), g))
  }
  if (length(values) != 2) stop("'values' must contain two values")
  z <- lapply(seq_len(2), function(k) { d <- data; d[[variable]] <- if (is.factor(d[[variable]]))
      factor(rep(values[k], nrow(d)), levels(d[[variable]])) else values[k]
    X <- .newX(fit, d); m <- plogis(drop(X %*% b)); list(r = mean(m), g = colMeans(m * (1 - m) * X)) })
  rbind(row(paste0("risk: ", variable, " = ", values[1]), z[[1]]$r, z[[1]]$g),
        row(paste0("risk: ", variable, " = ", values[2]), z[[2]]$r, z[[2]]$g),
        row("risk difference", z[[2]]$r - z[[1]]$r, z[[2]]$g - z[[1]]$g),
        row("risk ratio", log(z[[2]]$r / z[[1]]$r), z[[2]]$g / z[[2]]$r - z[[1]]$g / z[[1]]$r, log = TRUE))
}

# ---- separation ------------------------------------------------------------------

# Lawson-Hanson non-negative least squares
.nnls <- function(A, b, tol = 1e-10, maxit = 10 * ncol(A)) {
  n <- ncol(A); x <- numeric(n); P <- logical(n); w <- drop(crossprod(A, b))
  for (it in seq_len(maxit)) {
    if (all(P) || max(w[!P]) <= tol) break
    j <- which(!P)[which.max(w[!P])]; P[j] <- TRUE
    repeat {
      z <- numeric(n); z[P] <- qr.coef(qr(A[, P, drop = FALSE]), b)
      if (anyNA(z)) { P[j] <- FALSE; z[is.na(z)] <- 0; w[j] <- 0; break }
      if (min(z[P]) > tol) { x <- z; break }
      k <- which(P & z <= tol); a <- min(x[k] / (x[k] - z[k])); x <- x + a * (z - x)
      P[P & x <= tol] <- FALSE; x[!P] <- 0
      if (!any(P)) break
    }
    w <- drop(crossprod(A, b - A %*% x))
  }
  list(x = x, residual = drop(b - A %*% x))
}

#' Detect complete and quasi-complete separation
#'
#' Decides whether the maximum likelihood estimate of a logistic regression
#' exists. By a theorem of the alternative, the data overlap if and only if
#' strictly positive weights balance the signed design matrix; this is checked
#' with non-negative least squares, without fitting the model.
#'
#' @param formula,data Model formula and data frame.
#' @param tol Numerical tolerance.
#' @return Object of class `omniml_separation` with `type` (`"none"`,
#'   `"quasi-complete"` or `"complete"`) and a separating `direction` on the
#'   scale of the predictors: along it the likelihood never decreases.
#' @examples
#' check_separation(am ~ wt, mtcars)
#' check_separation(y ~ x, data.frame(x = 1:6, y = c(0, 0, 0, 1, 1, 1)))
#' @export
check_separation <- function(formula, data, tol = 1e-7) {
  data <- .complete(formula, data)$data; d <- .xy(formula, data); y <- .y01(d$y)
  X <- cbind("(Intercept)" = 1, d$X); q <- qr(X); X <- X[, q$pivot[seq_len(q$rank)], drop = FALSE]
  Q <- qr.Q(qr(X)); S <- t(Q * (2 * y - 1)) * sqrt(nrow(X))              # p x n, well scaled
  one <- rep(1, ncol(S))
  r <- .nnls(S, drop(-S %*% one))$residual
  type <- "none"; dir <- NULL
  if (sqrt(sum(r^2)) > tol * sqrt(ncol(S))) {
    g <- .nnls(rbind(S, 1), c(rep(0, nrow(S)), 1))$residual
    type <- if (sqrt(sum(g^2)) > tol) "complete" else "quasi-complete"
    u <- if (type == "complete") -g[seq_len(nrow(S))] else -r
    dir <- drop(solve(qr.R(qr(X)), u)); names(dir) <- colnames(X); dir <- dir / max(abs(dir))
  }
  structure(list(type = type, direction = dir, n = nrow(X), events = sum(y)), class = "omniml_separation")
}

#' @export
print.omniml_separation <- function(x, digits = 3, ...) {
  cat("Separation:", x$type, " (n = ", x$n, ", events = ", x$events, ")\n", sep = " ")
  if (x$type == "none") cat("The maximum likelihood estimate exists.\n") else {
    cat("The maximum likelihood estimate does not exist. Separating direction:\n")
    print(round(x$direction, digits))
  }
  invisible(x)
}

# ---- elastic net -------------------------------------------------------------------

.soft <- function(z, g) sign(z) * pmax(abs(z) - g, 0)

# minimise 0.5 b'Gb - c'b + lambda * (alpha |b|_1 + (1 - alpha)/2 |b|^2) by coordinate descent
.cd_quad <- function(G, c, lambda, alpha, b, tol = 1e-9, maxit = 1e5) {
  p <- length(c); g <- diag(G); l1 <- lambda * alpha; l2 <- lambda * (1 - alpha)
  r <- c - drop(G %*% b); idx <- seq_len(p)
  for (it in seq_len(maxit)) {
    dmax <- 0
    for (j in idx) {
      if (g[j] == 0) next
      new <- .soft(r[j] + g[j] * b[j], l1) / (g[j] + l2); d <- new - b[j]
      if (d != 0) { r <- r - G[, j] * d; b[j] <- new; dmax <- max(dmax, g[j] * d^2) }
    }
    if (dmax < tol^2) {
      if (length(idx) == p) break
      idx <- seq_len(p)                               # final pass over all coordinates
    } else idx <- if (it %% 10 == 0) seq_len(p) else { a <- which(b != 0); if (length(a)) a else seq_len(p) }
  }
  b
}

.enet_solve <- function(X, y, lambda, alpha, family, start = NULL) {
  n <- nrow(X); p <- ncol(X); b <- if (is.null(start)) rep(0, p + 1) else start
  if (family == "gaussian") {
    mx <- colMeans(X); Z <- sweep(X, 2, mx); my <- mean(y)
    s <- .cd_quad(crossprod(Z) / n, drop(crossprod(Z, y - my)) / n, lambda, alpha, b[-1])
    return(c(my - sum(mx * s), s))
  }
  obj <- function(b) {
    eta <- b[1] + drop(X %*% b[-1])
    mean(pmax(eta, 0) + log1p(exp(-abs(eta))) - y * eta) +
      lambda * (alpha * sum(abs(b[-1])) + (1 - alpha) / 2 * sum(b[-1]^2))
  }
  if (is.null(start)) b[1] <- qlogis(mean(y))
  o <- obj(b)
  for (it in seq_len(200)) {
    eta <- b[1] + drop(X %*% b[-1]); m <- plogis(eta); w <- pmax(m * (1 - m), 1e-6)
    z <- eta + (y - m) / w; W <- sum(w); mx <- colSums(X * w) / W; mz <- sum(w * z) / W
    Z <- sweep(X, 2, mx) * sqrt(w)
    s <- .cd_quad(crossprod(Z) / n, drop(crossprod(Z, (z - mz) * sqrt(w))) / n, lambda, alpha, b[-1])
    new <- c(mz - sum(mx * s), s); t <- 1
    repeat { nb <- b + t * (new - b); no <- obj(nb); if (no <= o + 1e-12 || t < 1e-4) break; t <- t / 2 }
    ch <- max(abs(nb - b)); b <- nb; o <- no
    if (ch < 1e-8) break
  }
  b
}

#' @rdname ml_learner
#' @param alpha Mixing parameter of the elastic net: 0 is ridge, 1 is the lasso.
#' @section Elastic net:
#' `learner_enet()` minimises the mean loss plus
#' `lambda * (alpha * sum(abs(beta)) + (1 - alpha) / 2 * sum(beta^2))` by
#' coordinate descent, where the mean loss is half the mean squared error
#' (gaussian) or the mean negative Bernoulli log-likelihood (binomial). This is
#' the parametrisation of 'glmnet'. With `alpha = 0` it equals
#' `learner_ridge(lambda)` for the gaussian and `learner_ridge(lambda / 2)` for
#' the binomial family.
#' @export
learner_enet <- function(lambda = 0.05, alpha = 1, family = c("gaussian", "binomial"),
                         standardize = TRUE) {
  family <- match.arg(family)
  if (length(lambda) != 1 || !is.finite(lambda) || lambda < 0) stop("'lambda' must be a single non-negative number")
  if (length(alpha) != 1 || alpha < 0 || alpha > 1) stop("'alpha' must lie in [0, 1]")
  ml_learner(paste(if (alpha == 1) "lasso" else "elastic net", family),
    function(formula, data) {
      d <- .xy(formula, data); y <- if (family == "binomial") .y01(d$y) else d$y
      s <- .center_scale(d$X, standardize)
      b <- .enet_solve(s$Z, y, lambda, alpha, family)
      c(list(coef = b, center = s$center, scale = s$scale), d[c("terms", "xlev")])
    },
    function(object, newdata) {
      eta <- object$coef[1] + drop(sweep(sweep(.newx(object, newdata), 2, object$center), 2,
                                         object$scale, "/") %*% object$coef[-1])
      unname(if (family == "binomial") plogis(eta) else eta)
    }, params = list(lambda = lambda, alpha = alpha))
}

.center_scale <- function(X, standardize = TRUE) {
  ctr <- if (standardize) colMeans(X) else setNames(rep(0, ncol(X)), colnames(X))
  scl <- if (standardize) apply(X, 2, sd) else setNames(rep(1, ncol(X)), colnames(X))
  scl[scl == 0] <- 1
  list(Z = sweep(sweep(X, 2, ctr), 2, scl, "/"), center = ctr, scale = scl)
}

#' Coefficients of a fitted linear learner
#'
#' @param object An object returned by [ml_fit()].
#' @param standardized Return coefficients of the standardised predictors?
#' @param ... Not used.
#' @return Named vector; the default refers to the original units.
#' @examples
#' f <- ml_fit(learner_enet(0.1, 1), mpg ~ ., mtcars)
#' round(coef(f), 3)
#' @export
coef.omniml_fit <- function(object, standardized = FALSE, ...) {
  m <- object$model
  while (is.null(m$coef) && !is.null(m$model)) m <- m$model          # inside a pipeline
  if (is.null(m$coef) || is.matrix(m$coef)) stop("this learner has no linear coefficients")
  b <- unname(m$coef); nm <- names(m$center)
  if (is.null(nm)) {
    nm <- names(m$coef)[-1]
    if (is.null(nm)) stop("coefficient names are not available")
    return(setNames(b, c("(Intercept)", nm)))
  }
  if (!standardized) { b[-1] <- b[-1] / m$scale; b[1] <- b[1] - sum(b[-1] * m$center) }
  setNames(b, c("(Intercept)", nm))
}

#' Coefficient path of penalised regression
#'
#' @param formula,data Model formula and data frame.
#' @param lambda Penalty values; by default 60 values from the smallest value
#'   that removes all predictors (lasso) downwards.
#' @param alpha Mixing parameter, see [learner_enet()].
#' @param family `"gaussian"` or `"binomial"`.
#' @param x Object returned by the function.
#' @param legend Label the paths?
#' @param ... Graphical parameters.
#' @return Object of class `omniml_path` with `lambda`, the matrix `coef` of
#'   standardised coefficients (one row per penalty) and the number `nonzero`.
#' @examples
#' plot(penalty_path(mpg ~ ., mtcars, alpha = 1))
#' @export
penalty_path <- function(formula, data, lambda = NULL, alpha = 1,
                         family = c("gaussian", "binomial")) {
  family <- match.arg(family); d <- .xy(formula, data)
  y <- if (family == "binomial") .y01(d$y) else d$y; Z <- .center_scale(d$X)$Z
  if (is.null(lambda)) {
    mx <- max(abs(crossprod(Z, y - mean(y)))) / nrow(Z) / max(alpha, 0.001) * (1 + 1e-8)
    lambda <- exp(seq(log(mx), log(mx * 1e-3), length.out = 60))
  }
  lambda <- sort(lambda, decreasing = TRUE); B <- matrix(0, length(lambda), ncol(Z) + 1); b <- NULL
  for (i in seq_along(lambda)) B[i, ] <- b <- .enet_solve(Z, y, lambda[i], alpha, family, b)
  colnames(B) <- c("(Intercept)", colnames(Z))
  structure(list(lambda = lambda, coef = B, nonzero = rowSums(B[, -1, drop = FALSE] != 0),
                 alpha = alpha, family = family), class = "omniml_path")
}

#' @export
print.omniml_path <- function(x, digits = 3, ...) {
  i <- unique(round(seq(1, length(x$lambda), length.out = 6)))
  cat("Coefficient path (alpha = ", x$alpha, ", ", x$family, ")\n", sep = "")
  print(round(cbind(lambda = x$lambda, nonzero = x$nonzero, x$coef[, -1, drop = FALSE])[i, ], digits))
  invisible(x)
}

#' @rdname penalty_path
#' @export
plot.omniml_path <- function(x, legend = TRUE, ...) {
  B <- x$coef[, -1, drop = FALSE]; l <- log10(x$lambda); r <- range(l)
  a <- .arg(list(...), list(xlab = expression(log[10](lambda)), ylab = .lab("stdcoef"), main = "",
                            xlim = c(r[1] - if (legend) 0.22 * diff(r) else 0, r[2])))
  do.call(matplot, c(list(l, B, type = "l", lty = rep(1:3, each = 6), lwd = 2, col = .pal), a))
  abline(h = 0, lty = 3, col = "gray50")
  if (legend) {
    e <- B[nrow(B), ]; o <- order(e); y <- e[o]; gap <- 0.045 * diff(par("usr")[3:4])
    for (i in seq_along(y)[-1]) y[i] <- max(y[i], y[i - 1] + gap)       # avoid overlapping labels
    y <- y - mean(y - e[o])
    text(r[1] - 0.01 * diff(r), y, colnames(B)[o], pos = 2, cex = 0.8,
         col = rep_len(.pal, ncol(B))[o])
  }
  invisible(x)
}

# ---- natural cubic splines --------------------------------------------------------

.ns_basis <- function(x, knots) {                     # truncated power form, linear beyond the ends
  K <- length(knots); d <- function(k) (pmax(x - knots[k], 0)^3 - pmax(x - knots[K], 0)^3) /
    (knots[K] - knots[k])
  cbind(x, if (K > 2) matrix(vapply(seq_len(K - 2), function(k) d(k) - d(K - 1), numeric(length(x))), length(x)))
}

#' @rdname ml_learner
#' @param df Degrees of freedom of the natural cubic spline of each numeric
#'   predictor (without intercept); knots are placed at quantiles.
#' @export
learner_spline <- function(df = 4, family = c("gaussian", "binomial")) {
  family <- match.arg(family)
  if (length(df) != 1 || df < 1 || df != round(df)) stop("'df' must be a positive integer")
  design <- function(X, lo, sc, kn) do.call(cbind, lapply(seq_len(ncol(X)), function(j) {
    if (is.null(kn[[j]])) return(X[, j]); .ns_basis((X[, j] - lo[j]) / sc[j], kn[[j]]) }))
  ml_learner(paste("natural spline", family),
    function(formula, data) {
      d <- .xy(formula, data); lo <- apply(d$X, 2, min); sc <- apply(d$X, 2, max) - lo
      kn <- lapply(seq_len(ncol(d$X)), function(j) {
        if (length(unique(d$X[, j])) <= df + 1) return(NULL)
        unique(quantile((d$X[, j] - lo[j]) / sc[j], seq(0, 1, length.out = df + 1), names = FALSE)) })
      Z <- cbind(1, design(d$X, lo, sc, kn))
      b <- if (family == "gaussian") qr.coef(qr(Z), d$y) else
        suppressWarnings(glm.fit(Z, .y01(d$y), family = binomial()))$coefficients
      b[is.na(b)] <- 0
      c(list(beta = b, lo = lo, sc = sc, knots = kn), d[c("terms", "xlev")])
    },
    function(object, newdata) {
      eta <- drop(cbind(1, design(.newx(object, newdata), object$lo, object$sc, object$knots)) %*% object$beta)
      unname(if (family == "binomial") plogis(eta) else eta)
    }, params = list(df = df))
}
