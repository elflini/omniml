#' Kernel ridge regression and kernel logistic regression
#'
#' `kernel_ridge()` minimises `sum((y - b - f(x))^2) + lambda * |f|^2` over the
#' reproducing kernel Hilbert space, `kernel_logistic()` the negative Bernoulli
#' log-likelihood plus `lambda / 2 * |f|^2`. The intercept `b` is not penalised.
#'
#' Kernel ridge regression has the posterior mean of a Gaussian process with
#' covariance `s2 * K` and noise variance `s2 * lambda`; `s2` is estimated by
#' maximum (restricted) likelihood and used by `predict(se = TRUE)`.
#'
#' @param formula,data Model formula and data frame.
#' @param kernel Kernel, see [kernel_spec()].
#' @param lambda Penalty (positive).
#' @param gamma,degree,coef0 Parameters of the kernel.
#' @param intercept Include an intercept?
#' @param standardize Standardise the predictors?
#' @param maxit,tol Iterations and tolerance of Newton's method.
#' @param object A fitted model.
#' @param newdata Data frame.
#' @param se Return a data frame with the prediction, the posterior standard
#'   deviation of the function (`se`) and of a new observation (`sd`)?
#' @param type `"response"` (probability) or `"link"`.
#' @param ... Not used.
#' @return `kernel_ridge()`: a list with the coefficients `coef`, the intercept
#'   `b`, the `fitted` values, the leave-one-out residuals `loo`, the effective
#'   number of parameters `df` and the (restricted) log-likelihood `loglik` of
#'   the Gaussian process. `kernel_logistic()`: `coef`, `b`, `fitted`,
#'   `deviance`, `objective` and `iter`.
#' @examples
#' f <- kernel_ridge(dist ~ speed, cars, lambda = 0.5, gamma = 0.5)
#' sqrt(mean(f$loo^2)); f$df
#' predict(f, data.frame(speed = c(10, 40)), se = TRUE)
#' g <- kernel_logistic(y ~ ., sim_moons(200, seed = 1), lambda = 0.1, gamma = 1)
#' g$deviance
#' @export
kernel_ridge <- function(formula, data, kernel = "rbf", lambda = 1, gamma = NULL, degree = 2, coef0 = 1, intercept = TRUE, standardize = TRUE) {
  d <- .svm_x(formula, data, standardize); y <- as.numeric(d$y); n <- length(y); if (!(lambda > 0)) stop("'lambda' must be positive")
  k <- .kernel(kernel, gamma = gamma, degree = degree, coef0 = coef0); K <- k(d$X, d$X); A <- K; diag(A) <- diag(A) + lambda; R <- chol(A); P <- chol2inv(R); b <- 0; ld <- 2 * sum(log(diag(R)))
  if (intercept) { v <- rowSums(P); g <- sum(v); b <- sum(v * y) / g; P <- P - tcrossprod(v) / g; ld <- ld + log(g) }       # projection of the constant
  c <- drop(P %*% y); r <- n - intercept; s2 <- sum(y * c) / r
  structure(c(list(coef = c, b = b, fitted = y - lambda * c, loo = c / diag(P), df = n - lambda * sum(diag(P)), s2 = s2, loglik = -(r * log(2 * pi * s2) + ld + r) / 2, lambda = lambda, kernel = k, X = d$X, y = y,
                   R = R, v = if (intercept) v, intercept = intercept), d[c("center", "scale", "terms", "xlev")]), class = "omniml_kridge")
}

#' @rdname kernel_ridge
#' @export
predict.omniml_kridge <- function(object, newdata, se = FALSE, ...) {
  X <- .svm_new(object, newdata); Kn <- object$kernel(X, object$X); f <- as.vector(Kn %*% object$coef) + object$b; if (!se) return(f)
  kd <- vapply(seq_len(nrow(X)), function(i) object$kernel(X[i, , drop = FALSE], X[i, , drop = FALSE])[1], 0)
  V <- kd - colSums(backsolve(object$R, t(Kn), transpose = TRUE)^2); if (object$intercept) V <- V + drop(1 - Kn %*% object$v)^2 / sum(object$v)
  V <- pmax(V, 0) * object$s2; data.frame(fit = f, se = sqrt(V), sd = sqrt(V + object$s2 * object$lambda))
}

#' @export
print.omniml_kridge <- function(x, digits = 4, ...) { cat("Kernel ridge regression, ", .kernel_label(x$kernel), " kernel, lambda = ", signif(x$lambda, digits), "\n", sep = "")
  cat("  effective parameters: ", signif(x$df, digits), " (n = ", length(x$y), "), RMSE: ", signif(sqrt(mean((x$y - x$fitted)^2)), digits), " (training), ", signif(sqrt(mean(x$loo^2)), digits), " (leave-one-out)\n", sep = ""); invisible(x) }

#' @rdname kernel_ridge
#' @export
kernel_logistic <- function(formula, data, kernel = "rbf", lambda = 1, gamma = NULL, degree = 2, coef0 = 1, standardize = TRUE, maxit = 100, tol = 1e-8) {
  d <- .svm_x(formula, data, standardize); lev <- .two_levels(d$y); y <- .y01(d$y); n <- length(y); if (!(lambda > 0)) stop("'lambda' must be positive"); if (length(unique(y)) < 2) stop("both classes are needed")
  k <- .kernel(kernel, gamma = gamma, degree = degree, coef0 = coef0); K <- k(d$X, d$X); c <- numeric(n); b <- qlogis(mean(y)); nll <- function(f) -sum(y * plogis(f, log.p = TRUE) + (1 - y) * plogis(-f, log.p = TRUE))
  f <- rep(b, n); o <- nll(f); it <- 0
  repeat { it <- it + 1; p <- plogis(f); w <- pmax(p * (1 - p), 1e-10); z <- f + (y - p) / w; A <- K; diag(A) <- diag(A) + lambda / w; R <- chol(A)
    S <- backsolve(R, backsolve(R, cbind(z, 1), transpose = TRUE)); b1 <- sum(S[, 1]) / sum(S[, 2]); c1 <- S[, 1] - b1 * S[, 2]; t <- 1
    repeat { cn <- c + t * (c1 - c); bn <- b + t * (b1 - b); u <- drop(K %*% cn); on <- nll(u + bn) + lambda / 2 * sum(cn * u); if (on <= o + 1e-12 * abs(o) || t < 1e-8) break; t <- t / 2 }
    done <- abs(o - on) < tol * (abs(o) + tol); c <- cn; b <- bn; f <- u + bn; o <- on; if (done || it >= maxit) break }
  structure(c(list(coef = c, b = b, fitted = plogis(f), deviance = 2 * nll(f), objective = o, iter = it, lambda = lambda, kernel = k, X = d$X, y = y, levels = lev), d[c("center", "scale", "terms", "xlev")]), class = "omniml_klogistic")
}

#' @rdname kernel_ridge
#' @export
predict.omniml_klogistic <- function(object, newdata, type = c("response", "link"), ...) { type <- match.arg(type)
  f <- as.vector(object$kernel(.svm_new(object, newdata), object$X) %*% object$coef) + object$b; if (type == "link") f else plogis(f) }

#' @export
print.omniml_klogistic <- function(x, digits = 4, ...) { cat("Kernel logistic regression, ", .kernel_label(x$kernel), " kernel, lambda = ", signif(x$lambda, digits), "\n", sep = "")
  cat("  n = ", length(x$y), ", deviance: ", signif(x$deviance, digits), ", training error: ", signif(mean((x$fitted > 0.5) != x$y), digits), "\n", sep = ""); invisible(x) }

#' Kernel principal components and kernel discriminant analysis
#'
#' `kernel_pca()` computes the eigenvectors of the centred kernel matrix.
#' `kernel_discriminant()` maximises the between-class scatter relative to the
#' within-class scatter (plus `ridge` times the identity) in the feature space and assigns new
#' observations to the closest class mean of the discriminant scores.
#'
#' @param x Numeric matrix or data frame.
#' @param k Number of components.
#' @param formula,data Model formula with a factor as outcome and data frame.
#' @param kernel,gamma,degree,coef0 Kernel, see [kernel_spec()].
#' @param ridge Regularisation, relative to the mean diagonal element of the
#'   within-class matrix.
#' @param standardize Standardise the predictors?
#' @param object A fitted object.
#' @param newdata New observations.
#' @param type `"class"` or `"score"`.
#' @param ... Not used.
#' @return `kernel_pca()`: a list with the `scores`, the eigenvalues `values` and
#'   the proportions of variance `explained`. `kernel_discriminant()`: a list
#'   with the `scores` and class `means`.
#' @examples
#' d <- sim_rings(200, seed = 1)
#' plot(kernel_pca(d[1:2], 2, gamma = 0.5)$scores, col = d$y)
#' f <- kernel_discriminant(Species ~ ., iris, gamma = 0.1)
#' mean(predict(f, iris) == iris$Species)
#' @export
kernel_pca <- function(x, k = 2, kernel = "rbf", gamma = NULL, degree = 2, coef0 = 1, standardize = TRUE) {
  X <- as.matrix(x); ctr <- if (standardize) colMeans(X) else rep(0, ncol(X)); scl <- if (standardize) apply(X, 2, sd) else rep(1, ncol(X)); scl[scl == 0] <- 1; X <- sweep(sweep(X, 2, ctr), 2, scl, "/")
  kf <- .kernel(kernel, gamma = gamma, degree = degree, coef0 = coef0); K <- kf(X, X); e <- eigen(kernel_center(K), symmetric = TRUE); v <- pmax(e$values, 0)
  k <- min(k, sum(v > 1e-10 * v[1])); V <- e$vectors[, seq_len(k), drop = FALSE]; V <- sweep(V, 2, sign(V[cbind(max.col(t(abs(V)), "first"), seq_len(k))]), "*")
  structure(list(scores = sweep(V, 2, sqrt(v[seq_len(k)]), "*"), values = v, explained = v / sum(v), A = sweep(V, 2, sqrt(v[seq_len(k)]), "/"), K = K, X = X, kernel = kf, center = ctr, scale = scl), class = "omniml_kpca")
}

#' @rdname kernel_pca
#' @export
predict.omniml_kpca <- function(object, newdata, ...) { X <- sweep(sweep(as.matrix(newdata), 2, object$center), 2, object$scale, "/"); kernel_center(object$K, object$kernel(X, object$X)) %*% object$A }

#' @rdname kernel_pca
#' @export
kernel_discriminant <- function(formula, data, kernel = "rbf", gamma = NULL, degree = 2, coef0 = 1, ridge = 0.01, standardize = TRUE) {
  d <- .svm_x(formula, data, standardize); y <- droplevels(factor(d$y)); n <- length(y); J <- nlevels(y); kf <- .kernel(kernel, gamma = gamma, degree = degree, coef0 = coef0); K <- kf(d$X, d$X)
  M <- vapply(levels(y), function(l) rowMeans(K[, y == l, drop = FALSE]), numeric(n)); nj <- as.vector(table(y)); B <- sweep(M - rowMeans(K), 2, sqrt(nj), "*")
  N <- tcrossprod(K - M[, as.integer(y)]); diag(N) <- diag(N) + ridge * mean(diag(N)); R <- chol(N); s <- svd(backsolve(R, B, transpose = TRUE)); r <- seq_len(min(J - 1, n)); A <- backsolve(R, s$u[, r, drop = FALSE])
  Z <- K %*% A; sdw <- sqrt(colSums((Z - apply(Z, 2, function(z) ave(z, y)))^2) / (n - J)); A <- sweep(A, 2, sdw, "/"); Z <- K %*% A; dimnames(Z) <- list(NULL, paste0("LD", r))
  structure(c(list(A = A, scores = Z, means = rowsum(Z, y) / nj, levels = levels(y), kernel = kf, X = d$X), d[c("center", "scale", "terms", "xlev")]), class = "omniml_kda")
}

#' @rdname kernel_pca
#' @export
predict.omniml_kda <- function(object, newdata, type = c("class", "score"), ...) { type <- match.arg(type); Z <- object$kernel(.svm_new(object, newdata), object$X) %*% object$A
  if (type == "score") Z else factor(object$levels[max.col(-.sqdist(Z, object$means), "first")], object$levels) }

#' Multiple kernel learning
#'
#' Support vector machine with the kernel `sum(eta_m * K_m)`, where the weights
#' `eta` are non-negative, sum to one and minimise the objective of the machine.
#' The algorithm alternates between the machine and the closed-form update of the weights.
#'
#' @param K List of kernel matrices of the same observations.
#' @param y Binary outcome.
#' @param cost Cost of a violation.
#' @param tol Tolerance of the weights.
#' @param maxit Largest number of updates.
#' @param object Result of `multi_kernel()`.
#' @param Knew List of kernel matrices between new (rows) and training observations.
#' @param ... Not used.
#' @return A list with the weights `eta`, `coef`, `b`, the scores `fitted` and
#'   the `objective` of every update.
#' @examples
#' X <- scale(iris[51:150, 1:4])
#' K <- lapply(1:4, function(j) kernel_matrix(X[, j], gamma = 0.5))
#' round(multi_kernel(K, droplevels(iris$Species[51:150]))$eta, 3)
#' @export
multi_kernel <- function(K, y, cost = 1, tol = 1e-4, maxit = 200) {
  s <- 2 * .y01(y) - 1; n <- length(s); M <- length(K); eta <- rep(1 / M, M); h <- numeric(0)
  for (it in seq_len(maxit)) { Kc <- Reduce(`+`, Map(`*`, eta, K)); r <- .smo(Kc, rep(-1, n), s, rep(cost, n), numeric(n), tol = 1e-4); a <- r$a * s; h <- c(h, -r$objective)
    g <- eta * sqrt(pmax(vapply(K, function(k) sum(a * (k %*% a)), 0), 0)); new <- g / sum(g); d <- max(abs(new - eta)); if (d < tol) break; eta <- new }
  structure(list(eta = setNames(eta, names(K)), coef = a, b = r$level, fitted = r$u + r$level, objective = h, iter = it), class = "omniml_mkl")
}

#' @rdname multi_kernel
#' @export
predict.omniml_mkl <- function(object, Knew, ...) drop(Reduce(`+`, Map(`*`, object$eta, Knew)) %*% object$coef) + object$b
