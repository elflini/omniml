#' Gaussian mixture models
#'
#' `gmm()` fits a mixture of normal distributions with the EM algorithm.
#' `mixture_da()` fits one mixture per class and classifies with Bayes' theorem.
#' `semi_em()` fits a normal distribution per class to labelled and unlabelled data.
#'
#' The covariance matrices are `"full"` (one per component), `"shared"` (a common
#' matrix), `"diag"` (one diagonal matrix per component) or `"spherical"`.
#'
#' @param x Numeric matrix, data frame or vector.
#' @param k Number of components.
#' @param cov Covariance structure.
#' @param nstart Number of random starts; the solution with the largest log-likelihood is kept.
#' @param init `"kmeans"` or `"random"` (random observations as means), or a list
#'   with `pi`, `mean` (components in rows) and `cov` (array).
#' @param reg Constant added to the variances, relative to the mean variance of the data.
#' @param maxit,tol Iterations and tolerance (relative change of the log-likelihood).
#' @param seed Random seed.
#' @param formula,data Model formula and data frame; in `semi_em()` the outcome
#'   of unlabelled observations is `NA`.
#' @param components Number of components per class (recycled).
#' @param weight Weight of the unlabelled observations.
#' @param object A fitted model.
#' @param newdata New observations.
#' @param type `"class"`, `"prob"` or `"density"`.
#' @param grid Number of points of an ellipse.
#' @param ... Not used, or graphical parameters.
#' @return `gmm()`: a list with `pi`, `mean`, `cov`, the responsibilities `resp`,
#'   the log-likelihood `loglik`, its `history`, `df`, `aic` and `bic` (smaller
#'   is better) and `starts`, the log-likelihoods of all starts.
#' @examples
#' f <- gmm(faithful, 2, seed = 1); f
#' plot(f)
#' g <- mixture_da(Species ~ Sepal.Width + Petal.Length, iris, 2)
#' mean(predict(g, iris) == iris$Species)
#' d <- iris; d$Species[-seq(1, 150, 10)] <- NA
#' mean(predict(semi_em(Species ~ ., d, "shared"), iris) == iris$Species)
#' @export
gmm <- function(x, k = 2, cov = c("full", "shared", "diag", "spherical"), nstart = 5, init = "kmeans", reg = 1e-6, maxit = 500, tol = 1e-8, seed = NULL) .with_seed(seed, {
  cov <- match.arg(cov); X <- as.matrix(x); if (!is.numeric(X) || anyNA(X)) stop("numeric data without missing values are required"); n <- nrow(X); p <- ncol(X); if (k > n) stop("too many components"); eps <- reg * mean(apply(X, 2, var)); best <- NULL; all <- numeric(0)
  one <- function(P) { h <- numeric(0); for (t in seq_len(maxit)) { E <- .gmm_e(X, P); h <- c(h, sum(E$ll)); if (t > 1 && abs(h[t] - h[t - 1]) < tol * (1 + abs(h[t]))) break; if (t < maxit) P <- .gmm_m(X, E$R, cov, eps) }; c(P, list(resp = E$R, loglik = h[length(h)], history = h, converged = length(h) < maxit)) }
  for (s in seq_len(if (is.list(init)) 1 else nstart)) { P <- if (is.list(init)) init else if (init == "kmeans" && k > 1) { g <- stats::kmeans(X, X[sample.int(n, k), , drop = FALSE] + rnorm(k * p, sd = 1e-6), iter.max = 20)$cluster; .gmm_m(X, outer(g, seq_len(k), "==") * 1, cov, eps) } else { V <- stats::cov(X); list(pi = rep(1 / k, k), mean = X[sample.int(n, k), , drop = FALSE], cov = array(V, c(p, p, k))) }
    f <- tryCatch(suppressWarnings(one(P)), error = function(e) NULL); if (is.null(f) || !is.finite(f$loglik)) next; all <- c(all, f$loglik); if (is.null(best) || f$loglik > best$loglik) best <- f }
  if (is.null(best)) stop("the algorithm failed for all starts; increase 'reg'"); o <- order(best$mean[, 1]); best$pi <- best$pi[o]; best$mean <- best$mean[o, , drop = FALSE]; best$cov <- best$cov[, , o, drop = FALSE]; best$resp <- best$resp[, o, drop = FALSE]; dimnames(best$mean) <- list(NULL, colnames(X))
  df <- k - 1 + k * p + switch(cov, full = k * p * (p + 1) / 2, shared = p * (p + 1) / 2, diag = k * p, spherical = k)
  structure(c(best, list(k = k, type = cov, df = df, aic = 2 * df - 2 * best$loglik, bic = df * log(n) - 2 * best$loglik, starts = all, x = X)), class = "omniml_gmm") })

.gmm_e <- function(X, P, prior = P$pi) { L <- vapply(seq_along(P$pi), function(j) dmvn(X, P$mean[j, ], matrix(P$cov[, , j], ncol(X)), log = TRUE) + log(prior[j]), numeric(nrow(X))); L <- matrix(L, nrow(X)); ll <- .lse(L); list(R = exp(L - ll), ll = ll) }
.gmm_m <- function(X, R, cov, eps, w = NULL) { if (!is.null(w)) R <- R * w; N <- colSums(R); k <- ncol(R); p <- ncol(X); if (any(N < 1e-8)) stop("empty component"); M <- crossprod(R, X) / N; V <- array(0, c(p, p, k)); for (j in seq_len(k)) V[, , j] <- crossprod(sweep(X, 2, M[j, ]) * sqrt(R[, j])) / N[j]
  if (cov == "shared") { S <- matrix(0, p, p); for (j in seq_len(k)) S <- S + N[j] * matrix(V[, , j], p); V[] <- S / sum(N) } else if (cov == "diag") for (j in seq_len(k)) V[, , j] <- diag(diag(matrix(V[, , j], p)), p) else if (cov == "spherical") for (j in seq_len(k)) V[, , j] <- diag(mean(diag(matrix(V[, , j], p))), p)
  for (j in seq_len(k)) V[, , j] <- matrix(V[, , j], p) + diag(eps, p); list(pi = N / sum(N), mean = M, cov = V) }

#' @rdname gmm
#' @export
predict.omniml_gmm <- function(object, newdata, type = c("class", "prob", "density"), ...) { type <- match.arg(type); E <- .gmm_e(as.matrix(newdata), object); switch(type, density = exp(E$ll), prob = E$R, class = max.col(E$R, "first")) }

#' @export
print.omniml_gmm <- function(x, digits = 4, ...) { cat("Gaussian mixture: ", x$k, " components (", x$type, " covariance), n = ", nrow(x$x), "\n", sep = ""); print(round(cbind(pi = x$pi, x$mean), digits)); cat("log-likelihood = ", signif(x$loglik, 6), ", df = ", x$df, ", BIC = ", signif(x$bic, 6), ", ", length(x$history), " iterations\n", sep = ""); invisible(x) }

#' @rdname gmm
#' @export
plot.omniml_gmm <- function(x, grid = 100, ...) { X <- x$x; g <- max.col(x$resp, "first")
  if (ncol(X) == 1) { a <- .arg(list(...), list(main = "", xlab = colnames(X) %||% "x", breaks = 25)); z <- seq(min(X), max(X), length.out = 400); D <- vapply(seq_len(x$k), function(j) x$pi[j] * stats::dnorm(z, x$mean[j, 1], sqrt(x$cov[1, 1, j])), numeric(400)); h <- hist(X, breaks = a$breaks, plot = FALSE); a$ylim <- a$ylim %||% c(0, max(h$density, rowSums(D))); do.call(hist, c(list(X, freq = FALSE, col = "gray92", border = "gray70"), a))
    matplot(z, D, type = "l", lty = 2, col = .pal[(seq_len(x$k) - 1) %% 6 + 1], add = TRUE); lines(z, rowSums(D), lwd = 2); return(invisible(x)) }
  if (ncol(X) != 2) stop("one or two variables are required"); a <- .arg(list(...), list(xlab = colnames(X)[1] %||% "x1", ylab = colnames(X)[2] %||% "x2", cex = 0.6)); do.call(plot, c(list(X[, 1], X[, 2], col = .pal[(g - 1) %% 6 + 1]), a)); t <- seq(0, 2 * pi, length.out = grid)
  for (j in seq_len(x$k)) for (r in sqrt(stats::qchisq(c(0.5, 0.95), 2))) { E <- sweep(r * cbind(cos(t), sin(t)) %*% chol(x$cov[, , j]), 2, x$mean[j, ], "+"); lines(E, col = .pal[(j - 1) %% 6 + 1], lwd = 1.5) }; points(x$mean, pch = 4, lwd = 2); invisible(x) }

#' @rdname gmm
#' @export
mixture_da <- function(formula, data, components = 2, cov = "full", nstart = 5, reg = 1e-4, seed = 1) { d <- .xy(formula, data); y <- .classes(d$y); lev <- levels(y); H <- rep_len(components, length(lev))
  structure(list(levels = lev, prior = as.vector(table(y)) / length(y), models = lapply(seq_along(lev), function(k) gmm(d$X[as.integer(y) == k, , drop = FALSE], H[k], cov, nstart, reg = reg, seed = seed)), terms = d$terms, xlev = d$xlev), class = "omniml_mda") }
#' @rdname gmm
#' @export
predict.omniml_mda <- function(object, newdata, type = c("class", "prob"), ...) { type <- match.arg(type); X <- .newx(object, newdata); L <- vapply(seq_along(object$levels), function(k) .gmm_e(X, object$models[[k]])$ll + log(object$prior[k]), numeric(nrow(X))); L <- matrix(L, nrow(X), dimnames = list(NULL, object$levels)); if (type == "prob") exp(L - .lse(L)) else factor(object$levels[max.col(L, "first")], object$levels) }

#' @rdname gmm
#' @export
semi_em <- function(formula, data, cov = c("full", "shared", "diag", "spherical"), weight = 1, reg = 1e-6, maxit = 500, tol = 1e-8) {
  cov <- match.arg(cov); mf <- model.frame(formula, data, na.action = stats::na.pass); y0 <- model.response(mf); y <- .classes(y0[!is.na(y0)]); lev <- levels(y); u <- is.na(y0); d <- data; d$.one <- 0; tt <- delete.response(terms(mf)); X <- model.matrix(tt, model.frame(tt, data)); X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  Rl <- outer(as.character(y0[!u]), lev, "==") * 1; Xl <- X[!u, , drop = FALSE]; Xu <- X[u, , drop = FALSE]; eps <- reg * mean(apply(X, 2, var)); P <- .gmm_m(Xl, Rl, cov, eps); h <- numeric(0)
  ll <- function(P) { L <- .gmm_ll(Xl, P); sum(L[Rl == 1]) }
  for (t in seq_len(maxit)) { E <- if (any(u)) .gmm_e(Xu, P) else list(R = NULL, ll = 0); h <- c(h, ll(P) + weight * sum(E$ll)); if (!any(u) || (t > 1 && abs(h[t] - h[t - 1]) < tol * (1 + abs(h[t])))) break; P <- .gmm_m(rbind(Xl, Xu), rbind(Rl, E$R), cov, eps, c(rep(1, nrow(Xl)), rep(weight, nrow(Xu)))) }
  structure(c(P, list(levels = lev, history = h, loglik = h[length(h)], terms = tt, xlev = stats::.getXlevels(tt, mf))), class = "omniml_semi") }
.gmm_ll <- function(X, P) matrix(vapply(seq_along(P$pi), function(j) dmvn(X, P$mean[j, ], matrix(P$cov[, , j], ncol(X)), log = TRUE) + log(P$pi[j]), numeric(nrow(X))), nrow(X))
#' @rdname gmm
#' @export
predict.omniml_semi <- function(object, newdata, type = c("class", "prob"), ...) { type <- match.arg(type); R <- .gmm_e(.newx(object, newdata), object)$R; colnames(R) <- object$levels; if (type == "prob") R else factor(object$levels[max.col(R, "first")], object$levels) }

#' Mean and covariance matrix of normal data with missing values
#'
#' Maximum likelihood estimates under ignorable missingness, computed with the EM algorithm.
#'
#' @param x Numeric matrix or data frame with missing values.
#' @param maxit,tol Iterations and tolerance (largest change of the standardised estimates).
#' @return A list with `mean`, `cov`, the `imputed` data (conditional means) and the
#'   `history` of the observed-data log-likelihood.
#' @examples
#' x <- as.matrix(iris[1:50, 1:4]); x[cbind(1:20, rep(1:4, 5))] <- NA
#' em_normal(x)$mean
#' @export
em_normal <- function(x, maxit = 1000, tol = 1e-8) {
  X <- as.matrix(x); n <- nrow(X); p <- ncol(X); if (any(colSums(!is.na(X)) < 2)) stop("every variable needs observed values"); X <- X[rowSums(!is.na(X)) > 0, , drop = FALSE]; n <- nrow(X); m <- colMeans(X, na.rm = TRUE); s0 <- apply(X, 2, sd, na.rm = TRUE); S <- diag(s0^2, p); g <- split(seq_len(n), apply(is.na(X), 1, function(r) paste(which(r), collapse = ","))); h <- numeric(0)
  for (t in seq_len(maxit)) { T <- matrix(0, p, p); Z <- X; l <- 0
    for (i in g) { u <- is.na(X[i[1], ]); o <- !u; l <- l + sum(dmvn(X[i, o, drop = FALSE], m[o], S[o, o, drop = FALSE], log = TRUE)); if (any(u)) { B <- S[u, o, drop = FALSE] %*% solve(S[o, o]); Z[i, u] <- t(m[u] + B %*% (t(X[i, o, drop = FALSE]) - m[o])); T[u, u] <- T[u, u] + length(i) * (S[u, u] - B %*% S[o, u, drop = FALSE]) } }
    h <- c(h, l); m1 <- colMeans(Z); S1 <- (crossprod(sweep(Z, 2, m1)) + T) / n; d <- max(abs(m1 - m) / s0, abs(S1 - S) / outer(s0, s0)); m <- m1; S <- S1; if (d < tol) break }
  dimnames(S) <- list(colnames(X), colnames(X)); list(mean = m, cov = S, imputed = Z, history = h, iter = t) }
