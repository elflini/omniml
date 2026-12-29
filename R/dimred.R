# ---- nearest neighbours ---------------------------------------------------------------

#' Nearest neighbour prediction with weights and a learned metric
#'
#' @param x Numeric matrix or data frame.
#' @param y Outcome: numeric (regression) or factor/character (classification).
#' @param k Number of neighbours.
#' @param weights `"uniform"`, `"inverse"` (`1 / (d + eps)^q`) or `"gaussian"` (bandwidth: distance to the neighbour `k + 1`).
#' @param q,eps Constants of the inverse distance weights.
#' @param metric Optional metric: an object of [nca()], [lmnn()], [itml()], [mmc()], [within_metric()], [metric_net()] or a positive semidefinite matrix.
#' @param standardize Standardise the variables? Ignored (`FALSE`) when `metric` is given.
#' @param object A fitted object.
#' @param newdata New observations; `NULL`: leave-one-out predictions of the training data.
#' @param type `"response"`, `"prob"` or `"neighbors"` (indices).
#' @param ... Not used.
#' @return Object of class `omniml_knn`; predictions: vector, factor or matrix.
#' @examples
#' f <- knn_model(iris[1:4], iris$Species, 5, "inverse")
#' mean(predict(f) == iris$Species)
#' @export
knn_model <- function(x, y, k = 5, weights = c("uniform", "inverse", "gaussian"), q = 1, eps = 1e-8, metric = NULL, standardize = is.null(metric)) {
  X <- as.matrix(x); n <- nrow(X); if (!is.numeric(X) || anyNA(X)) stop("numeric data without missing values are required"); if (length(y) != n) stop("'x' and 'y' have different sizes"); if (k < 1 || k >= n) stop("invalid 'k'")
  s <- .center_scale(X, standardize && is.null(metric)); tr <- .metric_map(metric); lev <- if (is.numeric(y)) NULL else levels(factor(y))
  structure(list(Z = tr(s$Z), y = if (is.null(lev)) y else as.integer(factor(y)), levels = lev, k = k, weights = match.arg(weights), q = q, eps = eps, center = s$center, scale = s$scale, map = tr), class = "omniml_knn") }
.metric_map <- function(m) if (is.null(m)) function(X) unname(X) else if (is.matrix(m)) { L <- .psd_root(m); function(X) unname(X %*% t(L)) } else function(X) unname(predict(m, X))
.psd_root <- function(M) { e <- eigen((M + t(M)) / 2, symmetric = TRUE); if (min(e$values) < -1e-8 * max(abs(e$values))) stop("the matrix is not positive semidefinite"); k <- e$values > 1e-12 * max(e$values); t(e$vectors[, k, drop = FALSE]) * sqrt(e$values[k]) }

#' @rdname knn_model
#' @export
predict.omniml_knn <- function(object, newdata = NULL, type = c("response", "prob", "neighbors"), ...) { type <- match.arg(type); k <- object$k
  D <- if (is.null(newdata)) { D <- .sqdist(object$Z, object$Z); diag(D) <- Inf; D } else .sqdist(object$map(sweep(sweep(as.matrix(newdata), 2, object$center), 2, object$scale, "/")), object$Z)
  I <- .nn_index(D, min(k + 1, ncol(D))); N <- I[, seq_len(k), drop = FALSE]; if (type == "neighbors") return(N); r <- nrow(D); d <- sqrt(matrix(D[cbind(rep(seq_len(r), k), c(N))], r))
  W <- switch(object$weights, uniform = d * 0 + 1, inverse = 1 / (d + object$eps)^object$q, gaussian = { h <- sqrt(D[cbind(seq_len(r), I[, ncol(I)])]); exp(-0.5 * (d / pmax(h, 1e-300))^2) }); W <- W / rowSums(W)
  if (is.null(object$levels)) return(rowSums(W * matrix(object$y[N], r))); P <- vapply(seq_along(object$levels), function(g) rowSums(W * (matrix(object$y[N], r) == g)), numeric(r)); P <- matrix(P, r, dimnames = list(NULL, object$levels)); if (type == "prob") P else factor(object$levels[max.col(P, "first")], object$levels) }
.nn_index <- function(D, k) { if (k == 1) return(matrix(max.col(-D, "first"))); t(apply(D, 1, function(r) { o <- which(r <= sort(r, partial = k)[k]); o[order(r[o])][seq_len(k)] })) }

# ---- principal components -------------------------------------------------------------

.flip <- function(V) sweep(V, 2, ifelse(V[cbind(max.col(t(abs(V)), "first"), seq_len(ncol(V)))] < 0, -1, 1), "*")

#' Principal component analysis
#'
#' `pca()` uses the singular value decomposition of the centred data. The sign of a component is chosen so that its largest loading
#' is positive. `svd_random()` is the randomised decomposition for large matrices. `principal_angles()` compares two subspaces.
#'
#' @param x Numeric matrix or data frame.
#' @param k Number of components; default: all.
#' @param scale Divide the variables by their standard deviation?
#' @param object,... A fitted object; graphical parameters.
#' @param newdata New observations.
#' @param type `predict()`: `"scores"` or `"reconstruction"`; `plot()`: `"scree"` or `"biplot"`.
#' @param oversample,power Additional random directions and number of power iterations.
#' @param seed Random seed.
#' @param A,B Matrices whose columns span the subspaces.
#' @return `pca()`: list with `scores`, `rotation`, `values` (eigenvalues), `explained` (proportions), `center` and `scale`;
#'   `svd_random()`: list with `u`, `d` and `v`; `principal_angles()`: angles in degrees.
#' @examples
#' f <- pca(USArrests, scale = TRUE); f; plot(f, "biplot")
#' max(abs(predict(f, USArrests, "reconstruction") - USArrests))
#' principal_angles(f$rotation[, 1:2], pca(USArrests[-1, ], scale = TRUE)$rotation[, 1:2])
#' @export
pca <- function(x, k = NULL, scale = FALSE) { X <- as.matrix(x); if (!is.numeric(X) || anyNA(X)) stop("numeric data without missing values are required"); n <- nrow(X); s <- .center_scale(X); if (!scale) { s$scale[] <- 1; s$Z <- sweep(X, 2, s$center) }; v <- svd(s$Z, nu = 0); r <- min(n - 1, ncol(X)); k <- if (is.null(k)) r else min(k, r); V <- .flip(v$v[, seq_len(k), drop = FALSE])
  dimnames(V) <- list(colnames(X), paste0("PC", seq_len(k))); l <- v$d[seq_len(r)]^2 / (n - 1); structure(list(scores = s$Z %*% V, rotation = V, values = l, explained = l / sum(l), center = s$center, scale = s$scale), class = "omniml_pca") }

#' @rdname pca
#' @export
predict.omniml_pca <- function(object, newdata, type = c("scores", "reconstruction"), ...) { type <- match.arg(type); Z <- if (missing(newdata)) object$scores else sweep(sweep(as.matrix(newdata), 2, object$center), 2, object$scale, "/") %*% object$rotation; if (type == "scores") Z else sweep(sweep(tcrossprod(Z, object$rotation), 2, object$scale, "*"), 2, object$center, "+") }

#' @rdname pca
#' @export
print.omniml_pca <- function(x, ...) { k <- min(8, length(x$values)); cat("Principal components: ", ncol(x$rotation), " of ", length(x$values), "\n", sep = ""); print(round(rbind(eigenvalue = x$values, explained = x$explained, cumulative = cumsum(x$explained))[, seq_len(k), drop = FALSE] |> `colnames<-`(paste0("PC", seq_len(k))), 3)); invisible(x) }

#' @rdname pca
#' @export
plot.omniml_pca <- function(x, type = c("scree", "biplot"), ...) { type <- match.arg(type)
  if (type == "scree") { a <- .arg(list(...), list(xlab = .lab("comp"), ylab = .lab("eigen"), type = "b", pch = 16, col = .pal[1])); do.call(plot, c(list(seq_along(x$values), x$values), a)); return(invisible(x)) }
  if (ncol(x$rotation) < 2) stop("two components are required"); S <- x$scores[, 1:2]; a <- .arg(list(...), list(xlab = sprintf("%s 1 (%.0f%%)", .lab("comp"), 100 * x$explained[1]), ylab = sprintf("%s 2 (%.0f%%)", .lab("comp"), 100 * x$explained[2]), pch = 16, cex = 0.6, col = "grey55", asp = 1)); R <- x$rotation[, 1:2]; f <- 0.9 * min(max(abs(S[, 1])) / max(abs(R[, 1])), max(abs(S[, 2])) / max(abs(R[, 2])))
  if (is.null(a$xlim)) a$xlim <- range(S[, 1], 1.15 * f * R[, 1]); if (is.null(a$ylim)) a$ylim <- range(S[, 2], 1.15 * f * R[, 2])
  do.call(plot, c(list(S[, 1], S[, 2]), a)); abline(h = 0, v = 0, lty = 3, col = "grey70"); arrows(0, 0, f * R[, 1], f * R[, 2], length = 0.08, col = .pal[2], lwd = 1.5); text(1.08 * f * R[, 1], 1.08 * f * R[, 2], rownames(R), col = .pal[2], cex = 0.85, xpd = NA); invisible(x) }

#' @rdname pca
#' @export
svd_random <- function(x, k, oversample = 10, power = 2, seed = NULL) .with_seed(seed, { X <- as.matrix(x); m <- min(k + oversample, dim(X)); Q <- qr.Q(qr(X %*% matrix(rnorm(ncol(X) * m), ncol(X)))); for (i in seq_len(power)) Q <- qr.Q(qr(X %*% qr.Q(qr(crossprod(X, Q))))); s <- svd(crossprod(Q, X)); j <- seq_len(k); list(u = Q %*% s$u[, j, drop = FALSE], d = s$d[j], v = s$v[, j, drop = FALSE]) })

#' @rdname pca
#' @export
principal_angles <- function(A, B) { A <- qr.Q(qr(as.matrix(A))); B <- qr.Q(qr(as.matrix(B))); s <- svd(crossprod(A, B), 0, 0)$d; t <- svd(B - A %*% crossprod(A, B), 0, 0)$d; c <- pmin(s, 1); a <- acos(c); i <- c > 0.99; if (ncol(A) >= ncol(B)) a[i] <- asin(pmin(rev(t)[i], 1)); a * 180 / pi }

#' Number of principal components
#'
#' @details
#' `"parallel"`: a component is kept as long as its eigenvalue exceeds the quantile `level` of the eigenvalues of data with independently permuted
#' columns. `"bicv"`: bi-cross-validation, which leaves out blocks of rows and columns and predicts them from
#' the truncated decomposition of the remaining block. `"rows"` leaves out rows only and projects them on the components; this
#' error always decreases and is included for comparison.
#'
#' @param x Numeric matrix or data frame.
#' @param kmax Largest number of components.
#' @param method Criterion.
#' @param B Number of permutations.
#' @param level Quantile of the permutation distribution.
#' @param folds Number of folds of the rows and of the columns.
#' @param scale Standardise the variables?
#' @param seed Random seed.
#' @return Data frame with the criterion for every number of components; the attribute `best` is the selected number.
#' @examples
#' d <- sim_latent(100, 20, seed = 1); attr(pca_rank(d[1:20], 6, seed = 1), "best")
#' @export
pca_rank <- function(x, kmax = 10, method = c("parallel", "bicv", "rows"), B = 100, level = 0.95, folds = 5, scale = TRUE, seed = NULL) .with_seed(seed, { method <- match.arg(method); X <- as.matrix(x); X <- if (scale) .center_scale(X)$Z else sweep(X, 2, colMeans(X)); n <- nrow(X); p <- ncol(X); kmax <- min(kmax, n - 1, p); ev <- function(X) svd(X, 0, 0)$d[seq_len(kmax)]^2 / (n - 1)
  if (method == "parallel") { l <- ev(X); R <- matrix(replicate(B, ev(apply(X, 2, sample))), kmax); q <- apply(R, 1, quantile, level); ok <- l > q; return(structure(data.frame(k = seq_len(kmax), eigenvalue = l, reference = q), best = if (all(ok)) kmax else which(!ok)[1] - 1L)) }
  fr <- sample(rep_len(seq_len(folds), n)); fc <- sample(rep_len(seq_len(folds), p)); e <- numeric(kmax + 1); ks <- 0:kmax
  if (method == "rows") { for (i in seq_len(folds)) { m <- colMeans(X[fr != i, ]); T <- sweep(X[fr == i, , drop = FALSE], 2, m); V <- svd(sweep(X[fr != i, ], 2, m), 0)$v; V <- V[, seq_len(min(kmax, ncol(V))), drop = FALSE]; Z <- (T %*% V)^2; e <- e + sum(T^2) - c(0, cumsum(colSums(Z))[pmin(seq_len(kmax), ncol(Z))]) } }
  else for (i in seq_len(folds)) for (j in seq_len(folds)) { r <- fr == i; h <- fc == j; m <- colMeans(X[!r, ]); Xc <- sweep(X, 2, m); D <- svd(Xc[!r, !h]); U <- crossprod(D$u, Xc[!r, h, drop = FALSE]); V <- Xc[r, !h, drop = FALSE] %*% D$v; A <- Xc[r, h, drop = FALSE]; F <- A * 0; e[1] <- e[1] + sum(A^2); for (k in seq_len(kmax)) { if (k <= length(D$d) && D$d[k] > 1e-10 * D$d[1]) F <- F + V[, k, drop = FALSE] %*% U[k, , drop = FALSE] / D$d[k]; e[k + 1] <- e[k + 1] + sum((A - F)^2) } }
  structure(data.frame(k = ks, error = e / (n * p)), best = ks[which.min(e)]) })

#' Sparse and robust principal components
#'
#' `sparse_pca()` alternates between the left singular vector and a soft-thresholded loading vector and removes the
#' component from the data before the next one. `robust_pca()` decomposes a matrix into a low-rank and a sparse part (principal component pursuit,
#' alternating direction method of multipliers).
#'
#' @param x Numeric matrix or data frame.
#' @param k Number of components.
#' @param lambda `sparse_pca()`: threshold relative to the largest absolute loading (between 0 and 1; one value or one per component);
#'   `robust_pca()`: weight of the sparse part, default `1 / sqrt(max(dim(x)))`.
#' @param scale Standardise the variables?
#' @param maxit,tol Number of iterations and tolerance.
#' @return `sparse_pca()`: list with `rotation`, `scores`, `nonzero` and the `explained` proportion of variance (adjusted for correlated scores);
#'   `robust_pca()`: list with `L`, `S`, `rank`, `iterations` and the relative `residual`.
#' @examples
#' sparse_pca(mtcars, 2, 0.5, scale = TRUE)$rotation |> round(2)
#' X <- tcrossprod(matrix(rnorm(80), 40), matrix(rnorm(60), 30)); Y <- X; Y[sample(1200, 60)] <- 20
#' f <- robust_pca(Y); f$rank; max(abs(f$L - X))
#' @export
sparse_pca <- function(x, k = 2, lambda = 0.3, scale = FALSE, maxit = 500, tol = 1e-8) { X <- as.matrix(x); s <- .center_scale(X); Z <- if (scale) s$Z else sweep(X, 2, s$center); E <- Z; lambda <- rep_len(lambda, k); if (any(lambda < 0 | lambda >= 1)) stop("'lambda' must be in [0, 1)"); V <- matrix(0, ncol(X), k, dimnames = list(colnames(X), paste0("SPC", seq_len(k))))
  for (j in seq_len(k)) { d <- svd(E, 1, 1); u <- d$u[, 1]; v <- d$v[, 1] * d$d[1]; th <- lambda[j] * max(abs(v)); for (i in seq_len(maxit)) { b <- drop(crossprod(E, u)); w <- sign(b) * pmax(abs(b) - th, 0); if (!any(w != 0)) break; e <- max(abs(w - v)) / max(abs(w)); v <- w; u <- drop(E %*% v); u <- u / sqrt(sum(u^2)); if (e < tol) break }; w <- v / sqrt(sum(v^2)); V[, j] <- w; E <- E - tcrossprod(drop(E %*% w), w) }
  V <- .flip(V); S <- Z %*% V; R <- qr.R(qr(S)); list(rotation = V, scores = S, nonzero = colSums(V != 0), explained = diag(R)^2 / sum(Z^2), center = s$center, scale = if (scale) s$scale else s$scale^0) }

#' @rdname sparse_pca
#' @export
robust_pca <- function(x, lambda = NULL, maxit = 1000, tol = 1e-7) { X <- as.matrix(x); if (is.null(lambda)) lambda <- 1 / sqrt(max(dim(X))); mu <- prod(dim(X)) / (4 * sum(abs(X))); Y <- S <- X * 0; soft <- function(a, t) sign(a) * pmax(abs(a) - t, 0); nx <- sqrt(sum(X^2))
  for (i in seq_len(maxit)) { s <- svd(X - S + Y / mu); d <- pmax(s$d - 1 / mu, 0); L <- s$u %*% (d * t(s$v)); S0 <- S; S <- soft(X - L + Y / mu, lambda / mu); R <- X - L - S; Y <- Y + mu * R; r <- sqrt(sum(R^2)); q <- mu * sqrt(sum((S - S0)^2)); if (r < tol * nx && q < tol * nx * 10) break; if (r > 10 * q) mu <- 2 * mu else if (q > 10 * r) mu <- mu / 2 }
  dimnames(L) <- dimnames(X); list(L = L, S = S, rank = sum(d > 1e-6 * d[1]), objective = sum(d) + lambda * sum(abs(S)), iterations = i, residual = r / nx) }

#' Probabilistic principal component analysis
#'
#' Maximum likelihood estimates of `x = mean + W z + e`: closed form for complete data, the EM algorithm when values are missing.
#'
#' @param x Numeric matrix or data frame, possibly with missing values.
#' @param k Number of latent variables.
#' @param method `"auto"`, `"closed"` or `"em"`.
#' @param maxit,tol Number of EM iterations and tolerance of the relative change of the log-likelihood.
#' @param object,... A fitted object; not used.
#' @param newdata New observations.
#' @param type `"scores"` (posterior mean), `"loglik"` (per observation) or `"impute"`.
#' @return Object of class `omniml_ppca` with `W`, `sigma2`, `mean`, `loglik`, the posterior means `scores`, `imputed` data and the `history` of the log-likelihood.
#' @examples
#' X <- as.matrix(iris[1:4]); f <- ppca(X, 2); f$sigma2; mean(eigen(cov(X))$values[3:4]) * 149 / 150
#' Y <- X; Y[1, 1] <- NA; ppca(Y, 2)$imputed[1, ]
#' @export
ppca <- function(x, k, method = c("auto", "closed", "em"), maxit = 2000, tol = 1e-9) { method <- match.arg(method); X <- as.matrix(x); n <- nrow(X); p <- ncol(X); O <- !is.na(X); if (k < 0 || k >= p) stop("'k' must be smaller than the number of variables"); if (any(rowSums(O) == 0)) stop("a row without observed values"); if (method == "auto") method <- if (all(O)) "closed" else "em"; if (method == "closed" && !all(O)) stop("missing values need the EM algorithm"); mu <- colMeans(X, na.rm = TRUE); h <- numeric(0)
  if (method == "closed" || k == 0) { if (!all(O)) stop("'k' must be positive with missing values"); e <- eigen(crossprod(sweep(X, 2, mu)) / n, symmetric = TRUE); s2 <- mean(e$values[(k + 1):p]); W <- if (k) .flip(e$vectors[, seq_len(k), drop = FALSE]) %*% diag(sqrt(pmax(e$values[seq_len(k)] - s2, 0)), k) else matrix(0, p, 0) }
  else { F <- X; F[!O] <- mu[col(X)[!O]]; e <- eigen(stats::cov(F), symmetric = TRUE); s2 <- max(mean(e$values[(k + 1):p]), 1e-6); W <- e$vectors[, seq_len(k), drop = FALSE] %*% diag(sqrt(pmax(e$values[seq_len(k)] - s2, s2)), k); X0 <- X; X0[!O] <- 0; pat <- apply(O, 1, function(o) paste(which(o), collapse = ",")); gr <- split(seq_len(n), pat)
    for (it in seq_len(maxit)) { Z <- matrix(0, n, k); V <- vector("list", length(gr)); ll <- 0; for (g in seq_along(gr)) { i <- gr[[g]]; o <- O[i[1], ]; Wo <- W[o, , drop = FALSE]; M <- crossprod(Wo) + diag(s2, k); Mi <- solve(M); R <- sweep(X[i, o, drop = FALSE], 2, mu[o]); Zi <- R %*% Wo %*% Mi; Z[i, ] <- Zi; V[[g]] <- s2 * Mi; q <- sum(o); ll <- ll - 0.5 * (length(i) * (q * log(2 * pi) + (q - k) * log(s2) + determinant(M)$modulus[1]) + (sum(R^2) - sum((R %*% Wo) * Zi)) / s2) }
      h[it] <- ll; if (it > 1 && ll - h[it - 1] < tol * abs(ll)) break; Z1 <- cbind(Z, 1); num <- 0; W1 <- matrix(0, p, k + 1); Vg <- lapply(V, function(v) rbind(cbind(v, 0), 0)); og <- vapply(gr, function(i) O[i[1], ], logical(p)); ng <- lengths(gr)
      for (j in seq_len(p)) { i <- O[, j]; A <- crossprod(Z1[i, , drop = FALSE]) + Reduce(`+`, Map(function(v, m) v * m, Vg, ng * og[j, ])); w <- solve(A, crossprod(Z1[i, , drop = FALSE], X[i, j])); W1[j, ] <- w; num <- num + sum(X[i, j]^2) - sum(w * crossprod(Z1[i, , drop = FALSE], X[i, j])) }
      W <- W1[, seq_len(k), drop = FALSE]; mu <- W1[, k + 1]; s2 <- num / sum(O) }
    if (k > 0) { s <- svd(W); W <- .flip(s$u) %*% diag(s$d, k) } }
  dimnames(W) <- list(colnames(X), NULL); r <- structure(list(W = W, sigma2 = s2, mean = setNames(mu, colnames(X)), history = h, method = method), class = "omniml_ppca"); r$scores <- predict(r, X); r$loglik <- sum(predict(r, X, "loglik")); r$imputed <- predict(r, X, "impute"); r }

#' @rdname ppca
#' @export
predict.omniml_ppca <- function(object, newdata, type = c("scores", "loglik", "impute"), ...) { type <- match.arg(type); X <- as.matrix(newdata); W <- object$W; k <- ncol(W); s2 <- object$sigma2; n <- nrow(X); Z <- matrix(0, n, k); l <- numeric(n); O <- !is.na(X); pat <- apply(O, 1, function(o) paste(which(o), collapse = ","))
  for (i in split(seq_len(n), pat)) { o <- O[i[1], ]; q <- sum(o); if (q == 0) { l[i] <- 0; next }; R <- sweep(X[i, o, drop = FALSE], 2, object$mean[o]); if (k) { Wo <- W[o, , drop = FALSE]; M <- crossprod(Wo) + diag(s2, k); Z[i, ] <- t(solve(M, t(R %*% Wo))); ld <- determinant(M)$modulus[1]; e <- rowSums((R %*% Wo) * Z[i, , drop = FALSE]) } else ld <- e <- 0; l[i] <- -0.5 * (q * log(2 * pi) + (q - k) * log(s2) + ld + (rowSums(R^2) - e) / s2) }
  if (type == "scores") return(Z); if (type == "loglik") return(l); F <- sweep(tcrossprod(Z, W), 2, object$mean, "+"); X[!O] <- F[!O]; X }

#' Partial least squares
#'
#' @param x Numeric matrix or data frame.
#' @param y Numeric vector or matrix.
#' @param k Number of components.
#' @param scale Standardise the variables (and the outcomes)?
#' @param object,... A fitted object; not used.
#' @param newdata New observations.
#' @param type `"response"` or `"scores"`.
#' @param ncomp Number of components that are used for the prediction.
#' @return Object of class `omniml_pls` with the `scores`, the weights `W`, the loadings `P`, the matrix `R` that maps the centred variables to the scores, the coefficients `Q` of the outcomes on the scores and the coefficients
#'   `coef` of the original variables.
#' @examples
#' f <- pls_model(mtcars[-1], mtcars$mpg, 2, scale = TRUE); cor(predict(f, mtcars[-1]), mtcars$mpg)^2
#' @export
pls_model <- function(x, y, k = 2, scale = TRUE) { X <- as.matrix(x); Y <- as.matrix(y); sx <- .center_scale(X); sy <- .center_scale(Y); if (!scale) { sx$scale[] <- 1; sx$Z <- sweep(X, 2, sx$center); sy$scale[] <- 1; sy$Z <- sweep(Y, 2, sy$center) }; E <- sx$Z; F <- sy$Z; p <- ncol(X); k <- min(k, qr(E)$rank); W <- P <- matrix(0, p, k, dimnames = list(colnames(X), NULL)); Q <- matrix(0, ncol(Y), k); T <- matrix(0, nrow(X), k)
  for (j in seq_len(k)) { C <- crossprod(E, F); w <- if (ncol(F) == 1) C[, 1] / sqrt(sum(C^2)) else svd(C, 1, 0)$u[, 1]; w <- w * if (w[which.max(abs(w))] < 0) -1 else 1; t <- drop(E %*% w); tt <- sum(t^2); q <- drop(crossprod(E, t)) / tt; W[, j] <- w; P[, j] <- q; T[, j] <- t; Q[, j] <- crossprod(F, t) / tt; E <- E - tcrossprod(t, q); F <- F - tcrossprod(t, Q[, j]) }
  R <- W %*% solve(crossprod(P, W)); structure(list(scores = T, W = W, P = P, R = R, Q = Q, coef = sweep(tcrossprod(R, Q) / sx$scale, 2, sy$scale, "*"), center = sx$center, scale = sx$scale, ycenter = sy$center, yscale = sy$scale), class = "omniml_pls") }

#' @rdname pls_model
#' @export
predict.omniml_pls <- function(object, newdata, type = c("response", "scores"), ncomp = ncol(object$W), ...) { type <- match.arg(type); j <- seq_len(ncomp); Z <- sweep(sweep(as.matrix(newdata), 2, object$center), 2, object$scale, "/") %*% object$R[, j, drop = FALSE]; if (type == "scores") return(Z); R <- sweep(sweep(tcrossprod(Z, object$Q[, j, drop = FALSE]), 2, object$yscale, "*"), 2, object$ycenter, "+"); if (ncol(R) == 1) unname(drop(R)) else R }

#' Pre-images of kernel principal components
#'
#' Finds points in the input space whose feature vectors are close to the projections on the first components (fixed-point iteration for the Gaussian kernel).
#'
#' @param object Object returned by [kernel_pca()] with the kernel `"rbf"`.
#' @param newdata Observations that are projected; default: training data.
#' @param maxit,tol Number of iterations and tolerance.
#' @return Matrix of points in the original units.
#' @examples
#' d <- sim_moons(150, 0.1, seed = 1)[1:2]; f <- kernel_pca(d, 6, gamma = 1)
#' plot(d, col = "grey"); points(kernel_preimage(f), pch = 16, cex = 0.5)
#' @export
kernel_preimage <- function(object, newdata = NULL, maxit = 300, tol = 1e-6) { if (attr(object$kernel, "type") != "rbf") stop("only for the kernel \"rbf\""); X <- object$X; S <- if (is.null(newdata)) object$scores else predict(object, newdata); Z <- if (is.null(newdata)) X else sweep(sweep(as.matrix(newdata), 2, object$center), 2, object$scale, "/"); G <- tcrossprod(S, object$A); G <- G - rowMeans(G) + 1 / nrow(X)
  for (i in seq_len(maxit)) { W <- G * object$kernel(Z, X); d <- rowSums(W); ok <- abs(d) > 1e-12; N <- Z; N[ok, ] <- (W[ok, , drop = FALSE] %*% X) / d[ok]; e <- max(abs(N - Z)); Z <- N; if (e < tol) break }; sweep(sweep(Z, 2, object$scale, "*"), 2, object$center, "+") }

# ---- quality --------------------------------------------------------------------------

#' Quality of an embedding
#'
#' `embedding_quality()` compares the distances and neighbourhoods of the data and of the embedding. `procrustes()` removes translation,
#' rotation, reflection and (optionally) scale before two configurations are compared. `intrinsic_dim()` estimates the intrinsic dimension from the
#' distances to the nearest neighbours.
#'
#' @param x Data matrix or `dist` object.
#' @param z Embedding.
#' @param k Number of neighbours; `intrinsic_dim()`: one or several numbers.
#' @param ref Reference configuration.
#' @param scale Adjust the scale?
#' @param method `"mle"` (Levina and Bickel, inverse estimates averaged) or `"twonn"` (ratio of the two smallest distances).
#' @return `embedding_quality()`: vector with the neighbourhood `preservation`, `trustworthiness`, `continuity`, the correlation of the distances
#'   (`cor_dist`) and of their ranks (`rank_dist`), and the raw `stress` after optimal scaling. `procrustes()`: list with the transformed `z`, the root mean squared error `rmse`
#'   and `r2`. `intrinsic_dim()`: estimates.
#' @examples
#' d <- sim_manifold("swiss", 200, seed = 1); z <- isomap(d[1:3], 10)$points
#' round(embedding_quality(d[1:3], z), 2); procrustes(z, d[c("t", "h")])$r2; intrinsic_dim(d[1:3], c(5, 10))
#' @export
embedding_quality <- function(x, z, k = 10) { A <- .asD(x); B <- .asD(z); n <- nrow(A); if (nrow(B) != n) stop("'x' and 'z' have different sizes"); if (2 * n - 3 * k - 1 <= 0) stop("'k' is too large"); rk <- function(D) { diag(D) <- -1; t(apply(D, 1, rank, ties.method = "first")) - 1 }; Ra <- rk(A); Rb <- rk(B); ia <- Ra <= k & Ra > 0; ib <- Rb <= k & Rb > 0; c0 <- 2 / (n * k * (2 * n - 3 * k - 1)); l <- lower.tri(A); a <- A[l]; b <- B[l]; s <- sum(a * b) / sum(b^2)
  c(preservation = sum(ia & ib) / (n * k), trustworthiness = 1 - c0 * sum((Ra - k)[ib & !ia]), continuity = 1 - c0 * sum((Rb - k)[ia & !ib]), cor_dist = cor(a, b), rank_dist = cor(rank(a), rank(b)), stress = sqrt(sum((a - s * b)^2) / sum(a^2))) }

#' @rdname embedding_quality
#' @export
procrustes <- function(z, ref, scale = TRUE) { Z <- as.matrix(z); R <- as.matrix(ref); m <- max(ncol(Z), ncol(R)); pad <- function(A) cbind(A, matrix(0, nrow(A), m - ncol(A))); Z <- unname(pad(Z)); R <- unname(pad(R)); mr <- colMeans(R); Z <- sweep(Z, 2, colMeans(Z)); C <- sweep(R, 2, mr); s <- svd(crossprod(Z, C)); Q <- tcrossprod(s$u, s$v); b <- if (scale) sum(s$d) / sum(Z^2) else 1; F <- b * Z %*% Q; list(z = sweep(F, 2, mr, "+"), rmse = sqrt(sum((F - C)^2) / nrow(C)), r2 = 1 - sum((F - C)^2) / sum(C^2), rotation = Q, scale = b) }

#' @rdname embedding_quality
#' @export
intrinsic_dim <- function(x, k = 10, method = c("mle", "twonn")) { method <- match.arg(method); D <- .asD(x); n <- nrow(D); diag(D) <- Inf; S <- t(apply(D, 1, function(r) sort(r, partial = seq_len(max(k, 2)))[seq_len(max(k, 2))])); if (any(S[, 1] == 0)) stop("duplicated observations"); if (method == "twonn") return((n - 1) / sum(log(S[, 2] / S[, 1]))); if (any(k < 3)) stop("'k' must be at least 3"); setNames(vapply(k, function(m) 1 / mean(rowSums(log(S[, m] / S[, seq_len(m - 1), drop = FALSE])) / (m - 2)), 0), k) }

#' Simulated data for dimension reduction
#'
#' `sim_manifold()` places points on a surface or curve in three dimensions: `"swiss"` (rolled-up sheet), `"s_curve"`, `"helix"` (closed curve) or `"sphere"` (half sphere). The columns
#' `t` and `h` are the intrinsic coordinates. `sim_latent()` draws variables that depend on few latent factors with the standard deviations `sd`; the outcome depends on
#' the factors with the coefficients `beta`.
#'
#' @param type Shape.
#' @param n,p Number of observations and variables.
#' @param noise Standard deviation of the noise.
#' @param sd,beta Standard deviations of the factors and coefficients of the standardised factors.
#' @param load_seed Seed of the loadings; data sets with the same value share the loadings.
#' @param seed Random seed.
#' @return Data frame: `x1`, `x2`, `x3`, `t`, `h`; or `x1`, ..., `xp` and `y`.
#' @examples
#' d <- sim_manifold("s_curve", 300, seed = 1); plot(d$x1, d$x3, col = hcl.colors(10)[cut(d$t, 10)])
#' round(pca(sim_latent(100, 10, seed = 1)[1:10])$explained, 2)
#' @export
sim_manifold <- function(type = c("swiss", "s_curve", "helix", "sphere"), n = 500, noise = 0, seed = NULL) .with_seed(seed, { type <- match.arg(type); u <- runif(n); v <- runif(n)
  M <- switch(type, swiss = { a <- 1.5 * pi * sqrt(1 + 8 * u); h <- 21 * v; cbind(a * cos(a), h, a * sin(a), .swiss_length(a), h) }, s_curve = { a <- 3 * pi * (u - 0.5); h <- 2 * v; cbind(sin(a), h, sign(a) * (cos(a) - 1), a, h) }, helix = { a <- 2 * pi * u; cbind((2 + cos(8 * a)) * cos(a), (2 + cos(8 * a)) * sin(a), sin(8 * a), a, 0) }, sphere = { a <- 2 * pi * u; h <- v; r <- sqrt(1 - h^2); cbind(r * cos(a), r * sin(a), h, a, h) })
  M[, 1:3] <- M[, 1:3] + rnorm(3 * n, sd = noise); setNames(as.data.frame(M), c("x1", "x2", "x3", "t", "h")) })
.swiss_length <- function(a) (a * sqrt(1 + a^2) + asinh(a)) / 2

#' @rdname sim_manifold
#' @export
sim_latent <- function(n = 100, p = 30, sd = c(3, 2, 1), beta = c(0, 0, 1), noise = 1, load_seed = 1, seed = NULL) { q <- length(sd); if (length(beta) != q) stop("'sd' and 'beta' must have the same length"); A <- .with_seed(load_seed, qr.Q(qr(matrix(rnorm(p * q), p)))) * sqrt(p); .with_seed(seed, { F <- matrix(rnorm(n * q), n); X <- F %*% (sd * t(A)) + matrix(rnorm(n * p, sd = noise), n); colnames(X) <- paste0("x", seq_len(p)); data.frame(X, y = drop(F %*% beta) + rnorm(n, sd = 0.5)) }) }

#' Pipeline steps for dimension reduction
#'
#' The transformation is estimated from the training part of every resample; see [ml_pipeline()].
#'
#' @param k Number of components.
#' @param scale Standardise the variables?
#' @param metric Function `(x, y)` that returns a metric, e.g. `function(x, y) nca(x, y, 2)`.
#' @return A pipeline step.
#' @examples
#' p <- ml_pipeline(step_pca(2), learner_knn(5))
#' cv_evaluate(p, Species ~ ., iris, rs_cv(150, 5, seed = 1), "error_rate")
#' @export
step_pca <- function(k = 2, scale = TRUE) ml_step(paste0("pca", k), function(data, outcome) { v <- setdiff(names(data)[vapply(data, is.numeric, NA)], outcome); list(v = v, f = pca(data[v], k, scale)) }, function(params, data) cbind(data[setdiff(names(data), params$v)], as.data.frame(predict(params$f, data[params$v]))))

#' @rdname step_pca
#' @export
step_pls <- function(k = 2, scale = TRUE) ml_step(paste0("pls", k), function(data, outcome) { v <- setdiff(names(data)[vapply(data, is.numeric, NA)], outcome); y <- data[[outcome]]; Y <- if (is.numeric(y)) y else { y <- droplevels(factor(y)); outer(as.integer(y), seq_len(nlevels(y))[if (nlevels(y) == 2) 2 else TRUE], "==") * 1 }; list(v = v, f = pls_model(data[v], Y, k, scale)) },
  function(params, data) { Z <- predict(params$f, data[params$v], "scores"); colnames(Z) <- paste0("PLS", seq_len(ncol(Z))); cbind(data[setdiff(names(data), params$v)], as.data.frame(Z)) })

#' @rdname step_pca
#' @export
step_metric <- function(metric) ml_step("metric", function(data, outcome) { v <- setdiff(names(data)[vapply(data, is.numeric, NA)], outcome); s <- .center_scale(as.matrix(data[v])); list(v = v, s = s[c("center", "scale")], f = metric(s$Z, data[[outcome]])) },
  function(params, data) { Z <- predict(params$f, sweep(sweep(as.matrix(data[params$v]), 2, params$s$center), 2, params$s$scale, "/")); colnames(Z) <- paste0("Z", seq_len(ncol(Z))); cbind(data[setdiff(names(data), params$v)], as.data.frame(Z)) })
