# ---- metric learning ------------------------------------------------------------------

.new_metric <- function(L, method, ...) { L <- unname(L); structure(c(list(L = L, M = crossprod(L), method = method), list(...)), class = "omniml_metric") }

#' Metric learning
#'
#' Learns a linear map `L`, or equivalently the matrix `M = L'L` of a generalised Mahalanobis distance, from classes or from pairs of similar and dissimilar observations.
#'
#' @details
#' `within_metric()`: inverse of the pooled within-class covariance matrix. `mmc()`: maximises the sum of the distances of dissimilar pairs while the sum of the squared
#' distances of similar pairs is bounded. `nca()`: maximises the expected leave-one-out accuracy of a stochastic nearest neighbour rule. `lmnn()`: large margin nearest neighbours, a convex problem in `M` solved by
#' projected subgradients. `itml()`: stays close to `M0` in the LogDet divergence subject to bounds on the squared distances of pairs.
#'
#' @param x Numeric matrix or data frame (standardised beforehand if necessary).
#' @param y Classes.
#' @param ridge Weight of the shrinkage towards a multiple of the identity.
#' @param pairs Matrix or data frame with the columns `i`, `j` and `similar` (0/1); default: [metric_pairs()] of `y`.
#' @param q Number of rows of `L`; default: number of variables.
#' @param lambda Weight of the squared norm of `L` (relative to the number of observations).
#' @param init Starting value of `L`; default: principal axes scaled to unit variance times one half, and `nstart` small random matrices.
#' @param nstart Number of random starts; the best solution is returned.
#' @param k Number of target neighbours.
#' @param mu Weight of the margin violations.
#' @param gamma Slack parameter; large values enforce the bounds.
#' @param bounds Upper bound of the squared distances of similar pairs and lower bound of dissimilar pairs; default: 5% and 95% quantile of the squared distances.
#' @param M0 Prior matrix; default: identity.
#' @param n Number of similar and of dissimilar pairs.
#' @param maxit,tol Number of iterations and tolerance.
#' @param seed Random seed.
#' @param object,... A fitted object; not used.
#' @param newdata Observations to transform.
#' @return Object of class `omniml_metric` with `L`, `M` and details of the algorithm (`objective`, `history`); `predict()` returns the transformed data `x L'`. `metric_pairs()`: matrix of pairs.
#' @examples
#' X <- scale(iris[1:4]); f <- nca(X, iris$Species, 2); f$objective / 150
#' plot(predict(f, X), col = iris$Species)
#' mean(predict(knn_model(X, iris$Species, 3, metric = lmnn(X, iris$Species))) == iris$Species)
#' @export
nca <- function(x, y, q = ncol(x), lambda = 0, init = NULL, nstart = 5, maxit = 200, seed = NULL) .with_seed(seed, { X <- unname(as.matrix(x)); n <- nrow(X); p <- ncol(X); S <- outer(as.integer(factor(y)), as.integer(factor(y)), "=="); diag(S) <- FALSE; I <- if (is.null(init)) { e <- pca(X, q); q <- ncol(e$rotation); c(list(0.5 * t(e$rotation) / sqrt(e$values[seq_len(q)])), replicate(nstart, matrix(rnorm(q * p, sd = 0.5 / sqrt(p * mean(apply(X, 2, stats::var)))), q), simplify = FALSE)) } else list(unname(as.matrix(init))); q <- nrow(I[[1]])
  ev <- new.env(); fg <- function(l) { if (!identical(l, ev$l)) { L <- matrix(l, q); Z <- tcrossprod(X, L); D <- .sqdist(Z, Z); diag(D) <- Inf; D <- D - apply(D, 1, min); P <- exp(-D); P <- P / rowSums(P); pi <- rowSums(P * S); W <- P * pi - P * S; W <- W + t(W); ev$g <- c(2 * L %*% (crossprod(X, rowSums(W) * X) - crossprod(X, W %*% X)) - 2 * lambda * n * L); ev$f <- sum(pi) - lambda * n * sum(L^2); ev$l <- l; ev$p <- pi }; ev }
  R <- lapply(I, function(L) stats::optim(c(L), function(l) -fg(l)$f, function(l) -fg(l)$g, method = "L-BFGS-B", control = list(maxit = maxit, factr = 1e4))); st <- -vapply(R, `[[`, 0, "value"); b <- which.max(st); o <- R[[b]]; fg(o$par); .new_metric(matrix(o$par, q), "nca", objective = -o$value, prob = ev$p, start = fg(c(I[[b]]))$f, starts = st) })

#' @rdname nca
#' @export
within_metric <- function(x, y, ridge = 0) { X <- as.matrix(x); y <- factor(y); R <- X - (rowsum(X, y) / as.vector(table(y)))[as.integer(y), ]; S <- crossprod(R) / (nrow(X) - nlevels(y)); p <- ncol(X); S <- (1 - ridge) * S + ridge * mean(diag(S)) * diag(p); .new_metric(backsolve(chol(S), diag(p), transpose = TRUE), "within") }

#' @rdname nca
#' @export
metric_pairs <- function(y, n = 200, seed = NULL) .with_seed(seed, { y <- as.integer(factor(y)); A <- which(upper.tri(diag(length(y))), arr.ind = TRUE); s <- y[A[, 1]] == y[A[, 2]]; pick <- function(i) .resample_vec(i, min(n, length(i))); i <- c(pick(which(s)), pick(which(!s))); cbind(i = A[i, 1], j = A[i, 2], similar = s[i] * 1) })

#' @rdname nca
#' @export
mmc <- function(x, y = NULL, pairs = metric_pairs(y, Inf), q = ncol(x), maxit = 500) { X <- unname(as.matrix(x)); pairs <- as.matrix(pairs); V <- X[pairs[, 1], , drop = FALSE] - X[pairs[, 2], , drop = FALSE]; s <- pairs[, 3] == 1; A <- crossprod(V[s, , drop = FALSE]); B <- V[!s, , drop = FALSE]; p <- ncol(X); m <- sum(!s)
  f <- function(l) { L <- matrix(l, q); d <- sqrt(rowSums(tcrossprod(B, L)^2) + 1e-12); sum((L %*% A) * L) - log(sum(d) / m) }; g <- function(l) { L <- matrix(l, q); d <- sqrt(rowSums(tcrossprod(B, L)^2) + 1e-12); c(2 * L %*% A - L %*% crossprod(B, B / d) / sum(d)) }
  L0 <- diag(1, q, p) / sqrt(sum(diag(A))); if (q < p) L0 <- t(pca(X, q)$rotation) / sqrt(sum(diag(A))); o <- stats::optim(c(L0), f, g, method = "BFGS", control = list(maxit = maxit, reltol = 1e-12)); L <- matrix(o$par, q); L <- L / sqrt(sum((L %*% A) * L)); d <- sum(sqrt(rowSums(tcrossprod(B, L)^2))); .new_metric(L * sqrt(p / sum(L^2)), "mmc", objective = d, start = sum(sqrt(rowSums(B^2))) / sqrt(sum(diag(A)))) }

#' @rdname nca
#' @export
lmnn <- function(x, y, k = 3, mu = 1, maxit = 500, tol = 1e-6) { X <- unname(as.matrix(x)); y <- as.integer(factor(y)); n <- nrow(X); p <- ncol(X); D <- .sqdist(X, X); D[outer(y, y, "!=")] <- Inf; diag(D) <- Inf; if (min(table(y)) <= k) stop("a class has too few members"); T <- .nn_index(D, k); i <- rep(seq_len(n), k); j <- c(T); G0 <- crossprod(X[i, ] - X[j, ]); dif <- outer(y, y, "!=")
  ev <- function(M) { L <- .psd_root(M); Z <- tcrossprod(X, L); D <- .sqdist(Z, Z); dt <- D[cbind(i, j)]; H <- pmax(1 + dt - D[i, , drop = FALSE], 0) * dif[i, , drop = FALSE]; a <- H > 0; W <- matrix(0, n, n); cnt <- rowSums(a); W[cbind(i, j)] <- cnt; R <- rowsum(a * 1, i, reorder = TRUE); A <- W - R; A <- A + t(A); list(f = sum(dt) + mu * sum(H), g = G0 + mu * (crossprod(X, rowSums(A) * X) - crossprod(X, A %*% X)), active = sum(a)) }
  proj <- function(M) { e <- eigen((M + t(M)) / 2, symmetric = TRUE); v <- pmax(e$values, 0); e$vectors %*% (v * t(e$vectors)) }; M <- diag(p); b <- ev(M); h <- b$f; st <- 1 / max(abs(eigen(b$g, TRUE, TRUE)$values)); f0 <- b$f; a0 <- b$active
  for (it in seq_len(maxit)) { ok <- FALSE; for (r in 1:40) { N <- proj(M - st * b$g); c <- if (max(abs(N)) > 0) ev(N) else list(f = Inf); if (c$f < b$f) { ok <- TRUE; break }; st <- st / 2 }; if (!ok) break; e <- (b$f - c$f) / b$f; M <- N; b <- c; h <- c(h, b$f); st <- st * 1.2; if (e < tol && it > 20) break }
  L <- .psd_root(M); .new_metric(L, "lmnn", objective = b$f, history = h, active = c(start = a0, end = b$active), targets = T) }

#' @rdname nca
#' @export
itml <- function(x, y = NULL, pairs = metric_pairs(y, 200, seed = 1), bounds = NULL, gamma = 1, M0 = NULL, maxit = 1000, tol = 1e-4) { X <- unname(as.matrix(x)); p <- ncol(X); pairs <- as.matrix(pairs); V <- X[pairs[, 1], , drop = FALSE] - X[pairs[, 2], , drop = FALSE]; V <- V; s <- pairs[, 3] == 1; keep <- rowSums(V^2) > 0; V <- V[keep, , drop = FALSE]; s <- s[keep]; if (is.null(bounds)) bounds <- unname(quantile(as.vector(stats::dist(X))^2, c(0.05, 0.95))); M <- if (is.null(M0)) diag(p) else M0; d <- ifelse(s, 1, -1); xi <- ifelse(s, bounds[1], bounds[2]); l <- numeric(length(s)); lo <- l
  o <- order(-s); for (it in seq_len(maxit)) { for (c in o) { v <- V[c, ]; Mv <- drop(M %*% v); w <- sum(v * Mv); if (w <= 0) next; if (s[c]) { a <- min(l[c], gamma / (gamma + 1) * (1 / w - 1 / xi[c])); l[c] <- l[c] - a; b <- a / (1 - a * w); xi[c] <- 1 / (1 / xi[c] + a / gamma) } else { a <- min(l[c], gamma / (gamma + 1) * (1 / xi[c] - 1 / w)); l[c] <- l[c] - a; b <- -a / (1 + a * w); xi[c] <- 1 / (1 / xi[c] - a / gamma) }; M <- M + b * tcrossprod(Mv) }
    nr <- sqrt(sum(l^2)) + sqrt(sum(lo^2)); if (nr == 0 || sum(abs(lo - l)) / nr < tol) break; lo <- l }
  M <- (M + t(M)) / 2; I <- if (is.null(M0)) diag(p) else M0; A <- solve(I, M); .new_metric(.psd_root(M), "itml", divergence = sum(diag(A)) - determinant(A)$modulus[1] - p, bounds = bounds, iterations = it) }

#' @rdname nca
#' @export
predict.omniml_metric <- function(object, newdata, ...) tcrossprod(as.matrix(newdata), object$L)

#' @rdname nca
#' @export
print.omniml_metric <- function(x, ...) { cat("Metric (", x$method, "): ", ncol(x$L), " variables, rank ", nrow(x$L), "\n", sep = ""); print(round(x$M, 3)); invisible(x) }

#' Embedding network with a contrastive or triplet loss
#'
#' A network with one hidden layer (`tanh`) that maps similar observations to nearby points.
#'
#' @param x Numeric matrix or data frame.
#' @param y Classes.
#' @param q Dimension of the embedding.
#' @param hidden Number of hidden units.
#' @param loss `"triplet"` or `"contrastive"`.
#' @param margin Margin.
#' @param mining Triplets: `"hard"` (closest negative of the batch), `"semihard"` (closest negative that is farther than the positive) or `"random"`.
#' @param epochs,batch,lr Training parameters.
#' @param decay Weight of the squared weights.
#' @param seed Random seed.
#' @param object,... A fitted object; not used.
#' @param newdata New observations.
#' @return Object of class `omniml_metric_net` with the parameters and the `history` of the loss; `predict()` returns the embedding.
#' @examples
#' f <- metric_net(iris[1:4], iris$Species, epochs = 30, seed = 1); plot(predict(f, iris[1:4]), col = iris$Species)
#' @export
metric_net <- function(x, y, q = 2, hidden = 16, loss = c("triplet", "contrastive"), margin = 1, mining = c("semihard", "hard", "random"), epochs = 100, batch = 64, lr = 0.01, decay = 1e-4, seed = NULL) .with_seed(seed, { loss <- match.arg(loss); mining <- match.arg(mining); s <- .center_scale(as.matrix(x)); X <- unname(s$Z); y <- as.integer(factor(y)); n <- nrow(X); p <- ncol(X); if (min(table(y)) < 2) stop("a class has a single member"); batch <- min(batch, n)
  net <- function(P, X) ad_mm(ad_act(ad_mm(X, P$W1) + ad_mm(matrix(1, nrow(X), 1), P$b1), "tanh"), P$W2); P <- nn_params(W1 = c(p, hidden), b1 = c(1, hidden), W2 = c(hidden, q)); fw <- function(P, X) (tanh(sweep(X %*% P$W1, 2, P$b1, "+"))) %*% P$W2; opt <- optimizer("adam", lr); h <- numeric(epochs); m <- max(1, floor(n / batch)); sq <- function(d) ad_mm(d * d, matrix(1, q, 1))
  for (e in seq_len(epochs)) { L <- 0; for (b in seq_len(m)) { i <- sample.int(n, batch); Z <- fw(P, X[i, , drop = FALSE]); D <- .sqdist(Z, Z); S <- outer(y[i], y[i], "=="); diag(S) <- NA; pos <- apply(S, 1, function(r) { w <- which(r); if (length(w)) .resample_vec(w, 1) else NA }); neg <- vapply(seq_along(i), function(a) { w <- which(!S[a, ]); if (!length(w) || is.na(pos[a])) return(NA_integer_); if (mining == "semihard") { v <- w[D[a, w] > D[a, pos[a]]]; if (length(v)) w <- v }; if (mining == "random") .resample_vec(w, 1) else w[which.min(D[a, w])] }, 0L); ok <- which(!is.na(pos) & !is.na(neg)); if (!length(ok)) next
      A <- X[i[ok], , drop = FALSE]; Q <- X[i[pos[ok]], , drop = FALSE]; N <- X[i[neg[ok]], , drop = FALSE]
      f <- function(P) { za <- net(P, A); dp <- sq(za - net(P, Q)); dn <- sq(za - net(P, N)); l <- if (loss == "triplet") ad_mean(ad_act(dp - dn + margin, "relu")) else { r <- ad_act(margin - (dn + 1e-8)^0.5, "relu"); ad_mean(dp + r * r) }; l + decay * (ad_sum(P$W1 * P$W1) + ad_sum(P$W2 * P$W2)) }
      g <- ad_grad(f, P); L <- L + attr(g, "value") / m; P <- opt$step(P, g, lr, c(FALSE, FALSE, FALSE)) }; h[e] <- L }
  structure(list(params = P, history = h, center = s$center, scale = s$scale, forward = fw, loss = loss), class = "omniml_metric_net") })

#' @rdname metric_net
#' @export
predict.omniml_metric_net <- function(object, newdata, ...) object$forward(object$params, unname(sweep(sweep(as.matrix(newdata), 2, object$center), 2, object$scale, "/")))
