# ---- multidimensional scaling and graph methods ---------------------------------------

#' Multidimensional scaling
#'
#' @details
#' `"classical"`: eigenvectors of the doubly centred squared dissimilarities. `"metric"` and `"ordinal"` minimise the normalised stress with
#' iterative majorisation (SMACOF); the ordinal variant replaces the dissimilarities by a monotone regression (ties may be broken).
#'
#' @param d `dist` object or numeric data (Euclidean distances).
#' @param k Number of dimensions.
#' @param type Variant.
#' @param init Starting configuration; default: the classical solution.
#' @param maxit,tol Number of iterations and tolerance of the stress.
#' @param x,... A fitted object; not used.
#' @return Object of class `omniml_mds` with `points`, `values` (all eigenvalues, classical), the `stress` (Kruskal's stress 1), its `history`, and the disparities `dhat`.
#' @examples
#' m <- mds(eurodist); round(m$stress, 3); mds(eurodist, type = "ordinal")$stress
#' @export
mds <- function(d, k = 2, type = c("classical", "metric", "ordinal"), init = NULL, maxit = 1000, tol = 1e-8) { type <- match.arg(type); lab <- if (inherits(d, "dist")) attr(d, "Labels") else rownames(as.data.frame(d)); D <- .asD(d); n <- nrow(D); if (k >= n) stop("'k' is too large"); e <- .cmd(D^2, k); Z <- if (is.null(init) || type == "classical") e$Z else as.matrix(init); l <- lower.tri(D); dl <- D[l]; h <- numeric(0)
  st <- function(dz, dh) sqrt(sum((dz - dh)^2) / sum(dz^2))
  if (type == "classical") { dh <- dl; s <- st(as.vector(stats::dist(Z)), dl) } else { o <- order(dl); for (it in seq_len(maxit)) { dz <- as.vector(stats::dist(Z)); if (type == "ordinal") { oo <- order(dl, dz); f <- numeric(length(dl)); f[oo] <- stats::isoreg(dz[oo])$yf; dh <- f } else dh <- dl * sum(dl * dz) / sum(dl^2)
      h[it] <- st(dz, dh); if (it > 1 && h[it - 1] - h[it] < tol) break; R <- matrix(0, n, n); R[l] <- ifelse(dz > 1e-12, dh / dz, 0); R <- R + t(R); Z <- (rowSums(R) * Z - R %*% Z) / n }; s <- h[length(h)]; Z <- sweep(Z, 2, colMeans(Z)); Z <- Z %*% svd(Z)$v }
  dimnames(Z) <- list(lab, NULL); structure(list(points = Z, values = e$values, stress = s, history = h, dhat = dh, d = dl, type = type), class = "omniml_mds") }
.cmd <- function(D2, k) { m <- rowMeans(D2); B <- -0.5 * (D2 - outer(m, m, "+") + mean(m)); e <- eigen((B + t(B)) / 2, symmetric = TRUE); j <- seq_len(k); if (e$values[k] <= 0) stop("fewer than 'k' positive eigenvalues"); list(Z = .flip(e$vectors[, j, drop = FALSE]) %*% diag(sqrt(e$values[j]), k), values = e$values, means = m, U = e$vectors[, j, drop = FALSE]) }

#' @rdname mds
#' @export
print.omniml_mds <- function(x, ...) { cat("Multidimensional scaling (", x$type, "), ", ncol(x$points), " dimensions, stress ", signif(x$stress, 4), "\n", sep = ""); invisible(x) }

.knn_graph <- function(D, k) { diag(D) <- Inf; I <- .nn_index(D, k); G <- matrix(FALSE, nrow(D), nrow(D)); G[cbind(rep(seq_len(nrow(D)), k), c(I))] <- TRUE; G }
.components <- function(G) { n <- nrow(G); z <- integer(n); c <- 0L; while (any(z == 0L)) { c <- c + 1L; q <- which(z == 0L)[1]; while (length(q)) { z[q] <- c; q <- which(z == 0L & colSums(G[q, , drop = FALSE]) > 0) } }; z }
.shortest <- function(W) { for (k in seq_len(nrow(W))) W <- pmin(W, outer(W[, k], W[k, ], "+")); W }

#' Isomap
#'
#' Classical scaling of the shortest path lengths in the graph of the nearest neighbours.
#'
#' @param x Numeric matrix or data frame.
#' @param k Number of neighbours of the graph.
#' @param q Number of dimensions.
#' @param object,... A fitted object; not used.
#' @param newdata New observations; they are connected with their `k` nearest training observations.
#' @return Object of class `omniml_isomap` with `points`, the matrix `geodesic` of path lengths, the logical matrix `graph`, the eigenvalues `values` and the `residual` variance (one minus the squared
#'   correlation between path lengths and distances in the embedding).
#' @examples
#' d <- sim_manifold("swiss", 300, seed = 1); f <- isomap(d[1:3], 8); f$residual
#' plot(f$points, col = hcl.colors(10)[cut(d$t, 10)])
#' @export
isomap <- function(x, k = 10, q = 2) { X <- as.matrix(x); D <- sqrt(.sqdist(X, X)); diag(D) <- 0; G <- .knn_graph(D, k); G <- G | t(G); z <- .components(G); if (max(z) > 1) stop("the graph has ", max(z), " components (largest: ", max(tabulate(z)), " observations); increase 'k'"); W <- D; W[!G] <- Inf; diag(W) <- 0; W <- .shortest(W); e <- .cmd(W^2, q); l <- lower.tri(W); structure(list(points = e$Z, geodesic = W, graph = G, values = e$values, residual = 1 - cor(W[l], as.vector(stats::dist(e$Z)))^2, X = X, k = k, means = e$means), class = "omniml_isomap") }

#' @rdname isomap
#' @export
predict.omniml_isomap <- function(object, newdata, ...) { D <- sqrt(.sqdist(as.matrix(newdata), object$X)); I <- .nn_index(D, object$k); G <- t(vapply(seq_len(nrow(D)), function(i) apply(object$geodesic[I[i, ], , drop = FALSE] + D[i, I[i, ]], 2, min), numeric(ncol(D)))); Z <- object$points; -0.5 * sweep(G^2, 2, object$means) %*% sweep(Z, 2, colSums(Z^2), "/") }

#' Locally linear embedding and spectral embeddings
#'
#' `lle()` preserves the weights that reconstruct an observation from its neighbours. `laplacian_map()` solves the generalised eigenproblem of the graph Laplacian. `diffusion_map()` uses
#' the eigenvectors of the transition matrix of a random walk with Gaussian affinities.
#'
#' @param x Numeric matrix or data frame.
#' @param k Number of neighbours.
#' @param q Number of dimensions.
#' @param reg Regularisation of the local Gram matrices, relative to the trace.
#' @param sigma Bandwidth of the affinities `exp(-d^2 / (2 sigma^2))`; `laplacian_map()`: `NULL` for weights of one; `diffusion_map()`: `NULL` for the median distance to the neighbour `k`.
#' @param t Number of steps.
#' @param alpha Exponent of the density correction (1 removes the influence of the sampling density).
#' @param object,... A fitted object; not used.
#' @param newdata New observations.
#' @return Lists with `points` and `values`; `lle()`: also the weights `W`; `laplacian_map()`: the affinities `W`; `diffusion_map()`: the transition matrix `P` and the stationary distribution
#'   `pi`.
#' @examples
#' d <- sim_manifold("s_curve", 300, seed = 1); par(mfrow = c(1, 3)); cl <- hcl.colors(10)[cut(d$t, 10)]
#' plot(lle(d[1:3], 12)$points, col = cl, main = "lle", xlab = "", ylab = ""); plot(laplacian_map(d[1:3], 12)$points, col = cl, main = "laplacian_map", xlab = "", ylab = "")
#' plot(diffusion_map(d[1:3])$points, col = cl, main = "diffusion_map", xlab = "", ylab = "")
#' @export
lle <- function(x, k = 10, q = 2, reg = 1e-3) { X <- unname(as.matrix(x)); n <- nrow(X); D <- .sqdist(X, X); diag(D) <- Inf; I <- .nn_index(D, k); W <- matrix(0, n, n); W[cbind(rep(seq_len(n), k), c(I))] <- .lle_weights(X, X, I, reg); A <- diag(n) - W; e <- eigen(crossprod(A), symmetric = TRUE); j <- n - seq_len(q); structure(list(points = .flip(e$vectors[, j, drop = FALSE]) * sqrt(n), values = rev(e$values)[seq_len(q + 1)], W = W, X = X, k = k, reg = reg), class = "omniml_lle") }
.lle_weights <- function(Z, X, I, reg) { k <- ncol(I); t(vapply(seq_len(nrow(Z)), function(i) { G <- tcrossprod(sweep(X[I[i, ], , drop = FALSE], 2, Z[i, ])); tr <- sum(diag(G)); diag(G) <- diag(G) + if (tr > 0) reg * tr else reg; w <- solve(G, rep(1, k)); w / sum(w) }, numeric(k))) }

#' @rdname lle
#' @export
predict.omniml_lle <- function(object, newdata, ...) { Z <- unname(as.matrix(newdata)); I <- .nn_index(.sqdist(Z, object$X), object$k); W <- .lle_weights(Z, object$X, I, object$reg); t(vapply(seq_len(nrow(Z)), function(i) drop(W[i, ] %*% object$points[I[i, ], , drop = FALSE]), numeric(ncol(object$points)))) }

#' @rdname lle
#' @export
laplacian_map <- function(x, k = 10, q = 2, sigma = NULL) { X <- as.matrix(x); D2 <- .sqdist(X, X); G <- .knn_graph(D2, k); W <- (G + t(G)) / 2; if (!is.null(sigma)) W <- (W > 0) * exp(-D2 / (2 * sigma^2)); z <- .components(W > 0); if (max(z) > 1) stop("the graph has ", max(z), " components; increase 'k'"); s <- 1 / sqrt(rowSums(W)); e <- eigen(s * t(s * W), symmetric = TRUE); j <- 1 + seq_len(q); list(points = .flip(e$vectors[, j, drop = FALSE] * s), values = 1 - e$values[c(1, j)], W = W) }

#' @rdname lle
#' @export
diffusion_map <- function(x, sigma = NULL, q = 2, t = 1, alpha = 0, k = 10) { X <- as.matrix(x); D2 <- .sqdist(X, X); diag(D2) <- 0; if (is.null(sigma)) sigma <- median(sqrt(apply(D2, 1, function(r) sort(r, partial = k + 1)[k + 1]))); W <- exp(-D2 / (2 * sigma^2)); d0 <- rowSums(W); W <- W / outer(d0, d0)^alpha; d <- rowSums(W); s <- 1 / sqrt(d); e <- eigen(s * t(s * W), symmetric = TRUE); j <- 1 + seq_len(q); Psi <- .flip(e$vectors[, j, drop = FALSE] * s * sqrt(sum(d))); structure(list(points = sweep(Psi, 2, e$values[j]^t, "*"), values = e$values, psi = Psi, P = W / d, pi = d / sum(d), sigma = sigma, t = t, alpha = alpha, X = X, d0 = d0), class = "omniml_diffusion") }

#' @rdname lle
#' @export
predict.omniml_diffusion <- function(object, newdata, ...) { W <- exp(-.sqdist(unname(as.matrix(newdata)), unname(object$X)) / (2 * object$sigma^2)); W <- W / outer(rowSums(W), object$d0)^object$alpha; j <- 1 + seq_len(ncol(object$psi)); sweep((W / rowSums(W)) %*% object$psi, 2, object$values[j]^(object$t - 1), "*") }

# ---- neighbour embeddings -------------------------------------------------------------

# conditional probabilities with the given perplexity (vectorised bisection over all rows)
.perplexity <- function(D2, perplexity, tol = 1e-6) { n <- nrow(D2); diag(D2) <- Inf; D2 <- D2 - apply(D2, 1, min); b <- rep(1, n); lo <- rep(0, n); hi <- rep(Inf, n); H0 <- log(perplexity)
  for (i in 1:200) { P <- exp(-D2 * b); s <- rowSums(P); Q <- D2 * P; Q[!is.finite(Q)] <- 0; H <- log(s) + b * rowSums(Q) / s; d <- H - H0; if (max(abs(d)) < tol) break; u <- d > 0; lo[u] <- b[u]; hi[!u] <- b[!u]; b <- ifelse(is.finite(hi), (lo + hi) / 2, b * 2) }; list(P = P / s, sigma = sqrt(1 / (2 * b))) }

#' Neighbour embeddings: t-SNE and UMAP
#'
#' Exact implementations for up to about one thousand observations. All pairs are used in every iteration.
#'
#' @details
#' `tsne()` minimises the Kullback-Leibler divergence with momentum, adaptive gains and early exaggeration. `umap()` builds the fuzzy graph of
#' the nearest neighbours and moves the points along the *expected* update of the usual stochastic algorithm: with `repulsion = "sampled"` the repulsion of a pair has the
#' weight `negative * (d_i + d_j) / (2 n)` that follows from negative sampling (`d_i`: sum of the affinities of a point); `"full"` uses the weight
#' `1 - w_ij` of the cross-entropy.
#'
#' @param x Numeric matrix, data frame or `dist` object.
#' @param q Number of dimensions.
#' @param perplexity Effective number of neighbours.
#' @param init `"pca"`, `"random"`, `"spectral"` (UMAP) or a matrix.
#' @param maxit Number of iterations.
#' @param exaggeration,early Factor of the affinities during the first `early` iterations.
#' @param lr Learning rate; `tsne()`: default `max(n / exaggeration / 4, 50)`.
#' @param k Number of neighbours, the point itself included.
#' @param min_dist Distance in the embedding at which the similarity starts to decrease.
#' @param negative Number of negative samples per edge.
#' @param repulsion `"sampled"` or `"full"`.
#' @param seed Random seed.
#' @return `tsne()`: list with `points`, the divergence `kl`, its `history` (every 10 iterations), the matrix `P` and the bandwidths `sigma`; `umap()`: list with `points`, the graph
#'   `W`, the constants `a`, `b`, `rho` and `sigma`.
#' @examples
#' d <- sim_shapes("blobs", 90, seed = 1); par(mfrow = c(1, 2))
#' plot(tsne(d[1:2], perplexity = 15, maxit = 300, seed = 1)$points, col = d$group, main = "tsne", xlab = "", ylab = "")
#' plot(umap(d[1:2], k = 10, maxit = 200, seed = 1)$points, col = d$group, main = "umap", xlab = "", ylab = "")
#' @export
tsne <- function(x, q = 2, perplexity = 30, init = "pca", maxit = 1000, exaggeration = 12, early = 250, lr = NULL, seed = NULL) .with_seed(seed, { D2 <- .asD(x)^2; n <- nrow(D2); if (3 * perplexity > n - 1) stop("'perplexity' is too large"); r <- .perplexity(D2, perplexity); P <- pmax((r$P + t(r$P)) / (2 * n), 1e-300); diag(P) <- 0; Z <- .emb_init(init, x, D2, q, n); if (is.null(lr)) lr <- max(n / exaggeration / 4, 50); U <- Z * 0; g <- Z * 0 + 1; cP <- sum(P[P > 0] * log(P[P > 0])); h <- numeric(0)
  for (it in seq_len(maxit)) { f <- if (it <= early) exaggeration else 1; K <- 1 / (1 + .sqdist(Z, Z)); diag(K) <- 0; s <- sum(K); W <- (f * P - K / s) * K; G <- 4 * (rowSums(W) * Z - W %*% Z); inc <- (U > 0) != (G > 0); g <- pmax(ifelse(inc, g + 0.2, g * 0.8), 0.01); U <- (if (it <= early) 0.5 else 0.8) * U - lr * g * G; Z <- Z + U; Z <- sweep(Z, 2, colMeans(Z)); if (it %% 10 == 0 || it == maxit) { K <- 1 / (1 + .sqdist(Z, Z)); diag(K) <- 0; s <- sum(K); h <- c(h, cP - sum(P * log(pmax(K, 1e-300)), na.rm = TRUE) + log(s)) } }
  list(points = Z, kl = h[length(h)], history = h, P = P, sigma = r$sigma) })
.emb_init <- function(init, x, D2, q, n, sd = 1e-4) { if (is.matrix(init) || is.data.frame(init)) return(unname(as.matrix(init))); if (init == "random") return(matrix(rnorm(n * q, sd = sd), n)); if (init != "pca") stop("unknown 'init'"); Z <- .cmd(D2, q)$Z; Z / stats::sd(Z[, 1]) * sd }

#' @rdname tsne
#' @export
umap <- function(x, q = 2, k = 15, min_dist = 0.1, init = "spectral", maxit = 500, lr = 1, negative = 5, repulsion = c("sampled", "full"), seed = NULL) .with_seed(seed, { repulsion <- match.arg(repulsion); D <- .asD(x); n <- nrow(D); g <- .fuzzy_graph(D, k); W <- g$W; ab <- .umap_ab(min_dist); a <- ab[1]; b <- ab[2]
  Z <- if (is.character(init) && init == "spectral") { if (max(.components(W > 0)) > 1) .emb_init("pca", x, D^2, q, n, 1) else { s <- 1 / sqrt(rowSums(W)); e <- eigen(s * t(s * W), symmetric = TRUE); e$vectors[, 1 + seq_len(q), drop = FALSE] } } else .emb_init(init, x, D^2, q, n, 1)
  Z <- 10 * sweep(Z, 2, colMeans(Z)) / max(abs(Z)) + rnorm(n * q, sd = 1e-4); dg <- rowSums(W); R <- if (repulsion == "full") 1 - W else negative * outer(dg, dg, "+") / (2 * n); diag(R) <- 0; W2 <- W
  for (it in seq_len(maxit)) { D2 <- .sqdist(Z, Z); db <- D2^b; A <- 2 * a * b * ifelse(D2 > 0, db / D2, 0) / (1 + a * db); B <- 2 * b / ((1e-3 + D2) * (1 + a * db)); C <- pmin(W2 * A, 0.5) - pmin(R * B, 4 / sqrt(D2 + 1e-12)); diag(C) <- 0; G <- rowSums(C) * Z - C %*% Z; G <- pmax(pmin(G, 4), -4); Z <- Z - lr * (1 - (it - 1) / maxit) * G }
  list(points = sweep(Z, 2, colMeans(Z)), W = W, a = a, b = b, rho = g$rho, sigma = g$sigma) })
.fuzzy_graph <- function(D, k) { n <- nrow(D); diag(D) <- 0; S <- D; diag(S) <- -1; I <- .nn_index(S, k)[, -1, drop = FALSE]; d <- matrix(D[cbind(rep(seq_len(n), k - 1), c(I))], n); rho <- apply(d, 1, function(v) if (any(v > 0)) min(v[v > 0]) else 0); lo <- rep(0, n); hi <- rep(Inf, n); s <- rep(1, n); E <- pmax(d - rho, 0); for (i in 1:64) { v <- rowSums(exp(-E / s)); u <- v > log2(k); if (max(abs(v - log2(k))) < 1e-10) break; hi[u] <- s[u]; lo[!u] <- s[!u]; s <- ifelse(is.finite(hi), (lo + hi) / 2, s * 2) }; s <- pmax(s, 1e-3 * rowMeans(cbind(0, d))); W <- matrix(0, n, n); W[cbind(rep(seq_len(n), k - 1), c(I))] <- exp(-E / s); list(W = W + t(W) - W * t(W), rho = rho, sigma = s) }
.umap_ab <- function(min_dist, spread = 1) { u <- seq(0, 3 * spread, length.out = 300); y <- ifelse(u < min_dist, 1, exp(-(u - min_dist) / spread)); f <- function(p) sum((y - 1 / (1 + exp(p[1]) * u^(2 * exp(p[2]))))^2); exp(stats::optim(c(0.4, -0.1), f, method = "BFGS", control = list(reltol = 1e-14, maxit = 500))$par) }
