# ---- dissimilarities ------------------------------------------------------------------

#' Dissimilarities between observations
#'
#' @details
#' `"euclidean"`, `"manhattan"`, `"chebyshev"` and `"minkowski"` (exponent `q`) use the variable weights `w`;
#' `"standardized"` divides the differences by the standard deviations; `"mahalanobis"` uses the inverse of
#' `cov` (default: covariance matrix of the data). `"cosine"` and `"correlation"` are one minus the
#' similarity of two rows. `"matching"`, `"jaccard"` and `"hamming"` need 0/1 data. `"gower"` accepts
#' numeric variables (absolute difference divided by the range), ordered factors (ranks), factors and
#' logical variables (0 or 1); variables named in `asymmetric` are 0/1 variables whose joint absences are ignored.
#'
#' With missing values the Euclidean, Manhattan and Minkowski distances use the variables observed in both rows and
#' multiply the sum by the ratio of all to the used variables; Gower's coefficient averages over the
#' observed variables. A pair without common variables gets `NA`.
#'
#' @param x Numeric matrix or data frame; for `"gower"` a data frame.
#' @param method Name of the dissimilarity.
#' @param q Exponent of the Minkowski distance.
#' @param w Non-negative weights of the variables.
#' @param cov Covariance matrix of the Mahalanobis distance.
#' @param asymmetric Names of asymmetric binary variables (Gower).
#' @return Object of class `dist`.
#' @examples
#' x <- as.matrix(iris[c(1, 51, 101), 1:4])
#' dissimilarity(x); dissimilarity(x, "mahalanobis", cov = cov(iris[1:4]))
#' dissimilarity(sim_phenotypes(4, seed = 1)[1:7], "gower")
#' @export
dissimilarity <- function(x, method = c("euclidean", "manhattan", "chebyshev", "minkowski", "standardized", "mahalanobis", "cosine", "correlation", "matching", "jaccard", "hamming", "gower"),
                          q = 2, w = NULL, cov = NULL, asymmetric = NULL) {
  method <- match.arg(method); if (method == "gower") return(.gower(as.data.frame(x), w, asymmetric))
  if (is.data.frame(x) && !all(vapply(x, function(v) is.numeric(v) || is.logical(v), NA))) stop("numeric variables are required; use \"gower\" for mixed data")
  X <- as.matrix(x) * 1; n <- nrow(X); p <- ncol(X); if (n < 2) stop("at least two rows are required"); if (is.null(w)) w <- rep(1, p); if (length(w) != p || any(w < 0)) stop("'w' needs one non-negative weight per variable")
  lab <- rownames(X); out <- function(D) { D <- as.matrix(D); diag(D) <- 0; dimnames(D) <- if (is.null(lab)) NULL else list(lab, lab); stats::as.dist(D) }
  if (method %in% c("matching", "jaccard", "hamming")) { if (!all(X %in% 0:1)) stop("0/1 data are required"); a <- tcrossprod(X); one <- rowSums(X); m <- outer(one, one, "+") - 2 * a
    return(out(switch(method, hamming = m, matching = m / p, jaccard = ifelse(a + m == 0, 0, m / (a + m))))) }
  if (method %in% c("cosine", "correlation")) { if (anyNA(X)) stop("missing values"); if (method == "correlation") X <- X - rowMeans(X); l <- sqrt(rowSums(X^2)); if (any(l == 0)) stop("a row has length zero"); return(out(pmax(1 - tcrossprod(X / l), 0))) }
  if (method == "standardized") { s <- apply(X, 2, sd, na.rm = TRUE); if (any(s == 0)) stop("constant variable"); w <- w / s^2; method <- "euclidean" }
  if (method == "mahalanobis") { if (anyNA(X)) stop("missing values"); if (is.null(cov)) cov <- stats::cov(X); R <- tryCatch(chol(cov), error = function(e) stop("the covariance matrix is not positive definite", call. = FALSE)); return(out(sqrt(.sqdist(t(backsolve(R, t(X), transpose = TRUE)), t(backsolve(R, t(X), transpose = TRUE)))))) }
  if (method == "manhattan") q <- 1 else if (method == "euclidean") q <- 2 else if (method == "chebyshev") q <- Inf; if (q < 1) stop("'q' must be at least 1")
  O <- !is.na(X); D <- N <- matrix(0, n, n)
  for (j in seq_len(p)) { d <- abs(outer(X[, j], X[, j], "-")); o <- outer(O[, j], O[, j]); d[o == 0] <- 0; N <- N + o; D <- if (is.finite(q)) D + w[j] * d^q else pmax(D, w[j] * d) }
  if (is.finite(q)) D <- (D * p / N)^(1 / q); D[N == 0] <- NA; out(D)
}
.gower <- function(x, w, asymmetric) { p <- ncol(x); n <- nrow(x); if (is.null(w)) w <- rep(1, p); if (length(w) != p) stop("'w' needs one weight per variable"); S <- W <- matrix(0, n, n)
  for (j in seq_len(p)) { v <- x[[j]]; if (is.character(v)) v <- factor(v); o <- outer(!is.na(v), !is.na(v)) * w[j]; u <- as.numeric(v)
    if (names(x)[j] %in% asymmetric) { u <- u - min(u, na.rm = TRUE); d <- outer(u, u, "!=") * 1; o[outer(u, u, "+") == 0] <- 0 } else if ((is.factor(v) && !is.ordered(v)) || is.logical(v)) d <- outer(u, u, "!=") * 1 else { if (is.ordered(v)) u <- (u - 1) / max(1, nlevels(v) - 1) else { r <- diff(range(u, na.rm = TRUE)); u <- if (r > 0) u / r else u * 0 }; d <- abs(outer(u, u, "-")) }
    d[is.na(d)] <- 0; o[is.na(o)] <- 0; S <- S + d * o; W <- W + o }
  D <- S / W; D[W == 0] <- NA; diag(D) <- 0; stats::as.dist(D) }
.asD <- function(d) { D <- if (inherits(d, "dist")) as.matrix(d) else as.matrix(stats::dist(d)); if (anyNA(D)) stop("missing dissimilarities"); unname(D) }

#' Dynamic time warping
#'
#' @param x,y Numeric vectors.
#' @param window Largest difference of the time indices that are aligned (Sakoe-Chiba band).
#' @return List with the `distance` (sum of absolute differences along the optimal path), the matrix `cost` of
#'   accumulated costs and the matrix `path` of the aligned indices.
#' @examples
#' dtw(c(0, 1, 2, 1, 0), c(0, 0, 1, 2, 1, 0))$distance
#' @export
dtw <- function(x, y, window = Inf) { n <- length(x); m <- length(y); window <- max(window, abs(n - m)); D <- matrix(Inf, n + 1, m + 1); D[1, 1] <- 0
  for (i in seq_len(n)) for (j in seq.int(max(1, i - window), min(m, i + window))) D[i + 1, j + 1] <- abs(x[i] - y[j]) + min(D[i, j + 1], D[i + 1, j], D[i, j])
  i <- n; j <- m; P <- list(c(i, j)); while (i > 1 || j > 1) { k <- which.min(c(D[i, j], D[i, j + 1], D[i + 1, j])); if (k < 3) i <- i - 1; if (k != 2) j <- j - 1; P[[length(P) + 1]] <- c(i, j) }
  list(distance = D[n + 1, m + 1], cost = D[-1, -1, drop = FALSE], path = do.call(rbind, rev(P))) }

# ---- agreement and validity -----------------------------------------------------------

# optimal assignment (Hungarian algorithm): columns assigned to the rows of a cost matrix with nrow <= ncol
.assign <- function(C) { n <- nrow(C); m <- ncol(C); u <- numeric(n + 1); v <- numeric(m + 1); p <- integer(m + 1); way <- integer(m + 1)
  for (i in seq_len(n)) { p[1] <- i; j0 <- 1L; minv <- rep(Inf, m + 1); used <- logical(m + 1)
    repeat { used[j0] <- TRUE; i0 <- p[j0]; k <- which(!used); cur <- C[i0, k - 1] - u[i0] - v[k]; b <- cur < minv[k]; minv[k[b]] <- cur[b]; way[k[b]] <- j0; j1 <- k[which.min(minv[k])]; d <- minv[j1]; o <- which(used); u[p[o]] <- u[p[o]] + d; v[o] <- v[o] - d; minv[!used] <- minv[!used] - d; j0 <- j1; if (p[j0] == 0) break }
    repeat { j1 <- way[j0]; p[j0] <- p[j1]; j0 <- j1; if (j0 == 1L) break } }
  a <- integer(n); for (j in seq_len(m)) if (p[j + 1] > 0) a[p[j + 1]] <- j; a }

#' Agreement of two partitions
#'
#' `cluster_agreement()` computes external validity measures, `match_clusters()` renames the clusters so
#' that the number of agreements with the reference is as large as possible (optimal assignment).
#'
#' @param y Reference classes.
#' @param z Clusters.
#' @return Named vector: `purity`, `accuracy` (after optimal matching), `rand`, `ari`, `mi`, `nmi` (geometric mean of the
#'   entropies), `ami` (adjusted for chance, arithmetic mean), `homogeneity`, `completeness` and `jaccard` (pairs);
#'   `match_clusters()`: factor with the levels of `y`; surplus clusters keep their name with the prefix `"c"`.
#' @examples
#' z <- kmeans(iris[1:4], 3, nstart = 10)$cluster
#' round(cluster_agreement(iris$Species, z), 3)
#' table(iris$Species, match_clusters(iris$Species, z))
#' @export
cluster_agreement <- function(y, z) { if (length(y) != length(z)) stop("'y' and 'z' must have the same length"); if (anyNA(y) || anyNA(z)) stop("missing values"); N <- table(factor(y), factor(z)); N <- matrix(as.numeric(N), nrow(N)); n <- sum(N); a <- rowSums(N); b <- colSums(N); c2 <- function(k) k * (k - 1) / 2
  s <- sum(c2(N)); A <- sum(c2(a)); B <- sum(c2(b)); T <- c2(n); E <- A * B / T; H <- function(k) { k <- k[k > 0] / n; -sum(k * log(k)) }; mi <- sum(ifelse(N > 0, N / n * log(n * N / outer(a, b)), 0)); hy <- H(a); hz <- H(b)
  emi <- 0; for (i in seq_along(a)) for (j in seq_along(b)) { k <- max(1, a[i] + b[j] - n):min(a[i], b[j]); emi <- emi + sum(k / n * log(n * k / (a[i] * b[j])) * stats::dhyper(k, a[i], n - a[i], b[j])) }
  C <- if (nrow(N) <= ncol(N)) N else t(N); m <- .assign(max(C) - C); rt <- function(u, v) if (v == 0) 1 else u / v
  c(purity = sum(apply(N, 2, max)) / n, accuracy = sum(C[cbind(seq_along(m), m)]) / n, rand = (T + 2 * s - A - B) / T, ari = if ((A + B) / 2 == E) 1 else (s - E) / ((A + B) / 2 - E), mi = mi, nmi = rt(mi, sqrt(hy * hz)), ami = if (abs((hy + hz) / 2 - emi) < 1e-15) 1 else (mi - emi) / ((hy + hz) / 2 - emi), homogeneity = rt(mi, hy), completeness = rt(mi, hz), jaccard = rt(s, A + B - s)) }

#' @rdname cluster_agreement
#' @export
match_clusters <- function(y, z) { y <- factor(y); z <- factor(z); N <- unclass(table(y, z)); nm <- paste0("c", levels(z)); if (nrow(N) <= ncol(N)) nm[.assign(max(N) - N)] <- levels(y) else nm <- levels(y)[.assign(max(N) - t(N))]; factor(nm[as.integer(z)], c(levels(y), setdiff(nm, levels(y)))) }

#' Internal validity of a partition
#'
#' @param x Numeric matrix, data frame of numeric variables or `dist` object.
#' @param z Clusters; observations with cluster 0 (noise) are left out.
#' @param ... Graphical parameters.
#' @return `cluster_validity()`: named vector with the number of clusters `K`, `wss`, `bss`, `ch` (Calinski-Harabasz), `db`
#'   (Davies-Bouldin), `dunn` and the average `silhouette`; the first five need the data matrix. `silhouette_values()`: data frame
#'   with `cluster`, `a`, `b`, `neighbour` and `s`.
#' @examples
#' z <- kmeans(iris[1:4], 3, nstart = 10)$cluster
#' round(cluster_validity(iris[1:4], z), 3)
#' plot(silhouette_values(iris[1:4], z))
#' @export
cluster_validity <- function(x, z) { z <- as.integer(factor(z, setdiff(sort(unique(z)), 0))); k <- !is.na(z); K <- max(z[k]); if (K < 2) stop("at least two clusters are required"); isd <- inherits(x, "dist"); D <- .asD(x)[k, k]; v <- z[k]; out <- c(K = K)
  if (!isd) { X <- as.matrix(x)[k, , drop = FALSE]; n <- nrow(X); nk <- tabulate(v, K); M <- rowsum(X, v) / nk; R <- X - M[v, , drop = FALSE]; w <- sum(R^2); b <- sum(nk * rowSums(sweep(M, 2, colMeans(X))^2)); S <- as.vector(rowsum(sqrt(rowSums(R^2)), v)) / nk; Q <- outer(S, S, "+") / sqrt(.sqdist(M, M)); diag(Q) <- -Inf
    out <- c(out, wss = w, bss = b, ch = (b / (K - 1)) / (w / (n - K)), db = mean(apply(Q, 1, max))) }
  same <- outer(v, v, "=="); c(out, dunn = min(D[!same]) / max(D[same]), silhouette = mean(silhouette_values(stats::as.dist(D), v)$s)) }

#' @rdname cluster_validity
#' @export
silhouette_values <- function(x, z) { D <- .asD(x); if (length(z) != nrow(D)) stop("'x' and 'z' have different sizes"); id <- which(z != 0); f <- factor(z[id]); v <- as.integer(f); K <- nlevels(f); if (K < 2) stop("at least two clusters are required"); nk <- tabulate(v, K); S <- t(rowsum(D[id, id], v)); i <- cbind(seq_along(v), v)
  a <- S[i] / (nk[v] - 1); M <- sweep(S, 2, nk, "/"); M[i] <- Inf; j <- max.col(-M, "first"); b <- M[cbind(seq_along(v), j)]; s <- ifelse(nk[v] == 1, 0, (b - a) / pmax(a, b)); structure(data.frame(id, cluster = levels(f)[v], a, b, neighbour = levels(f)[j], s), class = c("omniml_sil", "data.frame")) }

#' @rdname cluster_validity
#' @export
plot.omniml_sil <- function(x, ...) { cl <- factor(x$cluster, unique(x$cluster[order(suppressWarnings(as.numeric(x$cluster)), x$cluster)])); o <- order(as.integer(cl), -x$s); g <- as.integer(cl)[o]; sp <- c(0, ifelse(diff(g) != 0, 0.02 * length(g) + 1, 0)); a <- .arg(list(...), list(xlab = .lab("sil"), ylab = "", xlim = c(min(0, x$s), 1)))
  y <- do.call(graphics::barplot, c(list(rev(x$s[o]), horiz = TRUE, space = rev(c(sp[-1], 0)), col = rev(.pal[(g - 1) %% 6 + 1]), border = NA), a)); m <- tapply(rev(y), g, mean); text(1, m, paste0(levels(cl), ": ", format(round(tapply(x$s, cl, mean), 2), nsmall = 2)), adj = 1, cex = 0.85); abline(v = mean(x$s), lty = 2); invisible(x) }

#' Gap statistic, prediction strength and stability
#'
#' `gap_statistic()` compares the logarithm of the pooled within-cluster sum of squares with its expectation under
#' a uniform distribution on the range of the variables (`"box"`) or of the principal components (`"pca"`).
#' `cluster_stability()` clusters bootstrap samples or subsamples and records, for every cluster of the
#' original data, the largest Jaccard similarity with a cluster of the sample, and for every pair of observations the
#' proportion of samples in which they are together. `prediction_strength()` splits the
#' data in two halves and computes, for the worst cluster of the second half, the proportion of its pairs that
#' the centres of the first half also put together.
#'
#' @param x Numeric matrix or data frame.
#' @param K Numbers of clusters.
#' @param B Number of reference data sets, samples or splits.
#' @param cluster Function `(x, K)` that returns the clusters; default: k-means with 10 starts. For
#'   `cluster_stability()` a function of the data only.
#' @param reference Reference distribution.
#' @param type `"bootstrap"` or `"subsample"`.
#' @param frac Size of the subsamples.
#' @param seed Random seed.
#' @param ... Graphical parameters.
#' @return `gap_statistic()`: data frame with `K`, `logW`, `expected`, `gap` and `se`; the attribute `best` is the smallest K with
#'   `gap(K) >= gap(K + 1) - se(K + 1)`. `cluster_stability()`: list with the `clusters`, the average `jaccard` of every cluster,
#'   the matrix `samples` of all values and the `consensus` matrix. `prediction_strength()`: named vector of averages.
#' @examples
#' x <- sim_shapes("blobs", 90, seed = 1)[1:2]
#' g <- gap_statistic(x, 1:5, B = 20, seed = 1); g; attr(g, "best")
#' cluster_stability(x, function(x) kmeans(x, 3, nstart = 5)$cluster, B = 20, seed = 1)$jaccard
#' prediction_strength(x, 2:4, B = 5, seed = 1)
#' @export
gap_statistic <- function(x, K = 1:8, B = 50, cluster = NULL, reference = c("box", "pca"), seed = NULL) .with_seed(seed, { reference <- match.arg(reference); X <- scale(as.matrix(x), scale = FALSE); if (is.null(cluster)) cluster <- .km_default; K <- sort(K)
  lw <- function(X) vapply(K, function(k) { z <- if (k == 1) rep(1, nrow(X)) else cluster(X, k); log(sum((X - (rowsum(X, z) / as.vector(table(z)))[as.character(z), , drop = FALSE])^2)) }, 0)
  V <- if (reference == "pca") svd(X)$v else diag(ncol(X)); Y <- X %*% V; r <- apply(Y, 2, range); w <- lw(X); R <- replicate(B, lw(vapply(seq_len(ncol(X)), function(j) runif(nrow(X), r[1, j], r[2, j]), numeric(nrow(X))) %*% t(V))); R <- matrix(R, length(K)); e <- rowMeans(R); s <- sqrt(rowMeans((R - e)^2)) * sqrt(1 + 1 / B); g <- e - w
  m <- length(K); ok <- which(g[-m] >= g[-1] - s[-1]); structure(data.frame(K, logW = w, expected = e, gap = g, se = s), best = if (length(ok)) K[ok[1]] else K[m], class = c("omniml_gap", "data.frame")) })
.km_default <- function(x, K) stats::kmeans(x, K, nstart = 10, iter.max = 50)$cluster

#' @rdname gap_statistic
#' @export
plot.omniml_gap <- function(x, ...) { a <- .arg(list(...), list(xlab = .lab("K"), ylab = .lab("gap"), pch = 16, type = "b", lwd = 2, col = .pal[1], ylim = range(x$gap - x$se, x$gap + x$se))); do.call(plot, c(list(x$K, x$gap), a)); segments(x$K, x$gap - x$se, x$K, x$gap + x$se, col = .pal[1]); abline(v = attr(x, "best"), lty = 3); invisible(x) }

#' @rdname gap_statistic
#' @export
cluster_stability <- function(x, cluster, B = 100, type = c("bootstrap", "subsample"), frac = 0.8, seed = NULL) .with_seed(seed, { type <- match.arg(type); x <- as.data.frame(x); n <- nrow(x); z0 <- cluster(x); lv <- setdiff(sort(unique(z0)), 0); J <- matrix(NA_real_, B, length(lv), dimnames = list(NULL, lv)); S <- N <- matrix(0, n, n)
  for (b in seq_len(B)) { i <- if (type == "bootstrap") sort(sample.int(n, replace = TRUE)) else sort(sample.int(n, round(frac * n))); z <- cluster(x[i, , drop = FALSE]); k <- !duplicated(i); i <- i[k]; z <- z[k]; T <- table(factor(z0[i], lv), factor(z, setdiff(sort(unique(z)), 0))); U <- outer(rowSums(outer(lv, z0[i], "==")), as.vector(table(factor(z, colnames(T)))), "+") - T; q <- if (ncol(T)) apply(T / U, 1, max) else rep(0, length(lv)); J[b, ] <- ifelse(rowSums(outer(lv, z0[i], "==")) > 0, q, NA)
    N[i, i] <- N[i, i] + 1; S[i, i] <- S[i, i] + outer(z, z, function(a, b) a == b & a != 0) }
  C <- S / N; diag(C) <- 1; list(clusters = z0, jaccard = colMeans(J, na.rm = TRUE), samples = J, consensus = C) })

#' @rdname gap_statistic
#' @export
prediction_strength <- function(x, K = 2:6, B = 10, cluster = NULL, seed = NULL) .with_seed(seed, { X <- as.matrix(x); n <- nrow(X); if (is.null(cluster)) cluster <- .km_default; R <- replicate(B, { i <- sample.int(n, floor(n / 2)); A <- X[i, , drop = FALSE]; T <- X[-i, , drop = FALSE]
    vapply(K, function(k) { a <- cluster(A, k); t <- cluster(T, k); M <- rowsum(A, a) / as.vector(table(a)); p <- max.col(-.sqdist(T, M), "first"); min(vapply(split(p, t), function(q) if (length(q) < 2) 0 else sum(choose(table(q), 2)) / choose(length(q), 2), 0)) }, 0) }); R <- matrix(R, length(K)); setNames(rowMeans(R), K) })

# ---- prototype methods ----------------------------------------------------------------

#' K-means
#'
#' Lloyd's algorithm with random or k-means++ starting values, or mini-batch updates.
#'
#' @param x Numeric matrix or data frame.
#' @param K Number of clusters.
#' @param init `"plusplus"`, `"random"` (K observations) or a matrix of centres.
#' @param nstart Number of starts; the best solution is returned.
#' @param weights Optional weights of the observations.
#' @param batch Size of the mini-batches; `NULL`: Lloyd's algorithm.
#' @param maxit Largest number of iterations (batches).
#' @param seed Random seed.
#' @param object,... A fitted object; not used.
#' @param newdata Numeric matrix or data frame.
#' @return Object of class `omniml_kmeans` with `cluster`, `centers`, `wss`, `size`, `history` (objective after every assignment and every
#'   update of the best start; with mini-batches at ten equally spaced iterations) and `starts` (final objective of every start).
#' @examples
#' k <- k_means(iris[1:4], 3, seed = 1); k
#' table(predict(k, iris[1:4]), iris$Species)
#' @export
k_means <- function(x, K, init = "plusplus", nstart = 10, weights = NULL, batch = NULL, maxit = 100, seed = NULL) .with_seed(seed, { X <- unname(as.matrix(x)); nm <- colnames(as.matrix(x)); n <- nrow(X); if (!is.numeric(X) || anyNA(X)) stop("numeric data without missing values are required"); if (K < 1 || K > nrow(unique(X))) stop("invalid 'K'"); w <- if (is.null(weights)) rep(1, n) else weights; if (length(w) != n || any(w < 0)) stop("invalid 'weights'")
  if (is.matrix(init) || is.data.frame(init)) { if (nrow(init) != K) stop("'init' needs one row per cluster"); nstart <- 1 }
  best <- NULL; st <- numeric(nstart)
  for (s in seq_len(nstart)) { M <- if (!is.character(init)) unname(as.matrix(init)) else if (init == "random") X[sample.int(n, K, prob = w), , drop = FALSE] else if (init == "plusplus") .kpp(X, K, w) else stop("unknown 'init'"); h <- numeric(0); old <- integer(n)
    if (!is.null(batch)) { cnt <- numeric(K); for (it in seq_len(maxit)) { i <- if (is.null(weights)) sample.int(n, min(batch, n)) else sample.int(n, min(batch, n), prob = w); z <- max.col(-.sqdist(X[i, , drop = FALSE], M), "first"); for (k in unique(z)) { m <- sum(z == k); cnt[k] <- cnt[k] + m; e <- m / cnt[k]; M[k, ] <- (1 - e) * M[k, ] + e * colMeans(X[i[z == k], , drop = FALSE]) }; if (it %% ceiling(maxit / 10) == 0) { D <- .sqdist(X, M); h <- c(h, sum(w * D[cbind(seq_len(n), max.col(-D, "first"))])) } }; D <- .sqdist(X, M); z <- max.col(-D, "first") } else
    for (it in seq_len(maxit)) { D <- .sqdist(X, M); z <- max.col(-D, "first"); h <- c(h, sum(w * D[cbind(seq_len(n), z)])); if (all(z == old)) break
      e <- setdiff(seq_len(K), z[w > 0]); if (length(e)) { r <- order(-w * D[cbind(seq_len(n), z)])[seq_along(e)]; z[r] <- e }; old <- z; M <- rowsum(X * w, z) / as.vector(rowsum(w, z)); h <- c(h, sum(w * rowSums((X - M[z, , drop = FALSE])^2))) }
    D <- .sqdist(X, M); st[s] <- sum(w * D[cbind(seq_len(n), z)]); if (is.null(best) || st[s] < best$wss - 1e-12) best <- list(cluster = z, centers = M, wss = st[s], history = h) }
  dimnames(best$centers) <- list(NULL, nm); structure(c(best, list(size = tabulate(best$cluster, K), starts = st)), class = "omniml_kmeans") })
.kpp <- function(X, K, w) { i <- sample.int(nrow(X), 1, prob = w); d <- .sqdist(X, X[i, , drop = FALSE])[, 1]; while (length(i) < K) { j <- sample.int(nrow(X), 1, prob = w * d); i <- c(i, j); d <- pmin(d, .sqdist(X, X[j, , drop = FALSE])[, 1]); d[i] <- 0 }; X[i, , drop = FALSE] }

#' @rdname k_means
#' @export
predict.omniml_kmeans <- function(object, newdata, ...) max.col(-.sqdist(as.matrix(newdata), object$centers), "first")

#' @rdname k_means
#' @export
print.omniml_kmeans <- function(x, ...) { cat("K-means with ", nrow(x$centers), " clusters of size ", paste(x$size, collapse = ", "), "\nWithin-cluster sum of squares: ", signif(x$wss, 5), "\n", sep = ""); print(round(x$centers, 3)); invisible(x) }

#' K-medoids (partitioning around medoids)
#'
#' @param d `dist` object or numeric data (Euclidean distances).
#' @param K Number of clusters.
#' @param maxit Largest number of exchanges.
#' @return Object of class `omniml_kmedoids` with `cluster`, `medoids` (row numbers), `cost` (sum of the
#'   dissimilarities to the medoids) and `history`.
#' @examples
#' p <- k_medoids(dissimilarity(sim_phenotypes(60, seed = 1)[1:7], "gower"), 3)
#' p$medoids; table(p$cluster)
#' @export
k_medoids <- function(d, K, maxit = 200) { D <- .asD(d); n <- nrow(D); if (K < 1 || K >= n) stop("invalid 'K'"); m <- which.min(colSums(D)); while (length(m) < K) { near <- apply(D[, m, drop = FALSE], 1, min); g <- colSums(pmax(near - D, 0)); g[m] <- -1; m <- c(m, which.max(g)) }
  h <- sum(apply(D[, m, drop = FALSE], 1, min))
  for (it in seq_len(maxit)) { E <- D[, m, drop = FALSE]; nr <- max.col(-E, "first"); d1 <- E[cbind(seq_len(n), nr)]; d2 <- if (K > 1) { E[cbind(seq_len(n), nr)] <- Inf; apply(E, 1, min) } else rep(Inf, n)
    best <- c(-1e-12 * max(1, h[it]), 0, 0); base <- colSums(pmin(D - d1, 0)); for (k in seq_len(K)) { i <- which(nr == k); ch <- base - colSums(pmin(D[i, , drop = FALSE] - d1[i], 0)) + colSums(pmin(D[i, , drop = FALSE], d2[i]) - d1[i]); ch[m] <- Inf; j <- which.min(ch); if (ch[j] < best[1]) best <- c(ch[j], k, j) }        # change of the cost when medoid k is replaced by j
    if (best[2] == 0) break; m[best[2]] <- best[3]; h <- c(h, h[it] + best[1]) }
  z <- max.col(-D[, m, drop = FALSE], "first"); z[m] <- seq_len(K); structure(list(cluster = z, medoids = m, cost = sum(D[cbind(seq_len(n), m[z])]), history = h), class = "omniml_kmedoids") }

#' @rdname k_medoids
#' @param x,... A fitted object; not used.
#' @export
print.omniml_kmedoids <- function(x, ...) { cat("K-medoids with ", length(x$medoids), " clusters of size ", paste(tabulate(x$cluster), collapse = ", "), "\nMedoids: ", paste(x$medoids, collapse = ", "), "; sum of dissimilarities: ", signif(x$cost, 5), "\n", sep = ""); invisible(x) }

#' Fuzzy c-means
#'
#' @param x Numeric matrix or data frame.
#' @param K Number of clusters.
#' @param m Fuzziness, larger than 1.
#' @param nstart,maxit,tol Number of starts, iterations and tolerance of the largest change of a membership.
#' @param seed Random seed.
#' @return List with `membership`, `centers`, `cluster` (largest membership), `objective`, `history` and the partition coefficient
#'   `pc`, the average sum of the squared memberships.
#' @examples
#' f <- fuzzy_cmeans(iris[1:4], 3, seed = 1); round(head(f$membership), 3)
#' @export
fuzzy_cmeans <- function(x, K, m = 2, nstart = 5, maxit = 500, tol = 1e-7, seed = NULL) .with_seed(seed, { if (m <= 1) stop("'m' must be larger than 1"); X <- as.matrix(x); n <- nrow(X); best <- NULL
  mem <- function(D) { D <- pmax(D, 1e-300); L <- -log(D) / (m - 1); .softmax(L) }
  for (s in seq_len(nstart)) { U <- mem(.sqdist(X, .kpp(X, K, rep(1, n)))); h <- numeric(0); for (it in seq_len(maxit)) { W <- U^m; M <- crossprod(W, X) / colSums(W); D <- .sqdist(X, M); V <- mem(D); h[it] <- sum(V^m * D); e <- max(abs(V - U)); U <- V; if (e < tol) break }; if (is.null(best) || h[it] < best$objective) best <- list(membership = U, centers = M, objective = h[it], history = h) }
  dimnames(best$membership) <- NULL; c(best, list(cluster = max.col(best$membership, "first"), pc = mean(rowSums(best$membership^2)))) })

# ---- density methods ------------------------------------------------------------------

#' DBSCAN
#'
#' @param d `dist` object or numeric data (Euclidean distances).
#' @param eps Radius of the neighbourhood.
#' @param min_pts Smallest number of points in the neighbourhood of a core point, the point itself included.
#' @param k Number of the neighbour.
#' @return `dbscan()`: list of class `omniml_dbscan` with `cluster` (0: noise), `type` (`"core"`, `"border"` or `"noise"`), `eps` and `min_pts`.
#'   A border point belongs to the cluster of its nearest core point, so that the result does not depend on the
#'   order of the data. `knn_distance()`: distance to the k-th nearest neighbour, the point itself not counted.
#' @examples
#' x <- sim_shapes("moons", 200, seed = 1); f <- dbscan(x[1:2], 0.25, 5); f
#' table(f$cluster, x$group)
#' @export
dbscan <- function(d, eps, min_pts = 5) { D <- .asD(d); if (eps <= 0 || min_pts < 1) stop("'eps' and 'min_pts' must be positive"); n <- nrow(D); core <- rowSums(D <= eps) >= min_pts; z <- integer(n); k <- 0L
  for (i in which(core)) if (z[i] == 0L) { k <- k + 1L; q <- i; z[i] <- k; while (length(q)) { nb <- which(core & z == 0L & colSums(D[q, , drop = FALSE] <= eps) > 0); z[nb] <- k; q <- nb } }
  o <- which(!core); if (any(core) && length(o)) { E <- D[o, core, drop = FALSE]; j <- max.col(-E, "first"); ok <- E[cbind(seq_along(o), j)] <= eps; z[o[ok]] <- z[which(core)[j[ok]]] }
  structure(list(cluster = z, type = ifelse(core, "core", ifelse(z > 0, "border", "noise")), eps = eps, min_pts = min_pts), class = "omniml_dbscan") }

#' @rdname dbscan
#' @param x,... A fitted object; not used.
#' @export
print.omniml_dbscan <- function(x, ...) { cat("DBSCAN (eps = ", signif(x$eps, 4), ", min_pts = ", x$min_pts, "): ", max(x$cluster), " clusters of size ", paste(tabulate(x$cluster[x$cluster > 0]), collapse = ", "), "\n", sep = ""); t <- table(factor(x$type, c("core", "border", "noise"))); cat(paste(names(t), t, collapse = ", "), "\n"); invisible(x) }

#' @rdname dbscan
#' @export
knn_distance <- function(d, k = 4) { D <- .asD(d); diag(D) <- Inf; apply(D, 1, function(r) sort(r, partial = k)[k]) }
.core_dist <- function(D, min_pts) apply(D, 1, function(r) sort(r, partial = min_pts)[min_pts])

#' OPTICS
#'
#' @param d `dist` object or numeric data (Euclidean distances).
#' @param min_pts Smallest number of points in the neighbourhood of a core point, the point itself included.
#' @param eps Largest radius that is considered.
#' @param x Object returned by `optics()`.
#' @param cut Radius at which the ordering is cut.
#' @param ... Graphical parameters.
#' @return Object of class `omniml_optics` with the `order` of the observations, their `reachability` and their `core` distance (in the order of the
#'   data). `optics_cut()`: clusters as of DBSCAN with radius `cut`; border points may be noise.
#' @examples
#' x <- sim_shapes("density", 150, seed = 1); o <- optics(x[1:2], 8); plot(o)
#' table(optics_cut(o, 0.5), x$group)
#' @export
optics <- function(d, min_pts = 5, eps = Inf) { D <- .asD(d); n <- nrow(D); if (min_pts > n) stop("'min_pts' is too large"); cd <- .core_dist(D, min_pts); cd[cd > eps] <- Inf; r <- rep(Inf, n); done <- logical(n); o <- integer(n)
  for (s in seq_len(n)) { k <- which(!done); i <- k[which.min(r[k])]; done[i] <- TRUE; o[s] <- i; if (is.finite(cd[i])) { k <- which(!done & D[i, ] <= eps); r[k] <- pmin(r[k], pmax(cd[i], D[i, k])) } }
  structure(list(order = o, reachability = r, core = cd, min_pts = min_pts), class = "omniml_optics") }

#' @rdname optics
#' @export
optics_cut <- function(x, cut) { z <- integer(length(x$order)); k <- 0L; for (i in x$order) if (x$reachability[i] > cut) { if (x$core[i] <= cut) { k <- k + 1L; z[i] <- k } } else z[i] <- k; z }

#' @rdname optics
#' @export
plot.omniml_optics <- function(x, ...) { r <- x$reachability[x$order]; m <- max(r[is.finite(r)]); r[!is.finite(r)] <- m * 1.1; a <- .arg(list(...), list(xlab = .lab("optorder"), ylab = .lab("reach"), type = "h", col = .pal[1])); do.call(plot, c(list(seq_along(r), r), a)); invisible(x) }

# minimum spanning tree (Prim); edges sorted by weight
.mst <- function(D) { n <- nrow(D); inn <- c(TRUE, logical(n - 1)); w <- D[1, ]; p <- rep(1L, n); E <- matrix(0, n - 1, 3); w[1] <- Inf
  for (s in seq_len(n - 1)) { j <- which.min(w); E[s, ] <- c(p[j], j, w[j]); inn[j] <- TRUE; w[j] <- Inf; k <- which(!inn & D[j, ] < w); w[k] <- D[j, k]; p[k] <- j }; E[order(E[, 3]), , drop = FALSE] }
# hclust object from sorted spanning tree edges
.mst_hclust <- function(E, labels = NULL, method = "single") { n <- nrow(E) + 1L; id <- -seq_len(n); root <- seq_len(n); find <- function(i) { while (root[i] != i) i <- root[i]; i }; M <- matrix(0L, n - 1, 2)
  for (s in seq_len(n - 1)) { a <- find(E[s, 1]); b <- find(E[s, 2]); M[s, ] <- as.integer(.hc_pair(id[a], id[b])); root[b] <- a; id[a] <- s }; .as_hclust(M, E[, 3], labels, method) }
.hc_pair <- function(a, b) if (a < 0 && b < 0) c(max(a, b), min(a, b)) else if (a < 0) c(a, b) else if (b < 0) c(b, a) else c(min(a, b), max(a, b))
.as_hclust <- function(M, h, labels, method, call = NULL) { L <- vector("list", nrow(M)); g <- function(i) if (i < 0) -i else L[[i]]; for (s in seq_len(nrow(M))) L[[s]] <- c(g(M[s, 1]), g(M[s, 2])); structure(list(merge = M, height = h, order = as.integer(L[[nrow(M)]]), labels = labels, method = method, dist.method = NULL, call = quote(omniml)), class = "hclust") }

#' HDBSCAN
#'
#' Single linkage of the mutual reachability distances, condensed with a smallest cluster size; the clusters with the largest total
#' stability are selected.
#'
#' @param d `dist` object or numeric data (Euclidean distances).
#' @param min_size Smallest size of a cluster.
#' @param min_pts Number of points that defines the core distance, the point itself included; default: `min_size`.
#' @param x,... A fitted object; not used.
#' @return Object of class `omniml_hdbscan` with `cluster` (0: noise), `probability` (density level at which the observation leaves the cluster relative to the level at which the cluster ends), the `tree` (an `hclust` object of
#'   the mutual reachability distances) and the data frame `condensed` with the `parent`, the density levels of `birth` and `death` (inverse distances), the `size`, the
#'   `stability` and the selection of the condensed clusters.
#' @examples
#' x <- sim_shapes("density", 150, seed = 1); f <- hdbscan(x[1:2], 10); f
#' table(f$cluster, x$group)
#' @export
hdbscan <- function(d, min_size = 5, min_pts = min_size) { D <- .asD(d); n <- nrow(D); if (min_size < 2) stop("'min_size' must be at least 2"); cd <- .core_dist(D, min_pts); R <- pmax(D, outer(cd, cd, pmax)); diag(R) <- 0; hc <- .mst_hclust(.mst(R)); M <- hc$merge; h <- pmax(hc$height, 1e-12)
  size <- numeric(n - 1); for (s in seq_len(n - 1)) size[s] <- sum(vapply(M[s, ], function(i) if (i < 0) 1 else size[i], 0)); sz <- function(i) if (i < 0) 1 else size[i]; pts <- function(i) { o <- integer(0); st <- i; while (length(st)) { k <- st[1]; st <- st[-1]; if (k < 0) o <- c(o, -k) else st <- c(M[k, ], st) }; o }
  cl <- data.frame(parent = 0L, birth = 0, death = NA_real_, size = n, stability = 0); lam <- numeric(n); own <- rep(1L, n); q <- list(c(n - 1, 1))
  while (length(q)) { e <- q[[1]]; q <- q[-1]; s <- e[1]; k <- e[2]
    repeat { l <- 1 / h[s]; ch <- M[s, ]; big <- vapply(ch, sz, 0) >= min_size
      if (all(big)) { cl$death[k] <- l; cl$stability[k] <- cl$stability[k] + (l - cl$birth[k]) * sum(vapply(ch, sz, 0)); for (c in ch) { cl <- rbind(cl, data.frame(parent = k, birth = l, death = NA, size = sz(c), stability = 0)); own[pts(c)] <- nrow(cl); q[[length(q) + 1]] <- c(c, nrow(cl)) }; break }
      for (c in ch[!big]) { i <- pts(c); lam[i] <- l; cl$stability[k] <- cl$stability[k] + (l - cl$birth[k]) * length(i) }; if (!any(big)) { cl$death[k] <- l; break }; s <- ch[big] } }
  K <- nrow(cl); sel <- logical(K); best <- cl$stability; if (K > 1) { for (k in K:2) { c <- which(cl$parent == k); if (length(c) && sum(best[c]) > cl$stability[k]) best[k] <- sum(best[c]) else { sel[k] <- TRUE; z <- c; while (length(z)) { sel[z] <- FALSE; z <- which(cl$parent %in% z) } } } }
  up <- function(k) { while (k > 1 && !sel[k]) k <- cl$parent[k]; if (k > 1) k else 0L }; m <- vapply(seq_len(K), up, 0); id <- which(sel); z <- match(m[own], id, nomatch = 0L); pr <- numeric(n); for (k in seq_along(id)) { i <- which(z == k); l <- cl$death[id[k]]; pr[i] <- pmin(lam[i], l) / l }
  structure(list(cluster = z, probability = pr, tree = hc, condensed = cbind(cluster = seq_len(K), cl, selected = sel), core = cd), class = "omniml_hdbscan") }

#' @rdname hdbscan
#' @export
print.omniml_hdbscan <- function(x, ...) { cat("HDBSCAN: ", max(x$cluster), " clusters of size ", paste(tabulate(x$cluster[x$cluster > 0]), collapse = ", "), "; noise ", sum(x$cluster == 0), "\n", sep = ""); invisible(x) }

#' Mean shift clustering
#'
#' Moves every observation to a mode of the kernel density estimate.
#'
#' @param x Numeric matrix or data frame.
#' @param h Bandwidth.
#' @param kernel `"gaussian"` or `"flat"` (average of the observations within the distance `h`).
#' @param maxit,tol Number of iterations and tolerance relative to `h`.
#' @param merge Modes closer than `merge * h` are the same mode.
#' @return List with `cluster` (ordered by size), `modes` and `path` (positions after every iteration: observations x variables x iterations).
#' @examples
#' m <- mean_shift(faithful$waiting, 4); m$modes
#' @export
mean_shift <- function(x, h, kernel = c("gaussian", "flat"), maxit = 500, tol = 1e-5, merge = 0.3) { kernel <- match.arg(kernel); X <- as.matrix(x); Y <- X; P <- list(Y); if (h <= 0) stop("'h' must be positive")
  for (it in seq_len(maxit)) { D <- .sqdist(Y, X) / h^2; W <- if (kernel == "gaussian") exp(-D / 2) else (D <= 1) * 1; N <- W %*% X / rowSums(W); e <- max(rowSums((N - Y)^2)); Y <- N; P[[it + 1]] <- Y; if (e < (tol * h)^2) break }
  z <- if (nrow(X) > 1) stats::cutree(stats::hclust(stats::dist(Y), "single"), h = merge * h) else 1L; o <- order(-tabulate(z)); z <- match(z, o); M <- rowsum(Y, z) / as.vector(table(z)); list(cluster = z, modes = M, path = array(unlist(P), c(dim(X), length(P)))) }

# ---- hierarchical methods -------------------------------------------------------------

#' Agglomerative clustering with constraints
#'
#' Merges the closest clusters with the Lance-Williams formula. Without constraints the result is that of [stats::hclust()];
#' use that faster function in this case.
#'
#' @param d `dist` object or numeric data (Euclidean distances).
#' @param method `"single"`, `"complete"`, `"average"`, `"centroid"` or `"ward"`. The last two work with squared distances
#'   and report the square root; for Ward's method the height is `sqrt(2 * increase of the sum of squares)`.
#' @param connect Optional logical matrix or two-column matrix of pairs: only clusters with such a pair may be merged.
#' @param cannot Optional two-column matrix of pairs that must not be in the same cluster.
#' @param must Optional two-column matrix of pairs that are merged first (height 0).
#' @return Object of class `hclust`. When the constraints forbid further merges, the remaining clusters are
#'   merged at an infinite height, so that `cutree()` with a finite height respects them.
#' @examples
#' h <- agglomerate(iris[c(1:5, 51:55), 1:4], "average"); cutree(h, 2)
#' @export
agglomerate <- function(d, method = c("average", "single", "complete", "centroid", "ward"), connect = NULL, cannot = NULL, must = NULL) { method <- match.arg(method); lab <- if (inherits(d, "dist")) attr(d, "Labels") else rownames(as.data.frame(d)); D <- .asD(d); n <- nrow(D); sq <- method %in% c("centroid", "ward"); if (sq) D <- D^2
  pm <- function(P) { if (is.logical(P) && is.matrix(P) && nrow(P) == n) return(P | t(P)); A <- matrix(FALSE, n, n); P <- matrix(as.matrix(P), ncol = 2); A[P] <- TRUE; A | t(A) }; C <- if (is.null(connect)) NULL else pm(connect); X <- if (is.null(cannot)) matrix(FALSE, n, n) else pm(cannot); U <- if (is.null(must)) NULL else pm(must)
  diag(D) <- Inf; id <- -seq_len(n); nk <- rep(1, n); act <- rep(TRUE, n); M <- matrix(0L, n - 1, 2); H <- numeric(n - 1)
  for (s in seq_len(n - 1)) { a <- which(act); E <- D[a, a, drop = FALSE]; forced <- FALSE; if (!is.null(U) && any(U[a, a])) { E[!U[a, a]] <- Inf; diag(E) <- Inf; forced <- TRUE } else { if (!is.null(C)) E[!C[a, a]] <- Inf; E[X[a, a]] <- Inf }
    k <- which.min(E); v <- E[k]; if (!is.finite(v)) { E <- D[a, a, drop = FALSE]; k <- which.min(E); H[s] <- Inf } else H[s] <- if (forced) 0 else if (sq) sqrt(max(v, 0)) else v
    i <- a[(k - 1) %% length(a) + 1]; j <- a[(k - 1) %/% length(a) + 1]; if (i > j) { t <- i; i <- j; j <- t }; if (forced && X[i, j]) stop("contradictory constraints"); M[s, ] <- as.integer(.hc_pair(id[i], id[j])); o <- setdiff(a, c(i, j)); di <- D[i, o]; dj <- D[j, o]; dij <- D[i, j]; ni <- nk[i]; nj <- nk[j]; no <- nk[o]
    w <- switch(method, single = pmin(di, dj), complete = pmax(di, dj), average = (ni * di + nj * dj) / (ni + nj), centroid = (ni * di + nj * dj) / (ni + nj) - ni * nj * dij / (ni + nj)^2, ward = ((ni + no) * di + (nj + no) * dj - no * dij) / (ni + nj + no))
    D[i, o] <- D[o, i] <- w; act[j] <- FALSE; nk[i] <- ni + nj; id[i] <- s; X[i, ] <- X[i, ] | X[j, ]; X[, i] <- X[i, ]; X[i, i] <- FALSE; if (!is.null(C)) { C[i, ] <- C[i, ] | C[j, ]; C[, i] <- C[i, ]; C[i, i] <- FALSE }; if (!is.null(U)) { U[i, ] <- U[i, ] | U[j, ]; U[, i] <- U[i, ]; U[i, i] <- FALSE } }
  .as_hclust(M, H, lab, method) }

#' Divisive clustering
#'
#' Splits the cluster with the largest diameter by separating a splinter group (algorithm DIANA).
#'
#' @param d `dist` object or numeric data (Euclidean distances).
#' @return Object of class `hclust`; the heights are the diameters of the clusters before the split.
#' @examples
#' cutree(divide(iris[c(1:5, 51:55), 1:4]), 2)
#' @export
divide <- function(d) { D <- .asD(d); n <- nrow(D); lab <- if (inherits(d, "dist")) attr(d, "Labels") else rownames(as.data.frame(d)); diam <- function(i) if (length(i) < 2) 0 else max(D[i, i]); S <- list(); C <- list(seq_len(n)); g <- diam(C[[1]])
  while (length(C) < n) { k <- which(lengths(C) > 1); k <- k[which.max(g[k])]; i <- C[[k]]; a <- i; m <- rowSums(D[a, a]) / (length(a) - 1); b <- a[which.max(m)]; a <- setdiff(a, b); while (length(a) > 1) { v <- rowSums(D[a, a, drop = FALSE]) / (length(a) - 1) - rowMeans(D[a, b, drop = FALSE]); j <- which.max(v); if (v[j] <= 0) break; b <- c(b, a[j]); a <- a[-j] }; S[[length(S) + 1]] <- list(a, b, g[k]); C[[k]] <- a; C[[length(C) + 1]] <- b; g[k] <- diam(a); g[length(C)] <- diam(b) }
  h <- vapply(S, `[[`, 0, 3); o <- order(h, -seq_along(h)); cur <- -seq_len(n); M <- matrix(0L, n - 1, 2); for (s in seq_along(o)) { e <- S[[o[s]]]; M[s, ] <- as.integer(.hc_pair(cur[e[[1]][1]], cur[e[[2]][1]])); cur[c(e[[1]], e[[2]])] <- s }; .as_hclust(M, h[o], lab, "divisive") }

#' Bootstrap support of the branches of a dendrogram
#'
#' @param x Numeric matrix or data frame.
#' @param method Method of [stats::hclust()].
#' @param distance Function of the data that returns a `dist` object.
#' @param resample `"variables"` (columns with replacement) or `"observations"` (subsamples of 80%; a branch is found when its remaining
#'   members form a branch).
#' @param B Number of samples.
#' @param seed Random seed.
#' @return List with the `tree` and the vector `support`: proportion of the samples in which the branch of the merge appears.
#' @examples
#' branch_support(iris[c(1:4, 51:54), 1:4], B = 20, seed = 1)$support
#' @export
branch_support <- function(x, method = "average", distance = stats::dist, resample = c("variables", "observations"), B = 100, seed = NULL) .with_seed(seed, { resample <- match.arg(resample); X <- as.matrix(x); n <- nrow(X); h <- stats::hclust(distance(X), method); mem <- function(M, ids) { L <- vector("list", nrow(M)); g <- function(i) if (i < 0) ids[-i] else L[[i]]; for (s in seq_len(nrow(M))) L[[s]] <- sort(c(g(M[s, 1]), g(M[s, 2]))); L }; A <- mem(h$merge, seq_len(n)); cnt <- tot <- numeric(length(A)); ky <- function(L) vapply(L, paste, "", collapse = ",")
  for (b in seq_len(B)) { if (resample == "variables") { i <- sample.int(ncol(X), replace = TRUE); K <- ky(mem(stats::hclust(distance(X[, i, drop = FALSE]), method)$merge, seq_len(n))); cnt <- cnt + (ky(A) %in% K); tot <- tot + 1 } else { i <- sort(sample.int(n, round(0.8 * n))); K <- ky(mem(stats::hclust(distance(X[i, , drop = FALSE]), method)$merge, i)); R <- lapply(A, intersect, i); ok <- lengths(R) > 1; cnt[ok] <- cnt[ok] + (ky(R[ok]) %in% K); tot <- tot + ok } }
  list(tree = h, support = cnt / tot) })

#' Cluster features (first phase of BIRCH)
#'
#' Summarises the data in one pass by features (number, linear sum, sum of squares). An observation joins the nearest feature
#' if the radius stays below the threshold; otherwise it starts a new feature. The features are kept in a list and not in a tree.
#'
#' @param x Numeric matrix or data frame.
#' @param threshold Largest radius (root mean squared distance to the centre) of a feature.
#' @return List with `n`, `ls`, `ss`, the `centers`, the `radius` and the `member` index of every observation.
#' @examples
#' f <- cluster_features(iris[1:4], 0.4); length(f$n)
#' k_means(f$centers, 3, weights = f$n, seed = 1)$centers
#' @export
cluster_features <- function(x, threshold) { X <- unname(as.matrix(x)); n <- nrow(X); p <- ncol(X); if (threshold <= 0) stop("'threshold' must be positive"); L <- matrix(0, 64, p); N <- S <- numeric(64); m <- 0L; mem <- integer(n)
  for (i in seq_len(n)) { x0 <- X[i, ]; if (m > 0) { C <- L[seq_len(m), , drop = FALSE] / N[seq_len(m)]; k <- which.min(rowSums((C - rep(x0, each = m))^2)); n1 <- N[k] + 1; l <- L[k, ] + x0; s <- S[k] + sum(x0^2); r2 <- s / n1 - sum((l / n1)^2) } else r2 <- Inf
    if (r2 <= threshold^2) { N[k] <- n1; L[k, ] <- l; S[k] <- s; mem[i] <- k } else { m <- m + 1L; if (m > nrow(L)) { L <- rbind(L, L * 0); N <- c(N, N * 0); S <- c(S, S * 0) }; N[m] <- 1; L[m, ] <- x0; S[m] <- sum(x0^2); mem[i] <- m } }
  j <- seq_len(m); C <- L[j, , drop = FALSE] / N[j]; colnames(C) <- colnames(as.matrix(x)); list(n = N[j], ls = L[j, , drop = FALSE], ss = S[j], centers = C, radius = sqrt(pmax(S[j] / N[j] - rowSums(C^2), 0)), member = mem) }

#' Assignment of new observations to existing clusters
#'
#' @param x Data that were clustered, numeric.
#' @param z Clusters (0: noise).
#' @param newdata New observations.
#' @param method `"centroid"` (nearest centre) or `"knn"` (majority of the nearest neighbours).
#' @param k Number of neighbours.
#' @param max_dist Observations farther from the nearest centre or neighbour get cluster 0.
#' @return Vector of clusters.
#' @examples
#' z <- cutree(hclust(dist(iris[1:100, 1:4]), "ward.D2"), 2)
#' table(assign_clusters(iris[1:100, 1:4], z, iris[101:150, 1:4]))
#' @export
assign_clusters <- function(x, z, newdata, method = c("centroid", "knn"), k = 1, max_dist = Inf) { method <- match.arg(method); X <- as.matrix(x); N <- as.matrix(newdata); lv <- setdiff(sort(unique(z)), 0); if (method == "centroid") { i <- z != 0; M <- rowsum(X[i, , drop = FALSE], z[i]); M <- M / as.vector(table(z[i])); D <- .sqdist(N, M); j <- max.col(-D, "first"); o <- as.integer(rownames(M))[j]; d <- sqrt(D[cbind(seq_along(j), j)]) } else { D <- .sqdist(N, X); d <- sqrt(apply(D, 1, min)); o <- apply(D, 1, function(r) { q <- z[order(r)[seq_len(k)]]; u <- unique(q); u[which.max(tabulate(match(q, u)))] }) }
  o[d > max_dist] <- 0L; as.integer(o) }

#' Simulated data for clustering
#'
#' `sim_shapes()` draws points in the plane: `"blobs"` (three round groups), `"moons"` (two half circles), `"rings"` (two circles and
#' uniform noise), `"density"` (a dense and a wide group), `"overlap"` (two overlapping groups), `"sizes"` (a large and a small group) and
#' `"stretched"` (three parallel elongated groups). `sim_phenotypes()` draws invented patients of three latent types with numeric, binary, nominal and ordered variables.
#'
#' @param type Shape.
#' @param n Number of observations.
#' @param missing Proportion of missing values.
#' @param seed Random seed.
#' @return Data frame with `x1`, `x2` and `group` (0: noise); `sim_phenotypes()`: seven variables and `type`.
#' @examples
#' plot(x2 ~ x1, sim_shapes("rings", 300, seed = 1), col = group + 1)
#' head(sim_phenotypes(5, seed = 1))
#' @export
sim_shapes <- function(type = c("blobs", "moons", "rings", "density", "overlap", "sizes", "stretched"), n = 300, seed = NULL) .with_seed(seed, { type <- match.arg(type); r <- function(n, m, s) cbind(rnorm(n, m[1], s[1]), rnorm(n, m[2], s[length(s)])); part <- function(p) { k <- floor(p * n); k[1] <- k[1] + n - sum(k); k }
  L <- switch(type, blobs = { k <- part(rep(1 / 3, 3)); list(r(k[1], c(-3, 0), 0.7), r(k[2], c(0, 2.8), 0.7), r(k[3], c(3, 0), 0.7)) }, moons = { k <- part(c(0.5, 0.5)); a <- runif(k[1], 0, pi); b <- runif(k[2], 0, pi); list(cbind(cos(a), sin(a)) + r(k[1], c(0, 0), 0.07), cbind(1 - cos(b), 0.45 - sin(b)) + r(k[2], c(0, 0), 0.07)) },
    rings = { k <- part(c(0.45, 0.45, 0.1)); a <- runif(k[1], 0, 2 * pi); b <- runif(k[2], 0, 2 * pi); list(rnorm(k[1], 1, 0.06) * cbind(cos(a), sin(a)), rnorm(k[2], 2.3, 0.07) * cbind(cos(b), sin(b)), matrix(runif(2 * k[3], -3, 3), k[3])) }, density = { k <- part(c(0.65, 0.35)); list(r(k[1], c(-1.5, 0), 0.22), r(k[2], c(2, 0), 0.8)) }, overlap = { k <- part(c(0.5, 0.5)); list(r(k[1], c(-1, 0), 0.8), r(k[2], c(1, 0), 0.8)) },
    sizes = { k <- part(c(0.9, 0.1)); list(r(k[1], c(0, 0), 1.2), r(k[2], c(4, 0), 0.3)) }, stretched = { k <- part(rep(1 / 3, 3)); list(r(k[1], c(0, -1.5), c(2.5, 0.25)), r(k[2], c(0, 0), c(2.5, 0.25)), r(k[3], c(0, 1.5), c(2.5, 0.25))) })
  g <- rep(seq_along(L), vapply(L, nrow, 0L)); if (type == "rings") g[g == 3] <- 0L; X <- do.call(rbind, L); data.frame(x1 = X[, 1], x2 = X[, 2], group = g) })

#' @rdname sim_shapes
#' @export
sim_phenotypes <- function(n = 300, missing = 0, seed = NULL) .with_seed(seed, { t <- sample.int(3, n, TRUE, c(0.4, 0.35, 0.25)); pick <- function(P, lev) factor(lev[apply(P[t, , drop = FALSE], 1, function(p) sample.int(ncol(P), 1, prob = p))], lev)
  d <- data.frame(age = round(rnorm(n, c(48, 68, 60)[t], 7)), bmi = round(rnorm(n, c(24, 25, 32)[t], 2.5), 1), log_crp = round(rnorm(n, c(0, 1.2, 0.8)[t], 0.6), 2), male = rbinom(n, 1, c(0.35, 0.6, 0.55)[t]), diabetes = rbinom(n, 1, c(0.05, 0.2, 0.75)[t]),
    smoking = pick(rbind(c(0.7, 0.2, 0.1), c(0.3, 0.5, 0.2), c(0.4, 0.3, 0.3)), c("never", "former", "current")), stage = factor(pick(rbind(c(0.7, 0.25, 0.05), c(0.1, 0.4, 0.5), c(0.3, 0.5, 0.2)), c("I", "II", "III")), ordered = TRUE), type = t)
  if (missing > 0) for (j in 1:7) d[[j]][runif(n) < missing] <- NA; d })
