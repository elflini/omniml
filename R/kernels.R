#' Kernel functions and kernel matrices
#'
#' `kernel_spec()` describes a kernel, `kernel_matrix()` evaluates it for all
#' pairs of rows.
#'
#' The kernels are `"linear"` (x'z), `"poly"` ((gamma x'z + coef0)^degree),
#' `"rbf"` (exp(-gamma |x - z|^2)), `"laplacian"` (exp(-gamma |x - z|_1)) and
#' `"sigmoid"` (tanh(gamma x'z + coef0), not positive semidefinite in general).
#' Instead of a name, a function `(X, Z)` that returns the matrix of kernel
#' values can be supplied. Without `gamma` the reciprocal of the number of
#' columns is used.
#'
#' `kernel_center()` centres in the feature space: the kernel matrix `K` of the
#' training data or, with `Knew`, the matrix between new (rows) and training
#' observations (columns). `kernel_normalize()` divides by the norms in the
#' feature space, `kernel_distance()` gives the squared distances in the feature
#' space, and `kernel_alignment()` the centred alignment of two kernels or of a
#' kernel with an outcome. `gamma_median()` is the median heuristic
#' `1 / (2 * median distance^2)`.
#'
#' @param type Name of the kernel or a function `(X, Z)`.
#' @param gamma,degree,coef0 Parameters of the kernel.
#' @param X,Z Numeric matrices or data frames, one row per observation.
#' @param kernel Result of `kernel_spec()`, name of a kernel or function.
#' @param ... Parameters passed to `kernel_spec()`.
#' @param K,L Kernel matrices.
#' @param Knew Kernel matrix between new and training observations.
#' @param y Outcome: a factor (kernel: same class) or numeric values (kernel: product).
#' @return `kernel_spec()` returns a function of class `omniml_kernel`; the others
#'   a matrix or a number.
#' @examples
#' X <- scale(iris[1:4])
#' K <- kernel_matrix(X, kernel = "rbf", gamma = 0.5)
#' min(eigen(K, only.values = TRUE)$values)
#' kernel_alignment(K, iris$Species)
#' @export
kernel_spec <- function(type = c("rbf", "linear", "poly", "laplacian", "sigmoid"), gamma = NULL, degree = 2, coef0 = 1) {
  if (is.function(type)) return(structure(type, class = "omniml_kernel", type = "custom"))
  type <- match.arg(type)
  if (!is.null(gamma) && (length(gamma) != 1 || !is.finite(gamma) || gamma <= 0)) stop("'gamma' must be positive")
  if (type == "poly" && (degree < 1 || degree != round(degree) || coef0 < 0)) stop("'degree' must be a positive integer and 'coef0' non-negative")
  f <- function(X, Z) { g <- if (is.null(gamma)) 1 / ncol(X) else gamma
    switch(type, linear = tcrossprod(X, Z), poly = (g * tcrossprod(X, Z) + coef0)^degree,
           rbf = exp(-g * .sqdist(X, Z)), sigmoid = tanh(g * tcrossprod(X, Z) + coef0),
           laplacian = { D <- 0; for (j in seq_len(ncol(X))) D <- D + abs(outer(X[, j], Z[, j], "-")); exp(-g * D) }) }
  structure(f, class = "omniml_kernel", type = type,
            par = list(gamma = if (type != "linear") gamma, degree = if (type == "poly") degree, coef0 = if (type %in% c("poly", "sigmoid")) coef0))
}

.sqdist <- function(X, Z) pmax(outer(rowSums(X^2), rowSums(Z^2), "+") - 2 * tcrossprod(X, Z), 0)

.kernel <- function(kernel, ...) if (inherits(kernel, "omniml_kernel")) kernel else kernel_spec(kernel, ...)

.kernel_label <- function(k) { p <- Filter(Negate(is.null), attr(k, "par"))
  paste0(attr(k, "type"), if (length(p)) paste0(" (", paste(names(p), "=", vapply(p, function(v) format(v, digits = 3), ""), collapse = ", "), ")")) }

#' @export
print.omniml_kernel <- function(x, ...) { cat("<omniml kernel>", .kernel_label(x), "\n"); invisible(x) }

#' @rdname kernel_spec
#' @export
kernel_matrix <- function(X, Z = X, kernel = "rbf", ...) {
  X <- as.matrix(X); Z <- as.matrix(Z)
  if (ncol(X) != ncol(Z)) stop("'X' and 'Z' must have the same columns")
  .kernel(kernel, ...)(X, Z)
}

#' @rdname kernel_spec
#' @export
kernel_center <- function(K, Knew = NULL) {
  m <- colMeans(K); g <- mean(K)
  if (is.null(Knew)) return(sweep(sweep(K, 1, rowMeans(K)), 2, m) + g)
  sweep(Knew - rowMeans(Knew), 2, m) + g
}

#' @rdname kernel_spec
#' @export
kernel_normalize <- function(K) { d <- diag(K); if (any(d <= 0)) stop("the self-similarities must be positive"); K / sqrt(outer(d, d)) }

#' @rdname kernel_spec
#' @export
kernel_distance <- function(K) pmax(outer(diag(K), diag(K), "+") - 2 * K, 0)

#' @rdname kernel_spec
#' @export
kernel_alignment <- function(K, y = NULL, L = NULL) {
  if (is.null(L)) L <- if (is.numeric(y)) tcrossprod(y) else outer(as.character(y), as.character(y), "==") * 1
  a <- kernel_center(K); b <- kernel_center(L); sum(a * b) / sqrt(sum(a^2) * sum(b^2))
}

#' @rdname kernel_spec
#' @export
gamma_median <- function(X) { D <- .sqdist(as.matrix(X), as.matrix(X)); 1 / (2 * median(D[lower.tri(D)])) }

#' Spectrum kernel for character strings
#'
#' The inner product of the numbers of occurrences of all substrings of length `k`.
#'
#' @param x,z Character vectors.
#' @param k Length of the substrings.
#' @param normalize Divide by the norms of the count vectors?
#' @return Kernel matrix.
#' @examples
#' string_kernel(c("GATTACA", "ATTACGA", "CCCGGG"), k = 2)
#' @export
string_kernel <- function(x, z = x, k = 3, normalize = TRUE) {
  s <- function(v) lapply(v, function(a) { n <- nchar(a) - k + 1; if (n < 1) character(0) else substring(a, seq_len(n), seq_len(n) + k - 1) })
  a <- s(x); b <- s(z); u <- unique(unlist(c(a, b)))
  cnt <- function(l) matrix(vapply(l, function(v) tabulate(match(v, u), max(length(u), 1)) + 0, numeric(max(length(u), 1))), ncol = max(length(u), 1), byrow = TRUE)
  A <- cnt(a); B <- cnt(b)
  if (normalize) { A <- A / pmax(sqrt(rowSums(A^2)), 1e-300); B <- B / pmax(sqrt(rowSums(B^2)), 1e-300) }
  structure(tcrossprod(A, B), dimnames = list(names(x), names(z)))
}

#' Low-dimensional approximations of a kernel
#'
#' Each function returns explicit features whose inner products approximate the
#' kernel, so that a linear method can replace a kernel method.
#'
#' * `nystrom()`: features k(x, L) W^(-1/2) with landmarks L (random rows or
#'   centres of k-means) and their kernel matrix W.
#' * `random_fourier()`: random cosine features of the RBF kernel.
#' * `incomplete_cholesky()`: pivoted Cholesky factorisation that stops after `m`
#'   columns or when the trace of the remainder is below `tol` times the trace.
#'
#' @param X Numeric matrix.
#' @param m Number of landmarks or columns.
#' @param D Number of random features.
#' @param gamma Parameter of the RBF kernel.
#' @param kernel,... Kernel, see [kernel_spec()].
#' @param landmarks `"random"` or `"kmeans"`.
#' @param tol Relative tolerance.
#' @param seed Random seed.
#' @return A list with the feature matrix `Z` (`Z %*% t(Z)` approximates the kernel
#'   matrix) and the function `map()` for new rows; `incomplete_cholesky()` adds
#'   the `pivot` rows and the `trace` of the remainder after every column.
#' @examples
#' X <- scale(iris[1:4]); K <- kernel_matrix(X, gamma = 0.2)
#' a <- nystrom(X, 20, gamma = 0.2, seed = 1); max(abs(tcrossprod(a$Z) - K))
#' b <- random_fourier(X, 500, gamma = 0.2, seed = 1); max(abs(tcrossprod(b$Z) - K))
#' c <- incomplete_cholesky(X, 20, gamma = 0.2); max(abs(tcrossprod(c$Z) - K))
#' @name kernel_features
NULL

#' @rdname kernel_features
#' @export
nystrom <- function(X, m = 50, kernel = "rbf", ..., landmarks = c("random", "kmeans"), seed = NULL) .with_seed(seed, {
  X <- as.matrix(X); landmarks <- match.arg(landmarks); k <- .kernel(kernel, ...); if (m > nrow(X)) stop("'m' exceeds the number of rows")
  L <- if (landmarks == "random") X[sample.int(nrow(X), m), , drop = FALSE] else stats::kmeans(X, m, iter.max = 50, nstart = 3)$centers
  e <- eigen(k(L, L), symmetric = TRUE); r <- e$values > 1e-10 * e$values[1]
  R <- e$vectors[, r, drop = FALSE] %*% diag(1 / sqrt(e$values[r]), sum(r))
  map <- function(Z) k(as.matrix(Z), L) %*% R
  list(Z = map(X), map = map, landmarks = L)
})

#' @rdname kernel_features
#' @export
random_fourier <- function(X, D = 200, gamma = 1 / ncol(X), seed = NULL) .with_seed(seed, {
  X <- as.matrix(X); W <- matrix(rnorm(ncol(X) * D, sd = sqrt(2 * gamma)), ncol(X)); b <- runif(D, 0, 2 * pi)
  map <- function(Z) sqrt(2 / D) * cos(sweep(as.matrix(Z) %*% W, 2, b, "+"))
  list(Z = map(X), map = map)
})

#' @rdname kernel_features
#' @export
incomplete_cholesky <- function(X, m = 50, tol = 1e-6, kernel = "rbf", ...) {
  X <- as.matrix(X); n <- nrow(X); k <- .kernel(kernel, ...); m <- min(m, n)
  d <- vapply(seq_len(n), function(i) k(X[i, , drop = FALSE], X[i, , drop = FALSE])[1], 0); t0 <- sum(d); G <- matrix(0, n, m); piv <- integer(0); tr <- numeric(0)
  for (j in seq_len(m)) { if (sum(d) <= tol * t0) break
    i <- which.max(d); g <- drop(k(X, X[i, , drop = FALSE])) - if (j > 1) drop(G[, seq_len(j - 1), drop = FALSE] %*% G[i, seq_len(j - 1)]) else 0
    G[, j] <- g / sqrt(d[i]); G[piv, j] <- 0; d <- pmax(d - G[, j]^2, 0); piv <- c(piv, i); d[piv] <- 0; tr <- c(tr, sum(d)) }
  r <- length(piv); G <- G[, seq_len(r), drop = FALSE]; P <- X[piv, , drop = FALSE]; Lp <- G[piv, , drop = FALSE]
  list(Z = G, map = function(Z) t(forwardsolve(Lp, t(k(as.matrix(Z), P)))), pivot = piv, trace = tr)
}

#' Simulated data with a nonlinear boundary
#'
#' `sim_rings()`: a disc surrounded by a ring; `sim_moons()`: two interleaved half circles.
#'
#' @param n Number of observations.
#' @param noise Standard deviation of the noise.
#' @param seed Random seed.
#' @return Data frame with `x1`, `x2` and the factor `y`.
#' @examples
#' plot(x2 ~ x1, sim_moons(300, seed = 1), col = y)
#' @name sim_shapes
NULL

#' @rdname sim_shapes
#' @export
sim_rings <- function(n = 200, noise = 0.15, seed = NULL) .with_seed(seed, {
  k <- rep_len(0:1, n); r <- ifelse(k == 1, 2, sqrt(runif(n))); a <- runif(n, 0, 2 * pi)
  data.frame(x1 = r * cos(a) + rnorm(n, sd = noise), x2 = r * sin(a) + rnorm(n, sd = noise), y = factor(LETTERS[k + 1])) })

#' @rdname sim_shapes
#' @export
sim_moons <- function(n = 200, noise = 0.2, seed = NULL) .with_seed(seed, {
  k <- rep_len(0:1, n); a <- runif(n, 0, pi)
  data.frame(x1 = ifelse(k == 1, 1 - cos(a), cos(a)) + rnorm(n, sd = noise), x2 = ifelse(k == 1, 0.5 - sin(a), sin(a)) + rnorm(n, sd = noise),
             y = factor(LETTERS[k + 1])) })
