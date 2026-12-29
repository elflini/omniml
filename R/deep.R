# ---- layers for models written with automatic differentiation ------------------------------

#' Convolution and pooling layers
#'
#' Every row of `x` is one observation; its columns contain the positions
#' (rows first, then columns of an image) of the first channel, then of the
#' second channel, and so on. As usual in deep learning, the kernel is not
#' reversed (cross-correlation).
#'
#' @param x Matrix or variable with one row per observation.
#' @param w Kernel weights: `(kernel positions * input channels) x output channels`.
#' @param b Biases, `1 x output channels`.
#' @param size Length of a signal, or `c(height, width)` of an image.
#' @param kernel Kernel size, one number or `c(height, width)`.
#' @param stride,pad Step between positions and number of zeros added at every border.
#' @param channels Number of channels.
#' @param type `"avg"` or `"max"` over all positions.
#' @return `ad_conv()` returns a variable of the same layout, with the
#'   attribute-like element `size` of the output; `conv_size()` the output
#'   size; `ad_global_pool()` a matrix with one column per channel.
#' @examples
#' x <- matrix(c(0, 0, 1, 1, 0, 0), 1)
#' ad_conv(x, matrix(c(-1, 1)), 0, size = 6, kernel = 2)$value     # differences
#' conv_size(28, 5, stride = 2, pad = 2)
#' @export
ad_conv <- function(x, w, b = NULL, size, kernel, stride = 1, pad = 0) {
  X <- .val(x); if (length(size) == 1) { size <- c(size, 1); kernel <- c(kernel[1], 1); pad <- c(pad, 0) } else { kernel <- rep_len(kernel, 2); pad <- rep_len(pad, 2) }
  st <- if (size[2] == 1 && kernel[2] == 1) c(stride, 1) else rep_len(stride, 2)
  n <- nrow(X); np <- prod(size); C <- ncol(X) / np; if (C != round(C)) stop("the columns of 'x' do not agree with 'size'")
  if (nrow(.val(w)) != prod(kernel) * C) stop("'w' needs kernel positions * input channels rows")
  o <- conv_size(size, kernel, st, pad); I <- (rep(seq_len(o[1]), o[2]) - 1) * st[1]; J <- (rep(seq_len(o[2]), each = o[1]) - 1) * st[2]
  idx <- vector("list", C); u <- rep(seq_len(kernel[1]), kernel[2]); v <- rep(seq_len(kernel[2]), each = kernel[1])
  P <- vapply(seq_along(u), function(k) { r <- I + u[k] - pad[1]; s <- J + v[k] - pad[2]; ifelse(r < 1 | r > size[1] | s < 1 | s > size[2], 0, r + (s - 1) * size[1]) }, numeric(length(I)))
  P <- matrix(P, length(I))                                               # output position x kernel position
  for (cc in seq_len(C)) { q <- as.vector(P); q <- ifelse(q == 0, NA, q + (cc - 1) * np); k <- outer(seq_len(n), (q - 1) * n, "+"); k[is.na(k)] <- 0; idx[[cc]] <- as.vector(k) }
  y <- ad_mm(ad_gather(x, unlist(idx), c(n * length(I), prod(kernel) * C)), w); if (!is.null(b)) y <- y + b
  m <- ncol(.val(w)); r <- .ad_new(matrix(y$value, n), list(y), function(g) list(matrix(g, ncol = m))); r$size <- if (size[2] == 1) o[1] else o; r
}
#' @rdname ad_conv
#' @export
conv_size <- function(size, kernel, stride = 1, pad = 0) { o <- floor((size + 2 * pad - kernel) / stride) + 1; if (any(o < 1)) stop("the kernel is larger than the input"); o }
#' @rdname ad_conv
#' @export
ad_global_pool <- function(x, channels, type = c("avg", "max")) { type <- match.arg(type); d <- dim(.val(x)); N <- d[2] / channels
  if (type == "avg") return(ad_mm(x, kronecker(diag(channels), matrix(1 / N, N, 1))))
  k <- outer(as.vector(outer(seq_len(d[1]), (seq_len(channels) - 1) * d[1] * N, "+")), (seq_len(N) - 1) * d[1], "+")
  y <- ad_rowmax(ad_gather(x, as.vector(k), c(d[1] * channels, N))); .ad_new(matrix(y$value, d[1]), list(y), function(g) list(matrix(g, ncol = 1))) }

#' Recurrent layers
#'
#' @param p,m Number of inputs per time point and of hidden units.
#' @param cell `"rnn"` (tanh), `"lstm"` or `"gru"`.
#' @param forget_bias Starting value of the bias of the forget gate.
#' @param seed Random seed.
#' @param par List of parameters returned by `rnn_params()`, matrices or variables.
#' @param x List with one matrix (observations x inputs) per time point.
#' @return `rnn_params()` returns a list of matrices with the columns arranged
#'   as gates; `rnn_forward()` a list with the hidden states `h` of all time
#'   points and, for the LSTM, the cell states `c`.
#' @examples
#' x <- lapply(1:5, function(t) matrix(rnorm(6), 3))
#' h <- rnn_forward(rnn_params(2, 4, "lstm", seed = 1), x, "lstm")$h
#' dim(h[[5]])
#' @export
rnn_params <- function(p, m, cell = c("rnn", "lstm", "gru"), forget_bias = 1, seed = NULL) .with_seed(seed, {
  cell <- match.arg(cell); g <- c(rnn = 1, lstm = 4, gru = 3)[[cell]]; orth <- function() qr.Q(qr(matrix(rnorm(m^2), m)))
  b <- matrix(0, 1, m * g); if (cell == "lstm") b[seq_len(m)] <- forget_bias
  list(Wx = matrix(rnorm(p * m * g, sd = sqrt(2 / (p + m))), p), Wh = do.call(cbind, lapply(seq_len(g), function(i) orth())), bh = b)
})
#' @rdname rnn_params
#' @export
rnn_forward <- function(par, x, cell = c("rnn", "lstm", "gru")) {
  cell <- match.arg(cell); g <- c(rnn = 1, lstm = 4, gru = 3)[[cell]]; m <- ncol(.val(par$bh)) / g; n <- nrow(.val(x[[1]]))
  h <- C <- matrix(0, n, m); H <- K <- vector("list", length(x)); s <- function(z, i) z[, (i - 1) * m + seq_len(m)]
  for (t in seq_along(x)) {
    z <- ad_mm(x[[t]], par$Wx)
    if (cell == "rnn") h <- tanh(z + ad_mm(h, par$Wh) + par$bh) else if (cell == "lstm") {        # forget, input, candidate, output
      z <- z + ad_mm(h, par$Wh) + par$bh
      C <- ad_act(s(z, 1), "sigmoid") * C + ad_act(s(z, 2), "sigmoid") * tanh(s(z, 3)); h <- ad_act(s(z, 4), "sigmoid") * tanh(C); K[[t]] <- C
    } else {                                                                                # update, reset, candidate
      z <- z + par$bh; Wh <- .as_ad(par$Wh); u <- ad_act(s(z, 1) + ad_mm(h, s(Wh, 1)), "sigmoid"); r <- ad_act(s(z, 2) + ad_mm(h, s(Wh, 2)), "sigmoid")
      h <- (1 - u) * h + u * tanh(s(z, 3) + ad_mm(r * h, s(Wh, 3)))
    }
    H[[t]] <- h
  }
  list(h = H, c = if (cell == "lstm") K)
}

#' Scaled dot-product attention
#'
#' @param Q,K,V Matrices or variables with one row per position.
#' @param mask Optional logical matrix (queries x keys); `FALSE` hides a key.
#' @param scale Divide the inner products by the square root of the dimension?
#' @param n,d Number of positions and (even) dimension of the encoding.
#' @return `attention()` returns a list with the `output` and the `weights`;
#'   `positional_encoding()` a matrix of sines and cosines (positions from 0).
#' @examples
#' X <- matrix(rnorm(12), 4)
#' round(attention(X, X, X, mask = lower.tri(diag(4), TRUE))$weights$value, 2)
#' @export
attention <- function(Q, K, V, mask = NULL, scale = TRUE) {
  S <- ad_mm(Q, t(K)); if (scale) S <- S / sqrt(ncol(.val(K))); if (!is.null(mask)) S <- S + ifelse(mask, 0, -1e9)
  A <- ad_softmax(S); list(output = ad_mm(A, V), weights = A)
}
#' @rdname attention
#' @export
positional_encoding <- function(n, d) { if (d %% 2) stop("'d' must be even"); t <- seq_len(n) - 1; w <- 10000^(-2 * (seq_len(d / 2) - 1) / d); P <- matrix(0, n, d)
  P[, seq(1, d, 2)] <- sin(outer(t, w)); P[, seq(2, d, 2)] <- cos(outer(t, w)); P }

# ---- other networks ---------------------------------------------------------------------------

#' Autoencoder
#'
#' A multilayer perceptron that reconstructs its input through a narrow layer.
#'
#' @param x Numeric matrix or data frame.
#' @param hidden Units of the hidden layers; the smallest one is the code.
#' @param activation Activation; `"identity"` gives a linear autoencoder.
#' @param noise Standard deviation of noise added to the standardised input
#'   (denoising autoencoder).
#' @param ... Arguments of [mlp()].
#' @param object A fitted autoencoder.
#' @param newdata New data; default: the training data.
#' @param type `"code"` or `"reconstruction"`.
#' @return Object of class `omniml_autoencoder` with the reconstruction error
#'   `mse` on the standardised scale.
#' @examples
#' f <- autoencoder(iris[1:4], 2, epochs = 100, seed = 1)
#' f$mse
#' plot(predict(f), col = iris$Species)
#' @export
autoencoder <- function(x, hidden = 2, activation = "tanh", noise = 0, ...) {
  x <- as.matrix(x); s <- .center_scale(x); Z <- s$Z; p <- ncol(Z); v <- paste0("v", seq_len(p)); dots <- list(...); if (is.null(dots$lr)) dots$lr <- 0.01
  D <- as.data.frame(Z + if (noise > 0) .with_seed(dots$seed, matrix(rnorm(length(Z), sd = noise), nrow(Z))) else 0); names(D) <- v; D$Y <- Z
  f <- do.call(mlp, c(list(reformulate(v, "Y"), D, hidden = hidden, activation = activation, standardize = FALSE), dots))
  r <- list(net = f, center = s$center, scale = s$scale, layer = which.min(hidden), v = v, x = x); class(r) <- "omniml_autoencoder"
  r$mse <- mean((sweep(sweep(predict(r, type = "reconstruction"), 2, s$center), 2, s$scale, "/") - Z)^2); r
}
#' @rdname autoencoder
#' @export
predict.omniml_autoencoder <- function(object, newdata = object$x, type = c("code", "reconstruction"), ...) {
  type <- match.arg(type); Z <- as.data.frame(sweep(sweep(as.matrix(newdata), 2, object$center), 2, object$scale, "/")); names(Z) <- object$v
  if (type == "code") return(predict(object$net, Z, "hidden", object$layer))
  R <- predict(object$net, Z); R <- matrix(R, nrow(Z)); R <- sweep(sweep(R, 2, object$scale, "*"), 2, object$center, "+"); colnames(R) <- names(object$center); R
}

#' Radial basis function network
#'
#' Gaussian units with centres from k-means; the output weights are estimated
#' by ridge regression.
#'
#' @param formula,data Model formula and data frame with a numeric or 0/1 outcome.
#' @param centers Number of units.
#' @param width Standard deviation of the units on the standardised scale;
#'   default: the mean distance of a centre to its two nearest centres.
#' @param lambda Ridge penalty, see [learner_ridge()].
#' @param seed Random seed.
#' @param object A fitted network.
#' @param newdata Data frame with the predictors.
#' @param ... Not used.
#' @return Object of class `omniml_rbf`; for a 0/1 outcome `predict()` returns
#'   the least-squares score, not a probability.
#' @examples
#' set.seed(1); d <- data.frame(x = runif(200, 0, 6)); d$y <- sin(d$x) + rnorm(200, sd = 0.2)
#' f <- rbf_network(y ~ x, d, 8, seed = 1); mean((predict(f, d) - sin(d$x))^2)
#' @export
rbf_network <- function(formula, data, centers = 10, width = NULL, lambda = 1e-4, seed = NULL) {
  d <- .xy(formula, data); s <- .center_scale(d$X); C <- .with_seed(seed, stats::kmeans(s$Z, centers, iter.max = 100, nstart = 10))$centers
  if (is.null(width)) { D <- as.matrix(stats::dist(C)); diag(D) <- Inf; width <- mean(apply(D, 1, function(r) mean(sort(r)[seq_len(min(2, centers - 1))]))) }
  y <- as.numeric(d$y); H <- .rbf(s$Z, C, width); f <- .ridge_fit(H, y, lambda)
  structure(list(centers = C, width = width, coef = f, center = s$center, scale = s$scale, terms = d$terms, xlev = d$xlev), class = "omniml_rbf")
}
.rbf <- function(Z, C, s) { D <- outer(rowSums(Z^2), rowSums(C^2), "+") - 2 * tcrossprod(Z, C); exp(-pmax(D, 0) / (2 * s^2)) }
.ridge_fit <- function(H, y, lambda) { m <- colMeans(H); A <- sweep(H, 2, m); b <- solve(crossprod(A) / nrow(A) + diag(lambda, ncol(A)), crossprod(A, y - mean(y)) / nrow(A)); c(mean(y) - sum(m * b), b) }
#' @rdname rbf_network
#' @export
predict.omniml_rbf <- function(object, newdata, ...) { Z <- sweep(sweep(.newx(object, newdata), 2, object$center), 2, object$scale, "/"); drop(cbind(1, .rbf(Z, object$centers, object$width)) %*% object$coef) }

#' Self-organising map
#'
#' @param x Numeric matrix or data frame.
#' @param grid Rows and columns of the map.
#' @param steps Number of updates with one random observation.
#' @param lr,radius Start and end values of the learning rate and of the
#'   neighbourhood radius (exponential decay).
#' @param seed Random seed.
#' @return Object of class `omniml_som` with the prototypes `codes` (standardised
#'   scale), the map positions `grid`, the winning node `unit` of every
#'   observation and the mean `error` (distance to the winner).
#' @examples
#' s <- som(iris[1:4], c(5, 5), 2000, seed = 1); s$error
#' plot(s, iris$Species)
#' @export
som <- function(x, grid = c(6, 6), steps = 100 * prod(grid), lr = c(0.5, 0.02), radius = c(max(grid) / 2, 0.5), seed = NULL) .with_seed(seed, {
  Z <- .center_scale(as.matrix(x))$Z; G <- as.matrix(expand.grid(row = seq_len(grid[1]), col = seq_len(grid[2]))); M <- nrow(G)
  W <- Z[sample.int(nrow(Z), M, M > nrow(Z)), , drop = FALSE] + rnorm(M * ncol(Z), sd = 0.01); D2 <- as.matrix(stats::dist(G))^2
  for (t in seq_len(steps)) { u <- (t - 1) / max(steps - 1, 1); e <- lr[1] * (lr[2] / lr[1])^u; r <- radius[1] * (radius[2] / radius[1])^u; z <- Z[sample.int(nrow(Z), 1), ]
    k <- which.min(rowSums((W - rep(z, each = M))^2)); W <- W + e * exp(-D2[, k] / (2 * r^2)) * (rep(z, each = M) - W) }
  D <- outer(rowSums(Z^2), rowSums(W^2), "+") - 2 * tcrossprod(Z, W); u <- max.col(-D, "first")
  structure(list(codes = W, grid = G, unit = u, error = mean(sqrt(pmax(D[cbind(seq_along(u), u)], 0))), dim = grid), class = "omniml_som")
})
#' @rdname som
#' @param group Factor used for colours.
#' @param ... Graphical parameters.
#' @export
plot.omniml_som <- function(x, group = NULL, ...) {
  g <- if (is.null(group)) factor(rep(1, length(x$unit))) else factor(group); p <- x$grid[x$unit, ] + .with_seed(1, matrix(runif(2 * length(x$unit), -0.33, 0.33), ncol = 2))
  a <- .arg(list(...), list(xlab = .lab("col"), ylab = .lab("row"), pch = 16, cex = 0.7))
  do.call(plot, c(list(p[, 2], p[, 1], col = .pal[(as.integer(g) - 1) %% 6 + 1], xlim = c(0.5, x$dim[2] + 0.5), ylim = c(0.5, x$dim[1] + 0.5), xaxs = "i", yaxs = "i"), a))
  abline(h = seq_len(x$dim[1]) + 0.5, v = seq_len(x$dim[2]) + 0.5, col = "gray80"); if (!is.null(group)) legend("bottom", levels(g), pch = 16, col = .pal[seq_len(nlevels(g))], bty = "n", cex = 0.8, horiz = TRUE, xpd = NA, inset = 1.01); invisible(x)
}

#' Hopfield network
#'
#' @param patterns Matrix with the values -1 and 1, one pattern per row.
#' @param object A network.
#' @param newdata Starting state (a vector).
#' @param sweeps Largest number of passes over all units (random order).
#' @param seed Random seed.
#' @param ... Not used.
#' @return `hopfield()` returns an object with the weights of Hebb's rule;
#'   `predict()` the final state with the attribute `energy` (one value per update).
#' @examples
#' set.seed(1); P <- matrix(sample(c(-1, 1), 200, TRUE), 2); h <- hopfield(P)
#' s <- P[1, ]; s[1:20] <- -s[1:20]; all(predict(h, s, seed = 1) == P[1, ])
#' @export
hopfield <- function(patterns) { if (!all(patterns %in% c(-1, 1))) stop("'patterns' must contain -1 and 1"); W <- crossprod(patterns) / ncol(patterns); diag(W) <- 0; structure(list(W = W, patterns = patterns), class = "omniml_hopfield") }
#' @rdname hopfield
#' @export
predict.omniml_hopfield <- function(object, newdata, sweeps = 20, seed = NULL, ...) .with_seed(seed, {
  s <- as.numeric(newdata); W <- object$W; E <- -sum(s * (W %*% s)) / 2; tr <- E
  for (k in seq_len(sweeps)) { ch <- FALSE; for (j in sample.int(length(s))) { f <- sum(W[j, ] * s); v <- if (f == 0) s[j] else sign(f); if (v != s[j]) { E <- E - (v - s[j]) * f; s[j] <- v; ch <- TRUE }; tr <- c(tr, E) }; if (!ch) break }
  structure(s, energy = tr)
})

#' Simulated data for the chapter on neural networks
#'
#' * `sim_spiral()`: two or more interleaved spirals.
#' * `sim_ecg()`: noisy signals that contain, at a random position, a narrow
#'   (class 0) or a wide (class 1) pulse.
#' * `sim_recall()`: sequences whose class is the sign of the first value; the
#'   other values are noise.
#'
#' @param n Number of observations.
#' @param classes Number of spirals.
#' @param noise Standard deviation of the noise.
#' @param turns Number of turns of a spiral.
#' @param length Length of a signal or sequence.
#' @param seed Random seed.
#' @return `sim_spiral()` returns a data frame; the others a list with the
#'   matrix `x` (one row per signal) and the vector `y`.
#' @examples
#' plot(x2 ~ x1, sim_spiral(300, seed = 1), col = y)
#' s <- sim_ecg(4, seed = 1); matplot(t(s$x), type = "l", lty = 1)
#' @name sim_neural
NULL
#' @rdname sim_neural
#' @export
sim_spiral <- function(n = 400, classes = 2, noise = 0.04, turns = 1.1, seed = NULL) .with_seed(seed, {
  k <- rep_len(seq_len(classes), n); r <- sqrt(runif(n)); a <- 2 * pi * turns * r + 2 * pi * k / classes
  data.frame(x1 = r * cos(a) + rnorm(n, sd = noise), x2 = r * sin(a) + rnorm(n, sd = noise), y = factor(LETTERS[k]))
})
#' @rdname sim_neural
#' @export
sim_ecg <- function(n = 200, length = 40, noise = 0.35, seed = NULL) .with_seed(seed, {
  y <- rep_len(0:1, n); c0 <- runif(n, 8, length - 7); T <- outer(rep(1, n), seq_len(length)); w <- ifelse(y == 1, 2.4, 1.1); h <- sqrt(1.1 / w) * 1.8
  list(x = h * exp(-(T - c0)^2 / (2 * w^2)) + matrix(rnorm(n * length, sd = noise), n), y = y)
})
#' @rdname sim_neural
#' @export
sim_recall <- function(n = 200, length = 20, seed = NULL) .with_seed(seed, { x <- matrix(rnorm(n * length, sd = 0.3), n); y <- rbinom(n, 1, 0.5); x[, 1] <- 2 * y - 1; list(x = x, y = y) })
