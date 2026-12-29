# ---- perceptron ----------------------------------------------------------------------------

#' Rosenblatt's perceptron
#'
#' @param formula,data Model formula and data frame with a binary outcome.
#' @param eta Learning rate.
#' @param maxit Largest number of passes through the data.
#' @param average Return the average of the weights over all steps?
#' @param object,x A fitted perceptron.
#' @param newdata Data frame with the predictors.
#' @param ... Not used.
#' @return Object of class `omniml_perceptron` with the weights `coefficients`
#'   (intercept first), the number of `updates`, the `errors` of every pass and
#'   `converged`; `predict()` returns the score `b + x'w`.
#' @examples
#' d <- iris[1:100, ]; f <- perceptron(Species ~ Sepal.Length + Petal.Length, droplevels(d))
#' f
#' @export
perceptron <- function(formula, data, eta = 1, maxit = 1000, average = FALSE) {
  d <- .xy(formula, data); y <- 2 * .y01(d$y) - 1; X <- cbind("(Intercept)" = 1, d$X); w <- numeric(ncol(X)); s <- w; up <- 0; err <- integer(0)
  for (it in seq_len(maxit)) { k <- 0
    for (i in seq_along(y)) { if (y[i] * sum(w * X[i, ]) <= 0) { w <- w + eta * y[i] * X[i, ]; k <- k + 1 }; if (average) s <- s + w }
    up <- up + k; err[it] <- k; if (k == 0) break }
  structure(list(coefficients = setNames(if (average) s / (it * length(y)) else w, colnames(X)), updates = up, errors = err, converged = k == 0,
                 terms = d$terms, xlev = d$xlev), class = "omniml_perceptron")
}
#' @rdname perceptron
#' @export
predict.omniml_perceptron <- function(object, newdata, ...) drop(.newX(object, newdata) %*% object$coefficients)
#' @rdname perceptron
#' @export
print.omniml_perceptron <- function(x, ...) { cat("Perceptron: ", if (x$converged) "converged" else "NOT converged", " after ", length(x$errors), " passes and ", x$updates, " updates\n", sep = "")
  print(x$coefficients); invisible(x) }

# ---- multilayer perceptron with explicit backpropagation ----------------------------------------

# rows of A are observations; W[[l]] is (units of layer l) x (units of layer l - 1)
.mlp_forward <- function(W, b, X, act, out, q = 1) {
  L <- length(W); A <- vector("list", L + 1); Z <- M <- vector("list", L); A[[1]] <- X; n <- nrow(X)
  for (l in seq_len(L)) { Z[[l]] <- tcrossprod(A[[l]], W[[l]]) + rep(b[[l]], each = n)
    A[[l + 1]] <- if (l < L) activation(Z[[l]], act) else switch(out, identity = Z[[l]], sigmoid = plogis(Z[[l]]), softmax = .softmax(Z[[l]]))
    if (l < L && q < 1) { M[[l]] <- matrix(stats::rbinom(length(Z[[l]]), 1, q) / q, n); A[[l + 1]] <- A[[l + 1]] * M[[l]] } }
  list(A = A, Z = Z, M = M)
}
.mlp_loss <- function(Y, f, out) { Z <- f$Z[[length(f$Z)]]
  switch(out, identity = sum((Y - Z)^2) / 2, sigmoid = sum(pmax(Z, 0) - Y * Z + log1p(exp(-abs(Z)))),
         softmax = { m <- Z[cbind(seq_len(nrow(Z)), max.col(Z, "first"))]; sum(m + log(rowSums(exp(Z - m))) - rowSums(Y * Z)) }) / nrow(Y) }
.mlp_backward <- function(W, f, Y, act, input = FALSE) {
  L <- length(W); n <- nrow(Y); D <- (f$A[[L + 1]] - Y) / n; gW <- gb <- vector("list", L)
  for (l in L:1) { gW[[l]] <- crossprod(D, f$A[[l]]); gb[[l]] <- colSums(D)
    if (l > 1) { D <- (D %*% W[[l]]) * activation(f$Z[[l - 1]], act, TRUE); if (!is.null(f$M[[l - 1]])) D <- D * f$M[[l - 1]] } }
  list(W = gW, b = gb, X = if (input) D %*% W[[1]] * n)
}

#' Multilayer perceptron
#'
#' Fully connected feed-forward network trained by mini-batch gradient methods.
#' The gradients are computed by explicit backpropagation.
#'
#' The predictors, and a numeric outcome, are standardised with the training
#' data. The loss is half the mean squared error, the binary or the multinomial
#' cross-entropy. If `valid` is given, the weights of the epoch with the
#' smallest validation loss are returned (early stopping).
#'
#' @param formula,data Model formula and data frame. `cbind(y1, y2)` gives
#'   several outputs. 0/1 outcomes and factors are treated as classes.
#' @param hidden Units of the hidden layers; `integer(0)` for none.
#' @param activation Activation of the hidden layers, see [activation()].
#' @param epochs,batch Passes through the data and size of the mini-batches.
#' @param lr,opt Learning rate and name of the method, or an object returned by
#'   [optimizer()].
#' @param schedule Type of the learning rate schedule, see [lr_schedule()].
#' @param weight_decay Coefficient of the L2 penalty on the weights (not the biases).
#' @param dropout Proportion of hidden units removed during training.
#' @param clip Largest norm of the gradient.
#' @param init `"auto"` (He for ReLU-type activations, otherwise Xavier),
#'   `"he"`, `"xavier"`, `"zero"` or a standard deviation.
#' @param valid Proportion of the data used for validation, or a data frame.
#' @param patience Stop after this number of epochs without improvement.
#' @param standardize Standardise predictors and numeric outcomes?
#' @param start A fitted network whose weights are used as starting values in
#'   all layers of equal size (fine-tuning).
#' @param freeze Numbers of layers that are not updated.
#' @param seed Random seed.
#' @param object,x A fitted network.
#' @param newdata Data frame with the predictors.
#' @param type `"response"`, `"link"` (scores before the output activation) or
#'   `"hidden"` (activations of hidden layer `layer`).
#' @param layer Number of the hidden layer.
#' @param ... Not used, or graphical parameters.
#' @return Object of class `omniml_mlp` with the weights `W`, the biases `b`
#'   and the training `history`.
#' @examples
#' set.seed(1); d <- data.frame(x1 = runif(300, -1, 1), x2 = runif(300, -1, 1))
#' d$y <- as.integer(d$x1 * d$x2 > 0)
#' f <- mlp(y ~ ., d, hidden = 8, epochs = 60, valid = 0.2, seed = 1)
#' f
#' plot(f)
#' @export
mlp <- function(formula, data, hidden = 16, activation = "relu", epochs = 100, batch = 32, lr = 0.01, opt = "adam",
                schedule = "constant", weight_decay = 0, dropout = 0, clip = Inf, init = "auto", valid = NULL, patience = Inf,
                standardize = TRUE, start = NULL, freeze = integer(0), seed = NULL) .with_seed(seed, {
  if (dropout < 0 || dropout >= 1) stop("'dropout' must lie in [0, 1)")
  d <- .xy(formula, data); y <- d$y; lev <- NULL
  if (is.matrix(y)) { Y <- y; out <- "identity" } else if (is.numeric(y) && !all(y %in% 0:1)) { Y <- matrix(y); out <- "identity" } else {
    f <- .classes(y); lev <- levels(f); if (length(lev) < 2) stop("the outcome has only one class")
    if (length(lev) == 2) { Y <- matrix((f == lev[2]) * 1); out <- "sigmoid" } else { Y <- outer(as.integer(f), seq_along(lev), "==") * 1; out <- "softmax" } }
  fmt <- function(d) { yy <- d$y; if (out == "identity") as.matrix(yy) else if (out == "sigmoid") matrix((as.character(as.vector(yy)) == lev[2] | (is.logical(yy) & yy)) * 1) else
    outer(as.character(yy), lev, "==") * 1 }
  Xv <- Yv <- NULL; X <- d$X
  if (is.data.frame(valid)) { v <- .xy(formula, valid); Xv <- v$X; Yv <- fmt(v) } else if (!is.null(valid)) {
    if (valid <= 0 || valid >= 1) stop("'valid' must be a proportion or a data frame")
    i <- if (out == "identity") sample.int(nrow(X), round(valid * nrow(X))) else which(.fold_id(nrow(X), max(2, round(1 / valid)), Y %*% seq_len(ncol(Y))) == 1)
    Xv <- X[i, , drop = FALSE]; Yv <- Y[i, , drop = FALSE]; X <- X[-i, , drop = FALSE]; Y <- Y[-i, , drop = FALSE] }
  if (!is.null(start)) { cs <- start$x_scale; ys <- if (out == "identity" && start$out == "identity" && ncol(Y) == length(start$y_scale$center)) start$y_scale else NULL } else { s <- .center_scale(X, standardize); cs <- s[c("center", "scale")]; ys <- NULL }
  if (out == "identity" && is.null(ys)) { s <- .center_scale(Y, standardize); ys <- s[c("center", "scale")] }
  if (out != "identity") ys <- list(center = rep(0, ncol(Y)), scale = rep(1, ncol(Y)))
  sc <- function(A, s) sweep(sweep(A, 2, s$center), 2, s$scale, "/")
  X <- sc(X, cs); Y <- sc(Y, ys); if (!is.null(Xv)) { Xv <- sc(Xv, cs); Yv <- sc(Yv, ys) }
  dims <- c(ncol(X), hidden, ncol(Y)); L <- length(dims) - 1; n <- nrow(X)
  if (identical(init, "auto")) init <- if (activation %in% c("relu", "leaky_relu", "elu", "gelu", "softplus")) "he" else "xavier"
  W <- lapply(seq_len(L), function(l) matrix(rnorm(dims[l] * dims[l + 1], sd = .init_sd(if (l == L && identical(init, "he")) "xavier" else init, dims[l], dims[l + 1])), dims[l + 1]))
  b <- lapply(seq_len(L), function(l) numeric(dims[l + 1]))
  if (!is.null(start)) for (l in seq_len(min(L, length(start$W)))) if (identical(dim(W[[l]]), dim(start$W[[l]])) && (l < L || identical(lev, start$levels))) { W[[l]] <- start$W[[l]]; b[[l]] <- start$b[[l]] }
  if (is.character(opt)) opt <- optimizer(opt, lr, weight_decay = weight_decay)
  nb <- ceiling(n / batch); sch <- lr_schedule(schedule, opt$lr, epochs * nb); dec <- rep(c(TRUE, FALSE), each = L)
  H <- matrix(NA_real_, epochs, 5, dimnames = list(NULL, c("train", "valid", "lr", "grad_norm", "weight_norm"))); t <- 0; best <- list(v = Inf, e = 0)
  fz <- c(freeze, freeze + L)
  for (e in seq_len(epochs)) {
    o <- if (batch < n) sample.int(n) else seq_len(n); gn <- 0
    for (k in seq_len(nb)) { t <- t + 1; i <- o[((k - 1) * batch + 1):min(k * batch, n)]; Yi <- Y[i, , drop = FALSE]
      f <- .mlp_forward(W, b, X[i, , drop = FALSE], activation, out, 1 - dropout); g <- .mlp_backward(W, f, Yi, activation); G <- c(g$W, g$b)
      gn <- gn + sqrt(sum(unlist(G)^2)); if (is.finite(clip)) G <- clip_gradient(G, clip); if (length(fz)) G[fz] <- list(NULL)
      P <- opt$step(c(W, b), G, sch(t), dec); W <- P[seq_len(L)]; b <- P[L + seq_len(L)] }
    H[e, ] <- c(.mlp_loss(Y, .mlp_forward(W, b, X, activation, out), out), if (is.null(Xv)) NA else .mlp_loss(Yv, .mlp_forward(W, b, Xv, activation, out), out), sch(t), gn / nb, sqrt(sum(unlist(W)^2)))
    if (!is.finite(H[e, 1])) { warning("the loss is not finite; use a smaller learning rate or 'clip'"); break }
    if (!is.null(Xv)) { if (H[e, 2] < best$v) best <- list(v = H[e, 2], e = e, W = W, b = b) else if (e - best$e >= patience) break }
  }
  if (!is.null(Xv) && best$e > 0) { W <- best$W; b <- best$b }
  structure(list(W = W, b = b, activation = activation, out = out, levels = lev, dims = dims, x_scale = cs, y_scale = ys, n = n,
    history = data.frame(epoch = seq_len(e), H[seq_len(e), , drop = FALSE]), best = if (is.null(Xv)) e else best$e, terms = d$terms, xlev = d$xlev,
    y_names = colnames(d$y)), class = "omniml_mlp")
})

.mlp_X <- function(object, newdata) { X <- .newx(object, newdata); rownames(X) <- NULL; sweep(sweep(X, 2, object$x_scale$center), 2, object$x_scale$scale, "/") }

#' @rdname mlp
#' @export
predict.omniml_mlp <- function(object, newdata, type = c("response", "link", "hidden"), layer = 1, ...) {
  type <- match.arg(type); f <- .mlp_forward(object$W, object$b, .mlp_X(object, newdata), object$activation, object$out); L <- length(object$W)
  if (type == "hidden") return(unname(f$A[[layer + 1]]))
  P <- if (type == "link" && object$out != "identity") f$Z[[L]] else f$A[[L + 1]]
  if (object$out == "identity") { P <- sweep(sweep(P, 2, object$y_scale$scale, "*"), 2, object$y_scale$center, "+"); colnames(P) <- object$y_names; dimnames(P) <- list(NULL, object$y_names) }
  if (object$out == "softmax") dimnames(P) <- list(NULL, object$levels)
  rownames(P) <- NULL; if (ncol(P) == 1) unname(P[, 1]) else P
}

#' @rdname mlp
#' @export
print.omniml_mlp <- function(x, ...) {
  k <- x$dims; h <- x$history; cat("Multilayer perceptron ", paste(k, collapse = "-"), " (", x$activation, ", output ", x$out, "), ", sum(k[-1] * (k[-length(k)] + 1)), " parameters\n", sep = "")
  cat("Trained on ", x$n, " observations for ", nrow(h), " epochs", if (!all(is.na(h$valid))) paste0("; best epoch ", x$best), "\nLoss: training ", signif(h$train[x$best], 4),
      if (!all(is.na(h$valid))) paste0(", validation ", signif(h$valid[x$best], 4)), "\n", sep = ""); invisible(x)
}
#' @rdname mlp
#' @export
plot.omniml_mlp <- function(x, ...) {
  h <- x$history; v <- !all(is.na(h$valid)); a <- .arg(list(...), list(xlab = .lab("epoch"), ylab = .lab("loss"), ylim = range(h$train, h$valid, na.rm = TRUE)))
  do.call(plot, c(list(h$epoch, h$train, type = "l", lwd = 2, col = .pal[2], lty = 2), a))
  if (v) { lines(h$epoch, h$valid, lwd = 2, col = .pal[1]); abline(v = x$best, lty = 3) }
  legend("topright", c(.lab("train"), if (v) c(.lab("valid"), .lab("best"))), lty = c(2, if (v) c(1, 3)), lwd = c(2, if (v) c(2, 1)), col = c(.pal[2], if (v) c(.pal[1], "black")), bg = "white", box.col = NA, inset = 0.01); invisible(x)
}

#' @rdname ml_learner
#' @param hidden Units of the hidden layers.
#' @export
learner_mlp <- function(hidden = 16, ...) { dots <- list(...)
  ml_learner("neural network", function(formula, data) list(model = do.call(mlp, c(list(formula, data, hidden = hidden), dots))),
    function(object, newdata) predict(object$model, newdata), params = c(list(hidden = paste(hidden, collapse = "-")), dots[names(dots) %in% c("weight_decay", "dropout", "epochs")])) }

#' Gradients of a fitted network with respect to its inputs
#'
#' `input_gradient()` returns the derivative of the score (before the sigmoid
#' or softmax function) with respect to the predictors, `integrated_gradients()`
#' attributes the difference between the score of an observation and that of a
#' baseline to the predictors, and `adversarial()` moves every observation by
#' `eps` standard deviations in the direction that increases its loss (fast
#' gradient sign method).
#'
#' @param object A network returned by [mlp()] with numeric predictors.
#' @param newdata Data frame with the predictors (and the outcome for `adversarial()`).
#' @param output Number of the output.
#' @param baseline Data frame with one row; default: the training means.
#' @param steps Number of points of the numerical integration.
#' @param y Outcome.
#' @param eps Size of the change in standard deviations.
#' @return Matrix with one row per observation and one column per predictor, or
#'   for `adversarial()` the changed data frame.
#' @examples
#' d <- sim_patients(400, noise = 0, seed = 1); f <- mlp(event5y ~ ., d, 8, epochs = 20, seed = 1)
#' a <- integrated_gradients(f, d[1:3, ])
#' rowSums(a) - (predict(f, d[1:3, ], "link") - attr(a, "baseline"))
#' @export
input_gradient <- function(object, newdata, output = 1) {
  X <- .mlp_X(object, newdata); G <- .mlp_dx(object, X, output); G <- sweep(G, 2, object$x_scale$scale, "/"); if (object$out == "identity") G * object$y_scale$scale[output] else G
}
.mlp_dx <- function(object, X, output) {
  f <- .mlp_forward(object$W, object$b, X, object$activation, "identity"); L <- length(object$W); D <- matrix(object$W[[L]][output, ], nrow(X), ncol(object$W[[L]]), byrow = TRUE)
  if (L > 1) for (l in (L - 1):1) D <- (D * activation(f$Z[[l]], object$activation, TRUE)) %*% object$W[[l]]
  colnames(D) <- colnames(X); D
}
#' @rdname input_gradient
#' @export
integrated_gradients <- function(object, newdata, baseline = NULL, output = 1, steps = 200) {
  X <- .mlp_X(object, newdata); B <- if (is.null(baseline)) X * 0 else matrix(.mlp_X(object, baseline), nrow(X), ncol(X), byrow = TRUE); G <- X * 0
  for (s in (seq_len(steps) - 0.5) / steps) G <- G + .mlp_dx(object, B + s * (X - B), output) / steps
  k <- if (object$out == "identity") object$y_scale$scale[output] else 1; b <- .mlp_forward(object$W, object$b, B[1, , drop = FALSE], object$activation, "identity")$Z[[length(object$W)]][output]
  structure(G * (X - B) * k, baseline = b * k + if (object$out == "identity") object$y_scale$center[output] else 0)
}
#' @rdname input_gradient
#' @export
adversarial <- function(object, newdata, y, eps = 0.1) {
  X <- .mlp_X(object, newdata); f <- .mlp_forward(object$W, object$b, X, object$activation, object$out)
  Y <- switch(object$out, identity = sweep(sweep(as.matrix(y), 2, object$y_scale$center), 2, object$y_scale$scale, "/"), sigmoid = matrix((as.character(y) == object$levels[2]) * 1), softmax = outer(as.character(y), object$levels, "==") * 1)
  S <- sweep(eps * sign(.mlp_backward(object$W, f, Y, object$activation, TRUE)$X), 2, object$x_scale$scale, "*")
  v <- colnames(X); if (!all(v %in% names(newdata))) stop("numeric predictors are required"); for (j in seq_along(v)) newdata[[v[j]]] <- newdata[[v[j]]] + S[, j]
  newdata
}

#' Signal propagation through a random deep network
#'
#' Passes random inputs through a network with random weights and returns the
#' root mean square of the activations and of the gradients of a random linear
#' function of the output in every layer.
#'
#' @param depth,width Number of layers and units per layer.
#' @param activation Name of the activation.
#' @param init `"he"`, `"xavier"` or a standard deviation.
#' @param residual Add the input of every layer to its output, scaled by
#'   `1 / sqrt(depth)` for the new part?
#' @param n Number of inputs.
#' @param seed Random seed.
#' @return Data frame with the columns `layer`, `activation` and `gradient`.
#' @examples
#' signal_propagation(20, 50, "sigmoid", "xavier", seed = 1)[c(1, 10, 20), ]
#' @export
signal_propagation <- function(depth = 30, width = 100, activation = "relu", init = "he", residual = FALSE, n = 200, seed = NULL) .with_seed(seed, {
  A <- matrix(rnorm(n * width), n); W <- Z <- vector("list", depth); a <- g <- numeric(depth); k <- if (residual) 1 / sqrt(depth) else 1
  for (l in seq_len(depth)) { W[[l]] <- matrix(rnorm(width^2, sd = .init_sd(init, width, width)), width); Z[[l]] <- tcrossprod(A, W[[l]])
    A <- (if (residual) A else 0) + k * activation(Z[[l]], activation); a[l] <- sqrt(mean(A^2)) }
  D <- matrix(rnorm(n * width), n)
  for (l in depth:1) { g[l] <- sqrt(mean(D^2)); D <- (if (residual) D else 0) + k * (D * activation(Z[[l]], activation, TRUE)) %*% W[[l]] }
  data.frame(layer = seq_len(depth), activation = a, gradient = g)
})

#' Temperature scaling
#'
#' @param y Observed classes.
#' @param logits Matrix of class scores with column names, or a vector of
#'   scores of the second class.
#' @return List with the `temperature` that minimises the cross-entropy, the
#'   losses `before` and `after`, and the function `apply()` that turns new
#'   scores into probabilities.
#' @examples
#' set.seed(1); z <- rnorm(500); y <- rbinom(500, 1, plogis(z))
#' temperature_scale(y, 3 * z)$temperature
#' @export
temperature_scale <- function(y, logits) {
  two <- !is.matrix(logits); Z <- if (two) cbind("0" = 0, "1" = logits) else logits; if (two) y <- .y01(y); .same_length(y = y, logits = logits)
  k <- match(as.character(y), colnames(Z)); if (anyNA(k)) stop("classes of 'y' must be column names of 'logits'")
  L <- function(T) { S <- Z / T; m <- S[cbind(seq_along(k), max.col(S, "first"))]; mean(m + log(rowSums(exp(S - m))) - S[cbind(seq_along(k), k)]) }
  T <- exp(stats::optimize(function(u) L(exp(u)), log(c(0.02, 50)), tol = 1e-8)$minimum)
  list(temperature = T, before = L(1), after = L(T), apply = function(logits) if (is.matrix(logits)) { P <- .softmax(logits / T); dimnames(P) <- dimnames(logits); P } else plogis(logits / T))
}
