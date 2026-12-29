#' Gradient-based optimisers
#'
#' `optimizer()` creates an update rule for lists of matrices, `lr_schedule()`
#' the learning rate as a function of the step, `clip_gradient()` limits the
#' global norm of a gradient, and `optim_path()` runs an optimiser on a
#' function of a vector and records the path.
#'
#' @param method `"sgd"`, `"momentum"`, `"nesterov"`, `"adagrad"`, `"rmsprop"`,
#'   `"adam"` or `"adamw"`.
#' @param lr Learning rate.
#' @param momentum Momentum parameter.
#' @param rho Decay of the squared gradients in RMSProp.
#' @param beta1,beta2 Decay of the first and second moments in Adam.
#' @param eps Small constant in the denominator.
#' @param weight_decay Coefficient of the penalty `weight_decay / 2 * sum(w^2)`.
#'   It is added to the gradient, except for `"adamw"`, where the weights are
#'   shrunk directly (decoupled weight decay).
#' @param type `"constant"`, `"step"` (factor `gamma` after every third of the
#'   steps), `"exponential"` (from `lr` to `lr * final`) or `"cosine"`.
#' @param steps Number of steps.
#' @param warmup Number of steps of a linear increase at the start.
#' @param final Learning rate at the end relative to `lr`.
#' @param gamma Factor of the step schedule.
#' @param grads List of matrices.
#' @param max_norm Largest allowed Euclidean norm.
#' @param fn,gr Function of a numeric vector and its gradient.
#' @param start Starting values.
#' @param opt Object returned by `optimizer()`.
#' @return `optimizer()` returns an object with the function
#'   `step(params, grads, lr, decay)`; `lr_schedule()` a function;
#'   `optim_path()` a matrix with one row per step.
#' @examples
#' f <- function(x) x[1]^2 / 2 + 10 * x[2]^2; g <- function(x) c(x[1], 20 * x[2])
#' p <- optim_path(f, g, c(4, 1), optimizer("momentum", 0.03), 50)
#' tail(p, 1)
#' plot(lr_schedule("cosine", 0.1, 100, warmup = 10)(1:100), type = "l")
#' @export
optimizer <- function(method = c("adam", "adamw", "sgd", "momentum", "nesterov", "adagrad", "rmsprop"), lr = 0.01,
                      momentum = 0.9, rho = 0.9, beta1 = 0.9, beta2 = 0.999, eps = 1e-8, weight_decay = 0) {
  method <- match.arg(method); if (lr <= 0 || weight_decay < 0) stop("'lr' must be positive and 'weight_decay' non-negative")
  s <- new.env(parent = emptyenv()); s$t <- 0; s$m <- NULL; s$v <- NULL; lr0 <- lr
  step <- function(params, grads, lr = lr0, decay = rep(TRUE, length(params))) {
    force(params); force(grads); s$t <- s$t + 1
    if (is.null(s$m)) { s$m <- lapply(params, function(p) p * 0); s$v <- s$m }
    for (k in seq_along(params)) {
      p <- params[[k]]; g <- grads[[k]]; if (is.null(g)) next; wd <- if (decay[k]) weight_decay else 0
      if (wd > 0 && method != "adamw") g <- g + wd * p
      if (method == "sgd") { params[[k]] <- p - lr * g; next }
      if (method %in% c("momentum", "nesterov")) { s$m[[k]] <- momentum * s$m[[k]] + g
        params[[k]] <- p - lr * (if (method == "momentum") s$m[[k]] else g + momentum * s$m[[k]]); next }
      if (method == "adagrad") { s$v[[k]] <- s$v[[k]] + g^2; params[[k]] <- p - lr * g / (sqrt(s$v[[k]]) + eps); next }
      if (method == "rmsprop") { s$v[[k]] <- rho * s$v[[k]] + (1 - rho) * g^2; params[[k]] <- p - lr * g / (sqrt(s$v[[k]]) + eps); next }
      s$m[[k]] <- beta1 * s$m[[k]] + (1 - beta1) * g; s$v[[k]] <- beta2 * s$v[[k]] + (1 - beta2) * g^2
      if (wd > 0) p <- p - lr * wd * p                                    # adamw
      params[[k]] <- p - lr * (s$m[[k]] / (1 - beta1^s$t)) / (sqrt(s$v[[k]] / (1 - beta2^s$t)) + eps)
    }
    params
  }
  structure(list(method = method, lr = lr, weight_decay = weight_decay, step = step, state = s), class = "omniml_optimizer")
}
#' @export
print.omniml_optimizer <- function(x, ...) { cat("<optimizer ", x$method, ", lr = ", x$lr, if (x$weight_decay > 0) paste0(", weight decay = ", x$weight_decay), ">\n", sep = ""); invisible(x) }

#' @rdname optimizer
#' @export
lr_schedule <- function(type = c("constant", "step", "exponential", "cosine"), lr = 0.01, steps = 1000, warmup = 0, final = 0.01, gamma = 0.1) {
  type <- match.arg(type)
  function(t) { u <- pmin(pmax(t - warmup, 0) / max(steps - warmup, 1), 1)
    r <- switch(type, constant = rep(1, length(t)), step = gamma^floor(pmin(u, 1 - 1e-12) * 3), exponential = final^u, cosine = final + (1 - final) * (1 + cos(pi * u)) / 2)
    lr * ifelse(t <= warmup, t / max(warmup, 1), r) }
}

#' @rdname optimizer
#' @export
clip_gradient <- function(grads, max_norm) { n <- sqrt(sum(vapply(grads, function(g) sum(g^2), 0)))
  if (is.finite(n) && n > max_norm) lapply(grads, function(g) g * max_norm / n) else grads }

#' @rdname optimizer
#' @export
optim_path <- function(fn, gr, start, opt, steps = 100) {
  x <- list(start); out <- matrix(NA_real_, steps + 1, length(start) + 1); out[1, ] <- c(start, fn(start))
  for (t in seq_len(steps)) { x <- opt$step(x, list(gr(x[[1]]))); out[t + 1, ] <- c(x[[1]], fn(x[[1]])); if (any(!is.finite(x[[1]]))) break }
  colnames(out) <- c(paste0("x", seq_along(start)), "value"); out
}

#' Train a model written with automatic differentiation
#'
#' @param params Named list of starting values (matrices), see [nn_params()].
#' @param loss Function `(p, i)` that returns the loss (a 1 x 1 variable) of
#'   the observations with the indices `i` for the list of variables `p`.
#' @param n Number of observations.
#' @param epochs,batch Number of passes through the data and size of the mini-batches.
#' @param opt Object returned by [optimizer()].
#' @param schedule Function of the step number returned by [lr_schedule()].
#' @param clip Largest norm of the gradient.
#' @param valid Optional function of the list of matrices that returns a
#'   validation loss; the parameters with the smallest value are returned.
#' @param patience Stop after this number of epochs without improvement of `valid`.
#' @param seed Random seed.
#' @return List with `params` and `history` (one row per epoch).
#' @examples
#' x <- matrix(seq(-1, 1, length.out = 60)); y <- x^2
#' net <- function(p, x) ad_mm(ad_act(ad_mm(x, p$W1) + p$b1, "tanh"), p$W2) + p$b2
#' f <- nn_train(nn_params(W1 = c(1, 8), b1 = c(1, 8), W2 = c(8, 1), b2 = c(1, 1), seed = 1),
#'               function(p, i) ad_mean((net(p, x[i, , drop = FALSE]) - y[i, ])^2), 60, epochs = 100)
#' tail(f$history, 1)
#' @export
nn_train <- function(params, loss, n, epochs = 100, batch = 32, opt = optimizer("adam", 0.01), schedule = NULL, clip = Inf,
                     valid = NULL, patience = Inf, seed = NULL) .with_seed(seed, {
  params <- lapply(params, .val); h <- matrix(NA_real_, epochs, 3, dimnames = list(NULL, c("train", "valid", "grad_norm"))); t <- 0
  best <- list(v = Inf, e = 0, p = params); dec <- !grepl("^b", names(params))
  for (e in seq_len(epochs)) {
    o <- if (batch < n) sample.int(n) else seq_len(n); s <- split(o, ceiling(seq_len(n) / batch)); L <- G <- numeric(length(s))
    for (b in seq_along(s)) { t <- t + 1; g <- ad_grad(function(p) loss(p, s[[b]]), params); L[b] <- attr(g, "value"); G[b] <- sqrt(sum(unlist(g)^2))
      params <- opt$step(params, if (is.finite(clip)) clip_gradient(g, clip) else g, if (is.null(schedule)) opt$lr else schedule(t), dec) }
    h[e, c(1, 3)] <- c(sum(L * lengths(s)) / n, mean(G))
    if (!is.finite(h[e, 1])) { warning("the loss is not finite; use a smaller learning rate or 'clip'"); break }
    if (!is.null(valid)) { h[e, 2] <- valid(params); if (h[e, 2] < best$v) best <- list(v = h[e, 2], e = e, p = params) else if (e - best$e >= patience) break }
  }
  list(params = if (is.null(valid)) params else best$p, history = data.frame(epoch = seq_len(e), h[seq_len(e), , drop = FALSE]), best = if (is.null(valid)) e else best$e)
})

#' Starting values for neural networks
#'
#' @param ... Named dimensions `c(inputs, outputs)`. Names that start with `b`
#'   denote biases, which are set to zero.
#' @param init `"xavier"`, `"he"` or a standard deviation.
#' @param seed Random seed.
#' @return Named list of matrices.
#' @examples
#' str(nn_params(W1 = c(3, 4), b1 = c(1, 4), init = "he", seed = 1))
#' @export
nn_params <- function(..., init = "xavier", seed = NULL) .with_seed(seed, {
  d <- list(...); setNames(lapply(names(d), function(k) if (grepl("^b", k)) matrix(0, d[[k]][1], d[[k]][2]) else
    matrix(rnorm(prod(d[[k]]), sd = .init_sd(init, d[[k]][1], d[[k]][2])), d[[k]][1], d[[k]][2])), names(d))
})
.init_sd <- function(init, din, dout) if (is.numeric(init)) init else switch(init, xavier = sqrt(2 / (din + dout)), he = sqrt(2 / din), zero = 0, stop("unknown 'init'"))
