# ---- reverse-mode automatic differentiation -------------------------------------------

.tape <- new.env(parent = emptyenv()); .tape$id <- 0; .tape$pass <- 0

.ad_new <- function(value, parents = list(), back = NULL) {
  .tape$id <- .tape$id + 1
  e <- new.env(parent = emptyenv()); e$value <- value; e$id <- .tape$id; e$parents <- parents; e$back <- back; e$grad <- NULL
  class(e) <- "ad"; e
}
.is_ad <- function(x) inherits(x, "ad")
.val <- function(x) if (.is_ad(x)) x$value else if (is.matrix(x)) x else if (length(x) == 1) matrix(x, 1, 1) else as.matrix(x)
.as_ad <- function(x) if (.is_ad(x)) x else .ad_new(.val(x))

#' Automatic differentiation of matrix computations
#'
#' A small reverse-mode system in base R. `ad_var()` marks a matrix as a
#' variable. Every later operation stores its value and its local derivative on
#' a graph, and `ad_backward()` applies the chain rule from the (1 x 1) result
#' back to the variables.
#'
#' Supported are `+`, `-`, `*`, `/` and `^` (constant exponent) with
#' broadcasting of scalars, single rows and single columns; `exp()`, `log()`,
#' `sqrt()`, `abs()` and `tanh()`; `t()` and indexing `x[i, j]`; and the
#' functions below. Constants can be mixed with variables.
#'
#' @param x,a,b Variables or matrices.
#' @param y Result with one element.
#' @param margin 1 for row sums, 2 for column sums, `NULL` for the total.
#' @param name Name of an activation function, see [activation()].
#' @param logits Matrix of scores (one row per observation), or for `ad_bce()`
#'   one column.
#' @param target Class numbers or a matrix of class probabilities; for
#'   `ad_bce()` values in \[0, 1\].
#' @param index Integer vector of positions in `x`; 0 stands for the value zero.
#' @param dim Dimension of the result.
#' @param q Probability of keeping a unit.
#' @param type `"layer"` normalises every row, `"batch"` every column.
#' @param eps Small constant in the denominator.
#' @param fn Function of a list of variables that returns a 1 x 1 variable.
#' @param params List of matrices.
#' @param numeric Compute central differences instead of the chain rule?
#' @param h Step size of the central differences.
#' @param ... Variables or matrices to combine.
#' @return A variable (class `ad`) with the elements `value` and, after
#'   `ad_backward()`, `grad`. `ad_grad()` returns the list of gradients with
#'   the attribute `value`; `grad_check()` the relative error between the
#'   gradients of the chain rule and of central differences.
#' @examples
#' w <- ad_var(matrix(c(1, -2), 2)); X <- matrix(c(1, 2, 3, 4), 2)
#' loss <- ad_mean((ad_mm(X, w) - c(1, 0))^2)
#' ad_backward(loss)
#' w$grad
#' f <- function(p) ad_mean(ad_act(ad_mm(X, p$W), "tanh")^2)
#' grad_check(f, list(W = matrix(rnorm(6), 2)))
#' @export
ad_var <- function(x) .ad_new(.val(if (.is_ad(x)) x$value else x))

.unb <- function(g, d) {                                   # undo broadcasting
  if (identical(dim(g), d)) return(g)
  if (d[1] == 1 && nrow(g) > 1) g <- matrix(colSums(g), 1)
  if (d[2] == 1 && ncol(g) > 1) g <- matrix(rowSums(g), ncol = 1)
  g
}
.expand <- function(x, d) {
  if (identical(dim(x), d)) return(x)
  r <- dim(x); if (!all(r == d | r == 1)) stop("dimensions do not agree: ", paste(r, collapse = " x "), " and ", paste(d, collapse = " x "))
  if (r[1] == 1 && r[2] == 1) matrix(x[1], d[1], d[2]) else if (r[1] == 1) matrix(x, d[1], d[2], byrow = TRUE) else matrix(x, d[1], d[2])
}

#' @export
Ops.ad <- function(e1, e2) {
  op <- .Generic
  if (missing(e2)) { if (op == "-") return(.ad_new(-e1$value, list(e1), function(g) list(-g))) ; return(e1) }
  if (op == "^") { if (.is_ad(e2)) stop("the exponent must be constant"); a <- e1$value
    return(.ad_new(a^e2, list(e1), function(g) list(g * e2 * a^(e2 - 1)))) }
  a <- .val(e1); b <- .val(e2); da <- dim(a); db <- dim(b); d <- pmax(da, db); A <- .expand(a, d); B <- .expand(b, d)
  v <- switch(op, `+` = A + B, `-` = A - B, `*` = A * B, `/` = A / B, stop("operator not supported: ", op))
  .ad_new(v, list(.as_ad(e1), .as_ad(e2)), switch(op,
    `+` = function(g) list(.unb(g, da), .unb(g, db)), `-` = function(g) list(.unb(g, da), .unb(-g, db)),
    `*` = function(g) list(.unb(g * B, da), .unb(g * A, db)), `/` = function(g) list(.unb(g / B, da), .unb(-g * A / B^2, db))))
}

#' @export
Math.ad <- function(x, ...) {
  a <- x$value; v <- switch(.Generic, exp = exp(a), log = log(a), sqrt = sqrt(a), abs = abs(a), tanh = tanh(a), stop("function not supported: ", .Generic))
  .ad_new(v, list(x), switch(.Generic, exp = function(g) list(g * v), log = function(g) list(g / a), sqrt = function(g) list(g / (2 * v)),
    abs = function(g) list(g * sign(a)), tanh = function(g) list(g * (1 - v^2))))
}
#' @export
dim.ad <- function(x) dim(x$value)
#' @export
t.ad <- function(x) .ad_new(t(x$value), list(x), function(g) list(t(g)))
#' @export
`[.ad` <- function(x, i, j, drop = FALSE) {                              # always a matrix
  if (missing(i)) i <- seq_len(nrow(x$value)); if (missing(j)) j <- seq_len(ncol(x$value)); d <- dim(x$value)
  i <- seq_len(d[1])[i]; j <- seq_len(d[2])[j]; dup <- anyDuplicated(i) || anyDuplicated(j)
  .ad_new(x$value[i, j, drop = FALSE], list(x), function(g) { G <- matrix(0, d[1], d[2])
    if (!dup) G[i, j] <- g else { k <- as.vector(outer(i, (j - 1) * d[1], "+")); s <- rowsum(as.vector(g), k); G[as.integer(rownames(s))] <- s }
    list(G) })
}
#' @export
print.ad <- function(x, ...) { cat("<ad ", paste(dim(x$value), collapse = " x "), ">\n", sep = ""); print(x$value, ...); invisible(x) }

#' @rdname ad_var
#' @export
ad_mm <- function(a, b) {
  A <- .val(a); B <- .val(b); fa <- .is_ad(a); fb <- .is_ad(b); v <- A %*% B
  if (fa && fb) .ad_new(v, list(a, b), function(g) list(tcrossprod(g, B), crossprod(A, g))) else
    if (fa) .ad_new(v, list(a), function(g) list(tcrossprod(g, B))) else .ad_new(v, list(.as_ad(b)), function(g) list(crossprod(A, g)))
}

#' @rdname ad_var
#' @export
ad_act <- function(x, name = "relu") { x <- .as_ad(x); z <- x$value; v <- activation(z, name)
  .ad_new(v, list(x), function(g) list(g * activation(z, name, deriv = TRUE))) }

#' @rdname ad_var
#' @export
ad_sum <- function(x, margin = NULL) { x <- .as_ad(x); d <- dim(x$value)
  if (is.null(margin)) return(.ad_new(matrix(sum(x$value), 1, 1), list(x), function(g) list(matrix(g[1], d[1], d[2]))))
  if (margin == 1) .ad_new(matrix(rowSums(x$value), ncol = 1), list(x), function(g) list(matrix(g, d[1], d[2]))) else
    .ad_new(matrix(colSums(x$value), 1), list(x), function(g) list(matrix(g, d[1], d[2], byrow = TRUE))) }

#' @rdname ad_var
#' @export
ad_mean <- function(x, margin = NULL) ad_sum(x, margin) / (if (is.null(margin)) length(.val(x)) else dim(.val(x))[3 - margin])

#' @rdname ad_var
#' @export
ad_softmax <- function(x) { x <- .as_ad(x); P <- .softmax(x$value)
  .ad_new(P, list(x), function(g) list(P * (g - rowSums(g * P)))) }

#' @rdname ad_var
#' @export
ad_ce <- function(logits, target) { x <- .as_ad(logits); Z <- x$value; n <- nrow(Z)
  Y <- if (is.matrix(target)) target else outer(as.integer(target), seq_len(ncol(Z)), "==") * 1
  m <- Z[cbind(seq_len(n), max.col(Z, "first"))]; P <- .softmax(Z); L <- m + log(rowSums(exp(Z - m)))
  .ad_new(matrix(sum(rowSums(Y) * L - rowSums(Y * Z)) / n, 1, 1), list(x), function(g) list(g[1] * (rowSums(Y) * P - Y) / n)) }

#' @rdname ad_var
#' @export
ad_bce <- function(logits, target) { x <- .as_ad(logits); z <- x$value; y <- matrix(target, nrow(z), ncol(z)); n <- length(z)
  .ad_new(matrix(mean(pmax(z, 0) - y * z + log1p(exp(-abs(z)))), 1, 1), list(x), function(g) list(g[1] * (plogis(z) - y) / n)) }

#' @rdname ad_var
#' @export
ad_cbind <- function(...) { p <- lapply(list(...), .as_ad); k <- vapply(p, function(z) ncol(z$value), 1L); e <- cumsum(k); s <- e - k + 1
  .ad_new(do.call(cbind, lapply(p, `[[`, "value")), p, function(g) lapply(seq_along(p), function(i) g[, s[i]:e[i], drop = FALSE])) }

#' @rdname ad_var
#' @export
ad_rbind <- function(...) { p <- lapply(list(...), .as_ad); k <- vapply(p, function(z) nrow(z$value), 1L); e <- cumsum(k); s <- e - k + 1
  .ad_new(do.call(rbind, lapply(p, `[[`, "value")), p, function(g) lapply(seq_along(p), function(i) g[s[i]:e[i], , drop = FALSE])) }

#' @rdname ad_var
#' @export
ad_gather <- function(x, index, dim) { x <- .as_ad(x); d <- base::dim(x$value); pos <- index > 0; k <- index[pos]
  v <- numeric(length(index)); v[pos] <- x$value[k]
  .ad_new(matrix(v, dim[1], dim[2]), list(x), function(g) {               # scatter-add by a cumulative trick
    o <- order(k); s <- cumsum(as.vector(g)[pos][o]); ko <- k[o]; last <- c(ko[-1] != ko[-length(ko)], TRUE)
    G <- matrix(0, d[1], d[2]); G[ko[last]] <- diff(c(0, s[last])); list(G) }) }

#' @rdname ad_var
#' @export
ad_rowmax <- function(x) { x <- .as_ad(x); n <- nrow(x$value); k <- cbind(seq_len(n), max.col(x$value, "first")); d <- dim(x$value)
  .ad_new(matrix(x$value[k], ncol = 1), list(x), function(g) { G <- matrix(0, d[1], d[2]); G[k] <- g; list(G) }) }

#' @rdname ad_var
#' @export
ad_dropout <- function(x, q = 0.5) { d <- dim(.val(x)); x * matrix(stats::rbinom(prod(d), 1, q) / q, d[1], d[2]) }

#' @rdname ad_var
#' @export
ad_norm <- function(x, type = c("layer", "batch"), eps = 1e-5) { type <- match.arg(type); m <- if (type == "layer") 1 else 2
  z <- x - ad_mean(x, m); z / sqrt(ad_mean(z^2, m) + eps) }

#' @rdname ad_var
#' @export
ad_backward <- function(y) {
  if (!.is_ad(y) || length(y$value) != 1) stop("'y' must be a variable with one element")
  .tape$pass <- .tape$pass + 1; pass <- .tape$pass; nodes <- list(); stack <- list(y)
  while (length(stack)) { e <- stack[[length(stack)]]; stack[[length(stack)]] <- NULL
    if (!identical(e$pass, pass)) { e$pass <- pass; e$grad <- NULL; nodes[[length(nodes) + 1]] <- e; stack <- c(stack, e$parents) } }
  y$grad <- matrix(1, 1, 1)
  for (e in nodes[order(-vapply(nodes, function(z) z$id, 0))]) if (length(e$parents) && !is.null(e$grad)) {
    g <- e$back(e$grad)
    for (i in seq_along(g)) { p <- e$parents[[i]]; p$grad <- if (is.null(p$grad)) g[[i]] else p$grad + g[[i]] }
  }
  invisible(y)
}

#' @rdname ad_var
#' @export
ad_grad <- function(fn, params, numeric = FALSE, h = 1e-5) {
  if (numeric) {
    f <- function(p) { v <- fn(lapply(p, ad_var)); if (.is_ad(v)) v$value[1] else v[1] }
    G <- lapply(seq_along(params), function(k) { g <- params[[k]] * 0
      for (i in seq_along(g)) { u <- d <- params; u[[k]][i] <- u[[k]][i] + h; d[[k]][i] <- d[[k]][i] - h; g[i] <- (f(u) - f(d)) / (2 * h) }; g })
    return(structure(setNames(G, names(params)), value = f(params)))
  }
  v <- lapply(params, ad_var); y <- fn(v); ad_backward(y)
  G <- lapply(v, function(z) if (is.null(z$grad)) z$value * 0 else z$grad)
  structure(G, value = y$value[1])
}

#' @rdname ad_var
#' @export
grad_check <- function(fn, params, h = 1e-5) {
  params <- lapply(params, .val); a <- unlist(ad_grad(fn, params)); b <- unlist(ad_grad(fn, params, numeric = TRUE, h = h)); n <- function(z) sqrt(sum(z^2))
  n(a - b) / (n(a) + n(b) + 1e-12)
}

#' Activation functions and their derivatives
#'
#' @param z Numeric vector or matrix.
#' @param name `"identity"`, `"step"`, `"sigmoid"`, `"tanh"`, `"relu"`,
#'   `"leaky_relu"` (slope 0.01), `"elu"`, `"softplus"` or `"gelu"`.
#' @param deriv Return the derivative?
#' @return Object of the same shape as `z`. At zero the derivative of the
#'   rectified linear unit is set to 0.
#' @examples
#' activation(-2:2, "gelu")
#' activation(-2:2, "sigmoid", deriv = TRUE)
#' @export
activation <- function(z, name, deriv = FALSE) {
  if (!deriv) return(switch(name, identity = z, step = (z >= 0) * 1, sigmoid = plogis(z), tanh = tanh(z), relu = z * (z > 0),
    leaky_relu = z * ifelse(z > 0, 1, 0.01), elu = ifelse(z > 0, z, expm1(pmin(z, 0))), softplus = pmax(z, 0) + log1p(exp(-abs(z))),
    gelu = z * pnorm(z), stop("unknown activation: ", name)))
  switch(name, identity = z * 0 + 1, step = z * 0, sigmoid = plogis(z) * plogis(-z), tanh = 1 - tanh(z)^2, relu = (z > 0) * 1,
    leaky_relu = ifelse(z > 0, 1, 0.01), elu = ifelse(z > 0, 1, exp(pmin(z, 0))), softplus = plogis(z), gelu = pnorm(z) + z * stats::dnorm(z),
    stop("unknown activation: ", name))
}
