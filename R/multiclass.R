# ---- discriminant analysis -------------------------------------------------------

.classes <- function(y) {
  if (is.numeric(y) && !all(y %in% 0:1)) stop("the outcome must be categorical")
  if (is.logical(y)) y <- as.integer(y)
  droplevels(factor(y))
}
# two classes: probability of the second class; otherwise a matrix
.class_prob <- function(P, lev) {
  colnames(P) <- lev; rownames(P) <- NULL
  if (length(lev) == 2) unname(P[, 2]) else P
}
.softmax <- function(M) { E <- exp(M - M[cbind(seq_len(nrow(M)), max.col(M, "first"))]); E / rowSums(E) }

#' Linear and quadratic discriminant analysis
#'
#' Gaussian class densities with a common (`"lda"`) or class-specific (`"qda"`)
#' covariance matrix. `shrink` replaces a covariance matrix S by
#' `(1 - shrink) * S + shrink * mean(diag(S)) * I`.
#'
#' @param formula,data Model formula and data frame.
#' @param type `"lda"` or `"qda"`.
#' @param prior Class probabilities in the order of the levels; default: class
#'   frequencies of the data.
#' @param shrink Shrinkage intensity in \[0, 1\].
#' @param object A fitted model.
#' @param newdata Data frame with the predictors.
#' @param what `"prob"` (posterior probabilities), `"class"`, `"score"` (linear
#'   or quadratic discriminant scores) or `"axes"` (discriminant variables, LDA).
#' @param ... Not used.
#' @return Object of class `omniml_da` with `means`, `prior`, `cov` and, for LDA,
#'   the `coefficients` of the linear scores, the discriminant `axes` (scaled so
#'   that the within-class variance is one) and the between-class `share` of
#'   each axis.
#' @examples
#' f <- discriminant(Species ~ ., iris)
#' f
#' head(predict(f, iris, "prob"), 3)
#' @export
discriminant <- function(formula, data, type = c("lda", "qda"), prior = NULL, shrink = 0) {
  type <- match.arg(type); d <- .xy(formula, data); X <- d$X; y <- .classes(d$y)
  lev <- levels(y); K <- length(lev); n <- nrow(X); p <- ncol(X); nk <- as.vector(table(y))
  if (K < 2) stop("at least two classes are required")
  if (shrink < 0 || shrink > 1) stop("'shrink' must lie in [0, 1]")
  if (is.null(prior)) prior <- nk / n
  if (length(prior) != K || any(prior <= 0) || abs(sum(prior) - 1) > 1e-8)
    stop("'prior' must contain one positive probability per class, summing to one")
  M <- rowsum(X, y) / nk; rownames(M) <- lev
  R <- X - M[as.integer(y), , drop = FALSE]
  shr <- function(S) (1 - shrink) * S + shrink * mean(diag(S)) * diag(p)
  cov <- if (type == "lda") shr(crossprod(R) / (n - K)) else {
    if (any(nk < 2)) stop("every class needs at least two observations")
    lapply(split(seq_len(n), y), function(i) shr(crossprod(R[i, , drop = FALSE]) / (length(i) - 1)))
  }
  inv <- function(S) tryCatch(chol2inv(chol(S)), error = function(e)
    stop("singular covariance matrix: remove predictors or use 'shrink' > 0", call. = FALSE))
  out <- list(type = type, means = M, prior = setNames(prior, lev), cov = cov, shrink = shrink,
              levels = lev, n = setNames(nk, lev), terms = d$terms, xlev = d$xlev)
  if (type == "lda") {
    Si <- inv(cov); A <- M %*% Si
    out$coefficients <- cbind("(Intercept)" = log(prior) - rowSums(A * M) / 2, A)
    colnames(out$coefficients) <- c("(Intercept)", colnames(X))
    m <- colSums(M * prior); C <- chol(cov)                        # S_W = C'C
    B <- sweep(M, 2, m) * sqrt(prior); sv <- svd(B %*% solve(C)); r <- min(K - 1, p)
    out$axes <- solve(C, sv$v[, seq_len(r), drop = FALSE])
    dimnames(out$axes) <- list(colnames(X), paste0("LD", seq_len(r)))
    out$share <- setNames(sv$d[seq_len(r)]^2 / sum(sv$d[seq_len(r)]^2), colnames(out$axes))
    out$center <- m
  } else {
    out$inv <- lapply(cov, inv); out$logdet <- vapply(cov, function(S) 2 * sum(log(diag(chol(S)))), 0)
  }
  structure(out, class = "omniml_da")
}

#' @rdname discriminant
#' @export
predict.omniml_da <- function(object, newdata, what = c("prob", "class", "score", "axes"), ...) {
  what <- match.arg(what); X <- .newx(object, newdata)
  if (what == "axes") {
    if (object$type != "lda") stop("discriminant axes are available for LDA only")
    return(sweep(X, 2, object$center) %*% object$axes)
  }
  S <- if (object$type == "lda") tcrossprod(cbind(1, X), object$coefficients) else
    vapply(seq_along(object$levels), function(k) {
      Z <- sweep(X, 2, object$means[k, ])
      log(object$prior[k]) - object$logdet[k] / 2 - rowSums((Z %*% object$inv[[k]]) * Z) / 2
    }, numeric(nrow(X)))
  S <- matrix(S, ncol = length(object$levels), dimnames = list(NULL, object$levels))
  switch(what, score = S, prob = .softmax(S),
         class = factor(object$levels[max.col(S, "first")], object$levels))
}

#' @export
print.omniml_da <- function(x, digits = 3, ...) {
  cat(toupper(x$type), ", ", length(x$levels), " classes", if (x$shrink > 0) paste0(", shrinkage ", x$shrink),
      "\n", sep = "")
  print(round(cbind(n = x$n, prior = x$prior, x$means), digits))
  if (x$type == "lda") {
    cat("\nDiscriminant axes (between-class share ", paste(round(x$share, digits), collapse = ", "), ")\n", sep = "")
    print(round(x$axes, digits))
  }
  invisible(x)
}

.da_learner <- function(type, prior, shrink) ml_learner(toupper(type),
  function(formula, data) discriminant(formula, data, type, prior, shrink),
  function(object, newdata) .class_prob(predict(object, newdata, "prob"), object$levels),
  params = if (shrink > 0) list(shrink = shrink) else list())

#' Learners for classification with two or more classes
#'
#' With two classes the learners predict the probability of the second class;
#' with more classes they predict a matrix with one column per class, which is
#' understood by [cv_evaluate()], [tune()] and [nested_cv()].
#'
#' `learner_ovr()` fits one binary learner per class and rescales the
#' probabilities to sum to one. `learner_ovo()` fits one binary learner per pair
#' of classes and averages the pairwise probabilities.
#'
#' @param prior,shrink See [discriminant()].
#' @param lambda Ridge penalty: the criterion is the mean cross-entropy plus
#'   `lambda` times the sum of the squared coefficients of the standardised
#'   predictors over all classes.
#' @param learner A binary learner, for example [learner_logistic()].
#' @return An `omniml_learner`.
#' @examples
#' rs <- rs_cv(iris, 5, strata = "Species", seed = 1)
#' cv_evaluate(learner_lda(), Species ~ ., iris, rs, c("mlogloss", "error_rate"))
#' cv_evaluate(learner_ovr(learner_ridge(0.01, "binomial")), Species ~ ., iris, rs,
#'             c("mlogloss", "error_rate"))
#' @name multiclass_learners
NULL

#' @rdname multiclass_learners
#' @export
learner_lda <- function(prior = NULL, shrink = 0) .da_learner("lda", prior, shrink)

#' @rdname multiclass_learners
#' @export
learner_qda <- function(prior = NULL, shrink = 0) .da_learner("qda", prior, shrink)

#' @rdname multiclass_learners
#' @export
learner_softmax <- function(lambda = 0) ml_learner("softmax regression",
  function(formula, data) {
    d <- .xy(formula, data); y <- .classes(d$y); s <- .center_scale(d$X)
    B <- .softmax_fit(s$Z, y, lambda)$B
    c(list(coef = B, center = s$center, scale = s$scale, levels = levels(y)), d[c("terms", "xlev")])
  },
  function(object, newdata) {
    Z <- sweep(sweep(.newx(object, newdata), 2, object$center), 2, object$scale, "/")
    .class_prob(.softmax(tcrossprod(cbind(1, Z), object$coef)), object$levels)
  }, params = list(lambda = lambda))

# K x (p + 1) coefficients with sum-to-zero columns. The extra penalty (sum_k b_kj)^2 fixes the
# arbitrary shift of the softmax parametrisation and does not change the fitted probabilities.
.softmax_fit <- function(X, y, lambda = 0, tol = 1e-9, maxit = 100) {
  n <- nrow(X); K <- nlevels(y); Z <- cbind("(Intercept)" = 1, X); q <- ncol(Z)
  Y <- outer(as.integer(y), seq_len(K), "==") * 1
  pen <- diag(rep(c(0, rep(2 * lambda, q - 1)), K), K * q) + kronecker(matrix(1, K, K), diag(q))
  obj <- function(B) {
    E <- tcrossprod(Z, B); m <- E[cbind(seq_len(n), max.col(E, "first"))]
    mean(m + log(rowSums(exp(E - m))) - rowSums(E * Y)) + 0.5 * sum(as.vector(t(B)) * (pen %*% as.vector(t(B))))
  }
  B <- matrix(0, K, q); B[, 1] <- log(colMeans(Y)) - mean(log(colMeans(Y))); o <- obj(B); ok <- FALSE
  for (it in seq_len(maxit)) {
    P <- .softmax(tcrossprod(Z, B)); g <- as.vector(crossprod(Z, P - Y)) / n + drop(pen %*% as.vector(t(B)))
    H <- pen
    for (k in seq_len(K)) for (l in k:K) {
      v <- P[, k] * ((k == l) - P[, l]); A <- crossprod(Z * v, Z) / n
      a <- (k - 1) * q + seq_len(q); b <- (l - 1) * q + seq_len(q)
      H[a, b] <- H[a, b] + A; if (k != l) H[b, a] <- H[b, a] + t(A)
    }
    step <- tryCatch(solve(H, g), error = function(e) NULL); if (is.null(step)) break
    D <- matrix(step, K, q, byrow = TRUE); s <- 1
    repeat { nB <- B - s * D; no <- obj(nB); if (no <= o + 1e-12 || s < 1e-5) break; s <- s / 2 }
    B <- nB; o <- no
    if (max(abs(s * D)) < tol) { ok <- TRUE; break }
  }
  if (!ok) warning("softmax regression did not converge; the classes may be separable, use 'lambda' > 0")
  dimnames(B) <- list(levels(y), colnames(Z))
  list(B = B, P = .softmax(tcrossprod(Z, B)), Z = Z, converged = ok)
}

#' Multinomial and ordinal logistic regression
#'
#' `multinom_reg()` fits the baseline-category logit model by Newton's method.
#' `ordinal_reg()` fits the proportional odds model
#' `logit P(Y <= k) = alpha_k - x'beta`.
#'
#' @param formula,data Model formula and data frame. For `ordinal_reg()` the
#'   order of the factor levels is the order of the outcome.
#' @param reference Reference class; default: the first level.
#' @param object A fitted model.
#' @param conf Confidence level.
#' @param newdata Data frame with the predictors.
#' @param ... Not used.
#' @return Objects of class `omniml_multinom` or `omniml_ordinal` with the
#'   coefficients, their covariance matrix `vcov` and `loglik`. `summary()`
#'   returns a table with odds ratios and `predict()` a matrix of class
#'   probabilities.
#' @examples
#' f <- multinom_reg(Species ~ Sepal.Width + Petal.Length, iris[-c(1:20), ])
#' g <- ordinal_reg(factor(cyl) ~ disp, mtcars[mtcars$disp < 400, ])
#' @export
multinom_reg <- function(formula, data, reference = NULL) {
  d <- .xy(formula, .complete(formula, data)$data); y <- .classes(d$y); lev <- levels(y)
  if (is.null(reference)) reference <- lev[1]
  if (!reference %in% lev) stop("'reference' is not a class of the outcome")
  s <- .center_scale(d$X); f <- .softmax_fit(s$Z, y)
  B <- f$B; B[, -1] <- sweep(B[, -1, drop = FALSE], 2, s$scale, "/")
  B[, 1] <- B[, 1] - drop(B[, -1, drop = FALSE] %*% s$center)
  B <- sweep(B, 2, B[reference, ])[setdiff(lev, reference), , drop = FALSE]
  Z <- cbind(1, d$X); q <- ncol(Z); J <- nrow(B); P <- f$P[, match(rownames(B), lev), drop = FALSE]
  I <- matrix(0, J * q, J * q)
  for (k in seq_len(J)) for (l in seq_len(J))
    I[(k - 1) * q + seq_len(q), (l - 1) * q + seq_len(q)] <-
      crossprod(Z * (P[, k] * ((k == l) - P[, l])), Z)
  structure(list(coefficients = B, vcov = tryCatch(solve(I), error = function(e) I * NA),
    loglik = sum(log(f$P[cbind(seq_along(y), as.integer(y))])), reference = reference, levels = lev,
    n = length(y), converged = f$converged, terms = d$terms, xlev = d$xlev), class = "omniml_multinom")
}

#' @rdname multinom_reg
#' @export
predict.omniml_multinom <- function(object, newdata, ...) {
  E <- tcrossprod(.newX(object, newdata), object$coefficients)
  A <- matrix(0, nrow(E), length(object$levels), dimnames = list(NULL, object$levels))
  A[, rownames(object$coefficients)] <- E
  .softmax(A)
}

.or_table <- function(b, V, conf) {
  s <- sqrt(diag(V)); q <- qnorm(1 - (1 - conf) / 2)
  cbind(estimate = b, se = s, OR = exp(b), OR_lower = exp(b - q * s), OR_upper = exp(b + q * s),
        p.value = 2 * pnorm(-abs(b / s)))
}

#' @rdname multinom_reg
#' @export
summary.omniml_multinom <- function(object, conf = 0.95, ...) {
  B <- object$coefficients
  t <- .or_table(as.vector(t(B)), object$vcov, conf)
  rownames(t) <- paste(rep(rownames(B), each = ncol(B)), rep(colnames(B), nrow(B)), sep = ": ")
  t
}

#' @export
print.omniml_multinom <- function(x, digits = 3, ...) {
  cat("Multinomial logistic regression, reference class ", x$reference, ", n = ", x$n,
      ", log-likelihood ", round(x$loglik, 2), "\n", sep = "")
  print(round(x$coefficients, digits)); invisible(x)
}

#' @rdname multinom_reg
#' @export
ordinal_reg <- function(formula, data) {
  d <- .xy(formula, .complete(formula, data)$data); y <- .classes(d$y); K <- nlevels(y)
  if (K < 3) stop("at least three ordered classes are required")
  s <- .center_scale(d$X); Z <- s$Z; p <- ncol(Z); k <- as.integer(y)
  up <- function(th) c(-Inf, th[1], th[1] + cumsum(exp(th[2:(K - 1)])), Inf)
  nll <- function(par) {
    a <- up(par[seq_len(K - 1)]); e <- drop(Z %*% par[-seq_len(K - 1)])
    -sum(log(pmax(plogis(a[k + 1] - e) - plogis(a[k] - e), 1e-300)))
  }
  gr <- function(par) {
    th <- par[seq_len(K - 1)]; a <- up(th); e <- drop(Z %*% par[-seq_len(K - 1)])
    u <- a[k + 1] - e; l <- a[k] - e; pr <- pmax(plogis(u) - plogis(l), 1e-300)
    fu <- plogis(u) * plogis(-u) / pr; fl <- plogis(l) * plogis(-l) / pr
    fu[!is.finite(u)] <- 0; fl[!is.finite(l)] <- 0
    ga <- vapply(seq_len(K - 1), function(j) sum(fu[k == j]) - sum(fl[k == j + 1]), 0)
    jac <- c(sum(ga), if (K > 2) vapply(2:(K - 1), function(j) exp(th[j]) * sum(ga[j:(K - 1)]), 0))
    -c(jac, drop(crossprod(Z, fl - fu)))
  }
  c0 <- qlogis(head(cumsum(table(y)) / length(y), -1))
  o <- stats::optim(c(c0[1], log(diff(c0)), rep(0, p)), nll, gr, method = "BFGS",
                    control = list(reltol = 1e-14, maxit = 1000))
  a <- up(o$par[seq_len(K - 1)])[2:K]; b <- o$par[-seq_len(K - 1)]
  # back to the original units, then the observed information in (alpha, beta)
  b <- b / s$scale; a <- a + sum(b * s$center); X <- d$X
  full <- c(a, b); sc <- c(rep(1, K - 1), 1 / s$scale)
  H <- matrix(0, length(full), length(full)); e <- drop(X %*% b); aa <- c(-Inf, a, Inf)
  u <- aa[k + 1] - e; l <- aa[k] - e; pr <- plogis(u) - plogis(l)
  f <- function(v) { r <- plogis(v) * plogis(-v); r[!is.finite(v)] <- 0; r }
  g <- function(v) { r <- f(v) * (plogis(-v) - plogis(v)); r[!is.finite(v)] <- 0; r }
  Du <- cbind(outer(k, seq_len(K - 1), "==") * 1, -X); Dl <- cbind(outer(k - 1, seq_len(K - 1), "==") * 1, -X)
  S <- (Du * f(u) - Dl * f(l)) / pr
  H <- crossprod(S) - crossprod(Du * (g(u) / pr), Du) + crossprod(Dl * (g(l) / pr), Dl)
  nm <- c(paste(head(levels(y), -1), levels(y)[-1], sep = "|"), colnames(X)); dimnames(H) <- list(nm, nm)
  structure(list(alpha = setNames(a, nm[seq_len(K - 1)]), coefficients = setNames(b, colnames(X)),
    vcov = solve(H), loglik = -o$value, levels = levels(y), n = length(y),
    converged = o$convergence == 0, terms = d$terms, xlev = d$xlev), class = "omniml_ordinal")
}

#' @rdname multinom_reg
#' @export
predict.omniml_ordinal <- function(object, newdata, ...) {
  e <- drop(.newx(object, newdata) %*% object$coefficients)
  C <- cbind(0, matrix(vapply(object$alpha, function(a) plogis(a - e), numeric(length(e))), length(e)), 1); P <- C[, -1, drop = FALSE] - C[, -ncol(C), drop = FALSE]
  colnames(P) <- object$levels
  P
}

#' @rdname multinom_reg
#' @export
summary.omniml_ordinal <- function(object, conf = 0.95, ...) {
  i <- names(object$coefficients)
  .or_table(object$coefficients, object$vcov[i, i, drop = FALSE], conf)
}

#' @export
print.omniml_ordinal <- function(x, digits = 3, ...) {
  cat("Proportional odds model, n = ", x$n, ", log-likelihood ", round(x$loglik, 2), "\n", sep = "")
  print(round(x$alpha, digits)); print(round(x$coefficients, digits)); invisible(x)
}

#' @rdname multiclass_learners
#' @export
learner_ordinal <- function() ml_learner("proportional odds",
  function(formula, data) ordinal_reg(formula, data),
  function(object, newdata) .class_prob(predict(object, newdata), object$levels))

.binary_data <- function(formula, data, y01) {
  tt <- terms(formula, data = data); v <- attr(tt, "term.labels")
  data[[".y"]] <- y01
  list(formula = reformulate(v, ".y"), data = data)
}

#' @rdname multiclass_learners
#' @export
learner_ovr <- function(learner) ml_learner(paste0("one-vs-rest [", .learner_label(learner), "]"),
  function(formula, data) {
    y <- .classes(.outcome(formula, data))
    list(levels = levels(y), fits = lapply(levels(y), function(k) {
      b <- .binary_data(formula, data, as.integer(y == k)); ml_fit(learner, b$formula, b$data) }))
  },
  function(object, newdata) {
    P <- vapply(object$fits, predict, numeric(nrow(newdata)), newdata = newdata)
    P <- matrix(P, nrow(newdata)); s <- rowSums(P); s[s == 0] <- 1
    .class_prob(P / s, object$levels)
  })

#' @rdname multiclass_learners
#' @export
learner_ovo <- function(learner) ml_learner(paste0("one-vs-one [", .learner_label(learner), "]"),
  function(formula, data) {
    y <- .classes(.outcome(formula, data)); pr <- utils::combn(nlevels(y), 2)
    list(levels = levels(y), pairs = pr, fits = lapply(seq_len(ncol(pr)), function(j) {
      i <- as.integer(y) %in% pr[, j]
      b <- .binary_data(formula, data[i, , drop = FALSE], as.integer(as.integer(y)[i] == pr[2, j]))
      ml_fit(learner, b$formula, b$data) }))
  },
  function(object, newdata) {
    K <- length(object$levels); P <- matrix(0, nrow(newdata), K)
    for (j in seq_along(object$fits)) {
      p <- predict(object$fits[[j]], newdata); a <- object$pairs[, j]
      P[, a[1]] <- P[, a[1]] + 1 - p; P[, a[2]] <- P[, a[2]] + p
    }
    .class_prob(2 * P / (K * (K - 1)), object$levels)
  })

#' Decision regions of a classifier with two predictors
#'
#' Colours the plane by the predicted class. For two classes, contour lines of
#' the predicted probability are added.
#'
#' @param fit An object returned by [ml_fit()] whose formula has two numeric predictors.
#' @param data Data frame whose observations are drawn.
#' @param levels Probabilities of the contour lines (two classes).
#' @param grid Number of grid points per axis.
#' @param legend Draw a legend of the classes?
#' @param ... Graphical parameters.
#' @return The grid with the predicted classes, invisibly.
#' @examples
#' plot_regions(ml_fit(learner_qda(), Species ~ Sepal.Width + Petal.Length, iris), iris)
#' @export
plot_regions <- function(fit, data, levels = 0.5, grid = 200, legend = TRUE, ...) {
  if (!inherits(fit, "omniml_fit")) stop("'fit' must be created by ml_fit()")
  v <- all.vars(fit$formula[[3]]); if (identical(v, ".")) v <- setdiff(names(data), all.vars(fit$formula[[2]]))
  if (length(v) != 2 || !all(vapply(data[v], is.numeric, NA))) stop("two numeric predictors are required")
  y <- factor(.outcome(fit$formula, data)); r <- lapply(data[v], function(x) extendrange(x, f = 0.04))
  gx <- lapply(r, function(z) seq(z[1], z[2], length.out = grid))
  g <- expand.grid(gx); P <- predict(fit, g); two <- !is.matrix(P)
  k <- if (two) 1L + (P >= 0.5) else match(colnames(P), base::levels(y))[max.col(P, "first")]
  bg <- vapply(.pal[seq_len(nlevels(y))], function(z) grDevices::adjustcolor(z, 0.18), "")
  a <- .arg(list(...), list(xlab = v[1], ylab = v[2]))
  do.call(graphics::image, c(list(gx[[1]], gx[[2]], matrix(k, grid), col = bg, useRaster = TRUE,
                                  zlim = c(1, nlevels(y))), a))
  graphics::points(data[[v[1]]], data[[v[2]]], pch = c(1, 16, 17, 15, 3, 4)[y], col = .pal[y], cex = 0.7)
  if (two) graphics::contour(gx[[1]], gx[[2]], matrix(P, grid), levels = levels, add = TRUE,
                             lty = ifelse(levels == 0.5, 1, 2), lwd = ifelse(levels == 0.5, 2, 1))
  graphics::box()
  if (legend) graphics::legend("topright", base::levels(y), pch = c(1, 16, 17, 15, 3, 4)[seq_len(nlevels(y))],
                               col = .pal[seq_len(nlevels(y))], bg = "white", cex = 0.8)
  invisible(cbind(g, class = base::levels(y)[k]))
}
