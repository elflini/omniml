# ---- AdaBoost -------------------------------------------------------------------------

#' AdaBoost
#'
#' Discrete AdaBoost with classification trees; for more than two classes the
#' SAMME algorithm.
#'
#' For two classes the weight of a classifier is `log((1 - e) / e) / 2` and the
#' score is positive for the second class. For K > 2 classes the weight is
#' `log((1 - e) / e) + log(K - 1)` and the score is the matrix of the weighted votes. The
#' algorithm stops when the weighted error reaches `1 - 1 / K` or zero.
#'
#' @param formula,data Model formula and data frame.
#' @param rounds Number of classifiers.
#' @param depth Depth of the trees; 1: stumps.
#' @param min_leaf Smallest number of observations in a leaf.
#' @param weights Optional initial observation weights.
#' @param object,x A fitted object.
#' @param newdata Data frame with the predictors.
#' @param type `"response"` (class), `"score"`, `"margin"` (normalised score of two classes
#'   in \[-1, 1\]; for more classes the votes divided by their sum), `"prob"` (probabilities
#'   implied by the exponential loss) or `"staged"` (matrix of the scores of two
#'   classes, or of the predicted classes, after 1, 2, ... rounds).
#' @param rounds_used Number of classifiers used for the prediction.
#' @param ... Not used.
#' @return Object of class `omniml_adaboost` with `alpha`, the weighted errors `error`,
#'   the normalising constants `Z`, the training error `train` after every round
#'   and the matrix `weights` of the observation weights used in every round.
#' @examples
#' d <- sim_moons(200, 0.25, seed = 1); f <- adaboost(y ~ ., d, 50); f
#' table(predict(f, d), d$y)
#' @export
adaboost <- function(formula, data, rounds = 100, depth = 1, min_leaf = 1, weights = NULL) {
  d <- .ens_data(formula, data); if (!.is_class(d$y)) stop("a categorical outcome is required"); y <- .classes(d$y); lev <- levels(y); K <- length(lev); if (K < 2) stop("the outcome has only one class")
  X <- d$X; n <- nrow(X); S <- .presort(X); Y <- outer(as.integer(y), seq_len(K), "==") * 1; w <- if (is.null(weights)) rep(1 / n, n) else weights / sum(weights); if (length(w) != n || any(w < 0)) stop("invalid 'weights'")
  L <- list(); al <- er <- Z <- numeric(0); W <- matrix(0, n, rounds); V <- matrix(0, n, K); tr <- numeric(0)
  for (m in seq_len(rounds)) { W[, m] <- w; k <- which(w > 0); g <- .grow(S, k, rep(1L, length(k)), Y[k, , drop = FALSE] * w[k], w[k], rep(1, length(k)), 1L, max_depth = depth, min_leaf = min_leaf, imp = w[k])
    e <- .leafs(g, X)[, 1]; T <- rowsum(Y * w, e); id <- integer(length(g$var)); id[as.integer(rownames(T))] <- max.col(T, "first"); h <- id[e]; miss <- h != as.integer(y); err <- sum(w[miss])
    if (err >= 1 - 1 / K - 1e-12) { if (m == 1) warning("the first classifier is not better than chance"); break }
    a <- log((1 - max(err, 1e-10)) / max(err, 1e-10)) + log(K - 1); g$value <- matrix(id); L[[m]] <- g; al[m] <- if (K == 2) a / 2 else a; er[m] <- err
    u <- w * exp(if (K == 2) ifelse(miss, a, -a) / 2 else a * miss); Z[m] <- sum(u); w <- u / Z[m]; V[cbind(seq_len(n), h)] <- V[cbind(seq_len(n), h)] + al[m]; tr[m] <- mean(max.col(V, "first") != as.integer(y)); if (err < 1e-10) break }
  if (!length(L)) stop("no classifier is better than chance"); M <- length(L)
  structure(list(trees = .join(L), alpha = al, error = er, Z = Z, train = tr, weights = W[, seq_len(M), drop = FALSE], levels = lev, n = 1, y = y, group = d$group, info = d$info, terms = d$terms, formula = formula, depth = depth, nobs = n), class = "omniml_adaboost")
}

#' @rdname adaboost
#' @export
predict.omniml_adaboost <- function(object, newdata, type = c("response", "score", "margin", "prob", "staged"), rounds_used = length(object$alpha), ...) {
  type <- match.arg(type); X <- .ens_new(object, newdata); n <- nrow(X); M <- min(rounds_used, length(object$alpha)); K <- length(object$levels); a <- object$alpha[seq_len(M)]
  H <- matrix(object$trees$value[.leafs(object$trees, X, object$trees$root[seq_len(M)]), 1], n)
  if (K == 2) { P <- t(t(2 * H - 3) * a); if (type == "staged") { P <- t(apply(P, 1, cumsum)); return(if (M == 1) t(P) else P) }; F <- rowSums(P)
    return(switch(type, score = F, margin = F / sum(a), prob = { p <- plogis(2 * F); matrix(c(1 - p, p), n, dimnames = list(NULL, object$levels)) }, response = factor(object$levels[1 + (F > 0)], object$levels))) }
  V <- matrix(0, n, K, dimnames = list(NULL, object$levels)); if (type == "staged") C <- matrix("", n, M); for (m in seq_len(M)) { i <- cbind(seq_len(n), H[, m]); V[i] <- V[i] + a[m]; if (type == "staged") C[, m] <- object$levels[max.col(V, "first")] }
  switch(type, staged = C, score = V, margin = V / sum(a), prob = .softmax(V), response = factor(object$levels[max.col(V, "first")], object$levels))
}

#' @rdname adaboost
#' @export
print.omniml_adaboost <- function(x, ...) { cat("AdaBoost", if (length(x$levels) > 2) " (SAMME)", ": ", length(x$alpha), " trees of depth ", x$depth, ", ", length(x$levels), " classes, n = ", x$nobs, "\nTraining error: ", signif(x$train[length(x$train)], 3), "\n", sep = ""); invisible(x) }

# ---- gradient boosting ----------------------------------------------------------------

# remove, from the bottom up, splits of two leaves whose gain does not exceed gamma
.prune_gamma <- function(g, gamma) { for (d in rev(seq_len(max(g$depth)))) { k <- which(g$var > 0L & g$depth == d - 1L); k <- k[g$var[g$left[k]] == 0L & g$var[g$left[k] + 1L] == 0L & g$gain[k] / 2 <= gamma]; g$var[k] <- 0L; g$left[k] <- 0L; g$gain[k] <- 0 }; g }
.boost_loss <- function(loss, tau, huber) {
  sg <- function(y, F, idx, num, den) { z <- rowsum(cbind(num, den), idx); z[, 1] / pmax(z[, 2], 1e-12) }
  by <- function(v, idx, f) vapply(split(v, idx), f, 0)
  switch(loss,
    squared = list(init = mean, link = identity, loss = function(y, F) (y - F)^2 / 2, grad = function(y, F) y - F, hess = function(y, F) rep(1, length(y)), leaf = function(y, F, r, i) sg(y, F, i, r, rep(1, length(r)))),
    logistic = list(init = function(y) qlogis(min(max(mean(y), 1e-6), 1 - 1e-6)), link = plogis, loss = function(y, F) pmax(F, 0) + log1p(exp(-abs(F))) - y * F, grad = function(y, F) y - plogis(F), hess = function(y, F) { p <- plogis(F); p * (1 - p) }, leaf = function(y, F, r, i) { p <- y - r; sg(y, F, i, r, p * (1 - p)) }),
    exponential = list(init = function(y) qlogis(min(max(mean(y), 1e-6), 1 - 1e-6)) / 2, link = function(F) plogis(2 * F), loss = function(y, F) exp(-(2 * y - 1) * F), grad = function(y, F) { s <- 2 * y - 1; s * exp(-s * F) }, hess = function(y, F) exp(-(2 * y - 1) * F), leaf = function(y, F, r, i) sg(y, F, i, r, abs(r))),
    poisson = list(init = function(y) log(mean(y)), link = exp, loss = function(y, F) exp(F) - y * F, grad = function(y, F) y - exp(F), hess = function(y, F) exp(F), leaf = function(y, F, r, i) { z <- rowsum(cbind(y, exp(F)), i); log(pmax(z[, 1], 1e-3) / z[, 2]) }),
    absolute = list(init = median, link = identity, loss = function(y, F) abs(y - F), grad = function(y, F) sign(y - F), hess = NULL, leaf = function(y, F, r, i) by(y - F, i, median)),
    quantile = list(init = function(y) unname(quantile(y, tau, type = 1)), link = identity, loss = function(y, F) (y - F) * (tau - (y < F)), grad = function(y, F) tau - (y < F), hess = NULL, leaf = function(y, F, r, i) by(y - F, i, function(v) unname(quantile(v, tau, type = 1)))),
    huber = list(init = median, link = identity, delta = function(y, F) unname(quantile(abs(y - F), huber)), loss = function(y, F, d = unname(quantile(abs(y - F), huber))) { a <- abs(y - F); ifelse(a <= d, a^2 / 2, d * (a - d / 2)) },
      grad = function(y, F) { u <- y - F; d <- quantile(abs(u), huber); pmin(pmax(u, -d), d) }, hess = NULL, leaf = function(y, F, r, i) { u <- y - F; d <- max(abs(r)); by(u, i, function(v) { m <- median(v); m + mean(sign(v - m) * pmin(d, abs(v - m))) }) }))
}

#' Gradient boosting with trees
#'
#' Additive model of regression trees that are fitted one after the other to the
#' negative gradient of a loss function.
#'
#' `method = "gradient"` fits every tree by least squares to the negative gradient and
#' then minimises the loss in every leaf (one Newton step for the logistic,
#' exponential and multinomial loss). `method = "newton"` uses the second-order criterion
#' with the penalty `gamma * leaves + lambda / 2 * sum(leaf value^2)`; the trees are grown
#' to the given depth and splits with a gain below `gamma` are then removed from the bottom up.
#'
#' With `valid`, the loss on the validation data is recorded, the number of trees
#' with the smallest loss is used for predictions, and the algorithm stops when the
#' loss has not improved for `patience` trees.
#'
#' @param formula,data Model formula and data frame.
#' @param trees Number of trees (per class for more than two classes).
#' @param depth Depth of the trees.
#' @param rate Learning rate.
#' @param loss `"auto"` (squared error for a numeric outcome, logistic loss for 0/1 or two
#'   classes, multinomial loss for more classes), `"squared"`, `"absolute"`, `"huber"`,
#'   `"quantile"`, `"poisson"`, `"logistic"` or `"exponential"`.
#' @param method `"gradient"` or `"newton"`.
#' @param subsample,colsample Proportion of the observations and of the variables that
#'   is drawn (without replacement) for every tree.
#' @param min_leaf Smallest number of observations in a leaf.
#' @param lambda,gamma Penalties of the second-order method.
#' @param valid Validation data: a data frame or the proportion of `data` that is set aside.
#' @param patience Number of trees without improvement before stopping.
#' @param tau Quantile of the quantile loss.
#' @param huber Quantile of the absolute residuals at which the Huber loss becomes linear.
#' @param seed Random seed.
#' @param object,x A fitted object.
#' @param newdata Data frame with the predictors.
#' @param type `"response"` (mean, probability of the second class, or matrix of the
#'   class probabilities), `"link"`, `"class"` or `"staged"` (matrix of the link after
#'   1, 2, ... trees; not for more than two classes).
#' @param trees_used Number of trees used for the prediction.
#' @param ... Not used; graphical parameters.
#' @return Object of class `omniml_boost` with `history` (training and validation loss after every
#'   tree) and `best`, the number of trees used for predictions.
#' @examples
#' d <- sim_patients(600, noise = 5, seed = 1)
#' f <- boosting(event5y ~ ., d, trees = 200, depth = 2, valid = 0.3, seed = 1); f
#' plot(f)
#' ensemble_importance(f)
#' @export
boosting <- function(formula, data, trees = 200, depth = 3, rate = 0.1, loss = "auto", method = c("gradient", "newton"), subsample = 1, colsample = 1,
                     min_leaf = 10, lambda = if (method == "newton") 1 else 0, gamma = 0, valid = NULL, patience = Inf, tau = 0.5, huber = 0.9, seed = NULL) .with_seed(seed, {
  method <- match.arg(method); if (rate <= 0) stop("'rate' must be positive"); if (min(subsample, colsample) <= 0 || max(subsample, colsample) > 1) stop("'subsample' and 'colsample' must lie in (0, 1]")
  d <- .ens_data(formula, data); X <- d$X; lev <- NULL
  if (loss == "auto") loss <- if (!.is_class(d$y)) "squared" else if (nlevels(.classes(d$y)) > 2) "softmax" else "logistic"
  if (loss %in% c("logistic", "exponential", "softmax")) { f <- .classes(d$y); lev <- levels(f); if (length(lev) < 2) stop("the outcome has only one class"); if (loss != "softmax" && length(lev) > 2) stop("this loss needs two classes") }
  code <- function(y) if (is.null(lev)) as.numeric(y) else if (loss == "softmax") match(as.character(y), lev) else (as.character(if (is.logical(y)) as.integer(y) else y) == lev[2]) * 1
  y <- code(d$y); if (loss == "poisson" && any(y < 0)) stop("negative counts"); Xv <- yv <- NULL
  if (is.data.frame(valid)) { v <- .tree_frame(formula, valid); Xv <- .ens_x(v$x, d$info); yv <- code(v$y) } else if (!is.null(valid)) { if (valid <= 0 || valid >= 1) stop("'valid' must be a proportion or a data frame")
    i <- if (is.null(lev)) sample.int(nrow(X), round(valid * nrow(X))) else unlist(lapply(split(seq_along(y), y), function(s) .resample_vec(s, round(valid * length(s))))); Xv <- X[i, , drop = FALSE]; yv <- y[i]; X <- X[-i, , drop = FALSE]; y <- y[-i] }
  n <- nrow(X); p <- ncol(X); S <- .presort(X); multi <- loss == "softmax"; K <- if (multi) length(lev) else 1L; B <- if (multi) NULL else .boost_loss(loss, tau, huber)
  if (!multi && method == "newton" && is.null(B$hess)) stop("the second-order method needs a loss with second derivatives")
  Y <- if (multi) outer(y, seq_len(K), "==") * 1; f0 <- if (multi) log(colMeans(Y)) else B$init(y); F <- matrix(f0, n, K, byrow = TRUE); Fv <- if (!is.null(Xv)) matrix(f0, nrow(Xv), K, byrow = TRUE)
  risk <- function(y, F) if (multi) { m <- F[cbind(seq_along(y), max.col(F, "first"))]; mean(m + log(rowSums(exp(F - m))) - F[cbind(seq_along(y), y)]) } else mean(B$loss(y, F[, 1]))
  H <- matrix(NA_real_, trees, 2); L <- list(); best <- c(Inf, 0)
  for (m in seq_len(trees)) {
    s <- if (subsample < 1) sort(sample.int(n, max(2 * min_leaf, round(subsample * n)))) else seq_len(n); allow <- if (colsample < 1) matrix(seq_len(p) %in% sample.int(p, max(1, round(colsample * p))), K, p, byrow = TRUE)
    if (multi) { P <- .softmax(F); r <- as.vector((Y - P)[s, ]); h <- as.vector((P * (1 - P))[s, ]) } else { r <- B$grad(y[s], F[s, 1]); h <- if (method == "newton") B$hess(y[s], F[s, 1]) }
    row <- rep(s, K); tr <- rep(seq_len(K), each = length(s)); one <- rep(1, length(row))
    g <- if (method == "newton") .grow(S, row, tr, matrix(r), h, one, K, max_depth = depth, min_leaf = min_leaf, lambda = lambda, allow = allow, mtry = if (is.null(allow)) p else sum(allow[1, ])) else
      .grow(S, row, tr, matrix(r), one, one, K, max_depth = depth, min_leaf = min_leaf, allow = allow, mtry = if (is.null(allow)) p else sum(allow[1, ]), imp = r^2)
    if (gamma > 0) g <- .prune_gamma(g, gamma)
    lf <- .leafs(g, X); e <- if (multi) as.vector(lf[s, ]) else lf[s, 1]
    v <- if (method == "newton") { z <- rowsum(cbind(r, h), e); setNames(z[, 1] / (z[, 2] + lambda), rownames(z)) } else if (multi) { a <- abs(r); z <- rowsum(cbind(r, a * (1 - a)), e); setNames((K - 1) / K * z[, 1] / pmax(z[, 2], 1e-12), rownames(z)) } else { z <- B$leaf(y[s], F[s, 1], r, e); if (is.null(names(z))) names(z) <- sort(unique(e)); z }
    g$value <- matrix(0, length(g$var), 1); g$value[as.integer(names(v)), 1] <- rate * v; L[[m]] <- g; F <- F + matrix(g$value[lf, 1], n); H[m, 1] <- risk(y, F)
    if (!is.null(Xv)) { Fv <- Fv + matrix(g$value[.leafs(g, Xv), 1], nrow(Xv)); H[m, 2] <- risk(yv, Fv); if (H[m, 2] < best[1]) best <- c(H[m, 2], m) else if (m - best[2] >= patience) break } }
  M <- length(L)
  structure(list(trees = .join(L), init = f0, loss = loss, link = if (multi) .softmax else B$link, levels = lev, K = K, history = data.frame(trees = seq_len(M), train = H[seq_len(M), 1], valid = H[seq_len(M), 2]), best = if (is.null(Xv)) M else best[2], rate = rate, depth = depth, method = method, n = n, group = d$group, info = d$info, terms = d$terms, formula = formula), class = "omniml_boost")
})

#' @rdname boosting
#' @export
predict.omniml_boost <- function(object, newdata, type = c("response", "link", "class", "staged"), trees_used = object$best, ...) {
  type <- match.arg(type); X <- .ens_new(object, newdata); n <- nrow(X); K <- object$K; if (trees_used < 0 || trees_used > nrow(object$history)) stop("invalid 'trees_used'"); if (type == "staged") { if (K > 1) stop("not available for more than two classes"); trees_used <- nrow(object$history) }
  F <- matrix(object$init, n, K, byrow = TRUE); r <- object$trees$root[seq_len(trees_used * K)]
  if (type == "staged") { P <- matrix(object$trees$value[.leafs(object$trees, X, r), 1], n); P <- t(apply(P, 1, cumsum)); return(object$init + if (trees_used == 1) t(P) else P) }
  step <- max(1L, floor(3e6 / max(1, length(r)))); if (length(r)) for (s in seq(1L, n, by = step)) { i <- s:min(n, s + step - 1L); V <- matrix(object$trees$value[.leafs(object$trees, X[i, , drop = FALSE], r), 1], length(i)); for (k in seq_len(K)) F[i, k] <- F[i, k] + rowSums(V[, seq.int(k, length(r), by = K), drop = FALSE]) }
  if (K > 1) { colnames(F) <- object$levels; return(switch(type, link = F, response = .softmax(F), class = factor(object$levels[max.col(F, "first")], object$levels))) }
  switch(type, link = F[, 1], response = object$link(F[, 1]), class = { if (is.null(object$levels)) stop("classes need a categorical outcome"); factor(object$levels[1 + (F[, 1] > 0)], object$levels) })
}

#' @rdname boosting
#' @export
print.omniml_boost <- function(x, ...) { h <- x$history; cat("Gradient boosting (", x$loss, " loss, ", x$method, "): ", nrow(h), " trees of depth ", x$depth, ", learning rate ", x$rate, "\nLoss: training ", signif(h$train[max(x$best, 1)], 4), if (!all(is.na(h$valid))) paste0(", validation ", signif(h$valid[x$best], 4), " with ", x$best, " trees"), "\n", sep = ""); invisible(x) }

#' @rdname boosting
#' @export
plot.omniml_boost <- function(x, ...) { h <- x$history; v <- !all(is.na(h$valid)); a <- .arg(list(...), list(xlab = .lab("trees"), ylab = .lab("loss"), ylim = range(h$train, h$valid, na.rm = TRUE)))
  do.call(plot, c(list(h$trees, h$train, type = "l", lwd = 2, lty = 2, col = .pal[2]), a)); if (v) { lines(h$trees, h$valid, lwd = 2, col = .pal[1]); abline(v = x$best, lty = 3) }
  legend("bottomleft", c(.lab("train"), if (v) .lab("valid")), lty = c(2, if (v) 1), lwd = 2, col = c(.pal[2], if (v) .pal[1]), bg = "white", box.col = NA, inset = 0.01); invisible(x) }

#' @rdname boosting
#' @export
learner_boost <- function(trees = 200, depth = 3, rate = 0.1, ...) { a <- list(...); .ens_learner("gradient boosting", function(f, d) do.call(boosting, c(list(f, d, trees = trees, depth = depth, rate = rate), a)), c(list(trees = trees, depth = depth, rate = rate), a[intersect(names(a), c("method", "subsample", "lambda", "loss"))])) }

#' @rdname adaboost
#' @export
learner_adaboost <- function(rounds = 100, depth = 1) .ens_learner("AdaBoost", function(f, d) adaboost(f, d, rounds, depth), list(rounds = rounds, depth = depth))
