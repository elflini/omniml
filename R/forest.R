# ---- tree engine for ensembles --------------------------------------------------------
# All trees of an ensemble are grown together, one level at a time. A node is split by the
# criterion sum_k G_k^2 / (H + lambda): with G = sum of w y and H = sum of w this is the
# least squares criterion, with one column per class the Gini criterion, and with gradients
# and second derivatives the criterion of second-order boosting.

.ens_info <- function(x) lapply(x, function(v) {
  if (is.matrix(v)) stop("matrix predictors are not supported")
  if (is.ordered(v)) list(type = "ordered", levels = levels(v)) else
    if (is.factor(v) || is.character(v)) list(type = "factor", levels = levels(factor(v))) else list(type = "numeric") })
# numeric matrix: ordered factors as scores, factors with more than two levels as one indicator per level
.ens_x <- function(x, info) {
  if (anyNA(x)) stop("missing values in the predictors: impute them first, see step_impute()")
  C <- lapply(names(info), function(j) { i <- info[[j]]; v <- x[[j]]
    if (i$type == "numeric") return(matrix(as.numeric(v), ncol = 1, dimnames = list(NULL, j)))
    k <- match(as.character(v), i$levels); if (anyNA(k)) stop("new level of the variable '", j, "'")
    if (i$type == "ordered") return(matrix(as.numeric(k), ncol = 1, dimnames = list(NULL, j)))
    if (length(i$levels) == 2) return(matrix((k == 2) * 1, ncol = 1, dimnames = list(NULL, paste0(j, i$levels[2]))))
    M <- outer(k, seq_along(i$levels), "==") * 1; colnames(M) <- paste0(j, i$levels); M })
  X <- do.call(cbind, C); attr(X, "group") <- rep(names(info), vapply(C, ncol, 0L)); X
}
.ens_data <- function(formula, data) {
  d <- .tree_frame(formula, data); if (anyNA(d$y)) stop("missing values in the outcome")
  if (!length(d$x)) stop("at least one predictor is required")
  info <- .ens_info(d$x); X <- .ens_x(d$x, info); list(y = d$y, X = X, group = attr(X, "group"), info = info, terms = d$terms)
}
.ens_new <- function(object, newdata) {
  mf <- model.frame(object$terms, newdata, na.action = stats::na.pass); .ens_x(mf[names(object$info)], object$info)
}
.is_class <- function(y) !is.numeric(y) || all(y %in% 0:1)

# sorted unique values and ranks of every column
.presort <- function(X) {
  U <- lapply(seq_len(ncol(X)), function(j) sort(unique(X[, j])))
  R <- vapply(seq_along(U), function(j) match(X[, j], U[[j]]), integer(nrow(X))); dim(R) <- dim(X)
  O <- apply(R, 2, order, method = "radix"); dim(O) <- dim(X)
  list(X = X, R = R, O = O, U = unlist(U), off = cumsum(c(0L, lengths(U)))[seq_along(U)])
}

.grow <- function(S, row, tree, G, H, cnt, ntree, mtry = ncol(S$X), max_depth = Inf, min_leaf = 1, lambda = 0,
                  extra = FALSE, allow = NULL, imp = NULL) {
  p <- ncol(S$X); N <- length(row); K <- ncol(G); n <- nrow(S$X)
  # observations arranged by feature and, within a feature, by value; with few candidate variables only the candidates are sorted
  few <- !is.null(allow) || mtry <= p / 2
  if (few) ob <- fj <- rk <- NULL else if (ntree == 1 && !anyDuplicated(row)) { pos <- integer(n); pos[row] <- seq_len(N); ob <- pos[S$O]; fj <- rep(seq_len(p), each = n); if (N < n) { k <- ob > 0L; ob <- ob[k]; fj <- fj[k] } } else {
    ob <- unlist(lapply(seq_len(p), function(j) order(S$R[row, j], method = "radix"))); fj <- rep(seq_len(p), each = N) }
  if (!few) rk <- S$R[cbind(row[ob], fj)]
  a <- tree; nn <- ntree; first <- 1L
  var <- left <- integer(ntree); cut <- gain <- numeric(ntree); depth <- integer(ntree); tr <- seq_len(ntree)
  Gn <- rowsum(G, tree); Hn <- drop(rowsum(H, tree)); Cn <- drop(rowsum(cnt, tree)); d <- 0L
  if (nrow(Gn) != ntree) stop("a tree has no observations")
  In <- if (is.null(imp)) NULL else drop(rowsum(imp, tree))
  while (d < max_depth) {
    A <- nn - first + 1L; if (A < 1L) break
    open <- Cn >= 2 * min_leaf; if (!is.null(In)) open <- open & In - rowSums(Gn^2) / Hn > 1e-9 * pmax(In, 1e-300)
    if (!any(open)) break
    if (mtry < p || !is.null(allow)) {                                       # random candidate variables of every node
      U <- matrix(runif(A * p), p); if (!is.null(allow)) U[!t(allow[tr[first:nn], , drop = FALSE])] <- 2
      o <- order(rep(seq_len(A), each = p), U, method = "radix")[rep(seq_len(p), A) <= mtry]; C <- matrix((o - 1L) %% p + 1L, mtry) }
    if (few) { i <- which(a > 0L); i <- i[open[a[i] - first + 1L]]; la1 <- a[i] - first + 1L; fj1 <- as.vector(C[, la1]); la1 <- rep(la1, each = mtry); ob1 <- rep(i, each = mtry); key <- (la1 - 1L) * p + fj1; rk1 <- S$R[cbind(row[ob1], fj1)]
      o <- order(key, rk1, method = "radix"); ob1 <- ob1[o]; rk1 <- rk1[o]; key <- key[o]; L <- length(ob1) } else {
      la <- a[ob] - first + 1L; k <- la > 0L; k[k] <- open[la[k]]; ob <- ob[k]; fj <- fj[k]; rk <- rk[k]; la <- la[k]; key <- (la - 1L) * p + fj; ob1 <- ob; rk1 <- rk
      if (mtry < p) { M <- matrix(FALSE, p, A); M[o] <- TRUE; k <- M[key]; ob1 <- ob1[k]; rk1 <- rk1[k]; key <- key[k] }
      L <- length(ob1); if (!L) break
      if (A > 1L) { o <- order(key, method = "radix"); ob1 <- ob1[o]; rk1 <- rk1[o]; key <- key[o] } }
    st <- c(TRUE, key[-1L] != key[-L]); gi <- cumsum(st); s0 <- which(st)
    cs <- function(v, at, g) { z <- cumsum(v); z[at] - c(0, z)[s0][g] }
    if (extra) {                                                             # one random cut per node and feature
      e <- c(s0[-1L] - 1L, L); fk <- (key[s0] - 1L) %% p + 1L; lo <- S$U[S$off[fk] + rk1[s0]]; hi <- S$U[S$off[fk] + rk1[e]]
      u <- lo + runif(length(lo)) * (hi - lo); go <- S$U[S$off[fk][gi] + rk1] <= u[gi]; g <- which(lo < hi); if (!length(g)) break
      at <- e[g]; nd <- (key[at] - 1L) %/% p + 1L; vr <- fk[g]; ct <- u[g]
      HL <- cs(H[ob1] * go, at, g); CL <- cs(cnt[ob1] * go, at, g); GL <- vapply(seq_len(K), function(j) cs(G[ob1, j] * go, at, g), numeric(length(at)))
    } else {
      at <- which(!st[-1L] & rk1[-1L] != rk1[-L]); if (!length(at)) break; g <- gi[at]
      nd <- (key[at] - 1L) %/% p + 1L; vr <- (key[at] - 1L) %% p + 1L
      HL <- cs(H[ob1], at, g); CL <- cs(cnt[ob1], at, g); GL <- vapply(seq_len(K), function(j) cs(G[ob1, j], at, g), numeric(length(at)))
    }
    HR <- Hn[nd] - HL; q <- if (K == 1L) { GL <- as.vector(GL); GL^2 / (HL + lambda) + (Gn[nd] - GL)^2 / (HR + lambda) - (Gn[, 1]^2 / (Hn + lambda))[nd] } else {
      GL <- matrix(GL, length(at)); rowSums(GL^2) / (HL + lambda) + rowSums((Gn[nd, , drop = FALSE] - GL)^2) / (HR + lambda) - (rowSums(Gn^2) / (Hn + lambda))[nd] }
    q[CL < min_leaf - 1e-9 | Cn[nd] - CL < min_leaf - 1e-9 | HL + lambda <= 0 | HR + lambda <= 0] <- -Inf
    if (A <= 32L) { e <- cumsum(tabulate(nd, A)); b <- c(0L, e)[seq_len(A)]; o <- unlist(lapply(which(e > b), function(i) b[i] + which.max(q[(b[i] + 1L):e[i]]))) } else {      # candidates are sorted by node
      o <- order(nd, -q, method = "radix"); o <- o[!duplicated(nd[o])] }
    o <- o[q[o] > 1e-12]; if (!length(o)) break
    id <- nd[o] + first - 1L; m <- length(o); v <- vr[o]
    if (extra) ct <- ct[o] else { w1 <- S$U[S$off[v] + rk1[at[o]]]; w2 <- S$U[S$off[v] + rk1[at[o] + 1L]]; ct <- (w1 + w2) / 2; ct <- ifelse(ct >= w2, w1, ct) }
    var[id] <- v; cut[id] <- ct; gain[id] <- q[o]; left[id] <- nn + 2L * seq_len(m) - 1L
    k <- which(a > 0L); s <- var[a[k]] > 0L; a0 <- integer(N); k <- k[s]; b <- a[k]; a0[k] <- left[b] + (S$X[cbind(row[k], var[b])] > cut[b]); fin <- a; a <- a0
    new <- seq.int(nn + 1L, length.out = 2L * m); d <- d + 1L; first <- nn + 1L; nn <- nn + 2L * m
    var[new] <- 0L; left[new] <- 0L; cut[new] <- 0; gain[new] <- 0; depth[new] <- d; tr[new] <- rep(tr[id], each = 2L)
    tot <- function(x) { z <- matrix(0, length(new), ncol(x)); y <- rowsum(x[k, , drop = FALSE], a[k]); z[as.integer(rownames(y)) - first + 1L, ] <- y; z }
    Gn <- tot(G); z <- tot(cbind(H, cnt, if (!is.null(imp)) imp)); Hn <- z[, 1]; Cn <- z[, 2]; if (!is.null(imp)) In <- z[, 3]
  }
  list(root = seq_len(ntree), var = var, cut = cut, left = left, gain = gain, depth = depth, tree = tr)
}

# leaf of every row in the trees with the given roots: rows x trees; or pairs (row, root), optionally with another column j
.leafs <- function(tr, X, root = tr$root, pairs = NULL, j = 0L, xj = NULL) {
  if (is.null(pairs)) { n <- nrow(X); nd <- rep(root, each = n); r <- rep.int(seq_len(n), length(root)) } else { nd <- root; r <- pairs }
  act <- seq_along(nd)
  repeat { v <- tr$var[nd[act]]; k <- v > 0L; if (!all(k)) { act <- act[k]; v <- v[k] }; if (!length(act)) break
    x <- X[cbind(r[act], v)]; if (j > 0L) { s <- v == j; x[s] <- xj[act[s]] }
    b <- nd[act]; nd[act] <- tr$left[b] + (x > tr$cut[b]) }
  if (is.null(pairs)) matrix(nd, nrow(X)) else nd
}
.join <- function(L) { off <- cumsum(c(0L, vapply(L, function(t) length(t$var), 0L))); toff <- cumsum(c(0L, vapply(L, function(t) length(t$root), 0L)))
  f <- function(k) unlist(lapply(L, `[[`, k)); s <- rep(seq_along(L), lengths(lapply(L, `[[`, "var"))); l <- f("left")
  list(root = unlist(lapply(seq_along(L), function(i) L[[i]]$root + off[i])), var = f("var"), cut = f("cut"), left = ifelse(l > 0L, l + off[s], 0L), gain = f("gain"), depth = f("depth"),
       tree = f("tree") + toff[s], value = do.call(rbind, lapply(L, `[[`, "value"))) }

# ---- random forests -------------------------------------------------------------------

#' Random forests
#'
#' Bagged trees with random candidate variables in every node, random cut points
#' (extremely randomised trees), random subspaces and balanced bootstrap samples.
#'
#' The trees are grown without pruning by the Gini criterion (factor, character,
#' logical or 0/1 outcome) or by least squares. Factors with more than two levels are
#' replaced by one indicator per level, ordered factors by their scores.
#' Predictions are averages over the trees; class probabilities are averages of
#' the class proportions of the leaves.
#'
#' With `balance = "bootstrap"` every tree uses the same number of observations of
#' each class (the size of the smallest class); the probabilities then refer to
#' equal class frequencies, see [prior_correct()]. With `balance = "weight"` the
#' observations are weighted by the inverse class frequency.
#'
#' @param formula,data Model formula and data frame without missing values.
#' @param trees Number of trees.
#' @param mtry Number of candidate variables per node; default: square root of the
#'   number of columns (classification) or one third of it (regression).
#' @param min_leaf Smallest number of observations in a leaf (default 1 for
#'   classification, 5 for regression).
#' @param max_depth Largest depth.
#' @param replace Draw the samples with replacement?
#' @param sample_frac Size of the samples relative to the data.
#' @param extra Random cut points?
#' @param subspace Number of variables available to a whole tree.
#' @param balance Treatment of unequal class frequencies.
#' @param seed Random seed.
#' @param object,x A fitted forest.
#' @param newdata Data frame with the predictors; `NULL`: out-of-bag predictions.
#' @param type `"response"` (class or mean), `"prob"`, `"vote"` (proportion of trees
#'   that vote for a class), `"quantile"`, `"trees"` (matrix of the predictions of
#'   the single trees, second class for two classes), `"se"` (standard error of a
#'   regression or of the probability of the second class due to the training
#'   sample, infinitesimal jackknife) or `"weights"` (weights of the training
#'   observations, one row per prediction).
#' @param probs Probabilities of the quantiles.
#' @param digits Number of digits printed.
#' @param ... Not used; graphical parameters.
#' @return Object of class `omniml_forest` with the out-of-bag predictions `oob`
#'   (probabilities or means), the `inbag` counts and `error`, the out-of-bag error after
#'   1, 2, ... trees (error rate or mean squared error).
#' @examples
#' f <- random_forest(Species ~ ., iris, trees = 200, seed = 1); f
#' ensemble_importance(f, "permutation", seed = 1)
#' q <- random_forest(sbp ~ ., sim_bp(300), trees = 200, seed = 1)
#' predict(q, sim_bp(3, seed = 1), "quantile", probs = c(0.1, 0.9))
#' @export
random_forest <- function(formula, data, trees = 500, mtry = NULL, min_leaf = NULL, max_depth = Inf, replace = TRUE,
                          sample_frac = if (replace) 1 else 0.632, extra = FALSE, subspace = NULL,
                          balance = c("none", "bootstrap", "weight"), seed = NULL) .with_seed(seed, {
  balance <- match.arg(balance); d <- .ens_data(formula, data); X <- d$X; n <- nrow(X); p <- ncol(X); cls <- .is_class(d$y)
  if (trees < 1) stop("'trees' must be positive"); if (sample_frac <= 0 || (!replace && sample_frac > 1)) stop("invalid 'sample_frac'")
  if (cls) { y <- .classes(d$y); lev <- levels(y); if (length(lev) < 2) stop("the outcome has only one class"); Y <- outer(as.integer(y), seq_along(lev), "==") * 1 } else { lev <- NULL; Y <- matrix(as.numeric(d$y)); if (balance != "none") stop("'balance' needs a categorical outcome") }
  if (is.null(mtry)) mtry <- if (cls) max(1, floor(sqrt(p))) else max(1, floor(p / 3))
  if (mtry < 1 || mtry > p) stop("'mtry' must lie between 1 and ", p); if (is.null(min_leaf)) min_leaf <- if (cls) 1 else 5
  m <- max(1, round(sample_frac * n)); B <- matrix(0L, n, trees)
  for (b in seq_len(trees)) { i <- if (balance == "bootstrap") { s <- split(seq_len(n), y); unlist(lapply(s, .resample_vec, size = min(lengths(s)), replace = replace), use.names = FALSE) } else sample.int(n, m, replace = replace); B[, b] <- tabulate(i, n) }
  cw <- if (balance == "weight") (n / (length(lev) * colSums(Y)))[as.integer(y)] else rep(1, n)
  allow <- if (!is.null(subspace) && subspace < p) t(vapply(seq_len(trees), function(b) seq_len(p) %in% sample.int(p, subspace), logical(p)))
  if (!is.null(allow)) mtry <- min(mtry, subspace)
  S <- .presort(X); yc <- if (cls) 0 else mean(Y); chunk <- max(1L, min(trees, ceiling(4e6 / (n * p)))); L <- list(); leaf <- matrix(0L, n, trees)
  for (s in seq(1L, trees, by = chunk)) { b <- s:min(trees, s + chunk - 1L); k <- which(B[, b, drop = FALSE] > 0L, arr.ind = TRUE); r <- k[, 1]; t <- k[, 2]; c0 <- B[, b, drop = FALSE][k]; w <- c0 * cw[r]; G <- (Y[r, , drop = FALSE] - yc) * w
    g <- .grow(S, r, t, G, w, c0, length(b), mtry, max_depth, min_leaf, extra = extra, allow = if (!is.null(allow)) allow[b, , drop = FALSE], imp = if (cls) w else (Y[r, 1] - yc)^2 * w)
    lf <- .leafs(g, X); e <- lf[k]; T <- rowsum(cbind(G, w), e); V <- matrix(NA_real_, length(g$var), ncol(Y)); V[as.integer(rownames(T)), ] <- T[, seq_len(ncol(Y))] / T[, ncol(T)] + yc
    g$value <- V; L[[length(L) + 1L]] <- g; leaf[, b] <- lf + sum(vapply(L, function(z) length(z$var), 0L)) - length(g$var) }
  f <- .join(L); out <- list(trees = f, leaf = leaf, inbag = B, y = if (cls) y else as.numeric(d$y), levels = lev, mtry = mtry, min_leaf = min_leaf, n = n, balance = balance, extra = extra,
    X = X, group = d$group, info = d$info, terms = d$terms, formula = formula, weight = cw)
  O <- B == 0L; cnt <- t(apply(O, 1, cumsum)); if (trees == 1) cnt <- t(cnt)
  acc <- lapply(seq_len(ncol(Y)), function(k) { z <- t(apply(matrix(f$value[leaf, k], n) * O, 1, cumsum)); if (trees == 1) z <- t(z); z })
  if (any(O)) { P <- lapply(acc, `/`, cnt); out$oob <- vapply(P, function(z) z[, trees], numeric(n)); has <- cnt > 0
    out$error <- if (cls) { best <- P[[1]]; id <- matrix(1L, n, trees); for (k in seq_along(P)[-1]) { u <- has & P[[k]] > best; u[is.na(u)] <- FALSE; best[u] <- P[[k]][u]; id[u] <- k }; colSums((id != as.integer(y)) * has) / colSums(has) } else colSums(((P[[1]] - Y[, 1])^2)[, , drop = FALSE], na.rm = TRUE) / colSums(has)
    if (cls) { out$oob <- matrix(out$oob, n); colnames(out$oob) <- lev } else out$oob <- as.vector(out$oob) }
  structure(out, class = "omniml_forest")
})

#' @rdname random_forest
#' @export
print.omniml_forest <- function(x, digits = 4, ...) { M <- ncol(x$inbag); lf <- tabulate(x$trees$tree[x$trees$var == 0L], M)
  cat(if (x$extra) "Extremely randomised trees" else "Random forest", ": ", M, " trees, ", if (is.null(x$levels)) "regression" else paste(length(x$levels), "classes"), ", n = ", x$n, ", mtry = ", x$mtry, " of ", ncol(x$X), "\nLeaves per tree: ", signif(mean(lf), 4), " on average\n", sep = "")
  if (!is.null(x$error)) cat("Out-of-bag ", if (is.null(x$levels)) "mean squared error: " else "error rate: ", signif(x$error[M], digits), "\n", sep = ""); invisible(x) }

#' @rdname random_forest
#' @export
plot.omniml_forest <- function(x, ...) { a <- .arg(list(...), list(xlab = .lab("trees"), ylab = .lab("ooberr"), type = "l", lwd = 2, col = .pal[1])); do.call(plot, c(list(seq_along(x$error), x$error), a)); invisible(x) }

#' @rdname random_forest
#' @export
predict.omniml_forest <- function(object, newdata = NULL, type = c("response", "prob", "vote", "quantile", "trees", "se", "weights"), probs = c(0.1, 0.5, 0.9), ...) {
  type <- match.arg(type); lev <- object$levels; f <- object$trees; M <- length(f$root); K <- max(1, length(lev))
  if (is.null(newdata)) { if (is.null(object$oob)) stop("no out-of-bag predictions"); if (!type %in% c("response", "prob", "weights", "quantile")) stop("not available for out-of-bag predictions") }
  if (type %in% c("prob", "vote") && is.null(lev)) stop("probabilities need a categorical outcome")
  if (type %in% c("weights", "quantile")) {
    if (type == "quantile" && !is.null(lev)) stop("quantiles need a numeric outcome")
    LN <- if (is.null(newdata)) object$leaf else .leafs(f, .ens_new(object, newdata)); W <- matrix(0, nrow(LN), object$n); use <- numeric(nrow(LN))
    for (b in seq_len(M)) { w <- object$inbag[, b] * object$weight; i <- w > 0; s <- rowsum(w[i], object$leaf[i, b]); id <- match(LN[, b], as.integer(rownames(s))); ok <- if (is.null(newdata)) object$inbag[, b] == 0 else rep(TRUE, nrow(LN)); use <- use + ok
      E <- outer(LN[ok, b], object$leaf[i, b], "==") / s[id[ok]]; W[ok, i] <- W[ok, i] + sweep(E, 2, w[i], "*") }
    W <- W / use; if (type == "weights") return(W)
    o <- order(object$y); C <- t(apply(W[, o, drop = FALSE], 1, cumsum)); Q <- vapply(probs, function(q) object$y[o][max.col(C >= q - 1e-10, "first")], numeric(nrow(W))); return(matrix(Q, nrow(W), dimnames = list(NULL, paste0("q", probs)))) }
  if (is.null(newdata)) P <- object$oob else {
    X <- .ens_new(object, newdata); n <- nrow(X); step <- max(1L, floor(3e6 / M)); P <- matrix(0, n, K); if (type %in% c("trees", "se")) A <- matrix(0, n, M)
    for (s in seq(1L, n, by = step)) { i <- s:min(n, s + step - 1L); lf <- .leafs(f, X[i, , drop = FALSE])
      if (type %in% c("trees", "se")) A[i, ] <- f$value[lf, K] else if (type == "vote") { v <- max.col(f$value[lf, , drop = FALSE], "first"); P[i, ] <- vapply(seq_len(K), function(k) rowMeans(matrix(v == k, length(i))), numeric(length(i))) } else P[i, ] <- vapply(seq_len(K), function(k) rowMeans(matrix(f$value[lf, k], length(i))), numeric(length(i))) }
    if (type == "trees") return(A)
    if (type == "se") { D <- A - rowMeans(A); N <- object$inbag - rowMeans(object$inbag); V <- rowSums(tcrossprod(D, N)^2) / M^2 - sum(N^2) / M * rowMeans(D^2) / M; return(sqrt(pmax(V, 0))) } }
  if (is.null(lev)) return(as.vector(P)); P <- matrix(P, ncol = K); colnames(P) <- lev
  if (type == "response") factor(lev[max.col(P, "first")], lev) else P
}

#' Variable importance of tree ensembles
#'
#' `"impurity"` is the total decrease of the criterion by the splits of a variable,
#' averaged over the trees and divided by the number of observations. `"permutation"`
#' is the increase of the loss of a tree when the values of the variable are shuffled
#' among its out-of-bag observations, averaged over the trees. `"conditional"` replaces
#' the shuffled values by the linear regression on the other variables plus shuffled
#' residuals, so that the variable keeps its relation to the others.
#'
#' @param fit Object of [random_forest()], [boosting()] (impurity only) or [adaboost()]
#'   (impurity only, weighted with the weights of the classifiers).
#' @param type Type of importance.
#' @param variables Names of the variables; default: all.
#' @param seed Random seed.
#' @return Data frame of class `omniml_perm` with `variable`, `importance` and `sd`,
#'   here the standard error of the average over the trees; use `plot()`.
#' @examples
#' f <- random_forest(event5y ~ ., sim_patients(400, noise = 3), trees = 100, seed = 1)
#' ensemble_importance(f)
#' ensemble_importance(f, "permutation", seed = 1)
#' @export
ensemble_importance <- function(fit, type = c("impurity", "permutation", "conditional"), variables = NULL, seed = NULL) .with_seed(seed, {
  type <- match.arg(type); f <- fit$trees; v <- unique(fit$group); if (is.null(variables)) variables <- v; if (!all(variables %in% v)) stop("unknown variable")
  if (type == "impurity") { M <- length(f$root); k <- f$var > 0L; w <- if (is.null(fit$alpha)) rep(1, M) else fit$alpha / sum(fit$alpha) * M
    I <- matrix(0, M, length(v)); g <- match(fit$group[f$var[k]], v); s <- rowsum(f$gain[k] * w[f$tree[k]], (g - 1) * M + f$tree[k]); I[as.numeric(rownames(s))] <- s; I <- I / fit$n; colnames(I) <- v; I <- I[, variables, drop = FALSE] } else {
    if (!inherits(fit, "omniml_forest")) stop("out-of-bag importance needs a random forest")
    k <- which(fit$inbag == 0L, arr.ind = TRUE); if (!nrow(k)) stop("no out-of-bag observations"); r <- k[, 1]; t <- k[, 2]; root <- f$root[t]; cls <- !is.null(fit$levels); M <- length(f$root)
    loss <- function(lf) if (cls) (max.col(f$value[lf, , drop = FALSE], "first") != as.integer(fit$y)[r]) * 1 else (f$value[lf, 1] - fit$y[r])^2
    base <- loss(fit$leaf[k]); nt <- tabulate(t, M)
    I <- vapply(variables, function(z) { J <- which(fit$group == z); X <- fit$X; o <- order(t, runif(length(t))); src <- r; src[order(t)] <- r[o]
      if (type == "conditional") { O <- X[, -J, drop = FALSE]; if (ncol(O)) for (j in J) { q <- stats::lm.fit(cbind(1, O), X[, j]); X[, j] <- 0; X <- cbind(X, q$fitted.values, q$residuals) } else type <- "permutation" }
      Xp <- if (type == "conditional") X[r, ncol(X) - 2 * length(J) + 2 * seq_along(J) - 1, drop = FALSE] + X[src, ncol(X) - 2 * length(J) + 2 * seq_along(J), drop = FALSE] else X[src, J, drop = FALSE]
      if (length(J) == 1) lf <- .leafs(f, fit$X, root, r, J, Xp[, 1]) else { Z <- fit$X[r, , drop = FALSE]; Z[, J] <- Xp; lf <- .leafs(f, Z, root, seq_along(r)) }
      z <- rowsum(loss(lf) - base, t); z <- z / nt[as.integer(rownames(z))]; c(z, rep(NA, M - length(z))) }, numeric(M)); I <- matrix(I, M, dimnames = list(NULL, variables)) }
  out <- data.frame(variable = variables, importance = colMeans(I, na.rm = TRUE), sd = apply(I, 2, sd, na.rm = TRUE) / sqrt(nrow(I)))
  structure(out[order(-out$importance), ], class = c("omniml_perm", "data.frame"), row.names = seq_along(variables))
})

#' Rotation forest
#'
#' Every tree uses its own rotation of the numeric columns: the variables are divided
#' at random into groups, and the principal components of a random 75% sample of
#' each group are the new axes.
#'
#' @param formula,data Model formula and data frame.
#' @param trees Number of trees.
#' @param group Number of variables per group.
#' @param min_leaf Smallest number of observations in a leaf.
#' @param seed Random seed.
#' @param object A fitted object.
#' @param newdata Data frame with the predictors.
#' @param type `"response"` or `"prob"`.
#' @param ... Not used.
#' @return Object of class `omniml_rotation`.
#' @examples
#' d <- sim_moons(200, 0.3, seed = 1); f <- rotation_forest(y ~ ., d, 50, group = 2, seed = 1)
#' mean(predict(f, d) == d$y)
#' @export
rotation_forest <- function(formula, data, trees = 100, group = 3, min_leaf = 1, seed = NULL) .with_seed(seed, {
  d <- .ens_data(formula, data); if (!.is_class(d$y)) stop("a categorical outcome is required"); y <- .classes(d$y); lev <- levels(y); s <- .center_scale(d$X, TRUE); X <- sweep(sweep(d$X, 2, s$center), 2, s$scale, "/"); n <- nrow(X); p <- ncol(X); Y <- outer(as.integer(y), seq_along(lev), "==") * 1
  fits <- lapply(seq_len(trees), function(b) { g <- split(sample.int(p), ceiling(seq_len(p) / group)); R <- matrix(0, p, p)
    for (j in g) R[j, j] <- eigen(stats::cov(X[sample.int(n, max(2, round(0.75 * n))), j, drop = FALSE]), symmetric = TRUE)$vectors
    Z <- X %*% R; t <- .grow(.presort(Z), seq_len(n), rep(1L, n), Y, rep(1, n), rep(1, n), 1L, min_leaf = min_leaf, imp = rep(1, n)); e <- .leafs(t, Z)[, 1]; V <- matrix(NA_real_, length(t$var), length(lev)); T <- rowsum(Y, e); V[as.integer(rownames(T)), ] <- T / rowSums(T); t$value <- V; list(R = R, tree = t) })
  structure(list(fits = fits, levels = lev, x_scale = s, info = d$info, terms = d$terms, formula = formula), class = "omniml_rotation") })

#' @rdname rotation_forest
#' @export
predict.omniml_rotation <- function(object, newdata, type = c("response", "prob"), ...) { type <- match.arg(type); X <- .ens_new(object, newdata); X <- sweep(sweep(X, 2, object$x_scale$center), 2, object$x_scale$scale, "/")
  P <- Reduce(`+`, lapply(object$fits, function(f) f$tree$value[.leafs(f$tree, X %*% f$R)[, 1], , drop = FALSE])) / length(object$fits); colnames(P) <- object$levels; if (type == "prob") P else factor(object$levels[max.col(P, "first")], object$levels) }

.ens_learner <- function(name, fit, params) ml_learner(name, function(formula, data) list(model = fit(formula, data)), function(object, newdata) { m <- object$model
  if (inherits(m, "omniml_boost") || is.null(m$levels)) predict(m, newdata) else .class_prob(predict(m, newdata, "prob"), m$levels) }, params = params)

#' @rdname random_forest
#' @export
learner_forest <- function(trees = 500, ...) { a <- list(...); .ens_learner(if (isTRUE(a$extra)) "extra trees" else "random forest", function(f, d) do.call(random_forest, c(list(f, d, trees = trees), a)), c(list(trees = trees), a[setdiff(names(a), c("seed", "extra"))])) }
