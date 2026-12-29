# ---- data for trees ----------------------------------------------------------------

.tree_frame <- function(formula, data) {
  mf <- model.frame(formula, data, na.action = stats::na.pass); tt <- terms(mf)
  if (any(attr(tt, "order") > 1)) stop("interaction terms are not needed: trees find interactions themselves")
  y <- model.response(mf); x <- mf[gsub("^`|`$", "", attr(tt, "term.labels"))]
  list(y = y, x = x, terms = delete.response(tt))
}

# predictors as a numeric matrix of values or codes
.tree_x <- function(x, info = NULL) {
  if (is.null(info)) info <- lapply(x, function(v) {
    if (is.matrix(v)) stop("matrix predictors are not supported")
    if (is.ordered(v)) list(type = "ordered", levels = levels(v)) else
      if (is.factor(v) || is.character(v)) list(type = "factor", levels = levels(factor(v))) else
        list(type = "numeric")
  })
  X <- vapply(names(info), function(j) if (info[[j]]$type == "numeric") as.numeric(x[[j]]) else
    as.numeric(match(as.character(x[[j]]), info[[j]]$levels)), numeric(nrow(x)))
  X <- matrix(X, nrow(x), length(info), dimnames = list(NULL, names(info)))
  X[is.nan(X)] <- NA
  list(X = X, info = info)
}
.tree_newx <- function(tree, newdata)
  .tree_x(model.frame(tree$terms, newdata, na.action = stats::na.pass), tree$info)$X

# ---- impurity ------------------------------------------------------------------------

.xlx <- function(x) ifelse(x > 0, x * log(x), 0)

#' Node impurity and the gain of a partition
#'
#' @param y Outcome: a factor (or 0/1 values) for the classification criteria,
#'   numeric for `"mse"` and `"mae"`.
#' @param group Vector that assigns every observation to a child node; any
#'   number of children is allowed.
#' @param criterion `"gini"`, `"entropy"` (natural logarithm), `"error"`,
#'   `"mse"` or `"mae"`.
#' @param x Numeric predictor.
#' @param minbucket Smallest number of observations in a child node.
#' @param ... Graphical parameters.
#' @return `impurity()` returns one number; `split_gain()` the impurity of the
#'   parent and of the children, the gain, the split information and the gain
#'   ratio; `split_search()` a data frame with one row per candidate cut point.
#' @examples
#' impurity(iris$Species, "gini")
#' split_gain(iris$Species, iris$Petal.Width > 0.8)
#' s <- split_search(iris$Species, iris$Petal.Length)
#' s[which.max(s$gain), ]
#' plot(s)
#' @export
impurity <- function(y, criterion = c("gini", "entropy", "error", "mse", "mae")) {
  criterion <- match.arg(criterion)
  if (criterion == "mse") return(mean((y - mean(y))^2))
  if (criterion == "mae") return(mean(abs(y - median(y))))
  p <- as.vector(table(y)) / length(y)
  switch(criterion, gini = 1 - sum(p^2), entropy = -sum(.xlx(p)), error = 1 - max(p))
}

#' @rdname impurity
#' @export
split_gain <- function(y, group, criterion = c("gini", "entropy", "error", "mse", "mae")) {
  criterion <- match.arg(criterion); g <- factor(group)
  if (length(g) != length(y) || anyNA(g) || anyNA(y)) stop("'y' and 'group' need the same length and no missing values")
  q <- as.vector(table(g)) / length(y)
  ch <- sum(q * vapply(split(y, g), impurity, 0, criterion = criterion)); pa <- impurity(y, criterion)
  si <- -sum(.xlx(q))
  c(parent = pa, children = ch, gain = pa - ch, split_info = si, gain_ratio = if (si > 0) (pa - ch) / si else NA)
}

#' @rdname impurity
#' @export
split_search <- function(y, x, criterion = NULL, minbucket = 1) {
  if (is.null(criterion)) criterion <- if (is.numeric(y) && !all(y %in% 0:1)) "mse" else "gini"
  ok <- !is.na(x) & !is.na(y); y <- y[ok]; x <- x[ok]
  v <- .tree_y(y, criterion); u <- list(X = matrix(x), Y = v$Y, w = rep(1, length(x)), crit = criterion, yw = v$yw)
  o <- order(x); z <- .scan(u, matrix(o), minbucket, all = TRUE)
  n <- length(x); i <- which(z$ok)
  out <- data.frame(cut = (x[o][i] + x[o][i + 1]) / 2, n_left = i, n_right = n - i, gain = z$gain[i] / n)
  q <- i / n; out$gain_ratio <- out$gain / -(.xlx(q) + .xlx(1 - q))
  structure(out, class = c("omniml_split_search", "data.frame"), criterion = criterion)
}

#' @rdname impurity
#' @export
plot.omniml_split_search <- function(x, ...) {
  a <- .arg(list(...), list(type = "l", lwd = 2, col = .pal[1], xlab = .lab("cut"), ylab = .lab("gain")))
  do.call(plot, c(list(x$cut, x$gain), a)); k <- which.max(x$gain)
  abline(v = x$cut[k], lty = 2); points(x$cut[k], x$gain[k], pch = 16, col = .pal[2])
  invisible(x)
}

# outcome as a matrix: indicators of the classes or numeric columns
.tree_y <- function(y, criterion, y_weight = NULL) {
  if (criterion %in% c("gini", "entropy", "error")) {
    f <- if (is.factor(y)) droplevels(y) else factor(y)
    if (nlevels(f) < 2) stop("the outcome has only one class")
    return(list(Y = outer(as.integer(f), seq_len(nlevels(f)), "==") * 1, levels = levels(f), yw = rep(1, nlevels(f))))
  }
  Y <- as.matrix(y); storage.mode(Y) <- "double"
  if (is.null(y_weight)) y_weight <- rep(1, ncol(Y))
  if (length(y_weight) != ncol(Y) || any(y_weight < 0)) stop("'y_weight' needs one non-negative value per outcome")
  list(Y = Y, levels = NULL, yw = y_weight)
}

# gain (sum scale) for candidates with left weights WL and left sums SL (candidates x outcomes)
.gain <- function(crit, WL, SL, Wt, St, yw) {
  WR <- Wt - WL; St <- rep(St, each = length(WL)); SR <- St - SL
  if (crit == "mse" || crit == "gini") {
    D <- SL - St * (WL / Wt)                                     # centred sums
    return(drop((D^2) %*% yw) * (1 / WL + 1 / WR))
  }
  if (crit == "entropy") {
    P <- matrix(St, length(WL))[1, ]
    return(rowSums(.xlx(SL)) + rowSums(.xlx(SR)) - .xlx(WL) - .xlx(WR) - sum(.xlx(P)) + .xlx(Wt))
  }
  mx <- function(M) M[cbind(seq_len(nrow(M)), max.col(M, "first"))]
  mx(SL) + mx(SR) - max(matrix(St, length(WL))[1, ])
}
.absdev <- function(y) sum(abs(y - median(y)))
.absdev_prefix <- function(y) vapply(seq_along(y), function(i) .absdev(y[seq_len(i)]), 0)

# scan all cut points of the columns 'cols'; O holds row numbers sorted within each column
.scan <- function(u, O, minbucket, cols = seq_len(ncol(O)), all = FALSE, extra = NULL) {
  n <- nrow(O); k <- ncol(O); o <- as.vector(O); N <- nrow(u$X)
  xs <- u$X[o + rep((cols - 1) * N, each = n)]
  pos <- rep(seq_len(n), k); ok <- pos >= minbucket & pos <= n - minbucket
  ok[-length(ok)] <- ok[-length(ok)] & xs[-length(xs)] < xs[-1] | FALSE
  ok[pos == n] <- FALSE
  if (!any(ok)) return(if (all) list(gain = numeric(length(o)), ok = ok))
  if (u$crit == "mae") {
    g <- unlist(lapply(seq_len(k), function(j) { y <- u$Y[O[, j], 1]
      .absdev(y) - .absdev_prefix(y) - c(rev(.absdev_prefix(rev(y)))[-1], 0) }))
  } else {
    r <- O[, 1]; w <- u$w[o]; Wt <- sum(u$w[r]); off <- rep(seq_len(k) - 1, each = n)
    q <- ncol(u$Y); f <- 1; use <- seq_len(q); yw <- u$yw
    if (u$crit == "gini" && q == 2) { use <- 1L; yw <- 2 }                # one column is enough
    m <- if (u$crit == "mse") colSums(u$Y[r, , drop = FALSE] * u$w[r]) / Wt else rep(0, q)
    WL <- cumsum(w) - off * Wt
    St <- vapply(use, function(j) sum((u$Y[r, j] - m[j]) * u$w[r]), 0)
    SL <- vapply(seq_along(use), function(i) cumsum((u$Y[o, use[i]] - m[use[i]]) * w) - off * St[i], numeric(length(o)))
    SL <- matrix(SL, length(o))
    g <- numeric(length(o)); g[ok] <- .gain(u$crit, WL[ok], SL[ok, , drop = FALSE], Wt, St, yw)
  }
  if (all) return(list(gain = g, ok = ok))
  g[!ok] <- -Inf
  G <- matrix(g, n); b <- max.col(t(G), "first"); best <- G[cbind(b, seq_len(k))]
  i <- b + (seq_len(k) - 1) * n
  list(gain = best, cut = (xs[i] + xs[pmin(i + 1, length(xs))]) / 2)
}

# numeric variable with missing values and a learned default direction
.scan_default <- function(u, o, miss, minbucket) {
  n <- length(o); x <- u$X[o, u$j]; w <- u$w[o]; wm <- sum(u$w[miss])
  all <- c(o, miss); Wt <- sum(u$w[all]); m <- if (u$crit == "mse") colSums(u$Y[all, , drop = FALSE] * u$w[all]) / Wt else 0 * u$Y[1, ]
  A <- sweep(u$Y[all, , drop = FALSE], 2, m) * u$w[all]; St <- colSums(A)
  SL <- apply(A[seq_len(n), , drop = FALSE], 2, cumsum); SL <- matrix(SL, n); WL <- cumsum(w)
  Sm <- colSums(A[-seq_len(n), , drop = FALSE]); i <- seq_len(n); nm <- length(miss)
  diff <- c(x[-n] < x[-1], FALSE)
  R <- diff & i >= minbucket & n - i + nm >= minbucket               # missing to the right
  R[n] <- n >= minbucket && nm >= minbucket                           # observed against missing
  L <- diff & i + nm >= minbucket & n - i >= minbucket               # missing to the left
  gR <- gL <- rep(-Inf, n)
  if (any(R)) gR[R] <- .gain(u$crit, WL[R], SL[R, , drop = FALSE], Wt, St, u$yw)
  if (any(L)) gL[L] <- .gain(u$crit, WL[L] + wm, SL[L, , drop = FALSE] + rep(Sm, each = sum(L)), Wt, St, u$yw)
  left <- max(gL) > max(gR); k <- if (left) which.max(gL) else which.max(gR)
  list(gain = max(gL, gR), cut = if (k == n) Inf else (x[k] + x[k + 1]) / 2, na_left = left)
}

# unordered categories: contiguous after sorting (one outcome dimension) or subsets
.scan_factor <- function(u, r, code, minbucket) {
  lv <- sort(unique(code)); m <- length(lv); if (m < 2) return(NULL)
  g <- match(code, lv); q <- ncol(u$Y); nl <- tabulate(g, m)
  W <- as.vector(rowsum(u$w[r], g)); S <- rowsum(u$Y[r, , drop = FALSE] * u$w[r], g)
  M <- S / W
  if (u$crit == "mae") {
    o <- order(tapply(u$Y[r, 1], g, median)); y <- u$Y[r, 1]; tot <- .absdev(y)
    gn <- vapply(seq_len(m - 1), function(k) { a <- g %in% o[seq_len(k)]
      if (min(sum(a), sum(!a)) < minbucket) return(-Inf); tot - .absdev(y[a]) - .absdev(y[!a]) }, 0)
    k <- which.max(gn); return(list(gain = gn[k], left = lv[o[seq_len(k)]], right = lv[o[-seq_len(k)]]))
  }
  if ((u$crit != "mse" && q == 2) || q == 1 || m > 10) {
    key <- if (q <= 2 && u$crit != "mse" || q == 1) M[, q] else {         # first principal component
      Z <- sweep(M, 2, colSums(S) / sum(W)); drop(Z %*% eigen(crossprod(Z * sqrt(W)), symmetric = TRUE)$vectors[, 1]) }
    o <- order(key); A <- lower.tri(diag(m), TRUE)[-m, , drop = FALSE]; A <- A[, order(o), drop = FALSE]
  } else {
    k <- seq_len(2^(m - 1) - 1)                                            # level m always goes right
    A <- cbind(vapply(seq_len(m - 1), function(b) (k %/% 2^(b - 1)) %% 2 == 1, logical(length(k))), FALSE)
    A <- matrix(A, length(k))
  }
  nL <- drop(A %*% nl); ok <- nL >= minbucket & sum(nl) - nL >= minbucket
  if (!any(ok)) return(NULL)
  c0 <- if (u$crit == "mse") colSums(S) / sum(W) else rep(0, q)
  S <- S - outer(W, c0)
  gn <- rep(-Inf, nrow(A))
  gn[ok] <- .gain(u$crit, drop(A[ok, , drop = FALSE] %*% W), A[ok, , drop = FALSE] %*% S, sum(W), colSums(S), u$yw)
  k <- which.max(gn); list(gain = gn[k], left = lv[A[k, ]], right = lv[!A[k, ]])
}

# asymptotic test of association between one predictor and the outcome
.assoc_p <- function(x, type, Y, crit) {
  ok <- !is.na(x); x <- x[ok]; Y <- Y[ok, , drop = FALSE]; n <- length(x)
  if (length(unique(x)) < 2 || n < 5) return(1)
  f_test <- function(v, g) {                                              # one-way analysis of variance
    g <- match(g, unique(g)); k <- max(g); if (k < 2 || n <= k) return(1)
    mu <- rowsum(v, g) / tabulate(g); b <- sum(tabulate(g) * (mu - mean(v))^2); w <- sum((v - mu[g])^2)
    if (w <= 0) return(0); stats::pf(b / (k - 1) / (w / (n - k)), k - 1, n - k, lower.tail = FALSE)
  }
  if (crit %in% c("mse", "mae")) {
    p <- vapply(seq_len(ncol(Y)), function(j) if (type == "factor") f_test(Y[, j], x) else {
      r <- suppressWarnings(cor(x, Y[, j])); if (is.na(r)) return(1)
      2 * pt(-abs(r) * sqrt((n - 2) / max(1 - r^2, 1e-300)), n - 2) }, 0)
    return(min(1, min(p) * ncol(Y)))
  }
  cl <- max.col(Y, "first"); if (length(unique(cl)) < 2) return(1)
  if (type != "factor") return(f_test(x, cl))
  T <- table(x, cl); E <- outer(rowSums(T), colSums(T)) / n
  pchisq(sum((T - E)^2 / E), (nrow(T) - 1) * (ncol(T) - 1), lower.tail = FALSE)
}

# ---- growing ---------------------------------------------------------------------------

#' Decision trees
#'
#' Classification and regression trees by recursive binary splitting, written
#' in base R. The tree is grown to the limits given by `maxdepth`, `minsplit`
#' and `minbucket`; use [prune_tree()] or [cv_prune()] to choose its size.
#'
#' @param formula,data Model formula and data frame. Factors with an order are
#'   split like numbers, factors without an order by subsets of the levels.
#'   An outcome of the form `cbind(y1, y2)` gives a multi-output tree. A
#'   numeric outcome with the values 0 and 1 is treated as two classes unless
#'   `criterion` is `"mse"`.
#' @param weights Optional positive case weights.
#' @param criterion `"gini"`, `"entropy"`, `"error"`, `"mse"` or `"mae"`;
#'   default: `"gini"` or `"mse"`.
#' @param maxdepth,minsplit,minbucket Largest depth, smallest node that is
#'   split and smallest leaf.
#' @param min_gain Smallest impurity decrease of a split relative to the
#'   impurity of the root (pre-pruning).
#' @param missing Treatment of missing predictor values: `"surrogate"` splits,
#'   the `"majority"` direction, a learned `"default"` direction, or
#'   `"fractional"` assignment to both children.
#' @param n_surrogate Largest number of surrogate splits per node.
#' @param select `"greedy"` chooses the variable with the largest gain;
#'   `"test"` chooses the variable with the smallest p-value of an association
#'   test, which removes the preference for variables with many cut points.
#' @param p_stop With `select = "test"`: stop when the smallest Bonferroni
#'   adjusted p-value is larger.
#' @param oblique `"none"`, or for two classes a linear combination of the
#'   numeric predictors found by `"lda"` or penalised `"logistic"` regression
#'   in every node. It is used if it beats the best single variable.
#' @param lambda,alpha Penalty of the direction: shrinkage intensity of the
#'   covariance matrix (`"lda"`), or elastic net penalty (`"logistic"`; use
#'   `alpha = 1` for sparse directions).
#' @param cost Optional matrix of misclassification costs, true classes in the
#'   rows and decisions in the columns. It determines the class of a leaf and
#'   the risk used for pruning.
#' @param var_cost Optional named vector subtracted from the impurity decrease
#'   of the variables, for example measurement costs.
#' @param y_weight Weights of the outcomes of a multi-output tree.
#' @param risk Risk used for pruning a classification tree: `"error"`
#'   (misclassification cost) or `"impurity"`.
#' @param laplace Pseudo-count added to every class in the predicted probabilities.
#' @param object,x A tree.
#' @param newdata Data frame with the predictors.
#' @param type `"value"` (mean or class probabilities), `"class"` or `"node"`
#'   (number of the leaf; the children of node k are 2k and 2k + 1).
#' @param digits Number of digits.
#' @param cex Size of the text.
#' @param ... Not used.
#' @return Object of class `omniml_tree`; `nodes` has one row per node.
#' @seealso [prune_tree()], [tree_rules()], [tree_importance()], [learner_tree()]
#' @examples
#' f <- dtree(Species ~ ., iris, minsplit = 10)
#' f
#' predict(f, iris[c(1, 60, 120), ])
#' plot(f)
#' @export
dtree <- function(formula, data, weights = NULL, criterion = NULL, maxdepth = 30, minsplit = 20,
                  minbucket = max(1, round(minsplit / 3)), min_gain = 0,
                  missing = c("surrogate", "majority", "default", "fractional"), n_surrogate = 5,
                  select = c("greedy", "test"), p_stop = 0.05, oblique = c("none", "lda", "logistic"),
                  lambda = 0.1, alpha = 0, cost = NULL, var_cost = NULL, y_weight = NULL,
                  risk = c("error", "impurity"), laplace = 0) {
  missing <- match.arg(missing); select <- match.arg(select); oblique <- match.arg(oblique); risk <- match.arg(risk)
  if (maxdepth < 0 || minsplit < 2 || minbucket < 1) stop("invalid tree size limits")
  fr <- .tree_frame(formula, data); y <- fr$y
  if (is.null(criterion)) criterion <- if (is.matrix(y) || (is.numeric(y) && !all(y %in% c(0, 1, NA)))) "mse" else "gini"
  criterion <- match.arg(criterion, c("gini", "entropy", "error", "mse", "mae"))
  if (criterion %in% c("mse", "mae") && !is.numeric(y)) stop("a numeric outcome is needed for '", criterion, "'")
  if (criterion == "mae" && (is.matrix(y) || !is.null(weights))) stop("'mae' needs one outcome without weights")
  w <- if (is.null(weights)) rep(1, nrow(data)) else weights
  if (length(w) != nrow(data) || anyNA(w) || any(w <= 0)) stop("'weights' must be positive")
  keep <- if (is.matrix(y)) stats::complete.cases(y) else !is.na(y)
  y <- if (is.matrix(y)) y[keep, , drop = FALSE] else y[keep]; w <- w[keep]
  if (!length(w)) stop("no observations")
  tx <- .tree_x(fr$x[keep, , drop = FALSE]); X <- tx$X; info <- tx$info; p <- ncol(X); n <- nrow(X)
  v <- .tree_y(y, criterion, y_weight); Y <- v$Y; cls <- !is.null(v$levels); K <- ncol(Y)
  if (p == 0) maxdepth <- 0
  if (!is.null(cost)) {
    if (!cls || !identical(dim(cost), c(K, K))) stop("'cost' must be a square matrix with one row per class")
    if (is.null(dimnames(cost))) dimnames(cost) <- list(v$levels, v$levels)
    cost <- cost[v$levels, v$levels]
  }
  if (oblique != "none" && (!cls || K != 2)) stop("oblique splits need an outcome with two classes")
  vc <- setNames(rep(0, p), names(info)); if (!is.null(var_cost)) {
    if (is.null(names(var_cost)) || !all(names(var_cost) %in% names(vc))) stop("'var_cost' must be named by predictors")
    vc[names(var_cost)] <- var_cost }
  type <- vapply(info, `[[`, "", "type"); has_na <- colSums(is.na(X)) > 0
  fast <- which(type != "factor" & !has_na); slow <- which(type != "factor" & has_na); fac <- which(type == "factor")
  u <- list(X = X, Y = Y, w = w, crit = criterion, yw = v$yw)
  st <- new.env(parent = emptyenv()); st$node <- list(); root_imp <- NULL

  stats_node <- function(r, w) {
    W <- sum(w[r]); A <- Y[r, , drop = FALSE]
    if (cls) {
      C <- colSums(A * w[r])
      imp <- switch(criterion, gini = W - sum(C^2) / W, entropy = .xlx(W) - sum(.xlx(C)), error = W - max(C))
      rk <- if (!is.null(cost)) min(colSums(C * cost)) else W - max(C)
      list(W = W, value = C / W, imp = imp, risk = if (risk == "impurity") imp else rk)
    } else {
      m <- if (criterion == "mae") median(A) else colSums(A * w[r]) / W
      s <- if (criterion == "mae") sum(abs(A - m)) else sum(colSums(sweep(A, 2, m)^2 * w[r]) * v$yw)
      list(W = W, value = m, imp = s, risk = s)
    }
  }

  best_split <- function(r, O, S, w, W) {
    u$w <- w; pv <- NULL; cand <- seq_len(p)
    if (select == "test") {
      pv <- vapply(cand, function(j) .assoc_p(X[r, j], type[j], Y[r, , drop = FALSE], criterion), 0)
      if (min(1, min(pv) * p) > p_stop) return(NULL)
      cand <- which.min(pv)
    }
    b <- list(score = 0)
    try_one <- function(z, j) if (!is.null(z) && is.finite(z$gain)) {
      sc <- z$gain / W - vc[j]; if (sc > b$score + 1e-12 * root_imp / W) b <<- c(list(score = unname(sc), j = j), z) }
    a <- match(intersect(fast, cand), fast)
    if (length(a)) {
      z <- .scan(u, O[, a, drop = FALSE], minbucket, fast[a])
      if (!is.null(z)) { sc <- z$gain / W - vc[fast[a]]; k <- which.max(sc)
        try_one(list(gain = z$gain[k], cut = z$cut[k]), fast[a[k]]) }
    }
    for (j in intersect(slow, cand)) {
      o <- S[[match(j, slow)]]; miss <- r[is.na(X[r, j])]; if (length(o) < 1) next
      if (missing == "default" && length(miss)) { u$j <- j; try_one(.scan_default(u, o, miss, minbucket), j) } else
        if (length(o) >= 2 * minbucket) try_one({ z <- .scan(u, matrix(o), minbucket, j)
          if (!is.null(z)) list(gain = z$gain, cut = z$cut) }, j)
    }
    for (j in intersect(fac, cand)) {
      code <- X[r, j]; if (missing == "default") code[is.na(code)] <- 0
      ok <- !is.na(code); if (sum(ok) < 2 * minbucket) next
      z <- .scan_factor(u, r[ok], code[ok], minbucket)
      if (!is.null(z)) { if (missing == "default" && 0 %in% c(z$left, z$right)) z$na_left <- 0 %in% z$left; try_one(z, j) }
    }
    if (oblique != "none" && length(fast) > 1) {
      d <- .direction(X[r, fast, drop = FALSE], Y[r, 2], w[r], oblique, lambda, alpha)
      if (!is.null(d)) {
        zz <- rep(NA_real_, n); zz[r] <- drop(X[r, fast, drop = FALSE] %*% d)
        u2 <- u; u2$X <- matrix(zz); z <- .scan(u2, matrix(r[order(zz[r])]), minbucket, 1)
        if (!is.null(z) && sum(d != 0) > 1 && z$gain / W > b$score * (1 + 1e-8))
          b <- list(score = z$gain / W, j = 0L, gain = z$gain, cut = z$cut, dir = setNames(d, colnames(X)[fast]))
      }
    }
    if (is.null(b$j)) return(NULL)
    b$pval <- if (!is.null(pv)) min(1, pv[b$j] * p); b
  }

  grow <- function(r, O, S, w, id, depth, parent) {
    s <- stats_node(r, w); if (is.null(root_imp)) root_imp <<- max(s$imp, 1e-300)
    k <- length(st$node) + 1L
    nd <- list(id = id, parent = parent, depth = depth, n = length(r), W = s$W, value = s$value, imp = s$imp,
               risk = s$risk, left = 0L, right = 0L, j = -1L, cut = NA_real_, gain = 0, na_left = TRUE)
    st$node[[k]] <- nd
    if (depth >= maxdepth || length(r) < minsplit || s$imp <= 1e-10 * root_imp) return(k)
    b <- best_split(r, O, S, w, s$W)
    if (is.null(b) || b$gain < min_gain * root_imp) return(k)
    nd[c("j", "cut", "gain")] <- list(b$j, if (is.null(b$cut)) NA_real_ else b$cut, b$gain)
    nd$lset <- b$left; nd$rset <- b$right; nd$dir <- b$dir; nd$pval <- b$pval
    if (!is.null(b$dir)) nd$dir_sd <- apply(X[r, fast, drop = FALSE], 2, sd)
    go <- .primary(nd, X[r, , drop = FALSE])
    nd$q_left <- sum(w[r][which(go)]) / sum(w[r][!is.na(go)])
    nd$na_left <- if (!is.null(b$na_left)) b$na_left else nd$q_left >= 0.5
    if (missing == "surrogate" && n_surrogate > 0 && b$j > 0) nd$surr <- .surrogates(X, r, w, go, b$j, type, O, fast, n_surrogate)
    if (missing == "fractional" && anyNA(go)) {
      wl <- wr <- w; m <- r[is.na(go)]; wl[m] <- w[m] * nd$q_left; wr[m] <- w[m] * (1 - nd$q_left)
      gl <- is.na(go) | go; gr <- is.na(go) | !go
    } else { go <- .fill(nd, X[r, , drop = FALSE], go); wl <- wr <- w; gl <- go; gr <- !go }
    side <- function(g) {
      f <- logical(n); f[r[g]] <- TRUE
      list(r = r[g], O = matrix(O[f[O]], ncol = ncol(O)), S = lapply(S, function(o) o[f[o]]))
    }
    a <- side(gl); st$node[[k]] <- nd
    nd$left <- grow(a$r, a$O, a$S, wl, 2 * id, depth + 1, k); a <- side(gr)
    nd$right <- grow(a$r, a$O, a$S, wr, 2 * id + 1, depth + 1, k)
    st$node[[k]] <- nd; k
  }
  O <- if (length(fast)) matrix(apply(X[, fast, drop = FALSE], 2, order), n) else matrix(0L, 0, 0)
  S <- lapply(slow, function(j) { o <- order(X[, j]); o[seq_len(sum(!is.na(X[, j])))] })
  grow(seq_len(n), O, S, w, 1, 0, 0L)
  nd <- st$node; g <- function(f, z) vapply(nd, function(a) as.numeric(a[[f]]), 0)
  nodes <- data.frame(id = g("id"), parent = g("parent"), left = g("left"), right = g("right"), depth = g("depth"),
    n = g("n"), weight = g("W"), split = vapply(nd, function(a) if (a$j > 0) names(info)[a$j] else if (a$j == 0) "<oblique>" else "<leaf>", ""),
    cut = g("cut"), gain = g("gain"), impurity = g("imp"), risk = g("risk"))
  value <- do.call(rbind, lapply(nd, `[[`, "value"))
  colnames(value) <- if (cls) v$levels else if (is.matrix(y) && !is.null(colnames(y))) colnames(y) else
    if (is.matrix(y)) paste0("y", seq_len(K)) else "mean"
  rownames(value) <- NULL; nodes$alpha <- .tree_alpha(nodes)
  structure(list(nodes = nodes, value = value, rule = nd, info = info, terms = fr$terms, levels = v$levels,
    criterion = criterion, missing = missing, cost = cost, laplace = laplace, n = n, formula = formula,
    risk_type = risk), class = "omniml_tree")
}

# direction of an oblique split in the original units of the predictors
.direction <- function(X, y, w, method, lambda, alpha) {
  if (length(unique(y)) < 2) return(NULL)
  W <- sum(w); m <- colSums(X * w) / W; s <- sqrt(colSums(sweep(X, 2, m)^2 * w) / W); ok <- s > 1e-10
  if (sum(ok) < 2) return(NULL)
  Z <- sweep(sweep(X[, ok, drop = FALSE], 2, m[ok]), 2, s[ok], "/"); d <- numeric(ncol(X))
  if (method == "lda") {
    M <- rowsum(Z * w, y) / as.vector(rowsum(w, y)); R <- (Z - M[y + 1, , drop = FALSE]) * sqrt(w)
    C <- crossprod(R) / W; C <- (1 - lambda) * C + (lambda + 1e-8) * mean(diag(C)) * diag(ncol(C))
    d[ok] <- solve(C, M[2, ] - M[1, ])
  } else d[ok] <- .enet_solve(Z, y, lambda, alpha, "binomial")[-1]     # case weights are not used here
  d[ok] <- d[ok] / s[ok]
  if (all(d == 0) || any(!is.finite(d))) NULL else d / sqrt(sum((d * ifelse(ok, s, 0))^2))
}

# TRUE left, FALSE right, NA undecided
.primary <- function(nd, X) {
  if (nd$j == 0) return(drop(X[, names(nd$dir), drop = FALSE] %*% nd$dir) <= nd$cut)
  x <- X[, nd$j]
  if (is.null(nd$lset)) return(x <= nd$cut)
  out <- rep(NA, length(x)); out[x %in% nd$lset] <- TRUE; out[x %in% nd$rset] <- FALSE; out
}
.fill <- function(nd, X, go) {
  for (s in nd$surr) {
    m <- which(is.na(go)); if (!length(m)) return(go)
    x <- X[m, s$j]
    go[m] <- if (is.null(s$lset)) { if (s$less) x <= s$cut else x > s$cut } else {
      z <- rep(NA, length(m)); z[x %in% s$lset] <- TRUE; z[x %in% s$rset] <- FALSE; z }
  }
  go[is.na(go)] <- nd$na_left
  go
}

.surrogates <- function(X, r, w, go, j0, type, O, fast, k) {
  ok <- !is.na(go); tot <- sum(w[r[ok]]); nl <- sum(w[r[ok]][go[ok]]); base <- max(nl, tot - nl)
  L <- rep(NA, nrow(X)); L[r] <- go; cand <- list()
  for (j in setdiff(seq_len(ncol(X)), j0)) {
    rr <- r[ok & !is.na(X[r, j])]; if (length(rr) < 4) next
    if (type[j] == "factor") {
      T <- unclass(stats::xtabs(w[rr] ~ factor(X[rr, j]) + factor(L[rr], c(TRUE, FALSE)))); lv <- as.numeric(rownames(T))
      a <- T[, 1] >= T[, 2]; if (all(a) || !any(a)) next
      cand[[length(cand) + 1]] <- list(j = j, agree = sum(pmax(T[, 1], T[, 2])), n = length(rr), lset = lv[a], rset = lv[!a])
    } else {
      o <- if (j %in% fast && !anyNA(go)) O[, match(j, fast)] else rr[order(X[rr, j])]
      x <- X[o, j]; l <- L[o]; m <- length(o); i <- seq_len(m - 1); wo <- w[o]
      cl <- cumsum(wo * l); cw <- cumsum(wo)
      a1 <- cl[i] + (cw[m] - cl[m]) - (cw[i] - cl[i]); a2 <- cw[m] - a1                  # left if small, left if large
      v <- x[i] < x[i + 1] & i >= 2 & m - i >= 2; if (!any(v)) next
      a1[!v] <- a2[!v] <- -Inf; less <- max(a1) >= max(a2); q <- which.max(if (less) a1 else a2)
      cand[[length(cand) + 1]] <- list(j = j, agree = max(a1, a2), n = m, less = less, cut = (x[q] + x[q + 1]) / 2)
    }
    s <- cand[[length(cand)]]                       # missing surrogates count as disagreement
    s$adj <- (s$agree - base) / max(tot - base, 1e-9); cand[[length(cand)]] <- s
  }
  cand <- Filter(function(s) s$adj > 1e-10, cand)
  cand[head(order(-vapply(cand, `[[`, 0, "agree")), k)]
}

# ---- cost-complexity pruning --------------------------------------------------------------

# complexity at which every internal node becomes a leaf (weakest-link pruning)
.tree_alpha <- function(nd) {
  m <- nrow(nd); S <- nd$risk; L <- rep(1, m); int <- nd$left > 0; a <- rep(-Inf, m)
  for (k in rev(which(int))) { S[k] <- S[nd$left[k]] + S[nd$right[k]]; L[k] <- L[nd$left[k]] + L[nd$right[k]] }
  g <- rep(Inf, m); g[int] <- (nd$risk[int] - S[int]) / (L[int] - 1); cur <- 0; tol <- 1e-10 * max(nd$risk[1], 1e-300)
  drop_below <- function(k) { s <- c(nd$left[k], nd$right[k]); while (length(s)) {
    g[s] <<- Inf; s <- unlist(lapply(s[nd$left[s] > 0 & a[s] == -Inf], function(i) c(nd$left[i], nd$right[i]))) } }
  while (any(is.finite(g))) {
    k <- which(g <= min(g) + tol)[1]; cur <- max(cur, g[k]); a[k] <- cur
    dS <- nd$risk[k] - S[k]; dL <- L[k] - 1; g[k] <- Inf; drop_below(k); S[k] <- nd$risk[k]; L[k] <- 1
    i <- nd$parent[k]
    while (i > 0) { S[i] <- S[i] + dS; L[i] <- L[i] - dL; g[i] <- (nd$risk[i] - S[i]) / (L[i] - 1); i <- nd$parent[i] }
  }
  # nodes below a collapsed node vanish not later than their parent
  for (k in which(int)) if (a[k] == -Inf) a[k] <- a[nd$parent[k]]
  a[!int] <- 0; a
}

#' Cost-complexity pruning
#'
#' `prune_path()` lists the nested sequence of optimal subtrees,
#' `prune_tree()` returns one of them and `cv_prune()` estimates their risk by
#' resampling. The complexity parameter is used on the relative scale
#' `cp = alpha / R(root)`, where `alpha` is the penalty per leaf and `R(root)`
#' the training risk of the root.
#'
#' @param tree A tree returned by [dtree()].
#' @param cp Complexity parameter.
#' @param leaves Alternative to `cp`: the largest number of leaves.
#' @param formula,data Model formula and data frame.
#' @param resamples Resampling object, for example [rs_cv()].
#' @param loss Loss of the held-out predictions: `"mse"`, `"mae"`, `"error"`
#'   (misclassification cost), `"brier"` or `"logloss"`; default: the loss
#'   that belongs to the pruning risk of the tree.
#' @param rule `"min"` or `"1se"`.
#' @param ... Arguments of [dtree()], or graphical parameters.
#' @param x Object returned by `cv_prune()`.
#' @return `prune_path()` returns a data frame, `prune_tree()` a tree and
#'   `cv_prune()` an object of class `omniml_cvprune` with the `table` of
#'   training and cross-validated risks, the selected values `cp_min` and
#'   `cp_1se`, and the pruned `tree` for `rule`.
#' @examples
#' f <- dtree(mpg ~ ., mtcars, minsplit = 5)
#' prune_path(f)
#' g <- cv_prune(mpg ~ ., mtcars, rs_cv(mtcars, 10, repeats = 3, seed = 1), minsplit = 5)
#' g
#' plot(g)
#' @export
prune_path <- function(tree) {
  nd <- tree$nodes; int <- nd$left > 0; R0 <- nd$risk[1]
  a <- sort(unique(c(0, nd$alpha[int]))); a <- a[c(TRUE, diff(a) > 1e-9 * max(R0, 1e-300))]
  out <- t(vapply(a, function(z) { k <- .keep(nd, z); c(alpha = z, cp = z / R0, leaves = sum(k$leaf), risk = sum(nd$risk[k$leaf])) }, numeric(4)))
  out <- as.data.frame(out); out$rel_risk <- out$risk / R0; out
}

.keep <- function(nd, alpha) {
  tol <- 1e-9 * max(nd$risk[1], 1e-300); col <- nd$left > 0 & nd$alpha <= alpha + tol
  keep <- rep(TRUE, nrow(nd))
  for (k in seq_len(nrow(nd))[-1]) { p <- nd$parent[k]; keep[k] <- keep[p] && !col[p] }
  list(keep = keep, leaf = keep & (col | nd$left == 0))
}

#' @rdname prune_path
#' @export
prune_tree <- function(tree, cp = NULL, leaves = NULL) {
  if (is.null(cp) == is.null(leaves)) stop("give either 'cp' or 'leaves'")
  if (!is.null(leaves)) { p <- prune_path(tree); if (leaves < 1) stop("'leaves' must be at least 1")
    cp <- p$cp[which(p$leaves <= leaves)[1]] }
  nd <- tree$nodes; k <- .keep(nd, cp * nd$risk[1]); i <- which(k$keep); new <- integer(nrow(nd)); new[i] <- seq_along(i)
  cut <- k$leaf & nd$left > 0
  nd[cut, c("left", "right", "gain", "alpha")] <- 0; nd$split[cut] <- "<leaf>"; nd$cut[cut] <- NA
  for (z in which(cut)) tree$rule[[z]]$j <- -1L
  nd <- nd[i, ]; for (v in c("parent", "left", "right")) nd[[v]][nd[[v]] > 0] <- new[nd[[v]][nd[[v]] > 0]]
  rownames(nd) <- NULL; tree$nodes <- nd; tree$rule <- tree$rule[i]; tree$value <- tree$value[i, , drop = FALSE]
  tree$cp <- cp; tree
}

.tree_loss <- function(tree, y, V, loss) {
  if (loss == "mse") return(rowSums((as.matrix(y) - V)^2)); if (loss == "mae") return(abs(y - V[, 1]))
  k <- match(as.character(y), tree$levels); if (anyNA(k)) stop("observed class missing in a training set")
  i <- cbind(seq_along(k), k)
  switch(loss, logloss = -log(pmax(V[i], 1e-15)), brier = rowSums((V - outer(k, seq_along(tree$levels), "=="))^2),
    error = if (is.null(tree$cost)) as.numeric(max.col(V, "first") != k) else tree$cost[cbind(k, max.col(-V %*% tree$cost, "first"))])
}

#' @rdname prune_path
#' @export
cv_prune <- function(formula, data, resamples = rs_cv(data, 10), loss = NULL, rule = c("1se", "min"), ...) {
  rule <- match.arg(rule); full <- dtree(formula, data, ...); cls <- !is.null(full$levels)
  if (is.null(loss)) loss <- if (cls) { if (full$risk_type == "error") "error" else if (full$criterion == "entropy") "logloss" else "brier" } else
    if (full$criterion == "mae") "mae" else "mse"
  loss <- match.arg(loss, c("mse", "mae", "error", "brier", "logloss"))
  if (cls == loss %in% c("mse", "mae")) stop("this loss does not fit the outcome")
  pp <- prune_path(full); a <- pp$cp; m <- length(a)
  beta <- c(sqrt(a[-m] * a[-1]), Inf); y <- .tree_frame(formula, data)$y; Y <- function(i) if (is.matrix(y)) y[i, , drop = FALSE] else y[i]
  L <- lapply(seq_along(resamples$train), function(s) {
    te <- resamples$test[[s]]; te <- te[if (is.matrix(y)) stats::complete.cases(y[te, ]) else !is.na(y[te])]
    f <- dtree(formula, data[resamples$train[[s]], , drop = FALSE], ...)
    if (cls && !identical(f$levels, full$levels)) stop("a training set does not contain all classes")
    list(i = te, loss = .path_loss(f, data[te, , drop = FALSE], Y(te), beta, loss)) })
  M <- do.call(rbind, lapply(L, `[[`, "loss")); i <- unlist(lapply(L, `[[`, "i"))
  P <- rowsum(M, i) / as.vector(table(i)); n <- nrow(P)                       # average over repeats
  root <- mean(.tree_loss(full, Y(sort(unique(i))), full$value[rep(1, n), , drop = FALSE], loss))
  tab <- data.frame(cp = a, leaves = pp$leaves, train = pp$rel_risk, cv = colMeans(M), se = apply(P, 2, sd) / sqrt(n))
  k <- max(which(tab$cv <= min(tab$cv) + 1e-12)); k1 <- max(which(tab$cv <= tab$cv[k] + tab$se[k]))
  cp <- c(min = if (k == m) a[m] else beta[k], `1se` = if (k1 == m) a[m] else beta[k1])
  structure(list(table = tab, cp_min = cp[["min"]], cp_1se = cp[["1se"]], root = root, loss = loss, rule = rule, full = full,
                 row = c(min = k, `1se` = k1), tree = prune_tree(full, cp = cp[[rule]])), class = "omniml_cvprune")
}

# loss of the subtrees at the complexity values beta (one column each)
.path_loss <- function(f, newdata, y, beta, loss) {
  nd <- f$nodes; X <- .tree_newx(f, newdata); R0 <- nd$risk[1]
  if (f$missing == "fractional" && anyNA(X)) return(vapply(beta, function(b)
    .tree_loss(f, y, .tree_value(prune_tree(f, cp = min(b, 1e10)), X), loss), numeric(nrow(X))) |> matrix(nrow(X)))
  A <- matrix(1L, nrow(X), length(beta)); tol <- 1e-9
  walk <- function(k, i) {
    if (!length(i) || nd$left[k] == 0) return(invisible())
    b <- which(beta < nd$alpha[k] / R0 - tol); if (!length(b)) return(invisible())
    go <- .fill(f$rule[[k]], X[i, , drop = FALSE], .primary(f$rule[[k]], X[i, , drop = FALSE]))
    l <- i[go]; r <- i[!go]; A[l, b] <<- nd$left[k]; A[r, b] <<- nd$right[k]
    walk(nd$left[k], l); walk(nd$right[k], r)
  }
  walk(1, seq_len(nrow(X)))
  V <- .smooth_value(f)
  matrix(vapply(seq_along(beta), function(b) .tree_loss(f, y, V[A[, b], , drop = FALSE], loss), numeric(nrow(X))), nrow(X))
}

#' @export
print.omniml_cvprune <- function(x, digits = 4, ...) {
  t <- x$table; t$mark <- ""; t$mark[x$row[["1se"]]] <- "1se"; t$mark[x$row[["min"]]] <- paste(t$mark[x$row[["min"]]], "min")
  cat("Cost-complexity pruning, cross-validated ", x$loss, "\n", sep = "")
  t[2:5] <- lapply(t[2:5], round, digits); t$cp <- signif(t$cp, digits); print(t[rev(seq_len(nrow(t))), ], row.names = FALSE)
  invisible(x)
}

#' @rdname prune_path
#' @export
plot.omniml_cvprune <- function(x, ...) {
  t <- x$table; tr <- t$train * x$root
  a <- .arg(list(...), list(xlab = .lab("leaves"), ylab = .lab("risk"), log = "x", ylim = range(t$cv + t$se, t$cv - t$se, tr)))
  do.call(plot, c(list(t$leaves, t$cv, type = "o", pch = 16, lwd = 2, col = .pal[1]), a))
  suppressWarnings(arrows(t$leaves, t$cv - t$se, t$leaves, t$cv + t$se, angle = 90, code = 3, length = 0.03, col = .pal[1]))
  lines(t$leaves, tr, lwd = 2, lty = 2, col = .pal[2])
  abline(h = t$cv[x$row[["min"]]] + t$se[x$row[["min"]]], lty = 3, col = "gray50")
  abline(v = t$leaves[x$row], lty = c(2, 1), col = "gray50")
  legend("bottomleft", c(.lab("cv"), .lab("train")), lty = 1:2, lwd = 2, pch = c(16, NA), col = .pal[1:2], bty = "n")
  invisible(x)
}

# ---- prediction and display ------------------------------------------------------------------

.smooth_value <- function(tree) {
  V <- tree$value
  if (!is.null(tree$levels) && tree$laplace > 0) V <- (V * tree$nodes$weight + tree$laplace) / (tree$nodes$weight + ncol(V) * tree$laplace)
  V
}
.leaf_of <- function(tree, X) {
  nd <- tree$nodes; out <- integer(nrow(X))
  walk <- function(k, i) {
    if (!length(i)) return(invisible()); if (nd$left[k] == 0) { out[i] <<- k; return(invisible()) }
    Z <- X[i, , drop = FALSE]; go <- .fill(tree$rule[[k]], Z, .primary(tree$rule[[k]], Z))
    walk(nd$left[k], i[go]); walk(nd$right[k], i[!go])
  }
  walk(1, seq_len(nrow(X))); out
}
.tree_value <- function(tree, X) {
  V <- .smooth_value(tree)
  if (tree$missing != "fractional" || !anyNA(X)) return(V[.leaf_of(tree, X), , drop = FALSE])
  nd <- tree$nodes; out <- matrix(0, nrow(X), ncol(V), dimnames = list(NULL, colnames(V)))
  walk <- function(k, i, w) {
    if (!length(i)) return(invisible())
    if (nd$left[k] == 0) { out[i, ] <<- out[i, ] + outer(w, V[k, ]); return(invisible()) }
    go <- .primary(tree$rule[[k]], X[i, , drop = FALSE]); q <- tree$rule[[k]]$q_left; m <- is.na(go)
    walk(nd$left[k], i[m | go], (w * ifelse(m, q, 1))[m | go]); walk(nd$right[k], i[m | !go], (w * ifelse(m, 1 - q, 1))[m | !go])
  }
  walk(1, seq_len(nrow(X)), rep(1, nrow(X))); out
}
.leaf_class <- function(tree, V) tree$levels[if (is.null(tree$cost)) max.col(V, "first") else max.col(-V %*% tree$cost, "first")]

#' @rdname dtree
#' @export
predict.omniml_tree <- function(object, newdata, type = c("value", "class", "node"), ...) {
  type <- match.arg(type); X <- .tree_newx(object, newdata)
  if (type == "node") return(object$nodes$id[.leaf_of(object, X)])
  V <- .tree_value(object, X); rownames(V) <- NULL
  if (type == "class") {
    if (is.null(object$levels)) stop("classes are available for classification trees only")
    return(factor(.leaf_class(object, V), object$levels))
  }
  if (is.null(object$levels) && ncol(V) == 1) V[, 1] else V
}

.cond <- function(tree, k, left, digits = 3) {
  r <- tree$rule[[k]]; if (r$j == 0) { d <- r$dir[r$dir != 0]
    return(paste(paste(sprintf("%s*%s", format(signif(d, 2), trim = TRUE), names(d)), collapse = " + "), if (left) "<=" else ">", signif(r$cut, digits))) }
  i <- tree$info[[r$j]]; v <- names(tree$info)[r$j]
  if (!is.null(r$lset)) return(paste0(v, " in {", paste(c("<NA>", i$levels)[(if (left) r$lset else r$rset) + 1], collapse = ","), "}"))
  if (i$type == "ordered") { q <- floor(r$cut); return(if (is.infinite(r$cut)) paste(v, if (left) "observed" else "missing") else
    paste(v, if (left) "<=" else ">=", i$levels[if (left) q else q + 1])) }
  if (is.infinite(r$cut)) return(paste(v, if (left) "observed" else "missing"))
  paste(v, if (left) "<=" else ">", format(signif(r$cut, max(digits, 1 + floor(log10(max(1, abs(r$cut))))))))
}
.node_text <- function(tree, k, digits = 3) {
  v <- tree$value[k, ]
  if (is.null(tree$levels)) return(paste(round(v, digits), collapse = ", "))
  cl <- .leaf_class(tree, matrix(v, 1))
  if (length(v) == 2) sprintf("%s (P(%s) = %.*f)", cl, tree$levels[2], digits, v[2]) else
    paste0(cl, " (", paste(sprintf("%.2f", v), collapse = "/"), ")")
}

#' @rdname dtree
#' @export
print.omniml_tree <- function(x, digits = 3, ...) {
  nd <- x$nodes
  cat("Decision tree (", x$criterion, "), n = ", x$n, ", ", sum(nd$left == 0), " leaves, depth ", max(nd$depth), "\n", sep = "")
  for (k in seq_len(nrow(nd))) {
    p <- nd$parent[k]; s <- if (p == 0) "root" else .cond(x, p, nd$left[p] == k, digits)
    cat(strrep("  ", nd$depth[k]), nd$id[k], ") ", s, "  n = ", nd$n[k], "  ", .node_text(x, k, digits), if (nd$left[k] == 0) " *", "\n", sep = "")
  }
  invisible(x)
}

#' @rdname dtree
#' @export
plot.omniml_tree <- function(x, digits = 2, cex = 0.85, ...) {
  nd <- x$nodes; m <- nrow(nd); lf <- which(nd$left == 0); px <- numeric(m); px[lf] <- seq_along(lf)
  for (k in rev(which(nd$left > 0))) px[k] <- (px[nd$left[k]] + px[nd$right[k]]) / 2
  old <- par(mar = c(0.5, 0.5, 1.5, 0.5)); on.exit(par(old))
  a <- .arg(list(...), list(main = ""))
  do.call(plot, c(list(NA, xlim = c(0.45, length(lf) + 0.55), ylim = c(-max(nd$depth) - 0.45, 0.35), axes = FALSE, xlab = "", ylab = ""), a))
  for (k in which(nd$left > 0)) for (h in c(nd$left[k], nd$right[k]))
    lines(c(px[k], px[h], px[h]), c(-nd$depth[k], -nd$depth[k], -nd$depth[h]), col = "gray55")
  cls <- !is.null(x$levels); V <- x$value; s <- if (cls && ncol(V) == 2) V[, 2] else V[, 1]
  s <- if (cls && ncol(V) > 2) apply(V, 1, max) else if (cls) s else (s - min(s)) / max(diff(range(s)), 1e-12)
  hue <- if (cls && ncol(V) > 2) .pal[(max.col(V, "first") - 1) %% length(.pal) + 1] else rep(.pal[1], m)
  for (k in seq_len(m)) {
    leaf <- nd$left[k] == 0
    v <- if (!cls) paste(round(V[k, ], digits), collapse = ", ") else if (ncol(V) == 2) sprintf("%.*f", digits, V[k, 2]) else
      paste0(x$levels[which.max(V[k, ])], " ", sprintf("%.*f", digits, max(V[k, ])))
    lab <- c(if (!leaf) .cond(x, k, TRUE), paste0(v, "  (n=", nd$n[k], ")"))
    w <- max(strwidth(lab, cex = cex)) / 2 + strwidth("n", cex = cex) / 2; h <- strheight("Ag", cex = cex) * (length(lab) * 0.85 + 0.25)
    rect(px[k] - w, -nd$depth[k] - h, px[k] + w, -nd$depth[k] + h, border = "gray40",
         col = if (leaf) grDevices::rgb(t(grDevices::col2rgb(hue[k])) * 0.45 * min(max(s[k], 0), 1) + 255 * (1 - 0.45 * min(max(s[k], 0), 1)), maxColorValue = 255) else "white")
    text(px[k], -nd$depth[k] + (rev(seq_along(lab)) - mean(seq_along(lab))) * strheight("Ag", cex = cex) * 1.6, lab, cex = cex, font = if (leaf) 2 else 1)
  }
  invisible(x)
}

#' Rules, variable importance and path contributions of a tree
#'
#' `tree_rules()` writes every leaf as one rule. `tree_importance()` sums the
#' impurity decreases `N_t / n * gain` by variable; the total equals the
#' decrease of the training impurity from the root to the leaves.
#' `tree_path()` decomposes one prediction into the value of the root and the
#' changes along the path.
#'
#' @param tree A tree returned by [dtree()] or a fitted [learner_tree()].
#' @param scale Divide by the total?
#' @param newdata Data frame with one row.
#' @param class Class whose probability is decomposed; default: the last level.
#' @return A data frame, or a sorted named vector.
#' @examples
#' f <- dtree(Species ~ ., iris)
#' tree_rules(f)
#' tree_importance(f)
#' tree_path(f, iris[100, ], "virginica")
#' @export
tree_rules <- function(tree) {
  tree <- .as_tree(tree); nd <- tree$nodes; lf <- which(nd$left == 0)
  rule <- vapply(lf, function(k) {
    num <- list(); oth <- character(); i <- k
    while (nd$parent[i] > 0) {
      p <- nd$parent[i]; left <- nd$left[p] == i; r <- tree$rule[[p]]
      if (r$j > 0 && is.null(r$lset) && is.finite(r$cut) && tree$info[[r$j]]$type == "numeric") {
        v <- names(tree$info)[r$j]; b <- num[[v]]; if (is.null(b)) b <- c(-Inf, Inf)
        if (left) b[2] <- min(b[2], r$cut) else b[1] <- max(b[1], r$cut); num[[v]] <- b
      } else oth <- c(.cond(tree, p, left), oth)
      i <- p
    }
    f <- function(z) format(signif(z, max(3, 1 + floor(log10(max(1, abs(z)))))))
    s <- vapply(rev(names(num)), function(v) { b <- num[[v]]
      if (is.infinite(b[1])) paste(v, "<=", f(b[2])) else if (is.infinite(b[2])) paste(v, ">", f(b[1])) else paste(f(b[1]), "<", v, "<=", f(b[2])) }, "")
    s <- c(s, unique(oth)); if (length(s)) paste(s, collapse = " & ") else "(all)"
  }, "")
  V <- tree$value[lf, , drop = FALSE]; out <- data.frame(node = nd$id[lf], rule = rule, n = nd$n[lf])
  if (is.null(tree$levels)) out <- cbind(out, round(as.data.frame(V), 3)) else
    { out$class <- .leaf_class(tree, V); out <- cbind(out, if (ncol(V) == 2) data.frame(prob = round(V[, 2], 3)) else round(as.data.frame(V), 3)) }
  rownames(out) <- NULL; out
}
.as_tree <- function(x) {
  if (inherits(x, "omniml_fit")) { x <- x$model; while (!inherits(x, "omniml_tree") && !is.null(x$model)) x <- x$model }
  if (!inherits(x, "omniml_tree")) stop("a tree returned by dtree() is needed"); x
}

#' @rdname tree_rules
#' @export
tree_importance <- function(tree, scale = FALSE) {
  tree <- .as_tree(tree); nd <- tree$nodes; v <- setNames(numeric(length(tree$info)), names(tree$info))
  for (k in which(nd$left > 0)) { r <- tree$rule[[k]]
    if (r$j > 0) v[r$j] <- v[r$j] + nd$gain[k] else { d <- abs(r$dir) * r$dir_sd; v[names(d)] <- v[names(d)] + nd$gain[k] * d / sum(d) } }
  v <- v / nd$weight[1]; if (scale && sum(v) > 0) v <- v / sum(v)
  sort(v, decreasing = TRUE)
}

#' @rdname tree_rules
#' @export
tree_path <- function(tree, newdata, class = NULL) {
  tree <- .as_tree(tree); if (nrow(newdata) != 1) stop("'newdata' must have one row")
  X <- .tree_newx(tree, newdata); nd <- tree$nodes; V <- tree$value
  j <- if (is.null(class)) ncol(V) else match(class, colnames(V)); if (is.na(j)) stop("unknown 'class'")
  k <- .leaf_of(tree, X); p <- k; while (nd$parent[p[1]] > 0) p <- c(nd$parent[p[1]], p)
  h <- p[-length(p)]; q <- p[-1]
  data.frame(node = nd$id[p], condition = c("(root)", vapply(seq_along(h), function(i) .cond(tree, h[i], nd$left[h[i]] == q[i]), "")),
    variable = c("", nd$split[h]), n = nd$n[p], value = V[p, j], contribution = c(V[1, j], diff(V[p, j])))
}

#' @rdname ml_learner
#' @param cp Complexity parameter for pruning, see [prune_tree()].
#' @param select `"none"` prunes with `cp`; `"min"` and `"1se"` choose the size
#'   by an internal cross-validation of the training data.
#' @param K Number of folds of the internal cross-validation.
#' @param ... Arguments of [dtree()].
#' @export
learner_tree <- function(cp = 0.01, select = c("none", "min", "1se"), K = 10, ...) {
  select <- match.arg(select); dots <- list(...)
  ml_learner("decision tree",
    function(formula, data) {
      if (select == "none") return(list(model = prune_tree(do.call(dtree, c(list(formula, data), dots)), cp = cp)))
      y <- .outcome(formula, data); s <- if (is.numeric(y) && !all(y %in% 0:1)) NULL else y
      list(model = do.call(cv_prune, c(list(formula, data, rs_cv(length(y), K, strata = s), rule = select), dots))$tree)
    },
    function(object, newdata) {
      V <- predict(object$model, newdata); l <- object$model$levels
      if (is.null(l)) unname(V) else .class_prob(V, l)
    }, params = if (select == "none") list(cp = cp) else list())
}

#' Stability of a tree under resampling
#'
#' Repeats the whole learning procedure on random subsamples. Subsamples
#' without replacement are the default because bootstrap samples contain
#' duplicates: an internal cross-validation then sees copies of the held-out
#' observations in the training folds and selects trees that are too large.
#'
#' @param learner A [learner_tree()].
#' @param formula,data Model formula and data frame.
#' @param B Number of samples.
#' @param fraction Size of the subsamples relative to the data.
#' @param replace Draw bootstrap samples of the full size instead?
#' @param seed Random seed.
#' @return List with the frequency of the `root` variable, the proportion of
#'   trees that `use` each variable, the distribution of `leaves`, the root cut
#'   points `cuts`, the matrix of `importance` values and the standard
#'   deviation `pred_sd` of the prediction for every observation.
#' @examples
#' d <- sim_triage(300, seed = 1)
#' s <- tree_stability(learner_tree(0.02), death30 ~ . - los, d, B = 20, seed = 1)
#' s$root
#' s$use
#' @export
tree_stability <- function(learner, formula, data, B = 100, fraction = 0.632, replace = FALSE, seed = NULL) .with_seed(seed, {
  n <- nrow(data); size <- if (replace) n else round(fraction * n); r <- lapply(seq_len(B), function(b) {
    i <- sample.int(n, size, replace); f <- ml_fit(learner, formula, data[i, , drop = FALSE]); t <- .as_tree(f)
    p <- predict(f, data); list(root = t$nodes$split[1], cut = t$nodes$cut[1], use = names(t$info) %in% t$nodes$split,
      imp = tree_importance(t)[names(t$info)], leaves = sum(t$nodes$left == 0), p = if (is.matrix(p)) p[, 1] else p, v = names(t$info)) })
  v <- r[[1]]$v; root <- vapply(r, `[[`, "", "root")
  structure(list(root = sort(table(root), decreasing = TRUE) / B,
    use = sort(setNames(rowMeans(matrix(vapply(r, `[[`, logical(length(v)), "use"), length(v))), v), decreasing = TRUE),
    leaves = summary(vapply(r, `[[`, 0L, "leaves")), cuts = split(vapply(r, `[[`, 0, "cut"), root),
    importance = matrix(vapply(r, `[[`, numeric(length(v)), "imp"), length(v), dimnames = list(v, NULL)) |> t(),
    pred_sd = apply(vapply(r, `[[`, numeric(n), "p"), 1, sd), B = B), class = "omniml_stability_tree")
})

#' @export
print.omniml_stability_tree <- function(x, digits = 2, ...) {
  cat("Stability of a tree over", x$B, "resamples\n\nRoot variable:\n"); print(round(c(x$root), digits))
  cat("\nProportion of trees using the variable:\n"); print(round(x$use, digits))
  cat("\nNumber of leaves: median ", x$leaves[["Median"]], ", range ", x$leaves[["Min."]], "-", x$leaves[["Max."]],
      "\nAverage SD of the prediction: ", signif(mean(x$pred_sd), digits), "\n", sep = "")
  invisible(x)
}

# ---- model trees --------------------------------------------------------------------------------

#' Regression tree with linear models in the leaves
#'
#' A split is accepted if it lowers the Bayesian information criterion of the
#' Gaussian model; every leaf contains a (ridge) linear regression.
#'
#' @param formula,data Model formula and data frame without missing values.
#' @param split Names of the splitting variables; default: all numeric predictors.
#' @param maxdepth,minbucket Limits of the tree.
#' @param candidates Largest number of cut points (quantiles) per variable.
#' @param lambda Ridge penalty on the slopes, relative to the size of the leaf.
#' @param object,x A model tree.
#' @param newdata Data frame with the predictors.
#' @param ... Not used.
#' @return Object of class `omniml_modeltree`.
#' @examples
#' set.seed(1); d <- data.frame(x = runif(300, 0, 10))
#' d$y <- ifelse(d$x < 5, d$x, 10 - 2 * (d$x - 5)) + rnorm(300, sd = 0.5)
#' f <- model_tree(y ~ x, d)
#' f
#' @export
model_tree <- function(formula, data, split = NULL, maxdepth = 4, minbucket = 20, candidates = 30, lambda = 1e-6) {
  data <- .complete(formula, data)$data; d <- .xy(formula, data); y <- d$y; Z <- cbind("(Intercept)" = 1, d$X); q <- ncol(Z)
  if (is.null(split)) split <- all.vars(d$terms)[vapply(data[all.vars(d$terms)], is.numeric, NA)]
  if (minbucket <= q) stop("'minbucket' must exceed the number of coefficients")
  sc <- c(0, apply(d$X, 2, var)); sc[!is.finite(sc)] <- 0
  fit <- function(i) { G <- crossprod(Z[i, , drop = FALSE]) + diag(lambda * length(i) * sc + 1e-10, q)
    b <- drop(solve(G, crossprod(Z[i, , drop = FALSE], y[i]))); list(b = b, rss = sum((y[i] - Z[i, , drop = FALSE] %*% b)^2)) }
  bic <- function(rss, n) n * log(max(rss, 1e-300) / n)
  grow <- function(i, depth) {
    f <- fit(i); n <- length(i); node <- list(n = n, coef = f$b, rss = f$rss)
    if (depth == maxdepth || n < 2 * minbucket) return(node)
    best <- list(rss = Inf)
    for (v in split) { x <- data[[v]][i]
      cs <- unique(quantile(x, seq(0, 1, length.out = candidates + 2)[-c(1, candidates + 2)], names = FALSE))
      for (s in cs) { l <- x <= s; if (min(sum(l), sum(!l)) < minbucket) next
        r <- fit(i[l])$rss + fit(i[!l])$rss; if (r < best$rss) best <- list(rss = r, var = v, cut = s, left = l) } }
    if (!is.finite(best$rss) || bic(best$rss, n) + (q + 1) * log(n) >= bic(f$rss, n)) return(node)
    c(node, list(var = best$var, cut = best$cut, left = grow(i[best$left], depth + 1), right = grow(i[!best$left], depth + 1)))
  }
  structure(list(root = grow(seq_along(y), 0), terms = d$terms, xlev = d$xlev), class = "omniml_modeltree")
}

#' @rdname model_tree
#' @export
predict.omniml_modeltree <- function(object, newdata, ...) {
  Z <- cbind(1, .newx(object, newdata)); out <- numeric(nrow(Z))
  walk <- function(t, i) { if (!length(i)) return(invisible())
    if (is.null(t$var)) { out[i] <<- drop(Z[i, , drop = FALSE] %*% t$coef); return(invisible()) }
    l <- newdata[[t$var]][i] <= t$cut; walk(t$left, i[l]); walk(t$right, i[!l]) }
  ok <- stats::complete.cases(Z) & stats::complete.cases(as.data.frame(newdata)[.mt_vars(object$root)]); out[!ok] <- NA
  walk(object$root, which(ok)); out
}
.mt_vars <- function(t) if (is.null(t$var)) character(0) else unique(c(t$var, .mt_vars(t$left), .mt_vars(t$right)))

#' @rdname model_tree
#' @export
print.omniml_modeltree <- function(x, ...) {
  cat("Model tree with linear regressions in the leaves\n")
  show <- function(t, s, d) { cat(strrep("  ", d), s, "  n = ", t$n, sep = "")
    if (is.null(t$var)) cat("  y = ", paste(signif(t$coef, 3), c("", paste0("*", names(t$coef)[-1])), sep = "", collapse = " + "), " *\n", sep = "") else {
      cat("\n"); show(t$left, paste(t$var, "<=", signif(t$cut, 3)), d + 1); show(t$right, paste(t$var, ">", signif(t$cut, 3)), d + 1) } }
  show(x$root, "root", 0); invisible(x)
}
.mt_leaves <- function(t) if (is.null(t$var)) 1 else .mt_leaves(t$left) + .mt_leaves(t$right)

#' @rdname ml_learner
#' @export
learner_modeltree <- function(...) { dots <- list(...)
  ml_learner("model tree", function(formula, data) list(model = do.call(model_tree, c(list(formula, data), dots))),
             function(object, newdata) predict(object$model, newdata)) }
