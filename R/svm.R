# Sequential minimal optimisation for
#   min 1/2 a'Qa + p'a,  0 <= a <= C,  s'a fixed by the start,  Q[g, h] = s[g] s[h] K[idx[g], idx[h]]
# V = -s * gradient. With 'split' the pairs come from the same sign (the nu problems keep both sums).
.smo <- function(K, p, s, C, a, idx = seq_along(s), split = FALSE, tol = 1e-3, maxit = 1e5, trace = FALSE) {
  dK <- diag(K)[idx]; u <- drop(K %*% rowsum(c(a * s, numeric(nrow(K))), c(idx, seq_len(nrow(K))))[, 1]); v0 <- -s * p
  pos <- s > 0; up <- ifelse(pos, a < C, a > 0); lo <- ifelse(pos, a > 0, a < C); V <- v0 - u[idx]
  grp <- if (split) list(which(pos), which(!pos)) else list(seq_along(s)); obj <- function() sum(a * (p - s * (V - v0))) / 2 + sum(a * p) / 2
  tr <- if (trace) matrix(NA_real_, maxit, 4) ; it <- 0L; conv <- FALSE
  repeat {
    bi <- 0L; bg <- 0; gap <- -Inf
    for (g in grp) {
      Vg <- V[g]; Uu <- Vg; Uu[!up[g]] <- -Inf; i <- which.max(Uu); m <- Uu[i]; Ll <- Vg; Ll[!lo[g]] <- Inf; gap <- max(gap, m - min(Ll))
      if (!is.finite(m)) next
      d <- m - Ll; q <- dK[g[i]] + dK[g] - 2 * K[idx[g], idx[g[i]]]; q[q < 1e-12] <- 1e-12; z <- d * d / q; z[!(d > 0)] <- -Inf; j <- which.max(z)
      if (z[j] > bg) { bg <- z[j]; bi <- g[i]; bj <- g[j]; st <- d[j] / q[j] }
    }
    if (trace && it > 0) tr[it, ] <- c(it, -obj(), gap, sum(a > 0))
    if (gap < tol || bi == 0L) { conv <- TRUE; break }
    if (it >= maxit) break
    it <- it + 1L
    li <- if (pos[bi]) C[bi] - a[bi] else a[bi]; lj <- if (pos[bj]) a[bj] else C[bj] - a[bj]; st <- min(st, li, lj)
    a[bi] <- if (st == li) (if (pos[bi]) C[bi] else 0) else a[bi] + s[bi] * st
    a[bj] <- if (st == lj) (if (pos[bj]) 0 else C[bj]) else a[bj] - s[bj] * st
    for (h in c(bi, bj)) { up[h] <- if (pos[h]) a[h] < C[h] else a[h] > 0; lo[h] <- if (pos[h]) a[h] > 0 else a[h] < C[h] }
    u <- u + st * (K[, idx[bi]] - K[, idx[bj]]); V <- v0 - u[idx]
  }
  lev <- function(g) { f <- g[a[g] > 0 & a[g] < C[g]]; if (length(f)) return(mean(V[f])); x <- V[g][up[g]]; y <- V[g][lo[g]]
    mean(c(if (length(x)) max(x), if (length(y)) min(y))) }
  list(a = a, u = u, level = vapply(grp, lev, 0), objective = obj(), iter = it, converged = conv, gap = gap,
       trace = if (trace) setNames(as.data.frame(tr[seq_len(it), , drop = FALSE]), c("iter", "dual", "violation", "n_sv")))
}

.nu_start <- function(total, C) { a <- pmin(C, pmax(total - c(0, cumsum(C)[-length(C)]), 0)); if (sum(a) < total * (1 - 1e-9)) stop("'nu' is too large for these data"); a }

.svm_x <- function(formula, data, standardize) {
  d <- .xy(formula, data); if (anyNA(d$X) || anyNA(d$y)) stop("missing values are not allowed")
  ctr <- if (standardize) colMeans(d$X) else rep(0, ncol(d$X)); scl <- if (standardize) apply(d$X, 2, sd) else rep(1, ncol(d$X)); scl[scl == 0] <- 1
  list(X = sweep(sweep(d$X, 2, ctr), 2, scl, "/"), y = d$y, center = ctr, scale = scl, terms = d$terms, xlev = d$xlev, response = paste(deparse(formula[[2]]), collapse = ""))
}
.svm_new <- function(object, newdata) sweep(sweep(.newx(object, newdata), 2, object$center), 2, object$scale, "/")

.svm_object <- function(d, k, coef, b, extra, cl = "omniml_svm") { sv <- which(coef != 0)
  f <- c(list(coef = coef, b = b, sv = sv, Xsv = d$X[sv, , drop = FALSE], kernel = k,
              w = if (identical(attr(k, "type"), "linear")) drop(crossprod(d$X, coef))), extra, d[c("center", "scale", "terms", "xlev", "response")])
  structure(f, class = cl) }

#' Support vector machines
#'
#' Fits a support vector machine by sequential minimal optimisation. The pairs
#' of variables are chosen with second-order information (Fan, Chen and Lin 2005).
#'
#' `svm()` minimises `1/2 |w|^2 + sum(C_i * max(0, 1 - y_i f(x_i)))` with y in
#' \{-1, 1\}. `cost = Inf` gives the hard margin. With `nu` the problem
#' `1/2 |w|^2 - nu * rho + mean(slack)` is solved, and the solution is rescaled so
#' that the margins are again at -1 and 1; the equivalent cost is returned.
#'
#' `svr()` minimises `1/2 |w|^2 + cost * sum(max(0, |y - f(x)| - epsilon))`, or
#' with `nu` the problem in which the width of the tube is a variable:
#' `1/2 |w|^2 + cost * (nu * epsilon + mean(excess))` (libsvm uses the sum
#' instead of the mean, its cost corresponds to `cost / n`). The outcome is not
#' rescaled: `epsilon` and `cost` refer to the units of the outcome.
#'
#' `one_class_svm()` separates the data from the origin of the feature space;
#' `svdd()` finds the smallest ball in the feature space, with
#' `R^2 + cost * sum(excess)`; the default cost is `1 / (nu * n)`.
#'
#' `svm_kkt()` checks the Karush-Kuhn-Tucker conditions and the duality gap.
#'
#' @param formula Model formula; one-sided for `one_class_svm()` and `svdd()`.
#' @param data Data frame.
#' @param kernel Kernel, see [kernel_spec()].
#' @param cost Cost of a violation (`Inf`: hard margin).
#' @param nu Optional value in (0, 1] that replaces `cost` or `epsilon`.
#' @param epsilon Half width of the tube.
#' @param gamma,degree,coef0 Parameters of the kernel.
#' @param class_weight Factors `c(w0, w1)` of the cost of the two classes.
#' @param weights Optional factors of the cost of every observation.
#' @param standardize Standardise the predictors?
#' @param tol Tolerance of the optimality conditions.
#' @param maxit Largest number of iterations.
#' @param trace Keep the dual objective and the largest violation of every iteration?
#' @param object,x A fitted machine.
#' @param newdata Data frame with the predictors.
#' @param type `"class"`, or `"score"` for the value of the decision function.
#'   Regression always returns the predicted values.
#' @param grid Number of grid points per axis.
#' @param legend Draw a legend?
#' @param ... Graphical parameters.
#' @return An object of class `omniml_svm` with the dual solution `alpha`, the
#'   coefficients `coef` of the kernel expansion, the intercept `b`, the rows of
#'   the support vectors `sv`, the scores `fitted`, the weights `w` (linear
#'   kernel, standardised predictors), the primal and dual objective and the
#'   number of iterations. `plot()` draws the decision boundary and the margins
#'   (two predictors) or the tube (regression, one predictor).
#' @examples
#' d <- sim_moons(150, seed = 1)
#' f <- svm(y ~ ., d, cost = 10, gamma = 0.5)
#' f
#' svm_kkt(f)
#' plot(f, d)
#' g <- svr(dist ~ speed, cars, cost = 10, epsilon = 10)
#' plot(g, cars)
#' @export
svm <- function(formula, data, kernel = "rbf", cost = 1, nu = NULL, gamma = NULL, degree = 2, coef0 = 1, class_weight = NULL, weights = NULL,
                standardize = TRUE, tol = 1e-3, maxit = 1e5, trace = FALSE) {
  d <- .svm_x(formula, data, standardize); lev <- .two_levels(d$y); y <- 2 * .y01(d$y) - 1; n <- length(y)
  if (length(unique(y)) < 2) stop("both classes are needed"); if (is.null(nu) && (length(cost) != 1 || !(cost > 0))) stop("'cost' must be positive")
  k <- .kernel(kernel, gamma = gamma, degree = degree, coef0 = coef0); K <- k(d$X, d$X); w <- if (is.null(weights)) rep(1, n) else rep_len(weights, n)
  if (!is.null(class_weight)) w <- w * class_weight[(y > 0) + 1]
  if (any(w <= 0)) stop("the weights must be positive")
  if (is.null(nu)) {
    C <- cost * w; r <- .smo(K, rep(-1, n), y, C, numeric(n), tol = tol, maxit = maxit, trace = trace); a <- r$a; b <- r$level; u <- r$u; rho <- NULL
    if (!r$converged) { if (is.infinite(cost)) stop("no solution found: the classes are probably not separable (use a finite 'cost')")
      warning("the algorithm did not converge; increase 'maxit' or rescale the predictors") }
  } else {
    if (nu <= 0 || nu > 1) stop("'nu' must lie in (0, 1]")
    C <- w / n; a <- numeric(n); for (s in c(-1, 1)) a[y == s] <- .nu_start(nu / 2, C[y == s])
    r <- .smo(K, numeric(n), y, C, a, split = TRUE, tol = tol / n, maxit = maxit, trace = trace); if (!r$converged) warning("the algorithm did not converge")
    rho <- (r$level[2] - r$level[1]) / 2; if (rho <= 0) stop("the margin is zero: decrease 'nu'")
    a <- r$a / rho; b <- sum(r$level) / 2 / rho; u <- r$u / rho; C <- C / rho; cost <- 1 / (n * rho)
  }
  f <- u + b; q <- sum(a * y * u); xi <- pmax(0, 1 - y * f); pen <- if (all(is.finite(C))) sum(C * xi) else 0
  .svm_object(d, k, a * y, b, list(type = "classification", levels = lev, y = y, alpha = a, C = C, cost = cost, nu = nu, rho = rho, fitted = f, slack = xi, norm2 = q,
    primal = q / 2 + pen, dual = sum(a) - q / 2, iter = r$iter, converged = r$converged, trace = r$trace))
}

.two_levels <- function(y) if (is.factor(y) || is.character(y)) levels(factor(y)) else if (is.logical(y)) c("FALSE", "TRUE") else c("0", "1")

#' @rdname svm
#' @export
svr <- function(formula, data, kernel = "rbf", cost = 1, epsilon = 0.1, nu = NULL, gamma = NULL, degree = 2, coef0 = 1, standardize = TRUE, tol = 1e-3, maxit = 1e5,
                trace = FALSE) {
  d <- .svm_x(formula, data, standardize); y <- as.numeric(d$y); n <- length(y); if (epsilon < 0) stop("'epsilon' must be non-negative"); if (!(cost > 0) || is.infinite(cost)) stop("'cost' must be positive and finite")
  k <- .kernel(kernel, gamma = gamma, degree = degree, coef0 = coef0); K <- k(d$X, d$X); s <- rep(c(1, -1), each = n); idx <- c(seq_len(n), seq_len(n)); ty <- tol * max(sd(y), 1e-12)
  if (is.null(nu)) { C <- rep(cost, 2 * n); r <- .smo(K, c(epsilon - y, epsilon + y), s, C, numeric(2 * n), idx, tol = ty, maxit = maxit, trace = trace); b <- r$level
  } else { if (nu <= 0 || nu > 1) stop("'nu' must lie in (0, 1]")
    C <- rep(cost / n, 2 * n); a0 <- .nu_start(cost * nu / 2, rep(cost / n, n))
    r <- .smo(K, c(-y, y), s, C, c(a0, a0), idx, split = TRUE, tol = ty, maxit = maxit, trace = trace); b <- sum(r$level) / 2; epsilon <- max(0, (r$level[1] - r$level[2]) / 2) }
  if (!r$converged) warning("the algorithm did not converge; increase 'maxit' or rescale the variables")
  a <- r$a[seq_len(n)]; a2 <- r$a[n + seq_len(n)]; m <- pmin(a, a2); a <- a - m; a2 <- a2 - m; cf <- a - a2; f <- r$u + b; ex <- pmax(0, abs(y - f) - epsilon); q <- sum(cf * r$u)
  .svm_object(d, k, cf, b, list(type = "regression", y = y, alpha = a, alpha2 = a2, C = C[seq_len(n)], cost = cost, nu = nu, epsilon = epsilon, fitted = f, slack = ex, norm2 = q,
    primal = q / 2 + sum(C[seq_len(n)] * ex), dual = -q / 2 - epsilon * sum(a + a2) + sum(y * cf), iter = r$iter, converged = r$converged, trace = r$trace))
}

.one_sided <- function(formula) if (length(formula) == 3) formula[-2] else formula

.svm_x1 <- function(formula, data, standardize) { data$.one <- 0; f <- .one_sided(formula)
  if ("." %in% all.vars(f)) f <- reformulate(setdiff(names(data), c(".one", if (length(formula) == 3) all.vars(formula[[2]]))))
  .svm_x(as.formula(paste(".one ~", paste(deparse(f[[2]]), collapse = ""))), data, standardize) }

#' @rdname svm
#' @export
one_class_svm <- function(formula, data, kernel = "rbf", nu = 0.1, gamma = NULL, degree = 2, coef0 = 1, standardize = TRUE, tol = 1e-3, maxit = 1e5) {
  if (nu <= 0 || nu > 1) stop("'nu' must lie in (0, 1]"); d <- .svm_x1(formula, data, standardize); n <- nrow(d$X)
  k <- .kernel(kernel, gamma = gamma, degree = degree, coef0 = coef0); K <- k(d$X, d$X); C <- rep(1 / (nu * n), n)
  r <- .smo(K, numeric(n), rep(1, n), C, .nu_start(1, C), tol = tol / (nu * n), maxit = maxit); f <- r$u + r$level; q <- sum(r$a * r$u)
  .svm_object(d, k, r$a, r$level, list(type = "one-class", alpha = r$a, C = C, nu = nu, rho = -r$level, fitted = f, slack = pmax(0, -f), norm2 = q,
    primal = q / 2 + sum(C * pmax(0, -f)) + r$level, dual = -q / 2, iter = r$iter, converged = r$converged))
}

#' @rdname svm
#' @export
svdd <- function(formula, data, kernel = "rbf", nu = 0.1, cost = NULL, gamma = NULL, degree = 2, coef0 = 1, standardize = TRUE, tol = 1e-4, maxit = 1e5) {
  d <- .svm_x1(formula, data, standardize); n <- nrow(d$X); if (is.null(cost)) cost <- 1 / (nu * n); if (cost * n < 1) stop("'cost' must be at least 1 / n")
  k <- .kernel(kernel, gamma = gamma, degree = degree, coef0 = coef0); K <- k(d$X, d$X); C <- rep(cost, n)
  r <- .smo(2 * K, -diag(K), rep(1, n), C, .nu_start(1, C), tol = tol, maxit = maxit); q <- sum(r$a * r$u) / 2; dist2 <- diag(K) - r$u + q; R2 <- r$level + q
  .svm_object(d, k, r$a, NA_real_, list(type = "svdd", alpha = r$a, C = C, cost = cost, nu = nu, center2 = q, R2 = R2, fitted = R2 - dist2, slack = pmax(0, dist2 - R2),
    primal = R2 + sum(C * pmax(0, dist2 - R2)), dual = sum(r$a * diag(K)) - q, iter = r$iter, converged = r$converged))
}

#' @rdname svm
#' @export
predict.omniml_svm <- function(object, newdata, type = c("class", "score"), ...) {
  type <- match.arg(type); X <- .svm_new(object, newdata); Kn <- object$kernel(X, object$Xsv); s <- drop(Kn %*% object$coef[object$sv]); names(s) <- NULL
  s <- if (object$type == "svdd") { kd <- vapply(seq_len(nrow(X)), function(i) object$kernel(X[i, , drop = FALSE], X[i, , drop = FALSE])[1], 0); object$R2 - (kd - 2 * s + object$center2) } else s + object$b
  if (type == "score" || object$type == "regression") return(s)
  if (object$type == "classification") factor(object$levels[(s > 0) + 1], object$levels) else factor(c("outlier", "regular")[(s >= 0) + 1], c("regular", "outlier"))
}

#' @export
print.omniml_svm <- function(x, digits = 4, ...) {
  n <- length(x$coef); bd <- sum((x$alpha > 0 & x$alpha >= x$C) | (!is.null(x$alpha2) & x$alpha2 >= x$C & x$alpha2 > 0))
  cat("Support vector machine (", x$type, "), ", .kernel_label(x$kernel), " kernel\n", sep = "")
  cat("  support vectors: ", length(x$sv), " of ", n, " (", bd, " at the upper bound)\n", sep = "")
  p <- c(cost = if (!is.null(x$cost)) x$cost, nu = x$nu, epsilon = x$epsilon, radius = if (!is.null(x$R2)) sqrt(max(x$R2, 0)), "margin width" = if (x$type == "classification") 2 / sqrt(x$norm2))
  cat("  ", paste(names(p), "=", signif(p, digits), collapse = ", "), "\n", sep = "")
  if (x$type == "classification") cat("  training error: ", signif(mean(x$y * x$fitted <= 0), digits), "\n", sep = "")
  if (x$type == "regression") cat("  training RMSE: ", signif(sqrt(mean((x$y - x$fitted)^2)), digits), "\n", sep = "")
  cat("  ", x$iter, " iterations", if (!x$converged) " (not converged)", "\n", sep = ""); invisible(x)
}

#' @rdname svm
#' @export
svm_kkt <- function(object) {
  if (!inherits(object, "omniml_svm") || object$type != "classification") stop("a classification machine is required")
  a <- object$alpha; C <- object$C; m <- object$y * object$fitted; g <- factor(ifelse(a == 0, "alpha = 0", ifelse(a < C, "0 < alpha < C", "alpha = C")), c("alpha = 0", "0 < alpha < C", "alpha = C"))
  v <- ifelse(a == 0, pmax(0, 1 - m), ifelse(a < C, abs(m - 1), pmax(0, m - 1))); s <- function(f, x) vapply(split(x, g), function(z) if (length(z)) f(z) else NA_real_, 0)
  list(cases = data.frame(n = as.integer(table(g)), min_margin = s(min, m), max_margin = s(max, m), errors = as.integer(tapply(m <= 0, g, sum, default = 0)), max_violation = s(max, v), row.names = levels(g)),
       balance = sum(a * object$y), primal = object$primal, dual = object$dual, gap = object$primal - object$dual)
}

#' @rdname svm
#' @export
plot.omniml_svm <- function(x, data, grid = 150, legend = TRUE, ...) {
  v <- all.vars(x$terms); sv <- seq_len(nrow(data)) %in% x$sv
  if (x$type == "regression") {
    if (length(v) != 1) stop("one numeric predictor is required")
    y <- x$response; yv <- eval(str2lang(y), data, environment(x$terms)); a <- .arg(list(...), list(xlab = v, ylab = y, col = "gray40")); do.call(plot, c(list(data[[v]], yv, pch = ifelse(sv, 16, 1)), a))
    g <- seq(min(data[[v]]), max(data[[v]]), length.out = 300); f <- predict(x, setNames(data.frame(g), v))
    lines(g, f, lwd = 2, col = .pal[1]); lines(g, f + x$epsilon, lty = 2, col = .pal[1]); lines(g, f - x$epsilon, lty = 2, col = .pal[1])
    if (legend) legend("topleft", c(.lab("fit"), .lab("tube"), .lab("sv")), lty = c(1, 2, NA), lwd = c(2, 1, NA), pch = c(NA, NA, 16), col = c(.pal[1], .pal[1], a$col), bg = "white", box.col = NA, inset = 0.01, cex = 0.8)
    return(invisible(x)) }
  if (length(v) != 2 || !all(vapply(data[v], is.numeric, NA))) stop("two numeric predictors are required")
  a <- .arg(list(...), list(xlab = v[1], ylab = v[2])); r <- list(a$xlim %||% extendrange(data[[v[1]]], f = 0.06), a$ylim %||% extendrange(data[[v[2]]], f = 0.06))
  g <- lapply(r, function(z) seq(z[1], z[2], length.out = grid)); S <- matrix(predict(x, setNames(expand.grid(g), v), "score"), grid); two <- x$type == "classification"
  k <- if (two) (x$y > 0) + 1L else rep(1L, nrow(data)); a$xlim <- a$ylim <- NULL
  do.call(graphics::image, c(list(g[[1]], g[[2]], (S > 0) + 1, zlim = 1:2, useRaster = TRUE, col = if (two) c(adjustcolor(.pal[1], 0.15), adjustcolor(.pal[2], 0.15)) else c(adjustcolor(.pal[2], 0.15), adjustcolor(.pal[1], 0.15))), a))
  points(data[[v[1]]], data[[v[2]]], pch = c(1, 16)[k], col = .pal[k], cex = 0.75)
  points(data[[v[1]]][sv], data[[v[2]]][sv], pch = 1, cex = 1.7, col = "gray25")
  graphics::contour(g[[1]], g[[2]], S, levels = 0, add = TRUE, lwd = 2, drawlabels = FALSE); if (two) graphics::contour(g[[1]], g[[2]], S, levels = c(-1, 1), add = TRUE, lty = 2, drawlabels = FALSE)
  box(); if (legend) legend("topright", c(.lab("boundary"), if (two) .lab("margin"), .lab("sv")), lty = c(1, if (two) 2, NA), lwd = c(2, if (two) 1, NA), pch = c(NA, if (two) NA, 1), pt.cex = 1.7,
    col = c("black", if (two) "black", "gray25"), bg = "white", cex = 0.75)
  invisible(x)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

#' Linear support vector machines for large data
#'
#' Minimises `penalty(w) + cost * sum(loss(y_i * f(x_i)))` without a kernel matrix.
#' The penalty is `1/2 |w|^2` (`"l2"`) or `sum(|w|)` (`"l1"`).
#'
#' * hinge loss, `method = "dcd"`: dual coordinate descent (Hsieh et al. 2008).
#' * hinge loss, `method = "pegasos"`: stochastic subgradient steps (Shalev-Shwartz et al. 2011).
#'   Both methods treat the intercept as the weight of a constant predictor, so
#'   that it is penalised as well.
#' * squared hinge loss, `"l2"`: Newton's method; `"l1"`: accelerated proximal
#'   gradient steps. The intercept is not penalised.
#'
#' @param formula,data Model formula and data frame.
#' @param cost Cost of a violation.
#' @param loss `"hinge"` or `"squared_hinge"`.
#' @param penalty `"l2"` or `"l1"` (squared hinge loss only).
#' @param method Algorithm for the hinge loss.
#' @param class_weight Factors `c(w0, w1)` of the cost of the two classes.
#' @param standardize Standardise the predictors?
#' @param epochs Largest number of passes over the data (or iterations).
#' @param tol Tolerance.
#' @param seed Random seed.
#' @param object A fitted machine.
#' @param newdata Data frame.
#' @param type `"class"` or `"score"`.
#' @param ... Not used.
#' @return An object of class `omniml_linsvm` with `w`, `b`, the objective after
#'   every pass (`history`) and, for `"dcd"`, the dual solution `alpha`.
#' @examples
#' d <- sim_patients(500, seed = 1)
#' f <- linear_svm(event5y ~ ., d, cost = 0.01, loss = "squared_hinge", penalty = "l1")
#' sum(f$w != 0)
#' @export
linear_svm <- function(formula, data, cost = 1, loss = c("hinge", "squared_hinge"), penalty = c("l2", "l1"), method = c("dcd", "pegasos"), class_weight = NULL, standardize = TRUE,
                       epochs = 200, tol = 1e-3, seed = 1) {
  loss <- match.arg(loss); penalty <- match.arg(penalty); method <- match.arg(method); d <- .svm_x(formula, data, standardize); lev <- .two_levels(d$y); y <- 2 * .y01(d$y) - 1
  X <- d$X; n <- nrow(X); p <- ncol(X); C <- rep(cost, n); if (!is.null(class_weight)) C <- C * class_weight[(y > 0) + 1]; al <- NULL; h <- numeric(0); nm <- colnames(X)
  if (loss == "hinge") {
    if (penalty == "l1") stop("the l1 penalty is available for the squared hinge loss"); Z <- cbind(X, 1) * y; obj <- function(w) sum(w^2) / 2 + sum(C * pmax(0, 1 - Z %*% w)); w <- numeric(p + 1)
    .with_seed(seed, if (method == "dcd") {
      Zt <- t(Z); Q <- colSums(Zt^2); al <- numeric(n)
      for (e in seq_len(epochs)) { v <- 0
        for (i in sample.int(n)) { G <- sum(Zt[, i] * w) - 1; pg <- if (al[i] == 0) min(G, 0) else if (al[i] == C[i]) max(G, 0) else G
          if (pg != 0) { v <- max(v, abs(pg)); a <- min(max(al[i] - G / Q[i], 0), C[i]); w <- w + (a - al[i]) * Zt[, i]; al[i] <- a } }
        h <- c(h, obj(w)); if (v < tol) break }
    } else { lam <- 1 / (n * mean(C)); cw <- C / mean(C); Zt <- t(Z); t <- 0; avg <- w
      for (e in seq_len(epochs)) { for (i in sample.int(n)) { t <- t + 1; eta <- 1 / (lam * (t + 10)); v <- sum(Zt[, i] * w) < 1; w <- (1 - eta * lam) * w; if (v) w <- w + eta * cw[i] * Zt[, i]; avg <- avg + (w - avg) * 2 / (t + 1) }
        h <- c(h, obj(avg)) }
      w <- avg })
    b <- w[p + 1]; w <- w[seq_len(p)]
  } else {
    A <- cbind(X, 1); obj <- function(w) (if (penalty == "l2") sum(w[seq_len(p)]^2) / 2 else sum(abs(w[seq_len(p)]))) + sum(C * pmax(0, 1 - y * drop(A %*% w))^2)
    w <- numeric(p + 1)
    if (penalty == "l2") { P <- diag(c(rep(1, p), 1e-10), p + 1)
      for (e in seq_len(epochs)) { r <- pmax(0, 1 - y * drop(A %*% w)); g <- drop(P %*% w) - 2 * drop(crossprod(A, C * y * r)); o <- obj(w); h <- c(h, o); if (sqrt(sum(g^2)) < tol * 1e-3 * max(1, sum(C))) break
        s <- r > 0; st <- solve(P + 2 * crossprod(A[s, , drop = FALSE] * sqrt(C[s])), g); t <- 1; while (obj(w - t * st) > o - 1e-4 * t * sum(g * st) && t > 1e-10) t <- t / 2; w <- w - t * st }
    } else { sm <- function(w) sum(C * pmax(0, 1 - y * drop(A %*% w))^2); L <- 2 * max(C) * max(svd(A, 0, 0)$d)^2; z <- w; t <- 1
      for (e in seq_len(max(epochs, 5000))) { g <- -2 * drop(crossprod(A, C * y * pmax(0, 1 - y * drop(A %*% z)))); u <- z - g / L; k <- seq_len(p); u[k] <- sign(u[k]) * pmax(abs(u[k]) - 1 / L, 0)
        if (sum((z - u) * (u - w)) > 0) t <- 1; t1 <- (1 + sqrt(1 + 4 * t^2)) / 2; z <- u + (t - 1) / t1 * (u - w); dl <- max(abs(u - w)); w <- u; t <- t1; h <- c(h, obj(w)); if (dl < tol * 1e-4) break } }
    b <- w[p + 1]; w <- w[seq_len(p)]
  }
  structure(c(list(w = setNames(w, nm), b = b, alpha = al, history = h, cost = cost, loss = loss, penalty = penalty, levels = lev, fitted = drop(X %*% w) + b, y = y), d[c("center", "scale", "terms", "xlev")]), class = "omniml_linsvm")
}

#' @rdname linear_svm
#' @export
predict.omniml_linsvm <- function(object, newdata, type = c("class", "score"), ...) { type <- match.arg(type)
  s <- as.vector(.svm_new(object, newdata) %*% object$w) + object$b; if (type == "score") s else factor(object$levels[(s > 0) + 1], object$levels) }

#' @export
print.omniml_linsvm <- function(x, digits = 4, ...) { cat("Linear support vector machine: ", x$loss, " loss, ", x$penalty, " penalty, cost = ", signif(x$cost, digits), "\n", sep = "")
  cat("  nonzero weights: ", sum(x$w != 0), " of ", length(x$w), ", training error: ", signif(mean(x$y * x$fitted <= 0), digits), "\n", sep = ""); invisible(x) }

#' Probabilities from scores
#'
#' Fits a function that turns the scores of a classifier into probabilities. The
#' scores must come from data that were not used to fit the classifier.
#'
#' @param y Binary outcome.
#' @param score Scores.
#' @param method `"platt"`: logistic function with Platt's smoothed targets;
#'   `"isotonic"`: isotonic regression, interpolated linearly; `"beta"`: beta calibration
#'   (logistic regression on the logarithms of the probability and its complement);
#'   `"binning"`: observed frequencies in quantile bins.
#' @param bins Number of bins for `"binning"`.
#' @return A function of a vector of scores. For `"platt"` the attribute `"coef"`
#'   holds A and B of `1 / (1 + exp(A * score + B))`.
#' @examples
#' set.seed(1); s <- rnorm(500); y <- rbinom(500, 1, plogis(2 * s - 1))
#' f <- score_calibrator(y, s); attr(f, "coef")
#' score_calibrator(y, s, "isotonic")(c(-2, 0, 2))
#' @export
score_calibrator <- function(y, score, method = c("platt", "isotonic", "beta", "binning"), bins = 10) {
  method <- match.arg(method); y <- .y01(y); if (length(y) != length(score) || anyNA(score)) stop("'y' and 'score' must have the same length without missing values")
  if (length(unique(y)) < 2) stop("both classes are needed")
  if (method == "platt") { n1 <- sum(y); n0 <- sum(1 - y); t <- ifelse(y == 1, (n1 + 1) / (n1 + 2), 1 / (n0 + 2)); s <- max(sd(score), 1e-12)
    cf <- glm.fit(cbind(1, score / s), t, family = stats::quasibinomial(), control = list(maxit = 100))$coefficients / c(1, s); force(cf)
    return(structure(function(score) plogis(cf[[1]] + cf[[2]] * score), coef = c(A = -cf[[2]], B = -cf[[1]]))) }
  if (method == "beta") { if (any(score < 0 | score > 1)) stop("beta calibration needs probabilities"); g <- function(p) { p <- pmin(pmax(p, 1e-9), 1 - 1e-9); cbind(log(p), -log(1 - p)) }; X <- g(score); fit <- function(k) glm.fit(cbind(1, X[, k, drop = FALSE]), y, family = stats::binomial(), control = list(maxit = 100))$coefficients
    b <- fit(1:2); cf <- if (b[2] < 0) c(fit(2)[1], 0, fit(2)[2]) else if (b[3] < 0) c(fit(1), 0) else b; names(cf) <- c("c", "a", "b"); return(structure(function(score) plogis(cf[[1]] + drop(g(score) %*% cf[2:3])), coef = cf)) }
  if (method == "binning") { b <- unique(quantile(score, seq(0, 1, length.out = bins + 1))); k <- findInterval(score, b, all.inside = TRUE); m <- tapply(y, factor(k, seq_len(max(length(b) - 1, 1))), mean); return(function(score) as.numeric(m[findInterval(score, b, all.inside = TRUE)])) }
  o <- order(score); s <- score[o]; f <- stats::isoreg(s, ave(y[o], s))$yf; u <- !duplicated(s); s <- s[u]; f <- f[u]
  function(score) if (length(s) == 1) rep(f, length(score)) else stats::approx(s, f, score, rule = 2, ties = mean)$y
}

#' Learners based on kernels
#'
#' @param kernel,cost,gamma,degree,coef0,class_weight,epsilon See [svm()].
#' @param calibrate Probabilities of `learner_svm()`: `"platt"` and `"isotonic"`
#'   calibrate the scores of an internal cross-validation. `"none"` returns
#'   `plogis(score)`, which has the threshold 0.5 at the decision boundary but is
#'   not a calibrated probability; use it with the error rate or the AUC only.
#' @param folds,seed Folds and seed of the internal cross-validation.
#' @param lambda Penalty of [kernel_ridge()] or [kernel_logistic()].
#' @return A learner.
#' @examples
#' d <- sim_moons(200, seed = 1)
#' f <- ml_fit(learner_svm(cost = 1, gamma = 1, calibrate = "platt"), y ~ ., d)
#' plot_regions(f, d)
#' @export
learner_svm <- function(kernel = "rbf", cost = 1, gamma = NULL, degree = 2, coef0 = 1, class_weight = NULL, calibrate = c("none", "platt", "isotonic"), folds = 5, seed = 1) {
  calibrate <- match.arg(calibrate); force(kernel); fit1 <- function(formula, data) svm(formula, data, kernel, cost, gamma = gamma, degree = degree, coef0 = coef0, class_weight = class_weight)
  ml_learner("support vector machine", function(formula, data) { data <- .complete(formula, data)$data; m <- fit1(formula, data); cal <- plogis
    if (calibrate != "none") { y <- (m$y > 0) * 1; s <- numeric(length(y)); g <- .with_seed(seed, { g <- integer(length(y)); for (v in 0:1) g[y == v] <- .resample_vec(rep_len(seq_len(folds), sum(y == v))); g })
      for (k in seq_len(folds)) s[g == k] <- predict(fit1(formula, data[g != k, , drop = FALSE]), data[g == k, , drop = FALSE], "score")
      cal <- score_calibrator(y, s, calibrate) }
    list(model = m, calibrator = cal) },
    function(object, newdata) object$calibrator(predict(object$model, newdata, "score")),
    params = c(list(kernel = if (is.character(kernel)) kernel else "custom", cost = cost), if (!is.null(gamma)) list(gamma = gamma), if (calibrate != "none") list(calibrate = calibrate)))
}

#' @rdname learner_svm
#' @export
learner_svr <- function(kernel = "rbf", cost = 1, epsilon = 0.1, gamma = NULL, degree = 2, coef0 = 1) { force(kernel)
  ml_learner("support vector regression", function(formula, data) list(model = svr(formula, data, kernel, cost, epsilon, gamma = gamma, degree = degree, coef0 = coef0)),
    function(object, newdata) predict(object$model, newdata), params = c(list(kernel = if (is.character(kernel)) kernel else "custom", cost = cost, epsilon = epsilon), if (!is.null(gamma)) list(gamma = gamma))) }

#' @rdname learner_svm
#' @export
learner_kridge <- function(kernel = "rbf", lambda = 1, gamma = NULL, degree = 2, coef0 = 1) { force(kernel)
  ml_learner("kernel ridge regression", function(formula, data) list(model = kernel_ridge(formula, data, kernel, lambda, gamma = gamma, degree = degree, coef0 = coef0)),
    function(object, newdata) predict(object$model, newdata), params = c(list(lambda = lambda), if (!is.null(gamma)) list(gamma = gamma))) }

#' @rdname learner_svm
#' @export
learner_klogistic <- function(kernel = "rbf", lambda = 1, gamma = NULL, degree = 2, coef0 = 1) { force(kernel)
  ml_learner("kernel logistic regression", function(formula, data) list(model = kernel_logistic(formula, data, kernel, lambda, gamma = gamma, degree = degree, coef0 = coef0)),
    function(object, newdata) predict(object$model, newdata), params = c(list(lambda = lambda), if (!is.null(gamma)) list(gamma = gamma))) }
