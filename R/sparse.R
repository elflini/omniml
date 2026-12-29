# ---- penalised regression -------------------------------------------------------------

# coordinate descent; columns of X have sum of squares n, y is centred; pf: penalty factors
.sp_cd <- function(X, y, lambda, pf, pen, gam, alpha, b, G = NULL, cy = drop(crossprod(X, y)) / length(y), tol = 1e-9, maxit = 1e4) { n <- length(y); l1 <- lambda * alpha * pf; l2 <- lambda * (1 - alpha) * pf; v <- 1 + l2; A <- which(b != 0 | pf == 0)
  up <- function(z, l, v) { a <- abs(z); if (pen == "lasso") return(if (a <= l) 0 else sign(z) * (a - l) / v); if (a <= l) return(0); if (pen == "mcp") return(if (a <= gam * l * v) sign(z) * (a - l) / (v - 1 / gam) else z / v); if (a <= l * (1 + v)) sign(z) * (a - l) / v else if (a <= gam * l * v) sign(z) * max(a - gam * l / (gam - 1), 0) / (v - 1 / (gam - 1)) else z / v }
  reg <- function(b, l) { a <- abs(b); if (pen == "lasso") rep(1, length(b)) else if (pen == "mcp") ifelse(a <= gam * l, 2, 3) else ifelse(a <= l, 1, ifelse(a <= gam * l, 2, 3)) }   # slope of the penalty: constant, decreasing, zero
  s0 <- sqrt(sum(y^2) / n); for (o in 1:200) { if (length(A)) { XA <- if (is.null(G)) X[, A, drop = FALSE]; H <- if (is.null(G)) crossprod(XA) / n else G[A, A, drop = FALSE]; bA <- b[A]; cA <- cy[A]; gA <- cA - drop(H %*% bA); lA <- l1[A]; vA <- v[A]
      for (it in seq_len(maxit)) { d <- 0; for (k in seq_along(A)) { e <- up(gA[k] + bA[k], lA[k], vA[k]) - bA[k]; if (e != 0) { gA <- gA - e * H[, k]; bA[k] <- bA[k] + e; if (abs(e) > d) d <- abs(e) } }; if (d <= tol * s0) break
        if (pen == "lasso" && it %% 3 == 1) { S <- which(bA != 0); while (length(S) && (length(S) < n || alpha < 1)) { R <- tryCatch(chol(H[S, S, drop = FALSE] + diag(l2[A[S]], length(S))), error = function(e) NULL); if (is.null(R)) break; w <- backsolve(R, backsolve(R, cA[S] - lA[S] * sign(bA[S]), transpose = TRUE)); if (!all(is.finite(w))) break
            h <- sign(w) != sign(bA[S]); if (!any(h)) { bA[S] <- w; break }; q <- ifelse(h, bA[S] / (bA[S] - w), Inf); m <- which.min(q); bA[S] <- bA[S] + q[m] * (w - bA[S]); bA[S[m]] <- 0; S <- S[bA[S] != 0] }; gA <- cA - drop(H %*% bA)   # step to the first change of sign
        } else if (it %% 4 == 1) { S <- which(bA != 0); if (length(S) && length(S) < n) { z <- reg(bA[S], lA[S]); c1 <- if (pen == "mcp") 1 / gam else 1 / (gam - 1); c0 <- lA[S] * c(1, if (pen == "mcp") 1 else gam / (gam - 1), 0)[z]; R <- tryCatch(chol(H[S, S, drop = FALSE] + diag(l2[A[S]] - ifelse(z == 2, c1, 0), length(S))), error = function(e) NULL)
          if (!is.null(R)) { w <- backsolve(R, backsolve(R, cA[S] - c0 * sign(bA[S]), transpose = TRUE)); if (all(is.finite(w)) && all(sign(w) == sign(bA[S])) && all(reg(w, lA[S]) == z)) { bA[S] <- w; gA <- cA - drop(H[, S, drop = FALSE] %*% w) } } } } }; b[A] <- bA }
    g <- abs(if (is.null(G)) cy - drop(crossprod(X, X %*% b)) / n else cy - drop(G %*% b)); V <- setdiff(which(g > l1 + tol * s0 & b == 0), A); if (!length(V)) break; A <- sort(c(A[b[A] != 0 | pf[A] == 0], V)) }; b }
.sp_std <- function(X) { m <- colMeans(X); s <- sqrt(colMeans(sweep(X, 2, m)^2)); s[s < 1e-12] <- 1; list(Z = sweep(sweep(X, 2, m), 2, s, "/"), center = m, scale = s) }

#' Sparse linear regression: lasso, elastic net, SCAD and MCP
#'
#' Minimises `sum((y - b0 - x b)^2) / (2 n) + sum(penalty(b_j))` for standardised variables (mean 0, average square 1) by coordinate descent with an active set. `cv_sparse()` chooses the penalty
#' by cross-validation; adaptive weights are computed again in every training part.
#'
#' @param x Numeric matrix or data frame.
#' @param y Numeric outcome.
#' @param lambda Decreasing sequence of penalties; default: `nlambda` values from the smallest value that removes all variables down to `ratio` times this value.
#' @param penalty `"lasso"`, `"mcp"` or `"scad"`.
#' @param alpha Elastic net parameter (1: no ridge part).
#' @param gamma Concavity; default 3 (MCP) and 3.7 (SCAD).
#' @param weights Penalty factors (0: not penalised) or `"adaptive"`: `1 / |b|^power` with ridge estimates `b` (cross-validated lasso-scale ridge) of the standardised variables.
#' @param power Exponent of the adaptive weights.
#' @param nlambda,ratio Length and range of the default sequence.
#' @param dfmax The path stops at the first penalty with at least this number of nonzero coefficients (not for `cv_sparse()`).
#' @param folds Number of folds or a vector of fold numbers.
#' @param seed Random seed.
#' @param object,... A fitted object; graphical parameters.
#' @param newdata New observations.
#' @param s `"min"`, `"1se"`, or the value of the penalty (nearest value of the sequence).
#' @return `sparse_path()`: object of class `omniml_sparse` with `lambda`, the coefficients `beta` (variables x penalties, original units), the intercepts `b0`, the coefficients `std` of the standardised variables and the number `df` of nonzero
#'   coefficients; `cv_sparse()`: additionally `cvm`, `cvse`, `lambda_min` and `lambda_1se`.
#' @examples
#' d <- sim_sparse(100, 30, 3, seed = 1); f <- cv_sparse(d$x, d$y, seed = 1); f; plot(f)
#' which(coef(f, "1se")[-1] != 0)
#' @export
sparse_path <- function(x, y, lambda = NULL, penalty = c("lasso", "mcp", "scad"), alpha = 1, gamma = NULL, weights = NULL, power = 1, nlambda = 60, ratio = if (nrow(x) > ncol(x)) 1e-3 else 0.02, dfmax = Inf) { .same_length(x = x, y = y); penalty <- match.arg(penalty); X <- as.matrix(x); n <- nrow(X); p <- ncol(X); if (is.null(gamma)) gamma <- if (penalty == "scad") 3.7 else 3; if (penalty != "lasso" && gamma <= 1 + (penalty == "scad")) stop("'gamma' is too small"); if (alpha <= 0 || alpha > 1) stop("'alpha' must be in (0, 1]"); s <- .sp_std(X); my <- mean(y); r <- y - my
  pf <- if (is.null(weights)) rep(1, p) else if (identical(weights, "adaptive")) { b <- .ridge_gcv(s$Z, r); 1 / pmax(abs(b), 1e-8)^power } else weights; if (length(pf) != p || any(pf < 0)) stop("'weights' needs one non-negative value per variable"); if (!is.null(weights)) pf <- pf * p / sum(pf)
  if (is.null(lambda)) { r0 <- if (any(pf == 0)) stats::lm.fit(s$Z[, pf == 0, drop = FALSE], r)$residuals else r; mx <- max((abs(drop(crossprod(s$Z, r0))) / n / pf)[pf > 0]) / alpha * (1 + 1e-10); lambda <- exp(seq(log(mx), log(mx * ratio), length.out = nlambda)) } else lambda <- sort(lambda, decreasing = TRUE)
  B <- matrix(0, p, length(lambda), dimnames = list(colnames(X), NULL)); b <- numeric(p); G <- if (p <= 500) crossprod(s$Z) / n; cy <- drop(crossprod(s$Z, r)) / n; for (i in seq_along(lambda)) { B[, i] <- b <- .sp_cd(s$Z, r, lambda[i], pf, penalty, gamma, alpha, b, G, cy); if (sum(b != 0) >= dfmax) { lambda <- lambda[seq_len(i)]; B <- B[, seq_len(i), drop = FALSE]; break } }; O <- B / s$scale; structure(list(lambda = lambda, beta = O, b0 = my - colSums(O * s$center), std = B, df = colSums(B != 0), penalty = penalty, weights = pf), class = "omniml_sparse") }
.ridge_gcv <- function(Z, r) { n <- nrow(Z); s <- svd(Z); k <- s$d > 1e-10 * s$d[1]; d <- s$d[k]; u <- drop(crossprod(s$u[, k, drop = FALSE], r)); l <- exp(seq(log(max(d)^2 * 1e-5), log(max(d)^2 * 10), length.out = 60)); g <- vapply(l, function(a) { h <- d^2 / (d^2 + a); (sum(r^2) - sum(u^2) + sum(((1 - h) * u)^2)) / (n - 1 - sum(h))^2 }, 0); a <- l[which.min(g)]; drop(s$v[, k, drop = FALSE] %*% (d / (d^2 + a) * u)) }

#' @rdname sparse_path
#' @export
cv_sparse <- function(x, y, lambda = NULL, ..., folds = 10, seed = NULL) .with_seed(seed, { X <- as.matrix(x); n <- nrow(X); f <- sparse_path(X, y, lambda, ...); if (length(folds) == 1) folds <- sample(rep_len(seq_len(folds), n)); E <- vapply(sort(unique(folds)), function(k) { g <- sparse_path(X[folds != k, , drop = FALSE], y[folds != k], f$lambda, ...); colMeans((y[folds == k] - sweep(X[folds == k, , drop = FALSE] %*% g$beta, 2, g$b0, "+"))^2) }, numeric(length(f$lambda))); f$cvm <- rowMeans(E); f$cvse <- apply(E, 1, sd) / sqrt(ncol(E)); i <- which.min(f$cvm); f$lambda_min <- f$lambda[i]; f$lambda_1se <- max(f$lambda[f$cvm <= f$cvm[i] + f$cvse[i]]); f$folds <- folds; f })

.sp_index <- function(o, s) { if (is.character(s)) { if (is.null(o$cvm)) stop("use cv_sparse() or give a number"); s <- if (s == "min") o$lambda_min else if (s == "1se") o$lambda_1se else stop("unknown 's'") }; vapply(s, function(v) which.min(abs(log(o$lambda / v))), 0L) }
#' @rdname sparse_path
#' @export
coef.omniml_sparse <- function(object, s = "min", ...) { i <- .sp_index(object, s); drop(rbind("(Intercept)" = object$b0[i], object$beta[, i, drop = FALSE])) }
#' @rdname sparse_path
#' @export
predict.omniml_sparse <- function(object, newdata, s = "min", ...) { i <- .sp_index(object, s); drop(sweep(as.matrix(newdata) %*% object$beta[, i, drop = FALSE], 2, object$b0[i], "+")) }
#' @rdname sparse_path
#' @export
print.omniml_sparse <- function(x, ...) { cat("Sparse regression (", x$penalty, "), ", length(x$lambda), " penalties, ", nrow(x$beta), " variables\n", sep = ""); if (!is.null(x$cvm)) { i <- c(which.min(x$cvm), match(x$lambda_1se, x$lambda)); print(data.frame(rule = c("min", "1se"), lambda = signif(x$lambda[i], 4), cv_mse = signif(x$cvm[i], 4), se = signif(x$cvse[i], 3), nonzero = x$df[i]), row.names = FALSE) }; invisible(x) }
#' @rdname sparse_path
#' @export
plot.omniml_sparse <- function(x, ...) { l <- log(x$lambda); if (is.null(x$cvm)) { a <- .arg(list(...), list(type = "l", lty = 1, lwd = 1.5, col = .pal, xlab = "log(lambda)", ylab = .lab("stdcoef"))); do.call(graphics::matplot, c(list(l, t(x$std)), a)); abline(h = 0, lty = 3) } else { a <- .arg(list(...), list(pch = 16, cex = 0.7, col = .pal[1], xlab = "log(lambda)", ylab = .lab("cverr"), ylim = range(x$cvm - x$cvse, x$cvm + x$cvse))); do.call(plot, c(list(l, x$cvm), a)); segments(l, x$cvm - x$cvse, l, x$cvm + x$cvse, col = "grey60"); abline(v = log(c(x$lambda_min, x$lambda_1se)), lty = 3:2) }; invisible(x) }

#' Optimality conditions of the lasso
#'
#' @param x Matrix of variables, as used in the optimisation (standardised, centred).
#' @param y Centred outcome.
#' @param beta Coefficients.
#' @param lambda Penalty.
#' @return List with the vector `gradient` (`x'(y - x beta) / n`), the largest `violation` of the conditions, and the duality `gap`.
#' @examples
#' X <- scale(mtcars[-1]) * sqrt(32 / 31); y <- mtcars$mpg - mean(mtcars$mpg)
#' f <- sparse_path(X, y, 0.5); lasso_kkt(X, y, f$std[, 1], 0.5)$violation
#' @export
lasso_kkt <- function(x, y, beta, lambda) { X <- as.matrix(x); n <- length(y); r <- y - drop(X %*% beta); g <- drop(crossprod(X, r)) / n; v <- ifelse(beta != 0, abs(g - lambda * sign(beta)), pmax(abs(g) - lambda, 0)); u <- r * min(1, lambda / max(abs(g))); list(gradient = g, violation = max(v), gap = sum(r^2) / (2 * n) + lambda * sum(abs(beta)) - (sum(y^2) - sum((y - u)^2)) / (2 * n)) }

#' Structured sparsity: group lasso and fused lasso
#'
#' `group_lasso()` minimises `loss + lambda * ((1 - alpha) * sum(w_g ||b_g||) + alpha * sum(|b|))` with accelerated proximal gradient steps (`alpha > 0`: sparse group lasso); the loss is the average squared error divided by two or the average
#' binomial negative log-likelihood. `fused_lasso()` minimises `sum((y - x b)^2) / (2 n) + lambda1 * sum(|b|) + lambda2 * sum(|b_j - b_(j-1)|)` by the
#' alternating direction method of multipliers; without `x` the loss is `sum((y - b)^2) / 2`.
#'
#' @param x Numeric matrix. For `group_lasso()` the variables are centred and scaled.
#' @param y Outcome.
#' @param groups Vector with the group of every column.
#' @param lambda Penalty or decreasing sequence; default: 30 values.
#' @param alpha Proportion of the lasso penalty.
#' @param family `"gaussian"` or `"binomial"`.
#' @param weights Weights of the groups; default: square root of the size.
#' @param lambda1,lambda2 Penalties of the coefficients and of the differences.
#' @param rho Parameter of the algorithm.
#' @param maxit,tol Number of iterations and tolerance.
#' @return `group_lasso()`: list with `lambda`, `beta` and `b0` in the original units, `std`, and the matrix `norm` of the group norms; `fused_lasso()`: list with `beta`, the
#'   positions `jumps` after which the coefficient changes, the `objective` and the number of `iterations`.
#' @examples
#' X <- model.matrix(~ factor(cyl) + factor(gear) + wt + hp, mtcars)[, -1]
#' round(group_lasso(X, mtcars$mpg, c(1, 1, 2, 2, 3, 4), lambda = c(3, 1, 0.3))$norm, 2)
#' y <- rep(c(0, 2, 1), each = 20) + rnorm(60, sd = 0.3); fused_lasso(y, lambda2 = 2)$jumps
#' @export
group_lasso <- function(x, y, groups, lambda = NULL, alpha = 0, family = c("gaussian", "binomial"), weights = NULL, maxit = 5000, tol = 1e-8) { family <- match.arg(family); .same_length(x = x, y = y); X <- as.matrix(x); n <- nrow(X); p <- ncol(X); if (length(groups) != p) stop("'groups' needs one value per column"); s <- .sp_std(X); Z <- s$Z; g <- as.integer(factor(groups, unique(groups))); G <- max(g); w <- if (is.null(weights)) sqrt(tabulate(g)) else weights; yy <- if (family == "binomial") .y01(y) else y; L <- max(eigen(if (p <= n) crossprod(Z) else tcrossprod(Z), TRUE, TRUE)$values) / n * if (family == "binomial") 0.25 else 1
  mu <- function(e) if (family == "binomial") stats::plogis(e) else e; lk <- function(e) if (family == "binomial") mean(log1p(exp(-abs(e))) + pmax(e, 0) - yy * e) else mean((yy - e)^2) / 2; link <- function(m) if (family == "binomial") stats::qlogis(m) else m; prox <- function(b, t) { b <- .soft(b, t * alpha); nr <- sqrt(rowsum(b^2, g)[, 1]); b * pmax(1 - t * (1 - alpha) * w / pmax(nr, 1e-300), 0)[g] }; pen <- function(b, l) l * ((1 - alpha) * sum(w * sqrt(rowsum(b^2, g)[, 1])) + alpha * sum(abs(b)))
  if (is.null(lambda)) { u <- drop(crossprod(Z, yy - mean(yy))) / n; f <- function(l) max(abs(prox(u, l))) == 0; hi <- max(abs(u)) * 2 + 1e-8; while (!f(hi)) hi <- 2 * hi; lo <- 0; for (i in 1:60) { m <- (lo + hi) / 2; if (f(m)) hi <- m else lo <- m }; lambda <- exp(seq(log(hi), log(hi * 0.01), length.out = 30)) } else lambda <- sort(lambda, decreasing = TRUE); B <- matrix(0, p, length(lambda), dimnames = list(colnames(X), NULL)); b0 <- numeric(length(lambda)); b <- numeric(p); a <- link(mean(yy)); L0 <- if (family == "binomial") 0.25 else 1; L <- L * (1 + 1e-9)
  for (k in seq_along(lambda)) { l <- lambda[k]; v <- b; va <- a; t <- 1; f0 <- lk(a + drop(Z %*% b)) + pen(b, l); for (it in seq_len(maxit)) { r <- mu(va + drop(Z %*% v)) - yy; nb <- prox(v - drop(crossprod(Z, r)) / n / L, l / L); na <- va - mean(r) / L0; f1 <- lk(na + drop(Z %*% nb)) + pen(nb, l); if (f1 > f0 * (1 + 1e-14) + 1e-300 && t > 1) { t <- 1; v <- b; va <- a; next }; t1 <- (1 + sqrt(1 + 4 * t^2)) / 2; v <- nb + (t - 1) / t1 * (nb - b); va <- na + (t - 1) / t1 * (na - a); e <- max(abs(nb - b), abs(na - a)); b <- nb; a <- na; t <- t1; f0 <- f1; if (e < tol * max(1, abs(b))) break }; B[, k] <- b; b0[k] <- a }
  O <- B / s$scale; N <- sqrt(rowsum(B^2, g)); dimnames(N) <- list(unique(groups), NULL); list(lambda = lambda, beta = O, b0 = b0 - colSums(O * s$center), std = B, norm = N, family = family) }

#' @rdname group_lasso
#' @export
fused_lasso <- function(y, lambda1 = 0, lambda2 = 1, x = NULL, rho = NULL, maxit = 20000, tol = 1e-8) { if (is.null(x)) { A <- diag(length(y)); c <- y; p <- length(y); ob <- function(b) sum((y - b)^2) / 2 } else { X <- as.matrix(x); n <- nrow(X); X <- sweep(X, 2, colMeans(X)); y <- y - mean(y); A <- crossprod(X) / n; c <- drop(crossprod(X, y)) / n; p <- ncol(X); ob <- function(b) sum((y - X %*% b)^2) / (2 * n) }; if (p < 2) stop("at least two coefficients are required"); D <- diff(diag(p)); DD <- crossprod(D); if (is.null(rho)) rho <- mean(diag(A)); ch <- function(r) chol(A + r * (diag(p) + DD)); R <- ch(rho); z1 <- u1 <- numeric(p); z2 <- u2 <- numeric(p - 1)
  for (it in seq_len(maxit)) { b <- backsolve(R, backsolve(R, c + rho * (z1 - u1 + drop(crossprod(D, z2 - u2))), transpose = TRUE)); d <- diff(b); o1 <- z1; o2 <- z2; z1 <- .soft(b + u1, lambda1 / rho); z2 <- .soft(d + u2, lambda2 / rho); u1 <- u1 + b - z1; u2 <- u2 + d - z2; pr <- sqrt(sum((b - z1)^2) + sum((d - z2)^2)); du <- rho * sqrt(sum((z1 - o1)^2) + sum((z2 - o2)^2)); if (pr < tol * sqrt(p) && du < tol * sqrt(p)) break; if (it %% 50 == 0 && (pr > 10 * du || du > 10 * pr)) { f <- if (pr > du) 2 else 0.5; rho <- rho * f; u1 <- u1 / f; u2 <- u2 / f; R <- ch(rho) } }
  g <- cumsum(c(1, z2 != 0)); b <- ave(b, g); if (lambda1 > 0) b[as.logical(ave(z1 == 0, g, FUN = mean) > 0.5)] <- 0; list(beta = b, jumps = which(z2 != 0), objective = ob(b) + lambda1 * sum(abs(b)) + lambda2 * sum(abs(diff(b))), iterations = it) }

# ---- inference and error control ------------------------------------------------------

#' Stability selection and knockoffs
#'
#' `stability_selection()` fits the lasso to pairs of complementary halves of the data and records how often a variable is selected. `knockoff_select()` adds artificial variables with the same correlation structure as the
#' original variables and selects the variables whose coefficients are clearly larger than those of their knockoffs (Gaussian second-order knockoffs, threshold "knockoff+").
#'
#' @param x Numeric matrix.
#' @param y Numeric outcome.
#' @param q `stability_selection()`: number of variables that the lasso selects in every half (the first `q` that enter the path); `knockoff_select()`: target of the false discovery rate.
#' @param threshold Smallest selection frequency.
#' @param B Number of pairs of halves.
#' @param Sigma Covariance matrix of the variables; default: estimate, shrunken towards its diagonal when it is not positive definite.
#' @param seed Random seed.
#' @return `stability_selection()`: list with the `frequency`, the `selected` positions and the bound `pfer` of the expected number of false selections (Meinshausen and Buehlmann);
#'   `knockoff_select()`: list with the statistics `W`, the `threshold` and the `selected` positions.
#' @examples
#' d <- sim_sparse(200, 50, 5, seed = 1); stability_selection(d$x, d$y, 8, seed = 1)$selected
#' knockoff_select(d$x, d$y, 0.2, seed = 1)$selected
#' @export
stability_selection <- function(x, y, q = 10, threshold = 0.75, B = 50, seed = NULL) .with_seed(seed, { X <- as.matrix(x); n <- nrow(X); p <- ncol(X); if (threshold <= 0.5 || threshold > 1) stop("'threshold' must be in (0.5, 1]"); cnt <- numeric(p); pick <- function(i) { f <- sparse_path(X[i, , drop = FALSE], y[i], nlambda = 80, ratio = 0.05, dfmax = q); e <- apply(f$std != 0, 1, function(v) if (any(v)) which(v)[1] else Inf); o <- order(e, -apply(abs(f$std), 1, max)); o[seq_len(min(q, sum(is.finite(e))))] }; for (b in seq_len(B)) { i <- sample.int(n, floor(n / 2)); j <- setdiff(seq_len(n), i); for (h in list(i, j)) { k <- pick(h); cnt[k] <- cnt[k] + 1 } }; fr <- setNames(cnt / (2 * B), colnames(X)); list(frequency = fr, selected = unname(which(fr >= threshold)), pfer = q^2 / ((2 * threshold - 1) * p)) })

# the seed is shifted because the noise must be independent of data that were simulated with the same seed
#' @rdname stability_selection
#' @export
knockoff_select <- function(x, y, q = 0.1, Sigma = NULL, seed = NULL) .with_seed(if (is.null(seed)) NULL else seed + 104729, {  X <- as.matrix(x); n <- nrow(X); p <- ncol(X); m <- colMeans(X); S <- if (is.null(Sigma)) stats::cov(X) else Sigma; d <- sqrt(diag(S)); C <- S / outer(d, d); Z <- sweep(sweep(X, 2, m), 2, d, "/"); ev <- min(eigen(C, TRUE, TRUE)$values); if (ev < 1e-3) { a <- (0.05 - ev) / (1 - ev); C <- (1 - a) * C + a * diag(p); ev <- 0.05 }; s <- min(1, 2 * ev) * (1 - 1e-6); P <- solve(C) * s; V <- 2 * s * diag(p) - s * P; K <- Z - Z %*% P + matrix(rnorm(n * p), n) %*% chol((V + t(V)) / 2); f <- cv_sparse(cbind(Z, K), y, nlambda = 40); b <- abs(f$std[, .sp_index(f, "min")]); W <- b[seq_len(p)] - b[p + seq_len(p)]; t <- sort(abs(W[W != 0])); r <- vapply(t, function(u) (1 + sum(W <= -u)) / max(1, sum(W >= u)), 0); th <- if (any(r <= q)) t[which(r <= q)[1]] else Inf; list(W = setNames(W, colnames(X)), threshold = th, selected = which(unname(W) >= th)) })

#' Inference after the lasso
#'
#' `debiased_lasso()` removes the bias of the lasso with an approximate inverse of the covariance matrix (one lasso regression per variable) and gives confidence intervals for all coefficients of the full model. `selective_inference()` gives
#' intervals and tests for the least squares coefficients of the selected model, conditional on the selected variables and signs (truncated normal distribution).
#'
#' The intervals of `debiased_lasso()` are asymptotic. If the number of variables is close to or larger than the number of observations, the
#' coverage for the nonzero coefficients can be clearly below the nominal level.
#'
#' @param x Numeric matrix.
#' @param y Numeric outcome.
#' @param lambda Penalty for standardised variables. It must be fixed in advance for `selective_inference()`; default: `2 * sigma * sqrt(2 * log(p) / n) / 2`.
#' @param sigma Standard deviation of the errors; default: residual standard error of the full model or, for `p >= n / 2`, of the cross-validated lasso.
#' @param level Confidence level.
#' @return Data frame with `variable`, `estimate`, `lower`, `upper` and `p` value (coefficients of the original units); `selective_inference()` also gives the unadjusted interval `naive_lower`, `naive_upper` and `naive_p`.
#' @examples
#' d <- sim_sparse(150, 20, 3, seed = 1); selective_inference(d$x, d$y)
#' head(debiased_lasso(d$x, d$y))
#' @export
debiased_lasso <- function(x, y, lambda = NULL, sigma = NULL, level = 0.95) { X <- as.matrix(x); n <- nrow(X); p <- ncol(X); s <- .sp_std(X); Z <- s$Z; r <- y - mean(y); if (is.null(sigma)) sigma <- .noise_sd(X, y); if (is.null(lambda)) lambda <- sigma * sqrt(2 * log(p) / n); b <- .sp_cd(Z, r, lambda, rep(1, p), "lasso", 3, 1, numeric(p)); ln <- sqrt(2 * log(p) / n) / 2; M <- matrix(0, p, p); for (j in seq_len(p)) { g <- .sp_cd(Z[, -j, drop = FALSE], Z[, j], ln, rep(1, p - 1), "lasso", 3, 1, numeric(p - 1)); e <- Z[, j] - drop(Z[, -j, drop = FALSE] %*% g); t <- sum(e * Z[, j]) / n; M[j, j] <- 1; M[j, -j] <- -g; M[j, ] <- M[j, ] / t }; u <- b + drop(M %*% crossprod(Z, r - Z %*% b)) / n; se <- sigma * sqrt(rowSums((M %*% crossprod(Z) / n) * M) / n); q <- stats::qnorm(1 - (1 - level) / 2); nm <- colnames(X); if (is.null(nm)) nm <- paste0("x", seq_len(p)); data.frame(variable = nm, lasso = b / s$scale, estimate = u / s$scale, lower = (u - q * se) / s$scale, upper = (u + q * se) / s$scale, p = 2 * stats::pnorm(-abs(u / se)), row.names = NULL) }
.noise_sd <- function(X, y) { n <- nrow(X); p <- ncol(X); if (p < n / 2) return(sqrt(sum(stats::lm.fit(cbind(1, X), y)$residuals^2) / (n - p - 1))); f <- cv_sparse(X, y, folds = rep_len(1:10, n), nlambda = 40); i <- .sp_index(f, "min"); sqrt(sum((y - predict(f, X))^2) / max(1, n - 1 - f$df[i])) }

#' @rdname debiased_lasso
#' @export
selective_inference <- function(x, y, lambda = NULL, sigma = NULL, level = 0.95) { X <- as.matrix(x); n <- nrow(X); p <- ncol(X); s <- .sp_std(X); Z <- s$Z; r <- y - mean(y); if (is.null(sigma)) sigma <- .noise_sd(X, y); if (is.null(lambda)) lambda <- sigma * sqrt(2 * log(p) / n); b <- .sp_cd(Z, r, lambda, rep(1, p), "lasso", 3, 1, numeric(p), tol = 1e-12); E <- which(b != 0); nm <- colnames(X); if (is.null(nm)) nm <- paste0("x", seq_len(p)); if (!length(E)) return(data.frame()); sg <- sign(b[E]); ZE <- Z[, E, drop = FALSE]; Gi <- solve(crossprod(ZE)); H <- Gi %*% t(ZE); l <- n * lambda; A <- -sg * H; bb <- -l * sg * drop(Gi %*% sg); if (length(E) < p) { Z0 <- Z[, -E, drop = FALSE]; Q <- t(Z0 - ZE %*% (H %*% Z0)) / l; w <- drop(crossprod(Z0, ZE) %*% (Gi %*% sg)); A <- rbind(A, Q, -Q); bb <- c(bb, 1 - w, 1 + w) }
  a2 <- (1 - level) / 2; out <- lapply(seq_along(E), function(k) { eta <- H[k, ]; v <- sum(eta^2); t0 <- sum(eta * r); c <- eta / v; z <- r - c * t0; Ac <- drop(A %*% c); rs <- bb - drop(A %*% z); lo <- if (any(Ac < -1e-12)) max((rs / Ac)[Ac < -1e-12]) else -Inf; hi <- if (any(Ac > 1e-12)) min((rs / Ac)[Ac > 1e-12]) else Inf; sd <- sigma * sqrt(v); lo <- min(lo, t0); hi <- max(hi, t0); S <- function(m) .ptn_upper(t0, m, sd, lo, hi); f <- S(0); root <- function(t) { g <- function(m) S(m) - t; w <- sd; L <- t0 - w; U <- t0 + w; for (i in 1:60) if (g(L) > 0) { w <- 1.6 * w; L <- L - w } else break; w <- sd; for (i in 1:60) if (g(U) < 0) { w <- 1.6 * w; U <- U + w } else break; if (g(L) > 0) return(-Inf); if (g(U) < 0) return(Inf); stats::uniroot(g, c(L, U), tol = 1e-9)$root }; q <- stats::qnorm(1 - a2); c(t0, root(a2), root(1 - a2), 2 * min(f, 1 - f), t0 - q * sd, t0 + q * sd, 2 * stats::pnorm(-abs(t0 / sd))) }); O <- do.call(rbind, out); O[, c(1:3, 5:6)] <- O[, c(1:3, 5:6)] / s$scale[E]; data.frame(variable = nm[E], estimate = O[, 1], lower = O[, 2], upper = O[, 3], p = O[, 4], naive_lower = O[, 5], naive_upper = O[, 6], naive_p = O[, 7]) }
# upper tail probability of a normal distribution truncated to [a, b], computed on the log scale
.ptn_upper <- function(x, m, s, a, b) { a <- (a - m) / s; b <- (b - m) / s; x <- (x - m) / s; ld <- function(u, v) { lt <- isTRUE(u + v < 0); if (lt) { p <- stats::pnorm(v, log.p = TRUE); q <- stats::pnorm(u, log.p = TRUE) } else { p <- stats::pnorm(u, lower.tail = FALSE, log.p = TRUE); q <- stats::pnorm(v, lower.tail = FALSE, log.p = TRUE) }; if (!is.finite(p)) return(-Inf); p + log1p(-exp(min(q - p, 0))) }; n <- ld(x, b); d <- ld(a, b); if (!is.finite(d)) return(if (abs(a) < abs(b)) as.numeric(x <= a) else as.numeric(x < b)); min(max(exp(n - d), 0), 1) }

# ---- sparse representation ------------------------------------------------------------

#' Sparse coding and dictionary learning
#'
#' `sparse_code()` represents every column of `x` with few atoms (columns) of the dictionary: with a lasso penalty (`lambda`) or by orthogonal matching pursuit with `k` atoms. `dictionary_learn()` alternates between
#' coding with `k` atoms and an update of the dictionary (`"mod"`: least squares, `"ksvd"`: one atom at a time). `dct_basis()` is the orthonormal cosine basis. `src_classify()`
#' assigns an observation to the class whose training observations reconstruct it best.
#'
#' @param x Matrix with one signal per column (or a vector); `src_classify()`: training data with one observation per row.
#' @param D Dictionary; the atoms are scaled to unit length internally by `src_classify()` only.
#' @param lambda Penalty of `sum((x - D a)^2) / 2 + lambda * sum(|a|)`.
#' @param k Number of atoms per signal.
#' @param K Number of atoms of the dictionary.
#' @param method Update of the dictionary.
#' @param maxit Number of iterations.
#' @param init Starting dictionary; default: random signals.
#' @param m Length of the signals.
#' @param y Classes.
#' @param newdata New observations (rows).
#' @param seed Random seed.
#' @return `sparse_code()`: matrix of coefficients (atoms x signals); `dictionary_learn()`: list with the dictionary `D`, the codes `A` and the `history` of the relative reconstruction error; `src_classify()`: factor with the attribute
#'   `residuals`.
#' @examples
#' D <- dct_basis(32); s <- 3 * D[, 4] - 2 * D[, 9]; a <- sparse_code(s + rnorm(32, sd = 0.1), D, lambda = 0.4); which(a != 0)
#' mean(src_classify(iris[c(TRUE, FALSE), 1:4], iris$Species[c(TRUE, FALSE)], iris[c(FALSE, TRUE), 1:4], 0.05) == iris$Species[c(FALSE, TRUE)])
#' @export
sparse_code <- function(x, D, lambda = NULL, k = NULL) { X <- as.matrix(x); D <- as.matrix(D); if (is.null(lambda) == is.null(k)) stop("give either 'lambda' or 'k'"); if (!is.null(k)) return(apply(X, 2, function(v) omp(D, v, k)$x)); G <- crossprod(D); C <- crossprod(D, X); dg <- diag(G); K <- ncol(D); apply(C, 2, function(c) { b <- numeric(K); g <- c; for (o in 1:1000) { A <- which(b != 0 | abs(g) > lambda * (1 + 1e-9)); if (!length(A)) break; for (it in 1:5000) { e <- 0; for (j in A) { z <- g[j] + dg[j] * b[j]; w <- sign(z) * max(abs(z) - lambda, 0) / dg[j]; d <- w - b[j]; if (d != 0) { g <- g - d * G[, j]; b[j] <- w; e <- max(e, abs(d)) } }; if (e < 1e-10 * max(1, abs(b))) break }; if (all(abs(g[b == 0]) <= lambda * (1 + 1e-7))) break }; b }) }

#' @rdname sparse_code
#' @export
dictionary_learn <- function(x, K, k = 3, method = c("ksvd", "mod"), maxit = 30, init = NULL, seed = NULL) .with_seed(seed, { method <- match.arg(method); X <- as.matrix(x); m <- nrow(X); n <- ncol(X); nrm <- function(D) sweep(D, 2, pmax(sqrt(colSums(D^2)), 1e-12), "/"); D <- nrm(if (is.null(init)) X[, sample.int(n, K, replace = K > n), drop = FALSE] + matrix(rnorm(m * K, sd = 1e-3 * sd(X)), m) else as.matrix(init)); h <- numeric(maxit); tot <- sum(X^2)
  for (it in seq_len(maxit)) { A <- sparse_code(X, D, k = k); if (method == "mod") { G <- tcrossprod(A); s <- eigen(G, symmetric = TRUE); p <- s$values > 1e-10 * s$values[1]; D <- tcrossprod(X, A) %*% (s$vectors[, p, drop = FALSE] %*% (t(s$vectors[, p, drop = FALSE]) / s$values[p])); u <- sqrt(colSums(D^2)); un <- u < 1e-10; D <- nrm(D); A <- A * u } else { E <- X - D %*% A; un <- logical(K); for (j in seq_len(K)) { w <- which(A[j, ] != 0); if (!length(w)) { un[j] <- TRUE; next }; R <- E[, w, drop = FALSE] + D[, j] %o% A[j, w]; s <- svd(R, 1, 1); D[, j] <- s$u[, 1]; A[j, w] <- s$d[1] * s$v[, 1]; E[, w] <- R - D[, j] %o% A[j, w] } }
    e <- X - D %*% A; h[it] <- sum(e^2) / tot; if (any(un) && it < maxit) { r <- order(-colSums(e^2))[seq_len(sum(un))]; D[, un] <- nrm(X[, r, drop = FALSE]) } }
  A <- sparse_code(X, D, k = k); list(D = D, A = A, history = c(h, sum((X - D %*% A)^2) / tot)) })

#' @rdname sparse_code
#' @export
dct_basis <- function(m) { i <- seq_len(m) - 0.5; D <- vapply(seq_len(m) - 1, function(k) cos(pi * i * k / m), numeric(m)) * sqrt(2 / m); D[, 1] <- 1 / sqrt(m); D }

#' @rdname sparse_code
#' @export
src_classify <- function(x, y, newdata, lambda = 0.01) { y <- factor(y); u <- function(M) { M <- t(as.matrix(M)); sweep(M, 2, sqrt(colSums(M^2)), "/") }; D <- u(x); N <- u(newdata); A <- sparse_code(N, D, lambda = lambda); R <- vapply(levels(y), function(g) sqrt(colSums((N - D[, y == g, drop = FALSE] %*% A[y == g, , drop = FALSE])^2)), numeric(ncol(N))); R <- matrix(R, ncol(N), dimnames = list(NULL, levels(y))); structure(factor(levels(y)[max.col(-R, "first")], levels(y)), residuals = R) }

# ---- compressed sensing ---------------------------------------------------------------

#' Recovery of sparse signals
#'
#' Solves `y = A x` (approximately) for a sparse `x`: orthogonal matching pursuit (`omp()`), iterative hard thresholding with adaptive step size (`iht()`), and the smallest l1 norm (`basis_pursuit()`, linear program solved
#' by the alternating direction method of multipliers; with `eps > 0`: residual norm of at most `eps`).
#'
#' @param A Measurement matrix.
#' @param y Measurements.
#' @param k Number of nonzero elements.
#' @param tol Tolerance; `omp()`: stop when the norm of the residual is below this value.
#' @param maxit Number of iterations.
#' @param eps Largest norm of the residual.
#' @return List with the signal `x`, the `support` and the norm of the `residual`; `omp()`: support in the order of selection.
#' @examples
#' set.seed(1); A <- matrix(rnorm(40 * 100), 40) / sqrt(40); x <- numeric(100); x[c(5, 50, 90)] <- c(1, -2, 1.5); y <- drop(A %*% x)
#' max(abs(omp(A, y, 3)$x - x)); max(abs(basis_pursuit(A, y)$x - x)); max(abs(iht(A, y, 3)$x - x))
#' @export
omp <- function(A, y, k = min(dim(A)), tol = 1e-10) { A <- as.matrix(A); p <- ncol(A); nm <- sqrt(colSums(A^2)); nm[nm == 0] <- Inf; S <- integer(0); r <- y; x <- numeric(p); Q <- matrix(0, nrow(A), 0); k <- min(k, nrow(A), p); while (length(S) < k && sqrt(sum(r^2)) > tol) { s <- abs(drop(crossprod(A, r))) / nm; s[S] <- -Inf; j <- which.max(s); if (s[j] <= 1e-14) break; q <- A[, j] - drop(Q %*% crossprod(Q, A[, j])); q <- q - drop(Q %*% crossprod(Q, q)); l <- sqrt(sum(q^2)); if (l < 1e-10 * nm[j]) break; q <- q / l; Q <- cbind(Q, q); r <- r - q * sum(q * r); S <- c(S, j) }; if (length(S)) x[S] <- qr.solve(A[, S, drop = FALSE], y); list(x = x, support = S, residual = sqrt(sum(r^2))) }

#' @rdname omp
#' @export
iht <- function(A, y, k, maxit = 1000, tol = 1e-9) { A <- as.matrix(A); p <- ncol(A); top <- function(v) { v[-order(-abs(v))[seq_len(k)]] <- 0; v }; if (k >= p) stop("'k' must be smaller than the number of columns"); x <- numeric(p); S <- which(top(drop(crossprod(A, y))) != 0); for (it in seq_len(maxit)) { r <- y - drop(A %*% x); g <- drop(crossprod(A, r)); gs <- g[S]; Ag <- A[, S, drop = FALSE] %*% gs; mu <- if (sum(Ag^2) > 0) sum(gs^2) / sum(Ag^2) else 1; repeat { n <- top(x + mu * g); N <- which(n != 0); if (setequal(N, S)) break; d <- n - x; w <- 0.99 * sum(d^2) / max(sum((A %*% d)^2), 1e-300); if (mu <= w) break; mu <- mu / 2 }; e <- sqrt(sum((n - x)^2)); x <- n; S <- N; if (e <= tol * max(1, sqrt(sum(x^2)))) break }; list(x = x, support = which(x != 0), residual = sqrt(sum((y - A %*% x)^2)), iterations = it) }

#' @rdname omp
#' @export
basis_pursuit <- function(A, y, eps = 0, maxit = 5000, tol = 1e-8) { A <- as.matrix(A); m <- nrow(A); p <- ncol(A); if (eps > 0) { if (sqrt(sum(y^2)) <= eps) return(list(x = numeric(p), support = integer(0), residual = sqrt(sum(y^2)))); f <- function(l) { x <- sparse_code(y, A, lambda = l)[, 1]; list(x = x, r = sqrt(sum((y - A %*% x)^2))) }; hi <- max(abs(crossprod(A, y))); lo <- hi * 1e-4; if (f(lo)$r > eps) stop("no solution with this 'eps'"); for (i in 1:40) { l <- sqrt(lo * hi); g <- f(l); if (g$r > eps) hi <- l else lo <- l; if (abs(g$r - eps) < 1e-6 * eps) break }; g <- f(lo); return(list(x = g$x, support = which(g$x != 0), residual = g$r)) }
  if (m >= p) stop("the system is not underdetermined"); Q <- qr(t(A)); if (Q$rank < m) stop("the rows of 'A' are linearly dependent"); Qq <- qr.Q(Q); x0 <- drop(Qq %*% backsolve(qr.R(Q), y[Q$pivot], transpose = TRUE)); P <- function(v) v - drop(Qq %*% crossprod(Qq, v)) + x0; z <- x0; u <- numeric(p); rho <- 1 / max(mean(abs(x0)), 1e-12); for (it in seq_len(maxit)) { x <- P(z - u); o <- z; z <- .soft(x + u, 1 / rho); u <- u + x - z; pr <- sqrt(sum((x - z)^2)); du <- rho * sqrt(sum((z - o)^2)); s <- max(1, sqrt(sum(z^2))); if (pr < tol * s && sqrt(sum((z - o)^2)) < tol * s) break; if (it %% 100 == 0) { S <- which(z != 0); if (length(S) <= m && length(S)) { b <- tryCatch(qr.solve(A[, S, drop = FALSE], y), error = function(e) NULL); if (!is.null(b) && sqrt(sum((y - A[, S, drop = FALSE] %*% b)^2)) < 1e-9 * max(1, sqrt(sum(y^2)))) { w <- drop(tcrossprod(solve(crossprod(A[, S, drop = FALSE])), A[, S, drop = FALSE]) |> crossprod(sign(b))); if (all(sign(b) == sign(z[S])) && all(abs(crossprod(A, w)) <= 1 + 1e-7)) { x <- numeric(p); x[S] <- b; z <- x; break } } } } }
  S <- which(abs(z) > 1e-7 * max(abs(z))); if (length(S) <= m && length(S)) { b <- tryCatch(qr.solve(A[, S, drop = FALSE], y), error = function(e) NULL); if (!is.null(b) && sqrt(sum((y - A[, S, drop = FALSE] %*% b)^2)) < 1e-6 * max(1, sqrt(sum(y^2)))) { z <- numeric(p); z[S] <- b } }; list(x = z, support = which(z != 0), residual = sqrt(sum((y - A %*% z)^2)), iterations = it) }

#' Properties of measurement matrices
#'
#' @param A Matrix.
#' @param s Sparsity.
#' @param samples Number of random supports when all supports cannot be checked.
#' @param limit Largest number of supports that are checked completely.
#' @param seed Random seed.
#' @return `mutual_coherence()`: largest absolute correlation of two columns; `spark()`: smallest number of linearly dependent columns (complete search, small matrices only); `rip_constant()`: restricted isometry constant of the matrix with columns of
#'   unit length; the attribute `exact` is `FALSE` for a lower bound from random supports.
#' @examples
#' A <- cbind(diag(4), dct_basis(4)); mutual_coherence(A); spark(A); rip_constant(A, 2)
#' @export
mutual_coherence <- function(A) { A <- as.matrix(A); A <- sweep(A, 2, sqrt(colSums(A^2)), "/"); G <- abs(crossprod(A)); diag(G) <- 0; max(G) }

#' @rdname mutual_coherence
#' @export
spark <- function(A, limit = 2e5) { A <- as.matrix(A); p <- ncol(A); r <- qr(A)$rank; for (k in seq_len(min(r, p))) { if (choose(p, k) > limit) stop("too many subsets"); C <- utils::combn(p, k); for (i in seq_len(ncol(C))) if (qr(A[, C[, i], drop = FALSE])$rank < k) return(k) }; if (p > r) r + 1 else Inf }

#' @rdname mutual_coherence
#' @export
rip_constant <- function(A, s, samples = 2000, limit = 2e4, seed = NULL) .with_seed(seed, { A <- as.matrix(A); A <- sweep(A, 2, sqrt(colSums(A^2)), "/"); G <- crossprod(A); p <- ncol(A); ex <- choose(p, s) <= limit; S <- if (ex) utils::combn(p, s) else replicate(samples, sample.int(p, s)); S <- matrix(S, s); structure(max(apply(S, 2, function(i) max(abs(eigen(G[i, i, drop = FALSE], TRUE, TRUE)$values - 1)))), exact = ex) })
