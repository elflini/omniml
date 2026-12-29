d <- sim_sparse(100, 18, 6, rho = 0.5, snr = 4, seed = 2); X <- d$x; y <- d$y; st <- function(X) { Z <- scale(X); Z * sqrt(nrow(X) / (nrow(X) - 1)) }; Z <- unname(st(X)[, ]); r <- y - mean(y)

test_that("lasso, penalty factors and optimality", {
  f <- sparse_path(X, y); k <- vapply(c(10, 30, 60), function(i) lasso_kkt(Z, r, f$std[, i], f$lambda[i])$violation, 0); expect_lt(max(k), 1e-6); expect_equal(f$df[1], 0); expect_equal(sum(predict(f, X, f$lambda[60])), sum(y)); w <- sim_sparse(50, 200, 4, seed = 1); g <- sparse_path(w$x, w$y); expect_lt(lasso_kkt(st(w$x), w$y - mean(w$y), g$std[, 40], g$lambda[40])$violation, 1e-6)
  skip_if_not_installed("glmnet"); l <- glmnet::glmnet(X, y, thresh = 1e-14); expect_equal(sparse_path(X, y, l$lambda)$beta, as.matrix(l$beta), ignore_attr = TRUE, tolerance = 1e-5); pf <- seq(0.2, 2, length.out = 18); l <- glmnet::glmnet(X, y, penalty.factor = pf, thresh = 1e-14); expect_equal(sparse_path(X, y, l$lambda, weights = pf)$beta, as.matrix(l$beta), ignore_attr = TRUE, tolerance = 1e-5)
})

test_that("nonconvex penalties satisfy their stationarity conditions", {
  for (p in c("mcp", "scad")) { l <- 0.2; g <- if (p == "mcp") 3 else 3.7; b <- sparse_path(X, y, l, p)$std[, 1]; a <- abs(b); q <- if (p == "mcp") pmax(l - a / g, 0) else ifelse(a <= l, l, pmax(g * l - a, 0) / (g - 1)); u <- drop(crossprod(Z, r - Z %*% b)) / 100; expect_equal(unname(u[b != 0]), unname((sign(b) * q)[b != 0]), tolerance = 1e-6); expect_true(all(abs(u[b == 0]) <= l + 1e-8)) }
  f <- cv_sparse(X, y, seed = 1); expect_gte(f$lambda_1se, f$lambda_min); expect_length(coef(f), 19); a <- cv_sparse(X, y, weights = "adaptive", seed = 1); expect_lte(sum(coef(a, "1se") != 0), sum(coef(f, "1se") != 0))
})

test_that("group and fused lasso", {
  expect_equal(group_lasso(X, y, 1:18, c(0.5, 0.1))$beta, sparse_path(X, y, c(0.5, 0.1))$beta, tolerance = 1e-5); g <- rep(1:6, each = 3); f <- group_lasso(X, y, g, 0.3); b <- f$std[, 1]; u <- drop(crossprod(Z, r - Z %*% b)) / 100; nb <- sqrt(tapply(b^2, g, sum)); nu <- sqrt(tapply(u^2, g, sum)); expect_true(all(nu[nb == 0] <= 0.3 * sqrt(3) + 1e-6)); expect_equal(unname(nu[nb > 0]), rep(0.3 * sqrt(3), sum(nb > 0)), ignore_attr = TRUE, tolerance = 1e-6); expect_equal(sum(group_lasso(X, y > 0, g, family = "binomial")$norm[, 1]), 0)
  set.seed(1); s <- rep(c(0, 2, 1), each = 20) + rnorm(60, sd = 0.3); h <- fused_lasso(s, lambda2 = 2); v <- cumsum(s - h$beta); expect_true(all(abs(v) <= 2 + 1e-6)); expect_equal(abs(v[h$jumps]), rep(2, length(h$jumps)), tolerance = 1e-6); expect_true(all(c(20, 40) %in% h$jumps)); expect_equal(fused_lasso(s, 0.4, 0)$beta, sign(s) * pmax(abs(s) - 0.4, 0), tolerance = 1e-6)
})

test_that("stability, knockoffs and inference", {
  w <- sim_sparse(200, 30, 6, seed = 3); s <- stability_selection(w$x, w$y, 6, B = 15, seed = 1); expect_equal(s$selected, 1:6); expect_equal(s$pfer, 36 / (0.5 * 30)); k <- knockoff_select(w$x, w$y, 0.25, seed = 1); expect_true(all(1:6 %in% k$selected)); q <- debiased_lasso(w$x, w$y); expect_equal(nrow(q), 30); expect_true(all(q$p[1:6] < 1e-4))
  i <- selective_inference(w$x, w$y); m <- lm(w$y ~ w$x[, i$variable]); expect_equal(i$estimate, unname(coef(m)[-1])); expect_true(all(i$lower <= i$upper)); expect_true(all(i$p >= 0 & i$p <= 1)); expect_equal(omniml:::.ptn_upper(1, 0, 1, -Inf, Inf), pnorm(-1)); expect_equal(omniml:::.ptn_upper(1, 0, 1, 0, 2), (pnorm(2) - pnorm(1)) / (pnorm(2) - 0.5)); expect_true(is.finite(omniml:::.ptn_upper(41, 0, 1, 40, 45)))
})

test_that("sparse coding and dictionaries", {
  D <- dct_basis(32); expect_equal(crossprod(D), diag(32)); set.seed(2); x <- rnorm(32); expect_equal(sparse_code(x, D, lambda = 0.5)[, 1], drop(omniml:::.soft(crossprod(D, x), 0.5)), tolerance = 1e-8); D2 <- cbind(diag(32), D); a <- sparse_code(x, D2, lambda = 0.8)[, 1]; g <- drop(crossprod(D2, x - D2 %*% a)); expect_true(all(abs(g) <= 0.8 + 1e-6)); expect_equal(g[a != 0], 0.8 * sign(a[a != 0]), tolerance = 1e-6); expect_equal(colSums(sparse_code(cbind(x, 2 * x), D2, k = 4) != 0), c(4, 4), ignore_attr = TRUE)
  D0 <- apply(matrix(rnorm(150), 10), 2, function(v) v / sqrt(sum(v^2))); S <- D0 %*% replicate(300, { a <- numeric(15); a[sample(15, 2)] <- rnorm(2); a }); for (m in c("mod", "ksvd")) { f <- dictionary_learn(S, 15, 2, m, 25, seed = 1); expect_lt(tail(f$history, 1), 0.1); expect_equal(colSums(f$D^2), rep(1, 15)) }; o <- c(TRUE, FALSE); expect_gt(mean(src_classify(iris[o, 1:4], iris$Species[o], iris[!o, 1:4], 0.05) == iris$Species[!o]), 0.9)
})

test_that("compressed sensing", {
  set.seed(5); A <- matrix(rnorm(1800), 30); x <- numeric(60); x[c(3, 20, 41, 55)] <- c(1, -2, 1.5, 0.7); b <- drop(A %*% x); expect_equal(omp(A, b, 4)$x, x); expect_equal(iht(A, b, 4)$x, x, tolerance = 1e-6); expect_equal(basis_pursuit(A, b)$x, x); n <- rnorm(30); f <- basis_pursuit(A, n); expect_equal(drop(A %*% f$x), n, tolerance = 1e-6); g <- basis_pursuit(A, n, 1); expect_equal(g$residual, 1, tolerance = 1e-4); expect_lt(sum(abs(g$x)), sum(abs(f$x)))
  M <- cbind(diag(4), dct_basis(4)); expect_equal(mutual_coherence(M), max(abs(dct_basis(4)))); expect_equal(spark(M), 4); expect_equal(spark(cbind(diag(2), c(1, 1))), 3); expect_equal(as.numeric(rip_constant(M, 2)), mutual_coherence(M))
})

test_that("the path is optimal for strongly correlated variables and small penalties", {
  set.seed(1); u <- matrix(rnorm(80 * 30), 80); X <- cbind(u, u + rnorm(2400, sd = 0.2)); y <- drop(u[, 1:5] %*% rep(1, 5)) + rnorm(80)
  Z <- scale(X) * sqrt(80 / 79); f <- sparse_path(Z, y, c(0.5, 0.05, 0.005))
  for (i in 1:3) { k <- lasso_kkt(Z, y - mean(y), f$std[, i], f$lambda[i]); expect_lt(k$violation, 1e-8); expect_lt(k$gap, 1e-6) }
  W <- scale(cbind(X, matrix(rnorm(80 * 60), 80))) * sqrt(80 / 79); b <- sparse_path(W, y, 0.02, alpha = 0.5)$std[, 1]   # elastic net, p > n
  h <- drop(crossprod(W, y - mean(y) - W %*% b)) / 80 - 0.01 * b
  expect_lt(max(abs(h[b != 0] - 0.01 * sign(b[b != 0]))), 1e-8); expect_lt(max(abs(h[b == 0])), 0.01 + 1e-8)
})

test_that("dfmax stops the path", {
  d <- sim_sparse(60, 40, 4, seed = 2); f <- sparse_path(d$x, d$y); g <- sparse_path(d$x, d$y, dfmax = 6); k <- length(g$lambda)
  expect_lt(k, length(f$lambda)); expect_gte(g$df[k], 6); expect_true(all(g$df[-k] < 6)); expect_equal(g$beta, f$beta[, 1:k])
})
