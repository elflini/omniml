d <- sim_moons(120, noise = 0.3, seed = 1); d2 <- sim_moons(60, noise = 0.3, seed = 2)

test_that("svm() satisfies the optimality conditions", {
  for (k in c("rbf", "linear", "poly", "laplacian")) {
    f <- svm(y ~ ., d, k, cost = 2, tol = 1e-6); q <- svm_kkt(f)
    expect_true(f$converged); expect_lt(max(q$cases$max_violation, na.rm = TRUE), 1e-4)
    expect_lt(abs(q$balance), 1e-8); expect_lt(abs(q$gap), 1e-3); expect_true(all(f$alpha >= 0 & f$alpha <= 2))
    expect_equal(predict(f, d, "score"), unname(f$fitted), tolerance = 1e-8)
  }
})

test_that("svm(), svr() and one_class_svm() agree with e1071", {
  skip_if_not_installed("e1071"); s <- function(m) drop(attr(predict(m, d2, decision.values = TRUE), "decision.values"))
  e <- e1071::svm(y ~ ., d, cost = 5, gamma = 1, tolerance = 1e-6)
  expect_equal(abs(unname(s(e))), abs(predict(svm(y ~ ., d, cost = 5, gamma = 1, tol = 1e-6), d2, "score")), tolerance = 1e-3)
  e <- e1071::svm(y ~ ., d, type = "nu-classification", nu = 0.3, gamma = 1, tolerance = 1e-6)
  expect_equal(abs(unname(s(e))), abs(predict(svm(y ~ ., d, nu = 0.3, gamma = 1, tol = 1e-6), d2, "score")), tolerance = 1e-3)
  e <- e1071::svm(dist ~ speed, cars, scale = FALSE, cost = 5, epsilon = 8, gamma = 1 / var(cars$speed), tolerance = 1e-6)
  expect_equal(unname(e$fitted), unname(svr(dist ~ speed, cars, cost = 5, epsilon = 8, gamma = 1, tol = 1e-6)$fitted), tolerance = 1e-4)
  e <- e1071::svm(dist ~ speed, cars, type = "nu-regression", nu = 0.4, scale = FALSE, cost = 5, gamma = 1 / var(cars$speed), tolerance = 1e-6)
  expect_equal(unname(e$fitted), unname(svr(dist ~ speed, cars, cost = 250, nu = 0.4, gamma = 1, tol = 1e-6)$fitted), tolerance = 1e-3)
  e <- e1071::svm(as.matrix(d[1:2]), type = "one-classification", nu = 0.2, gamma = 0.5, tolerance = 1e-7)
  expect_equal(unname(drop(e$decision.values)), unname(one_class_svm(~ x1 + x2, d, nu = 0.2, gamma = 0.5, tol = 1e-6)$fitted) * 24, tolerance = 1e-3)
})

test_that("nu bounds the fractions of errors and support vectors", {
  for (nu in c(0.2, 0.5)) { f <- svm(y ~ ., d, nu = nu, tol = 1e-6); m <- f$y * f$fitted
    expect_lte(mean(m < 1 - 1e-4), nu + 1e-8); expect_gte(length(f$sv) / 120, nu - 1e-8)
    g <- svm(y ~ ., d, cost = f$cost, tol = 1e-6); expect_equal(g$fitted, f$fitted, tolerance = 1e-3) }
  expect_error(svm(y ~ ., d[c(1:60, seq(62, 70, 2)), ], nu = 1), "too large")
})

test_that("hard margin", {
  i <- droplevels(iris[1:100, ]); f <- svm(Species ~ Sepal.Length + Sepal.Width, i, "linear", cost = Inf, tol = 1e-6)
  expect_equal(min(f$y * f$fitted), 1, tolerance = 1e-4); expect_equal(sum(f$w^2), sum(f$alpha), tolerance = 1e-4)
  expect_error(svm(y ~ ., d, "linear", cost = Inf, maxit = 5000), "separable")
})

test_that("svdd() equals the one-class machine for a translation invariant kernel", {
  a <- svdd(~ x1 + x2, d, nu = 0.2, tol = 1e-7); b <- one_class_svm(~ x1 + x2, d, nu = 0.2, tol = 1e-7)
  expect_equal(a$alpha, b$alpha, tolerance = 1e-4); expect_equal(a$primal, a$dual, tolerance = 1e-5)
  expect_equal(predict(a, d, "score"), unname(a$fitted), tolerance = 1e-8)
})

test_that("linear_svm() solves its problems", {
  p <- sim_patients(200, noise = 5, seed = 1); X <- cbind(scale(model.matrix(event5y ~ ., p)[, -1]), 1); y <- 2 * p$event5y - 1
  f <- linear_svm(event5y ~ ., p, cost = 0.1, tol = 1e-6, epochs = 3000); w <- colSums(f$alpha * y * X)
  expect_equal(unname(w), unname(c(f$w, f$b)), tolerance = 1e-8); expect_equal(tail(f$history, 1), sum(f$alpha) - sum(w^2) / 2, tolerance = 1e-4)
  f <- linear_svm(event5y ~ ., p, cost = 0.1, loss = "squared_hinge"); g <- c(f$w, 0) - 0.2 * drop(crossprod(X, y * pmax(0, 1 - y * drop(X %*% c(f$w, f$b)))))
  expect_lt(max(abs(g)), 1e-4)
  f <- linear_svm(event5y ~ ., p, cost = 0.05, loss = "squared_hinge", penalty = "l1"); g <- 0.1 * drop(crossprod(X, y * pmax(0, 1 - y * drop(X %*% c(f$w, f$b)))))
  k <- f$w != 0; expect_lt(max(abs(g[seq_along(k)][k] - sign(f$w[k]))), 1e-3); expect_true(all(abs(g[seq_along(k)][!k]) <= 1 + 1e-3))
  expect_equal(predict(f, p, "score"), unname(f$fitted))
})

test_that("kernels", {
  X <- as.matrix(d[1:2]); K <- kernel_matrix(X, kernel = "poly", gamma = 1, coef0 = 1)
  phi <- cbind(1, sqrt(2) * X, X^2, sqrt(2) * X[, 1] * X[, 2]); expect_equal(K, tcrossprod(phi), ignore_attr = TRUE)
  P <- sweep(phi, 2, colMeans(phi)); expect_equal(kernel_center(K), tcrossprod(P), ignore_attr = TRUE); expect_equal(kernel_center(K, K[1:3, ]), kernel_center(K)[1:3, ])
  expect_equal(kernel_distance(K), as.matrix(dist(phi))^2, ignore_attr = TRUE, tolerance = 1e-8); expect_equal(diag(kernel_normalize(K)), rep(1, 120), ignore_attr = TRUE)
  R <- kernel_matrix(X, gamma = 0.7); expect_equal(tcrossprod(nystrom(X, 120, gamma = 0.7, seed = 1)$Z), R, tolerance = 1e-6, ignore_attr = TRUE)
  h <- incomplete_cholesky(X, 120, 1e-10, gamma = 0.7); expect_equal(tcrossprod(h$Z), R, tolerance = 1e-6, ignore_attr = TRUE); expect_equal(h$map(X), h$Z, tolerance = 1e-5, ignore_attr = TRUE)
  expect_lt(mean(abs(tcrossprod(random_fourier(X, 20000, 0.7, seed = 1)$Z) - R)), 0.02)
  expect_equal(string_kernel("abab", "ab", 2, FALSE)[1], 2); expect_error(kernel_spec("rbf", gamma = -1))
})

test_that("kernel ridge and logistic regression", {
  r <- cars; f <- kernel_ridge(dist ~ speed, r, lambda = 0.3, gamma = 1); X <- scale(r$speed)[, 1]; K <- exp(-outer(X, X, "-")^2)
  l <- vapply(1:5, function(i) { s <- solve(rbind(cbind(K[-i, -i] + diag(0.3, 49), 1), c(rep(1, 49), 0)), c(r$dist[-i], 0)); r$dist[i] - sum(K[i, -i] * s[1:49]) - s[50] }, 0)
  expect_equal(f$loo[1:5], l); expect_equal(predict(f, r), unname(f$fitted), ignore_attr = TRUE)
  f0 <- kernel_ridge(dist ~ speed, r, lambda = 0.3, gamma = 1, intercept = FALSE); V <- f0$s2 * (K + diag(0.3, 50))
  expect_equal(f0$loglik, -(50 * log(2 * pi) + as.numeric(determinant(V)$modulus) + sum(r$dist * solve(V, r$dist))) / 2)
  g <- kernel_logistic(y ~ ., d, lambda = 0.1, gamma = 1); expect_equal(0.1 * g$coef, (d$y == "B") - g$fitted, tolerance = 1e-5, ignore_attr = TRUE)
  p <- sim_patients(300, noise = 0, seed = 1); expect_equal(unname(kernel_logistic(event5y ~ ., p, "linear", lambda = 1e-7)$fitted), unname(fitted(glm(event5y ~ ., binomial, p))), tolerance = 1e-4)
})

test_that("kernel PCA, discriminant analysis and multiple kernels", {
  u <- kernel_pca(iris[1:4], 3, "linear"); expect_equal(abs(u$scores), abs(prcomp(iris[1:4], scale. = TRUE)$x[, 1:3]), ignore_attr = TRUE)
  u <- kernel_pca(iris[1:4], 2, gamma = 0.3); expect_equal(predict(u, iris[1:4]), u$scores, ignore_attr = TRUE)
  skip_if_not_installed("MASS"); k <- kernel_discriminant(Species ~ ., iris, "linear", ridge = 1e-9); l <- predict(MASS::lda(Species ~ ., iris))
  expect_equal(abs(diag(cor(k$scores, l$x))), c(1, 1), ignore_attr = TRUE); expect_identical(predict(k, iris), l$class)
  X <- scale(as.matrix(d[1:2])); m <- multi_kernel(list(kernel_matrix(X[, 1]), kernel_matrix(X[, 2])), d$y, tol = 1e-6); expect_equal(sum(m$eta), 1); expect_true(all(diff(m$objective) < 1e-3))
})

test_that("calibrators and learners", {
  set.seed(1); s <- rnorm(300); y <- rbinom(300, 1, plogis(2 * s)); f <- score_calibrator(y, s); expect_equal(mean(f(s)), mean(y), tolerance = 0.02)
  g <- score_calibrator(y, s, "isotonic")(sort(s)); expect_true(all(diff(g) >= -1e-12) && all(g >= 0 & g <= 1))
  for (l in list(learner_svm(gamma = 1), learner_svm(gamma = 1, calibrate = "platt"), learner_klogistic(gamma = 1))) { p <- predict(ml_fit(l, y ~ ., d), d2); expect_true(all(p >= 0 & p <= 1)); expect_gt(mean((p > 0.5) == (d2$y == "B")), 0.8) }
  m <- ml_fit(learner_ovo(learner_svm()), Species ~ ., iris); expect_equal(dim(predict(m, iris)), c(150L, 3L))
  expect_length(predict(ml_fit(learner_svr(cost = 10, epsilon = 5), dist ~ speed, cars), cars), 50); expect_length(predict(ml_fit(learner_kridge(), dist ~ speed, cars), cars), 50)
  expect_error(svm(y ~ ., transform(d, x1 = NA)))
  f <- tempfile(fileext = ".pdf"); grDevices::pdf(f); plot(svm(y ~ ., d), d); plot(svr(dist ~ speed, cars, epsilon = 5), cars); plot(one_class_svm(~ x1 + x2, d), d); grDevices::dev.off(); expect_true(file.exists(f))
})
