test_that("bounds for a fixed hypothesis and finite classes", {
  expect_equal(kl_bernoulli(0.1, kl_upper(0.1, 0.03)), 0.03, tolerance = 1e-8); expect_equal(kl_upper(0, 0.1), 1 - exp(-0.1)); expect_equal(kl_upper(1, 0.1), 1)
  expect_equal(risk_bound(0.05, 200, method = "exact"), binom.test(10, 200, alternative = "less")$conf.int[2]); expect_equal(risk_bound(1, 10, method = "exact"), 1)
  expect_equal(risk_bound(0.1, 100, 0.05), 0.1 + sqrt(log(20) / 200)); expect_equal(risk_bound(0.1, 100, 0.05, log_size = log(10)), risk_bound(0.1, 100, 0.005))
  expect_equal(risk_bound(0.1, 100, 0.05, "exact", log(10)), risk_bound(0.1, 100, 0.005, "exact"))
  r <- vapply(c("exact", "kl", "hoeffding"), function(m) risk_bound(0.05, 200, method = m), 0); expect_true(all(diff(r) > 0)); expect_error(risk_bound(0.1, 100, method = "bernstein")); expect_error(risk_bound(0.123, 10, method = "exact"))
  expect_lt(risk_bound(0.02, 5000, method = "bernstein", var = 0.02 * 0.98), risk_bound(0.02, 5000))
  p <- c(0.02, 0.2); for (q in p) for (m in c("exact", "kl", "hoeffding")) expect_gte(sum(dbinom(0:50, 50, q)[risk_bound(0:50 / 50, 50, 0.1, m) >= q]), 0.9)      # exact coverage
})

test_that("sample sizes, structural risk minimisation and PAC-Bayes", {
  expect_equal(pac_size(0.1, 0.05, size = 100), ceiling(log(2000) / 0.1)); n <- pac_size(0.1, 0.05, size = 50, setting = "agnostic"); expect_lte(2 * sqrt(log(2 * 50 / 0.05) / (2 * n)), 0.1); expect_gt(2 * sqrt(log(2 * 50 / 0.05) / (2 * (n - 1))), 0.1)
  f <- function(n) log(2) + growth_bound(2 * n, 3, log = TRUE) - n * 0.05 * log(2); n <- pac_size(0.1, 0.05, d = 3); expect_lte(f(n), log(0.05)); expect_gt(f(n - 1), log(0.05)); expect_error(pac_size(0.1, 0.05))
  s <- srm(c(0.3, 0.1, 0.1), 1000, d = 1:3); expect_equal(which(s$selected), 2L); expect_equal(s$bound, s$risk + s$penalty); expect_equal(s$bound[2], vc_bound(0.1, 1000, 2, 0.05 * 6 / (pi^2 * 4)))
  r <- c(0.1, 0.2, 0.5); g <- gibbs_posterior(r, 20); expect_equal(sum(g$prob), 1); obj <- function(p) sum(p * r) + sum(p * log(3 * p)) / 20; for (i in 1:20) { p <- prop.table(rexp(3)); expect_gte(obj(p), obj(g$prob)) }
  expect_equal(gibbs_posterior(r, 0)$kl, 0); expect_equal(gibbs_posterior(r, 1e5)$kl, log(3)); expect_lt(pac_bayes_bound(0.05, 5, 1000), pac_bayes_bound(0.05, 5, 1000, type = "mcallester"))
  expect_equal(stability_bound(0.1, 0, 100), 0.1 + sqrt(log(20) / 200)); expect_equal(rademacher_bound(0, 0.01, 1e4), 0.02 + 3 * sqrt(log(40) / 2e4)); expect_true(all(diff(vc_bound(0, 10^(2:5), 5, type = "vapnik")) <= 0))
})

test_that("labellings and VC dimensions", {
  set.seed(1); for (p in 1:3) for (m in c(3, 5, 7)) expect_equal(nrow(dichotomies(matrix(rnorm(m * p), m))), linear_dichotomies(m, p)); x <- matrix(rnorm(8), 8)
  expect_equal(nrow(dichotomies(x, "threshold")), 9); expect_equal(nrow(dichotomies(x, "interval")), 1 + 8 * 9 / 2); expect_equal(nrow(dichotomies(x, "stump")), 16); expect_equal(nrow(dichotomies(x, "intervals", 2)), growth_bound(8, 4))
  expect_equal(nrow(dichotomies(matrix(rnorm(10), 5), "linear0")), linear_dichotomies(5, 2, FALSE))
  X <- cbind(c(0, 1, 0, 1), c(0, 0, 1, 1)); expect_false(realizable(X, c(1, 0, 0, 1))); expect_true(realizable(X, c(1, 0, 0, 0))); expect_equal(nrow(dichotomies(X)), 14); expect_false(shatters(cbind(1:3, 1:3))); expect_true(shatters(cbind(c(0, 1, 0), c(0, 0, 1))))
  expect_false(realizable(cbind(c(0, 1, 2), 0), c(1, 0, 1))); expect_false(realizable(c(1, 1), 0:1, "interval")); D <- cbind(c(-1, 1, 0, 0), c(0, 0, -1, 1)); expect_true(shatters(D, "rectangle")); expect_false(shatters(X, "rectangle"))
  expect_equal(vc_search("linear", 2, tries = 5, seed = 1)$shattered, c(TRUE, TRUE, TRUE, FALSE, FALSE)); expect_equal(vc_search("rectangle", 2, 5, 100, seed = 1)$labellings[5] < 32, TRUE)
  expect_true(shatters(1:3, function(x, y) TRUE)); expect_equal(growth_bound(5, 9), 32); expect_equal(growth_bound(10, 2), 56); expect_equal(growth_bound(10, 2, TRUE), log(56))
  m <- 4:12; expect_equal(growth_bound(m, 3), linear_dichotomies(m, 2) * 0 + 1 + m + choose(m, 2) + choose(m, 3)); expect_true(all(linear_dichotomies(m, 2) <= growth_bound(m, 3)))
})

test_that("Rademacher complexity", {
  set.seed(2); X <- matrix(rnorm(24), 8); S <- as.matrix(expand.grid(rep(list(c(-1, 1)), 8))); ex <- mean(sqrt(rowSums((S %*% X)^2))) / 8; r <- rademacher(X, "l2", 2, 4000, seed = 1)
  expect_lt(abs(r$estimate - 2 * ex), 4 * r$se); expect_lte(2 * ex, r$bound); k <- rademacher(tcrossprod(X), "kernel", 2, 4000, seed = 1); expect_equal(k$estimate, r$estimate); expect_equal(k$bound, r$bound)
  l <- rademacher(X, "l1", 2, seed = 1); expect_lt(l$estimate, l$bound); expect_lte(l$estimate, rademacher(X, "l2", 2, seed = 1)$estimate); u <- rademacher(X, function(s) 2 * sqrt(sum(crossprod(X, s)^2)) / 8, reps = 4000, seed = 1); expect_equal(u$estimate, r$estimate); expect_true(is.na(u$bound))
  for (cl in c("threshold", "interval", "stump")) { a <- rademacher(X[, 1], cl, reps = 200, seed = 3); b <- rademacher(t(dichotomies(X[, 1], cl)), "finite", reps = 200, seed = 3); expect_equal(a$sup, b$sup); expect_lt(a$estimate, a$bound) }
  expect_output(print(r), "Rademacher"); d <- sim_moons(60, seed = 1); a <- noise_fit(learner_knn(1), y ~ ., d, 5, 1); b <- noise_fit(learner_logistic(), y ~ ., d, 20, 1); expect_equal(a[["accuracy"]], 1); expect_lt(b[["correlation"]], 0.6)
})

test_that("stability and generalization gap", {
  set.seed(3); d <- data.frame(x = rnorm(30)); d$y <- d$x + rnorm(30); s <- stability(learner_lm(), y ~ x, d, d); f <- lm(y ~ x, d); h <- hatvalues(f); expect_equal(s$pointwise, mean((resid(f) / (1 - h))^2 - resid(f)^2)); expect_equal(dim(s$change), c(30, 30)); expect_output(print(s), "removed")
  e <- data.frame(x = rnorm(30), y = rnorm(30)); q <- stability(learner_lm(), y ~ x, d, e, pool = e, index = 1:5, clip = 1); expect_lte(q$uniform, 1); g <- lm(y ~ x, rbind(e[1, ], d[-1, ])); expect_equal(q$change[1, ], unname(abs(pmin((e$y - predict(g, e))^2, 1) - pmin((e$y - predict(f, e))^2, 1)))); expect_error(stability(learner_lm(), y ~ x, d, e, "rmse"))
  z <- gen_gap(list(lm = learner_lm()), y ~ x, function(n) data.frame(x = x <- rnorm(n), y = x + rnorm(n)), n = 20, R = 300, seed = 1); ex <- (1 + 1 / 20) * (1 + 1 / 17) - 18 / 20       # exact expectation for a normal predictor
  expect_lt(abs(z$gap - ex), 5 * z$se + 0.05)
})

test_that("surrogate losses, minimum norm regression and importance weights", {
  loss <- c("hinge", "logistic", "exponential", "squared")
  for (l in loss) for (th in c(0.1, 0.5, 0.9)) { eta <- (1 + th) / 2; C <- function(a) eta * surrogate_loss(a, l) + (1 - eta) * surrogate_loss(-a, l); H <- optimize(C, c(-10, 10), tol = 1e-10)$objective; expect_equal(C(0) - H, psi_transform(th, l), tolerance = 1e-6) }
  expect_equal(surrogate_loss(c(-800, 0, 800), "logistic"), c(800, log(2), 0)); expect_equal(surrogate_loss(c(-1, 0, 1)), c(1, 1, 0)); expect_equal(psi_transform(1, "logistic"), log(2))
  set.seed(1); X <- matrix(rnorm(40), 5); b <- min_norm_ls(X, 1:5); expect_equal(drop(X %*% b), as.numeric(1:5)); expect_equal(b, drop(t(X) %*% solve(tcrossprod(X), 1:5))); expect_equal(min_norm_ls(t(X), 1:8), unname(coef(lm(1:8 ~ t(X) - 1))))
  r <- double_descent(15, c(3, 60), rep(0.3, 60), 0.5, 1500, seed = 1); expect_equal(r$mean, r$theory, tolerance = 0.06); expect_lt(r$train[2], 1e-12); expect_equal(double_descent(15, 15, rep(1, 20), reps = 2, seed = 1)$theory, Inf)
  x <- rnorm(4000); w <- density_ratio(x, rnorm(4000, 0.5)); expect_gt(cor(log(w), 0.5 * x - 0.125), 0.99); v <- weighted_risk((x - 0.5)^2, w); expect_lt(abs(v[["estimate"]] - 1), 5 * v[["se"]]); expect_lt(v[["ess"]], 4000); expect_equal(weighted_risk(x, rep(1, 4000))[["estimate"]], mean(x))
})

test_that("stability of classifiers with a factor outcome", {
  d <- sim_moons(40, seed = 1); d$y <- factor(d$y, labels = c("a", "b")); e <- sim_moons(50, seed = 2); e$y <- factor(e$y, labels = c("a", "b"))
  s <- stability(learner_logistic(), y ~ ., d, e, loss = "error", index = 1:10); expect_true(all(s$change %in% 0:1)); expect_true(s$uniform >= s$hypothesis)
})
