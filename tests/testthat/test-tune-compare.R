d <- sim_patients(500, noise = 15, seed = 8); rs <- rs_cv(d, 5, strata = "event5y", seed = 1)
g <- param_grid(lambda = 10^seq(-3, 1, 0.5))

test_that("tuning reproduces cv_evaluate and the 1-SE rule", {
  t <- tune(learner_ridge, g, event5y ~ ., d, rs, "logloss", rule = "1se", complexity = ~ -lambda, family = "binomial")
  e <- cv_evaluate(learner_ridge(g$lambda[4], "binomial"), event5y ~ ., d, rs, "logloss")
  expect_equal(t$results$mean[4], e$summary$mean)
  ok <- t$results$mean <= t$limit
  expect_equal(t$selected$lambda, max(g$lambda[ok])); expect_equal(t$best, which.min(t$results$mean))
  u <- tune(learner_ridge, g, event5y ~ ., d, rs, "auc", family = "binomial")
  expect_equal(u$best, which.max(u$results$mean))
  expect_error(tune(learner_ridge, g, event5y ~ ., d, rs, rule = "1se", family = "binomial"), "complexity")
})

test_that("nested CV keeps the outer data out of the selection", {
  a <- nested_cv(learner_ridge, g, event5y ~ ., d, rs, 4, "logloss", strata = "event5y", seed = 2, family = "binomial")
  expect_equal(nrow(a$selected), 5); expect_setequal(a$predictions$row, 1:500)
  z <- d; i <- rs$test[[1]]; z$event5y[i] <- 1 - z$event5y[i]
  b <- nested_cv(learner_ridge, g, event5y ~ ., z, rs, 4, "logloss", seed = 2, family = "binomial")
  c <- nested_cv(learner_ridge, g, event5y ~ ., d, rs, 4, "logloss", seed = 2, family = "binomial")
  expect_equal(b$predictions$pred[b$predictions$set == 1], c$predictions$pred[c$predictions$set == 1])
})

test_that("paired comparisons agree with base R", {
  y <- d$event5y; p <- attr(d, "risk"); set.seed(1); q <- plogis(qlogis(p) + rnorm(500))
  a <- compare_loss(y, p, q); t <- t.test((y - p)^2, (y - q)^2, paired = TRUE)
  expect_equal(a$p.value, t$p.value); expect_equal(a$ci, as.numeric(t$conf.int))
  A <- p >= 0.2; B <- q >= 0.2; m <- mcnemar.test(table(A == y, B == y))
  k <- compare_mcnemar(y, A, B, exact = FALSE)
  expect_equal(k$p.value, m$p.value); expect_equal(k$statistic, unname(m$statistic))
  n10 <- k$table[1, 2]; n01 <- k$table[2, 1]
  expect_equal(compare_mcnemar(y, A, B, exact = TRUE)$p.value, binom.test(n10, n10 + n01)$p.value)
  b <- compare_boot(y, p, q, "brier", B = 3000, seed = 1)
  expect_equal(b$se, a$se, tolerance = 0.05); expect_equal(b$ci, a$ci, tolerance = 0.1)
  expect_equal(compare_loss(y, p, q, margin = 1)$verdict, "practically equivalent")
  r <- compare_resampled(c(.1, .2, .15, .05), 80, 20)
  expect_equal(r$se^2, (1 / 4 + 20 / 80) * var(c(.1, .2, .15, .05)))
})

test_that("bootstrap validation follows Efron and Tibshirani", {
  b <- boot_validate(learner_lm(), mpg ~ ., mtcars, "mse", B = 100, seed = 1)$estimates
  expect_equal(b[["boot632"]], 0.368 * b[["apparent"]] + 0.632 * b[["oob"]])
  expect_equal(b[["corrected"]], b[["apparent"]] - b[["optimism"]])
  f <- fitted(lm(mpg ~ ., mtcars))
  expect_equal(b[["no_information"]], mean(outer(mtcars$mpg, f, "-")^2))
  # a memorising rule on pure noise: .632+ is close to one half, .632 is not
  set.seed(1); z <- data.frame(matrix(rnorm(80 * 5), 80), y = rep(0:1, 40))
  e <- boot_validate(learner_knn(1), y ~ ., z, "error", B = 200, seed = 1)$estimates
  expect_equal(e[["apparent"]], 0); expect_equal(e[["no_information"]], 0.5)
  expect_gt(e[["boot632plus"]], e[["boot632"]] + 0.1)
})

test_that("bias-variance simulation matches theory for a linear model", {
  b <- bias_variance(learner_poly(1), function(x) 1 + x, 1, 50, function(n) runif(n, -1, 1), R = 4000, seed = 1)
  expect_equal(b$bias2, 0, tolerance = 2e-3); expect_equal(b$variance, 2 / 50, tolerance = 0.1)
})
