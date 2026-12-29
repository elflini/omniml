d <- sim_patients(503, noise = 8, seed = 5)

test_that("folds partition the data, are balanced and reproducible", {
  a <- rs_cv(d, 7, repeats = 2, strata = "event5y", seed = 1)
  for (r in 1:2) expect_setequal(unlist(a$test[a$rep == r]), 1:503)
  expect_lte(diff(range(lengths(a$test))), 1)
  ev <- vapply(a$test, function(i) sum(d$event5y[i]), 0); expect_lte(diff(range(ev)), 1)
  expect_true(all(mapply(function(x, y) !length(intersect(x, y)), a$train, a$test)))
  expect_identical(a, rs_cv(d, 7, repeats = 2, strata = "event5y", seed = 1))
  set.seed(9); u <- runif(1); set.seed(9); invisible(rs_cv(d, 5, seed = 1)); expect_equal(runif(1), u)
})

test_that("groups are never split", {
  z <- sim_clusters(41, 5, seed = 2)
  for (rs in list(rs_cv(z, 5, group = "id", seed = 1), rs_cv(z, 5, group = "id", strata = "y", seed = 1),
                  rs_holdout(z, 0.7, 5, group = "id", seed = 1), rs_boot(z, 5, "id", 1), rs_group(z, "id")))
    expect_true(all(mapply(function(a, b) !length(intersect(z$id[a], z$id[b])), rs$train, rs$test)))
  expect_length(rs_group(z, "id")$train, 41)
  s <- split_data(z, c(train = 0.6, test = 0.4), group = "id", seed = 1)
  expect_length(intersect(s$train$id, s$test$id), 0)
  expect_error(rs_cv(z, 42, group = "id"), "fewer groups")
})

test_that("time windows respect the order and the gap", {
  a <- rs_time(1:36, initial = 11, horizon = 6, step = 6, gap = 2)
  expect_equal(range(a$train[[1]]), c(1, 12)); expect_equal(range(a$test[[1]]), c(15, 20))
  expect_true(all(mapply(function(x, y) min(y) - max(x) > 2, a$train, a$test)))
  b <- rs_time(1:36, initial = 11, horizon = 6, step = 6, window = "sliding")
  expect_true(all(lengths(b$train) == 12))
})

test_that("splits are exact", {
  s <- split_data(d, strata = "event5y", seed = 1)
  expect_setequal(unlist(attr(s, "index")), 1:503); expect_equal(sum(vapply(s, nrow, 0L)), 503)
})

test_that("cross-validation agrees with boot::cv.glm and with the LOO identity", {
  l <- loo_linear(mpg ~ wt + hp, mtcars)
  cv <- cv_evaluate(learner_lm(), mpg ~ wt + hp, mtcars, rs_loo(mtcars))
  expect_equal(l$loocv, cv$summary$pooled); expect_equal(l$df, 3)
  expect_equal(l$leverage, unname(hatvalues(lm(mpg ~ wt + hp, mtcars))))
  skip_if_not_installed("boot")
  g <- glm(mpg ~ wt + hp, data = mtcars)
  expect_equal(l$loocv, boot::cv.glm(mtcars, g)$delta[1])
  # ridge with the penalty n * lambda held fixed
  X <- scale(mtcars[c("wt", "hp")]); y <- mtcars$mpg; m <- data.frame(y, X); lam <- 0.3; n <- 32
  P <- diag(c(0, 1, 1)) * n * lam; Z <- cbind(1, X)
  brute <- vapply(1:n, function(i) sum(Z[i, ] * solve(crossprod(Z[-i, ]) + P, crossprod(Z[-i, ], y[-i]))), 0)
  expect_equal(loo_linear(y ~ wt + hp, m, lam)$loo_pred, brute)
})

test_that("pipelines learn from the training rows only", {
  z <- d; z$age[sample(503, 50)] <- NA
  p <- ml_pipeline(step_impute(), step_scale(), step_select(3), learner_logistic())
  f <- ml_fit(p, event5y ~ ., z[1:300, ])
  a <- predict(f, z[301:503, ]); b <- vapply(301:503, function(i) predict(f, z[i, ]), 0)
  expect_equal(unname(a), unname(b))
  expect_false(anyNA(cv_evaluate(p, event5y ~ ., z, rs_cv(z, 5, seed = 1), "auc")$predictions$pred))
  expect_error(cv_evaluate(learner_logistic(), event5y ~ ., z, rs_cv(z, 5, seed = 1), "auc"))
})
