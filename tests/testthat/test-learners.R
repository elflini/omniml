d <- sim_patients(400, noise = 10, seed = 6); X <- as.matrix(d[names(d) != "event5y"])

test_that("unpenalised learners reproduce lm and glm", {
  expect_equal(predict(ml_fit(learner_lm(), mpg ~ wt + factor(cyl), mtcars), mtcars),
               unname(fitted(lm(mpg ~ wt + factor(cyl), mtcars))), ignore_attr = TRUE)
  g <- glm(event5y ~ ., binomial, d, control = list(epsilon = 1e-12))
  expect_equal(predict(ml_fit(learner_logistic(), event5y ~ ., d), d), fitted(g), tolerance = 1e-6, ignore_attr = TRUE)
  expect_equal(predict(ml_fit(learner_ridge(0, "binomial"), event5y ~ ., d), d), fitted(g), tolerance = 1e-6, ignore_attr = TRUE)
  expect_equal(predict(ml_fit(learner_poly(4), mpg ~ wt, mtcars), mtcars),
               unname(fitted(lm(mpg ~ poly(wt, 4), mtcars))), ignore_attr = TRUE)
})

test_that("ridge agrees with glmnet", {
  skip_if_not_installed("glmnet")
  S <- scale(X); l <- 0.05
  a <- glmnet::glmnet(S, d$event5y, "binomial", alpha = 0, lambda = 2 * l, standardize = FALSE, thresh = 1e-14)
  b <- ml_fit(learner_ridge(l, "binomial"), event5y ~ ., d)$model$coef
  expect_equal(unname(b), unname(as.numeric(coef(a))), tolerance = 1e-5)
  y <- d$sbp; Z <- S[, setdiff(colnames(S), "sbp")]
  g <- glmnet::glmnet(Z, y, alpha = 0, lambda = l, standardize = FALSE, thresh = 1e-16)
  h <- ml_fit(learner_ridge(l), sbp ~ . - event5y, d)$model$coef
  # glmnet rescales the penalty by sd(y) (denominator n) for the gaussian family
  sy <- sqrt(mean((y - mean(y))^2))
  g2 <- glmnet::glmnet(Z, y / sy, alpha = 0, lambda = l, standardize = FALSE, thresh = 1e-16)
  expect_equal(unname(h), unname(as.numeric(coef(g2))) * sy, tolerance = 1e-4)
})

test_that("knn agrees with class::knn for odd k", {
  skip_if_not_installed("class")
  a <- predict(ml_fit(learner_knn(5, FALSE), event5y ~ ., d[1:300, ]), d[301:400, ])
  b <- class::knn(X[1:300, ], X[301:400, ], d$event5y[1:300], 5)
  expect_equal(as.integer(a >= 0.5), as.integer(as.character(b)))
})

test_that("factor outcomes are accepted", {
  z <- d; z$event5y <- factor(z$event5y, labels = c("no", "yes"))
  expect_equal(cv_evaluate(learner_logistic(), event5y ~ age, z, rs_cv(z, 5, seed = 1), c("auc", "logloss"))$summary,
               cv_evaluate(learner_logistic(), event5y ~ age, d, rs_cv(d, 5, seed = 1), c("auc", "logloss"))$summary)
})
