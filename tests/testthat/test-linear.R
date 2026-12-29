test_that("linreg agrees with lm, sandwich and car", {
  f <- mpg ~ wt + hp + factor(cyl); a <- linreg(f, mtcars); b <- lm(f, mtcars); s <- summary(b)
  expect_equal(a$coefficients, coef(b)); expect_equal(a$sigma, s$sigma)
  expect_equal(unname(summary(a)$coefficients[, c("se", "p.value")]), unname(s$coefficients[, c(2, 4)]))
  expect_equal(summary(a)$adj.r.squared, s$adj.r.squared)
  nd <- data.frame(wt = c(2, 6), hp = c(90, 300), cyl = c(4, 8))
  for (i in c("confidence", "prediction"))
    expect_equal(unname(predict(a, nd, i)), unname(predict(b, nd, interval = i)))
  g <- lm_diagnostics(a)
  expect_equal(g$leverage, unname(hatvalues(b))); expect_equal(g$cook, unname(cooks.distance(b)))
  expect_equal(g$studentized, unname(rstudent(b))); expect_equal(g$dffits, unname(dffits(b)))
  w <- mtcars$qsec; aw <- linreg(f, mtcars, w); bw <- lm(f, mtcars, weights = w)
  expect_equal(aw$coefficients, coef(bw)); expect_equal(unname(aw$leverage), unname(hatvalues(bw)))
  expect_equal(unname(summary(aw)$coefficients[, "se"]), unname(summary(bw)$coefficients[, 2]))
  expect_error(linreg(mpg ~ wt + I(2 * wt), mtcars), "rank deficient")
  skip_if_not_installed("sandwich")
  for (h in paste0("HC", 0:3)) {
    expect_equal(summary(a, h)$vcov, sandwich::vcovHC(b, h), ignore_attr = TRUE)
    expect_equal(summary(aw, h)$vcov, sandwich::vcovHC(bw, h), ignore_attr = TRUE)
  }
  skip_if_not_installed("car")
  expect_equal(vif(linreg(mpg ~ wt + hp + disp, mtcars)), car::vif(lm(mpg ~ wt + hp + disp, mtcars)))
})

test_that("logreg agrees with glm and with Firth's estimator in brglm2", {
  d <- sim_patients(600, noise = 2, seed = 4); f <- event5y ~ .
  a <- logreg(f, d); b <- glm(f, binomial, d, control = list(epsilon = 1e-14))
  expect_equal(a$coefficients, coef(b)); expect_equal(a$vcov, vcov(b), tolerance = 1e-5)
  expect_equal(a$deviance, deviance(b)); expect_equal(predict(a, d), unname(fitted(b)))
  w <- d$age / 50
  expect_equal(logreg(f, d, w)$coefficients, coef(suppressWarnings(glm(f, binomial, d, weights = w, control = list(epsilon = 1e-14)))))
  skip_if_not_installed("brglm2")
  s <- d[1:60, ]
  k <- logreg(f, s, firth = TRUE)
  h <- glm(f, binomial, s, method = brglm2::brglmFit, type = "AS_mean", control = list(epsilon = 1e-10, maxit = 1000))
  expect_equal(k$coefficients, coef(h), tolerance = 1e-5)
})

test_that("average effects agree with numerical standardisation and the delta method", {
  d <- sim_patients(800, noise = 0, seed = 5); f <- logreg(event5y ~ age * smoke + sbp, d)
  e <- average_effect(f, "smoke", d, c(0, 1)); g <- average_effect(f, "age", d)
  risk <- function(b, v) { z <- d; z$smoke <- v; mean(plogis(drop(model.matrix(~ age * smoke + sbp, z) %*% b))) }
  ame <- function(b) { h <- 1e-4; r <- function(s) { z <- d; z$age <- z$age + s; plogis(drop(model.matrix(~ age * smoke + sbp, z) %*% b)) }; mean(r(h) - r(-h)) / (2 * h) }
  b <- f$coefficients; num <- function(fn) vapply(seq_along(b), function(j) { h <- 1e-5 * max(1e-3, abs(b[j])); u <- v <- b; u[j] <- b[j] + h; v[j] <- b[j] - h; (fn(u) - fn(v)) / (2 * h) }, 0)
  G <- num(function(b) risk(b, 1) - risk(b, 0)); H <- num(ame)
  expect_equal(e$estimate[3], risk(b, 1) - risk(b, 0)); expect_equal(e$se[3], sqrt(drop(G %*% f$vcov %*% G)), tolerance = 1e-4)
  expect_equal(e$estimate[4], risk(b, 1) / risk(b, 0))
  expect_equal(g$estimate, ame(b), tolerance = 1e-6); expect_equal(g$se, sqrt(drop(H %*% f$vcov %*% H)), tolerance = 1e-4)
})

test_that("separation is detected exactly", {
  z <- function(x, y) check_separation(y ~ x, data.frame(x, y))$type
  expect_equal(z(1:6, c(0, 0, 0, 1, 1, 1)), "complete")
  expect_equal(z(c(1, 2, 3, 3, 4, 5), c(0, 0, 0, 1, 1, 1)), "quasi-complete")
  expect_equal(z(1:6, c(0, 0, 1, 0, 1, 1)), "none")
  # an empty cell of a binary predictor
  d <- data.frame(g = rep(0:1, c(40, 10)), x = rep(c(-1, 0, 1, 2, 0.5), 10), y = c(rep(0:1, 20), rep(1, 10)))
  s <- check_separation(y ~ g + x, d); expect_equal(s$type, "quasi-complete")
  expect_gt(s$direction[["g"]], 0)
  # random small samples: agreement with the behaviour of the iterations
  set.seed(1); r <- replicate(150, {
    d <- data.frame(matrix(rnorm(24 * 3), 24)); d$y <- rbinom(24, 1, plogis(2.5 * d$X1))
    if (length(unique(d$y)) < 2) return(TRUE)
    s <- check_separation(y ~ ., d)$type
    g <- suppressWarnings(glm(y ~ ., binomial, d, control = list(maxit = 200, epsilon = 1e-14)))
    m <- model.matrix(~ . - y, d) %*% coef(g) * (2 * d$y - 1)
    (s == "complete") == (min(m) > 5) })
  expect_true(all(r))
  expect_warning(logreg(y ~ x, data.frame(x = 1:6, y = c(0, 0, 0, 1, 1, 1))), "separation")
  expect_true(logreg(y ~ x, data.frame(x = 1:6, y = c(0, 0, 0, 1, 1, 1)), firth = TRUE)$converged)
})

test_that("elastic net agrees with glmnet and learner_ridge", {
  skip_if_not_installed("glmnet")
  d <- sim_patients(500, noise = 20, seed = 6); X <- scale(as.matrix(d[names(d) != "event5y"]))
  for (a in c(0.3, 1)) for (l in c(0.01, 0.05)) {
    g <- glmnet::glmnet(X, d$event5y, "binomial", alpha = a, lambda = l, standardize = FALSE, thresh = 1e-14)
    f <- ml_fit(learner_enet(l, a, "binomial"), event5y ~ ., d)
    expect_equal(unname(coef(f, standardized = TRUE)), unname(as.numeric(coef(g))), tolerance = 1e-5)
  }
  Z <- X[, colnames(X) != "sbp"]; y <- d$sbp
  g <- glmnet::glmnet(Z, y, alpha = 1, lambda = 0.8, standardize = FALSE, thresh = 1e-16)
  f <- ml_fit(learner_enet(0.8, 1), sbp ~ . - event5y, d)
  expect_equal(unname(coef(f, standardized = TRUE)), unname(as.numeric(coef(g))), tolerance = 1e-5)
  p <- function(l) predict(ml_fit(l, event5y ~ ., d), d)
  expect_equal(p(learner_enet(0.1, 0, "binomial")), unname(p(learner_ridge(0.05, "binomial"))), tolerance = 1e-6)
  q <- function(l) predict(ml_fit(l, sbp ~ . - event5y, d), d)
  expect_equal(q(learner_enet(0.1, 0)), unname(q(learner_ridge(0.1))), tolerance = 1e-6)
  pa <- penalty_path(event5y ~ ., d, alpha = 1, family = "binomial")
  expect_equal(pa$nonzero[1], 0); expect_gt(pa$nonzero[10], 0)
})

test_that("coefficients are returned on the original scale", {
  b <- coef(ml_fit(learner_ridge(0), mpg ~ wt + hp, mtcars))
  expect_equal(b, coef(lm(mpg ~ wt + hp, mtcars)), tolerance = 1e-8)
  expect_equal(coef(ml_fit(learner_lm(), mpg ~ wt + hp, mtcars)), coef(lm(mpg ~ wt + hp, mtcars)))
})

test_that("natural splines span the space of splines::ns", {
  skip_if_not_installed("splines")
  set.seed(2); d <- data.frame(x = runif(200, -2, 5)); d$y <- sin(d$x) + rnorm(200, sd = 0.2)
  a <- predict(ml_fit(learner_spline(5), y ~ x, d), d)
  expect_equal(a, unname(fitted(lm(y ~ splines::ns(x, 5), d))), tolerance = 1e-6)
  new <- data.frame(x = c(6, 7, 8)); expect_equal(diff(predict(ml_fit(learner_spline(5), y ~ x, d), new), differences = 2), 0, tolerance = 1e-8)
})
