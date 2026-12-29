set.seed(3)
W <- data.frame(g = factor(rep(c("a", "b", "c"), c(60, 90, 50))), x1 = rnorm(200), x2 = rnorm(200), x3 = rexp(200))
W$x1 <- W$x1 + c(0, 1, 2)[W$g]; W$x2 <- W$x2 * c(1, 1.5, 0.7)[W$g] + c(0, 1, -0.5)[W$g]

test_that("LDA and QDA agree with MASS", {
  skip_if_not_installed("MASS")
  a <- discriminant(g ~ ., W); m <- MASS::lda(g ~ ., W)
  expect_equal(predict(a, W, "prob"), predict(m, W)$posterior, ignore_attr = TRUE)
  expect_equal(abs(a$axes), abs(m$scaling), ignore_attr = TRUE)
  expect_equal(unname(a$share), m$svd^2 / sum(m$svd^2))
  expect_equal(abs(predict(a, W, "axes")), abs(predict(m, W)$x), ignore_attr = TRUE)
  pr <- c(.2, .3, .5)
  expect_equal(predict(discriminant(g ~ ., W, "qda", pr), W, "prob"),
               predict(MASS::qda(g ~ ., W, prior = pr), W)$posterior, ignore_attr = TRUE)
  expect_equal(as.character(predict(a, W, "class")), as.character(predict(m, W)$class))
  z <- W; z$x4 <- z$x1; expect_error(discriminant(g ~ ., z), "singular"); expect_s3_class(discriminant(g ~ ., z, shrink = 0.1), "omniml_da")
})

test_that("multinomial and ordinal regression agree with nnet and MASS", {
  skip_if_not_installed("nnet"); skip_if_not_installed("MASS")
  a <- multinom_reg(g ~ ., W); m <- nnet::multinom(g ~ ., W, trace = FALSE, reltol = 1e-14, maxit = 1000, Hess = TRUE)
  expect_equal(a$coefficients, coef(m), tolerance = 1e-4); expect_equal(a$loglik, as.numeric(logLik(m)))
  expect_equal(unname(sqrt(diag(a$vcov))), unname(as.vector(t(summary(m)$standard.errors))), tolerance = 1e-3)
  expect_equal(predict(ml_fit(learner_softmax(), g ~ ., W), W), predict(a, W), tolerance = 1e-6)
  h <- MASS::housing; h <- h[rep(seq_len(nrow(h)), h$Freq), ]
  o <- ordinal_reg(Sat ~ Infl + Type + Cont, h); p <- MASS::polr(Sat ~ Infl + Type + Cont, h, Hess = TRUE)
  expect_equal(o$coefficients, coef(p), tolerance = 1e-3, ignore_attr = TRUE); expect_equal(unname(o$alpha), unname(p$zeta), tolerance = 1e-3)
  expect_equal(o$loglik, as.numeric(logLik(p)), tolerance = 1e-7)
  expect_equal(unname(sqrt(diag(o$vcov))[-(1:2)]), unname(sqrt(diag(vcov(p)))[1:6]), tolerance = 1e-3)
  expect_equal(rowSums(predict(o, h[1:5, ])), rep(1, 5))
})

test_that("penalised softmax agrees with glmnet", {
  skip_if_not_installed("glmnet")
  X <- scale(as.matrix(W[-1])); l <- 0.05
  m <- glmnet::glmnet(X, W$g, "multinomial", alpha = 0, lambda = 2 * l, standardize = FALSE, thresh = 1e-14)
  P <- predict(m, X, type = "response")[, , 1]
  expect_equal(predict(ml_fit(learner_softmax(l), g ~ ., W), W), P, tolerance = 1e-5, ignore_attr = TRUE)
})

test_that("all classifiers return probabilities and work with resampling", {
  L <- list(learner_lda(), learner_qda(), learner_softmax(), learner_knn(7), learner_ovr(learner_logistic()),
            learner_ovo(learner_logistic()), learner_ordinal())
  rs <- rs_cv(W, 4, strata = "g", seed = 1)
  for (l in L) {
    P <- predict(ml_fit(l, g ~ ., W), W[5:9, ]); expect_equal(dim(P), c(5, 3)); expect_equal(unname(rowSums(P)), rep(1, 5))
    e <- cv_evaluate(l, g ~ ., W, rs, c("error_rate", "mbrier", "macro_f1")); expect_lt(e$summary$pooled[1], 0.5)
  }
  t <- tune(learner_softmax, param_grid(lambda = c(0.001, 0.1, 10)), g ~ ., W, rs, "mlogloss")
  expect_lt(t$selected$lambda, 10)
  n <- nested_cv(learner_softmax, param_grid(lambda = c(0.001, 0.1)), g ~ ., W, rs, 3, "mlogloss", strata = "g", seed = 1)
  expect_equal(nrow(n$predictions), 200)
  Q <- W; Q$g <- factor(ifelse(Q$g == "a", "no", "yes"))
  expect_equal(predict(ml_fit(learner_lda(), g ~ ., Q), Q), unname(predict(discriminant(g ~ ., Q), Q, "prob")[, "yes"]))
  expect_equal(predict(ml_fit(learner_softmax(), g ~ ., Q), Q), unname(predict(ml_fit(learner_logistic(), g ~ ., Q), Q)), tolerance = 1e-6)
})

test_that("rebalancing touches the training rows only", {
  d <- sim_patients(600, noise = 0, seed = 9); n1 <- sum(d$event5y); n0 <- 600 - n1
  expect_equal(as.vector(table(balance_classes(d, "event5y", "under", seed = 1)$event5y)), c(n1, n1))
  for (m in c("over", "smote")) expect_equal(as.vector(table(balance_classes(d, "event5y", m, 0.5, seed = 1)$event5y)), c(n0, round(n0 / 2)))
  s <- balance_classes(d, "event5y", "smote", seed = 1)[-(1:600), ]
  expect_true(all(s$event5y == 1)); mi <- d[d$event5y == 1, ]
  expect_true(all(s$age >= min(mi$age) & s$age <= max(mi$age)))
  l <- ml_pipeline(step_balance("under"), learner_logistic()); rs <- rs_cv(d, 5, strata = "event5y", seed = 1)
  expect_equal(nrow(cv_evaluate(l, event5y ~ ., d, rs, "auc")$predictions), 600)
})

test_that("prior correction and class weights agree with theory", {
  expect_equal(prior_correct(0.5, 0.5, 0.02), 0.02)
  d <- sim_patients(40000, noise = 0, seed = 10); pi <- mean(d$event5y)
  a <- predict(ml_fit(learner_logistic(), event5y ~ ., d), d)
  w <- predict(ml_fit(learner_logistic(class_weight = c(1, 5)), event5y ~ ., d), d)
  expect_equal(plogis(qlogis(w) - log(5)), a, tolerance = 0.02)
  u <- balance_classes(d, "event5y", "under", seed = 1)
  p <- predict(ml_fit(learner_logistic(), event5y ~ ., u), d)
  expect_equal(prior_correct(p, 0.5, pi), a, tolerance = 0.05)
})

test_that("plot_regions returns the predicted classes", {
  pdf(NULL); on.exit(dev.off()); f <- ml_fit(learner_lda(), g ~ x1 + x2, W); r <- plot_regions(f, W, grid = 20)
  expect_equal(r$class, colnames(predict(f, r))[max.col(predict(f, r), "first")])
  expect_error(plot_regions(ml_fit(learner_lda(), g ~ ., W), W), "two numeric")
})
