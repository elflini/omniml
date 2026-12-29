d <- sim_patients(900, noise = 5, seed = 3)
y <- d$event5y; r <- attr(d, "risk")
set.seed(1); p <- plogis(qlogis(r) + rnorm(900, sd = 0.6)); q <- round(r, 2)   # q has ties

test_that("regression metrics match their definitions", {
  f <- lm(mpg ~ wt + hp, mtcars); m <- reg_metrics(mtcars$mpg, fitted(f), history = mtcars$mpg)
  expect_equal(m[["R2"]], summary(f)$r.squared)
  expect_equal(m[["MSE"]], mean(resid(f)^2)); expect_equal(m[["MAE"]], mean(abs(resid(f))))
  expect_equal(m[["MASE"]], mean(abs(resid(f))) / mean(abs(diff(mtcars$mpg))))
  expect_lt(reg_metrics(c(1, 2, 3), c(3, 2, 1))[["R2"]], 0)
  expect_true(is.na(reg_metrics(c(0, 1), c(1, 1))[["MAPE"]]))
})

test_that("interval score is a scaled sum of two pinball losses", {
  set.seed(2); z <- rnorm(300); a <- 0.1
  expect_equal(interval_metrics(z, -1.2, 1.7, 1 - a)[["score"]],
    2 / a * (pinball_loss(z, -1.2, a / 2) + pinball_loss(z, 1.7, 1 - a / 2)))
})

test_that("confusion measures satisfy known identities", {
  m <- class_metrics(y, p, 0.2)$metrics; h <- as.integer(p >= 0.2)
  expect_equal(m[["MCC"]], cor(y, h))
  expect_equal(m[["balanced_accuracy"]], roc_curve(y, h)$auc)
  expect_equal(m[["F1"]], 2 / (1 / m[["PPV"]] + 1 / m[["sensitivity"]]))
  a <- class_metrics(y, p, 0.2, prevalence = mean(y))$metrics
  expect_equal(a[["PPV"]], m[["PPV"]]); expect_equal(a[["NPV"]], m[["NPV"]])
  w <- suppressWarnings(prop.test(sum(h & y), sum(y), correct = FALSE)$conf.int)
  expect_equal(unname(class_metrics(y, p, 0.2)$ci["sensitivity", ]), as.numeric(w))
})

test_that("AUC, DeLong variance and partial AUC agree with pROC", {
  skip_if_not_installed("pROC")
  for (s in list(p, q)) {
    a <- pROC::roc(y, s, quiet = TRUE, direction = "<"); b <- roc_curve(y, s, fpr_max = 0.1)
    expect_equal(b$auc, as.numeric(pROC::auc(a))); expect_equal(b$se^2, pROC::var(a))
    expect_equal(b$partial[["pauc"]],
      as.numeric(pROC::auc(a, partial.auc = c(1, 0.9), partial.auc.focus = "specificity")))
    expect_equal(b$partial[["pauc_std"]], as.numeric(pROC::auc(a, partial.auc = c(1, 0.9),
      partial.auc.focus = "specificity", partial.auc.correct = TRUE)))
  }
  t <- pROC::roc.test(pROC::roc(y, p, quiet = TRUE), pROC::roc(y, q, quiet = TRUE), method = "delong")
  g <- compare_auc(y, p, q)
  expect_equal(g$p.value, as.numeric(t$p.value)); expect_equal(g$statistic, as.numeric(t$statistic))
})

test_that("AUC equals the pairwise definition and the trapezoidal area", {
  pw <- outer(q[y == 1], q[y == 0], function(a, b) (a > b) + 0.5 * (a == b))
  k <- roc_curve(y, q)$curve
  expect_equal(prob_metrics(y, q)[["auc"]], mean(pw))
  expect_equal(sum(diff(k$fpr) * (head(k$tpr, -1) + k$tpr[-1]) / 2), mean(pw))
})

test_that("average precision matches a direct calculation without ties", {
  o <- order(-p); yy <- y[o]
  expect_equal(pr_curve(y, p)$ap, mean((cumsum(yy) / seq_along(yy))[yy == 1]))
})

test_that("calibration and Brier decomposition", {
  k <- calibration(y, p)$coef; l <- qlogis(p)
  expect_equal(k[["slope"]], unname(coef(glm(y ~ l, family = binomial))[2]))
  expect_equal(k[["intercept"]], unname(coef(glm(y ~ offset(l), family = binomial))[1]), tolerance = 1e-6)
  f <- fitted(glm(y ~ age + sbp, binomial, d)); z <- prob_metrics(y, f)
  expect_equal(z[["cal_intercept"]], 0, tolerance = 1e-6)
  expect_equal(z[["cal_slope"]], 1, tolerance = 1e-6)
  b <- brier_decomp(y, q, bins = NULL)
  expect_equal(b[["within"]], 0); expect_equal(b[["brier"]], mean((y - q)^2))
  g <- recalibrate(y, p); w <- prob_metrics(y, g(p))
  expect_equal(unname(w[c("cal_intercept", "cal_slope")]), 0:1, tolerance = 1e-6)
  expect_equal(w[["auc"]], prob_metrics(y, p)[["auc"]])
})

test_that("thresholds, costs and net benefit are consistent", {
  h <- choose_threshold(y, p, "cost", cost_fn = 4); g <- sort(unique(p))
  expect_equal(h$value, min(decision_cost(y, p, c(g, Inf), 1, 4)))
  expect_equal(h$theoretical, 0.2)
  expect_gte(class_metrics(y, p, choose_threshold(y, p, "sensitivity", target = 0.9)$threshold)$metrics[["sensitivity"]], 0.9)
  n <- decision_curve(y, p, 0.2)
  expect_equal(n$model, mean(p >= 0.2 & y == 1) - mean(p >= 0.2 & y == 0) * 0.25)
  # net benefit = prevalence - (cost with fp = odds, fn = 1)
  expect_equal(n$model, mean(y) - decision_cost(y, p, 0.2, 0.25, 1))
})

test_that("multiclass measures", {
  set.seed(4); tr <- iris$Species; pr <- factor(ifelse(runif(150) < 0.8, as.character(tr), sample(levels(tr), 150, TRUE)), levels(tr))
  m <- multiclass_metrics(tr, pr)
  expect_equal(m$average["micro", "F1"], mean(tr == pr))
  expect_equal(m$average["weighted", "recall"], mean(tr == pr))
  P <- cbind(setosa = 1 - r, x = r); names <- c("a", "b"); colnames(P) <- names
  cl <- names[y + 1]
  expect_equal(multiclass_metrics(cl, P)$overall[["logloss"]], prob_metrics(y, r)[["logloss"]])
})

test_that("ranking measures", {
  k <- rank_metrics(c(3, 2, 0, 1), c(0.9, 0.1, 0.8, 0.5), 4)
  dcg <- 7 + 0 + 1 / 2 + 3 / log2(5); id <- 7 + 3 / log2(3) + 1 / 2
  expect_equal(k$NDCG, dcg / id)
})

test_that("survival measures agree with the survival package", {
  skip_if_not_installed("survival")
  lung <- na.omit(survival::lung[c("time", "status", "age", "ph.ecog")])
  e <- lung$status - 1; f <- survival::coxph(survival::Surv(time, e) ~ age + ph.ecog, lung)
  lp <- predict(f)
  expect_equal(harrell_c(lung$time, e, lp), unname(survival::concordance(f)$concordance))
  # same estimate from survival::brier (default handling of ties); it needs global data
  assign("omniml_lung", cbind(lung, e = e), globalenv())
  on.exit(rm("omniml_lung", envir = globalenv()))
  h <- survival::coxph(survival::Surv(time, e) ~ age + ph.ecog, omniml_lung)
  for (t0 in c(200, 365)) {
    sf <- summary(survival::survfit(h, omniml_lung), times = t0)$surv[1, ]
    expect_equal(brier_surv(lung$time, e, sf, t0),
                 as.numeric(survival::brier(h, times = t0)$brier), tolerance = 1e-6)
  }
  # without censoring the weights are one
  expect_equal(brier_surv(1:10, rep(1, 10), 0.4, 5.5), mean((as.numeric(1:10 > 5.5) - 0.4)^2))
})
