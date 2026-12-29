d <- sim_friedman(150, p = 6, seed = 1); t <- sim_friedman(100, p = 6, seed = 2); k <- sim_patients(300, noise = 3, seed = 1); kt <- sim_patients(200, noise = 3, seed = 2)

test_that("a single tree of the engine equals rpart", {
  skip_if_not_installed("rpart"); f <- random_forest(y ~ ., d, 1, mtry = 6, replace = FALSE, sample_frac = 1, min_leaf = 7, max_depth = 4)
  r <- rpart::rpart(y ~ ., d, control = rpart::rpart.control(cp = 0, minbucket = 7, minsplit = 2, maxdepth = 4, xval = 0, maxsurrogate = 0)); expect_equal(predict(f, t), unname(predict(r, t)))
  expect_equal(sum(ensemble_importance(f)$importance) * 150, sum((d$y - mean(d$y))^2) - sum((d$y - predict(f, d))^2))
})

test_that("random forests: weights, out-of-bag predictions, quantiles", {
  f <- random_forest(y ~ ., d, 60, seed = 1); W <- predict(f, t, "weights"); expect_equal(rowSums(W), rep(1, 100)); expect_equal(drop(W %*% d$y), predict(f, t)); expect_equal(rowMeans(predict(f, t, "trees")), predict(f, t))
  A <- predict(f, d, "trees"); A[f$inbag > 0] <- NA; expect_equal(rowMeans(A, na.rm = TRUE), f$oob); expect_equal(f$error[60], mean((d$y - f$oob)^2)); expect_equal(drop(predict(f, NULL, "weights") %*% d$y), f$oob)
  Q <- predict(f, t, "quantile", c(0.1, 0.5, 0.9)); expect_true(all(Q[, 1] <= Q[, 2] & Q[, 2] <= Q[, 3]) && all(Q %in% d$y)); expect_true(all(predict(f, t, "se") >= 0)); expect_identical(random_forest(y ~ ., d, 5, seed = 3)$oob, random_forest(y ~ ., d, 5, seed = 3)$oob)
  expect_true(all(random_forest(y ~ ., d, 20, min_leaf = 9, seed = 1)$error > 0)); g <- random_forest(y ~ ., d, 40, subspace = 2, seed = 1); expect_true(all(tapply(g$trees$var[g$trees$var > 0], g$trees$tree[g$trees$var > 0], function(v) length(unique(v))) <= 2))
})

test_that("classification forests", {
  f <- random_forest(event5y ~ ., k, 80, seed = 1); P <- predict(f, kt, "prob"); expect_equal(rowSums(P), rep(1, 200)); expect_equal(f$error[80], mean(max.col(f$oob, "first") != k$event5y + 1)); V <- predict(f, kt, "vote"); expect_equal(V[, 2], rowMeans(predict(f, kt, "trees") > 0.5), tolerance = 0.02)
  b <- random_forest(event5y ~ ., k, 30, balance = "bootstrap", seed = 1); expect_true(all(colSums(b$inbag[k$event5y == 1, ]) == colSums(b$inbag[k$event5y == 0, ]))); expect_gt(mean(predict(b, kt, "prob")[, 2]), mean(P[, 2]))
  i <- ensemble_importance(f, "permutation", seed = 1); expect_setequal(i$variable, names(k)[1:8]); x <- sim_triage(200, seed = 1); g <- random_forest(death30 ~ . - los, x, 30, seed = 1); expect_setequal(ensemble_importance(g, "conditional", seed = 1)$variable, c("age", "sbp", "lactate", "stage", "site", "smoke"))
  m <- random_forest(Species ~ ., iris, 50, extra = TRUE, replace = FALSE, sample_frac = 1, seed = 1); expect_equal(as.character(predict(m, iris)), as.character(iris$Species)); expect_null(m$oob); x <- k; x$age[1] <- NA; expect_error(random_forest(event5y ~ ., x, 5), "missing")
  o <- sim_moons(150, 0.2, seed = 1); expect_lt(mean(predict(rotation_forest(y ~ ., o, 30, 2, seed = 1), o) != o$y), 0.02)
})

test_that("AdaBoost: exponential loss, reweighting, SAMME", {
  f <- adaboost(event5y ~ ., k, 25); s <- 2 * k$event5y - 1; F <- predict(f, k, "score"); expect_equal(mean(exp(-s * F)), prod(f$Z)); expect_equal(f$Z, 2 * sqrt(f$error * (1 - f$error))); expect_equal(f$train[25], mean((F > 0) != (s > 0)))
  h <- t(apply(cbind(0, predict(f, k, "staged")), 1, diff)); expect_equal(vapply(1:24, function(m) sum(f$weights[, m + 1] * (sign(h[, m]) != s)), 0), rep(0.5, 24)); expect_equal(predict(f, k, "prob")[, 2], plogis(2 * F))
  m <- adaboost(Species ~ ., iris, 20); expect_equal(m$alpha, log((1 - m$error) / m$error) + log(2)); expect_equal(predict(m, iris, "staged")[, 20], as.character(predict(m, iris)))
})

test_that("gradient boosting decreases the loss and solves the leaf problems", {
  for (l in c("squared", "absolute", "huber", "quantile")) { f <- boosting(y ~ ., d, 30, 2, loss = l, tau = 0.7); expect_lt(f$history$train[30], f$history$train[1]); expect_equal(predict(f, d, "staged")[, 30], predict(f, d)) }
  g <- boosting(y ~ ., d, 1, 1, rate = 1, loss = "absolute"); v <- predict(g, d); for (u in unique(v)) { r <- d$y[v == u]; expect_equal(sum(abs(r - u)), min(vapply(r, function(z) sum(abs(r - z)), 0))) }
  s <- boosting(y ~ ., d, 40, 1, rate = 0.3); expect_equal(mean((d$y - predict(s, d))^2) / 2, s$history$train[40]); a <- d[c(1, 1, 1, 1), ]; a$x1 <- c(0.1, 0.9, 0.1, 0.9); a$x2 <- c(0.1, 0.1, 0.9, 0.9); z <- predict(s, a); expect_equal(z[1] + z[4], z[2] + z[3])                 # stumps: no interaction
  n <- boosting(event5y ~ ., k, 1, 2, rate = 1, method = "newton", lambda = 2, min_leaf = 5); p0 <- mean(k$event5y); F <- predict(n, k, "link"); for (u in unique(F)) { i <- F == u; expect_equal(u, qlogis(p0) + sum(k$event5y[i] - p0) / (sum(i) * p0 * (1 - p0) + 2)) }
  expect_lte(sum(boosting(event5y ~ ., k, 20, 3, method = "newton", gamma = 3)$trees$var > 0), sum(boosting(event5y ~ ., k, 20, 3, method = "newton")$trees$var > 0))
  e <- boosting(event5y ~ ., k, 200, 3, valid = kt, patience = 10, subsample = 0.5, colsample = 0.5, seed = 1); expect_lt(nrow(e$history), 200); expect_equal(e$best, which.min(e$history$valid)); expect_equal(prob_metrics(kt$event5y, predict(e, kt))[["logloss"]], min(e$history$valid))
  m <- boosting(Species ~ ., iris, 30, 2); P <- predict(m, iris); expect_equal(rowSums(P), rep(1, 150)); expect_equal(-mean(log(P[cbind(1:150, as.integer(iris$Species))])), m$history$train[30]); q <- boosting(y ~ ., data.frame(x = 1:60, y = rep(c(1, 5), each = 30)), 100, 1, 0.2, loss = "poisson"); expect_equal(predict(q, data.frame(x = c(1, 60))), c(1, 5), tolerance = 1e-3)
})

test_that("combination of predictions", {
  set.seed(1); y <- rnorm(80); Z <- y + matrix(rnorm(320), 80) %*% diag(c(0.5, 0.7, 1, 3)); w <- combine_weights(Z, y); expect_equal(sum(w), 1); expect_true(all(w >= 0)); r <- function(w) mean((y - Z %*% w)^2); for (j in 1:4) expect_lte(r(w), r(0.99 * w + 0.01 * (1:4 == j)) + 1e-12)
  a <- ambiguity(Z, y, w); expect_equal(a[["ensemble"]], a[["members"]] - a[["ambiguity"]]); expect_equal(coef(lm(y ~ Z)), combine_weights(Z, y, "linear"), ignore_attr = TRUE); b <- rbinom(80, 1, 0.5); P <- pmin(pmax(0.5 + 0.3 * (b - 0.5) + matrix(rnorm(240, 0, 0.1), 80), 0.05), 0.95); u <- combine_weights(P, b, loss = "logloss"); l <- function(w) mean(log(ifelse(b == 1, P %*% w, 1 - P %*% w))); for (j in 1:3) expect_gte(l(u), l(0.99 * u + 0.01 * (1:3 == j)) - 1e-9)
  expect_equal(pool_prob(P), rowMeans(P)); expect_equal(pool_prob(P, type = "log"), plogis(rowMeans(qlogis(P)))); g <- greedy_ensemble(Z, y, "mse", 30); expect_equal(mean((y - Z %*% g$weights)^2), min(g$path)); C <- cbind(b, 1 - b, b, rep(1, 80)); v <- diversity(C, b); expect_equal(v$pairs$disagreement[1:2], c(1, 0)); expect_equal(v$overall[["kw"]], mean(rowSums(C == b) * (4 - rowSums(C == b))) / 16)
})

test_that("stacking uses out-of-fold predictions", {
  L <- list(lm = learner_lm(), mean = learner_mean()); r <- rs_cv(d, 4, seed = 1); s <- stacking(L, y ~ ., d, folds = r); i <- r$test[[2]]; expect_equal(s$oof[i, 1], predict(ml_fit(L$lm, y ~ ., d[-i, ]), d[i, ]), ignore_attr = TRUE); expect_equal(s$risk[["lm"]], mean((d$y - s$oof[, 1])^2)); expect_lte(s$risk[["combination"]], min(s$risk[1:2]) + 1e-9)
  b <- stacking(list(a = learner_logistic(), b = learner_nb()), event5y ~ ., k, folds = 0.3, combine = "logit", seed = 1); expect_equal(sum(!is.na(b$oof[, 1])), 90, tolerance = 2); p <- predict(b, kt); expect_true(all(p > 0 & p < 1)); expect_equal(sum(stacking(L, y ~ ., d, combine = "best", seed = 1)$weights), 1)
})

test_that("other ensembles", {
  b <- bagging(learner_lm(), y ~ ., d, 10, seed = 1); M <- predict(b, t, "members"); expect_equal(rowMeans(M), predict(b, t)); expect_equal(dim(M), c(100L, 10L)); set.seed(1); x <- runif(150, -3, 3); z <- data.frame(x, y = ifelse(x < 0, -x, 2 * x) + rnorm(150, 0, 0.2)); m <- mixture_experts(y ~ x, z, 2, seed = 1); expect_equal(sort(m$beta[2, ]), c(-1, 2), tolerance = 0.1, ignore_attr = TRUE); expect_true(all(diff(m$history) > -1e-8)); expect_equal(rowSums(predict(m, z, "gate")), rep(1, 150))
  s <- sim_bp(120); a <- bma(sbp ~ ., s); expect_equal(sum(a$models$prob), 1); f <- lm(sbp ~ ., s); i <- which(a$models$model == "age + male + bmi + waist + salt"); expect_equal(a$beta[i, ], coef(f)); expect_equal(a$models$bic[i] - a$models$bic[a$models$model == "age"], BIC(f) - BIC(lm(sbp ~ age, s)))
  n <- ncl_ensemble(y ~ ., d, 4, 3, lambda = 0, epochs = 50, seed = 1); expect_equal(rowMeans(predict(n, t, "members")), predict(n, t)); o <- sim_moons(200, 0.3, seed = 1); q <- list(lda = ml_fit(learner_lda(), y ~ x1 + x2, o[1:100, ]), nb = ml_fit(learner_nb(), y ~ x1 + x2, o[1:100, ])); e <- dynamic_ensemble(q, o[101:200, ], k = 5); C <- predict(e, o[1:20, ], "competence"); p <- predict(e, o[1:20, ]); P <- sapply(q, predict, o[1:20, ]); expect_equal(p, ifelse(C[, 1] == C[, 2], rowMeans(P), ifelse(C[, 1] > C[, 2], P[, 1], P[, 2])), ignore_attr = TRUE)
  for (l in list(learner_forest(20, seed = 1), learner_boost(20), learner_adaboost(10), learner_bagging(learner_tree(), 5))) expect_true(all(predict(ml_fit(l, event5y ~ ., k), kt) >= 0)); f <- tempfile(fileext = ".pdf"); grDevices::pdf(f); plot(random_forest(y ~ ., d, 10)); plot(boosting(y ~ ., d, 10, valid = 0.2)); plot(ensemble_importance(random_forest(y ~ ., d, 10))); grDevices::dev.off(); expect_true(file.exists(f))
})
