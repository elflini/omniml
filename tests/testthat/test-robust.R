set.seed(1); n <- 90
base <- data.frame(a = rnorm(n), b = rexp(n) + 0.1, f = factor(sample(c("u", "v", "w"), n, TRUE)))
base$y <- base$a + (base$f == "v") + rnorm(n, 0, 0.5); base$k <- factor(ifelse(base$y > 0.3, "yes", "no")); base$m <- cut(base$y, c(-Inf, -0.3, 0.8, Inf), c("l", "m", "h"))
x3 <- c("a", "b", "f"); new <- base[1:5, x3]; miss <- new; miss$a[2] <- NA

test_that("predictions have one value per row, also for one row and for missing predictors", {
  R <- list(learner_lm(), learner_poly(2), learner_ridge(), learner_enet(), learner_spline(), learner_knn(), learner_modeltree(), learner_mlp(4, epochs = 3), learner_svr(), learner_kridge())
  C <- list(learner_logistic(), learner_ridge(family = "binomial"), learner_enet(family = "binomial"), learner_spline(family = "binomial"), learner_knn(), learner_lda(), learner_qda(), learner_mda(),
    learner_softmax(0.1), learner_ovr(learner_logistic()), learner_ovo(learner_logistic()), learner_svm(calibrate = "platt"), learner_klogistic())
  chk <- function(L, y) { set.seed(1); f <- ml_fit(L, reformulate(x3, y), base); p <- as.matrix(predict(f, new))
    expect_equal(unname(as.matrix(predict(f, new[3, ]))[1, ]), unname(p[3, ])); q <- as.matrix(predict(f, miss))
    expect_equal(nrow(q), 5); expect_true(all(is.na(q[2, ]))); expect_equal(unname(q[-2, ]), unname(p[-2, ])) }
  for (L in R) chk(L, "y"); for (L in C) chk(L, "k"); chk(learner_ordinal(), "m"); chk(learner_softmax(0.1), "m")
  all_na <- new; all_na$a <- NA_real_; expect_true(all(is.na(predict(ml_fit(learner_knn(), y ~ a + b, base), all_na))))
  o <- predict(svm(k ~ a + b, base), miss); expect_true(is.factor(o) && is.na(o[2]) && !anyNA(o[-2]))
})

test_that("unusual data are handled", {
  d <- base; names(d)[1] <- "my var"; g <- y ~ `my var` + b + f; h <- y ~ a + b + f; e <- d[1:5, ]
  expect_equal(predict(dtree(g, d), e), predict(dtree(h, base), new), ignore_attr = TRUE)
  expect_equal(predict(random_forest(g, d, trees = 5, seed = 1), e), predict(random_forest(h, base, trees = 5, seed = 1), new))
  expect_equal(predict(boosting(g, d, trees = 5), e), predict(boosting(h, base, trees = 5), new)); expect_error(ripper(k ~ `my var` + b, d), "rename")
  d <- base; d$c <- 1; expect_equal(predict(ml_fit(learner_poly(2), y ~ a + b + c, d), d), predict(ml_fit(learner_poly(2), y ~ a + b, d), d))
  d <- base; d$a[3] <- NA; expect_equal(predict(model_tree(y ~ a + b, d), new), predict(model_tree(y ~ a + b, base[-3, ]), new))
  d <- base; d$k[3] <- NA; expect_equal(predict(ml_fit(learner_svm(calibrate = "platt"), k ~ a + b, d), new), predict(ml_fit(learner_svm(calibrate = "platt"), k ~ a + b, base[-3, ]), new))
  d <- base; d$a[3] <- NA; expect_error(stacking(list(learner_lm(), learner_mean()), y ~ a + b, d, seed = 1), "impute")
  y <- rep(1:3, 30000); z <- rep(1:2, 45000); a <- cluster_agreement(y, z); expect_equal(a[["ari"]], cluster_agreement(y[1:900], z[1:900])[["ari"]], tolerance = 0.01)
  r <- learner_mlp(2, epochs = 2); expect_equal(boot_validate(r, y ~ a, base, B = 3, seed = 4)$estimates, boot_validate(r, y ~ a, base, B = 3, seed = 4)$estimates)
})

test_that("arguments that do not fit are errors", {
  y <- rep(0:1, 20); p <- seq(0.1, 0.9, length.out = 40); g <- rep(1:2, 20); s <- 1:30
  expect_error(metric_ci(y, p[s]), "lengths"); expect_error(pinball_loss(p, p[s], 0.5), "lengths"); expect_error(interval_metrics(p, p[s] - 1, p + 1), "lengths")
  expect_error(harrell_c(p, y, p[s]), "lengths"); expect_error(harrell_c(p, y, replace(p, 1, NA)), "missing"); expect_error(brier_surv(p, y, p[s], 0.5), "lengths")
  expect_error(subgroup_metrics(y, p, g[s]), "lengths"); expect_error(fairness_metrics(y, p, g[s]), "lengths"); expect_error(fairness_metrics(y, p, replace(g, 1, NA)), "missing")
  expect_error(compare_mcnemar(y, p > 0.5, (p > 0.5)[s]), "lengths"); expect_error(selective_risk(p, p[s]), "lengths"); expect_error(risk_cusum(y, p[s], limit = 3), "lengths"); expect_error(update_test(y, p[s], cbind(p)), "lengths")
  expect_error(conformal(learner_lm(), y ~ a, base, alpha = 1.2), "alpha"); expect_error(uncertainty_split(matrix(2, 2, 2)), "probabilities"); expect_error(temperature_scale(y[s], p), "lengths")
  expect_error(sparse_path(cbind(p, y), y[s]), "lengths"); expect_error(best_subset(cbind(p, g), y[s]), "lengths"); expect_error(gae(1:3, 1:2, 1:3, c(FALSE, FALSE, TRUE)), "lengths"); expect_error(lstd(diag(3), diag(2), 1:3), "lengths")
  expect_error(dmvn(cbind(p, p), 1, diag(2)), "dimensions"); expect_error(ising_exact(matrix(c(0, 1, 0, 0), 2)), "symmetric"); expect_error(kl_bernoulli(0.1, 1.2), "probabilities"); expect_error(bn_score(bn_clinic(), data.frame(a = 1)), "columns")
  expect_equal(pinball_loss(c(1, 2), 0, 0.5), 0.75)
})

test_that("small helpers agree with their definitions", {
  a <- rep(1:3, 40); b <- c(rep(1:3, 30), rep(1, 30)); w <- rep(1:2, each = 60); mi <- function(a, b) { p <- table(a, b) / length(a); e <- outer(rowSums(p), colSums(p)); sum(ifelse(p > 0, p * log(p / e), 0)) }
  expect_equal(cond_mutual_info(a, b), mi(a, b)); expect_equal(cond_mutual_info(a, b, w), (mi(a[1:60], b[1:60]) + mi(a[61:120], b[61:120])) / 2)
  expect_equal(conv_size(28, 5, 2, 1), 13); x <- as.matrix(base[c("a", "b")]); d <- stats::dist(x); expect_equal(gamma_median(x), 1 / (2 * median(d^2)), tolerance = 0.05)
  K <- tcrossprod(x); L <- exp(-as.matrix(d)^2); H <- diag(n) - 1 / n; A <- H %*% K %*% H; B <- H %*% L %*% H; expect_equal(kernel_alignment(K, L = L), sum(A * B) / sqrt(sum(A^2) * sum(B^2)))
  m <- random_mdp(5, 2, seed = 1); v <- 1:5; expect_equal(greedy_policy(m, v), max.col(sapply(1:2, function(k) m$r[, k] + m$gamma * m$P[, k, ] %*% v)))
  q <- discretize(data.frame(z = 1:20), 4); expect_equal(as.vector(table(q(data.frame(z = 1:20))$z)), rep(5, 4))
  u <- param_random(4, lambda = function(n) runif(n), k = function(n) sample(5, n, TRUE), seed = 1); expect_equal(dim(u), c(4, 2)); expect_identical(u, param_random(4, lambda = function(n) runif(n), k = function(n) sample(5, n, TRUE), seed = 1))
  f <- ml_fit(learner_stack(list(learner_lm(), learner_mean())), y ~ a, base); expect_equal(predict(f, base), predict(stacking(list(learner_lm(), learner_mean()), y ~ a, base, seed = 1), base))
  z <- subgroup_metrics(rep(0:1, 20), seq(0.1, 0.9, length.out = 40), rep(1:2, each = 20)); i <- 1:20; expect_equal(z$brier[1], mean((rep(0:1, 20)[i] - seq(0.1, 0.9, length.out = 40)[i])^2))
  r <- metric_ci(rep(0:1, 50), seq(0, 1, length.out = 100), B = 100, seed = 1); expect_true(r[["lower"]] < r[["estimate"]] && r[["estimate"]] < r[["upper"]])
  l <- learning_curve(learner_lm(), y ~ a, base, c(20, 40), R = 3, seed = 1); expect_s3_class(l, "omniml_lc"); s <- selection_stability(function(d) c("a", "b"), base, rs_boot(base, 5, seed = 1)); expect_true(is.list(s) || is.numeric(s))
  e <- sim_ecg(10, seed = 1); expect_identical(e, sim_ecg(10, seed = 1)); expect_identical(sim_rings(20, seed = 2), sim_rings(20, seed = 2)); expect_identical(sim_recall(5, seed = 1), sim_recall(5, seed = 1)); expect_equal(nrow(sim_severity(50)), 50)
  p <- replicate(50, mean(ad_dropout(matrix(1, 40, 25), 0.8))); expect_equal(mean(p), 1, tolerance = 0.02)
})

test_that("nu regression equals libsvm with the cost divided by n", {
  skip_if_not_installed("e1071"); X <- scale(as.matrix(base[c("a", "b")]))
  o <- svr(y ~ a + b, base, nu = 0.4, cost = 2 * n, gamma = 0.5, tol = 1e-8); m <- e1071::svm(X, base$y, type = "nu-regression", nu = 0.4, cost = 2, gamma = 0.5, scale = FALSE, tolerance = 1e-8)
  expect_equal(predict(o, base), as.vector(predict(m, X)), tolerance = 1e-3, ignore_attr = TRUE)
})

test_that("building blocks for own learners and steps", {
  L <- ml_learner("median", function(formula, data) median(data[[all.vars(formula)[1]]]), function(object, newdata) rep(object, nrow(newdata)))
  expect_equal(predict(ml_fit(L, y ~ a, base), new), rep(median(base$y), 5)); r <- cv_evaluate(L, y ~ a, base, rs_cv(n, 3, seed = 1), "mae"); p <- r$predictions; expect_equal(r$summary$pooled, mean(abs(p$y - p$pred)))
  S <- ml_step("centre", function(data, outcome) mean(data$a), function(params, data) { data$a <- data$a - params; data })
  f <- ml_fit(ml_pipeline(S, learner_lm()), y ~ a, base[1:60, ]); expect_equal(predict(f, base[61:90, ]), predict(ml_fit(learner_lm(), y ~ a, base[1:60, ]), base[61:90, ]))
  expect_true(all(c("mse", "auc", "brier") %in% metric_names()$metric)); expect_setequal(metric_names()$better, c("smaller", "larger"))
  expect_identical(signal_propagation(5, 20, seed = 1), signal_propagation(5, 20, seed = 1)); g <- grid_world(3, 3); grDevices::pdf(NULL); on.exit(grDevices::dev.off()); expect_error(plot_grid(g, v = policy_eval(g)$v), NA)
})

test_that("a seeded user function does not freeze the resampling", {
  ws <- omniml:::.with_seed; h <- character(); key <- function(z) paste(format(unlist(z)), collapse = "")
  n <- function(e) { h <<- character(); force(e); length(unique(h)) }
  l <- learner_tree(minsplit = 5); g <- l$fit; l$fit <- function(formula, data, ...) ws(1, { h <<- c(h, key(data)); g(formula, data, ...) })
  expect_equal(n(tree_stability(l, mpg ~ wt + hp, mtcars, B = 6, seed = 1)), 6)
  expect_equal(n(importance_boot(l, mpg ~ wt + hp, mtcars[1:20, ], mtcars[21:32, ], "mse", B = 6, R = 2, seed = 1)), 6)
  d <- sim_moons(60, seed = 1); d$y <- factor(d$y)
  expect_equal(n(rule_stability(function(z) ws(1, { h <<- c(h, key(z)); ripper(y ~ ., z) }), d, B = 6, seed = 1)), 6)
  expect_gt(n(branch_support(as.matrix(mtcars[1:8, ]), distance = function(z) ws(1, { h <<- c(h, key(z)); dist(z) }), B = 6, seed = 1)), 5)
  expect_gt(n(rademacher(1:8, function(s) ws(1, { h <<- c(h, key(s)); sum(s) }), reps = 20, seed = 1)), 10)
})

test_that("kl_bernoulli recycles both arguments", {
  p <- c(0.1, 0.2, 0.5)
  expect_equal(kl_bernoulli(0.1, p), vapply(p, function(b) kl_bernoulli(0.1, b), 0))
  expect_equal(kl_bernoulli(p, 0.1), vapply(p, function(a) kl_bernoulli(a, 0.1), 0))
  expect_equal(kl_bernoulli(c(0, 1), 0.5), rep(log(2), 2)); expect_equal(kl_bernoulli(1, 0), Inf); expect_length(kl_bernoulli(numeric(0), 0.2), 0)
})

test_that("foil_gain recycles the counts", {
  expect_equal(foil_gain(60, 440, 30, c(0, 20, 50)), vapply(c(0, 20, 50), function(n) foil_gain(60, 440, 30, n), 0))
  expect_equal(foil_gain(60, 440, c(0, 10), 20), c(0, foil_gain(60, 440, 10, 20))); expect_equal(foil_gain(60, 440, 0, c(5, 0)), c(0, 0))
})
