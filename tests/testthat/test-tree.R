rp <- function(f, d, ..., method = NULL, minsplit = 20, xval = 0, maxdepth = 30, weights = NULL) {
  a <- list(f, d, control = rpart::rpart.control(cp = 0, minsplit = minsplit, xval = xval, maxdepth = maxdepth), ...)
  if (!is.null(method)) a$method <- method; if (!is.null(weights)) a$weights <- weights
  do.call(rpart::rpart, a)
}
same_cp <- function(t, r, tol = 1e-7) {
  p <- prune_path(t); p <- p[nrow(p):1, ]
  expect_equal(p$cp, unname(r$cptable[, "CP"]), tolerance = tol); expect_equal(p$leaves - 1, unname(r$cptable[, "nsplit"]))
  expect_equal(p$rel_risk, unname(r$cptable[, "rel error"]), tolerance = tol)
}

test_that("regression trees and pruning sequences agree with rpart", {
  skip_if_not_installed("rpart")
  d <- sim_bp(400, seed = 3); for (v in names(d)) d[[v]] <- d[[v]] + if (v == "male") 0 else rnorm(400) * 1e-6
  t <- dtree(sbp ~ ., d); r <- rp(sbp ~ ., d)
  expect_equal(predict(prune_tree(t, cp = 0), d), unname(predict(r, d))); same_cp(t, r)
  for (z in c(0.01, 0.03)) expect_equal(predict(prune_tree(t, cp = z), d), unname(predict(rpart::prune(r, z), d)))
  w <- d$age / 50; expect_equal(predict(prune_tree(dtree(sbp ~ ., d, weights = w), cp = 0), d), unname(predict(rp(sbp ~ ., d, weights = w), d)))
  g <- prune_tree(t, cp = 0.02); expect_equal(sum(tree_importance(g)), (g$nodes$impurity[1] - sum(g$nodes$impurity[g$nodes$left == 0])) / 400)
})

test_that("classification trees agree with rpart", {
  skip_if_not_installed("rpart")
  d <- sim_subtypes(400, seed = 5)
  for (k in c("gini", "entropy")) {
    t <- dtree(subtype ~ ., d, criterion = k); r <- rp(subtype ~ ., d, parms = list(split = if (k == "gini") "gini" else "information"))
    expect_equal(predict(prune_tree(t, cp = 0), d), predict(r, d), ignore_attr = TRUE)
    if (k == "gini") same_cp(t, r)      # for "entropy" rpart skips one optimal subtree, see the last test
  }
  e <- sim_triage(1000, seed = 6); e$y <- factor(e$death30)
  t <- dtree(death30 ~ . - los - y, e); r <- rp(y ~ . - los - death30, e)
  expect_equal(predict(prune_tree(t, cp = 0), e), predict(r, e), ignore_attr = TRUE)
  expect_equal(predict(dtree(death30 ~ age + lactate, e), e)[, 2], predict(dtree(death30 ~ age + lactate, e, criterion = "mse"), e))
})

test_that("surrogate splits agree with rpart", {
  skip_if_not_installed("rpart")
  set.seed(8); d <- sim_bp(500, seed = 8); for (v in names(d)[names(d) != "male"]) d[[v]] <- d[[v]] + rnorm(500) * 1e-6
  for (v in c("bmi", "waist", "age")) d[[v]][runif(500) < 0.15] <- NA
  w <- runif(500, 0.9, 1.1)                                    # avoids ties of the agreement
  t <- prune_tree(dtree(sbp ~ ., d, w, maxdepth = 3), cp = 0); r <- rp(sbp ~ ., d, maxdepth = 3, weights = w)
  expect_equal(predict(t, d), unname(predict(r, d)))
  # missing values that appear only at prediction
  e <- d; e$age <- NA_real_; expect_equal(predict(t, e), unname(predict(r, e)))
})

test_that("all treatments of missing values work and the default direction uses informative missingness", {
  set.seed(1); d <- data.frame(x = runif(400), z = runif(400), f = factor(sample(letters[1:4], 400, TRUE)))
  m <- runif(400) < 0.3; d$y <- 3 * m + rnorm(400, sd = 0.3); d$x[m] <- NA
  t <- dtree(y ~ ., d, missing = "default", maxdepth = 1)
  expect_equal(t$nodes$split[1], "x"); expect_equal(t$nodes$cut[1], Inf); expect_equal(sort(t$nodes$n[-1]), sort(c(sum(m), sum(!m))))
  d$f[runif(400) < 0.2] <- NA
  for (k in c("surrogate", "majority", "default", "fractional")) {
    t <- dtree(y ~ ., d, missing = k); p <- predict(t, d); expect_false(anyNA(p))
    a <- cv_prune(y ~ ., d, rs_cv(d, 4, seed = 1), missing = k); expect_true(all(is.finite(a$table$cv)))
  }
  # fractional weights: total weight is preserved
  t <- dtree(y ~ x + z, d, missing = "fractional", maxdepth = 2); expect_equal(sum(t$nodes$weight[t$nodes$left == 0]), 400)
  # the vectorised losses of the subtrees agree with explicit pruning
  t <- dtree(y ~ ., d); b <- c(0, 0.004, 0.02, 0.5); L <- omniml:::.path_loss(t, d, d$y, b, "mse")
  for (i in 1:4) expect_equal(L[, i], (d$y - predict(prune_tree(t, cp = b[i]), d))^2)
})

test_that("optimal category subsets are found by sorting", {
  set.seed(2); g <- factor(sample(letters[1:7], 300, TRUE)); y <- rbinom(300, 1, (as.integer(g) %% 4 + 1) / 6)
  brute <- function(cr) max(vapply(1:63, function(k) { S <- which(bitwAnd(k, 2^(0:6)) > 0)
    split_gain(factor(y), as.integer(g) %in% S, cr)[["gain"]] }, 0))
  for (cr in c("gini", "entropy", "error")) expect_equal(dtree(y ~ g, data.frame(y, g), criterion = cr, maxdepth = 1, minbucket = 1)$nodes$gain[1] / 300, brute(cr))
  y3 <- factor(sample(1:3, 300, TRUE, c(.5, .3, .2))); b3 <- max(vapply(1:63, function(k) split_gain(y3, as.integer(g) %in% which(bitwAnd(k, 2^(0:6)) > 0))[["gain"]], 0))
  expect_equal(dtree(y3 ~ g, data.frame(y3, g), maxdepth = 1, minbucket = 1)$nodes$gain[1] / 300, b3)
})

test_that("impurity functions, split search and mae criterion agree with brute force", {
  expect_equal(impurity(c(0, 0, 1, 1)), 0.5); expect_equal(impurity(c(0, 0, 1, 1), "entropy"), log(2)); expect_equal(impurity(c("a", "b", "b"), "error"), 1 / 3)
  s <- split_search(iris$Species, iris$Sepal.Width, "entropy")
  expect_equal(s$gain, vapply(s$cut, function(k) split_gain(iris$Species, iris$Sepal.Width <= k, "entropy")[["gain"]], 0))
  set.seed(4); d <- data.frame(x = round(rnorm(80), 1), y = rexp(80)); t <- dtree(y ~ x, d, criterion = "mae", maxdepth = 1, minbucket = 5)
  k <- split_search(d$y, d$x, "mae", 5); expect_equal(t$nodes$gain[1] / 80, max(k$gain))
  expect_equal(k$gain, vapply(k$cut, function(c) split_gain(d$y, d$x <= c, "mae")[["gain"]], 0))
  expect_equal(t$value[2, 1][[1]], median(d$y[d$x <= t$nodes$cut[1]]))
})

test_that("costs, multi-output, oblique, tested and model trees behave as intended", {
  d <- sim_triage(800, seed = 2); C <- matrix(c(0, 10, 1, 0), 2, dimnames = list(0:1, 0:1))       # missing an event costs 10
  t <- dtree(death30 ~ age + sbp + lactate, d, cost = C, maxdepth = 3); p <- predict(t, d)[, 2]
  expect_equal(as.character(predict(t, d, "class")), as.character(as.integer(p > 1 / 11)))
  expect_equal(sum(t$nodes$risk[t$nodes$left == 0]), sum(ifelse(d$death30 == 1, 10 * (p <= 1 / 11), p > 1 / 11)))
  m <- dtree(cbind(los, death30) ~ age + lactate, d, y_weight = c(1, 0)); expect_equal(predict(m, d)[, 1], predict(dtree(los ~ age + lactate, d), d))
  set.seed(3); o <- data.frame(a = runif(400), b = runif(400) * 100); o$y <- as.integer(o$a + o$b / 100 > 1)
  for (k in c("lda", "logistic")) { t <- dtree(y ~ ., o, oblique = k, lambda = 0.01, maxdepth = 1); expect_equal(t$nodes$split[1], "<oblique>"); expect_gt(mean(predict(t, o, "class") == o$y), 0.95) }
  expect_equal(sum(tree_importance(t)), t$nodes$gain[1] / 400)
  expect_equal(nrow(dtree(y ~ ., data.frame(x = rnorm(100), y = rep(0:1, 50)), select = "test", p_stop = 1e-6)$nodes), 1)
  x <- seq(0, 10, length.out = 300); z <- data.frame(x, y = ifelse(x < 5, x, 15 - 2 * x)); q <- model_tree(y ~ x, z, minbucket = 10, candidates = 99)
  expect_lt(mean((predict(q, z) - z$y)^2), 0.05)
})

test_that("paths, rules, learners and explanations are consistent", {
  d <- sim_triage(500, seed = 4); f <- ml_fit(learner_tree(0.005), death30 ~ . - los, d); t <- f$model$model
  for (i in 1:5) { a <- tree_path(f, d[i, ]); expect_equal(sum(a$contribution), predict(f, d[i, ])); expect_equal(tail(a$node, 1), predict(t, d[i, ], "node")) }
  expect_equal(sum(tree_rules(f)$n), 500)
  e <- cv_evaluate(learner_tree(select = "1se"), death30 ~ . - los, d, rs_cv(d, 5, strata = "death30", seed = 1), c("auc", "brier")); expect_gt(e$summary$pooled[1], 0.6)
  expect_equal(dim(predict(ml_fit(learner_tree(), Species ~ ., iris), iris)), c(150, 3))
  u <- tune(learner_tree, param_grid(cp = c(0.3, 0.01)), los ~ . - death30, d, rs_cv(d, 5, seed = 1), "mse"); expect_equal(u$selected$cp, 0.01)
  p <- partial_dependence(f, d, "lactate", grid = c(1, 5)); z <- d; z$lactate <- 5; expect_equal(p$pd[2], mean(predict(f, z)))
  i <- permutation_importance(f, d, "brier", R = 3, seed = 1); expect_equal(i$variable[1], "lactate"); expect_false("los" %in% i$variable)
  expect_equal(prune_tree(t, leaves = 1)$nodes$n, 500)
  d$site <- as.character(d$site); n <- d[1, ]; n$site <- "new"; expect_false(is.na(predict(ml_fit(learner_tree(0), death30 ~ site + age, d), n)))
  s <- tree_stability(learner_tree(0.02), death30 ~ . - los, d, B = 5, seed = 1); expect_equal(sum(s$root), 1)
  pdf(NULL); on.exit(dev.off()); expect_silent({ plot(t); plot(p); plot(i); plot(split_search(d$los, d$age)); plot(partial_dependence(f, d, "stage")) })
})

test_that("weakest-link pruning finds the optimal subtree for every penalty", {
  for (t in list(dtree(death30 ~ . - los, sim_triage(1000, seed = 6)),
                 dtree(subtype ~ ., sim_subtypes(400, seed = 5), criterion = "entropy"))) {
  nd <- t$nodes; best <- function(a) { v <- nd$risk + a; for (k in rev(which(nd$left > 0))) v[k] <- min(v[k], v[nd$left[k]] + v[nd$right[k]]); v[1] }
  p <- prune_path(t)
  for (a in c(p$alpha, runif(30, 0, max(p$alpha) * 1.2))) { q <- p[max(which(p$alpha <= a + 1e-9)), ]
    expect_equal(q$risk + a * q$leaves, best(a)); expect_equal(sum(prune_tree(t, cp = a / nd$risk[1])$nodes$left == 0), q$leaves) }
  }
})
