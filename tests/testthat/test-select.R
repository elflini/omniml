d <- sim_sparse(80, 9, 4, rho = 0.6, snr = 2, seed = 1); X <- d$x; y <- d$y; e2 <- sim_sparse(100, 18, 6, rho = 0.5, snr = 4, seed = 2)

test_that("best subsets are optimal and stepwise paths are nested", {
  b <- best_subset(X, y); a <- vapply(1:9, function(k) min(combn(9, k, function(s) sum(lm.fit(cbind(1, X[, s]), y)$residuals^2))), 0); expect_equal(b$table$rss[-1], a); expect_lt(b$evaluated, 512); m <- lm(y ~ X[, b$index[[4]]]); expect_equal(c(b$table$aic[4], b$table$bic[4]), c(AIC(m), BIC(m))); expect_equal(b$table$adj_r2[4], summary(m)$adj.r.squared); expect_equal(b$table$cp[10], 10)
  f <- stepwise_path(X, y); expect_true(all(f$table$rss >= b$table$rss - 1e-9)); expect_true(all(f$index[[3]] %in% f$index[[5]])); g <- stepwise_path(X, y, "backward"); expect_equal(g$table$rss[10], b$table$rss[10]); expect_true(all(g$index[[3]] %in% g$index[[5]])); h <- stepwise_path(X, y, "floating"); expect_true(all(h$table$rss >= b$table$rss - 1e-9)); w <- sim_sparse(20, 40, 2, seed = 1); expect_error(stepwise_path(w$x, w$y, "backward"))
})

test_that("filters", {
  g <- y > 0; expect_equal(filter_scores(X, y)$p[2], cor.test(X[, 2], y)$p.value); expect_equal(filter_scores(X, g, "t")$p[3], t.test(X[, 3] ~ g)$p.value); expect_equal(filter_scores(iris[1:4], iris$Species, "anova")$score[1], summary(aov(Sepal.Length ~ Species, iris))[[1]][1, 4]); expect_equal(filter_scores(mtcars["cyl"], mtcars$am, "chisq")$score, unname(suppressWarnings(chisq.test(table(mtcars$cyl, mtcars$am), correct = FALSE))$statistic))
  set.seed(1); x <- rnorm(400); expect_gt(mutual_info(x, x^2 + rnorm(400, sd = 0.1)), 0.8); expect_lt(mutual_info(x, rnorm(400)), 0.08); z <- 0.8 * x + 0.6 * rnorm(400); expect_equal(mutual_info(x, z), -0.5 * log(1 - 0.64), tolerance = 0.2); expect_true(is.finite(mutual_info(iris[, 1], iris[, 3])))
  a <- sign(rnorm(300)); b <- sign(rnorm(300)); D <- data.frame(a = a + rnorm(300, sd = 0.2), b = b + rnorm(300, sd = 0.2), n = rnorm(300)); r <- filter_scores(D, a * b > 0, "relief"); expect_true(all(r$score[1:2] > r$score[3])); expect_equal(mrmr(data.frame(x, x2 = x + 1e-3 * z, z), x + z, 2)$variable, c(names(which.max(c(x = cor(x, x + z), x2 = cor(x + 1e-3 * z, x + z), z = cor(z, x + z)))), setdiff(mrmr(data.frame(x, x2 = x + 1e-3 * z, z), x + z, 2)$variable, mrmr(data.frame(x, x2 = x + 1e-3 * z, z), x + z, 1)$variable)))
  s <- step_filter(2, "anova"); f <- s$fit(iris, "Species"); expect_setequal(names(s$apply(f, iris)), c("Petal.Length", "Petal.Width", "Species"))
})

test_that("wrappers", {
  D <- data.frame(X, y = y); r <- rs_cv(80, 5, seed = 1); w <- wrapper_select(learner_lm(), y ~ ., D, kmax = 4, resamples = r); expect_equal(w$path$loss[1], min(vapply(names(D)[1:9], function(v) cv_evaluate(learner_lm(), reformulate(v, "y"), D, r)$summary$mean, 0))); c1 <- wrapper_select(learner_lm(), y ~ ., D, kmax = 3, resamples = r, cost = setNames(c(100, rep(0, 8)), names(D)[1:9]), gamma = 1); expect_false("x1" %in% c1$selected); b <- wrapper_select(learner_lm(), y ~ ., D, "backward", 3, r); expect_equal(b$path$size, 9:3)
  q <- rfe(learner_lm(), y ~ ., D, 1:9, r); expect_equal(nrow(q$performance), 9); expect_length(q$ranking, 9); expect_true(all(paste0("x", 1:4) %in% q$ranking[1:6])); B <- best_subset(X, y)$table$bic; g <- genetic_select(function(z) if (!any(z)) -1e9 else -BIC(lm(y ~ X[, z])), 9, 20, 15, seed = 1); expect_equal(-g$fitness, min(B)); expect_true(all(diff(g$history[, "best"]) >= 0))
  p <- data.frame(a = rnorm(150), b = rnorm(150), c = rnorm(150)); k <- boruta(p, 3 * p$a + rnorm(150, sd = 0.3), runs = 12, trees = 25, seed = 1)$result; expect_equal(k$decision[1], "confirmed")
})
