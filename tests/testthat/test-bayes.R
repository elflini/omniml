b <- bn_clinic(); d <- bn_sample(b, 800, seed = 1); dn <- bn_sample(b, 60, seed = 2)

test_that("Bayes decisions", {
  L <- rbind(a0 = c(0, 9), a1 = c(1, 0)); r <- bayes_decision(c(0.05, 0.15), L); expect_equal(as.character(r$action), c("a0", "a1")); expect_equal(r$risk, c(0.45, 0.85))
  p <- rbind(c(0.5, 0.3, 0.2), c(0.8, 0.1, 0.1)); expect_equal(as.character(bayes_decision(p, reject = 0.4)$action), c("reject", "1")); expect_error(bayes_decision(p * 2))
  expect_equal(dmvn(rbind(c(1, 2)), c(0, 0), diag(c(1, 4))), dnorm(1) * dnorm(2, sd = 2))
})

test_that("naive Bayes agrees with e1071", {
  skip_if_not_installed("e1071"); f <- naive_bayes(stroke ~ ., d, smoothing = 2); e <- e1071::naiveBayes(stroke ~ ., d, laplace = 2); m <- dn; m$af[1:20] <- NA
  expect_equal(predict(f, m, "prob"), predict(e, m, "raw"), ignore_attr = TRUE)
  f <- naive_bayes(Species ~ ., iris); for (j in 1:4) f$features[[j]]$ss <- f$features[[j]]$ss * 50 / 49; expect_equal(predict(f, iris, "prob"), predict(e1071::naiveBayes(Species ~ ., iris), iris, "raw"), ignore_attr = TRUE)
})

test_that("naive Bayes: updates, terms, kernel and Student densities, weights", {
  x <- cbind(iris, z = rep(0:1, 75))[c(seq(1, 150, 3), seq(2, 150, 3), seq(3, 150, 3)), ]; f <- naive_bayes(Species ~ ., x); g <- naive_bayes(Species ~ ., x[1:40, ]); for (i in split(41:150, rep(1:11, 10))) g <- nb_update(g, x[i, ])
  expect_equal(predict(f, x, "score"), predict(g, x, "score")); f <- naive_bayes(stroke ~ ., d); s <- predict(f, dn, "score"); expect_equal(rowSums(predict(f, dn, "terms")) + log(f$n[2] / f$n[1]), unname(s[, 2] - s[, 1])); expect_equal(dim(predict(f, dn[1, ], "terms")), c(1L, 7L))
  v <- iris$Sepal.Length[1:50]; k <- naive_bayes(Species ~ Sepal.Length, iris, numeric = "kernel"); expect_equal(exp(predict(k, data.frame(Sepal.Length = 5), "score")[1, 1]) * 3, mean(dnorm(5, v, bw.nrd0(v))), ignore_attr = TRUE)
  t <- naive_bayes(Species ~ Sepal.Length, iris, numeric = "student"); s <- sd(v) * sqrt(1 + 1 / 50); expect_equal(exp(predict(t, data.frame(Sepal.Length = 5), "score")[1, 1]) * 3, dt((5 - mean(v)) / s, 49) / s, ignore_attr = TRUE)
  w <- naive_bayes(Species ~ ., iris, weights = c(Sepal.Length = 0)); expect_equal(predict(w, iris, "score"), predict(naive_bayes(Species ~ . - Sepal.Length, iris), iris, "score"))
  z <- sim_notes(200, seed = 1); m <- multinomial_nb(z$x, z$y); s <- log(m$prior[2]) + sum(z$x[1, ] * log(m$theta[, 2])); expect_equal(predict(m, z$x, "score")[1, 2], s, ignore_attr = TRUE)
})

test_that("TAN and AODE", {
  f <- tan_classifier(stroke ~ ., d); expect_true(all(colSums(unclass(f$dag)[-1, -1]) <= 1) && sum(unclass(f$dag)[-1, -1]) == 6); P <- predict(f, dn, type = "prob")
  q <- vapply(1:5, function(i) bn_query(f, "stroke", lapply(dn[i, names(d) != "stroke"], as.character))[[2]], 0); expect_equal(unname(P[1:5, 2]), q); v <- c("age", "htn", "smoke"); a <- aode(stroke ~ age + htn + smoke, d)
  br <- function(r) { s <- vapply(c("no", "yes"), function(y) sum(vapply(v, function(S) { k <- d$stroke == y & d[[S]] == r[[S]]; p <- (sum(k) + 1) / 804; for (j in setdiff(v, S)) p <- p * (sum(k & d[[j]] == r[[j]]) + 1) / (sum(k) + 2); p }, 0)), 0); s / sum(s) }
  expect_equal(predict(a, dn[1:10, ], "prob"), t(vapply(1:10, function(i) br(lapply(dn[i, ], as.character)), numeric(2))), ignore_attr = TRUE); expect_error(aode(Species ~ ., iris), "discretised")
})

test_that("exact inference equals enumeration", {
  G <- expand.grid(b$levels); p <- exp(rowSums(omniml:::.bn_logp(b, G))); expect_equal(sum(p), 1); k <- G$disability == "yes" & G$ckd == "no"; r <- tapply(p[k], list(G$stroke[k], G$age[k]), sum); q <- bn_query(b, c("stroke", "age"), list(disability = "yes", ckd = "no"))
  expect_equal(q, r / sum(r), ignore_attr = TRUE); expect_equal(attr(q, "evidence"), sum(p[k])); h <- bn_do(b, list(htn = "yes")); m <- bn_query(b, c("age", "smoke")); s <- 0
  for (a in b$levels$age) for (z in b$levels$smoke) s <- s + m[a, z] * bn_query(b, "stroke", list(htn = "yes", age = a, smoke = z))[["yes"]]; expect_equal(bn_query(h, "stroke")[["yes"]], s)                 # back-door adjustment
  for (e in c("rejection", "weighting", "gibbs")) expect_equal(bn_approx(b, "stroke", list(disability = "yes"), 6000, e, seed = 1)$prob[["yes"]], bn_query(b, "stroke", list(disability = "yes"))[["yes"]], tolerance = 0.1)
})

test_that("d-separation, equivalence classes and scores", {
  g <- bn_dag("[a][b|a][c|b][d|b:e][e]"); expect_true(dsep(g, "a", "c", "b")); expect_false(dsep(g, "a", "c")); expect_true(dsep(g, "a", "e")); expect_false(dsep(g, "a", "e", "d")); expect_setequal(dag_blanket(g, "b"), c("a", "c", "d", "e")); expect_error(bn_dag("[a|b][b|a]"), "cycle")
  expect_true(dag_equivalent(bn_dag("[a][b|a][c|b]"), bn_dag("[c][b|c][a|b]"))); expect_false(dag_equivalent(bn_dag("[a][b|a][c|b]"), bn_dag("[a][c][b|a:c]")))
  x <- d[c("age", "htn", "af")]; expect_equal(bn_score(bn_dag("[age][htn|age][af|htn]"), x, "bdeu"), bn_score(bn_dag("[af][htn|af][age|htn]"), x, "bdeu")); f <- bn_fit(b$dag, d); expect_equal(bn_score(b$dag, d, "loglik"), f$loglik)
  T <- table(d$htn, d$dm); expect_equal(ci_test("htn", "dm", data = d)[["statistic"]], loglin(T, list(1, 2), print = FALSE)$lrt)
})

test_that("structure learning", {
  set.seed(1); n <- 5000; z <- data.frame(a = rnorm(n), b = rnorm(n)); z$c <- z$a + z$b + rnorm(n); z$d <- z$c + rnorm(n); g <- bn_dag("[a][b][c|a:b][d|c]"); expect_true(dag_equivalent(bn_learn(z), g)); expect_true(all(unclass(bn_learn(z, "pc", alpha = 0.001)) == unclass(cpdag(g))))
  f <- bn_fit(g, z); expect_equal(f$loglik - sum(dmvn(as.matrix(z), colMeans(z), bn_joint(f)$cov, log = TRUE)), 0, tolerance = 1e-6); expect_equal(predict(f, z, "d"), unname(bn_joint(f)$mean["d"] + (z$c - bn_joint(f)$mean["c"]) * f$nodes$d$coef["c"]), tolerance = 1e-6)
  h <- bn_learn(z, blacklist = cbind("a", "c"), whitelist = cbind("d", "a")); expect_equal(unclass(h)["a", "c"], 0L); expect_equal(unclass(h)["d", "a"], 1L); s <- bn_boot(z[1:500, ], 10); expect_true(all(s$strength <= 1 & s$direction >= 0.5))
})

test_that("EM algorithms increase the likelihood", {
  m <- d; set.seed(2); for (j in names(m)) m[[j]][sample(800, 80)] <- NA; e <- bn_em(b$dag, m); expect_true(all(diff(e$history) > -1e-8)); r <- m[1, ]; r[] <- NA; r$age <- "<65"; expect_equal(predict(e, r, "stroke", "prob")[1, 2], bn_query(e, "stroke", list(age = "<65"))[[2]], ignore_attr = TRUE)
  expect_equal(bn_em(b$dag, d)$nodes$af$prob, bn_fit(b$dag, d)$nodes$af$prob)
  for (v in c("full", "shared", "diag", "spherical")) expect_true(all(diff(gmm(faithful, 2, v, reg = 0, seed = 1)$history) > -1e-8)); f <- gmm(faithful, 2, reg = 0, seed = 1); expect_equal(f$loglik, -1130.264, tolerance = 1e-6); expect_equal(sum(log(predict(f, faithful, "density"))), f$loglik)
  x <- as.matrix(iris[1:50, 1:4]); x[cbind(1:30, rep(1:3, 10))] <- NA; e <- em_normal(x); expect_true(all(diff(e$history) > -1e-8)); expect_equal(e$mean[4], mean(x[, 4]), ignore_attr = TRUE); y <- as.matrix(iris[1:50, 1:4]); expect_equal(em_normal(y)$cov, cov(y) * 49 / 50)
  skip_if_not_installed("MASS"); expect_equal(predict(mixture_da(Species ~ ., iris, 1, reg = 0), iris, "prob"), predict(MASS::qda(Species ~ ., iris, method = "mle"), iris)$posterior, ignore_attr = TRUE)
  expect_equal(predict(semi_em(Species ~ ., iris, "shared", reg = 0), iris, "prob"), predict(MASS::lda(Species ~ ., iris, method = "mle"), iris)$posterior, ignore_attr = TRUE)
})

test_that("learners and plots", {
  p <- sim_patients(300, noise = 5, seed = 1); for (l in list(learner_nb(), learner_nb(select = "forward"), learner_nb(numeric = "student"), learner_tan(), learner_aode(), learner_mda(1, "shared"), ml_pipeline(step_discretize(3), learner_nb()))) { q <- predict(ml_fit(l, event5y ~ ., p), p); expect_true(length(q) == 300 && all(q >= 0 & q <= 1)) }
  expect_equal(dim(predict(ml_fit(learner_tan(), Species ~ ., iris), iris)), c(150L, 3L)); f <- tempfile(fileext = ".pdf"); grDevices::pdf(f); plot(b$dag, b$layout); plot(cpdag(b$dag)); plot(gmm(faithful, 2, seed = 1)); plot(gmm(faithful$waiting, 2, seed = 1)); grDevices::dev.off(); expect_true(file.exists(f))
})
