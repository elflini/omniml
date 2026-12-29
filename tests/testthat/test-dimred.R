X <- unname(as.matrix(iris[1:4])); Xs <- unname(scale(X)); y <- iris$Species; v10 <- function(a) as.vector(unclass(as.matrix(a)))

test_that("nearest neighbours", {
  skip_if_not_installed("class"); expect_identical(as.character(predict(knn_model(X, y, 5, standardize = FALSE), X + 1e-3)), as.character(class::knn(X, X + 1e-3, y, 5)))
  f <- knn_model(X, X[, 1], 4, "inverse"); expect_equal(predict(f, X), X[, 1], tolerance = 1e-3); P <- predict(knn_model(X, y, 7, "gaussian"), type = "prob"); expect_equal(rowSums(P), rep(1, 150)); M <- diag(c(1, 2, 0, 1)); set.seed(1); U <- matrix(rnorm(600), 150); expect_equal(predict(knn_model(U, y, 3, metric = M), type = "neighbors"), predict(knn_model(U %*% diag(sqrt(diag(M))), y, 3, standardize = FALSE), type = "neighbors")); expect_error(knn_model(X, y, 3, metric = diag(c(1, 1, 1, -1))))
})

test_that("principal components and variants", {
  f <- pca(X); g <- prcomp(X); expect_equal(f$values, g$sdev^2); expect_equal(abs(v10(f$scores)), abs(v10(g$x))); expect_equal(v10(predict(f, X, "reconstruction")), v10(X)); r2 <- pca(X, 2); expect_equal(sum((predict(r2, X, "reconstruction") - X)^2), 149 * sum(f$values[3:4])); expect_equal(svd_random(Xs, 2, seed = 1)$d, svd(Xs)$d[1:2])
  expect_equal(principal_angles(diag(3)[, 1:2], cbind(c(1, 0, 0), c(0, cos(0.3), sin(0.3)))), c(0, 0.3 * 180 / pi)); expect_equal(ncol(pca(t(X[1:4, ]) |> t())$rotation), 3)
  d <- sim_latent(120, 20, seed = 1); expect_equal(attr(pca_rank(d[1:20], 6, B = 30, seed = 1), "best"), 3); b <- pca_rank(d[1:20], 6, "bicv", seed = 1); expect_lt(b$error[4], b$error[3] / 1.5); expect_true(all(diff(pca_rank(d[1:20], 6, "rows", seed = 1)$error) < 0))
  expect_equal(v10(sparse_pca(X, 2, 0)$rotation), v10(pca(X, 2)$rotation), tolerance = 1e-6); s <- sparse_pca(Xs, 1, 0.5); expect_true(s$nonzero < 4 && s$explained < pca(Xs)$explained[1])
  set.seed(3); L <- tcrossprod(matrix(rnorm(300), 100), matrix(rnorm(180), 60)); S <- L * 0; S[sample(6000, 300)] <- 10; r <- robust_pca(L + S); expect_equal(r$rank, 3); expect_lt(max(abs(r$L - L)), 1e-3)
})

test_that("probabilistic principal components", {
  f <- ppca(X, 2); expect_equal(f$sigma2, mean(eigen(cov(X))$values[3:4]) * 149 / 150); expect_equal(f$loglik, sum(dmvn(X, colMeans(X), tcrossprod(f$W) + diag(f$sigma2, 4), log = TRUE))); e <- ppca(X, 2, "em", maxit = 20000, tol = 1e-12); expect_equal(tcrossprod(e$W), tcrossprod(f$W), tolerance = 1e-3, ignore_attr = TRUE)
  set.seed(1); Y <- X; Y[cbind(1:100, sample(4, 100, TRUE))] <- NA; m <- ppca(Y, 2); expect_true(all(diff(m$history) > -1e-7)); i <- is.na(Y); expect_lt(mean((m$imputed - X)[i]^2), 0.5 * mean((colMeans(Y, na.rm = TRUE)[col(X)] - X)[i]^2)); expect_equal(m$imputed[!i], X[!i])
})

test_that("partial least squares", {
  d <- sim_latent(60, 8, seed = 1); x <- as.matrix(d[1:8]); f <- pls_model(x, d$y, 8); expect_equal(predict(f, x), unname(fitted(lm(y ~ ., d)))); g <- pls_model(x, d$y, 1, scale = FALSE); w <- cov(x, d$y)[, 1]; expect_equal(abs(g$W[, 1]), abs(w / sqrt(sum(w^2)))); expect_equal(crossprod(f$scores)[1, 2], 0, tolerance = 1e-8); expect_equal(predict(f, x, "scores"), f$scores, ignore_attr = TRUE); expect_equal(dim(predict(pls_model(x, cbind(d$y, x[, 1]), 2), x)), c(60, 2))
})

test_that("scaling and graph embeddings", {
  m <- mds(eurodist); expect_equal(abs(v10(m$points)), abs(v10(cmdscale(eurodist)))); o <- mds(eurodist, type = "ordinal"); s <- mds(eurodist, type = "metric"); expect_true(o$stress < s$stress && s$stress < m$stress); expect_true(all(diff(s$history) <= 1e-12)); skip_if_not_installed("MASS"); expect_lt(o$stress, MASS::isoMDS(eurodist, trace = FALSE)$stress / 100 + 1e-3)
  d <- sim_manifold("swiss", 400, seed = 1); f <- isomap(d[1:3], 6); expect_gt(procrustes(f$points, d[4:5])$r2, 0.9); expect_equal(predict(f, d[1:3]), f$points, ignore_attr = TRUE, tolerance = 1e-6); expect_error(isomap(rbind(X[1:20, ], X[101:120, ] + 50), 3), "components")
  l <- lle(d[1:3], 10); expect_equal(rowSums(l$W), rep(1, 400)); expect_equal(crossprod(l$points) / 400, diag(2), tolerance = 1e-6); expect_equal(colMeans(l$points), c(0, 0), tolerance = 1e-5); expect_equal(dim(predict(l, d[1:3, 1:3])), c(3, 2))
  p <- laplacian_map(d[1:3], 8); D <- diag(rowSums(p$W)); expect_equal((D - p$W) %*% p$points, D %*% p$points %*% diag(p$values[2:3]), tolerance = 1e-6); expect_equal(crossprod(p$points, D %*% p$points), diag(2))
  a <- diffusion_map(d[1:40, 1:3], sigma = 5, q = 39, t = 2); P <- a$P %*% a$P; expect_equal(sum((P[1, ] - P[2, ])^2 / a$pi), sum((a$points[1, ] - a$points[2, ])^2)); expect_equal(predict(a, d[1:40, 1:3])[, 1:5], a$points[, 1:5], tolerance = 1e-6)
})

test_that("neighbour embeddings", {
  d <- sim_shapes("blobs", 90, seed = 1); t <- tsne(d[1:2], perplexity = 15, maxit = 400); expect_equal(sum(t$P), 1); e <- embedding_quality(d[1:2], t$points, 10); expect_gt(e["trustworthiness"], 0.95); H <- apply(omniml:::.perplexity(as.matrix(dist(d[1:2]))^2, 15)$P, 1, function(p) exp(-sum(p[p > 0] * log(p[p > 0])))); expect_equal(H, rep(15, 90), tolerance = 1e-4, ignore_attr = TRUE); expect_error(tsne(d[1:2], perplexity = 40))
  u <- umap(d[1:2], k = 10, maxit = 200, seed = 1); expect_true(isSymmetric(u$W)); expect_equal(c(u$a, u$b), c(1.576943, 0.895061), tolerance = 1e-4); expect_gt(embedding_quality(d[1:2], u$points)["trustworthiness"], 0.95); expect_equal(rowSums(u$W > 0) >= 9, rep(TRUE, 90))
})

test_that("quality measures", {
  z <- pca(X)$scores[, 2:3]; q <- embedding_quality(X, z, 10); expect_equal(unname(q["trustworthiness"]), 0.6322825, tolerance = 2e-3); expect_equal(unname(embedding_quality(X, X, 5)[1:6]), c(1, 1, 1, 1, 1, 0)); R <- qr.Q(qr(matrix(c(1, 2, 3, 4, 1, 0, 0, 1, 1, 1, 0, 0, 2, 0, 0, 5), 4))); p <- procrustes(3 * X %*% R + 1, X); expect_equal(p$r2, 1); expect_equal(p$scale, 1 / 3); set.seed(1); expect_equal(unname(intrinsic_dim(matrix(rnorm(3000), 1000), 20)), 3, tolerance = 0.1)
})

test_that("metric learning", {
  g <- nca(Xs, y, 2, lambda = 0.01); expect_gt(g$objective, g$start); L <- matrix(rnorm(8), 2); h <- 1e-5; o <- function(l) { D <- omniml:::.sqdist(Xs %*% t(l), Xs %*% t(l)); diag(D) <- Inf; P <- exp(-D); P <- P / rowSums(P); sum(P * outer(y, y, "==")) - 0.01 * 150 * sum(l^2) }; expect_equal(o(g$L), g$objective, tolerance = 1e-6); gr <- vapply(1:8, function(i) { e <- g$L; e[i] <- e[i] + h; f <- g$L; f[i] <- f[i] - h; (o(e) - o(f)) / (2 * h) }, 0); expect_lt(max(abs(gr)), 0.5)
  w <- within_metric(Xs, y); S <- Reduce(`+`, lapply(split(as.data.frame(Xs), y), function(d) 49 * cov(d))) / 147; expect_equal(w$M, solve(S), ignore_attr = TRUE); l <- lmnn(Xs, y); expect_true(all(diff(l$history) <= 0)); expect_lt(l$objective, 469.5); expect_gte(min(eigen(l$M)$values), -1e-10)
  p <- metric_pairs(y, 60, seed = 1); i <- itml(Xs, pairs = p, bounds = c(1, 8), gamma = 10); d <- rowSums((predict(i, Xs[p[, 1], ]) - predict(i, Xs[p[, 2], ]))^2); d0 <- rowSums((Xs[p[, 1], ] - Xs[p[, 2], ])^2); s <- p[, 3] == 1; expect_lt(mean(d[s] > 1) + mean(d[!s] < 8), mean(d0[s] > 1) + mean(d0[!s] < 8)); expect_gt(i$divergence, 0)
  m <- mmc(Xs, y); expect_gt(m$objective, m$start); f <- metric_net(X, y, epochs = 30, seed = 1); expect_lt(f$history[30], f$history[1]); expect_equal(dim(predict(f, X)), c(150, 2)); f <- metric_net(X, y, epochs = 5, loss = "contrastive", mining = "random", seed = 1); expect_length(f$history, 5)
})

test_that("pipeline steps are fitted on the training data only", {
  s <- step_pca(2); tr <- iris[1:100, ]; f <- s$fit(tr, "Species"); expect_equal(s$apply(f, iris[101:150, ])$PC1, unname(predict(pca(tr[1:4], 2, TRUE), iris[101:150, 1:4])[, 1])); p <- ml_pipeline(step_pls(2), learner_knn(5)); r <- ml_fit(p, Species ~ ., iris); expect_length(as.vector(predict(r, iris[1:3, ])), 9); q <- ml_fit(ml_pipeline(step_metric(function(x, y) nca(x, y, 2, lambda = 0.01)), learner_knn(5)), Species ~ ., iris); expect_equal(nrow(predict(q, iris[1:4, ])), 4)
  k <- kernel_pca(sim_moons(80, 0.1, seed = 1)[1:2], 5, gamma = 1); expect_equal(dim(kernel_preimage(k)), c(80, 2)); expect_equal(dim(kernel_preimage(k, matrix(0, 2, 2))), c(2, 2))
})
