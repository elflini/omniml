X <- unname(as.matrix(iris[1:4])); cf9 <- function(z1, z2) expect_equal(unname(cluster_agreement(z1, z2)["ari"]), 1); v9 <- function(d) as.vector(unclass(d))

test_that("dissimilarities agree with stats and cluster", {
  for (m in c("euclidean", "manhattan")) { expect_equal(v9(dissimilarity(X, m)), v9(dist(X, m))); Y <- X; Y[c(3, 200, 411, 599)] <- NA; expect_equal(v9(dissimilarity(Y, m)), v9(dist(Y, m))) }
  expect_equal(v9(dissimilarity(X, "chebyshev")), v9(dist(X, "maximum"))); expect_equal(v9(dissimilarity(X, "minkowski", q = 3)), v9(dist(X, "minkowski", p = 3))); expect_equal(v9(dissimilarity(X, "standardized")), v9(dist(scale(X))))
  expect_equal(as.matrix(dissimilarity(X, "mahalanobis"))[1, ], unname(sqrt(mahalanobis(X, X[1, ], cov(X)))), ignore_attr = TRUE, tolerance = 1e-6); expect_equal(v9(dissimilarity(X, "correlation")), v9(as.dist(1 - cor(t(X)))), tolerance = 1e-6)
  B <- matrix(c(1, 0, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0), 3); expect_equal(v9(dissimilarity(B, "jaccard")), v9(dist(B, "binary"))); expect_equal(v9(dissimilarity(B, "matching")), v9(dissimilarity(B, "hamming")) / 4); expect_error(dissimilarity(X, "jaccard"))
  skip_if_not_installed("cluster"); P <- sim_phenotypes(60, missing = 0.05, seed = 3)[1:7]; expect_equal(v9(dissimilarity(P, "gower")), v9(suppressWarnings(cluster::daisy(P, "gower")))); a <- c("male", "diabetes"); expect_equal(v9(dissimilarity(P, "gower", asymmetric = a)), v9(suppressWarnings(cluster::daisy(P, "gower", type = list(asymm = a)))))
})

test_that("dynamic time warping", {
  d <- dtw(c(1, 3, 4, 9), c(1, 3, 7, 8, 9)); expect_equal(d$distance, 4); expect_equal(d$path[1, ], c(1, 1)); expect_equal(d$path[nrow(d$path), ], c(4, 5)); x <- c(1, 5, 2, 8); y <- c(2, 2, 7, 1); expect_equal(dtw(x, y, 0)$distance, sum(abs(x - y))); expect_equal(sum(abs(c(1, 3, 4, 9)[d$path[, 1]] - c(1, 3, 7, 8, 9)[d$path[, 2]])), 4)
})

test_that("agreement and validity", {
  z <- cutree(hclust(dist(X)), 4); a <- cluster_agreement(iris$Species, z)       # scikit-learn 1.9.1
  expect_equal(unname(a[c("ari", "nmi", "ami", "homogeneity", "completeness", "rand", "mi")]), c(0.5894567364, 0.6862557655, 0.6791735959, 0.7314522733, 0.6438519544, 0.8217449664, 0.8035824560), tolerance = 1e-9)
  v <- cluster_validity(X, z); expect_equal(unname(v[c("ch", "db", "silhouette")]), c(495.1816229731, 0.6783707403, 0.4998128294), tolerance = 1e-9); expect_equal(unname(v["wss"] + v["bss"]), sum(scale(X, scale = FALSE)^2)); expect_equal(unname(cluster_validity(dist(X), z)["dunn"]), unname(v["dunn"]))
  p <- function(v) if (length(v) < 2) list(v) else do.call(c, lapply(seq_along(v), function(i) lapply(p(v[-i]), function(q) c(v[i], q)))); P <- p(1:4); set.seed(1); for (r in 1:20) { C <- matrix(sample(20, 16, TRUE), 4); expect_equal(sum(C[cbind(1:4, omniml:::.assign(C))]), min(vapply(P, function(q) sum(C[cbind(1:4, q)]), 0))) }
  expect_equal(as.character(match_clusters(c("a", "a", "b", "b"), c(2, 2, 1, 3))), c("a", "a", "b", "c3")); expect_equal(silhouette_values(c(0, 1, 9), c(1, 1, 2))$s[3], 0)
  skip_if_not_installed("cluster"); expect_equal(silhouette_values(X, z)$s, unname(cluster::silhouette(z, dist(X))[, 3]))
})

test_that("prototype methods", {
  k <- k_means(X, 3, nstart = 20, seed = 1); expect_equal(k$wss, 78.85144143, tolerance = 1e-8); expect_true(all(diff(k$history) <= 1e-9)); expect_identical(predict(k, X), k$cluster); w <- rep(1:2, 75); e <- rep(1:150, w); expect_equal(k_means(X, 2, X[c(1, 100), ], weights = w)$wss, k_means(X[e, ], 2, X[c(1, 100), ])$wss)
  b <- k_means(X, 3, batch = 30, maxit = 200, seed = 1); expect_lt(b$wss, 90); f <- fuzzy_cmeans(X, 3, seed = 1); expect_equal(f$objective, 60.50571, tolerance = 1e-6); expect_equal(rowSums(f$membership), rep(1, 150)); expect_true(all(diff(f$history) < 1e-9)); expect_error(k_means(X, 200))
  skip_if_not_installed("cluster"); G <- dissimilarity(sim_phenotypes(100, seed = 2)[1:7], "gower"); for (K in 2:4) { p <- cluster::pam(G, K); q <- k_medoids(G, K); expect_equal(q$cost, sum(as.matrix(G)[cbind(1:100, p$id.med[p$clustering])])); expect_equal(q$cost, q$history[length(q$history)]) }
})

test_that("density methods", {
  x <- sim_shapes("moons", 200, seed = 5); f <- dbscan(x[1:2], 0.3, 6); cf9(f$cluster, x$group); D <- as.matrix(dist(x[1:2])); expect_identical(f$type == "core", unname(rowSums(D <= 0.3) >= 6)); s <- sample(200); g <- dbscan(x[s, 1:2], 0.3, 6); cf9(g$cluster, f$cluster[s])
  o <- optics(x[1:2], 6); core <- f$type == "core"; cf9(optics_cut(o, 0.3)[core], f$cluster[core]); expect_equal(sort(o$order), 1:200); h <- hdbscan(x[1:2], 20); u <- h$cluster > 0; expect_gt(mean(u), 0.9); cf9(h$cluster[u], x$group[u]); expect_true(all(h$probability >= 0 & h$probability <= 1)); expect_equal(knn_distance(x[1:2], 5), unname(apply(D, 1, function(d) sort(d)[6])))
  m <- mean_shift(faithful$waiting, 4); d <- density(faithful$waiting, bw = 4, n = 4096); expect_equal(sort(m$modes[, 1]), d$x[which(diff(sign(diff(d$y))) == -2) + 1], tolerance = 1e-3, ignore_attr = TRUE)
})

test_that("hierarchical methods equal hclust and diana", {
  Y <- X[!duplicated(X), ]; d <- dist(Y); for (m in c("single", "complete", "average")) expect_equal(v9(cophenetic(agglomerate(Y, m))), v9(cophenetic(hclust(d, m)))); expect_equal(v9(cophenetic(agglomerate(Y, "ward"))), v9(cophenetic(hclust(d, "ward.D2")))); expect_equal(agglomerate(Y, "centroid")$height^2, hclust(d^2, "centroid")$height)
  z <- cutree(agglomerate(c(1, 1.1, 5, 5.1, 1.05), "average", cannot = rbind(c(1, 2))), h = 1e6); expect_false(z[1] == z[2]); s <- c(0, 5, 0.1, 5.1); h <- agglomerate(s, "ward", connect = cbind(1:3, 2:4)); expect_equal(unname(cutree(h, 4)), 1:4); expect_true(all(diff(cutree(h, 2)) >= 0)); u <- cutree(agglomerate(s, must = rbind(c(1, 2))), 3); expect_equal(u[[1]], u[[2]])
  b <- branch_support(rbind(X[1:4, ], X[51:54, ]), B = 10, seed = 1); expect_length(b$support, 7); expect_equal(b$support[7], 1); skip_if_not_installed("cluster"); expect_equal(v9(cophenetic(divide(Y))), v9(cophenetic(as.hclust(cluster::diana(Y)))))
})

test_that("number of clusters, stability, features, assignment", {
  x <- sim_shapes("blobs", 120, seed = 2)[1:2]; g <- gap_statistic(x, 1:5, B = 20, seed = 1); expect_equal(which.max(g$gap), 3); expect_equal(gap_statistic(x, 1:3, 5, reference = "pca", seed = 1)$logW, g$logW[1:3]); s <- cluster_stability(x, function(x) stats::kmeans(x, 3, nstart = 5)$cluster, B = 10, seed = 1); expect_true(all(s$jaccard > 0.95)); expect_true(isSymmetric(s$consensus)); expect_equal(names(which.max(prediction_strength(x, 2:4, 5, seed = 1))), "3")
  f <- cluster_features(X, 0.4); expect_equal(sum(f$n), 150); expect_lte(max(f$radius), 0.4 + 1e-12); expect_equal(unname(f$centers), unname(rowsum(X, f$member) / f$n)); z <- k_means(X, 3, seed = 1)$cluster; expect_equal(assign_clusters(X, z, X), z); expect_equal(assign_clusters(X, z, X, "knn"), z); expect_equal(assign_clusters(X, z, rbind(c(99, 99, 99, 99)), max_dist = 5), 0L)
  for (t in c("blobs", "moons", "rings", "density", "overlap", "sizes", "stretched")) expect_equal(nrow(sim_shapes(t, 101, seed = 1)), 101)
})
