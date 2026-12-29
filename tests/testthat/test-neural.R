set.seed(1); m_ <- function(a, b) matrix(rnorm(a * b), a, b)

test_that("gradients of all operations agree with central differences", {
  X <- m_(5, 4); Y <- m_(5, 3); ck <- function(f, p) expect_lt(grad_check(f, p), 1e-7)
  P <- list(W = m_(4, 3), b = m_(1, 3), c = m_(5, 1), s = m_(1, 1))
  ck(function(p) ad_mean((ad_mm(X, p$W) * p$b + p$c - Y / exp(p$s))^2), P)
  ck(function(p) ad_sum(tanh(p$W) / sqrt(exp(p$b)) - log(p$W^2 + 1) + abs(p$W) * 2), P)
  for (a in c("sigmoid", "tanh", "relu", "leaky_relu", "elu", "softplus", "gelu", "identity")) ck(function(p) ad_sum(ad_act(ad_mm(X, p$W), a)^2), P)
  ck(function(p) ad_ce(ad_mm(X, p$W), c(1, 3, 2, 2, 1)), P); ck(function(p) ad_ce(ad_mm(X, p$W), matrix(c(.2, .3, .5), 5, 3, TRUE)), P)
  ck(function(p) ad_bce(ad_mm(X, p$W), matrix(c(0, 1, .3), 5, 3)), P); ck(function(p) ad_sum(ad_softmax(ad_mm(X, p$W))^2), P)
  ck(function(p) ad_sum(t(p$W)[c(1, 1, 3), 2:4]^3), P); ck(function(p) ad_sum(ad_cbind(p$c, ad_mm(X, p$W))^2) + ad_sum(ad_rbind(p$b, p$W)^3), P)
  ck(function(p) ad_sum(ad_gather(p$W, c(1, 5, 5, 0, 12, 1), c(3, 2))^2), P); ck(function(p) ad_sum(ad_rowmax(p$W)^2), P)
  for (k in c("layer", "batch")) ck(function(p) ad_sum(ad_norm(ad_mm(X, p$W), k) * Y), P)
  ck(function(p) ad_sum(ad_sum(p$W, 1)^2) + ad_sum(ad_mean(p$W, 2)^2), P)
  w <- ad_var(P$W); ad_backward(ad_sum(w * w + w)); expect_equal(w$grad, 2 * P$W + 1)            # reused variable
})

test_that("layers agree with direct computations and have correct gradients", {
  x <- m_(3, 14); w <- m_(6, 2); y <- ad_conv(x, w, matrix(c(1, 2), 1), 7, 3, stride = 2, pad = 1)     # two channels of length 7
  X <- array(x, c(3, 7, 2)); f <- function(n, i, c) { s <- c(1, 2)[c]; for (ch in 1:2) for (r in 1:3) { q <- (i - 1) * 2 + r - 1; if (q >= 1 && q <= 7) s <- s + X[n, q, ch] * w[(ch - 1) * 3 + r, c] }; s }
  expect_equal(y$size, 4); for (n in 1:3) for (i in 1:4) for (c in 1:2) expect_equal(y$value[n, (c - 1) * 4 + i], f(n, i, c))
  I <- m_(1, 20); K <- m_(6, 1); z <- ad_conv(I, K, NULL, c(5, 4), c(3, 2)); M <- matrix(I, 5); k <- matrix(K, 3)
  expect_equal(z$size, c(3, 3)); expect_equal(z$value[1, 5], sum(M[2:4, 2:3] * k))
  expect_lt(grad_check(function(p) ad_sum(ad_global_pool(ad_act(ad_conv(x, p$w, p$b, 7, 3, pad = 1), "tanh"), 2, "max")^2), list(w = w, b = m_(1, 2))), 1e-7)
  expect_equal(ad_global_pool(x, 2)$value, cbind(rowMeans(x[, 1:7]), rowMeans(x[, 8:14])))
  S <- lapply(1:4, function(t) m_(3, 2))
  for (cell in c("rnn", "lstm", "gru")) { p <- rnn_params(2, 3, cell, seed = 1); expect_lt(grad_check(function(p) ad_sum(rnn_forward(p, S, cell)$h[[4]]^2), p), 1e-7) }
  p <- rnn_params(2, 3, "lstm", seed = 2); h <- C <- matrix(0, 3, 3)
  for (t in 1:4) { z <- S[[t]] %*% p$Wx + h %*% p$Wh + rep(p$bh, each = 3); C <- plogis(z[, 1:3]) * C + plogis(z[, 4:6]) * tanh(z[, 7:9]); h <- plogis(z[, 10:12]) * tanh(C) }
  expect_equal(rnn_forward(p, S, "lstm")$h[[4]]$value, h)
  Q <- m_(4, 3); a <- attention(Q, Q, Q, lower.tri(diag(4), TRUE)); expect_equal(a$weights$value[1, ], c(1, 0, 0, 0)); expect_equal(rowSums(a$weights$value), rep(1, 4))
  expect_equal(attention(Q, Q, Q)$weights$value[2, ], { e <- exp(Q %*% Q[2, ] / sqrt(3)); as.vector(e / sum(e)) })
  expect_equal(positional_encoding(3, 4)[2, ], c(sin(1), cos(1), sin(0.01), cos(0.01)))
})

test_that("explicit backpropagation agrees with automatic differentiation and nnet", {
  W <- list(m_(5, 3), m_(4, 5), m_(2, 4)); b <- list(rnorm(5), rnorm(4), rnorm(2)); X <- m_(6, 3); Y <- m_(6, 2); Y1 <- outer(c(1, 2, 2, 1, 1, 2), 1:2, "==") * 1
  for (o in c("identity", "softmax", "sigmoid")) for (a in c("tanh", "gelu")) { T <- if (o == "identity") Y else Y1
    f <- omniml:::.mlp_forward(W, b, X, a, o); g <- omniml:::.mlp_backward(W, f, T, a, TRUE)
    net <- function(p) { z <- X; for (l in 1:3) { z <- ad_mm(z, t(p[[l]])) + t(p[[l + 3]]); if (l < 3) z <- ad_act(z, a) }
      if (o == "identity") ad_sum((z - T)^2) / 12 else if (o == "softmax") ad_ce(z, T) else ad_bce(z, T) * 2 }
    G <- ad_grad(net, c(W, lapply(b, matrix))); expect_equal(attr(G, "value"), omniml:::.mlp_loss(T, f, o)); for (l in 1:3) { expect_equal(G[[l]], g$W[[l]]); expect_equal(as.vector(G[[l + 3]]), g$b[[l]]) } }
  skip_if_not_installed("nnet")
  d <- as.data.frame(scale(iris[1:4])); names(d) <- c("a", "b", "c", "e"); d$y <- iris$Species
  f <- mlp(y ~ ., d, 3, activation = "sigmoid", epochs = 1, lr = 1e-12, seed = 1); wt <- c(rbind(f$b[[1]], t(f$W[[1]])), rbind(f$b[[2]], t(f$W[[2]])))
  n <- nnet::nnet(y ~ ., d, size = 3, Wts = wt, maxit = 0, trace = FALSE); expect_equal(predict(f, d), predict(n, d), ignore_attr = TRUE); expect_equal(f$history$train * 150, n$value)
})

test_that("a network without hidden layers is a generalised linear model", {
  d <- sim_patients(400, noise = 0, seed = 3); f <- mlp(event5y ~ ., d, integer(0), epochs = 600, batch = 400, lr = 0.05, seed = 1)
  expect_equal(predict(f, d), unname(fitted(glm(event5y ~ ., binomial, d))), tolerance = 1e-3)
  g <- mlp(mpg ~ wt + hp, mtcars, integer(0), epochs = 800, batch = 32, lr = 0.05, seed = 1); expect_equal(predict(g, mtcars), unname(fitted(lm(mpg ~ wt + hp, mtcars))), tolerance = 1e-3)
})

test_that("optimisers follow their definitions", {
  g <- list(matrix(c(1, -2))); p <- list(matrix(c(0.5, 0.5)))
  o <- optimizer("adam", 0.1); expect_equal(o$step(p, g)[[1]], p[[1]] - 0.1 * sign(g[[1]]), tolerance = 1e-6)
  o <- optimizer("momentum", 0.1); a <- o$step(o$step(p, g), g)[[1]]; expect_equal(a, p[[1]] - 0.1 * (1 + 1.9) * g[[1]])
  o <- optimizer("sgd", 0.1, weight_decay = 0.5); expect_equal(o$step(p, g)[[1]], (1 - 0.05) * p[[1]] - 0.1 * g[[1]])
  o <- optimizer("adamw", 0.1, weight_decay = 0.5); expect_equal(o$step(p, g)[[1]], (1 - 0.05) * p[[1]] - 0.1 * sign(g[[1]]), tolerance = 1e-6)
  expect_equal(sqrt(sum(clip_gradient(g, 1)[[1]]^2)), 1); expect_equal(clip_gradient(g, 5), g)
  s <- lr_schedule("cosine", 1, 100, 10, 0); expect_equal(s(c(5, 10, 55, 100)), c(0.5, 1, 0.5, 0))
  f <- function(x) sum(x^2 * c(1, 5)) / 2; for (m in c("sgd", "momentum", "nesterov", "rmsprop", "adam")) expect_lt(tail(optim_path(f, function(x) x * c(1, 5), c(2, 1), optimizer(m, 0.05), 300), 1)[3], 0.01)
})

test_that("networks learn, stop early, can be fine-tuned and frozen", {
  d <- sim_spiral(400, seed = 2); f <- mlp(y ~ ., d, c(32, 32), epochs = 150, lr = 0.01, valid = 0.2, patience = 60, seed = 1); expect_gt(mean((predict(f, d) > 0.5) == (d$y == "B")), 0.95)
  expect_equal(f$best, which.min(f$history$valid)); s <- mlp(y ~ ., d, c(32, 32), epochs = 3, start = f, freeze = 1, seed = 1); expect_equal(s$W[[1]], f$W[[1]]); expect_false(identical(s$W[[2]], f$W[[2]]))
  e <- cv_evaluate(learner_mlp(8, epochs = 30, seed = 1), Species ~ ., iris, rs_cv(iris, 3, strata = "Species", seed = 1), "error_rate"); expect_lt(e$summary$pooled, 0.1)
  m <- mlp(cbind(mpg, qsec) ~ wt + hp, mtcars, 4, epochs = 200, seed = 1); expect_equal(dim(predict(m, mtcars)), c(32, 2))
  p <- perceptron(Species ~ Sepal.Length + Petal.Length, droplevels(iris[1:100, ])); expect_true(p$converged); expect_true(all((predict(p, iris[1:100, ]) > 0) == rep(c(FALSE, TRUE), each = 50)))
  pdf(NULL); on.exit(dev.off()); expect_silent(plot(f))
})

test_that("input gradients, attributions and adversarial changes are correct", {
  d <- sim_patients(300, noise = 0, seed = 5); f <- mlp(event5y ~ ., d, c(6, 4), "tanh", epochs = 20, seed = 1); G <- input_gradient(f, d[1:4, ])
  h <- 1e-5; u <- v <- d[1:4, ]; u$age <- u$age + h; v$age <- v$age - h; expect_equal(G[, "age"], (predict(f, u, "link") - predict(f, v, "link")) / (2 * h), tolerance = 1e-6)
  a <- integrated_gradients(f, d[1:4, ]); expect_equal(rowSums(a) + attr(a, "baseline"), predict(f, d[1:4, ], "link"), tolerance = 1e-4)
  k <- mlp(sbp ~ age + hba1c, d, 4, "tanh", epochs = 20, seed = 1); a <- integrated_gradients(k, d[1:4, ]); expect_equal(unname(rowSums(a) + attr(a, "baseline")), predict(k, d[1:4, ]), tolerance = 1e-4)
  L <- function(z) mean(-log(ifelse(d$event5y == 1, predict(f, z), 1 - predict(f, z)))); expect_gt(L(adversarial(f, d, d$event5y, 0.1)), L(d))
  z <- rnorm(2000); y <- rbinom(2000, 1, plogis(z)); expect_equal(temperature_scale(y, 3 * z)$temperature, 3 / coef(glm(y ~ 0 + z, binomial))[[1]], tolerance = 1e-4)
})

test_that("autoencoder, radial basis, Hopfield and self-organising networks work", {
  a <- autoencoder(iris[1:4], 2, "identity", epochs = 800, batch = 150, lr = 0.02, seed = 1); s <- svd(scale(iris[1:4]))$d^2; expect_equal(a$mse, sum(s[3:4]) / 600, tolerance = 1e-3)
  r <- rbf_network(mpg ~ wt + hp, mtcars, 5, seed = 1); expect_equal(length(predict(r, mtcars[1:3, ])), 3)
  P <- matrix(sample(c(-1, 1), 300, TRUE), 3); h <- hopfield(P); x <- P[2, ]; x[1:15] <- -x[1:15]; o <- predict(h, x, seed = 1); E <- attr(o, "energy")
  expect_equal(as.vector(o), P[2, ]); expect_true(all(diff(E) <= 1e-12)); expect_equal(tail(E, 1), -sum(P[2, ] * (h$W %*% P[2, ])) / 2)
  m <- som(iris[1:4], c(4, 4), 1500, seed = 1); expect_lt(m$error, 1)
  f <- nn_train(nn_params(W = c(2, 1), b = c(1, 1), seed = 1), function(p, i) ad_mean((ad_mm(scale(cbind(mtcars$wt, mtcars$qsec))[i, ], p$W) + p$b - mtcars$mpg[i])^2), 32, 1500, 32, optimizer("adam", 0.05))
  expect_equal(as.vector(f$params$W), unname(coef(lm(mpg ~ scale(wt) + scale(qsec), mtcars))[2:3]), tolerance = 0.02)
})

test_that("subsetting an autodiff variable accepts drop and keeps a matrix", {
  x <- ad_var(matrix(1:6 + 0, 2)); y <- x[2, , drop = FALSE]
  expect_equal(dim(y$value), c(1L, 3L)); ad_backward(ad_sum(y))
  expect_equal(x$grad, rbind(c(0, 0, 0), c(1, 1, 1)))
})
