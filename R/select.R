# ---- subsets of predictors ------------------------------------------------------------

.subset_table <- function(sets, rss, X, y, extra = list()) { n <- length(y); p <- ncol(X); k <- lengths(sets); tss <- sum((y - mean(y))^2); full <- if (p < n - 1) sum(stats::lm.fit(cbind(1, X), y)$residuals^2) / (n - p - 1) else NA; ll <- -n / 2 * (log(2 * pi * rss / n) + 1); nm <- colnames(X); if (is.null(nm)) nm <- paste0("x", seq_len(p))
  structure(c(list(table = data.frame(size = k, rss = rss, r2 = 1 - rss / tss, adj_r2 = 1 - rss / (n - k - 1) / (tss / (n - 1)), cp = if (is.na(full)) NA_real_ else rss / full - n + 2 * (k + 1), aic = -2 * ll + 2 * (k + 2), bic = -2 * ll + log(n) * (k + 2)), sets = lapply(sets, function(s) nm[s]), index = sets), extra), class = "omniml_subsets") }
.rss_gram <- function(G, c, tss, s) if (!length(s)) tss else { R <- tryCatch(chol(G[s, s, drop = FALSE]), error = function(e) NULL); if (is.null(R)) return(tss); tss - sum(backsolve(R, c[s], transpose = TRUE)^2) }

#' Best subsets and stepwise selection for linear regression
#'
#' `best_subset()` finds for every size the subset with the smallest residual sum of squares by branch and bound: a branch is skipped when even the
#' regression on all of its remaining variables is not better than the subsets found so far (up to about 20 variables). `stepwise_path()` adds or removes one variable at a time.
#'
#' @param x Numeric matrix or data frame.
#' @param y Numeric outcome.
#' @param kmax Largest size.
#' @param direction `"forward"`, `"backward"` or `"floating"` (after every addition variables are removed as long as this improves on the best subset of the smaller size).
#' @param digits Number of digits.
#' @param ... Not used.
#' @return Object of class `omniml_subsets`: the data frame `table` (`size`, `rss`, `r2`, `adj_r2`, Mallows' `cp`, `aic`, `bic`; the intercept and the error variance count as parameters), the names
#'   `sets` and positions `index` of the variables and, for `best_subset()`, the number `evaluated` of regressions.
#' @examples
#' b <- best_subset(mtcars[-1], mtcars$mpg); b; b$evaluated
#' stepwise_path(mtcars[-1], mtcars$mpg)$sets[[4]]
#' @export
best_subset <- function(x, y, kmax = ncol(x)) { .same_length(x = x, y = y); X <- as.matrix(x); n <- nrow(X); p <- ncol(X); kmax <- min(kmax, p, n - 2); Z <- sweep(X, 2, colMeans(X)); s <- sqrt(colSums(Z^2)); if (any(s == 0)) stop("constant variable"); Z <- sweep(Z, 2, s, "/"); r <- y - mean(y); G <- crossprod(Z); c <- drop(crossprod(Z, r)); tss <- sum(r^2)
  f <- stepwise_path(X, y, "forward", kmax); best <- c(tss, f$table$rss[-1]); sets <- f$index; cnt <- 0; if (n - 1 > p) { o <- order(abs(stats::lm.fit(cbind(1, Z), y)$coefficients[-1])); o <- o[!is.na(o)] } else o <- order(abs(c))      # weak variables are dropped first
  rec <- function(keep, free, rss, cap) {         # subsets that contain 'keep' and any of 'free'; rss: value of keep + free
    m <- length(keep) + length(free); if (m <= kmax && rss < best[m + 1] * (1 - 1e-12)) { best[m + 1] <<- rss; sets[[m + 1]] <<- sort(c(keep, free)) }
    for (i in seq_along(free)) { lo <- length(keep) + i - 1; if (lo > kmax) break; hi <- min(m - 1, cap); if (hi < lo) break; S <- c(keep, free[-i]); v <- .rss_gram(G, c, tss, S); cnt <<- cnt + 1; z <- which(best[(lo:hi) + 1] > v); if (!length(z)) next; hi <- lo + z[length(z)] - 1; rec(c(keep, free[seq_len(i - 1)]), free[-seq_len(i)], v, hi) } }
  rec(integer(0), o, .rss_gram(G, c, tss, seq_len(p)), kmax); .subset_table(sets, best, X, y, list(evaluated = cnt + 1)) }

#' @rdname best_subset
#' @export
stepwise_path <- function(x, y, direction = c("forward", "backward", "floating"), kmax = min(ncol(x), nrow(x) - 2)) { direction <- match.arg(direction); .same_length(x = x, y = y); X <- as.matrix(x); n <- nrow(X); p <- ncol(X); Z <- sweep(X, 2, colMeans(X)); r <- y - mean(y); tss <- sum(r^2)
  if (direction == "backward") { if (p > n - 2) stop("backward elimination needs more observations than variables"); s <- seq_len(p); sets <- vector("list", p + 1); rss <- numeric(p + 1); for (k in p:0) { q <- stats::lm.fit(cbind(1, X[, s, drop = FALSE]), y); sets[[k + 1]] <- s; rss[k + 1] <- sum(q$residuals^2); if (k == 0) break; V <- chol2inv(qr.R(q$qr)); b <- q$coefficients[-1]^2 / diag(V)[-1]; s <- s[-which.min(b)] }; j <- seq_len(min(kmax, p) + 1); return(.subset_table(sets[j], rss[j], X, y)) }
  if (direction == "forward") { S <- integer(0); sets <- list(S); rss <- tss; ss0 <- colSums(Z^2); for (k in seq_len(kmax)) { v <- colSums(Z^2); g <- drop(crossprod(Z, r))^2 / v; g[v < 1e-10 * ss0] <- -Inf; g[S] <- -Inf; j <- which.max(g); if (!is.finite(g[j])) break; q <- Z[, j] / sqrt(v[j]); r <- r - q * sum(q * r); Z <- Z - q %o% drop(crossprod(Z, q)); S <- c(S, j); sets[[k + 1]] <- S; rss[k + 1] <- sum(r^2) }; return(.subset_table(sets, rss, X, y)) }
  G <- crossprod(Z); c <- drop(crossprod(Z, r)); R <- function(s) .rss_gram(G, c, tss, s); best <- c(tss, rep(Inf, kmax)); sets <- c(list(integer(0)), vector("list", kmax)); S <- integer(0); it <- 0
  while (length(S) < kmax && it < 50 * kmax) { it <- it + 1; C <- setdiff(seq_len(p), S); v <- vapply(C, function(j) R(c(S, j)), 0); S <- c(S, C[which.min(v)]); k <- length(S); if (min(v) < best[k + 1]) { best[k + 1] <- min(v); sets[[k + 1]] <- S } else S <- sets[[k + 1]]
    while (length(S) > 2) { v <- vapply(seq_along(S), function(i) R(S[-i]), 0); i <- which.min(v); k <- length(S) - 1; if (v[i] < best[k + 1] * (1 - 1e-10)) { S <- S[-i]; best[k + 1] <- v[i]; sets[[k + 1]] <- S } else break } }
  .subset_table(sets, best, X, y) }

#' @rdname best_subset
#' @export
print.omniml_subsets <- function(x, digits = 3, ...) { t <- x$table; for (k in c("rss", "r2", "adj_r2", "cp", "aic", "bic")) t[[k]] <- signif(round(t[[k]], digits), digits + 3); cat("Selected subsets (smallest BIC: size ", x$table$size[which.min(x$table$bic)], ")\n", sep = ""); print(t, row.names = FALSE); cat("BIC:", paste(x$sets[[which.min(x$table$bic)]], collapse = ", "), "\n"); invisible(x) }

# ---- filters --------------------------------------------------------------------------

#' Mutual information
#'
#' Empirical value for discrete variables and nearest-neighbour estimates when one (Ross) or both variables (Kraskov, Stoegbauer and Grassberger) are continuous. Numeric
#' variables with at most `levels` different values and factors are discrete.
#'
#' @param x,y Vectors.
#' @param k Number of neighbours.
#' @param levels Largest number of values of a discrete numeric variable.
#' @return Estimate in nats; nearest-neighbour estimates are truncated at zero.
#' @examples
#' x <- rnorm(500); mutual_info(x, x^2 + rnorm(500, sd = 0.3)); cor(x, x^2)
#' @export
mutual_info <- function(x, y, k = 3, levels = 10) { if (length(x) != length(y)) stop("'x' and 'y' have different lengths"); dis <- function(v) !is.numeric(v) || length(unique(v)) <= levels; a <- dis(x); b <- dis(y); n <- length(x); if (a && b) return(cond_mutual_info(x, y)); if (a) { t <- x; x <- y; y <- t; b <- TRUE }
  kth <- function(D, k) apply(D, 1, function(r) sort(r, partial = k)[k]); if (b) { y <- as.integer(factor(y)); nc <- tabulate(y); ok <- nc[y] > 1; x <- x[ok]; y <- y[ok]; n <- length(x); D <- abs(outer(x, x, "-")); diag(D) <- Inf; E <- D; E[outer(y, y, "!=")] <- Inf; ki <- pmin(k, nc[y] - 1); r <- vapply(seq_len(n), function(i) sort(E[i, ], partial = ki[i])[ki[i]], 0); m <- rowSums(D <= r * (1 - 1e-12)) + 1; return(max(0, digamma(n) + mean(digamma(ki)) - mean(digamma(nc[y])) - mean(digamma(m)))) }
  x <- (x - mean(x)) / sd(x); y <- (y - mean(y)) / sd(y); A <- abs(outer(x, x, "-")); B <- abs(outer(y, y, "-")); D <- pmax(A, B); diag(D) <- Inf; r <- kth(D, k) * (1 - 1e-12); max(0, digamma(n) + digamma(k) - mean(digamma(rowSums(A <= r))) - mean(digamma(rowSums(B <= r)))) }

#' Filter scores
#'
#' @details
#' `"variance"` and `"laplacian"` ignore the outcome (the Laplacian score is small for variables that respect the neighbourhoods; its negative is returned). `"correlation"` and `"spearman"` need a numeric
#' or binary outcome; `"t"` (Welch, two classes), `"anova"`, `"chisq"` (discrete variables) and `"relief"` need classes; `"mi"` uses [mutual_info()].
#'
#' @param x Data frame or matrix.
#' @param y Outcome.
#' @param method Score.
#' @param k Number of neighbours (`"mi"`, `"relief"`, `"laplacian"`) or of the selected variables (`mrmr()`).
#' @param m Number of sampled observations of Relief; default: all.
#' @param relevance `"correlation"` (the information `-log(1 - r^2) / 2` of a normal distribution) or `"mi"`.
#' @param seed Random seed.
#' @return `filter_scores()`: data frame with `variable`, `score` (large: important), and the `p` value if it is available, in the order of the variables. `mrmr()`: data frame with the selected variables in the order
#'   of selection, their `relevance`, average `redundancy` with the variables selected before and `score`.
#' @examples
#' d <- sim_patients(300, noise = 3, seed = 1); filter_scores(d[-ncol(d)], d$event5y)
#' mrmr(iris[1:4], iris$Species, 2, relevance = "mi")
#' @export
filter_scores <- function(x, y = NULL, method = c("correlation", "spearman", "t", "anova", "chisq", "mi", "relief", "variance", "laplacian"), k = NULL, m = NULL, seed = NULL) { method <- match.arg(method); x <- as.data.frame(x); num <- function() { X <- as.matrix(x); if (!is.numeric(X)) stop("numeric variables are required"); X }; p <- NULL; n <- nrow(x); if (!method %in% c("variance", "laplacian") && is.null(y)) stop("'y' is required")
  s <- switch(method, variance = apply(num(), 2, stats::var), correlation = , spearman = { X <- num(); v <- if (is.numeric(y)) y else .y01(y); if (method == "spearman") { X <- apply(X, 2, rank); v <- rank(v) }; r <- drop(stats::cor(X, v)); t <- r * sqrt((n - 2) / pmax(1 - r^2, 1e-300)); p <- 2 * stats::pt(-abs(t), n - 2); abs(r) },
    t = { X <- num(); g <- .y01(y); f <- function(z) { Z <- X[g == z, , drop = FALSE]; M <- colMeans(Z); list(M, colSums(sweep(Z, 2, M)^2) / (nrow(Z) - 1) / nrow(Z), nrow(Z)) }; a <- f(1); b <- f(0); t <- (a[[1]] - b[[1]]) / sqrt(a[[2]] + b[[2]]); df <- (a[[2]] + b[[2]])^2 / (a[[2]]^2 / (a[[3]] - 1) + b[[2]]^2 / (b[[3]] - 1)); p <- 2 * stats::pt(-abs(t), df); abs(t) },
    anova = { X <- num(); g <- factor(y); G <- nlevels(g); M <- rowsum(X, g) / as.vector(table(g)); w <- colSums((X - M[as.integer(g), , drop = FALSE])^2); b <- colSums(sweep(X, 2, colMeans(X))^2) - w; f <- (b / (G - 1)) / (w / (n - G)); p <- stats::pf(f, G - 1, n - G, lower.tail = FALSE); f },
    chisq = { r <- vapply(x, function(v) { T <- table(v, y); T <- T[rowSums(T) > 0, colSums(T) > 0, drop = FALSE]; E <- outer(rowSums(T), colSums(T)) / sum(T); c(sum((T - E)^2 / E), (nrow(T) - 1) * (ncol(T) - 1)) }, numeric(2)); p <- stats::pchisq(r[1, ], pmax(r[2, ], 1), lower.tail = FALSE); r[1, ] },
    mi = vapply(x, mutual_info, 0, y = y, k = if (is.null(k)) 3 else k), relief = .relieff(x, factor(y), if (is.null(k)) 10 else k, m, seed), laplacian = { X <- num(); W <- .knn_graph(.sqdist(scale(X), scale(X)), if (is.null(k)) 10 else k); D2 <- .sqdist(scale(X), scale(X)); W <- (W | t(W)) * exp(-D2 / stats::median(D2[W])); d <- rowSums(W); Z <- sweep(X, 2, colSums(X * d) / sum(d)); -colSums(Z * (d * Z - W %*% Z)) / colSums(Z * d * Z) })
  r <- data.frame(variable = names(x), score = unname(s)); if (!is.null(p)) r$p <- unname(p); r }
.relieff <- function(x, y, k, m, seed) .with_seed(seed, { n <- nrow(x); D <- lapply(x, function(v) if (is.numeric(v)) { r <- diff(range(v)); abs(outer(v, v, "-")) / if (r > 0) r else 1 } else outer(as.integer(factor(v)), as.integer(factor(v)), "!=") * 1); T <- Reduce(`+`, D); diag(T) <- Inf; pr <- table(y) / n; id <- if (is.null(m)) seq_len(n) else sample.int(n, min(m, n)); W <- matrix(0, n, n)
  for (i in id) for (g in levels(y)) { c <- which(y == g & seq_len(n) != i); if (!length(c)) next; j <- c[order(T[i, c])[seq_len(min(k, length(c)))]]; w <- if (g == y[i]) -1 else pr[[g]] / (1 - pr[[as.character(y[i])]]); W[i, j] <- W[i, j] + w / length(j) }; vapply(D, function(d) sum(W * d) / length(id), 0) })

#' @rdname filter_scores
#' @export
mrmr <- function(x, y, k = 5, relevance = c("correlation", "mi")) { relevance <- match.arg(relevance); x <- as.data.frame(x); p <- ncol(x); k <- min(k, p); f <- if (relevance == "mi") function(a, b) mutual_info(a, b) else function(a, b) { b <- if (is.numeric(b)) b else .y01(b); -0.5 * log(max(1 - stats::cor(a, b)^2, 1e-12)) }; rel <- vapply(x, f, 0, b = y); red <- numeric(p); S <- integer(0); out <- matrix(0, k, 3)
  for (i in seq_len(k)) { s <- rel - if (i > 1) red / (i - 1) else 0; s[S] <- -Inf; j <- which.max(s); out[i, ] <- c(rel[j], if (i > 1) red[j] / (i - 1) else 0, s[j]); S <- c(S, j); C <- setdiff(seq_len(p), S); red[C] <- red[C] + vapply(C, function(l) f(x[[l]], x[[j]]), 0) }; data.frame(variable = names(x)[S], relevance = out[, 1], redundancy = out[, 2], score = out[, 3]) }

#' @rdname ml_pipeline
#' @param method Score of [filter_scores()].
#' @export
step_filter <- function(k, method = "correlation") { force(k); force(method); ml_step(paste0(method, k), function(data, outcome) { v <- setdiff(names(data), outcome); s <- filter_scores(data[v], data[[outcome]], method); list(drop = setdiff(v, s$variable[order(-s$score)[seq_len(min(k, length(v)))]])) }, function(params, data) data[setdiff(names(data), params$drop)]) }

# ---- wrappers -------------------------------------------------------------------------

#' Wrapper selection
#'
#' `wrapper_select()` adds or removes the variable that improves the cross-validated loss most. `rfe()` (recursive feature elimination) removes the least important variables; the whole elimination is repeated in every training
#' part. `genetic_select()` searches with selection, uniform crossover and mutation.
#'
#' @param learner A learner.
#' @param formula,data Model formula and data frame; the variables of the formula are the candidates.
#' @param direction `"forward"`, `"backward"` or `"floating"`.
#' @param kmax Largest (`"backward"`: smallest) number of variables.
#' @param resamples Resampling object.
#' @param metric Loss (smaller is better) or, with `maximize = TRUE`, a measure that is maximised.
#' @param maximize Maximise the metric?
#' @param cost Named vector with the cost of the variables.
#' @param gamma Weight of the cost, added to the loss.
#' @param sizes Numbers of variables that are evaluated.
#' @param importance Function `(model, data)` that returns a named vector; default: absolute standardised coefficients.
#' @param fitness Function of a logical vector; it is maximised.
#' @param p Number of variables.
#' @param pop,generations,mutation,elite Size of the population, number of generations, mutation probability and number of unchanged best solutions.
#' @param start Probability that a variable is included in the first generation.
#' @param seed Random seed.
#' @return `wrapper_select()`: list with the `path` (data frame with `step`, `action`, `size`, `loss`, `cost`, `objective`), the `sets` and the `selected` variables; `rfe()`: list with the data frame `performance` (`size`, `loss`,
#'   `se`), the `ranking` in the complete data and the `selected` variables; `genetic_select()`: list with the logical vector `best`, its `fitness`, the `history` and the number of `evaluated` subsets.
#' @examples
#' d <- sim_patients(300, noise = 2, seed = 1); d$event5y <- NULL
#' f <- wrapper_select(learner_lm(), age ~ ., d, kmax = 3, resamples = rs_cv(300, 5, seed = 1)); f$path
#' rfe(learner_lm(), mpg ~ ., mtcars, 1:6, rs_cv(32, 4, seed = 1))$performance
#' @export
wrapper_select <- function(learner, formula, data, direction = c("forward", "backward", "floating"), kmax = NULL, resamples = rs_cv(nrow(data), 5), metric = "mse", maximize = FALSE, cost = NULL, gamma = 0) { direction <- match.arg(direction); y <- all.vars(formula)[1]; v <- setdiff(all.vars(stats::terms(formula, data = data)), y); if (is.null(kmax)) kmax <- if (direction == "backward") 1 else length(v); w <- if (is.null(cost)) setNames(rep(0, length(v)), v) else cost[v]; if (anyNA(w)) stop("'cost' needs one value per variable"); sg <- if (maximize) -1 else 1; memo <- new.env(); cnt <- 0
  ev <- function(s) { key <- paste(c("s", sort(s)), collapse = "|"); if (is.null(memo[[key]])) { cnt <<- cnt + 1; memo[[key]] <- if (length(s)) cv_evaluate(learner, stats::reformulate(sprintf("`%s`", s), y), data[c(y, s)], resamples, metric)$summary$mean else NA }; memo[[key]] }; ob <- function(s) sg * ev(s) + gamma * sum(w[s]); S <- if (direction == "backward") v else character(0); path <- NULL; sets <- list(); note <- function(a) { path <<- rbind(path, data.frame(step = nrow(data.frame(path)) + 1, action = a, size = length(S), loss = ev(S), cost = sum(w[S]), objective = ob(S))); sets[[length(sets) + 1]] <<- S }
  if (direction == "backward") { note("(all)"); while (length(S) > max(kmax, 1)) { o <- vapply(S, function(j) ob(setdiff(S, j)), 0); j <- S[which.min(o)]; S <- setdiff(S, j); note(paste0("-", j)) } } else { best <- rep(Inf, length(v)); it <- 0
    while (length(S) < min(kmax, length(v)) && it < 20 * length(v)) { it <- it + 1; C <- setdiff(v, S); o <- vapply(C, function(j) ob(c(S, j)), 0); S <- c(S, C[which.min(o)]); note(paste0("+", C[which.min(o)])); best[length(S)] <- min(best[length(S)], min(o)); if (direction == "floating") while (length(S) > 2) { o <- vapply(S, function(j) ob(setdiff(S, j)), 0); if (min(o) >= best[length(S) - 1] - 1e-12) break; j <- S[which.min(o)]; S <- setdiff(S, j); best[length(S)] <- min(o); note(paste0("-", j)) } } }
  list(path = path, sets = sets, selected = sets[[which.min(path$objective)]], evaluated = cnt) }

#' @rdname wrapper_select
#' @export
rfe <- function(learner, formula, data, sizes, resamples = rs_cv(nrow(data), 5), metric = "mse", maximize = FALSE, importance = NULL) { y <- all.vars(formula)[1]; v <- setdiff(all.vars(stats::terms(formula, data = data)), y); sizes <- sort(unique(pmin(c(sizes, length(v)), length(v))), decreasing = TRUE); if (is.null(importance)) importance <- function(model, data) abs(stats::coef(model, standardized = TRUE)[-1]); fm <- function(s) stats::reformulate(sprintf("`%s`", s), y); mt <- .metric(metric)
  run <- function(d) { s <- v; out <- list(); for (k in sizes) { if (length(s) > k) { i <- importance(ml_fit(learner, fm(s), d[c(y, s)]), d); names(i) <- gsub("`", "", names(i)); i <- i[s]; i[is.na(i)] <- -Inf; s <- s[order(-i)[seq_len(k)]] }; out[[as.character(k)]] <- s }; out }
  E <- vapply(seq_along(resamples$train), function(b) { tr <- data[resamples$train[[b]], , drop = FALSE]; te <- data[resamples$test[[b]], , drop = FALSE]; vapply(run(tr), function(s) .score(list(m = mt), te[[y]], predict(ml_fit(learner, fm(s), tr[c(y, s)]), te)), 0) }, numeric(length(sizes))); E <- matrix(E, length(sizes)); perf <- data.frame(size = sizes, loss = rowMeans(E), se = apply(E, 1, sd) / sqrt(ncol(E))); full <- run(data); b <- if (maximize) which.max(perf$loss) else which.min(perf$loss); rk <- character(0); for (s in rev(full)) rk <- c(rk, setdiff(s, rk)); list(performance = perf[order(perf$size), ], ranking = rk, sets = full, selected = full[[b]]) }

#' @rdname wrapper_select
#' @export
genetic_select <- function(fitness, p, pop = 40, generations = 40, mutation = 1 / p, elite = 2, start = 0.5, seed = NULL) .with_seed(seed, { Z <- matrix(runif(pop * p) < start, pop); memo <- new.env(); cnt <- 0; ev <- function(z) { k <- paste(c("s", which(z)), collapse = ","); if (is.null(memo[[k]])) { memo[[k]] <- fitness(z); cnt <<- cnt + 1 }; memo[[k]] }; h <- matrix(0, generations, 2, dimnames = list(NULL, c("best", "mean"))); f <- apply(Z, 1, ev)
  for (g in seq_len(generations)) { h[g, ] <- c(max(f), mean(f)); o <- order(-f); N <- Z[o[seq_len(elite)], , drop = FALSE]; pick <- function() { i <- sample.int(pop, 3); i[which.max(f[i])] }; while (nrow(N) < pop) { a <- Z[pick(), ]; b <- Z[pick(), ]; u <- runif(p) < 0.5; c <- ifelse(u, a, b); c <- xor(c, runif(p) < mutation); N <- rbind(N, c, deparse.level = 0) }; Z <- N; f <- apply(Z, 1, ev) }; i <- which.max(f); list(best = Z[i, ], fitness = f[i], history = h, evaluated = cnt) })

#' All-relevant selection with shadow variables
#'
#' In every run the variables are permuted to obtain shadow variables; a variable scores a hit when its permutation importance in a random forest exceeds the largest importance of the shadows.
#' The number of hits is compared with a binomial distribution (Bonferroni correction).
#'
#' @param x Data frame.
#' @param y Outcome.
#' @param runs Largest number of runs.
#' @param trees Number of trees.
#' @param level Significance level.
#' @param ... Arguments of [random_forest()].
#' @param seed Random seed.
#' @return List with the data frame `result` (`variable`, `hits`, `runs`, median `importance`, `decision`) and the matrix `history` of the importances (last column: largest shadow).
#' @examples
#' d <- sim_patients(200, noise = 3, seed = 1)
#' boruta(d[-ncol(d)], d$event5y, runs = 5, trees = 30, seed = 1)$result
#' @export
boruta <- function(x, y, runs = 30, trees = 100, level = 0.05, ..., seed = NULL) .with_seed(seed, { x <- as.data.frame(x); p <- ncol(x); st <- rep("tentative", p); hits <- n <- integer(p); H <- matrix(NA_real_, runs, p + 1, dimnames = list(NULL, c(names(x), "shadow_max")))
  for (r in seq_len(runs)) { a <- which(st != "rejected"); if (!any(st == "tentative")) break; sh <- x[a]; while (ncol(sh) < 5) sh <- cbind(sh, x[a]); sh[] <- lapply(sh, function(v) v[sample.int(length(v))]); names(sh) <- paste0("shadow_", seq_along(sh)); d <- cbind(x[a], sh); d$.y <- y; I <- ensemble_importance(random_forest(.y ~ ., d, trees, ...), "permutation"); z <- setNames(I$importance / pmax(I$sd, 1e-12), I$variable); z[!is.finite(z)] <- 0; m <- max(z[names(sh)]); H[r, a] <- z[names(x)[a]]; H[r, p + 1] <- m; n[a] <- n[a] + 1L; hits[a] <- hits[a] + (z[names(x)[a]] > m)
    t <- which(st == "tentative"); hi <- stats::pbinom(hits[t] - 1, n[t], 0.5, lower.tail = FALSE) * p; lo <- stats::pbinom(hits[t], n[t], 0.5) * p; st[t[hi < level / 2]] <- "confirmed"; st[t[lo < level / 2]] <- "rejected" }
  list(result = data.frame(variable = names(x), hits, runs = n, importance = apply(H[, seq_len(p), drop = FALSE], 2, stats::median, na.rm = TRUE), decision = st, row.names = NULL), history = H[!is.na(H[, p + 1]), , drop = FALSE]) })

#' Simulated sparse regression
#'
#' @param n,p Number of observations and variables.
#' @param s Number of nonzero coefficients or a vector of coefficients.
#' @param rho Correlation.
#' @param design `"ar1"` (`rho^|i-j|`), `"block"` (blocks of the size `block` with the correlation `rho`) or `"equal"`.
#' @param block Size of the blocks.
#' @param snr Ratio of the variances of the signal and of the noise.
#' @param spread Distribute the nonzero coefficients evenly over the variables? Otherwise the first variables are used.
#' @param seed Random seed.
#' @return List with `x`, `y`, `beta`, the noise standard deviation `sigma`, the correlation matrix `Sigma` and the positions `support`.
#' @examples
#' d <- sim_sparse(100, 50, 5, seed = 1); d$support
#' @export
sim_sparse <- function(n = 100, p = 50, s = 5, rho = 0, design = c("ar1", "block", "equal"), block = 5, snr = 3, spread = FALSE, seed = NULL) .with_seed(seed, { design <- match.arg(design); b <- if (length(s) == 1) rep(c(1, -1), length.out = s) else s; q <- length(b); S <- switch(design, ar1 = rho^abs(outer(seq_len(p), seq_len(p), "-")), block = { g <- (seq_len(p) - 1) %/% block; ifelse(outer(g, g, "=="), rho, 0) }, equal = matrix(rho, p, p)); diag(S) <- 1; j <- if (spread) round(seq(1, p, length.out = q + 1))[seq_len(q)] else seq_len(q); beta <- numeric(p); beta[j] <- b; X <- matrix(rnorm(n * p), n) %*% chol(S); colnames(X) <- paste0("x", seq_len(p)); sg <- sqrt(sum(beta * (S %*% beta)) / snr); if (sg == 0) sg <- 1; list(x = X, y = drop(X %*% beta) + rnorm(n, sd = sg), beta = beta, sigma = sg, Sigma = S, support = j) })
