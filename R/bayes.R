#' Bayes decisions
#'
#' Chooses for every row of `prob` the action with the smallest posterior expected loss.
#'
#' @param prob Matrix of class probabilities (one column per class) or, for two
#'   classes, the vector of probabilities of the second class.
#' @param loss Matrix with one row per action and one column per class. The
#'   default is the 0-1 loss.
#' @param reject Optional loss of an additional action "reject".
#' @return Data frame with the `action`, its expected loss `risk` and one column
#'   `risk.*` per action.
#' @examples
#' L <- rbind(treat = c(1, 0), wait = c(0, 9))       # columns: no event, event
#' bayes_decision(c(0.05, 0.2), L)
#' @export
bayes_decision <- function(prob, loss = NULL, reject = NULL) {
  if (!is.matrix(prob)) prob <- cbind("0" = 1 - prob, "1" = prob)
  if (anyNA(prob) || any(prob < -1e-8) || any(abs(rowSums(prob) - 1) > 1e-6)) stop("the rows of 'prob' must be probabilities that sum to one")
  if (is.null(colnames(prob))) colnames(prob) <- seq_len(ncol(prob))
  if (is.null(loss)) { loss <- 1 - diag(ncol(prob)); rownames(loss) <- colnames(prob) }
  if (ncol(loss) != ncol(prob)) stop("'loss' needs one column per class")
  if (is.null(rownames(loss))) rownames(loss) <- paste0("a", seq_len(nrow(loss)))
  if (!is.null(reject)) loss <- rbind(loss, reject = reject)
  R <- prob %*% t(loss); a <- max.col(-R, "first"); colnames(R) <- paste0("risk.", rownames(loss))
  data.frame(action = factor(rownames(loss)[a], rownames(loss)), risk = R[cbind(seq_len(nrow(R)), a)], R, row.names = NULL)
}

#' Density of the multivariate normal distribution
#'
#' @param x Matrix with one row per point, or a vector.
#' @param mean Mean vector.
#' @param sigma Covariance matrix.
#' @param log Return the logarithm?
#' @return Vector of densities.
#' @examples
#' dmvn(c(0, 0), c(0, 0), diag(2)); 1 / (2 * pi)
#' @export
dmvn <- function(x, mean, sigma, log = FALSE) {
  x <- if (is.matrix(x) || is.data.frame(x)) as.matrix(x) else matrix(x, ncol = length(mean)); sigma <- as.matrix(sigma); if (length(mean) != ncol(x) || !all(dim(sigma) == ncol(x))) stop("the dimensions of 'x', 'mean' and 'sigma' do not agree"); R <- chol(sigma)
  l <- -colSums(backsolve(R, t(x) - mean, transpose = TRUE)^2) / 2 - sum(log(diag(R))) - ncol(x) * log(2 * pi) / 2; if (log) l else exp(l)
}

.lse <- function(L) { m <- L[cbind(seq_len(nrow(L)), max.col(L, "first"))]; m[!is.finite(m)] <- 0; m + log(rowSums(exp(L - m))) }

.nb_frame <- function(tt, data) { mf <- model.frame(tt, data, na.action = stats::na.pass); as.list(mf[.used(tt)]) }
.used <- function(tt) unname(rowSums(attr(tt, "factors")) > 0)     # variables that are in some term (not those removed by '-')

#' Naive Bayes classifier
#'
#' Factors, characters, logical values and numeric variables with the values 0
#' and 1 get a categorical distribution, the other numeric variables the chosen
#' continuous distribution. Missing values and unknown levels are left out of the product.
#'
#' The continuous distributions are `"gaussian"` (maximum likelihood estimates),
#' `"kernel"` (Gaussian kernel density estimate with the bandwidth
#' [stats::bw.nrd0()] in every class) and `"student"` (posterior predictive
#' distribution of the normal model with the prior 1 / variance).
#'
#' `nb_update()` adds new observations with the updating formulas of the
#' sufficient statistics, without access to the old data.
#'
#' @param formula,data Model formula and data frame.
#' @param smoothing Dirichlet parameter added to every count.
#' @param numeric Distribution of the continuous variables.
#' @param pooled Use the same variance in all classes (Gaussian)?
#' @param prior Optional class probabilities, in the order of the levels.
#' @param weights Optional named vector of exponents of the variables.
#' @param object A fitted classifier.
#' @param newdata Data frame.
#' @param type `"class"`, `"prob"`, `"score"` (log prior plus log likelihood of
#'   every class) or `"terms"`: for two classes the matrix of log likelihood
#'   ratios of the variables (second against first class), otherwise a list of
#'   log likelihoods by class.
#' @param ... Not used.
#' @return An object of class `omniml_nb` with the `prior`, the class sizes `n` and
#'   the list `features`.
#' @examples
#' f <- naive_bayes(Species ~ ., iris)
#' table(predict(f, iris), iris$Species)
#' g <- nb_update(naive_bayes(Species ~ ., iris[seq(1, 150, 2), ]), iris[seq(2, 150, 2), ])
#' all.equal(predict(f, iris, "score"), predict(g, iris, "score"))
#' @export
naive_bayes <- function(formula, data, smoothing = 1, numeric = c("gaussian", "kernel", "student"), pooled = FALSE, prior = NULL, weights = NULL) {
  numeric <- match.arg(numeric); mf <- model.frame(formula, data, na.action = stats::na.pass); tt <- terms(mf); y0 <- model.response(mf); if (anyNA(y0)) stop("missing values in the outcome")
  y <- .classes(y0); lev <- levels(y); K <- length(lev); if (K < 2) stop("at least two classes are required"); if (smoothing < 0) stop("'smoothing' must be non-negative")
  X <- .nb_frame(delete.response(tt), data); nk <- as.vector(table(y)); if (!is.null(prior) && (length(prior) != K || abs(sum(prior) - 1) > 1e-8 || any(prior < 0))) stop("'prior' must be a probability vector with one element per class")
  F <- lapply(X, function(x) {
    if (is.numeric(x) && !all(x %in% c(0, 1, NA))) { o <- !is.na(x)
      if (any(tabulate(y[o], K) < 2)) stop("every class needs at least two values of each continuous variable")
      n <- tabulate(y[o], K); m <- as.vector(rowsum(x[o], y[o])) / n; list(kind = "numeric", n = n, mean = m, ss = as.vector(rowsum((x[o] - m[y[o]])^2, y[o])), x = if (numeric == "kernel") split(x[o], y[o]))
    } else { l <- if (is.factor(x)) levels(x) else if (is.numeric(x)) c("0", "1") else if (is.logical(x)) c("FALSE", "TRUE") else sort(unique(as.character(x)))
      N <- table(factor(as.character(x), l), y); list(kind = "categorical", levels = l, counts = matrix(N, length(l), K, dimnames = list(l, lev))) } })
  w <- rep(1, length(F)); names(w) <- names(F); if (!is.null(weights)) { if (is.null(names(weights))) names(weights) <- names(F); w[names(weights)] <- weights }
  structure(list(levels = lev, n = nk, prior = prior, features = F, numeric = numeric, pooled = pooled, smoothing = smoothing, weights = w, terms = delete.response(tt), formula = formula), class = "omniml_nb")
}

.nb_prior <- function(o) if (is.null(o$prior)) o$n / sum(o$n) else o$prior

.nb_feature <- function(f, x, o) { K <- length(o$levels); L <- matrix(0, length(x), K)
  if (f$kind == "categorical") { P <- log(sweep(f$counts + o$smoothing, 2, colSums(f$counts) + o$smoothing * nrow(f$counts), "/")); i <- match(as.character(x), f$levels); k <- !is.na(i); L[k, ] <- P[i[k], , drop = FALSE]; return(L) }
  k <- !is.na(x); v <- if (o$pooled) rep(sum(f$ss) / sum(f$n), K) else f$ss / f$n; v <- pmax(v, 1e-10 * max(sum(f$ss) / sum(f$n), 1e-300)); z <- as.numeric(x[k])
  for (j in seq_len(K)) L[k, j] <- switch(o$numeric, gaussian = stats::dnorm(z, f$mean[j], sqrt(v[j]), log = TRUE),
    student = { s <- sqrt(f$ss[j] / (f$n[j] - 1) * (1 + 1 / f$n[j])); stats::dt((z - f$mean[j]) / s, f$n[j] - 1, log = TRUE) - log(s) },
    kernel = { h <- stats::bw.nrd0(f$x[[j]]); .lse(-outer(z, f$x[[j]], "-")^2 / (2 * h^2)) - log(f$n[j] * h * sqrt(2 * pi)) })
  L }

#' @rdname naive_bayes
#' @export
predict.omniml_nb <- function(object, newdata, type = c("class", "prob", "score", "terms"), ...) {
  type <- match.arg(type); X <- .nb_frame(object$terms, newdata); T <- Map(function(f, x, w) w * .nb_feature(f, x, object), object$features, X, object$weights)
  if (type == "terms") return(if (length(object$levels) == 2) do.call(cbind, lapply(T, function(m) m[, 2] - m[, 1])) else
    setNames(lapply(seq_along(object$levels), function(k) do.call(cbind, lapply(T, function(m) m[, k]))), object$levels))
  S <- Reduce(`+`, T, matrix(log(.nb_prior(object)), nrow(newdata), length(object$levels), byrow = TRUE)); colnames(S) <- object$levels
  switch(type, score = S, prob = exp(S - .lse(S)), class = factor(object$levels[max.col(S, "first")], object$levels))
}

#' @rdname naive_bayes
#' @export
nb_update <- function(object, newdata) {
  if (object$numeric == "kernel") stop("the kernel density estimate needs all data"); g <- naive_bayes_stats(object, newdata); K <- length(object$levels)
  object$n <- object$n + g$n
  object$features <- Map(function(a, b) { if (a$kind == "categorical") { a$counts <- a$counts + b$counts; return(a) }
    n <- a$n + b$n; d <- b$mean - a$mean; d[b$n == 0] <- 0; a$ss <- a$ss + b$ss + d^2 * a$n * b$n / n; a$mean <- a$mean + d * b$n / n; a$n <- n; a }, object$features, g$features)
  object
}

naive_bayes_stats <- function(o, data) { y <- factor(as.character(.outcome(o$formula, data)), o$levels); if (anyNA(y)) stop("unknown class in the new data"); X <- .nb_frame(o$terms, data); K <- length(o$levels)
  list(n = tabulate(y, K), features = Map(function(f, x) { if (f$kind == "categorical") return(list(counts = matrix(table(factor(as.character(x), f$levels), y), length(f$levels), K)))
    k <- !is.na(x); g <- split(x[k], y[k]); n <- lengths(g); m <- vapply(g, function(v) if (length(v)) mean(v) else 0, 0); list(n = as.vector(n), mean = unname(m), ss = unname(vapply(g, function(v) if (length(v)) sum((v - mean(v))^2) else 0, 0))) }, o$features, X)) }

#' @export
print.omniml_nb <- function(x, digits = 3, ...) { cat("Naive Bayes classifier: ", length(x$levels), " classes, ", length(x$features), " variables (", sum(vapply(x$features, function(f) f$kind == "numeric", NA)), " ", x$numeric, ")\n", sep = "")
  cat("  prior:", paste(x$levels, "=", round(.nb_prior(x), digits), collapse = ", "), "\n"); invisible(x) }

#' Multinomial naive Bayes classifier for counts
#'
#' @param x Matrix of counts, one row per document and one column per word.
#' @param y Classes.
#' @param smoothing Dirichlet parameter added to every count.
#' @param prior Optional class probabilities.
#' @param object A fitted classifier.
#' @param newdata Matrix of counts with the same columns.
#' @param type `"class"`, `"prob"` or `"score"`.
#' @param ... Not used.
#' @return A list with the matrix `theta` of the word probabilities by class.
#' @examples
#' d <- sim_notes(300, seed = 1)
#' f <- multinomial_nb(d$x, d$y)
#' mean(predict(f, d$x) == d$y)
#' @export
multinomial_nb <- function(x, y, smoothing = 1, prior = NULL) {
  x <- as.matrix(x); y <- .classes(y); if (any(x < 0)) stop("counts must be non-negative"); if (nrow(x) != length(y)) stop("'x' and 'y' do not match")
  N <- t(rowsum(x, y)) + smoothing; structure(list(levels = levels(y), theta = sweep(N, 2, colSums(N), "/"), prior = if (is.null(prior)) as.vector(table(y)) / length(y) else prior), class = "omniml_mnb")
}

#' @rdname multinomial_nb
#' @export
predict.omniml_mnb <- function(object, newdata, type = c("class", "prob", "score"), ...) { type <- match.arg(type); x <- as.matrix(newdata); L <- log(object$theta); S <- x %*% ifelse(is.finite(L), L, -1e300)
  S <- sweep(S, 2, log(object$prior), "+"); dimnames(S) <- list(NULL, object$levels); switch(type, score = S, prob = exp(S - .lse(S)), class = factor(object$levels[max.col(S, "first")], object$levels)) }

#' Discretise numeric variables
#'
#' `discretize()` learns cut points at equal-frequency quantiles and returns a
#' function that applies them; `step_discretize()` is the corresponding step of
#' [ml_pipeline()].
#'
#' @param data Data frame.
#' @param bins Number of intervals.
#' @param vars Names of the variables; default: all numeric variables with more than two values.
#' @return `discretize()`: a function of a data frame with the attribute `cuts`; `step_discretize()`: a step.
#' @examples
#' f <- discretize(iris, 3); head(f(iris))
#' @export
discretize <- function(data, bins = 4, vars = NULL) {
  if (is.null(vars)) vars <- names(data)[vapply(data, function(x) is.numeric(x) && length(unique(x)) > 2, NA)]
  cuts <- lapply(data[vars], function(x) unique(quantile(x, seq_len(bins - 1) / bins, na.rm = TRUE, names = FALSE, type = 7)))
  structure(function(newdata) { for (v in vars) newdata[[v]] <- cut(newdata[[v]], c(-Inf, cuts[[v]], Inf)); newdata }, cuts = cuts)
}

#' @rdname discretize
#' @export
step_discretize <- function(bins = 4) ml_step(paste0("discretize", bins), function(data, outcome) { v <- setdiff(names(data), outcome); discretize(data[v], bins) },
  function(params, data) { v <- names(attr(params, "cuts")); data[v] <- params(data[v]); data })

#' Tree-augmented naive Bayes and averaged one-dependence estimators
#'
#' `tan_classifier()` finds the maximum weight spanning tree of the conditional
#' mutual information of the variables given the class and returns a Bayesian
#' network (see [bn_fit()]) in which every variable has the class and at most one
#' other variable as parents. `aode()` averages the models in which one variable
#' is a parent of all others. All variables must be categorical, see [discretize()].
#'
#' @param formula,data Model formula and data frame.
#' @param smoothing Dirichlet parameter added to every count.
#' @param root Root of the tree (name or number).
#' @param min_count A variable is used as common parent only if its value was observed at least
#'   this often.
#' @param x,y,z Categorical vectors.
#' @param object A fitted classifier.
#' @param newdata Data frame.
#' @param type `"class"` or `"prob"`.
#' @param ... Not used.
#' @return `tan_classifier()`: an object of class `omniml_bn` with the matrix
#'   `cmi`; `cond_mutual_info()`: the information in nats.
#' @examples
#' d <- bn_sample(bn_clinic(), 1000, seed = 1)
#' f <- tan_classifier(stroke ~ ., d)
#' plot(f$dag)
#' g <- aode(stroke ~ ., d); head(predict(g, d, "prob"))
#' @export
tan_classifier <- function(formula, data, smoothing = 1, root = 1) {
  d <- .disc_data(formula, data); X <- d$X; p <- length(X); v <- names(X); M <- matrix(0, p, p, dimnames = list(v, v))
  for (i in seq_len(p - 1)) for (j in (i + 1):p) M[i, j] <- M[j, i] <- cond_mutual_info(X[[i]], X[[j]], d$y)
  if (is.character(root)) root <- match(root, v); A <- matrix(0L, p + 1, p + 1, dimnames = rep(list(c(d$name, v)), 2)); A[1, -1] <- 1L; inn <- root
  while (length(inn) < p) { S <- M[inn, -inn, drop = FALSE]; k <- arrayInd(which.max(S), dim(S)); a <- inn[k[1]]; b <- seq_len(p)[-inn][k[2]]; A[a + 1, b + 1] <- 1L; inn <- c(inn, b) }     # Prim's algorithm
  f <- bn_fit(.dag(A), d$frame, smoothing = smoothing); f$target <- d$name; f$cmi <- M; f
}

.disc_data <- function(formula, data) { mf <- model.frame(formula, data, na.action = stats::na.pass); y <- .classes(model.response(mf)); X <- as.list(mf[.used(terms(mf))])
  X <- lapply(X, function(x) { if (is.numeric(x) && !all(x %in% c(0, 1, NA))) stop("numeric variables must be discretised, see discretize()"); if (is.factor(x)) x else factor(x) })
  nm <- paste(deparse(formula[[2]]), collapse = ""); f <- data.frame(c(setNames(list(y), nm), X), check.names = FALSE); list(y = y, X = X, name = nm, frame = f) }

#' @rdname tan_classifier
#' @export
cond_mutual_info <- function(x, y, z = NULL) { z <- if (is.null(z)) factor(rep(1, length(x))) else factor(z); N <- table(factor(x), factor(y), z); n <- sum(N); if (n == 0) return(0)
  a <- apply(N, c(1, 3), sum); b <- apply(N, c(2, 3), sum); s <- 0
  for (k in seq_len(dim(N)[3])) { M <- matrix(N[, , k], dim(N)[1]); E <- outer(a[, k], b[, k]) / max(sum(M), 1); i <- M > 0; s <- s + sum(M[i] * log(M[i] / E[i])) }
  s / n }

#' @rdname tan_classifier
#' @export
aode <- function(formula, data, smoothing = 1, min_count = 1) { d <- .disc_data(formula, data); structure(list(X = lapply(d$X, as.integer), lev = lapply(d$X, levels), y = as.integer(d$y), levels = levels(d$y), smoothing = smoothing, min_count = min_count), class = "omniml_aode") }

#' @rdname tan_classifier
#' @export
predict.omniml_aode <- function(object, newdata, type = c("class", "prob"), ...) {
  type <- match.arg(type); o <- object; a <- o$smoothing; K <- length(o$levels); n <- length(o$y); p <- length(o$X); m <- nrow(newdata); r <- lengths(o$lev); v <- names(o$X)
  Z <- lapply(v, function(j) match(as.character(newdata[[j]]), o$lev[[j]])); if (anyNA(unlist(Z))) stop("missing values or unknown levels in the new data")
  S <- array(-Inf, c(m, K, p)); ok <- matrix(FALSE, m, p)
  for (s in seq_len(p)) { g <- o$y + K * (o$X[[s]] - 1); N <- tabulate(g, K * r[s]); ok[, s] <- (rowSums(matrix(N, r[s], K, byrow = TRUE)))[Z[[s]]] >= o$min_count
    L <- matrix(log((N + a) / (n + a * K * r[s])), K)[, Z[[s]], drop = FALSE]
    for (j in seq_len(p)[-s]) { T <- matrix(tabulate(g + K * r[s] * (o$X[[j]] - 1), K * r[s] * r[j]), K * r[s]); P <- log((T + a) / (N + a * r[j])); for (k in seq_len(K)) L[k, ] <- L[k, ] + P[cbind(k + K * (Z[[s]] - 1), Z[[j]])] }
    S[, , s] <- t(L) }
  ok[rowSums(ok) == 0, ] <- TRUE; for (s in seq_len(p)) S[!ok[, s], , s] <- -Inf
  J <- vapply(seq_len(K), function(k) .lse(matrix(S[, k, ], m)), numeric(m)); J <- matrix(J, m, dimnames = list(NULL, o$levels)); P <- exp(J - .lse(J))
  if (type == "prob") P else factor(o$levels[max.col(P, "first")], o$levels)
}

#' Learners based on Bayes' theorem
#'
#' @param smoothing,numeric,pooled,prior,weights See [naive_bayes()].
#' @param select `"none"` or `"forward"`: forward selection of the variables by
#'   the log-likelihood loss in an internal cross-validation.
#' @param folds,seed Folds and seed of the internal cross-validation.
#' @param bins Number of intervals into which numeric variables are cut.
#' @param components Number of Gaussian components of every class.
#' @param cov Covariance structure, see [gmm()].
#' @return A learner.
#' @examples
#' d <- sim_patients(400, noise = 5, seed = 1)
#' cv_evaluate(learner_nb(), event5y ~ ., d, rs_cv(d, 5, seed = 1), c("logloss", "auc"))
#' @export
learner_nb <- function(smoothing = 1, numeric = "gaussian", pooled = FALSE, prior = NULL, weights = NULL, select = c("none", "forward"), folds = 5, seed = 1) { select <- match.arg(select)
  nb <- function(f, d) naive_bayes(f, d, smoothing, numeric, pooled, prior, weights)
  ml_learner("naive Bayes", function(formula, data) { if (select == "forward") formula <- .nb_forward(nb, formula, data, folds, seed); list(model = nb(formula, data)) },
    function(object, newdata) .class_prob(predict(object$model, newdata, "prob"), object$model$levels), params = c(if (numeric != "gaussian") list(numeric = numeric), if (smoothing != 1) list(smoothing = smoothing), if (select != "none") list(select = select))) }

.nb_forward <- function(nb, formula, data, folds, seed) {
  y <- .classes(.outcome(formula, data)); v <- attr(terms(formula, data = data), "term.labels"); g <- .with_seed(seed, { g <- integer(length(y)); for (l in levels(y)) g[y == l] <- .resample_vec(rep_len(seq_len(folds), sum(y == l))); g })
  K <- nlevels(y); T <- array(0, c(length(y), K, length(v))); P0 <- matrix(0, length(y), K)                      # out-of-fold log likelihoods of the single variables
  for (k in seq_len(folds)) { m <- nb(formula, data[g != k, , drop = FALSE]); X <- .nb_frame(m$terms, data[g == k, , drop = FALSE]); P0[g == k, ] <- rep(log(.nb_prior(m)), each = sum(g == k)); for (j in seq_along(v)) T[g == k, , j] <- .nb_feature(m$features[[j]], X[[j]], m) }
  loss <- function(S) { L <- S - .lse(S); -mean(L[cbind(seq_along(y), as.integer(y))]) }; S <- P0; best <- loss(S); inn <- integer(0)
  repeat { out <- setdiff(seq_along(v), inn); if (!length(out)) break; l <- vapply(out, function(j) loss(S + T[, , j]), 0); if (min(l) >= best) break; j <- out[which.min(l)]; best <- min(l); inn <- c(inn, j); S <- S + T[, , j] }
  if (!length(inn)) inn <- which.min(vapply(seq_along(v), function(j) loss(P0 + T[, , j]), 0))
  f <- reformulate(v[inn], formula[[2]]); environment(f) <- environment(formula); f }

.disc_learner <- function(name, fit, bins, params) ml_learner(name, function(formula, data) { v <- all.vars(delete.response(terms(formula, data = data))); v <- v[vapply(data[v], function(x) is.numeric(x) && length(unique(x)) > 2, NA)]
    cut <- discretize(data, bins, v); m <- fit(formula, cut(data)); list(model = m, cut = cut, levels = levels(.classes(.outcome(formula, data)))) },
  function(object, newdata) .class_prob(predict(object$model, object$cut(newdata), type = "prob"), object$levels), params = params)

#' @rdname learner_nb
#' @export
learner_tan <- function(smoothing = 1, bins = 4) .disc_learner("tree-augmented naive Bayes", function(f, d) tan_classifier(f, d, smoothing), bins, list(bins = bins, smoothing = smoothing))

#' @rdname learner_nb
#' @export
learner_aode <- function(smoothing = 1, bins = 4) .disc_learner("averaged one-dependence estimators", function(f, d) aode(f, d, smoothing), bins, list(bins = bins, smoothing = smoothing))

#' @rdname learner_nb
#' @export
learner_mda <- function(components = 2, cov = "full", seed = 1) ml_learner("mixture discriminant analysis", function(formula, data) list(model = mixture_da(formula, data, components, cov, seed = seed)),
  function(object, newdata) .class_prob(predict(object$model, newdata, "prob"), object$model$levels), params = list(components = components, cov = cov))

#' Simulated word counts of short clinical notes
#'
#' @param n Number of notes.
#' @param length Mean number of words.
#' @param seed Random seed.
#' @return List with the matrix of counts `x` (30 words), the class `y`
#'   ("cardiac", "infection", "stroke") and the true word probabilities `theta`.
#' @examples
#' d <- sim_notes(5, seed = 1); d$x[, 1:6]; d$y
#' @export
sim_notes <- function(n = 300, length = 25, seed = NULL) .with_seed(seed, {
  w <- c("patient", "admitted", "history", "blood", "pressure", "treated", "ward", "days", "discharged", "stable", "family", "review", "chest", "angina", "troponin", "stent", "dyspnea", "murmur", "fever", "culture", "antibiotic", "cough",
         "sputum", "sepsis", "weakness", "speech", "infarct", "gait", "aphasia", "thrombolysis")
  T <- matrix(0.3, 30, 3, dimnames = list(w, c("cardiac", "infection", "stroke"))); T[1:12, ] <- 2; for (k in 1:3) T[12 + (k - 1) * 6 + 1:6, k] <- c(1.8, 1.4, 1.2, 1, 0.8, 0.6); T <- sweep(T, 2, colSums(T), "/")
  y <- sample.int(3, n, TRUE, c(0.4, 0.35, 0.25)); N <- pmax(stats::rpois(n, length), 3); x <- t(vapply(seq_len(n), function(i) stats::rmultinom(1, N[i], T[, y[i]])[, 1], integer(30))); colnames(x) <- w
  list(x = x, y = factor(colnames(T)[y], colnames(T)), theta = T) })
