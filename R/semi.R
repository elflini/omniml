# ---- semi-supervised data --------------------------------------------------------------

# rows with a missing outcome are unlabelled
.semi_xy <- function(formula, data, standardize = FALSE) {
  mf <- stats::model.frame(formula, data, na.action = stats::na.pass); y <- stats::model.response(mf); tt <- stats::delete.response(stats::terms(mf))
  X <- stats::model.matrix(tt, mf); X <- X[, colnames(X) != "(Intercept)", drop = FALSE]; if (nrow(X) != nrow(mf) || anyNA(X)) stop("missing predictor values are not allowed")
  l <- which(!is.na(y)); if (!length(l)) stop("there are no labelled observations"); f <- .classes(y[l]); if (nlevels(f) < 2) stop("at least two classes are needed")
  ctr <- if (standardize) colMeans(X) else numeric(ncol(X)); scl <- if (standardize) apply(X, 2, stats::sd) else rep(1, ncol(X)); scl[scl == 0] <- 1
  list(X = sweep(sweep(X, 2, ctr), 2, scl, "/"), y = f, l = l, u = which(is.na(y)), levels = levels(f), center = ctr, scale = scl, terms = tt, xlev = stats::.getXlevels(tt, mf))
}
.semi_out <- function(P, lev, type) { dimnames(P) <- list(NULL, lev); if (type == "prob") P else factor(lev[max.col(P, "first")], lev) }
.prob_mat <- function(fit, newdata, lev) {        # class probabilities of any learner as a matrix
  p <- predict(fit, newdata); if (is.matrix(p)) { if (is.null(colnames(p))) return(p); return(p[, match(lev, colnames(p)), drop = FALSE]) }
  if (!is.numeric(p)) return(outer(as.character(p), lev, "==") * 1); if (length(lev) != 2) stop("the learner has no class probabilities"); cbind(1 - p, p, deparse.level = 0)
}
.response_name <- function(formula) { if (!is.name(formula[[2]])) stop("the outcome must be a variable of 'data'"); as.character(formula[[2]]) }

#' Semi-supervised multinomial naive Bayes classifier
#'
#' EM algorithm for documents with and without labels. The unlabelled documents enter the log-likelihood with the factor `weight`.
#'
#' @param x Matrix of counts (documents in rows).
#' @param y Classes; `NA` for unlabelled documents.
#' @param weight Weight of the unlabelled documents, between 0 and 1.
#' @param smoothing Parameter added to every count.
#' @param maxit,tol Largest number of iterations and tolerance.
#' @return Object of class `omniml_mnb` (see [multinomial_nb()]) with the penalised log-likelihood in `history`.
#' @examples
#' set.seed(1); th <- rbind(c(4, 2, 1, 1), c(1, 1, 2, 4)) / 8; z <- rep(1:2, each = 50)
#' x <- t(sapply(z, function(k) rmultinom(1, 8, th[k, ]))); y <- z; y[-c(1:3, 51:53)] <- NA
#' mean(predict(semi_nb(x, factor(y)), x) == z)
#' @export
semi_nb <- function(x, y, weight = 1, smoothing = 1, maxit = 200, tol = 1e-8) {
  x <- as.matrix(x); if (nrow(x) != length(y)) stop("'x' and 'y' do not match"); if (weight < 0 || weight > 1) stop("'weight' must be between 0 and 1"); if (smoothing <= 0) stop("'smoothing' must be positive")
  l <- !is.na(y); f <- .classes(y[l]); lev <- levels(f); K <- length(lev); Y <- outer(as.character(f), lev, "==") * 1; xl <- x[l, , drop = FALSE]; xu <- x[!l, , drop = FALSE]; h <- numeric(0)
  M <- function(R) { n <- colSums(Y) + if (is.null(R)) 0 else weight * colSums(R); N <- crossprod(xl, Y) + smoothing + if (is.null(R)) 0 else weight * crossprod(xu, R); list(theta = sweep(N, 2, colSums(N), "/"), prior = n / sum(n)) }
  S <- function(z, P) sweep(z %*% log(P$theta), 2, log(P$prior), "+"); P <- M(NULL)
  for (t in seq_len(maxit)) { Su <- S(xu, P); e <- if (nrow(xu)) .lse(Su) else 0; h <- c(h, sum(Y * S(xl, P)) + weight * sum(e) + smoothing * sum(log(P$theta)))
    if (!nrow(xu) || weight == 0 || (t > 1 && h[t] - h[t - 1] < tol * (1 + abs(h[t])))) break; P <- M(exp(Su - e)) }
  structure(list(levels = lev, theta = P$theta, prior = P$prior, history = h), class = "omniml_mnb")
}

#' Class proportions of an unlabelled sample
#'
#' EM algorithm for the class proportions of a population with the same class-conditional distributions as the training population (prior shift).
#'
#' @param p Matrix of class probabilities of the unlabelled observations from a model for the training population, or the probability of the second class.
#' @param prior Class proportions of the training population.
#' @param maxit,tol Largest number of iterations and tolerance.
#' @return List with the estimated `prior` and the adjusted probabilities `prob`.
#' @examples
#' set.seed(1); z <- rbinom(5000, 1, 0.1); x <- rnorm(5000, 2 * z)
#' estimate_prior(plogis(2 * x - 2), c(0.5, 0.5))$prior
#' @export
estimate_prior <- function(p, prior, maxit = 1000, tol = 1e-8) {
  P <- unname(if (is.matrix(p)) p else cbind(1 - p, p)); if (length(prior) != ncol(P)) stop("'prior' needs one value per class"); W <- sweep(P, 2, prior, "/"); q <- prior
  for (t in seq_len(maxit)) { R <- sweep(W, 2, q, "*"); R <- R / rowSums(R); n <- colMeans(R); d <- max(abs(n - q)); q <- n; if (d < tol) break }
  R <- sweep(W, 2, q, "*"); list(prior = unname(q), prob = R / rowSums(R))
}

# ---- pseudo-labels ----------------------------------------------------------------------

#' Self-training
#'
#' The learner predicts the unlabelled observations (missing outcome); confident predictions are added to the training data and the learner is refitted.
#'
#' @param learner Learner with class probabilities.
#' @param formula,data Model formula and data; observations with a missing outcome are unlabelled.
#' @param threshold Smallest probability for a pseudo-label: one value or a named vector with one value per class.
#' @param per_class Largest number of pseudo-labels per class and iteration.
#' @param maxit Largest number of iterations.
#' @param revise Reconsider all pseudo-labels in every iteration? Otherwise they are kept.
#' @param keep Optional function of a data frame that returns `FALSE` for observations that must not receive a pseudo-label.
#' @return Object of class `omniml_selftrain` with the final `model`, the data frame `added` (row, iteration, pseudo-label and confidence) and the number of pseudo-labels per iteration in `history`.
#' @examples
#' d <- sim_moons(200, seed = 1); u <- d; u$y[-c(1:10)] <- NA
#' f <- self_train(learner_knn(5), y ~ ., u, threshold = 0.9); f
#' mean(predict(f, d) == d$y)
#' @export
self_train <- function(learner, formula, data, threshold = 0.9, per_class = Inf, maxit = 20, revise = FALSE, keep = NULL) {
  nm <- .response_name(formula); lab <- !is.na(data[[nm]]); f <- .classes(data[[nm]][lab]); lev <- levels(f); y <- rep(NA_character_, nrow(data)); y[lab] <- as.character(f); D <- data
  thr <- if (is.null(names(threshold))) rep_len(threshold, length(lev)) else threshold[lev]; if (anyNA(thr)) stop("'threshold' needs one value per class"); ok <- if (is.null(keep)) rep(TRUE, nrow(data)) else rep_len(as.logical(keep(data)), nrow(data)); add <- NULL; h <- integer(0)
  refit <- function() { i <- !is.na(y); D[[nm]] <- factor(y, lev); ml_fit(learner, formula, D[i, , drop = FALSE]) }; m <- refit()
  for (t in seq_len(maxit)) { c0 <- which(!lab & ok & (revise | is.na(y))); if (!length(c0)) break; P <- .prob_mat(m, data[c0, , drop = FALSE], lev); k <- max.col(P, "first"); p <- P[cbind(seq_along(k), k)]; s <- which(p >= thr[k])
    if (is.finite(per_class)) s <- unlist(lapply(split(s, k[s]), function(i) i[order(-p[i])][seq_len(min(per_class, length(i)))]), use.names = FALSE)
    old <- y; if (revise) y[!lab] <- NA; y[c0[s]] <- lev[k[s]]; new <- data.frame(row = c0[s], iteration = rep(t, length(s)), label = factor(lev[k[s]], lev), confidence = p[s]); add <- if (revise) new else rbind(add, new); h <- c(h, sum(!is.na(y) & !lab))
    if (identical(old, y)) break; m <- refit() }
  structure(list(model = m, added = add, history = h, levels = lev, n_labelled = sum(lab), n_unlabelled = sum(!lab)), class = "omniml_selftrain")
}

#' @rdname self_train
#' @param object Fitted object.
#' @param newdata Data frame.
#' @param type `"class"` or `"prob"`.
#' @param ... Not used.
#' @export
predict.omniml_selftrain <- function(object, newdata, type = c("class", "prob"), ...) .semi_out(.prob_mat(object$model, newdata, object$levels), object$levels, match.arg(type))

#' @export
print.omniml_selftrain <- function(x, ...) { cat("Self-training: ", x$n_labelled, " labels, ", x$n_unlabelled, " unlabelled observations, ", NROW(x$added), " pseudo-labels after ", length(x$history), " iterations\n", sep = ""); invisible(x) }

#' Co-training and tri-training
#'
#' `co_train()` fits one classifier per view. In every iteration each classifier labels the observations about which it is most confident for the training set of the other one.
#' `tri_train()` starts from three bootstrap samples; an observation enters the training set of one classifier when the two others agree and their estimated joint error decreases.
#'
#' @param learner Learner, for `co_train()` optionally a list of two learners.
#' @param formula Model formula; for `co_train()` a list of two formulas with the same outcome.
#' @param data Data frame; observations with a missing outcome are unlabelled.
#' @param per_class Number of pseudo-labels per class, view and iteration.
#' @param maxit Largest number of iterations.
#' @param seed Random seed.
#' @param object Fitted object.
#' @param newdata Data frame.
#' @param type `"class"`, `"prob"` (average of the classifiers) or, for co-training, `"views"` (list of probabilities).
#' @param ... Not used.
#' @return Object of class `omniml_cotrain` with the `models`, the pseudo-labels `added` and the `history` (iteration, number of pseudo-labels, agreement of the classifiers on the unlabelled data).
#' @examples
#' d <- sim_views(400, seed = 1); u <- d; u$y[-c(1:12)] <- NA
#' f <- co_train(learner_logistic(), list(y ~ a1 + a2, y ~ b1 + b2), u)
#' mean(predict(f, d) == d$y)
#' g <- tri_train(learner_tree(), y ~ ., u, seed = 1); mean(predict(g, d) == d$y)
#' @export
co_train <- function(learner, formula, data, per_class = 2, maxit = 30) {
  if (!is.list(formula) || length(formula) != 2) stop("'formula' must be a list of two formulas"); if (inherits(learner, "omniml_learner")) learner <- list(learner, learner)
  nm <- .response_name(formula[[1]]); lab <- !is.na(data[[nm]]); f <- .classes(data[[nm]][lab]); lev <- levels(f); y <- matrix(NA_character_, nrow(data), 2); y[lab, ] <- as.character(f); D <- data; add <- NULL; h <- NULL
  fit <- function(v) { D[[nm]] <- factor(y[, v], lev); ml_fit(learner[[v]], formula[[v]], D[!is.na(y[, v]), , drop = FALSE]) }; m <- list(fit(1), fit(2)); pool <- which(!lab); U <- data[pool, , drop = FALSE]
  for (t in seq_len(maxit)) { if (!length(pool)) break; P <- lapply(m, .prob_mat, newdata = U, lev = lev); free <- rowSums(is.na(y[pool, , drop = FALSE])) == 2; h <- rbind(h, data.frame(iteration = t, pseudo = NROW(add), agreement = mean(max.col(P[[1]], "first") == max.col(P[[2]], "first")))); if (!any(free)) break; taken <- integer(0)
    for (v in 1:2) for (k in seq_along(lev)) { p <- P[[v]][, k]; c0 <- which(free & max.col(P[[v]], "first") == k & !(seq_along(pool) %in% taken)); s <- c0[order(-p[c0])][seq_len(min(per_class, length(c0)))]; if (!length(s)) next
      taken <- c(taken, s); y[pool[s], 3 - v] <- lev[k]; add <- rbind(add, data.frame(row = pool[s], iteration = t, from = v, label = factor(lev[k], lev), confidence = p[s])) }
    if (!length(taken)) break; m <- list(fit(1), fit(2)) }
  structure(list(models = m, added = add, history = h, levels = lev), class = "omniml_cotrain")
}

#' @rdname co_train
#' @export
tri_train <- function(learner, formula, data, maxit = 20, seed = NULL) .with_seed(seed, {
  nm <- .response_name(formula); lab <- !is.na(data[[nm]]); f <- .classes(data[[nm]][lab]); lev <- levels(f); L <- data[lab, , drop = FALSE]; L[[nm]] <- f; U <- data[!lab, , drop = FALSE]; n <- nrow(L); hd <- function(m, d) max.col(.prob_mat(m, d, lev), "first"); yl <- as.integer(f)
  m <- lapply(1:3, function(i) { repeat { b <- sample.int(n, n, TRUE); if (length(unique(yl[b])) == length(lev)) break }; ml_fit(learner, formula, L[b, , drop = FALSE]) }); e0 <- rep(0.5, 3); l0 <- rep(0, 3); h <- NULL; add <- vector("list", 3)
  for (t in seq_len(maxit)) { if (!nrow(U)) break; Pu <- lapply(m, hd, d = U); Pl <- lapply(m, hd, d = L); ch <- FALSE; up <- vector("list", 3)
    for (i in 1:3) { o <- setdiff(1:3, i); a <- Pl[[o[1]]] == Pl[[o[2]]]; e <- if (any(a)) mean(Pl[[o[1]]][a] != yl[a]) else 0.5; if (e >= e0[i]) next; s <- which(Pu[[o[1]]] == Pu[[o[2]]]); if (l0[i] == 0) l0[i] <- floor(e / (e0[i] - e) + 1); if (length(s) <= l0[i]) next
      if (e * length(s) >= e0[i] * l0[i]) { if (l0[i] <= e / (e0[i] - e)) next; s <- s[sample.int(length(s), min(length(s), max(ceiling(e0[i] * l0[i] / e - 1), 1)))] }
      d <- U[s, , drop = FALSE]; d[[nm]] <- factor(lev[Pu[[o[1]]][s]], lev); up[[i]] <- list(d = d, e = e, s = s) }
    h <- rbind(h, data.frame(iteration = t, pseudo = sum(vapply(up, function(z) length(z$s), 0L)), agreement = mean(Pu[[1]] == Pu[[2]] & Pu[[2]] == Pu[[3]])))
    for (i in 1:3) if (!is.null(up[[i]])) { m[[i]] <- ml_fit(learner, formula, rbind(L, up[[i]]$d)); e0[i] <- up[[i]]$e; l0[i] <- length(up[[i]]$s); add[[i]] <- up[[i]]$s; ch <- TRUE }
    if (!ch) break }
  structure(list(models = m, added = add, history = h, levels = lev), class = "omniml_cotrain")
})

#' @rdname co_train
#' @export
predict.omniml_cotrain <- function(object, newdata, type = c("class", "prob", "views"), ...) { type <- match.arg(type); P <- lapply(object$models, .prob_mat, newdata = newdata, lev = object$levels)
  if (type == "views") return(lapply(P, .semi_out, lev = object$levels, type = "prob")); .semi_out(Reduce(`+`, P) / length(P), object$levels, type) }

#' Simulated data with two views
#'
#' Two classes and two views with two variables each. Given the class the views are independent for `rho = 0`; otherwise `rho` is the correlation between the errors of the views.
#'
#' @param n Sample size.
#' @param delta Distance between the class means in each view.
#' @param rho Conditional correlation of the views.
#' @param seed Random seed.
#' @return Data frame with the class `y` and the variables `a1`, `a2` (first view), `b1` and `b2` (second view).
#' @examples
#' head(sim_views(10, seed = 1))
#' @export
sim_views <- function(n = 400, delta = 2, rho = 0, seed = NULL) .with_seed(seed, { y <- stats::rbinom(n, 1, 0.5); s <- (2 * y - 1) * delta / 2; e <- matrix(stats::rnorm(4 * n), n); e[, 3] <- rho * e[, 1] + sqrt(1 - rho^2) * e[, 3]; e[, 4] <- rho * e[, 2] + sqrt(1 - rho^2) * e[, 4]
  data.frame(y = factor(y), a1 = s + e[, 1], a2 = e[, 2], b1 = s + e[, 3], b2 = e[, 4]) })

#' Disagreement of a committee
#'
#' @param P List of matrices with class probabilities, one per member.
#' @return Data frame with one row per observation: `js` (entropy of the mean minus mean entropy), `vote_entropy` and `agreement` (share of the most frequent vote).
#' @examples
#' committee_disagreement(list(cbind(0.9, 0.1), cbind(0.2, 0.8)))
#' @export
committee_disagreement <- function(P) { H <- function(p) -rowSums(ifelse(p > 0, p * log(p), 0)); M <- Reduce(`+`, P) / length(P); K <- ncol(M); V <- vapply(P, function(p) max.col(p, "first"), numeric(nrow(M))); V <- matrix(V, nrow(M)); N <- vapply(seq_len(K), function(k) rowMeans(V == k), numeric(nrow(M))); N <- matrix(N, nrow(M))
  data.frame(js = pmax(H(M) - rowMeans(matrix(vapply(P, H, numeric(nrow(M))), nrow(M))), 0), vote_entropy = H(N), agreement = apply(N, 1, max)) }

# ---- low-density separation -------------------------------------------------------------

#' Transductive support vector machine
#'
#' Minimises the hinge loss of the labelled data plus the hinge loss of the unlabelled data over the decision function and the unknown labels, with a fixed proportion of positive labels (Joachims).
#' Starting from the supervised machine, pairs of labels are exchanged whenever this decreases the objective, while the cost of the unlabelled data increases to its final value.
#'
#' @param formula,data Model formula and data; observations with a missing outcome are unlabelled. The outcome has two classes.
#' @param kernel Kernel, see [kernel_spec()].
#' @param cost,cost_u Costs of the labelled and unlabelled observations.
#' @param balance Proportion of the second class among the unlabelled data (default: proportion among the labels).
#' @param gamma,degree,coef0 Kernel parameters.
#' @param standardize Standardise the predictors?
#' @param steps Number of values of the cost of the unlabelled data (doubled in every step).
#' @param maxit Largest number of exchanges per step.
#' @return Object of class `omniml_tsvm` with the labels `labels` of the unlabelled data, the `objective`, the supervised start `start` and the `history` (cost, exchanges, objective).
#' @examples
#' d <- sim_views(120, delta = 3, seed = 1); u <- d; u$y[-(1:6)] <- NA
#' f <- tsvm(y ~ ., u, kernel = "linear"); f$history
#' mean(predict(f, d) == d$y)
#' @export
tsvm <- function(formula, data, kernel = "rbf", cost = 1, cost_u = cost, balance = NULL, gamma = NULL, degree = 2, coef0 = 1, standardize = TRUE, steps = 8, maxit = 500) {
  d <- .semi_xy(formula, data, standardize); if (length(d$levels) != 2) stop("two classes are needed"); if (!length(d$u)) stop("there are no unlabelled observations"); if (cost <= 0 || cost_u <= 0) stop("the costs must be positive")
  o <- c(d$l, d$u); X <- d$X[o, , drop = FALSE]; nl <- length(d$l); nu <- length(d$u); k <- .kernel(kernel, gamma = gamma, degree = degree, coef0 = coef0); K <- k(X, X); yl <- 2 * (d$y == d$levels[2]) - 1; r <- if (is.null(balance)) mean(yl > 0) else balance; np <- min(max(round(r * nu), 1), nu - 1)
  fit <- function(y, C) { n <- length(y); s <- .smo(K[seq_len(n), seq_len(n), drop = FALSE], rep(-1, n), y, C, numeric(n), tol = 1e-4); co <- s$a * y; list(coef = co, b = s$level, f = drop(K[, seq_len(n), drop = FALSE] %*% co) + s$level, norm = sum(co * drop(K[seq_len(n), seq_len(n), drop = FALSE] %*% co))) }
  m <- fit(yl, rep(cost, nl)); start <- m; iu <- nl + seq_len(nu); yu <- rep(-1, nu); yu[order(-m$f[iu])[seq_len(np)]] <- 1; h <- NULL
  for (cu in cost_u / 2^((steps - 1):0)) { sw <- 0; C <- c(rep(cost, nl), rep(cu, nu)); m <- fit(c(yl, yu), C)
    repeat { xi <- pmax(1 - yu * m$f[iu], 0); a <- which(yu > 0); b <- which(yu < 0); i <- a[which.max(xi[a])]; j <- b[which.max(xi[b])]; if (sw >= maxit || xi[i] <= 0 || xi[j] <= 0 || xi[i] + xi[j] <= 2 + 1e-6) break; yu[i] <- -1; yu[j] <- 1; sw <- sw + 1; m <- fit(c(yl, yu), C) }
    ob <- m$norm / 2 + cost * sum(pmax(1 - yl * m$f[seq_len(nl)], 0)) + cu * sum(pmax(1 - yu * m$f[iu], 0)); h <- rbind(h, data.frame(cost_u = cu, exchanges = sw, objective = ob)) }
  structure(list(coef = m$coef, b = m$b, X = X, kernel = k, labels = factor(d$levels[(yu > 0) + 1], d$levels), objective = ob, history = h, start = list(coef = start$coef, b = start$b, X = X[seq_len(nl), , drop = FALSE]), levels = d$levels, center = d$center, scale = d$scale, terms = d$terms, xlev = d$xlev), class = "omniml_tsvm")
}

#' @rdname tsvm
#' @param object Fitted object.
#' @param newdata Data frame.
#' @param type `"class"` or `"score"`.
#' @param supervised Use the supervised machine from which the algorithm started?
#' @param ... Not used.
#' @export
predict.omniml_tsvm <- function(object, newdata, type = c("class", "score"), supervised = FALSE, ...) { type <- match.arg(type); m <- if (supervised) object$start else object; f <- drop(object$kernel(.svm_new(object, newdata), m$X) %*% m$coef) + m$b; if (type == "score") unname(f) else factor(object$levels[(f > 0) + 1], object$levels) }

#' Logistic regression with entropy regularisation
#'
#' Minimises the mean cross-entropy of the labelled data, `lambda` times the mean entropy of the predictions for the unlabelled data and `l2 / 2` times the squared coefficients.
#'
#' @param formula,data Model formula and data; observations with a missing outcome are unlabelled.
#' @param lambda Weight of the entropy.
#' @param l2 Weight of the ridge penalty (without intercept).
#' @param standardize Standardise the predictors?
#' @param steps The weight of the entropy is increased from 0 to `lambda` in this number of steps, each started from the previous solution.
#' @return Object of class `omniml_entropy` with the coefficients `coef` (one column per class except the first) for the standardised predictors and the value of the `objective`.
#' @examples
#' d <- iris; d$Species[-c(1:3, 51:53, 101:103)] <- NA
#' mean(predict(entropy_logistic(Species ~ ., d, lambda = 0.2), iris) == iris$Species)
#' @export
entropy_logistic <- function(formula, data, lambda = 0.1, l2 = 0.01, standardize = TRUE, steps = 5) {
  d <- .semi_xy(formula, data, standardize); K <- length(d$levels); Z <- cbind(1, d$X); p <- ncol(Z); Zl <- Z[d$l, , drop = FALSE]; Zu <- Z[d$u, , drop = FALSE]; Y <- outer(as.integer(d$y), seq_len(K), "==") * 1; nl <- length(d$l); nu <- length(d$u); pen <- rep(c(0, rep(1, p - 1)), K - 1)
  g <- function(b, lam) { B <- matrix(b, p); E <- cbind(0, Zl %*% B); L <- E - .lse(E); v <- -sum(Y * L) / nl + l2 / 2 * sum(pen * b^2); G <- crossprod(Zl, exp(L) - Y)[, -1] / nl
    if (nu && lam > 0) { E <- cbind(0, Zu %*% B); L <- E - .lse(E); P <- exp(L); H <- -rowSums(P * L); v <- v + lam * mean(H); G <- G - lam * crossprod(Zu, P * (L + H))[, -1] / nu }; list(v, c(G) + l2 * pen * b) }
  b <- numeric(p * (K - 1)); for (lam in lambda * seq(0, 1, length.out = steps + 1)) { o <- stats::optim(b, function(b) g(b, lam)[[1]], function(b) g(b, lam)[[2]], method = "BFGS", control = list(maxit = 1000, reltol = 1e-12)); b <- o$par }
  structure(list(coef = matrix(b, p, dimnames = list(c("(Intercept)", colnames(d$X)), d$levels[-1])), objective = o$value, levels = d$levels, center = d$center, scale = d$scale, terms = d$terms, xlev = d$xlev), class = "omniml_entropy")
}

#' @rdname entropy_logistic
#' @param object Fitted object.
#' @param newdata Data frame.
#' @param type `"class"` or `"prob"`.
#' @param ... Not used.
#' @export
predict.omniml_entropy <- function(object, newdata, type = c("class", "prob"), ...) { E <- cbind(0, cbind(1, .svm_new(object, newdata)) %*% object$coef); .semi_out(exp(E - .lse(E)), object$levels, match.arg(type)) }

# ---- graphs -----------------------------------------------------------------------------

#' Similarity graphs
#'
#' `sim_graph()` returns a symmetric weight matrix with zero diagonal, `graph_laplacian()` the Laplacian matrix.
#'
#' @param x Numeric matrix or data frame, or a `dist` object.
#' @param type `"knn"` (one of the two points is a neighbour of the other), `"mutual"` (both are), `"eps"` (distance at most `eps`) or `"full"`.
#' @param k Number of neighbours.
#' @param eps Radius.
#' @param sigma Bandwidth of the weights `exp(-d^2 / (2 sigma^2))`; `Inf` gives weights 1, `"local"` uses `exp(-d^2 / (s_i s_j))` with the distances to the `k`-th neighbours. Default: median distance to the `k`-th neighbour.
#' @param W Weight matrix.
#' @param normalize `"none"` (D - W), `"sym"` (I - D^-1/2 W D^-1/2) or `"rw"` (I - D^-1 W).
#' @return Matrix. `sim_graph()` has the attributes `sigma` and `components` (connected component of every point).
#' @examples
#' W <- sim_graph(iris[1:4], k = 8); table(attr(W, "components"))
#' range(eigen(graph_laplacian(W, "sym"))$values)
#' @export
sim_graph <- function(x, type = c("knn", "mutual", "eps", "full"), k = 10, eps = NULL, sigma = NULL) {
  type <- match.arg(type); D <- if (inherits(x, "dist")) as.matrix(x) else { X <- as.matrix(x); if (!is.numeric(X) || anyNA(X)) stop("numeric data without missing values are required"); sqrt(.sqdist(X, X)) }; D <- unname(D); n <- nrow(D); if (k < 1 || k >= n) stop("'k' must be between 1 and n - 1")
  diag(D) <- Inf; dk <- apply(D, 1, function(r) sort(r, partial = k)[k]); if (is.null(sigma)) sigma <- stats::median(dk)
  G <- switch(type, knn = { G <- .knn_graph(D, k); G | t(G) }, mutual = { G <- .knn_graph(D, k); G & t(G) }, eps = { if (is.null(eps)) stop("'eps' is needed"); D <= eps }, full = is.finite(D)); diag(D) <- 0
  W <- if (identical(sigma, "local")) exp(-D^2 / outer(dk, dk)) else if (is.infinite(sigma)) matrix(1, n, n) else exp(-D^2 / (2 * sigma^2)); W <- W * G; diag(W) <- 0
  structure(W, sigma = sigma, components = .components(W > 0))
}

#' @rdname sim_graph
#' @export
graph_laplacian <- function(W, normalize = c("none", "sym", "rw")) { W <- unname(as.matrix(W)); if (!isSymmetric(W, tol = 1e-8, check.attributes = FALSE) || any(W < 0)) stop("'W' must be symmetric and non-negative"); d <- rowSums(W); n <- nrow(W); i <- ifelse(d > 0, 1 / d, 0)
  switch(match.arg(normalize), none = diag(d, n) - W, sym = diag(1, n) - sqrt(i) * W * rep(sqrt(i), each = n), rw = diag(1, n) - i * W) }

#' Label propagation and label spreading
#'
#' `"harmonic"` keeps the labels fixed and minimises `sum(w_ij (f_i - f_j)^2)`; `"spreading"` returns the limit of `F <- alpha S F + (1 - alpha) Y` with the normalised weights `S`, so that labels can be revised.
#'
#' @param W Symmetric weight matrix, see [sim_graph()].
#' @param y Classes; `NA` for unlabelled vertices.
#' @param method `"harmonic"` or `"spreading"`.
#' @param alpha Weight of the neighbours, between 0 and 1 (label spreading).
#' @param mass Optional class proportions: the columns are rescaled so that the unlabelled vertices have these proportions (class mass normalisation).
#' @param iter Number of iterations of the fixed-point equations; by default the linear equations are solved.
#' @return List with the matrix `F` of scores (`NA` for vertices without a path to a label), the `class` of every vertex and the vertices that cannot be `reached`.
#' @examples
#' d <- sim_moons(200, 0.1, seed = 1); y <- d$y; y[-c(1, 2, 3, 4)] <- NA
#' p <- label_propagate(sim_graph(d[1:2], k = 8), y); mean(p$class == d$y, na.rm = TRUE)
#' @export
label_propagate <- function(W, y, method = c("harmonic", "spreading"), alpha = 0.9, mass = NULL, iter = NULL) {
  method <- match.arg(method); W <- unname(as.matrix(W)); attributes(W) <- list(dim = dim(W)); n <- nrow(W); if (length(y) != n) stop("'W' and 'y' do not match"); l <- which(!is.na(y)); f <- .classes(y[l]); lev <- levels(f); Y <- matrix(0, n, length(lev), dimnames = list(NULL, lev)); Y[cbind(l, as.integer(f))] <- 1
  cp <- .components(W > 0); un <- which(!(cp %in% cp[l])); u <- setdiff(which(is.na(y)), un); d <- rowSums(W); F <- Y
  if (method == "harmonic") { if (length(u)) { if (is.null(iter)) F[u, ] <- solve(diag(d[u], length(u)) - W[u, u, drop = FALSE], W[u, l, drop = FALSE] %*% Y[l, , drop = FALSE]) else for (t in seq_len(iter)) F[u, ] <- (W[u, , drop = FALSE] / d[u]) %*% F } } else {
    if (alpha <= 0 || alpha >= 1) stop("'alpha' must be between 0 and 1"); i <- ifelse(d > 0, 1 / sqrt(d), 0); S <- i * W * rep(i, each = n); if (is.null(iter)) F[] <- (1 - alpha) * solve(diag(1, n) - alpha * S, Y) else for (t in seq_len(iter)) F <- alpha * S %*% F + (1 - alpha) * Y; dimnames(F) <- dimnames(Y) }
  if (!is.null(mass)) { if (length(mass) != length(lev)) stop("'mass' needs one value per class"); F <- sweep(F, 2, mass / pmax(colSums(F[c(u, if (method == "spreading") l), , drop = FALSE]), 1e-300), "*") }
  F[un, ] <- NA; k <- rep(NA_integer_, n); r <- setdiff(seq_len(n), un); k[r] <- max.col(F[r, , drop = FALSE], "first"); if (method == "harmonic") k[l] <- as.integer(f); list(F = F, class = factor(lev[k], lev), unreached = un)
}

#' Manifold regularisation
#'
#' Kernel machine with the penalties `gamma_a ||f||^2` and `gamma_i / n^2 f'Lf` for the graph of labelled and unlabelled observations: regularised least squares (`"squared"`) or support vector machine (`"hinge"`).
#'
#' @param formula,data Model formula and data; observations with a missing outcome are unlabelled.
#' @param loss `"squared"` or `"hinge"` (two classes).
#' @param kernel Kernel, see [kernel_spec()].
#' @param gamma_a,gamma_i Weights of the penalties for the norm and the graph.
#' @param W Weight matrix (default: `sim_graph()` for the standardised predictors).
#' @param k Number of neighbours of the default graph.
#' @param normalize Type of the Laplacian matrix.
#' @param gamma,degree,coef0 Kernel parameters.
#' @param standardize Standardise the predictors?
#' @return Object of class `omniml_manifold`.
#' @examples
#' d <- sim_moons(200, 0.1, seed = 1); u <- d; u$y[-(1:6)] <- NA
#' mean(predict(manifold_reg(y ~ ., u, gamma_i = 1), d) == d$y)
#' @export
manifold_reg <- function(formula, data, loss = c("squared", "hinge"), kernel = "rbf", gamma_a = 1e-3, gamma_i = 1, W = NULL, k = 10, normalize = "sym", gamma = NULL, degree = 2, coef0 = 1, standardize = TRUE) {
  loss <- match.arg(loss); d <- .semi_xy(formula, data, standardize); n <- nrow(d$X); nl <- length(d$l); if (gamma_a <= 0 || gamma_i < 0) stop("'gamma_a' must be positive and 'gamma_i' non-negative"); kf <- .kernel(kernel, gamma = gamma, degree = degree, coef0 = coef0); K <- kf(d$X, d$X)
  if (is.null(W)) W <- sim_graph(d$X, k = min(k, n - 1)); if (nrow(W) != n) stop("'W' does not match the data"); LK <- graph_laplacian(W, normalize) %*% K; J <- matrix(0, n, nl); J[cbind(d$l, seq_len(nl))] <- 1; b <- 0
  if (loss == "squared") { Y <- matrix(-1, n, length(d$levels)); Y[-d$l, ] <- 0; Y[cbind(d$l, as.integer(d$y))] <- 1; A <- nl * gamma_a * diag(n) + nl * gamma_i / n^2 * LK; A[d$l, ] <- A[d$l, ] + K[d$l, ]; a <- solve(A, Y) } else {
    if (length(d$levels) != 2) stop("the hinge loss needs two classes"); y <- 2 * (as.integer(d$y) == 2) - 1; M <- solve(2 * gamma_a * diag(n) + 2 * gamma_i / n^2 * LK, J); Q <- K[d$l, , drop = FALSE] %*% M; Q <- (Q + t(Q)) / 2; s <- .smo(Q, rep(-1, nl), y, rep(1 / nl, nl), numeric(nl), tol = 1e-6); a <- drop(M %*% (s$a * y)); a <- cbind(-a, a); b <- c(-s$level, s$level) }
  structure(list(alpha = a, b = rep_len(b, length(d$levels)), X = d$X, kernel = kf, loss = loss, levels = d$levels, center = d$center, scale = d$scale, terms = d$terms, xlev = d$xlev), class = "omniml_manifold")
}

#' @rdname manifold_reg
#' @param object Fitted object.
#' @param newdata Data frame.
#' @param type `"class"` or `"score"` (one column per class).
#' @param ... Not used.
#' @export
predict.omniml_manifold <- function(object, newdata, type = c("class", "score"), ...) { F <- sweep(object$kernel(.svm_new(object, newdata), object$X) %*% object$alpha, 2, object$b, "+"); .semi_out(F, object$levels, if (match.arg(type) == "score") "prob" else "class") }

#' Graph convolutional network for the classification of vertices
#'
#' Two layers `softmax(A relu(A X W1) W2)` with the normalised adjacency matrix with self-loops, trained with full-batch Adam on the labelled vertices.
#'
#' @param W Weight or adjacency matrix. A matrix of zeros gives a network that ignores the graph.
#' @param x Matrix of vertex features.
#' @param y Classes; `NA` for unlabelled vertices.
#' @param hidden Number of hidden units.
#' @param epochs,lr,weight_decay Settings of the optimiser.
#' @param seed Random seed.
#' @return List with the class probabilities `prob`, the `class` of every vertex, the parameters and the training loss `history`.
#' @examples
#' d <- sim_moons(100, seed = 1); y <- d$y; y[-(1:10)] <- NA
#' g <- gcn(sim_graph(d[1:2], k = 5), d[1:2], y, epochs = 50, seed = 1); mean(g$class == d$y)
#' @export
gcn <- function(W, x, y, hidden = 16, epochs = 200, lr = 0.02, weight_decay = 5e-4, seed = NULL) .with_seed(seed, {
  X <- unname(as.matrix(x)); A <- unname(as.matrix(W)); attributes(A) <- list(dim = dim(A)); A <- A + diag(nrow(A)); i <- 1 / sqrt(rowSums(A)); A <- i * A * rep(i, each = nrow(A)); l <- which(!is.na(y)); f <- .classes(y[l]); AX <- A %*% X
  net <- function(p) ad_mm(A, ad_mm(ad_act(ad_mm(AX, p$W1) + p$b1), p$W2)) + p$b2; pr <- nn_params(W1 = c(ncol(X), hidden), b1 = c(1, hidden), W2 = c(hidden, nlevels(f)), b2 = c(1, nlevels(f)))
  o <- optimizer("adam", lr, weight_decay = weight_decay); h <- numeric(epochs); dec <- !grepl("^b", names(pr)); for (t in seq_len(epochs)) { g <- ad_grad(function(p) ad_ce(net(p)[l, ], as.integer(f)), pr); h[t] <- attr(g, "value"); pr <- o$step(pr, g, lr, dec) }
  P <- .softmax(net(lapply(pr, ad_var))$value); colnames(P) <- levels(f); list(prob = P, class = factor(levels(f)[max.col(P, "first")], levels(f)), params = pr, history = h) })

# ---- consistency ------------------------------------------------------------------------

#' Neural networks with consistency regularisation
#'
#' Fully connected network trained on the labelled data and a loss for the unlabelled data: `"entropy"` (entropy of the predictions), `"pi"` (squared difference between the predictions for two perturbed copies),
#' `"mean_teacher"` (difference from a network whose weights are a moving average), `"vat"` (virtual adversarial training) or `"fixmatch"` (cross-entropy between confident pseudo-labels of a weakly perturbed copy and the prediction for a strongly perturbed copy).
#'
#' @param formula,data Model formula and data; observations with a missing outcome are unlabelled.
#' @param method Loss for the unlabelled data.
#' @param hidden Numbers of hidden units.
#' @param lambda Weight of this loss, reached after `ramp` steps.
#' @param steps Number of steps.
#' @param batch Number of unlabelled observations per step; all labelled observations are used in every step.
#' @param lr,weight_decay Settings of the Adam optimiser.
#' @param ramp Number of steps of the linear increase of `lambda`.
#' @param weak,strong Standard deviation of the perturbation of the standardised predictors, or functions that return a perturbed matrix.
#' @param threshold Smallest probability of a pseudo-label (`"fixmatch"`).
#' @param ema Decay of the moving average (`"mean_teacher"`).
#' @param radius Norm of the adversarial perturbation (`"vat"`).
#' @param activation Activation function.
#' @param seed Random seed.
#' @return Object of class `omniml_consistency` with the parameters (of the teacher for `"mean_teacher"`) and the `history` of the losses and of the share of unlabelled observations that are used.
#' @examples
#' d <- sim_moons(300, 0.1, seed = 1); u <- d; u$y[-(1:8)] <- NA
#' f <- consistency_net(y ~ ., u, "pi", steps = 200, seed = 1); mean(predict(f, d) == d$y)
#' @export
consistency_net <- function(formula, data, method = c("supervised", "entropy", "pi", "mean_teacher", "vat", "fixmatch"), hidden = c(32, 32), lambda = 1, steps = 1000, batch = 128, lr = 0.01, weight_decay = 1e-4, ramp = steps / 4,
                            weak = 0.1, strong = 0.3, threshold = 0.95, ema = 0.99, radius = 0.3, activation = "relu", seed = NULL) .with_seed(seed, {
  method <- match.arg(method); d <- .semi_xy(formula, data, TRUE); X <- unname(d$X); Xl <- X[d$l, , drop = FALSE]; Xu <- X[d$u, , drop = FALSE]; yl <- as.integer(d$y); K <- length(d$levels); s <- c(ncol(X), hidden, K); H <- length(s) - 1; nu <- nrow(Xu); if (!nu) method <- "supervised"
  pert <- function(a) if (is.function(a)) a else function(Z) Z + stats::rnorm(length(Z), sd = a); fw <- pert(weak); fs <- pert(strong); pr <- list(); for (k in seq_len(H)) { pr[[paste0("W", k)]] <- matrix(stats::rnorm(s[k] * s[k + 1], sd = sqrt(2 / s[k])), s[k], s[k + 1]); pr[[paste0("b", k)]] <- matrix(0, 1, s[k + 1]) }
  net <- function(p, Z) { for (k in seq_len(H)) { Z <- ad_mm(Z, p[[2 * k - 1]]) + p[[2 * k]]; if (k < H) Z <- ad_act(Z, activation) }; Z }; val <- function(p, Z) .softmax(net(lapply(p, ad_var), Z)$value)
  kl <- function(P, logit) ad_ce(logit, P) - sum(ifelse(P > 0, -P * log(P), 0)) / nrow(P); te <- pr; o <- optimizer("adam", lr, weight_decay = weight_decay); dec <- !grepl("^b", names(pr)); h <- matrix(0, steps, 3, dimnames = list(NULL, c("supervised", "unsupervised", "used")))
  for (t in seq_len(steps)) { Zl <- if (method %in% c("supervised", "entropy", "vat")) Xl else fw(Xl); Z <- if (nu) Xu[if (batch < nu) sample.int(nu, batch) else seq_len(nu), , drop = FALSE]; lam <- lambda * min(1, t / max(ramp, 1)); used <- 1
    un <- switch(method, supervised = NULL, entropy = function(p) { P <- ad_softmax(net(p, Z)); -ad_sum(P * log(P + 1e-12)) / nrow(Z) }, pi = { A <- fw(Z); B <- fw(Z); function(p) ad_sum((ad_softmax(net(p, A)) - ad_softmax(net(p, B)))^2) / nrow(Z) },
      mean_teacher = { Q <- val(te, fw(Z)); A <- fw(Z); function(p) ad_sum((ad_softmax(net(p, A)) - Q)^2) / nrow(Z) },
      vat = { P <- val(pr, Z); u <- matrix(stats::rnorm(length(Z)), nrow(Z)); u <- u / sqrt(rowSums(u^2)); v <- ad_var(1e-2 * u); ad_backward(kl(P, net(pr, ad_var(Z) + v))); g <- v$grad; r <- radius * g / pmax(sqrt(rowSums(g^2)), 1e-30); function(p) kl(P, net(p, Z + r)) },
      fixmatch = { Q <- val(pr, fw(Z)); m <- which(apply(Q, 1, max) >= threshold); used <- length(m) / nrow(Z); A <- fs(Z); if (length(m)) function(p) ad_ce(net(p, A[m, , drop = FALSE]), max.col(Q[m, , drop = FALSE], "first")) * used })
    e <- new.env(); g <- ad_grad(function(p) { L <- ad_ce(net(p, Zl), yl); e$s <- L$value[1]; if (is.null(un)) L else { U <- un(p); e$u <- U$value[1]; L + lam * U } }, pr); h[t, ] <- c(e$s, if (is.null(e$u)) 0 else e$u, used)
    pr <- o$step(pr, g, lr, dec); if (method == "mean_teacher") { a <- min(ema, 1 - 1 / (t + 1)); for (k in seq_along(te)) te[[k]] <- a * te[[k]] + (1 - a) * pr[[k]] } }
  structure(list(params = if (method == "mean_teacher") te else pr, student = pr, method = method, activation = activation, history = as.data.frame(h), levels = d$levels, center = d$center, scale = d$scale, terms = d$terms, xlev = d$xlev), class = "omniml_consistency") })

#' @rdname consistency_net
#' @param object Fitted object.
#' @param newdata Data frame.
#' @param type `"class"` or `"prob"`.
#' @param ... Not used.
#' @export
predict.omniml_consistency <- function(object, newdata, type = c("class", "prob"), ...) { Z <- unname(.svm_new(object, newdata)); p <- object$params; H <- length(p) / 2; for (k in seq_len(H)) { Z <- Z %*% p[[2 * k - 1]] + rep(p[[2 * k]], each = nrow(Z)); if (k < H) Z <- activation(Z, object$activation) }; .semi_out(.softmax(Z), object$levels, match.arg(type)) }

#' Co-regularised least squares for two views
#'
#' Linear functions of two views that fit the labels and agree on the unlabelled data: the mean squared errors of both views, ridge penalties and `gamma` times the mean squared difference on the unlabelled data are minimised.
#'
#' @param formula List of two formulas with the same outcome (two classes); observations with a missing outcome are unlabelled.
#' @param data Data frame.
#' @param lambda Weight of the ridge penalties (without intercepts).
#' @param gamma Weight of the disagreement.
#' @return Object of class `omniml_coreg` with the coefficients of both views (for outcomes -1 and 1) and the mean squared `disagreement` on the unlabelled data.
#' @examples
#' d <- sim_views(300, seed = 1); u <- d; u$y[-(1:10)] <- NA
#' f <- co_regularize(list(y ~ a1 + a2, y ~ b1 + b2), u, gamma = 1); mean(predict(f, d) == d$y)
#' @export
co_regularize <- function(formula, data, lambda = 0.01, gamma = 1) {
  v <- lapply(formula, .semi_xy, data = data); if (length(v) != 2 || length(v[[1]]$levels) != 2) stop("two views and two classes are needed"); Z <- lapply(v, function(d) cbind(1, d$X)); l <- v[[1]]$l; u <- v[[1]]$u; y <- 2 * (as.integer(v[[1]]$y) == 2) - 1; nu <- max(length(u), 1); p <- vapply(Z, ncol, 0L)
  B <- function(a, i) crossprod(Z[[a]][l, , drop = FALSE]) / length(l) + lambda * diag(c(0, rep(1, p[a] - 1)), p[a]) + gamma / nu * crossprod(Z[[a]][u, , drop = FALSE]); C <- -gamma / nu * crossprod(Z[[1]][u, , drop = FALSE], Z[[2]][u, , drop = FALSE])
  b <- solve(rbind(cbind(B(1), C), cbind(t(C), B(2))), c(crossprod(Z[[1]][l, , drop = FALSE], y), crossprod(Z[[2]][l, , drop = FALSE], y)) / length(l)); co <- list(b[seq_len(p[1])], b[-seq_len(p[1])]); f <- lapply(1:2, function(a) drop(Z[[a]] %*% co[[a]]))
  structure(list(coef = co, disagreement = mean((f[[1]][u] - f[[2]][u])^2), levels = v[[1]]$levels, views = lapply(v, `[`, c("terms", "xlev"))), class = "omniml_coreg")
}

#' @rdname co_regularize
#' @param object Fitted object.
#' @param newdata Data frame.
#' @param type `"class"` or `"score"` (two columns, one per view).
#' @param ... Not used.
#' @export
predict.omniml_coreg <- function(object, newdata, type = c("class", "score"), ...) { F <- vapply(1:2, function(a) drop(cbind(1, .newx(object$views[[a]], newdata)) %*% object$coef[[a]]), numeric(nrow(newdata))); F <- matrix(F, nrow(newdata)); if (match.arg(type) == "score") F else factor(object$levels[(rowMeans(F) > 0) + 1], object$levels) }

# ---- constrained clustering -------------------------------------------------------------

.pairs2 <- function(p, n) { if (is.null(p)) return(matrix(0L, 0, 2)); p <- unname(as.matrix(p)[, 1:2, drop = FALSE]); if (length(p) && (anyNA(p) || any(p < 1 | p > n) || any(p[, 1] == p[, 2]))) stop("invalid constraints"); storage.mode(p) <- "integer"; p }

#' Pairwise constraints
#'
#' `pair_constraints()` draws must-link and cannot-link pairs from known classes, `constraint_closure()` adds the pairs that they imply, and `constraint_satisfaction()` is the share of satisfied constraints.
#'
#' @param y Classes.
#' @param n Number of random pairs.
#' @param error Probability that a pair is given to the wrong list.
#' @param seed Random seed.
#' @param must,cannot Matrices with two columns of row numbers.
#' @param size Number of observations.
#' @param cluster Clusters.
#' @return `pair_constraints()` and `constraint_closure()`: list with `must` and `cannot`; the second also returns the must-link `component` of every observation.
#' @examples
#' p <- pair_constraints(iris$Species, 20, seed = 1); sapply(p, nrow)
#' constraint_satisfaction(kmeans(iris[1:4], 3)$cluster, p$must, p$cannot)
#' @export
pair_constraints <- function(y, n = 50, error = 0, seed = NULL) .with_seed(seed, { m <- length(y); if (n > m * (m - 1) / 2) stop("too many pairs"); P <- matrix(0L, 0, 2); while (nrow(P) < n) { a <- cbind(sample.int(m, 2 * n, TRUE), sample.int(m, 2 * n, TRUE)); a <- a[a[, 1] != a[, 2], , drop = FALSE]; a <- cbind(pmin(a[, 1], a[, 2]), pmax(a[, 1], a[, 2])); P <- unique(rbind(P, a)) }
  P <- P[seq_len(n), , drop = FALSE]; s <- as.character(y)[P[, 1]] == as.character(y)[P[, 2]]; s <- xor(s, stats::runif(n) < error); list(must = P[s, , drop = FALSE], cannot = P[!s, , drop = FALSE]) })

#' @rdname pair_constraints
#' @export
constraint_closure <- function(must, cannot = NULL, size) { M <- .pairs2(must, size); C <- .pairs2(cannot, size); g <- seq_len(size); f <- function(i) { while (g[i] != i) i <- g[i]; i }; for (r in seq_len(nrow(M))) { a <- f(M[r, 1]); b <- f(M[r, 2]); if (a != b) g[max(a, b)] <- min(a, b) }; z <- vapply(g, f, 0); z <- match(z, unique(z))
  if (any(z[C[, 1]] == z[C[, 2]])) stop("the constraints contradict each other"); s <- split(seq_len(size), z); pr <- function(a, b) as.matrix(expand.grid(a, b)); M2 <- do.call(rbind, c(list(M[0, , drop = FALSE]), lapply(s[lengths(s) > 1], function(i) t(utils::combn(i, 2)))))
  q <- unique(cbind(pmin(z[C[, 1]], z[C[, 2]]), pmax(z[C[, 1]], z[C[, 2]]))); C2 <- do.call(rbind, c(list(C[0, , drop = FALSE]), lapply(seq_len(nrow(q)), function(r) unname(pr(s[[q[r, 1]]], s[[q[r, 2]]]))))); list(must = unname(M2), cannot = unname(C2), component = z) }

#' @rdname pair_constraints
#' @export
constraint_satisfaction <- function(cluster, must = NULL, cannot = NULL) { M <- .pairs2(must, length(cluster)); C <- .pairs2(cannot, length(cluster)); if (!(nrow(M) + nrow(C))) return(NA_real_); 1 - (sum(cluster[M[, 1]] != cluster[M[, 2]]) + sum(cluster[C[, 1]] == cluster[C[, 2]])) / (nrow(M) + nrow(C)) }

#' k-means clustering with constraints
#'
#' With `penalty = Inf` all constraints have to be satisfied: observations joined by must-links are assigned together and cannot-links are respected in a random order (COP-k-means); starts without a feasible assignment are counted as failures.
#' With a finite penalty every violated constraint adds this amount to the sum of squares and single assignments are improved until nothing changes.
#'
#' @param x Numeric matrix or data frame.
#' @param K Number of clusters.
#' @param must,cannot Matrices with two columns of row numbers.
#' @param penalty Penalty of a violated constraint: one value or two values (must-link, cannot-link).
#' @param seeds Known clusters 1 to `K` (`NA` for the others). They determine the initial centres.
#' @param fix Keep the seeds in their clusters?
#' @param nstart Number of starts.
#' @param maxit Largest number of iterations.
#' @param seed Random seed.
#' @return List with `cluster`, `centers`, `wss`, the `objective` including the penalties, the numbers of `violations`, the number of `failures` and the `history` of the objective.
#' @examples
#' p <- pair_constraints(iris$Species, 60, seed = 1)
#' f <- constrained_kmeans(iris[1:4], 3, p$must, p$cannot, seed = 1); f$violations
#' cluster_agreement(iris$Species, f$cluster)
#' @export
constrained_kmeans <- function(x, K, must = NULL, cannot = NULL, penalty = Inf, seeds = NULL, fix = TRUE, nstart = 10, maxit = 100, seed = NULL) .with_seed(seed, {
  X <- unname(as.matrix(x)); n <- nrow(X); M <- .pairs2(must, n); C <- .pairs2(cannot, n); pen <- rep_len(penalty, 2); hard <- all(is.infinite(pen)); if (!hard && any(is.infinite(pen) | pen < 0)) stop("'penalty' must be infinite or non-negative"); fx <- rep(NA_integer_, n)
  if (!is.null(seeds)) { if (length(seeds) != n || !all(seeds[!is.na(seeds)] %in% seq_len(K))) stop("invalid 'seeds'"); fx <- as.integer(seeds) }; ctr0 <- if (all(seq_len(K) %in% fx)) rowsum(X[!is.na(fx), , drop = FALSE], fx[!is.na(fx)]) / as.vector(table(fx)); if (!is.null(ctr0) && fix) nstart <- if (hard && nrow(C)) nstart else 1; if (!fix) fx[] <- NA
  if (hard) { cl <- constraint_closure(M, C, n); g <- cl$component; w <- tabulate(g); Z <- rowsum(X, g) / w; C <- unique(cbind(g[C[, 1]], g[C[, 2]])); fz <- vapply(split(fx, g), function(v) { v <- unique(v[!is.na(v)]); if (length(v) > 1) stop("seeds and must-links contradict each other"); if (length(v)) v else NA_integer_ }, 0L) } else { g <- seq_len(n); w <- rep(1, n); Z <- X; fz <- fx }
  m <- nrow(Z); nb <- function(P) { o <- vector("list", m); if (nrow(P)) { q <- rbind(P, P[, 2:1, drop = FALSE]); s <- split(q[, 2], q[, 1]); o[as.integer(names(s))] <- s }; o }; nC <- nb(C); nM <- if (hard) vector("list", m) else nb(M); best <- NULL; fail <- 0
  viol <- function(z) c(must = sum(z[g[M[, 1]]] != z[g[M[, 2]]]), cannot = sum(z[C[, 1]] == z[C[, 2]])); obj <- function(z, D) sum(w * D[cbind(seq_len(m), z)]) + if (hard) 0 else sum(pen * viol(z))
  for (s in seq_len(nstart)) { ctr <- if (is.null(ctr0)) .kpp(Z, K, w) else ctr0; if (is.null(dim(ctr)) || nrow(ctr) != K) ctr <- Z[sample.int(m, K), , drop = FALSE]; z <- rep(NA_integer_, m); h <- numeric(0); ok <- TRUE
    for (it in seq_len(maxit)) { D <- .sqdist(Z, ctr); old <- z
      if (hard) { z <- fz; for (i in sample.int(m)) { if (!is.na(z[i])) next; a <- order(D[i, ]); a <- a[!(a %in% z[nC[[i]]])]; if (!length(a)) { ok <- FALSE; break }; z[i] <- a[1] }; if (ok && any(z[C[, 1]] == z[C[, 2]])) ok <- FALSE; if (!ok) break; if (it > 1 && obj(z, D) >= obj(old, D) - 1e-12) z <- old } else {
        if (anyNA(z)) { z <- max.col(-D, "first"); z[!is.na(fz)] <- fz[!is.na(fz)] }; repeat { ch <- FALSE; for (i in sample.int(m)) { if (!is.na(fz[i])) next; v <- D[i, ]; if (length(nM[[i]])) v <- v + pen[1] * (length(nM[[i]]) - tabulate(z[nM[[i]]], K)); if (length(nC[[i]])) v <- v + pen[2] * tabulate(z[nC[[i]]], K); k <- which.min(v); if (v[k] < v[z[i]] - 1e-12) { z[i] <- k; ch <- TRUE } }; if (!ch) break } }
      h <- c(h, obj(z, D)); if (identical(z, old)) break; for (k in seq_len(K)) { i <- which(z == k); if (length(i)) ctr[k, ] <- colSums(Z[i, , drop = FALSE] * w[i]) / sum(w[i]) } }
    if (!ok) { fail <- fail + 1; next }; D <- .sqdist(Z, ctr); v <- obj(z, D); if (is.null(best) || v < best$objective) best <- list(cluster = unname(z[g]), centers = ctr, objective = v, violations = viol(z), history = h) }
  if (is.null(best)) stop("no assignment satisfies the constraints; use more starts, more clusters or a finite penalty"); best$wss <- sum((X - best$centers[best$cluster, , drop = FALSE])^2); best$objective <- best$wss + if (hard) 0 else sum(pen * best$violations); best$failures <- fail; colnames(best$centers) <- colnames(as.matrix(x)); best })

#' Spectral clustering with constraints
#'
#' The eigenvectors with the smallest eigenvalues of `L - beta Q` are clustered by k-means, where `L` is the normalised Laplacian matrix and `Q` has entries 1 for must-links and -1 for cannot-links, scaled to spectral norm 1.
#'
#' @param W Weight matrix, see [sim_graph()].
#' @param K Number of clusters.
#' @param must,cannot Matrices with two columns of row numbers.
#' @param beta Weight of the constraints; 0 gives ordinary spectral clustering.
#' @param seed Random seed.
#' @return List with `cluster`, the matrix of eigenvectors `vectors` and the `values`.
#' @examples
#' d <- sim_moons(150, 0.1, seed = 1); p <- pair_constraints(d$y, 20, seed = 1)
#' f <- constrained_spectral(sim_graph(d[1:2], k = 8), 2, p$must, p$cannot, seed = 1)
#' cluster_agreement(d$y, f$cluster)
#' @export
constrained_spectral <- function(W, K, must = NULL, cannot = NULL, beta = 0.5, seed = NULL) { n <- nrow(W); M <- .pairs2(must, n); C <- .pairs2(cannot, n); Q <- matrix(0, n, n); Q[rbind(M, M[, 2:1, drop = FALSE])] <- 1; Q[rbind(C, C[, 2:1, drop = FALSE])] <- -1; if (any(Q != 0)) Q <- Q / max(abs(eigen(Q, TRUE, TRUE)$values))
  e <- eigen(graph_laplacian(W, "sym") - beta * Q, TRUE); i <- n + 1 - seq_len(K); V <- e$vectors[, i, drop = FALSE]; R <- V / pmax(sqrt(rowSums(V^2)), 1e-12); list(cluster = k_means(R, K, nstart = 20, seed = seed)$cluster, vectors = V, values = e$values[i]) }

# ---- label budget -----------------------------------------------------------------------

#' Performance as a function of the number of labels
#'
#' Hides the outcomes of all but `m` randomly chosen training observations (at least one per class) and evaluates several methods on the same test data.
#'
#' @param methods Named list of functions of a data frame with missing outcomes. Each returns an object with a `predict()` method for classes.
#' @param formula Model formula.
#' @param data,test Training data with all outcomes and test data.
#' @param m Numbers of labels.
#' @param R Number of random label sets.
#' @param seed Random seed.
#' @return Data frame with `m`, `method`, the mean `error`, its standard deviation `sd`, the mean difference `gain` in the error of the first method and the share `worse` of label sets for which the method is worse than the first one.
#' @examples
#' d <- sim_moons(200, 0.15, seed = 1); e <- sim_moons(500, 0.15, seed = 2)
#' label_budget(list(sup = function(d) self_train(learner_knn(3), y ~ ., d, maxit = 0),
#'                   self = function(d) self_train(learner_knn(3), y ~ ., d)),
#'              y ~ ., d, e, m = c(10, 40), R = 5, seed = 1)
#' @export
label_budget <- function(methods, formula, data, test, m, R = 20, seed = NULL) .with_seed(seed, { nm <- .response_name(formula); y <- .classes(data[[nm]]); yt <- as.character(test[[nm]]); n <- nrow(data); data[[nm]] <- y; if (min(m) < nlevels(y) || max(m) > n) stop("invalid 'm'")
  do.call(rbind, lapply(m, function(k) { E <- vapply(seq_len(R), function(r) { a <- vapply(split(seq_len(n), y), function(i) i[sample.int(length(i), 1)], 0L); o <- setdiff(seq_len(n), a); a <- c(a, o[sample.int(length(o), k - length(a))]); d <- data; d[[nm]][-a] <- NA; vapply(methods, function(f) mean(as.character(predict(f(d), test)) != yt), 0) }, numeric(length(methods))); E <- matrix(E, length(methods))
    data.frame(m = k, method = names(methods), error = rowMeans(E), sd = apply(E, 1, stats::sd), gain = mean(E[1, ]) - rowMeans(E), worse = rowMeans(E > rep(E[1, ], each = nrow(E)) + 1e-12)) })) })
