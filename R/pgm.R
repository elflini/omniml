# ---- chains -----------------------------------------------------------------------------

# rows of the data by sequence (longest first) and position
.chain_index <- function(group, n) { if (is.null(group)) group <- rep(1L, n); if (length(group) != n) stop("'group' has the wrong length"); g <- factor(group, unique(group)); s <- split(seq_len(n), g); l <- lengths(s); o <- order(-l, method = "radix"); I <- matrix(NA_integer_, length(s), max(l)); for (r in seq_along(o)) I[r, seq_len(l[o[r]])] <- s[[o[r]]]
  list(I = I, active = colSums(!is.na(I)), first = I[, 1], id = names(s)[o]) }
.row_scale <- function(L) { m <- L[cbind(seq_len(nrow(L)), max.col(L, "first"))]; if (any(!is.finite(m))) stop("an observation has probability zero in every state"); list(E = exp(L - m), o = m) }
# scaled forward-backward recursions; L: log emission (n x K), A: transition potentials, p0: initial potentials
.chain_fb <- function(L, A, p0, S, backward = TRUE) { s <- .row_scale(L); E <- s$E; n <- nrow(E); K <- ncol(E); m <- S$active; T <- length(m); a <- matrix(0, n, K); cc <- numeric(n)
  few <- m[1] <= 3; if (few) { e <- t(E); at <- matrix(0, K, n); for (r in seq_len(m[1])) { I <- S$I[r, !is.na(S$I[r, ])]; v <- p0 * e[, I[1]]; for (h in seq_along(I)) { i <- I[h]; if (h > 1) v <- drop(v %*% A) * e[, i]; q <- sum(v); v <- v / q; cc[i] <- q; at[, i] <- v } }; a <- t(at) } else {
  z <- matrix(p0, m[1], K, byrow = TRUE) * E[S$I[, 1], , drop = FALSE]; i <- S$I[, 1]; cc[i] <- rowSums(z); a[i, ] <- z / cc[i]
  for (t in seq_len(T)[-1]) { j <- S$I[seq_len(m[t]), t - 1]; i <- S$I[seq_len(m[t]), t]; z <- (a[j, , drop = FALSE] %*% A) * E[i, , drop = FALSE]; cc[i] <- rowSums(z); a[i, ] <- z / cc[i] } }
  lo <- log(cc) + s$o; ll <- vapply(seq_len(m[1]), function(r) sum(lo[S$I[r, ]], na.rm = TRUE), 0); out <- list(loglik = sum(ll), by_sequence = setNames(ll, S$id), filter = a)
  if (!backward) return(out); b <- matrix(1, n, K); xi <- matrix(0, K, K)
  if (few) { bt <- matrix(1, K, n); for (r in seq_len(m[1])) { I <- S$I[r, !is.na(S$I[r, ])]; v <- rep(1, K); for (h in rev(seq_along(I)[-1])) { i <- I[h]; v <- drop(A %*% (e[, i] * v / cc[i])); bt[, I[h - 1]] <- v }; if (length(I) > 1) { i <- I[-1]; xi <- xi + A * tcrossprod(at[, I[-length(I)], drop = FALSE], e[, i, drop = FALSE] * bt[, i, drop = FALSE] / rep(cc[i], each = K)) } }; b <- t(bt) } else {
  for (t in rev(seq_len(T)[-1])) { j <- S$I[seq_len(m[t]), t - 1]; i <- S$I[seq_len(m[t]), t]; v <- E[i, , drop = FALSE] * b[i, , drop = FALSE] / cc[i]; b[j, ] <- v %*% t(A); xi <- xi + A * crossprod(a[j, , drop = FALSE], v) } }
  out$smooth <- a * b; out$beta <- b; out$xi <- xi; out$scale <- cc; out }
# maximisation; N: optional log normalising constants that depend on the previous state (n x K)
.chain_viterbi <- function(L, lA, l0, S, N = NULL) { n <- nrow(L); K <- ncol(L); m <- S$active; D <- matrix(0, n, K); B <- matrix(0L, n, K); i <- S$I[, 1]; D[i, ] <- sweep(L[i, , drop = FALSE], 2, l0, "+")
  for (t in seq_along(m)[-1]) { j <- S$I[seq_len(m[t]), t - 1]; i <- S$I[seq_len(m[t]), t]; P <- D[j, , drop = FALSE]; if (!is.null(N)) P <- P - N[i, , drop = FALSE]; for (k in seq_len(K)) { Q <- sweep(P, 2, lA[, k], "+"); b <- max.col(Q, "first"); B[i, k] <- b; D[i, k] <- Q[cbind(seq_along(b), b)] + L[i, k] } }
  z <- integer(n); val <- numeric(m[1]); for (r in seq_len(m[1])) { I <- S$I[r, !is.na(S$I[r, ])]; h <- length(I); z[I[h]] <- which.max(D[I[h], ]); val[r] <- max(D[I[h], ]); for (t in rev(seq_len(h - 1))) z[I[t]] <- B[I[t + 1], z[I[t + 1]]] }; list(path = z, value = sum(val)) }

#' Hidden Markov models
#'
#' `hmm()` estimates a hidden Markov model by the Baum-Welch algorithm; `hmm_model()` creates a model with given parameters, `hmm_sample()` draws sequences from a model.
#' The recursions are scaled, all sequences are processed together. The columns of a matrix `x` are independent given the state; missing values are skipped.
#'
#' `predict()` returns the most probable path (`"path"`, Viterbi), the state probabilities given the whole sequence (`"smooth"`) or given the past (`"filter"`),
#' the state distribution `h` steps after every observation (`"forecast"`) or the log-likelihood of every sequence (`"loglik"`).
#'
#' @param x Numeric vector or matrix; for `"categorical"` a factor.
#' @param K Number of states.
#' @param family Emission distribution.
#' @param group Sequence of every observation (in temporal order within a sequence).
#' @param state Optional known states (integers), `NA` if unknown.
#' @param nstart Number of random starts.
#' @param maxit,tol Largest number of iterations and relative tolerance of the log-likelihood.
#' @param min_sd Lower bound of the standard deviations, as a fraction of the standard deviation of the data.
#' @param start Optional model that is used as the first start.
#' @param seed Random seed.
#' @return Object of class `omniml_hmm` with `init`, `trans`, the emission parameters `par` (`mean` and `sd`, `lambda` or `prob`), `loglik`, `history`, the log-likelihoods of all `starts`, `aic` and `bic`. States are ordered by the mean of the first column.
#' @examples
#' m <- hmm_model(c(0.5, 0.5), rbind(c(0.95, 0.05), c(0.1, 0.9)), mean = c(0, 2), sd = c(1, 1))
#' d <- hmm_sample(m, 300, seed = 1); f <- hmm(d$x, 2, seed = 1); f
#' mean(predict(f, d$x) == d$state)
#' @export
hmm <- function(x, K, family = c("gaussian", "poisson", "categorical"), group = NULL, state = NULL, nstart = 10, maxit = 500, tol = 1e-8, min_sd = 0.01, start = NULL, seed = NULL) .with_seed(seed, {
  family <- match.arg(family); if (family == "categorical") { x <- factor(x); lev <- levels(x); X <- matrix(as.integer(x)) } else { X <- unname(as.matrix(x)); lev <- NULL; if (!is.numeric(X)) stop("'x' must be numeric") }; n <- nrow(X); S <- .chain_index(group, n)
  if (family == "poisson" && any(X < 0 | X != round(X), na.rm = TRUE)) stop("counts are required"); if (!is.null(state) && (length(state) != n || !all(state[!is.na(state)] %in% seq_len(K)))) stop("invalid 'state'"); O <- !is.na(X); X0 <- X; X0[!O] <- 0
  gs <- if (family == "gaussian") pmax(apply(X, 2, stats::sd, na.rm = TRUE), 1e-8); gm <- if (family != "categorical") colMeans(X, na.rm = TRUE)
  mstep <- function(G) { w <- crossprod(G, O * 1); if (family == "categorical") { P <- rowsum(G[O[, 1], , drop = FALSE], factor(X[O[, 1], 1], seq_along(lev)), reorder = TRUE); Q <- matrix(0, length(lev), K); Q[as.integer(rownames(P)), ] <- P; return(list(prob = structure(t(Q) / pmax(colSums(Q), 1e-300), dimnames = list(NULL, lev)))) }
    m <- crossprod(G, X0) / pmax(w, 1e-300); if (family == "poisson") return(list(lambda = pmax(m, 1e-10))); v <- crossprod(G, X0^2) / pmax(w, 1e-300) - m^2; list(mean = m, sd = pmax(sqrt(pmax(v, 0)), rep(min_sd * gs, each = K))) }
  one <- function(s) { if (!is.null(s)) { p <- s$par; A <- s$trans; p0 <- s$init } else { A <- matrix(0.2 / max(K - 1, 1), K, K); diag(A) <- if (K > 1) 0.8 else 1; p0 <- rep(1 / K, K)
      p <- if (family == "categorical") { P <- matrix(stats::rexp(K * length(lev)), K, dimnames = list(NULL, lev)); list(prob = P / rowSums(P)) } else { ok <- which(rowSums(!O) == 0); i <- if (is.null(state)) sample(ok, K) else vapply(seq_len(K), function(k) .resample_vec(if (any(j <- which(state == k) %in% ok)) which(state == k)[j] else ok, 1), 0L); m <- X[i, , drop = FALSE]; if (family == "gaussian") list(mean = m, sd = matrix(gs, K, ncol(X), byrow = TRUE)) else list(lambda = pmax(m + 0.5 * matrix(gm, K, ncol(X), byrow = TRUE), 0.1) / 1.5) } }
    h <- numeric(0); for (it in seq_len(maxit)) { L <- .hmm_logb(X, p, family); if (!is.null(state)) for (k in seq_len(K)) L[!is.na(state) & state != k, k] <- -Inf; e <- .chain_fb(L, A, p0, S); h[it] <- e$loglik; if (it > 1 && h[it] - h[it - 1] < tol * abs(h[it - 1])) break; if (it == maxit) break
      p <- mstep(e$smooth); p0 <- colMeans(e$smooth[S$first, , drop = FALSE]); A <- e$xi / pmax(rowSums(e$xi), 1e-300); z <- rowSums(e$xi) == 0; A[z, ] <- 1 / K }; list(par = p, trans = A, init = p0, history = h, loglik = h[length(h)], converged = it < maxit) }
  R <- lapply(seq_len(max(nstart, 1)), function(r) tryCatch(one(if (r == 1) start), error = function(e) if (r == 1 && !is.null(start)) stop(e) else NULL)); R <- R[!vapply(R, is.null, NA)]; if (!length(R)) stop("no start was successful"); ll <- vapply(R, `[[`, 0, "loglik"); b <- R[[which.max(ll)]]
  if (is.null(state) && family != "categorical") { o <- order((b$par$mean %||% b$par$lambda)[, 1]); b$par <- lapply(b$par, function(P) P[o, , drop = FALSE]); b$trans <- b$trans[o, o, drop = FALSE]; b$init <- b$init[o] }
  np <- K - 1 + K * (K - 1) + switch(family, gaussian = 2 * K * ncol(X), poisson = K * ncol(X), categorical = K * (length(lev) - 1)); structure(c(list(K = K, family = family), b, list(starts = ll, npar = np, n = n, aic = -2 * b$loglik + 2 * np, bic = -2 * b$loglik + log(n) * np)), class = "omniml_hmm") })
.hmm_logb <- function(X, p, family) { K <- nrow(p[[1]]); if (family == "categorical") { L <- log(t(p$prob))[X[, 1], , drop = FALSE]; L[is.na(X[, 1]), ] <- 0; return(unname(L)) }
  vapply(seq_len(K), function(k) { l <- 0; for (j in seq_len(ncol(X))) { v <- if (family == "gaussian") stats::dnorm(X[, j], p$mean[k, j], p$sd[k, j], log = TRUE) else stats::dpois(X[, j], p$lambda[k, j], log = TRUE); v[is.na(v)] <- 0; l <- l + v }; l }, numeric(nrow(X))) |> matrix(nrow(X)) }
.hmm_x <- function(object, x) if (object$family == "categorical") { i <- match(as.character(x), colnames(object$par$prob)); if (any(is.na(i) & !is.na(x))) stop("unknown category"); matrix(i) } else unname(as.matrix(x))

#' @rdname hmm
#' @param init,trans Initial probabilities and transition matrix.
#' @param mean,sd,lambda,prob Emission parameters: vectors, or matrices with one row per state.
#' @export
hmm_model <- function(init, trans, mean = NULL, sd = NULL, lambda = NULL, prob = NULL) { K <- length(init); trans <- unname(as.matrix(trans)); if (any(dim(trans) != K) || any(trans < 0) || max(abs(rowSums(trans) - 1)) > 1e-8 || abs(sum(init) - 1) > 1e-8) stop("invalid probabilities"); f <- function(v) { v <- as.matrix(v); if (nrow(v) != K) stop("one row per state is required"); v }
  if (!is.null(prob)) { prob <- f(prob); if (is.null(colnames(prob))) colnames(prob) <- seq_len(ncol(prob)) }; structure(list(K = K, family = if (!is.null(mean)) "gaussian" else if (!is.null(lambda)) "poisson" else "categorical", par = if (!is.null(mean)) list(mean = f(mean), sd = f(sd)) else if (!is.null(lambda)) list(lambda = f(lambda)) else list(prob = prob), trans = trans, init = unname(init)), class = "omniml_hmm") }

#' @rdname hmm
#' @param model Hidden Markov model.
#' @param n Length of a sequence.
#' @param nseq Number of sequences.
#' @export
hmm_sample <- function(model, n, nseq = 1, seed = NULL) .with_seed(seed, { K <- model$K; Z <- matrix(0L, nseq, n); Z[, 1] <- sample.int(K, nseq, TRUE, model$init); for (t in seq_len(n)[-1]) Z[, t] <- .draw(t(model$trans)[, Z[, t - 1], drop = FALSE]); z <- as.vector(t(Z)); p <- model$par
  x <- if (model$family == "categorical") factor(colnames(p$prob)[.draw(t(p$prob)[, z, drop = FALSE])], colnames(p$prob)) else { P <- p[[1]][z, , drop = FALSE]; matrix(if (model$family == "gaussian") stats::rnorm(length(P), P, p$sd[z, ]) else stats::rpois(length(P), P), nrow(P)) }
  d <- data.frame(group = rep(seq_len(nseq), each = n), time = rep(seq_len(n), nseq), state = z); if (is.matrix(x) && ncol(x) > 1) { colnames(x) <- paste0("x", seq_len(ncol(x))); cbind(d, x) } else { d$x <- if (is.matrix(x)) x[, 1] else x; d } })

#' @rdname hmm
#' @param object Fitted model.
#' @param type Type of the prediction.
#' @param h Number of steps of the forecast.
#' @param ... Not used.
#' @export
predict.omniml_hmm <- function(object, x, type = c("path", "smooth", "filter", "forecast", "loglik"), group = NULL, h = 1, ...) { type <- match.arg(type); X <- .hmm_x(object, x); S <- .chain_index(group, nrow(X)); L <- .hmm_logb(X, object$par, object$family)
  if (type == "path") { v <- .chain_viterbi(L, log(object$trans), log(object$init), S); return(structure(v$path, logprob = v$value)) }; e <- .chain_fb(L, object$trans, object$init, S, type == "smooth"); switch(type, smooth = e$smooth, filter = e$filter, loglik = e$by_sequence[as.character(unique(if (is.null(group)) 1 else group))], forecast = { P <- e$filter; for (i in seq_len(h)) P <- P %*% object$trans; P }) }

#' @export
print.omniml_hmm <- function(x, ...) { cat("Hidden Markov model with ", x$K, " states (", x$family, ")\n", sep = ""); if (!is.null(x$loglik)) cat("  log-likelihood ", format(round(x$loglik, 2), nsmall = 2), ", BIC ", format(round(x$bic, 2), nsmall = 2), "\n", sep = ""); P <- do.call(cbind, x$par); if (x$family != "categorical") colnames(P) <- if (length(x$par) * ncol(x$par[[1]]) == length(x$par)) names(x$par) else paste0(rep(names(x$par), each = ncol(x$par[[1]])), seq_len(ncol(x$par[[1]])))
  T <- x$trans; colnames(T) <- paste0("to_", seq_len(x$K)); R <- cbind(init = x$init, T, P); rownames(R) <- paste("state", seq_len(x$K)); print(round(R, 3)); invisible(x) }

# ---- factor graphs ----------------------------------------------------------------------

#' Factor graphs
#'
#' `factor_graph()` combines factors made by `factor_table()`; a discrete Bayesian network from [bn_fit()] is converted. `pairwise_mrf()` creates a graph with one factor per vertex and one per edge from log-potentials.
#'
#' @param vars Names of the variables of a factor.
#' @param values Non-negative values; the first variable varies fastest.
#' @param states Number of states or list of the state names of each variable of the factor.
#' @param ... Factors, one list of factors or a Bayesian network.
#' @param edges Matrix with two columns (names or numbers of vertices).
#' @param node Matrix of log-potentials: one row per vertex, one column per state.
#' @param pair Log-potentials of the edges: a matrix that is used for all edges or a list with one matrix per edge.
#' @return Object of class `omniml_fg`.
#' @examples
#' g <- factor_graph(factor_table(c("a", "b"), c(3, 1, 1, 3), 2), factor_table(c("b", "c"), c(2, 1, 1, 2), 2))
#' fg_exact(g)$marginals$a
#' belief_propagation(g, evidence = list(c = 1))$marginals$a
#' @export
factor_table <- function(vars, values, states = 2) { if (is.numeric(states)) states <- lapply(rep_len(states, length(vars)), function(k) as.character(seq_len(k))); if (length(states) != length(vars) || prod(lengths(states)) != length(values) || any(values < 0) || anyDuplicated(vars)) stop("invalid factor"); names(states) <- vars; structure(list(v = vars, a = array(as.numeric(values), lengths(states, use.names = FALSE)), states = lapply(states, as.character)), class = "omniml_factor") }

#' @rdname factor_table
#' @export
factor_graph <- function(...) { F <- list(...); if (length(F) == 1 && inherits(F[[1]], "omniml_bn")) { b <- F[[1]]; if (b$type != "discrete") stop("a discrete network is required"); F <- lapply(names(b$nodes), function(j) { v <- c(j, b$nodes[[j]]$parents); factor_table(v, as.vector(b$nodes[[j]]$prob), unname(b$levels[v])) }) }
  if (length(F) == 1 && !inherits(F[[1]], "omniml_factor")) F <- F[[1]]; st <- list(); for (f in F) for (v in f$v) if (is.null(st[[v]])) st[[v]] <- f$states[[v]] else if (!identical(st[[v]], f$states[[v]])) stop("different states of ", v); structure(list(factors = lapply(F, function(f) f[c("v", "a")]), states = st), class = "omniml_fg") }

#' @rdname factor_table
#' @export
pairwise_mrf <- function(edges, node, pair) { v <- rownames(node) %||% paste0("x", seq_len(nrow(node))); K <- ncol(node); if (is.numeric(edges)) edges <- matrix(v[edges], ncol = 2); if (!is.list(pair)) pair <- rep(list(pair), nrow(edges)); s <- colnames(node); st <- if (is.null(s)) K else list(s)
  factor_graph(c(lapply(seq_along(v), function(i) factor_table(v[i], exp(node[i, ]), st)), lapply(seq_len(nrow(edges)), function(e) factor_table(edges[e, ], exp(pair[[e]]), rep_len(st, 2)))) ) }

#' @export
print.omniml_fg <- function(x, ...) { cat("Factor graph: ", length(x$states), " variables, ", length(x$factors), " factors, largest factor ", max(vapply(x$factors, function(f) length(f$a), 0)), " entries\n", sep = ""); invisible(x) }

.fg_evidence <- function(fg, evidence) { if (length(u <- setdiff(names(evidence), names(fg$states)))) stop("unknown variables: ", paste(u, collapse = ", ")); if (!length(evidence)) return(fg); E <- vapply(names(evidence), function(e) match(as.character(evidence[[e]]), fg$states[[e]]), 0L); if (anyNA(E)) stop("unknown value in the evidence")
  fg$factors <- lapply(fg$factors, function(f) { k <- match(f$v, names(E)); if (all(is.na(k))) return(f); i <- lapply(seq_along(k), function(j) if (is.na(k[j])) TRUE else E[[k[j]]]); r <- dim(f$a)[is.na(k)]; list(v = f$v[is.na(k)], a = array(do.call(`[`, c(list(f$a), i)), if (length(r)) r else 1L)) }); fg$states <- fg$states[!names(fg$states) %in% names(E)]; fg }
.fg_adj <- function(fg) { v <- names(fg$states); A <- matrix(FALSE, length(v), length(v), dimnames = list(v, v)); for (f in fg$factors) if (length(f$v) > 1) A[f$v, f$v] <- TRUE; diag(A) <- FALSE; A }
.fmarg <- function(f, keep, FUN = sum) { k <- match(keep, f$v); if (!length(k)) return(FUN(f$a)); if (length(k) == length(f$v)) return(aperm(f$a, k)); if (identical(FUN, sum)) { M <- aperm(f$a, c(k, setdiff(seq_along(f$v), k))); array(rowSums(M, dims = length(k)), dim(f$a)[k]) } else array(apply(f$a, k, FUN), dim(f$a)[k]) }
.fg_named <- function(p, s) setNames(as.vector(p), s)

#' Exact inference in factor graphs
#'
#' `fg_exact()` enumerates all configurations. `fg_eliminate()` eliminates the variables one by one and returns the distribution of the `query` variables (`"sum"`) or the most probable configuration (`"max"`).
#' `elimination_order()` finds an order with the min-fill or min-degree heuristic and its width. `junction_tree()` triangulates the graph, builds a junction tree and calibrates it by message passing, which gives all marginal distributions.
#'
#' @param fg Factor graph.
#' @param evidence Named list of observed values.
#' @param query Names of variables.
#' @param order Names of the variables to be eliminated in this order.
#' @param method Heuristic for the elimination order.
#' @param type Marginal distribution or most probable configuration.
#' @param graph Adjacency matrix or factor graph.
#' @return `fg_exact()`: `logZ`, `marginals`, the most probable configuration `map` with its probability `map_prob`. `fg_eliminate()`: the table `prob` or `map`, `logZ` (logarithm of the largest value for `"max"`), `order`, `width` and the number of entries of the `largest` table. `elimination_order()`: `order`, `width`, the number of added edges `fill` and the `cliques`.
#'   `junction_tree()`: `cliques`, `tree` (pairs of cliques), `separators`, `running_intersection`, `marginals`, `clique_marginals`, `logZ`.
#' @examples
#' g <- pairwise_mrf(which(upper.tri(diag(4)) & grid_graph(2, 2) == 1, arr.ind = TRUE), matrix(0, 4, 2), diag(2))
#' fg_eliminate(g, "x1")$prob; junction_tree(g)$logZ; fg_exact(g)$logZ
#' @export
fg_exact <- function(fg, evidence = list()) { fg <- .fg_evidence(fg, evidence); r <- lengths(fg$states); if (prod(r) > 2^22) stop("too many configurations"); v <- names(r); J <- list(v = character(0), a = array(1, 1L)); for (f in fg$factors) J <- .fmul(J, f, r); m <- match(v, J$v); if (anyNA(m)) { J <- .fmul(J, list(v = v, a = array(1, r)), r); m <- match(v, J$v) }; if (length(v)) J <- list(v = v, a = aperm(J$a, m)); Z <- sum(J$a)
  i <- arrayInd(which.max(J$a), dim(J$a))[1, ]; list(logZ = log(Z), marginals = lapply(setNames(v, v), function(j) .fg_named(.fmarg(J, j) / Z, fg$states[[j]])), map = mapply(function(s, k) s[k], fg$states, i), map_prob = max(J$a) / Z, joint = structure(J$a / Z, dimnames = fg$states)) }

#' @rdname fg_exact
#' @export
fg_eliminate <- function(fg, query = character(0), evidence = list(), order = NULL, method = c("min_fill", "min_degree"), type = c("sum", "max")) { type <- match.arg(type); fg <- .fg_evidence(fg, evidence); r <- lengths(fg$states); v <- names(r); if (type == "max") query <- character(0); if (length(u <- setdiff(query, v))) stop("unknown variables: ", paste(u, collapse = ", ")); el <- setdiff(v, query)
  if (is.null(order)) order <- elimination_order(fg, match.arg(method), last = query)$order[seq_along(el)]; if (!setequal(order, el) || anyDuplicated(order)) stop("'order' must contain every other variable once"); F <- fg$factors; ls <- 0; w <- 0; big <- 1; back <- list()
  for (j in order) { k <- vapply(F, function(f) j %in% f$v, NA); g <- if (any(k)) Reduce(function(a, b) .fmul(a, b, r), F[k]) else list(v = j, a = array(1, r[[j]])); w <- max(w, length(g$v) - 1); big <- max(big, length(g$a)); o <- setdiff(g$v, j); s <- max(g$a); if (s <= 0) stop("the evidence has probability zero"); ls <- ls + log(s); g$a <- g$a / s
    if (type == "max") back[[j]] <- g; F <- c(F[!k], list(list(v = o, a = if (length(o)) .fmarg(g, o, if (type == "sum") sum else max) else array(if (type == "sum") sum(g$a) else max(g$a), 1L)))) }
  g <- Reduce(function(a, b) .fmul(a, b, r), F, list(v = character(0), a = array(1, 1L))); out <- list(logZ = ls + log(sum(g$a)), order = order, width = w, largest = max(big, length(g$a)))
  if (type == "max") { m <- setNames(integer(length(v)), v); for (j in rev(order)) { g <- back[[j]]; i <- lapply(g$v, function(u) if (u == j) TRUE else m[[u]]); m[[j]] <- which.max(do.call(`[`, c(list(g$a), i))) }; c(list(map = mapply(function(s, k) s[k], fg$states, m)), out) } else if (length(query)) { P <- .fmarg(g, query); c(list(prob = if (length(query) == 1) .fg_named(P / sum(P), fg$states[[query]]) else structure(P / sum(P), dimnames = fg$states[query])), out) } else out }

#' @rdname fg_exact
#' @param last Names of variables that are placed at the end.
#' @export
elimination_order <- function(graph, method = c("min_fill", "min_degree"), order = NULL, last = character(0)) { method <- match.arg(method); A <- if (inherits(graph, "omniml_fg")) .fg_adj(graph) else { A <- as.matrix(graph) != 0; A <- A | t(A); if (is.null(rownames(A))) dimnames(A) <- rep(list(paste0("x", seq_len(nrow(A)))), 2); A }; diag(A) <- FALSE; r <- rownames(A); o <- character(0); w <- 0; fill <- 0; C <- list(); if (!is.null(order) && !setequal(order, r)) stop("'order' must contain every vertex once")
  while (length(r)) { if (is.null(order)) { q <- setdiff(r, last); if (!length(q)) q <- r; B <- A[r, r, drop = FALSE]; d <- rowSums(B)[q]; s <- if (method == "min_degree") d else vapply(q, function(j) { n <- r[B[j, ]]; length(n) * (length(n) - 1) / 2 - sum(B[n, n]) / 2 }, 0); j <- q[base::order(s, d)[1]] } else j <- order[length(o) + 1]; n <- r[A[j, r]]; fill <- fill + length(n) * (length(n) - 1) / 2 - sum(A[n, n]) / 2; w <- max(w, length(n)); C[[length(C) + 1]] <- c(j, n); if (length(n) > 1) { A[n, n] <- TRUE; diag(A) <- FALSE }; o <- c(o, j); r <- setdiff(r, j) }
  k <- vapply(seq_along(C), function(i) !any(vapply(C[seq_len(i - 1)], function(d) all(C[[i]] %in% d), NA)), NA); list(order = o, width = w, fill = fill, cliques = C[k]) }

#' @rdname fg_exact
#' @export
junction_tree <- function(fg, evidence = list(), order = NULL, method = c("min_fill", "min_degree")) { fg <- .fg_evidence(fg, evidence); r <- lengths(fg$states); C <- elimination_order(.fg_adj(fg), match.arg(method), order)$cliques; m <- length(C); W <- vapply(C, function(a) vapply(C, function(b) length(intersect(a, b)), 0), numeric(m)); W <- matrix(W, m); IN <- 1; E <- matrix(0L, 0, 2)
  while (length(IN) < m) { B <- W[IN, -IN, drop = FALSE]; k <- which(B == max(B), arr.ind = TRUE)[1, ]; E <- rbind(E, c(IN[k[1]], setdiff(seq_len(m), IN)[k[2]])); IN <- c(IN, E[nrow(E), 2]) }; pot <- lapply(C, function(v) list(v = v, a = array(1, r[v]))); for (f in fg$factors) { k <- which(vapply(C, function(v) all(f$v %in% v), NA))[1]; g <- .fmul(pot[[k]], f, r); pot[[k]] <- list(v = C[[k]], a = if (length(g$v) > 1) aperm(g$a, match(C[[k]], g$v)) else g$a) }
  sep <- lapply(seq_len(nrow(E)), function(e) intersect(C[[E[e, 1]]], C[[E[e, 2]]])); msg <- list(); ls <- 0; ab <- function(k, s, w) .fmul(pot[[k]], list(v = s, a = if (length(s)) array(w, r[s]) else array(w, 1L)), r); al <- function(g, v) if (length(g$v) > 1) aperm(g$a, match(v, g$v)) else g$a
  for (e in rev(seq_len(nrow(E)))) { s <- .fmarg(pot[[E[e, 2]]], sep[[e]]); z <- max(s); if (z <= 0) stop("the evidence has probability zero"); ls <- ls + log(z); msg[[e]] <- s / z; pot[[E[e, 1]]]$a <- al(ab(E[e, 1], sep[[e]], s / z), C[[E[e, 1]]]) }; ls <- ls + log(sum(pot[[1]]$a))                      # towards the root
  for (e in seq_len(nrow(E))) { s <- .fmarg(pot[[E[e, 1]]], sep[[e]]); pot[[E[e, 2]]]$a <- al(ab(E[e, 2], sep[[e]], ifelse(msg[[e]] > 0, s / msg[[e]], 0)), C[[E[e, 2]]]) }                     # away from the root
  pot <- lapply(pot, function(p) { p$a <- p$a / sum(p$a); p }); rip <- all(vapply(names(r), function(v) { i <- which(vapply(C, function(c) v %in% c, NA)); length(i) == 1 || sum(E[, 1] %in% i & E[, 2] %in% i & vapply(sep, function(s) v %in% s, NA)) == length(i) - 1 }, NA))
  list(cliques = C, tree = E, separators = sep, running_intersection = rip, marginals = lapply(setNames(names(r), names(r)), function(v) { k <- which(vapply(C, function(c) v %in% c, NA)); k <- k[which.min(lengths(C[k]))]; .fg_named(.fmarg(pot[[k]], v), fg$states[[v]]) }), clique_marginals = lapply(pot, function(p) structure(array(p$a, r[p$v]), dimnames = fg$states[p$v])), logZ = ls) }

#' Belief propagation and mean-field approximation
#'
#' `belief_propagation()` sends all messages of a factor graph in parallel until they are stable. The result is exact if the graph is a tree; with cycles it is an approximation and need not converge.
#' `mean_field()` maximises the evidence lower bound over products of independent distributions by coordinate ascent.
#'
#' @param fg Factor graph.
#' @param evidence Named list of observed values.
#' @param type Sum-product or max-product algorithm.
#' @param damping Weight of the old message.
#' @param maxit,tol Largest number of iterations and tolerance.
#' @return List with the `marginals` (for `"max"`: max-marginals and the configuration `map`), `logZ` (Bethe approximation or lower bound), the `history` of the largest change or of the lower bound, `converged` and `iterations`; `belief_propagation()` also returns the `beliefs` of the factors.
#' @examples
#' W <- grid_graph(3, 3); e <- which(W == 1 & upper.tri(W), arr.ind = TRUE)
#' g <- pairwise_mrf(e, cbind(0, seq(-0.4, 0.4, length.out = 9)), 0.5 * diag(2))
#' c(exact = fg_exact(g)$logZ, bethe = belief_propagation(g)$logZ, bound = mean_field(g)$logZ)
#' @export
belief_propagation <- function(fg, evidence = list(), type = c("sum", "max"), damping = 0, maxit = 500, tol = 1e-10) { type <- match.arg(type); fg <- .fg_evidence(fg, evidence); r <- lengths(fg$states); v <- names(r); con <- vapply(fg$factors, function(f) length(f$v) == 0, NA); l0 <- sum(log(vapply(fg$factors[con], function(f) f$a[1], 0))); F <- fg$factors[!con]
  FUN <- if (type == "sum") sum else max; nf <- lapply(F, function(f) lapply(f$v, function(i) rep(1 / r[[i]], r[[i]]))); fn <- nf; inc <- lapply(setNames(v, v), function(i) do.call(rbind, lapply(seq_along(F), function(a) if (i %in% F[[a]]$v) c(a, match(i, F[[a]]$v))))); nrm <- function(x) { s <- sum(x); if (!is.finite(s) || s <= 0) stop("a message vanished"); x / s }
  with_msg <- function(a, skip) { f <- F[[a]]; A <- f$a; d <- dim(A); m <- 1; for (k in seq_along(d)) { if (k != skip) A <- A * rep(rep(nf[[a]][[k]], each = m), length.out = length(A)); m <- m * d[k] }; A }; h <- numeric(0); ok <- FALSE
  for (it in seq_len(maxit)) { ch <- 0; for (a in seq_along(F)) for (k in seq_along(F[[a]]$v)) { x <- nrm(as.vector(.fmarg(list(v = F[[a]]$v, a = with_msg(a, k)), F[[a]]$v[k], FUN))); x <- (1 - damping) * x + damping * fn[[a]][[k]]; ch <- max(ch, abs(x - fn[[a]][[k]])); fn[[a]][[k]] <- x }
    for (i in v) if (!is.null(I <- inc[[i]])) for (s in seq_len(nrow(I))) { x <- rep(1, r[[i]]); for (q in seq_len(nrow(I))[-s]) x <- x * fn[[I[q, 1]]][[I[q, 2]]]; nf[[I[s, 1]]][[I[s, 2]]] <- nrm(x) }; h[it] <- ch; if (ch < tol) { ok <- TRUE; break } }
  B <- lapply(setNames(v, v), function(i) { x <- rep(1, r[[i]]); I <- inc[[i]]; for (q in seq_len(NROW(I))) x <- x * fn[[I[q, 1]]][[I[q, 2]]]; .fg_named(nrm(x), fg$states[[i]]) }); FB <- lapply(seq_along(F), function(a) { x <- with_msg(a, 0); x / sum(x) })
  if (type == "max") return(list(marginals = B, map = vapply(v, function(i) fg$states[[i]][which.max(B[[i]])], ""), converged = ok, iterations = length(h), history = h)); xl <- function(p) sum(ifelse(p > 0, p * log(p), 0)); U <- sum(vapply(seq_along(F), function(a) { b <- FB[[a]]; sum(ifelse(b > 0, b * log(F[[a]]$a), 0)) - xl(b) }, 0)) + sum(vapply(v, function(i) (NROW(inc[[i]]) - 1) * xl(B[[i]]), 0))
  list(marginals = B, beliefs = lapply(seq_along(F), function(a) structure(array(FB[[a]], dim(F[[a]]$a)), dimnames = fg$states[F[[a]]$v])), logZ = U + l0, converged = ok, iterations = length(h), history = h) }

#' @rdname belief_propagation
#' @param start Optional list of starting distributions; `"random"` draws them.
#' @param seed Random seed.
#' @export
mean_field <- function(fg, evidence = list(), start = NULL, maxit = 1000, tol = 1e-10, seed = NULL) .with_seed(seed, { fg <- .fg_evidence(fg, evidence); r <- lengths(fg$states); v <- names(r); F <- lapply(fg$factors, function(f) list(v = f$v, a = log(pmax(f$a, 1e-300)))); inc <- lapply(setNames(v, v), function(i) which(vapply(F, function(f) i %in% f$v, NA)))
  Q <- if (is.list(start)) start[v] else lapply(r, function(k) { x <- if (identical(start, "random")) stats::rexp(k) else rep(1, k); x / sum(x) }); ex <- function(f, skip) { A <- f$a; d <- dim(A); if (!length(f$v)) return(A[1]); m <- 1; for (k in seq_along(d)) { if (f$v[k] != skip) A <- A * rep(rep(Q[[f$v[k]]], each = m), length.out = length(A)); m <- m * d[k] }; if (skip == "") sum(A) else as.vector(.fmarg(list(v = f$v, a = array(A, d)), skip)) }
  elbo <- function() sum(vapply(F, ex, 0, skip = "")) - sum(vapply(Q, function(q) sum(ifelse(q > 0, q * log(q), 0)), 0)); h <- elbo(); ok <- FALSE; for (it in seq_len(maxit)) { for (i in v) { l <- numeric(r[[i]]); for (a in inc[[i]]) l <- l + ex(F[[a]], i); l <- exp(l - max(l)); Q[[i]] <- l / sum(l) }; h <- c(h, elbo()); if (h[it + 1] - h[it] < tol) { ok <- TRUE; break } }
  list(marginals = mapply(.fg_named, Q, fg$states, SIMPLIFY = FALSE), logZ = h[length(h)], history = h, converged = ok, iterations = length(h) - 1) })

# ---- undirected graphs ------------------------------------------------------------------

#' Undirected graphs
#'
#' `grid_graph()` returns the adjacency matrix of a grid with four neighbours, `moral_graph()` connects the parents of every node of a directed graph and drops the directions, `graph_separates()` checks whether `given` separates `a` and `b`.
#'
#' @param nr,nc Numbers of rows and columns.
#' @param dag Directed acyclic graph, see [bn_dag()].
#' @param W Adjacency matrix.
#' @param a,b,given Vertices (names or numbers).
#' @return `grid_graph()` and `moral_graph()`: symmetric matrix with entries 0 and 1; `graph_separates()`: `TRUE` or `FALSE`.
#' @examples
#' W <- grid_graph(3, 3); graph_separates(W, 5, 1, c(2, 4, 6, 8)); graph_separates(W, 5, 1, c(2, 6))
#' @export
grid_graph <- function(nr, nc) { n <- nr * nc; W <- matrix(0, n, n); i <- row(matrix(0, nr, nc)); id <- matrix(seq_len(n), nr); a <- rbind(cbind(c(id[-nr, ]), c(id[-1, ])), cbind(c(id[, -nc]), c(id[, -1]))); W[a] <- 1; W + t(W) }
#' @rdname grid_graph
#' @export
moral_graph <- function(dag) { A <- unclass(dag); M <- (A | t(A)) * 1; for (j in colnames(A)) { p <- .pa(A, j); M[p, p] <- 1 }; diag(M) <- 0; M }
#' @rdname grid_graph
#' @export
graph_separates <- function(W, a, b, given = NULL) { W <- as.matrix(W) != 0; id <- function(s) if (is.character(s)) match(s, rownames(W)) else s; a <- id(a); b <- id(b); g <- id(given); if (anyNA(c(a, b, g))) stop("unknown vertices"); if (length(intersect(c(a, b), g)) || length(intersect(a, b))) stop("the sets must be disjoint"); s <- a; repeat { n <- setdiff(union(s, which(colSums(W[s, , drop = FALSE]) > 0)), g); if (length(n) == length(s)) return(!any(b %in% s)); s <- n } }

#' Ising models
#'
#' Distribution `p(x) = exp(sum(h * x) + sum_{i<j} J[i, j] x_i x_j) / Z` for `x_i` in {-1, 1}. `ising_exact()` enumerates all configurations (at most 20 vertices), `ising_sample()` is a Gibbs sampler that updates vertices without common edges together and runs `chains` in parallel,
#' `ising_fit()` estimates the parameters by maximum pseudo-likelihood, maximum likelihood (enumeration) or contrastive divergence.
#'
#' @param J Symmetric matrix of interactions.
#' @param h Vector of external fields.
#' @param n Number of stored draws per chain.
#' @param burn,thin Number of discarded sweeps and sweeps between stored draws.
#' @param chains Number of chains.
#' @param start Starting values: random, all -1 or all 1.
#' @param seed Random seed.
#' @return `ising_exact()`: `logZ`, `mean`, `second` (matrix of E(x_i x_j)). `ising_sample()`: matrix of draws with attribute `chain`. `ising_fit()`: `h`, `J`, the `loglik` (if it can be computed) and `converged`.
#' @examples
#' J <- 0.3 * grid_graph(3, 3); x <- ising_sample(J, rep(0.1, 9), 2000, seed = 1)
#' round(rbind(exact = ising_exact(J, 0.1)$mean, gibbs = colMeans(x)), 2)
#' f <- ising_fit(x, graph = grid_graph(3, 3)); range(f$J[J > 0])
#' @export
ising_exact <- function(J, h = 0) { .check_J(J); p <- nrow(J); if (p > 20) stop("too many vertices"); h <- rep_len(h, p); J <- J * 1; diag(J) <- 0; q <- min(p, 14); X <- as.matrix(expand.grid(rep(list(c(-1, 1)), q))); dimnames(X) <- NULL; e1 <- drop(X %*% h[seq_len(q)]) + rowSums((X %*% J[seq_len(q), seq_len(q)]) * X) / 2; R <- if (p > q) as.matrix(expand.grid(rep(list(c(-1, 1)), p - q))) else matrix(0, 1, 0); r <- q + seq_len(p - q)
  L <- lapply(seq_len(nrow(R)), function(i) { y <- R[i, ]; e <- e1 + drop(X %*% (J[seq_len(q), r, drop = FALSE] %*% y)) + sum(h[r] * y) + sum(J[r, r] * tcrossprod(y)) / 2; m <- max(e); w <- exp(e - m); s <- sum(w); w <- w / s; a <- colSums(w * X); list(l = m + log(s), m = c(a, y), S = rbind(cbind(crossprod(X, w * X), tcrossprod(a, y)), cbind(tcrossprod(y, a), tcrossprod(y)))) })
  l <- vapply(L, `[[`, 0, "l"); Z <- .log_sum_exp(l); w <- exp(l - Z); list(logZ = Z, mean = unname(Reduce(`+`, Map(function(a, b) a$m * b, L, w))), second = unname(Reduce(`+`, Map(function(a, b) a$S * b, L, w)))) }

.check_J <- function(J) if (!isSymmetric(unname(J))) stop("'J' must be a symmetric matrix")
.colouring <- function(W) { p <- nrow(W); k <- integer(p); for (i in seq_len(p)) { u <- k[W[i, ] != 0]; k[i] <- min(setdiff(seq_len(length(u) + 1), u)) }; split(seq_len(p), k) }
#' @rdname ising_exact
#' @export
ising_sample <- function(J, h = 0, n = 1000, burn = 200, thin = 1, chains = 1, start = c("random", "down", "up"), seed = NULL) .with_seed(seed, { .check_J(J); p <- nrow(J); h <- rep_len(h, p); diag(J) <- 0; g <- .colouring(J); start <- match.arg(start); X <- matrix(switch(start, random = sample(c(-1, 1), chains * p, TRUE), down = -1, up = 1), chains, p); D <- matrix(0L, n * chains, p)
  dg <- max(rowSums(J != 0), 1); sparse <- dg * 10 < p; if (sparse) { nb <- matrix(1L, p, dg); wt <- matrix(0, p, dg); for (i in seq_len(p)) { k <- which(J[i, ] != 0); nb[i, seq_along(k)] <- k; wt[i, seq_along(k)] <- J[i, k] } }                      # sums over the neighbours only
  field <- function(s) { if (!sparse) return(X %*% J[, s, drop = FALSE]); e <- 0; for (d in seq_len(dg)) e <- e + X[, nb[s, d], drop = FALSE] * rep(wt[s, d], each = chains); e }
  for (t in seq_len(burn + n * thin)) { for (s in g) { eta <- field(s) + rep(h[s], each = chains); X[, s] <- 2 * (stats::runif(length(eta)) < stats::plogis(2 * eta)) - 1 }; if (t > burn && (t - burn) %% thin == 0) D[(seq_len(chains) - 1) * n + (t - burn) / thin, ] <- X }; structure(D, chain = rep(seq_len(chains), each = n)) })

#' @rdname ising_exact
#' @param x Matrix with entries -1 and 1.
#' @param method Estimation method.
#' @param graph Adjacency matrix of the allowed interactions; all pairs by default.
#' @param l2 Ridge penalty of the interactions.
#' @param steps,sweeps,lr Number of iterations, Gibbs sweeps per iteration and learning rate of contrastive divergence.
#' @export
ising_fit <- function(x, method = c("pseudo", "ml", "cd"), graph = NULL, l2 = 0, steps = 500, sweeps = 1, lr = 0.1, seed = NULL) .with_seed(seed, { method <- match.arg(method); X <- unname(as.matrix(x)); if (!all(X %in% c(-1, 1))) stop("the entries of 'x' must be -1 or 1"); storage.mode(X) <- "double"; n <- nrow(X); p <- ncol(X); if (is.null(graph)) graph <- 1 - diag(p); U <- which(graph != 0 & upper.tri(graph)); m <- colMeans(X); S <- crossprod(X) / n; mk <- function(q) { J <- matrix(0, p, p); J[U] <- q[-seq_len(p)]; J + t(J) }
  if (method == "ml" && p > 14) stop("maximum likelihood by enumeration needs at most 14 variables"); lcosh <- function(a) abs(a) + log1p(exp(-2 * abs(a)))
  if (method == "cd") { q <- numeric(p + length(U)); g <- NULL; avg <- q; for (t in seq_len(steps)) { J <- mk(q); if (is.null(g)) g <- .colouring(graph); Y <- X; for (s in seq_len(sweeps)) for (u in g) { eta <- Y %*% J[, u, drop = FALSE] + rep(q[u], each = n); Y[, u] <- 2 * (stats::runif(length(eta)) < stats::plogis(2 * eta)) - 1 }; q <- q + lr * (c(m, S[U]) - c(colMeans(Y), (crossprod(Y) / n)[U]) - c(rep(0, p), l2 * q[-seq_len(p)])); if (t > steps / 2) avg <- avg + q / (steps - floor(steps / 2)) }; q <- avg; ok <- NA } else {
    f <- if (method == "pseudo") function(q) { eta <- X %*% mk(q) + rep(q[seq_len(p)], each = n); -sum(X * eta - lcosh(eta) - log(2)) / n + l2 / 2 * sum(q[-seq_len(p)]^2) } else function(q) { e <- ising_exact(mk(q), q[seq_len(p)]); e$logZ - sum(q * c(m, S[U])) + l2 / 2 * sum(q[-seq_len(p)]^2) }
    g <- if (method == "pseudo") function(q) { R <- X - tanh(X %*% mk(q) + rep(q[seq_len(p)], each = n)); G <- crossprod(R, X) / n; -c(colMeans(R), (G + t(G))[U]) + c(rep(0, p), l2 * q[-seq_len(p)]) } else function(q) { e <- ising_exact(mk(q), q[seq_len(p)]); c(e$mean, e$second[U]) - c(m, S[U]) + c(rep(0, p), l2 * q[-seq_len(p)]) }
    o <- stats::optim(numeric(p + length(U)), f, g, method = "BFGS", control = list(maxit = 1000, reltol = 1e-13)); q <- o$par; ok <- o$convergence == 0 }
  J <- mk(q); list(h = q[seq_len(p)], J = J, loglik = if (p <= 14) n * (sum(q * c(m, S[U])) - ising_exact(J, q[seq_len(p)])$logZ) else NA_real_, method = method, converged = ok) })

#' Restoration of binary images
#'
#' Energy `lambda * sum((y - x)^2) + eta * sum(x_i != x_j)` over neighbouring pixels of an image with entries -1 and 1. `"map"` computes the minimiser by the total-variation relaxation, whose dual gives a lower `bound` of the energy;
#' `"icm"` changes single pixels until no change lowers the energy, `"gibbs"` and `"meanfield"` approximate the marginal probabilities.
#'
#' @param y Matrix with the observed image.
#' @param x Matrix with entries -1 and 1.
#' @param eta,lambda Weights of the smoothness and the data term.
#' @param method Algorithm.
#' @param maxit,tol Largest number of iterations and tolerance of the gap between energy and bound.
#' @param burn Number of discarded sweeps of the Gibbs sampler; `maxit` sweeps are used.
#' @param seed Random seed.
#' @return List with the restored image `x`, its `energy`, the lower `bound` (`"map"`) and the probabilities `prob` of the value 1.
#' @examples
#' x <- matrix(-1, 20, 20); x[6:15, 6:15] <- 1; set.seed(1); y <- x + rnorm(400, sd = 1)
#' f <- mrf_denoise(y, eta = 1.5, lambda = 0.5); c(f$energy, f$bound, mean(f$x != x), mean(sign(y) != x))
#' @export
mrf_denoise <- function(y, eta = 1, lambda = 1, method = c("map", "icm", "gibbs", "meanfield"), maxit = NULL, tol = 1e-6, burn = 100, seed = NULL) .with_seed(seed, { method <- match.arg(method); y <- unname(as.matrix(y)); nr <- nrow(y); nc <- ncol(y); if (min(nr, nc) < 2) stop("the image needs two rows and columns"); z0 <- matrix(0, 1, nc); z1 <- matrix(0, nr, 1); nb <- function(x) rbind(x[-1, , drop = FALSE], z0) + rbind(z0, x[-nr, , drop = FALSE]) + cbind(x[, -1, drop = FALSE], z1) + cbind(z1, x[, -nc, drop = FALSE]); M <- (row(y) + col(y)) %% 2 == 0; prob <- NULL; bound <- NULL; it <- 0
  if (is.null(maxit)) maxit <- c(map = 20000, icm = 1000, gibbs = 1000, meanfield = 1000)[[method]]
  if (method == "map") { c0 <- lambda * ((y - 1)^2 - (y + 1)^2); base <- lambda * sum((y + 1)^2); d1 <- function(u) u[-1, ] - u[-nr, ]; d2 <- function(u) u[, -1] - u[, -nc]; dt <- function(a, b) rbind(z0, a) - rbind(a, z0) + cbind(z1, b) - cbind(b, z1); cl <- function(v) pmin(pmax(v, -eta), eta); a <- A <- matrix(0, nr - 1, nc); b <- B <- matrix(0, nr, nc - 1); tk <- 1; best <- list(e = Inf); bound <- -Inf
    for (it in seq_len(maxit)) { w <- -c0 - dt(A, B); a1 <- cl(A + d1(w) / 8); b1 <- cl(B + d2(w) / 8); t1 <- (1 + sqrt(1 + 4 * tk^2)) / 2; A <- a1 + (tk - 1) / t1 * (a1 - a); B <- b1 + (tk - 1) / t1 * (b1 - b); a <- a1; b <- b1; tk <- t1
      if (it %% 10 == 0 || it == maxit) { g <- c0 + dt(a, b); bound <- max(bound, base + sum(pmin(g, 0))); x <- ifelse(g < 0, 1, -1); e <- mrf_energy(x, y, eta, lambda); if (e < best$e) best <- list(e = e, x = x); if (best$e - bound < tol * max(1, abs(bound))) break } }; x <- best$x } else if (method == "icm") { x <- ifelse(y >= 0, 1, -1); repeat { it <- it + 1; o <- x; for (s in list(M, !M)) { f <- 4 * lambda * y + eta * nb(x); x[s] <- ifelse(f[s] > 0, 1, ifelse(f[s] < 0, -1, x[s])) }; if (identical(o, x) || it >= maxit) break } } else if (method == "gibbs") {
      x <- ifelse(y >= 0, 1, -1); P <- 0 * y; for (it in seq_len(burn + maxit)) { for (s in list(M, !M)) { q <- stats::plogis(4 * lambda * y + eta * nb(x)); x[s] <- 2 * (stats::runif(sum(s)) < q[s]) - 1; if (it > burn) P[s] <- P[s] + q[s] } }; prob <- P / maxit; x <- ifelse(prob > 0.5, 1, -1) } else { m <- tanh(2 * lambda * y); for (it in seq_len(maxit)) { o <- m; for (s in list(M, !M)) m[s] <- tanh(2 * lambda * y + eta / 2 * nb(m))[s]; if (max(abs(m - o)) < tol) break }; prob <- (1 + m) / 2; x <- ifelse(prob > 0.5, 1, -1) }
  list(x = x, energy = mrf_energy(x, y, eta, lambda), bound = bound, prob = prob, iterations = it) })

#' @rdname mrf_denoise
#' @export
mrf_energy <- function(x, y, eta = 1, lambda = 1) lambda * sum((y - x)^2) + eta * (sum(x[-1, ] != x[-nrow(x), ]) + sum(x[, -1] != x[, -ncol(x)]))

#' Graphical lasso
#'
#' `graph_lasso()` minimises `-log det Q + sum(S * Q) + lambda * sum(abs(Q[i != j]))` by block coordinate descent. `graph_select()` fits a sequence of penalties and chooses one with the extended Bayesian information criterion.
#'
#' @param S Covariance matrix.
#' @param lambda Penalty; for `graph_select()` an optional decreasing sequence.
#' @param tol,maxit Tolerance and largest number of sweeps.
#' @return `graph_lasso()`: the precision matrix `Q`, its inverse `Sigma`, the partial correlations `pcor`, the number of `edges`, the `objective` and the largest violation `kkt` of the optimality conditions.
#'   `graph_select()`: the `table` with `lambda`, `edges`, `loglik` and `ebic`, the selected `fit` and all `fits`.
#' @examples
#' Q <- diag(5); Q[cbind(1:4, 2:5)] <- Q[cbind(2:5, 1:4)] <- 0.4; set.seed(1)
#' x <- matrix(rnorm(1000), 200) %*% chol(solve(Q)); f <- graph_select(x); which(f$fit$Q != 0 & upper.tri(Q), arr.ind = TRUE)
#' @export
graph_lasso <- function(S, lambda, tol = 1e-8, maxit = 1000) { S <- unname(as.matrix(S)); p <- nrow(S); if (lambda < 0) stop("'lambda' must be non-negative"); W <- S; B <- matrix(0, p, p); if (lambda == 0) Q <- solve(S) else { if (p > 1) { sc <- mean(abs(S[upper.tri(S)])) + 1e-12; W[upper.tri(W) | lower.tri(W)] <- 0; W <- S * 0; diag(W) <- diag(S)
      for (it in seq_len(maxit)) { W0 <- W; for (j in seq_len(p)) { V <- W[-j, -j, drop = FALSE]; s <- S[-j, j]; b <- B[-j, j]; r <- s - drop(V %*% b); repeat { mx <- 0; for (k in seq_len(p - 1)) { o <- b[k]; u <- r[k] + V[k, k] * o; n <- sign(u) * max(abs(u) - lambda, 0) / V[k, k]; if (n != o) { r <- r - V[, k] * (n - o); b[k] <- n; mx <- max(mx, abs(n - o) * V[k, k]) } }; if (mx < tol * sc) break }; B[-j, j] <- b; W[-j, j] <- W[j, -j] <- drop(V %*% b) }; if (max(abs(W - W0)) < tol * sc * 10) break } }
    Q <- matrix(0, p, p); for (j in seq_len(p)) { q <- 1 / (W[j, j] - sum(W[-j, j] * B[-j, j])); Q[j, j] <- q; Q[-j, j] <- -q * B[-j, j] }; Z <- Q == 0 | t(Q) == 0; Q <- (Q + t(Q)) / 2; Q[Z] <- 0 }
  E <- eigen(Q, TRUE, TRUE)$values; if (min(E) <= 0) stop("no positive definite solution was found"); Sig <- solve(Q); O <- row(S) != col(S); G <- S - Sig; k <- max(abs(diag(G)), if (p > 1) ifelse(Q[O] != 0, abs(G[O] + lambda * sign(Q[O])), pmax(abs(G[O]) - lambda, 0)) else 0); P <- -Q / sqrt(tcrossprod(diag(Q))); diag(P) <- 1
  list(Q = Q, Sigma = Sig, pcor = P, edges = sum(Q[upper.tri(Q)] != 0), objective = -sum(log(E)) + sum(S * Q) + lambda * sum(abs(Q[O])), kkt = k, lambda = lambda) }

#' @rdname graph_lasso
#' @param x Data matrix; the variables are standardised.
#' @param nlambda Number of penalties.
#' @param ratio Ratio of the smallest and the largest penalty.
#' @param gamma Parameter of the extended criterion; 0 gives the usual criterion.
#' @export
graph_select <- function(x, lambda = NULL, nlambda = 20, ratio = 0.05, gamma = 0.5) { X <- as.matrix(x); n <- nrow(X); p <- ncol(X); S <- stats::cor(X); mx <- max(abs(S[upper.tri(S)])); if (is.null(lambda)) lambda <- exp(seq(log(mx), log(ratio * mx), length.out = nlambda)); F <- lapply(lambda, function(l) graph_lasso(S, l)); L <- vapply(F, function(f) n / 2 * (as.numeric(determinant(f$Q)$modulus) - sum(S * f$Q) - p * log(2 * pi)), 0); k <- vapply(F, `[[`, 0L, "edges"); e <- -2 * L + k * log(n) + 4 * gamma * k * log(p)
  list(table = data.frame(lambda = lambda, edges = k, loglik = L, ebic = e), best = which.min(e), fit = F[[which.min(e)]], fits = F) }

# ---- conditional random fields ----------------------------------------------------------

#' Linear-chain conditional random fields
#'
#' Models the distribution of a sequence of labels given the features of the whole sequence. With `normalize = "global"` the model is a conditional random field; `"local"` normalises the distribution of every label given the previous one (maximum-entropy Markov model); `"none"` ignores the sequence (multinomial logistic regression).
#' The penalised conditional likelihood is maximised by BFGS with exact gradients; the features are standardised and all parameters are penalised.
#'
#' @param formula,data Model formula and data; rows are in temporal order within a sequence.
#' @param group Name of the column that identifies the sequences.
#' @param l2 Ridge penalty (added to the negative log-likelihood of all sequences as `l2 / 2 * sum(theta^2)`).
#' @param normalize Type of the normalisation.
#' @param maxit Largest number of iterations.
#' @return Object of class `omniml_crf` with the `weights` (label x feature, scale of the standardised features), the `transition` and `start` scores, the conditional log-likelihood `loglik`, the penalised `objective` and `converged`. `predict()` returns the most probable label of every position (`"class"`), the most probable sequence (`"path"`), the marginal probabilities (`"prob"`) or the conditional log-likelihood of the labels in `newdata` by sequence (`"loglik"`).
#' @examples
#' d <- sim_sequences(20, 30, seed = 1); f <- crf(y ~ x1 + x2, d, "id")
#' round(f$transition, 2); mean(predict(f, sim_sequences(20, 30, seed = 2)) == sim_sequences(20, 30, seed = 2)$y)
#' @export
crf <- function(formula, data, group, l2 = 1, normalize = c("global", "local", "none"), maxit = 500) { normalize <- match.arg(normalize); if (!group %in% names(data)) stop("unknown column in 'group'"); fr <- data[setdiff(names(data), group)]; mf <- stats::model.frame(formula, fr, na.action = stats::na.fail); y <- factor(stats::model.response(mf)); lev <- levels(y); tt <- stats::delete.response(stats::terms(mf)); X <- stats::model.matrix(tt, mf); xl <- stats::.getXlevels(tt, mf); X <- X[, colnames(X) != "(Intercept)", drop = FALSE]; ce <- colMeans(X); sc <- apply(X, 2, stats::sd); sc[sc == 0] <- 1; Z <- cbind(`(Intercept)` = 1, sweep(sweep(X, 2, ce), 2, sc, "/"))
  K <- length(lev); p <- ncol(Z); n <- nrow(Z); S <- .chain_index(data[[group]], n); yi <- as.integer(y); Y <- diag(K)[yi, , drop = FALSE]; pv <- .chain_prev(S, n); w <- which(!is.na(pv)); N <- matrix(0, K, K); N[] <- table(factor(yi[pv[w]], seq_len(K)), factor(yi[w], seq_len(K))); F <- crossprod(Y, Z); s1 <- colSums(Y[S$first, , drop = FALSE]); q <- K * p + (normalize != "none") * (K * K + K); sp <- function(b) list(W = matrix(b[seq_len(K * p)], K), A = if (normalize == "none") matrix(0, K, K) else matrix(b[K * p + seq_len(K * K)], K), s = if (normalize == "none") numeric(K) else b[K * p + K * K + seq_len(K)])
  ev <- function(b) { t <- sp(b); L <- Z %*% t(t$W); if (normalize == "global") { m <- max(t$A); e <- .chain_fb(L, exp(t$A - m), exp(t$s), S); lz <- e$loglik + m * length(w); G <- e$smooth; xi <- e$xi; g1 <- colSums(G[S$first, , drop = FALSE]); v <- sum(L[cbind(seq_len(n), yi)]) + sum(N * t$A) + sum(t$s * s1) - lz } else { L[S$first, ] <- sweep(L[S$first, , drop = FALSE], 2, t$s, "+"); L[w, ] <- L[w, , drop = FALSE] + t$A[yi[pv[w]], , drop = FALSE]; G <- .softmax(L); v <- sum(log(pmax(G[cbind(seq_len(n), yi)], 1e-300))); xi <- matrix(0, K, K); if (normalize == "local") { u <- rowsum(G[w, , drop = FALSE], yi[pv[w]]); xi[as.integer(rownames(u)), ] <- u }; g1 <- colSums(G[S$first, , drop = FALSE]) }
    g <- c(F - crossprod(G, Z), if (normalize != "none") c(N - xi, s1 - g1)); list(v = v, f = -v + l2 / 2 * sum(b^2), g = -g + l2 * b) }
  last <- list(b = NULL); at <- function(b) { if (!identical(b, last$b)) { last <<- ev(b); last$b <<- b }; last }; o <- stats::optim(numeric(q), function(b) at(b)$f, function(b) at(b)$g, method = if (q > 300) "L-BFGS-B" else "BFGS", control = if (q > 300) list(maxit = maxit, factr = 10) else list(maxit = maxit, reltol = 1e-13)); t <- sp(o$par); e <- ev(o$par)
  dimnames(t$W) <- list(lev, colnames(Z)); dimnames(t$A) <- list(from = lev, to = lev); names(t$s) <- lev; structure(list(weights = t$W, transition = t$A, start = t$s, loglik = e$v, objective = o$value, gradient = max(abs(e$g)), converged = o$convergence == 0, normalize = normalize, l2 = l2, group = group, response = .response_name(formula), levels = lev, terms = tt, xlev = xl, center = ce, scale = sc), class = "omniml_crf") }
.chain_prev <- function(S, n) { p <- rep(NA_integer_, n); if (ncol(S$I) > 1) { i <- as.vector(S$I[, -1]); j <- as.vector(S$I[, -ncol(S$I)]); k <- !is.na(i); p[i[k]] <- j[k] }; p }

#' @rdname crf
#' @param object Fitted model.
#' @param newdata Data with the features and the sequence identifier.
#' @param type Type of the prediction.
#' @param ... Not used.
#' @export
predict.omniml_crf <- function(object, newdata, type = c("class", "path", "prob", "loglik"), ...) { type <- match.arg(type); if (!object$group %in% names(newdata)) stop("the column '", object$group, "' is missing"); X <- stats::model.matrix(object$terms, stats::model.frame(object$terms, newdata, xlev = object$xlev, na.action = stats::na.fail)); X <- X[, colnames(X) != "(Intercept)", drop = FALSE]; Z <- cbind(1, sweep(sweep(X, 2, object$center), 2, object$scale, "/")); n <- nrow(Z); K <- length(object$levels); S <- .chain_index(newdata[[object$group]], n); L <- unname(Z %*% t(object$weights)); A <- unname(object$transition); s <- unname(object$start); lab <- function(z) factor(object$levels[z], object$levels); pv <- .chain_prev(S, n); w <- which(!is.na(pv))
  lN <- NULL; if (object$normalize == "local") { lN <- .lse_mat(L, A); L0 <- L; f <- S$first; L[f, ] <- sweep(L[f, , drop = FALSE], 2, s, "+"); L[f, ] <- L[f, , drop = FALSE] - .lse(L[f, , drop = FALSE]); s <- numeric(K) }; if (type == "path") return(lab(.chain_viterbi(L, A, s, S, lN)$path))
  if (type == "loglik") { yi <- match(as.character(newdata[[object$response]]), object$levels); if (anyNA(yi)) stop("unknown labels"); v <- L[cbind(seq_len(n), yi)]; v[S$first] <- v[S$first] + s[yi[S$first]]; v[w] <- v[w] + A[cbind(yi[pv[w]], yi[w])]; if (!is.null(lN)) v[w] <- v[w] - lN[cbind(w, yi[pv[w]])]; g <- as.character(newdata[[object$group]]); u <- tapply(v, factor(g, unique(g)), sum); if (is.null(lN)) { m <- max(A); e <- .chain_fb(L, exp(A - m), exp(s), S, FALSE)$by_sequence; u <- u - (e[names(u)] + m * (as.vector(table(factor(g, names(u)))) - 1)) }; return(c(u)) }
  if (is.null(lN)) P <- .chain_fb(L, exp(A - max(A)), exp(s), S)$smooth else { P <- matrix(0, n, K); P[S$first, ] <- exp(L[S$first, , drop = FALSE]); for (t in seq_along(S$active)[-1]) { i <- S$I[seq_len(S$active[t]), t]; j <- S$I[seq_len(S$active[t]), t - 1]; q <- P[j, , drop = FALSE] * exp(-lN[i, , drop = FALSE] + (m <- L[cbind(i, max.col(L[i, , drop = FALSE], "first"))])); P[i, ] <- (q %*% exp(A)) * exp(L[i, , drop = FALSE] - m) } }
  colnames(P) <- object$levels; if (type == "prob") P else lab(max.col(P, "first")) }
.lse_mat <- function(L, A) matrix(vapply(seq_len(nrow(A)), function(j) .lse(sweep(L, 2, A[j, ], "+")), numeric(nrow(L))), nrow(L))

#' @export
print.omniml_crf <- function(x, ...) { cat(switch(x$normalize, global = "Linear-chain conditional random field", `local` = "Maximum-entropy Markov model", none = "Multinomial logistic regression"), " with ", length(x$levels), " labels and ", ncol(x$weights) - 1, " features\n  conditional log-likelihood ", format(round(x$loglik, 2), nsmall = 2), "\n", sep = ""); if (x$normalize != "none") { cat("  transition scores:\n"); print(round(x$transition, 2)) }; invisible(x) }

#' Simulated labelled sequences
#'
#' Three labels follow a Markov chain; `x1` and `x2` have label-specific means. `copies` further features repeat `x1` with a small error, so the features are not independent given the label.
#'
#' @param n Number of sequences.
#' @param length Length of the sequences.
#' @param stay Probability that the label does not change.
#' @param sep Distance of the means.
#' @param copies Number of copies of `x1`.
#' @param seed Random seed.
#' @return Data frame with `id`, `time`, `y` (levels a, b, c) and the features.
#' @examples
#' head(sim_sequences(2, 5, copies = 1, seed = 1))
#' @export
sim_sequences <- function(n = 50, length = 30, stay = 0.85, sep = 1.5, copies = 0, seed = NULL) .with_seed(seed, { A <- matrix((1 - stay) / 2, 3, 3); diag(A) <- stay; d <- hmm_sample(hmm_model(rep(1 / 3, 3), A, mean = sep * rbind(c(0, 0), c(1, 0), c(0.5, 0.9)), sd = matrix(1, 3, 2)), length, n); r <- data.frame(id = d$group, time = d$time, y = factor(letters[d$state], letters[1:3]), x1 = d$x1, x2 = d$x2); for (j in seq_len(copies)) r[[paste0("x", j + 2)]] <- d$x1 + stats::rnorm(nrow(d), sd = 0.3); r })

# ---- approximate inference --------------------------------------------------------------

.logp_mat <- function(logp, z) { v <- logp(z); if (!is.numeric(v) || length(v) != nrow(z)) stop("the log-density must return one value per row of its argument"); v[is.nan(v)] <- -Inf; v }

#' Importance sampling
#'
#' @param logp Function: logarithm of the unnormalised target density for the rows of a matrix.
#' @param rq Function of `n` that returns a matrix of draws of the proposal distribution.
#' @param logq Function: logarithm of the density of the proposal.
#' @param n Number of draws.
#' @param seed Random seed.
#' @return List with the draws `z`, the normalised `weights`, the effective sample size `ess`, the estimate `logZ` of the logarithm of the normalising constant with its approximate standard error `se_logZ`, and `mean` and `cov` of the target.
#' @examples
#' f <- importance_sample(function(z) -z[, 1]^2 / 2, function(n) matrix(rt(n, 4)), function(z) dt(z[, 1], 4, log = TRUE), 5000, 1)
#' c(f$logZ, log(2 * pi) / 2, f$ess)
#' @export
importance_sample <- function(logp, rq, logq, n = 10000, seed = NULL) .with_seed(seed, { z <- as.matrix(rq(n)); l <- .logp_mat(logp, z) - .logp_mat(logq, z); if (all(l == -Inf)) stop("all weights are zero"); m <- max(l); w <- exp(l - m); W <- w / sum(w); mu <- colSums(W * z); list(z = z, weights = W, ess = 1 / sum(W^2), logZ = m + log(mean(w)), se_logZ = stats::sd(w) / mean(w) / sqrt(n), mean = mu, cov = crossprod(sweep(z, 2, mu) * sqrt(W))) })

#' Random-walk Metropolis algorithm
#'
#' Runs several chains in parallel; the scale of the normal proposals is adapted during the warm-up. `mcmc_summary()` returns moments, the effective sample size (initial monotone sequence of the autocorrelations of all chains) and the split potential scale reduction factor.
#'
#' @param logp Function: logarithm of the unnormalised density for the rows of a matrix.
#' @param init Matrix of starting values: one row per chain.
#' @param n Number of draws per chain after the warm-up.
#' @param burn Length of the warm-up.
#' @param sd Standard deviations of the proposals.
#' @param adapt Adapt the scale of the proposals during the warm-up?
#' @param seed Random seed.
#' @return `mcmc()`: list with the array `draws` (draw x chain x variable), the rates of `acceptance` and the final `scale`.
#' @examples
#' f <- mcmc(function(z) -rowSums(z^2) / 2, matrix(c(-5, 0, 5, 10, 5, -5, 0, 5), 4), 2000, seed = 1)
#' mcmc_summary(f$draws)
#' @export
mcmc <- function(logp, init, n = 2000, burn = 1000, sd = 1, adapt = TRUE, seed = NULL) .with_seed(seed, { z <- as.matrix(init); C <- nrow(z); d <- ncol(z); sd <- rep_len(sd, d); l <- .logp_mat(logp, z); if (any(!is.finite(l))) stop("the density is zero at a starting value"); D <- array(0, c(n, C, d), list(NULL, NULL, colnames(z))); s <- rep(2.4 / sqrt(d), C); acc <- numeric(C)
  for (t in seq_len(burn + n)) { y <- z + matrix(stats::rnorm(C * d), C) * tcrossprod(s, sd); ly <- .logp_mat(logp, y); ap <- pmin(1, exp(ly - l)); k <- stats::runif(C) < ap; z[k, ] <- y[k, ]; l[k] <- ly[k]; if (t <= burn) { if (adapt) s <- s * exp((ap - 0.3) / t^0.6) } else { acc <- acc + k; D[t - burn, , ] <- z } }
  list(draws = D, acceptance = acc / n, scale = s) })

#' @rdname mcmc
#' @param draws Array (draw x chain x variable) or matrix (draw x chain).
#' @export
mcmc_summary <- function(draws) { if (length(dim(draws)) < 3) draws <- array(as.matrix(draws), c(NROW(draws), NCOL(draws), 1)); n <- dim(draws)[1]; C <- dim(draws)[2]; one <- function(X) { X <- matrix(X, n); h <- n %/% 2; Y <- cbind(X[seq_len(h), ], X[n - h + seq_len(h), ]); W <- mean(apply(Y, 2, stats::var)); if (W == 0) return(c(mean = mean(X), sd = 0, mcse = NA, ess = NA, rhat = NA)); V <- (h - 1) / h * W + stats::var(colMeans(Y))
    a <- rowMeans(vapply(seq_len(ncol(Y)), function(j) stats::acf(Y[, j], lag.max = h - 1, type = "covariance", plot = FALSE)$acf[, 1, 1], numeric(h))) * h / (h - 1); r <- 1 - (W - a) / V; r[1] <- 1; m <- length(r) %/% 2; G <- r[2 * seq_len(m) - 1] + r[2 * seq_len(m)]; k <- which(G <= 0)[1]; G <- G[seq_len(if (is.na(k)) m else k - 1)]; tau <- max(2 * sum(cummin(G)) - 1, 1 / log10(n * C)); e <- n * C / tau; s <- stats::sd(X); c(mean = mean(X), sd = s, mcse = s / sqrt(e), ess = e, rhat = sqrt(V / W)) }
  R <- t(vapply(seq_len(dim(draws)[3]), function(j) one(draws[, , j]), numeric(5))); rownames(R) <- dimnames(draws)[[3]] %||% paste0("z", seq_len(nrow(R))); R }

#' Laplace approximation and Gaussian variational inference
#'
#' `laplace_approx()` uses the mode and the curvature of the log-density. `vi_gaussian()` maximises the evidence lower bound over normal distributions with diagonal (`"meanfield"`) or full covariance matrix by stochastic gradients with reparameterised draws; the gradients of `logp` are computed numerically.
#'
#' @param logp Function: logarithm of the unnormalised density for the rows of a matrix.
#' @param init Starting value.
#' @param type Family of the approximation.
#' @param steps,samples,lr Number of iterations, draws per iteration and initial learning rate.
#' @param seed Random seed.
#' @return List with `mean`, `cov` and the approximation `logZ` of the logarithm of the normalising constant (for `vi_gaussian()` the lower bound, estimated with 10000 draws, with the `history`).
#' @examples
#' S <- matrix(c(1, 0.8, 0.8, 1), 2); P <- solve(S); lp <- function(z) -rowSums((z %*% P) * z) / 2
#' laplace_approx(lp, c(1, 1))$cov; diag(vi_gaussian(lp, c(1, 1), seed = 1)$cov); 1 / diag(P)
#' @export
laplace_approx <- function(logp, init) { f <- function(z) { v <- -.logp_mat(logp, matrix(z, 1)); if (is.finite(v)) v else 1e300 }; o <- stats::optim(init, f, method = "BFGS", control = list(reltol = 1e-14, maxit = 1000)); H <- stats::optimHess(o$par, f); V <- tryCatch(chol2inv(chol(H)), error = function(e) stop("the curvature at the mode is not positive definite")); if (!is.null(names(init))) dimnames(V) <- rep(list(names(init)), 2); list(mean = o$par, cov = V, logZ = -o$value + length(init) / 2 * log(2 * pi) + as.numeric(determinant(V)$modulus) / 2) }

#' @rdname laplace_approx
#' @export
vi_gaussian <- function(logp, init, type = c("meanfield", "full"), steps = 2000, samples = 10, lr = 0.05, seed = NULL) .with_seed(seed, { type <- match.arg(type); d <- length(init); lt <- if (type == "full") which(lower.tri(diag(d))) else integer(0); p <- c(init, rep(log(0.5), d), numeric(length(lt))); m <- v <- 0 * p; h <- numeric(steps); mk <- function(p) { L <- diag(exp(p[d + seq_len(d)]), d); L[lt] <- p[-seq_len(2 * d)]; L }; avg <- 0 * p; na <- 0; e0 <- 1e-4
  for (t in seq_len(steps)) { L <- mk(p); E <- matrix(stats::rnorm(samples * d), samples); z <- E %*% t(L) + rep(p[seq_len(d)], each = samples); Q <- z[rep(seq_len(samples), 2 * d), , drop = FALSE]; for (j in seq_len(d)) { i <- (j - 1) * samples + seq_len(samples); Q[i, j] <- Q[i, j] + e0; i <- i + d * samples; Q[i, j] <- Q[i, j] - e0 }; l <- .logp_mat(logp, Q); G <- matrix(l[seq_len(samples * d)] - l[samples * d + seq_len(samples * d)], samples) / (2 * e0); G[!is.finite(G)] <- 0
    M <- crossprod(G, E) / samples; g <- c(colMeans(G), diag(M) * exp(p[d + seq_len(d)]) + 1, M[lt]); h[t] <- mean(.logp_mat(logp, z)) + sum(p[d + seq_len(d)]) + d / 2 * (1 + log(2 * pi)); m <- 0.9 * m + 0.1 * g; v <- 0.999 * v + 0.001 * g^2; p <- p + lr * (1 - 0.95 * t / steps) * (m / (1 - 0.9^t)) / (sqrt(v / (1 - 0.999^t)) + 1e-8); if (t > 0.75 * steps) { avg <- avg + p; na <- na + 1 } }
  p <- avg / na; L <- mk(p); z <- matrix(stats::rnorm(10000 * d), 10000) %*% t(L) + rep(p[seq_len(d)], each = 10000); V <- tcrossprod(L); if (!is.null(names(init))) dimnames(V) <- rep(list(names(init)), 2); list(mean = setNames(p[seq_len(d)], names(init)), cov = V, logZ = mean(.logp_mat(logp, z)) + sum(p[d + seq_len(d)]) + d / 2 * (1 + log(2 * pi)), history = h) })

#' Filters for state-space models
#'
#' `particle_filter()` approximates the filtering distributions by weighted draws (bootstrap filter); `kalman_filter()` is the exact filter and smoother of the linear Gaussian model `s_t = A s_{t-1} + N(0, Q)`, `x_t = C s_t + N(0, R)`, `s_1 ~ N(m0, P0)`.
#'
#' @param x Observations: vector or matrix with one row per time; missing observations are skipped.
#' @param rinit Function of `n`: draws of the first state (vector or matrix with one row per particle).
#' @param rtrans Function of the particles and the time: draws of the next state.
#' @param logobs Function of the observation, the particles and the time: log-density for every particle.
#' @param n Number of particles.
#' @param threshold Resampling takes place if the effective sample size is below `threshold * n`; 0: never.
#' @param method Resampling scheme.
#' @param seed Random seed.
#' @return `particle_filter()`: list with filtered `mean` and `sd` (one row per time), effective sample size `ess`, estimate `loglik` of the log-likelihood, number of distinct `ancestors` in the first period that survive at each time, and the final `particles` and `weights`. `kalman_filter()`: `mean`, `var`, `smooth`, `smooth_var`, `loglik`.
#' @examples
#' set.seed(1); s <- as.numeric(arima.sim(list(ar = 0.8), 100)); x <- s + rnorm(100)
#' k <- kalman_filter(x, 0.8, 1, 1, 1, 0, 1 / 0.36)
#' p <- particle_filter(x, function(n) rnorm(n, 0, 1 / 0.6), function(s, t) 0.8 * s + rnorm(length(s)), function(x, s, t) dnorm(x, s, 1, log = TRUE), 2000, seed = 1)
#' c(k$loglik, p$loglik); max(abs(k$mean - p$mean))
#' @export
particle_filter <- function(x, rinit, rtrans, logobs, n = 1000, threshold = 0.5, method = c("systematic", "multinomial"), seed = NULL) .with_seed(seed, { method <- match.arg(method); X <- as.matrix(x); T <- nrow(X); s <- rinit(n); vec <- is.null(dim(s)); d <- if (vec) 1 else ncol(s); M <- V <- matrix(0, T, d); ess <- anc <- numeric(T); W <- rep(1 / n, n); ll <- 0; a <- seq_len(n)
  for (t in seq_len(T)) { if (t > 1) s <- rtrans(s, t); if (!anyNA(X[t, ])) { l <- logobs(X[t, ], s, t); l[is.nan(l)] <- -Inf; m <- max(l); if (m == -Inf) stop("all particles have weight zero at time ", t); w <- W * exp(l - m); ll <- ll + m + log(sum(w)); W <- w / sum(w) }; S <- as.matrix(s); M[t, ] <- colSums(W * S); V[t, ] <- colSums(W * S^2) - M[t, ]^2; ess[t] <- 1 / sum(W^2); anc[t] <- length(unique(a[W > 0]))
    if (ess[t] < threshold * n && t < T) { u <- if (method == "systematic") (seq_len(n) - 1 + stats::runif(1)) / n else sort(stats::runif(n)); i <- pmin(findInterval(u, cumsum(W)) + 1L, n); s <- if (vec) s[i] else s[i, , drop = FALSE]; a <- a[i]; W <- rep(1 / n, n) } }
  if (d == 1) { M <- M[, 1]; V <- V[, 1] }; list(mean = M, sd = sqrt(pmax(V, 0)), ess = ess, loglik = ll, ancestors = anc, particles = s, weights = W) })

#' @rdname particle_filter
#' @param A,C,Q,R Matrices of the model.
#' @param m0,P0 Mean and covariance matrix of the first state.
#' @export
kalman_filter <- function(x, A, C, Q, R, m0, P0) { X <- as.matrix(x); A <- as.matrix(A); C <- as.matrix(C); Q <- as.matrix(Q); R <- as.matrix(R); T <- nrow(X); d <- length(m0); m <- m0; P <- as.matrix(P0); ll <- 0; F <- Pr <- S <- vector("list", T); I <- diag(d)
  for (t in seq_len(T)) { if (t > 1) { m <- drop(A %*% m); P <- A %*% P %*% t(A) + Q }; Pr[[t]] <- list(m = m, P = P); if (!anyNA(X[t, ])) { V <- C %*% P %*% t(C) + R; e <- X[t, ] - drop(C %*% m); G <- P %*% t(C) %*% solve(V); ll <- ll - (length(e) * log(2 * pi) + as.numeric(determinant(V)$modulus) + sum(e * solve(V, e))) / 2; m <- drop(m + G %*% e); P <- (I - G %*% C) %*% P; P <- (P + t(P)) / 2 }; F[[t]] <- list(m = m, P = P) }
  S[[T]] <- F[[T]]; for (t in rev(seq_len(T - 1))) { J <- F[[t]]$P %*% t(A) %*% solve(Pr[[t + 1]]$P); S[[t]] <- list(m = drop(F[[t]]$m + J %*% (S[[t + 1]]$m - Pr[[t + 1]]$m)), P = F[[t]]$P + J %*% (S[[t + 1]]$P - Pr[[t + 1]]$P) %*% t(J)) }
  g <- function(L, f) { M <- t(matrix(vapply(L, f, numeric(d)), d)); if (d == 1) M[, 1] else M }; list(mean = g(F, function(z) z$m), var = g(F, function(z) diag(z$P)), smooth = g(S, function(z) z$m), smooth_var = g(S, function(z) diag(z$P)), loglik = ll) }

# ---- topic models -----------------------------------------------------------------------

#' Latent Dirichlet allocation
#'
#' `topic_model()` estimates the topics by collapsed Gibbs sampling or by batch variational inference. `topic_terms()` lists the most probable words, `topic_match()` aligns the topics of two models by the cosine similarity,
#' `topic_coherence()` is the mean normalised pointwise mutual information of the leading words and `topic_perplexity()` the perplexity of one half of the words of new documents given the other half.
#'
#' @param x Matrix of counts: documents in rows, words in columns.
#' @param K Number of topics.
#' @param method Algorithm.
#' @param alpha,eta Parameters of the symmetric Dirichlet distributions of the topic proportions and the word distributions.
#' @param iter Number of sweeps (Gibbs) or largest number of iterations (variational).
#' @param burn,thin Discarded sweeps and distance of the sweeps that are averaged.
#' @param tol Relative tolerance of the lower bound.
#' @param nstart Number of starts of the variational algorithm; the one with the largest bound is returned.
#' @param seed Random seed.
#' @return Object of class `omniml_topics` with the topic proportions `theta`, the word distributions `phi`, and the `history` of the log-density of words and assignments or of the lower bound. `predict()` returns the topic proportions of new documents.
#' @examples
#' d <- sim_topics(60, 3, 40, seed = 1); f <- topic_model(d$x, 3, "variational", seed = 1)
#' topic_terms(f, 4); m <- topic_match(d$phi, f$phi); round(m$similarity, 2)
#' @export
topic_model <- function(x, K, method = c("gibbs", "variational"), alpha = 0.5, eta = 0.1, iter = NULL, burn = NULL, thin = 5, tol = 1e-6, nstart = 1, seed = NULL) .with_seed(seed, { method <- match.arg(method); x <- as.matrix(x); if (any(x < 0) || any(x != round(x))) stop("'x' must contain counts"); if (is.null(colnames(x))) colnames(x) <- paste0("w", seq_len(ncol(x))); D <- nrow(x); V <- ncol(x); X <- unname(x)
  if (method == "gibbs") { iter <- iter %||% 500; burn <- burn %||% floor(iter / 2); k0 <- which(X > 0, arr.ind = TRUE); r <- X[k0]; d <- rep(k0[, 1], r); w <- rep(k0[, 2], r); N <- length(d); z <- sample.int(K, N, TRUE); nd <- matrix(0, K, D); nw <- matrix(0, K, V); nd[] <- table(factor(z, seq_len(K)), factor(d, seq_len(D))); nw[] <- table(factor(z, seq_len(K)), factor(w, seq_len(V))); nk <- rowSums(nw); Ve <- V * eta; h <- numeric(iter); Th <- matrix(0, D, K); Ph <- matrix(0, K, V); s <- 0
    for (t in seq_len(iter)) { u <- stats::runif(N); for (i in seq_len(N)) { a <- d[i]; b <- w[i]; k <- z[i]; nd[k, a] <- nd[k, a] - 1; nw[k, b] <- nw[k, b] - 1; nk[k] <- nk[k] - 1; p <- cumsum((nd[, a] + alpha) * (nw[, b] + eta) / (nk + Ve)); k <- sum(p < u[i] * p[K]) + 1L; z[i] <- k; nd[k, a] <- nd[k, a] + 1; nw[k, b] <- nw[k, b] + 1; nk[k] <- nk[k] + 1 }
      h[t] <- D * (lgamma(K * alpha) - K * lgamma(alpha)) + sum(lgamma(nd + alpha)) - sum(lgamma(colSums(nd) + K * alpha)) + K * (lgamma(Ve) - V * lgamma(eta)) + sum(lgamma(nw + eta)) - sum(lgamma(nk + Ve)); if (t > burn && (t - burn) %% thin == 0) { s <- s + 1; Th <- Th + t((nd + alpha) / rep(colSums(nd) + K * alpha, each = K)); Ph <- Ph + (nw + eta) / (nk + Ve) } }
    o <- list(theta = Th / s, phi = Ph / s, history = h, samples = s) } else { iter <- iter %||% 500; el <- function(A) digamma(A) - digamma(rowSums(A)); one <- function() { la <- matrix(stats::rgamma(K * V, 100, 100), K); G <- matrix(1, D, K); h <- numeric(0); ok <- FALSE
      for (t in seq_len(iter)) { B <- exp(el(la)); for (e in 1:50) { T <- exp(el(G)); R <- X / pmax(T %*% B, 1e-300); G1 <- alpha + T * (R %*% t(B)); dl <- mean(abs(G1 - G)); G <- G1; if (dl < 1e-4) break }; T <- exp(el(G)); R <- X / pmax(T %*% B, 1e-300); ld <- function(A, a) sum((a - A) * el(A)) + sum(lgamma(A)) - sum(lgamma(rowSums(A))) + nrow(A) * (lgamma(ncol(A) * a) - ncol(A) * lgamma(a)); h[t] <- sum(X * log(pmax(T %*% B, 1e-300))) + ld(G, alpha) + ld(la, eta); if (t > 1 && h[t] - h[t - 1] < tol * abs(h[t - 1])) { ok <- TRUE; break }; la <- eta + B * (t(T) %*% R) }
      list(theta = G / rowSums(G), phi = la / rowSums(la), history = h, converged = ok, bound = h[length(h)]) }; R <- lapply(seq_len(nstart), function(i) one()); o <- R[[which.max(vapply(R, `[[`, 0, "bound"))]] }
  dimnames(o$theta) <- list(rownames(x), paste0("topic", seq_len(K))); dimnames(o$phi) <- list(paste0("topic", seq_len(K)), colnames(x)); structure(c(o, list(K = K, method = method, alpha = alpha, eta = eta)), class = "omniml_topics") })

#' @rdname topic_model
#' @param object Fitted model.
#' @param newdata Matrix of counts.
#' @param ... Not used.
#' @export
predict.omniml_topics <- function(object, newdata, ...) { X <- unname(as.matrix(newdata)); if (ncol(X) != ncol(object$phi)) stop("the number of words differs"); B <- object$phi; G <- matrix(1, nrow(X), object$K); for (e in 1:500) { T <- exp(digamma(G) - digamma(rowSums(G))); G1 <- object$alpha + T * ((X / pmax(T %*% B, 1e-300)) %*% t(B)); dl <- max(abs(G1 - G)); G <- G1; if (dl < 1e-6) break }; structure(G / rowSums(G), dimnames = list(rownames(newdata), rownames(object$phi))) }

#' @rdname topic_model
#' @param n Number of words.
#' @export
topic_terms <- function(object, n = 5) { P <- if (is.list(object)) object$phi else object; apply(P, 1, function(p) colnames(P)[order(-p)[seq_len(n)]]) }

#' @rdname topic_model
#' @param a,b Matrices of word distributions (topics in rows).
#' @export
topic_match <- function(a, b) { if (is.list(a)) a <- a$phi; if (is.list(b)) b <- b$phi; S <- tcrossprod(a / sqrt(rowSums(a^2)), b / sqrt(rowSums(b^2))); if (nrow(a) > nrow(b)) stop("the first model must not have more topics"); m <- .assign(max(S) - S); list(match = m, similarity = unname(S[cbind(seq_along(m), m)])) }

#' @rdname topic_model
#' @param top Number of leading words.
#' @export
topic_coherence <- function(object, x, top = 5) { P <- if (is.list(object)) object$phi else object; O <- (as.matrix(x) > 0) * 1; D <- nrow(O); J <- (crossprod(O) + 1e-12) / D; p <- diag(J); L <- log(J / tcrossprod(p)) / -log(J); apply(P, 1, function(q) { i <- order(-q)[seq_len(top)]; mean(L[i, i][upper.tri(diag(top))]) }) }

#' @rdname topic_model
#' @export
topic_perplexity <- function(object, x, seed = 1) .with_seed(seed, { X <- unname(as.matrix(x)); A <- matrix(stats::rbinom(length(X), as.vector(X), 0.5), nrow(X)); B <- X - A; k <- rowSums(A) > 0; T <- predict(object, A[k, , drop = FALSE]); exp(-sum(B[k, , drop = FALSE] * log(T %*% object$phi)) / sum(B[k, ])) })

#' @export
print.omniml_topics <- function(x, ...) { cat("Topic model with ", x$K, " topics (", x$method, ")\n", sep = ""); T <- topic_terms(x, min(6, ncol(x$phi))); for (k in seq_len(x$K)) cat("  ", colnames(T)[k], ": ", paste(T[, k], collapse = ", "), "\n", sep = ""); invisible(x) }

#' Simulated documents with several topics
#'
#' Up to five topics with eight characteristic words each and eight common words.
#'
#' @param D Number of documents.
#' @param K Number of topics (2 to 5).
#' @param length Mean length of the documents.
#' @param alpha Parameter of the Dirichlet distribution of the topic proportions.
#' @param seed Random seed.
#' @return List with the counts `x`, the topic proportions `theta` and the word distributions `phi`.
#' @examples
#' d <- sim_topics(5, 3, seed = 1); round(d$theta, 2); d$x[, 1:6]
#' @export
sim_topics <- function(D = 200, K = 4, length = 60, alpha = 0.3, seed = NULL) .with_seed(seed, { if (K < 2 || K > 5) stop("'K' must be between 2 and 5"); W <- list(c("glucose", "insulin", "metformin", "hba1c", "obesity", "diet", "retinopathy", "neuropathy"), c("stroke", "infarct", "embolism", "anticoagulant", "bleeding", "fibrillation", "aphasia", "rehabilitation"), c("tumor", "chemotherapy", "metastasis", "biopsy", "radiation", "survival", "recurrence", "stage"), c("fever", "culture", "antibiotic", "sepsis", "pneumonia", "resistance", "vaccine", "outbreak"), c("depression", "anxiety", "therapy", "sleep", "cognition", "stress", "relapse", "counseling"))[seq_len(K)]
  co <- c("patient", "study", "risk", "treatment", "group", "analysis", "hospital", "outcome"); v <- c(unlist(W), co); P <- matrix(0.15, K, length(v), dimnames = list(paste0("topic", seq_len(K)), v)); for (k in seq_len(K)) P[k, (k - 1) * 8 + 1:8] <- c(5, 4, 3.4, 2.8, 2.3, 1.8, 1.4, 1); P[, 8 * K + 1:8] <- rep(c(1.6, 1.4, 1.2, 1, 0.9, 0.8, 0.7, 0.6), each = K); P <- P / rowSums(P); G <- matrix(stats::rgamma(D * K, alpha), D); G <- pmax(G, 1e-300); T <- G / rowSums(G); N <- pmax(stats::rpois(D, length), 2); x <- t(vapply(seq_len(D), function(i) stats::rmultinom(1, N[i], T[i, ] %*% P)[, 1], integer(ncol(P)))); colnames(x) <- v; colnames(T) <- rownames(P); list(x = x, theta = T, phi = P) })
