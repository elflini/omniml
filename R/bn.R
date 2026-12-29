#' Directed acyclic graphs
#'
#' `bn_dag()` creates a graph from a model string such as `"[a][b|a][c|a:b]"`,
#' from a list of parents or from an adjacency matrix (rows: from, columns: to).
#'
#' `dag_blanket()` returns the Markov blanket, `dsep()` checks whether two sets of nodes
#' are d-separated, `cpdag()` returns the graph of the Markov equivalence class
#' (an edge that is not directed is stored in both directions) and
#' `dag_equivalent()` compares the classes of two graphs.
#'
#' @param x Model string, list of parents or adjacency matrix; for `plot()` a graph.
#' @param dag,dag2 Graphs.
#' @param node Name of a node.
#' @param a,b,given Names of nodes.
#' @param layout Optional matrix with two columns: coordinates in the unit square, in the order of the nodes.
#' @param highlight Names of nodes that are drawn in colour.
#' @param cex Size of the text.
#' @param ... Not used.
#' @return `bn_dag()`: an adjacency matrix of class `omniml_dag`.
#' @examples
#' g <- bn_dag("[x1][x2|x1][x3|x1][x4|x2:x3]")
#' dsep(g, "x2", "x3", "x1"); dsep(g, "x2", "x3", c("x1", "x4"))
#' dag_blanket(g, "x2")
#' plot(cpdag(g))
#' @export
bn_dag <- function(x) {
  if (is.character(x)) { s <- regmatches(x, gregexpr("\\[[^]]*\\]", x))[[1]]; s <- strsplit(substring(s, 2, nchar(s) - 1), "|", fixed = TRUE)
    x <- setNames(lapply(s, function(z) if (length(z) > 1) trimws(strsplit(z[2], ":", fixed = TRUE)[[1]])), trimws(vapply(s, `[`, "", 1))) }
  if (is.list(x)) { v <- names(x); if (anyDuplicated(v) || length(u <- setdiff(unlist(x), v))) stop("undefined or duplicated nodes"); A <- matrix(0L, length(v), length(v), dimnames = list(v, v)); for (j in v) A[x[[j]], j] <- 1L; x <- A }
  if (is.null(colnames(x)) || nrow(x) != ncol(x)) stop("a square matrix with names is required"); storage.mode(x) <- "integer"; rownames(x) <- colnames(x); .dag_order(x); .dag(x)
}
.dag <- function(A) structure(unclass(A), class = "omniml_dag")
.dag_order <- function(A) { A <- unclass(A); o <- character(0); r <- colnames(A); while (length(r)) { k <- r[colSums(A[r, r, drop = FALSE]) == 0]; if (!length(k)) stop("the graph contains a cycle"); o <- c(o, k); r <- setdiff(r, k) }; o }
.pa <- function(A, j) rownames(A)[unclass(A)[, j] == 1]
.ch <- function(A, j) colnames(A)[unclass(A)[j, ] == 1]
.anc <- function(A, s) { repeat { n <- unique(c(s, unlist(lapply(s, function(j) .pa(A, j))))); if (length(n) == length(s)) return(s); s <- n } }

#' @export
print.omniml_dag <- function(x, ...) { A <- unclass(x); if (any(A == 1 & t(A) == 1) || inherits(try(.dag_order(A), silent = TRUE), "try-error")) { e <- which(A == 1, arr.ind = TRUE); u <- A[e[, 2:1, drop = FALSE]] == 1; e <- e[!u | e[, 1] < e[, 2], , drop = FALSE]
    cat("Graph with ", ncol(A), " nodes and ", nrow(e), " edges\n", sep = ""); cat(paste0("  ", rownames(A)[e[, 1]], ifelse(A[e[, 2:1, drop = FALSE]] == 1, " -- ", " -> "), colnames(A)[e[, 2]]), sep = "\n") } else cat(.dag_lines(x), sep = "\n"); invisible(x) }
.dag_lines <- function(A, width = 78) { p <- paste0(strsplit(.dag_string(A), "]", fixed = TRUE)[[1]], "]"); o <- character(0); l <- ""; for (q in p) if (nchar(l) + nchar(q) > width) { o <- c(o, l); l <- q } else l <- paste0(l, q); c(o, l) }
.dag_string <- function(A) paste0(vapply(.dag_order(A), function(j) paste0("[", j, if (length(p <- .pa(A, j))) paste0("|", paste(p, collapse = ":")), "]"), ""), collapse = "")

#' @rdname bn_dag
#' @export
dag_blanket <- function(dag, node) { ch <- .ch(dag, node); setdiff(colnames(dag)[colnames(dag) %in% c(.pa(dag, node), ch, unlist(lapply(ch, function(j) .pa(dag, j))))], node) }

#' @rdname bn_dag
#' @export
dsep <- function(dag, a, b, given = character(0)) {
  A <- unclass(dag); if (length(u <- setdiff(c(a, b, given), colnames(A)))) stop("unknown nodes: ", paste(u, collapse = ", ")); if (length(intersect(a, b)) || length(intersect(c(a, b), given))) stop("the sets must be disjoint")
  v <- .anc(A, unique(c(a, b, given))); A <- A[v, v, drop = FALSE]; M <- A | t(A)                                   # moral graph of the ancestral set
  for (j in v) { p <- .pa(A, j); if (length(p) > 1) M[p, p] <- TRUE }; diag(M) <- FALSE; k <- setdiff(v, given); M <- M[k, k, drop = FALSE]; s <- a
  repeat { n <- union(s, k[colSums(M[s, , drop = FALSE]) > 0]); if (length(n) == length(s)) break; s <- n }; !any(b %in% s)
}

.meek <- function(A) { repeat { B <- A; und <- which(A == 1 & t(A) == 1, arr.ind = TRUE)
    for (i in seq_len(nrow(und))) { x <- und[i, 1]; y <- und[i, 2]; if (!(A[x, y] == 1 && A[y, x] == 1)) next
      dir <- function(a, b) A[a, b] == 1 & A[b, a] == 0; adj <- function(a, b) A[a, b] == 1 | A[b, a] == 1; V <- seq_len(ncol(A)); o <- setdiff(V, c(x, y))
      r1 <- any(vapply(o, function(z) dir(z, x) && !adj(z, y), NA)); r2 <- any(vapply(o, function(z) dir(x, z) && dir(z, y), NA))
      z <- o[vapply(o, function(z) A[x, z] == 1 && A[z, x] == 1 && dir(z, y), NA)]; r3 <- length(z) > 1 && any(outer(z, z, Vectorize(function(u, w) u != w && !adj(u, w))))
      if (r1 || r2 || r3) A[y, x] <- 0L }
    if (identical(A, B)) return(A) } }

#' @rdname bn_dag
#' @export
cpdag <- function(dag) { A <- unclass(dag); if (any(A == 1 & t(A) == 1)) return(dag); S <- (A | t(A)) * 1L; G <- S
  for (j in seq_len(ncol(A))) { p <- which(A[, j] == 1); if (length(p) > 1) for (x in p) if (any(S[x, setdiff(p, x)] == 0)) G[j, x] <- 0L }
  .dag(.meek(G)) }

#' @rdname bn_dag
#' @export
dag_equivalent <- function(dag, dag2) { if (!setequal(colnames(dag), colnames(dag2))) return(FALSE); v <- colnames(dag); all(unclass(cpdag(dag)) == unclass(cpdag(dag2))[v, v]) }

#' @rdname bn_dag
#' @export
plot.omniml_dag <- function(x, layout = NULL, highlight = NULL, cex = 0.9, ...) {
  A <- unclass(x); v <- colnames(A); u <- A == 1 & t(A) == 1
  if (is.null(layout)) { D <- A * !u; for (e in which(u & upper.tri(u))) D[e] <- 1L; o <- tryCatch(.dag_order(D), error = function(e) NULL); if (is.null(o)) { a <- seq(0, 2 * pi, length.out = length(v) + 1)[-1]; layout <- cbind(0.5 + 0.42 * sin(a), 0.5 + 0.42 * cos(a)) } else {
    l <- setNames(integer(length(v)), v); for (j in o) if (any(D[, j] == 1)) l[j] <- max(l[D[, j] == 1]) + 1L; for (j in o[l[o] == 0]) if (any(D[j, ] == 1)) l[j] <- max(0L, min(l[D[j, ] == 1]) - 1L); L <- max(l); layout <- matrix(0, length(v), 2)
    xp <- setNames(numeric(length(v)), v); for (h in 0:L) { k <- v[l == h]; if (h > 0) k <- k[order(vapply(k, function(j) { p <- v[D[, j] == 1]; if (length(p)) mean(xp[p]) else 0.5 }, 0))]; xp[k] <- (seq_along(k) - 0.5) / length(k) + if (h %% 2 && length(k) > 1) 0.02 else 0 }; layout <- cbind(xp, if (L > 0) 0.92 - 0.84 * l / L else 0.5) } }
  graphics::plot.new(); graphics::plot.window(c(-0.05, 1.05), c(0, 1)); w <- strwidth(v, cex = cex) / 2 + 0.02; h <- max(strheight("M", cex = cex)) * 1.3; e <- which(A == 1, arr.ind = TRUE)
  for (i in seq_len(nrow(e))) { a <- e[i, 1]; b <- e[i, 2]; if (u[a, b] && a > b) next; d <- layout[b, ] - layout[a, ]; cl <- function(k) min(w[k] / max(abs(d[1]), 1e-9), h / max(abs(d[2]), 1e-9)) * 1.08; s <- layout[a, ] + d * cl(a); t <- layout[b, ] - d * cl(b)
    if (u[a, b]) segments(s[1], s[2], t[1], t[2], col = "gray30") else arrows(s[1], s[2], t[1], t[2], length = 0.08, col = "gray30") }
  hi <- v %in% highlight; rect(layout[, 1] - w, layout[, 2] - h, layout[, 1] + w, layout[, 2] + h, col = ifelse(hi, "#F4D9D5", "#EAF0F6"), border = ifelse(hi, .pal[2], .pal[1])); text(layout[, 1], layout[, 2], v, cex = cex); invisible(layout)
}

#' Bayesian networks
#'
#' `bn_fit()` estimates the parameters of a network with a given graph: tables of
#' conditional probabilities if all variables are categorical, linear
#' regressions with normal errors if all are numeric. `bn_em()` does the same for
#' categorical data with missing values or with latent variables (columns that
#' are entirely missing; their levels must be defined).
#'
#' @param dag A graph, see [bn_dag()].
#' @param data Data frame with one column per node.
#' @param smoothing Dirichlet parameter added to every count.
#' @param start Optional fitted network with the starting values.
#' @param maxit,tol Iterations and tolerance (relative change of the log-likelihood).
#' @param seed Seed of the random starting values.
#' @param object A network.
#' @param newdata Data frame; missing predictors are summed out.
#' @param target Node that is predicted; default: the class of a classifier.
#' @param type `"class"` or `"prob"`; numeric networks return the conditional mean.
#' @param ... Not used.
#' @return An object of class `omniml_bn`: a list with the graph `dag`, the
#'   `nodes` (`prob` with the child in the first dimension, or `coef` and `sd`)
#'   and the log-likelihood `loglik`; `bn_em()` adds the `history`.
#' @examples
#' b <- bn_clinic(); d <- bn_sample(b, 2000, seed = 1)
#' f <- bn_fit(b$dag, d); f$nodes$stroke$prob
#' mean(predict(f, d, "stroke") == d$stroke)
#' bn_fit(bn_dag("[speed][dist|speed]"), cars)$nodes$dist
#' @export
bn_fit <- function(dag, data, smoothing = 0) {
  v <- colnames(dag); if (length(u <- setdiff(v, names(data)))) stop("variables not found: ", paste(u, collapse = ", ")); num <- vapply(data[v], is.numeric, NA); if (any(num) && !all(num)) stop("the variables must be all categorical or all numeric")
  if (all(num)) { if (anyNA(data[v])) stop("missing values are not allowed"); N <- lapply(setNames(v, v), function(j) { p <- .pa(dag, j); X <- cbind("(Intercept)" = 1, as.matrix(data[p])); b <- qr.coef(qr(X), data[[j]]); e <- data[[j]] - drop(X %*% b); list(parents = p, coef = b, sd = sqrt(mean(e^2))) })
    f <- structure(list(dag = dag, type = "gaussian", nodes = N, n = nrow(data)), class = "omniml_bn") } else { D <- .bn_factors(data[v]); if (anyNA(D)) stop("missing values: use bn_em()"); f <- .bn_cpt(dag, D, rep(1, nrow(D)), smoothing) }
  f$loglik <- sum(.bn_logp(f, data)); f
}
.bn_factors <- function(d) { for (j in names(d)) if (!is.factor(d[[j]])) d[[j]] <- factor(d[[j]]); d }
.bn_cpt <- function(dag, D, w, smoothing) { lev <- lapply(D, levels); I <- lapply(D, as.integer)
  N <- lapply(setNames(colnames(dag), colnames(dag)), function(j) { p <- .pa(dag, j); s <- c(j, p); r <- lengths(lev[s]); i <- 1; m <- 1; for (k in s) { i <- i + (I[[k]] - 1) * m; m <- m * length(lev[[k]]) }
    T <- numeric(m); z <- rowsum(w, i); T[as.integer(rownames(z))] <- z; T <- matrix(T, r[1]); q <- colSums(T); P <- sweep(T + smoothing, 2, pmax(q + smoothing * r[1], 1e-300), "/"); P[, q + smoothing * r[1] == 0] <- 1 / r[1]
    list(parents = p, prob = array(P, r, lev[s]), counts = array(T, r, lev[s])) })
  structure(list(dag = dag, type = "discrete", nodes = N, levels = lev, n = sum(w)), class = "omniml_bn") }
.bn_logp <- function(f, data, nodes = names(f$nodes)) { if (f$type == "gaussian") return(vapply(nodes, function(j) { a <- f$nodes[[j]]; stats::dnorm(data[[j]], drop(cbind(1, as.matrix(data[a$parents])) %*% a$coef), a$sd, log = TRUE) }, numeric(nrow(data))) |> matrix(nrow(data), dimnames = list(NULL, nodes)))
  I <- lapply(setNames(names(f$nodes), names(f$nodes)), function(j) match(as.character(data[[j]]), f$levels[[j]])); matrix(vapply(nodes, function(j) log(f$nodes[[j]]$prob[do.call(cbind, I[c(j, f$nodes[[j]]$parents)])]), numeric(nrow(data))), nrow(data), dimnames = list(NULL, nodes)) }

#' @export
print.omniml_bn <- function(x, ...) { cat("Bayesian network (", x$type, "), ", length(x$nodes), " nodes, ", sum(x$dag), " edges, ", .bn_df(x), " parameters\n", paste0("  ", .dag_lines(x$dag, 76), "\n"), sep = ""); invisible(x) }
.bn_df <- function(f) sum(vapply(f$nodes, function(a) if (f$type == "gaussian") length(a$coef) + 1 else length(a$prob) / dim(a$prob)[1] * (dim(a$prob)[1] - 1), 0))

.bn_expand <- function(D, vars, limit = 1e6) { lev <- lapply(D, levels); D$.id <- seq_len(nrow(D))                          # all completions of the missing values
  for (j in vars) { k <- is.na(D[[j]]); if (any(k)) { m <- which(k); r <- length(lev[[j]]); if (nrow(D) + length(m) * (r - 1) > limit) stop("too many combinations of missing values"); E <- D[rep(m, each = r), , drop = FALSE]; E[[j]] <- factor(rep(lev[[j]], length(m)), lev[[j]]); D <- rbind(D[!k, , drop = FALSE], E) } }
  D[order(D$.id), , drop = FALSE] }

#' @rdname bn_fit
#' @export
bn_em <- function(dag, data, smoothing = 0, start = NULL, maxit = 500, tol = 1e-8, seed = 1) {
  v <- colnames(dag); D <- data[v]; for (j in v) if (!is.factor(D[[j]])) { if (all(is.na(D[[j]]))) stop("define the levels of the latent variable ", j); D[[j]] <- factor(D[[j]]) }
  E <- .bn_expand(D, v); id <- E$.id; E$.id <- NULL; if (is.null(start)) { w <- .with_seed(seed, stats::rexp(nrow(E))); w <- w / ave(w, id, FUN = sum); f <- .bn_cpt(dag, E, w, max(smoothing, 1e-3)) } else f <- start
  h <- numeric(0)
  for (t in seq_len(maxit)) { l <- rowSums(.bn_logp(f, E)); m <- ave(l, id, FUN = max); s <- exp(l - m); q <- ave(s, id, FUN = sum); u <- !duplicated(id); h <- c(h, sum((m + log(q))[u])); w <- s / q
    if (t > 1 && abs(h[t] - h[t - 1]) < tol * (abs(h[t]) + tol)) break; f <- .bn_cpt(dag, E, w, smoothing) }
  f$loglik <- h[length(h)]; f$history <- h; f$iter <- length(h); f$converged <- length(h) < maxit; f }

#' @rdname bn_fit
#' @export
predict.omniml_bn <- function(object, newdata, target = object$target, type = c("class", "prob"), ...) {
  type <- match.arg(type); f <- object; if (is.null(target)) stop("'target' is missing"); v <- setdiff(names(f$nodes), target)
  if (f$type == "gaussian") { J <- bn_joint(f); S <- J$cov[target, v] %*% solve(J$cov[v, v]); return(as.vector(J$mean[target] + (sweep(as.matrix(newdata[v]), 2, J$mean[v])) %*% t(S))) }
  D <- data.frame(lapply(setNames(names(f$nodes), names(f$nodes)), function(j) factor(if (j == target || is.null(newdata[[j]])) rep(NA, nrow(newdata)) else as.character(newdata[[j]]), f$levels[[j]])), check.names = FALSE)
  need <- c(target, .ch(f$dag, target)); mb <- dag_blanket(f$dag, target)
  if (length(mb) && anyNA(D[mb])) { keep <- .anc(f$dag, c(target, v[vapply(v, function(j) !all(is.na(D[[j]])), NA)])); D <- .bn_expand(D[keep], setdiff(keep, target)); need <- keep; for (j in setdiff(names(f$nodes), keep)) D[[j]] <- NA } else D$.id <- seq_len(nrow(D))
  id <- D$.id; lev <- f$levels[[target]]; L <- vapply(lev, function(k) { D[[target]] <- factor(rep(k, nrow(D)), lev); rowSums(.bn_logp(f, D, need)) }, numeric(nrow(D))); L <- matrix(L, nrow(D)); m <- ave(L[cbind(seq_len(nrow(L)), max.col(L, "first"))], id, FUN = max); m[!is.finite(m)] <- 0; P <- rowsum(exp(L - m), id); P <- P / rowSums(P); dimnames(P) <- list(NULL, lev)
  if (type == "prob") P else factor(lev[max.col(P, "first")], lev)
}

#' Inference in Bayesian networks
#'
#' `bn_query()` computes the exact distribution of some nodes given evidence by
#' variable elimination, `bn_approx()` approximates it by rejection sampling,
#' likelihood weighting or Gibbs sampling. `bn_joint()` gives the mean and covariance
#' matrix of a Gaussian network. `bn_do()` sets variables to fixed values by
#' intervention: their parents are removed. `bn_sample()` draws from the network.
#' `bn_clinic()` is an example network with eight binary variables; its probabilities are invented, and
#' its element `layout` holds coordinates for `plot()`.
#'
#' @param bn A network, see [bn_fit()].
#' @param nodes Names of the nodes of interest.
#' @param evidence Named list of observed values.
#' @param do Named list of values that are set by intervention.
#' @param n Number of samples (for Gibbs sampling after `burn` sweeps).
#' @param method Method of approximation.
#' @param burn Number of sweeps that are discarded.
#' @param seed Random seed.
#' @return `bn_query()`: a table with the attribute `evidence` (probability of the
#'   evidence), or for Gaussian networks a list with `mean` and `cov`;
#'   `bn_approx()`: a list with the estimated distribution `prob`, the effective
#'   sample size `ess` and the sampled values `draws`.
#' @examples
#' b <- bn_clinic()
#' bn_query(b, "stroke", list(disability = "yes"))
#' bn_approx(b, "stroke", list(disability = "yes"), 5000, "weighting", seed = 1)$prob
#' bn_query(b, "stroke", list(htn = "yes")); bn_query(bn_do(b, list(htn = "yes")), "stroke")
#' @export
bn_query <- function(bn, nodes, evidence = list()) {
  if (length(u <- setdiff(c(nodes, names(evidence)), names(bn$nodes)))) stop("unknown nodes: ", paste(u, collapse = ", "))
  if (bn$type == "gaussian") { J <- bn_joint(bn); e <- names(evidence); if (!length(e)) return(list(mean = J$mean[nodes], cov = J$cov[nodes, nodes, drop = FALSE])); B <- J$cov[nodes, e, drop = FALSE] %*% solve(J$cov[e, e]); return(list(mean = drop(J$mean[nodes] + B %*% (unlist(evidence) - J$mean[e])), cov = J$cov[nodes, nodes, drop = FALSE] - B %*% J$cov[e, nodes, drop = FALSE])) }
  for (e in names(evidence)) if (!as.character(evidence[[e]]) %in% bn$levels[[e]]) stop("unknown value of ", e)
  keep <- .anc(bn$dag, unique(c(nodes, names(evidence)))); F <- lapply(keep, function(j) { P <- bn$nodes[[j]]$prob; v <- c(j, bn$nodes[[j]]$parents); f <- list(v = v, a = array(P, dim(P)))
    for (e in intersect(names(evidence), f$v)) { k <- match(e, f$v); d <- dim(f$a); o <- c(k, seq_along(d)[-k]); M <- matrix(aperm(f$a, o), d[k]); f <- list(v = f$v[-k], a = array(M[match(as.character(evidence[[e]]), bn$levels[[e]]), ], if (length(d) > 1) d[-k] else 1L)) }; f })
  r <- lengths(bn$levels); hid <- setdiff(keep, c(nodes, names(evidence))); size <- 0
  while (length(hid)) { cost <- vapply(hid, function(h) prod(r[setdiff(unique(unlist(lapply(F, function(f) if (h %in% f$v) f$v))), h)]), 0); h <- hid[which.min(cost)]; k <- vapply(F, function(f) h %in% f$v, NA)
    g <- Reduce(function(a, b) .fmul(a, b, r), F[k]); size <- max(size, length(g$a)); i <- match(h, g$v); d <- dim(g$a); g <- list(v = g$v[-i], a = array(if (length(d) > 1) apply(g$a, seq_along(d)[-i], sum) else sum(g$a), if (length(d) > 1) d[-i] else 1L)); F <- c(F[!k], list(g)); hid <- setdiff(hid, h) }
  g <- Reduce(function(a, b) .fmul(a, b, r), F); q <- setdiff(nodes, names(evidence)); if (length(q)) g$a <- aperm(array(g$a, r[g$v]), match(q, g$v)); pe <- sum(g$a); if (pe == 0) stop("the evidence has probability zero"); if (!length(q)) return(structure(1, evidence = pe, largest = size))
  structure(array(g$a / pe, r[q], bn$levels[q]), class = "table", evidence = pe, largest = size)
}
.fmul <- function(a, b, r) { v <- union(a$v, b$v); if (!length(v)) return(list(v = v, a = array(a$a[1] * b$a[1], 1L))); ex <- function(f) { if (!length(f$v)) return(array(f$a[1], r[v])); o <- setdiff(v, f$v); aperm(array(rep(as.vector(f$a), prod(r[o])), r[c(f$v, o)]), match(v, c(f$v, o))) }; list(v = v, a = array(ex(a) * ex(b), r[v])) }

#' @rdname bn_query
#' @export
bn_joint <- function(bn) { if (bn$type != "gaussian") stop("a Gaussian network is required"); v <- names(bn$nodes); B <- matrix(0, length(v), length(v), dimnames = list(v, v)); a <- s <- setNames(numeric(length(v)), v); for (j in v) { x <- bn$nodes[[j]]; a[j] <- x$coef[1]; s[j] <- x$sd^2; B[x$parents, j] <- x$coef[-1] }
  T <- solve(diag(length(v)) - B); dimnames(T) <- list(v, v); list(mean = drop(a %*% T), cov = t(T) %*% (s * T)) }

#' @rdname bn_query
#' @export
bn_do <- function(bn, do) { A <- unclass(bn$dag); for (j in names(do)) { A[, j] <- 0L; if (bn$type == "gaussian") bn$nodes[[j]] <- list(parents = character(0), coef = c("(Intercept)" = do[[j]]), sd = 0) else { l <- bn$levels[[j]]; if (!as.character(do[[j]]) %in% l) stop("unknown value of ", j); bn$nodes[[j]] <- list(parents = character(0), prob = array((l == as.character(do[[j]])) * 1, length(l), setNames(list(l), j))) } }; bn$dag <- .dag(A); bn }

#' @rdname bn_query
#' @export
bn_sample <- function(bn, n = 1000, do = list(), seed = NULL) .with_seed(seed, { if (length(do)) bn <- bn_do(bn, do); D <- list()
  for (j in .dag_order(bn$dag)) { a <- bn$nodes[[j]]; if (bn$type == "gaussian") { D[[j]] <- a$coef[1] + rnorm(n, sd = a$sd); for (p in a$parents) D[[j]] <- D[[j]] + a$coef[[p]] * D[[p]] } else D[[j]] <- .draw(.cols(a, D, bn, n)) }
  D <- D[names(bn$nodes)]; if (bn$type != "gaussian") D <- Map(function(x, l) factor(l[x], l), D, bn$levels[names(D)]); data.frame(D, check.names = FALSE) })
.cols <- function(a, D, bn, n) { P <- matrix(a$prob, dim(a$prob)[1]); i <- rep(1, n); m <- 1; for (p in a$parents) { i <- i + (D[[p]] - 1) * m; m <- m * length(bn$levels[[p]]) }; P[, i, drop = FALSE] }
.draw <- function(P) { u <- runif(ncol(P)) * colSums(P); C <- P[1, ]; k <- rep(1L, ncol(P)); for (r in seq_len(nrow(P) - 1)) { k <- k + (u > C); C <- C + P[r + 1, ] }; k }

#' @rdname bn_query
#' @export
bn_approx <- function(bn, nodes, evidence = list(), n = 10000, method = c("rejection", "weighting", "gibbs"), burn = 500, seed = NULL) .with_seed(seed, { method <- match.arg(method); if (bn$type != "discrete") stop("a discrete network is required")
  lev <- bn$levels; E <- lapply(setNames(names(evidence), names(evidence)), function(e) match(as.character(evidence[[e]]), lev[[e]])); if (anyNA(unlist(E))) stop("unknown value in the evidence"); w <- rep(1, n)
  if (method == "rejection") { S <- lapply(bn_sample(bn, n), as.integer); k <- rep(TRUE, n); for (e in names(E)) k <- k & S[[e]] == E[[e]]; w <- k * 1; D <- S[nodes] } else if (method == "weighting") { S <- list()
    for (j in .dag_order(bn$dag)) { P <- .cols(bn$nodes[[j]], S, bn, n); if (j %in% names(E)) { S[[j]] <- rep(E[[j]], n); w <- w * P[E[[j]], ] } else S[[j]] <- .draw(P) }; D <- S[nodes] } else {
    free <- setdiff(names(bn$nodes), names(E)); st <- lapply(bn_approx(bn, names(bn$nodes), evidence, 200, "weighting")$draws, as.integer); i <- which.max(attr(st, "w") %||% rep(1, 200)); x <- vapply(st, `[`, 0L, i); x[names(E)] <- unlist(E)
    ix <- function(a, s) { p <- a$parents; i <- 1; m <- 1; for (q in p) { i <- i + (x[[q]] - 1) * m; m <- m * length(lev[[q]]) }; i }; T <- lapply(bn$nodes, function(a) matrix(a$prob, dim(a$prob)[1])); ch <- lapply(setNames(free, free), function(j) .ch(bn$dag, j)); D <- matrix(0L, n, length(nodes), dimnames = list(NULL, nodes))
    for (t in seq_len(burn + n)) { for (j in free) { q <- T[[j]][, ix(bn$nodes[[j]])]; for (c in ch[[j]]) for (r in seq_along(q)) { x[[j]] <- r; q[r] <- q[r] * T[[c]][x[[c]], ix(bn$nodes[[c]])] }; x[[j]] <- sample.int(length(q), 1, prob = q) }; if (t > burn) D[t - burn, ] <- x[nodes] }; D <- as.data.frame(D) }
  if (sum(w) == 0) stop("no sample agrees with the evidence"); r <- lengths(lev[nodes]); i <- 1; m <- 1; for (q in nodes) { i <- i + (D[[q]] - 1) * m; m <- m * r[[q]] }; T <- numeric(m); z <- rowsum(w, i); T[as.integer(rownames(z))] <- z
  ess <- if (method == "gibbs") { z <- (i == i[length(i)]) * 1; if (var(z) == 0) NA else { a <- stats::acf(z, lag.max = 200, plot = FALSE)$acf[-1]; k <- which(a < 0.02)[1]; n / (1 + 2 * sum(a[seq_len(if (is.na(k)) length(a) else k - 1)])) } } else sum(w)^2 / sum(w^2)
  list(prob = structure(array(T / sum(w), r, lev[nodes]), class = "table"), ess = ess, draws = as.data.frame(D), weights = w) })

#' @rdname bn_query
#' @export
bn_clinic <- function() { yn <- c("no", "yes"); cpt <- function(p) rbind(1 - p, p); g <- bn_dag("[age][smoke][htn|age][dm|age][af|age:htn][ckd|htn:dm][stroke|htn:af:smoke][disability|age:stroke]")
  p <- list(age = 0.4, smoke = 0.3, htn = c(0.2, 0.55), dm = c(0.1, 0.25), af = c(0.02, 0.1, 0.05, 0.2), ckd = c(0.03, 0.12, 0.15, 0.35), stroke = c(0.02, 0.08, 0.12, 0.3, 0.05, 0.16, 0.22, 0.45), disability = c(0.03, 0.12, 0.4, 0.65))
  lev <- setNames(rep(list(yn), 8), names(p)); lev$age <- c("<65", ">=65"); N <- lapply(setNames(names(p), names(p)), function(j) { a <- .pa(g, j); list(parents = a, prob = array(cpt(p[[j]]), rep(2, length(a) + 1), lev[c(j, a)])) })
  structure(list(dag = g, type = "discrete", nodes = N, levels = lev, n = NA, layout = cbind(x = c(0.42, 0.95, 0.42, 0.05, 0.75, 0.05, 0.62, 0.62), y = c(0.95, 0.62, 0.68, 0.62, 0.72, 0.25, 0.36, 0.06))), class = "omniml_bn") }

#' Structure learning of Bayesian networks
#'
#' `bn_learn()` searches a graph by hill climbing on a decomposable score
#' (`"hc"`) or by conditional independence tests (`"pc"`, order-independent
#' version of the PC algorithm). `bn_score()` computes the score of a graph,
#' `ci_test()` a single test, and `bn_boot()` repeats the search on bootstrap samples.
#'
#' The scores are larger for better graphs: `"loglik"`, `"aic"`, `"bic"`
#' (log-likelihood minus `d / 2 * log(n)`) and, for categorical data, `"bdeu"`, the
#' logarithm of the marginal likelihood with a uniform Dirichlet prior of total size `iss`.
#' The tests are the likelihood ratio test (G) for categorical data and Fisher's
#' z test of the partial correlation for numeric data.
#'
#' @param data Data frame, all variables categorical or all numeric, without missing values.
#' @param method `"hc"` or `"pc"`.
#' @param score,type Name of the score.
#' @param iss Imaginary sample size of the prior.
#' @param whitelist,blacklist Matrices with two columns (from, to) of edges that
#'   must be or must not be in the graph.
#' @param max_parents Largest number of parents.
#' @param restarts Number of restarts of the hill climbing. They start in turn from a graph
#'   equivalent to the best one, from such a graph with some edges changed, and from a random graph.
#' @param alpha Significance level of the tests.
#' @param dag A graph.
#' @param x,y,given Names of variables.
#' @param B Number of bootstrap samples.
#' @param seed Random seed.
#' @param ... Arguments of `bn_learn()`.
#' @return `bn_learn()`: a graph with the attribute `score` (`"hc"`) or the graph of
#'   an equivalence class with the attribute `tests` (`"pc"`); `bn_boot()`: a data
#'   frame with the proportion of samples that contain an edge (`strength`) and
#'   the proportion of the direction from -> to among them (`direction`; edges
#'   without direction in the equivalence class count one half).
#' @examples
#' d <- bn_sample(bn_clinic(), 3000, seed = 1)
#' g <- bn_learn(d); g; attr(g, "score")
#' bn_learn(d, "pc")
#' ci_test("htn", "dm", "age", d)
#' @export
bn_learn <- function(data, method = c("hc", "pc"), score = "bic", iss = 1, whitelist = NULL, blacklist = NULL, max_parents = 4, restarts = 20, alpha = 0.01, seed = 1) {
  method <- match.arg(method); num <- vapply(data, is.numeric, NA); if (any(num) && !all(num)) stop("the variables must be all categorical or all numeric"); if (!all(num)) data <- .bn_factors(data); if (anyNA(data)) stop("missing values are not allowed"); v <- names(data); p <- length(v)
  W <- B <- matrix(FALSE, p, p, dimnames = list(v, v)); if (!is.null(whitelist)) W[matrix(as.matrix(whitelist), ncol = 2)] <- TRUE; if (!is.null(blacklist)) B[matrix(as.matrix(blacklist), ncol = 2)] <- TRUE; diag(B) <- TRUE
  if (method == "pc") { if (any(W)) stop("the PC algorithm does not support 'whitelist'"); return(.pc(data, alpha, B, max_parents)) }
  cache <- new.env(); ls <- .local_score(data, score, iss); loc <- function(j, pa) { key <- paste0(j, "|", paste(pa, collapse = ",")); if (is.null(s <- cache[[key]])) { s <- ls(j, pa); assign(key, s, cache) }; s }
  reach <- function(A) { R <- A > 0; for (k in seq_len(p)) R <- R | outer(R[, k], R[k, ], "&"); R }
  climb <- function(A) { cur <- vapply(seq_len(p), function(j) loc(j, which(A[, j] == 1)), 0)
    repeat { R <- reach(A); best <- 1e-8; op <- NULL
      for (j in seq_len(p)) { pa <- which(A[, j] == 1); for (i in seq_len(p)) { if (i == j) next
        if (A[i, j] == 1) { if (W[i, j]) next; d <- loc(j, setdiff(pa, i)) - cur[j]; if (d > best) { best <- d; op <- c(i, j, 0) }
          if (!B[j, i] && sum(A[, i]) < max_parents) { A2 <- A; A2[i, j] <- 0L; if (!reach(A2)[i, j]) { d2 <- d + loc(i, sort(c(which(A[, i] == 1), j))) - cur[i]; if (d2 > best) { best <- d2; op <- c(i, j, 2) } } }
        } else if (A[j, i] == 0 && !B[i, j] && length(pa) < max_parents && !R[j, i]) { d <- loc(j, sort(c(pa, i))) - cur[j]; if (d > best) { best <- d; op <- c(i, j, 1) } } } }
      if (is.null(op)) break; i <- op[1]; j <- op[2]; A[i, j] <- as.integer(op[3] == 1); if (op[3] == 2) A[j, i] <- 1L; for (k in c(i, j)) cur[k] <- loc(k, which(A[, k] == 1)) }
    list(A = A, s = sum(cur)) }
  best <- climb(W * 1L)
  if (restarts) .with_seed(seed, for (r in seq_len(restarts)) { A <- if (r %% 3 == 0) W * 1L else best$A                       # every third restart: from a random graph
    if (r %% 3 != 0) for (k in seq_len(4 * p)) { C <- which(A == 1 & !W & !t(B), arr.ind = TRUE); if (!nrow(C)) break; C <- C[apply(C, 1, function(e) all(A[-e[1], e[2]] == A[-e[1], e[1]])) & colSums(A)[C[, 1]] < max_parents, , drop = FALSE]     # covered edges
      if (!nrow(C)) break; e <- C[sample.int(nrow(C), 1), ]; A[e[1], e[2]] <- 0L; A[e[2], e[1]] <- 1L }
    if (r %% 3 != 1) for (k in seq_len(if (r %% 3 == 0) 4 * p else ceiling(p / 2))) { i <- sample.int(p, 2); if (A[i[1], i[2]] == 1) { if (!W[i[1], i[2]]) A[i[1], i[2]] <- 0L } else if (A[i[2], i[1]] == 0 && !B[i[1], i[2]] && sum(A[, i[2]]) < max_parents && !reach(A)[i[2], i[1]]) A[i[1], i[2]] <- 1L }
    new <- climb(A); if (new$s > best$s - 1e-8) best <- new })
  structure(.dag(best$A), score = best$s) }

.local_score <- function(data, type, iss = 1) { type <- match.arg(type, c("bic", "aic", "loglik", "bdeu")); n <- nrow(data)
  if (is.numeric(data[[1]])) { if (type == "bdeu") stop("the BDeu score needs categorical data"); X <- as.matrix(data); return(function(j, pa) { e <- stats::lm.fit(cbind(1, X[, pa, drop = FALSE]), X[, j])$residuals; k <- length(pa) + 2; -n / 2 * (log(2 * pi * mean(e^2)) + 1) - switch(type, bic = k / 2 * log(n), aic = k, 0) }) }
  I <- lapply(data, as.integer); r <- vapply(data, nlevels, 0L)
  function(j, pa) { i <- I[[j]]; m <- r[j]; for (k in pa) { i <- i + (I[[k]] - 1) * m; m <- m * r[k] }; N <- matrix(tabulate(i, m), r[j]); q <- colSums(N); Q <- ncol(N)
    if (type == "bdeu") { a <- iss / Q; b <- iss / m; return(sum(lgamma(a) - lgamma(a + q)) + sum(lgamma(b + N) - lgamma(b))) }
    ll <- sum(N[N > 0] * log(N[N > 0])) - sum(q[q > 0] * log(q[q > 0])); k <- (r[j] - 1) * Q; unname(ll - switch(type, bic = k / 2 * log(n), aic = k, 0)) } }

#' @rdname bn_learn
#' @export
bn_score <- function(dag, data, type = "bic", iss = 1) { if (inherits(dag, "omniml_bn")) dag <- dag$dag; if (!all(colnames(dag) %in% names(data))) stop("the nodes must be columns of 'data'"); v <- colnames(dag); data <- data[v]; if (!is.numeric(data[[1]])) data <- .bn_factors(data); f <- .local_score(data, type, iss); sum(vapply(seq_along(v), function(j) f(j, which(unclass(dag)[, j] == 1)), 0)) }

#' @rdname bn_learn
#' @export
ci_test <- function(x, y, given = character(0), data) {
  if (is.numeric(data[[x]])) { R <- stats::cor(data[c(x, y, given)]); P <- solve(R); r <- -P[1, 2] / sqrt(P[1, 1] * P[2, 2]); z <- sqrt(nrow(data) - length(given) - 3) * atanh(max(min(r, 1 - 1e-12), -1 + 1e-12)); return(c(statistic = z, df = NA, p.value = 2 * pnorm(-abs(z)), estimate = r)) }
  z <- if (length(given)) as.integer(interaction(data[given], drop = TRUE)) else rep(1L, nrow(data)); a <- factor(data[[x]]); b <- factor(data[[y]]); G <- 2 * nrow(data) * cond_mutual_info(a, b, z); df <- 0
  T <- table(a, b, z); for (k in seq_len(dim(T)[3])) { M <- matrix(T[, , k], nlevels(a)); df <- df + max(sum(rowSums(M) > 0) - 1, 0) * max(sum(colSums(M) > 0) - 1, 0) }     # empty margins do not count
  c(statistic = G, df = df, p.value = if (df == 0) 1 else pchisq(G, df, lower.tail = FALSE), estimate = G / (2 * nrow(data))) }

.pc <- function(data, alpha, B, max_size) { v <- names(data); p <- length(v); A <- matrix(1L, p, p, dimnames = list(v, v)); A[B & t(B)] <- 0L; diag(A) <- 0L; sep <- list(); m <- 0; l <- 0
  while (l <= max_size && any(colSums(A) > l)) { N <- A; for (i in seq_len(p - 1)) for (j in (i + 1):p) { if (A[i, j] == 0) next; done <- FALSE
      for (s in list(setdiff(which(N[, i] == 1), j), setdiff(which(N[, j] == 1), i))) { if (length(s) < l || done) next; C <- if (l == 0) matrix(integer(0), 0, 1) else if (length(s) == 1) matrix(s) else utils::combn(s, l)
        for (k in seq_len(ncol(C))) { m <- m + 1; if (ci_test(v[i], v[j], v[C[, k]], data)[["p.value"]] > alpha) { A[i, j] <- A[j, i] <- 0L; sep[[paste(i, j)]] <- C[, k]; done <- TRUE; break } } } }; l <- l + 1 }
  G <- A; for (k in seq_len(p)) { n <- which(A[, k] == 1); if (length(n) > 1) { C <- utils::combn(n, 2); for (h in seq_len(ncol(C))) { i <- min(C[, h]); j <- max(C[, h]); if (A[i, j] == 0 && !is.null(s <- sep[[paste(i, j)]]) && !k %in% s) { if (G[i, k] == 1) G[k, i] <- 0L; if (G[j, k] == 1) G[k, j] <- 0L } } } }
  for (i in seq_len(p)) for (j in seq_len(p)) if (G[i, j] == 1 && G[j, i] == 1 && B[i, j] && !B[j, i]) G[i, j] <- 0L
  structure(.dag(.meek(G)), tests = m) }

#' @rdname bn_learn
#' @export
bn_boot <- function(data, B = 100, ..., seed = 1) { v <- names(data); p <- length(v); S <- D <- matrix(0, p, p, dimnames = list(v, v)); .with_seed(seed, for (b in seq_len(B)) { d <- data[sample.int(nrow(data), replace = TRUE), , drop = FALSE]; G <- unclass(cpdag(bn_learn(d, ...))); attributes(G) <- list(dim = c(p, p)); u <- G == 1 & t(G) == 1; S <- S + (G | t(G)); D <- D + G * ifelse(u, 0.5, 1) })
  e <- which(upper.tri(S) & S > 0, arr.ind = TRUE); f <- D[e] >= D[e[, 2:1, drop = FALSE]]; e[!f, ] <- e[!f, 2:1]; r <- data.frame(from = v[e[, 1]], to = v[e[, 2]], strength = S[e] / B, direction = D[e] / S[e]); r <- r[order(-r$strength, -r$direction), ]; rownames(r) <- NULL; r }
