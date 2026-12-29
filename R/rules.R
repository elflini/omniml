# ---- propositional rules ----------------------------------------------------------------

# predictors of a formula; ordered factors keep their levels
.rule_xy <- function(formula, data, outcome = TRUE) { mf <- stats::model.frame(formula, data, na.action = stats::na.pass); y <- stats::model.response(mf); if (anyNA(y)) stop("missing outcome"); X <- mf[-1]; tl <- attr(stats::terms(mf), "term.labels"); if (length(bad <- grep("^`", tl, value = TRUE))) stop("rename the predictors with non-syntactic names: ", paste(bad, collapse = ", ")); if (!all(tl %in% names(X))) stop("the predictors must be variables of 'data'"); X <- X[tl]; for (j in names(X)) if (is.character(X[[j]]) || is.logical(X[[j]])) X[[j]] <- factor(X[[j]]); if (!ncol(X)) stop("no predictors"); if (!all(grepl("^[.A-Za-z][.A-Za-z0-9_]*$", names(X)))) stop("the predictors must be variables of 'data'"); list(X = X, y = if (outcome) .classes(y) else y, mf = mf) }
.nice_cut <- function(a, b) { m <- (a + b) / 2; for (d in 1:15) { r <- signif(m, d); if (r >= a && r < b) return(r) }; a }
.num <- function(v) format(v, digits = 15, scientific = FALSE, trim = TRUE)

# candidate literals with their truth values (missing values satisfy no literal)
.literals <- function(X, pos = NULL, max_cuts = 30, negate = TRUE) { T <- character(0); V <- integer(0); G <- character(0); M <- list(); for (j in seq_along(X)) { x <- X[[j]]; v <- names(X)[j]
    if (is.factor(x) && !is.ordered(x)) { l <- levels(droplevels(x)); if (length(l) < 2) next; for (a in l) { T <- c(T, paste0(v, " = ", a)); V <- c(V, j); G <- c(G, "="); M[[length(M) + 1]] <- !is.na(x) & x == a }; if (negate && length(l) > 2) for (a in l) { T <- c(T, paste0(v, " != ", a)); V <- c(V, j); G <- c(G, "!="); M[[length(M) + 1]] <- !is.na(x) & x != a }
    } else { ord <- is.ordered(x); lx <- levels(x); x <- as.numeric(x); u <- sort(unique(x[!is.na(x)])); if (length(u) < 2) next; k <- seq_len(length(u) - 1)
      if (!is.null(pos)) { a <- tapply(pos[!is.na(x)], factor(x[!is.na(x)], u), function(z) if (all(z)) 1 else if (!any(z)) 0 else 2); k <- k[a[k] != a[k + 1] | a[k] == 2] }; if (!length(k)) next; if (length(k) > max_cuts) { q <- unique(stats::quantile(x, seq_len(max_cuts) / (max_cuts + 1), na.rm = TRUE, names = FALSE)); k <- sort(unique(vapply(q, function(z) k[which.min(abs(u[k] - z))], 0L))) }
      for (i in k) { ct <- if (ord) NA else .nice_cut(u[i], u[i + 1]); s <- !is.na(x) & x <= u[i]; T <- c(T, if (ord) paste0(v, c(" <= ", " >= "), lx[c(u[i], u[i + 1])]) else paste0(v, c(" <= ", " > "), .num(ct))); V <- c(V, j, j); G <- c(G, "<=", ">"); M[[length(M) + 1]] <- s; M[[length(M) + 1]] <- !is.na(x) & !s } } }
  if (!length(T)) stop("no candidate conditions"); list(text = T, var = V, op = G, M = matrix(as.numeric(unlist(M)), nrow(X))) }

.parse_literal <- function(s) { m <- regmatches(s, regexec("^\\s*([.A-Za-z][.A-Za-z0-9_]*)\\s*(<=|>=|!=|==|<|>|=)\\s*(.+?)\\s*$", s, perl = TRUE))[[1]]; if (length(m) != 4) stop("cannot read the condition '", s, "'"); list(var = m[2], op = if (m[3] == "==") "=" else m[3], val = gsub("^['\"]|['\"]$", "", m[4])) }
.rule_split <- function(r) { s <- trimws(strsplit(r, "&", fixed = TRUE)[[1]]); s[s != "TRUE" & nzchar(s)] }
.rule_length <- function(rules) vapply(rules, function(r) length(.rule_split(r)), 0L, USE.NAMES = FALSE)
# drops conditions that are implied by others of the same variable
.rule_simplify <- function(r, data = NULL) { s <- .rule_split(r); if (length(s) < 2) return(if (length(s)) s else "TRUE"); L <- lapply(s, .parse_literal); k <- rep(TRUE, length(s)); v <- vapply(L, `[[`, "", "var"); o <- vapply(L, `[[`, "", "op"); val <- vapply(L, `[[`, "", "val"); n <- suppressWarnings(as.numeric(val))
  for (u in unique(v)) { lv <- if (!is.null(data) && is.ordered(data[[u]])) levels(data[[u]]); z <- if (is.null(lv)) n else match(val, lv); for (op in c("<=", "<", ">", ">=")) { i <- which(v == u & o == op); if (length(i) > 1 && !anyNA(z[i])) k[setdiff(i, i[if (op %in% c("<=", "<")) which.min(z[i]) else which.max(z[i])])] <- FALSE }; e <- which(v == u & o == "="); if (length(e)) k[v == u & o == "!=" & !val %in% val[e]] <- FALSE }; k[duplicated(s)] <- FALSE; paste(s[k], collapse = " & ") }

#' Rules and their quality
#'
#' A rule is written as text: conditions `variable operator value` that are joined by `&`, for example `"age > 65 & stage >= III"`. The operators are `<=`, `<`, `>`, `>=` (numeric variables and ordered factors), `=` and `!=`; `"TRUE"` is the empty rule. A missing value does not satisfy a condition.
#'
#' `rule_cover()` returns the observations that satisfy the rules, `rule_quality()` computes measures from the numbers of covered positive and negative cases, `rule_stats()` does so for rules and data,
#' `rule_overlap()` returns the Jaccard coefficients of the covered sets and `foil_gain()` the information gain of FOIL.
#'
#' @param rules Character vector with rules.
#' @param data Data frame.
#' @param p,n Numbers of positive and negative cases that are covered.
#' @param P,N Numbers of positive and negative cases in the data.
#' @param m Parameter of the m-estimate.
#' @param K Number of classes in the Laplace estimate.
#' @return `rule_cover()`: logical matrix with one column per rule (a vector for one rule). `rule_quality()`: data frame with `support`, `precision`, `recall`, `specificity`, `laplace`, `m_estimate`, `wracc`, `lift`, information gain `ig` and the p-value `p_value` of the exact test of association.
#' @examples
#' d <- sim_triage(500, seed = 1)
#' rule_stats(c("lactate > 2.8", "lactate > 2.8 & age > 68", "stage >= III & age > 60"), death30 ~ ., d)
#' @export
rule_cover <- function(rules, data) { one <- function(r) { z <- rep(TRUE, nrow(data)); for (s in .rule_split(r)) { l <- .parse_literal(s); if (!l$var %in% names(data)) stop("unknown variable ", l$var); x <- data[[l$var]]; v <- l$val; if (is.ordered(x)) { v <- match(v, levels(x)); if (is.na(v)) stop("unknown value ", l$val, " of ", l$var); x <- as.integer(x) } else if (is.numeric(x)) { v <- suppressWarnings(as.numeric(v)); if (is.na(v)) stop("a number is required in '", s, "'") } else { if (!l$op %in% c("=", "!=")) stop("'", l$op, "' needs a numeric variable or an ordered factor"); x <- as.character(x) }
      t <- switch(l$op, `<=` = x <= v, `<` = x < v, `>` = x > v, `>=` = x >= v, `=` = x == v, `!=` = x != v); z <- z & !is.na(t) & t }; z }; C <- matrix(vapply(rules, one, logical(nrow(data))), nrow(data), dimnames = list(NULL, NULL)); if (length(rules) == 1) C[, 1] else C }

#' @rdname rule_cover
#' @export
rule_quality <- function(p, n, P, N, m = 2, K = 2) { T <- P + N; pi <- P / T; c <- p + n; h <- function(q) -(.xlx(q) + .xlx(1 - q)) / log(2); pr <- ifelse(c > 0, p / c, NA); u <- T - c; data.frame(p = p, n = n, support = c / T, precision = pr, recall = p / P, specificity = (N - n) / N, laplace = (p + 1) / (c + K), m_estimate = (p + m * pi) / (c + m), wracc = c / T * (ifelse(c > 0, pr, pi) - pi), lift = pr / pi, ig = h(pi) - ifelse(c > 0, c / T * h(p / pmax(c, 1)), 0) - ifelse(u > 0, u / T * h((P - p) / pmax(u, 1)), 0), p_value = stats::phyper(p - 1, P, N, c, lower.tail = FALSE)) }

#' @rdname rule_cover
#' @param formula Model formula with the outcome.
#' @param target Class that the rules predict; by default the second one.
#' @export
rule_stats <- function(rules, formula, data, target = NULL, m = 2) { y <- .rule_pos(formula, data, target); C <- as.matrix(rule_cover(rules, data)); cbind(data.frame(rule = rules, length = .rule_length(rules)), rule_quality(colSums(C & y$pos), colSums(C & !y$pos), sum(y$pos), sum(!y$pos), m)) }
.rule_pos <- function(formula, data, target = NULL) { y <- .classes(eval(formula[[2]], data, environment(formula))); if (length(y) != nrow(data)) stop("missing outcome"); target <- if (is.null(target)) levels(y)[2] else as.character(target); if (!target %in% levels(y)) stop("unknown class ", target); list(pos = y == target, target = target, y = y) }

#' @rdname rule_cover
#' @export
rule_overlap <- function(rules, data) { C <- as.matrix(rule_cover(rules, data)) * 1; I <- crossprod(C); s <- diag(I); U <- outer(s, s, "+") - I; J <- ifelse(U > 0, I / U, 1); dimnames(J) <- NULL; J }

#' @rdname rule_cover
#' @param p0,n0,p1,n1 Numbers of covered positive and negative cases before and after a condition is added.
#' @param t Number of positive cases (bindings) that are kept.
#' @export
foil_gain <- function(p0, n0, p1, n1, t = p1) { g <- t * (log2(p1 / (p1 + n1)) - log2(p0 / (p0 + n0))); z <- rep_len(p1, length(g)) == 0; replace(g, !is.na(z) & z, 0) }

.rq <- function(measure, p, n, P, N, m = 2, K = 2) { c <- p + n; switch(measure, precision = ifelse(c > 0, p / c, 0), laplace = (p + 1) / (c + K), m_estimate = (p + m * P / (P + N)) / (c + m), wracc = (p - c * P / (P + N)) / (P + N), accuracy = (p - n) / (P + N), ripper = ifelse(c > 0, (p - n) / c, -1), ig = { T <- P + N; h <- function(q) -(.xlx(q) + .xlx(1 - q)) / log(2); u <- T - c; g <- h(P / T) - ifelse(c > 0, c / T * h(p / pmax(c, 1e-300)), 0) - ifelse(u > 0, u / T * h(pmin(pmax((P - p) / pmax(u, 1e-300), 0), 1)), 0); g * sign(p / pmax(c, 1e-300) - P / T) }, stop("unknown measure")) }

# top-down search; wp, wn: weights of positive and negative cases; start: cases covered by the initial rule
.beam_rule <- function(L, wp, wn, measure, beam, max_len, min_cover, m = 2, K = 2, P = sum(wp), N = sum(wn), start = rep(1, nrow(L$M)), tol = 1e-12) { e <- list(lit = integer(0), cov = start, q = .rq(measure, sum(wp * start), sum(wn * start), P, N, m, K)); e$p <- sum(wp * start); e$n <- sum(wn * start); best <- e; B <- list(e); tr <- list(e); ev <- 0
  for (d in seq_len(max_len)) { C <- NULL; for (b in seq_along(B)) { s <- B[[b]]; p <- drop(crossprod(L$M, wp * s$cov)); n <- drop(crossprod(L$M, wn * s$cov)); ev <- ev + length(p); k <- which(p + n >= min_cover & p > 0 & p + n < s$p + s$n - tol); if (length(k)) C <- rbind(C, cbind(b, k, p[k], n[k], .rq(measure, p[k], n[k], P, N, m, K))) }
    if (is.null(C)) break; C <- C[order(-C[, 5], C[, 3] + C[, 4], decreasing = c(FALSE, TRUE), method = "radix"), , drop = FALSE]; NB <- list(); key <- character(0); for (i in seq_len(nrow(C))) { if (length(NB) >= beam) break; s <- B[[C[i, 1]]]; cv <- s$cov * L$M[, C[i, 2]]; h <- paste(which(cv > 0), collapse = " "); if (h %in% key) next; key <- c(key, h); NB[[length(NB) + 1]] <- list(lit = c(s$lit, C[i, 2]), cov = cv, p = C[i, 3], n = C[i, 4], q = C[i, 5]) }
    B <- NB; tr <- c(tr, B[1]); if (B[[1]]$q > best$q + tol) best <- B[[1]] }; best$trace <- tr; best$evaluated <- ev; best }
# depth-first search with an optimistic estimate: the measure of a rule that keeps all positive and no negative cases
.optimal_rule <- function(L, wp, wn, measure, max_len, min_cover, m = 2, K = 2, bound = TRUE) { P <- sum(wp); N <- sum(wn); J <- ncol(L$M); best <- list(lit = integer(0), q = .rq(measure, P, N, P, N, m, K), p = P, n = N, cov = rep(1, nrow(L$M))); ev <- 0
  up <- function(p, n) if (measure %in% c("precision", "laplace", "m_estimate", "ripper")) { q <- pmax(p, 0); .rq(measure, q, pmax(min_cover - q, 0) * 0, P, N, m, K) } else .rq(measure, p, 0 * n, P, N, m, K)
  rec <- function(lit, cov, last, d) { if (last >= J) return(invisible()); k <- (last + 1):J; M <- L$M[, k, drop = FALSE]; p <- drop(crossprod(M, wp * cov)); n <- drop(crossprod(M, wn * cov)); ev <<- ev + length(k); q <- .rq(measure, p, n, P, N, m, K); ok <- p + n >= min_cover & p > 0; i <- which(ok & q > best$q + 1e-12); if (length(i)) { i <- i[which.max(q[i])]; best <<- list(lit = c(lit, k[i]), q = q[i], p = p[i], n = n[i], cov = cov * L$M[, k[i]]) }
    if (d < max_len) { b <- up(p, n); for (i in order(-b)) { if (!ok[i]) next; if (bound && b[i] <= best$q + 1e-12) break; rec(c(lit, k[i]), cov * L$M[, k[i]], k[i], d + 1) } } }; rec(integer(0), rep(1, nrow(L$M)), 0, 1); best$evaluated <- ev; best }

#' Search for one rule
#'
#' `best_rule()` adds conditions to the empty rule. `"beam"` keeps the best `beam` partial rules in every step (`beam = 1`: greedy search), `"optimal"` finds the best rule with at most `max_len` conditions by branch and bound.
#' `rule_candidates()` lists the best rules of all rules with at most `max_len` conditions. `prune_rule()` removes conditions as long as the quality on `data` does not decrease (`"rep"`) or the upper confidence limit of the error rate does not increase (`"pessimistic"`).
#'
#' @param formula,data Model formula with a categorical outcome and data.
#' @param target Class that the rule predicts; by default the second one.
#' @param measure Quality measure: `"wracc"`, `"laplace"`, `"m_estimate"`, `"precision"`, `"ig"`, `"accuracy"` (difference of covered positive and negative cases) or `"ripper"`.
#' @param method Search method.
#' @param beam Width of the beam.
#' @param max_len Largest number of conditions.
#' @param min_cover Smallest number of covered cases.
#' @param max_cuts Largest number of thresholds of a numeric variable.
#' @param m Parameter of the m-estimate.
#' @param bound Use the bound in the branch-and-bound search?
#' @return `best_rule()`: list with the `rule`, its `quality`, `stats`, the number of `evaluated` rules and, for the beam search, the `trace` of the best partial rules. `rule_candidates()`: data frame as in [rule_stats()]. `prune_rule()`: list with the `rule` and the `path`.
#' @examples
#' d <- sim_triage(800, seed = 1); r <- best_rule(death30 ~ . - los, d); r$rule; r$trace
#' best_rule(death30 ~ . - los, d, method = "optimal", max_len = 2, max_cuts = 10)$rule
#' @export
best_rule <- function(formula, data, target = NULL, measure = "wracc", method = c("beam", "optimal"), beam = 5, max_len = 4, min_cover = 5, max_cuts = 30, m = 2, bound = TRUE) { method <- match.arg(method); d <- .rule_xy(formula, data); y <- .rule_pos(formula, data, target); L <- .literals(d$X, y$pos, max_cuts); wp <- y$pos * 1; wn <- 1 - wp; b <- if (method == "beam") .beam_rule(L, wp, wn, measure, beam, max_len, min_cover, m, nlevels(d$y)) else .optimal_rule(L, wp, wn, measure, max_len, min_cover, m, nlevels(d$y), bound)
  tx <- function(l) .rule_simplify(if (length(l)) paste(L$text[l], collapse = " & ") else "TRUE", d$X); r <- tx(b$lit); s <- rule_stats(r, formula, data, y$target, m); out <- list(rule = r, target = y$target, quality = b$q, stats = s, evaluated = b$evaluated); if (method == "beam") out$trace <- do.call(rbind, lapply(b$trace, function(t) data.frame(length = length(t$lit), rule = tx(t$lit), p = t$p, n = t$n, quality = t$q))); out }

#' @rdname best_rule
#' @param top Number of rules that are returned.
#' @export
rule_candidates <- function(formula, data, target = NULL, measure = "wracc", max_len = 2, min_cover = 5, max_cuts = 10, top = 50, m = 2) { d <- .rule_xy(formula, data); y <- .rule_pos(formula, data, target); L <- .literals(d$X, y$pos, max_cuts); wp <- y$pos * 1; wn <- 1 - wp; P <- sum(wp); N <- sum(wn); J <- ncol(L$M); R <- list(); rec <- function(lit, cov, last, len) { if (last >= J) return(); k <- (last + 1):J; M <- L$M[, k, drop = FALSE]; p <- drop(crossprod(M, wp * cov)); n <- drop(crossprod(M, wn * cov)); s <- sum(cov); ok <- which(p + n >= min_cover & p > 0 & p + n < s); if (!length(ok)) return(); R[[length(R) + 1]] <<- cbind(matrix(rep(c(lit, rep(0, max_len - length(lit))), each = length(ok)), length(ok)), len + 1, k[ok], p[ok], n[ok]); if (len + 1 < max_len) for (i in ok) rec(c(lit, k[i]), cov * L$M[, k[i]], k[i], len + 1) }
  rec(integer(0), rep(1, nrow(L$M)), 0, 0); A <- do.call(rbind, R); if (is.null(A)) stop("no rule covers enough cases"); q <- .rq(measure, A[, max_len + 3], A[, max_len + 4], P, N, m, nlevels(d$y)); o <- order(-q, A[, max_len + 1]); r <- character(0); key <- character(0)
  for (i in o) { l <- c(A[i, seq_len(max_len)], A[i, max_len + 2]); l <- l[l > 0]; h <- paste(which(rowSums(L$M[, l, drop = FALSE]) == length(l)), collapse = " "); if (h %in% key) next; key <- c(key, h); r <- c(r, .rule_simplify(paste(L$text[l], collapse = " & "), d$X)); if (length(r) >= top) break }; out <- rule_stats(r, formula, data, y$target, m); attr(out, "evaluated") <- nrow(A); out }

#' @rdname best_rule
#' @param rule Rule that is pruned.
#' @param conf Confidence of the upper limit in the pessimistic method (error probability `conf`).
#' @export
prune_rule <- function(rule, formula, data, target = NULL, method = c("rep", "pessimistic"), measure = "precision", conf = 0.25) { method <- match.arg(method); y <- .rule_pos(formula, data, target)$pos; f <- function(s) { c <- rule_cover(if (length(s)) paste(s, collapse = " & ") else "TRUE", data); p <- sum(c & y); n <- sum(c & !y); if (method == "rep") .rq(measure, p, n, sum(y), sum(!y)) else if (p + n == 0) -1 else -(if (n == p + n) 1 else stats::qbeta(1 - conf, n + 1, p)) }
  s <- .rule_split(rule); q <- f(s); path <- data.frame(rule = rule, length = length(s), score = q); while (length(s) > 1) { v <- vapply(seq_along(s), function(j) f(s[-j]), 0); j <- which.max(v); if (v[j] < q - 1e-12) break; s <- s[-j]; q <- v[j]; path <- rbind(path, data.frame(rule = paste(s, collapse = " & "), length = length(s), score = q)) }; if (method == "pessimistic") path$score <- -path$score; list(rule = paste(s, collapse = " & "), path = path) }

# ---- lists and sets of rules ------------------------------------------------------------

#' Decision lists and rule sets
#'
#' `rule_model()` combines given rules. In a list (`type = "list"`) the first rule that is satisfied decides, in a set the training counts of all satisfied rules are added; cases without a rule get the default class.
#' `cn2()` learns rules by sequential covering with a beam search. `ripper()` grows rules by the gain of FOIL on one part of the data, prunes them on the other part, stops by the description length and improves the rules in `optimise` passes.
#'
#' @param rules Character vector of rules, see [rule_cover()].
#' @param classes Class of every rule.
#' @param formula,data Model formula and data (for `rule_model()` the data that give the class frequencies).
#' @param type List or set.
#' @param default Default class; by default the most frequent class of the cases that satisfy no rule.
#' @return Object of class `omniml_rules` with the data frame `rules` (`rule`, `class`, the number `n` of cases for which the rule is used, `precision`), the class `counts`, `default`, and `type`. `predict()` returns the class, the probabilities (relative frequencies with Laplace correction), or the number of the rule that is used (`"rule"`, 0: default).
#' @examples
#' d <- sim_triage(1000, seed = 1); d$death30 <- factor(d$death30, 0:1, c("no", "yes"))
#' f <- ripper(death30 ~ . - los, d, seed = 1); f
#' mean(predict(f, d) == d$death30); cn2(Species ~ ., iris)
#' @export
rule_model <- function(rules, classes, formula, data, type = c("list", "set"), default = NULL) { type <- match.arg(type); d <- .rule_xy(formula, data); lev <- levels(d$y); classes <- as.character(classes); if (length(classes) != length(rules) || !all(classes %in% lev)) stop("invalid 'classes'"); .rules_object(rules, classes, d, type, default, formula) }
.rules_object <- function(rules, classes, d, type, default, formula, ...) { lev <- levels(d$y); K <- length(lev); Y <- diag(K)[as.integer(d$y), , drop = FALSE]; R <- length(rules); C <- matrix(if (R) rule_cover(rules, d$X) else logical(0), nrow(d$X), R); f <- if (R) max.col(cbind(C, TRUE) * 1, "first") else rep(1L, nrow(d$X)); U <- if (type == "list") matrix(outer(f, seq_len(R), "=="), nrow(d$X)) else C; N <- crossprod(U * 1, Y); dimnames(N) <- list(NULL, lev); un <- f == R + 1; D <- if (any(un)) colSums(Y[un, , drop = FALSE]) else colSums(Y); names(D) <- lev; if (is.null(default)) default <- lev[which.max(D)] else if (!default %in% lev) stop("unknown default class")
  n <- rowSums(N); structure(list(rules = data.frame(rule = as.character(rules), class = as.character(classes), length = .rule_length(rules), n = n, precision = if (R) ifelse(n > 0, N[cbind(seq_len(R), match(classes, lev))] / n, NA) else numeric(0)), counts = N, default = as.character(default), default_counts = D, type = type, levels = lev, formula = formula, ...), class = "omniml_rules") }

#' @rdname rule_model
#' @param object Rule model.
#' @param newdata Data frame.
#' @param ... Not used.
#' @export
predict.omniml_rules <- function(object, newdata, type = c("class", "prob", "rule"), ...) { type <- match.arg(type); R <- nrow(object$rules); m <- nrow(newdata); C <- matrix(if (R) rule_cover(object$rules$rule, newdata) else logical(0), m, R); f <- if (R) max.col(cbind(C, TRUE) * 1, "first") else rep(1L, m); if (type == "rule") return(ifelse(f > R, 0L, f)); K <- length(object$levels); N <- if (object$type == "list") rbind(object$counts, object$default_counts)[f, , drop = FALSE] else { S <- (C * 1) %*% object$counts; S[f > R, ] <- rep(object$default_counts, each = sum(f > R)); S }
  if (type == "prob") { P <- (N + 1) / (rowSums(N) + K); dimnames(P) <- list(NULL, object$levels); return(P) }; z <- if (object$type == "list") c(object$rules$class, object$default)[f] else { v <- object$levels[max.col(N, "first")]; v[f > R] <- object$default; v }; factor(z, object$levels) }

#' @export
print.omniml_rules <- function(x, digits = 2, ...) { R <- x$rules; cat(if (x$type == "list") "Decision list" else "Rule set", " with ", nrow(R), " rules and ", sum(R$length), " conditions (class ", x$formula[[2]], ")\n", sep = ""); for (i in seq_len(nrow(R))) cat(if (x$type == "list" && i > 1) "  ELSE IF " else "  IF ", R$rule[i], " THEN ", R$class[i], "  (n = ", R$n[i], ", precision = ", formatC(R$precision[i], digits = digits, format = "f"), ")\n", sep = ""); D <- x$default_counts; cat("  ", if (nrow(R)) "ELSE " else "", x$default, "  (n = ", sum(D), ", precision = ", formatC(D[[x$default]] / sum(D), digits = digits, format = "f"), ")\n", sep = ""); invisible(x) }

#' @rdname rule_model
#' @param ordered Learn a decision list (`TRUE`) or a rule set with separate rules for every class?
#' @param measure,beam,max_len,min_cover,max_cuts,m See [best_rule()].
#' @param alpha Level of the likelihood ratio test that a rule has to pass; 1: no test.
#' @param gamma Factor of the weights of positive cases that are covered (rule sets); 0 removes them.
#' @param max_rules Largest number of rules (per class in a rule set).
#' @export
cn2 <- function(formula, data, ordered = TRUE, measure = "laplace", beam = 5, max_len = 4, min_cover = 5, max_cuts = 20, alpha = 1, gamma = 0, max_rules = 30, m = 2) { d <- .rule_xy(formula, data); lev <- levels(d$y); K <- length(lev); n <- nrow(d$X); rules <- cls <- character(0); L <- .literals(d$X, NULL, max_cuts); tx <- function(l) .rule_simplify(paste(L$text[l], collapse = " & "), d$X); sig <- function(cov, w) { o <- tapply(cov * w, d$y, sum); o[is.na(o)] <- 0; e <- sum(o) * tapply(w, d$y, sum) / sum(w); s <- 2 * sum(ifelse(o > 0, o * log(o / e), 0)); stats::pchisq(s, K - 1, lower.tail = FALSE) <= alpha }
  if (ordered) { w <- rep(1, n); while (length(rules) < max_rules && sum(w) >= min_cover && length(unique(d$y[w > 0])) > 1) { b <- NULL; for (k in lev) { wp <- w * (d$y == k); if (!sum(wp)) next; wn <- w - wp; r <- .beam_rule(L, wp, wn, measure, beam, max_len, min_cover, m, K); r$gain <- r$q - .rq(measure, sum(wp), sum(wn), sum(wp), sum(wn), m, K); r$class <- k; if (length(r$lit) && (is.null(b) || r$q > b$q)) b <- r }; if (is.null(b) || b$gain <= 1e-9 || (alpha < 1 && !sig(b$cov, w))) break; rules <- c(rules, tx(b$lit)); a <- tapply(w * b$cov, d$y, sum); a[is.na(a)] <- 0; cls <- c(cls, if (a[[b$class]] >= max(a)) b$class else lev[which.max(a)]); w <- w * (1 - b$cov) }; return(.rules_object(rules, cls, d, "list", NULL, formula, method = "cn2")) }
  for (k in lev) { pos <- d$y == k; wp <- pos * 1; wn <- 1 - wp; P <- sum(wp); N <- sum(wn); cnt <- 0; while (cnt < max_rules && sum(wp) > 1e-6 * P) { r <- .beam_rule(L, wp, wn, measure, beam, max_len, min_cover * if (gamma > 0) 0.2 else 1, m, K, P, N); base <- .rq(measure, sum(wp), N, P, N, m, K); if (!length(r$lit) || r$q <= base + 1e-9 || sum(r$cov) < min_cover || r$p < r$n * 1e-9 || sum(r$cov * pos) / sum(r$cov) <= P / n || (alpha < 1 && !sig(r$cov, rep(1, n)))) break; t <- tx(r$lit); if (t %in% rules[cls == k]) break; rules <- c(rules, t); cls <- c(cls, k); cnt <- cnt + 1; wp <- wp * ifelse(r$cov > 0, gamma, 1) } }; .rules_object(rules, cls, d, "set", lev[which.max(table(d$y))], formula, method = "cn2") }

.log2choose <- function(n, k) lchoose(n, k) / log(2)
.lstar <- function(k) { if (k < 1) return(0); s <- log2(2.865064); x <- k; repeat { x <- log2(x); if (x <= 0) break; s <- s + x }; s }
.theory_bits <- function(len, J) if (!length(len)) .lstar(1) else .lstar(length(len) + 1) + sum(vapply(len, function(k) .lstar(k + 1) + .log2choose(J, k), 0))
.data_bits <- function(cov, pos) { a <- sum(cov); b <- length(cov) - a; log2(a + 1) + .log2choose(a, sum(cov & !pos)) + log2(b + 1) + .log2choose(b, sum(!cov & pos)) }

#' @rdname rule_model
#' @param target Class that the rules predict; by default the second one.
#' @param conditions Number of possible conditions; by default the number of candidate conditions of the data.
#' @export
rule_mdl <- function(rules, formula, data, target = NULL, conditions = NULL, max_cuts = 30) { y <- .rule_pos(formula, data, target)$pos; if (is.null(conditions)) conditions <- ncol(.literals(.rule_xy(formula, data)$X, NULL, max_cuts)$M); rules <- setdiff(rules, "TRUE"); cov <- if (length(rules)) rowSums(as.matrix(rule_cover(rules, data))) > 0 else rep(FALSE, nrow(data)); a <- .theory_bits(.rule_length(rules), conditions); b <- .data_bits(cov, y); c(theory = a, exceptions = b, total = a + b) }

#' @rdname rule_model
#' @param order Order of the classes; by default increasing frequency. The last class is the default.
#' @param prune Part of the data that is used for pruning.
#' @param optimise Number of optimisation passes.
#' @param slack A rule is added only if the description length exceeds the smallest one by at most `slack` bits.
#' @param seed Random seed.
#' @export
ripper <- function(formula, data, order = NULL, prune = 1 / 3, optimise = 2, min_cover = 2, max_len = 10, max_cuts = 50, slack = 64, seed = NULL) .with_seed(seed, { d <- .rule_xy(formula, data); lev <- levels(d$y); if (is.null(order)) order <- names(sort(table(d$y), method = "radix")); if (!setequal(order, lev)) stop("'order' must contain every class"); L <- .literals(d$X, NULL, max_cuts); J <- ncol(L$M); left <- rep(TRUE, nrow(d$X)); rules <- cls <- character(0); cv <- function(l) if (length(l)) rowSums(L$M[, l, drop = FALSE]) == length(l) else rep(TRUE, nrow(L$M))
  for (k in order[-length(order)]) { pos <- d$y == k; if (!any(pos & left)) next
    split <- function(a) { g <- logical(length(a)); for (s in list(which(a & pos), which(a & !pos))) if (length(s)) g[.resample_vec(s, ceiling(length(s) * (1 - prune)))] <- TRUE; g }
    grow <- function(l, g) { c <- g & cv(l); while (length(l) < max_len && any(c & !pos)) { p0 <- sum(c & pos); n0 <- sum(c & !pos); if (!p0) break; p <- drop(crossprod(L$M, c & pos)); n <- drop(crossprod(L$M, c & !pos)); v <- foil_gain(p0, n0, p, n); v[p + n < min_cover] <- -Inf; j <- which.max(v); if (v[j] <= 1e-9) break; l <- c(l, j); c <- c & L$M[, j] > 0 }; l }
    cut <- function(l, u, others = NULL) { if (!length(l) || !any(u)) return(l); s <- vapply(seq_along(l), function(i) { c <- cv(l[seq_len(i)]); if (is.null(others)) { a <- sum(c & u & pos); b <- sum(c & u & !pos); if (a + b) (a - b) / (a + b) else -1 } else mean(((c | others) == pos)[u]) }, 0); l[seq_len(which.max(s))] }
    dl <- function(R) .theory_bits(lengths(R), J) + { c <- if (length(R)) Reduce(`|`, lapply(R, cv)) else rep(FALSE, length(pos)); .data_bits(c[left], pos[left]) }
    cover <- function(R) { a <- left; for (r in R) a <- a & !cv(r); best <- dl(R); while (any(a & pos) && length(R) < 100) { g <- split(a); u <- a & !g; l <- cut(grow(integer(0), g), u); if (!length(l)) break; c <- cv(l); if (any(c & u) && mean(pos[c & u]) <= 0.5) break; if (!any(c & a & pos)) break; N <- c(R, list(l)); t <- dl(N); if (t > best + slack) break; best <- min(best, t); R <- N; a <- a & !c }; R }
    drop_rules <- function(R) { i <- length(R); while (i > 0 && length(R)) { if (dl(R[-i]) < dl(R)) R <- R[-i]; i <- i - 1 }; R }
    R <- drop_rules(cover(list())); for (pass in seq_len(optimise)) { for (i in seq_along(R)) { o <- if (length(R) > 1) Reduce(`|`, lapply(R[-i], cv)) else rep(FALSE, length(pos)); a <- left & !o; if (!any(a & pos)) next; g <- split(a); u <- left & !g; q <- list(R[[i]], cut(grow(integer(0), g), u, o), cut(grow(R[[i]], g), u, o)); v <- vapply(q, function(l) if (length(l)) { S <- R; S[[i]] <- l; dl(S) } else Inf, 0); R[[i]] <- q[[which.min(v)]] }; R <- drop_rules(cover(R)) }
    for (l in R) { rules <- c(rules, .rule_simplify(paste(L$text[l], collapse = " & "), d$X)); cls <- c(cls, k); left <- left & !cv(l) } }
  .rules_object(rules, cls, d, "list", order[length(order)], formula, method = "ripper") })

#' @rdname rule_model
#' @param method Learning algorithm.
#' @export
learner_rules <- function(method = c("ripper", "cn2"), ...) { method <- match.arg(method); dots <- list(...); ml_learner(if (method == "ripper") "RIPPER" else "CN2", function(formula, data) list(model = do.call(if (method == "ripper") ripper else cn2, c(list(formula, data), dots))), function(object, newdata) .class_prob(predict(object$model, newdata, "prob"), object$model$levels)) }

#' Selection, combination and stability of rules
#'
#' `rule_select()` chooses a subset of candidate rules for one class that minimises `errors / n + lambda * (number of rules) + mu * (number of conditions)`, where a case is predicted to belong to the class if it satisfies a selected rule; `"exact"` uses branch and bound, `"greedy"` adds the rule with the largest improvement.
#' `rule_stability()` repeats a learning algorithm on bootstrap samples.
#'
#' @param rules Character vector of candidate rules.
#' @param formula,data Model formula and data.
#' @param target Class that the rules predict; by default the second one.
#' @param lambda,mu Penalties of a rule and of a condition.
#' @param method Exact or greedy search.
#' @param max_rules Largest number of selected rules.
#' @return `rule_select()`: the selected `rules`, the `objective`, the `error` and the number of `evaluated` subsets. `rule_stability()`: list with the selection frequencies of `rules` and `variables`, the mean number of rules `size`, the mean `jaccard` similarity of the best matching rules and the mean `agreement` of the predictions of two models.
#' @examples
#' d <- sim_triage(500, seed = 1); r <- rule_candidates(death30 ~ . - los, d, top = 15)$rule
#' rule_select(r, death30 ~ ., d, lambda = 0.005)$rules
#' @export
rule_select <- function(rules, formula, data, target = NULL, lambda = 0.01, mu = 0, method = c("exact", "greedy"), max_rules = 5) { method <- match.arg(method); y <- .rule_pos(formula, data, target)$pos; C <- as.matrix(rule_cover(rules, data)); n <- length(y); R <- ncol(C); cost <- lambda + mu * .rule_length(rules); ev <- 0; obj <- function(s) mean((if (length(s)) rowSums(C[, s, drop = FALSE]) > 0 else rep(FALSE, n)) != y) + sum(cost[s])
  s <- integer(0); b <- obj(s); repeat { if (length(s) >= max_rules) break; k <- setdiff(seq_len(R), s); if (!length(k)) break; v <- vapply(k, function(j) obj(c(s, j)), 0); ev <- ev + length(k); if (min(v) >= b - 1e-12) break; s <- c(s, k[which.min(v)]); b <- min(v) }
  if (method == "exact") { o <- order(-colSums(C & y) + colSums(C & !y)); C <- C[, o, drop = FALSE]; cs <- cost[o]; rest <- matrix(FALSE, n, R + 1); for (j in rev(seq_len(R))) rest[, j] <- rest[, j + 1] | (C[, j] & y); best <- b; bs <- match(s, o); ev <- 0; mc <- rev(cummin(rev(cs)))
    rec <- function(j, cov, set, pen) { fp <- sum(cov & !y); if (j > R || length(set) >= max_rules) return(); if ((fp + sum(y & !cov & !rest[, j])) / n + pen + mc[j] >= best - 1e-12) return(); for (i in j:R) { nc <- cov | C[, i]; ev <<- ev + 1; e <- sum(nc != y) / n + pen + cs[i]; if (e < best - 1e-12) { best <<- e; bs <<- c(set, i) }; rec(i + 1, nc, c(set, i), pen + cs[i]) } }; rec(1, rep(FALSE, n), integer(0), 0); s <- o[bs]; b <- best }
  list(rules = rules[s], objective = b, error = b - sum(cost[s]), evaluated = ev) }

#' @rdname rule_select
#' @param fit Function of a data frame that returns a model of class `omniml_rules`.
#' @param B Number of bootstrap samples.
#' @param seed Random seed.
#' @export
rule_stability <- function(fit, data, B = 50, seed = NULL) .with_seed(seed, { F <- lapply(seq_len(B), function(b) { i <- sample.int(nrow(data), replace = TRUE); fit(data[i, , drop = FALSE]) }); r <- lapply(F, function(f) unique(f$rules$rule)); v <- lapply(r, function(s) unique(unlist(lapply(s, function(q) vapply(.rule_split(q), function(l) .parse_literal(l)$var, ""))))); tb <- function(x) { t <- sort(table(unlist(x)), decreasing = TRUE) / B; setNames(as.vector(t), names(t)) }; P <- vapply(F, function(f) as.integer(predict(f, data)), integer(nrow(data))); C <- lapply(r, function(s) if (length(s)) as.matrix(rule_cover(s, data)) * 1); a <- j <- numeric(0)
  for (q in seq_len(B - 1)) for (s in (q + 1):B) { a <- c(a, mean(P[, q] == P[, s])); if (!is.null(C[[q]]) && !is.null(C[[s]])) { I <- crossprod(C[[q]], C[[s]]); U <- outer(colSums(C[[q]]), colSums(C[[s]]), "+") - I; J <- I / pmax(U, 1); j <- c(j, mean(c(apply(J, 1, max), apply(J, 2, max)))) } }; list(rules = tb(r), variables = tb(v), size = mean(lengths(r)), jaccard = mean(j), agreement = mean(a)) })

#' Regression rules
#'
#' Decision list for a numeric outcome: every rule is found by a beam search that maximises the reduction of the residual sum of squares; the covered cases are removed. The conclusion is the mean or a linear model with ridge penalty.
#'
#' @param formula,data Model formula and data.
#' @param model Conclusion of the rules.
#' @param max_rules,max_len,min_cover,beam,max_cuts Settings of the search.
#' @param l2 Ridge penalty of the linear models (standardised predictors).
#' @return Object of class `omniml_rulereg` with the data frame `rules` and the `models`; `predict()` returns the numeric prediction.
#' @examples
#' d <- sim_friedman(300, 5, seed = 1); f <- regression_rules(y ~ ., d); f; cor(predict(f, d), d$y)^2
#' @export
regression_rules <- function(formula, data, model = c("mean", "linear"), max_rules = 8, max_len = 3, min_cover = 20, beam = 3, max_cuts = 15, l2 = 1) { model <- match.arg(model); d <- .rule_xy(formula, data, FALSE); y <- as.numeric(d$y); L <- .literals(d$X, NULL, max_cuts); n <- length(y); left <- rep(TRUE, n); num <- names(d$X)[vapply(d$X, is.numeric, NA)]; if (model == "linear" && !length(num)) stop("numeric predictors are required"); if (model == "linear" && anyNA(d$X[num])) stop("missing values"); fit <- function(i) { if (model == "mean") return(list(b0 = mean(y[i]))); Z <- as.matrix(d$X[i, num, drop = FALSE]); m <- colMeans(Z); s <- apply(Z, 2, stats::sd); s[!is.finite(s) | s == 0] <- 1; Z <- sweep(sweep(Z, 2, m), 2, s, "/"); b <- drop(solve(crossprod(Z) + l2 * diag(length(num)), crossprod(Z, y[i] - mean(y[i])))) / s; list(b0 = mean(y[i]) - sum(b * m), b = b) }; R <- character(0); F <- list(); N <- integer(0)
  while (length(R) < max_rules && sum(left) >= 2 * min_cover) { r <- y; if (model == "linear") { f <- fit(which(left)); r <- y - f$b0 - drop(as.matrix(d$X[num]) %*% f$b) }; S <- sum(r[left]); T <- sum(left); if (stats::var(r[left]) < 1e-12) break; red <- function(c, s) ifelse(c >= min_cover & T - c >= min_cover, s^2 / pmax(c, 1) + (S - s)^2 / pmax(T - c, 1) - S^2 / T, -Inf); B <- list(list(l = integer(0), c = left * 1)); best <- list(v = 0)
    for (dd in seq_len(max_len)) { A <- NULL; for (b in seq_along(B)) { c <- drop(crossprod(L$M, B[[b]]$c)); s <- drop(crossprod(L$M, B[[b]]$c * r)); v <- red(c, s); k <- which(is.finite(v) & c < sum(B[[b]]$c)); if (length(k)) A <- rbind(A, cbind(b, k, v[k])) }; if (is.null(A)) break; A <- A[order(-A[, 3]), , drop = FALSE]; A <- A[seq_len(min(beam, nrow(A))), , drop = FALSE]; B <- lapply(seq_len(nrow(A)), function(i) list(l = c(B[[A[i, 1]]]$l, A[i, 2]), c = B[[A[i, 1]]]$c * L$M[, A[i, 2]], v = A[i, 3])); if (B[[1]]$v > best$v * (1 + 1e-9)) best <- B[[1]] else break }
    if (is.null(best$l) || best$v < 0.01 * sum((y - mean(y))^2)) break; i <- which(best$c > 0); R <- c(R, .rule_simplify(paste(L$text[best$l], collapse = " & "), d$X)); F[[length(F) + 1]] <- fit(i); N <- c(N, length(i)); left <- left & best$c == 0 }
  if (any(left)) F[[length(F) + 1]] <- fit(which(left)) else F[[length(F) + 1]] <- fit(seq_len(n)); structure(list(rules = data.frame(rule = c(R, "TRUE"), n = c(N, sum(left)), mean = vapply(F, function(f) if (model == "mean") f$b0 else NA_real_, 0)), models = F, model = model, numeric = num, formula = formula), class = "omniml_rulereg") }

#' @rdname regression_rules
#' @param object Fitted model.
#' @param newdata Data frame.
#' @param ... Not used.
#' @export
predict.omniml_rulereg <- function(object, newdata, ...) { f <- max.col(as.matrix(rule_cover(object$rules$rule, newdata)) * 1, "first"); b0 <- vapply(object$models, `[[`, 0, "b0"); if (object$model == "mean") return(b0[f]); B <- vapply(object$models, `[[`, numeric(length(object$numeric)), "b"); B <- matrix(B, length(object$numeric)); b0[f] + rowSums(as.matrix(newdata[object$numeric]) * t(B)[f, , drop = FALSE]) }
#' @export
print.omniml_rulereg <- function(x, ...) { cat("Regression rules (", nrow(x$rules) - 1, " rules and a default)\n", sep = ""); for (i in seq_len(nrow(x$rules))) { m <- x$models[[i]]; cat("  ", if (x$rules$rule[i] == "TRUE") "ELSE " else paste0(if (i > 1) "ELSE ", "IF ", x$rules$rule[i], " THEN "), "y = ", format(m$b0, digits = 3), if (x$model == "linear") paste0(ifelse(m$b < 0, " - ", " + "), format(abs(m$b), digits = 2, trim = TRUE), " ", x$numeric, collapse = ""), "  (n = ", x$rules$n[i], ")\n", sep = "") }; invisible(x) }

#' Differentiable learning of rules
#'
#' Learns a disjunction of `K` conjunctions of binary variables and their negations by gradient descent: the conjunction is `prod(1 - w (1 - x))`, the disjunction `1 - prod(1 - r)`, with weights in (0, 1). Weights above one half give the logical rules.
#'
#' @param formula,data Model formula and data with binary (0/1) predictors and a binary outcome.
#' @param K Number of conjunctions.
#' @param l1 Penalty of the weights.
#' @param steps,lr Number of steps and learning rate.
#' @param restarts Number of random starts; the one with the smallest number of errors of the extracted rules (then conditions) is returned.
#' @param seed Random seed.
#' @return List with the `weights`, the extracted `rules`, the training `error` of the rules, the `soft` predictions and the loss `history`.
#' @examples
#' X <- as.data.frame(expand.grid(a = 0:1, b = 0:1, c = 0:1, d = 0:1)); X$y <- (X$a & X$b) | (X$c & !X$d)
#' dnf_net(y ~ ., X, K = 2, seed = 1)$rules
#' @export
dnf_net <- function(formula, data, K = 4, l1 = 0.005, steps = 500, lr = 0.05, restarts = 5, seed = NULL) .with_seed(seed, { d <- .rule_xy(formula, data); y <- (d$y == levels(d$y)[2]) * 1; X <- as.matrix(as.data.frame(lapply(d$X, function(x) as.numeric(as.character(x))))); if (!all(X %in% 0:1)) stop("binary predictors are required"); A <- 1 - cbind(X, 1 - X); nm <- c(paste0(colnames(X), " = 1"), paste0(colnames(X), " = 0")); J <- ncol(A); n <- nrow(X); best <- NULL
  loss <- function(p) { W <- 1 / (1 + exp(-p$a)); R <- exp(ad_mm(A, log(1 - W * 0.9999))); q <- 1 - exp(ad_mm(log(1 - R * 0.9999), matrix(1, K, 1))); q <- q * 0.9998 + 1e-4; ad_sum(log(q) * (-y) - log(1 - q) * (1 - y)) / n + ad_sum(W) * l1 }
  for (r in seq_len(restarts)) { p <- list(a = matrix(stats::rnorm(J * K, -1, 0.7), J, K)); o <- optimizer("adam", lr); h <- numeric(steps); for (t in seq_len(steps)) { g <- ad_grad(loss, p); h[t] <- attr(g, "value"); p <- o$step(p, g) }; W <- stats::plogis(p$a); H <- W > 0.5; use <- which(colSums(H) > 0); C <- vapply(use, function(k) rowSums(A[, H[, k], drop = FALSE]) == 0, logical(n)); C <- matrix(C, n); z <- if (length(use)) rowSums(C) > 0 else rep(FALSE, n); e <- mean(z != (y == 1)); s <- sum(H)
    if (is.null(best) || e < best$error || (e == best$error && s < best$size)) { ru <- vapply(use, function(k) paste(nm[H[, k]], collapse = " & "), ""); keep <- !duplicated(ru) & colSums(C) > 0; dimnames(W) <- list(nm, NULL); best <- list(weights = W, rules = ru[keep], error = e, size = s, soft = 1 - apply(1 - exp(A %*% log(1 - W * 0.9999)), 1, prod), history = h) } }; best })
