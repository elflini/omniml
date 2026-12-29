# ---- terms, atoms and clauses -----------------------------------------------------------

# variable: list(v = name); constant: character; compound term or atom: list(f = name, a = arguments)
.is_var <- function(t) is.list(t) && !is.null(t$v)
.is_fun <- function(t) is.list(t) && !is.null(t$f)
.split_top <- function(s, sep = ",") { ch <- strsplit(s, "", fixed = TRUE)[[1]]; d <- cumsum((ch == "(") - (ch == ")")); if (length(d) && (d[length(d)] != 0 || any(d < 0))) stop("unbalanced parentheses in '", s, "'"); k <- which(ch == sep & d == 0); b <- c(0, k, length(ch) + 1); trimws(vapply(seq_len(length(b) - 1), function(i) if (b[i] + 1 > b[i + 1] - 1) "" else paste(ch[(b[i] + 1):(b[i + 1] - 1)], collapse = ""), "")) }
.parse_term <- function(s) { s <- trimws(s); if (!nzchar(s)) stop("empty term"); if (grepl("^[a-z][A-Za-z0-9_]*\\(.*\\)$", s)) { i <- regexpr("(", s, fixed = TRUE); return(list(f = substr(s, 1, i - 1), a = lapply(.split_top(substr(s, i + 1, nchar(s) - 1)), .parse_term))) }; if (grepl("^[A-Z_][A-Za-z0-9_]*$", s)) return(list(v = s)); if (grepl("^[a-z0-9.+-][A-Za-z0-9_.+-]*$", s)) return(s); stop("cannot read the term '", s, "'") }
.infix <- c("!=", "<=", ">=", "=", "<", ">")
.parse_atom <- function(s) { s <- trimws(sub("\\.\\s*$", "", s)); m <- regmatches(s, regexec("^([^()<>=!]+?)\\s*(!=|<=|>=|=|<|>)\\s*([^()<>=!]+)$", s, perl = TRUE))[[1]]; if (length(m) == 4) return(list(f = m[3], a = list(.parse_term(m[2]), .parse_term(m[4])))); neg <- grepl("^not\\s+", s); if (neg) s <- sub("^not\\s+", "", s); t <- .parse_term(s); if (!.is_fun(t)) { if (is.character(t)) t <- list(f = t, a = list()) else stop("'", s, "' is not an atom") }; if (neg) t$neg <- TRUE; t }
.parse_clause <- function(s) { if (is.list(s)) return(s); s <- sub("\\.\\s*$", "", trimws(s)); s <- sub("<-", ":-", s, fixed = TRUE); p <- strsplit(s, ":-", fixed = TRUE)[[1]]; b <- if (length(p) > 1 && nzchar(trimws(p[2]))) lapply(.split_top(p[2]), .parse_atom) else list(); list(head = if (nzchar(trimws(p[1]))) .parse_atom(p[1]), body = b) }
.show_term <- function(t) if (.is_var(t)) t$v else if (.is_fun(t)) { if (t$f %in% .infix) paste(.show_term(t$a[[1]]), t$f, .show_term(t$a[[2]])) else paste0(if (isTRUE(t$neg)) "not ", t$f, if (length(t$a)) paste0("(", paste(vapply(t$a, .show_term, ""), collapse = ","), ")")) } else t
.show_clause <- function(c) paste0(if (!is.null(c$head)) .show_term(c$head), if (length(c$body)) paste0(" :- ", paste(vapply(c$body, .show_term, ""), collapse = ", ")))
.vars <- function(t) if (.is_var(t)) t$v else if (.is_fun(t)) unique(unlist(lapply(t$a, .vars))) else character(0)
.clause_vars <- function(c) unique(c(if (!is.null(c$head)) .vars(c$head), unlist(lapply(c$body, .vars))))
.subst <- function(t, th) { if (.is_var(t)) { r <- th[[t$v]]; if (is.null(r)) t else r } else if (.is_fun(t)) { t$a <- lapply(t$a, .subst, th); t } else t }
.deref <- function(t, th) { while (.is_var(t) && !is.null(th[[t$v]])) t <- th[[t$v]]; t }
.occurs <- function(v, t, th) { t <- .deref(t, th); if (.is_var(t)) t$v == v else if (.is_fun(t)) any(vapply(t$a, function(s) .occurs(v, s, th), NA)) else FALSE }
.mgu <- function(a, b, th = list()) { a <- .deref(a, th); b <- .deref(b, th); if (.is_var(a) && .is_var(b) && a$v == b$v) return(th); if (.is_var(a)) { if (.occurs(a$v, b, th)) return(NULL); th[[a$v]] <- b; return(th) }; if (.is_var(b)) return(.mgu(b, a, th)); if (.is_fun(a) && .is_fun(b)) { if (a$f != b$f || length(a$a) != length(b$a)) return(NULL); for (i in seq_along(a$a)) { th <- .mgu(a$a[[i]], b$a[[i]], th); if (is.null(th)) return(NULL) }; return(th) }; if (is.character(a) && is.character(b) && a == b) th else NULL }
.resolve <- function(t, th) { t <- .deref(t, th); if (.is_fun(t)) t$a <- lapply(t$a, .resolve, th); t }

#' Operations of first-order logic
#'
#' Terms are written as in Prolog: variables start with a capital letter, constants, functions and predicates with a small letter; a clause is written as `"head :- literal, literal"`. The body may contain comparisons such as `X != Y` or `A > 60`.
#'
#' `fol_unify()` returns the most general unifier of two atoms (or `NULL`), `fol_apply()` applies a substitution, `fol_lgg()` returns the least general generalisation of two atoms or clauses, and `fol_subsumes()` checks whether the first clause theta-subsumes the second.
#'
#' @param a,b Atoms or clauses.
#' @param x Atom or clause.
#' @param theta Named character vector: the terms that replace the variables.
#' @param reduce Remove redundant literals of a generalised clause?
#' @return `fol_unify()`: named character vector. `fol_subsumes()`: `TRUE` with the attribute `theta`, or `FALSE`.
#' @examples
#' fol_unify("parent(X, bob)", "parent(alice, Y)"); fol_unify("p(X, f(X))", "p(f(Y), Y)")
#' fol_lgg("parent(alice, bob)", "parent(carol, dave)")
#' fol_subsumes("related(X,Y) :- parent(X,Y)", "related(alice,bob) :- parent(alice,bob), female(alice)")
#' @export
fol_unify <- function(a, b) { th <- .mgu(.parse_atom(a), .parse_atom(b)); if (is.null(th)) return(NULL); vapply(th, function(t) .show_term(.resolve(t, th)), "") }

#' @rdname fol_unify
#' @export
fol_apply <- function(x, theta) { th <- lapply(theta, .parse_term); c <- .parse_clause(x); c$head <- if (!is.null(c$head)) .subst(c$head, th); c$body <- lapply(c$body, .subst, th); .show_clause(c) }

.lits <- function(c) c(if (!is.null(c$head)) list(list(h = TRUE, t = c$head)), lapply(c$body, function(t) list(h = FALSE, t = t)))
.match_term <- function(p, t, th) { if (.is_var(p)) { r <- th[[p$v]]; if (is.null(r)) { th[[p$v]] <- t; return(th) }; return(if (identical(r, t)) th) }; if (.is_fun(p)) { if (!.is_fun(t) || p$f != t$f || length(p$a) != length(t$a) || isTRUE(p$neg) != isTRUE(t$neg)) return(NULL); for (i in seq_along(p$a)) { th <- .match_term(p$a[[i]], t$a[[i]], th); if (is.null(th)) return(NULL) }; return(th) }; if (identical(p, t)) th else NULL }
.subsume <- function(c1, c2) { L1 <- .lits(c1); L2 <- .lits(c2); if (length(L1)) { k <- vapply(L1, function(l) sum(vapply(L2, function(m) m$h == l$h && m$t$f == l$t$f, NA)), 0); L1 <- L1[order(k)] }; rec <- function(i, th) { if (i > length(L1)) return(list(th = th)); for (m in L2) if (m$h == L1[[i]]$h) { t <- .match_term(L1[[i]]$t, m$t, th); if (!is.null(t)) { r <- rec(i + 1, t); if (!is.null(r)) return(r) } }; NULL }; rec(1, list()) }

#' @rdname fol_unify
#' @export
fol_subsumes <- function(a, b) { r <- .subsume(.parse_clause(a), .parse_clause(b)); if (is.null(r)) FALSE else structure(TRUE, theta = vapply(r$th, .show_term, "")) }

#' @rdname fol_unify
#' @export
fol_lgg <- function(a, b, reduce = TRUE) { x <- .parse_clause(a); y <- .parse_clause(b); D <- character(0); g <- function(s, t) { if (identical(s, t) && !length(.vars(s))) return(s); if (.is_fun(s) && .is_fun(t) && s$f == t$f && length(s$a) == length(t$a)) { s$a <- Map(g, s$a, t$a); return(s) }; k <- paste(.show_term(s), .show_term(t), sep = "|"); i <- match(k, D); if (is.na(i)) { D <<- c(D, k); i <- length(D) }; list(v = paste0("V", i)) }; ok <- function(s, t) s$f == t$f && length(s$a) == length(t$a) && isTRUE(s$neg) == isTRUE(t$neg)
  if (!is.null(x$head) && !is.null(y$head) && !ok(x$head, y$head)) stop("the predicates of the heads differ"); r <- list(head = if (!is.null(x$head) && !is.null(y$head)) g(x$head, y$head), body = list()); for (s in x$body) for (t in y$body) if (ok(s, t)) r$body[[length(r$body) + 1]] <- g(s, t); r$body <- r$body[!duplicated(vapply(r$body, .show_term, ""))]
  if (reduce) { i <- 1; while (i <= length(r$body)) { q <- r; q$body <- r$body[-i]; if (!is.null(.subsume(r, q))) r <- q else i <- i + 1 } }; v <- .clause_vars(r); th <- setNames(lapply(seq_along(v), function(i) list(v = .var_name(i))), v); if (!is.null(r$head)) r$head <- .subst(r$head, th); r$body <- lapply(r$body, .subst, th); .show_clause(r) }
.var_name <- function(i) if (i <= 26) LETTERS[c(24:26, 1:23)][i] else paste0("V", i)

# ---- knowledge bases --------------------------------------------------------------------

#' Knowledge bases and deduction
#'
#' `logic_kb()` combines facts and rules without function symbols (Datalog with comparisons and negated predicates that are not defined by rules). `logic_closure()` derives all consequences by forward chaining. `logic_query()` returns the values of the variables for which a conjunction of literals is true.
#' `prob_query()` computes the probability of a query if some facts are independent random events: exactly by the sum over all combinations of these facts, or by simulation.
#'
#' @param facts Character vector of ground atoms, or a named list of data frames or matrices (one row per fact).
#' @param rules Character vector of clauses.
#' @param kb Knowledge base.
#' @param query Conjunction of literals, for example `"parent(X,Y), female(X)"`.
#' @param max_rounds Largest number of rounds.
#' @return `logic_kb()`: object of class `omniml_kb`. `logic_closure()`: knowledge base with all derived facts and the number of new facts per round in `rounds`. `logic_query()`: data frame with the distinct solutions, or `TRUE`/`FALSE` for a query without variables. `prob_query()`: probability (with the standard error as attribute for a simulation).
#' @examples
#' kb <- logic_kb(c("parent(ann,bob)", "parent(bob,eve)", "parent(eve,joe)"),
#'   c("ancestor(X,Y) :- parent(X,Y)", "ancestor(X,Y) :- parent(X,Z), ancestor(Z,Y)"))
#' logic_query(kb, "ancestor(ann, X)"); logic_closure(kb)$rounds
#' prob_query(c("edge(a,b)" = 0.8, "edge(b,c)" = 0.7, "edge(a,c)" = 0.3),
#'   c("path(X,Y) :- edge(X,Y)", "path(X,Y) :- edge(X,Z), path(Z,Y)"), "path(a,c)")
#' @export
logic_kb <- function(facts = NULL, rules = NULL) { D <- list(); if (is.character(facts)) { A <- lapply(facts, .parse_atom); if (any(vapply(A, function(t) length(.vars(t)) > 0 || any(vapply(t$a, .is_fun, NA)) || isTRUE(t$neg), NA))) stop("facts must be atoms with constants"); k <- vapply(A, function(t) paste0(t$f, "/", length(t$a)), ""); for (p in unique(k)) D[[p]] <- unique(do.call(rbind, lapply(A[k == p], function(t) if (length(t$a)) unlist(t$a) else character(0)))) } else for (p in names(facts)) { M <- facts[[p]]; if (is.null(dim(M))) M <- matrix(M); M <- if (is.data.frame(M)) vapply(M, as.character, character(nrow(M))) else M; M <- matrix(as.character(M), ncol = ncol(facts[[p]]) %||% 1); D[[paste0(p, "/", ncol(M))]] <- unique(M) }
  R <- lapply(rules, .parse_clause); for (r in R) { if (is.null(r$head)) stop("a rule needs a head"); pos <- unlist(lapply(r$body, function(t) if (!isTRUE(t$neg) && !t$f %in% .infix) .vars(t))); if (length(setdiff(.clause_vars(r), pos))) stop("every variable must occur in a positive literal of the body: ", .show_clause(r)) }; structure(list(facts = D, rules = R), class = "omniml_kb") }

#' @export
print.omniml_kb <- function(x, ...) { cat("Knowledge base with ", sum(vapply(x$facts, nrow, 0L)), " facts (", paste0(names(x$facts), ": ", vapply(x$facts, nrow, 0L), collapse = ", "), ") and ", length(x$rules), " rules\n", sep = ""); for (r in x$rules) cat("  ", .show_clause(r), ".\n", sep = ""); invisible(x) }

.key <- function(M) if (ncol(M) == 1) M[, 1] else do.call(paste, c(lapply(seq_len(ncol(M)), function(j) M[, j]), sep = "\r"))
.empty_bind <- function(n = 1) matrix(character(0), n, 0, dimnames = list(NULL, character(0)))
# extends the table of bindings B by a positive literal with the relation R; id: row of B
.rel_join <- function(B, t, R) { v <- vapply(t$a, function(s) if (.is_var(s)) s$v else NA_character_, ""); if (is.null(R) || ncol(R) != length(v)) R <- matrix(character(0), 0, length(v)); keep <- rep(TRUE, nrow(R)); for (j in which(is.na(v))) keep <- keep & R[, j] == t$a[[j]]; for (j in which(duplicated(v) & !is.na(v))) keep <- keep & R[, j] == R[, match(v[j], v)]; R <- R[keep, , drop = FALSE]; u <- which(!is.na(v) & !duplicated(v)); sh <- u[v[u] %in% colnames(B)]; nw <- setdiff(u, sh)
  if (length(sh)) { kr <- .key(R[, sh, drop = FALSE]); kb <- .key(B[, v[sh], drop = FALSE]); if (!length(nw)) { i <- which(kb %in% kr); return(list(B = B[i, , drop = FALSE], id = i)) }; g <- split(seq_len(nrow(R)), factor(kr, unique(kr))); m <- match(kb, names(g)); h <- g[m[!is.na(m)]]; i <- rep(which(!is.na(m)), lengths(h)); r <- unlist(h, use.names = FALSE) } else { i <- rep(seq_len(nrow(B)), each = nrow(R)); r <- rep(seq_len(nrow(R)), nrow(B)); if (!length(nw)) { i <- if (nrow(R)) seq_len(nrow(B)) else integer(0); return(list(B = B[i, , drop = FALSE], id = i)) } }
  N <- R[r, nw, drop = FALSE]; colnames(N) <- v[nw]; list(B = cbind(B[i, , drop = FALSE], N), id = i) }
.builtin <- function(B, t) { g <- function(s) if (.is_var(s)) { if (!s$v %in% colnames(B)) stop("the variable ", s$v, " has no value"); B[, s$v] } else rep(s, nrow(B)); a <- g(t$a[[1]]); b <- g(t$a[[2]]); na <- suppressWarnings(as.numeric(a)); nb <- suppressWarnings(as.numeric(b)); if (t$f %in% c("=", "!=")) { e <- ifelse(is.na(na) | is.na(nb), a == b, na == nb); return(if (t$f == "=") e else !e) }; r <- switch(t$f, `<` = na < nb, `>` = na > nb, `<=` = na <= nb, `>=` = na >= nb); !is.na(r) & r }
.eval_body <- function(body, D, B = .empty_bind(), id = seq_len(nrow(B))) { late <- vapply(body, function(t) isTRUE(t$neg) || t$f %in% .infix, NA); todo <- c(body[!late], body[late]); pos <- c(rep(TRUE, sum(!late)), rep(FALSE, sum(late))); while (length(todo)) { k <- 1; if (pos[1] && ncol(B)) { s <- vapply(todo[pos], function(t) { w <- .vars(t); if (!length(w)) 1 else mean(w %in% colnames(B)) }, 0); k <- which.max(s) }; r <- which(!pos & vapply(todo, function(t) all(.vars(t) %in% colnames(B)), NA)); if (length(r)) k <- r[1]; t <- todo[[k]]; todo <- todo[-k]; ps <- pos[k]; pos <- pos[-k]
    if (ps) { j <- .rel_join(B, t, D[[paste0(t$f, "/", length(t$a))]]); B <- j$B; id <- id[j$id] } else if (t$f %in% .infix) { ok <- .builtin(B, t); B <- B[ok, , drop = FALSE]; id <- id[ok] } else { t$neg <- NULL; if (!all(.vars(t) %in% colnames(B))) stop("a negated literal has a variable without a value"); j <- .rel_join(B, t, D[[paste0(t$f, "/", length(t$a))]]); ok <- !seq_len(nrow(B)) %in% j$id; B <- B[ok, , drop = FALSE]; id <- id[ok] }; if (!nrow(B)) { v <- unique(unlist(lapply(body, .vars))); return(list(B = matrix(character(0), 0, length(v), dimnames = list(NULL, v)), id = integer(0))) } }; list(B = B, id = id) }
.head_rows <- function(h, B) { if (!length(h$a)) return(matrix(character(0), min(nrow(B), 1), 0)); unique(matrix(unlist(lapply(h$a, function(s) if (.is_var(s)) B[, s$v] else rep(s, nrow(B)))), nrow(B))) }
.closure <- function(D, R, max_rounds = 1000, stop_if = NULL) { hp <- vapply(R, function(r) paste0(r$head$f, "/", length(r$head$a)), ""); for (r in R) for (t in r$body) if (isTRUE(t$neg) && paste0(t$f, "/", length(t$a)) %in% hp) stop("negation of a predicate that is defined by rules is not supported"); dl <- NULL; rounds <- integer(0)
  for (k in seq_len(max_rounds)) { new <- list(); for (i in seq_along(R)) { r <- R[[i]]; bp <- vapply(r$body, function(t) paste0(t$f, "/", length(t$a)), ""); if (k == 1) use <- list(NULL) else { use <- as.list(which(bp %in% names(dl))); if (!length(use)) next }; for (u in use) { DD <- D; body <- r$body; if (!is.null(u)) { DD[["\001"]] <- NULL; nm <- paste0("\001/", length(body[[u]]$a)); body[[u]]$f <- "\001"; DD[[nm]] <- dl[[bp[u]]] }; B <- .eval_body(body, DD)$B; if (nrow(B)) new[[hp[i]]] <- rbind(new[[hp[i]]], .head_rows(r$head, B)) } }
    dl <- list(); for (p in names(new)) { M <- unique(new[[p]]); if (!is.null(D[[p]])) M <- if (ncol(M)) M[!.key(M) %in% .key(D[[p]]), , drop = FALSE] else M[0, , drop = FALSE]; if (nrow(M)) { dl[[p]] <- M; D[[p]] <- rbind(D[[p]], M) } }; if (!length(dl)) break; rounds[k] <- sum(vapply(dl, nrow, 0L)); if (!is.null(stop_if) && stop_if(D)) break }; list(D = D, rounds = rounds) }

#' @rdname logic_kb
#' @export
logic_closure <- function(kb, max_rounds = 1000) { if (!length(kb$rules)) { kb$rounds <- integer(0); return(kb) }; r <- .closure(kb$facts, kb$rules, max_rounds); kb$facts <- r$D; kb$rounds <- r$rounds; kb$closed <- TRUE; kb }

#' @rdname logic_kb
#' @export
logic_query <- function(kb, query) { if (length(kb$rules) && is.null(kb$closed)) kb <- logic_closure(kb); q <- lapply(.split_top(sub("\\.\\s*$", "", query)), .parse_atom); B <- .eval_body(q, kb$facts)$B; v <- unique(unlist(lapply(q, .vars))); if (!length(v)) return(nrow(B) > 0); B <- unique(B[, v, drop = FALSE]); B <- B[do.call(order, lapply(seq_along(v), function(j) B[, j])), , drop = FALSE]; as.data.frame(B) }

#' @rdname logic_kb
#' @param probs Named numeric vector: probabilities of the facts given by the names.
#' @param certain Character vector of facts that are certain.
#' @param n Number of simulated worlds; `NULL`: exact calculation (at most 14 uncertain facts).
#' @param given Optional evidence: query that has to be true.
#' @param seed Random seed.
#' @export
prob_query <- function(probs, rules, query, certain = NULL, given = NULL, n = NULL, seed = NULL) .with_seed(seed, { m <- length(probs); if (any(probs < 0 | probs > 1)) stop("invalid probabilities"); if (is.null(n) && m > 14) stop("too many uncertain facts for the exact calculation; use 'n'"); W <- if (is.null(n)) as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), m))) else matrix(stats::runif(n * m) < rep(probs, each = n), n); w <- if (is.null(n)) exp(drop(W %*% log(pmax(probs, 1e-300)) + (!W) %*% log(pmax(1 - probs, 1e-300)))) else rep(1 / n, n); if (is.null(n)) w[drop(W %*% (probs == 0)) > 0 | drop((!W) %*% (probs == 1)) > 0] <- 0; key <- apply(W, 1, function(z) paste(which(z), collapse = " ")); u <- !duplicated(key)
  f <- function(z) { kb <- logic_closure(logic_kb(c(names(probs)[z], certain), rules)); c(isTRUE(.yes(kb, query)), if (is.null(given)) TRUE else isTRUE(.yes(kb, given))) }; A <- apply(W[u, , drop = FALSE], 1, f)[, match(key, key[u]), drop = FALSE]; e <- sum(w * A[2, ]); if (e == 0) stop("the evidence has probability zero"); p <- sum(w * (A[1, ] & A[2, ])) / e; if (is.null(n)) p else structure(p, se = sqrt(p * (1 - p) / (n * e))) })
.yes <- function(kb, q) { r <- logic_query(kb, q); if (is.logical(r)) r else nrow(r) > 0 }

# ---- learning ---------------------------------------------------------------------------

.examples <- function(x, target) { if (is.null(x)) return(NULL); if (is.character(x) && is.null(dim(x)) && all(grepl("(", x, fixed = TRUE))) { A <- lapply(x, .parse_atom); if (!all(vapply(A, `[[`, "", "f") == target)) stop("the examples must be atoms of ", target); return(do.call(rbind, lapply(A, function(t) unlist(t$a)))) }; if (is.data.frame(x)) x <- vapply(x, as.character, character(nrow(x))); matrix(as.character(x), ncol = ncol(x) %||% 1) }
.head_vars <- function(k) vapply(seq_len(k), .var_name, "")
.mode <- function(s) { t <- regmatches(s, regexec("^\\s*([a-z][A-Za-z0-9_]*)\\((.*)\\)\\s*$", s))[[1]]; if (length(t) != 3) stop("cannot read the mode '", s, "'"); a <- trimws(strsplit(t[3], ",", fixed = TRUE)[[1]]); if (!all(grepl("^[+#-]", a))) stop("arguments of a mode start with +, - or #"); list(p = t[2], io = substr(a, 1, 1), type = substring(a, 2)) }
.covered <- function(cl, X, D) { v <- vapply(cl$head$a, function(s) if (.is_var(s)) s$v else NA_character_, ""); B <- .empty_bind(nrow(X)); id <- seq_len(nrow(X)); t <- list(f = "e", a = cl$head$a); ok <- rep(TRUE, nrow(X)); for (j in which(is.na(v))) ok <- ok & X[, j] == cl$head$a[[j]]; for (j in which(duplicated(v) & !is.na(v))) ok <- ok & X[, j] == X[, match(v[j], v)]; u <- which(!is.na(v) & !duplicated(v)); B <- X[ok, u, drop = FALSE]; colnames(B) <- v[u]; id <- id[ok]; r <- if (length(cl$body) && nrow(B)) .eval_body(cl$body, D, B, id)$id else id; seq_len(nrow(X)) %in% r }

#' Learning of first-order rules
#'
#' `foil()` learns clauses for the predicate `target` by sequential covering from the general to the specific: the literal with the largest information gain is added until no negative example is covered.
#' `bottom_clause()` returns the most specific clause that explains an example under mode declarations; `progol()` searches the subsets of the bottom clauses of positive examples for the clause with the largest compression.
#' `metarule_learn()` finds the smallest program of instances of metarules that entails all positive and no negative examples.
#'
#' Modes are written as `"parent(+person, -person)"`: `+` for an argument that already has a value, `-` for a variable that may be new and `#` for a constant. Comparisons with constants are not generated.
#'
#' @param target Name of the predicate.
#' @param pos,neg Examples: ground atoms, or matrices with the arguments. If `neg` is missing, `foil()` uses all other combinations of the constants in `pos`.
#' @param kb Knowledge base with the background knowledge.
#' @param modes Mode declarations of the body literals (optional for `foil()`).
#' @param head Mode declaration of the head.
#' @param max_len Largest number of literals of the body.
#' @param max_vars Largest number of variables of a clause.
#' @param recursive May the target predicate occur in the body?
#' @param distinct Allow literals `X != Y`?
#' @param min_precision Precision at which a clause is accepted.
#' @param max_rules Largest number of clauses.
#' @param beam Width of the beam of partial clauses.
#' @return `foil()`, `progol()`: list with the clauses `rules`, a `table` with the covered positive and negative examples of every clause, and the logical vectors `covered_pos` and `covered_neg` of the program. `bottom_clause()`: text of the clause.
#' @examples
#' f <- sim_family(); g <- logic_query(f, "parent(X,Y), parent(Y,Z)")[c("X", "Z")]
#' foil("grandparent", g, kb = f)$rules
#' bottom_clause("grandparent(p1,p4)", f, "parent(+person,-person)", "grandparent(+person,+person)")
#' progol(g, NULL, f, "parent(+person,-person)", "grandparent(+person,+person)")$rules
#' @export
foil <- function(target, pos, neg = NULL, kb, modes = NULL, max_len = 4, max_vars = 5, recursive = FALSE, distinct = FALSE, min_precision = 1, max_rules = 10, beam = 1) { P <- unique(.examples(pos, target)); k <- ncol(P); kb <- logic_closure(kb); D <- kb$facts; if (is.null(neg)) { u <- unique(as.vector(P)); u <- unique(c(u, unlist(lapply(D, function(M) if (ncol(M) > 0 && any(M %in% u)) as.vector(M[, colSums(matrix(M %in% u, nrow(M))) > 0]))))); N <- as.matrix(expand.grid(rep(list(u), k), stringsAsFactors = FALSE)); N <- unname(N[!.key(N) %in% .key(P), , drop = FALSE]) } else N <- unique(.examples(neg, target)); X <- rbind(P, N); y <- rep(c(TRUE, FALSE), c(nrow(P), nrow(N)))
  if (recursive) D[[paste0(target, "/", k)]] <- P; md <- if (is.null(modes)) lapply(names(D), function(p) { a <- as.integer(sub(".*/", "", p)); if (a) list(p = sub("/.*", "", p), io = rep("-", a), type = rep("any", a)) }) else c(lapply(modes, .mode), if (recursive) list(list(p = target, io = rep("-", k), type = rep("any", k)))); md <- md[!vapply(md, is.null, NA)]; hv <- .head_vars(k)
  cand <- function(cl) { v <- .clause_vars(cl); nv <- length(v); out <- list(); for (m in md) { a <- length(m$io); con <- which(m$io == "#"); fr <- min(a, max_vars - nv); nw <- vapply(nv + seq_len(max(fr, 0)), .var_name, ""); ch <- lapply(seq_len(a), function(j) if (m$io[j] == "#") paste0("#", unique(D[[paste0(m$p, "/", a)]][, j])) else if (m$io[j] == "+") v else c(v, nw)); if (any(lengths(ch) == 0)) next; G <- as.matrix(expand.grid(ch, stringsAsFactors = FALSE)); ok <- apply(G, 1, function(g) { n <- match(g, nw); n <- n[!is.na(n)]; any(g %in% v) && (!length(n) || identical(unique(n), seq_along(unique(n)))) }); for (i in which(ok)) out[[length(out) + 1]] <- list(f = m$p, a = lapply(unname(G[i, ]), function(s) if (startsWith(s, "#")) substring(s, 2) else list(v = s))) }
    if (distinct && nv > 1) for (q in utils::combn(v, 2, simplify = FALSE)) out[[length(out) + 1]] <- list(f = "!=", a = list(list(v = q[1]), list(v = q[2]))); if (recursive) out <- out[!vapply(out, function(t) t$f == target && (identical(vapply(t$a, function(s) s$v, ""), hv) || !(.is_var(t$a[[1]]) && !t$a[[1]]$v %in% hv || t$a[[k]]$v %in% setdiff(v, hv))), NA)]; have <- vapply(cl$body, .show_term, ""); out[!vapply(out, .show_term, "") %in% have] }
  left <- rep(TRUE, nrow(P)); rules <- character(0); tab <- NULL
  while (any(left) && length(rules) < max_rules) { act <- c(which(left), nrow(P) + seq_len(nrow(N))); B0 <- X[act, , drop = FALSE]; colnames(B0) <- hv; S <- list(list(cl = list(head = list(f = target, a = lapply(hv, function(s) list(v = s))), body = list()), B = B0, id = act, g = 0)); done <- NULL
    for (d in seq_len(max_len)) { NS <- list(); for (s in S) { p0 <- sum(y[s$id]); n0 <- length(s$id) - p0; pk <- which(y[s$id]); for (t in cand(s$cl)) { if (t$f == "!=") { o <- .builtin(s$B, t); j <- list(B = s$B[o, , drop = FALSE], id = which(o)) } else j <- .rel_join(s$B, t, D[[paste0(t$f, "/", length(t$a))]]); if (!length(j$id)) next; p1 <- sum(y[s$id[j$id]]); n1 <- length(j$id) - p1; g <- foil_gain(p0, n0, p1, n1, length(intersect(pk, j$id))); if (!is.finite(g) || g <= 1e-9) next; cl <- s$cl; cl$body <- c(cl$body, list(t)); NS[[length(NS) + 1]] <- list(cl = cl, B = j$B, id = s$id[j$id], g = g + s$g, n1 = length(unique(s$id[j$id][!y[s$id[j$id]]])), p1 = length(unique(s$id[j$id][y[s$id[j$id]]]))) } }
      if (!length(NS)) break; NS <- NS[order(-vapply(NS, `[[`, 0, "g"))]; NS <- NS[!duplicated(vapply(NS, function(s) paste(sort(unique(s$id)), collapse = " "), "")) | vapply(NS, function(s) length(.clause_vars(s$cl)), 0L) > k]; ok <- which(vapply(NS, function(s) s$p1 / (s$p1 + s$n1) >= min_precision, NA)); if (length(ok)) { done <- NS[[ok[1]]]; break }; S <- NS[seq_len(min(beam, length(NS)))] }
    if (is.null(done)) break; cl <- done$cl; i <- 1; while (length(cl$body) > 1 && i <= length(cl$body)) { q <- cl; q$body <- cl$body[-i]; if (!all(.vars(q$head) %in% unlist(lapply(q$body, .vars)))) { i <- i + 1; next }; c0 <- .covered(q, X, D); if (!any(c0 & !y) && min_precision >= 1) cl <- q else i <- i + 1 }; cv <- .covered(cl, X, D); if (!any(cv[seq_len(nrow(P))] & left)) break; rules <- c(rules, .show_clause(cl)); tab <- rbind(tab, data.frame(rule = .show_clause(cl), pos = sum(cv & y), neg = sum(cv & !y), new = sum(cv[seq_len(nrow(P))] & left))); left <- left & !cv[seq_len(nrow(P))] }
  .ilp_result(rules, tab, P, N, kb, target) }
.entails <- function(rules, X, D, target) { if (!length(rules) || is.null(X) || !nrow(X)) return(rep(FALSE, NROW(X))); R <- .closure(D, lapply(rules, .parse_clause))$D[[paste0(target, "/", ncol(X))]]; if (is.null(R)) rep(FALSE, nrow(X)) else .key(X) %in% .key(R) }
.ilp_result <- function(rules, tab, P, N, kb, target) { D <- kb$facts; D[[paste0(target, "/", ncol(P))]] <- NULL; list(rules = rules, table = tab, covered_pos = .entails(rules, P, D, target), covered_neg = .entails(rules, N, D, target)) }

#' @rdname foil
#' @param example Ground atom.
#' @param depth Number of layers of literals.
#' @param recall Largest number of facts that are used for one mode and one combination of input values.
#' @export
bottom_clause <- function(example, kb, modes, head, depth = 2, recall = Inf) .show_clause(.bottom(.parse_atom(example), logic_closure(kb)$facts, lapply(modes, .mode), .mode(head), depth, recall)$cl)
.bottom <- function(e, D, modes, head, depth, recall = Inf) { if (e$f != head$p || length(e$a) != length(head$io)) stop("the example does not fit the mode of the head"); tab <- list(); vid <- function(x, ty, add = TRUE) { k <- paste(x, ty, sep = "\r"); if (is.null(tab[[k]])) { if (!add) return(NULL); tab[[k]] <<- .var_name(length(tab) + 1) }; list(v = tab[[k]]) }; known <- list(); add <- function(x, ty) known[[ty]] <<- union(known[[ty]], x)
  h <- list(f = e$f, a = Map(function(x, io, ty) if (io == "#") x else { add(x, ty); vid(x, ty) }, unlist(e$a), head$io, head$type)); names(h$a) <- NULL; body <- list(); key <- character(0); for (d in seq_len(depth)) { kn <- known; for (m in modes) { R <- D[[paste0(m$p, "/", length(m$io))]]; if (is.null(R)) next; ok <- rep(TRUE, nrow(R)); for (j in which(m$io == "+")) ok <- ok & R[, j] %in% kn[[m$type[j]]]; R <- R[ok, , drop = FALSE]; if (is.finite(recall) && nrow(R) && any(m$io == "+")) { g <- .key(R[, m$io == "+", drop = FALSE]); R <- R[stats::ave(seq_along(g), g, FUN = seq_along) <= recall, , drop = FALSE] }; for (i in seq_len(nrow(R))) { t <- list(f = m$p, a = lapply(seq_along(m$io), function(j) if (m$io[j] == "#") R[i, j] else { add(R[i, j], m$type[j]); vid(R[i, j], m$type[j]) })); s <- .show_term(t); if (!s %in% key) { key <- c(key, s); body[[length(body) + 1]] <- list(t = t, inp = unlist(lapply(which(m$io == "+"), function(j) t$a[[j]]$v)), out = .vars(t)) } } } }
  list(cl = list(head = h, body = lapply(body, `[[`, "t")), body = body) }

#' @rdname foil
#' @param noise Largest number of negative examples that a clause may cover.
#' @param max_nodes Largest number of clauses that are evaluated for one bottom clause.
#' @export
progol <- function(pos, neg = NULL, kb, modes, head, depth = 2, max_len = 4, noise = 0, recall = Inf, max_nodes = 5000, max_rules = 10) { hm <- .mode(head); target <- hm$p; P <- unique(.examples(pos, target)); N <- if (is.null(neg)) matrix(character(0), 0, ncol(P)) else unique(.examples(neg, target)); D <- logic_closure(kb)$facts; md <- lapply(modes, .mode); left <- rep(TRUE, nrow(P)); skip <- left & FALSE; rules <- character(0); tab <- NULL
  while (any(left & !skip) && length(rules) < max_rules) { s <- which(left & !skip)[1]; b <- .bottom(list(f = target, a = as.list(P[s, ])), D, md, hm, depth, recall); hv <- .vars(b$cl$head); J <- length(b$body); best <- NULL; bs <- if (is.null(neg)) -Inf else 0; X <- rbind(P[left, , drop = FALSE], N); y <- rep(c(TRUE, FALSE), c(sum(left), nrow(N))); q <- list(list(l = integer(0), v = hv, p = sum(left), n = nrow(N))); nodes <- 0; seen <- character(0)
    while (length(q) && nodes < max_nodes) { u <- vapply(q, function(z) z$p - z$n - length(z$l), 0); k <- which.max(u); z <- q[[k]]; q <- q[-k]; if (z$p - length(z$l) - 1 <= bs || length(z$l) >= max_len) next; for (j in seq_len(J)) { if (j %in% z$l || !all(b$body[[j]]$inp %in% z$v)) next; l <- sort(c(z$l, j)); h <- paste(l, collapse = " "); if (h %in% seen) next; seen <- c(seen, h); nodes <- nodes + 1; cv <- .covered(list(head = b$cl$head, body = b$cl$body[l]), X, D); p <- sum(cv & y); n <- sum(cv & !y); if (!p) next; sc <- p - n - length(l); v <- union(z$v, b$body[[j]]$out); full <- all(hv %in% unlist(lapply(b$cl$body[l], .vars))); if (n <= noise && full && sc > bs) { bs <- sc; best <- list(cl = list(head = b$cl$head, body = b$cl$body[l]), p = p, n = n, sc = sc) }; if (n > 0 || !full) q[[length(q) + 1]] <- list(l = l, v = v, p = p, n = n) } }
    if (is.null(best)) { skip[s] <- TRUE; next }; r <- .rename(best$cl); rules <- c(rules, .show_clause(r)); cv <- .covered(best$cl, P, D); tab <- rbind(tab, data.frame(rule = .show_clause(r), pos = sum(cv), neg = best$n, compression = best$sc, literals = J, nodes = nodes)); left <- left & !cv }
  .ilp_result(rules, tab, P, if (nrow(N)) N, list(facts = D), target) }
.rename <- function(cl) { v <- .clause_vars(cl); th <- setNames(lapply(seq_along(v), function(i) list(v = .var_name(i))), v); cl$head <- .subst(cl$head, th); cl$body <- lapply(cl$body, .subst, th); cl }

#' @rdname foil
#' @param metarules Clauses with the predicate variables `P`, `Q`, `R` (or the names `"identity"`, `"inverse"`, `"chain"`, `"precondition"`, `"recursion"`).
#' @param predicates Names of the background predicates that may be used.
#' @param invent Number of invented predicates.
#' @param max_clauses Largest number of clauses.
#' @export
metarule_learn <- function(target, pos, neg = NULL, kb, metarules = c("identity", "chain", "recursion"), predicates = NULL, invent = 0, max_clauses = 3) { std <- c(identity = "P(X,Y) :- Q(X,Y)", inverse = "P(X,Y) :- Q(Y,X)", chain = "P(X,Y) :- Q(X,Z), R(Z,Y)", precondition = "P(X,Y) :- Q(X,Y), R(X)", recursion = "P(X,Y) :- Q(X,Z), P(Z,Y)"); M <- ifelse(metarules %in% names(std), std[metarules], metarules); E <- unique(.examples(pos, target)); N <- if (is.null(neg)) NULL else unique(.examples(neg, target)); D <- logic_closure(kb)$facts; bk <- names(D); if (!is.null(predicates)) bk <- bk[sub("/.*", "", bk) %in% predicates]; inv <- if (invent) paste0("inv", seq_len(invent)); k <- ncol(E); C <- list()
  for (m in M) { cl <- .parse_clause(gsub("\\b([A-Z][A-Za-z0-9]*)\\(", "p\\1(", m)); at <- c(list(cl$head), cl$body); pv <- unique(vapply(at, `[[`, "", "f")); ar <- vapply(pv, function(p) length(at[[match(p, vapply(at, `[[`, "", "f"))]]$a), 0L); h <- pv[1]; ch <- lapply(seq_along(pv), function(i) { a <- ar[i]; own <- c(if (a == k) target, if (a == 2) inv); if (i == 1) own else c(sub("/.*", "", bk[sub(".*/", "", bk) == a]), own) }); if (any(lengths(ch) == 0)) next; G <- as.matrix(expand.grid(ch, stringsAsFactors = FALSE)); for (g in seq_len(nrow(G))) { z <- setNames(G[g, ], pv); r <- cl; r$head$f <- z[[r$head$f]]; r$body <- lapply(r$body, function(t) { t$f <- z[[t$f]]; t }); hs <- .show_term(r$head); if (!hs %in% vapply(r$body, .show_term, "")) C[[length(C) + 1]] <- r } }
  C <- C[!duplicated(vapply(C, .show_clause, ""))]; hd <- vapply(C, function(c) c$head$f, ""); us <- lapply(C, function(c) vapply(c$body, `[[`, "", "f")); tk <- paste0(target, "/", k); nk <- if (!is.null(N) && nrow(N)) .key(N); ek <- .key(E); ev <- 0; test <- function(s) { ev <<- ev + 1; R <- .closure(D, C[s])$D[[tk]]; r <- if (is.null(R)) character(0) else .key(R); c(all(ek %in% r), if (is.null(nk)) FALSE else any(nk %in% r)) }
  bad <- vapply(seq_along(C), function(i) test(i)[2], NA) > 0; ix <- which(!bad); found <- NULL; for (size in seq_len(max_clauses)) { rec <- function(s, from) { if (!is.null(found)) return(); if (length(s) == size) { if (!target %in% hd[s] || !all(unlist(us[s])[unlist(us[s]) %in% inv] %in% hd[s]) || !all(hd[s][hd[s] %in% inv] %in% unlist(us[s]))) return(); t <- test(s); if (t[1] && !t[2]) found <<- s; return() }; for (i in ix[ix > from]) { if (length(s) && length(s) + 1 < size && test(c(s, i))[2]) next; rec(c(s, i), i) } }; rec(integer(0), 0); if (!is.null(found)) break }
  list(rules = if (is.null(found)) character(0) else vapply(C[found], .show_clause, ""), candidates = length(C), evaluated = ev) }

#' Simulated relational data
#'
#' `sim_family()` returns a knowledge base of a family tree with the predicates `parent`, `male`, `female`, `father` and `mother`. `sim_molecules()` returns molecules with `atom(molecule, atom, element)` and `bond(molecule, atom, atom, type)`; a molecule is active if a nitrogen atom has a double bond to an oxygen atom.
#'
#' @param generations Number of generations.
#' @param children Number of children of every couple.
#' @param seed Random seed.
#' @return `sim_family()`: object of class `omniml_kb`. `sim_molecules()`: list with the knowledge base `kb`, the names of the `active` and `inactive` molecules, and the data frame `features` with the numbers of atoms and bonds by type.
#' @examples
#' sim_family(); m <- sim_molecules(20, seed = 1); m$active; head(m$features)
#' @export
sim_family <- function(generations = 4, children = 2, seed = 1) .with_seed(seed, { nm <- 0; new <- function() { nm <<- nm + 1; paste0("p", nm) }; fa <- mo <- NULL; sex <- character(0); a <- new(); b <- new(); sex[c(a, b)] <- c("m", "f"); cur <- list(c(a, b)); for (g in seq_len(generations - 1)) { nx <- list(); for (cp in cur) for (i in seq_len(children)) { k <- new(); sex[k] <- if (i %% 2) "m" else "f"; fa <- rbind(fa, c(cp[1], k)); mo <- rbind(mo, c(cp[2], k)); if (g < generations - 1) { s <- new(); sex[s] <- if (sex[k] == "m") "f" else "m"; nx[[length(nx) + 1]] <- if (sex[k] == "m") c(k, s) else c(s, k) } }; cur <- nx }
  logic_kb(list(parent = rbind(fa, mo), male = matrix(names(sex)[sex == "m"]), female = matrix(names(sex)[sex == "f"]), father = fa, mother = mo)) })

#' @rdname sim_family
#' @param n Number of molecules.
#' @param noise Probability that the activity is recorded wrongly.
#' @export
sim_molecules <- function(n = 60, noise = 0, seed = NULL) .with_seed(seed, { A <- B <- NULL; act <- logical(n); F <- NULL; id <- 0; for (i in seq_len(n)) { m <- paste0("m", i); c0 <- sample(3:5, 1); el <- rep("c", c0); bo <- cbind(seq_len(c0 - 1), 2:c0, 1); if (stats::runif(1) < 0.5) bo[sample.int(nrow(bo), 1), 3] <- 2; gr <- sample(c("nitroso", "carbonyl_amine", "imine_alcohol", "amine", "hydroxylamine"), 1, prob = c(0.45, 0.2, 0.15, 0.1, 0.1)); ad <- function(e, to, t) { el <<- c(el, e); bo <<- rbind(bo, c(to, length(el), t)); length(el) }; at <- sample.int(c0, 2)
    switch(gr, nitroso = { k <- ad("n", at[1], 1); ad("o", k, 2) }, carbonyl_amine = { ad("o", at[1], 2); ad("n", at[2], 1) }, amine = ad("n", at[1], 1), imine_alcohol = { ad("n", at[1], 2); ad("o", at[2], 1) }, hydroxylamine = { k <- ad("n", at[1], 1); ad("o", k, 1) }); if (stats::runif(1) < 0.3) ad(sample(c("cl", "o"), 1), at[2], 1); ids <- paste0("a", id + seq_along(el)); id <- id + length(el); ty <- c("single", "double")[bo[, 3]]; A <- rbind(A, cbind(m, ids, el)); B <- rbind(B, cbind(m, ids[bo[, 1]], ids[bo[, 2]], ty), cbind(m, ids[bo[, 2]], ids[bo[, 1]], ty)); act[i] <- gr == "nitroso"; F <- rbind(F, data.frame(molecule = m, c = sum(el == "c"), n = sum(el == "n"), o = sum(el == "o"), cl = sum(el == "cl"), single = sum(ty == "single"), double = sum(ty == "double"))) }
  if (noise > 0) act <- xor(act, stats::runif(n) < noise); F$active <- factor(ifelse(act, "yes", "no"), c("no", "yes")); list(kb = logic_kb(list(atom = unname(A), bond = unname(B))), active = F$molecule[act], inactive = F$molecule[!act], features = F) })
