.new_rs <- function(train, test, type, n, ...)
  structure(list(train = train, test = test, type = type, n = n, ...),
            class = "omniml_resample")

# balanced fold labels; keeps groups together and balances strata greedily
.fold_id <- function(n, K, strata = NULL, group = NULL) {
  if (is.null(group)) {
    if (is.null(strata)) return(.resample_vec(rep_len(seq_len(K), n)))
    id <- integer(n); shift <- 0L
    for (s in unique(strata)) {               # rotate the start so that sizes stay equal
      w <- which(strata == s)
      id[w] <- .resample_vec((shift + seq_along(w) - 1L) %% K + 1L)
      shift <- shift + length(w)
    }
    return(id)
  }
  g <- factor(group)
  if (nlevels(g) < K) stop("fewer groups than folds")
  s <- if (is.null(strata)) factor(rep(1, n)) else factor(strata)
  tab <- unclass(table(g, s)); tot <- colSums(tab)
  load <- matrix(0, K, ncol(tab)); fold <- setNames(integer(nrow(tab)), rownames(tab))
  ord <- sample.int(nrow(tab)); ord <- ord[order(-rowSums(tab)[ord])]
  empty <- rep(TRUE, K); left <- nrow(tab)
  for (i in ord) {
    cand <- if (sum(empty) >= left) which(empty) else seq_len(K)
    cost <- vapply(cand, function(k)
      sum(((load[k, ] + tab[i, ]) / tot)^2) - sum((load[k, ] / tot)^2), 0)
    k <- cand[which.min(cost)]
    load[k, ] <- load[k, ] + tab[i, ]; fold[rownames(tab)[i]] <- k
    empty[k] <- FALSE; left <- left - 1L
  }
  unname(fold[as.character(g)])
}

#' Resampling schemes
#'
#' Create index sets for training and evaluation. All functions return an
#' object of class `omniml_resample` that can be passed to [cv_evaluate()],
#' [tune()] and [nested_cv()].
#'
#' * `rs_cv()`: (repeated) K-fold cross-validation, optionally stratified
#'   and/or grouped. Groups are never split between folds.
#' * `rs_loo()`: leave-one-out cross-validation.
#' * `rs_holdout()`: repeated random hold-out (Monte Carlo cross-validation).
#' * `rs_boot()`: bootstrap samples with out-of-bag evaluation; whole groups
#'   are drawn when `group` is given.
#' * `rs_group()`: leave one group out (for example one hospital).
#' * `rs_time()`: forward evaluation in time with an expanding or sliding
#'   window and an optional gap.
#'
#' @param data Data frame or number of observations.
#' @param K Number of folds.
#' @param repeats Number of repetitions.
#' @param strata,group,time Vector of length `n` or a column name of `data`.
#' @param prop Training proportion.
#' @param R Number of random splits.
#' @param B Number of bootstrap samples.
#' @param initial Time span of the first training window: training uses
#'   `time <= min(time) + initial`.
#' @param horizon Length of each evaluation window.
#' @param step Shift between successive windows.
#' @param gap Gap between training and evaluation windows.
#' @param window `"expanding"` or `"sliding"`.
#' @param seed Random seed; the global random state is left untouched.
#' @return Object of class `omniml_resample` with the lists `train` and `test`.
#' @examples
#' rs <- rs_cv(20, K = 5, seed = 1)
#' rs
#' plot(rs)
#' rs_time(1:36, initial = 11, horizon = 6, step = 6)
#' @export
rs_cv <- function(data, K = 10, repeats = 1, strata = NULL, group = NULL, seed = NULL) {
  n <- .n_of(data)
  strata <- .col_or_vec(strata, data, "strata"); group <- .col_or_vec(group, data, "group")
  if (K < 2 || K > n) stop("'K' must lie between 2 and the number of observations")
  id <- .with_seed(seed, lapply(seq_len(repeats), function(r) .fold_id(n, K, strata, group)))
  test <- unlist(lapply(id, function(f) lapply(seq_len(K), function(k) which(f == k))),
                 recursive = FALSE)
  .new_rs(lapply(test, function(t) seq_len(n)[-t]), test,
          paste0(if (repeats > 1) paste0(repeats, " x "), K, "-fold CV",
                 if (!is.null(strata)) ", stratified", if (!is.null(group)) ", grouped"),
          n, K = K, repeats = repeats, rep = rep(seq_len(repeats), each = K))
}

#' @rdname rs_cv
#' @export
rs_loo <- function(data) {
  n <- .n_of(data)
  .new_rs(lapply(seq_len(n), function(i) seq_len(n)[-i]), as.list(seq_len(n)),
          "leave-one-out CV", n, K = n, repeats = 1, rep = rep(1L, n))
}

#' @rdname rs_cv
#' @export
rs_holdout <- function(data, prop = 0.8, R = 1, strata = NULL, group = NULL, seed = NULL) {
  n <- .n_of(data)
  strata <- .col_or_vec(strata, data, "strata"); group <- .col_or_vec(group, data, "group")
  if (prop <= 0 || prop >= 1) stop("'prop' must lie in (0, 1)")
  tr <- .with_seed(seed, lapply(seq_len(R), function(r)
    which(.split_id(n, c(prop, 1 - prop), strata, group) == 1L)))
  .new_rs(tr, lapply(tr, function(i) seq_len(n)[-i]), "random hold-out", n,
          rep = seq_len(R))
}

#' @rdname rs_cv
#' @export
rs_boot <- function(data, B = 200, group = NULL, seed = NULL) {
  n <- .n_of(data); group <- .col_or_vec(group, data, "group")
  tr <- .with_seed(seed, lapply(seq_len(B), function(b) .boot_index(n, group)))
  .new_rs(tr, lapply(tr, function(i) setdiff(seq_len(n), i)), "bootstrap / out-of-bag", n,
          rep = seq_len(B))
}

.boot_index <- function(n, group = NULL) {
  if (is.null(group)) return(sample.int(n, n, replace = TRUE))
  rows <- split(seq_len(n), group)
  unlist(rows[sample.int(length(rows), replace = TRUE)], use.names = FALSE)
}

#' @rdname rs_cv
#' @export
rs_group <- function(data, group) {
  n <- .n_of(data); group <- .col_or_vec(group, data, "group")
  te <- split(seq_len(n), group)
  if (length(te) < 2) stop("at least two groups are required")
  .new_rs(lapply(te, function(t) seq_len(n)[-t]), te, "leave-one-group-out", n,
          rep = rep(1L, length(te)))
}

#' @rdname rs_cv
#' @export
rs_time <- function(data, time = NULL, initial, horizon, step = horizon, gap = 0,
                    window = c("expanding", "sliding")) {
  window <- match.arg(window)
  if (is.null(time)) { time <- data; data <- length(data) }
  time <- as.numeric(.col_or_vec(time, data, "time"))
  if (horizon <= 0 || step <= 0 || gap < 0) stop("invalid window specification")
  t0 <- min(time); cut <- t0 + initial; tr <- te <- list(); origin <- numeric()
  while (cut + gap < max(time)) {
    a <- which(time <= cut & (window == "expanding" | time >= cut - initial))
    b <- which(time > cut + gap & time <= cut + gap + horizon)
    if (length(a) && length(b)) {
      tr <- c(tr, list(a)); te <- c(te, list(b)); origin <- c(origin, cut)
    }
    cut <- cut + step
  }
  if (!length(tr)) stop("no evaluation window: check 'initial', 'gap' and 'horizon'")
  .new_rs(tr, te, paste0("forward evaluation (", window, ")"), length(time),
          rep = rep(1L, length(tr)), origin = origin, time = time)
}

#' @export
print.omniml_resample <- function(x, ...) {
  cat("<omniml resampling>", x$type, "\n")
  r <- function(l) paste(unique(range(lengths(l))), collapse = "-")
  cat("  observations:", x$n, " sets:", length(x$train),
      " training size:", r(x$train), " evaluation size:", r(x$test), "\n")
  invisible(x)
}

#' @export
plot.omniml_resample <- function(x, max_sets = 30, ...) {
  s <- min(length(x$train), max_sets)
  ord <- if (is.null(x$time)) seq_len(x$n) else order(x$time)
  if (is.null(x$time) && !is.null(x$K) && x$K < x$n)          # show folds as blocks
    ord <- unlist(x$test[seq_len(x$K)])
  pos <- match(seq_len(x$n), ord)
  a <- .arg(list(...), list(xlab = .lab("obs"), ylab = .lab("iter"), main = ""))
  do.call(plot, c(list(NA, xlim = c(0.5, x$n + 0.5), ylim = c(s + 0.5, 0.5 - max(0.7, 0.13 * s)),
                       yaxt = "n", xaxs = "i"), a))
  axis(2, at = unique(round(pretty(seq_len(s)))), las = 1)
  cols <- c(adjustcolor(.pal[1], 0.45), adjustcolor(.pal[2], 0.9), "gray88")
  for (i in seq_len(s)) {
    st <- rep(3L, x$n); st[pos[x$train[[i]]]] <- 1L; st[pos[x$test[[i]]]] <- 2L
    r <- rle(st); e <- cumsum(r$lengths); b <- c(0, head(e, -1))
    rect(b + 0.5, i - 0.36, e + 0.5, i + 0.36, border = NA,
         col = cols[r$values])
  }
  used <- c(TRUE, TRUE, any(lengths(x$train[seq_len(s)]) + lengths(x$test[seq_len(s)]) < x$n) &&
              !grepl("bootstrap", x$type))
  legend("top", c(.lab("train"), .lab("test"), .lab("unused"))[used], horiz = TRUE,
         fill = cols[used], border = NA, bty = "n")
  invisible(x)
}

# ---- one split ---------------------------------------------------------------

.split_id <- function(n, prop, strata = NULL, group = NULL) {
  prop <- prop / sum(prop)
  if (is.null(group)) {
    id <- integer(n)
    for (w in split(seq_len(n), if (is.null(strata)) rep(1, n) else strata)) {
      cut <- round(cumsum(prop) * length(w))
      id[.resample_vec(w)] <- rep(seq_along(prop), diff(c(0, cut)))
    }
    return(id)
  }
  g <- unique(group); s <- if (is.null(strata)) rep(1, length(g)) else {
    if (any(tapply(as.character(strata), group, function(v) length(unique(v))) > 1))
      stop("'strata' must be constant within groups")
    strata[match(g, group)]
  }
  .split_id(length(g), prop, s)[match(group, g)]
}

#' Split data into training, validation and test sets
#'
#' @param data Data frame.
#' @param prop Named vector of proportions; the names label the parts.
#' @param strata Vector or column name used for stratification. With `group`
#'   it must be constant within groups.
#' @param group Vector or column name; all rows of a group go to one part.
#' @param seed Random seed.
#' @return A named list of data frames of class `omniml_split`; the row
#'   indices are stored in the attribute `"index"`.
#' @examples
#' d <- sim_patients(1000, seed = 1)
#' split_data(d, strata = "event5y", seed = 1)
#' @export
split_data <- function(data, prop = c(train = 0.6, valid = 0.2, test = 0.2),
                       strata = NULL, group = NULL, seed = NULL) {
  if (is.null(names(prop)) || any(prop <= 0)) stop("'prop' must be a named positive vector")
  id <- .with_seed(seed, .split_id(nrow(data), prop,
    .col_or_vec(strata, data, "strata"), .col_or_vec(group, data, "group")))
  idx <- setNames(lapply(seq_along(prop), function(j) which(id == j)), names(prop))
  structure(lapply(idx, function(i) data[i, , drop = FALSE]), index = idx,
            strata = if (is.character(strata) && length(strata) == 1) strata,
            class = "omniml_split")
}

#' @export
print.omniml_split <- function(x, ...) {
  tab <- data.frame(part = names(x), n = vapply(x, nrow, 0L), row.names = NULL)
  s <- attr(x, "strata")
  if (!is.null(s) && is.numeric(x[[1]][[s]]) && all(x[[1]][[s]] %in% 0:1)) {
    tab$events <- vapply(x, function(d) sum(d[[s]]), 0)
    tab$rate <- round(tab$events / tab$n, 3)
  }
  print(tab, row.names = FALSE)
  invisible(x)
}
