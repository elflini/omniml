#' omniml: machine learning methods and model evaluation in base R
#'
#' Companion package to the machine learning lecture notes. Functions are
#' written with base R so that every step can be read and reproduced.
#'
#' Set `options(omniml.lang = "ko")` to draw Korean axis labels and legends.
#'
#' @keywords internal
#' @importFrom stats binomial coef contr.treatment cor fitted glm glm.fit
#'   loess loess.control median model.frame model.matrix model.response na.omit
#'   offset pbinom pchisq plogis pnorm predict pt qlogis qnorm qt quantile
#'   rbinom reformulate rnorm runif sd setNames terms var weighted.mean delete.response
#'   formula ave as.formula
#' @importFrom graphics abline arrows axis box hist legend lines matplot par
#'   points polygon rect segments strheight strwidth text
#' @importFrom grDevices adjustcolor extendrange
#' @importFrom utils head modifyList
"_PACKAGE"

# ---- internal helpers -------------------------------------------------------

# named arguments of equal length, without missing values if na = FALSE
.same_length <- function(..., na = FALSE) {
  a <- list(...); n <- vapply(a, NROW, 0L)
  if (length(unique(n)) > 1) stop("different lengths: ", paste0("'", names(a), "' ", n, collapse = ", "), call. = FALSE)
  if (!na && any(m <- vapply(a, anyNA, NA))) stop("missing values in ", paste0("'", names(a)[m], "'", collapse = ", "), call. = FALSE)
  invisible(NULL)
}

.with_seed <- function(seed, expr) {
  if (is.null(seed)) return(expr)
  env <- globalenv()
  old <- if (exists(".Random.seed", env, inherits = FALSE))
    get(".Random.seed", env) else NULL
  on.exit(if (is.null(old)) rm(".Random.seed", envir = env) else
    assign(".Random.seed", old, envir = env))
  set.seed(seed)
  force(expr)
}

.resample_vec <- function(x, size = length(x), replace = FALSE)
  x[sample.int(length(x), size, replace = replace)]

# binary outcome -> 0/1 (second factor level is the event)
.y01 <- function(y) {
  if (is.logical(y)) return(as.integer(y))
  if (is.factor(y) || is.character(y)) {
    y <- factor(y)
    if (nlevels(y) != 2) stop("binary outcome must have exactly two levels")
    return(as.integer(y) - 1L)
  }
  if (anyNA(y)) stop("missing values in the outcome")
  if (!all(y %in% 0:1)) stop("binary outcome must be coded 0/1")
  as.integer(y)
}

.check_yp <- function(y, p, prob = TRUE) {
  y <- .y01(y)
  if (length(y) != length(p)) stop("'y' and 'p' must have the same length")
  if (anyNA(p)) stop("missing values in the predictions")
  if (prob && (any(p < 0) || any(p > 1)))
    stop("predicted probabilities must lie in [0, 1]")
  list(y = y, p = as.numeric(p))
}

.check_yhat <- function(y, yhat) {
  if (length(y) != length(yhat))
    stop("observed and predicted values must have the same length")
  if (anyNA(y) || anyNA(yhat)) stop("missing values are not allowed")
}

.n_of <- function(data) if (is.data.frame(data) || is.matrix(data)) nrow(data) else
  if (length(data) == 1L && is.numeric(data)) as.integer(data) else length(data)

.col_or_vec <- function(x, data, what) {
  if (is.null(x)) return(NULL)
  if (is.character(x) && length(x) == 1L && is.data.frame(data)) {
    if (!x %in% names(data)) stop("column '", x, "' (", what, ") not found")
    x <- data[[x]]
  }
  if (length(x) != .n_of(data)) stop("'", what, "' has the wrong length")
  if (anyNA(x)) stop("missing values in '", what, "'")
  x
}

.wilson <- function(x, n, conf = 0.95) {
  if (n == 0) return(c(NA_real_, NA_real_))
  z <- qnorm(1 - (1 - conf) / 2); p <- x / n
  mid <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  hw <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  c(max(0, mid - hw), min(1, mid + hw))
}

.div <- function(a, b) if (b == 0) NA_real_ else a / b

.pal <- c("#1F4E79", "#C0392B", "#2E8B57", "#8E5EA2", "#D68910", "#555555")

.arg <- function(dots, defaults) modifyList(defaults, dots)

.fmt <- function(x, digits = 3) {
  num <- vapply(x, is.numeric, logical(1))
  x[num] <- lapply(x[num], function(v) signif(round(v, digits + 2), digits + 1))
  x
}
