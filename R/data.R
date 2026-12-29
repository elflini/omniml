#' Simulated data for the lecture notes
#'
#' `sim_patients()` generates the running example of the lecture notes: five
#' predictors related to a five-year event and `noise` unrelated laboratory
#' values. `sim_clusters()` generates repeated measurements within patients
#' whose outcome depends on an unobserved patient effect. The data are
#' artificial and have no clinical meaning.
#'
#' @param n Number of patients.
#' @param noise Number of unrelated predictors.
#' @param seed Random seed (`NULL` uses the current state).
#' @param m Measurements per patient.
#' @param p Number of patient-level predictors.
#' @param sd_patient Standard deviation of the patient effect on the logit scale.
#' @return A data frame. `sim_patients()` attaches the true event probability
#'   as attribute `"risk"`.
#' @examples
#' d <- sim_patients(500, seed = 1)
#' mean(d$event5y)
#' @export
sim_patients <- function(n = 2000, noise = 35, seed = 2026) .with_seed(seed, {
  d <- data.frame(age = rnorm(n, 58, 10), sbp = rnorm(n, 130, 16),
                  hba1c = rnorm(n, 6, 0.8), smoke = rbinom(n, 1, 0.25),
                  family = rbinom(n, 1, 0.20))
  if (noise > 0)
    d <- cbind(d, matrix(rnorm(n * noise), n,
                         dimnames = list(NULL, sprintf("lab%02d", seq_len(noise)))))
  risk <- plogis(-2.4 + 0.8 * (d$age - 58) / 10 + 0.5 * (d$sbp - 130) / 16 +
                   0.7 * (d$hba1c - 6) / 0.8 + 0.9 * d$smoke + 0.8 * d$family)
  d$event5y <- rbinom(n, 1, risk)
  attr(d, "risk") <- risk
  d
})

#' @rdname sim_patients
#' @export
sim_clusters <- function(n = 60, m = 8, p = 5, sd_patient = 2, seed = 1)
  .with_seed(seed, {
    id <- rep(seq_len(n), each = m)
    base <- matrix(rnorm(n * p), n)
    X <- base[id, , drop = FALSE] + matrix(rnorm(n * m * p, sd = 0.2), n * m)
    colnames(X) <- paste0("x", seq_len(p))
    y <- rbinom(n * m, 1, plogis(rnorm(n, sd = sd_patient)[id]))
    data.frame(id = id, X, y = y)
  })

#' Simulated data for the linear model chapter
#'
#' * `sim_bp()`: systolic blood pressure of adults. Body mass index and waist
#'   circumference are strongly correlated and the residual variance increases
#'   with age.
#' * `sim_subtypes()`: three disease subtypes (nominal) with four correlated
#'   biomarkers that follow normal distributions with a common covariance matrix.
#' * `sim_severity()`: ordered severity generated from a latent logistic variable
#'   (proportional odds).
#'
#' The data are artificial and do not describe a real population.
#'
#' @param n Number of observations.
#' @param seed Random seed.
#' @param prob Probabilities of the three subtypes.
#' @return A data frame; the attribute `truth` contains the parameters.
#' @examples
#' summary(linreg(sbp ~ ., sim_bp(300)))
#' table(sim_subtypes(300)$subtype)
#' table(sim_severity(300)$severity)
#' @name sim_linear
NULL

#' @rdname sim_linear
#' @export
sim_bp <- function(n = 300, seed = 2026) .with_seed(seed, {
  age <- round(pmin(pmax(rnorm(n, 55, 11), 25), 85)); male <- rbinom(n, 1, 0.5)
  bmi <- 25 + 0.03 * (age - 55) + rnorm(n, 0, 3.2)
  waist <- 84 + 2.5 * (bmi - 25) + 5 * male + rnorm(n, 0, 3)
  salt <- pmax(rnorm(n, 9, 2.5), 1)
  beta <- c("(Intercept)" = 48.05, age = 0.55, male = 4, bmi = 0.9, waist = 0.15, salt = 1.2)
  sd <- 5 + 0.22 * (age - 25)
  d <- data.frame(age, male, bmi = round(bmi, 1), waist = round(waist, 1), salt = round(salt, 1))
  d$sbp <- round(drop(cbind(1, as.matrix(d)) %*% beta) + rnorm(n, 0, sd), 1)
  attr(d, "truth") <- beta
  d
})

#' @rdname sim_linear
#' @export
sim_subtypes <- function(n = 450, prob = c(0.5, 0.3, 0.2), seed = 2026) .with_seed(seed, {
  M <- rbind(A = c(0, 0, 0, 0), B = c(1.6, 0.4, 0.8, 0), C = c(0.6, 1.8, -0.4, 0))
  S <- 0.4^abs(outer(1:4, 1:4, "-"))
  k <- sample.int(3, n, replace = TRUE, prob = prob)
  X <- M[k, ] + matrix(rnorm(4 * n), n) %*% chol(S)
  d <- data.frame(subtype = factor(rownames(M)[k], rownames(M)), X, row.names = NULL)
  names(d)[-1] <- paste0("marker", 1:4)
  attr(d, "truth") <- list(means = M, cov = S, prob = prob)
  d
})

#' @rdname sim_linear
#' @export
sim_severity <- function(n = 600, seed = 2026) .with_seed(seed, {
  age <- rnorm(n, 62, 12); crp <- stats::rlnorm(n, 1.5, 0.8); spo2 <- pmin(rnorm(n, 95, 2.5), 100)
  beta <- c(age = 0.04, log_crp = 0.8, spo2 = -0.25)
  d <- data.frame(age, log_crp = log(crp), spo2)
  latent <- drop(as.matrix(d) %*% beta) + stats::rlogis(n)
  alpha <- c(-19.8, -17.8)
  d$severity <- factor(findInterval(latent, alpha), 0:2, c("mild", "moderate", "severe"), ordered = TRUE)
  attr(d, "truth") <- list(alpha = alpha, beta = beta)
  d
})

#' Simulated triage data for the decision tree chapter
#'
#' Artificial data of an emergency department. The risk of death within 30 days
#' follows rules with thresholds and interactions; `site` has no effect.
#'
#' @param n Number of observations.
#' @param missing Proportion of missing lactate values. They are missing not at
#'   random: patients with low values are measured less often.
#' @param seed Random seed.
#' @return Data frame with `age`, `sbp`, `lactate`, `stage` (ordered), `site`
#'   (factor), `smoke`, the outcome `death30` and the length of stay `los`; the
#'   attribute `risk` contains the true risks.
#' @examples
#' d <- sim_triage(500, missing = 0.2, seed = 1)
#' tapply(attr(d, "risk"), is.na(d$lactate), mean)
#' @export
sim_triage <- function(n = 1000, missing = 0, seed = 2026) .with_seed(seed, {
  age <- round(pmin(pmax(rnorm(n, 64, 14), 18), 98)); lactate <- round(stats::rlnorm(n, 0.75, 0.5), 2)
  sbp <- round(pmax(rnorm(n, 128 - 5 * (lactate - 2.4), 20), 50))
  stage <- factor(sample.int(4, n, TRUE, c(0.4, 0.3, 0.2, 0.1)), 1:4, c("I", "II", "III", "IV"), ordered = TRUE)
  site <- factor(sample(LETTERS[1:8], n, TRUE)); smoke <- rbinom(n, 1, 0.3)
  risk <- ifelse(lactate > 2.8, ifelse(age > 68, 0.65, 0.32),
                 ifelse(sbp < 105, 0.35, ifelse(stage >= "III" & age > 60, 0.25, 0.05)))
  los <- round(stats::rgamma(n, 3, 3 / (4 + 10 * risk + 1.5 * (stage >= "III"))), 1)
  d <- data.frame(age, sbp, lactate, stage, site, smoke, los, death30 = rbinom(n, 1, risk))
  if (missing > 0) {
    p <- plogis(-1.1 * (lactate - 2)); f <- function(a) mean(plogis(qlogis(p) + a)) - missing
    d$lactate[runif(n) < plogis(qlogis(p) + stats::uniroot(f, c(-20, 20))$root)] <- NA
  }
  attr(d, "risk") <- risk
  d
})
