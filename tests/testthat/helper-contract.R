# helpers for the contract-alignment tests (0.1.3.9000 onwards)

# A sample shaped like a four-year NHANES public file: variance strata holding two
# pseudo-PSUs each (PSU ids repeat across strata), unequal weights, a PSU effect,
# two numeric covariates and one factor. `psu_per` allows other stratum sizes.
nh_frame <- function(n_strata = 30L, psu_per = rep(2L, n_strata), m = 40L, seed = 101L) {
  set.seed(seed)
  rows <- vector("list", sum(psu_per)); k <- 0L
  for (h in seq_len(n_strata)) for (j in seq_len(psu_per[h])) {
    mm <- m + sample.int(11L, 1L) - 6L
    u  <- rnorm(1, 0, 0.35)
    x1 <- rnorm(mm, 0.2 * (h %% 3), 1); x2 <- rbinom(mm, 1, 0.4)
    f3 <- factor(sample(c("a", "b", "c"), mm, TRUE, c(0.5, 0.3, 0.2)), levels = c("a", "b", "c"))
    A  <- rbinom(mm, 1, plogis(-0.5 + 0.5 * x1 + 0.4 * x2 + 0.3 * (f3 == "b") + u))
    Y  <- rbinom(mm, 1, plogis(-0.4 + 0.6 * A + 0.5 * x1 - 0.4 * x2 + 0.3 * (f3 == "c") + u))
    w  <- runif(1, 500, 3000) * runif(mm, 0.5, 2)
    k <- k + 1L
    rows[[k]] <- data.frame(stratum = h, psu = j, x1, x2, f3, A, Y, w)
  }
  d <- do.call(rbind, rows)
  d$dom <- d$x1 > -1.2          # a domain defined by a covariate
  d
}

nh_design <- function(d) {
  survey::svydesign(ids = ~psu, strata = ~stratum, weights = ~w, data = d, nest = TRUE)
}

nh_covs <- c("x1", "x2", "f3")

# Few treated persons relative to the number of covariate columns. In tmle 2.1.1 this makes
# tmle() run its covariate prescreening lasso (cv.glmnet), which consumes random numbers
# inside the targeting call although Q and g1W are supplied.
rare_trt_frame <- function(seed = 31L) {
  d <- tiny_frame(H = 4L, J = 3L, n0 = 12L, seed = seed)
  set.seed(seed + 1L)
  d$A  <- rbinom(nrow(d), 1, plogis(-2 + 0.3 * d$x1))
  d$Y  <- rbinom(nrow(d), 1, plogis(-0.5 + 0.7 * d$A + 0.5 * d$x1 - 0.3 * d$x2))
  d$x3 <- rnorm(nrow(d)); d$x4 <- rnorm(nrow(d))
  d
}

# Strong separation of the exposure by one covariate. In tmle 2.1.1 this makes tmle() refit a
# propensity for its ATT and ATC side results with its own default library, which consumes
# random numbers inside the targeting call.
separated_frame <- function(seed = 41L) {
  d <- tiny_frame(H = 5L, J = 4L, n0 = 20L, seed = seed)
  set.seed(seed + 1L)
  d$A <- rbinom(nrow(d), 1, plogis(2.5 * d$x1))
  d$Y <- rbinom(nrow(d), 1, plogis(-0.5 + 0.7 * d$A + 0.5 * d$x1 - 0.3 * d$x2))
  d
}

# canonical PSU-level fold table: character stratum and PSU, integer fold, sorted
canon_folds <- function(stratum, psu, fold) {
  k <- unique(data.frame(stratum = as.character(stratum), psu = as.character(psu),
                         fold = as.integer(fold), stringsAsFactors = FALSE))
  k <- k[order(k$stratum, k$psu, method = "radix"), ]
  rownames(k) <- NULL
  k
}

# ---------------------------------------------------------------------------
# An independent calculation in base R, written from the definitions and not
# from the package's code. Everything is computed from out-of-fold fitted values.
# ---------------------------------------------------------------------------

# Stratified between-PSU variance of a weighted mean, on the FULL design.
# z: values for the analysed rows; rows: their positions in the design;
# strata, psu, w: design columns of full length. A PSU without analysed rows has
# total zero and stays in its stratum. With two PSUs per stratum this is the sum
# over strata of the squared difference of the two PSU totals.
ref_var_full <- function(z, rows, strata, psu, w) {
  N  <- sum(w[rows])
  zc <- z - sum(w[rows] * z) / N
  tot <- numeric(length(w)); tot[rows] <- w[rows] * zc / N
  key <- paste(strata, psu, sep = "\r")
  t_psu <- tapply(tot, key, sum)
  s_psu <- tapply(as.character(strata), key, function(x) x[1])
  sum(tapply(t_psu, s_psu, function(t) length(t) / (length(t) - 1) * sum((t - mean(t))^2)))
}

ref_aipw <- function(Y, A, w, Q1, Q0, g) {
  D <- A * (Y - Q1) / g - (1 - A) * (Y - Q0) / (1 - g) + Q1 - Q0
  psi <- sum(w * D) / sum(w)
  list(psi = psi, score = D - psi)
}

# The pooled targeting step: each arm's score equation solved by Newton's method.
# lower: a lower bound applied to both denominators (tmle's internal bound).
ref_tmle <- function(Y, A, w, Q1, Q0, g, lower = 0) {
  g1 <- pmax(g, lower); g0 <- pmax(1 - g, lower); N <- sum(w)
  solve_arm <- function(sel, Qa, ga) {
    lq <- qlogis(Qa[sel]); ws <- w[sel]; ys <- Y[sel]; gs <- ga[sel]
    t <- 0
    for (it in 1:200) {
      p <- plogis(lq + t / gs)
      step <- sum(ws * (ys - p) / gs) / sum(ws * p * (1 - p) / gs^2)
      t <- t + step
      if (abs(step) < 1e-15) break
    }
    t
  }
  e1 <- solve_arm(A == 1, Q1, g1); e0 <- solve_arm(A == 0, Q0, g0)
  Q1s <- plogis(qlogis(Q1) + e1 / g1); Q0s <- plogis(qlogis(Q0) + e0 / g0)
  psi <- sum(w * (Q1s - Q0s)) / N
  list(psi = psi,
       score = A / g1 * (Y - Q1s) - (1 - A) / g0 * (Y - Q0s) + Q1s - Q0s - psi,
       eps = c(a0 = e0, a1 = e1), Q1s = Q1s, Q0s = Q0s,
       score0 = c(a0 = sum(w * (1 - A) * (Y - Q0) / g0) / N, a1 = sum(w * A * (Y - Q1) / g1) / N),
       information = c(a0 = sum(w * (1 - A) * Q0 * (1 - Q0) / g0^2) / N,
                       a1 = sum(w * A * Q1 * (1 - Q1) / g1^2) / N))
}

# Out-of-fold fits of a main-terms logistic regression, by direct calls of glm()
# on the rows outside each fold. train_w(tr, v): training weights, or NULL.
ref_glm_oof <- function(X, Y, A, fold, train_w = NULL) {
  n <- length(Y); Q1 <- Q0 <- g <- numeric(n)
  XA <- data.frame(A = A, X)
  for (v in sort(unique(fold))) {
    tr <- which(fold != v); ho <- which(fold == v)
    wt <- if (is.null(train_w)) rep(1, length(tr)) else train_w(tr, v)
    dq <- data.frame(Y = Y[tr], XA[tr, , drop = FALSE])
    dg <- data.frame(A = A[tr], X[tr, , drop = FALSE])
    fq <- stats::reformulate(names(XA), "Y"); fg <- stats::reformulate(names(X), "A")
    mq <- suppressWarnings(stats::glm(fq, family = stats::binomial(), data = dq, weights = wt))
    mg <- suppressWarnings(stats::glm(fg, family = stats::binomial(), data = dg, weights = wt))
    x1 <- data.frame(A = 1, X[ho, , drop = FALSE]); x0 <- data.frame(A = 0, X[ho, , drop = FALSE])
    Q1[ho] <- suppressWarnings(stats::predict(mq, x1, type = "response"))
    Q0[ho] <- suppressWarnings(stats::predict(mq, x0, type = "response"))
    g[ho]  <- suppressWarnings(stats::predict(mg, X[ho, , drop = FALSE], type = "response"))
  }
  list(Q1 = Q1, Q0 = Q0, g = g)
}

clip01 <- function(x, lo, hi) pmin(pmax(x, lo), hi)
