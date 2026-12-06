# Doubly robust (augmented IPW) estimation on compressed data (unique rows with counts n),
# with cross-fitting by splitting each row's count across folds, and random-forest nuisance models.
suppressPackageStartupMessages({ library(data.table); library(ranger) })

# split each row's count across K folds (multinomial thinning) -> long table with fold id
split_folds <- function(dt, K = 5, seed = 100) {
  set.seed(seed)
  m <- vapply(dt$n, function(k) rmultinom(1, k, rep(1 / K, K)), numeric(K))       # [K x rows]
  out <- rbindlist(lapply(seq_len(K), function(f) { x <- copy(dt); x[, `:=`(n = m[f, ], fold = f)]; x[n > 0] }))
  out
}

# AIPW for a binary exposure A and binary outcome Y; X = covariate names (categorical integer codes)
aipw <- function(dt, X, A = "A", Y = "Y", K = 5, trees = 300, seed = 100, trim = 0.01, threads = 1) {
  d <- split_folds(dt[, c(X, A, Y, "n"), with = FALSE], K, seed)
  d[, `:=`(e = NA_real_, m1 = NA_real_, m0 = NA_real_)]
  fx <- function(v) factor(v)
  for (f in seq_len(K)) {
    tr <- d[fold != f]; te <- which(d$fold == f)
    XA <- tr[, lapply(.SD, fx), .SDcols = X]
    ps <- ranger(x = XA, y = factor(tr[[A]]), case.weights = tr$n, probability = TRUE, num.trees = trees,
                 min.node.size = 50, seed = seed + f, num.threads = threads)
    XY <- cbind(XA, A = factor(tr[[A]]))
    om <- ranger(x = XY, y = factor(tr[[Y]]), case.weights = tr$n, probability = TRUE, num.trees = trees,
                 min.node.size = 50, seed = seed + 10 * f, num.threads = threads)
    Xte <- as.data.frame(d[te, X, with = FALSE]); XA <- as.data.frame(XA); XY <- as.data.frame(XY)
    for (v in X) Xte[[v]] <- factor(Xte[[v]], levels = levels(XA[[v]]))
    pe <- predict(ps, Xte, num.threads = threads)$predictions
    col1 <- function(m) if ("1" %in% colnames(m)) m[, "1"] else rep(0, nrow(m))    # outcome may have a single class in a fold
    d$e[te] <- pmin(pmax(col1(pe), trim), 1 - trim)
    p1 <- predict(om, cbind(Xte, A = factor(rep(1, length(te)), levels = levels(XY$A))), num.threads = threads)$predictions
    p0 <- predict(om, cbind(Xte, A = factor(rep(0, length(te)), levels = levels(XY$A))), num.threads = threads)$predictions
    d$m1[te] <- col1(p1); d$m0[te] <- col1(p0)
  }
  a <- d[[A]]; y <- d[[Y]]; n <- d$n; N <- sum(n)
  phi1 <- d$m1 + a * (y - d$m1) / d$e; phi0 <- d$m0 + (1 - a) * (y - d$m0) / (1 - d$e)
  r1 <- sum(n * phi1) / N; r0 <- sum(n * phi0) / N
  rd <- r1 - r0; if_rd <- phi1 - phi0 - rd
  var_rd <- sum(n * if_rd^2) / N^2
  # log risk ratio by the delta method
  if_lr <- (phi1 - r1) / r1 - (phi0 - r0) / r0
  var_lrr <- sum(n * if_lr^2) / N^2
  list(risk1 = r1, risk0 = r0, rd = rd, var_rd = var_rd, lrr = log(r1 / r0), var_lrr = var_lrr, N = N,
       e_range = range(d$e))
}

# E-value for a risk ratio (VanderWeele & Ding 2017): minimum strength of unmeasured confounding to explain it away
evalue <- function(rr) { rr <- ifelse(rr < 1, 1 / rr, rr); rr + sqrt(rr * (rr - 1)) }

# Rubin's rules for a scalar
rubin1 <- function(est, var) {
  M <- length(est); qb <- mean(est); W <- mean(var); B <- if (M > 1) var(est) else 0
  T <- W + (1 + 1 / M) * B
  list(est = qb, se = sqrt(T), fmi = if (is.finite(T) && T > 0) ((1 + 1 / M) * B) / T else NA_real_)
}

# Fast AIPW with logistic-regression nuisance models (main effects, categorical covariates), on compressed rows.
# Used inside the simulation study, where hundreds of replicates make random forests too slow.
aipw_glm <- function(dt, X, A = "A", Y = "Y") {
  d <- copy(dt[, c(X, A, Y, "n"), with = FALSE])
  for (v in X) set(d, j = v, value = factor(d[[v]]))
  fa <- as.formula(paste(A, "~", paste(X, collapse = " + ")))
  fy <- as.formula(paste(Y, "~", A, "+", paste(X, collapse = " + ")))
  ps <- suppressWarnings(glm(fa, data = d, weights = n, family = quasibinomial()))
  om <- suppressWarnings(glm(fy, data = d, weights = n, family = quasibinomial()))
  e <- pmin(pmax(fitted(ps), 0.01), 0.99)
  d1 <- copy(d); d1[[A]] <- 1; d0 <- copy(d); d0[[A]] <- 0
  m1 <- predict(om, d1, type = "response"); m0 <- predict(om, d0, type = "response")
  a <- d[[A]]; y <- d[[Y]]; n <- d$n; N <- sum(n)
  phi1 <- m1 + a * (y - m1) / e; phi0 <- m0 + (1 - a) * (y - m0) / (1 - e)
  r1 <- sum(n * phi1) / N; r0 <- sum(n * phi0) / N; rd <- r1 - r0
  if_lr <- (phi1 - r1) / r1 - (phi0 - r0) / r0
  list(risk1 = r1, risk0 = r0, rd = rd, var_rd = sum(n * (phi1 - phi0 - rd)^2) / N^2,
       lrr = log(r1 / r0), var_lrr = sum(n * if_lr^2) / N^2, N = N)
}
