# Latent-class (finite mixture of product-multinomials) EM for incomplete categorical data,
# run on compressed response patterns (unique rows with counts), with SQUAREM acceleration,
# a direct-optimisation comparison, and multiple imputation with an MNAR tilt.
#
# Data: Z = integer matrix [patterns x J], categories 1..L_j, 0 = missing; n = pattern counts.
# Model: P(z) = sum_k w_k prod_j theta_j[z_j, k]; missing items drop out of the product (MAR given class).

# ---------------------------------------------------------------- parameters
lc_init <- function(L, K, rng_seed) {
  set.seed(rng_seed)
  list(w = { x <- rgamma(K, 5); x / sum(x) },
       theta = lapply(L, function(l) { m <- matrix(rgamma(l * K, 2), l, K); sweep(m, 2, colSums(m), "/") }))
}
lc_pack <- function(p) c(log(p$w), unlist(lapply(p$theta, log)))
lc_unpack <- function(v, L, K) {            # log-parameters -> normalised parameters
  w <- exp(v[1:K] - max(v[1:K])); w <- w / sum(w)
  pos <- K; th <- vector("list", length(L))
  for (j in seq_along(L)) {
    m <- matrix(v[pos + seq_len(L[j] * K)], L[j], K); pos <- pos + L[j] * K
    m <- exp(sweep(m, 2, apply(m, 2, max))); th[[j]] <- sweep(m, 2, colSums(m), "/")
  }
  list(w = w, theta = th)
}

# ---------------------------------------------------------------- E-step pieces
lc_loglik_mat <- function(Z, p) {           # [P x K] log P(observed items of pattern | class)
  K <- length(p$w); LL <- matrix(0, nrow(Z), K)
  for (j in seq_len(ncol(Z))) {
    obs <- Z[, j] > 0
    if (any(obs)) LL[obs, ] <- LL[obs, ] + log(pmax(p$theta[[j]][Z[obs, j], , drop = FALSE], 1e-300))
  }
  LL
}
lc_post <- function(Z, p) {
  A <- sweep(lc_loglik_mat(Z, p), 2, log(p$w), "+")
  mx <- apply(A, 1, max); A <- exp(A - mx); s <- rowSums(A)
  list(post = A / s, ll_row = log(s) + mx)
}
lc_loglik <- function(Z, n, p) sum(n * lc_post(Z, p)$ll_row)

# ---------------------------------------------------------------- one EM step (closed form)
lc_em_step <- function(Z, n, p, L) {
  e <- lc_post(Z, p); R <- e$post * n                      # expected counts by pattern and class
  w <- colSums(R) / sum(n)
  theta <- lapply(seq_len(ncol(Z)), function(j) {
    obs <- Z[, j] > 0
    m <- rowsum(R[obs, , drop = FALSE], Z[obs, j], reorder = TRUE)
    full <- matrix(0, L[j], ncol(R)); full[as.integer(rownames(m)), ] <- m
    full <- full + 1e-8                                      # keeps log finite for empty cells
    sweep(full, 2, colSums(full), "/")
  })
  list(par = list(w = w, theta = theta), ll = sum(n * e$ll_row))
}

# ---------------------------------------------------------------- plain EM
lc_em <- function(Z, n, L, K, start = NULL, seed = 100, maxit = 5000, tol = 1e-8) {
  p <- if (is.null(start)) lc_init(L, K, seed) else start
  ll <- numeric(0); step <- numeric(0); old <- lc_pack(p); t0 <- proc.time()[3]
  for (it in seq_len(maxit)) {
    s <- lc_em_step(Z, n, p, L); p <- s$par; ll[it] <- s$ll
    new <- lc_pack(p); step[it] <- sqrt(sum((new - old)^2)); old <- new
    if (it > 1 && abs(ll[it] - ll[it - 1]) < tol * abs(ll[it])) break
  }
  # linear convergence rate ~ ratio of successive step sizes late in the run (= largest fraction of missing information)
  tail_ok <- step[step > 0]; rate <- if (length(tail_ok) > 10) median(tail(tail_ok, 6)[-1] / tail(tail_ok, 6)[-6]) else NA
  list(par = p, ll = ll[it], iter = it, ll_path = ll, rate = rate, monotone = all(diff(ll) > -1e-6 * abs(ll[-1])),
       seconds = proc.time()[3] - t0, K = K, npar = (K - 1) + K * sum(L - 1))
}

# ---------------------------------------------------------------- SQUAREM (Varadhan & Roland 2008, scheme S3)
# Works on log-parameters; a step that lowers the log-likelihood falls back to the plain EM step.
lc_squarem <- function(Z, n, L, K, start = NULL, seed = 100, maxit = 2000, tol = 1e-8) {
  p <- if (is.null(start)) lc_init(L, K, seed) else start
  x <- lc_pack(p); ll_old <- -Inf; t0 <- proc.time()[3]; evals <- 0; it <- 0
  F <- function(v) { s <- lc_em_step(Z, n, lc_unpack(v, L, K), L); evals <<- evals + 1; list(v = lc_pack(s$par), ll = s$ll) }
  repeat {
    it <- it + 1
    f1 <- F(x); x1 <- f1$v; f2 <- F(x1); x2 <- f2$v
    r <- x1 - x; v <- (x2 - x1) - r
    a <- -sqrt(sum(r^2)) / sqrt(sum(v^2)); if (!is.finite(a)) a <- -1
    a <- max(min(a, -1), -50)
    xp <- x - 2 * a * r + a^2 * v
    f3 <- F(xp)                                             # stabilising EM step from the extrapolated point
    if (is.finite(f3$ll) && f3$ll >= f2$ll - 1e-8 * abs(f2$ll)) { x <- f3$v; ll <- f3$ll } else { x <- x2; ll <- f2$ll }
    if (abs(ll - ll_old) < tol * abs(ll) || it >= maxit) break
    ll_old <- ll
  }
  list(par = lc_unpack(x, L, K), ll = ll, iter = it, em_steps = evals, seconds = proc.time()[3] - t0, K = K)
}

# ---------------------------------------------------------------- direct optimisation (BFGS) of the same likelihood
lc_grad <- function(Z, n, v, L, K) {          # analytic gradient of the log-likelihood in the log (softmax) parameters
  p <- lc_unpack(v, L, K); R <- lc_post(Z, p)$post * n
  g <- colSums(R) - sum(n) * p$w
  c(g, unlist(lapply(seq_len(ncol(Z)), function(j) {
    obs <- Z[, j] > 0
    m <- rowsum(R[obs, , drop = FALSE], Z[obs, j], reorder = TRUE)
    full <- matrix(0, L[j], K); full[as.integer(rownames(m)), ] <- m
    full - sweep(p$theta[[j]], 2, colSums(full), "*")          # expected counts minus fitted counts
  })))
}
lc_optim <- function(Z, n, L, K, seed = 100, maxit = 5000) {
  v0 <- lc_pack(lc_init(L, K, seed)); t0 <- proc.time()[3]
  o <- optim(v0, function(v) -lc_loglik(Z, n, lc_unpack(v, L, K)), function(v) -lc_grad(Z, n, v, L, K),
             method = "BFGS", control = list(maxit = maxit, reltol = 1e-10))
  list(par = lc_unpack(o$par, L, K), ll = -o$value, iter = o$counts[["function"]],
       converged = o$convergence == 0, seconds = proc.time()[3] - t0, K = K)
}

# ---------------------------------------------------------------- choose K: AIC/BIC over several random starts
lc_select <- function(Z, n, L, Ks, starts = 10, cores = 1, maxit = 500) {
  N <- sum(n)
  res <- parallel::mclapply(Ks, function(K) {
    fits <- lapply(seq_len(starts), function(s) lc_squarem(Z, n, L, K, seed = 100 + 1000 * K + s, maxit = maxit))
    lls <- sapply(fits, `[[`, "ll"); best <- fits[[which.max(lls)]]
    npar <- (K - 1) + K * sum(L - 1)
    list(K = K, ll = best$ll, npar = npar, aic = -2 * best$ll + 2 * npar, bic = -2 * best$ll + log(N) * npar,
         spread = max(lls) - min(lls), share_at_best = mean(lls > max(lls) - 1e-3 * abs(max(lls)) / 1e4), fit = best)
  }, mc.cores = cores)
  res
}

# ---------------------------------------------------------------- multiple imputation with an MNAR tilt
# For a missing item j in class k:  P(z | k, missing) ∝ theta_j[z, k] * exp(delta_j * g_j(z)),
# where g_j is a score for category z (e.g. 0, 1, 2 for none / light / heavy smoking). delta = 0 is MAR.
# Imputation is done on patterns: each pattern's count is split across completed patterns.
lc_impute <- function(Z, n, p, scores, delta = NULL, seed = 100) {
  set.seed(seed)
  J <- ncol(Z); K <- length(p$w); if (is.null(delta)) delta <- rep(0, J)
  post <- lc_post(Z, p)$post
  # MNAR: the class posterior must also be tilted. Given item j is missing, class k is reweighted by
  # c_jk = sum_z theta_j[z, k] exp(delta_j g_j(z)) (the tilted probability of the missing value, summed over values).
  for (j in which(delta != 0)) {
    miss <- Z[, j] == 0
    if (!any(miss)) next
    cjk <- colSums(p$theta[[j]] * exp(delta[j] * scores[[j]]))
    post[miss, ] <- sweep(post[miss, , drop = FALSE], 2, cjk, "*")
  }
  post <- post / rowSums(post)
  # draw class counts per pattern
  cls <- t(vapply(seq_len(nrow(Z)), function(i) rmultinom(1, n[i], post[i, ]), numeric(K)))
  idx <- which(cls > 0, arr.ind = TRUE)
  out_Z <- Z[idx[, 1], , drop = FALSE]; out_n <- cls[idx]; out_k <- idx[, 2]
  # expand each (pattern, class) cell into completed patterns, item by item
  for (j in seq_len(J)) {
    miss <- which(out_Z[, j] == 0)
    if (!length(miss)) next
    tilt <- exp(delta[j] * scores[[j]])
    probs <- t(p$theta[[j]][, out_k[miss], drop = FALSE] * tilt); probs <- probs / rowSums(probs)
    draws <- lapply(seq_along(miss), function(i) rmultinom(1, out_n[miss[i]], probs[i, ]))
    rep_rows <- rep(miss, vapply(draws, function(x) sum(x > 0), 1L))
    new_cat <- unlist(lapply(draws, function(x) which(x > 0)))
    new_n <- unlist(lapply(draws, function(x) x[x > 0]))
    keep <- setdiff(seq_len(nrow(out_Z)), miss)
    add_Z <- out_Z[rep_rows, , drop = FALSE]; add_Z[, j] <- new_cat
    out_Z <- rbind(out_Z[keep, , drop = FALSE], add_Z)
    out_n <- c(out_n[keep], new_n); out_k <- c(out_k[keep], out_k[rep_rows])
  }
  dt <- data.table::as.data.table(out_Z); dt[, n := out_n]
  dt[, .(n = sum(n)), by = setdiff(names(dt), "n")]          # re-compress
}

# ---------------------------------------------------------------- outcome-stratified latent-class model
# Fits a separate latent-class model within each level of the outcome column (which must be observed), so that imputed
# values keep their full association with the outcome (a congenial imputation model for outcome analyses).
lc_fit_strat <- function(Z, n, L, strat, Ks = 2:4, starts = 2, maxit = 300, seed = 100) {
  lev <- sort(unique(Z[, strat])); lev <- lev[lev > 0]
  setNames(lapply(lev, function(v) {
    k <- Z[, strat] == v; Zs <- Z[k, , drop = FALSE]; ns <- n[k]
    fits <- lapply(Ks, function(K) { f <- lapply(seq_len(starts), function(s) lc_squarem(Zs, ns, L, K, seed = seed + 7 * s + K, maxit = maxit))
                                     f[[which.max(sapply(f, `[[`, "ll"))]] })
    bic <- sapply(fits, function(f) -2 * f$ll + log(sum(ns)) * ((f$K - 1) + f$K * sum(L - 1)))
    fits[[which.min(bic)]]
  }), lev)
}
lc_impute_strat <- function(Z, n, fits, strat, scores, delta = NULL, seed = 100, boot = TRUE, L = NULL) {
  out <- lapply(names(fits), function(v) {
    k <- Z[, strat] == as.integer(v); Zs <- Z[k, , drop = FALSE]; ns <- n[k]; p <- fits[[v]]$par
    if (boot) { nb <- rpois(length(ns), ns); kk <- nb > 0
                p <- lc_squarem(Zs[kk, , drop = FALSE], nb[kk], L, length(p$w), start = p, maxit = 30)$par }
    lc_impute(Zs, ns, p, scores, delta = delta, seed = seed + as.integer(v))
  })
  data.table::rbindlist(out)
}
