#!/usr/bin/env Rscript
# Step 6: real-data validation by masking.
# Take births where an item WAS reported, hide it on purpose, predict it from everything else, compare with the truth.
#   masking schemes:  random (MCAR) and realistic (more masking for Medicaid births and preterm births, as in the real
#                     missingness profile)
#   methods compared: overall distribution of the item (mode / marginal imputation)
#                     distribution within the gestation level
#                     latent-class EM (the fitted outcome-stratified model)
#                     MICE's imputation model: multinomial logistic regression of the item on every other item and the
#                     gestation level (main effects; a missing predictor is its own category), fitted on a random
#                     sample of births whose item is reported and that were NOT masked (no leakage). This is the
#                     conditional distribution MICE (polyreg) draws from; using its probabilities, not single draws,
#                     gives MICE its best possible Brier score.
#   measures:         accuracy of the most likely category, Brier score, log loss, and how well the predicted
#                     distribution of the hidden values matches their true distribution (total variation distance)
# The model was fitted on all births, including the few masked here (at most 0.6% per item), so leakage is negligible.
# Outputs: results/08_masking.csv, results/08_masking.txt
suppressPackageStartupMessages({ library(data.table); library(nnet) })
root <- Sys.getenv("NATEM", normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..")))
source(file.path(root, "R", "lcem.R"))
set.seed(100)
pt <- readRDS(file.path(root, "data", "derived", "lc_patterns.rds")); L <- pt$L
lf <- readRDS(file.path(root, "data", "derived", "lc_fit.rds")); fits <- lf$fits
pat <- pt$pat[gest > 0]; vars <- names(L)
items <- intersect(strsplit(Sys.getenv("MASK_ITEMS", "bmi,precare,meduc,feduc,fage,wic,payer,smk,race"), ",")[[1]], vars)
target <- as.numeric(Sys.getenv("MASK_N", "200000")); ntrain <- as.numeric(Sys.getenv("MASK_TRAIN", "300000"))
out <- character(); say <- function(...) { s <- sprintf(...); message(format(Sys.time(), "%H:%M:%S "), s); out <<- c(out, s) }
say("births available: %s; items validated: %s; masked births per item and scheme: up to %s",
    format(sum(pat$N), big.mark = ","), paste(items, collapse = ", "), format(target, big.mark = ","))

score <- function(P, truth, w) {                       # P: [n x L] predicted probabilities, truth: categories, w: counts
  Lj <- ncol(P); Y <- matrix(0, nrow(P), Lj); Y[cbind(seq_len(nrow(P)), truth)] <- 1
  W <- sum(w)
  acc <- sum(w * (max.col(P, ties.method = "first") == truth)) / W
  brier <- sum(w * rowSums((P - Y)^2)) / W
  logloss <- -sum(w * log(pmax(P[cbind(seq_len(nrow(P)), truth)], 1e-12))) / W
  tv <- 0.5 * sum(abs(colSums(P * w) / W - tabulate(rep(truth, w), Lj) / W))
  c(accuracy = acc, brier = brier, logloss = logloss, tv_distance = tv)
}

rows <- list()
for (it in items) {
  j <- which(vars == it); Lj <- L[[it]]
  elig <- pat[get(it) > 0]
  for (scheme in c("random", "realistic")) {
    q <- if (scheme == "random") rep(1, nrow(elig)) else (1 + (elig$payer == 1)) * (1 + 1.5 * (elig$gest <= 2))
    q <- pmin(q * target / sum(q * elig$N), 1)
    m <- rbinom(nrow(elig), elig$N, q); keep <- m > 0
    Zt <- as.matrix(elig[keep, vars, with = FALSE]); w <- m[keep]; truth <- Zt[, j]
    Zm <- Zt; Zm[, j] <- 0L                                                   # hide the item
    # 1. overall distribution of the item among reported values
    marg <- tabulate(rep(pat[[it]][pat[[it]] > 0], pat$N[pat[[it]] > 0]), Lj); marg <- marg / sum(marg)
    P1 <- matrix(marg, nrow(Zm), Lj, byrow = TRUE)
    # 2. distribution within the gestation level
    gtab <- t(sapply(1:3, function(g) { x <- pat[gest == g & get(it) > 0, .(n = sum(N)), by = it]
                                        v <- numeric(Lj); v[x[[it]]] <- x$n; v / sum(v) }))
    P2 <- gtab[Zm[, "gest"], , drop = FALSE]
    # 3. latent-class EM: posterior class given every other recorded item, then the item's class-specific distribution
    P3 <- matrix(NA_real_, nrow(Zm), Lj)
    for (g in names(fits)) {
      r <- which(Zm[, "gest"] == as.integer(g)); if (!length(r)) next
      post <- lc_post(Zm[r, , drop = FALSE], fits[[g]]$par)$post
      P3[r, ] <- post %*% t(fits[[g]]$par$theta[[j]])
    }
    # 4. MICE imputation model (multinomial regression), trained on unmasked reported births only
    t1 <- Sys.time()
    rest <- elig$N - m; nt <- rbinom(nrow(elig), rest, min(1, ntrain / sum(rest))); tr <- nt > 0
    pv <- setdiff(vars, it)
    mkdf <- function(Z) as.data.frame(lapply(setNames(pv, pv), function(v) factor(Z[, v], levels = 0:L[[v]])))
    Ztr <- as.matrix(elig[tr, vars, with = FALSE]); dtr <- mkdf(Ztr); dtr$.y <- factor(Ztr[, j], levels = 1:Lj)
    mm <- multinom(.y ~ ., data = dtr, weights = nt[tr], maxit = 300, MaxNWts = 1e5, trace = FALSE)
    P4 <- predict(mm, newdata = mkdf(Zm), type = "probs")
    P4 <- if (is.null(dim(P4))) cbind(1 - P4, P4) else unname(P4)             # binary items: predict() returns P(level 2)
    mice_sec <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
    for (meth in list(list("overall distribution (mode)", P1), list("within gestation level", P2), list("latent-class EM", P3),
                      list("MICE model (multinomial regression)", P4))) {
      sc <- score(meth[[2]], truth, w)
      rows[[length(rows) + 1]] <- data.table(item = it, categories = Lj, scheme = scheme, method = meth[[1]],
                                             masked = sum(w), t(sc))
    }
  }
  say("%s done (MICE model fitted in %.0f s on %s births)", it, mice_sec, format(sum(nt[tr]), big.mark = ","))
}
res <- rbindlist(rows)
res[, `brier vs mode (% better)` := round(100 * (1 - brier / brier[method == "overall distribution (mode)"]), 1), by = .(item, scheme)]
fwrite(res, file.path(root, "results", "08_masking.csv"))
show <- res[, .(item, scheme, method, masked = format(masked, big.mark = ","), accuracy = round(accuracy, 3),
                brier = round(brier, 4), logloss = round(logloss, 4), `TV distance` = round(tv_distance, 4),
                `Brier better than mode %` = `brier vs mode (% better)`)]
say("Masking validation (lower Brier / log loss / TV distance = better; TV distance = how far the predicted distribution\nof the hidden values is from their true distribution):\n%s",
    paste(capture.output(print(show, row.names = FALSE)), collapse = "\n"))
writeLines(out, file.path(root, "results", "08_masking.txt"))
