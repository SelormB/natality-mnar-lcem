#!/usr/bin/env Rscript
# Step 7: knowledge distillation and class imbalance - a short, readable early-pregnancy score for very preterm birth
# (<32 weeks, about 1-2% of singleton births) that works when birth-certificate items are missing.
#
# Design (temporal validation):  teacher trained 2016-2022, calibrated on 2023; students trained 2016-2023;
#                                every model tested on 2024-2025, overall and on births with at least one missing item.
# Predictors (known early in pregnancy): mother's age, race/ethnicity, education, marital status, father's age and
#   education, prior births, month prenatal care began, WIC, smoking before / in the first trimester, BMI, payer,
#   pre-existing diabetes and hypertension, previous preterm birth, infertility treatment. A missing item is its own
#   category ("not reported"), so every score can be used on records with gaps, as they arrive.
# Teacher: random-forest probability model (ranger, case weights = counts of identical records; trained on a random
#   25% of 2016-2022 births for memory), isotonic calibration on 2023.
# Students: sparse logistic scores (lasso, at most MAX_TERMS terms) trained on
#   1. the 0/1 outcome (plain)             2. class weights (positives up-weighted to balance)
#   3. undersampling of term births (10%)  4. oversampling of very preterm births (x10 copies)
#   5. distillation: the teacher's calibrated probability (soft labels)
#   6. prior correction on the reweighted/resampled scores: intercept shifted so mean risk = training prevalence
# Measures (weighted by record counts): AUROC, AUPRC, Brier, calibration O/E and slope, recall in the top 5% of risk;
#   paired bootstrap (Poisson weights on records, B = 200) 95% intervals for differences vs the distilled score.
# Outputs: results/10_distill.csv, results/10_distill_diffs.csv, results/10_distill_score.csv, results/10_distill.txt
suppressPackageStartupMessages({ library(data.table); library(ranger); library(glmnet); library(Matrix) })
root <- Sys.getenv("NATEM", normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..")))
threads <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4")); set.seed(100)
MAX_TERMS <- as.integer(Sys.getenv("MAX_TERMS", "20")); TREES <- as.integer(Sys.getenv("KD_TREES", "300"))
out <- character(); say <- function(...) { s <- sprintf(...); message(format(Sys.time(), "%H:%M:%S "), s); out <<- c(out, s) }

# ---------------------------------------------------------------- data (same recoding as the latent-class step)
files <- sort(list.files(file.path(root, "data", "derived"), pattern = "^nat_\\d{4}\\.rds$", full.names = TRUE))
cut0 <- function(x, br) { r <- as.integer(cut(x, br, right = FALSE)); r[is.na(r)] <- 0L; r }
yn <- function(x) fcase(x == "Y", 2L, x == "N", 1L, default = 0L)
d <- rbindlist(lapply(files, function(f) readRDS(f)[dplural == 1 & !is.na(oegest), .(year, mager, mracehisp, meduc, dmar, fagecomb,
       feduc, priorlive, precare, wic, cig_0, cig_1, bmi, pay_rec, rf_pdiab, rf_phype, rf_ppterm, rf_inftr, oegest)]))
X <- d[, .(
  age = cut0(mager, c(0, 20, 25, 30, 35, 40, 99)), race = fifelse(is.na(mracehisp), 0L, as.integer(pmin(mracehisp, 7))),
  meduc = cut0(meduc, c(1, 3, 4, 6, 9)), married = fcase(dmar == 1, 2L, dmar == 2, 1L, default = 0L),
  fage = cut0(fagecomb, c(0, 25, 35, 99)), feduc = cut0(feduc, c(1, 3, 4, 6, 9)), parity = cut0(priorlive, c(0, 1, 2, 99)),
  precare = fcase(is.na(precare), 0L, precare == 0 | precare >= 7, 3L, precare >= 4, 2L, default = 1L), wic = yn(wic),
  smk = { a <- cut0(cig_0, c(0, 1, 10, 99)); b <- cut0(cig_1, c(0, 1, 10, 99)); fifelse(a == 0L | b == 0L, 0L, (a - 1L) * 3L + b) },
  bmi = cut0(bmi, c(0, 18.5, 25, 30, 99)), payer = fifelse(is.na(pay_rec), 0L, as.integer(pmin(pay_rec, 4))),
  pdiab = yn(rf_pdiab), phype = yn(rf_phype), ppterm = yn(rf_ppterm), inftr = yn(rf_inftr))]
feat <- copy(names(X))                                                   # copy: names() is by reference in data.table
X[, `:=`(year = d$year, y = as.integer(d$oegest < 32))]; rm(d); invisible(gc())
X[, anymiss := as.integer(Reduce(`|`, lapply(feat, function(v) get(v) == 0L)))]
P <- X[, .(n = .N), by = c(feat, "year", "y", "anymiss")]                       # compress identical records
rm(X); invisible(gc())
P[, set := fifelse(year <= 2022, "teach", fifelse(year == 2023, "calib", "test"))]
say("singleton births: %s (%s unique rows); very preterm %.2f%%; test years 2024-2025: %s births, %.1f%% with a missing item",
    format(sum(P$n), big.mark = ","), format(nrow(P), big.mark = ","), 100 * P[, sum(n * y) / sum(n)],
    format(P[set == "test", sum(n)], big.mark = ","), 100 * P[set == "test", sum(n * anymiss) / sum(n)])
for (v in feat) set(P, j = v, value = factor(P[[v]]))
feat <- feat[sapply(feat, function(v) nlevels(P[[v]]) > 1)]                  # drop items with a single category
MM <- sparse.model.matrix(as.formula(paste("~", paste(feat, collapse = " + "))), P)[, -1]   # one-hot, missing = its own level

# ---------------------------------------------------------------- teacher: random forest + isotonic calibration
tr <- P$set == "teach"; ca <- P$set == "calib"; te <- P$set == "test"; sd_ <- P$set != "test"
t0 <- Sys.time()
frac <- as.numeric(Sys.getenv("KD_TEACH_FRAC", "0.25"))                      # teacher trained on a random share of 2016-2022
nt_ <- rbinom(sum(tr), P$n[tr], frac); kk <- which(tr)[nt_ > 0]
say("teacher trained on %s births (%.0f%% of 2016-2022), %d trees", format(sum(nt_), big.mark = ","), 100 * frac, TREES)
rf <- ranger(x = as.data.frame(P[kk, ..feat]), y = factor(P$y[kk]), case.weights = nt_[nt_ > 0], probability = TRUE,
             num.trees = TREES, min.node.size = 200, sample.fraction = 0.5, num.threads = threads, seed = 100)
rawp <- function(rows) predict(rf, as.data.frame(P[rows, ..feat]), num.threads = threads)$predictions[, "1"]
pc <- rawp(ca)
iso <- isoreg(rep(pc, P$n[ca]), rep(P$y[ca], P$n[ca]))                        # weighted via expansion of counts
cal <- function(p) { f <- as.stepfun(iso); pmin(pmax(f(p), 1e-5), 1 - 1e-5) }
say("teacher trained in %.0f min", as.numeric(difftime(Sys.time(), t0, units = "mins")))
teach_test <- cal(rawp(te)); soft <- cal(rawp(sd_))                          # calibrated teacher probabilities

# ---------------------------------------------------------------- students: sparse logistic scores
fit_student <- function(y, w, soft = NULL) {
  ytrain <- if (is.null(soft)) cbind(1 - y, y) * w else cbind(1 - soft, soft) * w      # glmnet: counts per class
  g <- glmnet(MM[sd_, ], ytrain, family = "binomial", alpha = 1, dfmax = MAX_TERMS + 5, nlambda = 60)
  k <- max(which(g$df <= MAX_TERMS)); list(fit = g, lambda = g$lambda[k], terms = g$df[k])
}
ytr <- P$y[sd_]; ntr <- P$n[sd_]; prev <- sum(ytr * ntr) / sum(ntr)
pos_w <- (1 - prev) / prev
und <- ifelse(ytr == 1, ntr, rbinom(length(ntr), ntr, 0.10))                  # keep 10% of term births
students <- list(
  `plain (0/1 outcome)`        = fit_student(ytr, ntr),
  `class weights`              = fit_student(ytr, ntr * ifelse(ytr == 1, pos_w, 1)),
  `oversampling (x10 cases)`   = fit_student(ytr, ntr * ifelse(ytr == 1, 10, 1)),
  `distilled (soft labels)`    = fit_student(NULL, ntr, soft))
students[["undersampling (10% of term)"]] <- local({                         # fitted on the kept rows only
  keep <- which(sd_)[und > 0]; yy <- cbind(1 - ytr[und > 0], ytr[und > 0]) * und[und > 0]
  g <- glmnet(MM[keep, ], yy, family = "binomial", alpha = 1, dfmax = MAX_TERMS + 5, nlambda = 60)
  k <- max(which(g$df <= MAX_TERMS)); list(fit = g, lambda = g$lambda[k], terms = g$df[k]) })
pred <- lapply(students, function(s) as.numeric(predict(s$fit, MM[te, ], s = s$lambda, type = "response")))
# prior correction (intercept shift so the mean training-set risk equals the true training prevalence): this undoes the
# prevalence distortion that class weights and resampling introduce; it changes calibration, not ranking (AUROC/AUPRC)
pc_shift <- function(s) { lp <- as.numeric(predict(s$fit, MM[sd_, ], s = s$lambda, type = "link"))
  uniroot(function(a) sum(ntr * plogis(lp + a)) / sum(ntr) - prev, c(-8, 8))$root }
shifts <- list()
for (m in c("class weights", "oversampling (x10 cases)", "undersampling (10% of term)")) {
  s <- students[[m]]; shifts[[m]] <- pc_shift(s)
  lp_te <- as.numeric(predict(s$fit, MM[te, ], s = s$lambda, type = "link"))
  pred[[paste0(m, " + prior corr.")]] <- plogis(lp_te + shifts[[m]]) }
pred <- pred[c("plain (0/1 outcome)", "distilled (soft labels)", "class weights", "class weights + prior corr.",
               "oversampling (x10 cases) + prior corr.", "undersampling (10% of term) + prior corr.")]
pred <- c(list(`teacher (random forest, calibrated)` = teach_test), pred)

# ---------------------------------------------------------------- evaluation (weighted by counts)
yt <- P$y[te]; nt <- P$n[te]; mt <- P$anymiss[te] == 1
wauc <- function(p, y, w) { o <- order(p); p <- p[o]; y <- y[o]; w <- w[o]
  wp <- w * y; wn <- w * (1 - y); g <- rleid(p)                                  # ties share ranks
  sp <- tapply(wp, g, sum); sn <- tapply(wn, g, sum); cn <- cumsum(sn) - sn
  sum(sp * (cn + sn / 2)) / (sum(wp) * sum(wn)) }
wap <- function(p, y, w) { o <- order(-p); y <- y[o]; w <- w[o]; tp <- cumsum(w * y); fp <- cumsum(w * (1 - y))
  prec <- ifelse(tp + fp > 0, tp / (tp + fp), 0); sum(diff(c(0, tp)) * prec) / sum(w * y) }
metrics <- function(p, y, w) {
  lp <- qlogis(pmin(pmax(p, 1e-6), 1 - 1e-6))
  slope <- suppressWarnings(coef(glm(y ~ lp, weights = w, family = quasibinomial()))[2])
  thr <- { o <- order(-p); cw <- cumsum(w[o]) / sum(w); p[o][which(cw >= 0.05)[1]] }
  c(AUROC = wauc(p, y, w), AUPRC = wap(p, y, w), Brier = sum(w * (p - y)^2) / sum(w),
    `O/E` = sum(w * y) / sum(w * p), `cal. slope` = unname(slope), `recall top 5%` = sum(w * y * (p >= thr)) / sum(w * y))
}
res <- rbindlist(lapply(names(pred), function(m) rbind(
  data.table(model = m, subset = "all test births", t(metrics(pred[[m]], yt, nt))),
  data.table(model = m, subset = "births with a missing item", t(metrics(pred[[m]][mt], yt[mt], nt[mt]))))))
res[, terms := sapply(model, function(m) { b <- sub(" \\+ prior corr\\.$", "", m); if (!is.null(students[[b]])) students[[b]]$terms else NA })]
fwrite(res, file.path(root, "results", "10_distill.csv"))

# paired bootstrap of differences vs the plain score (does distillation or an imbalance fix beat it?)
ref <- "plain (0/1 outcome)"; B <- as.integer(Sys.getenv("KD_B", "200"))
bt <- rbindlist(lapply(seq_len(B), function(b) { wb <- nt * rpois(length(nt), 1)
  rbindlist(lapply(setdiff(names(pred), ref), function(m) data.table(model = m, b = b,
    dAUROC = wauc(pred[[m]], yt, wb) - wauc(pred[[ref]], yt, wb), dAUPRC = wap(pred[[m]], yt, wb) - wap(pred[[ref]], yt, wb)))) }))
diffs <- bt[, .(`AUROC diff` = mean(dAUROC), AUROC_lo = quantile(dAUROC, .025), AUROC_hi = quantile(dAUROC, .975),
                `AUPRC diff` = mean(dAUPRC), AUPRC_lo = quantile(dAUPRC, .025), AUPRC_hi = quantile(dAUPRC, .975)), by = model]
fwrite(diffs, file.path(root, "results", "10_distill_diffs.csv"))

# the readable score itself
s <- students[["distilled (soft labels)"]]; cf <- as.matrix(coef(s$fit, s = s$lambda)); cf <- cf[cf[, 1] != 0, , drop = FALSE]
score <- data.table(term = rownames(cf), log_odds = round(cf[, 1], 3))
fwrite(score, file.path(root, "results", "10_distill_score.csv"))

say("training prevalence of very preterm birth: %.3f%%; distilled score uses %d terms", 100 * prev, s$terms)
say("test-year performance (2024-2025):\n%s", paste(capture.output(print(res[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 4) else x)], row.names = FALSE)), collapse = "\n"))
say("differences vs the plain score (paired bootstrap, %d replicates; positive = better than plain):\n%s", B,
    paste(capture.output(print(diffs[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 4) else x)], row.names = FALSE)), collapse = "\n"))
say("the distilled score (log-odds per term; categories not listed are the reference or were dropped by the lasso):\n%s",
    paste(capture.output(print(score, row.names = FALSE)), collapse = "\n"))
writeLines(out, file.path(root, "results", "10_distill.txt"))
