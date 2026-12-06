#!/usr/bin/env Rscript
# Simulation study (fully synthetic: no real data are used).
# Data-generating process, per replicate (N births):
#   hidden class s ~ Mult(1, w), w = (0.5, 0.3, 0.2)
#   items given s (conditionally independent, categorical): age(6), race(4), educ(4), parity(3), bmi(4), precare(3),
#     payer(3), prior preterm(2), smoking before pregnancy cig0(3: none / 1-9 / 10+)
#   among smokers, quitting A ~ logistic(education, heavy smoking, payer, late care)
#   preterm Y ~ logistic(payer, education, bmi, precare, prior preterm, heavy smoking) + beta_A * A, beta_A = -0.35 (log odds)
#   cig1 = none if quit, else cig0 ; gest category: very preterm (15% of preterm), preterm, term
# True effect = population average risk difference / risk ratio among smokers (computed once on 5 million draws).
# Missingness on educ, bmi, precare, cig0, cig1 (rate multiplier 1 = real birth-certificate rates; 10 = heavy):
#   MCAR    constant rate
#   MAR     depends on observed payer and on the outcome (as in the real profile: missing more often if preterm)
#   MNAR-cov      depends on the item's own value (heavier smoking, higher BMI, later care, lower education more often
#                 missing), selection odds ratio exp(delta_true) per category step, delta_true = 1 (covariate-only)
#   MNAR-smoking  smoking items missing more often for heavier/continuing smokers (exp(delta_true) per step) AND after a
#                 preterm birth; other items MAR. Biases complete case and MAR imputation; the true-delta EM should not be.
# Confounding of quitting and preterm birth runs only through recorded items, so the full-data estimate is unbiased.
# Methods: full data before missingness (oracle); complete case; latent-class EM imputation with delta = 0 (MAR);
#          latent-class EM imputation with the true delta (MNAR-EM). The latent-class model is fitted separately within
#          each outcome level (congenial with the outcome analysis); K chosen by BIC in {2, 3, 4} per level; M imputations;
#          MICE (chained equations, polytomous regression for each incomplete item, all other items and the outcome as
#          predictors; MAR), the standard comparator. All methods are applied to the same simulated data sets.
# Estimator: AIPW with logistic nuisance models; Rubin's rules across imputations.
# Usage: Rscript sim/06_simulation.R <task id> <replicates per task>   (Slurm array: one task per block of replicates)
suppressPackageStartupMessages({ library(data.table); library(mice) })
root <- Sys.getenv("NATEM", normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..")))
source(file.path(root, "R", "lcem.R")); source(file.path(root, "R", "causal.R"))
# helper functions (fold split, EM starts, imputation) call set.seed() inside; run them without disturbing the simulation's
# own random stream, so each replicate's data, missingness and imputation seeds come from that replicate's seed alone
keep_rng <- function(expr) { s <- get(".Random.seed", envir = globalenv()); on.exit(assign(".Random.seed", s, envir = globalenv())); expr }
MICE_IT <- as.integer(Sys.getenv("SIM_MICE_IT", "5"))
args <- commandArgs(TRUE); task <- if (length(args)) as.integer(args[1]) else 0L; R <- if (length(args) > 1) as.integer(args[2]) else 2L
N <- as.numeric(Sys.getenv("SIM_N", "200000")); M <- as.integer(Sys.getenv("SIM_M", "5"))
scen <- CJ(mech = c("MCAR", "MAR", "MNAR-cov", "MNAR-smoking"), mult = as.numeric(strsplit(Sys.getenv("SIM_MULT", "1,10"), ",")[[1]]))
scen <- scen[mech %in% strsplit(Sys.getenv("SIM_MECH", "MCAR,MAR,MNAR-cov,MNAR-smoking"), ",")[[1]]]
L <- c(age = 6, race = 4, educ = 4, parity = 3, bmi = 4, precare = 3, payer = 3, ppterm = 2, smk = 5, gest = 3)
beta_A <- -0.35; delta_true <- 1
base_rate <- c(educ = .015, bmi = .023, precare = .022, smk = .005)   # real profile rates (smoking section missing as a whole)
score <- list(educ = c(3, 2, 1, 0), bmi = c(0, 0, 1, 2), precare = c(0, 1, 2), smk = c(0, 0, 1, 1, 2))   # smk: none, light-quit, light-cont, heavy-quit, heavy-cont

set.seed(100)
mk <- function(l, conc) lapply(1:3, function(k) { x <- rgamma(l, conc[k]); x / sum(x) })   # fixed true tables
TH <- list(age = mk(6, c(3, 2, 1.5)), race = mk(4, c(2, 2, 2)), educ = list(c(.05, .2, .35, .4), c(.15, .35, .3, .2), c(.3, .4, .2, .1)),
           parity = mk(3, c(2, 2, 2)), bmi = list(c(.04, .5, .26, .2), c(.03, .4, .28, .29), c(.03, .3, .27, .4)),
           precare = list(c(.85, .12, .03), c(.75, .18, .07), c(.6, .25, .15)), payer = list(c(.25, .7, .05), c(.45, .5, .05), c(.65, .25, .1)),
           ppterm = list(c(.98, .02), c(.97, .03), c(.95, .05)), cig0 = list(c(.95, .03, .02), c(.88, .07, .05), c(.75, .12, .13)))
W <- c(.5, .3, .2)

gen <- function(n) {
  s <- sample(3, n, TRUE, W)
  d <- as.data.table(lapply(TH, function(th) { u <- runif(n); cp <- t(apply(do.call(cbind, th), 2, cumsum)); 1L + rowSums(u > cp[s, , drop = FALSE]) }))
  smk <- d$cig0 >= 2
  lq <- -0.4 + 0.5 * (d$educ >= 3) - 0.6 * (d$cig0 == 3) - 0.3 * (d$payer == 1) - 0.3 * (d$precare == 3)
  A <- as.integer(smk & runif(n) < plogis(lq))
  base <- -2.3 + 0.4 * (d$payer == 1) + 0.25 * (d$educ == 1) + 0.3 * (d$bmi == 4) + 0.35 * (d$precare == 3) + 0.6 * (d$ppterm == 2) + 0.2 * (d$cig0 == 3)
  p1 <- plogis(base + beta_A); p0 <- plogis(base)
  py <- ifelse(A == 1, p1, p0); u <- runif(n)
  # one combined smoking item: 1 none, 2 light (1-9/day) quit, 3 light continued, 4 heavy (10+) quit, 5 heavy continued
  d[, smk := fifelse(cig0 == 1L, 1L, fifelse(cig0 == 2L, fifelse(A == 1L, 2L, 3L), fifelse(A == 1L, 4L, 5L)))]
  d[, gest := fifelse(u < 0.15 * py, 1L, fifelse(u < py, 2L, 3L))]
  d[, cig0 := NULL]
  list(d = d, smk = smk, p1 = p1, p0 = p0)
}
tr <- gen(5e6); TRUE_RD <- mean(tr$p1[tr$smk] - tr$p0[tr$smk]); TRUE_LRR <- log(mean(tr$p1[tr$smk]) / mean(tr$p0[tr$smk])); rm(tr)
cat(sprintf("true effect among smokers: RD %.5f, RR %.4f\n", TRUE_RD, exp(TRUE_LRR)))

# true MNAR tilt by scenario (used by the "EM, MNAR (true delta)" method); 0 elsewhere
true_delta <- function(mech) { v <- setNames(rep(0, length(base_rate)), names(base_rate))
  if (mech == "MNAR-cov") v[] <- delta_true
  if (mech == "MNAR-smoking") v["smk"] <- delta_true
  v }
impose <- function(d, mech, mult) {
  Z <- copy(d); pre <- as.numeric(d$gest <= 2)
  for (j in names(base_rate)) {
    r0 <- min(base_rate[[j]] * mult, 0.4); g <- score[[j]][d[[j]]]
    p <- switch(mech,
      MCAR = rep(r0, nrow(d)),
      MAR  = plogis(qlogis(r0) - 0.3 + 0.6 * (d$payer == 1) + 0.5 * pre),
      `MNAR-cov` = plogis(qlogis(r0) - delta_true * mean(g) + delta_true * g),
      # smoking item: logistic selection on its own value (odds ratio exp(delta) per score step = the tilt) and on preterm birth;
      # other items MAR as above. Continuing smokers with a preterm baby leave smoking blank most often.
      `MNAR-smoking` = if (j == "smk") plogis(qlogis(r0) + delta_true * (g - mean(g)) + 0.7 * (pre - mean(pre)))
                       else plogis(qlogis(r0) - 0.3 + 0.6 * (d$payer == 1) + 0.5 * pre))
    set(Z, i = which(runif(nrow(d)) < p), j = j, value = 0L)
  }
  Z
}
prep <- function(dt) { d <- dt[smk %in% 2:5 & gest > 0]
  d[, `:=`(A = as.integer(smk %in% c(2L, 4L)), Y = as.integer(gest <= 2), heavy = as.integer(smk >= 4))]; d }
X <- c("age", "race", "educ", "parity", "bmi", "precare", "payer", "ppterm", "heavy")
tilt <- function(dv) { v <- setNames(rep(0, length(L)), names(L)); v[names(dv)] <- dv; v }
scores <- lapply(L, function(l) rep(0, l)); for (j in names(score)) scores[[j]] <- score[[j]]

one_rep <- function(rep_id, mech, mult) {
  set.seed(100000 * task + 1000 * rep_id + 17 * match(mech, c("MCAR", "MAR", "MNAR-cov", "MNAR-smoking")) + mult)
  g <- gen(N); full <- g$d[, .N, by = names(L)]; setnames(full, "N", "n")
  out <- list(); add <- function(m, r, fmi = 0) out[[length(out) + 1]] <<- data.table(method = m, rd = r$rd, se_rd = sqrt(r$var_rd), lrr = r$lrr, se_lrr = sqrt(r$var_lrr), fmi = fmi, n_used = r$N)
  add("full data (oracle)", keep_rng(aipw_glm(prep(full), X)))
  Z <- impose(g$d, mech, mult); pat <- Z[, .N, by = names(L)]
  cc <- pat[Reduce(`&`, lapply(names(L), function(v) get(v) > 0))]; setnames(cc, "N", "n")
  add("complete case", keep_rng(aipw_glm(prep(cc), X)))
  Zm <- as.matrix(pat[, names(L), with = FALSE]); nn <- pat$N; t_em <- Sys.time()
  sfits <- keep_rng(lc_fit_strat(Zm, nn, L, which(names(L) == "gest"), Ks = as.integer(strsplit(Sys.getenv("SIM_KS", "2,3,4"), ",")[[1]])))   # one latent-class model per outcome level
  fit <- list(K = mean(sapply(sfits, `[[`, "K")))
  for (dl_case in 1:2) {
    dv <- if (dl_case == 1) true_delta("MCAR") else true_delta(mech); dl <- dl_case - 1
    est <- lapply(seq_len(M), function(m) {
      sd1 <- sample.int(1e9, 1); imp <- keep_rng(lc_impute_strat(Zm, nn, sfits, which(names(L) == "gest"), scores, delta = tilt(dv), seed = sd1, L = L))
      setnames(imp, names(imp)[seq_along(L)], names(L))
      keep_rng(aipw_glm(prep(imp), X))
    })
    rd <- rubin1(sapply(est, `[[`, "rd"), sapply(est, `[[`, "var_rd")); lr <- rubin1(sapply(est, `[[`, "lrr"), sapply(est, `[[`, "var_lrr"))
    out[[length(out) + 1]] <- data.table(method = if (dl == 0) "EM, MAR (delta = 0)" else "EM, MNAR (true delta)", rd = rd$est, se_rd = rd$se,
                                         lrr = lr$est, se_lrr = lr$se, fmi = rd$fmi, n_used = est[[1]]$N)
  }
  em_sec <- as.numeric(difftime(Sys.time(), t_em, units = "secs"))
  # MICE: polytomous regression imputation of each incomplete item from all other items and the outcome (MAR)
  t1 <- Sys.time()
  df <- as.data.frame(lapply(Z[, names(L), with = FALSE], function(v) { v[v == 0L] <- NA_integer_; factor(v) }))
  meth <- ifelse(colSums(is.na(df)) > 0, "polyreg", "")
  sd2 <- sample.int(1e9, 1); mi <- keep_rng(mice(df, m = M, method = meth, maxit = MICE_IT, printFlag = FALSE, seed = sd2))
  est <- lapply(seq_len(M), function(m) { cm <- as.data.table(lapply(complete(mi, m), function(v) as.integer(as.character(v))))
    cm <- cm[, .(n = .N), by = names(L)]; keep_rng(aipw_glm(prep(cm), X)) })
  rd <- rubin1(sapply(est, `[[`, "rd"), sapply(est, `[[`, "var_rd")); lr <- rubin1(sapply(est, `[[`, "lrr"), sapply(est, `[[`, "var_lrr"))
  out[[length(out) + 1]] <- data.table(method = "MICE (MAR)", rd = rd$est, se_rd = rd$se, lrr = lr$est, se_lrr = lr$se, fmi = rd$fmi, n_used = est[[1]]$N)
  mice_sec <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
  rbindlist(out)[, `:=`(rep = rep_id, mech = mech, mult = mult, K_bic = fit$K, miss_share = mean(Reduce(`|`, lapply(names(base_rate), function(v) Z[[v]] == 0))), em_sec = em_sec, mice_sec = mice_sec)]
}
res <- rbindlist(lapply(seq_len(R), function(r) rbindlist(lapply(seq_len(nrow(scen)), function(i) {
  t0 <- Sys.time(); x <- one_rep(r, scen$mech[i], scen$mult[i])
  message(sprintf("task %d rep %d %s x%g done in %.0fs", task, r, scen$mech[i], scen$mult[i], as.numeric(difftime(Sys.time(), t0, units = "secs")))); x }))))
res[, `:=`(true_rd = TRUE_RD, true_lrr = TRUE_LRR, task = task)]
dir.create(file.path(root, "results", "sim"), showWarnings = FALSE, recursive = TRUE)
fwrite(res, file.path(root, "results", "sim", sprintf("sim_task%03d.csv", task)))
