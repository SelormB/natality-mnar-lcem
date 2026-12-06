#!/usr/bin/env Rscript
# Step 3: multiple imputation from the latent-class model (MAR and MNAR-tilted), then the causal effect of
# quitting smoking by the first trimester on preterm (<37 wk) and very preterm (<32 wk) birth.
#   population: singleton births to women who smoked in the 3 months before pregnancy (cig0 = 1-9 or 10+/day)
#   exposure:   quit by the first trimester (cig1 = none) vs continued
#   estimator:  cross-fitted AIPW with random-forest nuisance models, on each imputed dataset; Rubin's rules
#   compared:   complete-case analysis; MAR imputation (delta = 0); MNAR tilts over a grid of delta
#   imputation: latent-class model fitted separately within each gestation level (congenial with the outcome);
#               smoking before pregnancy and in the first trimester imputed jointly as one item
#   MNAR tilt:  odds of leaving an item blank rise by exp(delta) per step toward heavier smoking, higher BMI, later care
#               or the opposite (delta < 0); father's items and the others stay MAR
# Outputs: results/04_causal_<tag>.csv/.txt (one per delta when run as a Slurm array; combined by 05_combine.R)
suppressPackageStartupMessages(library(data.table))
root <- Sys.getenv("NATEM", normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..")))
source(file.path(root, "R", "lcem.R")); source(file.path(root, "R", "causal.R"))
threads <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))
M <- as.integer(Sys.getenv("NAT_M", "10")); trees <- as.integer(Sys.getenv("NAT_TREES", "300"))
deltas <- as.numeric(strsplit(Sys.getenv("NAT_DELTAS", "-1,-0.5,0,0.5,1,2"), ",")[[1]])
out <- character(); say <- function(...) { s <- sprintf(...); message(format(Sys.time(), "%H:%M:%S "), s); out <<- c(out, s) }

pt <- readRDS(file.path(root, "data", "derived", "lc_patterns.rds")); L <- pt$L
lf <- readRDS(file.path(root, "data", "derived", "lc_fit.rds")); sfits <- lf$fits
vars <- names(L); gi <- which(vars == "gest")
# keep patterns that can belong to the smoking population: smoked before pregnancy (smk 4-9), or smoking unknown (0)
pat <- pt$pat[smk == 0L | smk >= 4L]
say("patterns kept (pre-pregnancy smokers or smoking unknown): %s, births %s", format(nrow(pat), big.mark = ","),
    format(sum(pat$N), big.mark = ","))
Z <- as.matrix(pat[, vars, with = FALSE]); n <- pat$N
X <- c(setdiff(vars, c("smk", "gest")), "heavy")                       # confounders (incl. heavy smoking before pregnancy)

prep <- function(dt) {                                                  # completed patterns -> analysis rows
  d <- dt[smk >= 4L & gest > 0]                                         # smoked before pregnancy
  d[, `:=`(A = as.integer(smk %in% c(4L, 7L)),                         # none in the first trimester = quit
           heavy = as.integer(smk >= 7L), Y = as.integer(gest <= 2), Yv = as.integer(gest == 1))]
  d
}
run <- function(d, label) {
  r1 <- aipw(d, X, "A", "Y", trees = trees, threads = threads); r2 <- aipw(d, X, "A", "Yv", trees = trees, threads = threads)
  list(label = label, pre = r1, vpre = r2)
}

# scores used by the tilt: higher = heavier smoking / higher BMI / later care
scores <- lapply(L, function(l) rep(0, l))
scores$smk <- sapply(1:9, function(c) ((c - 1) %/% 3) + ((c - 1) %% 3))   # levels before + during (0-4): heavier = higher
scores$bmi <- c(0, 0, 1, 2); scores$precare <- c(0, 1, 2)
tilt <- function(dl) { v <- setNames(rep(0, length(L)), vars); v[c("smk", "bmi", "precare")] <- dl; v }

res <- list()
tag <- Sys.getenv("NAT_TAG", "all")
if (Sys.getenv("NAT_CC", "1") == "1") {
# complete-case: patterns with every analysis item observed
cc <- pat[Reduce(`&`, lapply(vars, function(v) get(v) > 0))]
setnames(cc, "N", "n")
say("complete-case births in smoking population: %s", format(sum(prep(cc)$n), big.mark = ","))
cc_r <- run(prep(cc), "complete case")
res[[length(res) + 1]] <- data.table(method = "complete case", delta = NA, outcome = c("preterm", "very preterm"),
  rd = c(cc_r$pre$rd, cc_r$vpre$rd), se_rd = sqrt(c(cc_r$pre$var_rd, cc_r$vpre$var_rd)),
  rr = exp(c(cc_r$pre$lrr, cc_r$vpre$lrr)), se_lrr = sqrt(c(cc_r$pre$var_lrr, cc_r$vpre$var_lrr)), fmi = 0,
  risk_quit = c(cc_r$pre$risk1, cc_r$vpre$risk1), risk_cont = c(cc_r$pre$risk0, cc_r$vpre$risk0), births = cc_r$pre$N)
}

for (dl in deltas) {
  est <- list()
  for (m in seq_len(M)) {
    set.seed(100 + 1000 * m)
    imp <- lc_impute_strat(Z, n, sfits, gi, scores, delta = tilt(dl), seed = 100 + m, boot = TRUE, L = L)  # per-level bootstrap refit
    setnames(imp, names(imp)[seq_along(vars)], vars)
    est[[m]] <- run(prep(imp), sprintf("delta %g imp %d", dl, m))
  }
  for (o in c("pre", "vpre")) {
    rd <- rubin1(sapply(est, function(e) e[[o]]$rd), sapply(est, function(e) e[[o]]$var_rd))
    lr <- rubin1(sapply(est, function(e) e[[o]]$lrr), sapply(est, function(e) e[[o]]$var_lrr))
    res[[length(res) + 1]] <- data.table(method = if (dl == 0) "EM imputation (MAR)" else "EM imputation (MNAR tilt)",
      delta = dl, outcome = if (o == "pre") "preterm" else "very preterm", rd = rd$est, se_rd = rd$se,
      rr = exp(lr$est), se_lrr = lr$se, fmi = rd$fmi,
      risk_quit = mean(sapply(est, function(e) e[[o]]$risk1)), risk_cont = mean(sapply(est, function(e) e[[o]]$risk0)),
      births = mean(sapply(est, function(e) e[[o]]$N)))
  }
  say("delta = %g done (%d imputations)", dl, M)
}
tab <- rbindlist(res)
tab[, `:=`(rd_lo = rd - 1.96 * se_rd, rd_hi = rd + 1.96 * se_rd, rr_lo = exp(log(rr) - 1.96 * se_lrr),
           rr_hi = exp(log(rr) + 1.96 * se_lrr), evalue = evalue(rr))]
fwrite(tab, file.path(root, "results", sprintf("04_causal_%s.csv", tag)))
show <- tab[, .(method, delta, outcome, births = format(round(births), big.mark = ","),
                `risk quit` = round(risk_quit, 4), `risk continued` = round(risk_cont, 4),
                `RD (95% CI)` = sprintf("%.4f (%.4f, %.4f)", rd, rd_lo, rd_hi),
                `RR (95% CI)` = sprintf("%.3f (%.3f, %.3f)", rr, rr_lo, rr_hi), `E-value` = round(evalue, 2), FMI = round(fmi, 3))]
say("Effect of quitting smoking by the first trimester (vs continuing) among pre-pregnancy smokers:\n%s",
    paste(capture.output(print(show, row.names = FALSE)), collapse = "\n"))
writeLines(out, file.path(root, "results", sprintf("04_causal_%s.txt", tag)))
