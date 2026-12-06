#!/usr/bin/env Rscript
# Step 2: latent-class EM on the birth-certificate items (singleton births 2016-2025).
#  a) recode items into categories (0 = missing) and compress 30+ million births into unique patterns with counts
#  b) within each gestation level, choose K by BIC on a subsample (several random starts per K)
#  c) fit the chosen K on all births of that level with SQUAREM; report convergence
#  (smoking before pregnancy and in the first trimester enter as one combined 9-category item)
#  d) compare plain EM, SQUAREM and direct BFGS optimisation on the subsample (K = 5)
# Outputs: data/derived/lc_patterns.rds, data/derived/lc_fit.rds, results/03_*.csv, results/03_lcem.txt
suppressPackageStartupMessages(library(data.table))
root <- Sys.getenv("NATEM", normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..")))
source(file.path(root, "R", "lcem.R"))
cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4")); set.seed(100)
out <- character(); say <- function(...) { s <- sprintf(...); message(format(Sys.time(), "%H:%M:%S "), s); out <<- c(out, s) }

files <- sort(list.files(file.path(root, "data", "derived"), pattern = "^nat_\\d{4}\\.rds$", full.names = TRUE))
d <- rbindlist(lapply(files, function(f) readRDS(f)[dplural == 1, .(year, mager, mracehisp, meduc, dmar, fagecomb, feduc, priorlive, precare, wic, cig_0, cig_1, bmi, pay_rec, rf_pdiab, rf_phype, rf_ppterm, rf_inftr, oegest)]), use.names = TRUE)
cut0 <- function(x, br) { r <- as.integer(cut(x, br, right = FALSE)); r[is.na(r)] <- 0L; r }
yn <- function(x) fcase(x == "Y", 2L, x == "N", 1L, default = 0L)
Zdt <- d[, .(
  age     = cut0(mager, c(0, 20, 25, 30, 35, 40, 99)),
  race    = fifelse(is.na(mracehisp), 0L, as.integer(pmin(mracehisp, 7))),
  meduc   = cut0(meduc, c(1, 3, 4, 6, 9)),                      # <HS, HS, some college/assoc, bachelor+
  married = fcase(dmar == 1, 2L, dmar == 2, 1L, default = 0L),
  fage    = cut0(fagecomb, c(0, 25, 35, 99)),
  feduc   = cut0(feduc, c(1, 3, 4, 6, 9)),
  parity  = cut0(priorlive, c(0, 1, 2, 99)),
  precare = fcase(is.na(precare), 0L, precare == 0 | precare >= 7, 3L, precare >= 4, 2L, default = 1L),
  wic     = yn(wic),
  smk     = { a <- cut0(cig_0, c(0, 1, 10, 99)); b <- cut0(cig_1, c(0, 1, 10, 99))      # before pregnancy x first trimester
              fifelse(a == 0L | b == 0L, 0L, (a - 1L) * 3L + b) },             # 9 combined categories, 0 = missing
  bmi     = cut0(bmi, c(0, 18.5, 25, 30, 99)),
  payer   = fifelse(is.na(pay_rec), 0L, as.integer(pmin(pay_rec, 4))),
  pdiab   = yn(rf_pdiab), phype = yn(rf_phype), ppterm = yn(rf_ppterm), inftr = yn(rf_inftr),
  gest    = cut0(oegest, c(0, 32, 37, 99)))]                      # outcome kept in the model (<32, 32-36, 37+)
L <- c(age = 6, race = 7, meduc = 4, married = 2, fage = 3, feduc = 4, parity = 3, precare = 3, wic = 2,
       smk = 9, bmi = 4, payer = 4, pdiab = 2, phype = 2, ppterm = 2, inftr = 2, gest = 3)
stopifnot(identical(names(L), names(Zdt)))
for (v in names(L)) stopifnot(all(Zdt[[v]] >= 0 & Zdt[[v]] <= L[[v]]))
miss <- sapply(Zdt, function(x) mean(x == 0)); say("singleton births: %s", format(nrow(Zdt), big.mark = ","))
say("missing share by item: %s", paste(sprintf("%s %.2f%%", names(miss), 100 * miss), collapse = ", "))
Zdt[, year := d$year]; rm(d); invisible(gc())
Zdt <- Zdt[gest > 0]                                                    # the model is stratified by gestation (0.08% unknown)

pat <- Zdt[, .N, by = names(L)]; say("unique patterns (all births): %s", format(nrow(pat), big.mark = ","))
saveRDS(list(pat = pat, L = L), file.path(root, "data", "derived", "lc_patterns.rds"))
nsub <- as.numeric(Sys.getenv("LC_SUB", "5e5"))
sub <- Zdt[sample(.N, min(.N, nsub)), .N, by = names(L)]
say("unique patterns (subsample of %s births): %s", format(nsub, big.mark = ","), format(nrow(sub), big.mark = ","))
Zs <- as.matrix(sub[, names(L), with = FALSE]); ns <- sub$N

# ---- b + c) one latent-class model per gestation level (very preterm, preterm, term): keeps every imputed value's full
#            association with the outcome. K chosen by BIC on a subsample of each level, then fitted on all its births.
Ks <- as.integer(strsplit(Sys.getenv("LC_KS", "8,12,16,20,25,30"), ",")[[1]])
gi <- which(names(L) == "gest"); fits <- list(); ktab <- list()
for (g in 1:3) {
  pg <- pat[gest == g]; Zg <- as.matrix(pg[, names(L), with = FALSE]); ng <- pg$N
  sg <- Zdt[gest == g][sample(.N, min(.N, nsub)), .N, by = names(L)]
  Zgs <- as.matrix(sg[, names(L), with = FALSE]); ngs <- sg$N
  sel <- lc_select(Zgs, ngs, L, Ks, starts = as.integer(Sys.getenv("LC_STARTS", "2")), cores = cores)
  tab <- rbindlist(lapply(sel, function(r) data.table(gest = g, K = r$K, loglik = r$ll, npar = r$npar, AIC = r$aic, BIC = r$bic,
                                                      loglik_spread_over_starts = r$spread)))
  Kb <- tab[which.min(BIC), K]; ktab[[g]] <- tab
  full <- lc_squarem(Zg, ng, L, Kb, start = sel[[which(Ks == Kb)]]$fit$par, maxit = 300)
  emchk <- lc_em(Zg, ng, L, Kb, start = full$par, maxit = 20)
  say("gestation level %d: %s births, %s patterns; BIC picks K = %d%s; full fit loglik %.1f in %d SQUAREM iterations (%.0fs); plain EM afterwards changes it by %.3g (monotone %s)",
      g, format(sum(ng), big.mark = ","), format(nrow(pg), big.mark = ","), Kb, if (Kb == max(Ks)) " (largest K tried)" else "",
      full$ll, full$iter, full$seconds, emchk$ll - full$ll, emchk$monotone)
  fits[[as.character(g)]] <- full
}
ktab <- rbindlist(ktab); fwrite(ktab, file.path(root, "results", "03_choose_K.csv"))
say("choice of K by gestation level (subsamples):\n%s", paste(capture.output(print(ktab)), collapse = "\n"))
saveRDS(list(fits = fits, L = L, strat = "gest"), file.path(root, "data", "derived", "lc_fit.rds"))
sub <- Zdt[sample(.N, min(.N, nsub)), .N, by = names(L)]                # pooled subsample for the method comparison
Zs <- as.matrix(sub[, names(L), with = FALSE]); ns <- sub$N

# ---- d) EM vs SQUAREM vs BFGS on the subsample, K = 5, same start
K5 <- 5; cmp <- rbindlist(lapply(1:2, function(s) {
  e <- lc_em(Zs, ns, L, K5, seed = 500 + s, maxit = 1000); q <- lc_squarem(Zs, ns, L, K5, seed = 500 + s, maxit = 1000)
  o <- lc_optim(Zs, ns, L, K5, seed = 500 + s, maxit = 1000)
  data.table(start = s, method = c("EM", "SQUAREM", "BFGS (optim)"), loglik = c(e$ll, q$ll, o$ll),
             iterations = c(e$iter, q$iter, o$iter), seconds = c(e$seconds, q$seconds, o$seconds),
             em_rate = c(e$rate, NA, NA))
}))
fwrite(cmp, file.path(root, "results", "03_em_vs_optim.csv"))
say("EM vs SQUAREM vs BFGS (K = 5, subsample):\n%s", paste(capture.output(print(cmp)), collapse = "\n"))
say("EM linear rate (largest fraction of missing information), median over starts: %.3f", median(cmp[method == "EM", em_rate]))
writeLines(out, file.path(root, "results", "03_lcem.txt"))
