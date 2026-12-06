#!/usr/bin/env Rscript
# Summarise the simulation: bias, empirical SD, mean SE, RMSE, 95% coverage, each with a Monte Carlo standard error.
suppressPackageStartupMessages(library(data.table))
root <- Sys.getenv("NATEM", normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..")))
r <- rbindlist(lapply(list.files(file.path(root, "results", "sim"), pattern = "^sim_task.*csv$", full.names = TRUE), fread))
s <- r[, {
  e <- rd - true_rd; cov <- abs(e) <= 1.96 * se_rd; n <- .N
  .(reps = n, `bias x1000` = 1000 * mean(e), `MC se bias x1000` = 1000 * sd(e) / sqrt(n),
    `emp SD x1000` = 1000 * sd(rd), `mean SE x1000` = 1000 * mean(se_rd), `RMSE x1000` = 1000 * sqrt(mean(e^2)),
    coverage = mean(cov), `MC se coverage` = sqrt(mean(cov) * (1 - mean(cov)) / n),
    `RR bias` = mean(exp(lrr)) - exp(true_lrr[1]), `births used` = round(mean(n_used)), `missing share` = mean(miss_share), `K (BIC)` = mean(K_bic))
}, by = .(mech, mult, method)][order(mech, mult, method)]
fwrite(s, file.path(root, "results", "07_sim_summary.csv"))
txt <- c(sprintf("Simulation study: true risk difference %.5f (risk ratio %.4f); replicates per scenario: %d",
                 r$true_rd[1], exp(r$true_lrr[1]), max(s$reps)), capture.output(print(s[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)], row.names = FALSE)))
if (all(c("em_sec", "mice_sec") %in% names(r))) {
  tm <- unique(r[, .(task, rep, mech, mult, em_sec, mice_sec)])
  txt <- c(txt, sprintf("time per replicate (mean): latent-class EM fit + imputations for both delta values %.0f s; MICE %.0f s (ratio %.1f)",
                        mean(tm$em_sec), mean(tm$mice_sec), mean(tm$mice_sec) / mean(tm$em_sec))) }
writeLines(txt, file.path(root, "results", "07_sim_summary.txt")); cat(txt, sep = "\n")
