#!/usr/bin/env Rscript
# Combine the per-delta causal results into one table, and find tipping points.
suppressPackageStartupMessages(library(data.table))
root <- Sys.getenv("NATEM", normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..")))
f <- list.files(file.path(root, "results"), pattern = "^04_causal_.*\\.csv$", full.names = TRUE)
tab <- unique(rbindlist(lapply(f, fread), fill = TRUE))[order(outcome, is.na(delta), delta)]
fwrite(tab, file.path(root, "results", "05_causal_all.csv"))
show <- tab[, .(outcome, method, delta, births = format(round(births), big.mark = ","),
                `risk quit` = round(risk_quit, 4), `risk continued` = round(risk_cont, 4),
                `RD (95% CI)` = sprintf("%.4f (%.4f, %.4f)", rd, rd_lo, rd_hi),
                `RR (95% CI)` = sprintf("%.3f (%.3f, %.3f)", rr, rr_lo, rr_hi), `E-value` = round(evalue, 2), FMI = round(fmi, 3))]
txt <- c("Effect of quitting smoking by the first trimester vs continuing, pre-pregnancy smokers, singleton births 2016-2025",
         capture.output(print(show, row.names = FALSE)))
for (o in unique(tab$outcome)) {
  x <- tab[outcome == o & !is.na(delta)]
  flip <- x[sign(rd_lo) != sign(rd_hi) | sign(rd) != sign(x[delta == 0, rd])]
  txt <- c(txt, sprintf("%s: %s", o, if (nrow(flip)) sprintf("conclusion changes at delta = %s", paste(flip$delta, collapse = ", "))
                                     else sprintf("conclusion holds across delta %g to %g", min(x$delta), max(x$delta))))
}
writeLines(txt, file.path(root, "results", "05_causal_summary.txt")); cat(txt, sep = "\n")
