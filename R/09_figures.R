#!/usr/bin/env Rscript
# Figures for the birth-record project, drawn from the saved result files (base R graphics, colour-blind-safe palette).
# Saved as PDF (vector) in figures/: the PDF device works on compute nodes without cairo or a display.
# Each figure is skipped (with a message) if its input file does not exist yet.
#   fig1_missingness.png      how often each item is missing, and the adjusted odds of preterm birth when it is missing
#   fig2_em_vs_optim.png      plain EM vs SQUAREM vs BFGS: time, iterations, and log-likelihood reached
#   fig3_choose_K.png         BIC by number of classes, per gestation level
#   fig4_simulation.png       simulation: bias (with Monte Carlo 95% intervals) and 95% CI coverage, by scenario and method
#   fig5_causal_delta.png     real data: effect of quitting smoking across the MNAR sensitivity parameter, vs complete case
#   fig6_masking.png          real-data masking validation: Brier score improvement over mode imputation, by item
#   fig7_distill.png          very preterm risk scores in test years 2024-2025: AUROC and observed/expected, all births vs births with a missing item
suppressPackageStartupMessages(library(data.table))
root <- Sys.getenv("NATEM", normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..")))
res <- file.path(root, "results"); fdir <- file.path(root, "figures"); dir.create(fdir, showWarnings = FALSE)
OI <- c(blue = "#0072B2", orange = "#E69F00", green = "#009E73", vermil = "#D55E00", purple = "#CC79A7",
        sky = "#56B4E9", yellow = "#F0E442", grey = "#666666")              # Okabe-Ito
open_png <- function(name, w = 9, h = 5.5) {      # PDF output: needs no cairo and no screen (compute nodes have neither)
  f <- file.path(fdir, sub("\\.png$", ".pdf", name))
  pdf(f, width = w, height = h, family = "Helvetica", useDingbats = FALSE)
  par(cex.axis = 0.85, cex.lab = 0.95, las = 1, mgp = c(2.4, 0.6, 0), tcl = -0.3)
  f
}
LAB <- c(feduc = "Father's education", fracehisp = "Father's race/ethnicity", fagecomb = "Father's age", bmi = "Pre-pregnancy BMI",
         previs = "Prenatal visits", precare = "Month care began", pwgt_r = "Pre-pregnancy weight", meduc = "Mother's education",
         wic = "WIC", mracehisp = "Mother's race/ethnicity", pay_rec = "Payer", m_ht_in = "Mother's height", cig_0 = "Smoking before",
         cig_1 = "Smoking, 1st trimester", cig_2 = "Smoking, 2nd trimester", tbo_rec = "Birth order", priorlive = "Prior live births",
         rf_pdiab = "Risk factors (diabetes etc.)", fage = "Father's age", payer = "Payer", smk = "Smoking (combined)", race = "Mother's race/ethnicity")
lab <- function(x) ifelse(x %in% names(LAB), LAB[x], x)
need <- function(f) { p <- file.path(res, f); if (!file.exists(p)) { message("skipped: ", f, " not found"); return(NULL) }; fread(p, check.names = FALSE) }
done <- function(f) { dev.off(); if (!file.exists(f) || file.size(f) < 1000) stop("figure not written: ", f); message("wrote ", f, " (", file.size(f), " bytes)") }

# ---------------------------------------------------------------- figure 1
mo <- need("02_missing_vs_outcome.csv"); adj <- need("02_missing_adjusted.csv")
if (!is.null(mo) && !is.null(adj)) {
  drop <- c("cig_3", "wtgain", "dmar", "dbwt", "oegest")           # structural or outcome-derived (see the profile)
  mo <- mo[!item %in% drop][order(missing_pct)]
  mo <- mo[!item %in% c("rf_gdiab", "rf_phype", "rf_ghype", "rf_ppterm", "rf_inftr", "cig_2")]   # same rate as listed siblings
  f <- open_png("fig1_missingness.png", 11, 5.8); layout(matrix(1:2, 1), widths = c(1.1, 1))
  par(mar = c(4, 12, 3, 1))
  barplot(mo$missing_pct, names.arg = lab(mo$item), horiz = TRUE, col = OI["blue"], border = NA, xlab = "Births with the item missing (%)",
          main = "A. How often each item is missing", cex.main = 1)
  abline(v = 0, col = "grey40")
  adj <- adj[order(odds_ratio)]
  par(mar = c(5, 10, 3, 2))
  y <- seq_len(nrow(adj))
  plot(adj$odds_ratio, y, xlim = c(0.9, max(adj$hi) * 1.05), yaxt = "n", pch = 19, col = OI["vermil"], log = "x",
       xlab = "Adjusted odds ratio of preterm birth\nwhen the item is missing (95% CI, log scale)", ylab = "",
       main = "B. Missingness is linked to preterm birth", cex.main = 1)
  segments(adj$lo, y, adj$hi, y, col = OI["vermil"], lwd = 2); axis(2, at = y, labels = lab(adj$item))
  abline(v = 1, lty = 2, col = "grey40")
  done(f)
}

# ---------------------------------------------------------------- figure 2
cmp <- need("03_em_vs_optim.csv")
if (!is.null(cmp)) {
  cmp[, gap := max(loglik) - loglik]
  agg <- cmp[, .(seconds = mean(seconds), iterations = mean(iterations), gap = mean(gap)), by = method]
  agg <- agg[match(c("EM", "SQUAREM", "BFGS (optim)"), method)]
  cols <- OI[c("blue", "green", "vermil")]
  f <- open_png("fig2_em_vs_optim.png", 11, 4.4); par(mfrow = c(1, 3), mar = c(4, 6, 3, 1), mgp = c(4, 0.6, 0))
  bp <- function(v, yl, main, fmt) { b <- barplot(v, names.arg = agg$method, col = cols, border = NA, ylim = c(0, max(v) * 1.15),
                                                  ylab = yl, main = main, cex.main = 1)
                                     text(b, v, fmt(v), pos = 3, cex = 0.85) }
  bp(agg$seconds, "Seconds (mean over starts)", "A. Time", function(v) sprintf("%.0f s", v))
  bp(agg$iterations, "Iterations (BFGS: function evaluations)", "B. Iterations", function(v) format(round(v), big.mark = ","))
  bp(agg$gap, "Log-likelihood below the best found", "C. Gap to the best optimum (0 = best)",
     function(v) ifelse(v < 1, sprintf("%.1f", v), format(round(v), big.mark = ",")))
  done(f)
}

# ---------------------------------------------------------------- figure 3
kt <- need("03_choose_K.csv")
if (!is.null(kt)) {
  f <- open_png("fig3_choose_K.png", 7, 4.8); par(mar = c(4, 5, 3, 1), xpd = FALSE)
  labs <- c(`1` = "very preterm (<32 wk)", `2` = "preterm (32-36 wk)", `3` = "term (37+ wk)")
  kt[, dBIC := (BIC - min(BIC)) / 1000, by = gest]
  plot(NA, xlim = range(kt$K), ylim = c(0, max(kt$dBIC)), xlab = "Number of latent classes K", ylab = "BIC minus its minimum (thousands)",
       main = "Choice of K by BIC, per gestation level", cex.main = 1)
  cc <- OI[c("vermil", "orange", "blue")]
  for (g in 1:3) { x <- kt[gest == g][order(K)]; lines(x$K, x$dBIC, col = cc[g], lwd = 2); points(x$K, x$dBIC, col = cc[g], pch = 19)
                   b <- x[which.min(BIC)]; points(b$K, 0, pch = 1, cex = 2, col = cc[g]) }
  legend("topright", legend = labs, col = cc, lwd = 2, pch = 19, bty = "n", cex = 0.8)
  done(f)
}

# ---------------------------------------------------------------- figure 4
sm <- need("07_sim_summary.csv")
if (!is.null(sm)) {
  setnames(sm, gsub(" ", "_", names(sm)))
  meth <- c("full data (oracle)", "complete case", "MICE (MAR)", "EM, MAR (delta = 0)", "EM, MNAR (true delta)")
  cols <- OI[c("grey", "vermil", "green", "orange", "blue")]
  keep <- meth %in% sm$method; meth <- meth[keep]; cols <- cols[keep]
  scen <- unique(sm[, .(mech, mult)])[order(mult, factor(mech, c("MCAR", "MAR", "MNAR-cov", "MNAR-smoking")))]
  scen[, lab := paste0(mech, "\n", mult, "x missing")]
  f <- open_png("fig4_simulation.png", 12, 7); par(mfrow = c(2, 1), mar = c(4.5, 5, 2.5, 13), xpd = FALSE)
  ns <- nrow(scen); nm <- length(meth); off <- seq(-0.3, 0.3, length.out = nm)
  for (panel in 1:2) {
    yl <- if (panel == 1) "Bias of risk difference (x1000)" else "Coverage of 95% CI"
    rng <- if (panel == 1) range(c(sm$bias_x1000 - 2 * sm$MC_se_bias_x1000, sm$bias_x1000 + 2 * sm$MC_se_bias_x1000, 0)) else c(0.3, 1)
    plot(NA, xlim = c(0.5, ns + 0.5), ylim = rng, xaxt = "n", xlab = "", ylab = yl,
         main = if (panel == 1) "A. Bias (true risk difference = -0.038; bars = Monte Carlo 95% interval)" else "B. Coverage of nominal 95% intervals", cex.main = 1)
    abline(h = if (panel == 1) 0 else 0.95, lty = 2, col = "grey40"); abline(v = seq(1.5, ns - 0.5), col = "grey90")
    axis(1, at = seq_len(ns), labels = scen$lab, padj = 0.5, cex.axis = 0.75)
    for (m in seq_len(nm)) {
      x <- sm[method == meth[m]][match(paste(scen$mech, scen$mult), paste(mech, mult))]
      xs <- seq_len(ns) + off[m]
      if (panel == 1) { segments(xs, x$bias_x1000 - 1.96 * x$MC_se_bias_x1000, xs, x$bias_x1000 + 1.96 * x$MC_se_bias_x1000, col = cols[m], lwd = 2)
                        points(xs, x$bias_x1000, pch = 19, col = cols[m]) }
      else { segments(xs, x$coverage - 1.96 * x$MC_se_coverage, xs, pmin(x$coverage + 1.96 * x$MC_se_coverage, 1), col = cols[m], lwd = 2)
             points(xs, x$coverage, pch = 19, col = cols[m]) }
    }
    par(xpd = TRUE); legend(par("usr")[2] + 0.02 * diff(par("usr")[1:2]), par("usr")[4], legend = meth, col = cols, pch = 19, lwd = 2, bty = "n", cex = 0.8); par(xpd = FALSE)
  }
  done(f)
}

# ---------------------------------------------------------------- figure 5
ca <- need("05_causal_all.csv")
if (!is.null(ca)) {
  f <- open_png("fig5_causal_delta.png", 10, 4.6); par(mfrow = c(1, 2), mar = c(4.5, 5, 3, 1))
  for (o in c("preterm", "very preterm")) {
    x <- ca[outcome == o & !is.na(delta)][order(delta)]; cc <- ca[outcome == o & is.na(delta)]
    yr <- range(c(x$rd_lo, x$rd_hi, cc$rd_lo, cc$rd_hi, 0)) * 100
    plot(x$delta, x$rd * 100, ylim = yr, pch = 19, col = OI["blue"], xlab = expression("MNAR sensitivity parameter " * delta * " (0 = MAR)"),
         ylab = "Risk difference, quit vs continued\n(percentage points; 95% CI)", main = paste0(toupper(substring(o, 1, 1)), substring(o, 2), " birth"), cex.main = 1)
    segments(x$delta, x$rd_lo * 100, x$delta, x$rd_hi * 100, col = OI["blue"], lwd = 2); lines(x$delta, x$rd * 100, col = OI["blue"])
    if (nrow(cc)) { rect(par("usr")[1], cc$rd_lo * 100, par("usr")[2], cc$rd_hi * 100, col = adjustcolor(OI["vermil"], 0.15), border = NA)
                    abline(h = cc$rd * 100, col = OI["vermil"], lwd = 2, lty = 2) }
    abline(h = 0, col = "grey40")
    legend("topright", c("EM imputation", "complete case (95% CI band)"), col = OI[c("blue", "vermil")], lty = c(1, 2), pch = c(19, NA), lwd = 2, bty = "n", cex = 0.8)
  }
  done(f)
}

# ---------------------------------------------------------------- figure 6
mk <- need("08_masking.csv")
if (!is.null(mk)) {
  setnames(mk, "brier vs mode (% better)", "impr")
  x <- mk[method != "overall distribution (mode)"]
  items <- x[method == "latent-class EM" & scheme == "realistic"][order(impr)]$item
  f <- open_png("fig6_masking.png", 11, 5.4); par(mfrow = c(1, 2), mar = c(5.5, 11, 3, 1))
  for (sch in c("random", "realistic")) {
    ms <- intersect(c("within gestation level", "MICE model (multinomial regression)", "latent-class EM"), unique(x$method))
    mcol <- OI[c(`within gestation level` = "orange", `MICE model (multinomial regression)` = "green", `latent-class EM` = "blue")[ms]]
    v <- sapply(items, function(i) sapply(ms, function(mm) x[item == i & scheme == sch & method == mm, impr]))
    barplot(v, beside = TRUE, horiz = TRUE, col = mcol, border = NA, names.arg = lab(items),
            xlim = c(min(0, v), max(v) * 1.35), xlab = "Brier score improvement\nover mode imputation (%)", main = paste0(if (sch == "random") "A. " else "B. ", sch, " masking"), cex.main = 1)
    abline(v = 0, col = "grey40")
    if (sch == "realistic") legend("bottomright", rev(sub("MICE model.*", "MICE (multinomial regression)", ms)), fill = rev(mcol), border = NA, bty = "n", cex = 0.8)
  }
  done(f)
}
# ---------------------------------------------------------------- figure 7
kd <- need("10_distill.csv")
if (!is.null(kd)) {
  mods <- unique(kd$model); y <- rev(seq_along(mods))
  f <- open_png("fig7_distill.png", 11, 4.8); layout(matrix(1:2, 1), widths = c(1.5, 1)); par(mar = c(4.5, 17, 3, 1))
  sub_col <- c(`all test births` = OI[["blue"]], `births with a missing item` = OI[["vermil"]]); off <- c(0.12, -0.12)
  plot(NA, xlim = range(kd$AUROC) + c(-0.005, 0.005), ylim = c(0.5, length(mods) + 0.5), yaxt = "n", ylab = "",
       xlab = "AUROC (test years 2024-2025)", main = "A. Discrimination", cex.main = 1)
  axis(2, at = y, labels = mods, cex.axis = 0.8)
  for (k in 1:2) { z <- kd[subset == names(sub_col)[k]]; points(z$AUROC, y[match(z$model, mods)] + off[k], pch = 19, col = sub_col[k]) }
  par(mar = c(4.5, 2, 3, 1))
  plot(NA, xlim = range(kd$`O/E`, 1), ylim = c(0.5, length(mods) + 0.5), yaxt = "n", ylab = "", log = "x",
       xlab = "Observed / expected cases (log scale; 1 = calibrated)", main = "B. Calibration", cex.main = 1)
  abline(v = 1, lty = 2, col = "grey40")
  legend("topleft", names(sub_col), col = sub_col, pch = 19, bty = "n", cex = 0.8)
  for (k in 1:2) { z <- kd[subset == names(sub_col)[k]]; points(z$`O/E`, y[match(z$model, mods)] + off[k], pch = 19, col = sub_col[k]) }
  done(f)
}
message("figures in ", fdir)
