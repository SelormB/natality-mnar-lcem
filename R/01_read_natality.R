#!/usr/bin/env Rscript
# Step 1a: read NCHS natality public-use files (2016-2025) into compact tables with unknown codes as NA.
# Only the needed columns are cut out in the shell before R sees them (records are 1,330 characters).
# Output: data/derived/nat_<year>.rds ; results/01_read_checks.csv
# NCHS data use: statistical analysis and reporting only; no attempt to identify anyone.
suppressPackageStartupMessages(library(data.table))
root <- Sys.getenv("NATEM", normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..")))
source(file.path(root, "R", "layout.R"))
args <- commandArgs(TRUE); years <- if (length(args)) as.integer(args) else 2016:2025

read_year <- function(y) {
  z <- list.files(file.path(root, "data", "raw"), pattern = sprintf("^[Nn]at%d[Uu][Ss]\\.zip$", y), full.names = TRUE)
  if (!length(z)) { message("missing file for ", y); return(NULL) }
  inner <- unzip(z, list = TRUE)$Name[1]; t0 <- Sys.time()
  L <- fread(cmd = sprintf("unzip -p '%s' '%s' | cut -c %s", z, inner, CUT_SPEC), sep = "\x01", header = FALSE,
             colClasses = "character", strip.white = FALSE, quote = "", showProgress = FALSE)[[1]]
  d <- as.data.table(setNames(lapply(seq_len(nrow(LAYOUT)), function(i)
    trimws(substr(L, LAYOUT$cstart[i], LAYOUT$cend[i]))), LAYOUT$field))
  n_raw <- length(L); rm(L); gc(verbose = FALSE)
  for (i in seq_len(nrow(LAYOUT))) {                       # unknown codes and blanks -> NA
    f <- LAYOUT$field[i]; codes <- strsplit(LAYOUT$na[i], "|", fixed = TRUE)[[1]]
    v <- d[[f]]; v[v == "" | v %in% codes] <- NA_character_; set(d, j = f, value = v)
  }
  num <- setdiff(names(d), c("wic", "cig_rec", "rf_pdiab", "rf_gdiab", "rf_phype", "rf_ghype", "rf_ppterm",
                             "rf_inftr", "ilive", "sex", "mar_imp", "mage_imp"))
  for (f in num) set(d, j = f, value = suppressWarnings(as.numeric(d[[f]])))
  chk <- data.table(year = y, records = n_raw, year_field_ok = mean(d$year == y, na.rm = TRUE),
                    singleton = mean(d$dplural == 1, na.rm = TRUE),
                    oegest_median = median(d$oegest, na.rm = TRUE), dbwt_median = median(d$dbwt, na.rm = TRUE),
                    preterm = mean(d$oegest < 37, na.rm = TRUE), seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  saveRDS(d, file.path(root, "data", "derived", sprintf("nat_%d.rds", y)), compress = "gzip")
  message(sprintf("%d: %s births, year field matches %.4f, median gestation %s wk, median weight %s g, preterm %.3f (%ds)",
                  y, format(n_raw, big.mark = ","), chk$year_field_ok, chk$oegest_median, chk$dbwt_median, chk$preterm, chk$seconds))
  chk
}
dir.create(file.path(root, "results"), showWarnings = FALSE)
chk <- rbindlist(lapply(years, read_year))
if (nrow(chk)) fwrite(chk, file.path(root, "results", "01_read_checks.csv"))
