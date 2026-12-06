#!/usr/bin/env Rscript
# Step 1b: how much of each birth-certificate item is missing, for whom, and whether missingness tracks the outcome.
# Outputs (results/): 02_missing_by_item_year.csv, 02_missing_by_group.csv, 02_missing_vs_outcome.csv,
#                     02_missing_patterns.csv, 02_missing_adjusted.csv, 02_missing_profile.txt
suppressPackageStartupMessages(library(data.table))
root <- Sys.getenv("NATEM", normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..")))
source(file.path(root, "R", "layout.R"))
set.seed(100)
files <- sort(list.files(file.path(root, "data", "derived"), pattern = "^nat_\\d{4}\\.rds$", full.names = TRUE))
d <- rbindlist(lapply(files, readRDS), use.names = TRUE)
out <- character(); say <- function(...) { s <- sprintf(...); message(s); out <<- c(out, s) }
say("births read: %s (%d-%d)", format(nrow(d), big.mark = ","), min(d$year), max(d$year))

# grouping variables (themselves may be missing -> their own "unknown" group)
d[, age_grp := cut(mager, c(0, 19, 24, 29, 34, 39, 99), labels = c("<20", "20-24", "25-29", "30-34", "35-39", "40+"))]
d[, race := fifelse(is.na(mracehisp), "unknown", c("NH White", "NH Black", "NH AIAN", "NH Asian", "NH NHOPI",
                                                    "NH multiple", "Hispanic")[pmin(mracehisp, 7)])]
d[, educ := fcase(is.na(meduc), "unknown", meduc <= 2, "< high school", meduc == 3, "high school",
                  meduc <= 5, "some college", default = "bachelor+")]
d[, payer := fcase(is.na(pay_rec), "unknown", pay_rec == 1, "Medicaid", pay_rec == 2, "private",
                   pay_rec == 3, "self-pay", default = "other")]
d[, preterm := as.integer(oegest < 37)]; d[, vpreterm := as.integer(oegest < 32)]

M <- d[, lapply(.SD, is.na), .SDcols = ITEMS]                 # missingness indicators
setnames(M, paste0("m_", ITEMS))
d <- cbind(d, M); rm(M)

# 1. by item and year
by_year <- d[, lapply(.SD, mean), by = year, .SDcols = paste0("m_", ITEMS)]
fwrite(by_year, file.path(root, "results", "02_missing_by_item_year.csv"))
overall <- data.table(item = ITEMS, missing_pct = 100 * sapply(paste0("m_", ITEMS), function(v) mean(d[[v]])))
setorder(overall, -missing_pct)
say("\nmissing %% by item, all years:")
for (i in seq_len(nrow(overall))) say("  %-10s %6.2f%%", overall$item[i], overall$missing_pct[i])

# 2. by group
grp <- rbindlist(lapply(c("age_grp", "race", "educ", "payer"), function(g)
  d[, c(list(n = .N), lapply(.SD, function(x) 100 * mean(x))), by = g, .SDcols = paste0("m_", ITEMS)][
    , `:=`(group_var = g, group = as.character(get(g)))][, (g) := NULL]))
fwrite(grp, file.path(root, "results", "02_missing_by_group.csv"))

# 3. outcome among births with vs without the item (crude MNAR signal; outcome known for nearly all)
vo <- rbindlist(lapply(setdiff(ITEMS, c("oegest", "dbwt")), function(it) {
  m <- d[[paste0("m_", it)]]; ok <- !is.na(d$preterm)
  if (!any(m)) return(NULL)
  data.table(item = it, missing_pct = 100 * mean(m),
             preterm_if_missing = mean(d$preterm[ok & m]), preterm_if_reported = mean(d$preterm[ok & !m]),
             vpreterm_if_missing = mean(d$vpreterm[ok & m]), vpreterm_if_reported = mean(d$vpreterm[ok & !m]))
}))
vo[, preterm_ratio := preterm_if_missing / preterm_if_reported]
setorder(vo, -missing_pct)
fwrite(vo, file.path(root, "results", "02_missing_vs_outcome.csv"))
say("\npreterm birth rate when the item is missing vs reported:")
for (i in seq_len(nrow(vo))) say("  %-10s missing %6.2f%%  preterm %.3f vs %.3f (ratio %.2f)", vo$item[i],
                                 vo$missing_pct[i], vo$preterm_if_missing[i], vo$preterm_if_reported[i], vo$preterm_ratio[i])

# 4. co-missingness patterns among the main candidate items
key <- c("meduc", "feduc", "fagecomb", "wic", "cig_0", "bmi", "precare", "pay_rec", "rf_pdiab")
pat <- d[, .N, by = c(paste0("m_", key))][order(-N)]
pat[, share := N / sum(N)]
fwrite(pat[1:min(.N, 30)], file.path(root, "results", "02_missing_patterns.csv"))
say("\n%d distinct missingness patterns over %d key items; complete on all: %.2f%%",
    nrow(pat), length(key), 100 * pat[Reduce(`&`, lapply(paste0("m_", key), function(v) !get(v))), sum(share)])

# 5. adjusted association: does missingness predict preterm birth after observed characteristics? (2M sample)
s <- d[sample(.N, min(.N, 2e6))]
adj <- rbindlist(lapply(c("meduc", "feduc", "fagecomb", "wic", "cig_0", "bmi", "precare", "pay_rec"), function(it) {
  ss <- s[!is.na(preterm) & !is.na(age_grp)]
  if (length(unique(ss[[paste0("m_", it)]])) < 2) return(NULL)            # item never missing
  adj_terms <- c("age_grp", "race", "factor(year)", "factor(dplural)")
  keep <- sapply(c("age_grp", "race", "year", "dplural"), function(v) uniqueN(ss[[v]]) > 1)
  f <- as.formula(paste0("preterm ~ m_", it, paste0(" + ", adj_terms[keep], collapse = "")))
  g <- glm(f, data = ss, family = binomial())
  co <- summary(g)$coefficients[paste0("m_", it, "TRUE"), ]
  data.table(item = it, odds_ratio = exp(co[1]), lo = exp(co[1] - 1.96 * co[2]), hi = exp(co[1] + 1.96 * co[2]))
}))
fwrite(adj, file.path(root, "results", "02_missing_adjusted.csv"))
say("\nodds ratio of preterm birth for 'item missing', adjusted for age, race/ethnicity, year, plurality (2M sample):")
for (i in seq_len(nrow(adj))) say("  %-10s %.2f (%.2f-%.2f)", adj$item[i], adj$odds_ratio[i], adj$lo[i], adj$hi[i])
writeLines(out, file.path(root, "results", "02_missing_profile.txt"))
