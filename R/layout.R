# NCHS natality public-use file (2016+ revised certificate), fixed width, record length 1330.
# Positions and "unknown" codes from the NCHS User Guide to the 2023 Natality Public Use File.
# na: codes meaning unknown / not stated (blank = item not reported, also NA).
LAYOUT <- data.table::rbindlist(list(
  list("year",        9,  12, ""),    list("month",      13,  14, ""),
  list("bfacil",     32,  32, "9"),   list("mage_imp",   73,  73, ""),
  list("mager",      75,  76, ""),    list("mracehisp", 117, 117, "8"),
  list("dmar",      120, 120, "9"),   list("mar_imp",   121, 121, ""),
  list("meduc",     124, 124, "9"),   list("f_meduc",   126, 126, ""),
  list("fagecomb",  147, 148, "99"),  list("fracehisp", 162, 162, "8|9"),
  list("feduc",     163, 163, "9"),   list("f_feduc",   165, 165, ""),
  list("priorlive", 171, 172, "99"),  list("tbo_rec",   182, 182, "9"),
  list("precare",   224, 225, "99"),  list("previs",    238, 239, "99"),
  list("wic",       251, 251, "U"),   list("f_wic",     252, 252, ""),
  list("cig_0",     253, 254, "99"),  list("cig_1",     255, 256, "99"),
  list("cig_2",     257, 258, "99"),  list("cig_3",     259, 260, "99"),
  list("f_cigs_0",  265, 265, ""),    list("cig_rec",   269, 269, "U"),
  list("m_ht_in",   280, 281, "99"),  list("f_m_ht",    282, 282, ""),
  list("bmi",       283, 286, "99.9"),list("pwgt_r",    292, 294, "999"),
  list("wtgain",    304, 305, "99"),  list("rf_pdiab",  313, 313, "U"),
  list("rf_gdiab",  314, 314, "U"),   list("rf_phype",  315, 315, "U"),
  list("rf_ghype",  316, 316, "U"),   list("rf_ppterm", 318, 318, "U"),
  list("rf_inftr",  325, 325, "U"),   list("pay_rec",   436, 436, "9"),
  list("f_pay",     437, 437, ""),    list("dplural",   454, 454, ""),
  list("sex",       475, 475, ""),    list("oegest",    499, 500, "99"),
  list("dbwt",      504, 507, "9999"),list("ilive",     568, 568, "U")
))
data.table::setnames(LAYOUT, c("field", "start", "end", "na"))
data.table::setorder(LAYOUT, start)
LAYOUT[, len := end - start + 1L]
LAYOUT[, cstart := cumsum(len) - len + 1L]          # position after `cut -c` keeps only these columns
LAYOUT[, cend := cumsum(len)]
CUT_SPEC <- paste(LAYOUT[, sprintf("%d-%d", start, end)], collapse = ",")

# Items studied for missingness (reporting/imputation flags excluded)
ITEMS <- c("mager", "mracehisp", "dmar", "meduc", "fagecomb", "fracehisp", "feduc", "priorlive", "tbo_rec",
           "precare", "previs", "wic", "cig_0", "cig_1", "cig_2", "cig_3", "m_ht_in", "bmi", "pwgt_r", "wtgain",
           "rf_pdiab", "rf_gdiab", "rf_phype", "rf_ghype", "rf_ppterm", "rf_inftr", "pay_rec", "oegest", "dbwt")
