# compare_inputs.R
# Diagnose whether the H2 discrepancy is driven by:
#   (a) different N (different rows present)
#   (b) different transformation/cleaning of the same underlying measurement
#
# Strategy: join the two datasets on childid and compare the H2 exposure
# columns (logCRP, logAGP, sumscore_t0_mom_Z) plus a few outcomes.

rm(list = ls())
suppressPackageStartupMessages({ library(dplyr) })

canon <- readRDS("C:/Users/andre/OneDrive/Documents/washb_substudies/eed-substudy-data/bangladesh-cleaned-master-data_corrected_sampledates.RDS")
alt   <- read.csv("C:/Users/andre/OneDrive/Documents/washb_substudies/eed-substudy-data/bangladesh-merged-eed-mn-data.csv", stringsAsFactors = FALSE)

cat("Canonical RDS: rows =", nrow(canon), "  unique childid =", length(unique(canon$childid)), "\n")
cat("Alt CSV     : rows =", nrow(alt),   "  unique childid =", length(unique(alt$childid)),   "\n\n")

vars_of_interest <- c("logCRP","logAGP","sumscore_t0_mom_Z",
                      "ln_preg_cort","ln_preg_estri",
                      "ln_L_conc_t1","ln_M_conc_t1","ln_mpo1","ln_aat1","ln_neo1",
                      "ln_L_conc_t2","ln_M_conc_t2","ln_mpo2","ln_aat2","ln_neo2","ln_reg2",
                      "ln_L_conc_t3","ln_M_conc_t3","ln_mpo3","ln_aat3","ln_neo3",
                      "crp_t2","crp_t3","agp_t2","agp_t3")

present_in_both <- intersect(intersect(vars_of_interest, names(canon)), names(alt))
cat("Variables present in both datasets:\n"); print(present_in_both); cat("\n")

# N non-missing in each
cmp_n <- data.frame(
  var = present_in_both,
  n_canon = sapply(present_in_both, function(v) sum(!is.na(canon[[v]]))),
  n_alt   = sapply(present_in_both, function(v) sum(!is.na(alt[[v]])))
)
cat("Non-missing counts:\n"); print(cmp_n, row.names = FALSE); cat("\n")

# Join on childid for variables present in both
keep <- c("childid", present_in_both)
j <- canon %>% select(any_of(keep)) %>% rename_with(~ paste0(.x, "_C"), -childid) %>%
  inner_join(alt %>% select(any_of(keep)) %>% rename_with(~ paste0(.x, "_A"), -childid),
             by = "childid")

cat("Rows after inner join on childid:", nrow(j), "\n\n")

# For each variable, count how many rows have both values present, and of those
# how many agree exactly / are close / differ
summary_rows <- lapply(present_in_both, function(v) {
  c_col <- paste0(v, "_C"); a_col <- paste0(v, "_A")
  cv <- j[[c_col]]; av <- j[[a_col]]
  both <- !is.na(cv) & !is.na(av)
  if (sum(both) == 0) {
    return(data.frame(var = v, n_both = 0, exact = NA, close_1e6 = NA,
                      max_abs_diff = NA, mean_diff = NA,
                      mean_C = mean(cv, na.rm = TRUE), mean_A = mean(av, na.rm = TRUE)))
  }
  d <- av[both] - cv[both]
  data.frame(
    var = v,
    n_both = sum(both),
    exact = sum(av[both] == cv[both]),
    close_1e6 = sum(abs(d) < 1e-6),
    max_abs_diff = max(abs(d)),
    mean_diff = mean(d),
    mean_C = mean(cv[both]),
    mean_A = mean(av[both])
  )
})
summary_df <- do.call(rbind, summary_rows)
cat("Per-variable join comparison (both = both non-missing after childid join):\n")
print(summary_df, row.names = FALSE, digits = 4); cat("\n")

# For variables that diverge, show a few example rows
diverging <- summary_df$var[!is.na(summary_df$max_abs_diff) & summary_df$max_abs_diff > 1e-4]
cat("Variables where values differ on shared childids:\n"); print(diverging); cat("\n")

for (v in diverging) {
  c_col <- paste0(v, "_C"); a_col <- paste0(v, "_A")
  d <- j[, c("childid", c_col, a_col)]
  d$diff <- d[[a_col]] - d[[c_col]]
  d <- d[!is.na(d$diff) & abs(d$diff) > 1e-6, ]
  cat("---", v, "--- (", nrow(d), "rows differ )\n")
  print(head(d[order(-abs(d$diff)), ], 6), row.names = FALSE, digits = 5)
  cat("\n")
}
