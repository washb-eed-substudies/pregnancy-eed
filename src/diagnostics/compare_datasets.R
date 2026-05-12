# compare_datasets.R
# Refit H1/H2/H3 adjusted models on the alternate dataset
# (bangladesh-merged-eed-mn-data.csv) and compare to the committed
# results from the canonical dataset (bangladesh-cleaned-master-data_corrected_sampledates.RDS).
#
# Purpose: diagnose the discrepancy reported by Lynn/XS (2026-03-17) when
# they re-ran the analysis pointed at bangladesh-merged-eed-mn-data.

rm(list = ls())
source(here::here("src/0-config.R"))
source(here::here("functions/cowboy_glm.R"))

alt_path <- "C:/Users/andre/OneDrive/Documents/washb_substudies/eed-substudy-data/bangladesh-merged-eed-mn-data.csv"
out_dir  <- here::here("results/diagnostics_merged_eed_mn")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

Sys.setenv(PREGEED_DATA_PATH = alt_path)
d <- load_eed_data()

cat("Dimensions of alt dataset:", dim(d), "\n")

# Adjustment covariates (mirrors src/2_adjusted_analysis.R)
Wvars  <- c("sex","birthord","momage","momheight","momedu","gest_age_weeks",
            "hfiacat","Nlt18","Ncomp","watmin","walls","floor","HHwealth_scaled",
            "tr","life_viol_any_t3_cat","viol_any_preg_cat")
Wvars1 <- c(Wvars, c("ageday_st1","month_blood_t0","month_bt1"))
Wvars2 <- c(Wvars, c("ageday_st2","month_blood_t0","month_bt2"))
Wvars3 <- c(Wvars, c("ageday_st3","month_blood_t0","month_bt3"))

# time_of_day_cort is hms-formatted in the canonical RDS but already numeric
# (or absent) in the CSV — handle both.
if ("time_of_day_cort" %in% names(d)) {
  tod <- d$time_of_day_cort
  if (!is.numeric(tod)) {
    suppressWarnings({
      d$time_of_day_cort <- as.numeric(lubridate::hms(as.character(tod)))
    })
  }
}

pick_covariates <- function(j) {
  Wset <- Wvars3
  if (grepl("t1", j)) Wset <- Wvars1
  if (grepl("t2", j)) Wset <- Wvars2
  if (grepl("t3", j)) Wset <- Wvars3
  if (grepl("cort", j)) Wset <- c(Wset, "time_of_day_cort")
  Wset
}

# Drop covariates not in this dataset (CSV may be missing some)
present <- function(vars) intersect(vars, names(d))

Yvars <- c("ln_L_conc_t1","ln_M_conc_t1","ln_mpo1","ln_aat1","ln_neo1",
           "ln_L_conc_t2","ln_M_conc_t2","ln_mpo2","ln_aat2","ln_neo2","ln_reg2",
           "ln_L_conc_t3","ln_M_conc_t3","ln_mpo3","ln_aat3","ln_neo3")

run_hyp <- function(Xvars, label) {
  res_all <- NULL
  for (i in Xvars) for (j in Yvars) {
    if (!(i %in% names(d)) || !(j %in% names(d))) {
      cat("  SKIP (missing var):", i, "->", j, "\n"); next
    }
    Wset <- present(pick_covariates(j))
    cat(label, ":", i, "->", j, "  Wn=", length(Wset), "\n")
    res_adj <- tryCatch(
      washb_glm_lasso_boot(d = d, X = i, Y = j, W = Wset),
      error = function(e) { cat("    ERROR:", conditionMessage(e), "\n"); NULL }
    )
    if (!is.null(res_adj)) {
      res_all <- bind_rows(res_all, data.frame(X = i, Y = j, res_adj$TR))
    }
  }
  res_all
}

H1 <- run_hyp("ln_preg_cort", "H1")
saveRDS(H1, file.path(out_dir, "H1_adj_res.RDS"))

H2 <- run_hyp(c("logCRP","logAGP","sumscore_t0_mom_Z"), "H2")
saveRDS(H2, file.path(out_dir, "H2_adj_res.RDS"))

H3 <- run_hyp("ln_preg_estri", "H3")
saveRDS(H3, file.path(out_dir, "H3_adj_res.RDS"))

# ---- Compare to canonical ----------------------------------------------------
cmp <- function(alt, canon_path, label) {
  canon <- readRDS(canon_path)
  m <- merge(canon, alt, by = c("X","Y"), suffixes = c("_canon","_alt"))
  m$est_diff <- m$est_alt - m$est_canon
  m$pval_diff <- m$pval_alt - m$pval_canon
  cat("\n===", label, "===\n")
  print(m[, c("X","Y","est_canon","est_alt","est_diff","pval_canon","pval_alt")],
        row.names = FALSE, digits = 3)
  m
}

cmp_H1 <- cmp(H1, here::here("results/adjusted/H1_adj_res.RDS"), "H1")
cmp_H2 <- cmp(H2, here::here("results/adjusted/H2_adj_res.RDS"), "H2")
cmp_H3 <- cmp(H3, here::here("results/adjusted/H3_adj_res.RDS"), "H3")

saveRDS(list(H1 = cmp_H1, H2 = cmp_H2, H3 = cmp_H3),
        file.path(out_dir, "comparison.RDS"))

cat("\nDone. Diagnostic results in:", out_dir, "\n")
