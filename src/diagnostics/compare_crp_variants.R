# Identify which CSV column actually holds the maternal-pregnancy logCRP/logAGP
# that match the canonical RDS values.

suppressPackageStartupMessages({ library(dplyr) })

canon <- readRDS("C:/Users/andre/OneDrive/Documents/washb_substudies/eed-substudy-data/bangladesh-cleaned-master-data_corrected_sampledates.RDS")
alt   <- read.csv("C:/Users/andre/OneDrive/Documents/washb_substudies/eed-substudy-data/bangladesh-merged-eed-mn-data.csv", stringsAsFactors = FALSE)

# All CRP/AGP-like columns in the alt CSV
alt_crp_cols <- grep("crp", names(alt), ignore.case = TRUE, value = TRUE)
alt_agp_cols <- grep("agp", names(alt), ignore.case = TRUE, value = TRUE)
cat("alt CRP cols:\n"); print(alt_crp_cols)
cat("alt AGP cols:\n"); print(alt_agp_cols)
cat("\n")

# Same for canonical
cat("canon CRP cols:\n"); print(grep("crp", names(canon), ignore.case = TRUE, value = TRUE))
cat("canon AGP cols:\n"); print(grep("agp", names(canon), ignore.case = TRUE, value = TRUE))
cat("\n")

j <- canon %>% select(childid, logCRP_canon = logCRP, logAGP_canon = logAGP) %>%
  inner_join(alt %>% select(childid, any_of(c(alt_crp_cols, alt_agp_cols))), by = "childid")

compare_to_canon <- function(canon_col, target_cols) {
  out <- lapply(target_cols, function(v) {
    if (!(v %in% names(j))) return(NULL)
    cv <- j[[canon_col]]; av <- j[[v]]
    both <- !is.na(cv) & !is.na(av)
    if (sum(both) == 0) return(data.frame(alt_col = v, n_both = 0, exact = 0,
                                          close_1e6 = 0, max_abs_diff = NA))
    d <- av[both] - cv[both]
    data.frame(alt_col = v, n_both = sum(both), exact = sum(av[both] == cv[both]),
               close_1e6 = sum(abs(d) < 1e-6), max_abs_diff = max(abs(d)))
  })
  do.call(rbind, out)
}

cat("Which alt column best matches canonical logCRP?\n")
print(compare_to_canon("logCRP_canon", alt_crp_cols), row.names = FALSE, digits = 4)
cat("\nWhich alt column best matches canonical logAGP?\n")
print(compare_to_canon("logAGP_canon", alt_agp_cols), row.names = FALSE, digits = 4)
