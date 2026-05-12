# glm_tables_pub.R  ── improved publication-quality tables
rm(list = ls())

## ── Libraries ──────────────────────────────────────────────────────────────
library(here)
library(dplyr)
library(flextable)
library(officer)
library(tidyr)
library(stringr)

## ── Load results & add FDR correction ──────────────────────────────────────
H1_adj_res <- readRDS(here("results/adjusted/H1_adj_res.RDS")) %>% mutate(hypothesis = "H1")
H2_adj_res <- readRDS(here("results/adjusted/H2_adj_res.RDS")) %>% mutate(hypothesis = "H2")
H3_adj_res <- readRDS(here("results/adjusted/H3_adj_res.RDS")) %>% mutate(hypothesis = "H3")

add_fdr <- function(df) df %>% mutate(corrected.pval = p.adjust(pval, "fdr"))
df <- bind_rows(add_fdr(H1_adj_res), add_fdr(H2_adj_res), add_fdr(H3_adj_res)) %>%
  mutate(hypothesis = factor(hypothesis, levels = c("H1", "H2", "H3")))

## ── Variable labels (unchanged) ────────────────────────────────────────────
variable_labels <- c(
  "logCRP" = "C-reactive protein (Ln mg/L)",
  "logAGP"           = "Alpha(1)-acid glycoprotein (Ln g/L)",
  "sumscore_t0_mom_Z" = "Sum score (Z-scored)",
  "ln_preg_cort"      = "Cortisol (Ln µg/dL)",
  "ln_preg_estri"     = "Estriol (Ln ng/mL)",
  "ln_L_conc_t1"      = "Ln Lactulose 3 mo (mmol/L)",
  "ln_M_conc_t1"      = "Ln Mannitol 3 mo (mmol/L)",
  "ln_mpo1"           = "Ln MPO 3 mo (ng/mL)",
  "ln_aat1"           = "Ln AAT 3 mo (mg/g)",
  "ln_neo1"           = "Ln NEO 3 mo (nmol/L)",
  "ln_L_conc_t2"      = "Ln Lactulose 14 mo (mmol/L)",
  "ln_M_conc_t2"      = "Ln Mannitol 14 mo (mmol/L)",
  "ln_mpo2"           = "Ln MPO 14 mo (ng/mL)",
  "ln_aat2"           = "Ln AAT 14 mo (mg/g)",
  "ln_neo2"           = "Ln NEO 14 mo (nmol/L)",
  "ln_reg2"           = "Ln REG1β 14 mo (µg/mL)",
  "ln_L_conc_t3"      = "Ln Lactulose 28 mo (mmol/L)",
  "ln_M_conc_t3"      = "Ln Mannitol 28 mo (mmol/L)",
  "ln_mpo3"           = "Ln MPO 28 mo (ng/mL)",
  "ln_aat3"           = "Ln AAT 28 mo (mg/g)",
  "ln_neo3"           = "Ln NEO 28 mo (nmol/L)"
)

## ── Pretty labels supplied by you ──────────────────────────────────────────
exposure   <- c("agp", "crp", "sumscore_t0_mom_Z")
expo_var   <- c("Alpha(1)-acid glycoprotein (g/L)",
                "C-reactive protein (mg/L)",
                "Maternal Sum-score of 13 plasma cytokines")

outcome    <- c("ln_L_conc_t1", "ln_M_conc_t1", "ln_mpo1", "ln_aat1", "ln_neo1",
                "ln_L_conc_t2", "ln_M_conc_t2", "ln_mpo2", "ln_aat2", "ln_neo2",
                "ln_reg2", "ln_L_conc_t3", "ln_M_conc_t3", "ln_mpo3", "ln_aat3",
                "ln_neo3")
out_var    <- c("Lactulose 3 months (Ln mmol/L)",
                "Mannitol 3 months (Ln mmol/L)",
                "MPO Age 3 months (Ln ng/mL)",
                "AAT Age 3 months (Ln mg/g)",
                "NEO Age 3 months (Ln nmol/L)",
                "Lactulose 14 months (Ln mmol/L)",
                "Mannitol 14 months (Ln mmol/L)",
                "MPO Age 14 months (Ln ng/mL)",
                "AAT Age 14 months (Ln mg/g)",
                "NEO Age 14 months (Ln nmol/L)",
                "REG1β Age 14 months (Ln µg/mL)",
                "Lactulose 28 months (Ln mmol/L)",
                "Mannitol 28 months (Ln mmol/L)",
                "MPO Age 28 months (Ln ng/mL)",
                "AAT Age 28 months (Ln mg/g)",
                "NEO Age 28 months (Ln nmol/L)")

## ── Build named look-up vectors ────────────────────────────────────────────
expo_lookup <- setNames(expo_var, exposure)
out_lookup  <- setNames(out_var , outcome)

## ── Recode X (exposure) and Y (outcome) columns ───────────────────────────
df <- df %>%
  mutate(
    X = dplyr::recode(X, !!!expo_lookup),
    Y = dplyr::recode(Y, !!!out_lookup)
  ) 


## ── Helper columns ─────────────────────────────────────────────────────────
# Backwards compatibility: older results RDS files may not have an N column.
if (!"N" %in% names(df)) df$N <- NA_integer_

df <- df %>%
  mutate(
    N_fmt = ifelse(is.na(N), "—", as.character(N)),
    sig = case_when( pval < .001 ~ "***",
                     pval < .01  ~ "**",
                     pval < .05  ~ "*",
                     pval < .10  ~ "†",
                     TRUE ~ "" ),
    est_round  = sprintf("%.2f", est),
    ci.lb_round = sprintf("%.2f", ci.lb),
    ci.ub_round = sprintf("%.2f", ci.ub),
    est_ci = str_glue("{est_round} ({ci.lb_round}, {ci.ub_round}){sig}"),
    pval_fmt  = ifelse(pval  < .001, "<0.001", sprintf("%.3f", pval)),
    qval_fmt  = ifelse(corrected.pval < .001, "<0.001", sprintf("%.3f", corrected.pval))
  )

## ── Nice grouping for chronological outcomes ───────────────────────────────
df <- df %>% 
  mutate(period = case_when( str_detect(Y, "_t1|1$") ~ "3 months",
                             str_detect(Y, "_t2|2$") ~ "14 months",
                             str_detect(Y, "_t3|3$") ~ "28 months",
                             TRUE                    ~ "—") ) %>%
  arrange(period, Y)

## ── Flextable theme helper ─────────────────────────────────────────────────
make_ft <- function(tbl, caption_txt){
  tbl %>% flextable() %>%
    set_header_labels(X = "Exposure", Y = "Outcome", N_fmt = "N",
                      est_ci = "Estimate (95% CI)",
                      pval_fmt = "p-value", qval_fmt = "FDR p-value") %>%
    theme_booktabs() %>%                       # clean “book-tabs” rules
    fontsize(part = "all", size = 10) %>%
    font(fontname = "Times New Roman", part = "all") %>%
    align(j = 3:6, align = "center", part = "all") %>%  # numeric cols centered
    width(j = ~ N_fmt + est_ci + pval_fmt + qval_fmt, width = 1.0) %>%
    autofit() %>%
    fix_border_issues() %>%
    set_caption(caption_txt, style = "Table Caption") %>%
    footnote(i = 1,
             j = 1,
             value = as_paragraph(
               "† p < 0.10, * p < 0.05, ** p < 0.01, *** p < 0.001; ",
               "FDR = False Discovery Rate"
             ),
             part = "footer", ref_symbols = " ")  # blank symbol → whole table
}

## ── Build a Word doc with one table per hypothesis ────────────────────────
doc <- read_docx() %>%
  body_add_par("Pregnancy Stress Markers and Environmental Enteric Dysfunction Biomarkers",
               style = "heading 1") %>%
  body_add_par("All exposures and outcomes are log-transformed", style = "heading 2")

hyp_titles <- c("H1" = "Maternal Cortisol → Child EED biomarkers",
                "H2" = "Maternal Stress Composite → Child EED biomarkers",
                "H3" = "Maternal Estriol → Child EED biomarkers")

for(h in levels(df$hypothesis)){
  tbl <- df %>% filter(hypothesis == h) %>%
    mutate(across(c(X,Y), ~ ifelse(.x %in% names(variable_labels),
                                   variable_labels[.x], .x))) %>%
    select(X, Y, N_fmt, est_ci, pval_fmt, qval_fmt)
  
  ft <- make_ft(tbl, caption_txt = str_glue("Table {match(h, levels(df$hypothesis))}. {hyp_titles[h]}"))
  
  doc <- doc %>%
    body_add_flextable(ft) %>%
    body_add_par("", style = "Normal")
}

print(doc, target = here("Tables/pregnancy_eed_tables_pub.docx"))
