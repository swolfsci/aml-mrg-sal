# Manuscript outputs: AML-MRG versus AML-MRC (SAL registry)
#
# Produces every number, table and figure used in Manuscript_AML_MR_SAL.
# Run from the project folder (biology_based_analysis):
#   Rscript Manuskript/analysis/make_manuscript_outputs.R
#
# The cohort and all derived variables come from the code chunks of
# analyse_cpx351_stm_biology_full.qmd, which this script extracts and runs
# unchanged on cpx351_final_merged_dataset_clean.xlsx. Nothing is redefined
# here, so the manuscript cannot drift away from the report.
#
# Outputs (all under Manuskript/):
#   numbers.csv            every value quoted in the text, one row per value
#   tables/*.csv           Table 1, Table 2, Tables S1-S4
#   figures/*.png, *.pdf   Figures 1-4 and S1-S3 (PNG at 300 dpi)

suppressPackageStartupMessages({
  library(tidyverse); library(readxl); library(survival); library(ggsurvfit)
  library(tidycmprsk); library(patchwork); library(knitr)
})
options(device = function(...) grDevices::pdf(file = NULL), width = 200)
invisible(Sys.setlocale("LC_TIME", "C"))   # English month names

proj <- normalizePath(".")
stopifnot(file.exists(file.path(proj, "analyse_cpx351_stm_biology_full.qmd")))
out  <- file.path(proj, "Manuskript")
dir.create(file.path(out, "figures"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(out, "tables"),  showWarnings = FALSE, recursive = TRUE)

# ---- 1. Run the report code in a temporary folder ---------------------------
# The report writes its own figures into ./figures; running it in a temporary
# folder keeps the project's existing figure files untouched.
tmp <- file.path(tempdir(), "report_run"); dir.create(tmp, showWarnings = FALSE)
file.copy(file.path(proj, "cpx351_final_merged_dataset_clean.xlsx"), tmp, overwrite = TRUE)
purl(file.path(proj, "analyse_cpx351_stm_biology_full.qmd"),
     output = file.path(tmp, "report.R"), documentation = 0, quiet = TRUE)
setwd(tmp)
invisible(capture.output(suppressWarnings(suppressMessages(source("report.R", echo = FALSE)))))
setwd(proj)
stopifnot(nrow(df) == 416)

# ---- 2. Helpers --------------------------------------------------------------
GRP  <- c("AML-MRG", "AML-MRC")
cols <- c("AML-MRG" = "#1B9E77", "AML-MRC" = "#D95F02")
lab2 <- function(x) factor(ifelse(x == "STM-only", "AML-MRG", "AML-MRC"), levels = GRP)

NUM <- list()
N <- function(key, value) { NUM[[key]] <<- as.character(value); invisible(value) }
pf <- function(p) ifelse(p < 0.001, "<0.001", ifelse(p < 0.01, sprintf("%.3f", p), sprintf("%.2f", p)))
pf3 <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
est_ci <- function(e, lo, hi) sprintf("%.2f (%.2f–%.2f)", e, lo, hi)
npct <- function(x, den = length(x)) sprintf("%d (%.0f)", sum(x, na.rm = TRUE), 100 * sum(x, na.rm = TRUE) / den)
med_iqr <- function(x) { q <- quantile(x, c(.5, .25, .75), na.rm = TRUE); sprintf("%.0f (%.0f–%.0f)", q[1], q[2], q[3]) }
# Chi-square test without continuity correction, or Fisher's exact test when
# an expected count is below 5 (the rule gtsummary::add_p applies).
cat_p <- function(x, g) {
  ok <- !is.na(x); t <- table(droplevels(factor(g[ok])), x[ok])
  if (ncol(t) < 2) return(NA_real_)
  cs <- suppressWarnings(chisq.test(t, correct = FALSE))
  if (min(cs$expected) < 5) fisher.test(t)$p.value else cs$p.value
}
tidy_m <- function(m) {
  if (inherits(m, "tidycrr")) {
    broom::tidy(m, exponentiate = TRUE, conf.int = TRUE) %>% select(term, estimate, conf.low, conf.high, p.value)
  } else if (inherits(m, "coxph")) {
    s <- summary(m); tibble(term = rownames(s$conf.int), estimate = s$conf.int[, 1], conf.low = s$conf.int[, 3],
                            conf.high = s$conf.int[, 4], p.value = s$coefficients[, "Pr(>|z|)"])
  } else {
    s <- summary(m)$coefficients; tm <- setdiff(rownames(s), "(Intercept)")
    tibble(term = tm, estimate = exp(s[tm, 1]), conf.low = exp(s[tm, 1] - 1.96 * s[tm, 2]),
           conf.high = exp(s[tm, 1] + 1.96 * s[tm, 2]), p.value = s[tm, 4])
  }
}
bio <- function(m) tidy_m(m) %>% filter(term == "biology_refSTM-only")
Nmod <- function(key, m) { b <- bio(m); N(paste0(key, "_est"), est_ci(b$estimate, b$conf.low, b$conf.high)); N(paste0(key, "_p"), pf3(b$p.value)); invisible(b) }
lr_p <- function(f, d) { s <- survdiff(f, d); 1 - pchisq(s$chisq, length(s$n) - 1) }
med_s <- function(fit) { m <- summary(fit)$table[, "median"]; ifelse(is.na(m), "not reached", sprintf("%.1f", m)) }

TERM <- c("biology_refSTM-only" = "AML-MRG (vs AML-MRC)", "treatmentCPX-351" = "CPX-351 (vs DA-based)",
          "age10" = "Age (per 10 years)", "sexm" = "Male sex", "ecog_bin>=2" = "ECOG PS ≥2 (vs 0–1)",
          "transplant" = "Allogeneic HCT (time-dependent)", "TP53" = "TP53 mutated")

# ---- 3. Cohort ---------------------------------------------------------------
df <- df %>% mutate(grp = lab2(disease_group))
g <- df$grp; is_g <- g == "AML-MRG"; is_c <- g == "AML-MRC"
N("n_raw", nrow(raw)); N("n_taml_excluded", nrow(excl_taml)); N("n_total", nrow(df))
N("n_mrg", sum(is_g)); N("pct_mrg", sprintf("%.0f", 100 * mean(is_g)))
N("n_mrc", sum(is_c)); N("pct_mrc", sprintf("%.0f", 100 * mean(is_c)))
N("dx_first", format(min(df$date_dx), "%B %Y")); N("dx_last", format(max(df$date_dx), "%B %Y"))
rt <- df_mrc %>% group_by(mrc_route) %>% summarise(n = n(), mrg = mean(n_stm > 0), .groups = "drop")
for (r in rt$mrc_route) { k <- gsub(" ", "_", r)
  N(paste0("route_", k, "_n"), sprintf("%d (%.0f%%)", rt$n[rt$mrc_route == r], 100 * rt$n[rt$mrc_route == r] / nrow(df_mrc)))
  N(paste0("route_", k, "_mrgpos"), sprintf("%.0f%%", 100 * rt$mrg[rt$mrc_route == r])) }
N("route_any_antecedent_n", sprintf("%d (%.0f%%)", sum(df_mrc$AML_ontogeny == "sAML"), 100 * mean(df_mrc$AML_ontogeny == "sAML")))
N("route_any_cyto_n", sprintf("%d (%.0f%%)", sum(df_mrc$has_mrc_cg), 100 * mean(df_mrc$has_mrc_cg)))
N("mrc_mrgpos", sprintf("%.0f%%", 100 * mean(df_mrc$n_stm > 0)))
N("mrc_no_mrg_n", sum(df_mrc$n_stm == 0))
N("n_runx1_only", n_runx1_only); N("n_runx1_only_fully_tested", n_runx1_only_full)

# ---- 4. Table 1 --------------------------------------------------------------
t1 <- list()
row <- function(label, a, b, p = "") t1[[length(t1) + 1]] <<- tibble(Characteristic = label, `AML-MRG` = a, `AML-MRC` = b, P = p)
bin_row <- function(label, x, den_all = TRUE) {
  dg <- if (den_all) sum(is_g) else sum(is_g & !is.na(x)); dc <- if (den_all) sum(is_c) else sum(is_c & !is.na(x))
  xx <- if (den_all) replace_na(x, FALSE) else x
  row(label, npct(xx[is_g], dg), npct(xx[is_c], dc), pf(cat_p(xx, g)))
}
row("Age, years, median (IQR)", med_iqr(df$age[is_g]), med_iqr(df$age[is_c]), pf(wilcox.test(age ~ grp, df)$p.value))
bin_row("Male sex", df$sex == "m")
bin_row("ECOG PS 0–1", df$ecog_bin == "0-1", den_all = FALSE)
row("Bone marrow blasts, %, median (IQR)", med_iqr(df$blasts[is_g]), med_iqr(df$blasts[is_c]), pf(wilcox.test(blasts ~ grp, df)$p.value))
bin_row("ELN 2022 adverse risk", df$ELNRisk22 == "adv")
row("MRG mutation only", npct(is_g[is_g]), "–")
row("MR cytogenetics only", "–", npct(df_mrc$mrc_route == "MRC only"))
row("Antecedent MDS or MDS/MPN only", "–", npct(df_mrc$mrc_route == "sAML only"))
row("Antecedent MDS or MDS/MPN and MR cytogenetics", "–", npct(df_mrc$mrc_route == "both"))
bin_row("TP53", df$TP53 == 1)
bin_row("FLT3-ITD and/or TKD", df$has_flt3 == 1)
bin_row("IDH1", df$IDH1 == 1); bin_row("IDH2", df$IDH2 == 1)
bin_row("Spliceosome (SF3B1/SRSF2/U2AF1/ZRSR2)", df$has_spliceosome == 1)
bin_row("Chromatin/epigenetic (ASXL1/BCOR/EZH2)", df$has_chromatin_epi == 1)
bin_row("RUNX1", df$RUNX1 == 1)
bin_row("BCOR (of tested)", df$BCOR == 1, den_all = FALSE)
bin_row("STAG2 (of tested)", df$STAG2 == 1, den_all = FALSE)
bin_row("Complex karyotype", df$CGCX == "Y")
bin_row("Normal karyotype", df$karyotype_cat == "normal")
bin_row("CPX-351", df$treatment == "CPX-351")
bin_row("DA-based (7+3-like) induction", df$treatment == "DA-based")
row("CRc after induction (of response-evaluable)",
    sprintf("%d/%d (%.0f)", sum(df$crc_ind[is_g]), sum(df$crc_assessed[is_g]), 100 * sum(df$crc_ind[is_g]) / sum(df$crc_assessed[is_g])),
    sprintf("%d/%d (%.0f)", sum(df$crc_ind[is_c]), sum(df$crc_assessed[is_c]), 100 * sum(df$crc_ind[is_c]) / sum(df$crc_assessed[is_c])),
    pf(cat_p(df$crc_ind[df$crc_assessed], g[df$crc_assessed])))
bin_row("Allogeneic HCT (any time)", df$allo_yn)
bin_row("Allogeneic HCT in CR1", df$allo_HCT_in_CR1 == "Y")
table1 <- bind_rows(t1)
write_csv(table1, file.path(out, "tables/Table1_baseline.csv"))
N("ecog_missing", sprintf("%d vs %d", sum(is.na(df$ecog_bin[is_g])), sum(is.na(df$ecog_bin[is_c]))))
N("blasts_missing", sprintf("%d vs %d", sum(is.na(df$blasts[is_g])), sum(is.na(df$blasts[is_c]))))
N("crc_not_documented", sprintf("%d vs %d", sum(!df$crc_assessed[is_g]), sum(!df$crc_assessed[is_c])))
N("age_p_exact", sprintf("%.3f", wilcox.test(age ~ grp, df)$p.value))
N("idh12", sprintf("%.0f%% vs %.0f%%, P=%s", 100 * mean(df$has_idh[is_g]), 100 * mean(df$has_idh[is_c]), pf(cat_p(df$has_idh == 1, g))))

# ---- 5. Table S1: mutation frequency per gene (tested denominator) -----------
gene_class <- c(ASXL1 = "Chromatin modifiers", BCOR = "Chromatin modifiers", EZH2 = "Chromatin modifiers",
                SF3B1 = "Spliceosome", SRSF2 = "Spliceosome", U2AF1 = "Spliceosome", ZRSR2 = "Spliceosome",
                STAG2 = "Cohesin", RUNX1 = "Transcription factor",
                TP53 = "Co-mutations", `FLT3-ITD` = "Co-mutations", `FLT3-TKD` = "Co-mutations", IDH1 = "Co-mutations", IDH2 = "Co-mutations")
gf <- gene_freq %>% mutate(class = factor(gene_class[item], levels = unique(gene_class)))
tableS1 <- gf %>% arrange(class) %>% transmute(
  Class = class, Gene = item,
  `AML-MRG, mutated/tested (%)` = sprintf("%d/%d (%.0f)", n_stm, N_stm, pct_stm),
  `AML-MRC, mutated/tested (%)` = sprintf("%d/%d (%.0f)", n_mrc, N_mrc, pct_mrc),
  P = pf(p))
grp_rows <- map_dfr(list(`Any spliceosome mutation` = df$has_spliceosome == 1, `Any chromatin/epigenetic mutation` = df$has_chromatin_epi == 1,
                         `FLT3-ITD and/or TKD` = df$has_flt3 == 1, `IDH1 and/or IDH2` = df$has_idh == 1,
                         `Two or more MRG` = df$n_stm >= 2),
  function(x) tibble(`AML-MRG, mutated/tested (%)` = sprintf("%d/%d (%.0f)", sum(x[is_g]), sum(is_g), 100 * mean(x[is_g])),
                     `AML-MRC, mutated/tested (%)` = sprintf("%d/%d (%.0f)", sum(x[is_c]), sum(is_c), 100 * mean(x[is_c])),
                     P = pf(cat_p(x, g))), .id = "Gene") %>% mutate(Class = "Derived groups (untested counted as wild type)")
tableS1 <- bind_rows(tableS1 %>% mutate(Class = as.character(Class)), grp_rows)
write_csv(tableS1, file.path(out, "tables/TableS1_mutation_frequencies.csv"))

# ---- 6. Remission -------------------------------------------------------------
crd_all <- cr_dat %>% filter(crc_assessed)
m_crc    <- glm(crc_ind ~ biology_ref + treatment + age10 + sex + ecog_bin, binomial, crd_all)
m_crc_tp <- update(m_crc, . ~ . + TP53)
Nmod("crc_or", m_crc); Nmod("crc_or_tp53", m_crc_tp)
N("crc_model_n", sprintf("%d (%d with CRc)", nobs(m_crc), sum(m_crc$y)))
N("crc_trt_or", with(tidy_m(m_crc) %>% filter(term == "treatmentCPX-351"), sprintf("%s, P=%s", est_ci(estimate, conf.low, conf.high), pf(p.value))))
N("crc_tp53_or", with(tidy_m(m_crc_tp) %>% filter(term == "TP53"), sprintf("%s, P=%s", est_ci(estimate, conf.low, conf.high), pf(p.value))))
no_rx <- function(d) d %>% filter(!(disease_group == "STM-only" & runx1_only %in% TRUE))
Nmod("crc_or_noRUNX1only", update(m_crc, data = no_rx(crd_all)))
Nmod("crc_or_tp53_noRUNX1only", update(m_crc_tp, data = no_rx(crd_all)))
N("crc_rate_noRUNX1only", with(no_rx(crd_all), sprintf("%d/%d (%.0f%%)", sum(crc_ind[disease_group == "STM-only"]), sum(disease_group == "STM-only"), 100 * mean(crc_ind[disease_group == "STM-only"]))))
resp <- df %>% filter(crc_assessed) %>% count(grp, remission_grp) %>% group_by(grp) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup()
write_csv(resp, file.path(out, "tables/response_after_induction.csv"))

# ---- 7. Survival ---------------------------------------------------------------
surv_dat <- surv_dat %>% mutate(grp = lab2(disease_group))
N("fu_median", fu_tbl$Value[1]); N("fu_iqr", sub(" - ", "–", fu_tbl$Value[2])); N("deaths", sum(df$os_stat == 1))
N("os_median", paste(med_s(fit_os_biology), collapse = " vs ")); N("os_logrank_p", pf3(lr_p(Surv(os_time, os_stat) ~ disease_group, df)))
s24 <- summary(fit_os_biology, times = 24); N("os_24mo", sprintf("%.0f%% vs %.0f%%", 100 * s24$surv[1], 100 * s24$surv[2]))
fit_route <- survfit(Surv(os_time, os_stat) ~ biology_detail, df)
N("os_median_by_route_mrg_cyto_antecedent", paste(med_s(fit_route), collapse = " vs "))
N("os_route_cyto_vs_antecedent_p", pf(lr_p(Surv(os_time, os_stat) ~ AML_ontogeny, df_mrc)))

rhs <- "biology_ref + treatment + age10 + sex + ecog_bin"
cx <- function(lhs, data, extra = NULL) {
  f <- as.formula(paste(lhs, "~", paste(c(rhs, extra), collapse = " + ")))
  m <- coxph(f, data); m$call$formula <- f; m   # store the formula so update() can refit on a subset
}
os_m      <- cx("Surv(os_time, os_stat)", surv_dat)
os_m_tp   <- cx("Surv(os_time, os_stat)", surv_dat, "TP53")
os_td     <- tmerge(surv_dat, surv_dat, id = .id, ev = event(os_time, os_stat), transplant = tdc(hct_os))
os_td_m   <- cx("Surv(tstart, tstop, ev)", os_td, "transplant")
os_td_tp  <- cx("Surv(tstart, tstop, ev)", os_td, c("transplant", "TP53"))
os_ext    <- cx("Surv(os_time, os_stat)", surv_dat %>% mutate(normal_karyotype = karyotype_cat == "normal"),
                c("TP53", "n_stm_cat_binary", "normal_karyotype"))
Nmod("os_hr", os_m); Nmod("os_hr_tp53", os_m_tp); Nmod("os_hr_hct_td", os_td_m); Nmod("os_hr_tp53_hct_td", os_td_tp)
Nmod("os_hr_extended_tp53_nMRG_karyotype", os_ext)
N("os_model_n", sprintf("%d (%d deaths)", os_m_tp$n, os_m_tp$nevent))
N("os_hct_term_tp53_model", with(tidy_m(os_td_tp) %>% filter(term == "transplant"), sprintf("%s, P=%s", est_ci(estimate, conf.low, conf.high), pf(p.value))))
N("os_trt_term_tp53_model", with(tidy_m(os_m_tp) %>% filter(term == "treatmentCPX-351"), sprintf("%s, P=%s", est_ci(estimate, conf.low, conf.high), pf(p.value))))
Nmod("os_hr_noRUNX1only", update(os_m, data = no_rx(surv_dat))); Nmod("os_hr_tp53_noRUNX1only", update(os_m_tp, data = no_rx(surv_dat)))
rhs_nt <- "biology_ref + age10 + sex + ecog_bin + TP53"
os_da  <- coxph(as.formula(paste("Surv(os_time, os_stat) ~", rhs_nt)), surv_dat %>% filter(treatment == "DA-based"))
os_cpx <- coxph(as.formula(paste("Surv(os_time, os_stat) ~", rhs_nt)), surv_dat %>% filter(treatment == "CPX-351"))
Nmod("os_hr_within_DA", os_da); Nmod("os_hr_within_CPX", os_cpx)
os_int <- coxph(Surv(os_time, os_stat) ~ biology_ref * treatment + age10 + sex + ecog_bin + TP53, surv_dat)
N("os_biology_by_treatment_interaction_p", pf(summary(os_int)$coefficients["biology_refSTM-only:treatmentCPX-351", 5]))
os_lm <- update(os_m_tp, data = surv_dat %>% filter(os_time > 3) %>% mutate(os_time = os_time - 3)); Nmod("os_hr_tp53_landmark3mo", os_lm)
os_tpwt <- coxph(as.formula(paste("Surv(os_time, os_stat) ~", rhs)), surv_dat %>% filter(TP53 == 0)); Nmod("os_hr_TP53wildtype_only", os_tpwt)

# RFS (CRc cohort). The diagnosis-to-CR interval, needed to place the transplant
# on the remission clock, is recovered from the relapse date where available.
rfs_dat <- rfs_dat %>% mutate(grp = lab2(disease_group),
  rel_m = as.numeric(as.Date(date_first_relapse) - as.Date(date_dx)) / 30.4375,
  d_ex = case_when(!is.na(rel_m) ~ rel_m - rfs_time, same_end & d > 0 ~ d, TRUE ~ NA_real_))
N("rfs_cr_interval_imputed_n", sum(is.na(rfs_dat$d_ex)))
rfs_dat <- rfs_dat %>% mutate(d_ex = ifelse(is.na(d_ex), median(d_ex, na.rm = TRUE), d_ex),
  hct_cr = ifelse(allo_HCT_in_CR1 == "Y" & !is.na(time_to_allo), time_to_allo - d_ex, NA_real_),
  hct_rfs = ifelse(!is.na(hct_cr) & hct_cr > 0 & hct_cr < rfs_time, hct_cr, NA_real_))
rfs_td <- tmerge(rfs_dat, rfs_dat, id = .id, ev = event(rfs_time, rfs_stat), transplant = tdc(hct_rfs))
rfs_m <- cx("Surv(rfs_time, rfs_stat)", rfs_dat); rfs_m_tp <- cx("Surv(rfs_time, rfs_stat)", rfs_dat, "TP53")
rfs_td_m <- cx("Surv(tstart, tstop, ev)", rfs_td, "transplant"); rfs_td_tp <- cx("Surv(tstart, tstop, ev)", rfs_td, c("transplant", "TP53"))
fit_rfs <- survfit(Surv(rfs_time, rfs_stat) ~ grp, rfs_dat)
N("rfs_n", paste(table(rfs_dat$grp), collapse = " vs ")); N("rfs_events", sum(rfs_dat$rfs_stat))
N("rfs_median", paste(med_s(fit_rfs), collapse = " vs ")); N("rfs_logrank_p", pf3(lr_p(Surv(rfs_time, rfs_stat) ~ grp, rfs_dat)))
Nmod("rfs_hr", rfs_m); Nmod("rfs_hr_tp53", rfs_m_tp); Nmod("rfs_hr_hct_td", rfs_td_m); Nmod("rfs_hr_tp53_hct_td", rfs_td_tp)
Nmod("rfs_hr_noRUNX1only", update(rfs_m, data = no_rx(rfs_dat))); Nmod("rfs_hr_tp53_noRUNX1only", update(rfs_m_tp, data = no_rx(rfs_dat)))

# Transplant strata
a <- surv_dat %>% mutate(t_hct = os_time - time_to_allo)
d_cr1 <- a %>% filter(allo_yn, allo_HCT_in_CR1 == "Y"); d_ncr1 <- a %>% filter(allo_yn, allo_HCT_in_CR1 != "Y"); d_no <- a %>% filter(!allo_yn)
hct_m <- list(cr1 = coxph(Surv(t_hct, os_stat) ~ biology_ref + age10 + TP53, d_cr1),
              ncr1 = coxph(Surv(t_hct, os_stat) ~ biology_ref + age10 + TP53, d_ncr1),
              no = coxph(Surv(os_time, os_stat) ~ biology_ref + age10 + ecog_bin + treatment + TP53, d_no))
hct_lr <- c(cr1 = lr_p(Surv(t_hct, os_stat) ~ grp, d_cr1), ncr1 = lr_p(Surv(t_hct, os_stat) ~ grp, d_ncr1), no = lr_p(Surv(os_time, os_stat) ~ grp, d_no))
hct_d <- list(cr1 = d_cr1, ncr1 = d_ncr1, no = d_no)
for (k in names(hct_m)) { d <- hct_d[[k]]; tv <- if (k == "no") "os_time" else "t_hct"
  N(paste0("hct_", k, "_n"), paste(table(d$grp), collapse = " vs "))
  N(paste0("hct_", k, "_median"), paste(med_s(survfit(as.formula(paste0("Surv(", tv, ", os_stat) ~ grp")), d)), collapse = " vs "))
  N(paste0("hct_", k, "_logrank_p"), pf3(hct_lr[[k]])); Nmod(paste0("hct_", k, "_hr"), hct_m[[k]]) }

# ---- 8. Relapse and relapse-associated mortality (CRc cohort) ----------------
crd <- df_cr %>% mutate(grp = lab2(disease_group), age10 = age / 10, TP53 = as.numeric(TP53 == 1),
                        dev = case_when(os_stat == 1 & relapse_1 == "Y" ~ 1L, os_stat == 1 ~ 2L, TRUE ~ 0L))
ci_rel <- tidycmprsk::cuminc(Surv(rfs_time, factor(cr_event)) ~ grp, crd)
ci36 <- broom::tidy(ci_rel, times = 36)
g36 <- function(ci, o) with(ci %>% filter(outcome == o), sprintf("%.0f%% vs %.0f%%", 100 * estimate[strata == "AML-MRG"], 100 * estimate[strata == "AML-MRC"]))
N("relapse_events", paste(table(crd$grp, crd$cr_event)[, "1"], collapse = " vs ")); N("nrm_events", paste(table(crd$grp, crd$cr_event)[, "2"], collapse = " vs "))
N("cir_36mo", g36(ci36, "1")); N("cir_gray_p", pf3(broom::glance(ci_rel)$p.value_1))
N("nrm_36mo", g36(ci36, "2")); N("nrm_gray_p", pf3(broom::glance(ci_rel)$p.value_2))
cs_rel <- coxph(Surv(rfs_time, cr_event == 1) ~ biology_ref, crd); Nmod("relapse_csHR_unadjusted", cs_rel)
cs_rel_adj <- coxph(Surv(rfs_time, cr_event == 1) ~ biology_ref + treatment + age10 + ecog_bin + TP53, crd); Nmod("relapse_csHR_adjusted", cs_rel_adj)
fg_rel <- tidycmprsk::crr(Surv(rfs_time, factor(cr_event)) ~ biology_ref + treatment + age10 + ecog_bin + TP53, crd, failcode = "1"); Nmod("relapse_sHR_adjusted", fg_rel)
fg_nrm <- tidycmprsk::crr(Surv(rfs_time, factor(cr_event)) ~ biology_ref + treatment + age10 + ecog_bin + TP53, crd, failcode = "2"); Nmod("nrm_sHR_adjusted", fg_nrm)
ci_ram <- tidycmprsk::cuminc(Surv(os_time, factor(dev)) ~ grp, crd); ram36 <- broom::tidy(ci_ram, times = 36)
N("ram_events", paste(table(crd$grp, crd$dev)[, "1"], collapse = " vs "))
N("ram_36mo", g36(ram36, "1")); N("ram_gray_p", pf3(broom::glance(ci_ram)$p.value_1))
fg_ram <- tidycmprsk::crr(Surv(os_time, factor(dev)) ~ biology_ref + treatment + age10 + ecog_bin + TP53, crd, failcode = "1"); Nmod("ram_sHR_adjusted", fg_ram)
pr <- crd %>% filter(relapse_1 == "Y") %>% mutate(rel_m = as.numeric(as.Date(date_first_relapse) - as.Date(date_dx)) / 30.4375, prt = os_time - rel_m) %>% filter(!is.na(prt), prt >= 0)
N("postrelapse_n", paste(table(pr$grp), collapse = " vs "))
N("postrelapse_median", paste(med_s(survfit(Surv(prt, os_stat) ~ grp, pr)), collapse = " vs ")); N("postrelapse_logrank_p", pf3(lr_p(Surv(prt, os_stat) ~ grp, pr)))
Nmod("postrelapse_hr_age_adjusted", coxph(Surv(prt, os_stat) ~ biology_ref + age10, pr))

# ---- 9. Model tables -----------------------------------------------------------
fmt_tab <- function(m, section) tidy_m(m) %>% filter(term %in% names(TERM)) %>%
  transmute(Section = section, Variable = TERM[term], est = est_ci(estimate, conf.low, conf.high), P = pf3(p.value))
two <- function(m1, m2, section) full_join(fmt_tab(m1, section) %>% rename(`Model 1: estimate (95% CI)` = est, `Model 1: P` = P),
                                           fmt_tab(m2, section) %>% rename(`Model 2: estimate (95% CI)` = est, `Model 2: P` = P), by = c("Section", "Variable")) %>%
  mutate(Variable = factor(Variable, levels = TERM)) %>% arrange(Variable) %>% mutate(Variable = as.character(Variable), across(everything(), ~ replace_na(.x, "–")))
table2 <- bind_rows(
  two(m_crc, m_crc_tp, sprintf("A. CRc after induction, logistic regression, odds ratio (n=%d, %d with CRc)", nobs(m_crc), sum(m_crc$y))),
  two(os_td_m, os_td_tp, sprintf("B. Overall survival, Cox regression, hazard ratio (n=%d, %d deaths)", os_m_tp$n, os_m_tp$nevent)),
  two(rfs_td_m, rfs_td_tp, sprintf("C. Relapse-free survival after CRc, Cox regression, hazard ratio (n=%d, %d events)", rfs_m_tp$n, rfs_m_tp$nevent)))
write_csv(table2, file.path(out, "tables/Table2_multivariable_models.csv"))

sens <- function(label, m, n = NULL) { b <- bio(m); tibble(Analysis = label, `AML-MRG vs AML-MRC, estimate (95% CI)` = est_ci(b$estimate, b$conf.low, b$conf.high), P = pf3(b$p.value),
  N = if (inherits(m, "glm")) nobs(m) else if (!is.null(n)) n else m$n, Events = if (inherits(m, "glm")) sum(m$y) else m$nevent) }
tableS2 <- bind_rows(
  sens("CRc, odds ratio: primary model", m_crc), sens("CRc, odds ratio: plus TP53", m_crc_tp),
  sens("CRc, odds ratio: excluding RUNX1-only AML-MRG", update(m_crc, data = no_rx(crd_all))),
  sens("CRc, odds ratio: excluding RUNX1-only AML-MRG, plus TP53", update(m_crc_tp, data = no_rx(crd_all))),
  sens("OS, hazard ratio: primary model", os_m), sens("OS: plus TP53", os_m_tp),
  sens("OS: plus allogeneic HCT (time-dependent)", os_td_m, os_m$n), sens("OS: plus TP53 and allogeneic HCT (time-dependent)", os_td_tp, os_m_tp$n),
  sens("OS: plus TP53, two or more MRG and normal karyotype", os_ext),
  sens("OS: excluding RUNX1-only AML-MRG", update(os_m, data = no_rx(surv_dat))), sens("OS: excluding RUNX1-only AML-MRG, plus TP53", update(os_m_tp, data = no_rx(surv_dat))),
  sens("OS: TP53 wild-type patients only", os_tpwt), sens("OS: patients alive at 3 months, plus TP53", os_lm),
  sens("OS: DA-based induction only, plus TP53", os_da), sens("OS: CPX-351 induction only, plus TP53", os_cpx),
  sens("RFS after CRc, hazard ratio: primary model", rfs_m), sens("RFS: plus TP53", rfs_m_tp),
  sens("RFS: plus allogeneic HCT (time-dependent)", rfs_td_m, rfs_m$n), sens("RFS: plus TP53 and allogeneic HCT (time-dependent)", rfs_td_tp, rfs_m_tp$n),
  sens("RFS: excluding RUNX1-only AML-MRG", update(rfs_m, data = no_rx(rfs_dat))), sens("RFS: excluding RUNX1-only AML-MRG, plus TP53", update(rfs_m_tp, data = no_rx(rfs_dat))))
write_csv(tableS2, file.path(out, "tables/TableS2_sensitivity_models.csv"))

tableS3 <- bind_rows(
  tibble(Analysis = "OS from allogeneic HCT in CR1", N = NUM$hct_cr1_n, `Median, months` = NUM$hct_cr1_median, `Log-rank P` = NUM$hct_cr1_logrank_p, `Adjusted HR (95% CI)` = NUM$hct_cr1_hr_est, P = NUM$hct_cr1_hr_p, `Adjusted for` = "age, TP53"),
  tibble(Analysis = "OS from allogeneic HCT not in CR1", N = NUM$hct_ncr1_n, `Median, months` = NUM$hct_ncr1_median, `Log-rank P` = NUM$hct_ncr1_logrank_p, `Adjusted HR (95% CI)` = NUM$hct_ncr1_hr_est, P = NUM$hct_ncr1_hr_p, `Adjusted for` = "age, TP53"),
  tibble(Analysis = "OS from diagnosis without allogeneic HCT", N = NUM$hct_no_n, `Median, months` = NUM$hct_no_median, `Log-rank P` = NUM$hct_no_logrank_p, `Adjusted HR (95% CI)` = NUM$hct_no_hr_est, P = NUM$hct_no_hr_p, `Adjusted for` = "age, ECOG PS, induction regimen, TP53"))
write_csv(tableS3, file.path(out, "tables/TableS3_transplant_strata.csv"))

tableS4 <- tibble(
  Endpoint = c("Relapse (from CR)", "Death without relapse (from CR)", "Relapse-associated mortality (from diagnosis)"),
  `Events, AML-MRG vs AML-MRC` = c(NUM$relapse_events, NUM$nrm_events, NUM$ram_events),
  `Cumulative incidence at 36 months` = c(NUM$cir_36mo, NUM$nrm_36mo, NUM$ram_36mo),
  `Gray test P` = c(NUM$cir_gray_p, NUM$nrm_gray_p, NUM$ram_gray_p),
  `Adjusted subdistribution HR (95% CI)` = c(NUM$relapse_sHR_adjusted_est, NUM$nrm_sHR_adjusted_est, NUM$ram_sHR_adjusted_est),
  P = c(NUM$relapse_sHR_adjusted_p, NUM$nrm_sHR_adjusted_p, NUM$ram_sHR_adjusted_p))
write_csv(tableS4, file.path(out, "tables/TableS4_competing_risks.csv"))

write_csv(tibble(key = names(NUM), value = unlist(NUM)), file.path(out, "numbers.csv"))

# ---- 10. Figures ---------------------------------------------------------------
fam <- "Arial"; bs <- 8; tsz <- bs / .pt
th <- theme_bw(base_size = bs, base_family = fam) + theme(
  panel.border = element_rect(colour = "#1A1A1A", linewidth = .5), panel.grid.minor = element_blank(),
  panel.grid.major = element_line(colour = "#EBEBEB", linewidth = .3),
  axis.text = element_text(colour = "#1A1A1A", size = bs), axis.title = element_text(colour = "#1A1A1A", size = bs),
  axis.ticks = element_line(colour = "#1A1A1A", linewidth = .35),
  legend.position = "top", legend.justification = "right", legend.title = element_blank(), legend.text = element_text(size = bs),
  legend.key.width = unit(12, "pt"), legend.key.height = unit(8, "pt"), legend.margin = margin(0, 0, -6, 0), legend.background = element_blank(),
  plot.tag = element_text(face = "bold", size = bs + 3), plot.tag.position = c(0, 1),
  plot.title = element_text(size = bs, face = "bold", margin = margin(b = 2)),
  plot.margin = margin(8, 8, 2, 10), plot.background = element_rect(fill = "white", colour = NA))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(out, "figures", paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white", device = ragg::agg_png)
  # Quartz embeds Arial on macOS; cairo is the fallback elsewhere.
  pdf_dev <- if (capabilities("aqua")) function(filename, ...) grDevices::quartz(file = filename, type = "pdf", ...) else cairo_pdf
  ggsave(file.path(out, "figures", paste0(name, ".pdf")), p, width = w, height = h, device = pdf_dev)
}
risk_tab <- function(time, grp, xmax, pal, by = 12) {
  rt <- expand_grid(g = levels(grp), t = seq(0, xmax, by)) %>% rowwise() %>% mutate(n = sum(time[grp == g] >= t)) %>% ungroup() %>%
    mutate(g = factor(g, levels = rev(levels(grp))))
  ggplot(rt, aes(t, g, label = n)) + geom_text(size = tsz, family = fam, colour = "#1A1A1A") +
    scale_x_continuous(limits = c(-xmax * .04, xmax * 1.01), expand = c(0, 0)) + labs(title = "Number at risk", x = NULL, y = NULL) +
    coord_cartesian(clip = "off") + theme_void(base_family = fam) +
    theme(axis.text.y = element_text(colour = rev(unname(pal)), face = "bold", size = bs, hjust = 1, margin = margin(r = 5)),
          plot.title = element_text(size = bs, colour = "#1A1A1A", margin = margin(b = 3)), plot.title.position = "plot",
          plot.margin = margin(2, 8, 2, 10), plot.background = element_rect(fill = "white", colour = NA))
}
# Kaplan-Meier panel with a number-at-risk table underneath.
km_panel <- function(d, tvar, svar, gvar = "grp", xlab, ylab, ann = NULL, ann_pos = "bl", xmax = 60, tag = NULL, title = NULL, pal = cols, legend = TRUE, legend_rows = 1) {
  d <- d %>% mutate(.t = .data[[tvar]], .s = .data[[svar]], .g = droplevels(.data[[gvar]]))
  fit <- survfit2(Surv(.t, .s) ~ .g, data = d)
  ax <- if (ann_pos == "bl") list(x = 1, y = .03, h = 0, v = 0) else list(x = xmax, y = .97, h = 1, v = 1)
  main <- ggsurvfit(fit, linewidth = .7) + add_confidence_interval(alpha = .15) +
    add_censor_mark(shape = 3, size = 1.1, stroke = .35, show.legend = FALSE) +
    scale_colour_manual(values = pal, guide = guide_legend(nrow = legend_rows)) + scale_fill_manual(values = pal, guide = "none") +
    scale_x_continuous(breaks = seq(0, xmax, 12), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq(0, 1, .25), labels = function(x) round(100 * x), expand = c(0, 0)) +
    coord_cartesian(xlim = c(-xmax * .04, xmax * 1.01), ylim = c(-.02, 1.03)) +
    labs(x = xlab, y = ylab, tag = tag, title = title) + th + (if (!legend) theme(legend.position = "none") else NULL)
  if (!is.null(ann)) main <- main + annotate("text", x = ax$x, y = ax$y, label = ann, hjust = ax$h, vjust = ax$v, size = tsz, family = fam, lineheight = 1, colour = "#1A1A1A")
  wrap_elements(full = main / risk_tab(d$.t, d$.g, xmax, pal) + plot_layout(heights = c(3.6, 0.28 + 0.26 * nlevels(d$.g))))
}
ptxt <- function(p) ifelse(p < .001, "P<0.001", sprintf("P=%.3f", p))
hr_ann <- function(m, lrp, what = "Adjusted HR") { b <- bio(m); sprintf("%s %.2f\n(95%% CI %.2f–%.2f)\nLog-rank %s", what, b$estimate, b$conf.low, b$conf.high, ptxt(lrp)) }

# Forest plot of two nested models (without and with TP53), one facet per endpoint.
mcol <- c("Without TP53" = "#8E6BB8", "With TP53" = "#2B4C7E")
forest_panel <- function(mods, xlab, tag = NULL, xlim = c(0.1, 10), nrow = 1) {
  d <- imap_dfr(mods, function(x, nm) bind_rows(tidy_m(x[[1]]) %>% mutate(model = "Without TP53"), tidy_m(x[[2]]) %>% mutate(model = "With TP53")) %>% mutate(panel = nm)) %>%
    filter(term %in% names(TERM)) %>%
    mutate(label = factor(TERM[term], levels = rev(TERM[names(TERM) %in% term])), model = factor(model, levels = names(mcol)), sig = p.value < .05,
           panel = factor(panel, levels = names(mods)), txt = sprintf("%.2f (%.2f–%.2f)", estimate, conf.low, conf.high)) %>%
    group_by(panel, term) %>% mutate(off = if (n() == 1) 0 else ifelse(model == "Without TP53", .19, -.19)) %>% ungroup() %>%
    mutate(y = as.numeric(label) + off)
  ggplot(d, aes(estimate, y, colour = model)) +
    geom_vline(xintercept = 1, colour = "grey45", linewidth = .4) +
    geom_errorbar(aes(xmin = pmax(conf.low, xlim[1]), xmax = pmin(conf.high, xlim[2])), width = 0, linewidth = .6, orientation = "y") +
    geom_point(aes(shape = sig), size = 1.9, stroke = .8, fill = "white") +
    geom_text(aes(x = xlim[2] * 1.25, label = txt), hjust = 0, size = tsz * .9, family = fam, show.legend = FALSE) +
    facet_wrap(~ panel, nrow = nrow) +
    scale_y_continuous(breaks = seq_along(levels(d$label)), labels = levels(d$label), expand = expansion(add = .55)) +
    scale_x_log10(breaks = c(.1, .2, .5, 1, 2, 5, 10), labels = c("0.1", "0.2", "0.5", "1", "2", "5", "10")) +
    coord_cartesian(xlim = xlim, clip = "off") +
    scale_colour_manual(values = mcol, name = NULL) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), labels = c(`TRUE` = "P<0.05", `FALSE` = "not significant"), breaks = c("TRUE", "FALSE"), name = NULL) +
    guides(colour = guide_legend(order = 1, override.aes = list(shape = 16)), shape = guide_legend(order = 2, override.aes = list(colour = "black", linetype = 0))) +
    labs(x = xlab, y = NULL, tag = tag) + theme_classic(base_size = bs, base_family = fam) +
    theme(legend.position = "top", legend.justification = "left", legend.text = element_text(size = bs), legend.margin = margin(0, 0, -4, 0), legend.key.height = unit(8, "pt"),
          strip.background = element_blank(), strip.clip = "off", strip.text = element_text(face = "bold", size = bs, hjust = 0),
          axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text = element_text(size = bs, colour = "#1A1A1A"),
          axis.line.x = element_line(colour = "grey45", linewidth = .35), axis.ticks.x = element_line(colour = "grey45", linewidth = .35),
          panel.grid.major.x = element_line(colour = "grey92", linewidth = .3), panel.spacing.x = unit(7.2, "lines"),
          plot.tag = element_text(face = "bold", size = bs + 3), plot.tag.position = c(0, 1),
          plot.margin = margin(8, 78, 4, 10), plot.background = element_rect(fill = "white", colour = NA))
}

## Figure 1: cohort and molecular profile --------------------------------------
v <- setNames(rt$n, rt$mrc_route); vm <- setNames(100 * rt$mrg, rt$mrc_route)
nA <- v[["sAML only"]] + v[["both"]]; nB <- v[["MRC only"]] + v[["both"]]; nAB <- v[["both"]]
rA <- sqrt(nA / pi); rB <- sqrt(nB / pi)
lens <- function(d) rA^2 * acos((d^2 + rA^2 - rB^2) / (2 * d * rA)) + rB^2 * acos((d^2 + rB^2 - rA^2) / (2 * d * rB)) -
  0.5 * sqrt((-d + rA + rB) * (d + rA - rB) * (d - rA + rB) * (d + rA + rB)) - nAB
dd <- uniroot(lens, c(abs(rA - rB) + 1e-6, rA + rB - 1e-6))$root
sc <- 19 / rA; vx <- 62; vy <- 21; cxA <- vx - dd * sc / 2; cxB <- vx + dd * sc / 2; RA <- rA * sc; RB <- rB * sc
circle <- function(x0, y0, r) tibble(x = x0 + r * cos(seq(0, 2 * pi, length.out = 300)), y = y0 + r * sin(seq(0, 2 * pi, length.out = 300)))
reg <- function(k) sprintf("n=%d (%.0f%%)\nMRG+ %.0f%%", v[[k]], 100 * v[[k]] / nrow(df_mrc), vm[[k]])
col_cy <- "#7570B3"; fs <- 6.6 / .pt
box <- function(x, y, w, h, label, border = "grey30", face = "plain", lw = .5) list(
  annotate("rect", xmin = x - w / 2, xmax = x + w / 2, ymin = y - h / 2, ymax = y + h / 2, fill = "white", colour = border, linewidth = lw),
  annotate("text", x = x, y = y, label = label, size = fs, lineheight = .95, fontface = face, family = fam))
arr <- function(x, y, xe, ye) annotate("segment", x = x, y = y, xend = xe, yend = ye, linewidth = .4, colour = "grey30", arrow = arrow(length = unit(.12, "cm"), type = "closed"))
seg <- function(x, y, xe, ye) annotate("segment", x = x, y = y, xend = xe, yend = ye, linewidth = .4, colour = "grey30")
trt <- function(d) sprintf("DA %d, CPX-351 %d", sum(d$treatment == "DA-based"), sum(d$treatment == "CPX-351"))
p1a <- ggplot() +
  box(40, 95, 78, 9, sprintf("Intensive induction, myeloid NGS panel,\nAML-MR features (n=%d)", nrow(raw))) +
  seg(40, 90.5, 40, 79.5) + arr(40, 85, 60, 85) + box(80, 85, 39, 8, sprintf("Excluded: therapy-\nrelated AML (n=%d)", nrow(excl_taml))) +
  box(40, 75.5, 36, 8, sprintf("Analytic cohort\nn=%d", nrow(df)), face = "bold") +
  seg(40, 71.5, 40, 67.5) + seg(22, 67.5, 73, 67.5) + arr(22, 67.5, 22, 65) + arr(73, 67.5, 73, 65) +
  box(22, 55, 43, 19, sprintf("AML-MRG\nde novo, MRG only\n\nn=%d (%.0f%%)\n%s", sum(is_g), 100 * mean(is_g), trt(df_stm)), border = cols[["AML-MRG"]], lw = .9) +
  box(73, 55, 53, 19, sprintf("AML-MRC\nantecedent MDS or MDS/MPN\nand/or MR cytogenetics\nn=%d (%.0f%%)\n%s", sum(is_c), 100 * mean(is_c), trt(df_mrc)), border = cols[["AML-MRC"]], lw = .9) +
  arr(73, 45.5, 73, vy + max(RA, RB) - 1) +
  geom_polygon(data = circle(cxA, vy, RA), aes(x, y), fill = cols[["AML-MRC"]], alpha = .28, colour = cols[["AML-MRC"]], linewidth = .7) +
  geom_polygon(data = circle(cxB, vy, RB), aes(x, y), fill = col_cy, alpha = .28, colour = col_cy, linewidth = .7) +
  annotate("text", x = cxA - RA * .30, y = vy, label = reg("sAML only"), size = fs, lineheight = .95, family = fam) +
  annotate("text", x = cxB + RB * .36, y = vy, label = reg("MRC only"), size = fs, lineheight = .95, family = fam) +
  seg((cxA + RA + cxB - RB) / 2, vy - 5, (cxA + RA + cxB - RB) / 2, vy - max(RA, RB) - 2) +
  annotate("text", x = (cxA + RA + cxB - RB) / 2, y = vy - max(RA, RB) - 2.6, vjust = 1, size = fs, family = fam,
           label = sprintf("Both: n=%d (%.0f%%), MRG+ %.0f%%", v[["both"]], 100 * v[["both"]] / nrow(df_mrc), vm[["both"]])) +
  annotate("text", x = cxA - RA * .45, y = vy - max(RA, RB) - 8, label = sprintf("Antecedent MDS or\nMDS/MPN (n=%d)", nA), colour = cols[["AML-MRC"]], fontface = "bold", size = fs, vjust = 1, lineheight = .95, family = fam) +
  annotate("text", x = cxB + RB * .45, y = vy - max(RA, RB) - 8, label = sprintf("MR-defining\ncytogenetics (n=%d)", nB), colour = col_cy, fontface = "bold", size = fs, vjust = 1, lineheight = .95, family = fam) +
  coord_equal(xlim = c(-3, 103), ylim = c(-16, 100), clip = "off", expand = FALSE) + labs(tag = "A") + theme_void(base_family = fam) +
  theme(plot.tag = element_text(face = "bold", size = bs + 3), plot.tag.position = c(0, 1), plot.margin = margin(8, 4, 2, 10), plot.background = element_rect(fill = "white", colour = NA))

gl <- gf %>% mutate(sig = !is.na(p) & p < .05, ptx = ifelse(p < .001, "P<0.001", sprintf("P=%.3f", p))) %>%
  group_by(class) %>% arrange(desc(pmax(pct_stm, pct_mrc)), .by_group = TRUE) %>% ungroup() %>% mutate(item = factor(item, levels = rev(unique(item))))
gll <- gl %>% select(item, class, sig, pct_stm, pct_mrc) %>% pivot_longer(c(pct_stm, pct_mrc), names_to = "grp", values_to = "pct") %>%
  mutate(grp = factor(ifelse(grp == "pct_stm", "AML-MRG", "AML-MRC"), levels = GRP))
p1b <- ggplot(gll, aes(pct, item, fill = grp)) +
  geom_col(aes(alpha = sig), position = position_dodge(width = .78, reverse = TRUE), width = .7) +
  geom_text(aes(label = sprintf("%.0f", pct), group = grp), position = position_dodge(width = .78, reverse = TRUE), hjust = -.25, size = tsz * .85, family = fam, colour = "grey25") +
  geom_text(data = gl, aes(x = 62, y = item, label = ptx, fontface = ifelse(sig, "bold", "plain")), inherit.aes = FALSE, hjust = 0, size = tsz * .92, family = fam, colour = "#1A1A1A") +
  facet_grid(class ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_manual(values = cols, name = NULL) + scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = .4), guide = "none") +
  scale_x_continuous(breaks = seq(0, 50, 10), expand = c(0, 0)) + coord_cartesian(xlim = c(0, 60), clip = "off") +
  labs(x = "Patients with mutation (% of tested)", y = NULL, tag = "B") + theme_classic(base_size = bs, base_family = fam) +
  theme(legend.position = "top", legend.justification = "left", legend.text = element_text(size = bs), legend.key.size = unit(8, "pt"), legend.margin = margin(0, 0, -4, 0),
        strip.placement = "outside", strip.background = element_blank(), strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold", size = bs, colour = "grey30"),
        axis.text = element_text(size = bs, colour = "#1A1A1A"), axis.text.y = element_text(face = "italic"), axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        panel.grid.major.x = element_line(colour = "grey92", linewidth = .3), panel.spacing.y = unit(5, "pt"),
        plot.tag = element_text(face = "bold", size = bs + 3), plot.tag.position = c(0, 1),
        plot.margin = margin(8, 44, 2, 10), plot.background = element_rect(fill = "white", colour = NA))
save_fig(p1a + p1b + plot_layout(widths = c(1.75, 1)), "Figure1_cohort_and_mutations", 7.5, 4.4)

## Figure 2: remission and survival ---------------------------------------------
p2a <- forest_panel(setNames(list(list(m_crc, m_crc_tp)), sprintf("CRc after induction (n=%d, %d with CRc)", nobs(m_crc), sum(m_crc$y))),
                    "Adjusted odds ratio for CRc (95% CI, log scale)", tag = "A", xlim = c(0.1, 5))
p2b <- km_panel(surv_dat, "os_time", "os_stat", xlab = "Months from diagnosis", ylab = "Overall survival (%)", tag = "B",
                ann = sprintf("Median %s months\nLog-rank %s", NUM$os_median, ptxt(lr_p(Surv(os_time, os_stat) ~ grp, surv_dat))))
p2c <- km_panel(rfs_dat, "rfs_time", "rfs_stat", xlab = "Months from remission", ylab = "Relapse-free survival (%)", tag = "C",
                ann = sprintf("Median %s months\nLog-rank %s", NUM$rfs_median, ptxt(lr_p(Surv(rfs_time, rfs_stat) ~ grp, rfs_dat))))
save_fig(wrap_elements(full = p2a) / (p2b | p2c) + plot_layout(heights = c(1, 1.75)), "Figure2_remission_and_survival", 7.2, 6.6)

## Figure 3: survival models and transplantation --------------------------------
p3a <- forest_panel(setNames(list(list(os_td_m, os_td_tp), list(rfs_td_m, rfs_td_tp)),
                             c("Overall survival", "Relapse-free survival after CRc")),
                    "Adjusted hazard ratio (95% CI, log scale)", tag = "A")
p3b <- km_panel(d_cr1, "t_hct", "os_stat", xlab = "Months from HCT", ylab = "Overall survival (%)", tag = "B", title = "HCT in CR1", ann = hr_ann(hct_m$cr1, hct_lr[["cr1"]]))
p3c <- km_panel(d_ncr1, "t_hct", "os_stat", xlab = "Months from HCT", ylab = "Overall survival (%)", tag = "C", title = "HCT not in CR1", ann = hr_ann(hct_m$ncr1, hct_lr[["ncr1"]]))
p3d <- km_panel(d_no, "os_time", "os_stat", xlab = "Months from diagnosis", ylab = "Overall survival (%)", tag = "D", title = "No HCT", ann = hr_ann(hct_m$no, hct_lr[["no"]]), ann_pos = "tr")
save_fig(wrap_elements(full = p3a) / (p3b | p3c | p3d) + plot_layout(heights = c(1, 1.2)), "Figure3_models_and_transplantation", 7.5, 6.8)

## Figure 4: relapse and relapse-associated mortality ---------------------------
cif_panel <- function(ci, outcomes, time, grp, xlab, ylab, ann, tag, ymax, lt_labels = NULL) {
  main <- ggcuminc(ci, outcome = outcomes, linewidth = .7) + add_confidence_interval(alpha = if (length(outcomes) == 1) .15 else 0) +
    annotate("text", x = 1, y = ymax * .98, label = ann, hjust = 0, vjust = 1, size = tsz, family = fam, lineheight = 1, colour = "#1A1A1A") +
    scale_colour_manual(values = cols) + scale_fill_manual(values = cols, guide = "none") +
    scale_x_continuous(breaks = seq(0, 60, 12), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq(0, 1, .1), labels = function(x) round(100 * x), expand = c(0, 0)) +
    coord_cartesian(xlim = c(-2.4, 60.6), ylim = c(-.01, ymax)) + labs(x = xlab, y = ylab, tag = tag) + th
  if (!is.null(lt_labels)) main <- main + scale_linetype_manual(values = c("solid", "22"), labels = lt_labels) + guides(linetype = guide_legend(position = "inside")) + theme(legend.position.inside = c(.99, .64), legend.justification.inside = c(1, 0), legend.key.width = unit(16, "pt"))
  wrap_elements(full = main / risk_tab(time, grp, 60, cols) + plot_layout(heights = c(3.6, .8)))
}
p4a <- cif_panel(ci_rel, c("1", "2"), crd$rfs_time, crd$grp, "Months from remission", "Cumulative incidence (%)", tag = "A", ymax = .66, lt_labels = c("Relapse", "Death without relapse"),
  ann = sprintf("Relapse at 36 months: %s\nGray test %s\nAdjusted sHR %s, %s", NUM$cir_36mo, ptxt(broom::glance(ci_rel)$p.value_1), NUM$relapse_sHR_adjusted_est, ptxt(bio(fg_rel)$p.value)))
p4b <- cif_panel(ci_ram, "1", crd$os_time, crd$grp, "Months from diagnosis", "Relapse-associated mortality (%)", tag = "B", ymax = .66,
  ann = sprintf("At 36 months: %s\nGray test %s\nAdjusted sHR %s, %s", NUM$ram_36mo, ptxt(broom::glance(ci_ram)$p.value_1), NUM$ram_sHR_adjusted_est, ptxt(bio(fg_ram)$p.value)))
save_fig(p4a | p4b, "Figure4_relapse_and_relapse_mortality", 7.2, 3.9)

## Supplementary figures ----------------------------------------------------------
pal3 <- c("AML-MRG" = "#1B9E77", "AML-MRC, MR cytogenetics" = "#7570B3", "AML-MRC, antecedent MDS or MDS/MPN" = "#D95F02")
d3 <- df %>% mutate(g3 = factor(case_when(is_stm_only ~ names(pal3)[1], AML_ontogeny == "sAML" ~ names(pal3)[3], TRUE ~ names(pal3)[2]), levels = names(pal3)))
pS1 <- km_panel(d3, "os_time", "os_stat", "g3", xlab = "Months from diagnosis", ylab = "Overall survival (%)", pal = pal3, legend_rows = 3,
                ann = sprintf("Median %s months\nLog-rank %s (three groups)", NUM$os_median_by_route_mrg_cyto_antecedent, ptxt(lr_p(Surv(os_time, os_stat) ~ g3, d3))))
save_fig(pS1, "FigureS1_OS_by_qualifying_route", 5.6, 4.6)
dS2 <- no_rx(surv_dat); rS2 <- no_rx(rfs_dat)
pS2a <- km_panel(dS2, "os_time", "os_stat", xlab = "Months from diagnosis", ylab = "Overall survival (%)", tag = "A",
                 ann = hr_ann(update(os_m_tp, data = dS2), lr_p(Surv(os_time, os_stat) ~ grp, dS2)))
pS2b <- km_panel(rS2, "rfs_time", "rfs_stat", xlab = "Months from remission", ylab = "Relapse-free survival (%)", tag = "B",
                 ann = hr_ann(update(rfs_m_tp, data = rS2), lr_p(Surv(rfs_time, rfs_stat) ~ grp, rS2)))
save_fig(pS2a | pS2b, "FigureS2_excluding_RUNX1_only", 7.2, 3.9)
pal4 <- c("AML-MRG, DA-based" = "#1B9E77", "AML-MRG, CPX-351" = "#7FCDB3", "AML-MRC, DA-based" = "#D95F02", "AML-MRC, CPX-351" = "#F4A460")
d4 <- surv_dat %>% mutate(g4 = factor(paste0(grp, ", ", treatment), levels = names(pal4)))
pS3 <- km_panel(d4, "os_time", "os_stat", "g4", xlab = "Months from diagnosis", ylab = "Overall survival (%)", pal = pal4, legend_rows = 2,
                ann_pos = "tr", ann = sprintf("AML-MRG vs AML-MRC, adjusted HR\nDA-based %s\nCPX-351 %s\nInteraction P=%s", NUM$os_hr_within_DA_est, NUM$os_hr_within_CPX_est, NUM$os_biology_by_treatment_interaction_p))
save_fig(pS3, "FigureS3_OS_by_group_and_induction", 5.4, 4.6)

## ---- 11. Supplementary Appendix (Word) ------------------------------------------
if (requireNamespace("officer", quietly = TRUE) && requireNamespace("flextable", quietly = TRUE)) {
  library(officer); library(flextable)
  ft <- function(d) flextable(d) %>% fontsize(size = 8.5, part = "all") %>% font(fontname = "Calibri", part = "all") %>%
    bold(part = "header") %>% set_table_properties(layout = "autofit", width = 1) %>% padding(padding = 2, part = "all")
  para <- function(doc, x, style = "Normal") body_add_par(doc, x, style = style)
  fig <- function(doc, file, w, h, legend) { doc <- body_add_img(doc, file.path(out, "figures", file), width = 6.3, height = 6.3 * h / w); para(doc, legend) }
  doc <- read_docx() %>%
    para("Supplementary Appendix", "heading 1") %>%
    para("Not all AML-MR are alike: AML-MR defined only by myelodysplasia-related gene mutations is a prognostically distinct entity") %>%
    para("Extended methods", "heading 2") %>%
    para(sprintf("Cohort. The curated registry extract contained %d intensively treated adults. We excluded %d patients with therapy-related AML, because WHO 2022 and ICC 2022 classify it as a separate category. The analytic cohort comprised %d patients. AML-MRG was de novo AML that qualified as AML-MR only through at least one myelodysplasia-related gene mutation (MRG: ASXL1, BCOR, EZH2, RUNX1, SF3B1, SRSF2, STAG2, U2AF1, ZRSR2). AML-MRC comprised all patients with antecedent MDS or MDS/MPN and all patients with MR-defining cytogenetics (complex karyotype, del(5q), monosomy 5, del(7q), monosomy 7, del(11q), del(12p), monosomy 13, del(17p), i(17q), idic(X)(q13)).", nrow(raw), nrow(excl_taml), nrow(df))) %>%
    para("Missing mutation data. Not every gene was sequenced in every patient. Per-gene frequencies use the patients tested for that gene as the denominator. For the derived groups (any spliceosome mutation, any chromatin/epigenetic mutation, number of MRG), we counted untested genes as wild type.") %>%
    para(sprintf("Endpoints. Composite complete remission (CRc) was CR, CR with incomplete count recovery or CR with partial hematologic recovery after induction, among patients with a documented induction response (not documented in %s patients). Overall survival (OS) ran from diagnosis to death. Relapse-free survival (RFS) ran from remission to relapse or death and was analyzed only in patients with CRc after induction. Median follow-up was estimated by the reverse Kaplan-Meier method.", sub(" vs ", " and ", NUM$crc_not_documented))) %>%
    para("Regression models. The primary models contained disease group, induction regimen (CPX-351 or DA-based), age per 10 years, sex and ECOG performance status (2 or higher versus 0 to 1). Because TP53 mutations are concentrated in AML-MRC and partly explain the difference between the groups, we report every model without and with TP53. Models used patients with complete covariates.") %>%
    para(sprintf("Allogeneic HCT as a time-dependent covariate. A patient counted as not transplanted until the day of transplantation and as transplanted afterwards. This avoids crediting the waiting time before transplantation to the transplanted group. For RFS the clock starts at remission, so we placed the transplantation on that clock using the interval from diagnosis to remission. We derived this interval from the relapse date or the date of last follow-up. It could not be derived in %s patient(s), for whom we used the cohort median. Only transplantations in first remission and before relapse entered the RFS model.", NUM$rfs_cr_interval_imputed_n)) %>%
    para("Competing risks. Among patients with CRc, relapse and death without relapse compete with each other. We estimated cumulative incidences with the Aalen-Johansen estimator, compared groups by the Gray test, and fitted Fine-Gray models adjusted for induction regimen, age, ECOG performance status and TP53. Relapse-associated mortality was death after a documented relapse, measured from diagnosis, with death without relapse as the competing event. Survival after relapse was measured from the date of first relapse.") %>%
    para(sprintf("Sensitivity analysis for RUNX1. RUNX1 is an MRG in the ICC but not in WHO 2022. We repeated the main models after excluding the %s AML-MRG patients whose only MRG was RUNX1. Only %s of them had been tested for all eight WHO-defined MRG, so this analysis removes more patients than strictly necessary.", NUM$n_runx1_only, NUM$n_runx1_only_fully_tested)) %>%
    para("Software. All analyses used R with the packages survival, tidycmprsk, ggsurvfit and tidyverse. Tests were two-sided and we did not adjust for multiple testing.") %>%
    body_add_break() %>%
    para("Table S1. Mutation frequencies per gene in AML-MRG and AML-MRC.", "heading 2") %>% body_add_flextable(ft(tableS1)) %>%
    para("P values are from the chi-square test or, when an expected count was below 5, the Fisher exact test.") %>%
    body_add_break() %>%
    para("Table S2. Association of AML-MRG (versus AML-MRC) with CRc, OS and RFS across model specifications.", "heading 2") %>% body_add_flextable(ft(tableS2)) %>%
    para("The primary model contains induction regimen, age, sex and ECOG performance status. Each row names what was added or which patients were analyzed. N is the number of patients, Events the number of patients with CRc, deaths, or RFS events.") %>%
    body_add_break() %>%
    para("Table S3. Overall survival by transplantation status.", "heading 2") %>% body_add_flextable(ft(tableS3)) %>%
    para("N and medians are given as AML-MRG versus AML-MRC.") %>%
    para("Table S4. Competing-risk analysis among patients with CRc after induction.", "heading 2") %>% body_add_flextable(ft(tableS4)) %>%
    para("Subdistribution hazard ratios are for AML-MRG versus AML-MRC, adjusted for induction regimen, age, ECOG performance status and TP53.") %>%
    body_add_break() %>% para("Supplementary figures", "heading 2")
  doc <- fig(doc, "FigureS1_OS_by_qualifying_route.png", 5.6, 4.6, "Figure S1. Overall survival from diagnosis in AML-MRG and in AML-MRC split by qualifying route. Patients with antecedent MDS or MDS/MPN are shown in one group whether or not they also carried MR-defining cytogenetics. Shaded bands are 95% confidence intervals.")
  doc <- fig(doc, "FigureS2_excluding_RUNX1_only.png", 7.2, 3.9, sprintf("Figure S2. Overall survival (A) and relapse-free survival after CRc (B) after excluding the %s AML-MRG patients whose only MRG was RUNX1. Hazard ratios are adjusted for induction regimen, age, sex, ECOG performance status and TP53.", NUM$n_runx1_only))
  doc <- fig(doc, "FigureS3_OS_by_group_and_induction.png", 5.4, 4.6, "Figure S3. Overall survival from diagnosis by disease group and induction regimen. Hazard ratios compare AML-MRG with AML-MRC within each regimen, adjusted for age, sex, ECOG performance status and TP53. The interaction P value tests whether the group difference depends on the regimen.")
  print(doc, target = file.path(out, "Supplementary_Appendix.docx"))
}

cat("Done. Numbers:", length(NUM), "| tables and figures written to", out, "\n")
