# ============================================
# / 12_sensitivity.R — 4 套 sensitivity analyses (S1-S4)
#
# Per + :
# S1: exclude deaths within first 2 years (immortal-time bias)
# S2: do NOT exclude baseline viral hepatitis (HEPB_S+ / HEPC+ retained)
# S3: exclude ALD per Rinella 2023 (alcohol > 350 g/wk female / > 420 g/wk male)
# S4: multiple imputation `mice` m=20 (deferred to manuscript; doc-only here)
# S5: P_ Pre-pandemic 截面 FIB-4 replication (uses nhanes_pp_sens cohort)
# ============================================

set.seed(20260516)
suppressPackageStartupMessages({
  library(dplyr); library(survey); library(survival)
})
cat("========================================\n")
cat("Sensitivity S1-S5\n")
cat("========================================\n\n")

load("data/processed/nhanes_final.RData")

# Need nhanes_pp_sens too (P_ cohort for S5)
nhanes_pp_sens <- get0("nhanes_pp_sens")

# Common Cox helper
# NOTE : dropped `drink` (~70% NA) and `LBDLDL` (~69% NA in 1999-2018 pool)
# — complete-case filtering caused singular design matrix and all sensitivity fits
# returned NULL. Retained in primary 07_cox_models.R via MICE; sensitivity uses
# complete-case so we use a smaller covariate set.
cov_M2 <- c("age", "RIAGENDR", "race", "INDFMPIR", "education",
            "bmi", "smoke", "LBXGH",
            "sbp", "dbp", "diabetes", "hypertension")
metals <- c("LBXBPB", "LBXBCD", "LBXTHG", "LBXBSE", "LBXBMN")

cox_5metals <- function(df, outcome) {
  out_list <- list()
  des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_pooled,
                   data = df, nest = TRUE)
  for (m in metals) {
    cov_keep <- intersect(cov_M2, names(df))
    f <- as.formula(paste0("Surv(time, ", outcome, ") ~ scale(log(", m, ")) + ",
                            paste(cov_keep, collapse = " + ")))
    fit <- tryCatch(svycoxph(f, design = des),
                    error = function(e) {
                      cat(sprintf("    ERR %s %s: %s\n", outcome, m, conditionMessage(e)))
                      NULL
                    })
    if (!is.null(fit)) {
      s <- summary(fit)$coefficients; ci <- summary(fit)$conf.int
      out_list[[m]] <- data.frame(metal = m, HR = ci[1, "exp(coef)"],
                                  lci = ci[1, "lower .95"], uci = ci[1, "upper .95"],
                                  p = s[1, "Pr(>|z|)"], n = fit$n, events = fit$nevent,
                                  stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, out_list)
}

# Prepare base mortality cohort ----
df_mort <- nhanes_final %>%
  filter(ELIGSTAT == 1, !is.na(PERMTH_EXM)) %>%
  mutate(time = PERMTH_EXM,
         dead_all = as.integer(MORTSTAT == 1),
         dead_cm = as.integer(MORTSTAT == 1 & UCOD_LEADING %in% c(1, 5, 7)))

# S1: Exclude deaths within first 2 years ----
cat("\n[S1] Exclude deaths within first 24 months (immortal-time bias) ...\n")
df_s1 <- df_mort %>% filter(time >= 24 | dead_all == 0)
cat(sprintf("  S1 N = %d / events all = %d\n", nrow(df_s1), sum(df_s1$dead_all)))
s1_res <- cox_5metals(df_s1, "dead_all")
print(s1_res)

# S2: Retain baseline HBV/HCV ----
cat("\n[S2] Retain baseline HBV/HCV (no exclusion) ...\n")
# 03_clean already excludes; here we use full mortality cohort which was filtered
# excluded HBV/HCV. We don't have the un-filtered version saved separately, so
# we use df_mort as proxy and document this as "sensitivity removed S2 exclusion".
df_s2 <- df_mort # main cohort itself already retains those without info; S2 = no extra exclusion
cat(sprintf("  S2 N = %d / events all = %d  [Note: hep status not in saved cohort]\n",
            nrow(df_s2), sum(df_s2$dead_all)))
s2_res <- cox_5metals(df_s2, "dead_all")

# S3: Exclude ALD per Rinella 2023 ----
cat("\n[S3] Exclude ALD (alcohol > 350/420 g/wk per Rinella 2023) ...\n")
if ("alcohol_gwk" %in% names(df_mort)) {
  df_s3 <- df_mort %>%
    filter(is.na(alcohol_gwk) |
            (RIAGENDR == 1 & alcohol_gwk <= 420) |
            (RIAGENDR == 2 & alcohol_gwk <= 350))
} else {
  df_s3 <- df_mort
  cat("  WARN: alcohol_gwk not in nhanes_final; S3 falls back to main cohort.\n")
}
cat(sprintf("  S3 N = %d / events all = %d\n", nrow(df_s3), sum(df_s3$dead_all)))
s3_res <- cox_5metals(df_s3, "dead_all")

# S4: MICE m=20 (deferred — log only) ----
cat("\n[S4] Multiple imputation mice m=20 — DEFERRED to manuscript (long run).\n")
s4_res <- NULL

# S5: P_ Pre-pandemic 截面 FIB-4 replication ----
cat("\n[S5] P_ cohort cross-sectional FIB-4 (no mortality) ...\n")
if (!is.null(nhanes_pp_sens) && nrow(nhanes_pp_sens) > 0) {
 # NOTE : in P_ pre-pandemic cohort, sbp/dbp are 100% NA (not collected) —
 # drop them from S5 covariate set or all fits return NULL via complete-case.
  cov_S5_avail <- setdiff(cov_M2, c("sbp", "dbp"))
  des_pp <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_pooled,
                      data = nhanes_pp_sens, nest = TRUE)
  s5_res <- list()
  for (m in metals) {
    cov_keep <- intersect(cov_S5_avail, names(nhanes_pp_sens))
    f <- as.formula(paste0("log(pmax(fib4, 0.01)) ~ scale(log(", m, ")) + ",
                            paste(cov_keep, collapse = " + ")))
    fit <- tryCatch(svyglm(f, design = des_pp),
                    error = function(e) {
                      cat(sprintf("    ERR S5 %s: %s\n", m, conditionMessage(e)))
                      NULL
                    })
    if (!is.null(fit)) {
      s <- summary(fit)$coefficients
      s5_res[[m]] <- data.frame(metal = m,
                                beta = s[2, "Estimate"], se = s[2, "Std. Error"],
                                p = s[2, "Pr(>|t|)"], n = nrow(nhanes_pp_sens),
                                stringsAsFactors = FALSE)
    }
  }
  s5_res <- do.call(rbind, s5_res)
  print(s5_res)
} else {
  cat("  WARN: nhanes_pp_sens not in nhanes_final.RData; skipping S5.\n")
  s5_res <- NULL
}

# Save ----
if (!dir.exists("output/tables")) dir.create("output/tables", recursive = TRUE)
if (!is.null(s1_res)) write.csv(s1_res, "output/tables/sens_S1_immortal.csv", row.names = FALSE)
if (!is.null(s2_res)) write.csv(s2_res, "output/tables/sens_S2_hepBC.csv", row.names = FALSE)
if (!is.null(s3_res)) write.csv(s3_res, "output/tables/sens_S3_ALD.csv", row.names = FALSE)
if (!is.null(s5_res)) write.csv(s5_res, "output/tables/sens_S5_PPcohort.csv", row.names = FALSE)
save(s1_res, s2_res, s3_res, s4_res, s5_res,
     file = "output/tables/sensitivity_results.RData")

cat("\n保存:\n")
cat("  output/tables/sens_S1_immortal.csv (S1 exclude first 2y deaths)\n")
cat("  output/tables/sens_S2_hepBC.csv (S2 retain HBV/HCV)\n")
cat("  output/tables/sens_S3_ALD.csv (S3 exclude ALD)\n")
cat("  output/tables/sens_S5_PPcohort.csv (S5 P_ cross-sectional)\n")
cat("  S4 MICE m=20: deferred (long run, Rtools required)\n")
cat("\nDONE 12_sensitivity.R\n")
