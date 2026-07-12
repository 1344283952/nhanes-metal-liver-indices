# ============================================
# / 10b_rcs_apri.R
# RCS non-linearity test on log-APRI (mirrors 10_rcs_metals.R which tests log-FIB-4).
# Purpose: the Se age-artefact reading uses the LINEAR APRI null; because Se is strongly
# non-linear on FIB-4 (U-shape), we must check whether that non-linearity ALSO flattens
# on the age-free APRI. If Se's spline is non-significant on APRI too, the age-driven
# reading holds on both linear and non-linear terms; if it persists, we soften.
# Outcome: log(APRI). Full cohort (drink dropped), survey-weighted, same method as 10_rcs.
# ============================================
set.seed(20260516)
suppressPackageStartupMessages({ library(dplyr); library(survey); library(splines) })
options(survey.lonely.psu = "adjust")
load("data/processed/nhanes_final.RData")
nhanes_final$apri_log <- log(pmax((nhanes_final$ast_unl/40)/nhanes_final$LBXPLTSI*100, 0.01))
cov_pre <- c("age", "RIAGENDR", "race", "INDFMPIR", "education", "smoke")  # drink dropped → full cohort
metals <- c("LBXBPB","LBXBCD","LBXTHG","LBXBSE","LBXBMN")
knots_per_metal <- list(LBXBPB=4, LBXBCD=4, LBXTHG=4, LBXBSE=5, LBXBMN=4)
res <- list()
for (m in metals) {
  df_m <- nhanes_final %>% select(any_of(c("apri_log", m, cov_pre, "wt_pooled","SDMVPSU","SDMVSTRA"))) %>%
    filter(if_all(everything(), ~ !is.na(.)))
  df_m[[paste0(m,"_log")]] <- log(df_m[[m]])
  des_m <- svydesign(ids=~SDMVPSU, strata=~SDMVSTRA, weights=~wt_pooled, data=df_m, nest=TRUE)
  ns_df <- knots_per_metal[[m]] - 1L
  cov_str <- paste(cov_pre, collapse=" + ")
  f_rcs <- as.formula(sprintf("apri_log ~ splines::ns(%s_log, df=%d) + %s", m, ns_df, cov_str))
  f_lin <- as.formula(sprintf("apri_log ~ %s_log + %s", m, cov_str))
  fit_rcs <- svyglm(f_rcs, design=des_m); fit_lin <- svyglm(f_lin, design=des_m)
  a <- tryCatch(anova(fit_lin, fit_rcs, method="Wald"), error=function(e) NULL)
  pval <- tryCatch(as.numeric(a$p), error=function(e) NA)
  cat(sprintf("[%s] APRI n=%d  p_nonlin=%.4g\n", m, nrow(df_m), pval))
  res[[m]] <- data.frame(metal=m, outcome="APRI", knots=knots_per_metal[[m]], n=nrow(df_m), p_nonlin=pval)
}
out <- do.call(rbind, res)
out$p_nonlin_BH <- p.adjust(out$p_nonlin, method="BH")
write.csv(out, "output/tables/rcs_apri_pvalues.csv", row.names=FALSE)
cat("\nsaved output/tables/rcs_apri_pvalues.csv\n"); print(out)
