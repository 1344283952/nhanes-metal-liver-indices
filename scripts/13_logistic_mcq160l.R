# ============================================
# / 13_logistic_mcq160l.R — MCQ160L self-reported liver disease (quaternary outcome)
#
# Per : 5 metals → MCQ160L logistic OR
# 全 cohort N ≈ 12-15k, outcome rate ≈ 3-5% (low — 604 / 13,172 ≈ 4.6%)
# M0 / M1 / M2 / M3 covariate rotation; BH-FDR within outcome family
# ============================================

set.seed(20260516)
suppressPackageStartupMessages({
  library(dplyr); library(survey)
})
cat("========================================\n")
cat("MCQ160L self-reported liver disease (5 metals × 4 models)\n")
cat("========================================\n\n")

load("data/processed/nhanes_design.RData")   # design_main
load("data/processed/nhanes_final.RData")

# Check MCQ160L: typically coded 1=Yes, 2=No, 7/9=missing, NA=missing
df <- nhanes_final %>%
  mutate(mcq160l_yes = case_when(
    !is.na(MCQ160L) & MCQ160L == 1 ~ 1L,
    !is.na(MCQ160L) & MCQ160L == 2 ~ 0L,
    TRUE ~ NA_integer_
  )) %>%
  filter(!is.na(mcq160l_yes))
cat(sprintf("Analytic N = %d, MCQ160L yes = %d (%.1f%%)\n",
            nrow(df), sum(df$mcq160l_yes), 100 * mean(df$mcq160l_yes)))

des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_pooled,
                 data = df, nest = TRUE)

# Covariates (same as Cox)
cov_M1 <- c("age", "RIAGENDR", "race", "INDFMPIR", "education")
cov_M2 <- c(cov_M1, "bmi", "smoke", "drink", "LBXGH", "LBDLDL", "sbp", "dbp",
            "diabetes", "hypertension")
cov_M3 <- c(cov_M2, "LBXSCR")
cov_sets <- list(M0 = character(0), M1 = cov_M1, M2 = cov_M2, M3 = cov_M3)
metals <- c("LBXBPB", "LBXBCD", "LBXTHG", "LBXBSE", "LBXBMN")

results <- list()
for (m in metals) {
  for (mod in names(cov_sets)) {
    cov_keep <- intersect(cov_sets[[mod]], names(df))
    rhs <- paste(c(sprintf("scale(log(%s))", m), cov_keep), collapse = " + ")
    f <- as.formula(paste("mcq160l_yes ~", rhs))
    fit <- tryCatch(svyglm(f, design = des, family = quasibinomial()),
                    error = function(e) {cat("  ERR", m, mod, ":", conditionMessage(e), "\n"); NULL})
    if (!is.null(fit)) {
      s <- summary(fit)$coefficients
      term1 <- rownames(s)[2]
 # svyglm quasibinomial: column is Pr(>|t|); svyglm gaussian: same.
 # But occasional quirky cases — robustly pull last numeric column as p.
      p_col <- if ("Pr(>|t|)" %in% colnames(s)) "Pr(>|t|)"
              else if ("Pr(>|z|)" %in% colnames(s)) "Pr(>|z|)"
              else colnames(s)[ncol(s)]
      p_val <- as.numeric(s[term1, p_col])
 # Fallback: compute from beta/se if still NaN
      if (is.na(p_val) || is.nan(p_val)) {
        z <- s[term1, "Estimate"] / s[term1, "Std. Error"]
        p_val <- 2 * pnorm(abs(z), lower.tail = FALSE)
      }
      results[[paste(m, mod, sep="_")]] <- data.frame(
        metal = m, model = mod, term = term1,
        beta = s[term1, "Estimate"], se = s[term1, "Std. Error"],
        OR = exp(s[term1, "Estimate"]),
        lci = exp(s[term1, "Estimate"] - 1.96 * s[term1, "Std. Error"]),
        uci = exp(s[term1, "Estimate"] + 1.96 * s[term1, "Std. Error"]),
        p = p_val,
        n = nrow(df),
        n_events = sum(df$mcq160l_yes),
        stringsAsFactors = FALSE)
    }
  }
}
res_df <- do.call(rbind, results)
if (nrow(res_df) > 0) {
  primary_M2 <- res_df %>% filter(model == "M2") %>%
    mutate(p_BH = p.adjust(p, method = "BH"))
  cat("\n[FDR] MCQ160L primary family (5 metals @ M2):\n")
  print(primary_M2)
} else primary_M2 <- res_df

# Save
if (!dir.exists("output/tables")) dir.create("output/tables", recursive = TRUE)
write.csv(res_df,      "output/tables/mcq160l_logistic.csv",      row.names = FALSE)
write.csv(primary_M2,  "output/tables/mcq160l_M2_BHFDR.csv",      row.names = FALSE)
save(res_df, primary_M2, file = "output/tables/mcq160l_results.RData")

cat("\n保存:\n")
cat("  output/tables/mcq160l_logistic.csv (5 metals × 4 models)\n")
cat("  output/tables/mcq160l_M2_BHFDR.csv (5 primary tests, BH q)\n")
cat("\nDONE 13_logistic_mcq160l.R\n")
