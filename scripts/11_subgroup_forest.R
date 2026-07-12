# ============================================
# / 11_subgroup_forest.R — 9-subgroup × 5-metal × 2-outcome forest plot
#
# Per ( explicit pre-specification):
# 9 subgroups: sex / age_group / race / education / DM / HTN / PIR_tertile / smoke / drink
# Outcomes: all-cause Cox + cardiometabolic Fine-Gray
# FDR family: subgroup family separately at BH q=0.05 (Bender & Lange 2001 )
# ============================================

set.seed(20260516)
suppressPackageStartupMessages({
  library(dplyr); library(survey); library(survival)
})
cat("========================================\n")
cat("9-subgroup forest (5 metals × 2 outcomes × 9 strata)\n")
cat("========================================\n\n")

load("data/processed/nhanes_design.RData")
load("data/processed/nhanes_final.RData")

# Define subgroup strata ( : explicit pre-specification)
df <- nhanes_final %>%
  filter(ELIGSTAT == 1, !is.na(PERMTH_EXM)) %>%
  mutate(
    sex_strata = factor(ifelse(RIAGENDR == 1, "Male", "Female")),
    age_strata = factor(ifelse(age < 60, "<60", ">=60")),
    race_strata = factor(case_when(
      race == "Non-Hispanic White" ~ "NH White",
      race == "Non-Hispanic Black" ~ "NH Black",
      race == "Mexican American" ~ "Mexican-American",
      TRUE ~ "Other"
    )),
    edu_strata = factor(case_when(
      education %in% c("Less than HS", "HS/GED") ~ "<=HS",
      TRUE ~ ">HS"
    )),
    dm_strata = factor(ifelse(diabetes == 1, "DM", "no DM")),
    htn_strata = factor(ifelse(hypertension == 1, "HTN", "no HTN")),
    pir_strata = factor(case_when(
      INDFMPIR < 1.30 ~ "Low (<1.30)",
      INDFMPIR < 3.50 ~ "Mid (1.30-3.50)",
      TRUE ~ "High (>=3.50)"
    )),
    smoke_strata = factor(ifelse(smoke == "Ever", "ever-smoker", "never-smoker")),
    drink_strata = factor(ifelse(drink == "Yes", "drinker", "non-drinker")),
    time = PERMTH_EXM,
    dead_all = as.integer(MORTSTAT == 1),
    dead_cm = as.integer(MORTSTAT == 1 & UCOD_LEADING %in% c(1, 5, 7))
  )

subgroups <- c("sex_strata", "age_strata", "race_strata", "edu_strata",
               "dm_strata", "htn_strata", "pir_strata", "smoke_strata", "drink_strata")
metals <- c("LBXBPB", "LBXBCD", "LBXTHG", "LBXBSE", "LBXBMN")

# M2 covariates (excluding the strata variable itself)
# NOTE : dropped `drink` (~70% NA) and `LBDLDL` (~69% NA in 1999-2018 pool)
# from per-subgroup model — complete-case filtering caused singular design matrix
# and ALL subgroup fits returned NULL. These two covariates are retained in primary
# 07_cox_models.R (which uses MICE imputation); subgroup forest is exploratory.
cov_M2_base <- c("age", "RIAGENDR", "race", "INDFMPIR", "education",
                 "bmi", "smoke", "LBXGH",
                 "sbp", "dbp", "diabetes", "hypertension")

results <- list()
for (sg in subgroups) {
  cat(sprintf("\n[%s] Subgroup analysis ...\n", sg))
  levs <- levels(df[[sg]])
  if (length(levs) < 2) {cat("  SKIP: less than 2 levels\n"); next}
  for (lev in levs) {
    df_sub <- df %>% filter(.data[[sg]] == lev) %>% droplevels()
    if (nrow(df_sub) < 200) {cat(sprintf("  SKIP %s=%s: n=%d\n", sg, lev, nrow(df_sub))); next}
    n_events <- sum(df_sub$dead_all, na.rm = TRUE)
    if (n_events < 30) {cat(sprintf("  SKIP %s=%s: events=%d (<30 EPV insufficient)\n", sg, lev, n_events)); next}
    des_sub <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_pooled,
                         data = df_sub, nest = TRUE)
    for (m in metals) {
      cov_keep <- setdiff(cov_M2_base, sg) # don't adjust for the stratifying var itself
 # also drop underlying covariate when stratifying by *_strata (only 1 level in subgroup)
      strata_to_underlying <- c(sex_strata="RIAGENDR", age_strata="age", race_strata="race",
                                edu_strata="education", dm_strata="diabetes", htn_strata="hypertension",
                                pir_strata="INDFMPIR", smoke_strata="smoke", drink_strata="drink")
      if (sg %in% names(strata_to_underlying)) {
        cov_keep <- setdiff(cov_keep, strata_to_underlying[[sg]])
      }
      cov_keep <- intersect(cov_keep, names(df_sub))
      f <- as.formula(paste0("Surv(time, dead_all) ~ scale(log(", m, ")) + ",
                              paste(cov_keep, collapse = " + ")))
      fit <- tryCatch(svycoxph(f, design = des_sub),
                      error = function(e) {
                        cat(sprintf("    ERR %s=%s %s: %s\n", sg, lev, m, conditionMessage(e)))
                        NULL
                      })
      if (!is.null(fit)) {
        s <- summary(fit)$coefficients
        ci <- summary(fit)$conf.int
        results[[paste(sg, lev, m, "allcause", sep="|")]] <- data.frame(
          subgroup = sg, stratum = lev, metal = m, outcome = "all-cause",
          HR = ci[1, "exp(coef)"],
          lci = ci[1, "lower .95"], uci = ci[1, "upper .95"],
          p = s[1, "Pr(>|z|)"], n_stratum = nrow(df_sub),
          events = fit$nevent, stringsAsFactors = FALSE)
      }
    }
  }
}
res_df <- do.call(rbind, results)

# FDR within subgroup family per Bender & Lange 2001 (separately from primary)
if (!is.null(res_df) && nrow(res_df) > 0) {
  res_df <- res_df %>% mutate(p_BH_subgroup = p.adjust(p, method = "BH"))
}
cat(sprintf("\nTotal subgroup × metal × outcome rows: %d\n", nrow(res_df)))

# Save
if (!dir.exists("output/tables")) dir.create("output/tables", recursive = TRUE)
write.csv(res_df, "output/tables/subgroup_forest_data.csv", row.names = FALSE)
save(res_df, file = "output/tables/subgroup_forest_results.RData")

cat("\n保存:\n")
cat("  output/tables/subgroup_forest_data.csv (9 subgroups × 5 metals × 1 outcome)\n")
cat("  output/tables/subgroup_forest_results.RData\n")
cat("\nDONE 11_subgroup_forest.R\n")
