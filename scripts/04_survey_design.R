# ============================================
# / 04_survey_design.R ( fixes)
#
# fixes:
# 主 design 从 nhanes_final (主 cohort 2011-2018) 取, 不含 P_
# Pooled weight 用 _shared/pooled_weight.R 已在 03_clean 算好为 wt_pooled
# design_pp_sens 单独 for P_ S5 sensitivity (截面 FIB-4 only)
# Mortality design 同 main (cohort 已是 2011-2018, 仅过滤 ELIGSTAT==1)
# ============================================

library(survey); library(dplyr)

cat("========================================\n")
cat("04_survey_design (— Plan C, P_ 截面 sensitivity)\n")
cat("========================================\n\n")

load("data/processed/nhanes_final.RData")

# 1. design_main: 主分析 cohort (NHANES 2011-2018, 4 cycles, no P_)
design_main <- svydesign(
  ids     = ~SDMVPSU,
  strata  = ~SDMVSTRA,
  weights = ~wt_pooled,
  data    = nhanes_final,
  nest    = TRUE
)
cat(sprintf("design_main (2011-2018, NO P_): %d rows\n", nrow(nhanes_final)))

# 2. design_mort: Cox 主分析 (cohort 同 main, 仅 ELIGSTAT==1 filter)
design_mort <- svydesign(
  ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_pooled,
  data = df_mort, nest = TRUE
)
cat(sprintf("design_mort: %d rows / events all=%d / cm=%d\n",
            nrow(df_mort),
            sum(df_mort$mort_allcause, na.rm=TRUE),
            sum(df_mort$mort_cm, na.rm=TRUE)))

# 3. design_hfs: HFS-eligible (fasting subsample), use SAF weight
df_hfs <- nhanes_final %>% filter(!is.na(hfs))
design_hfs <- svydesign(
  ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_saf_pooled,
  data = df_hfs, nest = TRUE
)
cat(sprintf("design_hfs (fasting subsample with HFS): %d rows\n", nrow(df_hfs)))

# 4. design_metald: with steatosis classified (MASLD/MetALD/ALD)
df_metald <- nhanes_final %>% filter(!is.na(metald_group),
                                      metald_group != "No steatosis")
design_metald <- svydesign(
  ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_pooled,
  data = df_metald, nest = TRUE
)
cat(sprintf("design_metald (steatosis-having only): %d rows\n", nrow(df_metald)))

# 5. design_pp_sens: S5 sensitivity (P_ Pre-pandemic 截面 only)
design_pp_sens <- svydesign(
  ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_pooled,
  data = nhanes_pp_sens, nest = TRUE
)
cat(sprintf("design_pp_sens (P_ 截面 S5 sensitivity): %d rows\n",
            nrow(nhanes_pp_sens)))

save(design_main, design_mort, design_hfs, design_metald, design_pp_sens,
     file = "data/processed/nhanes_design.RData")
cat("\n已保存 data/processed/nhanes_design.RData (5 个 design)\n")
cat("========================================\n")
