# ============================================
# / 05_table1.R — Baseline characteristics ( rewrite)
#
# fixes ():
# 删除对 `metal_sum_z` 的引用 ( 已从 03_clean 删除, ntile(NULL) → 全 NA)
# Sheet 1 暴露分层改 LBXBPB Q4 (placeholder for qgcomp$psi, W4 后替换)
# 不再用 `dplyr::coalesce(WTMEC2YR, WTMECPRP) / 5` (违反 NCHS Series 2 No. 190)
# 直接读 03_clean 已算好的 `wt_pooled` 列 (per templates/_shared/pooled_weight.R)
# Sheet 3 FIB-4 stratification 改用 `fib4_advanced_aged` (PRIMARY, McPherson 2017)
# 替代 legacy `fib4_advanced` (1.30 cut-off)
#
# 3 sheets:
# Sheet 1 "by_metal_LBXBPB_Q4" — Pb quartile (qgcomp$psi placeholder)
# Sheet 2 "by_MetALD" — Rinella 2023 4-group
# Sheet 3 "by_FIB4_age_adj" — McPherson 2017 age-adjusted advanced
# ============================================

library(survey); library(tableone); library(openxlsx); library(dplyr)

set.seed(20260516) # 全 pipeline 一致 seed

cat("========================================\n")
cat("05_table1 — rewrite (LBXBPB-Q4 + MetALD + FIB-4 age-adj)\n")
cat("========================================\n\n")

load("data/processed/nhanes_design.RData")
load("data/processed/nhanes_final.RData")

# 卫生检查: 必备列必须在 nhanes_final 中, wt_pooled 必须 03_clean 已算好 ---
required_cols <- c("wt_pooled", "SDMVPSU", "SDMVSTRA",
                   "LBXBPB", "metald_group", "fib4_advanced_aged")
missing_cols <- setdiff(required_cols, names(nhanes_final))
if (length(missing_cols) > 0) {
  stop(sprintf("nhanes_final 缺少必备列 (/2 fix 后): %s",
               paste(missing_cols, collapse = ", ")))
}

# 构建 strata 标签（在 nhanes_final 上直接造列，不重算 weight） ---
# Sheet 1: LBXBPB quartile (placeholder for qgcomp$psi, to be replaced post-W4)
nhanes_final <- nhanes_final %>%
  mutate(
    pb_q_lbl = factor(
      paste0("Q", ntile(LBXBPB, 4)),
      levels = c("Q1", "Q2", "Q3", "Q4")
    ),
    fib4_age_lbl = factor(
      ifelse(fib4_advanced_aged == 1,
             "Advanced (age-adj+)", "Low/intermediate"),
      levels = c("Low/intermediate", "Advanced (age-adj+)")
    )
  )

# 主 design (直接读 wt_pooled, NOT coalesce/N) ---
design_t1 <- svydesign(
  ids     = ~SDMVPSU,
  strata  = ~SDMVSTRA,
  weights = ~wt_pooled,
  data    = nhanes_final,
  nest    = TRUE
)

# Table 1 变量集 ---
t1_vars <- c("age", "RIAGENDR", "race", "education", "marital",
             "pir", "bmi", "smoke", "drink",
             "LBXSATSI", "LBXSASSI", "LBDSALSI", "LBXPLTSI",
             "fib4", "fib4_advanced_aged",
             "hfs", "hfs_high",
             "LBXGH", "LBXGLU", "homa_ir", "diabetes", "hypertension",
             "LBXBPB", "LBXBCD", "LBXTHG", "LBXBSE", "LBXBMN",
             "fli", "steatosis", "alcohol_gwk",
             "selfreport_liver", "mort_allcause", "mort_cm")
factor_vars <- c("RIAGENDR", "race", "education", "marital", "smoke", "drink",
                 "fib4_advanced_aged", "hfs_high",
                 "diabetes", "hypertension",
                 "steatosis", "selfreport_liver",
                 "mort_allcause", "mort_cm")

# 仅保留实际存在的列, 避免 svyCreateTableOne 报错
t1_vars     <- intersect(t1_vars, names(nhanes_final))
factor_vars <- intersect(factor_vars, t1_vars)

# ============================================
# Sheet 1: by Pb quartile (placeholder for qgcomp$psi)
# ============================================
cat("--- Sheet 1: by_metal_LBXBPB_Q4 (placeholder for qgcomp$psi, W4 后替换) ---\n")
t1a <- svyCreateTableOne(vars = t1_vars, factorVars = factor_vars,
                         strata = "pb_q_lbl", data = design_t1,
                         test = TRUE, smd = TRUE)
t1a_mat <- print(t1a, showAllLevels = TRUE, smd = TRUE, printToggle = FALSE,
                 contDigits = 2, catDigits = 1, missing = TRUE)

# ============================================
# Sheet 2: by MetALD 4-group (Rinella 2023)
# ============================================
cat("\n--- Sheet 2: by_MetALD (Rinella 2023 4-group; NA 行 + 空 level 剔除) ---\n")
# cohort 中 Cryptogenic steatosis N=0 (CAP ≥ 275 + 全 cm_risk + 极低酒精 = 极罕见),
# svyCreateTableOne → svyquantile 在空 stratum 上会 "need at least two non-NA values" fail.
# 用 droplevels 移除 N=0 的 level, 并 filter 出 N < 30 的 stratum.
nhanes_metald <- nhanes_final %>%
  filter(!is.na(metald_group)) %>%
  mutate(metald_group = droplevels(factor(metald_group)))
# 检查每个 stratum 的 N, drop < 30 的 (svyquantile 在 N < 30 时不稳定)
metald_n <- table(nhanes_metald$metald_group)
keep_levels <- names(metald_n)[metald_n >= 30]
nhanes_metald <- nhanes_metald %>%
  filter(metald_group %in% keep_levels) %>%
  mutate(metald_group = droplevels(factor(metald_group)))
cat(sprintf("  MetALD strata kept (N >= 30): %s\n",
            paste(keep_levels, collapse = ", ")))
cat(sprintf("  MetALD sheet analytic N: %d\n", nrow(nhanes_metald)))

design_metald <- svydesign(
  ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_pooled,
  data = nhanes_metald, nest = TRUE
)
t1b <- svyCreateTableOne(vars = t1_vars, factorVars = factor_vars,
                         strata = "metald_group", data = design_metald,
                         test = TRUE, smd = TRUE)
t1b_mat <- print(t1b, showAllLevels = TRUE, smd = TRUE, printToggle = FALSE,
                 contDigits = 2, catDigits = 1, missing = TRUE)

# ============================================
# Sheet 3: by FIB-4 age-adjusted (PRIMARY, McPherson 2017)
# ============================================
cat("\n--- Sheet 3: by_FIB4_age_adj (PRIMARY: <65 cut 1.30; ≥65 cut 2.0) ---\n")
nhanes_fib <- nhanes_final %>% filter(!is.na(fib4_advanced_aged))
design_fib <- svydesign(
  ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_pooled,
  data = nhanes_fib, nest = TRUE
)
t1c <- svyCreateTableOne(vars = t1_vars, factorVars = factor_vars,
                         strata = "fib4_age_lbl", data = design_fib,
                         test = TRUE, smd = TRUE)
t1c_mat <- print(t1c, showAllLevels = TRUE, smd = TRUE, printToggle = FALSE,
                 contDigits = 2, catDigits = 1, missing = TRUE)

# ============================================
# 写 xlsx (3 sheets)
# ============================================
wb <- createWorkbook()
addWorksheet(wb, "by_metal_LBXBPB_Q4")
writeData(wb, "by_metal_LBXBPB_Q4", t1a_mat, rowNames = TRUE)
addWorksheet(wb, "by_MetALD")
writeData(wb, "by_MetALD", t1b_mat, rowNames = TRUE)
addWorksheet(wb, "by_FIB4_age_adj")
writeData(wb, "by_FIB4_age_adj", t1c_mat, rowNames = TRUE)

if (!dir.exists("output/tables")) dir.create("output/tables", recursive = TRUE)
saveWorkbook(wb, "output/tables/table1.xlsx", overwrite = TRUE)
cat("\n已保存 output/tables/table1.xlsx (3 sheets: by_metal_LBXBPB_Q4 / by_MetALD / by_FIB4_age_adj)\n")
cat("========================================\n")
