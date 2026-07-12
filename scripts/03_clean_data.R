# ============================================
# / 03_clean_data.R ( fixes)
# 输入: data/processed/nhanes_raw_merged.RData
# 输出: data/processed/nhanes_final.RData (含 nhanes_final + df_mort + nhanes_pp_sens)
#
# fixes :
# [NHANES] 主分析 cohort 改 2011-2018 (4 cycles), P_ 改 S5 sensitivity ()
# [Clinical] Hepamet HFS 用修订版 (albumin continuous), age categorical
# [Clinical] FIB-4 加 age-adjusted (≥65 用 2.0, McPherson 2017)
# [Stats] 删 metal_sum_z (unprincipled); W4 用 qgcomp$psi 作 integrated index
# [Clinical+Repro] MetALD 血压 bug fix — Step 6 先算 sbp/dbp 再传入 cm_risk_count
# [Repro] set.seed(20260516)
# [NHANES] Pooled weight 用 templates/_shared/pooled_weight.R 不用 coalesce/N
# [NHANES] FLI 改 3-level (Bedogni 2006)
# [Clinical] Diabetes 加 DIQ050/DIQ070 medication
# ============================================

library(dplyr); library(tidyr); library(purrr)

source("../../templates/_shared/fib4.R")
source("../../templates/_shared/hepamet_hfs.R")
source("../../templates/_shared/metald_classify.R")
source("../../templates/_shared/pooled_weight.R")
# shared modules wire-up
source("../../templates/_shared/var_aliases.R")    # apply_var_aliases() + coalesce_cols()
source("../../templates/_shared/cycle_config.R")   # make_cycle_spec() + cycle_years_vector() + validate_no_J_in_PP()
source("../../templates/_shared/diabetes_define.R") # diabetes_comprehensive() + detect_antidiabetic_rx()

set.seed(20260516) # 全 pipeline reproducibility seed

cat("========================================\n")
cat("清洗 + 变量构建 (: shared modules wired)\n")
cat("========================================\n\n")

load("data/processed/nhanes_raw_merged.RData")
cat(sprintf("原始合并: %d 行 × %d 列\n\n", nrow(nhanes_all), ncol(nhanes_all)))

flow <- list()
log_flow <- function(label, n) {
  cat(sprintf("  [流程] %-58s n = %d\n", label, n))
  flow[[length(flow) + 1]] <<- data.frame(step = label, n = n, stringsAsFactors = FALSE)
}
log_flow("原始合并表 (5 cycles, G/H/I/J + P_)", nrow(nhanes_all))

# Util (na_codes / zero_to_na 局部保留; coalesce_cols 由 var_aliases.R 提供)
na_codes <- function(x, codes) ifelse(x %in% codes, NA, x)
zero_to_na <- function(x) ifelse(!is.na(x) & x == 0, NA, x)

# Step 0: 跨周期变量统一 → 用 templates/_shared/var_aliases.R 集中维护
# ( / : 旧 inline coalesce 已 wire 到 shared module)
nhanes_all <- apply_var_aliases(nhanes_all)
# 现 nhanes_all 已含 canonical 列: hdl_mgdl, tg_mgdl, ast_unl, alt_unl, alb_gl,
# hba1c_pct, fpg_mgdl, diabetes_self/insulin/oralmed, ... (见 NHANES_VAR_ALIASES)
cat(sprintf("apply_var_aliases: canonical 列已生成 (hdl_mgdl/tg_mgdl/ast_unl/alt_unl/alb_gl/...)\n\n"))

# Step 1: 入选 — age ≥ 20 + 非妊娠 ( fix: 仅排除 RIDEXPRG==1
# 确认妊娠; RIDEXPRG==3 "无法判定" 是 missing-status 不是 pregnancy, 排除会引入
# selection bias — older / post-menopausal women 更可能未做 pregnancy lab → 排除
# 3 系统性偏向 younger cohort. 标准 NHANES 公开发表 convention: 仅排除 confirmed
# pregnancies (RIDEXPRG==1))
df <- nhanes_all %>% filter(RIDAGEYR >= 20)
log_flow("Age >= 20", nrow(df))
df <- df %>% filter(is.na(RIDEXPRG) | RIDEXPRG != 1)
log_flow("+ not pregnant (excl RIDEXPRG==1 only)", nrow(df))

# Step 2: PBCD 5 metals 完整 (PBCD 自 2007 起对所有 1+ 岁测量, 非 subsample)
df <- df %>% filter(
  !is.na(LBXBPB), !is.na(LBXBCD), !is.na(LBXTHG),
  !is.na(LBXBSE), !is.na(LBXBMN)
)
log_flow("+ PBCD 5 metals 完整 (Pb/Cd/Hg/Se/Mn)", nrow(df))

# Step 3: 肝功能 + CBC PLT (FIB-4 需)
df <- df %>% filter(
  !is.na(ast_unl), !is.na(alt_unl), !is.na(alb_gl), !is.na(LBXPLTSI)
)
log_flow("+ BIOPRO (AST/ALT/Alb) + CBC PLT", nrow(df))

# Step 4: Metals log-transform + z-score
# NOTE : metal_sum_z = sum(z) 是 unprincipled, 已删。
# W4 用 qgcomp$psi 作 integrated index; BKMR 用 5 个 metals 联合.
df <- df %>% mutate(
  ln_pb = log(pmax(LBXBPB, 0.01)),
  ln_cd = log(pmax(LBXBCD, 0.01)),
  ln_hg = log(pmax(LBXTHG, 0.01)),
  ln_se = log(pmax(LBXBSE, 0.01)),
  ln_mn = log(pmax(LBXBMN, 0.01))
)
# Save scale center/sd for downstream reproducibility ( )
scale_attrs <- list(
  pb = list(center = mean(df$ln_pb), scale = sd(df$ln_pb)),
  cd = list(center = mean(df$ln_cd), scale = sd(df$ln_cd)),
  hg = list(center = mean(df$ln_hg), scale = sd(df$ln_hg)),
  se = list(center = mean(df$ln_se), scale = sd(df$ln_se)),
  mn = list(center = mean(df$ln_mn), scale = sd(df$ln_mn))
)
df <- df %>% mutate(
  z_pb = (ln_pb - scale_attrs$pb$center) / scale_attrs$pb$scale,
  z_cd = (ln_cd - scale_attrs$cd$center) / scale_attrs$cd$scale,
  z_hg = (ln_hg - scale_attrs$hg$center) / scale_attrs$hg$scale,
  z_se = (ln_se - scale_attrs$se$center) / scale_attrs$se$scale,
  z_mn = (ln_mn - scale_attrs$mn$center) / scale_attrs$mn$scale,
  pb_q = ntile(LBXBPB, 4), cd_q = ntile(LBXBCD, 4),
  hg_q = ntile(LBXTHG, 4), se_q = ntile(LBXBSE, 4),
  mn_q = ntile(LBXBMN, 4)
)

# Step 5: FIB-4 + age-adjusted (McPherson 2017 ≥65 用 2.0)
df$fib4 <- calc_fib4(df$RIDAGEYR, df$ast_unl, df$alt_unl, df$LBXPLTSI)
df$fib4_cat <- fib4_category(df$fib4)
df$fib4_advanced <- fib4_binary_advanced(df$fib4)
df$fib4_advanced_aged <- fib4_advanced_age_adj(df$fib4, df$RIDAGEYR)
df$fib4_high <- fib4_high_risk(df$fib4)
# — : age-adj 改 PRIMARY (McPherson 2017)
# Legacy 1.30 cut-off 保留为 sensitivity (transparency); downstream 应引用 fib4_primary
df$fib4_primary <- df$fib4_advanced_aged  # PRIMARY (age-adj: <65 用 1.30, ≥65 用 2.0)
df$fib4_legacy  <- df$fib4_advanced       # SENSITIVITY (legacy 1.30 cut-off, all-ages)

# APRI (AST-to-Platelet Ratio Index, Wai 2003) — age-free 三角验证
# FIB-4 把 age 乘进结局; APRI 不含 age。两者同向阳 = AST 驱动的稳健肝指标信号
# (排除年龄嵌入假象); APRI null = FIB-4 信号来自 age/platelet 项。09b 做正式三角。
df$apri     <- (df$ast_unl / 40) / df$LBXPLTSI * 100  # AST_ULN=40 U/L; PLT 单位 10^9/L
df$apri_log <- log(pmax(df$apri, 0.01))
df$apri_high <- as.integer(df$apri >= 0.5)            # APRI≥0.5 显著纤维化 cut (Wai 2003)
cat(sprintf("\n  FIB-4 legacy ≥ 1.30 (sensitivity): %d (%.1f%%)\n",
            sum(df$fib4_legacy, na.rm=TRUE),
            100*mean(df$fib4_legacy, na.rm=TRUE)))
cat(sprintf("  FIB-4 age-adj advanced (PRIMARY, McPherson 2017): %d (%.1f%%)\n",
            sum(df$fib4_primary, na.rm=TRUE),
            100*mean(df$fib4_primary, na.rm=TRUE)))

# Step 6: 血压均值 (MOVED EARLIER — : MetALD cm_risk_count needs sbp/dbp)
df <- df %>% mutate(
  BPXSY1 = zero_to_na(BPXSY1), BPXSY2 = zero_to_na(BPXSY2),
  BPXSY3 = zero_to_na(BPXSY3), BPXSY4 = zero_to_na(BPXSY4),
  BPXDI1 = zero_to_na(BPXDI1), BPXDI2 = zero_to_na(BPXDI2),
  BPXDI3 = zero_to_na(BPXDI3), BPXDI4 = zero_to_na(BPXDI4)
) %>%
  rowwise() %>%
  mutate(
    sbp = mean(c(BPXSY2, BPXSY3, BPXSY4), na.rm = TRUE),
    dbp = mean(c(BPXDI2, BPXDI3, BPXDI4), na.rm = TRUE)
  ) %>%
  ungroup() %>%
  mutate(
    sbp = ifelse(is.nan(sbp), NA, sbp),
    dbp = ifelse(is.nan(dbp), NA, dbp)
  )

# Step 7: Hepamet HFS (fasting subsample)
df <- df %>% mutate(
  homa_ir = ifelse(!is.na(LBXIN) & !is.na(LBXGLU),
                   (LBXIN * LBXGLU) / 405, NA),
  sex_male = as.integer(RIAGENDR == 1),
  albumin_gdl = alb_gl / 10 # NHANES LBDSALSI 单位 g/L → g/dL
)
# Diabetes: — Wire diabetes_comprehensive() (ADA 2025, 7 criteria)
# ( : 旧 5-criteria inline 缺 OGTT + RXQ_RX antidiabetic drug detection)
# Step A: 从 RXQ_RX 长表抽 antidiabetic drug hits 并 left_join 到 df (CLAUDE.md pitfall #2)
if (exists("rx_all") && nrow(rx_all) > 0 && "RXDDRUG" %in% names(rx_all)) {
  rx_dm <- detect_antidiabetic_rx(rx_all)
  df <- df %>% left_join(rx_dm, by = "SEQN") %>%
    mutate(rx_diabetes_yes = ifelse(is.na(rx_diabetes_yes), FALSE, rx_diabetes_yes))
  cat(sprintf("  RXQ_RX antidiabetic drug detected (rx_diabetes_yes=TRUE): %d\n",
              sum(df$rx_diabetes_yes, na.rm = TRUE)))
} else {
  cat("  [警告] rx_all 缺失或无 RXDDRUG 列, 跳过 RXQ_RX drug detection\n")
}
# Step B: 7-criteria composite (DIQ010/050/070 + HbA1c + FPG + OGTT 2h + RXQ_RX)
df$diabetes_raw <- diabetes_comprehensive(df)    # 含 NA, sensitivity 保留
n_dm_na <- sum(is.na(df$diabetes_raw))
cat(sprintf("  Diabetes raw composite: yes=%d / no=%d / NA=%d\n",
            sum(df$diabetes_raw == 1, na.rm = TRUE),
            sum(df$diabetes_raw == 0, na.rm = TRUE),
            n_dm_na))
# NA→0 默认行为 logged 显式 (下游 cm_risk_count / HFS 需 0/1
# 二值, 不接受 NA; ADA 2025 实操中"all-NA inputs" 等价 no diabetes signal → 视为
# not-diabetic, but 必须 log 该假设以便 S-sensitivity 复核)
df$diabetes <- df$diabetes_raw
df$diabetes[is.na(df$diabetes)] <- 0L
df$diabetes <- as.integer(df$diabetes)
cat(sprintf("  Diabetes (ADA 2025 7-criteria composite, NA→0 recoded %d rows): %d (%.1f%%)\n",
            n_dm_na, sum(df$diabetes, na.rm = TRUE), 100 * mean(df$diabetes, na.rm = TRUE)))
cat(sprintf("    [sensitivity reserve] df$diabetes_raw 保留 NA (供 S-sensitivity 复核)\n"))
# Breakdown by criterion (供 Methods / supplement)
dm_brk <- diabetes_criteria_breakdown(df)
print(dm_brk)
df$hfs <- with(df, ifelse(
  !is.na(homa_ir) & !is.na(albumin_gdl),
  calc_hepamet_hfs(sex_male, RIDAGEYR, ast_unl, albumin_gdl,
                   LBXPLTSI, homa_ir, diabetes),
  NA
))
df$hfs_cat <- hepamet_category(df$hfs)
cat(sprintf("\n  HFS-eligible (fasting subsample): %d\n", sum(!is.na(df$hfs))))

# Step 8: FLI 3-level (Bedogni 2006) + MetALD (with FIXED sbp/dbp 传入)
fli_calc <- function(bmi, ggt, tg, waist) {
  ok <- !is.na(bmi) & !is.na(ggt) & !is.na(tg) & !is.na(waist) & tg > 0 & ggt > 0
  L <- ifelse(ok,
              0.953 * log(tg) + 0.139 * bmi + 0.718 * log(ggt) + 0.053 * waist - 15.745,
              NA)
  ifelse(is.na(L), NA, exp(L) / (1 + exp(L)) * 100)
}
df$fli <- fli_calc(df$BMXBMI, df$LBXSGTSI, df$tg_mgdl, df$BMXWAIST)
df$fli_3lvl <- fli_threelevel(df$fli)
df$steatosis <- ifelse(!is.na(df$fli), as.integer(df$fli >= 60), NA)
df$steatosis_indet <- as.integer(!is.na(df$fli) & df$fli >= 30 & df$fli < 60)

df$ALQ130 <- na_codes(df$ALQ130, c(77, 99, 777, 999))
df$alcohol_gwk <- alcohol_gwk_from_alq130(df$ALQ130)
df$sex_chr <- ifelse(df$sex_male == 1, "Male", "Female")
df$BPQ020_c <- na_codes(df$BPQ020, c(7, 9))
df$htn_med <- as.integer(!is.na(df$BPQ020_c) & df$BPQ020_c == 1)

# fix: 传入实际 sbp/dbp/htn_med，不再 NA placeholder
df$cm_risk_count <- count_cardiometabolic_risk(
  bmi = df$BMXBMI, waist = df$BMXWAIST, sex = df$sex_chr,
  fbg = df$LBXGLU, hba1c = df$LBXGH,
  t2d_yes = df$diabetes, t2d_med_yes = NA,  # 无 t2d-specific med 字段，DIQ050/070 已合并到 diabetes
  sbp = df$sbp, dbp = df$dbp,
  htn_med_yes = df$htn_med,
  tg = df$tg_mgdl, lipid_med_yes = NA,
  hdl = df$hdl_mgdl
)
df$metald_group <- metald_classify(df$steatosis, df$alcohol_gwk,
                                    df$sex_chr, df$cm_risk_count)

# Step 9: Outcome stack (mortality + MCQ160L)
df <- df %>% mutate(
  mort_allcause = ifelse(!is.na(MORTSTAT), as.integer(MORTSTAT == 1), NA),
  mort_cm = ifelse(!is.na(MORTSTAT),
                   as.integer(MORTSTAT == 1 & UCOD_LEADING %in% c(1, 5, 7)), NA),
  mort_cancer = ifelse(!is.na(MORTSTAT),
                       as.integer(MORTSTAT == 1 & UCOD_LEADING == 2), NA),
  mort_other = ifelse(!is.na(MORTSTAT),
                      as.integer(MORTSTAT == 1 & UCOD_LEADING == 10), NA),
  permth = ifelse(!is.na(PERMTH_EXM), PERMTH_EXM, PERMTH_INT)
)

df$MCQ160L <- na_codes(df$MCQ160L, c(7, 9))
df$selfreport_liver <- ifelse(df$MCQ160L %in% c(1, 2),
                               as.integer(df$MCQ160L == 1), NA)

# Step 10: 协变量
df <- df %>% mutate(
  DMDEDUC2 = na_codes(DMDEDUC2, c(7, 9)),
  DMDMARTL = na_codes(DMDMARTL, c(77, 99)),
  SMQ020   = na_codes(SMQ020, c(7, 9)),
  ALQ111   = na_codes(ALQ111, c(7, 9))
)
df <- df %>% mutate(
  age = RIDAGEYR,
  age_group = factor(case_when(
    age >= 20 & age < 40 ~ "20-39",
    age >= 40 & age < 60 ~ "40-59",
    age >= 60            ~ ">=60"
  ), levels = c("20-39", "40-59", ">=60")),
  race = factor(recode(as.character(RIDRETH1),
                       "1" = "Mexican American", "2" = "Other Hispanic",
                       "3" = "Non-Hispanic White", "4" = "Non-Hispanic Black",
                       "5" = "Other Race"),
                levels = c("Non-Hispanic White", "Non-Hispanic Black",
                           "Mexican American", "Other Hispanic", "Other Race")),
  education = factor(case_when(
    DMDEDUC2 %in% c(1, 2) ~ "Less than HS",
    DMDEDUC2 == 3 ~ "High school",
    DMDEDUC2 %in% c(4, 5) ~ "College or above"
  ), levels = c("Less than HS", "High school", "College or above")),
  marital = factor(case_when(
    DMDMARTL %in% c(1, 6) ~ "Married or partnered",
    DMDMARTL %in% c(2, 3, 4, 5) ~ "Not married"
  ), levels = c("Married or partnered", "Not married")),
  pir = INDFMPIR,
  pir_group = factor(case_when(
    pir <= 1.3 ~ "<=1.3", pir <= 3.5 ~ "1.3-3.5", pir > 3.5 ~ ">3.5"
  ), levels = c("<=1.3", "1.3-3.5", ">3.5")),
  bmi = BMXBMI,
  bmi_cat = factor(case_when(
    bmi < 25  ~ "<25", bmi < 30 ~ "25-29.9", bmi >= 30 ~ ">=30"
  ), levels = c("<25", "25-29.9", ">=30")),
  smoke = factor(case_when(
    SMQ020 == 2 ~ "Never", SMQ020 == 1 ~ "Ever"
  ), levels = c("Never", "Ever")),
  drink = factor(case_when(
    ALQ111 == 1 ~ "Yes", ALQ111 == 2 ~ "No"
  ), levels = c("No", "Yes")),
  hypertension = df$htn_med
)

# Step 11: Pre-pandemic split — ( )
# 主分析 cohort: 仅 NHANES 2011-2018 (4 cycles, NO P_) 避免 _J ⊂ P_ 双重计数
df_main <- df %>% filter(!is_prepandemic)
log_flow("主分析 cohort 候选 (2011-2018 only, 剔 P_)", nrow(df_main))

# Step 12: Pooled weight — wire cycle_config ( / )
# 主分析 = 2011-2018 (G/H/I/J), 不含 P_ (避免 J ⊂ P_ 双重计数)
cycles_main <- make_cycle_spec(year_range = 2011:2018, include_prepandemic = FALSE)
validate_no_J_in_PP(cycles_main) # 防御: 任何后续如错加 P_ 会 warning
cycle_years_main <- cycle_years_vector(cycles_main)
stopifnot(all(c("NHANES_2011_2012", "NHANES_2013_2014",
                "NHANES_2015_2016", "NHANES_2017_2018") %in% names(cycle_years_main)))
cat(sprintf("  cycle_years_main (from cycle_config.R): %s\n",
            paste(names(cycle_years_main), cycle_years_main, sep = "=", collapse = ", ")))
df_main$wt_pooled <- pooled_mec_weight(df_main, cycle_years_main)
df_main$wt_diet_pooled <- pooled_diet_weight(df_main, cycle_years_main)
df_main$wt_saf_pooled <- pooled_saf_weight(df_main, cycle_years_main)

# Step 13: 核心协变量完整 (drink/smoke NA 容忍)
core_cov_strict <- c("age", "race", "education", "pir", "bmi",
                     "RIAGENDR", "SDMVPSU", "SDMVSTRA")
n_before <- nrow(df_main)
df_main <- df_main %>% filter(if_all(all_of(core_cov_strict), ~ !is.na(.)))
log_flow(sprintf("最终核心协变量完整 (剔 %d)", n_before - nrow(df_main)), nrow(df_main))

# Step 14: Mortality cohort
df_mort <- df_main %>% filter(!is.na(ELIGSTAT), ELIGSTAT == 1)
log_flow("Mortality-linked cohort (2011-2018 ELIGSTAT==1)", nrow(df_mort))

# Step 15: P_ Pre-pandemic sensitivity subset (S5, 截面 only, separate analysis)
df_pp <- df %>% filter(is_prepandemic)
cycles_pp  <- make_cycle_spec(year_range = integer(0), include_prepandemic = TRUE)
cycle_years_pp <- cycle_years_vector(cycles_pp)
df_pp$wt_pooled <- pooled_mec_weight(df_pp, cycle_years_pp)
df_pp$wt_diet_pooled <- pooled_diet_weight(df_pp, cycle_years_pp)
df_pp$wt_saf_pooled <- pooled_saf_weight(df_pp, cycle_years_pp)
df_pp <- df_pp %>% filter(if_all(all_of(core_cov_strict), ~ !is.na(.)))
nhanes_pp_sens <- df_pp # S5 sensitivity cohort
log_flow("P_ Pre-pandemic sensitivity (S5 截面)", nrow(nhanes_pp_sens))

# Save + 汇总
nhanes_final <- df_main
cat("\n========================================\n")
cat(sprintf("最终样本 (主分析, 2011-2018): %d 行 × %d 列\n",
            nrow(nhanes_final), ncol(nhanes_final)))
cat(sprintf("  FIB-4 legacy ≥ 1.30 (sensitivity): %d (%.1f%%)\n",
            sum(nhanes_final$fib4_legacy, na.rm=TRUE),
            100*mean(nhanes_final$fib4_legacy, na.rm=TRUE)))
cat(sprintf("  FIB-4 age-adj advanced (PRIMARY, McPherson 2017): %d (%.1f%%)\n",
            sum(nhanes_final$fib4_primary, na.rm=TRUE),
            100*mean(nhanes_final$fib4_primary, na.rm=TRUE)))
cat(sprintf("  Diabetes (ADA 2025 composite): %d (%.1f%%)\n",
            sum(nhanes_final$diabetes, na.rm=TRUE),
            100*mean(nhanes_final$diabetes, na.rm=TRUE)))
cat(sprintf("  HFS-eligible (fasting): %d\n", sum(!is.na(nhanes_final$hfs))))
cat(sprintf("  HFS ≥ 0.47 high risk: %d\n",
            sum(nhanes_final$hfs >= 0.47, na.rm=TRUE)))
cat(sprintf("  Mortality cohort N: %d / events all-cause: %d / CM: %d\n",
            nrow(df_mort),
            sum(df_mort$mort_allcause, na.rm=TRUE),
            sum(df_mort$mort_cm, na.rm=TRUE)))
cat(sprintf("  Self-reported liver (MCQ160L): %d (%.1f%%)\n",
            sum(nhanes_final$selfreport_liver, na.rm=TRUE),
            100*mean(nhanes_final$selfreport_liver, na.rm=TRUE)))
cat(sprintf("\n  MetALD groups (fix: 血压传入 + cm_risk 不再低估):\n"))
print(table(nhanes_final$metald_group, useNA = "ifany"))
cat(sprintf("\n  P_ S5 sensitivity cohort N: %d\n", nrow(nhanes_pp_sens)))
cat(sprintf("========================================\n"))

if (!dir.exists("data/processed")) dir.create("data/processed", recursive = TRUE)
save(nhanes_final, df_mort, nhanes_pp_sens, mort_all, scale_attrs,
     file = "data/processed/nhanes_final.RData")
cat("已保存 data/processed/nhanes_final.RData\n")

if (!dir.exists("output/tables")) dir.create("output/tables", recursive = TRUE)
flow_df <- do.call(rbind, flow)
write.csv(flow_df, "output/tables/flow_counts.csv", row.names = FALSE)
cat("已保存 output/tables/flow_counts.csv\n")
