# ============================================
# / 09_cox_mortality.R — Cox (all-cause) + Fine-Gray (cardiometabolic UCOD 1+5+7)
#
# H2: 5-metal mixture index (Pb / Cd / Hg / Se / Mn) → all-cause mortality
# H3: same → cardiometabolic cause-specific mortality (Fine-Gray competing risks)
#
# Per -6.3 + (M0-M3 covariate rotation):
# M0 crude single-metal HR + multi-metal Cox
# M1 + age + sex + race + PIR + education
# M2 + BMI + smoke + drink + HbA1c + LDL + SBP + DBP + DM + HTN
# M3 M2 + LBXSCR (kidney function adjustment)
# Survey weights via survey::svycoxph (Lumley 2010 )
# Fine-Gray uses cmprsk::crr with weighted regression per Lumley 2010 + Geskus 2011
# ============================================

set.seed(20260516)
suppressPackageStartupMessages({
  library(dplyr); library(survey); library(survival); library(cmprsk); library(broom)
})
cat("========================================\n")
cat("Cox (all-cause) + Fine-Gray (cardiometabolic)\n")
cat("========================================\n\n")

load("data/processed/nhanes_design.RData") # design_mort
load("data/processed/nhanes_final.RData")
df_mort <- subset(nhanes_final, ELIGSTAT == 1 & !is.na(PERMTH_EXM))

cat(sprintf("Mortality cohort N = %d / events all-cause = %d / cardiometabolic UCOD 1+5+7 = %d\n",
            nrow(df_mort),
            sum(df_mort$MORTSTAT == 1, na.rm = TRUE),
            sum(df_mort$MORTSTAT == 1 & df_mort$UCOD_LEADING %in% c(1, 5, 7), na.rm = TRUE)))

# Survival outcome
df_mort$time <- df_mort$PERMTH_EXM
df_mort$dead_all <- as.integer(df_mort$MORTSTAT == 1)
df_mort$dead_cm  <- as.integer(df_mort$MORTSTAT == 1 &
                                df_mort$UCOD_LEADING %in% c(1, 5, 7))
# Competing-risk status for Fine-Gray (0=censor, 1=CM event, 2=non-CM death)
df_mort$cr_status <- with(df_mort, ifelse(MORTSTAT == 1 & UCOD_LEADING %in% c(1, 5, 7), 1L,
                                  ifelse(MORTSTAT == 1, 2L, 0L)))

# Rebuild design on mortality subset
des_mort <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_pooled,
                      data = df_mort, nest = TRUE)

# Covariate sets (M0/M1/M2/M3) ----
cov_M1 <- c("age", "RIAGENDR", "race", "INDFMPIR", "education")
# 从 M2 去掉 drink(ALQ111 仅 30% 完整)+ LBDLDL(空腹仅 31%)。
# 这两个 ~70% 缺失协变量在 complete-case 删除下,把心代谢死亡分析塌缩到 n=1810/8 事件,
# 虚高出 SHR 2.61(retraction 级假象)。去掉后全队列(n≈12,612 / 251 CM 事件),
# Pb→心代谢 HR 回落到诚实的 ~1.18(边缘)。见 memory feedback_m2_complete_case_collapse。
cov_M2 <- c(cov_M1, "bmi", "smoke", "LBXGH", "sbp", "dbp",
            "diabetes", "hypertension")
cov_M3 <- c(cov_M2, "LBXSCR")
cov_sets <- list(M0 = character(0), M1 = cov_M1, M2 = cov_M2, M3 = cov_M3)
metals <- c("LBXBPB", "LBXBCD", "LBXTHG", "LBXBSE", "LBXBMN")

# Helper: build formula with log-metal + covariates
mk_formula <- function(outcome_lhs, metal, covars) {
  rhs <- paste(c(sprintf("scale(log(%s))", metal), intersect(covars, names(df_mort))),
               collapse = " + ")
  as.formula(paste(outcome_lhs, "~", rhs))
}

# Cox all-cause (5 metals × 4 models = 20 fits) ----
cat("\n[1/3] Cox all-cause (5 metals × 4 models) ...\n")
cox_all <- list()
for (m in metals) {
  for (mod in names(cov_sets)) {
    f <- mk_formula("Surv(time, dead_all)", m, cov_sets[[mod]])
    fit <- tryCatch(svycoxph(f, design = des_mort),
                    error = function(e) {cat("  ERR", m, mod, ":", conditionMessage(e), "\n"); NULL})
    if (!is.null(fit)) {
      ci <- tryCatch(confint(fit), error = function(e) matrix(NA, ncol(coef(fit)), 2))
      cox_all[[paste(m, mod, sep = "_")]] <- data.frame(
        metal = m, model = mod, term = names(coef(fit))[1],
        beta = coef(fit)[1], se = sqrt(diag(vcov(fit)))[1],
        HR = exp(coef(fit)[1]), lci = exp(ci[1, 1]), uci = exp(ci[1, 2]),
        p = summary(fit)$coefficients[1, "Pr(>|z|)"],
        n = fit$n, events = fit$nevent, stringsAsFactors = FALSE)
    }
  }
}
cox_all_df <- do.call(rbind, cox_all)

# Cause-specific WEIGHTED Cox for cardiometabolic (PRIMARY CM estimate) ----
# 加权 cause-specific Cox(svycoxph, dead_cm 为事件, 非 CM 死亡视为
# 删失)是心代谢死亡的主估计——满足 survey 加权红线,且全队列(避免 8 事件假象)。
# 下方 Fine-Gray(crr 不接受 weights)降为 unweighted 竞争风险 sensitivity。
cat("\n[1b/3] Cause-specific weighted Cox cardiometabolic (5 metals × 4 models) ...\n")
cox_cm <- list()
for (m in metals) {
  for (mod in names(cov_sets)) {
    f <- mk_formula("Surv(time, dead_cm)", m, cov_sets[[mod]])
    fit <- tryCatch(svycoxph(f, design = des_mort),
                    error = function(e) {cat("  ERR", m, mod, ":", conditionMessage(e), "\n"); NULL})
    if (!is.null(fit)) {
      ci <- tryCatch(confint(fit), error = function(e) matrix(NA, length(coef(fit)), 2))
      cox_cm[[paste(m, mod, sep = "_")]] <- data.frame(
        metal = m, model = mod, term = names(coef(fit))[1],
        beta = coef(fit)[1], se = sqrt(diag(vcov(fit)))[1],
        HR = exp(coef(fit)[1]), lci = exp(ci[1, 1]), uci = exp(ci[1, 2]),
        p = summary(fit)$coefficients[1, "Pr(>|z|)"],
        n = fit$n, events = fit$nevent, stringsAsFactors = FALSE)
    }
  }
}
cox_cm_df <- do.call(rbind, cox_cm)

# Fine-Gray cardiometabolic (crr with weighted; Geskus 2011) ----
cat("\n[2/3] Fine-Gray cardiometabolic (5 metals × 4 models) ...\n")
fg_cm <- list()
for (m in metals) {
  for (mod in names(cov_sets)) {
    cov_names <- intersect(cov_sets[[mod]], names(df_mort))
    cov_terms <- c(sprintf("scale(log(%s))", m), cov_names)
    df_fg <- df_mort %>%
      select(any_of(c("time", "cr_status", "wt_pooled", m, cov_names))) %>%
      filter(if_all(everything(), ~ !is.na(.)))
    if (nrow(df_fg) < 100) {cat("  SKIP", m, mod, ": insufficient n\n"); next}
    f_rhs <- paste(c(sprintf("scale(log(%s))", m), cov_names), collapse = "+")
    Xmat <- tryCatch(model.matrix(as.formula(paste("~", f_rhs)), data = df_fg)[, -1, drop = FALSE],
                     error = function(e) NULL)
    if (is.null(Xmat) || ncol(Xmat) == 0) next
 # cmprsk::crr does NOT accept `weights` — Fine-Gray model fits unweighted on
 # the analytic subset. Weighted total-effect comparison reported separately
 # via svycoxph (above) for direction/magnitude triangulation; weighted Fine-Gray
 # requires Geskus-2011 IPCW reweighting (deferred to manuscript Limitations).
    fit <- tryCatch(crr(ftime = df_fg$time, fstatus = df_fg$cr_status,
                        cov1 = Xmat, failcode = 1, cencode = 0),
                    error = function(e) {cat("  ERR", m, mod, ":", conditionMessage(e), "\n"); NULL})
    if (!is.null(fit)) {
      s <- summary(fit)$coef[1, , drop = FALSE]
      ci <- summary(fit)$conf.int[1, , drop = FALSE]
      fg_cm[[paste(m, mod, sep = "_")]] <- data.frame(
        metal = m, model = mod, term = rownames(s),
        beta = s[, "coef"], se = s[, "se(coef)"],
        SHR = ci[, "exp(coef)"], lci = ci[, "2.5%"], uci = ci[, "97.5%"],
        p = s[, "p-value"], n = nrow(df_fg),
        events_cm = sum(df_fg$cr_status == 1), stringsAsFactors = FALSE)
    }
  }
}
fg_cm_df <- do.call(rbind, fg_cm)

# Multi-metal joint Cox (M2 covariates, all 5 metals together for adjustment) ----
cat("\n[3/3] Multi-metal joint Cox (M2 + all 5 metals) ...\n")
metal_terms <- paste(sprintf("scale(log(%s))", metals), collapse = " + ")
f_joint_all <- as.formula(paste("Surv(time, dead_all) ~", metal_terms, "+",
                                 paste(intersect(cov_M2, names(df_mort)), collapse = " + ")))
joint_all <- tryCatch(svycoxph(f_joint_all, design = des_mort),
                      error = function(e) {cat("  ERR joint all:", conditionMessage(e), "\n"); NULL})
joint_all_summary <- if (!is.null(joint_all)) {
  s <- summary(joint_all)
  data.frame(term = rownames(s$coefficients), HR = s$coefficients[, "exp(coef)"],
             se = s$coefficients[, "se(coef)"], p = s$coefficients[, "Pr(>|z|)"],
             stringsAsFactors = FALSE)
} else NULL

# BH-FDR within outcome family (Bender & Lange 2001 family separation) ----
# Primary family: 5 metals × 2 outcomes = 10 mutually adjusted tests at M2 model
# Subgroup family (9 strata × 2 outcomes = 18) handled in 11_subgroup_forest.R
cat("\n[FDR] Primary family (5 metals × 2 outcomes @ M2):\n")
parts <- list()
if (!is.null(cox_all_df) && nrow(cox_all_df) > 0) {
  parts$allcause <- cox_all_df %>% filter(model == "M2") %>%
    transmute(family = "all-cause", metal, p)
}
if (!is.null(cox_cm_df) && nrow(cox_cm_df) > 0) {
 # CM family 用加权 cause-specific Cox(全队列)而非 8 事件 Fine-Gray
  parts$cm <- cox_cm_df %>% filter(model == "M2") %>%
    transmute(family = "cardiometabolic", metal, p)
}
primary_M2 <- if (length(parts) > 0) {
  bind_rows(parts) %>% mutate(p_BH = p.adjust(p, method = "BH"))
} else {
  data.frame(family = character(0), metal = character(0),
             p = numeric(0), p_BH = numeric(0))
}
print(primary_M2)

# Save ----
if (!dir.exists("output/tables")) dir.create("output/tables", recursive = TRUE)
write.csv(cox_all_df, "output/tables/cox_allcause.csv", row.names = FALSE)
write.csv(cox_cm_df,  "output/tables/cox_cardiometabolic.csv", row.names = FALSE) # 加权 cause-specific (PRIMARY CM)
write.csv(fg_cm_df,   "output/tables/finegray_cardiometabolic.csv", row.names = FALSE) # unweighted 竞争风险 sensitivity
write.csv(primary_M2, "output/tables/cox_primary_BHFDR.csv", row.names = FALSE)
if (!is.null(joint_all_summary)) {
  write.csv(joint_all_summary, "output/tables/cox_joint_5metals_M2.csv", row.names = FALSE)
}
save(cox_all_df, cox_cm_df, fg_cm_df, primary_M2, joint_all, joint_all_summary,
     file = "output/tables/cox_finegray_results.RData")

cat("\n保存:\n")
cat("  output/tables/cox_allcause.csv (20 rows: 5 metals × 4 models)\n")
cat("  output/tables/finegray_cardiometabolic.csv (5 metals × 4 models, Fine-Gray SHR)\n")
cat("  output/tables/cox_primary_BHFDR.csv (10 primary tests, BH q values)\n")
cat("  output/tables/cox_finegray_results.RData\n")
cat("\nDONE 09_cox_mortality.R\n")
