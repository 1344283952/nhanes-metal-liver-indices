# ============================================
# / 06_qgcomp_metals.R
# qgcomp validation (g-computation framework) — 验证 BKMR 方向 + 总效应
#
# fixes incorporated:
# [] qgcomp$psi 作为 integrated metal-mixture index 替代 unprincipled metal_sum_z
# (deleted in 03_clean per ; constructed here for CMAverse 07 downstream)
# [] Positive / negative weight decomposition with bootstrap CI
# (qgcomp.*.boot with B=1000)
# [] FIB-4 outcome uses qgcomp.glm.boot (gaussian on log-FIB-4)
# Mortality outcomes (all-cause + cardiometabolic) use qgcomp.cox.boot
# [] set.seed(20260516); save psi to nhanes_final for downstream
#
# fixes ():
# [] NHANES survey weights passed via weights = wt_pooled to
# qgcomp.cox.boot + qgcomp.glm.boot; previously weights were silently dropped,
# so total-effect estimate was a non-population estimand.
# [ + ] qgcomp psi 双重浸泡修复:
# 07_cmaverse_4way 之前用 qgcomp_psi_mortall (Cox on mortality outcome) 作为
# mortality 中介分解的 exposure → 这是把 outcome-derived 信息当 exposure,
# 违反 Pearl 2009 exposure-mediator-outcome 独立性原则. 修复:
# 此处独立保存 3 列 psi:
# qgcomp_psi_fib4 : 来自 FIB-4 outcome (Gaussian); 唯一可用于 CMAverse 07
# 对 mortality 做中介分解 (mediator-outcome family ≠ decomposition outcome).
# qgcomp_psi_mortall: 来自 all-cause Cox; descriptive (qgcomp results CSV only).
# qgcomp_psi_mortcm : 来自 CM Cox; descriptive only.
#
# Compute: ~30-90 min for 3 outcomes × B=1000 bootstrap
# ============================================

set.seed(20260516)

library(dplyr)
library(qgcomp)
library(survival)

cat("========================================\n")
cat("qgcomp validation (FIB-4 + mortality) \n")
cat("========================================\n\n")

load("data/processed/nhanes_final.RData")
# nhanes_final, df_mort, nhanes_pp_sens, scale_attrs
cat(sprintf("nhanes_final n=%d ; df_mort n=%d (events all=%d / cm=%d)\n",
            nrow(nhanes_final), nrow(df_mort),
            sum(df_mort$mort_allcause, na.rm = TRUE),
            sum(df_mort$mort_cm, na.rm = TRUE)))

# Outcome log-FIB-4 for gaussian regression
nhanes_final$fib4_log <- log(pmax(nhanes_final$fib4, 0.01))
df_mort$fib4_log     <- log(pmax(df_mort$fib4, 0.01))

# Exposure mixture (5 metals on original scale; qgcomp will quantize internally)
metal_orig <- c("LBXBPB", "LBXBCD", "LBXTHG", "LBXBSE", "LBXBMN")
metal_labels <- c("Pb", "Cd", "Hg", "Se", "Mn")

# Pre-exposure confounders only ( mediator-confounder fix:
# BMI/T2D/HbA1c/LDL are L1 post-exposure mediator-confounders — put them
# in CMAverse postc only, NOT in qgcomp adjustment set)
# drop 'drink' (30% complete) → full cohort, consistent with
# the survey-weighted qgcomp reported in the manuscript (apri_triangulation_qgcomp.csv).
# Re-run supersedes the stale drink-subsample qgcomp_summary/weights so the GitHub
# repo carries one consistent qgcomp result.
cov_pre <- c("age", "sex_male_i", "race", "education", "pir",
             "smoke")
nhanes_final$sex_male_i <- as.integer(nhanes_final$RIAGENDR == 1)
df_mort$sex_male_i     <- as.integer(df_mort$RIAGENDR == 1)

# Complete-case subsets
# fix (): SEQN must be included in select() so psi attachment
# back to nhanes_final + df_mort works via match(SEQN, SEQN); previously psi
# was silently skipped (W4 → W5 dependency for CMAverse 07 broken).
df_q <- nhanes_final %>%
  select(any_of(c("SEQN", metal_orig, "fib4_log", cov_pre, "wt_pooled",
                  "SDMVPSU", "SDMVSTRA"))) %>%
  filter(if_all(everything(), ~ !is.na(.)))
df_qm <- df_mort %>%
  select(any_of(c("SEQN", metal_orig, "mort_allcause", "mort_cm", "permth",
                  cov_pre, "wt_pooled", "SDMVPSU", "SDMVSTRA"))) %>%
  filter(if_all(everything(), ~ !is.na(.)))
cat(sprintf("FIB-4 qgcomp n=%d ; mortality qgcomp n=%d\n", nrow(df_q), nrow(df_qm)))

if (!dir.exists("output/tables")) dir.create("output/tables", recursive = TRUE)
if (!dir.exists("output/figures")) dir.create("output/figures", recursive = TRUE)

# 1. qgcomp.glm.boot: FIB-4 (gaussian) ----
# fix: pass weights = wt_pooled (NHANES MEC pooled weight)
cat("\n[1/3] qgcomp.glm.boot → FIB-4 (gaussian on log) [weighted] ...\n")
f_fib4 <- as.formula(paste("fib4_log ~",
                            paste(c(metal_orig, cov_pre), collapse = " + ")))
t0 <- Sys.time()
qg_fib4 <- tryCatch({
  qgcomp::qgcomp.glm.boot(
    f          = f_fib4,
    expnms     = metal_orig,
    data       = df_q,
    family     = gaussian(),
    q          = 4,
    B          = 1000,
    seed       = 20260516,
    weights    = df_q$wt_pooled   # fix
  )
}, error = function(e) {
  cat("ERROR fib4 qgcomp:\n", conditionMessage(e), "\n")
  saveRDS(df_q, "data/processed/qgcomp_fib4_input_partial.rds")
  NULL
})
cat(sprintf("  fib4 fit time: %.1f min\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
# fix: checkpoint after each fit so 23+ min compute isn't lost downstream
saveRDS(qg_fib4, "output/tables/_qg_fib4_checkpoint.rds")

# 2. qgcomp.cox.boot: all-cause mortality ----
# fix: pass weights = wt_pooled
cat("\n[2/3] qgcomp.cox.boot → all-cause mortality (Cox) [weighted] ...\n")
f_mort_all <- as.formula(paste("Surv(permth, mort_allcause) ~",
                                paste(c(metal_orig, cov_pre), collapse = " + ")))
t0 <- Sys.time()
qg_mort_all <- tryCatch({
  qgcomp::qgcomp.cox.boot(
    f          = f_mort_all,
    expnms     = metal_orig,
    data       = df_qm,
    q          = 4,
    B          = 1000,
    seed       = 20260516,
    weights    = df_qm$wt_pooled   # fix
  )
}, error = function(e) {
  cat("ERROR mort_all qgcomp:\n", conditionMessage(e), "\n"); NULL
})
cat(sprintf("  mort_all fit time: %.1f min\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
saveRDS(qg_mort_all, "output/tables/_qg_mort_all_checkpoint.rds")

# 3. qgcomp.cox.boot: cardiometabolic mortality ----
# fix: pass weights = wt_pooled
cat("\n[3/3] qgcomp.cox.boot → cardiometabolic mortality (Cox) [weighted] ...\n")
f_mort_cm <- as.formula(paste("Surv(permth, mort_cm) ~",
                               paste(c(metal_orig, cov_pre), collapse = " + ")))
t0 <- Sys.time()
qg_mort_cm <- tryCatch({
  qgcomp::qgcomp.cox.boot(
    f          = f_mort_cm,
    expnms     = metal_orig,
    data       = df_qm,
    q          = 4,
    B          = 1000,
    seed       = 20260516,
    weights    = df_qm$wt_pooled   # fix
  )
}, error = function(e) {
  cat("ERROR mort_cm qgcomp:\n", conditionMessage(e), "\n"); NULL
})
cat(sprintf("  mort_cm fit time: %.1f min\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
saveRDS(qg_mort_cm, "output/tables/_qg_mort_cm_checkpoint.rds")

# Extract psi (integrated mixture index) for downstream CMAverse ----
# + fix: 双重浸泡 (double-dipping) 修复:
# 之前: 07_cmaverse 用 qgcomp_psi_mortall (Cox-derived on mortality outcome)
# 作为 mortality 中介分解的 exposure → outcome-derived 信息当 exposure,
# 违反 Pearl 2009 exposure-mediator-outcome 独立性原则.
# 修复: 3 列 psi 独立保存:
# qgcomp_psi_fib4 — FIB-4 outcome (Gaussian); UNIQUE valid exposure for
# CMAverse 07 (mediator-family ≠ decomposed outcome).
# qgcomp_psi_mortall — descriptive only (qgcomp_summary CSV).
# qgcomp_psi_mortcm — descriptive only.
#
# psi = sum(weight × quantile(metal)) per qgcomp definition; available in
# qg_fib4$psi (scalar). To get individual-level mixture score we use
# qg_fib4$fit's linear predictor restricted to exposure terms.
cat("\n[psi] Extracting integrated mixture score per individual ...\n")
extract_psi_individual <- function(qg_fit, df_input, expnms) {
 # Mixture quantile sum (Equation 3 in Keil 2020): each subject's
 # contribution = sum over exposures of (quantile × weight)
  if (is.null(qg_fit)) return(rep(NA_real_, nrow(df_input)))
  q_df <- qgcomp::quantize(df_input, expnms = expnms, q = 4)$data
  q_mat <- as.matrix(q_df[, expnms])
  wts <- coef(qg_fit$fit)[expnms]
  wts[is.na(wts)] <- 0
 # individual psi = sum(q × beta_metal); when summed across metals this yields
 # the additive mixture index used as exposure in CMAverse
  as.numeric(q_mat %*% wts)
}
psi_fib4     <- extract_psi_individual(qg_fib4,     df_q,  metal_orig)
psi_mort_all <- extract_psi_individual(qg_mort_all, df_qm, metal_orig)
psi_mort_cm  <- extract_psi_individual(qg_mort_cm,  df_qm, metal_orig)

# Attach back to nhanes_final + df_mort by SEQN.
# fix: ALL 3 psi (fib4 / mortall / mortcm) attached to nhanes_final +
# df_mort independently, so 07_cmaverse can pick qgcomp_psi_fib4 (the only
# valid mediation exposure when outcome=mortality).
nhanes_final$qgcomp_psi_fib4    <- NA_real_
nhanes_final$qgcomp_psi_mortall <- NA_real_
nhanes_final$qgcomp_psi_mortcm  <- NA_real_
df_mort$qgcomp_psi_fib4    <- NA_real_
df_mort$qgcomp_psi_mortall <- NA_real_
df_mort$qgcomp_psi_mortcm  <- NA_real_

if ("SEQN" %in% names(nhanes_final) && "SEQN" %in% names(df_q)) {
 # FIB-4-derived psi (Gaussian outcome family) — propagate everywhere
  df_q$qgcomp_psi_fib4 <- psi_fib4
  nhanes_final$qgcomp_psi_fib4 <- df_q$qgcomp_psi_fib4[match(nhanes_final$SEQN, df_q$SEQN)]
  df_mort$qgcomp_psi_fib4      <- df_q$qgcomp_psi_fib4[match(df_mort$SEQN,      df_q$SEQN)]
  if (!is.null(qg_mort_all)) {
    df_qm$qgcomp_psi_mortall <- psi_mort_all
    df_mort$qgcomp_psi_mortall      <- df_qm$qgcomp_psi_mortall[match(df_mort$SEQN,      df_qm$SEQN)]
    nhanes_final$qgcomp_psi_mortall <- df_qm$qgcomp_psi_mortall[match(nhanes_final$SEQN, df_qm$SEQN)]
  }
  if (!is.null(qg_mort_cm)) {
    df_qm$qgcomp_psi_mortcm <- psi_mort_cm
    df_mort$qgcomp_psi_mortcm      <- df_qm$qgcomp_psi_mortcm[match(df_mort$SEQN,      df_qm$SEQN)]
    nhanes_final$qgcomp_psi_mortcm <- df_qm$qgcomp_psi_mortcm[match(nhanes_final$SEQN, df_qm$SEQN)]
  }
  cat(sprintf("  psi attached: fib4 n_nonNA=%d (df_mort) ; mortall n_nonNA=%d ; mortcm n_nonNA=%d\n",
              sum(!is.na(df_mort$qgcomp_psi_fib4)),
              sum(!is.na(df_mort$qgcomp_psi_mortall)),
              sum(!is.na(df_mort$qgcomp_psi_mortcm))))
} else {
  cat("WARN: SEQN not in both nhanes_final + df_q; psi attachment skipped.\n")
}

# Positive / negative weight decomposition ----
# fix: pos.weights / neg.weights can be empty when all metals are
# unanimously positive (or negative). Building a 0-row data.frame with a
# scalar outcome column crashes rbind ("arguments imply differing rows: 1, 0").
# Guard each side and skip empties.
extract_weights <- function(qg_fit, outcome_lbl) {
  if (is.null(qg_fit)) return(data.frame())
  pw <- if (!is.null(qg_fit$pos.weights)) qg_fit$pos.weights else numeric(0)
  nw <- if (!is.null(qg_fit$neg.weights)) qg_fit$neg.weights else numeric(0)
  parts <- list()
  if (length(pw) > 0) parts[[length(parts) + 1]] <- data.frame(
    outcome = outcome_lbl, direction = "positive",
    metal = names(pw), weight = as.numeric(pw),
    stringsAsFactors = FALSE)
  if (length(nw) > 0) parts[[length(parts) + 1]] <- data.frame(
    outcome = outcome_lbl, direction = "negative",
    metal = names(nw), weight = as.numeric(nw),
    stringsAsFactors = FALSE)
  if (length(parts) == 0) return(data.frame())
  do.call(rbind, parts)
}
weights_df <- rbind(
  extract_weights(qg_fib4,    "FIB-4 (log)"),
  extract_weights(qg_mort_all, "All-cause mortality"),
  extract_weights(qg_mort_cm,  "Cardiometabolic mortality")
)
write.csv(weights_df, "output/tables/qgcomp_weights.csv", row.names = FALSE)

# Bootstrap CI summary table ----
summarize_qg <- function(qg, lbl) {
  if (is.null(qg)) return(NULL)
  data.frame(
    outcome    = lbl,
    psi        = if (!is.null(qg$psi)) qg$psi else NA,
    psi_se     = if (!is.null(qg$var.psi)) sqrt(qg$var.psi) else NA,
    psi_lcl    = if (!is.null(qg$ci)) qg$ci[1] else NA,
    psi_ucl    = if (!is.null(qg$ci)) qg$ci[2] else NA,
    boot_B     = qg$B,
    n_obs      = qg$n,
    stringsAsFactors = FALSE
  )
}
summary_df <- do.call(rbind, list(
  summarize_qg(qg_fib4,    "FIB-4 (log, gaussian)"),
  summarize_qg(qg_mort_all, "All-cause mortality (Cox HR scale)"),
  summarize_qg(qg_mort_cm,  "Cardiometabolic mortality (Cox HR scale)")
))
write.csv(summary_df, "output/tables/qgcomp_summary.csv", row.names = FALSE)
cat("\nqgcomp summary:\n"); print(summary_df)

# Save full result bundle + updated nhanes_final/df_mort with psi ----
save(qg_fib4, qg_mort_all, qg_mort_cm,
     weights_df, summary_df,
     file = "output/tables/qgcomp_results.RData")

# Persist nhanes_final + df_mort with psi attached for CMAverse 07_*
save(nhanes_final, df_mort, nhanes_pp_sens, scale_attrs,
     file = "data/processed/nhanes_final_with_psi.RData")

cat("\n保存:\n")
cat("  output/tables/qgcomp_results.RData\n")
cat("  output/tables/qgcomp_weights.csv\n")
cat("  output/tables/qgcomp_summary.csv\n")
cat("  data/processed/nhanes_final_with_psi.RData\n")
cat("    含 3 列 psi: qgcomp_psi_fib4 (→ 07_cmaverse exposure) /\n")
cat("                 qgcomp_psi_mortall + qgcomp_psi_mortcm (descriptive only)\n")

cat("\nDONE 06_qgcomp_metals.R\n")
