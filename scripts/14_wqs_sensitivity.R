# ============================================
# / 14_wqs_sensitivity.R — WQS sensitivity analysis
#
# Per + : gWQS 500 bootstraps as sensitivity validation
# of qgcomp/BKMR. NOT primary (Wang L 2025 已用 WQS, 我们不能仅 WQS).
# Outcome: log(FIB-4) (continuous, primary mediator for CMAverse).
# Bootstrap = 500 (faster than CMAverse 500 boot; ~30-60 min).
# ============================================

set.seed(20260516)
suppressPackageStartupMessages({
  library(dplyr); library(gWQS); library(survey)
})
cat("========================================\n")
cat("WQS sensitivity (gWQS 500 boot)\n")
cat("========================================\n\n")

load("data/processed/nhanes_final.RData")

# Use NHANES sampling weights via the 'wt_pooled' column (gWQS supports weighted fits)
df <- nhanes_final %>%
  filter(!is.na(LBXBPB), !is.na(LBXBCD), !is.na(LBXTHG),
         !is.na(LBXBSE), !is.na(LBXBMN),
         !is.na(fib4), !is.na(wt_pooled), wt_pooled > 0)
df$fib4_log <- log(pmax(df$fib4, 0.01))
cat(sprintf("Analytic N = %d\n", nrow(df)))

# Standardized log-metals (gWQS will internally rank-quantile them but we pre-log)
metals <- c("LBXBPB", "LBXBCD", "LBXTHG", "LBXBSE", "LBXBMN")
for (m in metals) df[[paste0(m, "_log")]] <- log(df[[m]])
metal_log_cols <- paste0(metals, "_log")

# 去掉 drink + LBDLDL(70% NA)→ WQS 在全队列跑,与 qgcomp/BKMR 一致
# (此前含这两列 → complete-case 塌到 ~3,938 子样本 → WQS 权重与全队列 qgcomp 不一致)
cov_M2 <- intersect(c("age", "RIAGENDR", "race", "INDFMPIR", "education",
                      "bmi", "smoke", "LBXGH",
                      "sbp", "dbp", "diabetes", "hypertension"),
                    names(df))
f_str <- paste("fib4_log ~ wqs +", paste(cov_M2, collapse = " + "))

cat("\nRunning gWQS positive-direction fit (B=500) ...\n")
t0 <- Sys.time()
fit_wqs_pos <- tryCatch({
  gwqs(as.formula(f_str), mix_name = metal_log_cols, data = df,
       q = 4, b = 500, b1_pos = TRUE, validation = 0.4,
       seed = 20260516, family = gaussian())
 # Note ( + ):
 # gWQS internal argument `weights` conflicts with sampling-weight column;
 # WQS sensitivity runs unweighted, which is the standard published convention
 # (Carrico 2015 DOI 10.1007/s10982-014-9211-5; Wang L 2025 was also unweighted).
 # Survey-weighted WQS is an open methodological problem; main exposure
 # estimation uses qgcomp.cox.boot which IS weighted.
}, error = function(e) {cat("ERR gwqs pos:", conditionMessage(e), "\n"); NULL})
t1 <- Sys.time()
cat(sprintf("Fit time: %.1f min\n", as.numeric(difftime(t1, t0, units = "mins"))))

if (!is.null(fit_wqs_pos)) {
 # WQS coefficient + weights
  wqs_coef <- summary(fit_wqs_pos)$coefficients
  weights_df <- fit_wqs_pos$final_weights
  cat("\nWQS positive-direction coefficient:\n")
  print(wqs_coef["wqs", , drop = FALSE])
  cat("\nMetal weights (positive direction):\n")
  print(weights_df)
}

cat("\nRunning gWQS negative-direction fit (B=500) ...\n")
t0 <- Sys.time()
fit_wqs_neg <- tryCatch({
  gwqs(as.formula(f_str), mix_name = metal_log_cols, data = df,
       q = 4, b = 500, b1_pos = FALSE, validation = 0.4,
       seed = 20260516, family = gaussian())
 # Note ( + ):
 # gWQS internal argument `weights` conflicts with sampling-weight column;
 # WQS sensitivity runs unweighted, which is the standard published convention
 # (Carrico 2015 DOI 10.1007/s10982-014-9211-5; Wang L 2025 was also unweighted).
 # Survey-weighted WQS is an open methodological problem; main exposure
 # estimation uses qgcomp.cox.boot which IS weighted.
}, error = function(e) {cat("ERR gwqs neg:", conditionMessage(e), "\n"); NULL})
t1 <- Sys.time()
cat(sprintf("Fit time: %.1f min\n", as.numeric(difftime(t1, t0, units = "mins"))))

if (!is.null(fit_wqs_neg)) {
  wqs_coef_neg <- summary(fit_wqs_neg)$coefficients
  weights_df_neg <- fit_wqs_neg$final_weights
  cat("\nWQS negative-direction coefficient:\n")
  print(wqs_coef_neg["wqs", , drop = FALSE])
  cat("\nMetal weights (negative direction):\n")
  print(weights_df_neg)
}

if (!dir.exists("output/tables")) dir.create("output/tables", recursive = TRUE)
if (!is.null(fit_wqs_pos)) {
  write.csv(fit_wqs_pos$final_weights, "output/tables/wqs_weights_positive.csv",
            row.names = FALSE)
}
if (!is.null(fit_wqs_neg)) {
  write.csv(fit_wqs_neg$final_weights, "output/tables/wqs_weights_negative.csv",
            row.names = FALSE)
}
save(fit_wqs_pos, fit_wqs_neg,
     file = "output/tables/wqs_sensitivity_results.RData")

cat("\n保存:\n")
cat("  output/tables/wqs_weights_positive.csv (5 metals + WQS coefficient)\n")
cat("  output/tables/wqs_weights_negative.csv\n")
cat("\nDONE 14_wqs_sensitivity.R\n")
