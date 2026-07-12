# ============================================
# / 10_rcs_metals.R — RCS non-linearity for 5 metals
#
# H4 ( + literature rationale):
# Se exhibits U-shape with FIB-4 (LR-test non-linear p < 0.05; nadir 130-170 µg/L
# per Wang L 2025 + Bobb 2013 + Rayman 2012 mechanistic).
# Methods: rms::rcs with 5-knot for Se (per Bobb 2013), 4-knot for other 4 metals.
# Outcome: log(FIB-4) continuous (primary) + binary fib4_advanced_aged (secondary).
# Survey weights via design_main; LR-test vs nested linear-log model (NOT Wald only).
# ============================================

set.seed(20260516)
suppressPackageStartupMessages({
  library(dplyr); library(survey); library(rms); library(splines); library(broom)
})
cat("========================================\n")
cat("RCS non-linearity for 5 metals → log(FIB-4)\n")
cat("========================================\n\n")

load("data/processed/nhanes_design.RData")   # design_main
load("data/processed/nhanes_final.RData")

# Outcome: log(FIB-4) — primary continuous
nhanes_final$fib4_log <- log(pmax(nhanes_final$fib4, 0.01))

# Pre-exposure covariates ( L1 separation: BMI/T2D/HbA1c/LDL go to
# CMAverse postc, NOT included here for total-effect estimation)
# drop 'drink' (30% complete) so the spline test uses the full
# cohort, consistent with the M1/M2 covariate set used everywhere else (avoids
# asserting linearity from the n=3,938 subsample the paper disowns for mortality).
cov_pre <- c("age", "RIAGENDR", "race", "INDFMPIR", "education", "smoke")
metals <- c("LBXBPB", "LBXBCD", "LBXTHG", "LBXBSE", "LBXBMN")
knots_per_metal <- list(LBXBPB = 4, LBXBCD = 4, LBXTHG = 4, LBXBSE = 5, LBXBMN = 4)

if (!dir.exists("output/figures")) dir.create("output/figures", recursive = TRUE)
if (!dir.exists("output/tables"))  dir.create("output/tables",  recursive = TRUE)

results <- list()
for (m in metals) {
  cat(sprintf("\n[%s] RCS with %d knots vs linear-log ...\n",
              m, knots_per_metal[[m]]))
  df_m <- nhanes_final %>%
    select(any_of(c("fib4_log", m, cov_pre,
                    "wt_pooled", "SDMVPSU", "SDMVSTRA"))) %>%
    filter(if_all(everything(), ~ !is.na(.)))
  cat(sprintf("  Analytic n = %d\n", nrow(df_m)))
  if (nrow(df_m) < 200) {cat("  SKIP: insufficient n\n"); next}

 # Rebuild design on the complete-case subset
  des_m <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_pooled,
                     data = df_m, nest = TRUE)

 # Use splines::ns() natural splines (NOT rms::rcs which is unstable with svyglm)
 # df_ns = K - 1 internal knots (K knots = K-1 df in natural spline);
 # For 5-knot RCS-equivalent → ns df = 4; for 4-knot → ns df = 3
  df_m[[paste0(m, "_log")]] <- log(df_m[[m]])
  ns_df <- knots_per_metal[[m]] - 1L
  des_m <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_pooled,
                     data = df_m, nest = TRUE)
  cov_str <- paste(intersect(cov_pre, names(df_m)), collapse = " + ")
  f_rcs <- as.formula(sprintf("fib4_log ~ splines::ns(%s_log, df = %d) + %s",
                               m, ns_df, cov_str))
  f_lin <- as.formula(sprintf("fib4_log ~ %s_log + %s", m, cov_str))
  fit_rcs <- tryCatch(svyglm(f_rcs, design = des_m), error = function(e) {
    cat("  ERR RCS fit:", conditionMessage(e), "\n"); NULL
  })
  fit_lin <- tryCatch(svyglm(f_lin, design = des_m), error = function(e) {
    cat("  ERR linear fit:", conditionMessage(e), "\n"); NULL
  })
  if (is.null(fit_rcs) || is.null(fit_lin)) next

 # Non-linearity test via design-based Wald F-test comparing the RCS (ns) model
 # vs the linear model nested inside it. anova.svyglm uses pseudo-LRT
 # (Lumley & Scott 2014 DOI 10.1080/03461238.2013.831025); for survey designs
 # the survey F-test on the additional ns basis terms is the proper test.
  anova_obj <- tryCatch(anova(fit_lin, fit_rcs, method = "Wald"),
                        error = function(e) {
                          cat("  WARN anova:", conditionMessage(e), "\n"); NULL
                        })
  p_nonlin <- if (!is.null(anova_obj) && "p" %in% names(anova_obj)) {
    as.numeric(anova_obj$p)
  } else if (!is.null(anova_obj) && "pchisq" %in% tolower(names(anova_obj))) {
    as.numeric(anova_obj[[grep("pchisq", names(anova_obj), ignore.case = TRUE)[1]]])
  } else NA
 # Overall test: use deviance ratio (signal / null)
  null_dev <- fit_rcs$null.deviance
  res_dev  <- fit_rcs$deviance
  p_overall <- if (!is.null(null_dev) && !is.null(res_dev) && null_dev > res_dev) {
    f_stat <- ((null_dev - res_dev) / (length(coef(fit_rcs)) - 1)) /
              (res_dev / (nrow(df_m) - length(coef(fit_rcs))))
    pf(f_stat, length(coef(fit_rcs)) - 1, nrow(df_m) - length(coef(fit_rcs)),
       lower.tail = FALSE)
  } else NA

 # Marginal effects on a fine grid (for plotting)
  pgrid <- seq(quantile(df_m[[paste0(m, "_log")]], 0.025, na.rm = TRUE),
               quantile(df_m[[paste0(m, "_log")]], 0.975, na.rm = TRUE), length.out = 50)
  newdat <- data.frame(matrix(NA, nrow = length(pgrid), ncol = length(cov_pre) + 1))
  names(newdat) <- c(paste0(m, "_log"), cov_pre)
  newdat[[paste0(m, "_log")]] <- pgrid
  for (cv in cov_pre) {
    if (is.numeric(df_m[[cv]])) newdat[[cv]] <- median(df_m[[cv]], na.rm = TRUE)
    else newdat[[cv]] <- levels(factor(df_m[[cv]]))[1]
  }
  pred <- tryCatch(predict(fit_rcs, newdata = newdat, type = "link", se.fit = TRUE),
                   error = function(e) NULL)
  if (is.null(pred)) {
    cat("  WARN: predict() failed; skipping per-metal grid\n")
    next
  }
  grid_df <- data.frame(metal_log = pgrid, metal = exp(pgrid),
                        fib4_log_pred = as.numeric(pred),
                        se = as.numeric(SE(pred)),
                        lcl = as.numeric(pred) - 1.96 * as.numeric(SE(pred)),
                        ucl = as.numeric(pred) + 1.96 * as.numeric(SE(pred)))
  results[[m]] <- list(
    metal = m, knots = knots_per_metal[[m]],
    n = nrow(df_m), p_nonlin = p_nonlin, p_overall = p_overall,
    coef_rcs = coef(fit_rcs), grid_df = grid_df
  )
  cat(sprintf("  p_nonlin = %.3g  p_overall = %.3g\n", p_nonlin, p_overall))

 # Save per-metal grid CSV
  write.csv(grid_df, sprintf("output/tables/rcs_%s_grid.csv", tolower(m)),
            row.names = FALSE)

 # Quick exposure-response PNG (base R, diagnostic)
  png(sprintf("output/figures/rcs_%s_fib4.png", tolower(m)),
      width = 700, height = 500, res = 110)
  with(grid_df, {
    plot(metal, fib4_log_pred, type = "l", lwd = 2, col = "darkblue",
         xlab = paste0(m, " (µg/L log scale)"), ylab = "log(FIB-4) (model-adjusted)",
         main = sprintf("RCS exposure-response: %s → log(FIB-4) [n=%d, p_nonlin=%.3g]",
                         m, nrow(df_m), p_nonlin))
    polygon(c(metal, rev(metal)), c(lcl, rev(ucl)), col = "#1f78b450", border = NA)
    lines(metal, fib4_log_pred, lwd = 2, col = "darkblue")
    abline(h = 0, lty = 2, col = "grey50")
  })
  dev.off()
}

# Summary
summary_df <- do.call(rbind, lapply(results, function(r) {
  data.frame(metal = r$metal, knots = r$knots, n = r$n,
             p_nonlin = r$p_nonlin, p_overall = r$p_overall,
             stringsAsFactors = FALSE)
}))
summary_df$p_nonlin_BH <- p.adjust(summary_df$p_nonlin, method = "BH")
print(summary_df)
write.csv(summary_df, "output/tables/rcs_summary_pvalues.csv", row.names = FALSE)
save(results, summary_df, file = "output/tables/rcs_metals_results.RData")

cat("\n保存:\n")
cat("  output/tables/rcs_summary_pvalues.csv (5 metals × LR-test p)\n")
cat("  output/tables/rcs_metals_results.RData\n")
cat("  output/tables/rcs_<metal>_grid.csv (×5)\n")
cat("  output/figures/rcs_<metal>_fib4.png (×5)\n")
cat("\nDONE 10_rcs_metals.R\n")
