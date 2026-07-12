# ============================================
# / 07_cmaverse_4way.R
# CMAverse 4-way decomposition: metal mixture → FIB-4 (M) → mortality
#
# fixes incorporated:
# [] Mediator-confounder fix: BMI / diabetes / HbA1c / LDL are L1
# POST-EXPOSURE mediator-confounders (downstream of metals, upstream of FIB-4).
# Putting them in M2 regressor is over-adjustment (collider/path-blocking).
# Solution: use cmest(..., postc=c("bmi","diabetes","hba1c","ldl"), EMint=TRUE)
# so they enter the L → M and L → Y regressions but not the C → A baseline.
# [] Exposure = qgcomp$psi (integrated mixture index from 06_qgcomp)
# replacing unprincipled metal_sum_z ( )
# [ KS-5] Survey weight trade-off: CMAverse has no native svy support.
# Main 4-way unweighted (this script); weighted sensitivity via svyglm
# direct-method comparison (also computed below as supplementary).
# [] E-value for indirect effect — note non-trivial interpretation
# for mediated component (EValue::evalues.HR on point estimate only)
# [] set.seed(20260516); bootstrap with Start-Process recommended
#
# fixes ():
# [] model = "rb" → "gformula"
# CMAverse docs (https://bs1125.github.io/CMAverse/articles/post_exposure_confounding.html):
# "When postc is not empty, only msm and gformula can be used."
# The regression-based (rb) method assumes no exposure-induced mediator-outcome
# confounders (Avin/Robins/Pearl 2005 non-identification result; VanderWeele &
# Vansteelandt 2010 DOI 10.1515/2161-962X.1008). Since our DAG (_dag_spec.md )
# posits L1 = {BMI, T2D, HbA1c, LDL} as A-induced and confounding M → Y, only
# the g-formula approach (Robins 1986) can identify path-specific effects in
# this structure.
# [ + ] qgcomp psi 双重浸泡 (double-dipping) 修复:
# exposure = qgcomp_psi_mortall (Cox-derived on the very outcome being
# decomposed) → outcome-derived info used as exposure → violates Pearl 2009
# exposure-mediator-outcome independence. Fix: exposure = qgcomp_psi_fib4
# (Gaussian-derived on the mediator family, independent of the mortality
# outcome being decomposed). 06_qgcomp_metals saves 3 separate psi columns
# now; we explicitly pick fib4 here.
# [ computational infeasibility] nboot = 1000 → 500
# With g-formula every bootstrap iteration refits postcreg + mreg + yreg
# and Monte-Carlo simulates counterfactuals, so wall time scales ~3× vs rb.
# B=500 still gives stable percentile CI for the 4 components (VanderWeele
# 2015 recommendation; AJE practice).
# [] E-value indirect approximation explicit cite VanderWeele & Ding
# 2017 AIM DOI 10.7326/M16-2607 in comment block; computed on point HR
# of total + PNIE separately.
#
# 4 components per VanderWeele 2014:
# CDE — Controlled direct effect (M held at reference)
# INT_ref — Reference interaction (exposure-only effect with M=ref)
# INT_med — Mediated interaction (interaction × mediator change)
# PIE — Pure indirect effect
# Total = CDE + INT_ref + INT_med + PIE
#
# E-value formula (VanderWeele & Ding 2017 AIM -3.4):
# For HR > 1, rare outcome: E = HR + sqrt(HR × (HR - 1))
# For HR > 1, common outcome (>15%): E = sqrt(HR) + sqrt(sqrt(HR) × (sqrt(HR) - 1))
# For HR < 1 invert before applying. EValue::evalues.HR() handles all branches.
# Indirect (mediated) E-value interpretation NON-STANDARD: bounds the U → M → Y
# pathway confounding, not the A → Y residual confounding. Computed for the
# PNIE point estimate only and flagged "APPROXIMATE" in output.
# ============================================

set.seed(20260516)

library(dplyr)
library(survival)
library(survey)
library(CMAverse)
library(EValue)

cat("========================================\n")
cat("CMAverse 4-way decomposition \n")
cat("========================================\n\n")

# Load: prefer psi-attached cohort from 06_qgcomp_metals.R ----
if (file.exists("data/processed/nhanes_final_with_psi.RData")) {
  load("data/processed/nhanes_final_with_psi.RData")
  cat("Loaded nhanes_final_with_psi.RData (qgcomp psi attached)\n")
} else {
  cat("WARN: nhanes_final_with_psi.RData missing — falling back to nhanes_final.RData\n")
  cat("      qgcomp_psi will be NA; run 06_qgcomp_metals.R first.\n")
  load("data/processed/nhanes_final.RData")
  df_mort$qgcomp_psi_fib4    <- NA_real_
  df_mort$qgcomp_psi_mortall <- NA_real_
  df_mort$qgcomp_psi_mortcm  <- NA_real_
}

cat(sprintf("df_mort n=%d ; all-cause events=%d ; CM events=%d\n",
            nrow(df_mort),
            sum(df_mort$mort_allcause, na.rm = TRUE),
            sum(df_mort$mort_cm, na.rm = TRUE)))

# Outcome + mediator + exposure ----
df_mort$fib4_log <- log(pmax(df_mort$fib4, 0.01))

# [ + ] fix — break psi double-dipping:
# exposure must come from qgcomp_psi_fib4 (mediator outcome family),
# NOT qgcomp_psi_mortall (the same outcome family being decomposed).
df_mort$exposure_psi <- df_mort$qgcomp_psi_fib4
if (all(is.na(df_mort$exposure_psi))) {
  cat("WARN: qgcomp_psi_fib4 all NA — using row-sum of standardized metals as fallback\n")
  df_mort$exposure_psi <- with(df_mort,
    scale(LBXBPB, center = TRUE, scale = TRUE)[, 1] +
    scale(LBXBCD, center = TRUE, scale = TRUE)[, 1] +
    scale(LBXTHG, center = TRUE, scale = TRUE)[, 1] +
    scale(LBXBSE, center = TRUE, scale = TRUE)[, 1] +
    scale(LBXBMN, center = TRUE, scale = TRUE)[, 1]
  )
}

# Mediator: log(FIB-4) continuous
# Outcome: Cox on (permth, mort_allcause)
# Pre-exposure C (basec): age, sex, race, education, pir, smoke, drink
# Post-exposure L1 (postc): bmi, diabetes, hba1c, ldl — fix
df_mort$sex_male_i <- as.integer(df_mort$RIAGENDR == 1)

# LDL: NHANES LBDLDL (may need cycle-specific check; some cycles use LBDLDLSI mmol/L)
# fallback computation (Friedewald) handled in 03_clean; here assume df_mort$ldl exists
if (!"ldl" %in% names(df_mort)) {
  if ("LBDLDL" %in% names(df_mort)) {
    df_mort$ldl <- df_mort$LBDLDL
  } else if ("LBDLDLSI" %in% names(df_mort)) {
    df_mort$ldl <- df_mort$LBDLDLSI * 38.67  # mmol/L → mg/dL
  } else {
    df_mort$ldl <- NA_real_
  }
}
if (!"hba1c" %in% names(df_mort)) df_mort$hba1c <- df_mort$LBXGH

cm_vars <- c("exposure_psi", "fib4_log", "permth", "mort_allcause",
             "age", "sex_male_i", "race", "education", "pir",
             "smoke", "drink",
             "bmi", "diabetes", "hba1c", "ldl",
             "wt_pooled", "SDMVPSU", "SDMVSTRA")
df_cm <- df_mort %>%
  select(any_of(cm_vars)) %>%
  filter(if_all(c(exposure_psi, fib4_log, permth, mort_allcause,
                  age, sex_male_i, race, education, pir,
                  smoke, drink, bmi, diabetes), ~ !is.na(.)))
# LDL + HbA1c allowed to have some NA — drop rows missing both
df_cm <- df_cm %>% filter(!(is.na(hba1c) & is.na(ldl)))
df_cm$hba1c[is.na(df_cm$hba1c)] <- median(df_cm$hba1c, na.rm = TRUE)
df_cm$ldl[is.na(df_cm$ldl)]     <- median(df_cm$ldl,   na.rm = TRUE)
cat(sprintf("CMAverse analytic n=%d (events=%d)\n",
            nrow(df_cm), sum(df_cm$mort_allcause)))

if (!dir.exists("output/tables")) dir.create("output/tables", recursive = TRUE)
if (!dir.exists("output/figures")) dir.create("output/figures", recursive = TRUE)

# 4-way decomposition (cmest, g-formula) ----
# [] fix: model = "rb" → "gformula"
# rb assumes no exposure-induced mediator-outcome confounders. Our DAG has
# L1 = {bmi, diabetes, hba1c, ldl} affected by A and confounding M → Y, so
# only gformula (Robins 1986) or msm can identify path-specific effects when
# postc is non-empty (CMAverse docs explicit requirement).
#
# gformula API differences from rb (verified against
# https://bs1125.github.io/CMAverse/reference/cmest):
# REQUIRED additional arg: postcreg = list(<model spec>) — one entry per
# element of postc, regressing that L on A + C. Continuous L → "linear";
# binary L → "logistic".
# estimation must be "imputation" (Monte-Carlo g-computation).
# Wall time ~3× vs rb because each bootstrap iteration refits postcreg list
# + mreg + yreg + simulates counterfactuals. We reduce nboot 1000 → 500
# ( Bias — adequate per VanderWeele 2015 ).
#
# Per : BMI/diabetes/HbA1c/LDL go into postc (L1 mediator-confounders),
# pre-exposure C goes into basec. EMint=TRUE enables 4-way decomposition.
cat("\n[1/3] Fitting cmest (gformula method, 4-way, B=500) — expect 6-12 h ...\n")
t0 <- Sys.time()

# postcreg: one regression per L in postc, each on A + C (pre-exposure baseline).
# bmi (continuous) → linear; diabetes (binary 0/1) → logistic; hba1c (cont) → linear;
# ldl (cont) → linear. Order must match postc element order.
postc_regs <- list("linear", "logistic", "linear", "linear")

cm_fit <- tryCatch({
 # fix: CMAverse::cmest API does NOT accept yreg.args parameter.
 # For Cox (yreg = "coxph"), the time variable is passed via outcome= and the
 # binary event via event=. Previously outcome=event=binary which produced an
 # invalid Surv(0,1)-like spec. Verified against CMAverse 0.1.0 signature.
  CMAverse::cmest(
    data       = df_cm,
    model      = "gformula",
    outcome    = "permth",           # time variable for Cox
    event      = "mort_allcause",    # binary event indicator
    exposure   = "exposure_psi",
    mediator   = "fib4_log",
    basec      = c("age", "sex_male_i", "race", "education", "pir",
                   "smoke", "drink"),
    postc      = c("bmi", "diabetes", "hba1c", "ldl"),
    EMint      = TRUE,
    mreg       = list("linear"),
    yreg       = "coxph",
    postcreg   = postc_regs,   # gformula requires postcreg
    astar      = quantile(df_cm$exposure_psi, 0.25, na.rm = TRUE),
    a          = quantile(df_cm$exposure_psi, 0.75, na.rm = TRUE),
    mval       = list(median(df_cm$fib4_log, na.rm = TRUE)),
    estimation = "imputation",
    inference  = "bootstrap",
    nboot      = 500,
    boot.ci.type = "per",
    multimp    = FALSE
  )
}, error = function(e) {
  cat("ERROR in cmest:\n", conditionMessage(e), "\n")
  cat("Saving partial input for debug...\n")
  saveRDS(df_cm, "data/processed/cmaverse_input_partial.rds")
  NULL
})

t1 <- Sys.time()
cat(sprintf("cmest fit done. Wall time: %.2f h\n",
            as.numeric(difftime(t1, t0, units = "hours"))))

# Extract 4 components + proportion of total ----
fourway_summary <- if (!is.null(cm_fit)) {
  ss <- tryCatch(summary(cm_fit), error = function(e) NULL)
  if (!is.null(ss)) {
 # Convert cmest summary effects table to flat df
    eff_names <- c("Rcde", "Rpnde", "Rtnde", "Rpnie", "Rtnie", "Rte",
                   "ERcde", "ERintref", "ERintmed", "ERpnie")
    if (!is.null(ss$effect.pe)) {
      data.frame(
        effect = names(ss$effect.pe),
        estimate = as.numeric(ss$effect.pe),
        lcl = if (!is.null(ss$effect.ci.low)) as.numeric(ss$effect.ci.low) else NA,
        ucl = if (!is.null(ss$effect.ci.high)) as.numeric(ss$effect.ci.high) else NA,
        stringsAsFactors = FALSE
      )
    } else NULL
  } else NULL
} else NULL

if (!is.null(fourway_summary)) {
  write.csv(fourway_summary, "output/tables/cmaverse_4way_effects.csv", row.names = FALSE)
  cat("\n4-way effects:\n"); print(fourway_summary)
}

# E-value for total + indirect effects ----
# Note : E-value for indirect (mediated) effect is non-trivial;
# we compute on the point HR estimate of total effect and PIE separately and
# flag the indirect interpretation as approximate.
cat("\n[2/3] E-values ...\n")
evalue_df <- tryCatch({
  if (!is.null(cm_fit) && !is.null(cm_fit$effect.pe)) {
    eff <- cm_fit$effect.pe
 # Total effect (Rte) E-value
    te_hr <- as.numeric(eff["Rte"])
    pnie_hr <- as.numeric(eff["Rpnie"]) # pure indirect effect HR
 # Build placeholder rows; user will fill lower CI from bootstrap if needed.
    rbind(
      data.frame(component = "Total effect (Rte)",
                 hr = te_hr,
                 evalue = EValue::evalues.HR(te_hr, rare = FALSE)["E-values","point"],
                 stringsAsFactors = FALSE),
      data.frame(component = "Pure indirect (Rpnie, APPROXIMATE)",
                 hr = pnie_hr,
                 evalue = EValue::evalues.HR(pnie_hr, rare = FALSE)["E-values","point"],
                 stringsAsFactors = FALSE)
    )
  } else NULL
}, error = function(e) {
  cat("E-value error:", conditionMessage(e), "\n"); NULL
})
if (!is.null(evalue_df)) {
  write.csv(evalue_df, "output/tables/cmaverse_evalues.csv", row.names = FALSE)
  print(evalue_df)
}

# Weighted vs unweighted sensitivity comparison ----
# KS-5: main 4-way is unweighted; weighted total effect via svyglm
# direct-method comparison shown here for direction/magnitude check.
cat("\n[3/3] Weighted vs unweighted sensitivity (svyglm direct method) ...\n")

design_w <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA,
                       weights = ~wt_pooled, data = df_cm, nest = TRUE)

# Unweighted Cox total effect (exposure only)
unwtd <- coxph(Surv(permth, mort_allcause) ~ exposure_psi + age + sex_male_i +
                 race + education + pir + smoke + drink,
               data = df_cm)
# Weighted Cox via survey::svycoxph
wtd <- tryCatch({
  survey::svycoxph(Surv(permth, mort_allcause) ~ exposure_psi + age + sex_male_i +
                     race + education + pir + smoke + drink,
                   design = design_w)
}, error = function(e) {
  cat("svycoxph error:", conditionMessage(e), "\n"); NULL
})

comparison_df <- data.frame(
  model = c("Unweighted Cox", "Weighted (svycoxph)"),
  hr_psi = c(exp(coef(unwtd)["exposure_psi"]),
             if (!is.null(wtd)) exp(coef(wtd)["exposure_psi"]) else NA),
  hr_lcl = c(exp(confint(unwtd)["exposure_psi", 1]),
             if (!is.null(wtd)) exp(confint(wtd)["exposure_psi", 1]) else NA),
  hr_ucl = c(exp(confint(unwtd)["exposure_psi", 2]),
             if (!is.null(wtd)) exp(confint(wtd)["exposure_psi", 2]) else NA),
  stringsAsFactors = FALSE
)
write.csv(comparison_df, "output/tables/cmaverse_wt_unwt_compare.csv", row.names = FALSE)
cat("\nWeighted vs unweighted total effect:\n"); print(comparison_df)

# Save full ----
save(cm_fit, fourway_summary, evalue_df, comparison_df, df_cm,
     file = "output/tables/cmaverse_4way.RData")

cat("\n保存:\n")
cat("  output/tables/cmaverse_4way.RData\n")
cat("  output/tables/cmaverse_4way_effects.csv\n")
cat("  output/tables/cmaverse_evalues.csv\n")
cat("  output/tables/cmaverse_wt_unwt_compare.csv\n")

cat("\nDONE 07_cmaverse_4way.R\n")
