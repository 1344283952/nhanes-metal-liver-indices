# ============================================
# / 15_evalue.R — E-value (VanderWeele 2017) for primary + sensitivity HRs
#
# Per (Layer 3 compliance) + :
# E-value = HR + sqrt(HR × (HR − 1)) for point estimate
# E-value_LL = HR_LL + sqrt(HR_LL × (HR_LL − 1)) for 95% CI lower limit
# Reference: VanderWeele & Ding 2017 Ann Intern Med DOI 10.7326/M16-2607
# R package: EValue::evalues.HR()
# ============================================

set.seed(20260516)
suppressPackageStartupMessages({
  library(dplyr); library(EValue)
})
cat("========================================\n")
cat("E-value for primary Cox + Fine-Gray HR estimates\n")
cat("========================================\n\n")

load("output/tables/cox_finegray_results.RData")

# E-value calculation for all-cause Cox HR per metal × model
calc_ev <- function(hr, lci, uci, rare_event_rate = 0.06) {
 # Use evalues.HR; if rare, treat HR as RR; else need conversion (here we
 # use the rare-outcome assumption per VanderWeele 2017 for cardiometabolic
 # mortality where 266 / 13,080 = 2.0% rare).
  if (is.na(hr) || hr <= 0) return(c(EV_point = NA_real_, EV_lcl = NA_real_))
  tryCatch({
    ev <- evalues.HR(est = hr, lo = lci, hi = uci, rare = TRUE)
    c(EV_point = ev["E-values", "point"], EV_lcl = ev["E-values", "lower"])
  }, error = function(e) c(EV_point = NA_real_, EV_lcl = NA_real_))
}

# All-cause Cox ----
cat("\n[1/3] All-cause Cox HR E-values ...\n")
allcause_ev <- cox_all_df %>%
  rowwise() %>%
  mutate(ev = list(calc_ev(HR, lci, uci, rare_event_rate = 781 / 13149))) %>%
  ungroup() %>%
  mutate(EV_point = sapply(ev, function(x) x["EV_point"]),
         EV_lcl   = sapply(ev, function(x) x["EV_lcl"])) %>%
  select(-ev)
allcause_M2 <- allcause_ev %>% filter(model == "M2")
print(allcause_M2 %>% select(metal, HR, lci, uci, p, EV_point, EV_lcl))

# Cardiometabolic cause-specific WEIGHTED Cox HR (PRIMARY CM; ) ----
# 改用加权 cause-specific Cox(全队列 251 事件)而非旧 8 事件 Fine-Gray(SHR 2.61 假象)。
cat("\n[2/3] Cardiometabolic cause-specific weighted Cox HR E-values (251 events) ...\n")
cm_ev <- cox_cm_df %>%
  rowwise() %>%
  mutate(ev = list(calc_ev(HR, lci, uci, rare_event_rate = 251 / 12612))) %>%
  ungroup() %>%
  mutate(EV_point = sapply(ev, function(x) x["EV_point"]),
         EV_lcl   = sapply(ev, function(x) x["EV_lcl"])) %>%
  select(-ev)
cm_M2 <- cm_ev %>% filter(model == "M2")
print(cm_M2 %>% select(metal, HR, lci, uci, p, EV_point, EV_lcl))

# Interpretation summary ----
cat("\n[3/3] Interpretation: how strong an unmeasured confounder would need to be ...\n")
cat("E-value of 2.0 means an unmeasured confounder would need to be associated\n")
cat("with both exposure and outcome by RR=2.0 to fully explain away the observed HR.\n")
cat("Higher E-value = more robust to unmeasured confounding (VanderWeele 2017).\n")

# Save
if (!dir.exists("output/tables")) dir.create("output/tables", recursive = TRUE)
write.csv(allcause_M2 %>% select(metal, model, HR, lci, uci, p, EV_point, EV_lcl),
          "output/tables/evalue_allcause_M2.csv", row.names = FALSE)
write.csv(cm_M2 %>% select(metal, model, HR, lci, uci, p, EV_point, EV_lcl),
          "output/tables/evalue_cardiometabolic_M2.csv", row.names = FALSE)
save(allcause_ev, cm_ev,
     file = "output/tables/evalue_results.RData")

cat("\n保存:\n")
cat("  output/tables/evalue_allcause_M2.csv (5 metals × all-cause Cox HR + EV)\n")
cat("  output/tables/evalue_cardiometabolic_M2.csv (5 metals × Fine-Gray SHR + EV)\n")
cat("\nDONE 15_evalue.R\n")
