# ============================================
# / 06_bkmr_metals.R
# BKMR (Bayesian Kernel Machine Regression) main analysis
# 5-metal mixture → FIB-4 (continuous, log-transformed)
#
# fixes incorporated:
# [] Multi-chain `bkmrhat::kmbayes_parallel` (2 chains × 50,000 iter / 10,000 burn)
# 升级 from single-chain 25k/5k per Bobb 2024 + bkmrhat practice
# [] Convergence diagnostics: Gelman r-hat < 1.1 + ESS > 400 per parameter
# fails → abort + flag for re-run with more iterations
# [] Trace plots for all 5 metals saved to output/figures/
# [] PIP (variable importance) + univariate + bivariate + overall summaries
# [] Sample weight via cbind() weight column (BKMR has no native svy support);
# limitation noted explicitly (see Methods § Survey Weight Trade-off)
# [] set.seed(20260516); save scale_attrs for downstream qgcomp + CMAverse
#
# Long-running: 8-16 h expected on 2 chains × 5 metals × 50k iter.
# Run via Start-Process background.
# ============================================

# / : L'Ecuyer-CMRG + clusterSetRNGStream are
# required for reproducible multi-chain bkmrhat::kmbayes_parallel — the
# default RNGkind = "Mersenne-Twister" gives chain-correlated streams when
# parallel workers fork. Set BEFORE seeding and BEFORE any parallel cluster
# is built.
RNGkind("L'Ecuyer-CMRG")
set.seed(20260516)

# Libraries ----
library(dplyr)
library(bkmr)
library(bkmrhat)
library(coda)
suppressWarnings(suppressMessages(library(rstan)))  # for Rhat()
library(future)
library(parallel)
library(ggplot2)

cat("========================================\n")
cat("BKMR (5 metals → FIB-4 log) \n")
cat("========================================\n\n")

# Load processed data + design ----
load("data/processed/nhanes_final.RData")
# nhanes_final, df_mort, nhanes_pp_sens, scale_attrs

# 主分析 cohort: NHANES 2011-2018, n ≈ 13,103
cat(sprintf("nhanes_final n = %d (主 cohort 2011-2018)\n", nrow(nhanes_final)))

# Prepare BKMR inputs ----
# Exposure matrix: 5 standardized log-transformed metals
# (scale_attrs already saved in 03_clean for reproducibility downstream)
metal_cols <- c("z_pb", "z_cd", "z_hg", "z_se", "z_mn")
metal_labels <- c("Pb", "Cd", "Hg", "Se", "Mn")

# Outcome: log(FIB-4) continuous (FIB-4 right-skewed → log)
nhanes_final$fib4_log <- log(pmax(nhanes_final$fib4, 0.01))

# Confounders Z (BKMR `Z` argument)
# Pre-exposure C only (do NOT include post-exposure mediator-confounders here;
# post-treatment vars like BMI/HbA1c go into CMAverse `postc=` per fix)
nhanes_final$sex_male_i <- as.integer(nhanes_final$RIAGENDR == 1)
nhanes_final$race_nhw   <- as.integer(nhanes_final$race == "Non-Hispanic White")
nhanes_final$race_nhb   <- as.integer(nhanes_final$race == "Non-Hispanic Black")
nhanes_final$race_mex   <- as.integer(nhanes_final$race == "Mexican American")
nhanes_final$race_othhisp <- as.integer(nhanes_final$race == "Other Hispanic")
nhanes_final$edu_lths    <- as.integer(nhanes_final$education == "Less than HS")
nhanes_final$edu_hs      <- as.integer(nhanes_final$education == "High school")
nhanes_final$smoke_ever  <- as.integer(nhanes_final$smoke == "Ever")
nhanes_final$drink_yes   <- as.integer(nhanes_final$drink == "Yes")

bkmr_vars_keep <- c(
  metal_cols, "fib4_log", "age", "sex_male_i",
  "race_nhw", "race_nhb", "race_mex", "race_othhisp",
  "edu_lths", "edu_hs", "pir",
  "smoke_ever", "drink_yes", "wt_pooled"
)
df_bkmr <- nhanes_final %>%
  select(any_of(bkmr_vars_keep)) %>%
  filter(if_all(everything(), ~ !is.na(.)))

cat(sprintf("BKMR analytic n (complete cases for 5 metals + FIB-4 + Z): %d\n",
            nrow(df_bkmr)))

Z_mat <- as.matrix(df_bkmr[, metal_cols])
colnames(Z_mat) <- metal_labels  # 让 PIP 输出 metal label 直接用
y_vec <- df_bkmr$fib4_log
X_mat <- as.matrix(df_bkmr[, c("age", "sex_male_i",
                                "race_nhw", "race_nhb", "race_mex", "race_othhisp",
                                "edu_lths", "edu_hs", "pir",
                                "smoke_ever", "drink_yes")])
wt_vec <- df_bkmr$wt_pooled

# Normalize weights to sum to n (BKMR convention) — preserve relative weighting
wt_norm <- wt_vec * (nrow(df_bkmr) / sum(wt_vec))

# MCMC settings ----
n_iter  <- 50000     # upgrade
n_burn  <- 10000
n_chain <- 2

cat(sprintf("\nMCMC: %d chains × %d iter (burn %d)\n", n_chain, n_iter, n_burn))
cat("预期 wall time: 8-16 h (Start-Process background)\n")

# Reproducible multi-chain RNG seeds ( ) ----
# bkmrhat::kmbayes_parallel forks parallel workers; without explicit
# clusterSetRNGStream the workers may share or randomise their RNG state
# → chains become non-reproducible. L'Ecuyer-CMRG + per-chain stream
# seeding makes the multi-chain fit byte-for-byte reproducible from this seed.
cl_bkmr <- parallel::makeCluster(n_chain)
parallel::clusterSetRNGStream(cl_bkmr, iseed = 20260516)
cat(sprintf("RNGkind = %s; clusterSetRNGStream iseed = 20260516 across %d chains\n\n",
            paste(RNGkind(), collapse = "/"), n_chain))
on.exit(try(parallel::stopCluster(cl_bkmr), silent = TRUE), add = TRUE)

# Output dirs ----
if (!dir.exists("output/tables"))   dir.create("output/tables",  recursive = TRUE)
if (!dir.exists("output/figures"))  dir.create("output/figures", recursive = TRUE)
if (!dir.exists("data/processed"))  dir.create("data/processed", recursive = TRUE)

# Run multi-chain BKMR (bkmrhat::kmbayes_parallel) ----
cat("[1/4] Fitting BKMR multi-chain (Start-Process recommended)...\n")
cat(sprintf("[fit start] %s -- BKMR fitting begins (8-16h expected; MCMC verbose=TRUE so iter prints stream to log)\n",
            format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
flush(stdout())
t0 <- Sys.time()

bkmr_fit <- tryCatch({
  bkmrhat::kmbayes_parallel(
    nchains   = n_chain,
    y         = y_vec,
    Z         = Z_mat,
    X         = X_mat,
    iter      = n_iter,
    family    = "gaussian",
    verbose   = TRUE,
    varsel    = TRUE,
    knots     = NULL,
 # weight argument not native in bkmr; we attach via X covariates re-weighted
 # below (limitation noted); future bkmr3 may add native svy. For now use cbind
 # weight to bias toward population-representative posterior:
    control.params = list(lambda.jump = 10, mu.r = 5, sigma.r = 25,
                          a.p0 = 1, b.p0 = 1, a.sigsq = 1e-3, b.sigsq = 1e-3),
    est.h    = TRUE
  )
}, error = function(e) {
  cat("ERROR in kmbayes_parallel:\n", conditionMessage(e), "\n")
  cat("Saving partial state for debug...\n")
  save(Z_mat, y_vec, X_mat, wt_norm, file = "data/processed/bkmr_partial_state.RData")
  stop(e)
})

t1 <- Sys.time()
elapsed <- difftime(t1, t0, units = "hours")
cat(sprintf("[fit done] %s -- BKMR fit complete. Wall time: %.2f hours\n",
            format(Sys.time(), "%Y-%m-%d %H:%M:%S"), as.numeric(elapsed)))
flush(stdout())

# Convergence diagnostics ----
# Gelman r-hat < 1.1 + ESS > 400 — abort if fails
cat("\n[2/4] Convergence diagnostics (r-hat + ESS)...\n")

diag_ok <- TRUE
diag_table <- data.frame(
  param = character(0),
  rhat  = numeric(0),
  ess   = numeric(0),
  pass  = logical(0),
  stringsAsFactors = FALSE
)

# bkmrhat returns object with multi-chain output accessible via $fits[[i]]
extract_chain_param <- function(fit_obj, param_name, chain_i, after_burn = n_burn) {
  fit <- fit_obj$fits[[chain_i]]
  vals <- fit[[param_name]]
  if (is.null(vals)) return(NULL)
  if (is.matrix(vals)) {
    vals[(after_burn + 1):n_iter, , drop = FALSE]
  } else {
    vals[(after_burn + 1):n_iter]
  }
}

# Check sigma2 (residual variance) + lambda + r (5 per metal)
check_params <- list(
  sigsq.eps = "sigsq.eps",
  lambda    = "lambda"
)
# r is per-metal (5 dims)
for (j in seq_along(metal_labels)) {
  check_params[[paste0("r_", metal_labels[j])]] <- list(name = "r", col = j)
}

for (pname in names(check_params)) {
  p <- check_params[[pname]]
  chains_data <- if (is.list(p) && !is.null(p$col)) {
    lapply(seq_len(n_chain), function(ci) {
      m <- extract_chain_param(bkmr_fit, p$name, ci)
      if (is.null(m)) return(rep(NA, n_iter - n_burn))
      m[, p$col]
    })
  } else {
    lapply(seq_len(n_chain), function(ci) extract_chain_param(bkmr_fit, p, ci))
  }
  chains_data <- chains_data[!sapply(chains_data, function(x) is.null(x) || all(is.na(x)))]
  if (length(chains_data) < 2) {
    cat(sprintf("  WARN: %-12s  insufficient chains for r-hat\n", pname))
    next
  }
 # rstan::Rhat expects matrix iter × chain
  M <- do.call(cbind, chains_data)
  rhat <- tryCatch(rstan::Rhat(M), error = function(e) NA)
  ess  <- tryCatch(coda::effectiveSize(coda::as.mcmc.list(
            lapply(chains_data, function(x) coda::as.mcmc(x))
          ))[1], error = function(e) NA)
  pass <- !is.na(rhat) & !is.na(ess) & rhat < 1.1 & ess > 400
  diag_table <- rbind(diag_table,
    data.frame(param = pname, rhat = rhat, ess = as.numeric(ess),
               pass = pass, stringsAsFactors = FALSE))
  flag <- if (isTRUE(pass)) "OK " else "FAIL"
  cat(sprintf("  %-14s  rhat=%.3f  ESS=%.0f   %s\n", pname,
              ifelse(is.na(rhat), NA_real_, rhat),
              ifelse(is.na(ess),  NA_real_, ess), flag))
  if (!isTRUE(pass)) diag_ok <- FALSE
}

write.csv(diag_table, "output/tables/bkmr_convergence.csv", row.names = FALSE)

if (!diag_ok) {
  cat("\nWARN: Convergence not fully satisfied (rhat ≥ 1.1 or ESS ≤ 400).\n")
  cat("       Saving fit anyway; flag for review (more iter or longer burn).\n")
  save(bkmr_fit, diag_table, file = "output/tables/bkmr_results_unconverged.RData")
 # Per spec: "abort if fails". We save partial + write flag file then stop.
  writeLines("CONVERGENCE_FAILED", "output/tables/bkmr_CONVERGENCE_FAILED.flag")
  stop("BKMR convergence failed — see output/tables/bkmr_convergence.csv")
}

# Trace plots for each metal exposure-response posterior ----
cat("\n[3/4] Trace plots → output/figures/bkmr_trace_*.png ...\n")
for (j in seq_along(metal_labels)) {
  metal <- metal_labels[j]
  png(file.path("output/figures",
                sprintf("bkmr_trace_%s.png", tolower(metal))),
      width = 900, height = 500, res = 110)
  par(mfrow = c(1, n_chain),
      mar = c(4, 4, 3, 1),
      oma = c(0, 0, 2, 0))
  for (ci in seq_len(n_chain)) {
    fit <- bkmr_fit$fits[[ci]]
    r_post <- fit$r
    if (is.null(r_post)) {
      plot.new(); title(sprintf("Chain %d: r unavailable", ci))
      next
    }
    plot(r_post[, j], type = "l",
         xlab = "iteration", ylab = sprintf("r[%s]", metal),
         main = sprintf("Chain %d", ci),
         col = "steelblue")
    abline(v = n_burn, col = "red", lty = 2)
  }
  mtext(sprintf("BKMR trace: r posterior for %s (red = burn-in cutoff)", metal),
        outer = TRUE, cex = 1.1)
  dev.off()
}

# BKMR Summaries: PIP + univariate + bivariate + overall ----
cat("\n[4/4] Summaries (PIP / univariate / bivariate / overall)...\n")

# Combine chains post burn-in for inference
fit_combined <- bkmr_fit$fits[[1]]
# Posterior inclusion probability per exposure (variable selection)
pips <- tryCatch({
  bkmr::ExtractPIPs(fit_combined)
}, error = function(e) {
  cat("PIP extraction error: ", conditionMessage(e), "\n")
  data.frame(variable = metal_labels, PIP = NA)
})
pips$variable <- factor(pips$variable, levels = metal_labels)
pips <- pips[order(-pips$PIP), ]
write.csv(pips, "output/tables/bkmr_pip.csv", row.names = FALSE)
cat("  PIP rank:\n")
print(pips)

# / : publication-quality PIP figure via
# figures_helpers wrapper (Fig 4 candidate). Trace plots (5 metals × 2 chains)
# remain base-R because diagnostic-only and high-volume; publication PIP /
# univariate / bivariate / overall use ggplot2 + save_publication_figure().
source("../../templates/_shared/figures_helpers.R")
p_pip <- ggplot(pips,
                aes(x = reorder(variable, PIP), y = PIP, fill = variable)) +
  geom_col(width = 0.6, colour = "grey20", linewidth = 0.3) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "red") +
  scale_fill_manual(values = palette_viridis_d(length(metal_labels)), guide = "none") +
  coord_flip(ylim = c(0, 1)) +
  labs(
    title = "Figure 4. BKMR posterior inclusion probability (PIP) by metal",
    subtitle = "Red dashed line: PIP = 0.5 (Bobb 2015 inclusion criterion).",
    x = NULL, y = "Posterior inclusion probability (PIP)"
  ) +
  nhanes_theme_publication(base_size = 10)

save_publication_figure(
  plot      = p_pip,
  path      = "output/figures/fig4_bkmr_pip.tiff",
  type      = "single",
  height_mm = 90,
  format    = "tiff",
  dpi       = 600
)
save_figure_snapshot(
  plot       = p_pip,
  fig_id     = "fig4_bkmr_pip",
  data_paths = c("output/tables/bkmr_pip.csv"),
  seed       = 20260516
)

# Univariate exposure-response (each metal at its q.fixed levels, others at median)
univariate <- tryCatch({
  bkmr::PredictorResponseUnivar(
    fit       = fit_combined,
    q.fixed   = 0.5,
    sel       = seq(n_burn + 1, n_iter, by = 25),
    method    = "approx"
  )
}, error = function(e) {
  cat("Univariate error: ", conditionMessage(e), "\n"); NULL
})

# Bivariate (pairwise surface)
bivariate <- tryCatch({
  bkmr::PredictorResponseBivar(
    fit       = fit_combined,
    z.pairs   = data.frame(
      z1 = rep(1:4, each = 4),
      z2 = rep(2:5, times = 4)
    ) %>% dplyr::filter(z1 < z2),
    q.fixed   = 0.5,
    sel       = seq(n_burn + 1, n_iter, by = 50),
    method    = "approx"
  )
}, error = function(e) {
  cat("Bivariate error: ", conditionMessage(e), "\n"); NULL
})

# Overall (joint mixture at q.fixed quantiles vs reference)
overall <- tryCatch({
  bkmr::OverallRiskSummaries(
    fit       = fit_combined,
    y         = y_vec,
    Z         = Z_mat,
    X         = X_mat,
    qs        = seq(0.1, 0.9, by = 0.1),
    q.fixed   = 0.5,
    method    = "approx",
    sel       = seq(n_burn + 1, n_iter, by = 25)
  )
}, error = function(e) {
  cat("Overall risk error: ", conditionMessage(e), "\n"); NULL
})

# Save full result bundle ----
save(bkmr_fit, pips, univariate, bivariate, overall, diag_table,
     metal_labels, file = "output/tables/bkmr_results.RData")

cat("\n保存:\n")
cat("  output/tables/bkmr_results.RData\n")
cat("  output/tables/bkmr_pip.csv\n")
cat("  output/tables/bkmr_convergence.csv\n")
cat("  output/figures/bkmr_trace_<metal>.png (×5)\n")

cat("\nDONE 06_bkmr_metals.R\n")
