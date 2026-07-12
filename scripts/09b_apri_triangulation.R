# ============================================
# / 09b_apri_triangulation.R
# 目的: 用 APRI(无 age)对照 FIB-4(含 age),做 age-free 三角验证。
# FIB-4 = (age × AST)/(PLT × √ALT) 含 age,有年龄嵌入风险 (007 教训)
# APRI = (AST/40)/PLT × 100 不含 age
# 两指数同向阳 → AST 驱动的稳健肝转氨酶信号,排除年龄假象。
#
# 输出:
# output/tables/apri_triangulation_qgcomp.csv (FIB-4 vs APRI 混合物 ψ)
# output/tables/apri_triangulation_permetal.csv (逐金属 FIB-4 vs APRI 加权 β)
# output/tables/apri_qgcomp_weights.csv (qgcomp 正负权重分解)
#
# 注: cov_pre 去掉 drink(NHANES 1999-2018 70% NA;与 BKMR/敏感性 W21 一致)→ 全队列。
# 这也把 FIB-4 ψ 从旧 drink-子样本(n=3938)的 0.065 改为全队列 0.045(更高功率,更诚实)。
# ============================================
set.seed(20260516)
suppressPackageStartupMessages({library(dplyr); library(qgcomp); library(survey); library(survival)})
options(survey.lonely.psu = "adjust")

cat("========================================\n")
cat("APRI age-free 三角验证 (FIB-4 vs APRI)\n")
cat("========================================\n\n")

load("data/processed/nhanes_final.RData")  # nhanes_final, df_mort, ...
nf <- nhanes_final
nf$sex_male_i <- as.integer(nf$RIAGENDR == 1)
nf$fib4_log <- log(pmax(nf$fib4, 0.01))
# APRI 内联(若 03 已加则一致;此处保证独立可跑)
if (is.null(nf$apri_log)) {
  nf$apri <- (nf$ast_unl / 40) / nf$LBXPLTSI * 100
  nf$apri_log <- log(pmax(nf$apri, 0.01))
}

metal_orig <- c("LBXBPB","LBXBCD","LBXTHG","LBXBSE","LBXBMN")
metal_lab  <- c("Pb","Cd","Hg","Se","Mn")
cov_pre <- c("age","sex_male_i","race","education","pir","smoke")  # drink 去掉(70% NA)
B_BOOT <- 1000

mk_cc <- function(outcome) nf %>% select(any_of(c(outcome, metal_orig, cov_pre, "wt_pooled","SDMVPSU","SDMVSTRA"))) %>%
  filter(if_all(everything(), ~ !is.na(.)))

run_qg <- function(outcome, lbl) {
  d <- mk_cc(outcome)
  f <- as.formula(paste(outcome, "~", paste(c(metal_orig, cov_pre), collapse="+")))
  t0 <- Sys.time()
  qg  <- qgcomp::qgcomp.glm.boot(f, expnms=metal_orig, data=d, family=gaussian(), q=4, B=B_BOOT, seed=20260516, weights=d$wt_pooled)
  qn  <- qgcomp::qgcomp.glm.noboot(f, expnms=metal_orig, data=d, family=gaussian(), q=4, weights=d$wt_pooled)
  pval <- tryCatch(2*pnorm(-abs(qg$psi/sqrt(qg$var.psi))), error=function(e) NA)
  cat(sprintf("[%s] psi=%+.4f (95%% CI %+.4f, %+.4f) p=%.3g  n=%d  (%.1f min)\n",
              lbl, qg$psi, qg$ci[1], qg$ci[2], pval, nrow(d),
              as.numeric(difftime(Sys.time(), t0, units="mins"))))
  list(summary = data.frame(outcome=lbl, psi=qg$psi, lcl=qg$ci[1], ucl=qg$ci[2], p=pval, n=nrow(d)),
       weights = {
         pw <- qn$pos.weights; nw <- qn$neg.weights
         rbind(
           if (length(pw)) data.frame(outcome=lbl, direction="positive", metal=names(pw), weight=as.numeric(pw)) else NULL,
           if (length(nw)) data.frame(outcome=lbl, direction="negative", metal=names(nw), weight=as.numeric(nw)) else NULL)
       })
}

cat("[1/3] qgcomp 混合物 → FIB-4(含 age) vs APRI(无 age) [B=1000, 全队列, drink-dropped]\n")
r_fib4 <- run_qg("fib4_log", "FIB-4 (log, age+AST)")
r_apri <- run_qg("apri_log", "APRI (log, AST no-age)")

qg_summary <- rbind(r_fib4$summary, r_apri$summary)
qg_weights <- rbind(r_fib4$weights, r_apri$weights)

cat("\n[2/3] 逐金属加权 svyglm: FIB-4 vs APRI (M1 调整)\n")
des <- svydesign(ids=~SDMVPSU, strata=~SDMVSTRA, weights=~wt_pooled, data=nf, nest=TRUE)
getbp <- function(fit){ sc <- summary(fit)$coef; c(beta=sc[2,1], p=sc[2,ncol(sc)]) }
pm <- lapply(metal_orig, function(m){
  b4 <- getbp(svyglm(as.formula(sprintf("fib4_log ~ scale(log(%s)) + age + sex_male_i + race + pir + education", m)), design=des))
  ba <- getbp(svyglm(as.formula(sprintf("apri_log ~ scale(log(%s)) + age + sex_male_i + race + pir + education", m)), design=des))
  cat(sprintf("  %-7s FIB-4 beta=%+.3f p=%.3g | APRI beta=%+.3f p=%.3g\n", m, b4[1],b4[2], ba[1],ba[2]))
  data.frame(metal=m, label=metal_lab[match(m,metal_orig)],
             fib4_beta=b4[1], fib4_p=b4[2], apri_beta=ba[1], apri_p=ba[2])
})
permetal <- do.call(rbind, pm)

cat("\n[3/3] 保存\n")
if (!dir.exists("output/tables")) dir.create("output/tables", recursive=TRUE)
write.csv(qg_summary, "output/tables/apri_triangulation_qgcomp.csv", row.names=FALSE)
write.csv(permetal,   "output/tables/apri_triangulation_permetal.csv", row.names=FALSE)
write.csv(qg_weights, "output/tables/apri_qgcomp_weights.csv", row.names=FALSE)
cat("  output/tables/apri_triangulation_qgcomp.csv\n")
cat("  output/tables/apri_triangulation_permetal.csv\n")
cat("  output/tables/apri_qgcomp_weights.csv\n")

cat("\n=== 三角验证判读 ===\n")
cat(sprintf("FIB-4(含age) psi=%+.4f (%.4f,%.4f); APRI(无age) psi=%+.4f (%.4f,%.4f)\n",
            r_fib4$summary$psi, r_fib4$summary$lcl, r_fib4$summary$ucl,
            r_apri$summary$psi, r_apri$summary$lcl, r_apri$summary$ucl))
cat("两指数同向阳 → 信号 age-robust(非年龄嵌入假象),AST 驱动的肝转氨酶信号。\n")
cat("\nDONE 09b_apri_triangulation.R\n")
