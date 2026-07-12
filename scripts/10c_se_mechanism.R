# / 10c_se_mechanism.R
# Is Se's FIB-4-only inverse slope age-driven or ALT-driven?
# FIB-4 = age*AST/(PLT*sqrt(ALT)); APRI = (AST/40)/PLT*100.
# Analytically: Se_slope(log-FIB4) - Se_slope(log-APRI) = Se->log(age) - 0.5*Se->log(ALT).
set.seed(20260516)
suppressPackageStartupMessages({ library(survey); library(dplyr) })
options(survey.lonely.psu="adjust")
load("data/processed/nhanes_final.RData")
nf <- nhanes_final
nf$sex_male_i <- as.integer(nf$RIAGENDR==1)
des <- svydesign(ids=~SDMVPSU, strata=~SDMVSTRA, weights=~wt_pooled, data=nf, nest=TRUE)
covs <- "sex_male_i + race + pir + education + smoke"  # NOT age: we want Se's raw assoc with age
b <- function(lhs){
  f <- as.formula(paste(lhs, "~ scale(log(LBXBSE)) +", covs))
  sc <- summary(svyglm(f, design=des))$coef
  c(beta=unname(sc[2,1]), p=unname(sc[2,ncol(sc)]))
}
age <- b("I(log(RIDAGEYR))"); alt <- b("log(alt_unl)"); ast <- b("log(ast_unl)")
cat(sprintf("Se -> log(age) : beta=%+.4f p=%.3g\n", age[1], age[2]))
cat(sprintf("Se -> log(ALT) : beta=%+.4f p=%.3g\n", alt[1], alt[2]))
cat(sprintf("Se -> log(AST) : beta=%+.4f p=%.3g\n", ast[1], ast[2]))
cat(sprintf("\nFIB-4-only Se slope decomposition: age term=%+.4f ; -0.5*ALT term=%+.4f ; sum=%+.4f (observed FIB4-APRI diff ~ -0.022)\n",
            age[1], -0.5*alt[1], age[1]-0.5*alt[1]))
