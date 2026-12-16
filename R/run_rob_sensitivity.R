# Risk-of-bias sensitivity analyses using OHAT tiers (data/quality/OHAT_risk_of_bias.csv).
# Tier 1 = key questions (confounding, exposure, outcome) all probably/definitely low and most others low;
# Tier 3 = at least 2 of 3 key questions probably/definitely high and most others high; Tier 2 = the rest.
# Hartung-Knapp CIs and 95% prediction intervals. Run from the repository root: Rscript R/run_rob_sensitivity.R
suppressMessages({library(readxl); library(metafor)})
f    <- file.path("data", "ALAN_meta_analysis_dataset.xlsx")
rob  <- read.csv(file.path("data", "quality", "OHAT_risk_of_bias.csv"), check.names = FALSE)
tier <- setNames(rob$OHAT_tier, rob$study)
gdm <- as.data.frame(read_excel(f, "GDM_meta")); ptb <- as.data.frame(read_excel(f, "PTB_meta"))
G <- gdm[gdm$role == "Primary (1st trimester)", ]
P <- ptb[ptb$role == "Primary (main pregnancy-related window)", ]
G$tier <- tier[G$study]; P$tier <- tier[P$study]

fit <- function(d, label) {
  if (nrow(d) < 2) return(data.frame(analysis = label, k = nrow(d), studies = paste(d$study, collapse = "; "),
    OR = if (nrow(d)) exp(d$yi_log_per_SD) else NA, HK_lo = NA, HK_hi = NA, p_HK = NA,
    Wald_lo = NA, Wald_hi = NA, PI_lo = NA, PI_hi = NA, I2 = NA, tau2 = NA))
  m  <- rma(yi = d$yi_log_per_SD, sei = d$sei_log_per_SD, method = "REML", test = "knha")
  mz <- rma(yi = d$yi_log_per_SD, sei = d$sei_log_per_SD, method = "REML", test = "z")
  p  <- predict(m, transf = exp); pz <- predict(mz, transf = exp)
  data.frame(analysis = label, k = m$k, studies = paste(d$study, collapse = "; "),
             OR = p$pred, HK_lo = p$ci.lb, HK_hi = p$ci.ub, p_HK = m$pval,
             Wald_lo = pz$ci.lb, Wald_hi = pz$ci.ub, PI_lo = p$pi.lb, PI_hi = p$pi.ub,
             I2 = m$I2, tau2 = m$tau2)
}
R <- rbind(
  fit(G, "GDM T1 per SD: all studies"),
  fit(G[G$tier != "Tier 3", ], "GDM T1 per SD: excluding OHAT Tier 3"),
  fit(G[G$tier == "Tier 1", ], "GDM T1 per SD: OHAT Tier 1 only"),
  fit(P, "PTB per SD: all studies"),
  fit(P[P$tier != "Tier 3", ], "PTB per SD: excluding OHAT Tier 3"),
  fit(P[P$tier == "Tier 1", ], "PTB per SD: OHAT Tier 1 only"))
num <- sapply(R, is.numeric); R[num] <- lapply(R[num], function(x) signif(x, 3))
write.csv(R, file.path("results", "rob_sensitivity_results.csv"), row.names = FALSE)
print(R[, c("analysis", "k", "studies", "OR", "HK_lo", "HK_hi", "PI_lo", "PI_hi", "I2")])
