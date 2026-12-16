# ALAN and pregnancy outcomes: random-effects meta-analyses (GDM, PTB)
# Requires: metafor, readxl. Run from the repository root: Rscript R/run_meta.R
suppressMessages({library(readxl); library(metafor)})
f   <- file.path("data", "ALAN_meta_analysis_dataset.xlsx")
out <- "results"; dir.create(out, showWarnings = FALSE)
gdm <- as.data.frame(read_excel(f, "GDM_meta")); ptb <- as.data.frame(read_excel(f, "PTB_meta"))

res <- list()
fit <- function(d, label, scale = "per_SD", plot = NULL, xlab = "OR per 1 SD increase in ALAN") {
  yi <- d[[paste0("yi_log_", scale)]]; sei <- d[[paste0("sei_log_", scale)]]
  keep <- !is.na(yi); d <- d[keep, ]; yi <- yi[keep]; sei <- sei[keep]
  m  <- rma(yi = yi, sei = sei, method = "REML", test = "knha", slab = paste0(d$study, " (", d$exposure_window, ")"))
  mz <- rma(yi = yi, sei = sei, method = "REML", test = "z")
  mf <- rma(yi = yi, sei = sei, method = "FE")
  p  <- predict(m, transf = exp); pz <- predict(mz, transf = exp)
  res[[label]] <<- data.frame(analysis = label, k = m$k,
    OR_HK = p$pred, lo_HK = p$ci.lb, hi_HK = p$ci.ub, p_HK = m$pval,
    lo_Wald = pz$ci.lb, hi_Wald = pz$ci.ub, p_Wald = mz$pval,
    OR_fixed = exp(mf$beta[1]), tau2 = m$tau2, I2 = m$I2, Q = m$QE, Q_p = m$QEp,
    PI_lo = p$pi.lb, PI_hi = p$pi.ub)
  if (!is.null(plot)) {
    png(file.path(out, plot), width = 2000, height = 300 + 220 * m$k, res = 220)
    forest(m, atransf = exp, xlab = xlab, header = c("Study (window)", "OR [95% CI]"),
           mlab = sprintf("Pooled OR, random effects (REML, HK), I2 = %.0f%%", m$I2), refline = 0, cex = 0.85, showweights = TRUE, addpred = TRUE)
    dev.off()
  }
  invisible(m)
}

G <- function(r) gdm[gdm$role == r, ]; P <- function(r) ptb[ptb$role == r, ]
# GDM
fit(G("Primary (1st trimester)"),     "GDM primary: 1st trimester, per SD", plot = "forest_GDM_T1.png")
fit(G("Sensitivity (2nd trimester)"), "GDM: 2nd trimester, per SD",         plot = "forest_GDM_T2.png")
fit(subset(G("Primary (1st trimester)"), study != "Liao 2024"), "GDM T1 without Liao (scale assumption)")
fit(subset(G("Primary (1st trimester)"), study != "Sun 2024"),  "GDM T1 cohorts only (without Sun 2024 case-control)")
fit(subset(G("Primary (1st trimester)"), study != "Zhang 2024"),"GDM T1 without Zhang 2024")
fit(G("Primary (1st trimester)"), "GDM T1, per 10 nW/cm2/sr (Liao dropped: no unit)", scale = "per_10nW")
fit(G("Categorical (highest vs lowest, 1st trimester)"), "GDM highest vs lowest category (Liao Q5, Sun T3)", scale = "reported")
# PTB
fit(P("Primary (main pregnancy-related window)"), "PTB primary: mixed windows, per SD", plot = "forest_PTB_primary.png")
fit(subset(P("Primary (main pregnancy-related window)"), study != "Sun 2023"), "PTB without Sun 2023", plot = "forest_PTB_without_Sun2023.png")
fit(P("Primary (main pregnancy-related window)"), "PTB primary, per 10 nW/cm2/sr", scale = "per_10nW")
fit(P("Sensitivity: preconception only"),  "PTB preconception only (Chen, Mu)")
fit(P("Sensitivity: first trimester only"),"PTB first trimester only (Mu, Sun 2023)")

R <- do.call(rbind, res); rownames(R) <- NULL
num <- sapply(R, is.numeric); R[num] <- lapply(R[num], function(x) signif(x, 4))
write.csv(R, file.path(out, "meta_results.csv"), row.names = FALSE)
print(R[, c("analysis","k","OR_HK","lo_HK","hi_HK","p_HK","lo_Wald","hi_Wald","p_Wald","I2","Q_p")])
