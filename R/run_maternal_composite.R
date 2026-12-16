# ALAN and "any maternal complication": EXPLORATORY cross-outcome pool
# One estimate per independent dataset; different maternal outcomes pooled as log ORs.
# Same model as run_meta.R: REML random effects, Hartung-Knapp CI, Wald CI for comparison.
# Requires: metafor, readxl. Run from the repository root: Rscript R/run_maternal_composite.R
suppressMessages({library(readxl); library(metafor)})
f   <- file.path("data", "ALAN_meta_analysis_dataset.xlsx")
out <- "results"; dir.create(out, showWarnings = FALSE)
A   <- as.data.frame(read_excel(f, "All_estimates_corrected"))
g   <- as.data.frame(read_excel(f, "GDM_meta"))
row <- function(r) A[A$source_row == r, ]
ln  <- function(r) row(r)$yi; se <- function(r) row(r)$sei
IQR2SD <- 1.349   # SD approx IQR/1.349 (Zhang 2024 empirical ratio 15.35/11.30 = 1.36)

# --- Inputs (source_row in All_estimates_corrected) -----------------------------------
# Liao 2024  GDM, T1, "normalized" (assumed per SD)           row 4  ; Q5 vs Q1 row 10
# Sun 2024   GDM, T1, per SD 16.75 nW (case-control)          row 73 ; T3 vs T1 row 76
# Zhang 2024 GDM, T1, per IQR 15.35 (SD 11.30)                row 83
# Luo 2025   Excessive GWG, T1, per IQR 21.36 (500 m buffer)  row 37
# Zou 2025   Hypothyroidism, whole pregnancy, per IQR 20.1    row 92 ; Q4 vs Q1 row 91
# Liu 2025   Depressive symptoms PHQ-9>=5, T1, unit unclear   row 20 ; Q4 vs Q1 row 26 (anxiety: 23 / 28)
# Li 2026    HDP (CBCS, same cohort as Zou), Q4 vs Q1 1.09 (1.02-1.17), from abstract only
sun_sd <- 16.75; zh_sd <- 11.30; zh_iqr <- 15.35; luo_iqr <- 21.36; zou_iqr <- 20.1

per10 <- data.frame(
  study   = c("Sun 2024", "Zhang 2024", "Luo 2025", "Zou 2025"),
  outcome = c("GDM", "GDM", "Excessive GWG", "Hypothyroidism"),
  yi  = c(ln(73)*10/sun_sd, ln(83)*10/zh_iqr, ln(37)*10/luo_iqr, ln(92)*10/zou_iqr),
  sei = c(se(73)*10/sun_sd, se(83)*10/zh_iqr, se(37)*10/luo_iqr, se(92)*10/zou_iqr))

perSD <- data.frame(
  study   = c("Liao 2024", "Sun 2024", "Zhang 2024", "Luo 2025", "Zou 2025"),
  outcome = c("GDM", "GDM", "GDM", "Excessive GWG", "Hypothyroidism"),
  yi  = c(ln(4), ln(73), ln(83)*zh_sd/zh_iqr, ln(37)/IQR2SD, ln(92)/IQR2SD),
  sei = c(se(4), se(73), se(83)*zh_sd/zh_iqr, se(37)/IQR2SD, se(92)/IQR2SD))

hl <- data.frame(
  study   = c("Liao 2024", "Sun 2024", "Liu 2025", "Zou 2025"),
  outcome = c("GDM (Q5 vs Q1)", "GDM (T3 vs T1)", "Depressive sx (Q4 vs Q1)", "Hypothyroidism (Q4 vs Q1)"),
  yi  = c(ln(10), ln(76), ln(26), ln(91)), sei = c(se(10), se(76), se(26), se(91)))
hl_li   <- within(hl, { yi[4] <- log(1.09); sei[4] <- (log(1.17)-log(1.02))/(2*qnorm(.975)); outcome[4] <- "HDP (Q4 vs Q1)"; study[4] <- "Li 2026" })
hl_anx  <- within(hl, { yi[3] <- ln(28); sei[3] <- se(28); outcome[3] <- "Anxiety sx (Q4 vs Q1)" })

res <- list()
fit <- function(d, label, plot = NULL, xlab) {
  m  <- rma(yi = d$yi, sei = d$sei, method = "REML", test = "knha", slab = paste0(d$study, " - ", d$outcome))
  mz <- rma(yi = d$yi, sei = d$sei, method = "REML", test = "z")
  p  <- predict(m, transf = exp); pz <- predict(mz, transf = exp)
  res[[label]] <<- data.frame(analysis = label, k = m$k, OR_HK = p$pred, lo_HK = p$ci.lb, hi_HK = p$ci.ub,
    p_HK = m$pval, lo_Wald = pz$ci.lb, hi_Wald = pz$ci.ub, p_Wald = mz$pval, tau2 = m$tau2, I2 = m$I2,
    Q_p = m$QEp, PI_lo = p$pi.lb, PI_hi = p$pi.ub)
  if (!is.null(plot)) {
    png(file.path(out, plot), width = 2200, height = 300 + 220 * m$k, res = 220)
    forest(m, atransf = exp, xlab = xlab, header = c("Study - outcome", "OR [95% CI]"),
           mlab = sprintf("Pooled OR, random effects (REML, HK), I2 = %.0f%%", m$I2), refline = 0, cex = 0.85, showweights = TRUE)
    dev.off()
  }
}
x10 <- "OR per 10 nW/cm2/sr"; xsd <- "OR per 1 SD increase in ALAN"; xhl <- "OR, highest vs lowest ALAN category"
fit(per10, "Composite primary: per 10 nW (Sun, Zhang, Luo, Zou)", "forest_maternal_composite_per10nW.png", x10)
fit(subset(per10, study != "Luo 2025"), "Composite per 10 nW, clinical diagnoses only (drop GWG)", xlab = x10)
fit(subset(per10, study != "Zou 2025"), "Composite per 10 nW, drop hypothyroidism (temporality)", xlab = x10)
fit(perSD, "Composite per SD (Liao assumed z; Luo/Zou SD = IQR/1.349)", "forest_maternal_composite_perSD.png", xsd)
fit(subset(perSD, study != "Liao 2024"), "Composite per SD without Liao", xlab = xsd)
fit(hl, "Composite highest vs lowest (Liao, Sun, Liu depr., Zou)", "forest_maternal_composite_highlow.png", xhl)
fit(hl_li, "Highest vs lowest, CBCS = Li 2026 HDP instead of Zou", xlab = xhl)
fit(hl_anx, "Highest vs lowest, Liu anxiety instead of depression", xlab = xhl)
fit(subset(hl, study != "Liu 2025"), "Highest vs lowest without Liu (screening symptoms)", xlab = xhl)

R <- do.call(rbind, res); rownames(R) <- NULL
num <- sapply(R, is.numeric); R[num] <- lapply(R[num], function(x) signif(x, 4))
write.csv(R, file.path(out, "maternal_composite_results.csv"), row.names = FALSE)
print(R[, c("analysis","k","OR_HK","lo_HK","hi_HK","p_HK","lo_Wald","hi_Wald","I2","Q_p")])
