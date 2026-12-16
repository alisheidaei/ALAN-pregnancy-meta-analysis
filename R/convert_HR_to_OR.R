# Convert hazard ratios to odds ratios (Mu 2026, preterm birth)
# Step 1: HR -> RR (Shor et al. 2017):  RR = (1 - (1 - p0)^HR) / p0
# Step 2: RR -> OR:                     OR = RR * (1 - p0) / (1 - RR * p0)
# p0 = baseline risk. Mu 2026 does not report the reference-group risk, so the overall
# PTB risk in the cohort is used: 150 / 2418 = 0.062. Applied to estimate and both CI bounds.
# The converted values are already stored in ALAN_meta_analysis_dataset.xlsx (sheet PTB_meta);
# this script documents and reproduces them.

hr_to_rr <- function(hr, p0) (1 - (1 - p0)^hr) / p0
rr_to_or <- function(rr, p0) rr * (1 - p0) / (1 - rr * p0)
hr_to_or <- function(hr, p0) rr_to_or(hr_to_rr(hr, p0), p0)

p0 <- 150 / 2418

mu <- data.frame(
  window = c("Whole pregnancy", "Pre-pregnancy (12 months)", "First trimester"),
  HR     = c(1.09, 1.08, 1.12),
  HR_lo  = c(0.93, 0.92, 0.96),
  HR_hi  = c(1.28, 1.27, 1.32))   # Mu 2026, eTable 2, Model 3, per 1 SD

mu$OR    <- hr_to_or(mu$HR,    p0)
mu$OR_lo <- hr_to_or(mu$HR_lo, p0)
mu$OR_hi <- hr_to_or(mu$HR_hi, p0)
mu$yi    <- log(mu$OR)                                         # log OR for meta-analysis
mu$sei   <- (log(mu$OR_hi) - log(mu$OR_lo)) / (2 * qnorm(0.975))

print(cbind(mu[1], round(mu[-1], 4)))
