# Supplementary forest plots, one per pooled analysis (same style as R/forest_by_outcome.R):
#   GDM first and second trimester; PTB all studies and without Sun 2023; exploratory composite
#   maternal outcome per 10 nW/cm2/sr, per 1 SD and highest vs lowest category.
# Models are identical to R/run_meta.R and R/run_maternal_composite.R (REML random effects,
# Hartung-Knapp 95% CI, 95% prediction interval). Printed CIs are the paper's own bounds,
# rescaled where the exposure contrast was harmonised, so rounding in the paper is not shifted.
# Requires metafor + readxl. Run from the repository root: Rscript R/forest_supplementary.R
suppressMessages({library(readxl); library(metafor)})
f   <- file.path("data", "ALAN_meta_analysis_dataset.xlsx")
out <- "results"; dir.create(out, showWarnings = FALSE)
A   <- as.data.frame(read_excel(f, "All_estimates_corrected"))
gdm <- as.data.frame(read_excel(f, "GDM_meta"))
ptb <- as.data.frame(read_excel(f, "PTB_meta"))
font_family <- "sans"

# ---------------- Data helpers ----------------
msr <- function(x) { x <- toupper(as.character(x))
  ifelse(grepl("HR", x), "HR", ifelse(grepl("RR", x), "RR", "OR")) }
# Row from GDM_meta / PTB_meta on the per-SD scale
met <- function(d, role, study, outcome, window, contrast = "Per 1 SD") {
  x <- d[d$role == role & d$study == study, ]
  k <- x$yi_log_per_SD / x$yi_log_reported
  data.frame(study, outcome, window, contrast, yi = x$yi_log_per_SD, sei = x$sei_log_per_SD,
             lo = exp(k * log(x$ci_lower)), hi = exp(k * log(x$ci_upper)), measure = msr(x$effect_measure))
}
# Row from All_estimates_corrected, rescaled by factor k (log scale)
ext <- function(r, study, outcome, window, contrast, k = 1) {
  x <- A[A$source_row == r, ]
  data.frame(study, outcome, window, contrast, yi = k * x$yi, sei = k * x$sei,
             lo = exp(k * log(x$`95% CI lower`)), hi = exp(k * log(x$`95% CI upper`)),
             measure = msr(x$`Effect measure`))
}

# ---------------- Plot ----------------
fmt  <- function(x) formatC(x, format = "f", digits = 2)
fmtp <- function(p) if (p < 0.001) "p < 0.001" else paste0("p = ", formatC(p, format = "f", digits = 3))

draw_forest <- function(d, title, ticks, notes, pool_lab, eff_lab) {
  tx <- function(x, y, labels, adj = 0.5, ...) text(x, y - 0.17, labels, adj = c(adj[1], 0), ...)
  m  <- rma(yi, sei = sei, data = d, method = "REML", test = "knha")
  pr <- predict(m)
  d$w <- weights(m)
  n  <- nrow(d) + 2; ys <- rev(seq_len(n))            # studies, pooled row, heterogeneity row
  cx <- c(study = 0, outcome = 15, window = 31, contrast = 45.5)
  px0 <- 60; px1 <- 82; xor <- 84.5; xw <- 100
  lo <- log(min(ticks)); hi <- log(max(ticks))
  X  <- function(v) px0 + (pmin(pmax(v, lo), hi) - lo) / (hi - lo) * (px1 - px0)
  cex <- 0.8; top <- n + 1.3

  par(mar = c(5.2 + 0.8 * length(notes), 1, 2.6, 1), family = font_family, xpd = NA)
  plot.new(); plot.window(xlim = c(0, 100), ylim = c(0.5, top + 0.6), xaxs = "i", yaxs = "i")
  title(main = title, font.main = 2, cex.main = 1.0, adj = 0, line = 1)
  tx(cx, top, c("Study", "Outcome", "Exposure window", "Contrast"), adj = 0, font = 2, cex = cex)
  tx((px0 + px1) / 2, top, "Estimate (95% CI)", font = 2, cex = cex)
  tx(xor, top, "Effect (95% CI)", adj = 0, font = 2, cex = cex)
  tx(xw, top, "Weight", adj = 1, font = 2, cex = cex)
  segments(0, top - 0.55, 100, top - 0.55)
  # reference line and axis
  segments(X(0), 0.6, X(0), top - 0.55, lty = 2, col = "grey40")
  segments(px0, 0.6, px1, 0.6)
  segments(X(log(ticks)), 0.6, X(log(ticks)), 0.38)
  tx(X(log(ticks)), 0.08, format(ticks), cex = cex)
  tx((px0 + px1) / 2, -0.5, paste0(eff_lab, " (log scale)"), cex = cex)
  tx(X(0) - 0.6, -1.1, "<- Lower risk", adj = 1, cex = cex * 0.85, col = "grey30")
  tx(X(0) + 0.6, -1.1, "Higher risk ->", adj = 0, cex = cex * 0.85, col = "grey30")
  arr <- function(a, b, y, ...) {                      # CI segment with arrows where clipped
    segments(X(a), y, X(b), y, ...)
    if (a < lo) arrows(X(a) + 0.6, y, X(a), y, length = 0.05, ...)
    if (b > hi) arrows(X(b) - 0.6, y, X(b), y, length = 0.05, ...)
  }
  wmax <- max(d$w)
  u <- par("usr"); pin <- par("pin")
  asp <- (diff(u[1:2]) / pin[1]) / (diff(u[3:4]) / pin[2])   # x units per y unit at equal inches
  for (j in seq_len(nrow(d))) {
    s <- d[j, ]; y <- ys[j]; ci <- log(c(s$lo, s$hi))
    tx(cx, y, c(s$study, s$outcome, s$window, s$contrast), adj = 0, cex = cex)
    arr(ci[1], ci[2], y, lwd = 1.1)
    h <- 0.07 + 0.13 * sqrt(s$w / wmax)                # square box, area proportional to weight
    hx <- h * asp                                      # same half-width in inches as half-height
    if (s$yi >= lo && s$yi <= hi) rect(X(s$yi) - hx, y - h, X(s$yi) + hx, y + h, col = "black", border = NA)
    tx(xor, y, sprintf("%s %s (%s, %s)", s$measure, fmt(exp(s$yi)), fmt(s$lo), fmt(s$hi)), adj = 0, cex = cex)
    tx(xw, y, sprintf("%.1f%%", s$w), adj = 1, cex = cex)
  }
  # pooled row: prediction interval (grey) behind the diamond
  y <- ys[nrow(d) + 1]; b <- c(m$b, m$ci.lb, m$ci.ub)
  segments(0, y + 0.55, 100, y + 0.55, col = "grey70")
  arr(pr$pi.lb, pr$pi.ub, y, lwd = 1.3, col = "grey45")
  for (v in c(pr$pi.lb, pr$pi.ub)) if (v >= lo && v <= hi) segments(X(v), y - 0.12, X(v), y + 0.12, lwd = 1.3, col = "grey45")
  polygon(X(c(b[2], b[1], b[3], b[1])), y + c(0, 0.22, 0, -0.22), col = "black", border = "black")
  if (b[2] < lo) arrows(X(b[2]) + 0.6, y, X(b[2]), y, length = 0.06, lwd = 1.5)
  if (b[3] > hi) arrows(X(b[3]) - 0.6, y, X(b[3]), y, length = 0.06, lwd = 1.5)
  tx(0, y, sprintf("%s (k = %d) [p]", pool_lab, m$k), adj = 0, font = 2, cex = cex)
  tx(xor, y, sprintf("OR %s (%s, %s)", fmt(exp(b[1])), fmt(exp(b[2])), fmt(exp(b[3]))), adj = 0, font = 2, cex = cex)
  tx(xw, y, "100%", adj = 1, font = 2, cex = cex)
  # heterogeneity row (own line)
  y <- ys[n]
  lab <- bquote(italic("Heterogeneity: ") * italic(I)^2 * " = " * .(sprintf("%.0f%%", m$I2)) * ", " *
                tau^2 * " = " * .(sprintf("%.3f", m$tau2)) * ", Q " * .(fmtp(m$QEp)) *
                "; test of overall effect " * .(fmtp(m$pval)) * "; 95% PI " *
                .(sprintf("%s to %s", fmt(exp(pr$pi.lb)), fmt(exp(pr$pi.ub)))))
  text(0, y, lab, adj = 0, cex = cex * 0.9, col = "grey25")
  mtext(notes, side = 1, line = 4.6 + 0.8 * (seq_along(notes) - 1), adj = 0, cex = cex * 0.75, col = "grey25")
  invisible(m)
}

save_forest <- function(d, name, title, ticks, notes, pool_lab = "Pooled OR, per 1 SD",
                        eff_lab = "Odds ratio per 1 SD of ALAN") {
  h <- 2.5 + 0.32 * (nrow(d) + 2) + 0.14 * length(notes); w <- 12
  png(file.path(out, paste0(name, ".png")), width = w, height = h, units = "in", res = 300, type = "cairo")
  m <- draw_forest(d, title, ticks, notes, pool_lab, eff_lab); dev.off()
  cairo_pdf(file.path(out, paste0(name, ".pdf")), width = w, height = h)
  draw_forest(d, title, ticks, notes, pool_lab, eff_lab); dev.off()
  p <- predict(m, transf = exp)
  cat(sprintf("%-38s k=%d OR %.3f (%.3f-%.3f) PI %.3f-%.3f I2 %.1f\n", name, m$k, p$pred, p$ci.lb, p$ci.ub, p$pi.lb, p$pi.ub, m$I2))
  invisible(m)
}
note_model <- "[p] REML random-effects model; Hartung-Knapp 95% CI; grey line = 95% prediction interval. Box size proportional to weight. Effects and CIs as reported, rescaled where the contrast was harmonised."

# ---------------- GDM ----------------
G1 <- "Primary (1st trimester)"; G2 <- "Sensitivity (2nd trimester)"
gdm_note <- "[a] Paper reports 'normalised' exposure; assumed per 1 SD.  [b] Converted from per-IQR estimate (IQR 15.35 / 15.05) using the reported SD (11.30 / 11.11).  Sun 2024 is a matched case-control study."
gT1 <- rbind(met(gdm, G1, "Liao 2024",  "GDM", "1st trimester", "Per 1 SD [a]"),
             met(gdm, G1, "Sun 2024",   "GDM", "1st trimester"),
             met(gdm, G1, "Zhang 2024", "GDM", "1st trimester", "Per 1 SD [b]"))
gT2 <- rbind(met(gdm, G2, "Liao 2024",  "GDM", "2nd trimester", "Per 1 SD [a]"),
             met(gdm, G2, "Sun 2024",   "GDM", "2nd trimester"),
             met(gdm, G2, "Zhang 2024", "GDM", "2nd trimester", "Per 1 SD [b]"))
save_forest(gT1, "forest_GDM_T1", "Gestational diabetes: first-trimester ALAN exposure (primary analysis)",
            c(0.5, 0.75, 1, 1.5, 2.5), c(gdm_note, note_model))
save_forest(gT2, "forest_GDM_T2", "Gestational diabetes: second-trimester ALAN exposure (sensitivity analysis)",
            c(0.5, 0.75, 1, 1.5, 2.5), c(gdm_note, note_model))

# ---------------- PTB ----------------
P1 <- "Primary (main pregnancy-related window)"
ptb_note <- "[c] OR converted from reported HR (Shor 2017 HR->RR, then RR->OR; baseline risk 150/2418 = 6.2%).  [d] Increment not stated; assumed per 1 nW/cm2/sr, then rescaled to SD (15.58).  Sun 2023 is a matched case-control study."
pAll <- rbind(met(ptb, P1, "Chen 2025a", "PTB 28 to <37 wk", "Preconception (1 y)"),
              met(ptb, P1, "Mu 2026",    "PTB <37 wk",       "Whole pregnancy", "Per 1 SD [c]"),
              met(ptb, P1, "Sun 2023",   "PTB <=37 wk",      "1st trimester",   "Per 1 SD [d]"))
save_forest(pAll, "forest_PTB_primary", "Preterm birth: all studies, main pregnancy-related window (exploratory)",
            c(0.25, 0.5, 1, 2, 5), c(ptb_note, note_model))
save_forest(pAll[pAll$study != "Sun 2023", ], "forest_PTB_without_Sun2023",
            "Preterm birth: excluding Sun 2023 (unit assumption)", c(0.8, 0.9, 1, 1.1, 1.25, 1.5),
            c(sub("  \\[d\\].*$", "", ptb_note), note_model))

# ---------------- Exploratory composite maternal outcome ----------------
sun_sd <- 16.75; zh_sd <- 11.30; zh_iqr <- 15.35; luo_iqr <- 21.36; zou_iqr <- 20.1; IQR2SD <- 1.349
comp_note <- "Exploratory: each cohort contributes one adjusted OR for its own maternal outcome (one estimate per cohort). GWG = gestational weight gain."
c10 <- rbind(ext(73, "Sun 2024",   "GDM",            "1st trimester",   "Per 1 SD (16.75)", 10 / sun_sd),
             ext(83, "Zhang 2024", "GDM",            "1st trimester",   "Per IQR (15.35)",  10 / zh_iqr),
             ext(37, "Luo 2025",   "Excessive GWG",  "1st trimester",   "Per IQR (21.36)",  10 / luo_iqr),
             ext(92, "Zou 2025",   "Hypothyroidism", "Whole pregnancy", "Per IQR (20.1)",   10 / zou_iqr))
save_forest(c10, "forest_maternal_composite_per10nW",
            "Any maternal complication (exploratory): per 10 nW/cm2/sr", c(0.8, 0.9, 1, 1.25, 1.5),
            c(paste(comp_note, "Contrast column = increment as reported, rescaled to 10 nW/cm2/sr."), note_model),
            pool_lab = "Pooled OR, per 10 nW/cm2/sr", eff_lab = "Odds ratio per 10 nW/cm2/sr")
cSD <- rbind(ext(4,  "Liao 2024",  "GDM",            "1st trimester",   "Per 1 SD [a]"),
             ext(73, "Sun 2024",   "GDM",            "1st trimester",   "Per 1 SD"),
             ext(83, "Zhang 2024", "GDM",            "1st trimester",   "Per 1 SD [b]", zh_sd / zh_iqr),
             ext(37, "Luo 2025",   "Excessive GWG",  "1st trimester",   "Per 1 SD [e]", 1 / IQR2SD),
             ext(92, "Zou 2025",   "Hypothyroidism", "Whole pregnancy", "Per 1 SD [e]", 1 / IQR2SD))
save_forest(cSD, "forest_maternal_composite_perSD", "Any maternal complication (exploratory): per 1 SD",
            c(0.75, 1, 1.25, 1.5, 2),
            c(comp_note, "[a] 'Normalised' exposure assumed per 1 SD.  [b] Per IQR converted with reported SD.  [e] SD approximated as IQR/1.349.", note_model))
cHL <- rbind(ext(10, "Liao 2024", "GDM",                 "1st trimester",   "Q5 vs Q1"),
             ext(76, "Sun 2024",  "GDM",                 "1st trimester",   "T3 vs T1"),
             ext(26, "Liu 2025",  "Depressive symptoms", "1st trimester",   "Q4 vs Q1"),
             ext(91, "Zou 2025",  "Hypothyroidism",      "Whole pregnancy", "Q4 vs Q1"))
save_forest(cHL, "forest_maternal_composite_highlow",
            "Any maternal complication (exploratory): highest vs lowest ALAN category", c(0.5, 1, 2, 4, 8),
            c(paste(comp_note, "Depressive symptoms: PHQ-9 >= 5."), note_model),
            pool_lab = "Pooled OR, highest vs lowest", eff_lab = "Odds ratio, highest vs lowest category")
