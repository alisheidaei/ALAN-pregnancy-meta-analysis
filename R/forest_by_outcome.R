# Forest plots of all included studies grouped by outcome category (maternal; birth/infant)
# Pooled diamonds (REML random effects, Hartung-Knapp CI) only where >= 2 independent datasets
# share an outcome and a harmonised scale (GDM and PTB, per 1 SD). Other rows are shown as
# reported (grey markers) and are not pooled.
# Requires metafor + readxl. Run from the repository root: Rscript R/forest_by_outcome.R
# Output: results/forest_maternal_by_outcome.(png|pdf), results/forest_infant_by_outcome.(png|pdf)
suppressMessages({library(readxl); library(metafor)})
f   <- file.path("data", "ALAN_meta_analysis_dataset.xlsx")
out <- "results"; dir.create(out, showWarnings = FALSE)
A   <- as.data.frame(read_excel(f, "All_estimates_corrected"))
gdm <- as.data.frame(read_excel(f, "GDM_meta"))
ptb <- as.data.frame(read_excel(f, "PTB_meta"))

# ---------------- Options ----------------
include_Li2026   <- FALSE  # HDP, China Birth Cohort (Li 2026 ES&T): from abstract only, not yet screened/extracted
ptb_drop_Sun2023 <- FALSE  # TRUE pools PTB without Sun 2023 (unit assumption gives implausible OR per SD)
font_family      <- "sans"

# ---------------- Data helpers ----------------
# Each row: group, study, outcome, window, contrast, yi (log ratio), sei, pool (enter subgroup pool?),
# lo/hi = 95% CI bounds shown in the figure and table (the paper's own bounds, rescaled when the
# contrast was harmonised), measure = OR / RR / HR as reported.
# sei is still derived from the CI for weighting; the displayed CI is the reported one, so rounding
# in the paper (asymmetric bounds on the log scale) no longer shifts the printed values.
msr <- function(x) { x <- toupper(as.character(x))
  ifelse(grepl("HR", x), "HR", ifelse(grepl("RR", x), "RR", "OR")) }
ext <- function(group, r, study, outcome, window, contrast, pool = FALSE) {
  x <- A[A$source_row == r, ]
  data.frame(group, study, outcome, window, contrast, yi = x$yi, sei = x$sei, pool,
             lo = x$`95% CI lower`, hi = x$`95% CI upper`, measure = msr(x$`Effect measure`))
}
met <- function(d, group, role, study, outcome, window, contrast = "Per 1 SD", pool = TRUE) {
  x <- d[d$role == role & d$study == study, ]
  f <- x$yi_log_per_SD / x$yi_log_reported            # rescaling factor reported -> per SD (1 if reported per SD)
  data.frame(group, study, outcome, window, contrast, yi = x$yi_log_per_SD, sei = x$sei_log_per_SD, pool,
             lo = exp(f * log(x$ci_lower)), hi = exp(f * log(x$ci_upper)), measure = msr(x$effect_measure))
}
man <- function(group, study, outcome, window, contrast, or, lo, hi, pool = FALSE, measure = "OR")
  data.frame(group, study, outcome, window, contrast, yi = log(or),
             sei = (log(hi) - log(lo)) / (2 * qnorm(0.975)), pool, lo = lo, hi = hi, measure = measure)

# ---------------- Maternal ----------------
G1 <- "Primary (1st trimester)"
mat <- rbind(
  met(gdm, "Gestational diabetes", G1, "Liao 2024",  "GDM", "1st trimester", "Per 1 SD [a]"),
  met(gdm, "Gestational diabetes", G1, "Sun 2024",   "GDM", "1st trimester"),
  met(gdm, "Gestational diabetes", G1, "Zhang 2024", "GDM", "1st trimester", "Per 1 SD [b]"),
  ext("Gestational weight gain", 37, "Luo 2025", "Excessive GWG", "1st trimester", "Per IQR (21.4)"),
  ext("Thyroid",                 92, "Zou 2025", "Hypothyroidism", "Whole pregnancy", "Per IQR (20.1)"),
  ext("Mental health",           20, "Liu 2025", "Depressive symptoms", "1st trimester", "Per unit [c]"),
  ext("Mental health",           23, "Liu 2025", "Anxiety symptoms",    "1st trimester", "Per unit [c]"))
if (include_Li2026)
  mat <- rbind(mat, man("Hypertensive disorders", "Li 2026", "HDP", "Pregnancy", "Q4 vs Q1", 1.09, 1.02, 1.17))
mat_notes <- c("[a] Paper reports 'normalised' exposure; assumed per 1 SD.  [b] Converted from per-IQR estimate using reported SD.",
               "[c] Exposure increment not stated in the paper.  Grey markers: single estimates, not pooled.  [p] Pooled effect measure: odds ratio (OR) per 1 SD of ALAN; REML random effects, Hartung-Knapp 95% CI; grey line = 95% prediction interval.")

# ---------------- Birth / infant ----------------
P1 <- "Primary (main pregnancy-related window)"
inf <- rbind(
  met(ptb, "Preterm birth", P1, "Chen 2025a", "PTB 28 to <37 wk", "Preconception (1 y)"),
  met(ptb, "Preterm birth", P1, "Mu 2026",    "PTB <37 wk [d]",   "Whole pregnancy"),
  met(ptb, "Preterm birth", P1, "Sun 2023",   "PTB <=37 wk",  "1st trimester", "Per 1 SD [e]"),
  met(ptb, "Preterm birth", "Not pooled: extremely preterm", "Chen 2025a", "Extremely PTB <28 wk",
      "Preconception (1 y)", pool = FALSE),
  ext("Fetal growth",          94, "Chen 2025b", "SGA [f]",    "2009-2013 trajectory", "High vs low trajectory"),
  ext("Fetal growth",         127, "Zhang 2023", "Macrosomia", "Whole pregnancy", "Per IQR (14.9)"),
  ext("Congenital anomalies", 112, "Tuohetasen 2025", "Total CHD",  "Pregnancy year", "Per 1 nW/cm2/sr"),
  ext("Congenital anomalies", 123, "Tuohetasen 2025", "Severe CHD", "Pregnancy year", "Per 1 nW/cm2/sr"))
if (ptb_drop_Sun2023) inf$pool[inf$study == "Sun 2023"] <- FALSE
inf_notes <- c("[d] OR converted from reported HR (Shor 2017 HR->RR, then RR->OR; baseline risk 6.2%).  [e] Increment not stated; assumed per 1 nW/cm2/sr, then rescaled to SD.  [f] Labelled RR by authors but from logistic regression (an OR).  Grey markers: single estimates, not pooled.",
               "[p] Pooled effect measure: odds ratio (OR) per 1 SD of ALAN; REML random effects, Hartung-Knapp 95% CI; grey line = 95% prediction interval.  Not shown (continuous outcomes): Jiang 2026, Miao 2026, Zhang 2023 fetal AC, Sun 2023 gestational days.")

# ---------------- Plot ----------------
fmt  <- function(x) formatC(x, format = "f", digits = 2)
fmtp <- function(p) if (p < 0.001) "p < 0.001" else paste0("p = ", formatC(p, format = "f", digits = 3))

draw_forest <- function(d, title, ticks, notes) {
  # text on a common baseline so mixed-height strings line up
  tx <- function(x, y, labels, adj = 0.5, ...) text(x, y - 0.17, labels, adj = c(adj[1], 0), ...)
  d$group <- factor(d$group, levels = unique(d$group))
  d$w <- NA_real_
  # --- fit subgroup pools ---
  fits <- list()
  for (g in levels(d$group)) {
    i <- which(d$group == g & d$pool)
    if (length(i) >= 2) {
      m <- rma(yi, sei = sei, data = d[i, ], method = "REML", test = "knha")
      fits[[g]] <- m; d$w[i] <- weights(m)
    } else d$pool[d$group == g] <- FALSE
  }
  # --- build line list, top to bottom ---
  L <- list(); add <- function(...) L[[length(L) + 1]] <<- data.frame(...)
  for (g in levels(d$group)) {
    add(type = "group", i = NA, g = g)
    i <- which(d$group == g)
    for (k in c(i[d$pool[i]], i[!d$pool[i]])) {
      add(type = "study", i = k, g = g)
      if (!is.null(fits[[g]]) && k == max(i[d$pool[i]])) { add(type = "pool", i = NA, g = g); add(type = "het", i = NA, g = g) }
    }
    add(type = "gap", i = NA, g = g)
  }
  L <- do.call(rbind, L); n <- nrow(L); L$y <- rev(seq_len(n))

  # --- coordinates: x in 0..100 text units; forest panel maps log(ticks) to [px0, px1] ---
  cx <- c(study = 0, outcome = 17, window = 33, contrast = 47.5)
  px0 <- 61; px1 <- 83; xor <- 85; xw <- 100
  lo <- log(min(ticks)); hi <- log(max(ticks))
  X  <- function(v) px0 + (pmin(pmax(v, lo), hi) - lo) / (hi - lo) * (px1 - px0)
  cex <- 0.78; top <- n + 1.6

  par(mar = c(5.5, 1, 2.5, 1), family = font_family, xpd = NA)
  plot.new(); plot.window(xlim = c(0, 100), ylim = c(0.5, top + 0.6), xaxs = "i", yaxs = "i")
  title(main = title, font.main = 2, cex.main = 1.05, adj = 0, line = 1)
  # header
  tx(cx, top, c("Study", "Outcome", "Exposure window", "Contrast"), adj = 0, font = 2, cex = cex)
  tx((px0 + px1) / 2, top, "Estimate (95% CI)", font = 2, cex = cex)
  tx(xor, top, "Effect (95% CI)", adj = 0, font = 2, cex = cex)
  tx(xw, top, "Weight", adj = 1, font = 2, cex = cex)
  segments(0, top - 0.55, 100, top - 0.55, lwd = 1)
  # reference line and axis
  segments(X(0), 0.6, X(0), top - 0.55, lty = 2, col = "grey40")
  segments(px0, 0.6, px1, 0.6)
  segments(X(log(ticks)), 0.6, X(log(ticks)), 0.35)
  tx(X(log(ticks)), 0.05, format(ticks), cex = cex)
  tx((px0 + px1) / 2, -0.55, "OR / RR / HR (log scale)", cex = cex)
  tx(X(0) - 0.6, -1.15, "<- Lower risk", adj = 1, cex = cex * 0.85, col = "grey30")
  tx(X(0) + 0.6, -1.15, "Higher risk ->", adj = 0, cex = cex * 0.85, col = "grey30")
  # rows
  wmax <- max(d$w, na.rm = TRUE)
  for (r in seq_len(n)) {
    y <- L$y[r]; ty <- L$type[r]
    if (ty == "group") tx(0, y, L$g[r], adj = 0, font = 2, cex = cex * 1.05)
    if (ty == "study") {
      s <- d[L$i[r], ]; ci <- log(c(s$lo, s$hi))
      tx(cx + c(1.2, 0, 0, 0), y, c(s$study, s$outcome, s$window, s$contrast), adj = 0, cex = cex)
      segments(X(ci[1]), y, X(ci[2]), y, lwd = 1.1)
      if (ci[1] < lo) arrows(X(ci[1]) + 0.5, y, X(ci[1]), y, length = 0.05)
      if (ci[2] > hi) arrows(X(ci[2]) - 0.5, y, X(ci[2]), y, length = 0.05)
      h <- if (s$pool) 0.12 + 0.26 * sqrt(s$w / wmax) else 0.2
      if (s$yi >= lo && s$yi <= hi)
        rect(X(s$yi) - h * 1.25, y - h, X(s$yi) + h * 1.25, y + h,
             col = if (s$pool) "black" else "grey55", border = NA)
      tx(xor, y, sprintf("%s %s (%s, %s)", s$measure, fmt(exp(s$yi)), fmt(s$lo), fmt(s$hi)), adj = 0, cex = cex)
      tx(xw, y, if (s$pool) sprintf("%.1f%%", s$w) else "-", adj = 1, cex = cex)
    }
    if (ty == "pool") {
      m <- fits[[L$g[r]]]; b <- c(m$b, m$ci.lb, m$ci.ub)
      pr <- predict(m)
      segments(X(pr$pi.lb), y, X(pr$pi.ub), y, lwd = 1.3, col = "grey35")   # 95% prediction interval
      segments(X(c(pr$pi.lb, pr$pi.ub)), y - 0.12, X(c(pr$pi.lb, pr$pi.ub)), y + 0.12, lwd = 1.3, col = "grey35")
      polygon(X(c(b[2], b[1], b[3], b[1])), y + c(0, 0.3, 0, -0.3), col = "black", border = "black")
      tx(1.2, y, sprintf("Pooled OR, per 1 SD (k = %d) [p]", m$k), adj = 0, font = 2, cex = cex)
      tx(xor, y, sprintf("OR %s (%s, %s)", fmt(exp(b[1])), fmt(exp(b[2])), fmt(exp(b[3]))), adj = 0, font = 2, cex = cex)
      tx(xw, y, "100%", adj = 1, font = 2, cex = cex)
    }
    if (ty == "het") {
      m <- fits[[L$g[r]]]
      lab <- bquote(italic("Heterogeneity: ") * italic(I)^2 * " = " * .(sprintf("%.0f%%", m$I2)) * ", " *
                    tau^2 * " = " * .(sprintf("%.3f", m$tau2)) * ", Q " * .(fmtp(m$QEp)) *
                    "; test of overall effect " * .(fmtp(m$pval)) * "; 95% PI " *
                    .(sprintf("%s to %s", fmt(exp(predict(m)$pi.lb)), fmt(exp(predict(m)$pi.ub)))))
      text(1.2, y, lab, adj = 0, cex = cex * 0.9, col = "grey25")
    }
  }
  segments(0, 0.6 + 0.4, 100, 0.6 + 0.4, col = "grey70")
  mtext(notes, side = 1, line = c(3.6, 4.4), adj = 0, cex = cex * 0.75, col = "grey25")
  invisible(list(fits = fits, nlines = n))
}

save_forest <- function(d, name, title, ticks, notes) {
  n <- nrow(d) + 3 * length(unique(d$group)) + 2 * sum(table(d$group[d$pool]) >= 2)
  h <- 1.6 + 0.27 * n; w <- 13
  png(file.path(out, paste0(name, ".png")), width = w, height = h, units = "in", res = 300, type = "cairo")
  res <- draw_forest(d, title, ticks, notes); dev.off()
  cairo_pdf(file.path(out, paste0(name, ".pdf")), width = w, height = h)
  draw_forest(d, title, ticks, notes); dev.off()
  res
}

fm <- save_forest(mat, "forest_maternal_by_outcome", "Artificial light at night and maternal outcomes",
                  c(0.5, 0.75, 1, 1.5, 2.5), mat_notes)
fi <- save_forest(inf, "forest_infant_by_outcome", "Artificial light at night and birth / infant outcomes",
                  c(0.3, 0.5, 1, 2, 5), inf_notes)
for (m in c(fm$fits, fi$fits)) print(predict(m, transf = exp))
