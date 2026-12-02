# Figure 2: annual fitness and fitness averaged across years.
dir.create("Figures", showWarnings = FALSE)
ann   <- read.csv("figure_data/fig_annual.csv")
peaks <- read.csv("figure_data/fig_annual_peaks.csv")
mn    <- read.csv("figure_data/fig_means.csv")
opt   <- read.csv("figure_data/fig_optima.csv")
m_cs  <- opt$med[opt$name == "mean"]

xlim      <- c(5, 12)
col_arith <- "#2a78d6"; lty_arith <- 2      # consistent with Figure 1
col_geom  <- "#eb6834"; lty_geom  <- 1
grey_ramp <- colorRampPalette(c("#c4c4c4", "#2f2f2f"))
col_mean  <- "#6a6a6a"
band <- function(s, col) polygon(c(s$z, rev(s$z)), c(s$lo, rev(s$hi)),
                                 col = adjustcolor(col, alpha.f = 0.18), border = NA)
panel_letter <- function(l) mtext(l, side = 3, line = 0.4, at = par("usr")[1] - 1.05,
                                  adj = 0, font = 2, cex = 1.15)

pdf_file <- "Figures/FigureData.pdf"
if (capabilities("cairo")) {
  cairo_pdf(pdf_file, width = 5.4, height = 7.6, family = "Times", pointsize = 10)
} else {
  pdf(pdf_file, width = 5.4, height = 7.6, family = "Times", pointsize = 10)
}
layout(matrix(1:3, 3, 1), heights = c(0.465, 0.465, 0.07))
par(cex = 1)   # Keep text size independent of layout.
par(mar = c(3.6, 4.8, 1.8, 0.8), mgp = c(2.7, 0.6, 0), tcl = -0.35, las = 1)

# ---- A. Annual fitness functions ------------------------------------------------
ord  <- order(peaks$height)                       # lowest peak first, so high peaks lie on top
cols <- setNames(grey_ramp(nrow(peaks)), peaks$year[ord])
ylimA <- c(0, max(ann$med) * 1.06)
plot(NA, xlim = xlim, ylim = ylimA, xaxs = "i", yaxs = "i", axes = FALSE,
     xlab = "Clutch size (eggs)", ylab = expression("Recruits per breeding attempt in year " * italic(t)))
abline(v = m_cs, col = col_mean, lty = 3, lwd = 1.5)
for (y in peaks$year[ord]) {
  s <- ann[ann$year == y, ]
  lines(s$z, s$med, col = cols[as.character(y)], lwd = 1.5)
}
inside <- peaks$theta > xlim[1] & peaks$theta < xlim[2]
points(peaks$theta[inside], peaks$height[inside], pch = 21, cex = 0.85, lwd = 1,
       col = "black", bg = "white")
axis(1, at = 5:12); axis(2); box(bty = "l")
text(m_cs, ylimA[2] * 0.97, "mean clutch size", pos = 2, cex = 0.9, col = "#4a4a4a", offset = 0.3)
text(xlim[2] - 0.1, ylimA[2] * 0.03, "one curve per year, darker for a higher peak;\nopen circles: the peak of each year",
     adj = c(1, 0), cex = 0.9, col = "#4a4a4a")
panel_letter("A")

# ---- B. Arithmetic and geometric mean fitness ---------------------------------------
A <- mn[mn$curve == "arithmetic", ]; G <- mn[mn$curve == "geometric", ]
y0 <- floor(min(G$lo) * 10) / 10                 # lower limit of the fitness axis
ylimB <- c(y0, y0 + (max(A$hi) - y0) * 1.32)
plot(NA, xlim = xlim, ylim = ylimB, xaxs = "i", yaxs = "i", axes = FALSE,
     xlab = "Clutch size (eggs)", ylab = "Mean fitness across years (recruits per attempt)")
abline(v = m_cs, col = col_mean, lty = 3, lwd = 1.5)
band(G, col_geom); band(A, col_arith)
lines(G$z, G$med, col = col_geom,  lty = lty_geom,  lwd = 2.5)
lines(A$z, A$med, col = col_arith, lty = lty_arith, lwd = 2.5)
# optima: vertical line from the curve's maximum to the axis, as in Fig. 1
oA <- opt[opt$name == "arithmetic", ]; oG <- opt[opt$name == "longrun", ]
segments(oG$med, y0, oG$med, approx(G$z, G$med, oG$med)$y, col = col_geom,  lty = lty_geom,  lwd = 1.5)
segments(oA$med, y0, oA$med, approx(A$z, A$med, oA$med)$y, col = col_arith, lty = lty_arith, lwd = 1.5)
# posterior medians and 95% intervals of the optima, above the curves
yA <- y0 + diff(ylimB) * 0.93; yG <- y0 + diff(ylimB) * 0.85
segments(oA$lo, yA, min(oA$hi, xlim[2]), yA, col = col_arith, lwd = 2)
segments(oG$lo, yG, min(oG$hi, xlim[2]), yG, col = col_geom,  lwd = 2)
points(oA$med, yA, pch = 22, bg = col_arith, col = "white", cex = 1.4, lwd = 1)
points(oG$med, yG, pch = 21, bg = col_geom,  col = "white", cex = 1.4, lwd = 1)
text(xlim[1] + 0.1, yA, "arithmetic optimum", adj = c(0, 0.5), cex = 0.9)
text(xlim[1] + 0.1, yG, "long-run optimum",   adj = c(0, 0.5), cex = 0.9)
text(m_cs, y0 + diff(ylimB) * 0.04, "mean clutch size", pos = 2, cex = 0.9, col = "#4a4a4a", offset = 0.3)
axis(1, at = 5:12); axis(2); box(bty = "l")
panel_letter("B")

# ---- Legend for panel B ------------------------------------------------------------
par(mar = c(0, 0, 0, 0))
plot.new()
legend("center", horiz = TRUE, bty = "n", seg.len = 3, cex = 0.9, x.intersp = 0.6, text.width = NA,
       legend = c(expression("Arithmetic mean fitness, " * E[t] * "[" * W[t](z) * "]"),
                  expression("Geometric mean fitness, exp " * E[t] * "[" * r[t](z) * "]")),
       col = c(col_arith, col_geom), lty = c(lty_arith, lty_geom), lwd = 2.5)
invisible(dev.off())

gs <- tools::find_gs_cmd()
if (!capabilities("cairo") && nzchar(gs)) {
  tmp <- tempfile(fileext = ".pdf"); embedFonts(pdf_file, outfile = tmp); file.copy(tmp, pdf_file, overwrite = TRUE)
}
