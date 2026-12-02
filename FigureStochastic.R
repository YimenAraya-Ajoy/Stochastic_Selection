# Figure 3: environmental variance and expected selection gradients.
dir.create("Figures", showWarnings = FALSE)
fv    <- read.csv("figure_data/fig_variance.csv")
grad  <- read.csv("figure_data/fig_gradient.csv")
optm  <- read.csv("figure_data/fig_optima.csv")
m_cs <- round(optm$med[optm$name == "mean"], 4)

xlim <- c(5, 12)
mods <- c("Log-linear", "Gaussian")
cols <- c("Log-linear" = "#1a1a1a", "Gaussian" = "#7a7a7a")
col_arith <- "#2a78d6"; lty_arith <- 2      # consistent with Figures 1 and 2
col_geom  <- "#eb6834"; lty_geom  <- 1
ltys <- c("Log-linear" = 1, "Gaussian" = 2)
mar_main <- c(4.2, 4.8, 1.6, 0.8)
panel_letter <- function(l) mtext(l, side = 3, line = 0.3, at = par("usr")[1] - 1.05,
                                  adj = 0, font = 2, cex = 1.15)
band <- function(s, col) polygon(c(s$z, rev(s$z)), c(s$lo, rev(s$hi)),
                                 col = adjustcolor(col, alpha.f = 0.18), border = NA)

open_pdf <- function(file, height) {
  if (capabilities("cairo")) {
    cairo_pdf(file, width = 5.4, height = height, family = "Times", pointsize = 10)
  } else {
    pdf(file, width = 5.4, height = height, family = "Times", pointsize = 10)
  }
}

draw_A <- function() {
  par(mar = mar_main, mgp = c(2.7, 0.6, 0), tcl = -0.35, las = 1)
  ylim <- c(0, max(fv$hi) * 1.04)
  plot(NA, xlim = xlim, ylim = ylim, xaxs = "i", yaxs = "i", axes = FALSE,
       xlab = "Clutch size (eggs)", ylab = "Variance of log-fitness across years")
  abline(v = m_cs, col = "#9a9a9a", lty = 3, lwd = 1.5)
  band(fv[fv$model == "Log-linear", ], cols["Log-linear"])
  sG <- fv[fv$model == "Gaussian", ]
  lines(sG$z, sG$lo, col = cols["Gaussian"], lty = 3, lwd = 1); lines(sG$z, sG$hi, col = cols["Gaussian"], lty = 3, lwd = 1)
  for (m in mods) { s <- fv[fv$model == m, ]; lines(s$z, s$med, col = cols[m], lty = ltys[m], lwd = 2.5) }
  axis(1, at = 5:12); axis(2); box(bty = "l")
  text(m_cs, ylim[2] * 0.97, "mean clutch size", pos = 4, cex = 0.9, col = "#5a5a5a", offset = 0.3)
  legend("topleft", inset = c(0.02, 0.10), bty = "n", seg.len = 3.5, cex = 0.95,
         legend = c("Log-linear model (shaded: 95% interval)", "Gaussian model (dotted: 95% interval)"),
         col = cols[mods], lty = ltys[mods], lwd = 2.5)
  text(xlim[2] - 0.1, ylim[2] * 0.04, "larger clutches: fitness more\nvariable across years",
       adj = c(1, 0), cex = 0.9, col = "#4a4a4a")
  panel_letter("A")
}

draw_gradient <- function() {
  gx <- function(k) grad[grad$curve == k, ]
  E <- gx("expected"); Ar <- gx("arithmetic")
  ylim <- range(c(E$lo, E$hi, Ar$lo, Ar$hi)) * 1.04
  par(mar = mar_main)
  plot(NA, xlim = xlim, ylim = ylim, xaxs = "i", yaxs = "i", axes = FALSE,
       xlab = expression("Mean clutch size of the population, " * bar(italic(z)) * " (eggs)"),
       ylab = "Selection gradient (per SD of clutch size)")
  abline(h = 0, col = "#9a9a9a", lwd = 1)
  abline(v = m_cs, col = "#9a9a9a", lty = 3, lwd = 1.5)
  sb <- function(s, col) polygon(c(s$zbar, rev(s$zbar)), c(s$lo, rev(s$hi)),
                                 col = adjustcolor(col, alpha.f = 0.18), border = NA)
  sb(E, col_geom); sb(Ar, col_arith)
  lines(E$zbar,  E$med,  col = col_geom,  lty = lty_geom,  lwd = 2.5)
  lines(Ar$zbar, Ar$med, col = col_arith, lty = lty_arith, lwd = 2.5)
  # the covariance penalty at the mean clutch size: the gap between the two lines
  yE <- approx(E$zbar, E$med, m_cs)$y; yA <- approx(Ar$zbar, Ar$med, m_cs)$y
  arrows(m_cs, yA, m_cs, yE, length = 0.06, angle = 25, code = 3, lwd = 1.5)
  text(m_cs + 0.1, yA + 0.03 * diff(ylim), "covariance penalty", adj = c(0, 0), cex = 0.9)
  # zeros: the two optima (posterior medians), symbols as in the data figure
  oA <- optm$med[optm$name == "arithmetic"]; oG <- optm$med[optm$name == "longrun"]
  points(oA, 0, pch = 22, bg = col_arith, col = "white", cex = 1.4, lwd = 1)
  points(oG, 0, pch = 21, bg = col_geom,  col = "white", cex = 1.4, lwd = 1)
  usr <- par("usr"); dy <- diff(usr[3:4])
  text(oG - 0.12, -0.04 * dy, "long-run\noptimum", adj = c(1, 1), cex = 0.9)
  text(oA + 0.12,  0.04 * dy, "arithmetic\noptimum", adj = c(0, 0), cex = 0.9)
  # direction in which the mean evolves: towards the long-run optimum from either side
  arrows(5.5, 0, 7.3, 0, length = 0.08, angle = 25, lwd = 1.5, col = "#3a3a3a")
  arrows(11.9, 0, 11.0, 0, length = 0.08, angle = 25, lwd = 1.5, col = "#3a3a3a")
  text(usr[1] + 0.1, usr[3] + 0.04 * diff(usr[3:4]), "below zero: selection favours smaller clutches",
       adj = c(0, 0), cex = 0.9, col = "#4a4a4a")
  axis(1, at = 5:12); axis(2); box(bty = "l")
  legend("topright", inset = c(0.01, 0.02), bty = "n", seg.len = 3.5, cex = 0.9,
         legend = c("Slope of log arithmetic mean fitness", "Expected selection gradient"),
         col = c(col_arith, col_geom), lty = c(lty_arith, lty_geom), lwd = 2.5)
  panel_letter("B")
}

file <- "Figures/FigureStochastic_gradient.pdf"
open_pdf(file, 7.6)
layout(matrix(1:2, 2, 1), heights = c(0.5, 0.5))
par(cex = 1)
draw_A()
draw_gradient()
invisible(dev.off())

gs <- tools::find_gs_cmd()
if (!capabilities("cairo") && nzchar(gs)) {
  tmp <- tempfile(fileext = ".pdf")
  embedFonts(file, outfile = tmp)
  file.copy(tmp, file, overwrite = TRUE)
}
