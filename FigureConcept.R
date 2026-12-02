# Figure 1: illustrative fluctuating fitness functions and their means.
dir.create("Figures", showWarnings = FALSE)

# ---- Illustrative parameters (phenotype in phenotypic SD, sigma_z) ----------------
gamma    <- 1          # per sigma_z^2: the fitness peak is one phenotypic SD wide
thetabar <- 0
abar     <- 0          # fitness is in units of exp(abar), the geometric mean height of the peak
V_alpha  <- 0.36       # SD of peak height 0.6 on the log scale
V_theta  <- 0.64       # SD of the optimum 0.8 phenotypic SD
rho      <- 0.8        # correlation of height and optimum in row 3
n_years  <- 12
z        <- seq(-3, 3, length.out = 601)

scenarios <- list(
  list(key = "height",  Va = V_alpha, Vt = 0,       C = 0),
  list(key = "optimum", Va = 0,       Vt = V_theta, C = 0),
  list(key = "both",    Va = V_alpha, Vt = V_theta, C = rho * sqrt(V_alpha * V_theta))
)

# ---- Exact means across years ---------------------------------------------------
arith_mean <- function(z, Va, Vt, C)
  exp(abar + Va / 2 - log(1 + gamma * Vt) / 2 -
      gamma * (z - thetabar - C)^2 / (2 * (1 + gamma * Vt)))
geom_mean  <- function(z, Va, Vt, C)
  exp(abar - gamma / 2 * ((z - thetabar)^2 + Vt))

# ---- Check the exact forms against a Monte Carlo average ------------------------
set.seed(1)
n_mc <- 4e5
u1 <- rnorm(n_mc); u2 <- rnorm(n_mc)
z_chk <- c(-2, -1, 0, 1, 2)
for (s in scenarios) {
  r_xy <- if (s$Va > 0 && s$Vt > 0) s$C / sqrt(s$Va * s$Vt) else 0
  a  <- abar + sqrt(s$Va) * u1
  th <- thetabar + sqrt(s$Vt) * (r_xy * u1 + sqrt(1 - r_xy^2) * u2)
  for (zz in z_chk) {
    W  <- exp(a - gamma / 2 * (zz - th)^2)
    stopifnot(abs(mean(W) / arith_mean(zz, s$Va, s$Vt, s$C) - 1) < 0.01,
              abs(exp(mean(log(W))) / geom_mean(zz, s$Va, s$Vt, s$C) - 1) < 0.01)
  }
}

# ---- Annual draws ---------------------------------------------------------------
# Twelve "years" from fixed standard normal draws, whitened so that the sample has
# exactly the stated means, variances and covariance; the same draws serve all rows.
set.seed(63091)
U <- matrix(rnorm(2 * n_years), n_years, 2)
U <- sweep(U, 2, colMeans(U))
U <- U %*% solve(chol(crossprod(U) / n_years))
draw_years <- function(s) {
  r_xy <- if (s$Va > 0 && s$Vt > 0) s$C / sqrt(s$Va * s$Vt) else 0
  list(alpha = abar + sqrt(s$Va) * U[, 1],
       theta = thetabar + sqrt(s$Vt) * (r_xy * U[, 1] + sqrt(1 - r_xy^2) * U[, 2]))
}

# ---- Graphical settings ---------------------------------------------------------
col_arith <- "#2a78d6"   # blue: arithmetic mean
col_geom  <- "#eb6834"   # orange: geometric mean, the long-run curve
lty_arith <- 2
lty_geom  <- 1
grey_ramp <- colorRampPalette(c("#c4c4c4", "#2f2f2f"))
lwd_year  <- 1.2
lwd_mean  <- 2.2

# Row headers: what varies (first line) and the values used in that row (second line)
fmt <- function(x) formatC(x, format = "fg", digits = 2)
row_titles <- list("Peak height varies", "Optimum varies", "Height and optimum covary")
row_values <- lapply(scenarios, function(s)
  bquote(V[alpha] == .(fmt(s$Va)) * "," ~~ V[theta] == .(fmt(s$Vt)) * "," ~~
           C[alpha * theta] == .(fmt(s$C))))

pdf_file  <- "Figures/FigureConcept.pdf"
use_cairo <- capabilities("cairo")
if (use_cairo) {
  cairo_pdf(pdf_file, width = 4.6, height = 6.6, family = "Times", pointsize = 9)
} else {
  pdf(pdf_file, width = 4.6, height = 6.6, family = "Times", pointsize = 9)
}
layout(matrix(1:6, 3, 2, byrow = TRUE))
par(cex = 1)   # Keep text size independent of layout.
par(oma = c(4.6, 0.2, 0.2, 0.2), mgp = c(2, 0.5, 0), tcl = -0.3, las = 1)
y_lab_year <- expression("Fitness in year " * italic(t) * " (scaled)")
y_lab_mean <- "Mean fitness across years (scaled)"
panel_head <- function(letter, title = NULL, values = NULL) {
  mtext(letter, side = 3, line = 1.45, at = par("usr")[1] - 1.55, adj = 0,
        font = 2, cex = 1.05)
  if (!is.null(title)) mtext(title, side = 3, line = 1.45, at = par("usr")[1],
                             adj = 0, cex = 0.95)
  if (!is.null(values)) mtext(values, side = 3, line = 0.35, at = par("usr")[1],
                              adj = 0, cex = 0.95)
}

for (i in seq_along(scenarios)) {
  s  <- scenarios[[i]]
  yr <- draw_years(s)
  last_row <- i == length(scenarios)

  # Left: the annual fitness functions, darker for higher peaks
  W_years <- sapply(seq_len(n_years), function(k)
    exp(yr$alpha[k] - gamma / 2 * (z - yr$theta[k])^2))
  ord  <- order(yr$alpha)
  cols <- if (s$Va > 0) grey_ramp(n_years) else rep("#7a7a7a", n_years)
  par(mar = c(1.4, 3.4, 2.9, 0.5))
  plot(NA, xlim = range(z), ylim = c(0, max(W_years) * 1.04),
       xaxs = "i", yaxs = "i", xlab = "", ylab = "", axes = FALSE)
  for (j in seq_len(n_years))
    lines(z, W_years[, ord[j]], col = cols[j], lwd = lwd_year)
  axis(1, at = -3:3, labels = last_row); axis(2); box(bty = "l")
  mtext(y_lab_year, side = 2, line = 2.2, las = 0, cex = 0.9)
  panel_head(LETTERS[2 * i - 1], row_titles[[i]], row_values[[i]])

  # Right: arithmetic and geometric mean fitness across years, with their maxima
  A <- arith_mean(z, s$Va, s$Vt, s$C)
  G <- geom_mean(z, s$Va, s$Vt, s$C)
  opt_A <- thetabar + s$C
  opt_G <- thetabar
  par(mar = c(1.4, 3.4, 2.9, 0.5))
  plot(NA, xlim = range(z), ylim = c(0, 1.32), xaxs = "i", yaxs = "i",
       xlab = "", ylab = "", axes = FALSE)
  segments(opt_G, 0, opt_G, geom_mean(opt_G, s$Va, s$Vt, s$C),
           col = col_geom, lty = lty_geom, lwd = 1.3)
  segments(opt_A, 0, opt_A, arith_mean(opt_A, s$Va, s$Vt, s$C),
           col = col_arith, lty = lty_arith, lwd = 1.3)
  lines(z, G, col = col_geom,  lty = lty_geom,  lwd = lwd_mean)
  lines(z, A, col = col_arith, lty = lty_arith, lwd = lwd_mean)
  axis(1, at = -3:3, labels = last_row); axis(2, at = seq(0, 1.2, 0.4)); box(bty = "l")
  mtext(y_lab_mean, side = 2, line = 2.2, las = 0, cex = 0.9)
  panel_head(LETTERS[2 * i])

  if (i == 1) {
    text(-2.9, 1.29, "same optimum,\nsame shape", adj = c(0, 1), cex = 0.85)
  }
  if (i == 2) {
    text(-2.9, 1.29, "same optimum;\narithmetic mean\nflatter", adj = c(0, 1), cex = 0.85)
  }
  if (i == 3) {
    y_arr <- 0.1   # arrow at the base, between the two optima
    arrows(opt_G, y_arr, opt_A, y_arr, length = 0.05, lwd = 1.3)
    text(opt_A, y_arr, expression(C[alpha * theta]), pos = 4, cex = 0.95)
    text(-2.9, 1.29, "optima differ",
         adj = c(0, 1), cex = 0.85)
  }
}
mtext("Phenotype (SD)",
      side = 1, outer = TRUE, line = 1.1, cex = 0.95)

# Legend for the right-hand column, below the panels (two rows, so that it fits the width)
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot.new()
legend("bottom", ncol = 2, bty = "n", seg.len = 3, cex = 0.9,
       inset = c(0, 0.004), x.intersp = 0.5, text.width = NA,
       legend = c(expression("Arithmetic mean fitness, " * E[t] * "[" * W[t](z) * "]"),
                  expression("Geometric mean fitness, " * exp ~ E[t] * "[" * r[t](z) * "]")),
       col = c(col_arith, col_geom), lty = c(lty_arith, lty_geom), lwd = lwd_mean)
invisible(dev.off())

# Without cairo, embed the fonts (Times and Symbol) when Ghostscript is available
gs <- tools::find_gs_cmd()
if (!use_cairo && nzchar(gs)) {
  tmp <- tempfile(fileext = ".pdf")
  embedFonts(pdf_file, outfile = tmp)
  file.copy(tmp, pdf_file, overwrite = TRUE)
}
