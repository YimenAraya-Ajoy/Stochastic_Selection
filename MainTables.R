# Main table, Tables S1–S2, and manuscript result macros.
# Run through MainModels.R.
models <- list(q1, q2, q3, q4)
heads  <- c("Log-linear", "Gaussian", "Within-year", "Relative fitness")

# ---- Main-text table ----------------------------------------------------------
main_rows <- list(
  list("Optimum (eggs)$^{a}$",                        "theta",    2),
  list("SD of the optimum among years (eggs)$^{b}$",       "sd_theta", 2),
  list("Negative log-fitness curvature, $\\gamma$ (eggs$^{-2}$)$^{e}$", "gamma",    3),
  list("Arithmetic-mean optimum (eggs)$^{a,d}$",              "arith",    2),
  list("Arithmetic minus geometric optimum (eggs)",              "gap",      2),
  list("Mean slope of clutch size$^{c}$",                   "slope",    3),
  list("SD of the slope among years$^{c}$",                 "sd_slope", 3))

lines <- c(
  "\\begin{threeparttable}",
  "\\small\\setlength{\\tabcolsep}{4pt}",
  "\\begin{tabular}{lllll}",
  "\\toprule",
  paste0(" & ", paste(heads, collapse = " & "), " \\\\"),
  "\\midrule")
for (r in main_rows) {
  cells <- lapply(models, function(q) summ2(q[[r[[2]]]], r[[3]]))
  lines <- c(lines, two_lines(r[[1]], cells))
}
lines <- c(lines,
  "\\bottomrule",
  "\\end{tabular}",
  "\\begin{tablenotes}\\footnotesize",
  sprintf(paste0("\\item[] \\textit{Note:} Posterior medians with 95\\%% credible intervals. %s breeding attempts, ",
                 "%d years (%s--%s). Clutch size has mean %.2f eggs and SD %.2f eggs; slopes are per SD ",
                 "of clutch size, on the log scale for the first three models and on the relative-fitness ",
                 "scale for the fourth. Dashes: not defined for that model."),
          format(nrow(d), big.mark = ","), nlevels(d$year), levels(d$year)[1],
          tail(levels(d$year), 1), m_cs, sd_cs),
  paste0("\\item[$^{a}$] Log-linear and Gaussian models: eggs above the mean clutch size over all years. ",
         "Within-year model and relative-fitness regression: eggs above the mean clutch size of each year. ",
         "For the relative-fitness regression, the optimum is the peak of the fitted quadratic."),
  paste0("\\item[$^{b}$] Within-year model: SD among years of the distance between the optimum and the ",
         "mean clutch size of the year."),
  paste0("\\item[$^{c}$] Slope of log-fitness or relative fitness on clutch size, at the mean clutch size over all years (log-linear ",
         "and Gaussian models) or at the mean clutch size of each year (within-year model and ",
         "relative-fitness regression)."),
  paste0("\\item[$^{d}$] Optimum of arithmetic mean fitness: Eq.~\\eqref{eq:arithmetic_optimum} for the log-linear and within-year ",
         "models; $\\bar\\theta + C_{\\alpha\\theta}$ for the Gaussian model, whose year effects ",
         "$\\alpha_t$ and $\\theta_t$ are normally distributed (Supplement S2)."),
  paste0("\\item[$^{e}$] The parameter $\\gamma$ is the negative curvature of log-fitness. ",
         "The quadratic coefficient of the relative-fitness regression is not directly comparable ",
         "and is reported in Table S1."),
  "\\end{tablenotes}",
  "\\end{threeparttable}")
writeLines(lines, "inputs/table_main.tex")

main_csv <- do.call(rbind, lapply(main_rows, function(r) {
  do.call(rbind, lapply(seq_along(models), function(i) {
    s <- summ_csv(models[[i]][[r[[2]]]])
    data.frame(quantity = r[[2]], model = heads[i], median = s[1], lower = s[2], upper = s[3])
  }))
}))
write.csv(main_csv, "inputs/table_main.csv", row.names = FALSE)

# ---- Supplementary table --------------------------------------------------------
# Table S1: the three brms models, on their fitted scales (clutch size and laying date
# in SD units). Table S2: the Gaussian model, in eggs and days, and convergence.
col_of <- function(x, name) if (name %in% names(x)) x[[name]] else NULL
k     <- 1 - 2 * x3$b_c_y2 * s2w                   # within-year phenotypic variance
pred1 <- x3$b_c_y / k
pred2 <- x3$b_c_y2 / k + (x3$b_c_y^2 + x3$sd_year__c_y^2) / (2 * k^2)

panelA <- list(
  list("Intercept",                          c("b_Intercept", "b_Intercept", "b_Intercept")),
  list("Clutch size",                        c("b_c_z", "b_c_y", "b_c_y")),
  list("Clutch size$^2$",                    c("b_c_z2", "b_c_y2", "b_c_y2")),
  list("Laying date",                        c("b_l_zc", "b_l_zc", "b_l_zc")),
  list("Laying date$^2$",                    c("b_l_zc2", "b_l_zc2", "b_l_zc2")),
  list("Clutch size $\\times$ laying date",  c("b_c_z:l_zc", "b_c_y:l_zc", "b_c_y:l_zc")),
  list("Density",                            c("b_N", "b_N", "b_N")),
  list("SD among years: intercept",          c("sd_year__Intercept", "sd_year__Intercept", "")),
  list("SD among years: clutch size",        c("sd_year__c_z", "sd_year__c_y", "sd_year__c_y")),
  list("SD among years: laying date",        c("sd_year__l_zc", "sd_year__l_zc", "sd_year__l_zc")),
  list("Correlation: intercept, clutch size", c("cor_year__Intercept__c_z", "cor_year__Intercept__c_y", "")),
  list("Correlation: intercept, laying date", c("cor_year__Intercept__l_zc", "cor_year__Intercept__l_zc", "")),
  list("Correlation: clutch size, laying date", c("cor_year__c_z__l_zc", "cor_year__c_y__l_zc", "cor_year__c_y__l_zc")),
  list("Negative binomial shape, $\\phi$",   c("shape", "shape", "")),
  list("Residual SD, $\\sigma_\\varepsilon$", c("", "", "sigma")))
xA <- list(x1, x3, x4)

panelB <- list(
  list("Mean log-fitness at optimum, $\\bar\\alpha$",        "alpha_bar",     2),
  list("Mean optimum, $\\bar\\theta$ (eggs)",                    "theta_bar",     2),
  list("Stabilising selection, $\\gamma$ (eggs$^{-2}$)",          "gamma",         3),
  list("Optimum shift with laying date, $\\delta$ (eggs day$^{-1}$)", "delta", 3),
  list("Variance of $\\alpha_t$, $V_\\alpha$",                    "V_alpha",       3),
  list("Variance of $\\theta_t$, $V_\\theta$ (eggs$^2$)",         "V_theta",       2),
  list("Correlation of $\\alpha_t$ and $\\theta_t$",              "rho",           2),
  list("Covariance of $\\alpha_t$ and $\\theta_t$, $C_{\\alpha\\theta}$", "C_alpha_theta", 2),
  list("Laying date (day$^{-1}$)",                                "b_lay_day",     3),
  list("Laying date$^2$ (day$^{-2}$)",                            "b_lay2_day",    4),
  list("Density",                                                 "b_dens",        3),
  list("SD among years: laying date (day$^{-1}$)",    "sd_lay_slope",  3),
  list("Negative binomial shape, $\\phi$",                        "phi",           2))

diag_stan <- function(fit) {
  s <- summarise_draws(as.array(fit), "rhat", "ess_bulk", "ess_tail")
  c(max(s$rhat, na.rm = TRUE), min(s$ess_bulk, na.rm = TRUE), min(s$ess_tail, na.rm = TRUE),
    rstan::get_num_divergent(fit))
}
dg <- list(diag_brm(m1), diag_brm(m3), diag_brm(m4),
           diag_stan(m2), diag_brm(m5))
dg_cells <- function(i) sapply(dg, function(z) if (i == 1) sprintf("%.3f", z[i]) else sprintf("%.0f", z[i]))

# Table S1: the three brms models (median above, interval below).
S <- c(
  "\\begin{threeparttable}",
  "\\small\\setlength{\\tabcolsep}{4pt}",
  "\\begin{tabular}{llll}",
  "\\toprule",
  " & Log-linear & Within-year & Relative fitness \\\\",
  "\\midrule")
for (r in panelA) {
  cells <- lapply(1:3, function(i) if (r[[2]][i] == "") c("---", "") else summ2(col_of(xA[[i]], r[[2]][i]), 3))
  S <- c(S, two_lines(r[[1]], cells))
}
S <- c(S,
  two_lines("Clutch size predicted by Eq.~\\eqref{eq:S-relfit-coefs}", list(c("---", ""), c("---", ""), summ2(pred1, 3))),
  two_lines("Clutch size$^2$ predicted by Eq.~\\eqref{eq:S-relfit-coefs}", list(c("---", ""), c("---", ""), summ2(pred2, 3))),
  "\\bottomrule",
  "\\end{tabular}",
  "\\begin{tablenotes}\\footnotesize",
  paste0("\\item[] \\textit{Note:} Posterior medians with 95\\% credible intervals. Coefficients are on ",
         "the log scale (log-linear and within-year models) or the relative-fitness scale, with clutch ",
         "size and laying date in SD units; clutch size is measured from the mean over all years in the ",
         "log-linear model and from the mean of each year in the other two. The predictions of Eq.~\\eqref{eq:S-relfit-coefs} ",
         "use the within-year model and the mean within-year variance of clutch size, ", sprintf("%.2f", s2w), " SD$^2$. Dashes: not in ",
         "that model. Equations~\\ref{eq:loglinear}, \\ref{eq:withinyear} and~\\ref{eq:relfit} are in section~\\ref{sec:models}."),
  "\\end{tablenotes}",
  "\\end{threeparttable}")
writeLines(S, "inputs/table_S1.tex")

# Table S2: the Gaussian model, and convergence of all five main models.
S2 <- c(
  "\\begin{threeparttable}",
  "\\small\\setlength{\\tabcolsep}{4pt}",
  "\\begin{tabular}{ll}",
  "\\toprule",
  "\\multicolumn{2}{l}{A. Gaussian model} \\\\",
  "\\midrule")
for (r in panelB) S2 <- c(S2, paste0(r[[1]], " & ", summ(x2[[r[[2]]]], r[[3]]), " \\\\"))
S2 <- c(S2,
  "\\midrule",
  "\\multicolumn{2}{l}{B. Convergence diagnostics} \\\\",
  "\\midrule",
  paste0("Largest $\\hat R$ & ", paste(dg_cells(1), collapse = ", "), " \\\\"),
  paste0("Smallest bulk effective sample size & ", paste(dg_cells(2), collapse = ", "), " \\\\"),
  paste0("Smallest tail effective sample size & ", paste(dg_cells(3), collapse = ", "), " \\\\"),
  paste0("Divergent transitions & ", paste(dg_cells(4), collapse = ", "), " \\\\"),
  "\\bottomrule",
  "\\end{tabular}",
  "\\begin{tablenotes}\\footnotesize",
  paste0("\\item[] \\textit{Note:} Posterior medians with 95\\% credible intervals, in eggs and days. ",
         "Equation~\\ref{eq:gaussian} is in section~\\ref{sec:models}. ",
         "Convergence diagnostics are reported in the following model order: ",
         "log-linear, within-year, relative-fitness, Gaussian and tracking. ",
         "Diagnostics are summarised over all parameters of each model."),
  "\\end{tablenotes}",
  "\\end{threeparttable}")
writeLines(S2, "inputs/table_S2.tex")

# ---- Numbers for the Results text (results_numbers.tex) --------------------------
# Each quantity gets four LaTeX macros, \res<Name>med, \res<Name>lo, \res<Name>hi and
# \res<Name>ci (posterior median, 95% interval limits, and the interval as text), so that the Results take their numbers from this
# run. main.tex reads the file with \input{inputs/results_numbers} in the preamble.
macro_lines <- c("% Written by MainTables.R; do not edit by hand.")
fmt_num <- function(x, digits) gsub("-", "$-$", sprintf(paste0("%.", digits, "f"), x), fixed = TRUE)
add_macro <- function(name, v, digits = 2) {
  q <- quantile(v, c(0.5, 0.025, 0.975), names = FALSE)
  macro_lines <<- c(macro_lines,
    sprintf("\\newcommand{\\res%smed}{%s}", name, fmt_num(q[1], digits)),
    sprintf("\\newcommand{\\res%slo}{%s}",  name, fmt_num(q[2], digits)),
    sprintf("\\newcommand{\\res%shi}{%s}",  name, fmt_num(q[3], digits)),
    # the interval as text: an en dash, or "to" when the lower limit is negative
    sprintf("\\newcommand{\\res%sci}{%s%s%s}", name, fmt_num(q[2], digits),
            if (q[2] < 0) " to " else "--", fmt_num(q[3], digits)))
}
suffix <- c("LL", "G", "WY", "RF")
names_q <- c(theta = "Theta", sd_theta = "SdTheta", gamma = "Gamma", arith = "Arith",
             gap = "Gap", slope = "Slope", sd_slope = "SdSlope")
digits_q <- c(theta = 2, sd_theta = 2, gamma = 3, arith = 2, gap = 2, slope = 3, sd_slope = 3)
for (i in seq_along(models)) for (q in names(names_q)) {
  v <- models[[i]][[q]]
  if (!is.null(v)) add_macro(paste0(names_q[[q]], suffix[i]), v, digits_q[[q]])
}
add_macro("RhoG", x2$rho, 2)                          # correlation of alpha_t and theta_t
add_macro("PredSlope", pred1, 3)                      # Eq. (S29) from the within-year model
add_macro("PredCurv", pred2, 3)
add_macro("CurvRF", x4$b_c_y2, 3)                     # fitted quadratic coefficient, relative fitness
add_macro("PredOpt", -pred1 / (2 * pred2) * sd_cs, 2) # optimum implied by the Eq. (S29) predictions
# Absolute clutch-size optima in eggs (overall-centred models).
add_macro("OptEggsLL",   q1$theta + m_cs, 2)
add_macro("OptEggsG",    q2$theta + m_cs, 2)
add_macro("ArithEggsLL", q1$arith + m_cs, 2)
add_macro("ArithEggsG",  q2$arith + m_cs, 2)
# Steepening of stabilising selection on the mean relative to arithmetic mean fitness
# gamma/(gamma - V_mu1) in the log-linear model, 1 + gamma*V_theta in the Gaussian.
add_macro("SteepLL", q1$steep, 2)
add_macro("SteepG",  q2$steep, 2)
# Slope of log arithmetic mean fitness at the mean clutch size, per SD (the deterministic
# benchmark for the mean slope)
add_macro("BenchSlopeLL", q1$bench, 3)
add_macro("BenchSlopeG",  q2$bench, 3)
# Slope of the covariance penalty at the mean (bench minus slope), the variance of log-fitness
# across years for a small and a large clutch and their ratio (the bad-years effect), and the
# variance of population growth with its growth cost, half of it. Log-linear,
# Gaussian and within-year models; not defined for the relative-fitness regression.
for (i in 1:3) {
  add_macro(paste0("Load",        suffix[i]), models[[i]]$load,      3)
  add_macro(paste0("PenSlope",    suffix[i]), models[[i]]$pen,       3)
  add_macro(paste0("VarFitSmall", suffix[i]), models[[i]]$var_small, 2)
  add_macro(paste0("VarFitLarge", suffix[i]), models[[i]]$var_large, 2)
  add_macro(paste0("VarFitRatio", suffix[i]), models[[i]]$var_ratio, 2)
  add_macro(paste0("VarRbar",     suffix[i]), models[[i]]$var_rbar,  2)
  add_macro(paste0("GrowthCost",  suffix[i]), models[[i]]$var_rbar / 2, 2)
}
# Tracking of the optimum: tracking coefficient, correlation of
# the yearly mean with the optimum, share of the moving optimum's growth cost removed, and
# the steepening for a clutch that keeps its distance from the yearly mean
add_macro("TauTrack",    track$tau, 2)
add_macro("TrackC",      track$c, 2)
add_macro("TrackRho",    track$rho, 2)
add_macro("CostRemoved", track$remove, 2)
add_macro("SteepWY",     q3$steep, 2)
add_macro("LoadFixedTrack", track$load_fixed, 3)   # tracking model: cost on a fixed clutch
add_macro("LoadTrack",      track$load_track, 3)   # tracking model: cost with tracking
# Share of the distance between the arithmetic optimum and the mean clutch size that the
# bet-hedging shift accounts for
add_macro("GapFracLL", q1$gap / q1$arith, 2)
# Variance of the height of the fitness peak (Gaussian model), against which the variance of
# population growth is compared, and the loss of log arithmetic mean fitness to the moving
# optimum, (1/2) log(1 + gamma V_theta), against gamma V_theta / 2 for the long-run growth rate
# compared with the geometric-mean cost.
add_macro("ValphaG",    x2$V_alpha, 2)
add_macro("LoadArithG", 0.5 * log(1 + x2$gamma * x2$V_theta), 3)
add_macro("GapFracG",  q2$gap / q2$arith, 2)
macro_lines <- c(macro_lines,
  sprintf("\\newcommand{\\resMeanCS}{%.2f}", m_cs),
  sprintf("\\newcommand{\\resSdCS}{%.2f}", sd_cs),
  sprintf("\\newcommand{\\resNattempts}{%s}", format(nrow(d), big.mark = ",")),
  sprintf("\\newcommand{\\resNyears}{%d}", nlevels(d$year)),
  sprintf("\\newcommand{\\resVarZbar}{%.2f}", V_zbar),   # variance of yearly mean clutch size (eggs^2)
  sprintf("\\newcommand{\\resVarWithin}{%.2f}", s2w),    # within-year variance of clutch size (SD^2)
  sprintf("\\newcommand{\\resMeanRecruits}{%.2f}", mean_rec),     # recruits per breeding attempt
  sprintf("\\newcommand{\\resTrendCS}{%s}", gsub("-", "$-$", sprintf("%.2f", trend10), fixed = TRUE)),  # eggs per decade
  sprintf("\\newcommand{\\resClutchSmall}{%d}", clutch_small),
  sprintf("\\newcommand{\\resClutchLarge}{%d}", clutch_large),
  # percentage of breeding attempts with clutch sizes in the range of the figures, 5-12 eggs
  # for the empirical figure captions.
  sprintf("\\newcommand{\\resPctFigRange}{%.0f}", 100 * mean(d$cs >= min(z_grid) & d$cs <= max(z_grid))),
  # ratio of the variance of the slope at the year's mean to that at a fixed clutch
  # (posterior medians of the two SDs; the models are fitted separately)
  sprintf("\\newcommand{\\resVarRatio}{%.2f}",
          (median(q3$sd_slope) / median(q1$sd_slope))^2))
writeLines(macro_lines, "inputs/results_numbers.tex")
