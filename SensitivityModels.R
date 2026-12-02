# Sensitivity analyses (S4). Run from the project directory.
source("Setup.R", local = TRUE)
stopifnot(all(d$cs > 0 & d$cs == round(d$cs)),
          all(d$recruit >= 0 & d$recruit <= d$cs & d$recruit == round(d$recruit)))
m1 <- load_fit("m1_loglinear", c("recruit", "c_z", "c_z2", "l_zc", "l_zc2", "N", "year"))

m6 <- fit_brm(
  recruit | trials(cs) ~ c_z * l_zc + c_z2 + l_zc2 + N +
    (c_z + l_zc | year),
  beta_binomial(link = "logit"), "m6_beta_binomial",
  init = 0, control = list(adapt_delta = 0.95))

m7 <- fit_brm(
  recruit ~ c_z * l_zc + c_z2 + l_zc2 + N +
    (c_z + c_z2 + l_zc | year),
  negbinomial(link = "log"), "m7_variable_curvature",
  init = 0, control = list(adapt_delta = 0.95))

# Fitness functions at mean laying date and mean density
# Same grid for all three models; optima are distances from the overall mean.
cs <- sort(unique(c(seq(min(d$cs), max(d$cs), by = 0.01), max(d$cs))))
z <- (cs - m_cs) / sd_cs

# 32-point Gaussian quadrature for N(0,1), using base R.
J <- matrix(0, 32, 32)
J[cbind(1:31, 2:32)] <- sqrt(1:31)
e <- eigen(J + t(J), symmetric = TRUE)
a <- e$values
w <- e$vectors[1, ]^2

quantities <- function(fit, bb = FALSE, variable = FALSE) {
  x <- as_draws_df(fit)
  out <- lapply(seq_len(nrow(x)), function(i) {
    b0 <- x$b_Intercept[i]
    b1 <- x$b_c_z[i]
    b2 <- x$b_c_z2[i]
    s0 <- x$sd_year__Intercept[i]
    s1 <- x$sd_year__c_z[i]
    rho <- x$cor_year__Intercept__c_z[i]
    C01 <- rho * s0 * s1
    s2 <- C02 <- C12 <- 0
    if (variable) {
      s2 <- x$sd_year__c_z2[i]
      C02 <- x$cor_year__Intercept__c_z2[i] * s0 * s2
      C12 <- x$cor_year__c_z__c_z2[i] * s1 * s2
    }

    # Mean and variance of the linear predictor over year effects.
    m <- b0 + b1*z + b2*z^2
    v <- s0^2 + 2*C01*z + (s1^2 + 2*C02)*z^2 +
      2*C12*z^3 + s2^2*z^4

    if (!bb) {
      geo <- m
      arith <- m + v/2
      gamma <- -2*b2/sd_cs^2
      slope <- b1
      sd_slope <- s1
      bench <- b1 + C01
      cov_slope <- C01
      V0 <- s0^2
      sd_gamma <- 2*s2/sd_cs^2
      p_convex <- if (s2 > 0) pnorm(b2/s2) else as.numeric(b2 >= 0)
    } else {
      # Expected recruits = clutch size * recruitment probability per egg.
      eta <- sweep(outer(a, sqrt(pmax(v, 0))), 2, m, "+")
      geo <- log(cs) + as.numeric(crossprod(w, plogis(eta, log.p = TRUE)))
      arith <- log(cs) + log(as.numeric(crossprod(w, plogis(eta))))

      # Conditional moments of annual slopes given the random intercept.
      eta0 <- b0 + s0*a
      p <- plogis(eta0)
      q <- plogis(-eta0)
      L <- plogis(eta0, log.p = TRUE)
      A <- b1 + rho*s1*a
      B <- s1^2 * (1-rho^2)
      S <- sd_cs/m_cs + q*A
      slope <- sum(w*S)
      sd_slope <- sqrt(sum(w*((S-slope)^2 + q^2*B)))
      bench <- sum(w*p*S)/sum(w*p)
      gamma <- -sum(w*(-(sd_cs/m_cs)^2 + 2*b2*q - p*q*(A^2+B)))/sd_cs^2
      cov_slope <- sum(w*(L-sum(w*L))*(S-slope))
      V0 <- sum(w*(L-sum(w*L))^2)
      sd_gamma <- p_convex <- NA_real_
    }

    g <- which.max(geo)
    h <- which.max(arith)
    c(theta = cs[g]-m_cs, arith = cs[h]-m_cs, gap = cs[h]-cs[g],
      gamma = gamma, slope = slope, sd_slope = sd_slope,
      bench = bench, slope_diff = bench-slope, cov_slope = cov_slope, V0 = V0,
      sd_gamma = sd_gamma, p_convex = p_convex,
      edge_theta = g %in% c(1, length(cs)),
      edge_arith = h %in% c(1, length(cs)))
  })
  as.data.frame(do.call(rbind, out))
}

q1 <- quantities(m1)
q6 <- quantities(m6, bb = TRUE)
q7 <- quantities(m7, variable = TRUE)

# Supplementary tables.
plain_row <- function(label, values, digits = 0) {
  paste0(label, " & ", paste(sprintf(paste0("%.", digits, "f"), values),
                            collapse = " & "), " \\\\")
}

dg1 <- diag_brm(m1)
dg6 <- diag_brm(m6)
dg7 <- diag_brm(m7)

# Row definitions: label, posterior quantity, decimal places.
optima <- list(
  list("Geometric-mean optimum (eggs)$^{a}$", "theta", 2),
  list("Arithmetic-mean optimum (eggs)$^{a}$", "arith", 2),
  list("Arithmetic minus geometric optimum (eggs)", "gap", 2))
slopes <- list(
  list("Mean slope of log-fitness$^{b}$", "slope", 3),
  list("SD of annual log-fitness slopes$^{b}$", "sd_slope", 3),
  list("Slope of log arithmetic mean fitness$^{b}$", "bench", 3))
variance <- list(list("Temporal variance in log-fitness$^{b}$", "V0", 3))

write_table <- function(filename, heads, rows, qs, dg, panel, notes) {
  T <- c("\\begin{threeparttable}", "\\small\\setlength{\\tabcolsep}{4pt}",
         "\\begin{tabular}{lll}", "\\toprule",
         paste0(" & ", paste(heads, collapse = " & "), " \\\\"),
         "\\midrule", paste0("\\multicolumn{3}{l}{", panel, "} \\\\"), "\\midrule")
  for (r in rows)
    T <- c(T, two_lines(r[[1]], lapply(qs, function(q) summ2(q[[r[[2]]]], r[[3]]))))
  T <- c(T,
    plain_row("Geometric optimum at boundary (\\%)", 100*sapply(qs, function(q) mean(q$edge_theta)), 1),
    plain_row("Arithmetic optimum at boundary (\\%)", 100*sapply(qs, function(q) mean(q$edge_arith)), 1),
    "\\midrule", "\\multicolumn{3}{l}{B. Convergence diagnostics} \\\\", "\\midrule",
    plain_row("Largest $\\hat R$", sapply(dg, `[`, 1), 3),
    plain_row("Smallest bulk effective sample size", sapply(dg, `[`, 2)),
    plain_row("Smallest tail effective sample size", sapply(dg, `[`, 3)),
    plain_row("Divergent transitions", sapply(dg, `[`, 4)),
    "\\bottomrule", "\\end{tabular}", "\\begin{tablenotes}\\footnotesize",
    notes, "\\end{tablenotes}", "\\end{threeparttable}")
  writeLines(T, file.path("inputs", filename))
}

common_notes <- c(
  sprintf(paste0("\\item[$^{a}$] Displacement from the overall mean clutch size (%.2f eggs). ",
    "Optima are evaluated on a 0.01-egg grid over the observed range (%.0f--%.0f eggs). ",
    "Boundary percentages are the proportions of posterior draws with a maximum at either end. ",
    "The geometric-mean optimum approximates the long-run optimum for a population concentrated at its mean."),
    m_cs, min(d$cs), max(d$cs)),
  "\\item[$^{b}$] Evaluated at the overall mean clutch size, mean annual laying date and mean density. Slopes are per SD of clutch size.")

# Observation distribution (Table tab:distribution)
rows6 <- c(optima,
  list(list("Local curvature, $-\\hat r''$ (eggs$^{-2}$)$^{b}$", "gamma", 3)),
  slopes, list(
    list("Difference between mean slopes$^{c}$", "slope_diff", 3),
    list("Slope of covariance penalty$^{b,d}$", "cov_slope", 3)), variance)
write_table("table_S_distribution.tex", c("Negative binomial", "Beta-binomial"),
  rows6, list(q1, q6), list(dg1, dg6), "A. Fitness-function estimates", c(
  paste0("\\item[] \\textit{Note:} Posterior medians with 95\\% credible intervals. ",
    "Both models use the same data, covariates and annual random-effects structure. ",
    "The negative binomial models expected recruits per attempt with a log link; the beta-binomial models recruitment probability per egg with a logit link. ",
    "All quantities are calculated from expected recruitment per attempt, averaging over the distribution of year effects (Gaussian quadrature for the beta-binomial). ",
    "Default \\texttt{brms} priors are used on the respective link scales."),
  common_notes,
  "\\item[$^{c}$] Slope of log arithmetic mean fitness minus the mean annual log-fitness slope. This need not equal the covariance correction for non-normal log-fitness.",
  "\\item[$^{d}$] Derivative of the covariance with population log-fitness, approximating population fitness by fitness at the mean phenotype."))

# Variable curvature (Table tab:curvature)
rows7 <- c(list(
  list("Mean curvature, $\\mathbb E_t[\\gamma_t]$ (eggs$^{-2}$)", "gamma", 3),
  list("SD of $\\gamma_t$ among years (eggs$^{-2}$)", "sd_gamma", 3),
  list("Probability of $\\gamma_t\\leq 0$", "p_convex", 3)), optima, slopes,
  list(list("Slope of covariance penalty$^{b}$", "cov_slope", 3)), variance)
write_table("table_S_curvature.tex", c("Constant curvature", "Variable curvature"),
  rows7, list(q1, q7), list(dg1, dg7), "A. Curvature and fitness-function estimates", c(
  paste0("\\item[] \\textit{Note:} Posterior medians with 95\\% credible intervals. ",
    "Both models use negative binomial errors and the same covariates; Eq.~\\eqref{eq:variable_curvature} allows annual curvature to vary. ",
    "Positive $\\gamma_t$ indicates stabilising selection. The probability of non-negative log-fitness curvature is calculated over the distribution of year effects for each posterior draw. ",
    "The SD of curvature is zero in the constant-curvature model by assumption."),
  common_notes,
  "\\item[] The covariance penalty uses the approximation that population fitness equals fitness at the mean phenotype."))
