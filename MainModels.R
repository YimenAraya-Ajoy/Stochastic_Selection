# Five principal models (S3). Run from the project directory.
source("Setup.R", local = TRUE)
clutch_small <- 7
clutch_large <- 11

# Models 1, 3, 4 and 5, on the original fitted scales.
m1 <- fit_brm(recruit ~ c_z * l_zc + c_z2 + l_zc2 + N + (c_z + l_zc | year),
              negbinomial(), "m1_loglinear")
m3 <- fit_brm(recruit ~ c_y * l_zc + c_y2 + l_zc2 + N + (c_y + l_zc | year),
              negbinomial(), "m3_withinyear")
m4 <- fit_brm(rel_rec ~ c_y * l_zc + c_y2 + l_zc2 + N + (0 + c_y + l_zc | year),
              gaussian(), "m4_relative")
# Tracking model: annual mean clutch size and its interaction with clutch size.
m5 <- fit_brm(recruit ~ c_z * l_zc + c_z2 + l_zc2 + N + d_t + c_z:d_t + (c_z + l_zc | year),
              negbinomial(), "m5_tracking")


# Gaussian fitness-function model (S3), in eggs and days.
gauss_file <- "GaussianModelSimple.stan"
gauss_code <- readLines(gauss_file)
f2 <- "models/m2_gaussian.rds"
if (file.exists(f2)) {
  cached <- readRDS(f2)
  stopifnot(identical(cached$code, gauss_code))
  m2 <- cached$fit
} else {
  stan_data <- list(N = nrow(d), T = nlevels(d$year), year = as.integer(d$year),
                    recruits = d$recruit, cs = d$cs, lay = d$lay_days, dens = d$N)
  m2 <- rstan::stan(file = gauss_file, data = stan_data,
                   chains = 4, cores = 4, iter = 2000, seed = 1)
  saveRDS(list(fit = m2, code = gauss_code), f2)
}

# ---- Posterior draws ----------------------------------------------------------
x1 <- as_draws_df(m1)
x3 <- as_draws_df(m3)
x4 <- as_draws_df(m4)
x5 <- as_draws_df(m5)
x2 <- as.data.frame(rstan::extract(m2, pars = c(
  "alpha_bar", "theta_bar", "gamma", "delta", "V_alpha", "V_theta", "rho",
  "C_alpha_theta", "opt_arith", "b_lay_day", "b_lay2_day", "b_dens",
  "sd_lay_slope", "phi")))

# Quantities on the theory's scale from a log-linear model (models 1 and 3), in eggs.
# trait = "c_z" (optimum measured from the mean over all years) or "c_y" (from the
# mean of each year).
theory_scale <- function(x, trait) {
  b1  <- x[[paste0("b_", trait)]]
  b2  <- x[[paste0("b_", trait, "2")]]
  sd1 <- x[[paste0("sd_year__", trait)]]
  C01 <- x[[paste0("cor_year__Intercept__", trait)]] * x$sd_year__Intercept * sd1
  V1  <- sd1^2
  V0  <- x$sd_year__Intercept^2
  cs_small <- (clutch_small - m_cs) / sd_cs        # the two clutch sizes in SD units
  cs_large <- (clutch_large - m_cs) / sd_cs
  g   <- -2 * b2                                   # gamma, per sd^2
  th  <- -b1 / (2 * b2)                            # mean optimum, sd
  ar  <- -(b1 + C01) / (2 * b2 + V1)               # arithmetic optimum, SD units
  load <- V1 / (2 * g)                             # gamma V_theta / 2: growth lost per year to the moving optimum
  list(theta    = th * sd_cs,
       sd_theta = sqrt(V1) / g * sd_cs,
       gamma    = g / sd_cs^2,
       arith    = ar * sd_cs,
       gap      = (ar - th) * sd_cs,
       slope    = b1,
       sd_slope = sd1,
       # factor by which stochasticity steepens stabilising selection on the mean, compared
       # with arithmetic mean fitness: curvature 2*beta2 against 2*beta2 + V_mu1
       steep    = g / (g - V1),
       # slope of log arithmetic mean fitness at the centring point (Eq. log_mean_fitness)
       bench    = b1 + C01,
       # slope of the covariance penalty at the centring point, C_mu01 + zbar*V_mu1 with
       # zbar = 0 (Eq. stochastic_term): bench minus slope
       pen      = C01,
       # variance of log-fitness across years, Eq. (phenotype_specific_sigma), for a clutch
       # of clutch_small and of clutch_large eggs (from the mean over all years for c_z, from
       # the mean of the year for c_y), and their ratio
       var_small = V0 + cs_small^2 * V1 + 2 * cs_small * C01,
       var_large = V0 + cs_large^2 * V1 + 2 * cs_large * C01,
       var_ratio = (V0 + cs_large^2 * V1 + 2 * cs_large * C01) /
                   (V0 + cs_small^2 * V1 + 2 * cs_small * C01),
       # variance across years of the log mean fitness of a population concentrated at the
       # centring point, Eq. (sigmae_regression); half of it is the growth cost
       var_rbar  = V0,
       load      = load)
}
q1 <- theory_scale(x1, "c_z")
q3 <- theory_scale(x3, "c_y")
q2 <- with(x2, list(theta    = theta_bar - m_cs,
                    sd_theta = sqrt(V_theta),
                    gamma    = gamma,
                    arith    = opt_arith - m_cs,       # theta_bar + C_alpha_theta (exact)
                    gap      = opt_arith - theta_bar,
                    slope    = gamma * (theta_bar - m_cs) * sd_cs,
                    sd_slope = gamma * sqrt(V_theta) * sd_cs,
                    steep    = 1 + gamma * V_theta,       # width omega^2 + V_theta of arithmetic mean fitness (exact)
                    bench    = gamma * (opt_arith - m_cs) / (1 + gamma * V_theta) * sd_cs,  # slope of log E_t[W_t(z)] at the mean
                    pen      = gamma * (opt_arith - m_cs) / (1 + gamma * V_theta) * sd_cs -
                               gamma * (theta_bar - m_cs) * sd_cs,
                    # Var(r_t(z)) with (alpha_t, theta_t) normal (exact):
                    # V_alpha + gamma^2 V_theta^2 / 2 + gamma^2 V_theta (z - thetabar)^2
                    #   + 2 gamma C_alpha_theta (z - thetabar)
                    var_small = V_alpha + gamma^2 * V_theta^2 / 2 + gamma^2 * V_theta * (clutch_small - theta_bar)^2 +
                                2 * gamma * C_alpha_theta * (clutch_small - theta_bar),
                    var_large = V_alpha + gamma^2 * V_theta^2 / 2 + gamma^2 * V_theta * (clutch_large - theta_bar)^2 +
                                2 * gamma * C_alpha_theta * (clutch_large - theta_bar),
                    var_rbar  = V_alpha + gamma^2 * V_theta^2 / 2 + gamma^2 * V_theta * (m_cs - theta_bar)^2 +
                                2 * gamma * C_alpha_theta * (m_cs - theta_bar)))
q2$var_ratio <- q2$var_large / q2$var_small
q2$load      <- x2$gamma * x2$V_theta / 2         # gamma V_theta / 2, the moving optimum's cost to growth
q4 <- with(x4, list(theta    = -b_c_y / (2 * b_c_y2) * sd_cs,
                    slope    = b_c_y,
                    sd_slope = sd_year__c_y))


# Tracking quantities: one joint posterior, equal weighting of annual means.
V_zbar <- var(as.numeric(tapply(d$cs, droplevels(d$year), mean)))   # eggs^2
V_dbar <- var(as.numeric(tapply(d$d_t, droplevels(d$year), mean)))  # SD units
b2_5   <- x5$b_c_z2
tau5   <- -x5[["b_c_z:d_t"]] / (2 * b2_5)
V_u5   <- x5$sd_year__c_z^2 / (4 * b2_5^2)
V_th5  <- tau5^2 * V_dbar + V_u5
V_d5   <- (tau5 - 1)^2 * V_dbar + V_u5
track  <- list(tau    = tau5,
               c      = tau5 * V_dbar / V_th5,
               rho    = tau5 * sqrt(V_dbar / V_th5),
               remove = 1 - V_d5 / V_th5,
               load_fixed = -2 * b2_5 * V_th5 / 2,
               load_track = -2 * b2_5 * V_d5 / 2)

# Descriptive statistics: yearly mean trend in eggs per decade.
mean_rec <- mean(d$recruit)
ym_cs    <- tapply(d$cs, droplevels(d$year), mean)
trend10  <- 10 * unname(coef(lm(as.numeric(ym_cs) ~ as.numeric(names(ym_cs))))[2])


source("FigureInputs.R", local = TRUE)
source("MainTables.R", local = TRUE)
