// Gaussian fitness function of clutch size whose height and optimum vary among years:
//   log E[recruits] = alpha_t - gamma/2 * (cs - theta_t - delta * lay)^2
//                     + b_lay_t * lay + b_lay2 * lay^2 + b_dens * dens
//   recruits ~ negative binomial
//   (alpha_t, theta_t, b_lay_t) ~ multivariate normal across years
// cs in eggs, lay in days from the year's mean lay date, dens standardised.

data {
  int<lower=1> N;                        // breeding attempts
  int<lower=1> T;                        // years
  array[N] int<lower=1, upper=T> year;
  array[N] int<lower=0> recruits;
  vector[N] cs;                          // clutch size (eggs)
  vector[N] lay;                         // lay date (days from the year's mean)
  vector[N] dens;                        // breeding density (standardised)
}

parameters {
  real alpha_bar;                        // mean log-fitness at the optimum
  real theta_bar;                        // mean optimal clutch size (eggs)
  real<lower=0> gamma;                   // strength of stabilising selection, 1/omega^2
  vector<lower=0>[3] sigma;              // sd among years of alpha_t, theta_t, b_lay_t
  cholesky_factor_corr[3] L;             // their correlations
  matrix[3, T] u;                        // standardised year effects
  real delta;                            // shift of the optimum per day of laying later (eggs)
  real b_lay;                            // mean effect of lay date (per day)
  real b_lay2;
  real b_dens;
  real<lower=0> phi;                     // negative binomial shape
}

transformed parameters {
  matrix[3, T] year_eff = diag_pre_multiply(sigma, L) * u;
  vector[T] alpha = alpha_bar + year_eff[1]';   // log-fitness at the optimum in year t
  vector[T] theta = theta_bar + year_eff[2]';   // optimal clutch size in year t (eggs)
  vector[T] slope_lay = b_lay + year_eff[3]';   // effect of lay date in year t
}

model {
  vector[N] eta = alpha[year] - 0.5 * gamma * square(cs - theta[year] - delta * lay)
                  + slope_lay[year] .* lay + b_lay2 * square(lay) + b_dens * dens;
  recruits ~ neg_binomial_2_log(eta, phi);

  alpha_bar ~ normal(-1, 2);
  theta_bar ~ normal(9, 3);
  gamma ~ normal(0, 0.5);
  sigma ~ exponential(1);
  L ~ lkj_corr_cholesky(2);
  to_vector(u) ~ std_normal();
  delta ~ normal(0, 1);
  b_lay ~ normal(0, 1);
  b_lay2 ~ normal(0, 1);
  b_dens ~ normal(0, 1);
  phi ~ gamma(0.01, 0.01);               // brms default for the shape
}

generated quantities {
  real V_alpha = square(sigma[1]);       // variance of peak height among years
  real V_theta = square(sigma[2]);       // variance of the optimum among years (eggs^2)
  real rho = multiply_lower_tri_self_transpose(L)[1, 2];
  real C_alpha_theta = rho * sigma[1] * sigma[2];
  // At the year's mean lay date and mean density: the clutch size maximising mean
  // log-fitness (long-run) is theta_bar; the one maximising arithmetic mean fitness
  // across years is theta_bar + C_alpha_theta (exact for this model).
  real opt_arith = theta_bar + C_alpha_theta;
  // the names FourModels.R reads (the same quantities as in GaussianModel.stan)
  real b_lay_day = b_lay;                 // mean effect of lay date, per day
  real b_lay2_day = b_lay2;               // per day^2
  real sd_lay_slope = sigma[3];           // sd among years of the lay-date effect, per day
}
