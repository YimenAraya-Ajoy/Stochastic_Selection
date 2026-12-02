# Figure 2 and Figure 3 data, using posterior draws from MainModels.R.
# Figure 3A: temporal variance in log-fitness.
z_grid <- seq(5, 12, by = 0.05)
V0_1 <- x1$sd_year__Intercept^2; V1_1 <- x1$sd_year__c_z^2
C_1  <- x1$cor_year__Intercept__c_z * x1$sd_year__Intercept * x1$sd_year__c_z
curve_q <- function(m) t(apply(m, 2, quantile, c(0.5, 0.025, 0.975), names = FALSE))
cz <- (z_grid - m_cs) / sd_cs
vLL <- sapply(cz, function(c) V0_1 + c^2 * V1_1 + 2 * c * C_1)
vG  <- sapply(z_grid, function(z) with(x2, V_alpha + gamma^2 * V_theta^2 / 2 +
                                          gamma^2 * V_theta * (z - theta_bar)^2 +
                                          2 * gamma * C_alpha_theta * (z - theta_bar)))
fig_var <- rbind(data.frame(model = "Log-linear", z = z_grid, setNames(as.data.frame(curve_q(vLL)), c("med", "lo", "hi"))),
                 data.frame(model = "Gaussian",   z = z_grid, setNames(as.data.frame(curve_q(vG)),  c("med", "lo", "hi"))))
write.csv(fig_var, "figure_data/fig_variance.csv", row.names = FALSE)

# Figure 2: annual fitness functions and arithmetic/geometric means.
yrs <- levels(droplevels(d$year))
b0_1 <- x1$b_Intercept; b1_1 <- x1$b_c_z; b2_1 <- x1$b_c_z2
ann_rows <- list(); peak_rows <- list()
for (y in yrs) {
  u0 <- x1[[sprintf("r_year[%s,Intercept]", y)]]
  u1 <- x1[[sprintf("r_year[%s,c_z]", y)]]
  W  <- sapply(cz, function(c) exp(b0_1 + u0 + (b1_1 + u1) * c + b2_1 * c^2))
  ann_rows[[y]]  <- data.frame(year = y, z = z_grid, med = apply(W, 2, median))
  th_t <- -(b1_1 + u1) / (2 * b2_1)
  peak_rows[[y]] <- data.frame(year = y, theta = median(th_t) * sd_cs + m_cs,
                               height = median(exp(b0_1 + u0 + (b1_1 + u1) * th_t + b2_1 * th_t^2)),
                               mean_cs = unname(ym_cs[y]))
}
write.csv(do.call(rbind, ann_rows),  "figure_data/fig_annual.csv",       row.names = FALSE)
write.csv(do.call(rbind, peak_rows), "figure_data/fig_annual_peaks.csv", row.names = FALSE)
Wa <- sapply(cz, function(c) exp(b0_1 + b1_1 * c + b2_1 * c^2 + (V0_1 + 2 * C_1 * c + V1_1 * c^2) / 2))
Wg <- sapply(cz, function(c) exp(b0_1 + b1_1 * c + b2_1 * c^2))
write.csv(rbind(data.frame(curve = "arithmetic", z = z_grid, setNames(as.data.frame(curve_q(Wa)), c("med", "lo", "hi"))),
                data.frame(curve = "geometric",  z = z_grid, setNames(as.data.frame(curve_q(Wg)), c("med", "lo", "hi")))),
          "figure_data/fig_means.csv", row.names = FALSE)
opt_q <- function(v) quantile(v, c(0.5, 0.025, 0.975), names = FALSE)
opt_tab <- data.frame(name = c("arithmetic", "longrun", "mean"),
                      rbind(opt_q(q1$arith + m_cs), opt_q(q1$theta + m_cs), rep(m_cs, 3)))
names(opt_tab) <- c("name", "med", "lo", "hi")
write.csv(opt_tab, "figure_data/fig_optima.csv", row.names = FALSE)

# Figure 3B: expected selection and log arithmetic fitness gradients.
gE <- sapply(cz, function(c) b1_1 + 2 * b2_1 * c)
gA <- sapply(cz, function(c) b1_1 + C_1 + (2 * b2_1 + V1_1) * c)
write.csv(rbind(data.frame(curve = "expected",   zbar = z_grid, setNames(as.data.frame(curve_q(gE)),      c("med", "lo", "hi"))),
                data.frame(curve = "arithmetic", zbar = z_grid, setNames(as.data.frame(curve_q(gA)),      c("med", "lo", "hi"))),
                data.frame(curve = "penalty",    zbar = z_grid, setNames(as.data.frame(curve_q(gA - gE)), c("med", "lo", "hi")))),
          "figure_data/fig_gradient.csv", row.names = FALSE)
