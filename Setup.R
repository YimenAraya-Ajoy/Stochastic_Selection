# Shared data preparation, model fitting and table helpers.
library(brms)
library(posterior)

n_iter <- 4000
n_chains <- 3
options(mc.cores = n_chains)
dir.create("models", showWarnings = FALSE)
dir.create("inputs", showWarnings = FALSE)
dir.create("figure_data", showWarnings = FALSE)

d <- read.csv("data.csv")
d <- d[!is.na(d$hatchdate), ]
d <- d[complete.cases(d[, c("cs", "layday", "recruit")]), ]
d <- d[d$year != 2023, ]        # 2023 recruitment not yet recorded

m_cs  <- mean(d$cs)             # mean clutch size (eggs)
sd_cs <- sd(d$cs)               # 1 sd of clutch size (eggs)

d$c_z   <- (d$cs - m_cs) / sd_cs                     # standardised over all years
d$d_t   <- ave(d$c_z, d$year)                        # yearly mean of standardised clutch size
d$c_y   <- d$c_z - d$d_t                             # measured from the mean of its year
d$c_z2  <- d$c_z^2
d$c_y2  <- d$c_y^2
d$l_zc  <- as.vector(scale(d$layday))
d$l_zc  <- d$l_zc - ave(d$l_zc, d$year)              # laying date from the mean of its year
d$l_zc2 <- d$l_zc^2
n_year  <- table(d$year)
d$N     <- as.vector(scale(as.vector(n_year[as.character(d$year)])))   # density
d$rel_rec <- d$recruit / ave(d$recruit, d$year)      # relative fitness
d$lay_days <- d$layday - ave(d$layday, d$year)       # laying date in days (Gaussian model)
d$year  <- factor(d$year)


s2w <- mean(tapply(d$c_z, d$year, var))

# Existing fits are loaded without refitting. Check the variables used in each fit.
# To refit, remove or move the relevant cached file first.
load_fit <- function(name, vars) {
  fit <- readRDS(file.path("models", paste0(name, ".rds")))
  stopifnot(inherits(fit, "brmsfit"),
            isTRUE(all.equal(fit$data[, vars], d[, vars], check.attributes = FALSE)))
  fit
}

fit_brm <- function(formula, family, name, ...) {
  file <- file.path("models", paste0(name, ".rds"))
  if (file.exists(file)) return(load_fit(name, all.vars(formula)))
  fit <- brm(formula, family = family, data = d, chains = n_chains,
             cores = n_chains, iter = n_iter, seed = 1, backend = "rstan", ...)
  saveRDS(fit, file)
  fit
}

# Posterior median and central 95% credible interval.
summ2 <- function(v, digits = 2) {
  if (is.null(v)) return(c("---", ""))
  q <- quantile(v, c(0.5, 0.025, 0.975), names = FALSE)
  f <- paste0("%.", digits, "f")
  out <- c(sprintf(f, q[1]), sprintf(paste0("(", f, ", ", f, ")"), q[2], q[3]))
  gsub("-", "$-$", out, fixed = TRUE)
}
summ <- function(v, digits = 2) paste(summ2(v, digits), collapse = " ")
# Two table lines for one quantity: label and medians, then the intervals.
two_lines <- function(label, cells) {
  c(paste0(label, " & ", paste(sapply(cells, `[`, 1), collapse = " & "), " \\\\"),
    paste0(" & ", paste(sapply(cells, `[`, 2), collapse = " & "), " \\\\[3pt]"))
}
summ_csv <- function(v) {
  if (is.null(v)) return(c(NA, NA, NA))
  quantile(v, c(0.5, 0.025, 0.975), names = FALSE)
}

diag_brm <- function(fit) {
  s <- summarise_draws(as_draws_df(fit), "rhat", "ess_bulk", "ess_tail")
  np <- nuts_params(fit)
  c(max(s$rhat, na.rm = TRUE), min(s$ess_bulk, na.rm = TRUE),
    min(s$ess_tail, na.rm = TRUE), sum(np$Value[np$Parameter == "divergent__"]))
}
