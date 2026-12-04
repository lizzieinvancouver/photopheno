rm(list = ls())
wd <- '/home/victor/projects/photopheno/analyses/ospree'
library(rstan)
options(mc.cores = parallel::detectCores())
rstan_options(auto_write = TRUE)
set.seed(1789)

# Mike's tools
setwd(wd)
util <- new.env()
source('mcmc_analysis_tools_rstan.R', local=util)
source('mcmc_visualization_tools.R', local=util)


# 1. Simulate a chamber experiment under model (c)  [see https://github.com/lizzieinvancouver/photopheno/issues/1#]

# Design (2 x 3)
# thermoperiod 12h/12 h at 25/20 C  or  20/15 C
# photoperiod  16h/8h, 12h/12h, or 8h/16h (light/dark)

# According to the generative model (c)
# with accumulated light effect that follows a power law
# The event is recorded on a daily basis (even though the model happens on a hourly scale)

# True parameters used for simulations
Fstar <- 600 # forcing requirement (degree-days) at Lbaseline
sd_logFstar <- 0.10 # variation in log(Fstar) across individuals
gamma <- 0.5 # power-law exponent for accumulated light

# Simulation settings
Lbaseline <- 120 # reference accumulated light (hours)
n_per_treatement <- 10
max_days  <- 60

# Experimental design
design <- expand.grid(temperatures = c("25/20", "20/15"), light_period = c(16, 12, 8), stringsAsFactors = FALSE)
design$Twarm <- ifelse(design$temperatures == "25/20", 25, 20)
design$Tcool <- ifelse(design$temperatures == "25/20", 20, 15)
design$Lwarm <- 12
design$Lcool <- 24 - design$Lwarm
design$Llight <- design$light_period
design$Ldark <- 24 - design$Llight

design$DH <- design$Lwarm * design$Twarm + design$Lcool * design$Tcool # daily degree-hours

# Simulate observations
d <- 1:max_days
sim_data <- data.frame()
for (i in 1:nrow(design)) {
  for (j in 1:n_per_treatement) {
    
    Fi <- Fstar * exp(rnorm(1, 0, sd_logFstar)) # individual requirement
    daily_forcing <- d * design$DH[i] # degree-hours accumulated since the beginning
    
    Lacc <- d * design$Llight[i] # light hours since the beginning
    daily_Fi <- 24 * Fi * (Lbaseline / Lacc)^gamma # requirement modified by acc. light
    
    day_event <- which(daily_forcing >= daily_Fi)[1] # 1st day the requirement is reached
    sim_data <- rbind(sim_data, data.frame(design[i, ], day_event = day_event))
  }
}

# Quick check
# m_log <- lm(log(day_event) ~ log(DH) + log(Llight), data = sim_data)
# summary(m_log)
# Does not sum to -1, but hourly/daily bias maybe? ... let's ignore the frequentist stuff

# 2. Now we fit a Stan model!
N <- n_per_treatement * nrow(design)
stan_data <- list(N = N, day_event = sim_data$day_event, DH = sim_data$DH, Llight = sim_data$Llight, Lbaseline = Lbaseline)

# 2.1. Posterior quantification
genmodel_c <- stan_model(file.path(wd, 'stan', 'genmodel_c_acclight.stan'))
fit <- sampling(genmodel_c, stan_data, seed = 1789)

diagnostics <- util$extract_hmc_diagnostics(fit)
util$check_all_hmc_diagnostics(diagnostics)
samples <- util$extract_expectand_vals(fit)
base_samples <- util$filter_expectands(samples, c('alpha', 'beta_T', 'beta_P', 'sigma'))
util$check_all_expectand_diagnostics(base_samples)

# 2.2. Retrodictive checks
# ...

# 2.3. Posterior inferences
util$plot_expectand_pushforward(base_samples[['alpha']], 20)
util$plot_expectand_pushforward(base_samples[['beta_T']]+base_samples[['beta_P']], 20, bquote(beta[T]+beta[P]))
abline(v = -1, lty = 2, col = util$c_light_teal, lwd = 2)
text(x = -1.012, y = 3, labels = 'In theory', srt = 90, col = util$c_mid_teal)
