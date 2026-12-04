// Generative model (c): photoperiod modifies the forcing requirement
// Here: through a power law function of accumulated light
// see also: https://github.com/lizzieinvancouver/photopheno/issues/1#

data {
  int<lower=1> N; // total number of observations
  vector<lower=0>[N] day_event; // day when event is happenign (recorded since d0=0)
  vector<lower=0>[N] DH; // daily degree-hours
  vector<lower=0>[N] Llight; // light hours per day
  real<lower=0> Lbaseline; // reference accumulated light (hours)
}

parameters {
  
  // see the GitHub issue for the definition of those parameters
  real alpha;
  real beta_T;
  real beta_P;
  
  real<lower=0> sigma; 
  // Note: sigma here is not only due to variation in F* across plants (sd_logFstar in the simulation script)
  // But also to the fact that we do daily recording while the event happen on finer timescale
  // It would be possible to build the mode lwith censoring, but that would be a 'Victor's special roundabout'
  // to avoid taking a more direct route, it would take some time and Lizzie would like me
}

model {
  
  // priors
  alpha ~ normal(5, 5);
  beta_T ~ normal(0, 1);
  beta_P ~ normal(0, 1);
  sigma ~ normal(0,1);

  log(day_event) ~ normal(alpha + beta_T * log(DH) + beta_P * log(Llight), sigma);
}

generated quantities {

  real gamma = beta_P/beta_T;
  real Fstar = exp((1 + gamma) * alpha) / (24 * pow(Lbaseline, gamma));
  
  array[N] real log_day_pred = normal_rng(alpha + beta_T * log(DH) + beta_P * log(Llight), sigma);
  array[N] real day_pred = exp(log_day_pred);
  
}
