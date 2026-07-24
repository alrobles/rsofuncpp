// Stan calibration model for the rsofuncpp P-model
//
// This is a skeleton.  The log-likelihood function `pmodel_log_lik` must be
// provided through the `user_header` argument of cmdstanr::cmdstan_model() or
// rstan::stan_model().  The C++ implementation lives in src/pmodel_stan.hpp.
//
// See inst/stan/README.md for the full design.

functions {
  // External C++ function: log-likelihood of the P-model observations.
  // par      : vector of model parameters (see order below).
  // forcing  : daily forcing matrix (temp, rain, vpd, ppfd, netrad, fsun,
  //            snow, co2, fapar, patm, tmin, tmax, d13c_atm).
  // obs      : observed daily target values (e.g. GPP).
  // obs_err  : corresponding observation error standard deviations.
  real pmodel_log_lik(vector par, matrix forcing, vector obs, vector obs_err);
}

data {
  int<lower=1> n_days;
  int<lower=1> n_forcing;  // expected to be 13 for the P-model
  matrix[n_days, n_forcing] forcing;
  vector[n_days] obs;
  vector<lower=0>[n_days] obs_err;
}

parameters {
  real<lower=0.01, upper=0.15> kphio;
  real<lower=-0.5, upper=0.5> kphio_par_a;
  real<lower=0.0, upper=5.0> kphio_par_b;
  real<lower=50, upper=500> soilm_thetastar;
  real<lower=0, upper=1> soilm_betao;
  real<lower=50, upper=300> beta_unitcostratio;
  real<lower=0.001, upper=0.1> rd_to_vcmax;
  real<lower=1, upper=100> tau_acclim;
  real<lower=0.1, upper=1.0> kc_jmax;
}

transformed parameters {
  vector[9] par_vec;
  par_vec[1] = kphio;
  par_vec[2] = kphio_par_a;
  par_vec[3] = kphio_par_b;
  par_vec[4] = soilm_thetastar;
  par_vec[5] = soilm_betao;
  par_vec[6] = beta_unitcostratio;
  par_vec[7] = rd_to_vcmax;
  par_vec[8] = tau_acclim;
  par_vec[9] = kc_jmax;
}

model {
  // Uniform priors are implicit in the parameter bounds.
  target += pmodel_log_lik(par_vec, forcing, obs, obs_err);
}
