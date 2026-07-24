# Stan calibration for the P-model

This directory contains a design for a Bayesian calibration back end for
`rsofuncpp::calib_sofun()` using Stan (`cmdstanr` or `rstan`).  The Fortran-era
`BayesianTools` workflow in `rsofun` is kept as an optional legacy path, but
Stan is the intended modernization because it lets us reuse the C++17 P-model
kernel for log-likelihood evaluation.

## Design goal

Replace the current two-step process — `cost_likelihood_pmodel()` evaluated in R
for every MCMC proposal — with a single compiled Stan model in which the
log-likelihood is computed by the same C++17 code used by
`run_pmodel_cpp_bysite()`.  This gives:

* **Reuse**: one P-model implementation in C++ serves both optimization and
  posterior sampling.
* **Performance**: gradients are obtained through Stan's autodiff for the
  hyper-parameters (`kphio`, etc.); the daily P-model loop is evaluated by the
  fast C++17 kernel.
* **Diagnostics**: built-in Stan convergence diagnostics, R-hat, effective
  sample size, etc.

## Architecture

```text
inst/stan/pmodel_calibration.stan
     |
     |  declares an external C++ function
     v
src/pmodel_stan.hpp   (to be written)
     |
     |  implements pmodel_log_lik() by calling
     v
src/pmodel.hpp / src/pmodel_bysite.cpp   (existing C++17 core)
```

### C++ bridge

Stan can call user-provided C++ functions through the `user_header` mechanism
(`cmdstanr::cmdstan_model(user_header = ...)` or `rstan::stan_model(
allow_undefined = TRUE, ...)`).  The bridge function must:

1. Accept a `std::vector<double>` or `Eigen::VectorXd` of parameters.
2. Rebuild the forcing matrix from `data` block arrays.
3. Call the existing `run_pmodel_bysite` C++ routine with a one-day or
   multi-year forcing vector.
4. Match predicted daily GPP (or other targets) to observations and compute
   the Gaussian log-likelihood with `err_<target>`.

Because the P-model time-series has stateful memory (`vcmax25` acclimation,
water-balance), the bridge should either:

* run the full time series for each log-likelihood evaluation (state is reset
  at the beginning of each Stan leap-frog step, which is correct for iid
  likelihoods), or
* expose a pre-spinup followed by transient-run entry point from
  `src/pmodel_bysite.cpp`.

### Stan model sketch

```stan
functions {
  // Provided by src/pmodel_stan.hpp through user_header
  real pmodel_log_lik(vector par, matrix forcing, vector obs, vector obs_err);
}

data {
  int<lower=1> n_days;
  int<lower=1> n_forcing;               // number of forcing columns
  matrix[n_days, n_forcing] forcing;
  vector[n_days] obs_gpp;
  vector<lower=0>[n_days] obs_gpp_err;
}

parameters {
  real<lower=0.01, upper=0.15> kphio;
  real<lower=0.0,  upper=0.5>  kphio_par_a;
  real<lower=0.0,  upper=5.0>  kphio_par_b;
  real<lower=50,  upper=500>   soilm_thetastar;
  real<lower=0,   upper=1>     soilm_betao;
  real<lower=50,  upper=300>   beta_unitcostratio;
  real<lower=0.001, upper=0.1> rd_to_vcmax;
  real<lower=1,   upper=100>   tau_acclim;
  real<lower=0.1, upper=1.0>   kc_jmax;
}

transformed parameters {
  vector[9] par_vec = [kphio, kphio_par_a, kphio_par_b,
                       soilm_thetastar, soilm_betao,
                       beta_unitcostratio, rd_to_vcmax,
                       tau_acclim, kc_jmax]';
}

model {
  // Priors (same uniform bounds as the current GenSA workflow)
  // Likelihood
  target += pmodel_log_lik(par_vec, forcing, obs_gpp, obs_gpp_err);
}
```

## R interface

Add `method = "stan"` to `calib_sofun()`:

```r
calib_sofun(
  drivers = p_model_drivers,
  obs     = p_model_validation,
  settings = list(
    method  = "stan",
    par     = list(kphio = list(lower = 0.01, upper = 0.15, init = 0.05)),
    metric  = cost_likelihood_pmodel,
    control = list(iter_warmup = 500, iter_sampling = 500)
  ),
  par_fixed = list(...),
  targets = "gpp"
)
```

Implementation steps:

1. Write `src/pmodel_stan.hpp` exposing `pmodel_log_lik()`.
2. Add `inst/stan/pmodel_calibration.stan`.
3. In `R/calib_sofun.R`, branch on `method == "stan"` and use
   `cmdstanr::cmdstan_model(..., user_header = ...)`.
4. Run `test-calib_stan.R` comparing the posterior mean to the GenSA optimum.
5. Add `rstan`/`cmdstanr` to `Suggests` once the feature is tested.

## Notes

* `cmdstanr` is not declared as a dependency yet because the bridge code is not
  implemented.
* The bundled `p_model_drivers` / `p_model_validation` data sets are the
  intended test case.
