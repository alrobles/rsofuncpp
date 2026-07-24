# Example: Calibrate rsofuncpp P-model to rsofun_doc daily GPP data
#
# This script uses the data from the rsofun documentation repository:
#   https://github.com/geco-bern/rsofun_doc
#   https://zenodo.org/records/17495564
#
# Set RSOFUN_DOC_DIR to the directory containing the rsofun_doc `data/`
# folder. By default it points to a sibling of the rsofuncpp repository.

rsofun_doc_dir <- Sys.getenv("RSOFUN_DOC_DIR", default = "../../rsofun_doc")

drivers_file <- file.path(rsofun_doc_dir, "data", "01_bigD13C-vj-gpp_calibsofun_drivers.rds")
obs_file     <- file.path(rsofun_doc_dir, "data", "01_bigD13C-vj-gpp_calibsofun_obs.rds")

if (!file.exists(drivers_file) || !file.exists(obs_file)) {
  stop("rsofun_doc data files not found. Please clone https://github.com/geco-bern/rsofun_doc and set RSOFUN_DOC_DIR.")
}

library(rsofuncpp)

drivers <- readRDS(drivers_file)
obs     <- readRDS(obs_file)

# The rsofun_doc drivers contain both daily time-series (GPP) and one-step
# (trait) simulations. rsofuncpp currently supports the daily P-model
# simulation, so we subset to run_model == "daily" for a GPP-only test.
daily_idx <- which(drivers$run_model == "daily")
drivers_gpp <- drivers[daily_idx, ]
obs_gpp     <- obs[daily_idx, ]

# Default model parameters (scenario 222 in rsofun_doc)
par_fixed <- list(
  kphio_par_a        = 0.0,
  kphio_par_b        = 1.0,
  soilm_thetastar    = 0.6 * 240,
  soilm_betao        = 0.0,
  beta_unitcostratio = 146.0,
  rd_to_vcmax        = 0.014,
  tau_acclim         = 14.0,
  kc_jmax            = 0.41
)

# Run the model for the full set of daily sites.
out <- runread_pmodel(
  drivers   = drivers_gpp,
  par       = c(list(kphio = 0.04998), par_fixed),
  makecheck = TRUE
)

# Compute RMSE against observed GPP.
rmse <- cost_rmse_pmodel(
  par        = numeric(0L),
  par_fixed  = par_fixed,
  obs        = obs_gpp,
  drivers    = drivers_gpp,
  targets    = "gpp"
)
cat("Default RMSE (all daily sites):", rmse, "\n")

# Calibrate kphio on the first five sites with GenSA.
sub <- daily_idx[1:5]
settings <- list(
  method  = "GenSA",
  par     = list(kphio = list(lower = 0.02, upper = 0.15, init = 0.05)),
  metric  = cost_rmse_pmodel,
  control = list(maxit = 20)
)

calib <- calib_sofun(
  drivers   = drivers[sub, ],
  obs       = obs[sub, ],
  settings  = settings,
  par_fixed = par_fixed,
  targets   = "gpp",
  optim_out = FALSE
)

cat("Calibrated kphio:", calib$par[["kphio"]], "\n")
