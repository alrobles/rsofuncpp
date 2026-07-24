# FluxDataKit P-model calibration benchmark
#
# Loads the FluxDataKit rsofun driver data, extracts observed GPP from the
# `forcing` data frames, and calibrates `kphio` per site using rsofuncpp (C++17).
#
# Usage on the KU HPC cluster:
#   Rscript fluxdatakit_benchmark.R [n_sites] [out_csv]
#
# Defaults:
#   n_sites = all 337 sites in the file
#   out_csv = fluxdatakit_benchmark_results.csv in the same directory

args <- commandArgs(trailingOnly = TRUE)

n_sites_arg <- if (length(args) >= 1) as.integer(args[1]) else NULL
out_csv <- if (length(args) >= 2) args[2] else file.path(dirname(sys.frame(1)$ofile), "fluxdatakit_benchmark_results.csv")
if (is.null(out_csv)) out_csv <- "fluxdatakit_benchmark_results.csv"

# Paths ------------------------------------------------------------------------
fluxdatakit_data <- Sys.getenv("FLUXDATAKIT_DATA", "/home/a474r867/work/fluxdatakit_data/rsofun_driver_data_v3.4.2.rds")
stopifnot(file.exists(fluxdatakit_data))

cat("Loading FluxDataKit data from", fluxdatakit_data, "\n")
drv <- readRDS(fluxdatakit_data)

n_total <- nrow(drv)
n_sites <- if (is.null(n_sites_arg)) n_total else min(n_sites_arg, n_total)
cat("Sites to benchmark:", n_sites, "/", n_total, "\n")

# Fixed parameters (Stocker et al. 2020 ORG setup)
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

# Settings for GenSA calibration of kphio only.  Stop early if the cost does
# not improve for 5 iterations to keep the benchmark tractable across 300+
# sites.
settings <- list(
  method  = "GenSA",
  par     = list(
    kphio = list(lower = 0.01, upper = 0.20, init = 0.05)
  ),
  metric  = rsofuncpp::cost_rmse_pmodel,
  control = list(maxit = 30, nb.stop.improvement = 5)
)

# Prepare results data frame
results <- data.frame(
  sitename        = character(n_sites),
  n_obs           = integer(n_sites),
  run_time_sec    = numeric(n_sites),
  calib_time_sec  = numeric(n_sites),
  kphio           = numeric(n_sites),
  rmse_init       = numeric(n_sites),
  rmse_final      = numeric(n_sites),
  skip            = character(n_sites),
  stringsAsFactors = FALSE
)

# Benchmark loop ---------------------------------------------------------------
for (i in seq_len(n_sites)) {
  sitename <- drv$sitename[i]
  forcing  <- drv$forcing[[i]]

  # Observed GPP is embedded in the forcing data frame in FluxDataKit format
  obs_cols <- c("date", "gpp", "gpp_qc")
  obs <- forcing[, obs_cols, drop = FALSE]
  obs <- obs[!is.na(obs$gpp), , drop = FALSE]

  drivers_i <- drv[i, c("sitename", "params_siml", "site_info", "forcing")]
  obs_i <- data.frame(
    sitename = sitename,
    data     = I(list(obs)),
    stringsAsFactors = FALSE
  )

  n_obs <- nrow(obs)
  results$sitename[i] <- sitename
  results$n_obs[i]    <- n_obs

  # Skip sites without enough observations to avoid NaN cost and GenSA stalls.
  if (n_obs < 30L) {
    results$skip[i] <- "insufficient_obs"
    if (i %% 10 == 0L || i == n_sites) {
      cat(sprintf("[%d/%d] %s: skipped (n_obs=%d)\n", i, n_sites, sitename, n_obs))
    }
    next
  }

  # Time one forward run with default kphio
  t_run <- system.time({
    out <- rsofuncpp::runread_pmodel(
      drivers   = drivers_i,
      par       = c(list(kphio = 0.04998), par_fixed),
      makecheck = TRUE
    )
  })["elapsed"]

  # Initial RMSE at default kphio
  rmse_init <- rsofuncpp::cost_rmse_pmodel(
    par       = numeric(0L),
    par_fixed = c(list(kphio = 0.04998), par_fixed),
    obs       = obs_i,
    drivers   = drivers_i,
    targets   = "gpp"
  )

  # Calibrate kphio
  t_calib <- system.time({
    res <- rsofuncpp::calib_sofun(
      drivers   = drivers_i,
      obs       = obs_i,
      settings  = settings,
      par_fixed = par_fixed,
      targets   = "gpp",
      optim_out = FALSE
    )
  })["elapsed"]

  kphio_cal <- as.numeric(res$par[["kphio"]])

  rmse_final <- rsofuncpp::cost_rmse_pmodel(
    par       = c(kphio = kphio_cal),
    par_fixed = par_fixed,
    obs       = obs_i,
    drivers   = drivers_i,
    targets   = "gpp"
  )

  results$run_time_sec[i]   <- t_run
  results$calib_time_sec[i] <- t_calib
  results$kphio[i]          <- kphio_cal
  results$rmse_init[i]      <- rmse_init
  results$rmse_final[i]     <- rmse_final
  results$skip[i]           <- ""

  if (i %% 10 == 0L || i == n_sites) {
    cat(sprintf("[%d/%d] %s: n_obs=%d run=%.3fs calib=%.3fs kphio=%.5f rmse %.3f -> %.3f\n",
                i, n_sites, sitename, n_obs, t_run, t_calib, kphio_cal, rmse_init, rmse_final))
  }
}

# Write results
cat("Writing results to", out_csv, "\n")
write.csv(results, out_csv, row.names = FALSE)
cat("Done.\n")
