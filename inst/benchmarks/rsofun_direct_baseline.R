# Direct Fortran baseline for FluxDataKit P-model kphio calibration
#
# Loads rsofun's compiled Fortran .so (rsofun.so) and calls pmodel_f_C via
# .Call(), bypassing the broken tidyverse wrappers in rsofun >= current.
# Calibrates kphio per site with GenSA and writes a CSV that can be compared
# with fluxdatakit_benchmark_results.csv (rsofuncpp C++17).

args <- commandArgs(trailingOnly = TRUE)
n_sites_arg <- if (length(args) >= 1) as.integer(args[1]) else NULL
out_csv <- if (length(args) >= 2) args[2] else "rsofun_direct_baseline_results.csv"

stopifnot(requireNamespace("GenSA", quietly = TRUE))

# Load the rsofun Fortran shared object.
# The package does not need to load cleanly; we only need the compiled .so.
rsofun_so <- Sys.getenv("RSOFUN_SO", "")
if (nchar(rsofun_so) == 0) {
  if (requireNamespace("rsofun", quietly = TRUE)) {
    rsofun_so <- system.file("libs/rsofun.so", package = "rsofun")
  }
}
stopifnot(file.exists(rsofun_so))
dyn.load(rsofun_so)

fluxdatakit_data <- Sys.getenv("FLUXDATAKIT_DATA", "/home/ubuntu/work/fluxdatakit_data/rsofun_driver_data_v3.4.2.rds")
stopifnot(file.exists(fluxdatakit_data))

cat("Loading FluxDataKit data from", fluxdatakit_data, "\n")
drv <- readRDS(fluxdatakit_data)

n_total <- nrow(drv)
n_sites <- if (is.null(n_sites_arg)) n_total else min(n_sites_arg, n_total)
cat("Sites to benchmark:", n_sites, "/", n_total, "\n")

par_fixed <- c(
  kphio              = NA, # optimized
  kphio_par_a        = 0.0,
  kphio_par_b        = 1.0,
  soilm_thetastar    = 0.6 * 240,
  soilm_betao        = 0.0,
  beta_unitcostratio = 146.0,
  rd_to_vcmax        = 0.014,
  tau_acclim         = 14.0,
  kc_jmax            = 0.41
)

# Precompute per-site forcing matrices and metadata
site_meta <- vector("list", n_sites)
for (i in seq_len(n_sites)) {
  sitename    <- drv$sitename[i]
  params_siml <- drv$params_siml[[i]]
  site_info   <- drv$site_info[[i]]
  forcing     <- drv$forcing[[i]]

  firstyear <- as.numeric(format(forcing$date[1], "%Y"))
  nyeartrend <- as.integer(nrow(forcing) / 365)
  secs_per_tstep <- as.integer(abs(difftime(forcing$date[1], forcing$date[2], units = "secs")))

  # tc_home = mean of yearly warmest-month mean of daily tmax
  month <- as.numeric(format(forcing$date, "%m"))
  year  <- as.numeric(format(forcing$date, "%Y"))
  tmax  <- forcing$tmax
  monthly <- aggregate(tmax ~ year + month, FUN = mean, na.rm = TRUE)
  yearly  <- aggregate(tmax ~ year, data = monthly, FUN = max)
  tc_home <- mean(yearly$tmax, na.rm = TRUE)
  if (is.na(tc_home) || length(tc_home) == 0) tc_home <- 25.0

  # fsun and d13c_atm required by Fortran
  forcing$fsun <- (100 - forcing$ccov) / 100
  forcing$d13c_atm <- -8.4
  forcing_features <- c("temp", "rain", "vpd", "ppfd", "netrad", "fsun",
                        "snow", "co2", "fapar", "patm", "tmin", "tmax", "d13c_atm")
  forcing_mat <- as.matrix(forcing[, forcing_features])

  in_ppfd <- !any(is.na(forcing$ppfd))
  in_netrad <- FALSE

  obs <- forcing[, c("date", "gpp", "gpp_qc"), drop = FALSE]
  obs <- obs[!is.na(obs$gpp), , drop = FALSE]

  site_meta[[i]] <- list(
    sitename     = sitename,
    n_obs        = nrow(obs),
    obs          = obs,
    params_siml  = params_siml,
    site_info    = site_info,
    forcing_mat  = forcing_mat,
    firstyear    = firstyear,
    nyeartrend   = nyeartrend,
    secs_per_tstep = secs_per_tstep,
    tc_home      = tc_home,
    in_ppfd      = in_ppfd,
    in_netrad    = in_netrad
  )
}

# Fortran P-model call
run_pmodel_fortran <- function(kphio, meta) {
  par_vec <- par_fixed
  par_vec[1] <- kphio

  out <- .Call(
    "pmodel_f_C",
    as.integer(meta$secs_per_tstep),
    as.logical(meta$in_ppfd),
    as.logical(meta$in_netrad),
    as.logical(meta$params_siml$spinup),
    as.integer(meta$params_siml$spinupyears),
    as.integer(meta$params_siml$recycle),
    as.integer(meta$firstyear),
    as.integer(meta$nyeartrend),
    as.integer(meta$params_siml$outdt),
    as.logical(meta$params_siml$ltre),
    as.logical(meta$params_siml$ltne),
    as.logical(meta$params_siml$ltrd),
    as.logical(meta$params_siml$ltnd),
    as.logical(meta$params_siml$lgr3),
    as.logical(meta$params_siml$lgn3),
    as.logical(meta$params_siml$lgr4),
    as.numeric(meta$site_info$lon),
    as.numeric(meta$site_info$lat),
    as.numeric(meta$site_info$elv),
    as.numeric(meta$site_info$whc),
    as.numeric(meta$tc_home),
    as.integer(nrow(meta$forcing_mat)),
    as.numeric(par_vec),
    meta$forcing_mat
  )

  # output matrix has 21 columns; gpp is column 2 (see rsofun R code)
  # The model assumes 365-day years, so generate a no-leap date sequence.
  start <- as.Date(paste0(meta$firstyear, "-01-01"))
  end   <- as.Date(paste0(meta$firstyear + meta$nyeartrend - 1L, "-12-31"))
  date  <- seq.Date(start, end, by = "day")
  date  <- date[format(date, "%m-%d") != "02-29"]
  if (length(date) != nrow(out)) {
    # fallback for safety: just take the first nrow(out) no-leap dates
    date <- utils::head(date, nrow(out))
  }
  data.frame(date = date, gpp = out[, 2], stringsAsFactors = FALSE)
}

# RMSE cost for one site
rmse_cost <- function(kphio, meta) {
  if (meta$n_obs < 1) return(NA_real_)
  out <- run_pmodel_fortran(kphio, meta)
  merged <- merge(out, meta$obs[, c("date", "gpp")], by = "date", all = FALSE)
  if (nrow(merged) == 0) return(NA_real_)
  sqrt(mean((merged$gpp.x - merged$gpp.y)^2, na.rm = TRUE))
}

results <- data.frame(
  sitename       = character(n_sites),
  n_obs          = integer(n_sites),
  run_time_sec   = numeric(n_sites),
  calib_time_sec = numeric(n_sites),
  kphio          = numeric(n_sites),
  rmse_init      = numeric(n_sites),
  rmse_final     = numeric(n_sites),
  skip           = character(n_sites),
  stringsAsFactors = FALSE
)

for (i in seq_len(n_sites)) {
  meta <- site_meta[[i]]
  results$sitename[i] <- meta$sitename
  results$n_obs[i]    <- meta$n_obs

  if (meta$n_obs < 30L) {
    results$skip[i] <- "insufficient_obs"
    if (i %% 10 == 0L || i == n_sites) {
      cat(sprintf("[%d/%d] %s: skipped (n_obs=%d)\n", i, n_sites, meta$sitename, meta$n_obs))
    }
    next
  }

  t_run <- system.time({
    out_default <- run_pmodel_fortran(0.04998, meta)
  })["elapsed"]

  rmse_init <- rmse_cost(0.04998, meta)

  t_calib <- system.time({
    gensa_out <- GenSA::GenSA(
      par     = 0.05,
      fn      = function(x) rmse_cost(x, meta),
      lower   = 0.01,
      upper   = 0.20,
      control = list(maxit = 30, nb.stop.improvement = 5)
    )
  })["elapsed"]

  kphio_cal <- as.numeric(gensa_out$par)
  rmse_final <- rmse_cost(kphio_cal, meta)

  results$run_time_sec[i]   <- t_run
  results$calib_time_sec[i] <- t_calib
  results$kphio[i]          <- kphio_cal
  results$rmse_init[i]      <- rmse_init
  results$rmse_final[i]     <- rmse_final
  results$skip[i]           <- ""

  if (i %% 10 == 0L || i == n_sites) {
    cat(sprintf("[%d/%d] %s: n_obs=%d run=%.3fs calib=%.3fs kphio=%.5f rmse %.3f -> %.3f\n",
                i, n_sites, meta$sitename, meta$n_obs, t_run, t_calib, kphio_cal, rmse_init, rmse_final))
  }
}

cat("Writing results to", out_csv, "\n")
write.csv(results, out_csv, row.names = FALSE)
cat("Done.\n")
