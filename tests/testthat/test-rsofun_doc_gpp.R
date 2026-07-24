# Test rsofuncpp against the rsofun_doc daily GPP calibration data.
#
# The rsofun_doc data (https://github.com/geco-bern/rsofun_doc,
# Zenodo 17495564) are not bundled with the package.  Set the environment
# variable RSOFUN_DOC_DIR to the directory containing `data/` to run these
# tests, otherwise they are skipped.

test_that("rsofun_doc daily GPP data can be loaded and run with rsofuncpp", {
  rsofun_doc_dir <- Sys.getenv("RSOFUN_DOC_DIR", unset = "")
  if (nchar(rsofun_doc_dir) == 0L) {
    rsofun_doc_dir <- normalizePath(file.path("..", "..", "..", "rsofun_doc"), mustWork = FALSE)
  }
  drivers_file <- file.path(rsofun_doc_dir, "data", "01_bigD13C-vj-gpp_calibsofun_drivers.rds")
  obs_file     <- file.path(rsofun_doc_dir, "data", "01_bigD13C-vj-gpp_calibsofun_obs.rds")

  skip_if_not(
    file.exists(drivers_file) && file.exists(obs_file),
    "rsofun_doc data not available; set RSOFUN_DOC_DIR to enable this test"
  )

  drivers <- readRDS(drivers_file)
  obs     <- readRDS(obs_file)

  daily_idx <- which(drivers$run_model == "daily")
  skip_if(length(daily_idx) == 0L, "no daily GPP sites in rsofun_doc data")

  drivers_gpp <- drivers[daily_idx, ]
  obs_gpp     <- obs[daily_idx, ]

  par_fixed <- list(
    kphio              = 0.04998,
    kphio_par_a        = 0.0,
    kphio_par_b        = 1.0,
    soilm_thetastar    = 0.6 * 240,
    soilm_betao        = 0.0,
    beta_unitcostratio = 146.0,
    rd_to_vcmax        = 0.014,
    tau_acclim         = 14.0,
    kc_jmax            = 0.41
  )
  params_modl <- par_fixed

  out <- runread_pmodel(
    drivers   = drivers_gpp,
    par       = params_modl,
    makecheck = TRUE,
    parallel  = FALSE
  )

  expect_s3_class(out, "data.frame")
  expect_equal(nrow(out), length(daily_idx))
  expect_true("data" %in% names(out))
  expect_true(is.list(out$data))
  expect_equal(length(out$data), length(daily_idx))
  expect_true(all(vapply(out$data, is.data.frame, logical(1L))))

  # At least the first site produced output rows.
  expect_gt(nrow(out$data[[1L]]), 0L)
  expect_true("gpp" %in% names(out$data[[1L]]))

  # Cost function is finite for all daily sites.
  rmse <- cost_rmse_pmodel(
    par       = numeric(0L),
    par_fixed = par_fixed,
    obs       = obs_gpp,
    drivers   = drivers_gpp,
    targets   = "gpp"
  )
  expect_true(is.finite(rmse))
  expect_gt(rmse, 0.0)

  # Manual RMSE for the first site should match the function output for that site.
  rmse_1 <- cost_rmse_pmodel(
    par       = numeric(0L),
    par_fixed = par_fixed,
    obs       = obs_gpp[1L, ],
    drivers   = drivers_gpp[1L, ],
    targets   = "gpp"
  )
  mod_df  <- out$data[[1L]][, c("date", "gpp")]
  obs_df  <- obs_gpp$data[[1L]][, c("date", "gpp")]
  merged  <- merge(mod_df, obs_df, by = "date", suffixes = c("_mod", "_obs"))
  manual  <- sqrt(mean((merged$gpp_mod - merged$gpp_obs)^2, na.rm = TRUE))
  expect_equal(rmse_1, manual, tolerance = 0.01)
})

test_that("calib_sofun improves kphio on a subset of rsofun_doc GPP sites", {
  rsofun_doc_dir <- Sys.getenv("RSOFUN_DOC_DIR", unset = "")
  if (nchar(rsofun_doc_dir) == 0L) {
    rsofun_doc_dir <- normalizePath(file.path("..", "..", "..", "rsofun_doc"), mustWork = FALSE)
  }
  drivers_file <- file.path(rsofun_doc_dir, "data", "01_bigD13C-vj-gpp_calibsofun_drivers.rds")
  obs_file     <- file.path(rsofun_doc_dir, "data", "01_bigD13C-vj-gpp_calibsofun_obs.rds")

  skip_if_not(
    file.exists(drivers_file) && file.exists(obs_file),
    "rsofun_doc data not available; set RSOFUN_DOC_DIR to enable this test"
  )

  drivers <- readRDS(drivers_file)
  obs     <- readRDS(obs_file)

  daily_idx <- which(drivers$run_model == "daily")
  skip_if(length(daily_idx) < 5L, "fewer than 5 daily GPP sites in rsofun_doc data")

  sub <- daily_idx[1:5]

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

  par_fixed_default <- c(list(kphio = 0.04998), par_fixed)

  cost_init <- cost_rmse_pmodel(
    par       = numeric(0L),
    par_fixed = par_fixed_default,
    obs       = obs[sub, ],
    drivers   = drivers[sub, ],
    targets   = "gpp"
  )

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

  expect_true(is.list(calib))
  expect_true("kphio" %in% names(calib$par))
  expect_true(is.finite(calib$par[["kphio"]]))
  expect_gt(calib$par[["kphio"]], settings$par$kphio$lower)
  expect_lt(calib$par[["kphio"]], settings$par$kphio$upper)

  cost_final <- cost_rmse_pmodel(
    par       = c(kphio = calib$par[["kphio"]]),
    par_fixed = par_fixed,
    obs       = obs[sub, ],
    drivers   = drivers[sub, ],
    targets   = "gpp"
  )

  expect_lt(cost_final, cost_init)
})
