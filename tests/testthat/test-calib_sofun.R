test_that("calib_sofun with GenSA calibrates kphio within bounds", {
  skip_if_not_installed("GenSA")

  params_fix <- list(
    kphio_par_a        = 0,
    kphio_par_b        = 1,
    soilm_thetastar    = 144,
    soilm_betao        = 0,
    beta_unitcostratio = 146,
    rd_to_vcmax        = 0.014,
    tau_acclim         = 30,
    kc_jmax            = 0.41
  )

  settings <- list(
    method = "GenSA",
    par = list(
      kphio = list(lower = 0.04, upper = 0.09, init = 0.05)
    ),
    metric = cost_rmse_pmodel,
    control = list(max.call = 50, verbose = FALSE)
  )

  out <- calib_sofun(
    drivers   = p_model_drivers,
    obs       = p_model_validation,
    settings  = settings,
    par_fixed = params_fix,
    targets   = "gpp"
  )

  expect_true(is.list(out))
  expect_true(is.numeric(out$par))
  expect_gte(out$par[["kphio"]], 0.04)
  expect_lte(out$par[["kphio"]], 0.09)
  expect_true(is.finite(out$mod$value))
})

test_that("calib_sofun returns an informative error for missing settings", {
  expect_error(calib_sofun(drivers = p_model_drivers, obs = p_model_validation))
})

test_that("calib_sofun errors on unknown method", {
  expect_error(
    calib_sofun(
      drivers = p_model_drivers,
      obs = p_model_validation,
      settings = list(method = "unknown", par = list(), metric = identity)
    )
  )
})

test_that("calib_sofun with GenSA calibrates BiomeE mortality/allometry parameters", {
  skip_if_not_installed("GenSA")

  # Use a short spin-up to keep the test fast.
  drivers <- biomee_p_model_drivers
  drivers$params_siml[[1]]$spinupyears <- 50L

  settings <- list(
    method = "GenSA",
    metric = cost_rmse_biomee,
    control = list(max.call = 5, verbose = FALSE),
    par = list(
      phiRL     = list(lower = 0.5, upper = 5.0, init = 3.5),
      LAI_light = list(lower = 2.0, upper = 8.0, init = 3.5),
      tf_base   = list(lower = 0.5, upper = 1.5, init = 1.0),
      par_mort  = list(lower = 0.005, upper = 4.0, init = 0.5)
    )
  )

  out <- calib_sofun(
    drivers  = drivers,
    obs      = biomee_validation,
    settings = settings
  )

  expect_true(is.list(out))
  expect_true(is.numeric(out$par))
  expect_named(out$par, c("phiRL", "LAI_light", "tf_base", "par_mort"))
  expect_true(all(out$par >= sapply(settings$par, `[[`, "lower")))
  expect_true(all(out$par <= sapply(settings$par, `[[`, "upper")))
  expect_true(is.finite(out$mod$value))
})
