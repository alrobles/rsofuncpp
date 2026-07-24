test_that("cost_rmse_pmodel returns finite RMSE for GPP target", {
  params_modl <- list(
    kphio              = 0.05,
    kphio_par_a        = 0.0,
    kphio_par_b        = 1.0,
    soilm_thetastar    = 144,
    soilm_betao        = 0.0,
    beta_unitcostratio = 146.0,
    rd_to_vcmax        = 0.014,
    tau_acclim         = 30.0,
    kc_jmax            = 0.41
  )

  rmse <- cost_rmse_pmodel(
    par     = params_modl,
    obs     = rsofuncpp::p_model_validation,
    drivers = rsofuncpp::p_model_drivers,
    targets = "gpp"
  )

  expect_true(is.finite(rmse))
  expect_gt(rmse, 0.0)
})

test_that("cost_likelihood_pmodel returns finite log-likelihood for GPP", {
  params_modl <- list(
    kphio              = 0.05,
    kphio_par_a        = 0.0,
    kphio_par_b        = 1.0,
    soilm_thetastar    = 144,
    soilm_betao        = 0.0,
    beta_unitcostratio = 146.0,
    rd_to_vcmax        = 0.014,
    tau_acclim         = 30.0,
    kc_jmax            = 0.41
  )

  par <- c(params_modl, err_gpp = 2.0)

  ll <- cost_likelihood_pmodel(
    par     = par,
    obs     = rsofuncpp::p_model_validation,
    drivers = rsofuncpp::p_model_drivers,
    targets = "gpp"
  )

  expect_true(is.finite(ll))
})

test_that("cost_rmse_pmodel matches hand-computed RMSE", {
  params_modl <- list(
    kphio              = 0.05,
    kphio_par_a        = 0.0,
    kphio_par_b        = 1.0,
    soilm_thetastar    = 144,
    soilm_betao        = 0.0,
    beta_unitcostratio = 146.0,
    rd_to_vcmax        = 0.014,
    tau_acclim         = 30.0,
    kc_jmax            = 0.41
  )

  out <- runread_pmodel(
    drivers = rsofuncpp::p_model_drivers,
    par     = params_modl,
    makecheck = FALSE
  )

  mod_df <- out$data[[1]]
  obs_df <- rsofuncpp::p_model_validation$data[[1]]
  merged <- merge(
    mod_df[, c("date", "gpp")],
    obs_df[, c("date", "gpp")],
    by = "date",
    suffixes = c("_mod", "_obs")
  )
  expected <- sqrt(mean((merged$gpp_mod - merged$gpp_obs)^2, na.rm = TRUE))

  rmse <- cost_rmse_pmodel(
    par     = params_modl,
    obs     = rsofuncpp::p_model_validation,
    drivers = rsofuncpp::p_model_drivers,
    targets = "gpp"
  )

  expect_equal(rmse, expected, tolerance = 1e-10)
})
