test_that("cost_rmse_biomee matches manual calculation for default targets", {
  skip_if_not_installed("rsofun")

  drivers <- biomee_p_model_drivers
  drivers$params_siml[[1]]$spinupyears <- 50L
  drivers$params_siml[[1]]$nyeartrend   <- 1L

  par <- c(phiRL = 3.5, LAI_light = 3.5, tf_base = 1, par_mort = 1)

  cost <- cost_rmse_biomee(
    par     = par,
    obs     = biomee_validation,
    drivers = drivers
  )

  expect_type(cost, "double")
  expect_length(cost, 1L)
  expect_true(is.finite(cost))

  # Manual check against runread_biomee output.
  out  <- runread_biomee(drivers)
  tile <- out$data[[1]]$output_annual_tile
  n    <- min(500L, nrow(tile))
  tail <- tile[(nrow(tile) - n + 1L):nrow(tile), , drop = FALSE]

  pred <- c(
    GPP     = mean(tail$GPP,       na.rm = TRUE),
    LAI     = unname(stats::quantile(tail$LAI, probs = 0.95, na.rm = TRUE)),
    Density = mean(tail$Density12, na.rm = TRUE),
    Biomass = mean(tail$plantC,    na.rm = TRUE)
  )

  obs <- biomee_validation$data[[1]]
  obs_vals <- stats::setNames(as.numeric(obs$targets_obs), as.character(obs$variables))
  rel <- (pred[obs$variables] - obs_vals[obs$variables]) / obs_vals[obs$variables]

  expected <- mean(rel^2, na.rm = TRUE)
  expect_equal(cost, expected, tolerance = 1e-10)
})

test_that("cost_rmse_biomee is close to the Fortran reference cost", {
  skip_if_not_installed("rsofun")

  drivers <- biomee_p_model_drivers
  drivers$params_siml[[1]]$spinupyears <- 50L
  drivers$params_siml[[1]]$nyeartrend   <- 1L

  par <- c(3.5, 3.5, 1, 1)

  cpp_cost <- cost_rmse_biomee(par, biomee_validation, drivers)

  # Reference cost from the pure-R Fortran-backed run, using the same formula.
  out_r  <- runread_biomee_r(drivers)
  tile_r <- out_r$data[[1]]$output_annual_tile
  n      <- min(500L, nrow(tile_r))
  tail_r <- tile_r[(nrow(tile_r) - n + 1L):nrow(tile_r), , drop = FALSE]

  pred_r <- c(
    GPP     = mean(tail_r$GPP,       na.rm = TRUE),
    LAI     = unname(stats::quantile(tail_r$LAI, probs = 0.95, na.rm = TRUE)),
    Density = mean(tail_r$Density12, na.rm = TRUE),
    Biomass = mean(tail_r$plantC,    na.rm = TRUE)
  )

  obs <- biomee_validation$data[[1]]
  obs_vals <- stats::setNames(as.numeric(obs$targets_obs), as.character(obs$variables))
  rel_r <- (pred_r[obs$variables] - obs_vals[obs$variables]) / obs_vals[obs$variables]
  r_cost <- mean(rel_r^2, na.rm = TRUE)

  expect_equal(cpp_cost, r_cost, tolerance = 0.05)
})

test_that("cost_likelihood_biomee matches manual Gaussian likelihood", {
  skip_if_not_installed("rsofun")

  drivers <- biomee_p_model_drivers
  drivers$params_siml[[1]]$spinupyears <- 50L
  drivers$params_siml[[1]]$nyeartrend   <- 1L

  targets <- c("GPP", "LAI", "Density", "Biomass")
  par <- c(3.5, 3.5, 1, 1, 0.5, 0.5, 10, 5)
  names(par) <- c("phiRL", "LAI_light", "tf_base", "par_mort",
                  paste0("err_", targets))

  ll <- cost_likelihood_biomee(
    par     = par,
    obs     = biomee_validation,
    drivers = drivers,
    targets = targets
  )

  expect_type(ll, "double")
  expect_length(ll, 1L)
  expect_true(is.finite(ll))

  out  <- runread_biomee(drivers)
  tile <- out$data[[1]]$output_annual_tile
  n    <- min(50L, nrow(tile))
  tail <- tile[(nrow(tile) - n + 1L):nrow(tile), , drop = FALSE]

  pred <- c(
    GPP     = mean(tail$GPP,       na.rm = TRUE),
    LAI     = unname(stats::quantile(tail$LAI, probs = 0.95, na.rm = TRUE)),
    Density = mean(tail$Density12, na.rm = TRUE),
    Biomass = mean(tail$plantC,    na.rm = TRUE)
  )

  obs <- biomee_validation$data[[1]]
  obs_vals <- stats::setNames(as.numeric(obs$targets_obs), as.character(obs$variables))
  sds <- stats::setNames(par[5:8], targets)

  expected <- 0
  for (t in targets) {
    expected <- expected - 0.5 * log(2 * pi) - log(sds[t]) -
                0.5 * ((pred[t] - obs_vals[t]) / sds[t])^2
  }

  expect_equal(ll, expected, tolerance = 1e-10)
})

test_that("cost_likelihood_biomee returns -Inf for invalid parameters", {
  skip_if_not_installed("rsofun")

  drivers <- biomee_p_model_drivers
  drivers$params_siml[[1]]$spinupyears <- 50L
  drivers$params_siml[[1]]$nyeartrend   <- 1L

  expect_equal(
    cost_likelihood_biomee(
      par     = c(3.5, 3.5, 1, 1, -0.5),
      obs     = biomee_validation,
      drivers = drivers,
      targets = "GPP"
    ),
    -Inf
  )
})
