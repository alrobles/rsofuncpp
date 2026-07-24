# Validate the base-R BiomeE reference against the bundled Fortran reference
# outputs (produced by the original rsofun package).

test_that("run_biomee_r_bysite reproduces the P-model BiomeE reference", {
  skip_if_not(biomee_reference_available(),
              "compiled rsofun Fortran core not available")

  data("biomee_p_model_drivers", package = "rsofuncpp")
  data("biomee_p_model_output", package = "rsofuncpp")

  out <- run_biomee_driver_row(run_biomee_rsofun, biomee_p_model_drivers)
  ref <- biomee_p_model_output$data[[1]]

  expect_named(out, "data")
  expect_biomee_lu_equal(out$data, ref, info = "p_model")
})

test_that("run_biomee_r_bysite reproduces the gs_leuning BiomeE reference", {
  skip_if_not(biomee_reference_available(),
              "compiled rsofun Fortran core not available")

  data("biomee_gs_leuning_drivers", package = "rsofuncpp")
  data("biomee_gs_leuning_output", package = "rsofuncpp")

  out <- run_biomee_driver_row(run_biomee_rsofun, biomee_gs_leuning_drivers)
  ref <- biomee_gs_leuning_output$data[[1]]

  expect_named(out, "data")
  expect_biomee_lu_equal(out$data, ref, info = "gs_leuning")
})

test_that("run_biomee_r_bysite reproduces the LULUC BiomeE reference", {
  skip_if_not(biomee_reference_available(),
              "compiled rsofun Fortran core not available")

  data("biomee_p_model_luluc_drivers", package = "rsofuncpp")
  data("biomee_p_model_luluc_output", package = "rsofuncpp")

  out <- run_biomee_driver_row(run_biomee_rsofun, biomee_p_model_luluc_drivers)
  ref <- biomee_p_model_luluc_output

  # Multiple land units: aggregated + one column per LU.
  lu_names <- setdiff(names(ref), "sitename")
  expect_setequal(names(out), lu_names)

  for (lu in lu_names) {
    ref_lu <- ref[[lu]][[1]]
    expect_biomee_lu_equal(out[[lu]], ref_lu,
                           info = paste0("luluc/", lu))
  }
})

test_that("runread_biomee returns one row per site with land-unit columns", {
  skip_if_not(biomee_reference_available(),
              "compiled rsofun Fortran core not available")

  data("biomee_p_model_drivers", package = "rsofuncpp")

  out <- runread_biomee(biomee_p_model_drivers, makecheck = FALSE)

  expect_s3_class(out, "data.frame")
  expect_equal(nrow(out), nrow(biomee_p_model_drivers))
  expect_true(all(c("sitename", "data") %in% names(out)))
  expect_equal(out$sitename, biomee_p_model_drivers$sitename)
})
