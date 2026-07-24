# Stage 2 C++17 BiomeE backend vs the Stage 1 R reference.
#
# The C++ numerical core is not implemented yet (see src/biomee.h). Until
# biomee_cpp_ready() returns TRUE these tests are skipped; the scaffold is only
# checked for availability so the build wiring stays exercised.

test_that("biomee C++ backend reports its readiness flag", {
  expect_type(rsofuncpp:::biomee_cpp_ready(), "logical")
})

test_that("run_biomee_cpp_bysite matches the R reference once implemented", {
  skip_if_not(rsofuncpp:::biomee_cpp_ready(),
              "BiomeE C++ backend not implemented yet")
  skip_if_not(biomee_reference_available(),
              "compiled rsofun Fortran core not available")

  data("biomee_p_model_drivers", package = "rsofuncpp")

  ref <- run_biomee_driver_row(rsofuncpp::run_biomee_r_bysite,
                               biomee_p_model_drivers)
  got <- run_biomee_driver_row(rsofuncpp::run_biomee_cpp_bysite,
                               biomee_p_model_drivers)

  expect_biomee_lu_equal(got$data, ref$data,
                         tol = c(output_daily_tile = 1e-8,
                                 output_annual_tile = 1e-8,
                                 output_annual_cohorts = 1e-8),
                         info = "cpp_vs_r")
})
