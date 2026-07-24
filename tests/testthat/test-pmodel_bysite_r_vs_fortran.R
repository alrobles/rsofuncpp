test_that("run_pmodel_r_bysite matches Fortran reference on bundled drivers", {
  params_modl <- list(
    kphio              = 0.04998,
    kphio_par_a        = 0.0,
    kphio_par_b        = 1.0,
    soilm_thetastar    = 144,
    soilm_betao        = 0.0,
    beta_unitcostratio = 146.0,
    rd_to_vcmax        = 0.014,
    tau_acclim         = 30.0,
    kc_jmax            = 0.41
  )

  data("p_model_drivers", package = "rsofuncpp")

  out_r <- run_pmodel_r_bysite(
    sitename    = p_model_drivers$sitename[1],
    params_siml = p_model_drivers$params_siml[[1]],
    site_info   = p_model_drivers$site_info[[1]],
    forcing     = p_model_drivers$forcing[[1]],
    params_modl = params_modl,
    makecheck   = FALSE,
    verbose     = FALSE
  )

  ref <- readRDS(system.file("extdata", "pmodel_f_ref.rds", package = "rsofuncpp"))

  expect_equal(out_r$date, ref$date)
  expect_equal(out_r$year_dec, ref$year_dec)

  numeric_cols <- c(
    "fapar", "gpp", "aet", "le", "pet", "vcmax", "jmax",
    "vcmax25", "jmax25", "gs_accl", "wscal", "chi", "iwue",
    "rd", "tsoil", "netrad", "wcont", "snow", "cond",
    "cleaf", "cleafd13c"
  )

  tol <- c(
    fapar = 1e-5, gpp = 1e-5, aet = 1e-5, le = 1e-5, pet = 1e-5,
    vcmax = 1e-5, jmax = 2e-3, vcmax25 = 1e-5, jmax25 = 2e-3,
    gs_accl = 1e-4, wscal = 1e-5, chi = 1e-5, iwue = 1e-4,
    rd = 1e-5, tsoil = 1e-5, netrad = 1e-5, wcont = 1e-5,
    snow = 1e-10, cond = 1e-5, cleaf = 1e-5, cleafd13c = 0.1
  )

  for (cn in numeric_cols) {
    expect_equal(
      out_r[[cn]],
      ref[[cn]],
      tolerance = tol[cn],
      label     = cn
    )
  }
})

test_that("runread_pmodel returns a nested data frame for bundled drivers", {
  params_modl <- list(
    kphio              = 0.04998,
    kphio_par_a        = 0.0,
    kphio_par_b        = 1.0,
    soilm_thetastar    = 144,
    soilm_betao        = 0.0,
    beta_unitcostratio = 146.0,
    rd_to_vcmax        = 0.014,
    tau_acclim         = 30.0,
    kc_jmax            = 0.41
  )

  data("p_model_drivers", package = "rsofuncpp")

  out <- runread_pmodel(
    drivers = p_model_drivers,
    par     = params_modl,
    makecheck = FALSE
  )

  expect_s3_class(out, "data.frame")
  expect_equal(out$sitename, as.character(p_model_drivers$sitename))
  expect_equal(nrow(out$data[[1]]), nrow(p_model_drivers$forcing[[1]]))
})
