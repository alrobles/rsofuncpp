test_that("run_pmodel_cpp_bysite matches run_pmodel_r_bysite on bundled drivers", {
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

  args <- list(
    sitename    = p_model_drivers$sitename[1],
    params_siml = p_model_drivers$params_siml[[1]],
    site_info   = p_model_drivers$site_info[[1]],
    forcing     = p_model_drivers$forcing[[1]],
    params_modl = params_modl,
    makecheck   = FALSE,
    verbose     = FALSE
  )

  out_r   <- do.call(run_pmodel_r_bysite, args)
  out_cpp <- do.call(run_pmodel_cpp_bysite, args)

  expect_equal(out_cpp$date, out_r$date)
  expect_equal(out_cpp$year_dec, out_r$year_dec)

  tol <- c(
    fapar = 1e-5, gpp = 1e-5, aet = 1e-5, le = 1e-5, pet = 1e-5,
    vcmax = 1e-5, jmax = 2e-3, vcmax25 = 1e-5, jmax25 = 2e-3,
    gs_accl = 1e-4, wscal = 1e-5, chi = 1e-5, iwue = 1e-4,
    rd = 1e-5, tsoil = 1e-5, netrad = 1e-5, wcont = 1e-5,
    snow = 1e-10, cond = 1e-5, cleaf = 1e-5, cleafd13c = 0.1
  )

  for (cn in names(tol)) {
    expect_equal(
      out_cpp[[cn]],
      out_r[[cn]],
      tolerance = tol[[cn]],
      label     = cn
    )
  }
})

test_that("runread_pmodel_cpp returns a nested data frame matching runread_pmodel", {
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

  out_cpp <- runread_pmodel_cpp(
    drivers   = p_model_drivers,
    par       = params_modl,
    makecheck = FALSE
  )
  out_r <- runread_pmodel(
    drivers   = p_model_drivers,
    par       = params_modl,
    makecheck = FALSE
  )

  expect_s3_class(out_cpp, "data.frame")
  expect_s3_class(out_r, "data.frame")
  expect_equal(out_cpp$sitename, as.character(p_model_drivers$sitename))
  expect_equal(nrow(out_cpp$data[[1]]), nrow(p_model_drivers$forcing[[1]]))
  expect_equal(out_cpp$data[[1]]$gpp, out_r$data[[1]]$gpp, tolerance = 1e-5)
})
