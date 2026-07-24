test_that("run_pmodel_bysite output matches rsofun Fortran reference", {
  skip_if_not_installed("rsofun")
  so <- rsofun_fortran_so()
  skip_if(is.na(so), "rsofun Fortran library not available")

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

  drivers <- rsofun::p_model_drivers

  out_r   <- run_pmodel_rsofun(
    sitename    = drivers$sitename[1],
    params_siml = drivers$params_siml[[1]],
    site_info   = drivers$site_info[[1]],
    forcing     = drivers$forcing[[1]],
    params_modl = params_modl,
    makecheck   = FALSE,
    verbose     = FALSE
  )

  out_cpp <- run_pmodel_rsofuncpp(
    sitename    = drivers$sitename[1],
    params_siml = drivers$params_siml[[1]],
    site_info   = drivers$site_info[[1]],
    forcing     = drivers$forcing[[1]],
    params_modl = params_modl,
    makecheck   = FALSE,
    verbose     = FALSE
  )

  expect_equal(out_cpp$date, out_r$date)
  expect_equal(out_cpp$year_dec, out_r$year_dec)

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
      out_cpp[[cn]],
      out_r[[cn]],
      tolerance = tol[cn],
      label     = cn
    )
  }
})
