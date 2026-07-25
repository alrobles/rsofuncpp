test_that("runread_pmodel parallel and sequential results are identical", {
  params_modl <- list(
    kphio              = 0.05,
    kphio_par_a        = -0.002289344,
    kphio_par_b        = 15.25094,
    soilm_thetastar    = 157.7507,
    soilm_betao        = 0.0001169702,
    beta_unitcostratio = 146,
    rd_to_vcmax        = 0.014,
    tau_acclim         = 20,
    kc_jmax            = 0.41
  )

  # Build a multi-site driver by replicating the single demo site.
  n <- 4L
  drivers_multi <- do.call(
    rbind,
    lapply(seq_len(n), function(i) {
      x <- p_model_drivers
      x$sitename <- paste0("s", i)
      x
    })
  )

  out_seq <- runread_pmodel(
    drivers = drivers_multi,
    par     = params_modl,
    parallel = FALSE
  )

  out_par <- runread_pmodel(
    drivers = drivers_multi,
    par     = params_modl,
    parallel = TRUE,
    ncores   = 2L
  )

  expect_equal(out_seq$sitename, out_par$sitename)
  expect_equal(out_seq$data, out_par$data)
})
