test_that("calc_pmodel_cpp matches calc_pmodel_r for a standard C3 case", {
  skip_if_not_installed("rsofuncpp")

  res_r <- rsofuncpp:::calc_pmodel_r(
    tc  = 20.0,
    vpd = 1000.0,
    co2 = 400.0,
    ppfd = 30.0,
    patm = 101325.0
  )

  res_cpp <- rsofuncpp:::calc_pmodel_cpp(
    tc   = 20.0,
    vpd  = 1000.0,
    co2  = 400.0,
    ppfd = 30.0,
    patm = 101325.0
  )

  expect_equal(res_cpp$gpp,     res_r$gpp,     tolerance = 1e-10)
  expect_equal(res_cpp$chi,     res_r$chi,     tolerance = 1e-10)
  expect_equal(res_cpp$vcmax25, res_r$vcmax25, tolerance = 1e-10)
  expect_equal(res_cpp$jmax25,  res_r$jmax25,  tolerance = 1e-10)
  expect_equal(res_cpp$rd,      res_r$rd,      tolerance = 1e-10)
  expect_equal(res_cpp$ns_star, res_r$ns_star, tolerance = 1e-10)
})

test_that("calc_pmodel_cpp matches calc_pmodel_r for a C4 case", {
  res_r <- rsofuncpp:::calc_pmodel_r(
    tc  = 30.0,
    vpd = 1500.0,
    co2 = 400.0,
    ppfd = 40.0,
    patm = 101325.0,
    c4 = TRUE
  )

  res_cpp <- rsofuncpp:::calc_pmodel_cpp(
    tc   = 30.0,
    vpd  = 1500.0,
    co2  = 400.0,
    ppfd = 40.0,
    patm = 101325.0,
    c4   = TRUE
  )

  expect_equal(res_cpp$gpp,     res_r$gpp,     tolerance = 1e-10)
  expect_equal(res_cpp$chi,     res_r$chi,     tolerance = 1e-10)
})

test_that("calc_pmodel_cpp is vectorised", {
  tc   <- c(10.0, 20.0, 30.0)
  vpd  <- c(500.0, 1000.0, 1500.0)
  co2  <- c(400.0, 400.0, 400.0)
  ppfd <- c(20.0, 30.0, 40.0)

  res <- rsofuncpp:::calc_pmodel_cpp(tc, vpd, co2, ppfd, 101325.0)

  expect_length(res$gpp, 3)
  expect_true(all(is.finite(res$gpp)))
  expect_true(all(res$gpp > 0))
})
