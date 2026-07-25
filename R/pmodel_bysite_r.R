# Pure-R reference for the rsofun P-model time-series simulation
# This file reimplements the Fortran call chain in base R for cross-validation.

# ---- constants ----------------------------------------------------------
.ndayyear <- 365
.nhoursyear <- 8760
.nmonth <- 12
.secs_per_day <- 86400.0
.hours_per_year <- .ndayyear * 24
.seconds_per_year <- .ndayyear * .secs_per_day

.mol_CO2 <- 44.00995e-3
.H2OLv0 <- 2.501e6
.DENS_H2O <- 1000.0

.c_molmass <- 12.0107
.n_molmass <- 14.0067
.h2o_molmass <- 18.01528
.c_content_of_biomass <- 0.46

.kTkelvin <- 273.15
.kTo <- 298.15
.kR <- 8.31446262
.kMv <- 18.02
.kMa <- 28.963
.kfFEC <- 2.04
.kPo <- 101325.0
.kL <- 0.0065
.kG <- 9.80665
.k_karman <- 0.41
.eps <- 9.999e-6
.cp <- 1.004834
.Rd <- 287.0586
.kGsc <- 1360.8

.dummy <- -9999.0

.pi <- 3.14159265359

.ndaymonth <- c(31L, 28L, 31L, 30L, 31L, 30L, 31L, 31L, 30L, 31L, 30L, 31L)

# ---- helpers: angles, atmosphere ---------------------------------------
.radians <- function(x) x * .pi / 180.0
.degrees <- function(x) x * 180.0 / .pi
.dgsin <- function(x) sin(.radians(x))
.dgcos <- function(x) cos(.radians(x))

.calc_patm_r <- function(elv) {
  .kPo * (1.0 - .kL * elv / .kTo)^(.kG * .kMa * 1.e-3 / (.kR * .kL))
}

.dampen_variability_r <- function(var, tau, var_memory) {
  dvar <- (1.0 / tau) * (var - var_memory)
  var_memory + dvar
}

.running_r <- function(presval, inow, window_length, method, prevval = NULL) {
  ndayyear <- .ndayyear
  valbuf <- numeric(2 * ndayyear)
  if (is.null(prevval)) {
    valbuf[1:ndayyear] <- 0.0
    effective_window_length <- min(window_length, inow)
  } else {
    valbuf[1:ndayyear] <- prevval
    effective_window_length <- window_length
  }
  valbuf[(ndayyear + 1):(2 * ndayyear)] <- presval

  idx_end <- ndayyear + inow
  idx_start <- idx_end - window_length + 1
  runningval <- sum(valbuf[idx_start:idx_end])

  if (method == "mean") {
    if (effective_window_length <= 0) effective_window_length <- 0
    runningval <- runningval / effective_window_length
  }
  runningval
}

.get_cycleyear_r <- function(year, spinupyears, recycle) {
  remainder <- spinupyears %% recycle
  first_cycleyear <- recycle - remainder - 1
  ((first_cycleyear + year) %% recycle) + 1
}

.get_steering_r <- function(year, steering_input) {
  out <- list(
    year = year,
    spinup = FALSE,
    init = FALSE,
    finalize = FALSE,
    climateyear = 0,
    climateyear_idx = 0,
    forcingyear = 0,
    forcingyear_idx = 0,
    outyear = 0,
    daily_reporting = FALSE,
    cohort_reporting = FALSE,
    daily_report_idx = 0,
    cohort_report_idx = 0
  )
  if (steering_input$do_spinup) {
    if (year <= steering_input$spinupyears) {
      cycleyear <- .get_cycleyear_r(year, steering_input$spinupyears, steering_input$recycle)
      out$spinup <- TRUE
      out$climateyear <- cycleyear + steering_input$firstyeartrend - 1
      out$climateyear_idx <- cycleyear
      out$forcingyear <- steering_input$firstyeartrend
      out$forcingyear_idx <- 1
    } else {
      out$spinup <- FALSE
      out$climateyear_idx <- year - steering_input$spinupyears
      out$climateyear <- out$climateyear_idx + steering_input$firstyeartrend - 1
      out$forcingyear <- out$climateyear
      out$forcingyear_idx <- out$climateyear_idx
    }
    out$outyear <- year + steering_input$firstyeartrend - steering_input$spinupyears - 1
  } else {
    out$spinup <- FALSE
    out$climateyear <- year + steering_input$firstyeartrend - 1
    out$climateyear_idx <- year
    out$forcingyear <- out$climateyear
    out$forcingyear_idx <- out$climateyear_idx
    out$outyear <- out$climateyear
  }
  if (out$spinup) {
    out$daily_reporting <- FALSE
    out$cohort_reporting <- FALSE
  } else {
    out$daily_reporting <- steering_input$do_daily_reporting
    out$cohort_reporting <- TRUE
  }
  out$daily_report_idx <- (out$year - steering_input$spinupyears - 1) * .ndayyear + 1
  out$cohort_report_idx <- out$year - steering_input$spinupyears
  if (year == 1) out$init <- TRUE
  if (year == steering_input$runyears) out$finalize <- TRUE
  out
}

.init_dates_dataframe_r <- function(yrstart, yrend, noleap = TRUE) {
  start_date <- as.Date(paste0(yrstart, "-01-01"))
  end_date <- as.Date(paste0(yrend, "-12-31"))
  date <- seq.Date(start_date, end_date, by = "day")
  if (noleap) {
    date <- date[format(date, "%m-%d") != "02-29"]
  }
  doy <- as.integer(format(date, "%j"))
  year <- as.integer(format(date, "%Y"))
  year_dec <- year + (doy - 1) / ifelse(year %% 4 == 0, 366, 365)
  data.frame(date = date, year_dec = year_dec, stringsAsFactors = FALSE)
}

.co2_to_ca_r <- function(co2, patm) 1.e-6 * co2 * patm

.calc_ftemp_arrhenius_r <- function(tk, dha, tkref = 298.15) {
  exp(dha * (tk - tkref) / (tkref * .kR * tk))
}

# ---- helpers: P-model kernel -------------------------------------------
.calc_kmm_r <- function(tc, patm) {
  dhac <- 79430.0
  dhao <- 36380.0
  kc25 <- 39.97
  ko25 <- 27480.0
  kco <- 2.09476e5

  tk <- tc + .kTkelvin
  kc <- kc25 * .calc_ftemp_arrhenius_r(tk, dhac)
  ko <- ko25 * .calc_ftemp_arrhenius_r(tk, dhao)
  po <- kco * 1.0e-6 * patm
  kc * (1.0 + po / ko)
}

.calc_gammastar_r <- function(tc, patm) {
  dha <- 37830.0
  gs25_0 <- 4.332
  gammastar25 <- gs25_0 * patm / .calc_patm_r(0.0)
  tk <- tc + .kTkelvin
  gammastar25 * .calc_ftemp_arrhenius_r(tk, dha)
}

.calc_ftemp_inst_vcmax_r <- function(tc_leaf, tc_growth, tc_ref) {
  Ha <- (42.6 + 1.14 * tc_growth) * 1.0e3
  Hd <- 200000.0
  dent <- 645.13 - 0.38 * tc_growth
  tk_ref <- tc_ref + .kTkelvin
  tk_leaf <- tc_leaf + .kTkelvin
  fva <- .calc_ftemp_arrhenius_r(tk_leaf, Ha, tk_ref)
  fvb <- (1.0 + exp((tk_ref * dent - Hd) / (.kR * tk_ref))) /
    (1.0 + exp((tk_leaf * dent - Hd) / (.kR * tk_leaf)))
  fva * fvb
}

.calc_ftemp_inst_jmax_r <- function(tc_leaf, tc_growth, tc_home, tc_ref) {
  Ha <- 40710.0
  Hd <- 200000.0
  dent <- 658.77 - 0.84 * tc_home - 0.52 * (tc_growth - tc_home)
  tk_ref <- tc_ref + .kTkelvin
  tk_leaf <- tc_leaf + .kTkelvin
  fva <- .calc_ftemp_arrhenius_r(tk_leaf, Ha, tk_ref)
  fvb <- (1.0 + exp((tk_ref * dent - Hd) / (.kR * tk_ref))) /
    (1.0 + exp((tk_leaf * dent - Hd) / (.kR * tk_leaf)))
  fva * fvb
}

.calc_ftemp_inst_rd_r <- function(tc) {
  apar <- 0.1012
  bpar <- 0.0005
  exp(apar * (tc - 25.0) - bpar * (tc^2 - 25.0^2))
}

.calc_kphio_temp_r <- function(dtemp, c4, kphio, kphio_par_a, kphio_par_b) {
  if (c4) {
    kphio_temp <- kphio * (-0.008 + 0.00375 * dtemp - 0.58e-4 * dtemp^2) * 8.0
    if (kphio_temp < 0.0) kphio_temp <- 0.0
    kphio_temp
  } else {
    kphio * max(0.0, min(1.0, (1.0 + kphio_par_a * (dtemp - kphio_par_b)^2)))
  }
}

.calc_density_h2o_r <- function(tc, press) {
  po <- 0.99983952 +
    6.788260e-5  * tc -
    9.08659e-6   * tc^2 +
    1.022130e-7  * tc^3 -
    1.35439e-9   * tc^4 +
    1.471150e-11 * tc^5 -
    1.11663e-13  * tc^6 +
    5.044070e-16 * tc^7 -
    1.00659e-18  * tc^8
  ko <- 19652.17 +
    148.1830   * tc -
    2.29995    * tc^2 +
    0.01281    * tc^3 -
    4.91564e-5 * tc^4 +
    1.035530e-7* tc^5
  ca <- 3.26138 +
    5.223e-4  * tc +
    1.324e-4  * tc^2 -
    7.655e-7  * tc^3 +
    8.584e-10 * tc^4
  cb <- 7.2061e-5 -
    5.8948e-6  * tc +
    8.69900e-8 * tc^2 -
    1.0100e-9  * tc^3 +
    4.3220e-12 * tc^4
  pbar <- 1.0e-5 * press
  1000.0 * po * (ko + ca * pbar + cb * pbar^2) /
    (ko + ca * pbar + cb * pbar^2 - pbar)
}

.calc_viscosity_h2o_r <- function(tc, patm) {
  tk_ast <- 647.096
  rho_ast <- 322.0
  mu_ast <- 1e-6

  rho <- .calc_density_h2o_r(tc, patm)
  tbar <- (tc + .kTkelvin) / tk_ast
  tbarx <- sqrt(tbar)
  tbar2 <- tbar^2
  tbar3 <- tbar^3
  rbar <- rho / rho_ast

  mu0 <- 1e2 * tbarx /
    (1.67752 + 2.20462 / tbar + 0.6366564 / tbar2 - 0.241605 / tbar3)

  h_array <- matrix(c(
     0.520094,   0.0850895, -1.08374,   -0.289555,  0.0,       0.0,
     0.222531,   0.999115,   1.88797,     1.26613,   0.0,       0.120573,
    -0.281378,  -0.906851,  -0.772479,   -0.489837, -0.257040, 0.0,
     0.161913,   0.257399,   0.0,         0.0,       0.0,       0.0,
    -0.0325372,  0.0,       0.0,         0.0698452, 0.0,       0.0,
     0.0,        0.0,       0.0,         0.0,       0.00872102,0.0,
     0.0,        0.0,       0.0,        -0.00435673,0.0,      -0.000593264
  ), nrow = 7, ncol = 6, byrow = TRUE)

  ctbar <- (1.0 / tbar) - 1.0
  mu1 <- 0.0
  for (i in 1:6) {
    coef1 <- ctbar^(i - 1)
    coef2 <- 0.0
    for (j in 1:7) {
      coef2 <- coef2 + h_array[j, i] * (rbar - 1.0)^(j - 1)
    }
    mu1 <- mu1 + coef1 * coef2
  }
  mu1 <- exp(rbar * mu1)
  mu_bar <- mu0 * mu1
  mu_bar * mu_ast
}

.calc_optimal_chi_r <- function(kmm, gammastar, ns_star, ca, vpd, beta) {
  xi <- sqrt((beta * (kmm + gammastar)) / (1.6 * ns_star))
  chi <- gammastar / ca + (1.0 - gammastar / ca) * xi / (xi + sqrt(vpd))
  ci <- chi * ca

  vdcg <- ca - gammastar
  vacg <- ca + 2.0 * gammastar
  vbkg <- beta * (kmm + gammastar)
  mj <- 0.0
  if (vbkg > 0) {
    vsr <- sqrt(1.6 * ns_star * vpd / vbkg)
    mj <- vdcg / (vacg + 3.0 * gammastar * vsr)
  }

  gamma <- gammastar / ca
  kappa <- kmm / ca
  mc <- (chi - gamma) / (chi + kappa)
  mjoc <- (chi + kappa) / (chi + 2 * gamma)

  list(chi = chi, ci = ci, mj = mj, mc = mc, mjoc = mjoc, xi = xi)
}

.calc_mprime_r <- function(m, kc_jmax) {
  mprime <- m^2 - kc_jmax^(2.0 / 3.0) * (m^(4.0 / 3.0))
  if (mprime > 0) {
    mprime <- sqrt(mprime)
  } else {
    mprime <- 0.0
  }
  mprime
}

.calc_bigdelta_r <- function(chi, ca, gammastar) {
  a_par <- 4.4
  b_par <- 27.0
  f_par <- 8.0
  chi * (b_par - a_par) + a_par - f_par * gammastar / ca
}

.pmodel_r <- function(kphio, beta, kc_jmax, ppfd, co2, tc, vpd, patm, tc_home,
                      c4 = FALSE, method_optci = "prentice14",
                      method_jmaxlim = "wang17") {
  ca <- .co2_to_ca_r(co2, patm)
  gammastar <- .calc_gammastar_r(tc, patm)
  kmm <- .calc_kmm_r(tc, patm)
  ns <- .calc_viscosity_h2o_r(tc, patm)
  ns25 <- .calc_viscosity_h2o_r(25.0, .kPo)
  ns_star <- ns / ns25

  if (c4) {
    optchi <- list(chi = 1.0, ci = ca, mj = 1.0, mc = 1.0, mjoc = 1.0, xi = 1.0)
  } else {
    optchi <- .calc_optimal_chi_r(kmm, gammastar, ns_star, ca, vpd, beta)
  }

  chi <- optchi$chi
  ci <- optchi$ci

  iwue <- (ca - ci) / (1.6 * patm)

  theta <- 0.85
  c_cost <- 0.05336251

  if (c4 || method_jmaxlim == "wang17") {
    mprime <- .calc_mprime_r(optchi$mj, kc_jmax)
    lue <- kphio * mprime * .c_molmass
    vcmax <- kphio * ppfd * optchi$mjoc * mprime / optchi$mj
  } else if (method_jmaxlim == "smith19") {
    m <- optchi$mj
    cm <- 4.0 * c_cost / m
    v <- 1.0 / (cm * (1.0 - theta * cm)) - 4.0 * theta
    capP <- (((1.0 / 1.4) - 0.7)^2 / (1.0 - theta)) + 3.4
    aquad <- -1.0
    bquad <- capP
    cquad <- -(capP * theta)
    root <- .findroot_quadratic_r(aquad, bquad, cquad)
    m_star <- (4.0 * c_cost) / root[1]
    if (m < m_star) {
      omega <- -(1.0 - (2 * theta)) - sqrt((1.0 - theta) * v)
    } else {
      omega <- -(1.0 - (2 * theta)) + sqrt((1.0 - theta) * v)
    }
    omega_star <- 1.0 + omega - sqrt((1.0 + omega)^2 - (4.0 * theta * omega))
    vcmax_star <- kphio * ppfd * optchi$mjoc * omega_star / (8.0 * theta)
    tc_ref <- 0.44 * tc + 24.92
    ftemp_inst_vcmax <- .calc_ftemp_inst_vcmax_r(tc, tc, tc_ref)
    vcmax <- vcmax_star * ftemp_inst_vcmax
    jmax_over_vcmax <- (8.0 * theta * omega) / (optchi$mjoc * omega_star)
    jmax_prime <- jmax_over_vcmax * vcmax
    lue <- .c_molmass * kphio * m * omega_star / (8.0 * theta)
  } else {
    mprime <- optchi$mj
    lue <- kphio * mprime * .c_molmass
    vcmax <- kphio * ppfd * optchi$mjoc
  }

  ftemp_inst_vcmax25 <- .calc_ftemp_inst_vcmax_r(tc, tc, 25.0)
  vcmax25 <- vcmax / ftemp_inst_vcmax25

  if (ppfd < .eps) {
    jmax25 <- 0.0
  } else {
    fact_jmaxlim <- vcmax * (ci + 2.0 * gammastar) /
      (kphio * ppfd * (ci + kmm))
    if (fact_jmaxlim >= 1 || fact_jmaxlim <= 0) {
      jmax <- .dummy
    } else {
      jmax <- 4.0 * kphio * ppfd / sqrt((1.0 / fact_jmaxlim)^2 - 1.0)
    }
    ftemp_inst_jmax <- .calc_ftemp_inst_jmax_r(tc, tc, tc_home, 25.0)
    jmax25 <- jmax / ftemp_inst_jmax
  }

  if (c4) {
    gs_setpoint <- 9999.0
  } else {
    gs_setpoint <- (lue / .c_molmass) / (ca - ci + 0.1)
  }

  list(
    gammastar = gammastar,
    kmm = kmm,
    ca = ca,
    ci = ci,
    chi = chi,
    xi = optchi$xi,
    iwue = iwue,
    lue = lue,
    vcmax25 = vcmax25,
    jmax25 = jmax25,
    gs_setpoint = gs_setpoint
  )
}

.findroot_quadratic_r <- function(a, b, c) {
  d <- b^2 - 4.0 * a * c
  if (d >= 0) {
    d <- sqrt(d)
    c(root1 = (-b + d) / (2.0 * a), root2 = (-b - d) / (2.0 * a))
  } else {
    c(root1 = .dummy, root2 = .dummy)
  }
}

# ---- helpers: water balance (SPLASH) -----------------------------------
.get_berger_tls_r <- function(day, grid, ke, keps, komega) {
  xee <- ke^2
  xec <- ke^3
  xse <- sqrt(1.0 - xee)

  tmp1 <- (ke / 2.0 + xec / 8.0) * (1.0 + xse) * .dgsin(komega)
  tmp2 <- xee / 4.0 * (0.5 + xse) * .dgsin(2.0 * komega)
  tmp3 <- xec / 8.0 * (1.0 / 3.0 + xse) * .dgsin(3.0 * komega)
  xlam <- tmp1 - tmp2 + tmp3
  xlam <- .degrees(2.0 * xlam)

  dlamm <- xlam + (day - 80.0) * (360.0 / .ndayyear)

  anm <- dlamm - komega
  ranm <- .radians(anm)

  ranv <- (ranm + (2.0 * ke - xec / 4.0) * sin(ranm) +
           5.0 / 4.0 * xee * sin(2.0 * ranm) +
           13.0 / 12.0 * xec * sin(3.0 * ranm))
  anv <- .degrees(ranv)

  lambda <- anv + komega
  if (lambda < 0.0) lambda <- lambda + 360.0
  else if (lambda > 360.0) lambda <- lambda - 360.0

  nu <- lambda - komega
  if (nu < 0.0) nu <- nu + 360.0

  grid$nu <- nu
  grid$lambda <- lambda
  grid
}

.calc_dr_r <- function(nu, ke) {
  rho <- (1.0 - ke^2) / (1.0 + ke * .dgcos(nu))
  (1.0 / rho)^2
}

.calc_decl_angle_r <- function(lambda, keps) {
  delta <- asin(.dgsin(lambda) * .dgsin(keps))
  .degrees(delta)
}

.calc_ru_rv_r <- function(delta, lat) {
  ru <- .dgsin(delta) * .dgsin(lat)
  rv <- .dgcos(delta) * .dgcos(lat)
  list(ru = ru, rv = rv)
}

.calc_hs_r <- function(ru, rv) {
  if ((ru / rv) >= 1.0) {
    180.0
  } else if ((ru / rv) <= -1.0) {
    0.0
  } else {
    .degrees(acos(-1.0 * ru / rv))
  }
}

.calc_tau_r <- function(sf, elv, kc = 0.25, kd = 0.5) {
  tau_o <- kc + kd * sf
  tau_o * (1.0 + (2.67e-5) * elv)
}

.solar_r <- function(tile_fluxes, grid, climate, doy) {
  kA <- 107.0
  kalb_sw <- 0.17
  kalb_vis <- 0.03
  kb <- 0.2
  kfFEC <- 2.04
  kGsc <- 1360.8
  ke <- 0.0167
  keps <- 23.44
  komega <- 283.0

  grid <- .get_berger_tls_r(doy, grid, ke, keps, komega)
  dr <- .calc_dr_r(grid$nu, ke)
  grid$decl_angle <- .calc_decl_angle_r(grid$lambda, keps)
  ru_rv <- .calc_ru_rv_r(grid$decl_angle, grid$lat)
  grid$ru <- ru_rv$ru
  grid$rv <- ru_rv$rv
  hs <- .calc_hs_r(grid$ru, grid$rv)
  grid$dayl <- 24.0 * 60 * 60 * hs / 180.0

  tile_fluxes$canopy$dra <- (.secs_per_day / .pi) * kGsc * dr *
    (.radians(grid$ru) * hs + grid$rv * .dgsin(hs))

  tau <- .calc_tau_r(climate$dfsun, grid$elv)
  tile_fluxes$canopy$ppfd_splash <- 1.0e-6 * kfFEC * (1.0 - kalb_vis) * tau * tile_fluxes$canopy$dra

  tile_fluxes$canopy$rnl <- (kb + (1.0 - kb) * climate$dfsun) * (kA - climate$dtemp)

  tile_fluxes$canopy$rw <- (1.0 - kalb_sw) * tau * kGsc * dr

  numerator <- tile_fluxes$canopy$rnl - tile_fluxes$canopy$rw * grid$ru
  denom <- tile_fluxes$canopy$rw * grid$rv
  ratio <- numerator / denom
  if (ratio >= 1.0) {
    hn <- 0.0
  } else if (ratio <= -1.0) {
    hn <- 180.0
  } else {
    hn <- .degrees(acos(ratio))
  }

  tile_fluxes$canopy$hn <- hn

  tile_fluxes$canopy$drn <- (.secs_per_day / .pi) *
    (hn * (.pi / 180.0) * (tile_fluxes$canopy$rw * grid$ru - tile_fluxes$canopy$rnl) +
     tile_fluxes$canopy$rw * grid$rv * .dgsin(hn))

  tile_fluxes$canopy$drnn <- (.secs_per_day / .pi) *
    (.radians(tile_fluxes$canopy$rw * grid$ru * (hs - hn)) +
     tile_fluxes$canopy$rw * grid$rv * (.dgsin(hs) - .dgsin(hn)) -
     tile_fluxes$canopy$rnl * (.pi - .radians(hn)))

  list(tile_fluxes = tile_fluxes, grid = grid)
}

.calc_sat_slope_r <- function(tc) {
  (17.269) * (237.3) * (610.78) *
    (exp(tc * 17.269 / (tc + 237.3)) / ((tc + 237.3)^2))
}

.calc_enthalpy_vap_r <- function(tc) {
  1.91846e6 * ((tc + .kTkelvin) / (tc + .kTkelvin - 33.91))^2
}

.psychro_r <- function(tc, press) {
  my_tc <- tc
  if (my_tc < 0) my_tc <- 0.0
  else if (my_tc > 100) my_tc <- 100.0

  cp <- 1.0e3 * (
    1.0045714270 +
    2.050632750e-3  * my_tc -
    1.631537093e-4  * my_tc^2 +
    6.212300300e-6  * my_tc^3 -
    8.830478888e-8  * my_tc^4 +
    5.071307038e-10 * my_tc^5
  )
  lv <- .calc_enthalpy_vap_r(tc)
  cp * .kMa * press / (.kMv * lv)
}

.calc_et_r <- function(tile_fluxes, grid, climate, sw) {
  kw <- 0.26

  sat_slope <- .calc_sat_slope_r(climate$dtemp)
  lv <- .calc_enthalpy_vap_r(climate$dtemp)
  rho_water <- .calc_density_h2o_r(climate$dtemp, .calc_patm_r(grid$elv))
  gamma <- .psychro_r(climate$dtemp, .calc_patm_r(grid$elv))

  tile_fluxes$canopy$econ <- sat_slope / (lv * rho_water * (sat_slope + gamma))

  tile_fluxes$canopy$dcn <- 1000.0 * tile_fluxes$canopy$econ * abs(tile_fluxes$canopy$drnn)

  tile_fluxes$canopy$deet <- 1000.0 * tile_fluxes$canopy$econ * tile_fluxes$canopy$drn

  tile_fluxes$canopy$dpet <- (1.0 + kw) * tile_fluxes$canopy$deet
  tile_fluxes$canopy$dpet_e <- tile_fluxes$canopy$dpet / (tile_fluxes$canopy$econ * 1000)

  rx <- 1000.0 * 3600.0 * (1.0 + kw) * tile_fluxes$canopy$econ

  rw <- tile_fluxes$canopy$rw
  hn <- tile_fluxes$canopy$hn

  cos_hi <- sw / (rx * rw * grid$rv) + tile_fluxes$canopy$rnl / (rw * grid$rv) - grid$ru / grid$rv

  if (cos_hi >= 1.0) {
    hi <- 0.0
  } else if (cos_hi <= -1.0) {
    hi <- 180.0
  } else {
    hi <- .degrees(acos(cos_hi))
  }
  tile_fluxes$canopy$daet <- (24.0 / .pi) *
    (.radians(sw * hi) +
     rx * rw * grid$rv * (.dgsin(hn) - .dgsin(hi)) +
     .radians((rx * rw * grid$ru - rx * tile_fluxes$canopy$rnl) * (hn - hi)))
  tile_fluxes$canopy$daet_e <- tile_fluxes$canopy$daet / (tile_fluxes$canopy$econ * 1000)

  if (tile_fluxes$canopy$deet > 0.0) {
    tile_fluxes$canopy$cpa <- tile_fluxes$canopy$daet / tile_fluxes$canopy$deet
  } else {
    tile_fluxes$canopy$cpa <- 1.0 + kw
  }

  tile_fluxes
}

.get_snow_rain_r <- function(pr, sn, tc, snow, maxmeltrate = 3.0) {
  temp_threshold <- 1.0
  if (snow > 0.0 && tc > temp_threshold) {
    melt <- min(snow, maxmeltrate * (tc - temp_threshold))
  } else {
    melt <- 0.0
  }

  if (abs(sn - .dummy) < .eps) {
    fsnow <- max(min(1.0, 1.0 - (1.0 / 2.0) * tc), 0.0)
    snow_updated <- snow + fsnow * pr - melt
    liquid_to_soil <- pr * (1.0 - fsnow) + melt
  } else {
    snow_updated <- snow + sn - melt
    liquid_to_soil <- pr + melt
  }
  list(snow_updated = snow_updated, liquid_to_soil = liquid_to_soil)
}

.waterbal_r <- function(tile, tile_fluxes, grid, climate) {
  kCw <- 1.05
  whc <- tile$soil$params$whc
  sw <- kCw * tile$soil$phy$wcont / whc

  tile_fluxes <- .calc_et_r(tile_fluxes, grid, climate, sw)

  pr_total <- climate$dprec * .secs_per_day + tile_fluxes$canopy$dcn
  sn <- climate$dsnow * .secs_per_day
  out_snow_rain <- .get_snow_rain_r(pr_total, sn, climate$dtemp, tile$soil$phy$snow)
  tile$soil$phy$snow <- out_snow_rain$snow_updated

  tile$soil$phy$wcont <- tile$soil$phy$wcont + out_snow_rain$liquid_to_soil - tile_fluxes$canopy$daet

  if (tile$soil$phy$wcont > whc) {
    tile_fluxes$canopy$dfleach <- 1.0 - whc / tile$soil$phy$wcont
    tile_fluxes$canopy$dro <- tile$soil$phy$wcont - whc
    tile$soil$phy$wcont <- whc
  } else if (tile$soil$phy$wcont < 0.0) {
    tile_fluxes$canopy$daet <- tile_fluxes$canopy$daet + tile$soil$phy$wcont
    tile$soil$phy$wcont <- 0.0
    tile_fluxes$canopy$dro <- 0.0
    tile_fluxes$canopy$dfleach <- 0.0
  } else {
    tile_fluxes$canopy$dro <- 0.0
    tile_fluxes$canopy$dfleach <- 0.0
  }

  tile$soil$phy$wscal <- tile$soil$phy$wcont / whc

  list(tile = tile, tile_fluxes = tile_fluxes)
}

# ---- helpers: soil temperature -----------------------------------------
.soiltemp_r <- function(tile, dtemp, doy, init) {
  if (init && doy == 1) {
    tile$soil$dtemp_pvy <- dtemp
    tile$soil$wscal_pvy <- NULL
    tile$soil$wscal_alldays <- numeric(.ndayyear)
  }

  tile$soil$wscal_alldays[doy] <- tile$soil$phy$wscal

  if (init && doy == 1) {
    meanw1 <- .running_r(tile$soil$wscal_alldays, doy, .ndayyear, "mean")
  } else {
    meanw1 <- .running_r(tile$soil$wscal_alldays, doy, .ndayyear, "mean", tile$soil$wscal_pvy)
  }

  if (abs(meanw1) < .eps) {
    tile$soil$phy$temp <- dtemp[doy]
  } else {
    avetemp <- .running_r(dtemp, doy, .ndayyear, "mean", tile$soil$dtemp_pvy)
    tempthismonth <- .running_r(dtemp, doy, 30L, "mean", tile$soil$dtemp_pvy)
    templastmonth <- .running_r(dtemp, doy - 30L, 30L, "mean", tile$soil$dtemp_pvy)

    thdiff_wp <- tile$soil$params$thdiff_wp
    thdiff_whc15 <- tile$soil$params$thdiff_whc15
    thdiff_fc <- tile$soil$params$thdiff_fc

    if (meanw1 < 0.15) {
      diffus <- (thdiff_whc15 - thdiff_wp) / 0.15 * meanw1 + thdiff_wp
    } else {
      diffus <- (thdiff_fc - thdiff_whc15) / 0.85 * (meanw1 - 0.15) + thdiff_whc15
    }
    diffus <- diffus * 2.628

    alag <- 0.25 / sqrt(12.0 * diffus / .pi)
    amp <- exp(-alag)
    lag <- alag * (6.0 / .pi)

    lagtemp <- (tempthismonth - templastmonth) * (1.0 - lag) + templastmonth
    tile$soil$phy$temp <- avetemp + amp * (lagtemp - avetemp)
  }

  if (doy == .ndayyear) {
    tile$soil$dtemp_pvy <- dtemp
    tile$soil$wscal_pvy <- tile$soil$wscal_alldays
  }

  tile
}

# ---- helpers: vegetation, gpp, isotopes --------------------------------
.new_tile_r <- function(whc = 150.0) {
  list(
    soil = list(
      params = list(
        whc = whc,
        thdiff_wp = 0.2,
        thdiff_whc15 = 0.6,
        thdiff_fc = 0.4
      ),
      phy = list(wcont = 150.0, temp = 10.0, snow = 0.0, wscal = 0.0),
      dtemp_pvy = NULL,
      wscal_pvy = NULL,
      wscal_alldays = numeric(.ndayyear)
    ),
    plant = list(
      list(
        fpc_grid = 0.0, lai_ind = 0.0, fapar_ind = 0.0, acrown = 0.0,
        narea = 0.0, narea_metabolic = 0.0, narea_structural = 0.0, lma = 0.0,
        sla = 0.0, nmass = 0.0, r_cton_leaf = 0.0, r_ntoc_leaf = 0.0,
        c3 = TRUE, c4 = FALSE, grass = TRUE, tree = FALSE, nfixer = FALSE,
        pleaf_c12 = 0.0, pleaf_d13 = -9999.0, pleaf_n14 = 0.0
      )
    ),
    canopy = list(fapar = 0.0),
    gpp_memory = list(
      co2 = 0.0, vpd = 0.0, temp = 0.0, patm = 0.0, ppfd = 0.0, count = 0L
    )
  )
}

.new_tile_fluxes_r <- function() {
  list(
    canopy = list(
      dra = 0.0, ppfd_splash = 0.0, rnl = 0.0, drn = 0.0, drnn = 0.0,
      rw = 0.0, hn = 0.0, econ = 0.0, dcn = 0.0, deet = 0.0, dpet = 0.0,
      dpet_e = 0.0, daet = 0.0, daet_e = 0.0, cpa = 0.0, dfleach = 0.0,
      dro = 0.0, dtransp = 0.0
    ),
    plant = list(list(dgpp = 0.0, drd = 0.0, dtransp = 0.0, d13c_gpp = -9999.0))
  )
}

.vegdynamics_r <- function(tile, fapar_prescr, fpc_grid_prescr) {
  if (abs(fapar_prescr - .dummy) > .eps) {
    tile$canopy$fapar <- fapar_prescr
  }
  for (pft in seq_along(tile$plant)) {
    tile$plant[[pft]]$fpc_grid <- fpc_grid_prescr[pft]
    tile$plant[[pft]]$fapar_ind <- tile$canopy$fapar
  }
  tile
}

.calc_soilmstress_r <- function(wcont, thetastar, betao) {
  if (wcont > thetastar) {
    1.0
  } else {
    shape_parameter <- (betao - 1.0) / thetastar^2
    outstress <- shape_parameter * (wcont - thetastar)^2 + 1.0
    max(0.0, min(1.0, outstress))
  }
}

.gpp_bysite_r <- function(tile, tile_fluxes, co2, climate, grid, init,
                          in_ppfd, tc_home, params_calib) {
  pft <- 1L
  c4 <- tile$plant[[pft]]$c4
  mem <- tile$gpp_memory

  if (init) {
    mem$co2 <- co2
    mem$vpd <- climate$dvpd
    mem$temp <- climate$dtemp
    mem$patm <- climate$dpatm
    mem$ppfd <- if (in_ppfd) climate$dppfd else tile_fluxes$canopy$ppfd_splash
    mem$count <- 1L
  } else {
    mem$co2 <- .dampen_variability_r(co2, params_calib$tau_acclim, mem$co2)
    mem$vpd <- .dampen_variability_r(climate$dvpd, params_calib$tau_acclim, mem$vpd)
    mem$temp <- .dampen_variability_r(climate$dtemp, params_calib$tau_acclim, mem$temp)
    mem$patm <- .dampen_variability_r(climate$dpatm, params_calib$tau_acclim, mem$patm)
    if (in_ppfd) {
      mem$ppfd <- .dampen_variability_r(climate$dppfd, params_calib$tau_acclim, mem$ppfd)
    } else {
      mem$ppfd <- tile_fluxes$canopy$ppfd_splash
    }
  }
  tile$gpp_memory <- mem

  ppfd_memory <- mem$ppfd
  if (ppfd_memory < 1.e-10) ppfd_memory <- 1.0e-5

  kphio_temp <- .calc_kphio_temp_r(mem$temp, c4, params_calib$kphio,
                                   params_calib$kphio_par_a, params_calib$kphio_par_b)

  out_pmodel <- .pmodel_r(
    kphio = kphio_temp,
    beta = params_calib$beta_unitcostratio,
    kc_jmax = params_calib$kc_jmax,
    ppfd = ppfd_memory,
    co2 = mem$co2,
    tc = mem$temp,
    vpd = mem$vpd,
    patm = mem$patm,
    tc_home = tc_home,
    c4 = c4,
    method_optci = "prentice14",
    method_jmaxlim = "wang17"
  )

  fpc_grid <- tile$plant[[pft]]$fpc_grid
  fapar <- tile$canopy$fapar
  soilmstress <- .calc_soilmstress_r(tile$soil$phy$wcont, params_calib$soilm_thetastar, params_calib$soilm_betao)

  if (in_ppfd) {
    dgpp <- fpc_grid * fapar * climate$dppfd * .secs_per_day * out_pmodel$lue * soilmstress
  } else {
    dgpp <- fpc_grid * fapar * tile_fluxes$canopy$ppfd_splash * out_pmodel$lue * soilmstress
  }

  ftemp_inst_vcmax <- .calc_ftemp_inst_vcmax_r(climate$dtemp, mem$temp, 25.0)
  ftemp_inst_jmax <- .calc_ftemp_inst_jmax_r(climate$dtemp, mem$temp, tc_home, 25.0)

  drd <- fpc_grid * fapar * out_pmodel$vcmax25 * params_calib$rd_to_vcmax *
    .calc_ftemp_inst_rd_r(climate$dtemp) * .c_molmass * .secs_per_day

  bigdelta <- .calc_bigdelta_r(out_pmodel$chi, out_pmodel$ca, out_pmodel$gammastar)
  d13c_gpp <- climate$d13c_atm - bigdelta / (bigdelta / 1000.0 + 1.0)

  tile_fluxes$plant[[pft]]$dgpp <- dgpp
  tile_fluxes$plant[[pft]]$drd <- drd
  tile_fluxes$plant[[pft]]$dtransp <- 0.0
  tile_fluxes$plant[[pft]]$d13c_gpp <- d13c_gpp
  tile_fluxes$plant[[pft]]$vcmax <- out_pmodel$vcmax25 * ftemp_inst_vcmax
  tile_fluxes$plant[[pft]]$jmax  <- out_pmodel$jmax25 * ftemp_inst_jmax
  tile_fluxes$plant[[pft]]$vcmax25 <- out_pmodel$vcmax25
  tile_fluxes$plant[[pft]]$jmax25  <- out_pmodel$jmax25
  tile_fluxes$plant[[pft]]$gs_accl <- out_pmodel$gs_setpoint
  tile_fluxes$plant[[pft]]$chi     <- out_pmodel$chi
  tile_fluxes$plant[[pft]]$iwue    <- out_pmodel$iwue

  list(tile = tile, tile_fluxes = tile_fluxes)
}

.track_vegetation_d13c_r <- function(tile, tile_fluxes) {
  k_decay_leaf <- 2.0 / .ndayyear
  for (pft in seq_along(tile$plant)) {
    tile$plant[[pft]]$pleaf_c12 <- tile$plant[[pft]]$pleaf_c12 * exp(-k_decay_leaf)
    dgpp <- tile_fluxes$plant[[pft]]$dgpp
    if (dgpp > 0) {
      c12_old <- tile$plant[[pft]]$pleaf_c12
      d13_old <- tile$plant[[pft]]$pleaf_d13
      if (c12_old == 0) d13_old <- 0.0
      c12_new <- c12_old + dgpp
      d13_new <- (d13_old * c12_old + tile_fluxes$plant[[pft]]$d13c_gpp * dgpp) / c12_new
      tile$plant[[pft]]$pleaf_c12 <- c12_new
      tile$plant[[pft]]$pleaf_d13 <- d13_new
      tile$plant[[pft]]$pleaf_n14 <- tile$plant[[pft]]$pleaf_n14 +
        dgpp * tile$plant[[pft]]$r_ntoc_leaf
    }
  }
  tile
}

.diag_daily_r <- function(tile, tile_fluxes) {
  pft <- 1L
  fpc <- tile$plant[[pft]]$fpc_grid

  list(
    fapar = tile$canopy$fapar * fpc,
    gpp = tile_fluxes$plant[[pft]]$dgpp,
    aet = tile_fluxes$canopy$daet,
    le = tile_fluxes$canopy$daet_e,
    pet = tile_fluxes$canopy$dpet,
    vcmax = tile_fluxes$plant[[pft]]$vcmax * fpc,
    jmax = tile_fluxes$plant[[pft]]$jmax * fpc,
    vcmax25 = tile_fluxes$plant[[pft]]$vcmax25 * fpc,
    jmax25 = tile_fluxes$plant[[pft]]$jmax25 * fpc,
    gs_accl = tile_fluxes$plant[[pft]]$gs_accl * fpc,
    wscal = tile$soil$phy$wscal,
    chi = tile_fluxes$plant[[pft]]$chi * fpc,
    iwue = tile_fluxes$plant[[pft]]$iwue * fpc,
    rd = tile_fluxes$plant[[pft]]$drd,
    tsoil = tile$soil$phy$temp,
    netrad = (tile_fluxes$canopy$drn + tile_fluxes$canopy$drnn) / .secs_per_day,
    wcont = tile$soil$phy$wcont,
    snow = tile$soil$phy$snow,
    cond = tile_fluxes$canopy$dcn,
    cleaf = tile$plant[[pft]]$pleaf_c12,
    cleafd13c = tile$plant[[pft]]$pleaf_d13
  )
}

# ---- public API --------------------------------------------------------

#' Pure-R reference time-series P-model for a single site
#'
#' Internal Stage 1 reference. Not intended for production use.
#'
#' @param sitename Site name.
#' @param params_siml Simulation parameters.
#' @param site_info Site meta information.
#' @param forcing Daily forcing data frame.
#' @param params_modl Model parameters.
#' @param makecheck Logical.
#' @param verbose Logical.
#' @return A data frame with daily output.
#' @keywords internal
#' @noRd
.run_pmodel_r_bysite <- function(
    sitename,
    params_siml,
    site_info,
    forcing,
    params_modl,
    makecheck = TRUE,
    verbose = TRUE
) {
  # Coerce one-row data frames to scalar lists to avoid tibble warnings
  if (is.data.frame(params_siml)) {
    params_siml <- lapply(as.list(params_siml[1L, , drop = FALSE]), function(x) x[[1L]])
  }
  if (is.data.frame(site_info)) {
    site_info <- lapply(as.list(site_info[1L, , drop = FALSE]), function(x) x[[1L]])
  }

  # Ensure params_siml has expected elements
  if (is.null(params_siml$secs_per_tstep)) params_siml$secs_per_tstep <- 86400L
  if (is.null(params_siml$outdt)) params_siml$outdt <- 1L

  in_ppfd <- !any(is.na(forcing$ppfd))
  in_netrad <- FALSE

  n <- nrow(forcing)
  ndayyear <- .ndayyear
  if (n %% ndayyear != 0) stop("forcing rows must be a multiple of 365")
  nyeartrend <- as.integer(n / ndayyear)

  if (is.null(params_siml$spinupyears)) params_siml$spinupyears <- 0L
  if (is.null(params_siml$recycle)) params_siml$recycle <- 1L
  if (is.null(params_siml$firstyeartrend)) {
    params_siml$firstyeartrend <- as.integer(format(min(forcing$date), "%Y"))
  }
  if (is.null(params_siml$spinup)) params_siml$spinup <- params_siml$spinupyears > 0L
  if (is.null(params_siml$nyeartrend)) params_siml$nyeartrend <- nyeartrend

  steering_input <- list(
    spinupyears = as.integer(params_siml$spinupyears),
    nyeartrend = as.integer(params_siml$nyeartrend),
    firstyeartrend = as.integer(params_siml$firstyeartrend),
    recycle = as.integer(params_siml$recycle),
    do_spinup = as.logical(params_siml$spinup),
    runyears = as.integer(params_siml$spinupyears + params_siml$nyeartrend),
    do_daily_reporting = TRUE
  )

  # Compute tc_home: mean of the yearly warmest-month mean of daily tmax.
  if (!is.null(site_info$tc_home) && !is.na(site_info$tc_home)) {
    tc_home <- as.numeric(site_info$tc_home)
  } else {
    year  <- as.numeric(format(forcing$date, "%Y"))
    month <- as.numeric(format(forcing$date, "%m"))
    monthly_tmax <- stats::aggregate(
      x   = forcing$tmax,
      by  = list(year = year, month = month),
      FUN = function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
    )
    yearly_tmax <- stats::aggregate(
      x   = monthly_tmax$x,
      by  = list(year = monthly_tmax$year),
      FUN = function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
    )
    tc_home <- if (all(is.na(yearly_tmax$x))) 25.0 else mean(yearly_tmax$x, na.rm = TRUE)
  }

  # Assemble forcing matrix in Fortran column order
  forcing_features <- c(
    "temp", "rain", "vpd", "ppfd", "netrad", "fsun", "snow",
    "co2", "fapar", "patm", "tmin", "tmax", "d13c_atm"
  )

  if (!"fsun" %in% names(forcing)) {
    if ("ccov" %in% names(forcing)) {
      forcing$fsun <- (100.0 - forcing$ccov) / 100.0
    } else {
      forcing$fsun <- 1.0
    }
  }
  if (!"d13c_atm" %in% names(forcing)) forcing$d13c_atm <- -8.4
  if ("netrad" %in% names(forcing) && all(is.na(forcing$netrad))) {
    forcing$netrad <- 0.0
  }

  force_mat <- as.matrix(forcing[, forcing_features, drop = FALSE])
  dimnames(force_mat) <- NULL

  # Grid and tile
  grid <- list(lon = as.numeric(site_info$lon),
               lat = as.numeric(site_info$lat),
               elv = as.numeric(site_info$elv),
               nu = 0.0, lambda = 0.0, decl_angle = 0.0, dayl = 0.0,
               ru = 0.0, rv = 0.0)

  whc <- as.numeric(site_info$whc)
  tile <- .new_tile_r(whc)

  # PFT activation
  fpc_grid_prescr <- 0.0
  if (isTRUE(params_siml$lgr3)) {
    fpc_grid_prescr <- 1.0
    tile$plant[[1]]$grass <- TRUE
    tile$plant[[1]]$c3 <- TRUE
    tile$plant[[1]]$c4 <- FALSE
  } else if (isTRUE(params_siml$lgr4)) {
    fpc_grid_prescr <- 1.0
    tile$plant[[1]]$grass <- TRUE
    tile$plant[[1]]$c3 <- FALSE
    tile$plant[[1]]$c4 <- TRUE
  } else if (any(isTRUE(params_siml$ltre), isTRUE(params_siml$ltne), isTRUE(params_siml$ltrd), isTRUE(params_siml$ltnd))) {
    fpc_grid_prescr <- 1.0
    tile$plant[[1]]$tree <- TRUE
    tile$plant[[1]]$c3 <- TRUE
    tile$plant[[1]]$c4 <- FALSE
  }

  # Calibrated parameters
  params_calib <- list(
    kphio = as.numeric(params_modl$kphio),
    kphio_par_a = as.numeric(params_modl$kphio_par_a),
    kphio_par_b = as.numeric(params_modl$kphio_par_b),
    soilm_thetastar = as.numeric(params_modl$soilm_thetastar),
    soilm_betao = as.numeric(params_modl$soilm_betao),
    beta_unitcostratio = as.numeric(params_modl$beta_unitcostratio),
    rd_to_vcmax = as.numeric(params_modl$rd_to_vcmax),
    tau_acclim = as.numeric(params_modl$tau_acclim),
    kc_jmax = as.numeric(params_modl$kc_jmax)
  )

  output <- matrix(0.0, nrow = n, ncol = 21L)

  for (yr in seq_len(steering_input$runyears)) {
    steering <- .get_steering_r(yr, steering_input)

    climate <- lapply(seq_len(nyeartrend), function(year_idx) NULL)
    idx_start <- (steering$climateyear_idx - 1L) * ndayyear + 1L
    idx_end <- idx_start + ndayyear - 1L
    slice <- force_mat[idx_start:idx_end, , drop = FALSE]

    dtemp <- as.numeric(slice[, 1])
    dprec <- as.numeric(slice[, 2])
    dvpd <- as.numeric(slice[, 3])
    dppfd <- as.numeric(slice[, 4])
    dnetrad <- as.numeric(slice[, 5])
    dfsun <- as.numeric(slice[, 6])
    dsnow <- as.numeric(slice[, 7])
    co2_year <- as.numeric(slice[, 8])
    fapar_year <- as.numeric(slice[, 9])
    dpatm <- as.numeric(slice[, 10])
    dtmin <- as.numeric(slice[, 11])
    dtmax <- as.numeric(slice[, 12])
    d13c_atm <- as.numeric(slice[, 13])

    pco2 <- mean(co2_year)

    if (!steering$spinup) {
      out_start <- (steering$forcingyear_idx - 1L) * ndayyear + 1L
      out_end <- out_start + ndayyear - 1L
    }

    for (doy in seq_len(ndayyear)) {
      climate_d <- list(
        dtemp = dtemp[doy],
        dprec = dprec[doy],
        dvpd = dvpd[doy],
        dppfd = dppfd[doy],
        dnetrad = dnetrad[doy],
        dfsun = dfsun[doy],
        dsnow = dsnow[doy],
        dpatm = dpatm[doy],
        dtmin = dtmin[doy],
        dtmax = dtmax[doy],
        d13c_atm = d13c_atm[doy]
      )

      tile_fluxes <- .new_tile_fluxes_r()

      solar_out <- .solar_r(tile_fluxes, grid, climate_d, doy)
      tile_fluxes <- solar_out$tile_fluxes
      grid <- solar_out$grid

      tile <- .vegdynamics_r(tile, fapar_year[doy], c(fpc_grid_prescr))

      init_daily <- (yr == 1L && doy == 1L)

      gpp_out <- .gpp_bysite_r(tile, tile_fluxes, pco2, climate_d, grid, init_daily,
                                in_ppfd, tc_home, params_calib)
      tile <- gpp_out$tile
      tile_fluxes <- gpp_out$tile_fluxes

      tile <- .track_vegetation_d13c_r(tile, tile_fluxes)

      wb_out <- .waterbal_r(tile, tile_fluxes, grid, climate_d)
      tile <- wb_out$tile
      tile_fluxes <- wb_out$tile_fluxes

      tile <- .soiltemp_r(tile, dtemp, doy, steering$init)

      if (!steering$spinup) {
        out_idx <- out_start + doy - 1L
        out <- .diag_daily_r(tile, tile_fluxes)
        output[out_idx, ] <- unlist(out[c(
          "fapar", "gpp", "aet", "le", "pet", "vcmax", "jmax",
          "vcmax25", "jmax25", "gs_accl", "wscal", "chi", "iwue",
          "rd", "tsoil", "netrad", "wcont", "snow", "cond",
          "cleaf", "cleafd13c"
        )], use.names = FALSE)
      }
    }
  }

  ddf <- .init_dates_dataframe_r(params_siml$firstyeartrend,
                                 params_siml$firstyeartrend + nyeartrend - 1L)
  out <- as.data.frame(output)
  names(out) <- c(
    "fapar", "gpp", "aet", "le", "pet", "vcmax", "jmax",
    "vcmax25", "jmax25", "gs_accl", "wscal", "chi", "iwue",
    "rd", "tsoil", "netrad", "wcont", "snow", "cond",
    "cleaf", "cleafd13c"
  )
  cbind(ddf, out)
}

#' Run the P-model for a single site
#'
#' Public entry point that mimics \code{rsofun::run_pmodel_f_bysite()}.
#' Currently uses the pure-R Stage 1 reference while the C++17 time series
#' implementation is being completed.
#'
#' @param sitename Site name.
#' @param params_siml Simulation parameters.
#' @param site_info Site meta information.
#' @param forcing Daily forcing data frame.
#' @param params_modl Model parameters.
#' @param makecheck Logical.
#' @param verbose Logical.
#' @return A data frame with daily output.
#' @export
run_pmodel_bysite <- function(
    sitename,
    params_siml,
    site_info,
    forcing,
    params_modl,
    makecheck = TRUE,
    verbose = TRUE
) {
  run_pmodel_cpp_bysite(
    sitename = sitename,
    params_siml = params_siml,
    site_info = site_info,
    forcing = forcing,
    params_modl = params_modl,
    makecheck = makecheck,
    verbose = verbose
  )
}

#' Pure-R reference P-model site run
#'
#' Stage 1 reference implementation, exported only for cross-language
#' testing. End users should call \code{\link{run_pmodel_bysite}}.
#'
#' @rdname run_pmodel_r_bysite
#' @inheritParams run_pmodel_bysite
#' @keywords internal
#' @export
run_pmodel_r_bysite <- function(
    sitename,
    params_siml,
    site_info,
    forcing,
    params_modl,
    makecheck = TRUE,
    verbose = TRUE
) {
  .run_pmodel_r_bysite(
    sitename = sitename,
    params_siml = params_siml,
    site_info = site_info,
    forcing = forcing,
    params_modl = params_modl,
    makecheck = makecheck,
    verbose = verbose
  )
}

#' Read drivers and run the P-model
#'
#' Public entry point that mimics \code{rsofun::runread_pmodel_f()}.
#'
#' @param drivers A data frame with columns \code{sitename}, \code{params_siml},
#'   \code{site_info}, and \code{forcing}.
#' @param par Model parameters list.
#' @param makecheck Logical.
#' @param parallel Logical. If \code{TRUE}, sites are processed in parallel.
#' @param ncores Integer. Number of cores used when \code{parallel = TRUE}.
#'   Defaults to 2.
#' @return A data frame with columns \code{sitename}, \code{site_info} and a list column \code{data}, matching \code{rsofun::runread_pmodel_f()}.
#' @export
runread_pmodel <- function(
    drivers,
    par,
    makecheck = TRUE,
    parallel = FALSE,
    ncores = 2L
) {
  runread_pmodel_cpp(
    drivers = drivers,
    par = par,
    makecheck = makecheck,
    parallel = parallel,
    ncores = ncores
  )
}

#' Pure-R reference multi-site P-model run
#'
#' Stage 1 reference equivalent of \code{\link{runread_pmodel}}.
#' Exported only for cross-language testing.
#'
#' @rdname runread_pmodel
#' @param drivers A data frame with columns \code{sitename}, \code{params_siml},
#'   \code{site_info}, and \code{forcing}.
#' @param par Model parameters list.
#' @param makecheck Logical.
#' @param parallel Logical (kept for API compatibility; pure-R reference is
#'   always sequential).
#' @param ncores Integer (ignored for the reference implementation).
#' @keywords internal
#' @export
runread_pmodel_r <- function(
    drivers,
    par,
    makecheck = TRUE,
    parallel = FALSE,
    ncores = 2L
) {
  if (!(is.data.frame(drivers) &&
        all(c("sitename", "params_siml", "site_info", "forcing") %in% names(drivers)))) {
    stop("drivers must be a data frame with columns sitename, params_siml, site_info, forcing")
  }
  n <- nrow(drivers)
  out_list <- vector("list", n)
  for (i in seq_len(n)) {
    out_list[[i]] <- .run_pmodel_r_bysite(
      sitename = drivers$sitename[i],
      params_siml = drivers$params_siml[[i]],
      site_info = drivers$site_info[[i]],
      forcing = drivers$forcing[[i]],
      params_modl = par,
      makecheck = makecheck,
      verbose = FALSE
    )
  }
  data.frame(
    sitename  = drivers$sitename,
    site_info = I(drivers$site_info),
    data      = I(out_list),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}
