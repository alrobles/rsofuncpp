# Pure-R reference implementation of the P-model photosynthesis kernels.
# These internal functions are the Stage 1 reference against which the
# C++17 implementations (`*_cpp`) are validated.

# Constants ---------------------------------------------------------------

.c_molmass <- 12.0107
.kPo <- 101325.0
.kTo <- 25.0
.rd_to_vcmax <- 0.015

# Reference implementations of auxiliary functions -------------------------

#' Atmospheric pressure from elevation
#' @noRd
calc_patm_r <- function(elv, patm0 = 101325.0) {
  kTo <- 298.15
  kL  <- 0.0065
  kG  <- 9.80665
  kR  <- 8.3145
  kMa <- 0.028963
  patm0 * (1.0 - kL * elv / kTo)^(kG * kMa / (kR * kL))
}

#' @noRd
ftemp_arrh_r <- function(tk, dha, tkref = 298.15) {
  kR <- 8.3145
  exp(dha * (tk - tkref) / (tkref * kR * tk))
}

#' @noRd
calc_kmm_r <- function(tc, patm) {
  dhac <- 79430.0
  dhao <- 36380.0
  kco  <- 2.09476e5
  kc25 <- 39.97
  ko25 <- 27480.0

  tk <- tc + 273.15
  kc <- kc25 * ftemp_arrh_r(tk, dhac)
  ko <- ko25 * ftemp_arrh_r(tk, dhao)
  po <- kco * 1e-6 * patm
  kc * (1.0 + po / ko)
}

#' @noRd
calc_gammastar_r <- function(tc, patm) {
  dha    <- 37830.0
  gs25_0 <- 4.332
  gs25_0 * patm / calc_patm_r(0.0) * ftemp_arrh_r(tc + 273.15, dha)
}

#' @noRd
calc_ftemp_kphio_r <- function(tc, c4 = FALSE) {
  if (c4) {
    ftemp <- -0.064 + 0.03 * tc - 0.000464 * tc^2
  } else {
    ftemp <- 0.352 + 0.022 * tc - 3.4e-4 * tc^2
  }
  max(ftemp, 0.0)
}

#' @noRd
calc_ftemp_inst_rd_r <- function(tc) {
  apar <- 0.1012
  bpar <- 0.0005
  exp(apar * (tc - 25.0) - bpar * (tc^2 - 25.0^2))
}

#' @noRd
calc_ftemp_inst_vcmax_r <- function(tcleaf, tcgrowth = tcleaf, tcref = 25.0) {
  Ha    <- 71513.0
  Hd    <- 200000.0
  Rgas  <- 8.3145
  a_ent <- 668.39
  b_ent <- 1.07

  tkref  <- tcref + 273.15
  tkleaf <- tcleaf + 273.15
  dent   <- a_ent - b_ent * tcgrowth
  fva    <- ftemp_arrh_r(tkleaf, Ha, tkref)
  fvb    <- (1.0 + exp((tkref * dent - Hd) / (Rgas * tkref))) /
            (1.0 + exp((tkleaf * dent - Hd) / (Rgas * tkleaf)))
  fva * fvb
}

#' @noRd
calc_ftemp_inst_jmax_r <- function(tcleaf, tcgrowth = tcleaf, tcref = 25.0) {
  Ha    <- 49884.0
  Hd    <- 200000.0
  Rgas  <- 8.3145
  a_ent <- 659.70
  b_ent <- 0.75

  tkref  <- tcref + 273.15
  tkleaf <- tcleaf + 273.15
  dent   <- a_ent - b_ent * tcgrowth
  fva    <- ftemp_arrh_r(tkleaf, Ha, tkref)
  fvb    <- (1.0 + exp((tkref * dent - Hd) / (Rgas * tkref))) /
            (1.0 + exp((tkleaf * dent - Hd) / (Rgas * tkleaf)))
  fva * fvb
}

#' @noRd
co2_to_ca_r <- function(co2, patm) {
  1.0e-6 * co2 * patm
}

#' @noRd
calc_density_h2o_r <- function(tc, p) {
  my_lambda <- 1788.316 +
    21.55053 * tc -
    0.4695911 * tc^2 +
    3.096363e-3 * tc^3 -
    7.341182e-6 * tc^4

  po <- 5918.499 +
    58.05267 * tc -
    1.1253317 * tc^2 +
    6.6123869e-3 * tc^3 -
    1.4661625e-5 * tc^4

  vinf <- 0.6980547 -
    7.435626e-4 * tc +
    3.704258e-5 * tc^2 -
    6.315724e-7 * tc^3 +
    9.829576e-9 * tc^4 -
    1.197269e-10 * tc^5 +
    1.005461e-12 * tc^6 -
    5.437898e-15 * tc^7 +
    1.69946e-17 * tc^8 -
    2.295063e-20 * tc^9

  pbar <- 1e-5 * p
  v    <- vinf + my_lambda / (po + pbar)
  1e3 / v
}

#' @noRd
calc_viscosity_h2o_r <- function(tc, p) {
  tk_ast  <- 647.096
  rho_ast <- 322.0
  mu_ast  <- 1e-6

  rho <- calc_density_h2o_r(tc, p)
  tbar  <- (tc + 273.15) / tk_ast
  tbarx <- tbar^0.5
  tbar2 <- tbar^2
  tbar3 <- tbar^3
  rbar  <- rho / rho_ast

  mu0 <- 1.67752 + 2.20462 / tbar + 0.6366564 / tbar2 - 0.241605 / tbar3
  mu0 <- 1e2 * tbarx / mu0

  h_array <- matrix(0.0, nrow = 7, ncol = 6)
  h_array[1, ] <- c(0.520094, 0.0850895, -1.08374, -0.289555, 0.0, 0.0)
  h_array[2, ] <- c(0.222531, 0.999115, 1.88797, 1.26613, 0.0, 0.120573)
  h_array[3, ] <- c(-0.281378, -0.906851, -0.772479, -0.489837, -0.257040, 0.0)
  h_array[4, ] <- c(0.161913, 0.257399, 0.0, 0.0, 0.0, 0.0)
  h_array[5, ] <- c(-0.0325372, 0.0, 0.0, 0.0698452, 0.0, 0.0)
  h_array[6, ] <- c(0.0, 0.0, 0.0, 0.0, 0.00872102, 0.0)
  h_array[7, ] <- c(0.0, 0.0, 0.0, -0.00435673, 0.0, -0.000593264)

  mu1 <- 0.0
  ctbar <- (1.0 / tbar) - 1.0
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

#' @noRd
calc_optimal_chi_r <- function(kmm, gammastar, ns_star, ca, vpd, beta, c4 = FALSE) {
  vpd <- max(vpd, 0.0)
  xi  <- sqrt(beta * (kmm + gammastar) / (1.6 * ns_star))
  chi <- gammastar / ca + (1.0 - gammastar / ca) * xi / (xi + sqrt(vpd))

  if (c4) {
    list(xi = xi, chi = chi, mc = 1.0, mj = 1.0, mjoc = 1.0)
  } else {
    gamma <- gammastar / ca
    kappa <- kmm / ca
    mj    <- (chi - gamma) / (chi + 2.0 * gamma)
    mc    <- (chi - gamma) / (chi + kappa)
    mjoc  <- (chi + kappa) / (chi + 2.0 * gamma)
    list(xi = xi, chi = chi, mc = mc, mj = mj, mjoc = mjoc)
  }
}

#' @noRd
lue_vcmax_wang17_r <- function(optchi, kphio, soilmstress = 1.0) {
  kc   <- 0.41
  tmp  <- optchi$mj^2 - kc^(2.0 / 3.0) * (optchi$mj^(4.0 / 3.0))
  mprime <- if (tmp > 0) sqrt(tmp) else NA_real_

  lue            <- kphio * mprime * .c_molmass * soilmstress
  vcmax_unitiabs <- soilmstress * kphio * mprime / optchi$mc

  list(mprime = mprime, lue = lue, vcmax_unitiabs = vcmax_unitiabs)
}

#' @noRd
calc_pmodel_r <- function(
    tc,
    vpd,
    co2,
    ppfd,
    patm = NA_real_,
    elv = NA_real_,
    kphio = 0.081785,
    beta = 146.0,
    soilmstress = 1.0,
    c4 = FALSE,
    method_jmaxlim = "wang17"
) {
  if (is.na(patm) && is.na(elv)) {
    stop("Provide either 'patm' or 'elv'.")
  }
  if (is.na(patm)) {
    patm <- calc_patm_r(elv)
  }

  # Temperature dependence of quantum yield efficiency
  kphio <- kphio * calc_ftemp_kphio_r(tc, c4)

  # Photosynthetic parameters
  ca        <- co2_to_ca_r(co2, patm)
  gammastar <- calc_gammastar_r(tc, patm)
  kmm       <- calc_kmm_r(tc, patm)

  ns      <- calc_viscosity_h2o_r(tc, patm)
  ns25    <- calc_viscosity_h2o_r(25.0, .kPo)
  ns_star <- ns / ns25

  # Optimal chi
  optchi <- calc_optimal_chi_r(kmm, gammastar, ns_star, ca, vpd, beta, c4)
  ci     <- optchi$chi * ca

  # Corollary
  iwue <- (ca - ci) / 1.6

  # LUE / Vcmax
  if (c4) {
    mprime <- 0.669
    lue            <- kphio * mprime * .c_molmass * soilmstress
    vcmax_unitiabs <- soilmstress * kphio * mprime / optchi$mc
  } else if (method_jmaxlim == "wang17") {
    out_lue <- lue_vcmax_wang17_r(optchi, kphio, soilmstress)
    mprime  <- out_lue$mprime
    lue     <- out_lue$lue
    vcmax_unitiabs <- out_lue$vcmax_unitiabs
  } else {
    stop("Only method_jmaxlim='wang17' and c4=TRUE are currently supported.")
  }

  # Scale with absorbed light
  iabs <- ppfd  # assume fapar = 1 for unit absorption
  gpp  <- iabs * lue
  vcmax <- iabs * vcmax_unitiabs

  # Vcmax25 and Jmax
  ftemp_vcmax25 <- calc_ftemp_inst_vcmax_r(tc, tc, 25.0)
  vcmax25 <- vcmax / ftemp_vcmax25

  ftemp_jmax25 <- calc_ftemp_inst_jmax_r(tc, tc, 25.0)
  fact_jmaxlim <- vcmax * (ci + 2.0 * gammastar) / (kphio * iabs * (ci + kmm))
  if (iabs <= 0 || fact_jmaxlim <= 0 || fact_jmaxlim >= 1) {
    jmax   <- 0.0
    jmax25 <- 0.0
  } else {
    jmax   <- 4.0 * kphio * iabs / sqrt((1.0 / fact_jmaxlim)^2 - 1.0)
    jmax25 <- jmax / ftemp_jmax25
  }

  # Dark respiration
  ftemp_rd <- calc_ftemp_inst_rd_r(tc)
  rd_unitiabs <- .rd_to_vcmax * (ftemp_rd / ftemp_vcmax25) * vcmax_unitiabs
  rd <- iabs * rd_unitiabs

  # Stomatal conductance
  assim <- gpp / .c_molmass
  gs    <- if (assim > 0 && (ca - ci) > 0) assim / (ca - ci) else 0.0

  list(
    ca        = ca,
    gammastar = gammastar,
    kmm       = kmm,
    ns_star   = ns_star,
    chi       = optchi$chi,
    ci        = ci,
    iwue      = iwue,
    lue       = lue,
    mj        = optchi$mj,
    mc        = optchi$mc,
    gpp       = gpp,
    vcmax     = vcmax,
    vcmax25   = vcmax25,
    jmax      = jmax,
    jmax25    = jmax25,
    rd        = rd,
    gs        = gs
  )
}
