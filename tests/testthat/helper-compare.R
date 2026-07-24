# Cross-package transparency helpers.
#
# rsofun's R wrappers depend on older dplyr/tidyr that are not compatible with
# current vctrs, so these helpers call the original Fortran .so directly via
# .Call('pmodel_f_C', ...). This gives the same numerical reference as
# rsofun::run_pmodel_f_bysite without the fragile R preprocessing.

rsofun_fortran_so <- function() {
  if (!requireNamespace("rsofun", quietly = TRUE)) {
    return(NA_character_)
  }
  so <- system.file("libs", "rsofun.so", package = "rsofun")
  if (so == "" || !file.exists(so)) {
    return(NA_character_)
  }
  so
}

run_pmodel_rsofun <- function(sitename, params_siml, site_info, forcing,
                                params_modl, makecheck = TRUE, verbose = FALSE) {
  so <- rsofun_fortran_so()
  if (is.na(so)) {
    stop("rsofun Fortran library not available")
  }
  if (is.data.frame(params_siml)) {
    params_siml <- lapply(as.list(params_siml[1L, , drop = FALSE]), function(x) x[[1L]])
  }
  if (is.null(params_siml$secs_per_tstep)) params_siml$secs_per_tstep <- 86400L
  if (is.null(params_siml$outdt))          params_siml$outdt <- 1L
  if (is.null(params_siml$firstyeartrend))  params_siml$firstyeartrend <- as.integer(format(min(forcing$date), "%Y"))
  if (is.null(params_siml$nyeartrend))     params_siml$nyeartrend <- as.integer(nrow(forcing) / 365L)

  n <- nrow(forcing)
  ndayyear <- 365L
  nyeartrend <- as.integer(n / ndayyear)
  years_idx <- rep(rep(seq_len(nyeartrend), each = ndayyear), length.out = n)
  tc_home <- (mean(tapply(forcing$tmax, years_idx, max, na.rm = TRUE)) +
                mean(tapply(forcing$tmin, years_idx, min, na.rm = TRUE))) / 2.0

  fsun <- if ("ccov" %in% names(forcing)) (100 - forcing$ccov) / 100 else 1.0
  if ("fsun" %in% names(forcing)) fsun <- forcing$fsun
  d13c_atm <- if ("d13c_atm" %in% names(forcing)) forcing$d13c_atm else -8.4

  cols <- c("temp", "rain", "vpd", "ppfd", "netrad", "fsun", "snow",
            "co2", "fapar", "patm", "tmin", "tmax", "d13c_atm")
  force_mat <- as.matrix(cbind(
    forcing[, c("temp", "rain", "vpd", "ppfd", "netrad")],
    fsun = fsun,
    forcing[, c("snow", "co2", "fapar", "patm", "tmin", "tmax")],
    d13c_atm = d13c_atm
  ))
  dimnames(force_mat) <- NULL

  par <- unlist(params_modl[c(
    "kphio", "kphio_par_a", "kphio_par_b", "soilm_thetastar",
    "soilm_betao", "beta_unitcostratio", "rd_to_vcmax", "tau_acclim", "kc_jmax"
  )], use.names = FALSE)

  dyn.load(so)
  on.exit(dyn.unload(so), add = TRUE)

  pmodel_f_C <- getNativeSymbolInfo("pmodel_f_C")

  out <- .Call(
    pmodel_f_C,
    as.integer(params_siml$secs_per_tstep),
    as.logical(TRUE),
    as.logical(FALSE),
    as.logical(params_siml$spinup),
    as.integer(params_siml$spinupyears),
    as.integer(params_siml$recycle),
    as.integer(params_siml$firstyeartrend),
    as.integer(params_siml$nyeartrend),
    as.integer(params_siml$outdt),
    as.logical(params_siml$ltre),
    as.logical(params_siml$ltne),
    as.logical(params_siml$ltrd),
    as.logical(params_siml$ltnd),
    as.logical(params_siml$lgr3),
    as.logical(params_siml$lgn3),
    as.logical(params_siml$lgr4),
    as.numeric(site_info$lon),
    as.numeric(site_info$lat),
    as.numeric(site_info$elv),
    as.numeric(site_info$whc),
    as.numeric(tc_home),
    as.integer(n),
    as.numeric(par),
    force_mat
  )

  out <- as.data.frame(out)
  names(out) <- c(
    "fapar", "gpp", "aet", "le", "pet", "vcmax", "jmax",
    "vcmax25", "jmax25", "gs_accl", "wscal", "chi", "iwue",
    "rd", "tsoil", "netrad", "wcont", "snow", "cond",
    "cleaf", "cleafd13c"
  )

  date <- forcing$date
  year <- as.integer(format(date, "%Y"))
  doy  <- as.integer(format(date, "%j"))
  year_dec <- year + (doy - 1L) / ifelse(year %% 4L == 0L, 366L, 365L)

  cbind(data.frame(date = date, year_dec = year_dec, stringsAsFactors = FALSE), out)
}

run_pmodel_rsofuncpp <- function(sitename, params_siml, site_info, forcing,
                                  params_modl, makecheck = TRUE, verbose = FALSE) {
  rsofuncpp::run_pmodel_bysite(
    sitename = sitename,
    params_siml = params_siml,
    site_info = site_info,
    forcing = forcing,
    params_modl = params_modl,
    makecheck = makecheck,
    verbose = verbose
  )
}
