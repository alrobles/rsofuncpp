# Stage 1 pure-R reference for the rsofun BiomeE ecosystem model.
#
# The BiomeE Fortran core (cohort demography, allometry, soil biogeochemistry,
# land-use dynamics) spans dozens of Fortran modules and thousands of lines.
# Reproducing it line-by-line in base R is neither tractable nor useful as a
# transparency reference.  Instead, this file re-implements, in base R, the
# *entire R-level call chain* of rsofun::run_biomee_f_bysite() -- the input
# preprocessing (build_* / prepare_*), the .Call() to the compiled Fortran
# routine 'biomee_f_C', and the structured output builders -- without any
# tidyverse dependency.  The numerical core is delegated to the reference
# Fortran shared object shipped with the installed 'rsofun' package, resolved
# through getNativeSymbolInfo('biomee_f_C').
#
# This mirrors the transparency approach already used for the P-model
# (helper-compare.R) and keeps a single, dependency-light code path that can be
# validated against the bundled Fortran reference outputs
# (biomee_p_model_output, biomee_gs_leuning_output, biomee_p_model_luluc_output).

.ndayyear_biomee <- 365L

# ---- Fortran symbol resolution -----------------------------------------

# Locate the shared object of the installed 'rsofun' package, if any.
# We deliberately avoid loading the rsofun R namespace (which pulls in the
# tidyverse and calibration dependencies): only the compiled Fortran core is
# needed, so the library file is located on disk and dyn.load()ed directly.
.biomee_rsofun_so <- function() {
  pkg_dir <- tryCatch(find.package("rsofun", quiet = TRUE),
    error = function(e) character(0)
  )
  if (length(pkg_dir) == 0L || pkg_dir == "") {
    return(NA_character_)
  }
  candidates <- c(
    file.path(pkg_dir, "libs", "rsofun.so"),
    file.path(pkg_dir, "libs", .Platform$r_arch, "rsofun.so"),
    file.path(pkg_dir, "libs", "rsofun.dll"),
    file.path(pkg_dir, "libs", .Platform$r_arch, "rsofun.dll")
  )
  hit <- candidates[file.exists(candidates)]
  if (length(hit) == 0L) NA_character_ else hit[[1L]]
}

# Locate and load the compiled BiomeE Fortran routine 'biomee_f_C'.
.biomee_fortran_symbol <- function() {
  if (is.loaded("biomee_f_C")) {
    return(getNativeSymbolInfo("biomee_f_C"))
  }
  so <- .biomee_rsofun_so()
  if (is.na(so)) {
    stop(
      "The BiomeE reference implementation requires the compiled Fortran core ",
      "from the 'rsofun' package. Install it with ",
      "remotes::install_github('geco-bern/rsofun')."
    )
  }
  dyn.load(so)
  getNativeSymbolInfo("biomee_f_C")
}

# ---- input preprocessing (base-R reimplementation of prepare_*/build_*) -

.as_param_list <- function(x) {
  # Coerce a single-row data.frame / tibble into a plain named list.
  if (is.data.frame(x)) {
    lapply(as.list(x[1L, , drop = FALSE]), function(v) v[[1L]])
  } else {
    as.list(x)
  }
}

.biomee_tc_home <- function(forcing) {
  # Mean across years of the warmest month's mean daily maximum temperature.
  date <- forcing$date
  if (is.null(date)) {
    stop("forcing must contain a 'date' column")
  }
  if ("tmax" %in% names(forcing)) {
    daily_tmax <- tapply(forcing$tmax, as.character(date), max, na.rm = TRUE)
    daily_dates <- as.Date(names(daily_tmax))
  } else {
    daily_tmax <- tapply(forcing$temp, as.character(date), max, na.rm = TRUE)
    daily_dates <- as.Date(names(daily_tmax))
  }
  yr <- as.integer(format(daily_dates, "%Y"))
  mo <- as.integer(format(daily_dates, "%m"))
  ym <- paste(yr, mo, sep = "-")
  monthly_avg <- tapply(as.numeric(daily_tmax), ym, mean, na.rm = TRUE)
  monthly_year <- as.integer(sub("-.*$", "", names(monthly_avg)))
  warmest <- tapply(as.numeric(monthly_avg), monthly_year, max, na.rm = TRUE)
  mean(as.numeric(warmest), na.rm = TRUE)
}

.biomee_build_params_siml <- function(params_siml, forcing_years, makecheck) {
  p <- params_siml
  `%nin%` <- Negate(`%in%`)

  if ("spinup" %nin% names(p)) {
    p$spinup <- p$spinupyears > 0
  } else {
    p$spinup <- (p$spinupyears > 0)
  }

  if ("nyeartrend" %nin% names(p)) {
    p$nyeartrend <- forcing_years
  }
  if ("firstyeartrend" %nin% names(p)) {
    p$firstyeartrend <- 0
  }

  if (p$method_photosynth == "gs_leuning") {
    p$code_method_photosynth <- 1
    if (is.null(p$steps_per_day)) {
      stop("Parameter 'steps_per_day' is required.")
    }
  } else if (p$method_photosynth == "pmodel") {
    p$code_method_photosynth <- 2
    if (is.null(p$steps_per_day)) {
      p$steps_per_day <- 1
    } else if (p$steps_per_day > 1) {
      stop("run_biomee: time step must be daily for P-model photosynthesis setup.")
    }
  } else {
    stop(paste(
      "run_biomee: params_siml$method_photosynth not recognised:",
      p$method_photosynth
    ))
  }

  p$code_method_mortality <- switch(as.character(p$method_mortality),
    "cstarvation"    = 1,
    "growthrate"     = 2,
    "dbh"            = 3,
    "const_selfthin" = 4,
    "bal"            = 5
  )
  if (is.null(p$code_method_mortality)) {
    stop(paste(
      "run_biomee: params_siml$method_mortality not recognised:",
      p$method_mortality
    ))
  }

  if ("do_daily_diagnostics" %nin% names(p)) {
    p$do_daily_diagnostics <- TRUE
  }

  p
}

.biomee_prepare_params_siml <- function(p) {
  cols <- c(
    "spinup", "spinupyears", "recycle", "firstyeartrend", "nyeartrend",
    "steps_per_day", "do_U_shaped_mortality", "do_closedN_run",
    "code_method_photosynth", "code_method_mortality", "do_daily_diagnostics"
  )
  vals <- vapply(cols, function(cn) as.numeric(p[[cn]]), numeric(1))
  matrix(vals, nrow = 1L)
}

.biomee_build_init_lu <- function(init_lu) {
  if (is.null(init_lu)) {
    init_lu <- data.frame(
      name = "primary", fraction = 1.0,
      stringsAsFactors = FALSE
    )
  }
  init_lu
}

.biomee_prepare_init_lu <- function(init_lu) {
  n <- nrow(init_lu)
  preset <- if ("preset" %in% names(init_lu)) as.character(init_lu$preset) else rep("unmanaged", n)

  extra_n_input <- if ("extra_n_input" %in% names(init_lu)) {
    as.numeric(init_lu$extra_n_input)
  } else {
    ifelse(preset == "cropland", 0.01, 0.0)
  }
  extra_turnover_rate <- if ("extra_turnover_rate" %in% names(init_lu)) {
    as.numeric(init_lu$extra_turnover_rate)
  } else {
    ifelse(preset == "cropland", 0.2, 0.0)
  }
  oxidized_litter_fraction <- if ("oxidized_litter_fraction" %in% names(init_lu)) {
    as.numeric(init_lu$oxidized_litter_fraction)
  } else {
    ifelse(preset == "cropland", 0.9, ifelse(preset == "pasture", 0.4, 0.0))
  }
  vegetated <- ifelse(preset == "urban", 0.0, 1.0)

  cbind(
    fraction                 = as.numeric(init_lu$fraction),
    vegetated                = vegetated,
    extra_n_input            = extra_n_input,
    extra_turnover_rate      = extra_turnover_rate,
    oxidized_litter_fraction = oxidized_litter_fraction
  )
}

.biomee_build_luc_forcing <- function(luc_forcing, n_lu) {
  if (is.null(luc_forcing)) {
    luc_forcing <- array(rep(0, n_lu^2), c(n_lu, n_lu, 1L))
  } else if (dim(luc_forcing)[1] != n_lu || dim(luc_forcing)[2] != n_lu) {
    stop(paste(
      "run_biomee: the first two dimensions of 'luc_forcing' must",
      "equal the dimension of 'init_lu'."
    ))
  }
  luc_forcing
}

.biomee_prepare_forcing <- function(forcing) {
  d13c_atm <- if ("d13c_atm" %in% names(forcing)) forcing$d13c_atm else -8.4
  mat <- cbind(
    ppfd     = as.numeric(forcing$ppfd),
    temp     = as.numeric(forcing$temp),
    vpd      = as.numeric(forcing$vpd),
    rain     = as.numeric(forcing$rain),
    wind     = as.numeric(forcing$wind),
    patm     = as.numeric(forcing$patm),
    co2      = as.numeric(forcing$co2),
    d13c_atm = as.numeric(d13c_atm)
  )
  dimnames(mat) <- NULL
  mat
}

.biomee_prepare_site_info <- function(site_info, tc_home) {
  matrix(c(
    as.numeric(site_info$lon),
    as.numeric(site_info$lat),
    as.numeric(site_info$elv),
    as.numeric(tc_home)
  ), nrow = 1L)
}

.biomee_prepare_init_cohorts <- function(init_cohort) {
  lu_index <- if ("lu_index" %in% names(init_cohort)) {
    as.numeric(init_cohort$lu_index)
  } else {
    rep(0, nrow(init_cohort))
  }
  mat <- cbind(
    init_cohort_species = as.numeric(init_cohort$init_cohort_species),
    init_cohort_nindivs = as.numeric(init_cohort$init_cohort_nindivs),
    init_cohort_bl      = as.numeric(init_cohort$init_cohort_bl),
    init_cohort_br      = as.numeric(init_cohort$init_cohort_br),
    init_cohort_bsw     = as.numeric(init_cohort$init_cohort_bsw),
    init_cohort_bHW     = as.numeric(init_cohort$init_cohort_bHW),
    init_cohort_seedC   = as.numeric(init_cohort$init_cohort_seedC),
    init_cohort_nsc     = as.numeric(init_cohort$init_cohort_nsc),
    lu_index            = lu_index
  )
  dimnames(mat) <- NULL
  mat
}

.biomee_prepare_params_tile <- function(params_tile) {
  cols <- c(
    "soiltype", "FLDCAP", "WILTPT", "K1", "K2", "K_nitrogen", "MLmixRatio",
    "etaN", "LMAmin", "fsc_fine", "fsc_wood", "GR_factor", "l_fract",
    "retransN", "f_initialBSW", "f_N_add", "tf_base", "par_mort", "par_mort_under"
  )
  vals <- vapply(cols, function(cn) as.numeric(params_tile[[cn]]), numeric(1))
  matrix(vals, nrow = 1L)
}

.biomee_prepare_params_species <- function(params_species) {
  cols <- c(
    "lifeform", "phenotype", "pt", "alpha_FR", "rho_FR", "root_r", "root_zeta",
    "Kw_root", "leaf_size", "Vmax", "Vannual", "wet_leaf_dreg", "m_cond",
    "alpha_phot", "gamma_L", "gamma_LN", "gamma_SW", "gamma_FR", "tk_crit",
    "tk_crit_on", "gdd_crit", "betaON", "betaOFF", "alphaHT", "thetaHT",
    "alphaCA", "thetaCA", "alphaBM", "thetaBM", "seedlingsize", "maturalage",
    "v_seed", "mortrate_d_c", "mortrate_d_u", "LMA", "leafLS", "LNbase",
    "CNleafsupport", "rho_wood", "taperfactor", "lAImax", "tauNSC", "fNSNmax",
    "phiCSA", "CNleaf0", "CNsw0", "CNwood0", "CNroot0", "CNseed0", "Nfixrate0",
    "NfixCost0", "internal_gap_frac", "kphio", "phiRL", "LAI_light"
  )
  n <- nrow(params_species)
  mat <- vapply(cols, function(cn) as.numeric(params_species[[cn]]), numeric(n))
  mat <- matrix(mat, nrow = n)
  dimnames(mat) <- NULL
  mat
}

.biomee_prepare_init_soil <- function(init_soil) {
  cols <- c("init_fast_soil_C", "init_slow_soil_C", "init_Nmineral", "N_input")
  vals <- vapply(cols, function(cn) as.numeric(init_soil[[cn]]), numeric(1))
  matrix(vals, nrow = 1L)
}

# ---- output builders (base-R equivalent of rsofun build_out_biomee) -----

.biomee_daily_tile_cols <- c(
  "year", "doy", "Tk", "Prcp", "SoilWater", "Transp", "Evap", "Runoff",
  "ws1", "ws2", "ws3", "LAI", "NPP", "GPP", "Rauto", "Rh", "NSC", "seedC",
  "leafC", "rootC", "sapwoodC", "heartwoodC", "NSN", "seedN", "leafN", "rootN",
  "sapwoodN", "heartwoodN", "mcrbC", "fastSOM", "slowSOM", "mcrbN", "fastSoilN",
  "slowSoilN", "mineralN", "N_uptk"
)

.biomee_annual_tile_cols <- c(
  "year", "CAI", "LAI", "Density", "DBH", "Density12", "DBH12", "QMD12",
  "NPP", "GPP", "Rauto", "Rh", "Prcp", "SoilWater", "Transp", "Evap", "Runoff",
  "plantC", "soilC", "totC", "plantN", "soilN", "totN", "NSC", "seedC", "leafC",
  "rootC", "sapwoodC", "heartwoodC", "NSN", "seedN", "leafN", "rootN",
  "sapwoodN", "heartwoodN", "mcrbC", "fastSOM", "slowSOM", "mcrbN", "fastSoilN",
  "slowSoilN", "mineralN", "N_fxed", "N_uptk", "N_yrMin", "N_P2S", "N_loss",
  "totseedC", "totseedN", "Seedling_C", "Seedling_N", "MaxAge", "MaxVolume",
  "MaxDBH", "NPPL", "NPPW", "n_deadtrees", "c_deadtrees", "m_turnover",
  "c_turnover_time", "lu_fraction"
)

.biomee_annual_agg_extra <- c(
  "prod_pool_1_C", "prod_pool_1_N", "prod_pool_2_C", "prod_pool_2_N",
  "Rprod_0_C", "Rprod_0_N", "Rprod_1_C", "Rprod_1_N", "Rprod_2_C", "Rprod_2_N"
)

.biomee_annual_cohort_cols <- c(
  "cohort", "year", "cID", "PFT", "layer", "density", "flayer", "DBH", "dDBH",
  "height", "age", "BA", "dBA", "Acrown", "Aleaf", "NSC", "seedC", "leafC",
  "rootC", "sapwoodC", "heartwoodC", "NSN", "treeG", "fseed", "fleaf", "froot",
  "fwood", "NPP", "GPP", "Rauto", "N_uptk", "N_fxed", "deathrate",
  "n_deadtrees", "c_deadtrees"
)

.biomee_daily_tile_output <- function(raw_data) {
  df <- as.data.frame(raw_data)
  colnames(df) <- .biomee_daily_tile_cols
  df
}

.biomee_annual_tile_output <- function(raw_data, aggregated_lu = FALSE) {
  df <- as.data.frame(raw_data)
  col_names <- .biomee_annual_tile_cols
  if (aggregated_lu) {
    col_names <- c(col_names, .biomee_annual_agg_extra)
  }
  colnames(df) <- col_names
  df
}

.biomee_annual_cohort_output <- function(raw_data) {
  dimensions <- dim(raw_data)
  dim(raw_data) <- c(prod(dimensions[1:2]), dimensions[3])
  df <- as.data.frame(raw_data)
  colnames(df) <- .biomee_annual_cohort_cols

  df$year[df$year <= 0] <- NA
  df <- df[!is.na(df$year), ]
  df <- df[, colnames(df) != "cohort"]
  df
}

.biomee_build_lu_out <- function(biomeeout, lu, do_daily_diagnostics) {
  if (do_daily_diagnostics) {
    output_daily_tile <- .biomee_daily_tile_output(
      biomeeout[[1]][, , lu, drop = FALSE]
    )
  } else {
    output_daily_tile <- NA
  }
  output_annual_tile <- .biomee_annual_tile_output(
    biomeeout[[2]][, , lu, drop = FALSE]
  )
  output_annual_cohorts <- .biomee_annual_cohort_output(
    biomeeout[[3]][, , , lu, drop = FALSE]
  )
  list(
    output_daily_tile     = output_daily_tile,
    output_annual_tile    = output_annual_tile,
    output_annual_cohorts = output_annual_cohorts
  )
}

.biomee_build_out <- function(biomeeout, lu_names, do_daily_diagnostics) {
  n_lu <- length(lu_names)
  if (n_lu == 1L) {
    return(list(data = .biomee_build_lu_out(biomeeout, 1L, do_daily_diagnostics)))
  }
  out <- list(aggregated = list(
    output_annual_cell = .biomee_annual_tile_output(biomeeout[[4]], aggregated_lu = TRUE)
  ))
  for (lu in seq_len(n_lu)) {
    out <- append(out, list(.biomee_build_lu_out(biomeeout, lu, do_daily_diagnostics)))
  }
  names(out) <- c("aggregated", lu_names)
  out
}

# ---- main reference driver ---------------------------------------------

#' Internal BiomeE reference driver
#'
#' Base-R reimplementation of the rsofun R-level call chain for a single-site
#' BiomeE simulation. Delegates the numerical core to the compiled Fortran
#' routine \code{biomee_f_C} shipped with the installed \pkg{rsofun} package.
#'
#' @inheritParams run_biomee_bysite
#' @return A named list of land-unit outputs (see \code{\link{run_biomee_bysite}}).
#' @keywords internal
.run_biomee_r_bysite <- function(
  sitename,
  params_siml,
  site_info,
  forcing,
  params_tile,
  params_species,
  init_cohort,
  init_soil,
  init_lu = NULL,
  luc_forcing = NULL,
  makecheck = TRUE
) {
  ndayyear <- .ndayyear_biomee

  params_siml <- .as_param_list(params_siml)
  site_info <- as.data.frame(site_info)

  if ("tc_home" %in% names(site_info)) {
    stop("Unexpectedly received site_info$tc_home; it is calculated internally.")
  }

  tc_home <- .biomee_tc_home(forcing)
  if (is.na(tc_home) || length(tc_home) == 0L) {
    warning("Calculated tc_home is NA or missing; defaulting to 25C.")
    tc_home <- 25
  }

  forcing_years <- nrow(forcing) / (ndayyear * params_siml$steps_per_day)

  params_siml <- .biomee_build_params_siml(params_siml, forcing_years, makecheck)

  init_lu <- .biomee_build_init_lu(init_lu)
  luc_forcing <- .biomee_build_luc_forcing(luc_forcing, nrow(init_lu))

  n_daily <- if (params_siml$do_daily_diagnostics) params_siml$nyeartrend * ndayyear else 0
  n_annual <- if (params_siml$spinup) {
    params_siml$spinupyears + params_siml$nyeartrend
  } else {
    params_siml$nyeartrend
  }
  n_annual_trans <- params_siml$nyeartrend

  symbol <- .biomee_fortran_symbol()

  # NOTE: the native routine 'biomee_f_C' belongs to the compiled 'rsofun'
  # package, not to rsofuncpp. We invoke it through an indirect reference to
  # base::.Call so that R's native-routine registration skeleton (run by
  # Rcpp::compileAttributes) does not scan a literal '.Call(symbol, ...)' here
  # and wrongly try to register a local 'symbol' routine in rsofuncpp.
  call_native <- get(".Call", envir = baseenv())

  biomeeout <- call_native(
    symbol,
    .biomee_prepare_params_siml(params_siml),
    .biomee_prepare_site_info(site_info, tc_home),
    .biomee_prepare_params_tile(params_tile),
    .biomee_prepare_params_species(params_species),
    .biomee_prepare_init_cohorts(init_cohort),
    .biomee_prepare_init_soil(init_soil),
    .biomee_prepare_forcing(forcing),
    .biomee_prepare_init_lu(init_lu),
    as.array(luc_forcing),
    as.integer(n_daily),
    as.integer(n_annual),
    as.integer(n_annual_trans)
  )

  .biomee_build_out(biomeeout, init_lu$name, params_siml$do_daily_diagnostics)
}

#' Run BiomeE for a single site (pure-R reference)
#'
#' Stage 1 reference implementation exported for cross-language testing.
#' End users should call \code{\link{run_biomee_bysite}}.
#'
#' @param sitename Site name.
#' @param params_siml Simulation parameters (list or single-row data frame).
#' @param site_info Site meta information (single-row data frame).
#' @param forcing Forcing climate data frame.
#' @param params_tile Tile-level parameters (single-row data frame).
#' @param params_species Species-specific parameters (one species per row).
#' @param init_cohort Initial cohort specification data frame.
#' @param init_soil Initial soil pools data frame.
#' @param init_lu Optional initial land-unit specification data frame.
#' @param luc_forcing Optional land-use-change forcing array.
#' @param makecheck Logical; whether to run input checks.
#' @return A named list of land-unit outputs. Each land unit contains
#'   \code{output_daily_tile}, \code{output_annual_tile}, and
#'   \code{output_annual_cohorts}. See \code{\link{run_biomee_bysite}}.
#' @keywords internal
#' @export
run_biomee_r_bysite <- function(
  sitename,
  params_siml,
  site_info,
  forcing,
  params_tile,
  params_species,
  init_cohort,
  init_soil,
  init_lu = NULL,
  luc_forcing = NULL,
  makecheck = TRUE
) {
  .run_biomee_r_bysite(
    sitename = sitename,
    params_siml = params_siml,
    site_info = site_info,
    forcing = forcing,
    params_tile = params_tile,
    params_species = params_species,
    init_cohort = init_cohort,
    init_soil = init_soil,
    init_lu = init_lu,
    luc_forcing = luc_forcing,
    makecheck = makecheck
  )
}

#' Run BiomeE for a single site
#'
#' Public entry point mirroring \code{rsofun::run_biomee_f_bysite()}. Dispatches
#' to the C++17 backend \code{\link{run_biomee_cpp_bysite}} once it is ready
#' (\code{biomee_cpp_ready()} is \code{TRUE}); otherwise falls back to the
#' validated pure-R Stage 1 reference \code{\link{run_biomee_r_bysite}}.
#'
#' @inheritParams run_biomee_r_bysite
#' @return A named list of land-unit outputs. If a single land unit is
#'   simulated the only element is named \code{data}; otherwise there is one
#'   element per land unit plus an \code{aggregated} element. Each land-unit
#'   element is a list with \code{output_daily_tile}, \code{output_annual_tile}
#'   and \code{output_annual_cohorts} data frames.
#' @export
#' @examples
#' \donttest{
#' if (requireNamespace("rsofun", quietly = TRUE)) {
#'   drivers <- biomee_p_model_drivers
#'   out <- run_biomee_bysite(
#'     sitename       = drivers$sitename[1],
#'     params_siml    = drivers$params_siml[[1]],
#'     site_info      = drivers$site_info[[1]],
#'     forcing        = drivers$forcing[[1]],
#'     params_tile    = drivers$params_tile[[1]],
#'     params_species = drivers$params_species[[1]],
#'     init_cohort    = drivers$init_cohort[[1]],
#'     init_soil      = drivers$init_soil[[1]]
#'   )
#' }
#' }
run_biomee_bysite <- function(
  sitename,
  params_siml,
  site_info,
  forcing,
  params_tile,
  params_species,
  init_cohort,
  init_soil,
  init_lu = NULL,
  luc_forcing = NULL,
  makecheck = TRUE
) {
  driver_fun <- if (isTRUE(biomee_cpp_ready())) {
    run_biomee_cpp_bysite
  } else {
    run_biomee_r_bysite
  }
  driver_fun(
    sitename = sitename,
    params_siml = params_siml,
    site_info = site_info,
    forcing = forcing,
    params_tile = params_tile,
    params_species = params_species,
    init_cohort = init_cohort,
    init_soil = init_soil,
    init_lu = init_lu,
    luc_forcing = luc_forcing,
    makecheck = makecheck
  )
}

# ---- multi-site wrappers ------------------------------------------------

.runread_biomee_impl <- function(drivers, makecheck, driver_fun) {
  if (!is.data.frame(drivers)) {
    stop("drivers must be a data frame")
  }
  required <- c(
    "sitename", "params_siml", "site_info", "forcing",
    "params_tile", "params_species", "init_cohort", "init_soil"
  )
  if (!all(required %in% names(drivers))) {
    stop(
      "drivers is missing required columns: ",
      paste(setdiff(required, names(drivers)), collapse = ", ")
    )
  }
  has_lu <- "init_lu" %in% names(drivers)
  has_luc <- "luc_forcing" %in% names(drivers)

  n <- nrow(drivers)
  data_col <- vector("list", n)
  for (i in seq_len(n)) {
    data_col[[i]] <- driver_fun(
      sitename = drivers$sitename[i],
      params_siml = drivers$params_siml[[i]],
      site_info = drivers$site_info[[i]],
      forcing = drivers$forcing[[i]],
      params_tile = drivers$params_tile[[i]],
      params_species = drivers$params_species[[i]],
      init_cohort = drivers$init_cohort[[i]],
      init_soil = drivers$init_soil[[i]],
      init_lu = if (has_lu) drivers$init_lu[[i]] else NULL,
      luc_forcing = if (has_luc) drivers$luc_forcing[[i]] else NULL,
      makecheck = makecheck
    )
  }

  # Emulate tidyr::unnest_wider(): one output column per land unit.
  lu_names <- names(data_col[[1]])
  out <- data.frame(sitename = drivers$sitename, stringsAsFactors = FALSE)
  for (lu in lu_names) {
    out[[lu]] <- lapply(data_col, function(x) x[[lu]])
  }
  out
}

#' Run BiomeE for multiple sites (pure-R reference)
#'
#' Stage 1 reference equivalent of \code{\link{runread_biomee}}, exported for
#' cross-language testing.
#'
#' @param drivers A nested data frame with one row per site and columns named
#'   according to the arguments of \code{\link{run_biomee_r_bysite}}.
#' @param makecheck Logical; whether to run input checks.
#' @param parallel Logical. Kept for API compatibility; ignored in the
#'   reference implementation.
#' @param ncores Integer. Kept for API compatibility; ignored.
#' @return A data frame with one row per site: a \code{sitename} column and one
#'   column per land unit (named \code{data} when a single land unit is used).
#' @keywords internal
#' @export
runread_biomee_r <- function(
  drivers,
  makecheck = TRUE,
  parallel = FALSE,
  ncores = 1L
) {
  .runread_biomee_impl(drivers, makecheck, run_biomee_r_bysite)
}

#' Run BiomeE for multiple sites
#'
#' Public entry point mirroring \code{rsofun::runread_biomee_f()}. Dispatches
#' to the C++17 backend \code{\link{runread_biomee_cpp}} once it is ready
#' (\code{biomee_cpp_ready()} is \code{TRUE}); otherwise falls back to the
#' validated pure-R Stage 1 reference \code{\link{runread_biomee_r}}.
#'
#' @param drivers A nested data frame with one row per site and columns named
#'   according to the arguments of \code{\link{run_biomee_bysite}}.
#' @param makecheck Logical; whether to run input checks.
#' @param parallel Logical. Kept for API compatibility with
#'   \code{rsofun::runread_biomee_f()}; currently ignored (BiomeE is sequential).
#' @param ncores Integer. Kept for API compatibility; currently ignored.
#' @return A data frame with one row per site: a \code{sitename} column and one
#'   column per land unit (named \code{data} when a single land unit is used).
#' @export
runread_biomee <- function(
  drivers,
  makecheck = TRUE,
  parallel = FALSE,
  ncores = 1L
) {
  driver_fun <- if (isTRUE(biomee_cpp_ready())) {
    run_biomee_cpp_bysite
  } else {
    run_biomee_r_bysite
  }
  .runread_biomee_impl(drivers, makecheck, driver_fun)
}
