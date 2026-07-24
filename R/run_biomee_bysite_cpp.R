# Stage 2 C++17 BiomeE backend -- public R wrappers.
#
# These wrappers mirror the Stage 1 base-R reference (R/run_biomee_bysite_r.R)
# but dispatch the numerical core to the C++17 backend `run_biomee_bysite_impl`
# instead of rsofun's compiled Fortran `biomee_f_C`. The input preprocessing
# (build_* / prepare_*) and the output builders are shared with the reference
# so the two paths differ only in the engine.
#
# NOTE: the C++ numerical core is a work in progress (see src/biomee.h and the
# PR description). Until `biomee_cpp_ready()` returns TRUE, the C++ engine
# returns NaN-initialised output arrays of the correct shape, and the public
# entry points `run_biomee_bysite()` / `runread_biomee()` continue to dispatch
# to the validated Fortran-backed reference.

.run_biomee_cpp_bysite <- function(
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
    makecheck = TRUE) {

  ndayyear <- .ndayyear_biomee

  params_siml <- .as_param_list(params_siml)
  site_info   <- as.data.frame(site_info)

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

  init_lu     <- .biomee_build_init_lu(init_lu)
  luc_forcing <- .biomee_build_luc_forcing(luc_forcing, nrow(init_lu))

  n_daily  <- if (params_siml$do_daily_diagnostics) {
    params_siml$nyeartrend * ndayyear
  } else {
    0
  }
  n_annual <- if (params_siml$spinup) {
    params_siml$spinupyears + params_siml$nyeartrend
  } else {
    params_siml$nyeartrend
  }
  n_annual_trans <- params_siml$nyeartrend

  biomeeout <- run_biomee_bysite_impl(
    .biomee_prepare_params_siml(params_siml),
    .biomee_prepare_site_info(site_info, tc_home),
    .biomee_prepare_params_tile(params_tile),
    .biomee_prepare_params_species(params_species),
    .biomee_prepare_init_cohorts(init_cohort),
    .biomee_prepare_init_soil(init_soil),
    .biomee_prepare_forcing(forcing),
    .biomee_prepare_init_lu(init_lu),
    as.character(init_lu$name),
    as.array(luc_forcing),
    as.integer(n_daily),
    as.integer(n_annual),
    as.integer(n_annual_trans)
  )

  .biomee_build_out(biomeeout, init_lu$name, params_siml$do_daily_diagnostics)
}

#' Run BiomeE for a single site (C++17 backend)
#'
#' Stage 2 entry point dispatching the numerical core to the C++17 backend.
#' The input/output handling matches \code{\link{run_biomee_r_bysite}}; only
#' the engine differs.
#'
#' @inheritParams run_biomee_r_bysite
#' @return A named list of land-unit outputs (see
#'   \code{\link{run_biomee_bysite}}).
#' @export
#' @examples
#' \donttest{
#' drivers <- biomee_p_model_drivers
#' out <- run_biomee_cpp_bysite(
#'   sitename       = drivers$sitename[1],
#'   params_siml    = drivers$params_siml[[1]],
#'   site_info      = drivers$site_info[[1]],
#'   forcing        = drivers$forcing[[1]],
#'   params_tile    = drivers$params_tile[[1]],
#'   params_species = drivers$params_species[[1]],
#'   init_cohort    = drivers$init_cohort[[1]],
#'   init_soil      = drivers$init_soil[[1]]
#' )
#' }
run_biomee_cpp_bysite <- function(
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
    makecheck = TRUE) {

  checkmate::assert_data_frame(forcing)
  checkmate::assert_true("date" %in% names(forcing))
  checkmate::assert_flag(makecheck)
  checkmate::assert(
    checkmate::check_data_frame(params_species),
    checkmate::check_list(params_species)
  )
  checkmate::assert(
    checkmate::check_data_frame(init_cohort),
    checkmate::check_list(init_cohort)
  )

  .run_biomee_cpp_bysite(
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

#' Run BiomeE for multiple sites (C++17 backend)
#'
#' Stage 2 multi-site wrapper dispatching to \code{\link{run_biomee_cpp_bysite}}.
#'
#' @param drivers A nested data frame with one row per site and columns named
#'   according to the arguments of \code{\link{run_biomee_cpp_bysite}}.
#' @param makecheck Logical; whether to run input checks.
#' @param parallel Logical; reserved for future use (kept for signature
#'   compatibility with \code{rsofun::runread_biomee_f}). Currently ignored.
#' @return A data frame with one row per site: a \code{sitename} column and one
#'   column per land unit (named \code{data} when a single land unit is used).
#' @export
runread_biomee_cpp <- function(drivers, makecheck = TRUE, parallel = FALSE) {
  checkmate::assert_data_frame(drivers)
  checkmate::assert_flag(makecheck)
  checkmate::assert_flag(parallel)
  .runread_biomee_impl(drivers, makecheck, run_biomee_cpp_bysite)
}
