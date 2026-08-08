#' Calibrate SOFUN model parameters
#'
#' Dispatcher for P-model and BiomeE parameter calibration. Mirrors
#' \code{rsofun::calib_sofun()} but keeps heavy optimizers as optional
#' dependencies.
#'
#' @param drivers A nested data frame of driver data. For the P-model see
#'   \code{\link{p_model_drivers}}; for BiomeE see
#'   \code{\link{biomee_p_model_drivers}}.
#' @param obs A nested data frame of observations. For the P-model see
#'   \code{\link{p_model_validation}}; for BiomeE see
#'   \code{\link{biomee_validation}}.
#' @param settings Deprecated alias; retained for backward compatibility.
#'   Use \code{settings_calib} instead.
#' @param settings_calib List with elements \code{method} ("GenSA" or
#'   "BayesianTools"), \code{par} (named list of parameter bounds with
#'   \code{lower}, \code{upper}, \code{init}), \code{metric} (a cost function),
#'   and \code{control} (passed to the optimizer). Matches
#'   \code{rsofun::calib_sofun()} argument name.
#' @param optim_out Logical. If \code{TRUE} (default), return the full
#'   optimizer output object as \code{mod}.
#' @param logpath Character. Path for a calibration log file. Kept for API
#'   compatibility with \code{rsofun::calib_sofun()}; if supplied it is
#'   returned in the output list but no log is written.
#' @param ... Additional arguments passed to the cost function (e.g.
#'   \code{par_fixed}, \code{targets}).
#'
#' @return A named list containing \code{par}, \code{mod}, \code{name},
#'   \code{logpath}, and \code{walltime}, matching the structure returned by
#'   \code{rsofun::calib_sofun()}.
#' @export
#'
#' @examples
#' \donttest{
#' # Calibrate the four BiomeE mortality/allometry parameters with GenSA.
#' # To keep the example fast we use a short spin-up and limit function calls.
#' drivers <- biomee_p_model_drivers
#' drivers$params_siml[[1]]$spinupyears <- 50L
#'
#' settings <- list(
#'   method = "GenSA",
#'   metric = cost_rmse_biomee,
#'   control = list(max.call = 5, verbose = FALSE),
#'   par = list(
#'     phiRL     = list(lower = 0.5, upper = 5.0, init = 3.5),
#'     LAI_light = list(lower = 2.0, upper = 8.0, init = 3.5),
#'     tf_base   = list(lower = 0.5, upper = 1.5, init = 1.0),
#'     par_mort  = list(lower = 0.005, upper = 4.0, init = 0.5)
#'   )
#' )
#'
#' out <- calib_sofun(
#'   drivers = drivers,
#'   obs = biomee_validation,
#'   settings = settings
#' )
#' out$par
#' }
calib_sofun <- function(
  drivers,
  obs,
  settings = NULL,
  settings_calib = NULL,
  optim_out = TRUE,
  logpath = NULL,
  ...
) {
  if (!is.null(settings_calib) && !is.null(settings)) {
    stop("Only one of 'settings' or 'settings_calib' should be provided.")
  }
  if (!is.null(settings_calib)) {
    settings <- settings_calib
  }
  if (is.null(settings)) {
    stop("Either 'settings' or 'settings_calib' must be provided.")
  }

  checkmate::assert_data_frame(drivers, min.rows = 1L)
  checkmate::assert_data_frame(obs, min.rows = 1L)
  checkmate::assert_list(settings, names = "named")
  checkmate::assert_names(
    names(settings),
    must.include = c("method", "par", "metric", "control")
  )
  checkmate::assert_string(settings$method)
  checkmate::assert_flag(optim_out)

  if (is.null(logpath)) {
    logpath <- file.path(tempdir(), "out_calib.log.txt")
  }
  name <- "my_calibration_name"

  if (!is.data.frame(obs) || nrow(obs) == 0) {
    warning("no validation data available, returning NA parameters")
    return(list(
      par = stats::setNames(
        as.list(rep(NA_real_, length(settings$par))),
        names(settings$par)
      ),
      name = name,
      logpath = logpath,
      walltime = 0
    ))
  }

  method <- tolower(as.character(settings$method))
  start_time <- as.numeric(Sys.time())

  if (method == "gensa") {
    if (!requireNamespace("GenSA", quietly = TRUE)) {
      stop("Package 'GenSA' is required for method = 'GenSA'")
    }

    par_names <- names(settings$par)
    lower <- vapply(settings$par, function(x) as.numeric(x$lower), numeric(1L))
    upper <- vapply(settings$par, function(x) as.numeric(x$upper), numeric(1L))
    pars <- vapply(settings$par, function(x) as.numeric(x$init), numeric(1L))
    names(lower) <- names(upper) <- names(pars) <- par_names

    out <- GenSA::GenSA(
      par     = pars,
      fn      = settings$metric,
      lower   = lower,
      upper   = upper,
      control = settings$control,
      obs     = obs,
      drivers = drivers,
      ...
    )

    par <- out$par
    names(par) <- par_names
  } else if (method == "bayesiantools") {
    if (!requireNamespace("BayesianTools", quietly = TRUE)) {
      stop("Package 'BayesianTools' is required for method = 'BayesianTools'")
    }

    bt <- getNamespace("BayesianTools")

    par_names <- names(settings$par)
    pars <- as.data.frame(do.call("rbind", settings$par))
    lower <- unlist(pars$lower)
    upper <- unlist(pars$upper)
    best <- unlist(pars$init)

    priors <- bt$createUniformPrior(
      lower = lower,
      upper = upper,
      best  = best
    )

    cost <- function(par, obs, drivers) {
      settings$metric(
        par     = par,
        obs     = obs,
        drivers = drivers,
        ...
      )
    }

    setup <- bt$createBayesianSetup(
      likelihood = function(random_par) {
        cost(
          par     = stats::setNames(random_par, par_names),
          obs     = obs,
          drivers = drivers
        )
      },
      prior = priors,
      names = par_names
    )

    bt_settings <- settings$control$settings
    out <- bt$runMCMC(
      bayesianSetup = setup,
      sampler       = settings$control$sampler,
      settings      = bt_settings
    )

    par <- bt$MAP(out)$parametersMAP
    names(par) <- par_names
  } else {
    stop("Unknown calibration method: ", settings$method)
  }

  walltime <- as.numeric(Sys.time()) - start_time

  if (optim_out) {
    list(
      par = par,
      mod = out,
      name = name,
      logpath = logpath,
      walltime = walltime
    )
  } else {
    list(
      par = par,
      name = name,
      logpath = logpath,
      walltime = walltime
    )
  }
}
