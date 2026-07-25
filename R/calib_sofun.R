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
#' @param settings List with elements \code{method} ("GenSA" or
#'   "BayesianTools"), \code{par} (named list of parameter bounds with
#'   \code{lower}, \code{upper}, \code{init}), \code{metric} (a cost function),
#'   and \code{control} (passed to the optimizer).
#' @param optim_out Logical. If \code{TRUE} (default), return the full
#'   optimizer output object as \code{mod}.
#' @param ... Additional arguments passed to the cost function (e.g.
#'   \code{par_fixed}, \code{targets}).
#'
#' @return A named list. For \code{method = "GenSA"}: \code{list(par = ..., mod = ...)}.
#'   For \code{method = "BayesianTools"}: \code{list(par = ..., mod = ...)}.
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
#'   obs     = biomee_validation,
#'   settings = settings
#' )
#' out$par
#' }
calib_sofun <- function(
    drivers,
    obs,
    settings,
    optim_out = TRUE,
    ...
) {
  checkmate::assert_data_frame(drivers, min.rows = 1L)
  checkmate::assert_data_frame(obs, min.rows = 1L)
  checkmate::assert_list(settings, names = "named")
  checkmate::assert_names(names(settings), must.include = c("method", "par", "metric", "control"))
  checkmate::assert_string(settings$method)
  checkmate::assert_flag(optim_out)

  if (!is.data.frame(obs) || nrow(obs) == 0) {
    warning("no validation data available, returning NA parameters")
    return(stats::setNames(
      as.list(rep(NA_real_, length(settings$par))),
      names(settings$par)
    ))
  }

  method <- tolower(as.character(settings$method))

  if (method == "gensa") {
    if (!requireNamespace("GenSA", quietly = TRUE)) {
      stop("Package 'GenSA' is required for method = 'GenSA'")
    }

    par_names <- names(settings$par)
    lower <- vapply(settings$par, function(x) as.numeric(x$lower), numeric(1L))
    upper <- vapply(settings$par, function(x) as.numeric(x$upper), numeric(1L))
    pars  <- vapply(settings$par, function(x) as.numeric(x$init),  numeric(1L))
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
    if (optim_out) {
      list(par = par, mod = out)
    } else {
      list(par = par)
    }

  } else if (method == "bayesiantools") {
    if (!requireNamespace("BayesianTools", quietly = TRUE)) {
      stop("Package 'BayesianTools' is required for method = 'BayesianTools'")
    }

    bt <- getNamespace("BayesianTools")

    par_names <- names(settings$par)
    pars <- as.data.frame(do.call("rbind", settings$par))
    lower <- unlist(pars$lower)
    upper <- unlist(pars$upper)
    best  <- unlist(pars$init)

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
        do.call(
          "cost",
          list(
            par     = stats::setNames(random_par, par_names),
            obs     = obs,
            drivers = drivers
          )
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

    bt_par <- bt$MAP(out)$parametersMAP
    names(bt_par) <- par_names

    if (optim_out) {
      list(par = bt_par, mod = out)
    } else {
      list(par = bt_par)
    }

  } else {
    stop("Unknown calibration method: ", settings$method)
  }
}
