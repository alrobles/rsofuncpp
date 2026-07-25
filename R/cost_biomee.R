# Pure-R cost functions for BiomeE calibration.
# These are base-R reimplementations of the tidyverse-based functions in
# rsofun::cost_rmse_biomee() / rsofun::cost_likelihood_biomee().

#' RMSE cost function for BiomeE
#'
#' Cost function for BiomeE parameter calibration. It modifies the four
#' calibration parameters in a local copy of \code{drivers}, runs
#' \code{\link{runread_biomee}}, aggregates the last 500 years of
#' \code{output_annual_tile}, and returns the mean squared relative error across
#' the four default targets (GPP, LAI, Density, Biomass).
#'
#' @param par A numeric vector of length 4 with parameter values for
#'   \code{phiRL}, \code{LAI_light}, \code{tf_base} and \code{par_mort} in that
#'   order.
#' @param obs A nested data frame of observations, following the structure of
#'   \code{\link{biomee_validation}}.
#' @param drivers A nested data frame of driver data, for example
#'   \code{\link{biomee_p_model_drivers}}.
#' @param verbose Logical. If \code{TRUE}, prints the parameter vector and cost
#'   at each call. Defaults to \code{FALSE}.
#' @return The mean squared relative error across the four default targets.
#' @export
#' @examples
#' \donttest{
#' cost_rmse_biomee(
#'   par = c(3.5, 3.5, 1, 1),
#'   obs = biomee_validation,
#'   drivers = biomee_p_model_drivers
#' )
#' }
cost_rmse_biomee <- function(
  par,
  obs,
  drivers,
  verbose = FALSE
) {
  checkmate::assert_numeric(par, len = 4, any.missing = FALSE)
  checkmate::assert_flag(verbose)
  checkmate::assert_data_frame(obs)
  checkmate::assert_data_frame(drivers, min.rows = 1L, min.cols = 1L)
  checkmate::assert_true("data" %in% names(obs))
  checkmate::assert_true("params_species" %in% names(drivers))
  checkmate::assert_true("params_tile" %in% names(drivers))

  # Work on a local copy so the caller's drivers are not modified.
  drivers_local <- drivers
  drivers_local$params_species <- lapply(drivers$params_species, as.data.frame)
  drivers_local$params_tile <- lapply(drivers$params_tile, as.data.frame)

  # Overwrite calibration parameters, matching rsofun's convention.
  drivers_local$params_species[[1]]$phiRL[] <- par[1]
  drivers_local$params_species[[1]]$LAI_light[] <- par[2]
  drivers_local$params_tile[[1]]$tf_base[] <- par[3]
  drivers_local$params_tile[[1]]$par_mort[] <- par[4]

  df <- runread_biomee(
    drivers = drivers_local,
    makecheck = TRUE
  )

  df_tile <- df$data[[1]]$output_annual_tile
  if (nrow(df_tile) == 0L) {
    return(Inf)
  }

  # Aggregate variables from the model run, taking the last 500 yrs.
  ntail <- min(500L, nrow(df_tile))
  df_tail <- df_tile[(nrow(df_tile) - ntail + 1L):nrow(df_tile), , drop = FALSE]

  gpp_mean <- mean(df_tail$GPP, na.rm = TRUE)
  lai_q95 <- unname(stats::quantile(df_tail$LAI, probs = 0.95, na.rm = TRUE))
  density_mean <- mean(df_tail$Density12, na.rm = TRUE)
  biomass_mean <- mean(df_tail$plantC, na.rm = TRUE)

  dff <- data.frame(
    variables = c("GPP", "LAI", "Density", "Biomass"),
    targets_mod = c(gpp_mean, lai_q95, density_mean, biomass_mean),
    stringsAsFactors = FALSE
  )

  obs_df <- obs$data[[1]]
  dff <- merge(dff, obs_df, by = "variables", all.x = TRUE, sort = FALSE)

  error_rel <- ifelse(
    is.finite(dff$targets_obs) & dff$targets_obs != 0,
    (dff$targets_mod - dff$targets_obs) / dff$targets_obs,
    NA_real_
  )

  if (all(is.na(error_rel))) {
    return(Inf)
  }

  cost <- mean(error_rel^2, na.rm = TRUE)

  if (verbose) {
    message("Par = ", paste(par, collapse = ", "))
    message("RMSE = ", cost)
  }

  cost
}

#' Log-likelihood cost function for BiomeE
#'
#' Cost function for BiomeE parameter calibration. It modifies the model
#' parameters in a local copy of \code{drivers}, runs
#' \code{\link{runread_biomee}}, aggregates the last 500 years of
#' \code{output_annual_tile} (minus the spin-up years), and returns the sum of
#' Gaussian log-likelihoods for the requested targets.
#'
#' @param par A numeric vector containing parameter values for
#'   \code{phiRL}, \code{LAI_light}, \code{tf_base} and \code{par_mort} (in that
#'   order), followed by one standard-deviation parameter (\code{err_<target>})
#'   for each target named in \code{targets}.
#' @param obs A nested data frame of observations, following the structure of
#'   \code{\link{biomee_validation}}.
#' @param drivers A nested data frame of driver data, for example
#'   \code{\link{biomee_p_model_drivers}}.
#' @param targets A character vector indicating the target variables to fit. Must
#'   be a subset of \code{c("GPP", "LAI", "Density", "Biomass")}.
#' @param verbose Logical. If \code{TRUE}, prints the parameter vector and
#'   log-likelihood at each call. Defaults to \code{FALSE}.
#' @return The sum of log-likelihoods of the simulated targets given the
#'   observations and the error parameters.  Returns \code{-Inf} if the result
#'   is not finite.
#' @export
#' @examples
#' \donttest{
#' cost_likelihood_biomee(
#'   par = c(phiRL = 3.5, LAI_light = 3.5, tf_base = 1, par_mort = 1, err_GPP = 0.5),
#'   obs = biomee_validation,
#'   drivers = biomee_p_model_drivers,
#'   targets = c("GPP")
#' )
#' }
cost_likelihood_biomee <- function(
  par,
  obs,
  drivers,
  targets,
  verbose = FALSE
) {
  checkmate::assert_numeric(par, any.missing = FALSE)
  checkmate::assert_flag(verbose)
  checkmate::assert_character(targets, min.len = 1L, any.missing = FALSE)
  checkmate::assert_subset(targets, choices = c("GPP", "LAI", "Density", "Biomass"))
  checkmate::assert_data_frame(obs)
  checkmate::assert_data_frame(drivers, min.rows = 1L, min.cols = 1L)
  checkmate::assert_true("data" %in% names(obs))
  checkmate::assert_true("params_species" %in% names(drivers))
  checkmate::assert_true("params_tile" %in% names(drivers))

  if (length(par) != 4L + length(targets)) {
    stop(sprintf(
      "par must have length 4 + length(targets) (got %d, expected %d)",
      length(par), 4L + length(targets)
    ))
  }

  par <- unname(par)

  drivers_local <- drivers
  drivers_local$params_species <- lapply(drivers$params_species, as.data.frame)
  drivers_local$params_tile <- lapply(drivers$params_tile, as.data.frame)
  drivers_local$params_species[[1]]$phiRL[] <- par[1]
  drivers_local$params_species[[1]]$LAI_light[] <- par[2]
  drivers_local$params_tile[[1]]$tf_base[] <- par[3]
  drivers_local$params_tile[[1]]$par_mort[] <- par[4]

  df <- runread_biomee(
    drivers = drivers_local,
    makecheck = TRUE
  )

  df_tile <- df$data[[1]]$output_annual_tile
  if (nrow(df_tile) == 0L) {
    return(-Inf)
  }

  siml <- drivers_local$params_siml[[1]]
  spin_up_years <- 0L
  if ("spinupyears" %in% names(siml) && as.numeric(siml$spinupyears) > 0) {
    spin_up_years <- as.integer(siml$spinupyears) + 1L
  }
  ntail <- max(0L, 500L - spin_up_years)
  df_tail <- utils::tail(df_tile, ntail)

  gpp_mean <- mean(df_tail$GPP, na.rm = TRUE)
  lai_q95 <- unname(stats::quantile(df_tail$LAI, probs = 0.95, na.rm = TRUE))
  density_mean <- mean(df_tail$Density12, na.rm = TRUE)
  biomass_mean <- mean(df_tail$plantC, na.rm = TRUE)

  pred <- c(GPP = gpp_mean, LAI = lai_q95, Density = density_mean, Biomass = biomass_mean)

  obs_df <- obs$data[[1]]
  obs_vals <- stats::setNames(
    as.numeric(obs_df$targets_obs),
    as.character(obs_df$variables)
  )

  ll <- 0.0
  for (i in seq_along(targets)) {
    target <- targets[i]
    observed <- obs_vals[target]
    predicted <- pred[target]
    sd <- par[4L + i]

    if (!is.finite(observed) || !is.finite(predicted) || !is.finite(sd) || sd <= 0.0) {
      return(-Inf)
    }

    # Gaussian log-likelihood (equivalent to BayesianTools::likelihoodIidNormal
    # for a single observation).
    ll <- ll - 0.5 * log(2 * pi) - log(sd) - 0.5 * ((predicted - observed) / sd)^2
  }

  if (!is.finite(ll) || ll == 0) {
    ll <- -Inf
  }

  if (verbose) {
    message("Par = ", paste(par, collapse = ", "))
    message("log-likelihood = ", ll)
  }

  ll
}
