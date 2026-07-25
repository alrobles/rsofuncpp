# Pure-R cost functions for P-model calibration.
# These are base-R reimplementations of the tidyverse-based functions in
# rsofun::cost_rmse_pmodel() / rsofun::cost_likelihood_pmodel().

.const_calib_param_names <- function() {
  c("kphio", "kphio_par_a", "kphio_par_b",
    "soilm_thetastar", "soilm_betao",
    "beta_unitcostratio", "rd_to_vcmax",
    "tau_acclim", "kc_jmax")
}

.cost_build_params_modl <- function(par, par_fixed, n_targets = 0) {
  names <- .const_calib_param_names()
  out <- list()

  par_nms <- if (is.null(names(par))) character(length(par)) else names(par)
  fixed_nms <- if (is.null(names(par_fixed))) character(length(par_fixed)) else names(par_fixed)

  for (nm in names) {
    if (nm %in% par_nms) {
      out[[nm]] <- as.numeric(par[nm])
    } else if (nm %in% fixed_nms) {
      out[[nm]] <- as.numeric(par_fixed[[nm]])
    } else {
      stop(sprintf("Parameter '%s' missing from par and par_fixed", nm))
    }
  }

  if (n_targets > 0) {
    err <- numeric(n_targets)
    for (i in seq_len(n_targets)) err[i] <- NA_real_
    out
  } else {
    out
  }
}

.cost_get_error_terms <- function(par, targets) {
  n <- length(targets)
  if (n == 0) return(numeric(0))
  err <- numeric(n)
  par_nms <- if (is.null(names(par))) character(length(par)) else names(par)
  for (i in seq_len(n)) {
    nm <- paste0("err_", targets[i])
    if (nm %in% par_nms) {
      err[i] <- as.numeric(par[nm])
    } else if (length(par) >= n) {
      # fallback: last n elements of par are error terms
      err[i] <- as.numeric(par[length(par) - n + i])
    } else {
      stop(sprintf("Error term '%s' not found in par", nm))
    }
  }
  err
}

#' @noRd
.run_model_for_cost <- function(drivers, params_modl, parallel, ncores) {
  runread_pmodel(
    drivers  = drivers,
    par      = params_modl,
    makecheck = TRUE,
    parallel = parallel,
    ncores   = ncores
  )
}

#' @noRd
.cost_prepare_pmodel <- function(df_mod, obs, targets) {
  # df_mod: data frame from runread_pmodel() with columns sitename, data
  # obs: nested data frame with columns sitename and data
  # targets: character vector of target variable names
  #
  # Returns a list with elements per target, each a data frame with columns
  # sitename, mod, obs (and date for fluxes).
  out <- list()
  for (t in targets) out[[t]] <- data.frame()

  mod_sites <- as.character(df_mod$sitename)

  for (i in seq_len(nrow(obs))) {
    s <- obs$sitename[i]
    mod_i <- which(mod_sites == s)
    if (length(mod_i) == 0) next
    obs_df <- obs$data[[i]]
    mod_df <- df_mod$data[[mod_i[1]]]

    is_flux <- "date" %in% names(obs_df)

    if (is_flux) {
      if (t == "gpp") {
        mod_sub <- mod_df[, c("date", "gpp"), drop = FALSE]
        names(mod_sub) <- c("date", "gpp_mod")
      } else {
        mod_sub <- mod_df[, c("date", "gpp", t), drop = FALSE]
        names(mod_sub) <- c("date", "gpp_mod", paste0(t, "_mod"))
      }

      obs_sub <- obs_df[, intersect(names(obs_df), c("date", t, paste0(t, "_unc"))), drop = FALSE]
      if (!(t %in% names(obs_sub))) next

      merged <- merge(mod_sub, obs_sub, by = "date", all = FALSE)
      if (nrow(merged) == 0) next

      df_add <- data.frame(
        sitename = s,
        date     = merged$date,
        mod      = merged[[paste0(t, "_mod")]],
        obs      = merged[[t]],
        stringsAsFactors = FALSE
      )
      out[[t]] <- rbind(out[[t]], df_add)
    } else {
      if (!(t %in% names(obs_df))) next
      obs_val <- obs_df[[t]]
      if (length(obs_val) != 1) next

      # growing-season weighted average by gpp_mod
      gpp_mod <- mod_df$gpp
      mod_var <- mod_df[[t]]
      wgts <- gpp_mod / sum(gpp_mod, na.rm = TRUE)
      mod_mean <- sum(mod_var * wgts, na.rm = TRUE)

      df_add <- data.frame(
        sitename = s,
        mod      = mod_mean,
        obs      = obs_val,
        stringsAsFactors = FALSE
      )
      out[[t]] <- rbind(out[[t]], df_add)
    }
  }
  out
}

#' RMSE cost function for P-model calibration
#'
#' Computes the root-mean-square error between P-model predictions and
#' observations for the requested target variables.
#'
#' @param par Named vector or list of model parameter values to calibrate.
#' @param obs Nested data frame of observations (columns \code{sitename} and
#'   \code{data}).
#' @param drivers Nested data frame of driver data.
#' @param targets Character vector of target variable names.
#' @param par_fixed Named list of fixed model parameter values.
#' @param target_weights Optional named vector of weights for aggregating RMSE
#'   across targets.
#' @param parallel Logical (currently ignored; kept for API compatibility).
#' @param ncores Integer (currently ignored).
#' @return Scalar RMSE (or weighted average across targets).
#' @export
cost_rmse_pmodel <- function(
    par,
    obs,
    drivers,
    targets,
    par_fixed = NULL,
    target_weights = NULL,
    parallel = FALSE,
    ncores = 2
) {
  checkmate::assert_data_frame(obs, min.rows = 1L)
  checkmate::assert_data_frame(drivers, min.rows = 1L)
  checkmate::assert_character(targets, min.len = 1L)
  checkmate::assert_flag(parallel)
  checkmate::assert_int(ncores, lower = 1L)
  if (!is.null(target_weights)) checkmate::assert_numeric(target_weights, names = "named")

  calib_names <- .const_calib_param_names()
  if ((length(par) + length(par_fixed)) != length(calib_names)) {
    stop("par and par_fixed do not match the required P-model parameters.")
  }

  params_modl <- .cost_build_params_modl(par, par_fixed)

  df_mod <- .run_model_for_cost(drivers, params_modl, parallel, ncores)
  prepared <- .cost_prepare_pmodel(df_mod, obs, targets)

  rmse <- vapply(targets, function(t) {
    d <- prepared[[t]]
    if (nrow(d) == 0) return(NA_real_)
    sqrt(mean((d$mod - d$obs)^2, na.rm = TRUE))
  }, numeric(1L))

  if (!is.null(target_weights)) {
    w <- target_weights[targets]
    w[is.na(w)] <- 0
    cost <- sum(rmse * w, na.rm = TRUE)
  } else {
    cost <- mean(rmse, na.rm = TRUE)
  }
  cost
}

#' Log-likelihood cost function for P-model calibration
#'
#' Computes the Gaussian log-likelihood of the observations given P-model
#' predictions and target-specific error standard deviations.
#'
#' @param par Named vector or list of model parameter values to calibrate,
#'   followed by error terms \code{err_<target>}.
#' @inheritParams cost_rmse_pmodel
#' @return Scalar log-likelihood.
#' @export
cost_likelihood_pmodel <- function(
    par,
    obs,
    drivers,
    targets,
    par_fixed = NULL,
    parallel = FALSE,
    ncores = 2
) {
  checkmate::assert_data_frame(obs, min.rows = 1L)
  checkmate::assert_data_frame(drivers, min.rows = 1L)
  checkmate::assert_character(targets, min.len = 1L)
  checkmate::assert_flag(parallel)
  checkmate::assert_int(ncores, lower = 1L)

  calib_names <- .const_calib_param_names()
  if ((length(par) + length(par_fixed)) != (length(calib_names) + length(targets))) {
    stop("par and par_fixed do not match the required P-model parameters plus target error terms.")
  }

  params_modl <- .cost_build_params_modl(par, par_fixed, length(targets))
  err <- .cost_get_error_terms(par, targets)

  df_mod <- .run_model_for_cost(drivers, params_modl, parallel, ncores)
  prepared <- .cost_prepare_pmodel(df_mod, obs, targets)

  ll <- vapply(seq_along(targets), function(i) {
    t <- targets[i]
    d <- prepared[[t]]
    if (nrow(d) == 0) return(0.0)
    sum(stats::dnorm(d$mod, mean = d$obs, sd = err[i], log = TRUE), na.rm = TRUE)
  }, numeric(1L))

  sum(ll, na.rm = TRUE)
}
