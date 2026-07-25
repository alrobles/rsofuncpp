# C++17 time-series P-model wrappers.
#
# These wrappers mirror run_pmodel_bysite() / runread_pmodel() but dispatch
# to the compiled C++17 backend run_pmodel_cpp_bysite_impl(). The pre-processing
# (steering defaults, forcing matrix assembly, tc_home, PFT activation) matches
# .run_pmodel_r_bysite() so the outputs are numerically identical.

#' Run the C++17 P-model for a single site
#'
#' C++17 backend equivalent of \code{\link{run_pmodel_bysite}}, matching the
#' semantics of \code{rsofun::run_pmodel_f_bysite()}.
#'
#' @param sitename Site name.
#' @param params_siml Simulation parameters (list or one-row data frame).
#' @param site_info Site meta information (list or one-row data frame).
#' @param forcing Daily forcing data frame.
#' @param params_modl Model parameters list.
#' @param makecheck Logical.
#' @param verbose Logical.
#' @return A data frame with daily output (23 columns).
#' @export
run_pmodel_cpp_bysite <- function(
    sitename,
    params_siml,
    site_info,
    forcing,
    params_modl,
    makecheck = TRUE,
    verbose = TRUE
) {
  checkmate::assert_string(sitename)
  checkmate::assert_flag(makecheck)
  checkmate::assert_flag(verbose)
  checkmate::assert_data_frame(forcing, min.rows = 1L)
  checkmate::assert_list(params_modl, names = "named")
  checkmate::assert_names(
    names(params_modl),
    must.include = c(
      "kphio", "kphio_par_a", "kphio_par_b",
      "soilm_thetastar", "soilm_betao",
      "beta_unitcostratio", "rd_to_vcmax",
      "tau_acclim", "kc_jmax"
    )
  )

  if (is.data.frame(params_siml)) {
    checkmate::assert_data_frame(params_siml, nrows = 1L)
  } else {
    checkmate::assert_list(params_siml, names = "named")
  }

  if (is.data.frame(site_info)) {
    checkmate::assert_data_frame(site_info, nrows = 1L)
  } else {
    checkmate::assert_list(site_info, names = "named")
  }

  # Coerce one-row data frames to scalar lists
  if (is.data.frame(params_siml)) {
    params_siml <- lapply(as.list(params_siml[1L, , drop = FALSE]), function(x) x[[1L]])
  }
  if (is.data.frame(site_info)) {
    site_info <- lapply(as.list(site_info[1L, , drop = FALSE]), function(x) x[[1L]])
  }

  if (is.null(params_siml$secs_per_tstep)) params_siml$secs_per_tstep <- 86400L
  if (is.null(params_siml$outdt)) params_siml$outdt <- 1L

  in_ppfd <- !any(is.na(forcing$ppfd))

  n <- nrow(forcing)
  ndayyear <- 365L
  if (n %% ndayyear != 0) stop("forcing rows must be a multiple of 365")
  nyeartrend <- as.integer(n / ndayyear)

  if (is.null(params_siml$spinupyears)) params_siml$spinupyears <- 0L
  if (is.null(params_siml$recycle)) params_siml$recycle <- 1L
  if (is.null(params_siml$firstyeartrend)) {
    params_siml$firstyeartrend <- as.integer(format(min(forcing$date), "%Y"))
  }
  if (is.null(params_siml$spinup)) params_siml$spinup <- params_siml$spinupyears > 0L
  if (is.null(params_siml$nyeartrend)) params_siml$nyeartrend <- nyeartrend

  spinupyears    <- as.integer(params_siml$spinupyears)
  recycle        <- as.integer(params_siml$recycle)
  firstyeartrend <- as.integer(params_siml$firstyeartrend)
  do_spinup      <- as.logical(params_siml$spinup)
  runyears       <- as.integer(spinupyears + as.integer(params_siml$nyeartrend))

  # tc_home: mean of the yearly warmest-month mean of daily tmax.
  # This matches rsofun::run_pmodel_f_bysite() and is used in
  # .calc_ftemp_inst_jmax() / photosynthesis.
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

  # Optional forcing columns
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

  forcing_features <- c(
    "temp", "rain", "vpd", "ppfd", "netrad", "fsun", "snow",
    "co2", "fapar", "patm", "tmin", "tmax", "d13c_atm"
  )
  force_mat <- as.matrix(forcing[, forcing_features, drop = FALSE])
  dimnames(force_mat) <- NULL
  storage.mode(force_mat) <- "double"

  # PFT activation
  fpc_grid_prescr <- 0.0
  c3 <- TRUE; c4 <- FALSE; grass <- TRUE; tree <- FALSE
  if (isTRUE(params_siml$lgr3)) {
    fpc_grid_prescr <- 1.0
    grass <- TRUE; c3 <- TRUE; c4 <- FALSE; tree <- FALSE
  } else if (isTRUE(params_siml$lgr4)) {
    fpc_grid_prescr <- 1.0
    grass <- TRUE; c3 <- FALSE; c4 <- TRUE; tree <- FALSE
  } else if (any(isTRUE(params_siml$ltre), isTRUE(params_siml$ltne),
                 isTRUE(params_siml$ltrd), isTRUE(params_siml$ltnd))) {
    fpc_grid_prescr <- 1.0
    tree <- TRUE; c3 <- TRUE; c4 <- FALSE; grass <- FALSE
  }

  par <- as.numeric(c(
    params_modl$kphio,
    params_modl$kphio_par_a,
    params_modl$kphio_par_b,
    params_modl$soilm_thetastar,
    params_modl$soilm_betao,
    params_modl$beta_unitcostratio,
    params_modl$rd_to_vcmax,
    params_modl$tau_acclim,
    params_modl$kc_jmax
  ))

  ddf <- .init_dates_dataframe_r(firstyeartrend, firstyeartrend + nyeartrend - 1L)

  run_pmodel_cpp_bysite_impl(
    force_mat       = force_mat,
    lat             = as.numeric(site_info$lat),
    elv             = as.numeric(site_info$elv),
    whc             = as.numeric(site_info$whc),
    par             = par,
    tc_home         = as.numeric(tc_home),
    in_ppfd         = in_ppfd,
    fpc_grid_prescr = as.numeric(fpc_grid_prescr),
    c3              = c3,
    c4              = c4,
    grass           = grass,
    tree            = tree,
    spinupyears     = spinupyears,
    recycle         = recycle,
    do_spinup       = do_spinup,
    runyears        = runyears,
    date            = ddf$date,
    year_dec        = ddf$year_dec
  )
}

#' Read drivers and run the C++17 P-model
#'
#' C++17 backend equivalent of \code{\link{runread_pmodel}}, matching the
#' semantics of \code{rsofun::runread_pmodel_f()}.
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
runread_pmodel_cpp <- function(
    drivers,
    par,
    makecheck = TRUE,
    parallel = FALSE,
    ncores = 2L
) {
  checkmate::assert_flag(parallel)
  checkmate::assert_flag(makecheck)
  checkmate::assert_data_frame(drivers, min.rows = 1L)
  checkmate::assert_int(ncores, lower = 1L)
  checkmate::assert_names(
    names(drivers),
    must.include = c("sitename", "params_siml", "site_info", "forcing")
  )
  checkmate::assert_list(par, names = "named")

  n <- nrow(drivers)
  if (parallel && n > 1L) {
    worker <- function(i) {
      run_pmodel_bysite(
        sitename    = drivers$sitename[i],
        params_siml = drivers$params_siml[[i]],
        site_info   = drivers$site_info[[i]],
        forcing     = drivers$forcing[[i]],
        params_modl = par,
        makecheck   = makecheck,
        verbose     = FALSE
      )
    }

    if (.Platform$OS.type == "windows") {
      cl <- parallel::makeCluster(ncores)
      on.exit(parallel::stopCluster(cl), add = TRUE)
      parallel::clusterCall(cl, function() library(rsofuncpp, quietly = TRUE))
      env <- environment()
      parallel::clusterExport(cl, c("drivers", "par", "makecheck"), envir = env)
      out_list <- parallel::parLapply(cl, seq_len(n), worker)
    } else {
      out_list <- parallel::mclapply(
        X         = seq_len(n),
        FUN       = worker,
        mc.cores  = ncores
      )
    }
  } else {
    out_list <- vector("list", n)
    for (i in seq_len(n)) {
      out_list[[i]] <- run_pmodel_cpp_bysite(
        sitename    = drivers$sitename[i],
        params_siml = drivers$params_siml[[i]],
        site_info   = drivers$site_info[[i]],
        forcing     = drivers$forcing[[i]],
        params_modl = par,
        makecheck   = makecheck,
        verbose     = FALSE
      )
    }
  }

  data.frame(
    sitename  = drivers$sitename,
    site_info = I(drivers$site_info),
    data      = I(out_list),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}
