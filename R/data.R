#' P-model example drivers
#'
#' Example input data for the P-model site-level time series, taken from
#' the original \code{rsofun} package.
#'
#' @format A data frame with one row and columns:
#' \describe{
#'   \item{sitename}{Site identifier.}
#'   \item{params_siml}{Simulation parameters (list column).}
#'   \item{site_info}{Site meta information (list column).}
#'   \item{forcing}{Daily forcing data frame (list column).}
#' }
#' @source Stocker et al. (2020) \doi{10.5194/gmd-13-1545-2020}
"p_model_drivers"

#' P-model example validation data
#'
#' Observed daily GPP and uncertainty for the example site, taken from
#' the original \code{rsofun} package.
#'
#' @format A data frame with one row and columns:
#' \describe{
#'   \item{sitename}{Site identifier.}
#'   \item{data}{Nested data frame with columns \code{date}, \code{gpp}, and
#'     \code{gpp_unc}.}
#' }
#' @source Stocker et al. (2020) \doi{10.5194/gmd-13-1545-2020}
"p_model_validation"
