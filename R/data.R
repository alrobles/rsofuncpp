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

#' BiomeE P-model example drivers
#'
#' Example input data for the BiomeE model using a P-model photosynthesis
#' driver, taken from the original \code{rsofun} package.
#'
#' @format A nested data frame with columns including \code{sitename},
#'   \code{site_info}, \code{params_siml}, \code{params_tile},
#'   \code{params_species}, \code{init_cohort}, \code{init_soil}, and
#'   \code{forcing}.
#' @source Stocker et al. (2020) \doi{10.5194/gmd-13-1545-2020}
"biomee_p_model_drivers"

#' BiomeE P-model example output
#'
#' Reference BiomeE output for the P-model driver example.
#'
#' @format A list of model outputs.
#' @source Stocker et al. (2020) \doi{10.5194/gmd-13-1545-2020}
"biomee_p_model_output"

#' BiomeE GS-Leuning example drivers
#'
#' Example input data for the BiomeE model using a GS-Leuning photosynthesis
#' driver.
#'
#' @format A nested data frame with columns including \code{sitename},
#'   \code{site_info}, \code{params_siml}, \code{params_tile},
#'   \code{params_species}, \code{init_cohort}, \code{init_soil}, and
#'   \code{forcing}.
#' @source Stocker et al. (2020) \doi{10.5194/gmd-13-1545-2020}
"biomee_gs_leuning_drivers"

#' BiomeE GS-Leuning example output
#'
#' Reference BiomeE output for the GS-Leuning driver example.
#'
#' @format A list of model outputs.
#' @source Stocker et al. (2020) \doi{10.5194/gmd-13-1545-2020}
"biomee_gs_leuning_output"

#' BiomeE P-model LULUC example drivers
#'
#' Example input data for the BiomeE model with land-use and land-cover change
#' (LULUC).
#'
#' @format A nested data frame with columns including \code{sitename},
#'   \code{site_info}, \code{params_siml}, \code{params_tile},
#'   \code{params_species}, \code{init_cohort}, \code{init_soil},
#'   \code{init_lu}, \code{luc_forcing}, and \code{forcing}.
#' @source Stocker et al. (2020) \doi{10.5194/gmd-13-1545-2020}
"biomee_p_model_luluc_drivers"

#' BiomeE P-model LULUC example output
#'
#' Reference BiomeE output for the P-model LULUC example.
#'
#' @format A list of model outputs.
#' @source Stocker et al. (2020) \doi{10.5194/gmd-13-1545-2020}
"biomee_p_model_luluc_output"

#' BiomeE example validation data
#'
#' Observed validation data for the BiomeE example site, taken from
#' the original \code{rsofun} package.
#'
#' @format A data frame with one row and columns:
#' \describe{
#'   \item{sitename}{Site identifier.}
#'   \item{data}{Nested validation data.}
#' }
#' @source Stocker et al. (2020) \doi{10.5194/gmd-13-1545-2020}
"biomee_validation"
