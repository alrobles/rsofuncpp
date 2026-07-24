#ifndef RSOFUNCPP_BIOMEE_H
#define RSOFUNCPP_BIOMEE_H

// ---------------------------------------------------------------------------
// BiomeE C++17 backend -- Stage 2 scaffold (work in progress).
//
// This header defines the C++17 data model for the BiomeE ecosystem model so
// that the Fortran core (cohort demography, allometry, soil biogeochemistry,
// land-use dynamics) can be ported incrementally and validated against the
// Stage 1 base-R reference `run_biomee_r_bysite()` (see R/run_biomee_bysite_r.R)
// and the bundled Fortran reference outputs.
//
// The numerical dynamics are NOT implemented yet: the public R API
// (run_biomee_bysite / runread_biomee) currently dispatches to the Stage 1 R
// reference, which delegates the core to rsofun's compiled `biomee_f_C`. Only
// once `run_biomee_bysite_impl()` reproduces the reference within tolerance
// will an Rcpp-exported `run_biomee_cpp_bysite()` be wired in.
//
// Input matrix column orders mirror the Fortran contract in rsofun's
// wrappersc.c / run_biomee_f_bysite.R (prepare_* helpers). Output array shapes
// (per land unit) are:
//   * daily tile   : n_daily        x 36
//   * annual tile  : n_annual       x 61
//   * annual cohort: 50 x n_annual_trans x 35
//   * aggregated   : n_annual       x 71   (LULUC only)
// ---------------------------------------------------------------------------

#include <vector>
#include <string>

namespace rsofuncpp {
namespace biomee {

// Output layout constants (see wrappersc.c biomee_f_C).
constexpr int n_daily_tile_cols   = 36;
constexpr int n_annual_tile_cols  = 61;
constexpr int n_cohort_cols       = 35;
constexpr int n_cohort_max        = 50;
constexpr int n_aggregated_cols   = 71;
constexpr int ndayyear            = 365;

// Photosynthesis / mortality method codes (see build_params_siml).
enum class PhotosynthMethod { gs_leuning = 1, pmodel = 2 };
enum class MortalityMethod {
  cstarvation = 1, growthrate = 2, dbh = 3, const_selfthin = 4, bal = 5
};

// Simulation parameters (row order of prepare_params_siml()).
struct ParamsSiml {
  bool   spinup                 = false;
  int    spinupyears            = 0;
  int    recycle                = 1;
  int    firstyeartrend         = 0;
  int    nyeartrend             = 0;
  int    steps_per_day          = 1;
  bool   do_U_shaped_mortality  = false;
  bool   do_closedN_run         = false;
  int    code_method_photosynth = 2;
  int    code_method_mortality  = 3;
  bool   do_daily_diagnostics   = true;
};

// Site meta info (prepare_site_info(): lon, lat, elv, tc_home).
struct SiteInfo {
  double lon     = 0.0;
  double lat     = 0.0;
  double elv     = 0.0;
  double tc_home = 25.0;
};

// One forcing time step (prepare_forcing() column order).
struct ForcingStep {
  double ppfd     = 0.0;
  double temp     = 0.0;
  double vpd      = 0.0;
  double rain     = 0.0;
  double wind     = 0.0;
  double patm     = 0.0;
  double co2      = 0.0;
  double d13c_atm = -8.4;
};

// Initial cohort specification (prepare_init_cohorts() column order).
struct InitCohort {
  double species = 0.0;
  double nindivs = 0.0;
  double bl      = 0.0;
  double br      = 0.0;
  double bsw     = 0.0;
  double bHW     = 0.0;
  double seedC   = 0.0;
  double nsc     = 0.0;
  double lu_index = 0.0;
};

// Initial soil pools (prepare_init_soil() column order).
struct InitSoil {
  double fast_soil_C = 0.0;
  double slow_soil_C = 0.0;
  double Nmineral    = 0.0;
  double N_input     = 0.0;
};

// Land-unit initial state (prepare_init_lu() column order).
struct InitLu {
  std::string name;
  double fraction                 = 1.0;
  bool   vegetated                = true;
  double extra_N_input            = 0.0;
  double extra_turnover_rate      = 0.0;
  double oxidized_litter_fraction = 0.0;
};

// Tile- and species-level parameters are passed as flat vectors in the fixed
// Fortran column order (prepare_params_tile(): 19 values; prepare_params_species():
// 57 values per species). Kept as vectors until the port needs named access.
struct BiomeEInputs {
  ParamsSiml               params_siml;
  SiteInfo                 site_info;
  std::vector<double>      params_tile;      // length 19
  std::vector<std::vector<double>> params_species;  // n_species x 57
  std::vector<InitCohort>  init_cohort;
  InitSoil                 init_soil;
  std::vector<ForcingStep> forcing;
  std::vector<InitLu>      init_lu;
  // luc_forcing: n_lu x n_lu x n_lu_tr_years, row-major flattened.
  std::vector<double>      luc_forcing;
  int                      n_lu_tr_years = 1;
};

// Planned entry point (not yet defined). Fills the four output arrays for the
// single-site run. Declared here to freeze the intended interface.
//
// void run_biomee_bysite_impl(const BiomeEInputs& in,
//                             std::vector<double>& out_daily_tile,
//                             std::vector<double>& out_annual_tile,
//                             std::vector<double>& out_annual_cohort,
//                             std::vector<double>& out_aggregated);

}  // namespace biomee
}  // namespace rsofuncpp

#endif  // RSOFUNCPP_BIOMEE_H
