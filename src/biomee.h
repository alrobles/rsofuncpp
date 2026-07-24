#ifndef RSOFUNCPP_BIOMEE_H
#define RSOFUNCPP_BIOMEE_H

// ---------------------------------------------------------------------------
// BiomeE C++17 backend -- Stage 2 data model + deterministic core.
//
// This header defines the C++17 data model for the BiomeE ecosystem model,
// mirroring the Fortran derived types in rsofun's `md_interface_in_biomee`,
// `md_params_core`, `md_orgpool` and `md_cohort` so that the numerical core
// (cohort demography, allometry, GPP, soil water, soil biogeochemistry and
// land-use dynamics) can be ported incrementally and validated against the
// Stage 1 base-R reference `run_biomee_r_bysite()` (see R/run_biomee_bysite_r.R)
// and the bundled Fortran reference outputs.
//
// IMPORTANT (numerical parity): rsofun's Fortran core computes in single
// precision (default `real` == real32) and only casts to double (real64) when
// writing the output arrays; the bundled examples spin up for hundreds of
// years (e.g. 250 for biomee_p_model). Exact double-precision reproduction is
// therefore not attainable; validation uses the per-column scientific
// tolerances documented in tests/testthat/helper-biomee-compare.R (structural
// carbon ~1e-6..1e-2, nitrogen fluxes up to 0.04/0.085 relative), mirroring
// rsofun's own snapshot tests.
//
// Implemented so far (deterministic, self-contained, unit-tested):
//   * Input population (populate_* -> BiomeEInputs), matching the fixed
//     column orders in R/run_biomee_bysite_r.R prepare_* helpers.
//   * Species derived-parameter initialisation (init_pft_data /
//     init_derived_species_data): LAImax, underLAImax, SRA, alphaBM, Vmax,
//     LNA, CNleaf0, leafLS, root_frac[3], phenotype, alpha_L.
//   * Simulation steering (get_steering / get_cycleyear).
//   * Daily-temperature aggregation over sub-daily steps (md_sofunutils
//     aggregate) and per-year climate slicing (getclimate).
//   * Output array shapes/initialisation (NaN) and the year/steering driver
//     loop skeleton (run_biomee_bysite_impl).
//
// Not yet ported (see DESIGN.md and the PR description): the per-day ecosystem
// dynamics `biosphere_annual()` and its callees -- vegn_CNW_budget (GPP +
// water + respiration), daily/annual diagnostics, vegn_phenology,
// vegn_growth_EW (allocation), vegn_annual_starvation, vegn_nat_mortality,
// kill_old_grass, vegn_reproduction, relayer/reduce, soil biogeochemistry
// (SOMdecomposition), and the LULUC product-pool / aggregated-tile output.
//
// Output array shapes (per land unit), matching wrappersc.c biomee_f_C:
//   * daily tile   : n_daily        x 36
//   * annual tile  : n_annual       x 61
//   * annual cohort: 50 x n_annual_trans x 35
//   * aggregated   : n_annual       x 71   (LULUC only)
// ---------------------------------------------------------------------------

#include <array>
#include <cmath>
#include <string>
#include <vector>

namespace rsofuncpp {
namespace biomee {

// ---- Output layout constants (see wrappersc.c biomee_f_C) -----------------
constexpr int n_daily_tile_cols  = 36;
constexpr int n_annual_tile_cols = 61;
constexpr int n_cohort_cols      = 35;
constexpr int n_cohort_max       = 50;  // out_max_cohorts
constexpr int n_aggregated_cols  = 71;

// ---- Physical / structural constants (md_params_core, md_interface_in) ----
constexpr int    ndayyear     = 365;
constexpr int    nmonth       = 12;
constexpr double secs_per_day = 86400.0;
constexpr int    MAX_LEVELS   = 3;  // soil layers for water dynamics
// Thickness of soil layers (m): thksl = (/0.05, 0.45, 1.5/)
constexpr std::array<double, MAX_LEVELS> thksl = {0.05, 0.45, 1.5};
// c_LLS = 1 / LMAs, with LMAs = 0.035  (yr per kgC m-2)
constexpr double c_LLS       = 28.57143;
constexpr double PI_biomee   = 3.14159265359;
constexpr double kTkelvin    = 273.15;

// Days per month (md_params_core)
constexpr std::array<int, nmonth> ndaymonth = {31, 28, 31, 30, 31, 30,
                                               31, 31, 30, 31, 30, 31};

// Physical constants (md_params_core)
constexpr double kfFEC        = 2.04;      // umol/J (flux to energy conversion)
constexpr double kPo          = 101325.0;  // standard atmosphere, Pa
constexpr double kG           = 9.80665;   // gravitational acceleration, m/s2
constexpr double c_molmass    = 12.0107;   // g C / mol C
constexpr double n_molmass    = 14.0067;   // g N / mol N
constexpr double H2OLv0       = 2.501e6;   // latent heat H2O, J/kg
constexpr double DENS_H2O     = 1000.0;    // kg m-3
constexpr double mol_CO2      = 44.00995e-3; // molar mass of CO2, kg
constexpr double eps          = 9.999e-6;  // numerical imprecision allowed
constexpr double dummy        = -9999.0;   // arbitrary dummy value

// Photosynthesis / mortality method codes (see build_params_siml).
enum class PhotosynthMethod { gs_leuning = 1, pmodel = 2 };
enum class MortalityMethod {
  cstarvation = 1, growthrate = 2, dbh = 3, const_selfthin = 4, bal = 5
};

// Phenology / physiology status codes (md_cohort).
enum : int { LEAF_OFF = 0, LEAF_ON = 1, PT_C3 = 0, PT_C4 = 1 };

// ---- Simulation steering (md_params_core) ---------------------------------

// Static steering inputs (steering_parameters).
struct SteeringParameters {
  int  spinupyears        = 0;
  int  nyeartrend         = 0;
  int  firstyeartrend     = 0;
  int  recycle            = 1;
  bool do_spinup          = false;
  int  runyears           = 0;   // spinup + transient
  bool do_daily_reporting = false;
};

// Per-year steering state (outtype_steering).
struct SteeringState {
  int  year            = 0;
  int  climateyear     = 0;
  int  climateyear_idx = 0;  // 1-based (Fortran index)
  int  forcingyear     = 0;
  int  forcingyear_idx = 0;  // 1-based (Fortran index)
  int  outyear         = 0;
  bool spinup          = false;
  bool init            = true;
  bool finalize        = false;
  bool daily_reporting = false;
  int  daily_report_idx  = 0;  // 1-based day index into daily output
  bool cohort_reporting  = false;
  int  cohort_report_idx = 0;  // 1-based year index into cohort output
};

// ---- Input parameter structs (md_interface_in_biomee) ---------------------

// params_siml_biomee (see populate_params_siml + build_params_siml).
struct ParamsSiml {
  SteeringParameters steering;
  bool               do_U_shaped_mortality = false;
  bool               do_closedN_run        = false;
  int                steps_per_day         = 1;
  PhotosynthMethod   method_photosynth     = PhotosynthMethod::pmodel;
  MortalityMethod    method_mortality      = MortalityMethod::dbh;
  bool               do_daily_diagnostics  = true;
};

// site_info_biomee (prepare_site_info: lon, lat, elv, tc_home).
struct SiteInfo {
  double lon     = 0.0;
  double lat     = 0.0;
  double elv     = 0.0;
  double tc_home = 25.0;
};

// params_tile_biomee (prepare_params_tile: 19 values, in order).
struct ParamsTile {
  int    soiltype   = 3;
  double FLDCAP     = 0.0;
  double WILTPT     = 0.0;
  double K1         = 0.0;
  double K2         = 0.0;
  double K_nitrogen = 0.0;
  double MLmixRatio = 0.0;
  double etaN       = 0.0;
  double LMAmin     = 0.0;
  double fsc_fine   = 0.0;
  double fsc_wood   = 0.0;
  double GR_factor  = 0.0;
  double l_fract    = 0.0;
  double retransN   = 0.0;
  double f_initialBSW    = 0.0;
  double f_N_add         = 0.0;
  double tf_base         = 0.0;
  double par_mort        = 0.0;
  double par_mort_under  = 0.0;
};

// params_species_biomee. The first 55 fields are read from the input matrix in
// the prepare_params_species column order (see R/run_biomee_bysite_r.R); the
// remaining fields are DERIVED in init_pft_data / init_derived_species_data.
struct ParamsSpecies {
  // --- read directly (prepare_params_species column order) ---
  int    lifeform          = 1;  // 0 grass, 1 tree
  int    phenotype         = 0;  // 0 deciduous, 1 evergreen (may be overridden)
  int    pt                = 0;  // photosynthetic pathway (PT_C3 / PT_C4)
  double alpha_FR          = 0.0;
  double rho_FR            = 0.0;
  double root_r            = 0.0;
  double root_zeta         = 0.0;
  double Kw_root           = 0.0;
  double leaf_size         = 0.0;
  double Vmax              = 0.0;  // overwritten by 0.02 * LNbase
  double Vannual           = 0.0;
  double wet_leaf_dreg     = 0.0;
  double m_cond            = 0.0;
  double alpha_phot        = 0.0;
  double gamma_L           = 0.0;
  double gamma_LN          = 0.0;
  double gamma_SW          = 0.0;
  double gamma_FR          = 0.0;
  double tk_crit           = 0.0;
  double tk_crit_on        = 0.0;
  double gdd_crit          = 0.0;
  double betaON            = 0.0;
  double betaOFF           = 0.0;
  double alphaHT           = 0.0;
  double thetaHT           = 0.0;
  double alphaCA           = 0.0;
  double thetaCA           = 0.0;
  double alphaBM           = 0.0;  // overwritten in init_pft_data
  double thetaBM           = 0.0;
  double seedlingsize      = 0.0;
  double maturalage        = 0.0;
  double v_seed            = 0.0;
  double mortrate_d_c      = 0.0;
  double mortrate_d_u      = 0.0;
  double LMA               = 0.0;
  double leafLS            = 0.0;  // overwritten as c_LLS * LMA
  double LNbase            = 0.0;
  double CNleafsupport     = 0.0;
  double rho_wood          = 0.0;
  double taperfactor       = 0.0;
  // params_species(41) lAImax is intentionally skipped (overridden).
  double tauNSC            = 0.0;
  double fNSNmax           = 0.0;
  double phiCSA            = 0.0;
  double CNleaf0           = 0.0;  // overwritten
  double CNsw0             = 0.0;
  double CNwood0           = 0.0;
  double CNroot0           = 0.0;
  double CNseed0           = 0.0;
  double NfixRate0         = 0.0;
  double NfixCost0         = 0.0;
  double internal_gap_frac = 0.0;
  double kphio             = 0.0;
  double phiRL             = 0.0;
  double LAI_light         = 0.0;

  // --- derived (init_pft_data / init_derived_species_data) ---
  double alpha_L    = 0.0;
  double LNA        = 0.0;
  double SRA        = 0.0;
  double LAImax     = 0.0;
  double underLAImax = 0.0;
  double prob_g     = 1.0;
  double prob_e     = 1.0;
  std::array<double, MAX_LEVELS> root_frac = {0.0, 0.0, 0.0};

  // Compute derived species data (mirrors init_pft_data +
  // init_derived_species_data). Idempotent given the 55 input fields.
  void init_derived();
};

// init_cohort_biomee (prepare_init_cohorts column order).
struct InitCohort {
  int    species  = 1;
  double density  = 0.0;
  double bl       = 0.0;
  double br       = 0.0;
  double bsw      = 0.0;
  double bHW      = 0.0;
  double seedC    = 0.0;
  double nsc      = 0.0;
  int    lu_index = 0;
};

// init_soil_biomee (prepare_init_soil column order).
struct InitSoil {
  double init_fast_soil_C = 0.0;
  double init_slow_soil_C = 0.0;
  double init_Nmineral    = 0.0;
  double N_input          = 0.0;
};

// init_lu_biomee (prepare_init_lu column order).
struct InitLu {
  std::string name;
  double fraction                 = 1.0;
  bool   vegetated                = true;
  double extra_N_input            = 0.0;
  double extra_turnover_rate      = 0.0;
  double oxidized_litter_fraction = 0.0;
};

// One forcing time step (prepare_forcing column order).
struct ForcingStep {
  double ppfd     = 0.0;  // umol m-2 s-1
  double temp     = 0.0;  // deg C
  double vpd      = 0.0;  // Pa
  double rain     = 0.0;  // kg H2O m-2 s-1
  double wind     = 0.0;  // m s-1
  double patm     = 0.0;  // Pa
  double co2      = 0.0;  // ppm
  double d13c_atm = -8.4;
};

// Processed climate for one fast time step (md_forcing_biomee climate_type).
struct ClimateStep {
  double ppfd      = 0.0;   // umol m-2 s-1
  double radiation = 0.0;   // W m-2
  double TairK     = 0.0;   // K
  double TairC     = 0.0;   // deg C
  double vpd       = 0.0;   // Pa
  double rain      = 0.0;   // kg H2O m-2 s-1
  double windU     = 0.0;   // m s-1
  double P_air     = 0.0;   // Pa
  double CO2       = 0.0;   // mol CO2 / mol dry air
  double RH        = 0.0;   // fraction < 1
  double d13c_atm  = -8.4;
};

// ---- Material pools (md_orgpool) ------------------------------------------
struct OrgPool {
  double c12 = 0.0;
  double d13 = -9999.0;
  double n14 = 0.0;

  static OrgPool add(const OrgPool& a, const OrgPool& b);
  static OrgPool sub(const OrgPool& a, const OrgPool& b);
  static OrgPool scale(const OrgPool& p, double k);
  static OrgPool scale_div(const OrgPool& p, double k);

  // In-place additions (md_orgpool member procedures).
  void add_carbon(double delta, double signature) {
    const double new_c12 = c12 + delta;
    d13 = (d13 * c12 + signature * delta) / new_c12;
    c12 = new_c12;
  }
  void add_c12(double delta) { c12 += delta; }
  void add_n14(double delta) { n14 += delta; }
};

inline OrgPool operator+(const OrgPool& a, const OrgPool& b) { return OrgPool::add(a, b); }
inline OrgPool operator-(const OrgPool& a, const OrgPool& b) { return OrgPool::sub(a, b); }
inline OrgPool operator*(const OrgPool& p, double k)          { return OrgPool::scale(p, k); }
inline OrgPool operator*(double k, const OrgPool& p)          { return OrgPool::scale(p, k); }
inline OrgPool operator/(const OrgPool& p, double k)          { return OrgPool::scale_div(p, k); }

// ---- Common fluxes (md_common_fluxes) -------------------------------------
struct CommonFluxes {
  double Trsp     = 0.0;
  double GPP      = 0.0;
  double Resp     = 0.0;
  double Nup      = 0.0;
  double fixedN   = 0.0;
  double bigdelta = dummy;
  double d13c_gpp = dummy;

  double npp() const { return GPP - Resp; }

  void add(const CommonFluxes& delta, double scale = 1.0) {
    Trsp   += delta.Trsp   * scale;
    GPP    += delta.GPP    * scale;
    Resp   += delta.Resp   * scale;
    Nup    += delta.Nup    * scale;
    fixedN += delta.fixedN * scale;
    bigdelta = dummy;
    d13c_gpp = dummy;
  }
};

// ---- Cohort state (md_cohort) ---------------------------------------------
struct Cohort {
  // Metadata
  int layer       = 1;
  int firstlayer  = 0;
  int species     = 1;

  // Population structure
  double density   = 0.0;
  double deathrate = 0.0;
  double age       = 0.0;
  double topyear   = 0.0;

  // Biological prognostic variables
  double gdd       = 0.0;
  int    status    = LEAF_OFF;
  double leaf_age  = 0.0;

  // Organic pools (kg C tree-1)
  OrgPool pleaf, proot, psapw, pwood, pseed, plabl;

  // Nitrogen model related variables
  double bl_max = 0.0;
  double br_max = 0.0;

  // Fast, daily and annual fluxes
  CommonFluxes fast_fluxes;
  CommonFluxes daily_fluxes;
  CommonFluxes annual_fluxes;
  double resl = 0.0;
  double resr = 0.0;
  double C_growth = 0.0;
  double N_growth = 0.0;
  double resg = 0.0;
  double NPPleaf = 0.0;
  double NPProot = 0.0;
  double NPPwood = 0.0;
  double m_turnover = 0.0;

  // Water uptake
  std::array<double, MAX_LEVELS> WupL = {};

  // Memory variables
  double DBH_ys = 0.0;
  double BA_ys  = 0.0;

  // Pointer to species parameters (set during tile initialisation).
  const ParamsSpecies* sp_ = nullptr;

  // Accessors
  const ParamsSpecies& sp() const { return *sp_; }

  // Derived variables
  double NSNmax() const;
  double dbh() const;
  double height() const;
  double crownarea() const;
  double leafarea() const;
  double W_supply() const;
  double rootareaL(int level) const;  // level is 1-based (Fortran)
  double rootarea() const;
  double lai() const;
  double basal_area() const;
  double volume() const;
  double layerfrac() const;

  // Cohort interaction
  void merge_in(const Cohort& other);
  void reset_cohort();
  bool can_be_merged_with(const Cohort& other) const;

  // Initialisation
  void initialize_cohort_from_biomass();
  void init_bl_br();
};

// ---- Aggregate input container --------------------------------------------
struct BiomeEInputs {
  ParamsSiml                 params_siml;
  SiteInfo                   site_info;
  ParamsTile                 params_tile;
  std::vector<ParamsSpecies> params_species;
  std::vector<InitCohort>    init_cohort;
  InitSoil                   init_soil;
  std::vector<ForcingStep>   forcing;
  std::vector<InitLu>        init_lu;
  // luc_forcing: n_lu x n_lu x n_lu_tr_years (column-major from R as-array).
  std::vector<double>        luc_forcing;
  int                        n_lu_tr_years = 1;

  // Derived at populate time.
  int    steps_per_day = 1;
  int    ntstepsyear   = ndayyear;
  double dt_fast_yr    = 1.0 / ndayyear;
  double step_seconds  = secs_per_day;
};

// ---- Free functions (md_params_core) --------------------------------------
int           get_cycleyear(int year, int spinupyears, int recycle);
SteeringState get_steering(int year, const SteeringParameters& in);

// Aggregate a sub-daily series (length ndayyear*steps_per_day) into ndayyear
// daily means (md_sofunutils::aggregate).
std::vector<double> aggregate_daily(const std::vector<double>& sub,
                                    int steps_per_day);

// Extract one year of processed climate from the forcing vector
// (md_forcing_biomee::getclimate). climateyear_idx is 1-based and clamped to
// the available number of years in the forcing.
std::vector<ClimateStep> getclimate(const std::vector<ForcingStep>& forcing,
                                    int steps_per_day,
                                    int climateyear_idx);

// Relative humidity from vpd and temperature (deg C) (md_forcing_biomee).
inline double calc_rh_vpd(double vpd, double tc) {
  const double esat = 611.0 * std::exp((17.27 * tc) / (tc + 237.3));
  return 1.0 - (vpd / esat);
}

// ---- Planned single-site entry point --------------------------------------
// Fills the four output arrays (row-major, C-order per the layouts above) for
// a single-site run. Currently initialises them to NaN and runs the steering
// driver loop; the per-year ecosystem dynamics are not ported yet, so the
// returned arrays are placeholders (biomee_cpp_ready() == false).
void run_biomee_bysite_core(const BiomeEInputs& in,
                            int n_daily,
                            int n_annual,
                            int n_annual_trans,
                            std::vector<double>& out_daily_tile,
                            std::vector<double>& out_annual_tile,
                            std::vector<double>& out_annual_cohort,
                            std::vector<double>& out_aggregated);

}  // namespace biomee
}  // namespace rsofuncpp

#endif  // RSOFUNCPP_BIOMEE_H
