// BiomeE C++17 backend -- Stage 2 data model + deterministic core.
//
// This translation unit implements the deterministic, self-contained parts of
// the BiomeE model that have been ported so far (see biomee.h for the full
// status): input population, species derived-parameter initialisation,
// simulation steering, sub-daily -> daily temperature aggregation, and the
// output-array plumbing / driver-loop skeleton. The per-day ecosystem dynamics
// (biosphere_annual and callees) are not ported yet; run_biomee_bysite_impl()
// therefore returns NaN-initialised output arrays of the correct shape and
// biomee_cpp_ready() returns false so the public R dispatch stays on the
// validated Fortran-backed reference.
//
// All ported pieces mirror rsofun's Fortran core (md_interface_in_biomee,
// md_params_core, md_orgpool) and are exercised by tests/testthat against a
// base-R reimplementation of the same equations.

#include <Rcpp.h>

#include <cmath>
#include <limits>
#include <vector>

#include "biomee.h"

namespace rsofuncpp {
namespace biomee {

// ---- OrgPool operators (md_orgpool) ---------------------------------------

OrgPool OrgPool::add(const OrgPool& a, const OrgPool& b) {
  OrgPool r;
  r.c12 = a.c12 + b.c12;
  r.d13 = (a.d13 * a.c12 + b.d13 * b.c12) / (a.c12 + b.c12);
  r.n14 = a.n14 + b.n14;
  return r;
}

OrgPool OrgPool::sub(const OrgPool& a, const OrgPool& b) {
  OrgPool r;
  r.c12 = a.c12 - b.c12;
  r.d13 = a.d13;
  r.n14 = a.n14 - b.n14;
  return r;
}

OrgPool OrgPool::scale(const OrgPool& p, double k) {
  OrgPool r;
  r.c12 = p.c12 * k;
  r.d13 = p.d13;
  r.n14 = p.n14 * k;
  return r;
}

OrgPool OrgPool::scale_div(const OrgPool& p, double k) {
  OrgPool r;
  r.c12 = p.c12 / k;
  r.d13 = p.d13;
  r.n14 = p.n14 / k;
  return r;
}

// ---- Species derived parameters (init_pft_data / init_derived_species_data)

void ParamsSpecies::init_derived() {
  // init_pft_data
  LAImax      = std::max(0.5, LAI_light);
  underLAImax = std::min(LAImax, 1.2);
  SRA         = 2.0 / (root_r * rho_FR);
  alphaBM     = rho_wood * taperfactor * PI_biomee / 4.0 * alphaHT;
  Vmax        = 0.02 * LNbase;
  LNA         = LNbase + LMA / CNleafsupport;
  CNleaf0     = LMA / LNA;
  leafLS      = c_LLS * LMA;

  // init_derived_species_data: root vertical profile
  std::array<double, MAX_LEVELS + 1> rdepth = {0.0, 0.0, 0.0, 0.0};
  for (int j = 1; j <= MAX_LEVELS; ++j) {
    rdepth[j] = rdepth[j - 1] + thksl[j - 1];
    root_frac[j - 1] =
        std::exp(-rdepth[j - 1] / root_zeta) - std::exp(-rdepth[j] / root_zeta);
  }
  const double residual = std::exp(-rdepth[MAX_LEVELS] / root_zeta);
  for (int j = 1; j <= MAX_LEVELS; ++j) {
    root_frac[j - 1] += residual * thksl[j - 1] / rdepth[MAX_LEVELS];
  }

  phenotype = (leafLS > 1.0) ? 1 : 0;
  alpha_L   = 1.0 / leafLS * static_cast<double>(phenotype);
}

// ---- Steering (md_params_core) --------------------------------------------

int get_cycleyear(int year, int spinupyears, int recycle) {
  const int remainder       = spinupyears % recycle;
  const int first_cycleyear = recycle - remainder - 1;
  // Fortran modulo() returns a non-negative result for positive modulus.
  int m = (first_cycleyear + year) % recycle;
  if (m < 0) m += recycle;
  return m + 1;
}

SteeringState get_steering(int year, const SteeringParameters& in) {
  SteeringState s;
  s.year = year;

  if (in.do_spinup) {
    if (year <= in.spinupyears) {
      const int cycleyear = get_cycleyear(year, in.spinupyears, in.recycle);
      s.spinup          = true;
      s.climateyear     = cycleyear + in.firstyeartrend - 1;
      s.climateyear_idx = cycleyear;
      s.forcingyear     = in.firstyeartrend;
      s.forcingyear_idx = 1;
    } else {
      s.spinup          = false;
      s.climateyear_idx = year - in.spinupyears;
      s.climateyear     = s.climateyear_idx + in.firstyeartrend - 1;
      s.forcingyear     = s.climateyear;
      s.forcingyear_idx = s.climateyear_idx;
    }
    s.outyear = year + in.firstyeartrend - in.spinupyears - 1;
  } else {
    s.spinup          = false;
    s.climateyear     = year + in.firstyeartrend - 1;
    s.climateyear_idx = year;
    s.forcingyear     = s.climateyear;
    s.forcingyear_idx = s.climateyear_idx;
    s.outyear         = s.climateyear;
  }

  if (s.spinup) {
    s.daily_reporting  = false;
    s.cohort_reporting = false;
  } else {
    s.daily_reporting  = in.do_daily_reporting;
    s.cohort_reporting = true;
  }

  s.daily_report_idx  = (s.year - in.spinupyears - 1) * ndayyear + 1;
  s.cohort_report_idx = s.year - in.spinupyears;
  s.init              = (year == 1);
  s.finalize          = (year == in.runyears);
  return s;
}

// ---- Aggregation (md_sofunutils::aggregate) -------------------------------

std::vector<double> aggregate_daily(const std::vector<double>& sub,
                                    int steps_per_day) {
  std::vector<double> daily(ndayyear, 0.0);
  for (int d = 0; d < ndayyear; ++d) {
    double acc = 0.0;
    for (int k = 0; k < steps_per_day; ++k) {
      acc += sub[d * steps_per_day + k];
    }
    daily[d] = acc / static_cast<double>(steps_per_day);
  }
  return daily;
}

// ---- Forcing (md_forcing_biomee) ------------------------------------------

std::vector<ClimateStep> getclimate(const std::vector<ForcingStep>& forcing,
                                    int steps_per_day,
                                    int climateyear_idx) {
  const int ntstepsyear = ndayyear * steps_per_day;
  const int forcing_years = static_cast<int>(forcing.size()) / ntstepsyear;
  const int idx = std::max(1, std::min(climateyear_idx, forcing_years));
  const int idx_start = (idx - 1) * ntstepsyear;
  const int idx_end = idx_start + ntstepsyear;

  std::vector<ClimateStep> out;
  out.reserve(ntstepsyear);
  for (int i = idx_start; i < idx_end; ++i) {
    const ForcingStep& f = forcing[i];
    ClimateStep c;
    c.ppfd      = f.ppfd;
    c.TairC     = f.temp;
    c.TairK     = f.temp + kTkelvin;
    c.vpd       = f.vpd;
    c.rain      = f.rain;
    c.windU     = f.wind;
    c.P_air     = f.patm;
    c.CO2       = f.co2 * 1.0e-6;
    c.radiation = c.ppfd / (kfFEC * 1.0e-6);
    c.RH        = calc_rh_vpd(c.vpd, c.TairC);
    c.d13c_atm  = f.d13c_atm;
    out.push_back(c);
  }
  return out;
}

// ---- Driver loop skeleton --------------------------------------------------

void run_biomee_bysite_core(const BiomeEInputs& in,
                            int n_daily,
                            int n_annual,
                            int n_annual_trans,
                            std::vector<double>& out_daily_tile,
                            std::vector<double>& out_annual_tile,
                            std::vector<double>& out_annual_cohort,
                            std::vector<double>& out_aggregated) {
  const int n_lu = static_cast<int>(in.init_lu.size());
  const double nan = std::numeric_limits<double>::quiet_NaN();

  // Fortran initialises every output element to NaN before the run.
  out_daily_tile.assign(static_cast<size_t>(n_daily) * n_daily_tile_cols * n_lu,
                        nan);
  out_annual_tile.assign(
      static_cast<size_t>(n_annual) * n_annual_tile_cols * n_lu, nan);
  out_annual_cohort.assign(static_cast<size_t>(n_cohort_max) * n_annual_trans *
                               n_cohort_cols * n_lu,
                           nan);
  out_aggregated.assign(static_cast<size_t>(n_annual) * n_aggregated_cols, nan);

  // Aggregated landscape: fractional LU tiles + product pools.
  AggregatedTile aggregat;
  aggregat.set_inputs(&in);
  aggregat.initialize();

  const SteeringParameters& steer = in.params_siml.steering;
  for (int yr = 1; yr <= steer.runyears; ++yr) {
    const SteeringState st = get_steering(yr, steer);

    const std::vector<ClimateStep> climate =
        getclimate(in.forcing, in.steps_per_day, st.climateyear_idx);

    // LULUC transitions (single-LU case is a no-op).
    OrgPool export_luc;
    if (!st.spinup && st.forcingyear_idx <= in.n_lu_tr_years && n_lu > 1) {
      std::vector<double> luc_year(n_lu * n_lu, 0.0);
      for (int i = 0; i < n_lu; ++i) {
        for (int j = 0; j < n_lu; ++j) {
          const size_t idx = static_cast<size_t>(st.forcingyear_idx - 1) * n_lu * n_lu +
                             static_cast<size_t>(j) * n_lu + i;
          if (idx < in.luc_forcing.size()) {
            luc_year[j * n_lu + i] = in.luc_forcing[idx];
          }
        }
      }
      export_luc = aggregat.update_lu_fractions(luc_year);
    }
    aggregat.prod_pools.update(export_luc);

    for (int lu = 0; lu < n_lu; ++lu) {
      if (aggregat.tiles[lu].non_empty()) {
        biosphere_annual(st, climate, aggregat.tiles[lu].vegn);
      }
    }

    aggregat.populate_outarrays(st.year, out_aggregated, out_annual_tile);

    if (st.cohort_reporting) {
      aggregat.populate_outcohorts(st.cohort_report_idx, out_annual_cohort);
    }
    if (st.daily_reporting && n_daily > 0) {
      aggregat.populate_outdaily(st.daily_report_idx, out_daily_tile);
    }
  }

  aggregat.shut_down();
}

// ---- Rcpp population helpers ----------------------------------------------

namespace {

BiomeEInputs populate_inputs(const Rcpp::NumericMatrix& params_siml,
                             const Rcpp::NumericMatrix& site_info,
                             const Rcpp::NumericMatrix& params_tile,
                             const Rcpp::NumericMatrix& params_species,
                             const Rcpp::NumericMatrix& init_cohort,
                             const Rcpp::NumericMatrix& init_soil,
                             const Rcpp::NumericMatrix& forcing,
                             const Rcpp::NumericMatrix& init_lu,
                             const std::vector<std::string>& lu_names,
                             int n_lu_tr_years) {
  BiomeEInputs in;

  // params_siml (prepare_params_siml column order + steering).
  ParamsSiml& ps = in.params_siml;
  const bool do_spinup      = params_siml(0, 0) != 0.0;
  ps.steering.spinupyears   = static_cast<int>(params_siml(0, 1));
  ps.steering.recycle       = static_cast<int>(params_siml(0, 2));
  ps.steering.firstyeartrend = static_cast<int>(params_siml(0, 3));
  ps.steering.nyeartrend    = static_cast<int>(params_siml(0, 4));
  ps.steps_per_day          = static_cast<int>(params_siml(0, 5));
  ps.do_U_shaped_mortality  = params_siml(0, 6) != 0.0;
  ps.do_closedN_run         = params_siml(0, 7) != 0.0;
  ps.method_photosynth =
      (static_cast<int>(params_siml(0, 8)) == 1) ? PhotosynthMethod::gs_leuning
                                                 : PhotosynthMethod::pmodel;
  ps.method_mortality =
      static_cast<MortalityMethod>(static_cast<int>(params_siml(0, 9)));
  ps.do_daily_diagnostics = params_siml(0, 10) != 0.0;
  ps.steering.do_spinup = do_spinup;
  if (do_spinup) {
    ps.steering.runyears =
        ps.steering.nyeartrend + ps.steering.spinupyears;
  } else {
    ps.steering.runyears    = ps.steering.nyeartrend;
    ps.steering.spinupyears = 0;
  }
  ps.steering.do_daily_reporting = ps.do_daily_diagnostics;

  in.steps_per_day = ps.steps_per_day;
  in.ntstepsyear   = ps.steps_per_day * ndayyear;
  in.dt_fast_yr    = 1.0 / in.ntstepsyear;
  in.step_seconds  = secs_per_day / ps.steps_per_day;

  // site_info (lon, lat, elv, tc_home).
  in.site_info.lon     = site_info(0, 0);
  in.site_info.lat     = site_info(0, 1);
  in.site_info.elv     = site_info(0, 2);
  in.site_info.tc_home = site_info(0, 3);

  // params_tile (19 values in order).
  ParamsTile& pt = in.params_tile;
  pt.soiltype   = static_cast<int>(params_tile(0, 0));
  pt.FLDCAP     = params_tile(0, 1);
  pt.WILTPT     = params_tile(0, 2);
  pt.K1         = params_tile(0, 3);
  pt.K2         = params_tile(0, 4);
  pt.K_nitrogen = params_tile(0, 5);
  pt.MLmixRatio = params_tile(0, 6);
  pt.etaN       = params_tile(0, 7);
  pt.LMAmin     = params_tile(0, 8);
  pt.fsc_fine   = params_tile(0, 9);
  pt.fsc_wood   = params_tile(0, 10);
  pt.GR_factor  = params_tile(0, 11);
  pt.l_fract    = params_tile(0, 12);
  pt.retransN   = params_tile(0, 13);
  pt.f_initialBSW   = params_tile(0, 14);
  pt.f_N_add        = params_tile(0, 15);
  pt.tf_base        = params_tile(0, 16);
  pt.par_mort       = params_tile(0, 17);
  pt.par_mort_under = params_tile(0, 18);

  // params_species (prepare_params_species column order).
  const int n_sp = params_species.nrow();
  in.params_species.resize(n_sp);
  for (int i = 0; i < n_sp; ++i) {
    ParamsSpecies& sp = in.params_species[i];
    sp.lifeform      = static_cast<int>(params_species(i, 0));
    sp.phenotype     = static_cast<int>(params_species(i, 1));
    sp.pt            = static_cast<int>(params_species(i, 2));
    sp.alpha_FR      = params_species(i, 3);
    sp.rho_FR        = params_species(i, 4);
    sp.root_r        = params_species(i, 5);
    sp.root_zeta     = params_species(i, 6);
    sp.Kw_root       = params_species(i, 7);
    sp.leaf_size     = params_species(i, 8);
    sp.Vmax          = params_species(i, 9);
    sp.Vannual       = params_species(i, 10);
    sp.wet_leaf_dreg = params_species(i, 11);
    sp.m_cond        = params_species(i, 12);
    sp.alpha_phot    = params_species(i, 13);
    sp.gamma_L       = params_species(i, 14);
    sp.gamma_LN      = params_species(i, 15);
    sp.gamma_SW      = params_species(i, 16);
    sp.gamma_FR      = params_species(i, 17);
    sp.tk_crit       = params_species(i, 18);
    sp.tk_crit_on    = params_species(i, 19);
    sp.gdd_crit      = params_species(i, 20);
    sp.betaON        = params_species(i, 21);
    sp.betaOFF       = params_species(i, 22);
    sp.alphaHT       = params_species(i, 23);
    sp.thetaHT       = params_species(i, 24);
    sp.alphaCA       = params_species(i, 25);
    sp.thetaCA       = params_species(i, 26);
    sp.alphaBM       = params_species(i, 27);
    sp.thetaBM       = params_species(i, 28);
    sp.seedlingsize  = params_species(i, 29);
    sp.maturalage    = params_species(i, 30);
    sp.v_seed        = params_species(i, 31);
    sp.mortrate_d_c  = params_species(i, 32);
    sp.mortrate_d_u  = params_species(i, 33);
    sp.LMA           = params_species(i, 34);
    sp.leafLS        = params_species(i, 35);
    sp.LNbase        = params_species(i, 36);
    sp.CNleafsupport = params_species(i, 37);
    sp.rho_wood      = params_species(i, 38);
    sp.taperfactor   = params_species(i, 39);
    // column 40 (lAImax) intentionally skipped (overridden).
    sp.tauNSC        = params_species(i, 41);
    sp.fNSNmax       = params_species(i, 42);
    sp.phiCSA        = params_species(i, 43);
    sp.CNleaf0       = params_species(i, 44);
    sp.CNsw0         = params_species(i, 45);
    sp.CNwood0       = params_species(i, 46);
    sp.CNroot0       = params_species(i, 47);
    sp.CNseed0       = params_species(i, 48);
    sp.NfixRate0     = params_species(i, 49);
    sp.NfixCost0     = params_species(i, 50);
    sp.internal_gap_frac = params_species(i, 51);
    sp.kphio         = params_species(i, 52);
    sp.phiRL         = params_species(i, 53);
    sp.LAI_light     = params_species(i, 54);
    sp.init_derived();
  }

  // init_cohort (prepare_init_cohorts column order).
  const int n_ic = init_cohort.nrow();
  in.init_cohort.resize(n_ic);
  for (int i = 0; i < n_ic; ++i) {
    InitCohort& ic = in.init_cohort[i];
    ic.species  = static_cast<int>(init_cohort(i, 0));
    ic.density  = init_cohort(i, 1);
    ic.bl       = init_cohort(i, 2);
    ic.br       = init_cohort(i, 3);
    ic.bsw      = init_cohort(i, 4);
    ic.bHW      = init_cohort(i, 5);
    ic.seedC    = init_cohort(i, 6);
    ic.nsc      = init_cohort(i, 7);
    ic.lu_index = static_cast<int>(init_cohort(i, 8));
  }

  // init_soil.
  in.init_soil.init_fast_soil_C = init_soil(0, 0);
  in.init_soil.init_slow_soil_C = init_soil(0, 1);
  in.init_soil.init_Nmineral    = init_soil(0, 2);
  in.init_soil.N_input          = init_soil(0, 3);

  // forcing (prepare_forcing column order).
  const int nt = forcing.nrow();
  in.forcing.resize(nt);
  for (int i = 0; i < nt; ++i) {
    ForcingStep& f = in.forcing[i];
    f.ppfd     = forcing(i, 0);
    f.temp     = forcing(i, 1);
    f.vpd      = forcing(i, 2);
    f.rain     = forcing(i, 3);
    f.wind     = forcing(i, 4);
    f.patm     = forcing(i, 5);
    f.co2      = forcing(i, 6);
    f.d13c_atm = forcing(i, 7);
  }

  // init_lu (prepare_init_lu column order).
  const int n_lu = init_lu.nrow();
  in.init_lu.resize(n_lu);
  for (int i = 0; i < n_lu; ++i) {
    InitLu& lu = in.init_lu[i];
    lu.name = (i < static_cast<int>(lu_names.size())) ? lu_names[i] : "";
    lu.fraction                 = init_lu(i, 0);
    lu.vegetated                = init_lu(i, 1) != 0.0;
    lu.extra_N_input            = init_lu(i, 2);
    lu.extra_turnover_rate      = init_lu(i, 3);
    lu.oxidized_litter_fraction = init_lu(i, 4);
  }

  in.n_lu_tr_years = n_lu_tr_years;
  return in;
}

}  // anonymous namespace

}  // namespace biomee
}  // namespace rsofuncpp

// The Rcpp-exported functions live in the global namespace (Rcpp attributes).

// [[Rcpp::export]]
bool biomee_cpp_ready() {
  // Returns TRUE once run_biomee_bysite_impl() reproduces the Stage 1 reference
  // within the documented per-column tolerances. FALSE while the per-day
  // ecosystem dynamics (biosphere_annual and callees) remain unported.
  return false;
}

//' Compute BiomeE species derived parameters (C++ backend)
//'
//' Thin wrapper exposing the C++17 translation of rsofun's
//' \code{init_pft_data} / \code{init_derived_species_data}. Used by the
//' cross-language tests.
//'
//' @param params_species Numeric matrix (one species per row, 55 columns in
//'   the \code{prepare_params_species} order).
//' @return A numeric matrix, one row per species, with the derived columns
//'   \code{LAImax, underLAImax, SRA, alphaBM, Vmax, LNA, CNleaf0, leafLS,
//'   phenotype, alpha_L, root_frac1, root_frac2, root_frac3}.
//' @keywords internal
// [[Rcpp::export]]
Rcpp::NumericMatrix biomee_derived_species_cpp(
    Rcpp::NumericMatrix params_species) {
  using namespace rsofuncpp::biomee;
  const int n = params_species.nrow();
  Rcpp::CharacterVector cols = Rcpp::CharacterVector::create(
      "LAImax", "underLAImax", "SRA", "alphaBM", "Vmax", "LNA", "CNleaf0",
      "leafLS", "phenotype", "alpha_L", "root_frac1", "root_frac2",
      "root_frac3");
  Rcpp::NumericMatrix out(n, cols.size());
  Rcpp::colnames(out) = cols;
  for (int i = 0; i < n; ++i) {
    ParamsSpecies sp;
    sp.root_r        = params_species(i, 5);
    sp.rho_FR        = params_species(i, 4);
    sp.root_zeta     = params_species(i, 6);
    sp.alphaHT       = params_species(i, 23);
    sp.LMA           = params_species(i, 34);
    sp.LNbase        = params_species(i, 36);
    sp.CNleafsupport = params_species(i, 37);
    sp.rho_wood      = params_species(i, 38);
    sp.taperfactor   = params_species(i, 39);
    sp.LAI_light     = params_species(i, 54);
    sp.init_derived();
    out(i, 0)  = sp.LAImax;
    out(i, 1)  = sp.underLAImax;
    out(i, 2)  = sp.SRA;
    out(i, 3)  = sp.alphaBM;
    out(i, 4)  = sp.Vmax;
    out(i, 5)  = sp.LNA;
    out(i, 6)  = sp.CNleaf0;
    out(i, 7)  = sp.leafLS;
    out(i, 8)  = static_cast<double>(sp.phenotype);
    out(i, 9)  = sp.alpha_L;
    out(i, 10) = sp.root_frac[0];
    out(i, 11) = sp.root_frac[1];
    out(i, 12) = sp.root_frac[2];
  }
  return out;
}

//' Compute BiomeE simulation steering table (C++ backend)
//'
//' Thin wrapper exposing the C++17 translation of rsofun's
//' \code{get_steering} / \code{get_cycleyear} for every simulation year. Used
//' by the cross-language tests.
//'
//' @param spinupyears Integer number of spinup years.
//' @param nyeartrend Integer number of transient years.
//' @param firstyeartrend Integer AD year of the first transient year.
//' @param recycle Integer length of the climate recycling period.
//' @param do_spinup Logical; whether spinup is performed.
//' @param do_daily_reporting Logical; whether daily reporting is on.
//' @return A numeric matrix, one row per simulation year, with columns
//'   \code{year, climateyear, climateyear_idx, forcingyear, forcingyear_idx,
//'   outyear, spinup, daily_reporting, cohort_reporting, daily_report_idx,
//'   cohort_report_idx}.
//' @keywords internal
// [[Rcpp::export]]
Rcpp::NumericMatrix biomee_steering_cpp(int spinupyears, int nyeartrend,
                                        int firstyeartrend, int recycle,
                                        bool do_spinup,
                                        bool do_daily_reporting) {
  using namespace rsofuncpp::biomee;
  SteeringParameters in;
  in.spinupyears        = spinupyears;
  in.nyeartrend         = nyeartrend;
  in.firstyeartrend     = firstyeartrend;
  in.recycle            = recycle;
  in.do_spinup          = do_spinup;
  in.do_daily_reporting = do_daily_reporting;
  in.runyears = do_spinup ? (nyeartrend + spinupyears) : nyeartrend;
  if (!do_spinup) in.spinupyears = 0;

  Rcpp::CharacterVector cols = Rcpp::CharacterVector::create(
      "year", "climateyear", "climateyear_idx", "forcingyear",
      "forcingyear_idx", "outyear", "spinup", "daily_reporting",
      "cohort_reporting", "daily_report_idx", "cohort_report_idx");
  Rcpp::NumericMatrix out(in.runyears, cols.size());
  Rcpp::colnames(out) = cols;
  for (int yr = 1; yr <= in.runyears; ++yr) {
    const SteeringState s = get_steering(yr, in);
    const int r = yr - 1;
    out(r, 0)  = s.year;
    out(r, 1)  = s.climateyear;
    out(r, 2)  = s.climateyear_idx;
    out(r, 3)  = s.forcingyear;
    out(r, 4)  = s.forcingyear_idx;
    out(r, 5)  = s.outyear;
    out(r, 6)  = s.spinup ? 1.0 : 0.0;
    out(r, 7)  = s.daily_reporting ? 1.0 : 0.0;
    out(r, 8)  = s.cohort_reporting ? 1.0 : 0.0;
    out(r, 9)  = s.daily_report_idx;
    out(r, 10) = s.cohort_report_idx;
  }
  return out;
}

//' Run the BiomeE C++17 backend for a single site (Stage 2 scaffold)
//'
//' Populates the C++17 data model from the prepared input matrices and runs
//' the steering driver loop, returning the four output arrays in the same
//' shapes as rsofun's \code{biomee_f_C}. The per-day ecosystem dynamics are
//' not ported yet, so the arrays are NaN-initialised placeholders (see
//' \code{biomee_cpp_ready()}).
//'
//' @param params_siml,site_info,params_tile,params_species,init_cohort,init_soil,forcing,init_lu
//'   Prepared numeric matrices (see \code{R/run_biomee_bysite_r.R}
//'   \code{.biomee_prepare_*} helpers).
//' @param lu_names Character vector of land-unit names.
//' @param luc_forcing Numeric array (n_lu x n_lu x n_lu_tr_years).
//' @param n_daily,n_annual,n_annual_trans Output array dimensions.
//' @return A list of four arrays: daily tile, annual tile, annual cohorts,
//'   aggregated.
//' @keywords internal
// [[Rcpp::export]]
Rcpp::List run_biomee_bysite_impl(
    Rcpp::NumericMatrix params_siml, Rcpp::NumericMatrix site_info,
    Rcpp::NumericMatrix params_tile, Rcpp::NumericMatrix params_species,
    Rcpp::NumericMatrix init_cohort, Rcpp::NumericMatrix init_soil,
    Rcpp::NumericMatrix forcing, Rcpp::NumericMatrix init_lu,
    Rcpp::CharacterVector lu_names, Rcpp::NumericVector luc_forcing,
    int n_daily, int n_annual, int n_annual_trans) {
  using namespace rsofuncpp::biomee;

  std::vector<std::string> names;
  names.reserve(lu_names.size());
  for (R_xlen_t i = 0; i < lu_names.size(); ++i) {
    names.push_back(Rcpp::as<std::string>(lu_names[i]));
  }

  int n_lu_tr_years = 1;
  Rcpp::RObject dim = luc_forcing.attr("dim");
  if (!dim.isNULL()) {
    Rcpp::IntegerVector d(dim);
    if (d.size() >= 3) n_lu_tr_years = d[2];
  }

  BiomeEInputs in =
      populate_inputs(params_siml, site_info, params_tile, params_species,
                      init_cohort, init_soil, forcing, init_lu, names,
                      n_lu_tr_years);

  const int n_lu = static_cast<int>(in.init_lu.size());

  std::vector<double> dt, at, ac, ag;
  run_biomee_bysite_core(in, n_daily, n_annual, n_annual_trans, dt, at, ac, ag);

  // Wrap into R arrays with the shapes expected by the R output builders.
  Rcpp::NumericVector r_dt(dt.begin(), dt.end());
  r_dt.attr("dim") = Rcpp::IntegerVector::create(n_daily, n_daily_tile_cols,
                                                 n_lu);
  Rcpp::NumericVector r_at(at.begin(), at.end());
  r_at.attr("dim") = Rcpp::IntegerVector::create(n_annual, n_annual_tile_cols,
                                                 n_lu);
  Rcpp::NumericVector r_ac(ac.begin(), ac.end());
  r_ac.attr("dim") = Rcpp::IntegerVector::create(n_cohort_max, n_annual_trans,
                                                 n_cohort_cols, n_lu);
  Rcpp::NumericVector r_ag(ag.begin(), ag.end());
  r_ag.attr("dim") = Rcpp::IntegerVector::create(n_annual, n_aggregated_cols);

  return Rcpp::List::create(r_dt, r_at, r_ac, r_ag);
}
