// BiomeE C++17 backend -- fast-step GPP and soil-water processes.
//
// Translates the per-timestep photosynthesis and soil water routines from
// rsofun 5.1.0:
//   * md_gpp_biomee::gpp()           -> gpp()
//   * md_soil_biomee::water_supply_layer() -> water_supply_layer()
//   * md_soil_biomee::SoilWaterDynamicsLayer() -> SoilWaterDynamicsLayer()
//
// The P-model photosynthesis branch reuses the P-model math in src/pmodel.h.
// The gs_leuning branch is a stub (TODO) because the current driver focus is
// on the P-model BiomeE experiments.

#include "biomee.h"
#include "pmodel.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace rsofuncpp {
namespace biomee {

namespace {
namespace pmodel = rsofuncpp::pmodel;

// Saturated vapour pressure (Pa), T in deg C.
inline double calc_esat(double T) {
  return 610.78 * std::exp((17.27 * T) / (T + 237.3));
}

// P-model parameters used by the BiomeE gpp() wrapper.
struct ParamsGpp {
  static constexpr double beta = 146.0;
  static constexpr double tau_acclim = 30.0;
  static constexpr double rd_to_vcmax = 0.014;
  static constexpr double kc_jmax = 0.41;
  static constexpr double kphio = 0.05;
  static constexpr double kphio_par_a = 0.0;
  static constexpr double kphio_par_b = 25.0;
};

}  // namespace

// ---------------------------------------------------------------------------
// Canopy light absorption and photosynthesis (md_gpp_biomee::gpp)
// ---------------------------------------------------------------------------
void gpp(const ClimateStep& forcing, VegetationTile& vegn) {
  if (vegn.inputs == nullptr) return;

  const int n_cohorts = vegn.n_cohorts();
  if (n_cohorts == 0) return;

  constexpr double f_gap = 0.1;
  constexpr double kappa = 0.5;  // light extinction within the crown

  // 1-based layer arrays (Fortran nlayers_max layout).
  std::array<double, NLAYERS_MAX + 1> f_light{};
  std::array<double, NLAYERS_MAX + 1> LAIlayer{};
  std::array<double, NLAYERS_MAX> fapar_layer{};  // 1..NLAYERS_MAX-1 used
  std::vector<double> fapar_tree;
  fapar_tree.reserve(static_cast<size_t>(n_cohorts));

  // Canopy light absorption
  for (auto& cc : vegn.cohorts) {
    if (cc.layer >= 1 && cc.layer <= NLAYERS_MAX) {
      LAIlayer[cc.layer] += cc.leafarea() * cc.density / (1.0 - f_gap);
    }

    const double crownarea = cc.crownarea();
    double ftree = 0.0;
    if (crownarea > eps) {
      ftree = 1.0 - std::exp(-kappa * cc.leafarea() / crownarea);
    }
    fapar_tree.push_back(ftree);

    // Layer L contributes to the light attenuation for layer L+1.
    if (cc.layer >= 1 && cc.layer < NLAYERS_MAX) {
      fapar_layer[cc.layer] += ftree * crownarea * cc.density;
    }
  }

  f_light[1] = 1.0;
  for (int i = 2; i <= NLAYERS_MAX; ++i) {
    f_light[i] = f_light[i - 1] * (1.0 - fapar_layer[i - 1]);
  }

  const PhotosynthMethod method = vegn.inputs->params_siml.method_photosynth;

  if (method == PhotosynthMethod::gs_leuning) {
    // gs_leuning branch: water supply is needed by the photosynthesis scheme.
    // The actual gs_leuning() routine is not ported yet; keep the water supply
    // update so that transpiration diagnostics are consistent with the rest of
    // the model when the branch is integrated.
    water_supply_layer(vegn);

    int i = 0;
    for (auto& cc : vegn.cohorts) {
      (void)i;  // fapar_tree reserved for future gs_leuning use
      cc.fast_fluxes = CommonFluxes();
      cc.resl = 0.0;
      ++i;
    }
    return;
  }

  // ----------------- P-model branch -----------------
  DampendedForcing& d = vegn.dampen;

  // Dampen slowly varying environmental variables for Rubisco acclimation.
  if (!d.initialized) {
    d.co2  = forcing.CO2 * 1.0e6;
    d.temp = forcing.TairC;
    d.vpd  = forcing.vpd;
    d.patm = forcing.P_air;
    d.par  = forcing.radiation;
    d.initialized = true;
  } else {
    d.co2  = pmodel::dampen_variability(forcing.CO2 * 1.0e6,
                                        ParamsGpp::tau_acclim, d.co2);
    d.temp = pmodel::dampen_variability(forcing.TairC,
                                        ParamsGpp::tau_acclim, d.temp);
    d.vpd  = pmodel::dampen_variability(forcing.vpd,
                                        ParamsGpp::tau_acclim, d.vpd);
    d.patm = pmodel::dampen_variability(forcing.P_air,
                                        ParamsGpp::tau_acclim, d.patm);
    d.par  = pmodel::dampen_variability(forcing.radiation,
                                        ParamsGpp::tau_acclim, d.par);
  }

  // Instantaneous temperature effect on quantum yield efficiency.
  const double kphio_temp = pmodel::calc_kphio_temp(
      forcing.TairC, false, ParamsGpp::kphio,
      ParamsGpp::kphio_par_a, ParamsGpp::kphio_par_b);

  int i = 0;
  for (auto& cc : vegn.cohorts) {
    if (cc.status == LEAF_ON && cc.layer >= 1 && cc.layer <= NLAYERS_MAX) {
      // Photosynthetically active radiation at the top of this cohort's crown
      // layer, mol m-2 s-1.
      const double par = f_light[cc.layer] * d.par * kfFEC * 1.0e-6;

      pmodel::PmodelResult out = pmodel::pmodel_core(
          d.temp, d.vpd, d.co2, par, d.patm,
          vegn.inputs->site_info.tc_home,
          kphio_temp, ParamsGpp::kphio_par_a, ParamsGpp::kphio_par_b,
          ParamsGpp::beta, ParamsGpp::kc_jmax,
          false, true, ParamsGpp::rd_to_vcmax);

      const double fapar = fapar_tree[i];
      const double crownarea = cc.crownarea();
      const double step_seconds = vegn.inputs->step_seconds;

      // Gross photosynthesis, kg C tree-1 step-1.
      cc.fast_fluxes.GPP = par * fapar * out.lue * crownarea *
                           step_seconds * 1.0e-3;

      // Leaf respiration, kg C tree-1 step-1.
      cc.resl = fapar * out.vcmax25 * ParamsGpp::rd_to_vcmax *
                pmodel::calc_ftemp_inst_rd(forcing.TairC) * crownarea *
                step_seconds * c_molmass * 1.0e-3;

      // Isotopic discrimination of recent assimilates.
      cc.fast_fluxes.bigdelta = pmodel::calc_bigdelta(
          out.chi, out.ca, out.gammastar);
      cc.fast_fluxes.d13c_gpp =
          (forcing.d13c_atm - cc.fast_fluxes.bigdelta) /
          (cc.fast_fluxes.bigdelta / 1000.0 + 1.0);
    }
    ++i;
  }
}

// ---------------------------------------------------------------------------
// Water supply for photosynthesis (md_soil_biomee::water_supply_layer)
// ---------------------------------------------------------------------------
void water_supply_layer(VegetationTile& vegn) {
  if (vegn.inputs == nullptr) return;

  const ParamsTile& pt = vegn.inputs->params_tile;
  const double step_seconds = vegn.inputs->step_seconds;

  std::array<double, MAX_LEVELS> freewater{};
  std::array<double, MAX_LEVELS> thetaS{};
  std::array<double, MAX_LEVELS> dpsiSR{};
  std::array<double, MAX_LEVELS> totWsup{};
  std::array<double, MAX_LEVELS> fWup{};

  for (int i = 0; i < MAX_LEVELS; ++i) {
    freewater[i] = std::max(0.0, (vegn.wcl[i] - pt.WILTPT) * thksl[i] * 1000.0);
    thetaS[i] = std::max(0.0,
                          (vegn.wcl[i] - pt.WILTPT) / (pt.FLDCAP - pt.WILTPT));
    dpsiSR[i] = 1.5 * 1.0e6 * thetaS[i] * thetaS[i];
  }

  // Potential water uptake per layer.
  for (auto& cc : vegn.cohorts) {
    const ParamsSpecies& sp = cc.sp();
    for (int i = 0; i < MAX_LEVELS; ++i) {
      cc.WupL[i] = cc.rootareaL(i + 1) * sp.Kw_root * dpsiSR[i] *
                   (step_seconds * h2o_molmass * 1.0e-3);
      totWsup[i] += cc.WupL[i] * cc.density;
    }
  }

  // Adjust uptake according to available water.
  for (int i = 0; i < MAX_LEVELS; ++i) {
    fWup[i] = 0.0;
    if (totWsup[i] > 0.0) {
      fWup[i] = std::min(0.25 * freewater[i] / totWsup[i], 1.0);
    }
  }

  for (auto& cc : vegn.cohorts) {
    for (int i = 0; i < MAX_LEVELS; ++i) {
      cc.WupL[i] *= fWup[i];
    }
  }
}

// ---------------------------------------------------------------------------
// Soil water dynamics (md_soil_biomee::SoilWaterDynamicsLayer)
// ---------------------------------------------------------------------------
void SoilWaterDynamicsLayer(const ClimateStep& forcing, VegetationTile& vegn) {
  if (vegn.inputs == nullptr) return;

  const ParamsTile& pt = vegn.inputs->params_tile;
  const double step_seconds = vegn.inputs->step_seconds;

  std::array<double, MAX_LEVELS> WaterBudgetL{};
  double LAI = 0.0;

  // Deduct transpiration and accumulate LAI.
  for (auto& cc : vegn.cohorts) {
    const double wsupply = cc.W_supply();
    if (wsupply > 0.0) {
      for (int i = 0; i < MAX_LEVELS; ++i) {
        WaterBudgetL[i] -= (cc.WupL[i] / wsupply) *
                           cc.fast_fluxes.Trsp * cc.density;
      }
    }
    LAI += cc.leafarea() * cc.density;
  }

  // Soil surface evaporation.
  constexpr double kappa = 0.75;
  const double Rsoilabs = forcing.radiation * std::exp(-kappa * LAI);

  const double TairK = forcing.TairK;
  const double TairC = forcing.TairC;
  const double rhocp = pmodel::cp * 1.0e3 * forcing.P_air * kMa * 1.0e-3 /
                       (kR * TairK);
  const double H2OLv = H2OLv0 - 2.365e3 * TairC;
  const double RH = forcing.RH;
  const double Dair = calc_esat(TairC) * (1.0 - RH);
  const double slope = (calc_esat(TairC + 0.1) - calc_esat(TairC)) / 0.1;
  const double psyc = forcing.P_air * pmodel::cp * 1.0e3 * kMa /
                      (H2OLv * h2o_molmass);
  const double rsoil = std::exp(8.206 - 4.255 * pt.FLDCAP);
  const double raero = 50.0 / (forcing.windU + 0.2);

  const double Esoil = (slope * Rsoilabs + rhocp * Dair / raero) /
                       (slope + psyc * (1.0 + rsoil / raero)) *
                       std::max(vegn.wcl[0], 0.0) / pt.FLDCAP;

  vegn.evap = std::min(Esoil / H2OLv * step_seconds,
                       0.2 * vegn.wcl[0] * thksl[0] * 1000.0);
  WaterBudgetL[0] -= vegn.evap;

  // Precipitation infiltration.
  double rainwater = forcing.rain * step_seconds;
  vegn.precp = rainwater;
  if (rainwater > 0.0) {
    for (int i = 0; i < MAX_LEVELS; ++i) {
      const double W_deficit = (pt.FLDCAP - vegn.wcl[i]) * thksl[i] * 1000.0;
      const double W_add = std::min(rainwater, W_deficit);
      rainwater -= W_add;
      WaterBudgetL[i] += W_add;
      if (rainwater <= 0.0) break;
    }
  }
  vegn.runoff = rainwater;

  // Update soil water content.
  for (int i = 0; i < MAX_LEVELS; ++i) {
    vegn.wcl[i] += WaterBudgetL[i] / (thksl[i] * 1000.0);
    if (vegn.wcl[i] < 0.0) vegn.wcl[i] = 0.0;
  }
}

}  // namespace biomee
}  // namespace rsofuncpp
