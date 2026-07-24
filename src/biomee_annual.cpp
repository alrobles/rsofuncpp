// BiomeE C++17 backend -- daily/annual vegetation processes and fast-step
// orchestration (md_vegetation_processes_biomee / md_biosphere_biomee).
//
// The GPP and soil-water routines are currently stubbed; the real
// implementations are being ported in a sibling translation unit
// (biomee_gpp_soil.cpp / biomee_processes.cpp).  Keeping stubs here keeps the
// package buildable and lets the annual-process logic compile.

#include "biomee.h"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace rsofuncpp {
namespace biomee {

namespace {

// Helpers
inline double safe_div(double a, double b, double default_val = 0.0) {
  return (std::abs(b) > eps) ? a / b : default_val;
}

}  // anonymous namespace

// Forward declarations for functions with mutual dependencies.
void SOMdecomposition(VegetationTile& vegn);
void vegn_N_uptake(VegetationTile& vegn);

// ---- Fast-step GPP / water balance (STUBS - to be replaced by real core) ----

void gpp(const ClimateStep& /*forcing*/, VegetationTile& vegn) {
  // TODO: port md_gpp_biomee (pmodel and gs_leuning branches).
  for (auto& cc : vegn.cohorts) {
    cc.fast_fluxes.GPP = 0.0;
    cc.fast_fluxes.bigdelta = 20.0;  // permil, used for gs_leuning d13C
    cc.fast_fluxes.d13c_gpp = -28.0; // arbitrary placeholder
  }
}

void water_supply_layer(VegetationTile& vegn) {
  // TODO: port md_soil_biomee::water_supply_layer.
  if (vegn.inputs == nullptr) return;
  for (auto& cc : vegn.cohorts) {
    for (int i = 0; i < MAX_LEVELS; ++i) cc.WupL[i] = 0.0;
  }
}

void SoilWaterDynamicsLayer(const ClimateStep& c, VegetationTile& vegn) {
  // TODO: port full soil water balance.
  if (vegn.inputs != nullptr) {
    vegn.precp = c.rain * vegn.inputs->step_seconds; // kg m-2 step-1
  } else {
    vegn.precp = 0.0;
  }
  vegn.evap   = 0.0;
  vegn.runoff = 0.0;
  vegn.rh     = 0.0;
}

// ---- Autotrophic respiration (md_vegetation_processes_biomee) ----------------

void plant_respiration(Cohort& cc, double tairK, const BiomeEInputs* inputs) {
  if (inputs == nullptr || cc.sp_ == nullptr) return;
  const ParamsSpecies& sp = cc.sp();

  const double tf = std::exp(9000.0 * (1.0 / 298.16 - 1.0 / tairK));

  const double fnsc = 1.0;
  const double exp_acambium = 1.5;
  const double Acambium = PI_biomee * std::pow(cc.dbh(), exp_acambium) *
                          cc.height() * 1.2;

  cc.fast_fluxes.fixedN =
      fnsc * sp.NfixRate0 * cc.proot.c12 * tf * inputs->dt_fast_yr;
  const double r_Nfix = sp.NfixCost0 * cc.fast_fluxes.fixedN;

  const double r_stem =
      fnsc * sp.gamma_SW * Acambium * tf * inputs->dt_fast_yr;
  const double r_root =
      fnsc * sp.gamma_FR * cc.proot.n14 * tf * inputs->dt_fast_yr;

  cc.resr = r_root + r_Nfix;
  cc.fast_fluxes.Resp = cc.resl + r_stem + cc.resr;
}

// ---- Carbon/Nitrogen fetch for growth ---------------------------------------

void fetch_CN_for_growth(Cohort& cc, const BiomeEInputs* inputs) {
  if (inputs == nullptr || cc.sp_ == nullptr) return;
  const ParamsSpecies& sp = cc.sp();

  if (cc.status == LEAF_ON) {
    const double C_pull =
        std::max(cc.bl_max - cc.pleaf.c12, 0.0) +
        std::max(cc.br_max - cc.proot.c12, 0.0);
    const double N_pull =
        std::max(cc.bl_max - cc.pleaf.c12, 0.0) / sp.CNleaf0 +
        std::max(cc.br_max - cc.proot.c12, 0.0) / sp.CNroot0;
    const double C_push = cc.plabl.c12 / (ndayyear * sp.tauNSC);
    const double N_push = cc.plabl.n14 / (ndayyear * sp.tauNSC);

    cc.N_growth = std::min(std::max(0.02 * cc.plabl.n14, 0.0), N_pull + N_push);
    cc.C_growth = std::min(std::max(0.02 * cc.plabl.c12, 0.0), C_pull + C_push);
  } else {
    cc.C_growth = 0.0;
    cc.N_growth = 0.0;
    cc.resg = 0.0;
  }
}

// ---- Litter / turnover helpers ----------------------------------------------

void update_plant_pools(Cohort& cc, VegetationTile& vegn,
                        const OrgPool& dL, const OrgPool& dR,
                        const OrgPool& dStem) {
  if (vegn.inputs == nullptr || cc.sp_ == nullptr) return;
  const ParamsSpecies& sp = cc.sp();
  const ParamsTile& pt = vegn.inputs->params_tile;

  const OrgPool dtot = dL + dR + dStem;

  cc.pleaf = cc.pleaf - dL;
  cc.proot = cc.proot - dR;
  cc.psapw = cc.psapw - dStem;

  cc.NPPleaf -= pt.l_fract * dL.c12;
  cc.NPProot -= pt.l_fract * dR.c12;
  cc.NPPwood -= pt.l_fract * dStem.c12;

  cc.plabl.add_carbon(dtot.c12 * pt.l_fract, dtot.d13);
  cc.plabl.n14 += dtot.n14 * pt.retransN;

  const double dAleaf = safe_div(dL.c12, sp.LMA);
  const double dL_fine_c12 = dAleaf * pt.LMAmin;
  const double dL_fine_n14 = dAleaf * sp.LNbase;
  const double dL_coarse_c12 = dL.c12 - dL_fine_c12;
  const double dL_coarse_n14 = dL.n14 - dL_fine_n14;

  // Fine litter: roots + fine leaf fraction (remaining fraction, not retranslocated)
  const double fine_c12 = (dR.c12 + dL_fine_c12) * (1.0 - pt.l_fract);
  double fine_d13 = dR.d13;
  if ((dL_fine_c12 + dR.c12) > eps) {
    fine_d13 = (dR.c12 * dR.d13 + dL_fine_c12 * dL.d13) /
               (dL_fine_c12 + dR.c12);
  }
  const double fine_n14 = (dR.n14 + dL_fine_n14) * (1.0 - pt.retransN);

  // Coarse litter: stem + coarse leaf fraction
  const double coarse_c12 = (dStem.c12 + dL_coarse_c12) * (1.0 - pt.l_fract);
  double coarse_d13 = dStem.d13;
  if ((dL_coarse_c12 + dStem.c12) > eps) {
    coarse_d13 = (dStem.c12 * dStem.d13 + dL_coarse_c12 * dL.d13) /
                 (dL_coarse_c12 + dStem.c12);
  }
  const double coarse_n14 = (dStem.n14 + dL_coarse_n14) * (1.0 - pt.retransN);

  const OrgPool loss_fine(fine_c12, fine_d13, fine_n14);
  const OrgPool loss_coarse(coarse_c12, coarse_d13, coarse_n14);

  vegn.plant2soil(loss_coarse * cc.density, loss_fine * cc.density);
}

void Seasonal_fall(Cohort& cc, VegetationTile& vegn) {
  if (vegn.inputs == nullptr || cc.sp_ == nullptr) return;
  const ParamsSpecies& sp = cc.sp();

  if (cc.status == LEAF_OFF && cc.pleaf.c12 > 0.0) {
    constexpr double leaf_fall_rate = 0.05;  // per day
    constexpr double root_mort_rate = 0.025; // per day

    double dBL = std::min(leaf_fall_rate * cc.bl_max, cc.pleaf.c12);
    double dBR = std::min(root_mort_rate * cc.br_max, cc.proot.c12);
    double dBStem = 0.0;
    double dNStem = 0.0;

    if (sp.lifeform == 0) {  // grasses
      const double frac = (cc.pleaf.c12 > eps) ? std::min(1.0, dBL / cc.pleaf.c12) : 0.0;
      dBStem = frac * cc.psapw.c12;
      dNStem = frac * cc.psapw.n14;
    }

    const double dNL = (cc.pleaf.c12 > eps) ? dBL / cc.pleaf.c12 * cc.pleaf.n14 : 0.0;
    const double dNR = (cc.proot.c12 > eps) ? dBR / cc.proot.c12 * cc.proot.n14 : 0.0;

    update_plant_pools(cc, vegn,
                       OrgPool(dBL, cc.pleaf.d13, dNL),
                       OrgPool(dBR, cc.proot.d13, dNR),
                       OrgPool(dBStem, cc.psapw.d13, dNStem));
  }
}

void vegn_tissue_turnover(VegetationTile& vegn) {
  if (vegn.inputs == nullptr) return;

  for (auto& cc : vegn.cohorts) {
    if (cc.sp_ == nullptr) continue;
    const ParamsSpecies& sp = cc.sp();

    double alpha_L = sp.alpha_L;
    const double alpha_S = (sp.lifeform == 0) ? alpha_L : 0.0;

    const double dBL = cc.pleaf.c12 * alpha_L / ndayyear;
    const double dNL = cc.pleaf.n14 * alpha_L / ndayyear;
    const double dBStem = cc.psapw.c12 * alpha_S / ndayyear;
    const double dNStem = cc.psapw.n14 * alpha_S / ndayyear;
    const double dBR = cc.proot.c12 * sp.alpha_FR / ndayyear;
    const double dNR = cc.proot.n14 * sp.alpha_FR / ndayyear;

    update_plant_pools(cc, vegn,
                       OrgPool(dBL, cc.pleaf.d13, dNL),
                       OrgPool(dBR, cc.proot.d13, dNR),
                       OrgPool(dBStem, cc.psapw.d13, dNStem));

    cc.m_turnover += (1.0 - vegn.inputs->params_tile.l_fract) * dBStem;
  }
}

// ---- Fast-step CNW budget orchestration -------------------------------------

void vegn_CNW_budget(VegetationTile& vegn, const ClimateStep& c) {
  if (vegn.inputs == nullptr) return;

  gpp(c, vegn);
  SoilWaterDynamicsLayer(c, vegn);

  for (auto& cc : vegn.cohorts) {
    cc.age += vegn.inputs->dt_fast_yr;

    plant_respiration(cc, c.TairK, vegn.inputs);

    // Add growth respiration scaled from daily to time step
    cc.fast_fluxes.Resp += (cc.resg * vegn.inputs->step_seconds) / secs_per_day;
    cc.fast_fluxes.Resp *= vegn.inputs->params_tile.tf_base;

    const double npp = cc.fast_fluxes.npp();
    cc.plabl.add_carbon(npp, cc.fast_fluxes.d13c_gpp);
    cc.plabl.n14 += cc.fast_fluxes.fixedN;
  }

  SOMdecomposition(vegn);
  vegn_N_uptake(vegn);
}

// ---- Daily phenology ---------------------------------------------------------

void vegn_phenology(VegetationTile& vegn) {
  if (vegn.inputs == nullptr) return;

  bool do_relayer = false;

  // Update tile-level GDD and phenological temperature memory
  vegn.gdd += std::max(0.0, vegn.tk_daily - 278.15);
  vegn.tk_pheno = vegn.tk_pheno * 0.8 + vegn.tk_daily * 0.2;

  // Turn leaves ON for deciduous species / grasses
  for (auto& cc : vegn.cohorts) {
    if (cc.sp_ == nullptr) continue;
    const ParamsSpecies& sp = cc.sp();

    cc.gdd += std::max(0.0, vegn.tk_daily - 278.15);

    if (sp.phenotype == 1 && cc.status == LEAF_OFF) cc.status = LEAF_ON;

    const bool turn_on =
        (sp.phenotype == 0 && cc.status == LEAF_OFF &&
         cc.gdd > sp.gdd_crit && vegn.tk_pheno > sp.tk_crit_on &&
         (sp.lifeform != 0 || (sp.lifeform == 0 && cc.layer == 1)));

    if (turn_on) {
      cc.status = LEAF_ON;
      do_relayer = true;

      // Reset grass density and size at start of a growing season
      if (sp.lifeform == 0 && cc.age > 0.5) {
        const double ccNSC =
            (cc.plabl.c12 + cc.pleaf.c12 + cc.psapw.c12 + cc.pwood.c12 +
             cc.proot.c12 + cc.pseed.c12) * cc.density;
        const double ccNSN =
            (cc.plabl.n14 + cc.pleaf.n14 + cc.psapw.n14 + cc.pwood.n14 +
             cc.proot.n14 + cc.pseed.n14) * cc.density;

        double ccNSC_d13 = -9999.0;
        const double total_c = cc.plabl.c12 + cc.pleaf.c12 + cc.psapw.c12 +
                               cc.pwood.c12 + cc.proot.c12 + cc.pseed.c12;
        if (total_c > eps) {
          ccNSC_d13 =
              (cc.plabl.c12 * cc.plabl.d13 + cc.pleaf.c12 * cc.pleaf.d13 +
               cc.psapw.c12 * cc.psapw.d13 + cc.pwood.c12 * cc.pwood.d13 +
               cc.proot.c12 * cc.proot.d13 + cc.pseed.c12 * cc.pseed.d13) /
              total_c;
        }

        const ParamsTile& pt = vegn.inputs->params_tile;
        cc.density = std::min(ccNSC / sp.seedlingsize,
                              ccNSN / (sp.seedlingsize / sp.CNroot0));

        cc.psapw = OrgPool(
            pt.f_initialBSW * sp.seedlingsize, ccNSC_d13,
            cc.psapw.c12 / sp.CNsw0);
        cc.proot = OrgPool(
            0.25 * cc.psapw.c12, ccNSC_d13,
            cc.proot.c12 / sp.CNroot0);
        cc.pleaf = OrgPool();
        cc.pwood = OrgPool();
        cc.pseed = OrgPool();
        cc.plabl = (OrgPool(ccNSC, ccNSC_d13, ccNSN) / cc.density) -
                   (cc.pleaf + cc.psapw + cc.pwood + cc.proot + cc.pseed);

        cc.NPPleaf += cc.pleaf.c12;
        cc.NPProot += cc.proot.c12;
        cc.NPPwood += cc.psapw.c12 + cc.pwood.c12;

        cc.init_bl_br();
      }
    }
  }

  if (do_relayer) vegn.relayer();

  // Turn leaves OFF and leaf fall
  for (auto& cc : vegn.cohorts) {
    if (cc.sp_ == nullptr) continue;
    const ParamsSpecies& sp = cc.sp();

    const bool turn_off =
        (sp.phenotype == 0 && cc.status == LEAF_ON &&
         cc.gdd > sp.gdd_crit + 600.0 && vegn.tk_pheno < sp.tk_crit);

    if (turn_off) {
      cc.status = LEAF_OFF;
      cc.gdd = 0.0;
      vegn.gdd = 0.0;
    }

    Seasonal_fall(cc, vegn);
  }
}

// ---- Daily growth / allocation ----------------------------------------------

void vegn_growth_EW(VegetationTile& vegn) {
  if (vegn.inputs == nullptr) return;

  vegn_tissue_turnover(vegn);

  for (auto& cc : vegn.cohorts) {
    if (cc.sp_ == nullptr) continue;
    const ParamsSpecies& sp = cc.sp();
    const ParamsTile& pt = vegn.inputs->params_tile;

    if (cc.status == LEAF_ON) {
      cc.leaf_age += 1.0 / 365.0;

      fetch_CN_for_growth(cc, vegn.inputs);

      const double LF_deficit = std::max(0.0, cc.bl_max - cc.pleaf.c12);
      const double FR_deficit = std::max(0.0, cc.br_max - cc.proot.c12);
      double G_LFR = std::max(
          std::min(LF_deficit + FR_deficit, f_LFR_max * cc.C_growth), 0.0);

      double dBL = std::min(
          G_LFR,
          std::max(0.0,
                   (G_LFR * cc.bl_max + cc.bl_max * cc.proot.c12 -
                    cc.br_max * cc.pleaf.c12) /
                       (cc.bl_max + cc.br_max)));
      if ((G_LFR - dBL) > FR_deficit) dBL = G_LFR - FR_deficit;
      double dBR = G_LFR - dBL;

      double dSeed, dBSW;
      if (cc.layer == 1 && cc.age > sp.maturalage) {
        dSeed = sp.v_seed * (cc.C_growth - G_LFR);
        dBSW = (1.0 - sp.v_seed) * (cc.C_growth - G_LFR);
      } else {
        dSeed = 0.0;
        dBSW = cc.C_growth - G_LFR;
      }

      if (sp.lifeform == 0) {  // grasses
        dSeed += 0.15 * G_LFR;
        G_LFR = 0.85 * G_LFR;
        dBR = 0.85 * dBR;
        dBL = 0.85 * dBL;
      }

      double N_demand =
          dBL / sp.CNleaf0 + dBR / sp.CNroot0 + dSeed / sp.CNseed0 +
          dBSW / sp.CNsw0;

      // N limitation on allocation
      if (cc.N_growth < N_demand) {
        const double Nsupplyratio = std::max(0.0, std::min(1.0, cc.N_growth / N_demand));
        const double r_N_SD = (N_demand > eps) ? cc.N_growth / N_demand : 0.0;

        if (sp.lifeform > 0) {  // trees
          if (r_N_SD <= 1.0 && r_N_SD > 0.0) {
            dBSW = dBSW + (1.0 - r_N_SD) * (dBL + dBR + dSeed);
            dBR = r_N_SD * dBR;
            dBL = r_N_SD * dBL;
            dSeed = r_N_SD * dSeed;
          } else if (r_N_SD <= 0.0) {
            dBSW = cc.N_growth / sp.CNsw0;
            dBR = 0.0;
            dBL = 0.0;
            dSeed = 0.0;
          }
        } else {  // grasses
          dBR = Nsupplyratio * dBR;
          dBL = Nsupplyratio * dBL;
          dSeed = Nsupplyratio * dSeed;
          dBSW = Nsupplyratio * dBSW;
        }
      }

      // Update pools
      cc.pleaf.add_carbon(dBL, cc.plabl.d13);
      cc.proot.add_carbon(dBR, cc.plabl.d13);
      cc.psapw.add_carbon(dBSW, cc.plabl.d13);
      cc.pseed.add_carbon(dSeed, cc.plabl.d13);
      cc.plabl.add_c12(-dBR - dBL - dSeed - dBSW);

      if (cc.pleaf.c12 > eps) {
        cc.leaf_age = (1.0 - dBL / cc.pleaf.c12) * cc.leaf_age;
      }
      cc.resg = 0.5 * (dBR + dBL + dSeed + dBSW);

      cc.pleaf.n14 += dBL / sp.CNleaf0;
      cc.proot.n14 += dBR / sp.CNroot0;
      cc.pseed.n14 += dSeed / sp.CNseed0;
      cc.psapw.n14 += pt.f_N_add * cc.plabl.n14 +
                      (cc.N_growth - dBL / sp.CNleaf0 - dBR / sp.CNroot0 -
                       dSeed / sp.CNseed0);

      double extraN = std::max(0.0, cc.psapw.n14 - cc.psapw.c12 / sp.CNsw0);
      cc.psapw.n14 -= extraN;
      cc.plabl.n14 += extraN - pt.f_N_add * cc.plabl.n14 - cc.N_growth;
      cc.N_growth = 0.0;

      cc.NPPleaf += dBL;
      cc.NPProot += dBR;
      cc.NPPwood += dBSW;

      // Sapwood to heartwood conversion for woody plants
      if (sp.lifeform > 0) {
        const double CSAsw = cc.bl_max / sp.LMA * sp.phiCSA * cc.height();
        const double CSAwd = std::max(0.0, cc.basal_area() - CSAsw);
        const double DBHwd = 2.0 * std::sqrt(CSAwd / PI_biomee);
        const double BSWmax =
            sp.alphaBM *
            (std::pow(cc.dbh(), sp.thetaBM) - std::pow(DBHwd, sp.thetaBM));
        const double dBHW = std::max(cc.psapw.c12 - BSWmax, 0.0);
        const double dNS = (cc.psapw.c12 > eps) ? dBHW / cc.psapw.c12 * cc.psapw.n14 : 0.0;

        const OrgPool dHW_pool(dBHW, cc.psapw.d13, dNS);
        cc.pwood = cc.pwood + dHW_pool;
        cc.psapw = cc.psapw - dHW_pool;
      }

      // Update maximum leaf/root biomass
      const double BL_c =
          sp.LMA * sp.LAImax * cc.crownarea() *
          (1.0 - sp.internal_gap_frac) / cc.layer;
      const double BL_u =
          sp.LMA * cc.crownarea() * (1.0 - sp.internal_gap_frac) * sp.underLAImax;

      if (cc.layer == 1) cc.topyear += 1.0 / 365.0;

      if (cc.layer > 1 && cc.firstlayer == 0) {
        cc.bl_max = BL_u;
        cc.br_max = 1.8 * cc.bl_max / (sp.LMA * sp.SRA);
      } else {
        cc.bl_max = BL_u + std::min(cc.topyear / 5.0, 1.0) * (BL_c - BL_u);
        cc.br_max = sp.phiRL * cc.bl_max / (sp.LMA * sp.SRA);
      }

      if (sp.lifeform == 0) {  // grasses
        cc.bl_max = BL_c;
        cc.br_max = sp.phiRL * cc.bl_max / (sp.LMA * sp.SRA);
      }

    } else if (cc.status == LEAF_OFF && cc.C_growth > 0.0) {
      cc.plabl.add_carbon(cc.C_growth, cc.plabl.d13);
      cc.resg = 0.0;
    }

    cc.C_growth = 0.0;
  }
}

// ---- Mortality and reproduction --------------------------------------------

void vegn_annual_starvation(VegetationTile& vegn) {
  auto it = vegn.cohorts.begin();
  while (it != vegn.cohorts.end()) {
    if (it->plabl.c12 < 0.01 * it->bl_max) {
      it = vegn.thin_cohort(it, 1.0);
    } else {
      ++it;
    }
  }
}

void vegn_nat_mortality(VegetationTile& vegn) {
  if (vegn.inputs == nullptr) return;
  const MortalityMethod method = vegn.inputs->params_siml.method_mortality;
  const ParamsTile& pt = vegn.inputs->params_tile;

  if (method == MortalityMethod::const_selfthin) {
    // Remove small understory cohorts first
    auto it = vegn.cohorts.begin();
    while (it != vegn.cohorts.end()) {
      double deathrate = (it->layer > 1) ? 0.2 : 0.0;
      it = vegn.thin_cohort(it, deathrate);
    }

    const double CAI_max = pt.par_mort;
    vegn.sort_cohorts_by_height(true);
    double cCAI = 0.0;
    auto it2 = vegn.cohorts.begin();
    while (it2 != vegn.cohorts.end()) {
      cCAI += it2->layerfrac();
      if (cCAI > CAI_max) {
        double deathrate =
            std::min((cCAI - CAI_max) / it2->layerfrac(), 1.0);
        it2 = vegn.thin_cohort(it2, deathrate);
      } else {
        ++it2;
      }
    }

  } else {
    auto it = vegn.cohorts.begin();
    while (it != vegn.cohorts.end()) {
      if (it->sp_ == nullptr) {
        ++it;
        continue;
      }
      const ParamsSpecies& sp = it->sp();
      double deathrate = 0.0;
      const double dbh = it->dbh();

      if (method == MortalityMethod::cstarvation) {
        const double param_nsc_under = pt.par_mort_under;
        const double param_nsc = pt.par_mort;
        if (it->layer > 1) {
          deathrate = param_nsc_under * sp.mortrate_d_u *
                      (1.0 + A_mort * std::exp(B_mort * dbh)) /
                      (1.0 + std::exp(B_mort * dbh));
        } else {
          if (it->bl_max > eps) {
            deathrate = param_nsc * 0.05 *
                        (std::exp(-3.5 * (it->plabl.c12 / it->bl_max)) /
                         (0.01 + std::exp(-3.5 * (it->plabl.c12 / it->bl_max))));
          }
        }

      } else if (method == MortalityMethod::dbh) {
        const double param_dbh_under = pt.par_mort_under;
        const double param_dbh = pt.par_mort;
        if (sp.lifeform == 0) {  // grasses
          deathrate = (it->layer > 1) ? sp.mortrate_d_u : sp.mortrate_d_c;
        } else {  // trees
          if (it->layer > 1) {
            deathrate = param_dbh_under * sp.mortrate_d_u *
                        (1.0 + A_mort * std::exp(B_mort * dbh)) /
                        (1.0 + std::exp(B_mort * dbh));
          } else {
            if (vegn.inputs->params_siml.do_U_shaped_mortality) {
              deathrate = std::min(1.0, param_dbh * std::pow(dbh, 1.5));
            } else {
              deathrate = sp.mortrate_d_c;
            }
          }
        }
      }

      deathrate = std::min(1.0, deathrate + 0.01);
      it = vegn.thin_cohort(it, deathrate);
    }
  }

  vegn.kill_lowdensity_cohorts();
}

void kill_old_grass(VegetationTile& vegn) {
  bool survivor = false;
  for (const auto& cc : vegn.cohorts) {
    if (cc.sp_ == nullptr) continue;
    if (!(cc.sp().lifeform == 0 && cc.age > 3.0)) {
      survivor = true;
      break;
    }
  }

  if (!survivor) return;

  auto it = vegn.cohorts.begin();
  while (it != vegn.cohorts.end()) {
    if (it->sp_ == nullptr) {
      ++it;
      continue;
    }
    const bool old_grass = (it->sp().lifeform == 0 && it->age > 3.0);
    if (old_grass) {
      it = vegn.thin_cohort(it, 1.0);
    } else {
      ++it;
    }
  }
}

bool cohort_can_reproduce(const Cohort& cc) {
  if (cc.sp_ == nullptr) return false;
  const ParamsSpecies& sp = cc.sp();
  return (cc.layer == 1 && cc.density > 0.0 && cc.age > sp.maturalage &&
          cc.pseed.c12 > sp.seedlingsize &&
          cc.pseed.n14 > sp.seedlingsize / sp.CNseed0);
}

void vegn_reproduction(VegetationTile& vegn) {
  if (vegn.inputs == nullptr) return;

  std::vector<int> reproPFTs(n_cohort_max, -999);
  std::vector<OrgPool> seed(n_cohort_max, OrgPool());
  int nPFTs = 0;

  for (auto& cc : vegn.cohorts) {
    if (!cohort_can_reproduce(cc)) continue;

    int pft_idx = -1;
    for (int k = 0; k < nPFTs; ++k) {
      if (cc.species == reproPFTs[k]) {
        pft_idx = k;
        break;
      }
    }
    if (pft_idx < 0) {
      pft_idx = nPFTs;
      reproPFTs[nPFTs] = cc.species;
      ++nPFTs;
    }

    seed[pft_idx] = seed[pft_idx] + cc.pseed * cc.density;
    vegn.totSeed = vegn.totSeed + cc.pseed * cc.density;

    // Reset parent seed pool
    cc.pseed = OrgPool();
  }

  const ParamsTile& pt = vegn.inputs->params_tile;
  for (int k = 0; k < nPFTs; ++k) {
    const int species = reproPFTs[k];
    if (species < 1 ||
        species > static_cast<int>(vegn.inputs->params_species.size()))
      continue;
    const ParamsSpecies& sp = vegn.inputs->params_species[species - 1];

    Cohort& cc = vegn.create_cohort();
    cc.species = species;
    cc.layer = 1;
    cc.firstlayer = 1;
    cc.density = safe_div(seed[k].c12, sp.seedlingsize);

    cc.pleaf = OrgPool();
    cc.proot = OrgPool(0.1 * sp.seedlingsize, seed[k].d13,
                       0.1 * sp.seedlingsize / sp.CNroot0);
    cc.psapw = OrgPool(pt.f_initialBSW * sp.seedlingsize, seed[k].d13,
                       pt.f_initialBSW * sp.seedlingsize / sp.CNsw0);
    cc.pwood = OrgPool();
    cc.pseed = OrgPool();
    cc.plabl = OrgPool(sp.seedlingsize - cc.psapw.c12 - cc.proot.c12,
                       seed[k].d13, 0.0);

    cc.pleaf.n14 = cc.pleaf.c12 / sp.CNleaf0;
    cc.proot.n14 = cc.proot.c12 / sp.CNroot0;
    cc.psapw.n14 = cc.psapw.c12 / sp.CNsw0;
    cc.pwood.n14 = cc.pwood.c12 / sp.CNwood0;
    cc.pseed.n14 = 0.0;

    if (cc.density > eps && seed[k].c12 > eps) {
      cc.plabl.n14 = sp.seedlingsize * seed[k].n14 / seed[k].c12 -
                     (cc.pleaf.n14 + cc.proot.n14 + cc.psapw.n14 +
                      cc.pwood.n14);
    }

    cc.init_bl_br();

    cc.NPPleaf = cc.pleaf.c12;
    cc.NPProot = cc.proot.c12;
    cc.NPPwood = cc.psapw.c12 + cc.pwood.c12;

    vegn.totNewC = vegn.totNewC +
                   (cc.pleaf + cc.proot + cc.psapw + cc.pwood + cc.plabl) *
                       cc.density;
  }
}

// ---- Soil biogeochemistry ---------------------------------------------------

double A_function(double tsoil, double thetaS) {
  double soil_temp = tsoil - 273.16;
  constexpr double Tmax = 45.0;
  if (soil_temp > Tmax) soil_temp = Tmax;
  constexpr double Topt = 35.0;
  constexpr double tshr = 0.2;
  constexpr double tshl = 2.63;

  double t1 = (Tmax - soil_temp) / (Tmax - Topt);
  double t2 = std::exp((tshr / tshl) * (1.0 - std::pow(t1, tshl)));
  double Td = std::pow(t1, tshr) * t2;
  if (soil_temp > -10.0) Td += 0.05;
  if (Td > 1.0) Td = 1.0;

  double Wd;
  if (thetaS <= 0.3) {
    Wd = 0.2;
  } else if (thetaS <= 0.6) {
    Wd = 0.2 + 0.8 * (thetaS - 0.3) / 0.3;
  } else {
    Wd = 1.0;
  }

  return Td * Wd;
}

void SOMdecomposition(VegetationTile& vegn) {
  if (vegn.inputs == nullptr) return;
  const ParamsTile& pt = vegn.inputs->params_tile;
  const InitLu lu = vegn.lu_props();

  constexpr double CUE0 = 0.4;
  constexpr double phoMicrobial = 2.5;
  constexpr double CNm = 10.0;
  constexpr double fNM = 0.0;
  constexpr double runoff_const = 0.2;
  constexpr double fDON = 0.25;

  const double tsoil = vegn.tc_soil + kTkelvin;
  const double thetaS = vegn.thetaS();
  const double A = A_function(tsoil, thetaS);
  const double extra_turnover = 1.0 / (1.0 + lu.extra_turnover_rate);

  const double CNfast =
      (vegn.psoil_fs.n14 > eps) ? vegn.psoil_fs.c12 / vegn.psoil_fs.n14 : 0.0;
  const double CNslow =
      (vegn.psoil_sl.n14 > eps) ? vegn.psoil_sl.c12 / vegn.psoil_sl.n14 : 0.0;

  const double micr_C_loss =
      vegn.pmicr.c12 *
      (1.0 - std::exp(-A * phoMicrobial * vegn.inputs->dt_fast_yr));
  const double fast_L_loss =
      vegn.psoil_fs.c12 *
      (1.0 - std::exp(-A * pt.K1 * extra_turnover * vegn.inputs->dt_fast_yr));
  const double slow_L_loss =
      vegn.psoil_sl.c12 *
      (1.0 - std::exp(-A * pt.K2 * extra_turnover * vegn.inputs->dt_fast_yr));

  const double NforM = fNM * vegn.inorg.n14;

  double CUEfast = CUE0;
  if (fast_L_loss > eps) {
    CUEfast = std::min(CUE0, CNm * (fast_L_loss / CNfast + NforM) / fast_L_loss);
  }
  double CUEslow = CUE0;
  if (slow_L_loss > eps) {
    CUEslow = std::min(CUE0, CNm * (slow_L_loss / CNslow + NforM) / slow_L_loss);
  }

  // Update C pools
  vegn.pmicr.c12 = vegn.pmicr.c12 - micr_C_loss + fast_L_loss * CUEfast +
                   slow_L_loss * CUEslow;
  vegn.psoil_fs.c12 -= fast_L_loss;
  vegn.psoil_sl.c12 -= slow_L_loss;

  // Dissolved organic N losses
  const double DON_fast =
      fDON * fast_L_loss / CNfast * (pt.etaN * runoff_const);
  const double DON_slow =
      fDON * slow_L_loss / CNslow * (pt.etaN * runoff_const);
  const double DON_loss = DON_fast + DON_slow;

  // Update N pools
  vegn.pmicr.n14 = vegn.pmicr.c12 / CNm;
  vegn.psoil_fs.n14 -= fast_L_loss / CNfast + DON_fast;
  vegn.psoil_sl.n14 -= slow_L_loss / CNslow + DON_slow;

  // Mixing of microbes to litters
  vegn.psoil_fs.c12 += pt.MLmixRatio * fast_L_loss * CUEfast;
  vegn.psoil_fs.n14 += pt.MLmixRatio * fast_L_loss * CUEfast / CNm;
  vegn.psoil_sl.c12 += pt.MLmixRatio * slow_L_loss * CUEslow;
  vegn.psoil_sl.n14 += pt.MLmixRatio * slow_L_loss * CUEslow / CNm;
  vegn.pmicr.c12 -= pt.MLmixRatio * (fast_L_loss * CUEfast + slow_L_loss * CUEslow);
  vegn.pmicr.n14 = vegn.pmicr.c12 / CNm;

  double fast_N_free = std::max(
      0.0, fast_L_loss * (1.0 / CNfast - CUEfast / CNm));
  double slow_N_free = std::max(
      0.0, slow_L_loss * (1.0 / CNslow - CUEslow / CNm));

  const double N_loss = vegn.inorg.n14 *
                        std::min(0.25, A * pt.K_nitrogen * vegn.inputs->dt_fast_yr +
                                           pt.etaN * runoff_const);

  const double N_input =
      (vegn.inputs->init_soil.N_input + lu.extra_N_input) *
      vegn.inputs->dt_fast_yr;

  const double delta_N = N_input + fast_N_free + slow_N_free + micr_C_loss / CNm -
                         N_loss;

  vegn.inorg.n14 += delta_N;
  vegn.annualN += delta_N;
  vegn.Nloss_yr += N_loss + DON_loss;

  // Check soil C/N against reference ratios
  fast_N_free = std::max(0.0, vegn.psoil_fs.n14 - vegn.psoil_fs.c12 / CN0metabolicL);
  slow_N_free = std::max(0.0, vegn.psoil_sl.n14 - vegn.psoil_sl.c12 / CN0structuralL);

  vegn.psoil_fs.n14 -= fast_N_free;
  vegn.psoil_sl.n14 -= slow_N_free;
  vegn.inorg.n14 += fast_N_free + slow_N_free;
  vegn.annualN += fast_N_free + slow_N_free;

  // Heterotrophic respiration
  vegn.rh = micr_C_loss + fast_L_loss * (1.0 - CUEfast) +
            slow_L_loss * (1.0 - CUEslow);
}

void vegn_N_uptake(VegetationTile& vegn) {
  if (vegn.inputs == nullptr) return;

  constexpr double rho_N_up0 = 0.1;
  constexpr double N_roots0 = 0.4;

  const double tsoil = vegn.tc_soil + kTkelvin;

  if (vegn.inputs->params_siml.do_closedN_run) {
    vegn.inorg.n14 = vegn.inputs->init_soil.init_Nmineral;
  }

  if (vegn.inorg.n14 <= 0.0) return;

  double N_Roots = 0.0;
  for (const auto& cc : vegn.cohorts) {
    if (cc.sp_ == nullptr) continue;
    if (cc.plabl.n14 < cc.NSNmax()) N_Roots += cc.proot.c12 * cc.density;
  }

  if (N_Roots <= 0.0) return;

  const double rho_N_up = rho_N_up0 * N_Roots / (N_roots0 + N_Roots) *
                          (ndayyear * 24.0) * vegn.inputs->dt_fast_yr;
  const double totNup =
      rho_N_up * vegn.inorg.n14 *
      std::exp(9000.0 * (1.0 / 298.16 - 1.0 / tsoil));
  const double avgNup = safe_div(totNup, N_Roots);

  for (auto& cc : vegn.cohorts) {
    if (cc.sp_ == nullptr) continue;
    if (cc.plabl.n14 < cc.NSNmax()) {
      cc.fast_fluxes.Nup = cc.proot.c12 * avgNup;
      cc.plabl.n14 += cc.fast_fluxes.Nup;
      vegn.inorg.n14 -= cc.fast_fluxes.Nup * cc.density;
    }
  }
}

}  // namespace biomee
}  // namespace rsofuncpp
