// C++17 time-series P-model backend for rsofuncpp.
//
// This file ports the pure-R reference in R/pmodel_bysite_r.R
// (.run_pmodel_r_bysite and its helpers) to C++17 with exact
// numerical parity. The low-level photosynthesis math helpers live in
// src/pmodel.h and are reused here; the daily process routines
// (solar, water balance, gpp, isotope tracking, soil temperature and
// daily diagnostics) plus the year/doy driver loop are ported below.

#include <Rcpp.h>
#include <vector>
#include <cmath>
#include "pmodel.h"

using namespace Rcpp;
namespace pm = rsofuncpp::pmodel;

namespace {

// ---- structs mirroring the R list fields --------------------------------
struct Grid {
  double lon, lat, elv;
  double nu, lambda, decl_angle, dayl, ru, rv;
};

struct CanopyFluxes {
  double dra = 0.0, ppfd_splash = 0.0, rnl = 0.0, drn = 0.0, drnn = 0.0;
  double rw = 0.0, hn = 0.0, econ = 0.0, dcn = 0.0, deet = 0.0, dpet = 0.0;
  double dpet_e = 0.0, daet = 0.0, daet_e = 0.0, cpa = 0.0, dfleach = 0.0;
  double dro = 0.0, dtransp = 0.0;
};

struct PlantFluxes {
  double dgpp = 0.0, drd = 0.0, dtransp = 0.0, d13c_gpp = -9999.0;
  double vcmax = 0.0, jmax = 0.0, vcmax25 = 0.0, jmax25 = 0.0;
  double gs_accl = 0.0, chi = 0.0, iwue = 0.0;
};

struct TileFluxes {
  CanopyFluxes canopy;
  PlantFluxes  plant;
};

struct SoilParams {
  double whc, thdiff_wp, thdiff_whc15, thdiff_fc;
};

struct SoilPhy {
  double wcont, temp, snow, wscal;
};

struct Soil {
  SoilParams params;
  SoilPhy    phy;
  std::vector<double> dtemp_pvy;
  bool has_dtemp_pvy = false;
  std::vector<double> wscal_pvy;
  bool has_wscal_pvy = false;
  std::vector<double> wscal_alldays;
};

struct Plant {
  double fpc_grid = 0.0, fapar_ind = 0.0;
  bool c3 = true, c4 = false, grass = true, tree = false;
  double r_ntoc_leaf = 0.0;
  double pleaf_c12 = 0.0, pleaf_d13 = -9999.0, pleaf_n14 = 0.0;
};

struct GppMemory {
  // Store climate-memory variables in float to match Fortran's default
  // single-precision arithmetic in gpp_pmodel.mod.f90.
  float co2 = 0.0f, vpd = 0.0f, temp = 0.0f, patm = 0.0f, ppfd = 0.0f;
  int count = 0;
};

inline float dampen_variability_f(float var, float tau, float var_memory) {
  float dvar = (1.0f / tau) * (var - var_memory);
  return var_memory + dvar;
}

struct Tile {
  Soil      soil;
  Plant     plant;
  double    fapar = 0.0;   // canopy$fapar
  GppMemory gpp_memory;
};

struct ClimateDay {
  double dtemp, dprec, dvpd, dppfd, dnetrad, dfsun, dsnow;
  double dpatm, dtmin, dtmax, d13c_atm;
};

struct ParamsCalib {
  double kphio, kphio_par_a, kphio_par_b, soilm_thetastar, soilm_betao;
  double beta_unitcostratio, rd_to_vcmax, tau_acclim, kc_jmax;
};

struct Steering {
  bool spinup = false;
  bool init = false;
  int  climateyear_idx = 0;
  int  forcingyear_idx = 0;
};

// ---- steering -----------------------------------------------------------
inline int get_cycleyear(int year, int spinupyears, int recycle) {
  int remainder = spinupyears % recycle;
  int first_cycleyear = recycle - remainder - 1;
  return ((first_cycleyear + year) % recycle) + 1;
}

inline Steering get_steering(int year, int spinupyears, int recycle,
                             bool do_spinup) {
  Steering s;
  if (do_spinup) {
    if (year <= spinupyears) {
      int cycleyear = get_cycleyear(year, spinupyears, recycle);
      s.spinup = true;
      s.climateyear_idx = cycleyear;
      s.forcingyear_idx = 1;
    } else {
      s.spinup = false;
      s.climateyear_idx = year - spinupyears;
      s.forcingyear_idx = s.climateyear_idx;
    }
  } else {
    s.spinup = false;
    s.climateyear_idx = year;
    s.forcingyear_idx = year;
  }
  if (year == 1) s.init = true;
  return s;
}

// ---- P-model kernel port (matches .pmodel_r, wang17 / prentice14) -------
struct OptimalChi { double chi, ci, mj, mc, mjoc, xi; };

inline OptimalChi calc_optimal_chi_r(double kmm, double gammastar,
                                     double ns_star, double ca, double vpd,
                                     double beta) {
  OptimalChi o;
  o.xi  = std::sqrt((beta * (kmm + gammastar)) / (1.6 * ns_star));
  o.chi = gammastar / ca + (1.0 - gammastar / ca) * o.xi / (o.xi + std::sqrt(vpd));
  o.ci  = o.chi * ca;

  double vdcg = ca - gammastar;
  double vacg = ca + 2.0 * gammastar;
  double vbkg = beta * (kmm + gammastar);
  // Match Fortran's implicit SAVE of the 'mj' local in calc_optimal_chi:
  // when vbkg <= 0, mj retains its previous call's value.
  static double mj_prev = 0.0;
  if (vbkg > 0.0) {
    double vsr = std::sqrt(1.6 * ns_star * vpd / vbkg);
    mj_prev = vdcg / (vacg + 3.0 * gammastar * vsr);
  }
  o.mj = mj_prev;
  double gamma = gammastar / ca;
  double kappa = kmm / ca;
  o.mc   = (o.chi - gamma) / (o.chi + kappa);
  o.mjoc = (o.chi + kappa) / (o.chi + 2.0 * gamma);
  return o;
}

struct PmodelR {
  double gammastar, kmm, ca, ci, chi, xi, iwue, lue, vcmax25, jmax25, gs_setpoint;
};

inline PmodelR pmodel_r(double kphio, double beta, double kc_jmax, double ppfd,
                        double co2, double tc, double vpd, double patm,
                        double tc_home, bool c4) {
  PmodelR out;
  double ca = pm::co2_to_ca(co2, patm);
  double gammastar = pm::calc_gammastar(tc, patm);
  double kmm = pm::calc_kmm(tc, patm);
  double ns = pm::calc_viscosity_h2o(tc, patm);
  double ns25 = pm::calc_viscosity_h2o(25.0, pm::kPo);
  double ns_star = ns / ns25;

  OptimalChi oc;
  if (c4) {
    oc.chi = 1.0; oc.ci = ca; oc.mj = 1.0; oc.mc = 1.0; oc.mjoc = 1.0; oc.xi = 1.0;
  } else {
    oc = calc_optimal_chi_r(kmm, gammastar, ns_star, ca, vpd, beta);
  }

  double chi = oc.chi;
  double ci  = oc.ci;
  double iwue = (ca - ci) / (1.6 * patm);

  // wang17 (c4 also takes this branch in the R reference)
  double mprime = pm::calc_mprime(oc.mj, kc_jmax);
  double lue = kphio * mprime * pm::c_molmass;
  double vcmax = kphio * ppfd * oc.mjoc * mprime / oc.mj;

  double ftemp_inst_vcmax25 = pm::calc_ftemp_inst_vcmax(tc, tc, 25.0);
  double vcmax25 = vcmax / ftemp_inst_vcmax25;

  double jmax25;
  if (ppfd < pm::eps) {
    jmax25 = 0.0;
  } else {
    double fact_jmaxlim = vcmax * (ci + 2.0 * gammastar) /
                          (kphio * ppfd * (ci + kmm));
    double jmax;
    if (fact_jmaxlim >= 1.0 || fact_jmaxlim <= 0.0) {
      jmax = pm::dummy;
    } else {
      jmax = 4.0 * kphio * ppfd /
             std::sqrt(std::pow(1.0 / fact_jmaxlim, 2.0) - 1.0);
    }
    double ftemp_inst_jmax = pm::calc_ftemp_inst_jmax(tc, tc, tc_home, 25.0);
    jmax25 = jmax / ftemp_inst_jmax;
  }

  double gs_setpoint;
  if (c4) {
    gs_setpoint = 9999.0;
  } else {
    gs_setpoint = (lue / pm::c_molmass) / (ca - ci + 0.1);
  }

  out.gammastar = gammastar;
  out.kmm = kmm;
  out.ca = ca;
  out.ci = ci;
  out.chi = chi;
  out.xi = oc.xi;
  out.iwue = iwue;
  out.lue = lue;
  out.vcmax25 = vcmax25;
  out.jmax25 = jmax25;
  out.gs_setpoint = gs_setpoint;
  return out;
}

// ---- solar (SPLASH) -----------------------------------------------------
inline void get_berger_tls(int day, Grid& g, double ke, double komega) {
  double xee = ke * ke;
  double xec = ke * ke * ke;
  double xse = std::sqrt(1.0 - xee);

  double tmp1 = (ke / 2.0 + xec / 8.0) * (1.0 + xse) * pm::dgsin(komega);
  double tmp2 = xee / 4.0 * (0.5 + xse) * pm::dgsin(2.0 * komega);
  double tmp3 = xec / 8.0 * (1.0 / 3.0 + xse) * pm::dgsin(3.0 * komega);
  double xlam = tmp1 - tmp2 + tmp3;
  xlam = pm::degrees(2.0 * xlam);

  double dlamm = xlam + (day - 80.0) * (360.0 / pm::ndayyear);

  double anm = dlamm - komega;
  double ranm = pm::radians(anm);

  double ranv = ranm + (2.0 * ke - xec / 4.0) * std::sin(ranm) +
                5.0 / 4.0 * xee * std::sin(2.0 * ranm) +
                13.0 / 12.0 * xec * std::sin(3.0 * ranm);
  double anv = pm::degrees(ranv);

  double lambda = anv + komega;
  if (lambda < 0.0) lambda += 360.0;
  else if (lambda > 360.0) lambda -= 360.0;

  double nu = lambda - komega;
  if (nu < 0.0) nu += 360.0;

  g.nu = nu;
  g.lambda = lambda;
}

inline double calc_dr(double nu, double ke) {
  double rho = (1.0 - ke * ke) / (1.0 + ke * pm::dgcos(nu));
  return std::pow(1.0 / rho, 2.0);
}

inline double calc_decl_angle(double lambda, double keps) {
  double delta = std::asin(pm::dgsin(lambda) * pm::dgsin(keps));
  return pm::degrees(delta);
}

inline double calc_hs(double ru, double rv) {
  if ((ru / rv) >= 1.0) return 180.0;
  if ((ru / rv) <= -1.0) return 0.0;
  return pm::degrees(std::acos(-1.0 * ru / rv));
}

inline double calc_tau(double sf, double elv) {
  double kc = 0.25, kd = 0.5;
  double tau_o = kc + kd * sf;
  return tau_o * (1.0 + (2.67e-5) * elv);
}

inline void solar(TileFluxes& tf, Grid& g, const ClimateDay& c, int doy) {
  const double kA = 107.0;
  const double kalb_sw = 0.17;
  const double kalb_vis = 0.03;
  const double kb = 0.2;
  const double kfFEC = 2.04;
  const double kGsc = 1360.8;
  const double ke = 0.0167;
  const double keps = 23.44;
  const double komega = 283.0;

  get_berger_tls(doy, g, ke, komega);
  double dr = calc_dr(g.nu, ke);
  g.decl_angle = calc_decl_angle(g.lambda, keps);
  g.ru = pm::dgsin(g.decl_angle) * pm::dgsin(g.lat);
  g.rv = pm::dgcos(g.decl_angle) * pm::dgcos(g.lat);
  double hs = calc_hs(g.ru, g.rv);
  g.dayl = 24.0 * 60.0 * 60.0 * hs / 180.0;

  tf.canopy.dra = (pm::secs_per_day / pm::pi) * kGsc * dr *
                  (pm::radians(g.ru) * hs + g.rv * pm::dgsin(hs));

  double tau = calc_tau(c.dfsun, g.elv);
  tf.canopy.ppfd_splash = 1.0e-6 * kfFEC * (1.0 - kalb_vis) * tau * tf.canopy.dra;

  tf.canopy.rnl = (kb + (1.0 - kb) * c.dfsun) * (kA - c.dtemp);

  tf.canopy.rw = (1.0 - kalb_sw) * tau * kGsc * dr;

  double numerator = tf.canopy.rnl - tf.canopy.rw * g.ru;
  double denom = tf.canopy.rw * g.rv;
  double ratio = numerator / denom;
  double hn;
  if (ratio >= 1.0) hn = 0.0;
  else if (ratio <= -1.0) hn = 180.0;
  else hn = pm::degrees(std::acos(ratio));
  tf.canopy.hn = hn;

  tf.canopy.drn = (pm::secs_per_day / pm::pi) *
      (hn * (pm::pi / 180.0) * (tf.canopy.rw * g.ru - tf.canopy.rnl) +
       tf.canopy.rw * g.rv * pm::dgsin(hn));

  tf.canopy.drnn = (pm::secs_per_day / pm::pi) *
      (pm::radians(tf.canopy.rw * g.ru * (hs - hn)) +
       tf.canopy.rw * g.rv * (pm::dgsin(hs) - pm::dgsin(hn)) -
       tf.canopy.rnl * (pm::pi - pm::radians(hn)));
}

// ---- evapotranspiration -------------------------------------------------
inline void calc_et(TileFluxes& tf, Grid& g, const ClimateDay& c, double sw) {
  const double kw = 0.26;

  double sat_slope = pm::calc_sat_slope(c.dtemp);
  double lv = pm::calc_enthalpy_vap(c.dtemp);
  double patm = pm::calc_patm(g.elv);
  double rho_water = pm::calc_density_h2o(c.dtemp, patm);
  double gamma = pm::calc_psychro(c.dtemp, patm);

  tf.canopy.econ = sat_slope / (lv * rho_water * (sat_slope + gamma));

  tf.canopy.dcn = 1000.0 * tf.canopy.econ * std::fabs(tf.canopy.drnn);

  tf.canopy.deet = 1000.0 * tf.canopy.econ * tf.canopy.drn;

  tf.canopy.dpet = (1.0 + kw) * tf.canopy.deet;
  tf.canopy.dpet_e = tf.canopy.dpet / (tf.canopy.econ * 1000.0);

  double rx = 1000.0 * 3600.0 * (1.0 + kw) * tf.canopy.econ;

  double rw = tf.canopy.rw;
  double hn = tf.canopy.hn;

  double cos_hi = sw / (rx * rw * g.rv) + tf.canopy.rnl / (rw * g.rv) - g.ru / g.rv;
  double hi;
  if (cos_hi >= 1.0) hi = 0.0;
  else if (cos_hi <= -1.0) hi = 180.0;
  else hi = pm::degrees(std::acos(cos_hi));

  tf.canopy.daet = (24.0 / pm::pi) *
      (pm::radians(sw * hi) +
       rx * rw * g.rv * (pm::dgsin(hn) - pm::dgsin(hi)) +
       pm::radians((rx * rw * g.ru - rx * tf.canopy.rnl) * (hn - hi)));
  tf.canopy.daet_e = tf.canopy.daet / (tf.canopy.econ * 1000.0);

  if (tf.canopy.deet > 0.0) {
    tf.canopy.cpa = tf.canopy.daet / tf.canopy.deet;
  } else {
    tf.canopy.cpa = 1.0 + kw;
  }
}

struct SnowRain { double snow_updated, liquid_to_soil; };

inline SnowRain get_snow_rain(double pr, double sn, double tc, double snow,
                              double maxmeltrate = 3.0) {
  const double temp_threshold = 1.0;
  double melt;
  if (snow > 0.0 && tc > temp_threshold) {
    melt = std::min(snow, maxmeltrate * (tc - temp_threshold));
  } else {
    melt = 0.0;
  }

  SnowRain out;
  if (std::fabs(sn - pm::dummy) < pm::eps) {
    double fsnow = std::max(std::min(1.0, 1.0 - (1.0 / 2.0) * tc), 0.0);
    out.snow_updated = snow + fsnow * pr - melt;
    out.liquid_to_soil = pr * (1.0 - fsnow) + melt;
  } else {
    out.snow_updated = snow + sn - melt;
    out.liquid_to_soil = pr + melt;
  }
  return out;
}

inline void waterbal(Tile& tile, TileFluxes& tf, Grid& g, const ClimateDay& c) {
  const double kCw = 1.05;
  double whc = tile.soil.params.whc;
  double sw = kCw * tile.soil.phy.wcont / whc;

  calc_et(tf, g, c, sw);

  double pr_total = c.dprec * pm::secs_per_day + tf.canopy.dcn;
  double sn = c.dsnow * pm::secs_per_day;
  SnowRain sr = get_snow_rain(pr_total, sn, c.dtemp, tile.soil.phy.snow);
  tile.soil.phy.snow = sr.snow_updated;

  tile.soil.phy.wcont += sr.liquid_to_soil - tf.canopy.daet;

  if (tile.soil.phy.wcont > whc) {
    tf.canopy.dfleach = 1.0 - whc / tile.soil.phy.wcont;
    tf.canopy.dro = tile.soil.phy.wcont - whc;
    tile.soil.phy.wcont = whc;
  } else if (tile.soil.phy.wcont < 0.0) {
    tf.canopy.daet = tf.canopy.daet + tile.soil.phy.wcont;
    tile.soil.phy.wcont = 0.0;
    tf.canopy.dro = 0.0;
    tf.canopy.dfleach = 0.0;
  } else {
    tf.canopy.dro = 0.0;
    tf.canopy.dfleach = 0.0;
  }

  tile.soil.phy.wscal = tile.soil.phy.wcont / whc;
}

// ---- soil temperature ---------------------------------------------------
inline void soiltemp(Tile& tile, const std::vector<double>& dtemp, int doy,
                     bool init) {
  const int nd = pm::ndayyear_i;

  if (init && doy == 1) {
    tile.soil.dtemp_pvy = dtemp;
    tile.soil.has_dtemp_pvy = true;
    tile.soil.wscal_pvy.clear();
    tile.soil.has_wscal_pvy = false;
    tile.soil.wscal_alldays.assign(nd, 0.0);
  }

  tile.soil.wscal_alldays[doy - 1] = tile.soil.phy.wscal;

  double meanw1;
  if (init && doy == 1) {
    meanw1 = pm::running_mean(tile.soil.wscal_alldays.data(), nullptr, doy, nd, nd);
  } else {
    const double* prev = tile.soil.has_wscal_pvy ? tile.soil.wscal_pvy.data() : nullptr;
    meanw1 = pm::running_mean(tile.soil.wscal_alldays.data(), prev, doy, nd, nd);
  }

  if (std::fabs(meanw1) < pm::eps) {
    tile.soil.phy.temp = dtemp[doy - 1];
  } else {
    const double* prevd = tile.soil.has_dtemp_pvy ? tile.soil.dtemp_pvy.data() : nullptr;
    double avetemp = pm::running_mean(dtemp.data(), prevd, doy, nd, nd);
    double tempthismonth = pm::running_mean(dtemp.data(), prevd, doy, 30, nd);
    double templastmonth = pm::running_mean(dtemp.data(), prevd, doy - 30, 30, nd);

    double thdiff_wp = tile.soil.params.thdiff_wp;
    double thdiff_whc15 = tile.soil.params.thdiff_whc15;
    double thdiff_fc = tile.soil.params.thdiff_fc;

    double diffus;
    if (meanw1 < 0.15) {
      diffus = (thdiff_whc15 - thdiff_wp) / 0.15 * meanw1 + thdiff_wp;
    } else {
      diffus = (thdiff_fc - thdiff_whc15) / 0.85 * (meanw1 - 0.15) + thdiff_whc15;
    }
    diffus = diffus * 2.628;

    double alag = 0.25 / std::sqrt(12.0 * diffus / pm::pi);
    double amp = std::exp(-alag);
    double lag = alag * (6.0 / pm::pi);

    double lagtemp = (tempthismonth - templastmonth) * (1.0 - lag) + templastmonth;
    tile.soil.phy.temp = avetemp + amp * (lagtemp - avetemp);
  }

  if (doy == nd) {
    tile.soil.dtemp_pvy = dtemp;
    tile.soil.has_dtemp_pvy = true;
    tile.soil.wscal_pvy = tile.soil.wscal_alldays;
    tile.soil.has_wscal_pvy = true;
  }
}

// ---- vegetation / gpp / isotopes ---------------------------------------
inline void vegdynamics(Tile& tile, double fapar_prescr, double fpc_grid_prescr) {
  if (std::fabs(fapar_prescr - pm::dummy) > pm::eps) {
    tile.fapar = fapar_prescr;
  }
  tile.plant.fpc_grid = fpc_grid_prescr;
  tile.plant.fapar_ind = tile.fapar;
}

inline double calc_soilmstress(double wcont, double thetastar, double betao) {
  if (wcont > thetastar) {
    return 1.0;
  }
  double shape_parameter = (betao - 1.0) / (thetastar * thetastar);
  double outstress = shape_parameter * std::pow(wcont - thetastar, 2.0) + 1.0;
  return std::max(0.0, std::min(1.0, outstress));
}

inline void gpp_bysite(Tile& tile, TileFluxes& tf, double co2,
                       const ClimateDay& c, bool init, bool in_ppfd,
                       double tc_home, const ParamsCalib& pc, double dayl) {
  bool c4 = tile.plant.c4;
  GppMemory& mem = tile.gpp_memory;

  mem.count++;
  if (init) {
    mem.co2 = static_cast<float>(co2);
    mem.vpd = static_cast<float>(c.dvpd);
    mem.temp = static_cast<float>(c.dtemp);
    mem.patm = static_cast<float>(c.dpatm);
    mem.ppfd = in_ppfd ? static_cast<float>(c.dppfd)
                       : static_cast<float>(tf.canopy.ppfd_splash);
    mem.count = 1;
  } else {
    mem.co2 = dampen_variability_f(static_cast<float>(co2),
                                   static_cast<float>(pc.tau_acclim), mem.co2);
    mem.vpd = dampen_variability_f(static_cast<float>(c.dvpd),
                                   static_cast<float>(pc.tau_acclim), mem.vpd);
    mem.temp = dampen_variability_f(static_cast<float>(c.dtemp),
                                    static_cast<float>(pc.tau_acclim), mem.temp);
    mem.patm = dampen_variability_f(static_cast<float>(c.dpatm),
                                    static_cast<float>(pc.tau_acclim), mem.patm);
    if (in_ppfd) {
      mem.ppfd = dampen_variability_f(static_cast<float>(c.dppfd),
                                      static_cast<float>(pc.tau_acclim), mem.ppfd);
    } else {
      mem.ppfd = static_cast<float>(tf.canopy.ppfd_splash);
    }
  }

  float ppfd_memory = mem.ppfd;
  if (ppfd_memory < 1.0e-10f) ppfd_memory = 1.0e-5f;

  // Guard to match gpp_pmodel.mod.f90: only compute photosynthesis when the
  // PFT is present, day length is positive, and the acclimated temperature is
  // above -5 deg C. Use float comparisons to match Fortran's default real.
  if (static_cast<float>(tile.plant.fpc_grid) <= 0.0f ||
      static_cast<float>(dayl) <= 0.0f ||
      mem.temp <= -5.0f) {
    tf.plant.dgpp = 0.0;
    tf.plant.drd = 0.0;
    tf.plant.dtransp = 0.0;
    tf.plant.d13c_gpp = 0.0;
    tf.plant.vcmax = 0.0;
    tf.plant.jmax = 0.0;
    tf.plant.vcmax25 = 0.0;
    tf.plant.jmax25 = 0.0;
    tf.plant.gs_accl = 0.0;
    tf.plant.chi = 0.0;
    tf.plant.iwue = 0.0;
    return;
  }

  double kphio_temp = pm::calc_kphio_temp(static_cast<double>(mem.temp), c4,
                                           pc.kphio, pc.kphio_par_a,
                                           pc.kphio_par_b);

  PmodelR op = pmodel_r(kphio_temp, pc.beta_unitcostratio, pc.kc_jmax,
                        static_cast<double>(ppfd_memory),
                        static_cast<double>(mem.co2),
                        static_cast<double>(mem.temp),
                        static_cast<double>(mem.vpd),
                        static_cast<double>(mem.patm),
                        tc_home, c4);

  double fpc_grid = tile.plant.fpc_grid;
  double fapar = tile.fapar;
  double soilmstress = calc_soilmstress(tile.soil.phy.wcont,
                                        pc.soilm_thetastar, pc.soilm_betao);

  double dgpp;
  if (in_ppfd) {
    dgpp = fpc_grid * fapar * c.dppfd * pm::secs_per_day * op.lue * soilmstress;
  } else {
    dgpp = fpc_grid * fapar * tf.canopy.ppfd_splash * op.lue * soilmstress;
  }

  double ftemp_inst_vcmax =
    pm::calc_ftemp_inst_vcmax(c.dtemp, static_cast<double>(mem.temp), 25.0);
  double ftemp_inst_jmax =
    pm::calc_ftemp_inst_jmax(c.dtemp, static_cast<double>(mem.temp), tc_home, 25.0);

  double drd = fpc_grid * fapar * op.vcmax25 * pc.rd_to_vcmax *
               pm::calc_ftemp_inst_rd(c.dtemp) * pm::c_molmass * pm::secs_per_day;

  double bigdelta = pm::calc_bigdelta(op.chi, op.ca, op.gammastar);
  double d13c_gpp = c.d13c_atm - bigdelta / (bigdelta / 1000.0 + 1.0);

  tf.plant.dgpp = dgpp;
  tf.plant.drd = drd;
  tf.plant.dtransp = 0.0;
  tf.plant.d13c_gpp = d13c_gpp;
  tf.plant.vcmax = op.vcmax25 * ftemp_inst_vcmax;
  tf.plant.jmax = op.jmax25 * ftemp_inst_jmax;
  tf.plant.vcmax25 = op.vcmax25;
  tf.plant.jmax25 = op.jmax25;
  tf.plant.gs_accl = op.gs_setpoint;
  tf.plant.chi = op.chi;
  tf.plant.iwue = op.iwue;
}

inline void track_vegetation_d13c(Tile& tile, TileFluxes& tf) {
  const double k_decay_leaf = 2.0 / pm::ndayyear;
  tile.plant.pleaf_c12 = tile.plant.pleaf_c12 * std::exp(-k_decay_leaf);
  double dgpp = tf.plant.dgpp;
  if (dgpp > 0.0) {
    double c12_old = tile.plant.pleaf_c12;
    double d13_old = tile.plant.pleaf_d13;
    if (c12_old == 0.0) d13_old = 0.0;
    double c12_new = c12_old + dgpp;
    double d13_new = (d13_old * c12_old + tf.plant.d13c_gpp * dgpp) / c12_new;
    tile.plant.pleaf_c12 = c12_new;
    tile.plant.pleaf_d13 = d13_new;
    tile.plant.pleaf_n14 = tile.plant.pleaf_n14 + dgpp * tile.plant.r_ntoc_leaf;
  }
}

} // anonymous namespace

//' C++17 time-series P-model backend (internal)
//'
//' Ports \code{.run_pmodel_r_bysite()} to C++17 for exact numerical parity.
//' Inputs are pre-processed by the R wrapper \code{run_pmodel_cpp_bysite()};
//' this function should not be called directly by users.
//'
//' @param force_mat Numeric matrix (n x 13) of daily forcing in the column
//'   order temp, rain, vpd, ppfd, netrad, fsun, snow, co2, fapar, patm,
//'   tmin, tmax, d13c_atm.
//' @param lat,elv,whc Site latitude, elevation and water holding capacity.
//' @param par Numeric vector of 9 calibrated parameters in the order kphio,
//'   kphio_par_a, kphio_par_b, soilm_thetastar, soilm_betao,
//'   beta_unitcostratio, rd_to_vcmax, tau_acclim, kc_jmax.
//' @param tc_home Home-climate mean temperature (deg C).
//' @param in_ppfd Logical; whether PPFD forcing is available.
//' @param fpc_grid_prescr Prescribed foliar projective cover.
//' @param c3,c4,grass,tree PFT activation flags.
//' @param spinupyears,recycle,do_spinup,runyears Steering parameters.
//' @param date Date vector for the output rows.
//' @param year_dec Decimal-year vector for the output rows.
//' @return A data frame with 23 columns matching \code{run_pmodel_r_bysite()}.
//' @keywords internal
// [[Rcpp::export]]
Rcpp::DataFrame run_pmodel_cpp_bysite_impl(
    Rcpp::NumericMatrix force_mat,
    double lat, double elv, double whc,
    Rcpp::NumericVector par,
    double tc_home,
    bool in_ppfd,
    double fpc_grid_prescr,
    bool c3, bool c4, bool grass, bool tree,
    int spinupyears, int recycle, bool do_spinup, int runyears,
    Rcpp::DateVector date,
    Rcpp::NumericVector year_dec
) {
  const int nd = pm::ndayyear_i;
  const int n = force_mat.nrow();
  if (n % nd != 0) {
    Rcpp::stop("forcing rows must be a multiple of 365");
  }

  ParamsCalib pc;
  pc.kphio              = par[0];
  pc.kphio_par_a        = par[1];
  pc.kphio_par_b        = par[2];
  pc.soilm_thetastar    = par[3];
  pc.soilm_betao        = par[4];
  pc.beta_unitcostratio = par[5];
  pc.rd_to_vcmax        = par[6];
  pc.tau_acclim         = par[7];
  pc.kc_jmax            = par[8];

  Grid g;
  g.lon = 0.0; g.lat = lat; g.elv = elv;
  g.nu = 0.0; g.lambda = 0.0; g.decl_angle = 0.0; g.dayl = 0.0;
  g.ru = 0.0; g.rv = 0.0;

  Tile tile;
  tile.soil.params.whc          = whc;
  tile.soil.params.thdiff_wp    = 0.2;
  tile.soil.params.thdiff_whc15 = 0.6;
  tile.soil.params.thdiff_fc    = 0.4;
  tile.soil.phy.wcont = 150.0;
  tile.soil.phy.temp  = 10.0;
  tile.soil.phy.snow  = 0.0;
  tile.soil.phy.wscal = 0.0;
  tile.soil.wscal_alldays.assign(nd, 0.0);

  tile.plant.c3 = c3;
  tile.plant.c4 = c4;
  tile.plant.grass = grass;
  tile.plant.tree = tree;
  tile.plant.r_ntoc_leaf = 0.0;
  tile.plant.pleaf_c12 = 0.0;
  tile.plant.pleaf_d13 = -9999.0;
  tile.plant.pleaf_n14 = 0.0;
  tile.fapar = 0.0;

  // output columns (21)
  const int ncol = 21;
  std::vector<std::vector<double>> out(ncol, std::vector<double>(n, 0.0));

  for (int yr = 1; yr <= runyears; ++yr) {
    Steering st = get_steering(yr, spinupyears, recycle, do_spinup);

    int idx_start = (st.climateyear_idx - 1) * nd;  // 0-based

    std::vector<double> dtemp(nd);
    double co2_sum = 0.0;
    for (int d = 0; d < nd; ++d) {
      dtemp[d] = force_mat(idx_start + d, 0);
      co2_sum += force_mat(idx_start + d, 7);
    }
    double pco2 = co2_sum / nd;

    int out_start = 0;
    if (!st.spinup) {
      out_start = (st.forcingyear_idx - 1) * nd;  // 0-based
    }

    for (int doy = 1; doy <= nd; ++doy) {
      int r = idx_start + (doy - 1);

      ClimateDay c;
      c.dtemp    = force_mat(r, 0);
      c.dprec    = force_mat(r, 1);
      c.dvpd     = force_mat(r, 2);
      c.dppfd    = force_mat(r, 3);
      c.dnetrad  = force_mat(r, 4);
      c.dfsun    = force_mat(r, 5);
      c.dsnow    = force_mat(r, 6);
      c.dpatm    = force_mat(r, 9);
      c.dtmin    = force_mat(r, 10);
      c.dtmax    = force_mat(r, 11);
      c.d13c_atm = force_mat(r, 12);
      double fapar_doy = force_mat(r, 8);

      TileFluxes tf;

      solar(tf, g, c, doy);

      vegdynamics(tile, fapar_doy, fpc_grid_prescr);

      bool init_daily = (yr == 1 && doy == 1);

      gpp_bysite(tile, tf, pco2, c, init_daily, in_ppfd, tc_home, pc, g.dayl);

      track_vegetation_d13c(tile, tf);

      waterbal(tile, tf, g, c);

      soiltemp(tile, dtemp, doy, st.init);

      if (!st.spinup) {
        int out_idx = out_start + (doy - 1);
        double fpc = tile.plant.fpc_grid;
        out[0][out_idx]  = tile.fapar * fpc;
        out[1][out_idx]  = tf.plant.dgpp;
        out[2][out_idx]  = tf.canopy.daet;
        out[3][out_idx]  = tf.canopy.daet_e;
        out[4][out_idx]  = tf.canopy.dpet;
        out[5][out_idx]  = tf.plant.vcmax * fpc;
        out[6][out_idx]  = tf.plant.jmax * fpc;
        out[7][out_idx]  = tf.plant.vcmax25 * fpc;
        out[8][out_idx]  = tf.plant.jmax25 * fpc;
        out[9][out_idx]  = tf.plant.gs_accl * fpc;
        out[10][out_idx] = tile.soil.phy.wscal;
        out[11][out_idx] = tf.plant.chi * fpc;
        out[12][out_idx] = tf.plant.iwue * fpc;
        out[13][out_idx] = tf.plant.drd;
        out[14][out_idx] = tile.soil.phy.temp;
        out[15][out_idx] = (tf.canopy.drn + tf.canopy.drnn) / pm::secs_per_day;
        out[16][out_idx] = tile.soil.phy.wcont;
        out[17][out_idx] = tile.soil.phy.snow;
        out[18][out_idx] = tf.canopy.dcn;
        out[19][out_idx] = tile.plant.pleaf_c12;
        out[20][out_idx] = tile.plant.pleaf_d13;
      }
    }
  }

  const char* col_names[] = {
      "date", "year_dec", "fapar", "gpp", "aet", "le", "pet", "vcmax", "jmax",
      "vcmax25", "jmax25", "gs_accl", "wscal", "chi", "iwue", "rd", "tsoil",
      "netrad", "wcont", "snow", "cond", "cleaf", "cleafd13c"};
  Rcpp::CharacterVector nm(col_names, col_names + 23);

  Rcpp::List df(nm.size());
  df[0] = date;
  df[1] = year_dec;
  for (int j = 0; j < ncol; ++j) {
    df[j + 2] = Rcpp::wrap(out[j]);
  }

  df.attr("names") = nm;
  df.attr("class") = "data.frame";
  Rcpp::IntegerVector rn(n);
  for (int i = 0; i < n; ++i) rn[i] = i + 1;
  df.attr("row.names") = rn;

  return Rcpp::as<Rcpp::DataFrame>(df);
}
