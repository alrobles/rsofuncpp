#ifndef RSOFUNCPP_PMODEL_HPP
#define RSOFUNCPP_PMODEL_HPP

#include <cmath>
#include <algorithm>

namespace rsofuncpp {
namespace pmodel {

constexpr double c_molmass      = 12.0107;
constexpr double n_molmass      = 14.0067;
constexpr double h2o_molmass    = 18.01528;
constexpr double c_content_of_biomass = 0.46;

constexpr double ndayyear       = 365.0;
constexpr int    ndayyear_i     = 365;
constexpr double nhoursyear     = 8760.0;
constexpr int    nmonth         = 12;
constexpr double secs_per_day   = 86400.0;
constexpr double hours_per_year = ndayyear * 24.0;
constexpr double seconds_per_year = ndayyear * secs_per_day;

constexpr double mol_CO2  = 44.00995e-3;
constexpr double H2OLv0   = 2.501e6;
constexpr double DENS_H2O = 1000.0;

constexpr double kTkelvin = 273.15;
constexpr double kTo      = 298.15;
constexpr double kR       = 8.31446262;
constexpr double kMv      = 18.02;
constexpr double kMa      = 28.963;
constexpr double kfFEC    = 2.04;
constexpr double kPo      = 101325.0;
constexpr double kL       = 0.0065;
constexpr double kG       = 9.80665;
constexpr double k_karman = 0.41;
constexpr double kGsc     = 1360.8;
constexpr double pi       = 3.14159265359;
constexpr double eps      = 9.999e-6;
constexpr double dummy    = -9999.0;
constexpr double cp       = 1.004834;
constexpr double Rd       = 287.0586;

inline double radians(double x) { return x * pi / 180.0; }
inline double degrees(double x) { return x * 180.0 / pi; }
inline double dgsin(double x)  { return std::sin(radians(x)); }
inline double dgcos(double x)  { return std::cos(radians(x)); }

inline double calc_patm(double elv) {
  return kPo * std::pow(1.0 - kL * elv / kTo, kG * kMa * 1.0e-3 / (kR * kL));
}

inline double co2_to_ca(double co2, double patm) {
  return 1.0e-6 * co2 * patm;
}

inline double ftemp_arrhenius(double tk, double dha, double tkref = 298.15) {
  return std::exp(dha * (tk - tkref) / (tkref * kR * tk));
}

inline double calc_kmm(double tc, double patm) {
  constexpr double dhac  = 79430.0;
  constexpr double dhao  = 36380.0;
  constexpr double kco   = 2.09476e5;
  constexpr double kc25  = 39.97;
  constexpr double ko25  = 27480.0;
  double tk = tc + kTkelvin;
  double kc = kc25 * ftemp_arrhenius(tk, dhac);
  double ko = ko25 * ftemp_arrhenius(tk, dhao);
  double po = kco * 1.0e-6 * patm;
  return kc * (1.0 + po / ko);
}

inline double calc_gammastar(double tc, double patm) {
  constexpr double dha = 37830.0;
  constexpr double gs25_0 = 4.332;
  double gammastar25 = gs25_0 * patm / calc_patm(0.0);
  double tk = tc + kTkelvin;
  return gammastar25 * ftemp_arrhenius(tk, dha);
}

inline double calc_ftemp_inst_vcmax(double tc_leaf, double tc_growth, double tc_ref) {
  constexpr double Hd = 200000.0;
  double Ha = (42.6 + 1.14 * tc_growth) * 1.0e3;
  double dent = 645.13 - 0.38 * tc_growth;
  double tk_ref  = tc_ref + kTkelvin;
  double tk_leaf = tc_leaf + kTkelvin;
  double fva = ftemp_arrhenius(tk_leaf, Ha, tk_ref);
  double fvb = (1.0 + std::exp((tk_ref * dent - Hd) / (kR * tk_ref))) /
               (1.0 + std::exp((tk_leaf * dent - Hd) / (kR * tk_leaf)));
  return fva * fvb;
}

inline double calc_ftemp_inst_jmax(double tc_leaf, double tc_growth, double tc_home, double tc_ref) {
  constexpr double Ha = 40710.0;
  constexpr double Hd = 200000.0;
  double dent = 658.77 - 0.84 * tc_home - 0.52 * (tc_growth - tc_home);
  double tk_ref  = tc_ref + kTkelvin;
  double tk_leaf = tc_leaf + kTkelvin;
  double fva = ftemp_arrhenius(tk_leaf, Ha, tk_ref);
  double fvb = (1.0 + std::exp((tk_ref * dent - Hd) / (kR * tk_ref))) /
               (1.0 + std::exp((tk_leaf * dent - Hd) / (kR * tk_leaf)));
  return fva * fvb;
}

inline double calc_ftemp_inst_rd(double tc) {
  constexpr double apar = 0.1012;
  constexpr double bpar = 0.0005;
  return std::exp(apar * (tc - 25.0) - bpar * (tc * tc - 25.0 * 25.0));
}

inline double calc_kphio_temp(double dtemp, bool c4, double kphio, double kphio_par_a, double kphio_par_b) {
  if (c4) {
    double kphio_temp = kphio * (-0.008 + 0.00375 * dtemp - 0.58e-4 * dtemp * dtemp) * 8.0;
    return (kphio_temp < 0.0) ? 0.0 : kphio_temp;
  } else {
    double inner = 1.0 + kphio_par_a * std::pow(dtemp - kphio_par_b, 2.0);
    double val = std::max(0.0, std::min(1.0, inner));
    return kphio * val;
  }
}

// Density of water following bysite_r formula (Tumlirz-like)
inline double calc_density_h2o(double tc, double press) {
  double po = 0.99983952 +
              6.788260e-5  * tc -
              9.08659e-6   * tc * tc +
              1.022130e-7  * std::pow(tc, 3) -
              1.35439e-9   * std::pow(tc, 4) +
              1.471150e-11 * std::pow(tc, 5) -
              1.11663e-13  * std::pow(tc, 6) +
              5.044070e-16 * std::pow(tc, 7) -
              1.00659e-18  * std::pow(tc, 8);
  double ko = 19652.17 +
              148.1830   * tc -
              2.29995    * tc * tc +
              0.01281    * std::pow(tc, 3) -
              4.91564e-5 * std::pow(tc, 4) +
              1.035530e-7* std::pow(tc, 5);
  double ca = 3.26138 +
              5.223e-4  * tc +
              1.324e-4  * tc * tc -
              7.655e-7  * std::pow(tc, 3) +
              8.584e-10 * std::pow(tc, 4);
  double cb = 7.2061e-5 -
              5.8948e-6  * tc +
              8.69900e-8 * tc * tc -
              1.0100e-9  * std::pow(tc, 3) +
              4.3220e-12 * std::pow(tc, 4);
  double pbar = 1.0e-5 * press;
  return 1000.0 * po * (ko + ca * pbar + cb * pbar * pbar) /
         (ko + ca * pbar + cb * pbar * pbar - pbar);
}

inline double calc_viscosity_h2o(double tc, double patm) {
  constexpr double tk_ast  = 647.096;
  constexpr double rho_ast = 322.0;
  constexpr double mu_ast  = 1e-6;

  double rho = calc_density_h2o(tc, patm);
  double tbar  = (tc + kTkelvin) / tk_ast;
  double tbarx = std::sqrt(tbar);
  double tbar2 = tbar * tbar;
  double tbar3 = tbar2 * tbar;
  double rbar  = rho / rho_ast;

  double mu0 = 1e2 * tbarx /
               (1.67752 + 2.20462 / tbar + 0.6366564 / tbar2 - 0.241605 / tbar3);

  double h[7][6] = {
    {0.520094, 0.0850895, -1.08374, -0.289555, 0.0, 0.0},
    {0.222531, 0.999115, 1.88797, 1.26613, 0.0, 0.120573},
    {-0.281378, -0.906851, -0.772479, -0.489837, -0.257040, 0.0},
    {0.161913, 0.257399, 0.0, 0.0, 0.0, 0.0},
    {-0.0325372, 0.0, 0.0, 0.0698452, 0.0, 0.0},
    {0.0, 0.0, 0.0, 0.0, 0.00872102, 0.0},
    {0.0, 0.0, 0.0, -0.00435673, 0.0, -0.000593264}
  };

  double ctbar = (1.0 / tbar) - 1.0;
  double mu1 = 0.0;
  for (int i = 0; i < 6; ++i) {
    double coef1 = std::pow(ctbar, i);
    double coef2 = 0.0;
    for (int j = 0; j < 7; ++j) {
      coef2 += h[j][i] * std::pow(rbar - 1.0, j);
    }
    mu1 += coef1 * coef2;
  }
  mu1 = std::exp(rbar * mu1);

  double mu_bar = mu0 * mu1;
  return mu_bar * mu_ast;
}

struct OptimalChi {
  double chi, ci, mj, mc, mjoc, xi;
};

inline OptimalChi calc_optimal_chi(double kmm, double gammastar, double ns_star,
                                     double ca, double vpd, double beta, bool c4) {
  OptimalChi out;
  vpd = std::max(vpd, 0.0);
  out.xi = std::sqrt(beta * (kmm + gammastar) / (1.6 * ns_star));
  out.chi = gammastar / ca + (1.0 - gammastar / ca) * out.xi / (out.xi + std::sqrt(vpd));
  out.ci  = out.chi * ca;
  if (c4) {
    out.mc   = 1.0;
    out.mj   = 1.0;
    out.mjoc = 1.0;
  } else {
    double vdcg = ca - gammastar;
    double vacg = ca + 2.0 * gammastar;
    double vbkg = beta * (kmm + gammastar);
    out.mj = 0.0;
    if (vbkg > 0.0) {
      double vsr = std::sqrt(1.6 * ns_star * vpd / vbkg);
      out.mj = vdcg / (vacg + 3.0 * gammastar * vsr);
    }

    double gamma = gammastar / ca;
    double kappa = kmm / ca;
    out.mc   = (out.chi - gamma) / (out.chi + kappa);
    out.mjoc = (out.chi + kappa) / (out.chi + 2.0 * gamma);
  }
  return out;
}

inline double calc_mprime(double m, double kc_jmax) {
  double mprime = m * m - std::pow(kc_jmax, 2.0 / 3.0) * std::pow(m, 4.0 / 3.0);
  if (mprime > 0.0) {
    return std::sqrt(mprime);
  } else {
    return 0.0;
  }
}

inline double calc_bigdelta(double chi, double ca, double gammastar) {
  constexpr double a_par = 4.4;
  constexpr double b_par = 27.0;
  constexpr double f_par = 8.0;
  return chi * (b_par - a_par) + a_par - f_par * gammastar / ca;
}

inline double dampen_variability(double var, double tau, double var_memory) {
  double dvar = (1.0 / tau) * (var - var_memory);
  return var_memory + dvar;
}

inline double running_mean(const double* presval, const double* prevval,
                           int inow, int window_length, int ndayyear) {
  double valbuf[730];
  int eff_window = window_length;
  if (prevval == nullptr) {
    for (int i = 0; i < ndayyear; ++i) valbuf[i] = 0.0;
    eff_window = std::min(window_length, inow);
  } else {
    for (int i = 0; i < ndayyear; ++i) valbuf[i] = prevval[i];
    eff_window = window_length;
  }
  for (int i = 0; i < ndayyear; ++i) valbuf[ndayyear + i] = presval[i];

  int idx_end   = ndayyear + inow;
  int idx_start = idx_end - window_length + 1;
  double runningval = 0.0;
  for (int i = idx_start; i <= idx_end; ++i) {
    runningval += valbuf[i - 1];
  }
  if (eff_window <= 0) eff_window = 0;
  return runningval / eff_window;
}

inline double calc_sat_slope(double tc) {
  return 17.269 * 237.3 * 610.78 *
         std::exp(tc * 17.269 / (tc + 237.3)) / std::pow(tc + 237.3, 2.0);
}

inline double calc_enthalpy_vap(double tc) {
  return 1.91846e6 * std::pow((tc + kTkelvin) / (tc + kTkelvin - 33.91), 2.0);
}

inline double calc_psychro(double tc, double press) {
  double my_tc = tc;
  if (my_tc < 0.0) my_tc = 0.0;
  else if (my_tc > 100.0) my_tc = 100.0;

  double cpv = 1.0e3 * (
    1.0045714270 +
    2.050632750e-3  * my_tc -
    1.631537093e-4  * my_tc * my_tc +
    6.212300300e-6  * std::pow(my_tc, 3) -
    8.830478888e-8  * std::pow(my_tc, 4) +
    5.071307038e-10 * std::pow(my_tc, 5));
  double lv = calc_enthalpy_vap(tc);
  return cpv * kMa * press / (kMv * lv);
}

struct PmodelResult {
  double gammastar, kmm, ca, ci, chi, xi, iwue, lue;
  double vcmax25, jmax25, gs_setpoint;
  double vcmax_unit, drd_unit;
};

inline PmodelResult pmodel_core(
    double tc, double vpd, double co2, double ppfd, double patm,
    double tc_home, double kphio, double kphio_par_a, double kphio_par_b,
    double beta_unitcostratio, double kc_jmax, bool c4, bool in_ppfd,
    double rd_to_vcmax
) {
  PmodelResult out;

  double kphio_t = calc_kphio_temp(tc, c4, kphio, kphio_par_a, kphio_par_b);

  out.ca        = co2_to_ca(co2, patm);
  out.gammastar = calc_gammastar(tc, patm);
  out.kmm       = calc_kmm(tc, patm);

  double ns   = calc_viscosity_h2o(tc, patm);
  double ns25 = calc_viscosity_h2o(25.0, kPo);
  double ns_star = ns / ns25;

  OptimalChi optchi = calc_optimal_chi(out.kmm, out.gammastar, ns_star,
                                         out.ca, vpd, beta_unitcostratio, c4);
  out.chi = optchi.chi;
  out.ci  = optchi.ci;
  out.xi  = optchi.xi;
  out.iwue = (out.ca - out.ci) / (1.6 * patm);

  double mprime = calc_mprime(optchi.mj, kc_jmax);
  out.lue = kphio_t * mprime * c_molmass;

  double vcmax_unitiabs = kphio_t * mprime / optchi.mc;
  out.vcmax_unit = vcmax_unitiabs;

  double ftemp_inst_vcmax25 = calc_ftemp_inst_vcmax(tc, tc, 25.0);
  double vcmax_inst = ppfd * vcmax_unitiabs;
  out.vcmax25 = vcmax_inst / ftemp_inst_vcmax25;

  double fact_jmaxlim = 0.0;
  if (ppfd > eps) {
    fact_jmaxlim = vcmax_inst * (out.ci + 2.0 * out.gammastar) /
                   (kphio_t * ppfd * (out.ci + out.kmm));
  }

  if (ppfd <= eps || fact_jmaxlim <= 0.0 || fact_jmaxlim >= 1.0) {
    out.jmax25 = 0.0;
  } else {
    double ftemp_inst_jmax = calc_ftemp_inst_jmax(tc, tc, tc_home, 25.0);
    double jmax = 4.0 * kphio_t * ppfd /
                  std::sqrt(std::pow(1.0 / fact_jmaxlim, 2.0) - 1.0);
    out.jmax25 = jmax / ftemp_inst_jmax;
  }

  double ftemp_rd = calc_ftemp_inst_rd(tc);
  out.drd_unit = rd_to_vcmax * (ftemp_rd / ftemp_inst_vcmax25) * vcmax_unitiabs;

  if (c4) {
    out.gs_setpoint = 9999.0;
  } else {
    double assim_per_ppfd = out.lue / c_molmass;
    out.gs_setpoint = (assim_per_ppfd > 0.0 && (out.ca - out.ci) > 0.0) ?
                      assim_per_ppfd / (out.ca - out.ci + 0.1) : 0.0;
  }

  return out;
}

} // namespace pmodel
} // namespace rsofuncpp

#endif
