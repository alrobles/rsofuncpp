#include <Rcpp.h>
#include <cmath>

using namespace Rcpp;

const double c_molmass = 12.0107;
const double kPo = 101325.0;
const double rd_to_vcmax = 0.015;

// ---------------------------------------------------------------------------
// Atmospheric pressure
// ---------------------------------------------------------------------------
static double calc_patm_cpp(double elv) {
  const double kTo = 298.15;
  const double kL  = 0.0065;
  const double kG  = 9.80665;
  const double kR  = 8.3145;
  const double kMa = 0.028963;
  return kPo * std::pow(1.0 - kL * elv / kTo, kG * kMa / (kR * kL));
}

// ---------------------------------------------------------------------------
// Arrhenius temperature response
// ---------------------------------------------------------------------------
static double ftemp_arrh_cpp(double tk, double dha, double tkref = 298.15) {
  const double kR = 8.3145;
  return std::exp(dha * (tk - tkref) / (tkref * kR * tk));
}

// ---------------------------------------------------------------------------
// Michaelis-Menten coefficient
// ---------------------------------------------------------------------------
static double calc_kmm_cpp(double tc, double patm) {
  const double dhac = 79430.0;
  const double dhao = 36380.0;
  const double kco  = 2.09476e5;
  const double kc25 = 39.97;
  const double ko25 = 27480.0;
  double tk = tc + 273.15;
  double kc = kc25 * ftemp_arrh_cpp(tk, dhac);
  double ko = ko25 * ftemp_arrh_cpp(tk, dhao);
  double po = kco * 1e-6 * patm;
  return kc * (1.0 + po / ko);
}

// ---------------------------------------------------------------------------
// Photorespiratory compensation point
// ---------------------------------------------------------------------------
static double calc_gammastar_cpp(double tc, double patm) {
  const double dha = 37830.0;
  const double gs25_0 = 4.332;
  return gs25_0 * patm / calc_patm_cpp(0.0) * ftemp_arrh_cpp(tc + 273.15, dha);
}

static double calc_ftemp_kphio_cpp(double tc, bool c4) {
  double ftemp;
  if (c4) {
    ftemp = -0.064 + 0.03 * tc - 0.000464 * tc * tc;
  } else {
    ftemp = 0.352 + 0.022 * tc - 3.4e-4 * tc * tc;
  }
  return std::max(ftemp, 0.0);
}

// ---------------------------------------------------------------------------
// Instantaneous dark respiration temperature factor
// ---------------------------------------------------------------------------
static double calc_ftemp_inst_rd_cpp(double tc) {
  const double apar = 0.1012;
  const double bpar = 0.0005;
  return std::exp(apar * (tc - 25.0) - bpar * (tc * tc - 25.0 * 25.0));
}

// ---------------------------------------------------------------------------
// Instantaneous Vcmax temperature factor
// ---------------------------------------------------------------------------
static double calc_ftemp_inst_vcmax_cpp(double tcleaf, double tcgrowth, double tcref) {
  const double Ha    = 71513.0;
  const double Hd    = 200000.0;
  const double Rgas  = 8.3145;
  const double a_ent = 668.39;
  const double b_ent = 1.07;

  double tkref  = tcref + 273.15;
  double tkleaf = tcleaf + 273.15;
  double dent   = a_ent - b_ent * tcgrowth;
  double fva    = ftemp_arrh_cpp(tkleaf, Ha, tkref);
  double fvb    = (1.0 + std::exp((tkref * dent - Hd) / (Rgas * tkref))) /
                (1.0 + std::exp((tkleaf * dent - Hd) / (Rgas * tkleaf)));
  return fva * fvb;
}

// ---------------------------------------------------------------------------
// Instantaneous Jmax temperature factor
// ---------------------------------------------------------------------------
static double calc_ftemp_inst_jmax_cpp(double tcleaf, double tcgrowth, double tcref) {
  const double Ha    = 49884.0;
  const double Hd    = 200000.0;
  const double Rgas  = 8.3145;
  const double a_ent = 659.70;
  const double b_ent = 0.75;

  double tkref  = tcref + 273.15;
  double tkleaf = tcleaf + 273.15;
  double dent   = a_ent - b_ent * tcgrowth;
  double fva    = ftemp_arrh_cpp(tkleaf, Ha, tkref);
  double fvb    = (1.0 + std::exp((tkref * dent - Hd) / (Rgas * tkref))) /
                (1.0 + std::exp((tkleaf * dent - Hd) / (Rgas * tkleaf)));
  return fva * fvb;
}

// ---------------------------------------------------------------------------
// Density of water (Tumlirz equation)
// ---------------------------------------------------------------------------
static double calc_density_h2o_cpp(double tc, double p) {
  double my_lambda = 1788.316 +
    21.55053 * tc -
    0.4695911 * tc * tc +
    3.096363e-3 * std::pow(tc, 3) -
    7.341182e-6 * std::pow(tc, 4);

  double po = 5918.499 +
    58.05267 * tc -
    1.1253317 * tc * tc +
    6.6123869e-3 * std::pow(tc, 3) -
    1.4661625e-5 * std::pow(tc, 4);

  double vinf = 0.6980547 -
    7.435626e-4 * tc +
    3.704258e-5 * tc * tc -
    6.315724e-7 * std::pow(tc, 3) +
    9.829576e-9 * std::pow(tc, 4) -
    1.197269e-10 * std::pow(tc, 5) +
    1.005461e-12 * std::pow(tc, 6) -
    5.437898e-15 * std::pow(tc, 7) +
    1.69946e-17 * std::pow(tc, 8) -
    2.295063e-20 * std::pow(tc, 9);

  double pbar = 1e-5 * p;
  double v = vinf + my_lambda / (po + pbar);
  return 1e3 / v;
}

// ---------------------------------------------------------------------------
// Viscosity of water (Huber et al. 2009)
// ---------------------------------------------------------------------------
static double calc_viscosity_h2o_cpp(double tc, double p) {
  const double tk_ast  = 647.096;
  const double rho_ast = 322.0;
  const double mu_ast  = 1e-6;

  double rho = calc_density_h2o_cpp(tc, p);
  double tbar  = (tc + 273.15) / tk_ast;
  double tbarx = std::sqrt(tbar);
  double tbar2 = tbar * tbar;
  double tbar3 = tbar2 * tbar;
  double rbar  = rho / rho_ast;

  double mu0 = 1.67752 + 2.20462 / tbar + 0.6366564 / tbar2 - 0.241605 / tbar3;
  mu0 = 1e2 * tbarx / mu0;

  // Table 3 from Huber et al. (2009); rows 1-7, columns 1-6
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

// ---------------------------------------------------------------------------
// Optimal chi
// ---------------------------------------------------------------------------
static double calc_optimal_chi_cpp(
    double kmm, double gammastar, double ns_star,
    double ca, double vpd, double beta, bool c4,
    double& mc, double& mj, double& mjoc, double& xi
) {
  vpd = std::max(vpd, 0.0);
  xi  = std::sqrt(beta * (kmm + gammastar) / (1.6 * ns_star));
  double chi = gammastar / ca + (1.0 - gammastar / ca) * xi / (xi + std::sqrt(vpd));

  if (c4) {
    mc   = 1.0;
    mj   = 1.0;
    mjoc = 1.0;
  } else {
    double gamma = gammastar / ca;
    double kappa = kmm / ca;
    mj   = (chi - gamma) / (chi + 2.0 * gamma);
    mc   = (chi - gamma) / (chi + kappa);
    mjoc = (chi + kappa) / (chi + 2.0 * gamma);
  }
  return chi;
}

// ---------------------------------------------------------------------------
// Exported C++ P-model kernel
// ---------------------------------------------------------------------------
//' C++ P-model photosynthesis kernel
//' @keywords internal
// [[Rcpp::export]]
List calc_pmodel_cpp(
    NumericVector tc,
    NumericVector vpd,
    NumericVector co2,
    NumericVector ppfd,
    double patm,
    double kphio = 0.081785,
    double beta = 146.0,
    double soilmstress = 1.0,
    bool c4 = false
) {
  int n = tc.size();
  if (vpd.size() != n || co2.size() != n || ppfd.size() != n) {
    stop("Inputs tc, vpd, co2 and ppfd must have equal length.");
  }

  NumericVector ca(n), gammastar(n), kmm(n), ns_star(n), chi(n), ci(n);
  NumericVector iwue(n), lue(n), gpp(n), vcmax(n), vcmax25(n);
  NumericVector jmax(n), jmax25(n), rd(n), gs(n);

  for (int i = 0; i < n; ++i) {
    // Quantum yield temperature factor
    double kphio_t = kphio * calc_ftemp_kphio_cpp(tc[i], c4);

    // Photosynthetic parameters
    ca[i]        = 1.0e-6 * co2[i] * patm;
    gammastar[i] = calc_gammastar_cpp(tc[i], patm);
    kmm[i]       = calc_kmm_cpp(tc[i], patm);

    double ns   = calc_viscosity_h2o_cpp(tc[i], patm);
    double ns25 = calc_viscosity_h2o_cpp(25.0, kPo);
    ns_star[i]  = ns / ns25;

    double mc, mj, mjoc, xi;
    chi[i] = calc_optimal_chi_cpp(kmm[i], gammastar[i], ns_star[i],
                                  ca[i], vpd[i], beta, c4, mc, mj, mjoc, xi);
    ci[i] = chi[i] * ca[i];
    iwue[i] = (ca[i] - ci[i]) / 1.6;

    // LUE / Vcmax
    double mprime;
    if (c4) {
      mprime = 0.669;
    } else {
      const double kc = 0.41;
      double tmp = mj * mj - std::pow(kc, 2.0 / 3.0) * std::pow(mj, 4.0 / 3.0);
      mprime = (tmp > 0.0) ? std::sqrt(tmp) : NA_REAL;
    }

    lue[i] = kphio_t * mprime * c_molmass * soilmstress;
    double vcmax_unitiabs = soilmstress * kphio_t * mprime / mc;

    double iabs = ppfd[i];
    gpp[i]    = iabs * lue[i];
    vcmax[i]  = iabs * vcmax_unitiabs;

    double ftemp_vcmax25 = calc_ftemp_inst_vcmax_cpp(tc[i], tc[i], 25.0);
    vcmax25[i] = vcmax[i] / ftemp_vcmax25;

    double ftemp_jmax25 = calc_ftemp_inst_jmax_cpp(tc[i], tc[i], 25.0);
    double fact_jmaxlim = vcmax[i] * (ci[i] + 2.0 * gammastar[i]) /
                          (kphio_t * iabs * (ci[i] + kmm[i]));
    if (iabs <= 0.0 || fact_jmaxlim <= 0.0 || fact_jmaxlim >= 1.0) {
      jmax[i]   = 0.0;
      jmax25[i] = 0.0;
    } else {
      jmax[i]   = 4.0 * kphio_t * iabs /
                  std::sqrt(std::pow(1.0 / fact_jmaxlim, 2.0) - 1.0);
      jmax25[i] = jmax[i] / ftemp_jmax25;
    }

    double ftemp_rd = calc_ftemp_inst_rd_cpp(tc[i]);
    double rd_unitiabs = rd_to_vcmax * (ftemp_rd / ftemp_vcmax25) * vcmax_unitiabs;
    rd[i] = iabs * rd_unitiabs;

    double assim = gpp[i] / c_molmass;
    gs[i] = (assim > 0.0 && (ca[i] - ci[i]) > 0.0) ? assim / (ca[i] - ci[i]) : 0.0;
  }

  return List::create(
    Named("ca")        = ca,
    Named("gammastar") = gammastar,
    Named("kmm")       = kmm,
    Named("ns_star")   = ns_star,
    Named("chi")       = chi,
    Named("ci")        = ci,
    Named("iwue")      = iwue,
    Named("lue")       = lue,
    Named("gpp")       = gpp,
    Named("vcmax")     = vcmax,
    Named("vcmax25")   = vcmax25,
    Named("jmax")      = jmax,
    Named("jmax25")    = jmax25,
    Named("rd")        = rd,
    Named("gs")        = gs
  );
}
