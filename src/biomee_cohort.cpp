#include "biomee.h"

#include <algorithm>
#include <cmath>

namespace rsofuncpp {
namespace biomee {

// ---- Cohort derived variables (md_cohort) ---------------------------------

double Cohort::NSNmax() const {
  const ParamsSpecies& sp = this->sp();
  return sp.fNSNmax *
         (bl_max / (sp.CNleaf0 * sp.leafLS) + br_max / sp.CNroot0);
}

double Cohort::dbh() const {
  const ParamsSpecies& sp = this->sp();
  const double btot = std::max(0.0001, pwood.c12 + psapw.c12);
  return std::pow(btot / sp.alphaBM, 1.0 / sp.thetaBM);
}

double Cohort::height() const {
  const ParamsSpecies& sp = this->sp();
  return sp.alphaHT * std::pow(dbh(), sp.thetaHT);
}

double Cohort::crownarea() const {
  const ParamsSpecies& sp = this->sp();
  return sp.alphaCA * std::pow(dbh(), sp.thetaCA);
}

double Cohort::leafarea() const {
  const ParamsSpecies& sp = this->sp();
  return pleaf.c12 / sp.LMA;
}

double Cohort::W_supply() const {
  return WupL[0] + WupL[1] + WupL[2];
}

double Cohort::rootareaL(int level) const {
  // level is 1-based (Fortran), convert to 0-based index.
  return rootarea() * sp().root_frac[level - 1];
}

double Cohort::rootarea() const {
  return proot.c12 * sp().SRA;
}

double Cohort::lai() const {
  const double ca = crownarea();
  if (ca <= 0.0) return 0.0;
  return leafarea() / ca;
}

double Cohort::basal_area() const {
  const double d = dbh();
  return PI_biomee / 4.0 * d * d;
}

double Cohort::volume() const {
  return (psapw.c12 + pwood.c12) / sp().rho_wood;
}

double Cohort::layerfrac() const {
  return density * crownarea();
}

// ---- Cohort interactions ----------------------------------------------------

void Cohort::merge_in(const Cohort& other) {
  if (other.density <= 0.0 && density <= 0.0) return;
  const double x1 = other.density / (other.density + density);
  const double x2 = density / (other.density + density);

  density = other.density + density;

  pleaf = other.pleaf * x1 + pleaf * x2;
  proot = other.proot * x1 + proot * x2;
  psapw = other.psapw * x1 + psapw * x2;
  pwood = other.pwood * x1 + pwood * x2;
  pseed = other.pseed * x1 + pseed * x2;
  plabl = other.plabl * x1 + plabl * x2;

  age     = x1 * other.age     + x2 * age;
  topyear = x1 * other.topyear + x2 * topyear;
}

void Cohort::reset_cohort() {
  DBH_ys = dbh();
  BA_ys  = basal_area();

  WupL = {};
  N_growth = 0.0;
  C_growth = 0.0;

  resl = 0.0;
  resr = 0.0;
  resg = 0.0;

  fast_fluxes   = CommonFluxes();
  daily_fluxes  = CommonFluxes();
  annual_fluxes = CommonFluxes();

  NPPleaf = 0.0;
  NPProot = 0.0;
  NPPwood = 0.0;
  m_turnover = 0.0;
  deathrate  = 0.0;
}

bool Cohort::can_be_merged_with(const Cohort& other) const {
  const ParamsSpecies& sps = sp();
  const ParamsSpecies& osp = other.sp();

  const bool sameSpecies = species == other.species;

  const bool sameLayer = (layer == other.layer) ||
                         ((sps.lifeform == 0) && (osp.lifeform == 0) &&
                          (layer > 1) && (other.layer > 1));

  const double self_dbh  = dbh();
  const double other_dbh = other.dbh();
  const double dbh_diff  = std::abs(self_dbh - other_dbh);

  const bool sameSizeTree =
      (sps.lifeform > 0) && (osp.lifeform > 0) &&
      ((dbh_diff / (self_dbh + other_dbh) < 0.1) || (dbh_diff < 0.001));

  const bool sameSizeGrass =
      (sps.lifeform == 0) && (osp.lifeform == 0) &&
      (dbh_diff < eps) && (age > 2.0) && (other.age > 2.0);

  const bool sameSize = sameSizeTree || sameSizeGrass;

  return sameSpecies && sameLayer && sameSize;
}

// ---- Cohort initialisation -------------------------------------------------

void Cohort::init_bl_br() {
  const ParamsSpecies& sp = this->sp();
  const double ca = crownarea();
  bl_max = sp.LMA * sp.LAImax * ca / static_cast<double>(layer);
  br_max = sp.phiRL * sp.LAImax / sp.SRA * ca / static_cast<double>(layer);
}

void Cohort::initialize_cohort_from_biomass() {
  const ParamsSpecies& sp = this->sp();

  init_bl_br();

  plabl.c12 = 2.0 * (bl_max + br_max);

  plabl.n14 = 5.0 * (bl_max / sp.CNleaf0 + br_max / sp.CNroot0);
  pleaf.n14 = pleaf.c12 / sp.CNleaf0;
  proot.n14 = proot.c12 / sp.CNroot0;
  psapw.n14 = psapw.c12 / sp.CNsw0;
  pwood.n14 = pwood.c12 / sp.CNwood0;
  pseed.n14 = pseed.c12 / sp.CNseed0;
}

}  // namespace biomee
}  // namespace rsofuncpp
