// BiomeE C++17 backend -- vegetation tile, cohort management, and annual driver.
//
// This translation unit implements the VegetationTile data model and the
// biosphere_annual() control flow from rsofun's md_vegetation_tile_biomee and
// md_biosphere_biomee. The per-timestep physiological processes
// (vegn_CNW_budget, vegn_phenology, vegn_growth_EW, mortality, reproduction,
// soil biogeochemistry) are still stubs; they are marked TODO and do not
// modify state. The data structures and cohort bookkeeping are complete and
// exercised by the steering loop.

#include "biomee.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace rsofuncpp {
namespace biomee {

namespace {

// ---- running mean/sum (md_sofunutils::running) -----------------------------
// Fortran 1-based logic replicated with 0-based indexing.
double running(const std::vector<double>& presval,
               int inow,  // 1-based day of year
               int window_length,
               const std::string& method,
               const std::vector<double>* prevval = nullptr) {
  const int n = ndayyear;
  std::vector<double> valbuf(2 * n, 0.0);
  if (prevval != nullptr && static_cast<int>(prevval->size()) == n) {
    for (int i = 0; i < n; ++i) valbuf[i] = (*prevval)[i];
  }
  for (int i = 0; i < n; ++i) valbuf[n + i] = presval[i];

  // Fortran: idx_end = ndayyear + inow; idx_start = idx_end - window_length + 1
  int idx_end = n + inow - 1;      // 0-based inclusive end
  int idx_start = idx_end - window_length + 1;
  if (idx_start < 0) idx_start = 0;
  if (idx_end >= 2 * n) idx_end = 2 * n - 1;

  double s = 0.0;
  for (int i = idx_start; i <= idx_end; ++i) s += valbuf[i];

  if (method == "mean") {
    int effective = window_length;
    if (prevval == nullptr || prevval->empty()) {
      effective = std::min(window_length, inow);
    }
    if (effective > 0) s /= static_cast<double>(effective);
  }
  return s;
}

// ---- air-to-soil temperature (md_soiltemp::air_to_soil_temp) ----------------
double air_to_soil_temp(double thetaS,
                        const std::vector<double>& dtemp,  // deg C, size ndayyear
                        int doy,  // 1-based
                        std::vector<double>& dtemp_pvy,
                        std::vector<double>& wscal_pvy,
                        std::array<double, ndayyear>& wscal_alldays) {
  if (dtemp_pvy.empty()) {
    dtemp_pvy.resize(ndayyear);
    dtemp_pvy = dtemp;
  }

  wscal_alldays[doy - 1] = thetaS;

  const double avetemp = running(dtemp, doy, ndayyear, "mean", &dtemp_pvy);

  constexpr int window_length = 30;
  const double tempthismonth = running(dtemp, doy, window_length, "mean", &dtemp_pvy);
  const double templastmonth = running(dtemp, doy - window_length, window_length, "mean", &dtemp_pvy);

  double meanw1;
  if (wscal_pvy.empty()) {
    std::vector<double> wscal_vec(wscal_alldays.begin(), wscal_alldays.end());
    meanw1 = running(wscal_vec, doy, ndayyear, "mean");
  } else {
    std::vector<double> wscal_vec(wscal_alldays.begin(), wscal_alldays.end());
    meanw1 = running(wscal_vec, doy, ndayyear, "mean", &wscal_pvy);
  }

  double result;
  if (std::abs(meanw1) < eps) {
    result = dtemp[doy - 1];
  } else {
    // Thermal diffusivity parameters from init_soil_params defaults.
    constexpr double thdiff_wp = 0.2;
    constexpr double thdiff_whc15 = 0.6;
    constexpr double thdiff_fc = 0.4;

    double diffus;
    if (meanw1 < 0.15) {
      diffus = (thdiff_whc15 - thdiff_wp) / 0.15 * meanw1 + thdiff_wp;
    } else {
      diffus = (thdiff_fc - thdiff_whc15) / 0.85 * (meanw1 - 0.15) + thdiff_whc15;
    }
    diffus *= 2.628;

    const double alag = 0.25 / std::sqrt(12.0 * diffus / PI_biomee);
    const double amp = std::exp(-alag);
    const double lag = alag * (6.0 / PI_biomee);
    const double lagtemp = (tempthismonth - templastmonth) * (1.0 - lag) + templastmonth;
    result = avetemp + amp * (lagtemp - avetemp);
  }

  if (doy == ndayyear) {
    dtemp_pvy = dtemp;
    if (wscal_pvy.empty()) wscal_pvy.resize(ndayyear);
    std::copy(wscal_alldays.begin(), wscal_alldays.end(), wscal_pvy.begin());
  }

  return result;
}

}  // anonymous namespace

// ---- ProductPools ------------------------------------------------------------
void ProductPools::update(const OrgPool& products) {
  for (int i = 0; i < n_product_pools; ++i) {
    product_pool[i] = product_pool[i] * std::exp(-1.0 / e_fold_pp[i]) +
                       products * fraction_pp[i];
    product_loss[i] = product_pool[i] * (1.0 - std::exp(-1.0 / e_fold_pp[i]));
  }
  product_loss[n_product_pools] =
      products * (1.0 - fraction_pp[0] - fraction_pp[1]);
}

OrgPool ProductPools::get_pool(int i) const {
  if (i < 1 || i > n_product_pools) return OrgPool();
  return product_pool[i - 1];
}

OrgPool ProductPools::get_loss_rates(int i) const {
  if (i < 1 || i > n_product_pools) return OrgPool();
  return product_loss[i - 1];
}

OrgPool ProductPools::get_direct_loss_rate() const {
  return product_loss[n_product_pools];
}

// ---- VegetationTile core state -----------------------------------------------
Cohort& VegetationTile::create_cohort() {
  cohorts.emplace_front();
  Cohort& cc = cohorts.front();
  cc.uid = ++next_uid;
  return cc;
}

void VegetationTile::shut_down() {
  cohorts.clear();
  killed_cohorts.clear();
  dtemp_pvy.clear();
  wscal_pvy.clear();
  out_annual_tile.clear();
  out_daily_tile.clear();
  out_annual_cohorts.clear();
  out_annual_cohorts_uid.clear();
  next_uid = 0;
  wscal_alldays.fill(0.0);
}

void VegetationTile::sort_cohorts_by_height(bool increasing) {
  // Fortran's selection sort with head insertion reverses the relative order
  // of cohorts with identical heights.  std::list::sort is stable, so reverse
  // the list first to obtain the same tie-breaking order.
  cohorts.reverse();
  cohorts.sort([increasing](const Cohort& a, const Cohort& b) {
    return increasing ? a.height() < b.height() : a.height() > b.height();
  });
}

std::list<Cohort>::iterator VegetationTile::split_cohort(
    std::list<Cohort>::iterator it, double fraction) {
  Cohort clone = *it;
  clone.uid = ++next_uid;
  clone.density = it->density * fraction;
  it->density -= clone.density;
  cohorts.push_front(clone);
  return cohorts.begin();
}

std::list<Cohort>::iterator VegetationTile::merge_cohorts(
    std::list<Cohort>::iterator c1, std::list<Cohort>::iterator c2) {
  c1->merge_in(*c2);
  auto next = std::next(c2);
  cohorts.erase(c2);
  return next;
}

std::list<Cohort>::iterator VegetationTile::thin_cohort(
    std::list<Cohort>::iterator it, double fraction) {
  if (fraction <= 0.0) return std::next(it);
  if (fraction >= 1.0) {
    it->deathrate = 1.0;
    killed_cohorts.push_back(*it);
    return cohorts.erase(it);
  }
  Cohort killed = *it;
  killed.density = it->density * fraction;
  killed.deathrate = fraction;
  // uid is copied from *it so the killed fraction can be matched to the
  // pre-mortality cohort output row in annual_diagnostics_post_mortality.
  killed_cohorts.push_back(killed);
  it->density -= killed.density;
  return std::next(it);
}

void VegetationTile::relayer() {
  sort_cohorts_by_height(false);
  int L = 1;
  double frac = 0.0;
  auto it = cohorts.begin();
  while (it != cohorts.end()) {
    it->layer = L;
    if (L == 1) it->firstlayer = 1;
    if (L < NLAYERS_MAX &&
        it->layerfrac() > layer_vegn_cover - frac + eps) {
      const double fraction = (layer_vegn_cover - frac) / it->layerfrac();
      split_cohort(it, fraction);
      ++L;
      frac = 0.0;
    } else {
      frac += it->layerfrac();
      ++it;
    }
  }
}

void VegetationTile::reduce() {
  for (auto it1 = cohorts.begin(); it1 != cohorts.end(); ++it1) {
    auto it2 = std::next(it1);
    while (it2 != cohorts.end()) {
      if (it1->can_be_merged_with(*it2)) {
        it2 = merge_cohorts(it1, it2);
        it1->init_bl_br();
      } else {
        ++it2;
      }
    }
  }
}

void VegetationTile::kill_lowdensity_cohorts() {
  bool survivor = false;
  for (const auto& cc : cohorts) {
    if (cc.density > mindensity) {
      survivor = true;
      break;
    }
  }
  if (!survivor) return;

  auto it = cohorts.begin();
  while (it != cohorts.end()) {
    if (it->density > mindensity) {
      ++it;
    } else {
      it = thin_cohort(it, 1.0);
    }
  }
}

// ---- VegetationTile pool aggregation -----------------------------------------
void VegetationTile::aggregate_pools() {
  pleaf = proot = psapw = pwood = pseed = plabl = OrgPool();
  for (const auto& cc : cohorts) {
    const double d = cc.density;
    pleaf = pleaf + cc.pleaf * d;
    proot = proot + cc.proot * d;
    psapw = psapw + cc.psapw * d;
    pwood = pwood + cc.pwood * d;
    pseed = pseed + cc.pseed * d;
    plabl = plabl + cc.plabl * d;
  }
}

void VegetationTile::aggregate_cohorts() {
  LAI = 0.0;
  CAI = 0.0;
  density = 0.0;
  DBH = 0.0;
  density12 = 0.0;
  DBH12 = 0.0;
  QMD12 = 0.0;
  MaxAge = 0.0;
  MaxVolume = 0.0;
  MaxDBH = 0.0;
  NPPL = 0.0;
  NPPW = 0.0;
  m_turnover = 0.0;

  aggregate_pools();

  const OrgPool total_pool = pplant() + psoil();
  totC = total_pool.c12;
  totN = total_pool.n14;

  for (const auto& cc : cohorts) {
    const double d = cc.density;
    NPPL += cc.NPPleaf * d;
    NPPW += cc.NPPwood * d;
    m_turnover += cc.m_turnover * d;

    CAI += cc.crownarea() * d;
    LAI += cc.leafarea() * d;

    const double dbh_m = cc.dbh();
    DBH += dbh_m * d;
    density += d;

    if (dbh_m > 0.12) {
      DBH12 += dbh_m * d;
      density12 += d;
      QMD12 += dbh_m * dbh_m * d;
    }

    MaxAge = std::max(MaxAge, cc.age);
    MaxVolume = std::max(MaxVolume, cc.volume());
    MaxDBH = std::max(MaxDBH, dbh_m);
  }

  if (density > 0.0) DBH /= density;
  if (density12 > 0.0) {
    DBH12 /= density12;
    QMD12 = std::sqrt(QMD12 / density12);
  }
}

double VegetationTile::soilwater() const {
  double s = 0.0;
  for (int i = 0; i < MAX_LEVELS; ++i) s += wcl[i] * thksl[i] * 1000.0;
  return s;
}

double VegetationTile::thetaS() const {
  if (inputs == nullptr) return 0.0;
  const double fc = inputs->params_tile.FLDCAP;
  const double wp = inputs->params_tile.WILTPT;
  const double denom = fc - wp;
  if (std::abs(denom) < eps) return 0.0;
  return (wcl[1] - wp) / denom;
}

OrgPool VegetationTile::pplant() const {
  return plabl + pseed + pleaf + proot + psapw + pwood;
}

OrgPool VegetationTile::psoil() const {
  return pmicr + psoil_fs + psoil_sl + inorg;
}

// ---- VegetationTile diagnostics ----------------------------------------------
void VegetationTile::zero_daily_diagnostics() {
  daily_fluxes = CommonFluxes();
  dailyRh = 0.0;
  dailyPrcp = 0.0;
  dailyEvap = 0.0;
  dailyRoff = 0.0;
}

void VegetationTile::zero_diagnostics() {
  zero_daily_diagnostics();
  annual_fluxes = CommonFluxes();
  annualPrcp = 0.0;
  annualEvap = 0.0;
  annualRoff = 0.0;
  annualRh = 0.0;
  N_P2S_yr = 0.0;
  annualN = 0.0;
  Nloss_yr = 0.0;
  n_deadtrees = 0.0;
  c_deadtrees = 0.0;
  m_turnover = 0.0;
  totSeed = OrgPool();
  totNewC = OrgPool();
  for (auto& cc : cohorts) cc.reset_cohort();
  killed_cohorts.clear();
}

void VegetationTile::recover_N_balance() {
  const double delta = totN - initialN0;
  if (std::abs(delta) > 1.0e-6) {
    psoil_sl.n14 -= delta;
    totN = initialN0;
  }
}

void VegetationTile::plant2soil(const OrgPool& loss_coarse,
                                const OrgPool& loss_fine) {
  if (inputs == nullptr) return;
  const double fsc_fine = inputs->params_tile.fsc_fine;
  const double fsc_wood = inputs->params_tile.fsc_wood;

  psoil_fs = psoil_fs + loss_fine * fsc_fine + loss_coarse * fsc_wood;
  psoil_sl = psoil_sl + loss_fine * (1.0 - fsc_fine) +
             loss_coarse * (1.0 - fsc_wood);
  N_P2S_yr += (loss_fine.n14 + loss_coarse.n14);
}

void VegetationTile::hourly_diagnostics() {
  if (inputs != nullptr) age += inputs->dt_fast_yr;
  for (auto& cc : cohorts) {
    cc.daily_fluxes.add(cc.fast_fluxes);
    cc.fast_fluxes = CommonFluxes();
  }
  dailyRh += rh;
  dailyEvap += evap;
  dailyRoff += runoff;
  dailyPrcp += precp;
}

namespace {
inline size_t daily_index(int doy, int col) {
  // doy and col are 1-based; out_daily_tile is ndayyear x n_daily_tile_cols,
  // stored column-major.
  return static_cast<size_t>(col - 1) * ndayyear + (doy - 1);
}
}  // anonymous namespace

void VegetationTile::daily_diagnostics(int iyears, int doy, bool daily_reporting) {
  for (auto& cc : cohorts) {
    cc.annual_fluxes.add(cc.daily_fluxes);
    daily_fluxes.add(cc.daily_fluxes, cc.density);
    cc.daily_fluxes = CommonFluxes();
  }

  if (daily_reporting) {
    aggregate_cohorts();
    out_daily_tile[daily_index(doy, DAILY_TILE_YEAR)]     = iyears;
    out_daily_tile[daily_index(doy, DAILY_TILE_DOY)]      = doy;
    out_daily_tile[daily_index(doy, DAILY_TILE_TK)]       = tk_daily;
    out_daily_tile[daily_index(doy, DAILY_TILE_PRCP)]    = dailyPrcp;
    out_daily_tile[daily_index(doy, DAILY_TILE_SOIL_W)]   = soilwater();
    out_daily_tile[daily_index(doy, DAILY_TILE_TRSP)]     = daily_fluxes.Trsp;
    out_daily_tile[daily_index(doy, DAILY_TILE_EVAP)]     = dailyEvap;
    out_daily_tile[daily_index(doy, DAILY_TILE_RUNOFF)]  = dailyRoff;
    out_daily_tile[daily_index(doy, DAILY_TILE_WS1)]      = wcl[0] * thksl[0] * 1000.0;
    out_daily_tile[daily_index(doy, DAILY_TILE_WS2)]      = wcl[1] * thksl[1] * 1000.0;
    out_daily_tile[daily_index(doy, DAILY_TILE_WS3)]      = wcl[2] * thksl[2] * 1000.0;
    out_daily_tile[daily_index(doy, DAILY_TILE_LAI)]      = LAI;
    out_daily_tile[daily_index(doy, DAILY_TILE_NPP)]      = daily_fluxes.npp();
    out_daily_tile[daily_index(doy, DAILY_TILE_GPP)]      = daily_fluxes.GPP;
    out_daily_tile[daily_index(doy, DAILY_TILE_RESP)]    = daily_fluxes.Resp;
    out_daily_tile[daily_index(doy, DAILY_TILE_RH)]       = dailyRh;
    out_daily_tile[daily_index(doy, DAILY_TILE_NSC)]     = plabl.c12;
    out_daily_tile[daily_index(doy, DAILY_TILE_SEED_C)]  = pseed.c12;
    out_daily_tile[daily_index(doy, DAILY_TILE_LEAF_C)] = pleaf.c12;
    out_daily_tile[daily_index(doy, DAILY_TILE_ROOT_C)]  = proot.c12;
    out_daily_tile[daily_index(doy, DAILY_TILE_SWC)]      = psapw.c12;
    out_daily_tile[daily_index(doy, DAILY_TILE_HWC)]      = pwood.c12;
    out_daily_tile[daily_index(doy, DAILY_TILE_NSN)]     = plabl.n14;
    out_daily_tile[daily_index(doy, DAILY_TILE_SEED_N)]  = pseed.n14;
    out_daily_tile[daily_index(doy, DAILY_TILE_LEAF_N)]  = pleaf.n14;
    out_daily_tile[daily_index(doy, DAILY_TILE_ROOT_N)]  = proot.n14;
    out_daily_tile[daily_index(doy, DAILY_TILE_SW_N)]     = psapw.n14;
    out_daily_tile[daily_index(doy, DAILY_TILE_HW_N)]     = pwood.n14;
    out_daily_tile[daily_index(doy, DAILY_TILE_MCRB_C)]   = pmicr.c12;
    out_daily_tile[daily_index(doy, DAILY_TILE_FASTSOM)] = psoil_fs.c12;
    out_daily_tile[daily_index(doy, DAILY_TILE_SLOWSOM)] = psoil_sl.c12;
    out_daily_tile[daily_index(doy, DAILY_TILE_MCRB_N)]   = pmicr.n14;
    out_daily_tile[daily_index(doy, DAILY_TILE_FS_N)]    = psoil_fs.n14;
    out_daily_tile[daily_index(doy, DAILY_TILE_SL_N)]     = psoil_sl.n14;
    out_daily_tile[daily_index(doy, DAILY_TILE_INORG_N)]  = inorg.n14;
    out_daily_tile[daily_index(doy, DAILY_TILE_N_UPTK)]   = daily_fluxes.Nup;
  }

  annualRh += dailyRh;
  annualPrcp += dailyPrcp;
  annualEvap += dailyEvap;
  annualRoff += dailyRoff;

  zero_daily_diagnostics();
}

namespace {
inline size_t cohort_index(int i, int col) {
  // i and col are 1-based; out_annual_cohorts is n_cohort_max x n_cohort_cols,
  // stored column-major.
  return static_cast<size_t>(col - 1) * n_cohort_max + (i - 1);
}

inline size_t annual_tile_index(int col) {
  // out_annual_tile is length n_annual_tile_cols, 1-based col.
  return static_cast<size_t>(col - 1);
}
}  // anonymous namespace

void VegetationTile::annual_diagnostics(int iyears, bool cohort_reporting) {
  out_annual_cohorts_uid.assign(n_cohort_max, 0);
  for (int i = 0; i < n_cohort_max; ++i) {
    out_annual_cohorts[cohort_index(i + 1, ANNUAL_COHORTS_YEAR)] = 0;
  }

  int i = 0;
  for (auto& cc : cohorts) {
    ++i;
    if (cohort_reporting && i <= n_cohort_max) {
      out_annual_cohorts_uid[i - 1] = cc.uid;
      const double treeG = cc.pseed.c12 + cc.NPPleaf + cc.NPProot + cc.NPPwood;
      double fseed = 0.0, fleaf = 0.0, froot = 0.0, fwood = 0.0;
      if (treeG > 0.0) {
        fseed = cc.pseed.c12 / treeG;
        fleaf = cc.NPPleaf / treeG;
        froot = cc.NPProot / treeG;
        fwood = cc.NPPwood / treeG;
      }
      const double dDBH_m = cc.dbh() - cc.DBH_ys;
      const double BA_m2 = cc.basal_area();
      const double dBA_m2 = BA_m2 - cc.BA_ys;

      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_ID)]        = i;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_YEAR)]      = iyears;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_CID)]       = cc.uid;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_PFT)]       = cc.species;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_LAYER)]       = cc.layer;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_DENSITY)]   = cc.density * 10000.0;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_FLAYER)]    = cc.layerfrac();
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_DBH)]        = cc.dbh() * 100.0;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_DDBH)]      = dDBH_m * 100.0;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_HEIGHT)]    = cc.height();
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_AGE)]        = cc.age;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_BA)]        = BA_m2;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_DBA)]       = dBA_m2;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_ACROWN)]    = cc.crownarea();
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_ALEAF)]     = cc.leafarea();
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_NCS)]      = cc.plabl.c12;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_NSN)]      = cc.plabl.n14;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_SEED_C)]   = cc.pseed.c12;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_LEAF_C)]   = cc.pleaf.c12;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_ROOT_C)]   = cc.proot.c12;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_SW_C)]     = cc.psapw.c12;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_HW_C)]     = cc.pwood.c12;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_TREEG)]    = treeG;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_FSEED)]   = fseed;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_FLEAF)]   = fleaf;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_FROOT)]   = froot;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_FWOOD)]   = fwood;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_NPP)]     = cc.annual_fluxes.npp();
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_GPP)]     = cc.annual_fluxes.GPP;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_RESP)]    = cc.annual_fluxes.Resp;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_N_UPTK)]  = cc.annual_fluxes.Nup;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_N_FIX)]   = cc.annual_fluxes.fixedN;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_DEATHRATE)] = 0;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_N_LOSS)]  = 0;
      out_annual_cohorts[cohort_index(i, ANNUAL_COHORTS_C_LOSS)]  = 0;
    }

    annual_fluxes.add(cc.annual_fluxes, cc.density);
  }

  aggregate_cohorts();

  const OrgPool plant = pplant();
  const OrgPool soil = psoil();

  out_annual_tile[annual_tile_index(ANNUAL_TILE_YEAR)]             = iyears;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_CAI)]              = CAI;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_LAI)]              = LAI;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_DENSITY)]          = density * 10000.0;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_DBH)]              = DBH * 100.0;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_DENSITY12)]        = density12 * 10000.0;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_DBH12)]            = DBH12 * 100.0;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_QMD12)]            = QMD12 * 100.0;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_NPP)]             = annual_fluxes.npp();
  out_annual_tile[annual_tile_index(ANNUAL_TILE_GPP)]             = annual_fluxes.GPP;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_RESP)]             = annual_fluxes.Resp;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_RH)]               = annualRh;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_PRCP)]             = annualPrcp;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_SOIL_W)]           = soilwater();
  out_annual_tile[annual_tile_index(ANNUAL_TILE_TRSP)]             = annual_fluxes.Trsp;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_EVAP)]             = annualEvap;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_RUNOFF)]           = annualRoff;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_PLANT_C)]          = plant.c12;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_SOIL_C)]           = soil.c12;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_TOT_C)]            = totC;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_PLANT_N)]          = plant.n14;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_SOIL_N)]           = soil.n14;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_TOT_N)]            = totN;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_NS_C)]             = plabl.c12;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_SEED_C)]           = pseed.c12;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_LEAF_C)]             = pleaf.c12;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_ROOT_C)]            = proot.c12;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_SW_C)]              = psapw.c12;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_HW_C)]              = pwood.c12;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_NSN)]               = plabl.n14;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_SEED_N)]            = pseed.n14;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_LEAF_N)]            = pleaf.n14;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_ROOT_N)]            = proot.n14;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_SW_N)]              = psapw.n14;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_HW_N)]              = pwood.n14;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_MCRB_C)]            = pmicr.c12;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_FASTSOM)]           = psoil_fs.c12;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_SLOWSOM)]           = psoil_sl.c12;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_MCRB_N)]            = pmicr.n14;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_FS_N)]              = psoil_fs.n14;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_SL_N)]              = psoil_sl.n14;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_INORG_N)]           = inorg.n14;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_N_FIX)]             = annual_fluxes.fixedN;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_N_UPTK)]            = annual_fluxes.Nup;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_NYRMIN)]            = annualN;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_NP2S)]              = 0.0;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_NLOSS)]             = Nloss_yr;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_TOTSEED_C)]         = 0.0;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_TOTSEED_N)]         = 0.0;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_SEEDLING_C)]      = 0.0;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_SEEDLING_N)]        = 0.0;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_MAX_AGE)]           = MaxAge;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_MAX_VOLUME)]        = MaxVolume;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_MAX_DBH)]           = MaxDBH;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_NPP_L)]             = NPPL;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_NPP_W)]             = NPPW;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_DEADTREES_N)]       = 0.0;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_DEADTREES_C)]       = 0.0;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_M_TURNOVER)]        = 0.0;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_C_TURNOVER_TIME)]   =
      (NPPW > 0.0) ? pwood.c12 / NPPW : 0.0;

  if (inputs != nullptr && inputs->params_siml.do_closedN_run) {
    recover_N_balance();
  }
}

void VegetationTile::annual_diagnostics_post_mortality(bool cohort_reporting) {
  for (auto& cc : killed_cohorts) {
    if (inputs == nullptr) continue;
    const ParamsSpecies& sp = cc.sp();

    const double dAleaf = cc.leafarea();
    const OrgPool dL = cc.pleaf;
    OrgPool dL_fine;
    dL_fine.c12 = inputs->params_tile.LMAmin * dAleaf;
    dL_fine.d13 = cc.pleaf.d13;
    dL_fine.n14 = sp.LNbase * dAleaf;
    const OrgPool dL_coarse = dL - dL_fine;

    const OrgPool loss_coarse = dL_coarse + cc.pwood + cc.psapw;
    const OrgPool loss_fine = dL_fine + cc.plabl + cc.pseed + cc.proot;

    plant2soil(loss_coarse * cc.density, loss_fine * cc.density);

    const OrgPool dtot = (loss_coarse + loss_fine) * cc.density;
    m_turnover += dtot.c12;
    c_deadtrees += dtot.c12;
    n_deadtrees += dtot.n14;

    if (cohort_reporting) {
      auto uid_it = std::find(out_annual_cohorts_uid.begin(),
                              out_annual_cohorts_uid.end(), cc.uid);
      if (uid_it != out_annual_cohorts_uid.end()) {
        const int row = static_cast<int>(uid_it - out_annual_cohorts_uid.begin()) + 1;
        out_annual_cohorts[cohort_index(row, ANNUAL_COHORTS_DEATHRATE)] += cc.deathrate;
        out_annual_cohorts[cohort_index(row, ANNUAL_COHORTS_N_LOSS)]    += dtot.n14;
        out_annual_cohorts[cohort_index(row, ANNUAL_COHORTS_C_LOSS)]    += dtot.c12;
      }
    }
  }

  out_annual_tile[annual_tile_index(ANNUAL_TILE_NP2S)]         = N_P2S_yr;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_DEADTREES_N)]  = n_deadtrees;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_DEADTREES_C)]  = c_deadtrees;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_M_TURNOVER)]   = m_turnover;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_TOTSEED_C)]    = totSeed.c12;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_TOTSEED_N)]    = totSeed.n14;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_SEEDLING_C)]   = totNewC.c12;
  out_annual_tile[annual_tile_index(ANNUAL_TILE_SEEDLING_N)]   = totNewC.n14;
}

// ---- LU properties -----------------------------------------------------------
InitLu VegetationTile::lu_props() const {
  if (inputs == nullptr || lu_index < 1 ||
      lu_index > static_cast<int>(inputs->init_lu.size())) {
    return InitLu();
  }
  return inputs->init_lu[lu_index - 1];
}

// ---- VegetationTile initialisation -------------------------------------------
void VegetationTile::initialize_vegn_tile(int lu_idx) {
  lu_index = lu_idx;
  out_annual_tile.assign(n_annual_tile_cols, 0.0);
  out_daily_tile.assign(ndayyear * n_daily_tile_cols, 0.0);
  out_annual_cohorts.assign(n_cohort_max * n_cohort_cols, 0.0);
  out_annual_cohorts_uid.assign(n_cohort_max, 0);

  age = 0.0;
  next_uid = 0;
  zero_diagnostics();

  if (inputs == nullptr) return;

  if (inputs->init_lu[lu_idx - 1].vegetated) {
    for (const auto& ic : inputs->init_cohort) {
      if (ic.lu_index > 0 && ic.lu_index != lu_idx) continue;
      if (ic.species < 1 ||
          ic.species > static_cast<int>(inputs->params_species.size()))
        continue;
      const ParamsSpecies& sp = inputs->params_species[ic.species - 1];
      Cohort& cc = create_cohort();
      cc.species = ic.species;
      cc.layer = 1;
      cc.firstlayer = 1;
      cc.density = ic.density;
      cc.plabl.c12 = ic.nsc;
      cc.psapw.c12 = ic.bsw;
      cc.pwood.c12 = ic.bHW;
      cc.pleaf.c12 = ic.bl;
      cc.proot.c12 = ic.br;
      cc.pseed.c12 = ic.seedC;
      cc.sp_ = &sp;
      cc.initialize_cohort_from_biomass();
    }
    relayer();
  }

  psoil_fs.c12 = inputs->init_soil.init_fast_soil_C;
  psoil_sl.c12 = inputs->init_soil.init_slow_soil_C;
  psoil_fs.n14 = (psoil_fs.c12 > 0.0) ? psoil_fs.c12 / CN0metabolicL : 0.0;
  psoil_sl.n14 = (psoil_sl.c12 > 0.0) ? psoil_sl.c12 / CN0structuralL : 0.0;
  inorg.n14 = inputs->init_soil.init_Nmineral;
  previousN = inorg.n14;
  pmicr = OrgPool();
  wcl.fill(inputs->params_tile.FLDCAP);

  aggregate_cohorts();
  initialN0 = totN;
}

// ---- Annual ecosystem driver -------------------------------------------------
void biosphere_annual(const SteeringState& st,
                      const std::vector<ClimateStep>& climate,
                      VegetationTile& vegn) {
  if (vegn.inputs == nullptr) return;

  // Daily temperature in Kelvin from sub-daily forcing.
  std::vector<double> tair(climate.size());
  for (size_t i = 0; i < climate.size(); ++i) tair[i] = climate[i].TairK;
  const std::vector<double> daily_temp = aggregate_daily(tair, vegn.inputs->steps_per_day);

  vegn.zero_diagnostics();

  int simu_steps = 0;
  for (int doy = 1; doy <= ndayyear; ++doy) {
    vegn.tk_daily = daily_temp[doy - 1];
    std::vector<double> dtemp_c(ndayyear);
    for (int d = 0; d < ndayyear; ++d) dtemp_c[d] = daily_temp[d] - kTkelvin;
    vegn.tc_soil = air_to_soil_temp(vegn.thetaS(), dtemp_c, doy,
                                    vegn.dtemp_pvy, vegn.wscal_pvy,
                                    vegn.wscal_alldays);

    for (int fast = 0; fast < vegn.inputs->steps_per_day; ++fast) {
      ++simu_steps;
      vegn_CNW_budget(vegn, climate[simu_steps - 1]);
      vegn.hourly_diagnostics();
    }

    vegn.daily_diagnostics(st.year, doy, st.daily_reporting);
    vegn_phenology(vegn);
    vegn_growth_EW(vegn);
  }

  vegn.annual_diagnostics(st.year, st.cohort_reporting);
  vegn_annual_starvation(vegn);
  vegn_nat_mortality(vegn);
  kill_old_grass(vegn);
  vegn_reproduction(vegn);
  vegn.relayer();
  vegn.reduce();
  vegn.annual_diagnostics_post_mortality(st.cohort_reporting);
}

}  // namespace biomee
}  // namespace rsofuncpp
