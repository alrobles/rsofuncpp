// BiomeE C++17 backend -- aggregated landscape tile and output plumbing.
//
// Implements the multi-LU container (AggregatedTile) from
// md_aggregated_tile_biomee: fractional tile initialisation, LULUC transitions,
// and copying of per-tile output buffers into the four R-facing arrays.

#include "biomee.h"

#include <algorithm>
#include <cmath>

namespace rsofuncpp {
namespace biomee {

void LuTile::shut_down() {
  fraction = 0.0;
  vegn.shut_down();
}

void AggregatedTile::initialize() {
  if (inputs == nullptr) return;
  tiles.resize(inputs->init_lu.size());
  for (size_t i = 0; i < tiles.size(); ++i) {
    tiles[i].fraction = inputs->init_lu[i].fraction;
    tiles[i].vegn.set_inputs(inputs);
    if (tiles[i].non_empty()) {
      tiles[i].vegn.initialize_vegn_tile(static_cast<int>(i) + 1);
    }
  }
}

void AggregatedTile::shut_down() {
  for (auto& lu : tiles) lu.shut_down();
  tiles.clear();
}

OrgPool AggregatedTile::update_lu_fractions(
    const std::vector<double>& /*luc_forcing_year*/) {
  // TODO: implement full LULUC transition accounting (md_aggregated_tile_biomee
  // ::update_lu_fractions). The single-LU case has no transitions, so the
  // product-pool update receives an empty export and the existing tile fractions
  // are unchanged.
  return OrgPool();
}

void AggregatedTile::populate_outarrays(int year,
                                        std::vector<double>& out_annual_aggregated,
                                        std::vector<double>& out_annual_tiles) const {
  if (inputs == nullptr) return;
  const int n_lu = static_cast<int>(tiles.size());
  const int n_annual = inputs->params_siml.steering.runyears;
  const int n_cols = n_annual_tile_cols;

  // Zero aggregated accumulator arrays.
  std::vector<double> agg(n_cols, 0.0);
  double max_age = 0.0, max_volume = 0.0, max_dbh = 0.0;
  int out_year = 0;
  double tot_fraction = 0.0;

  for (int lu = 0; lu < n_lu; ++lu) {
    const LuTile& t = tiles[lu];
    const size_t tile_offset = static_cast<size_t>(lu) * n_annual * n_cols;

    if (!t.non_empty()) {
      for (int c = 0; c < n_cols; ++c) {
        out_annual_tiles[tile_offset + c * n_annual + (year - 1)] = 0.0;
      }
      continue;
    }

    out_year = static_cast<int>(t.vegn.out_annual_tile[ANNUAL_TILE_YEAR - 1]);
    if (out_year == 0) out_year = year;

    for (int c = 0; c < n_cols; ++c) {
      const double val = t.vegn.out_annual_tile[c];
      out_annual_tiles[tile_offset + c * n_annual + (year - 1)] = val;
    }
    // Fraction is not stored in the tile output; set it explicitly.
    out_annual_tiles[tile_offset + (ANNUAL_TILE_LU_FRACTION - 1) * n_annual +
                     (year - 1)] = t.fraction;

    tot_fraction += t.fraction;
    max_age = std::max(max_age, t.vegn.out_annual_tile[ANNUAL_TILE_MAX_AGE - 1]);
    max_volume = std::max(max_volume,
                          t.vegn.out_annual_tile[ANNUAL_TILE_MAX_VOLUME - 1]);
    max_dbh = std::max(max_dbh, t.vegn.out_annual_tile[ANNUAL_TILE_MAX_DBH - 1]);

    for (int c = 0; c < n_cols; ++c) {
      agg[c] += t.vegn.out_annual_tile[c] * t.fraction;
    }
  }

  const size_t y_off = static_cast<size_t>(year - 1);
  const auto set = [&](int col, double val) {
    out_annual_aggregated[(col - 1) * n_annual + y_off] = val;
  };

  set(ANNUAL_TILE_YEAR, out_year);
  set(ANNUAL_TILE_CAI, agg[ANNUAL_TILE_CAI - 1]);
  set(ANNUAL_TILE_LAI, agg[ANNUAL_TILE_LAI - 1]);
  set(ANNUAL_TILE_DENSITY, agg[ANNUAL_TILE_DENSITY - 1]);
  set(ANNUAL_TILE_DBH, agg[ANNUAL_TILE_DBH - 1]);
  set(ANNUAL_TILE_DENSITY12, agg[ANNUAL_TILE_DENSITY12 - 1]);
  set(ANNUAL_TILE_DBH12, agg[ANNUAL_TILE_DBH12 - 1]);
  set(ANNUAL_TILE_QMD12, agg[ANNUAL_TILE_QMD12 - 1]);
  set(ANNUAL_TILE_NPP, agg[ANNUAL_TILE_NPP - 1]);
  set(ANNUAL_TILE_GPP, agg[ANNUAL_TILE_GPP - 1]);
  set(ANNUAL_TILE_RESP, agg[ANNUAL_TILE_RESP - 1]);
  set(ANNUAL_TILE_RH, agg[ANNUAL_TILE_RH - 1]);
  set(ANNUAL_TILE_PRCP, agg[ANNUAL_TILE_PRCP - 1]);
  set(ANNUAL_TILE_SOIL_W, agg[ANNUAL_TILE_SOIL_W - 1]);
  set(ANNUAL_TILE_TRSP, agg[ANNUAL_TILE_TRSP - 1]);
  set(ANNUAL_TILE_EVAP, agg[ANNUAL_TILE_EVAP - 1]);
  set(ANNUAL_TILE_RUNOFF, agg[ANNUAL_TILE_RUNOFF - 1]);
  set(ANNUAL_TILE_PLANT_C, agg[ANNUAL_TILE_PLANT_C - 1]);
  set(ANNUAL_TILE_SOIL_C, agg[ANNUAL_TILE_SOIL_C - 1]);
  set(ANNUAL_TILE_TOT_C, agg[ANNUAL_TILE_TOT_C - 1]);
  set(ANNUAL_TILE_PLANT_N, agg[ANNUAL_TILE_PLANT_N - 1]);
  set(ANNUAL_TILE_SOIL_N, agg[ANNUAL_TILE_SOIL_N - 1]);
  set(ANNUAL_TILE_TOT_N, agg[ANNUAL_TILE_TOT_N - 1]);
  set(ANNUAL_TILE_NS_C, agg[ANNUAL_TILE_NS_C - 1]);
  set(ANNUAL_TILE_SEED_C, agg[ANNUAL_TILE_SEED_C - 1]);
  set(ANNUAL_TILE_LEAF_C, agg[ANNUAL_TILE_LEAF_C - 1]);
  set(ANNUAL_TILE_ROOT_C, agg[ANNUAL_TILE_ROOT_C - 1]);
  set(ANNUAL_TILE_SW_C, agg[ANNUAL_TILE_SW_C - 1]);
  set(ANNUAL_TILE_HW_C, agg[ANNUAL_TILE_HW_C - 1]);
  set(ANNUAL_TILE_NSN, agg[ANNUAL_TILE_NSN - 1]);
  set(ANNUAL_TILE_SEED_N, agg[ANNUAL_TILE_SEED_N - 1]);
  set(ANNUAL_TILE_LEAF_N, agg[ANNUAL_TILE_LEAF_N - 1]);
  set(ANNUAL_TILE_ROOT_N, agg[ANNUAL_TILE_ROOT_N - 1]);
  set(ANNUAL_TILE_SW_N, agg[ANNUAL_TILE_SW_N - 1]);
  set(ANNUAL_TILE_HW_N, agg[ANNUAL_TILE_HW_N - 1]);
  set(ANNUAL_TILE_MCRB_C, agg[ANNUAL_TILE_MCRB_C - 1]);
  set(ANNUAL_TILE_FASTSOM, agg[ANNUAL_TILE_FASTSOM - 1]);
  set(ANNUAL_TILE_SLOWSOM, agg[ANNUAL_TILE_SLOWSOM - 1]);
  set(ANNUAL_TILE_MCRB_N, agg[ANNUAL_TILE_MCRB_N - 1]);
  set(ANNUAL_TILE_FS_N, agg[ANNUAL_TILE_FS_N - 1]);
  set(ANNUAL_TILE_SL_N, agg[ANNUAL_TILE_SL_N - 1]);
  set(ANNUAL_TILE_INORG_N, agg[ANNUAL_TILE_INORG_N - 1]);
  set(ANNUAL_TILE_N_FIX, agg[ANNUAL_TILE_N_FIX - 1]);
  set(ANNUAL_TILE_N_UPTK, agg[ANNUAL_TILE_N_UPTK - 1]);
  set(ANNUAL_TILE_NYRMIN, agg[ANNUAL_TILE_NYRMIN - 1]);
  set(ANNUAL_TILE_NP2S, agg[ANNUAL_TILE_NP2S - 1]);
  set(ANNUAL_TILE_NLOSS, agg[ANNUAL_TILE_NLOSS - 1]);
  set(ANNUAL_TILE_TOTSEED_C, agg[ANNUAL_TILE_TOTSEED_C - 1]);
  set(ANNUAL_TILE_TOTSEED_N, agg[ANNUAL_TILE_TOTSEED_N - 1]);
  set(ANNUAL_TILE_SEEDLING_C, agg[ANNUAL_TILE_SEEDLING_C - 1]);
  set(ANNUAL_TILE_SEEDLING_N, agg[ANNUAL_TILE_SEEDLING_N - 1]);
  set(ANNUAL_TILE_MAX_AGE, max_age);
  set(ANNUAL_TILE_MAX_VOLUME, max_volume);
  set(ANNUAL_TILE_MAX_DBH, max_dbh);
  set(ANNUAL_TILE_NPP_L, agg[ANNUAL_TILE_NPP_L - 1]);
  set(ANNUAL_TILE_NPP_W, agg[ANNUAL_TILE_NPP_W - 1]);
  set(ANNUAL_TILE_DEADTREES_N, agg[ANNUAL_TILE_DEADTREES_N - 1]);
  set(ANNUAL_TILE_DEADTREES_C, agg[ANNUAL_TILE_DEADTREES_C - 1]);
  set(ANNUAL_TILE_M_TURNOVER, agg[ANNUAL_TILE_M_TURNOVER - 1]);
  set(ANNUAL_TILE_C_TURNOVER_TIME, agg[ANNUAL_TILE_C_TURNOVER_TIME - 1]);
  set(ANNUAL_TILE_LU_FRACTION, tot_fraction);

  OrgPool prod = prod_pools.get_pool(1);
  set(AGGREGATED_TILE_PROD_POOL_1_C, prod.c12);
  set(AGGREGATED_TILE_PROD_POOL_1_N, prod.n14);
  prod = prod_pools.get_pool(2);
  set(AGGREGATED_TILE_PROD_POOL_2_C, prod.c12);
  set(AGGREGATED_TILE_PROD_POOL_2_N, prod.n14);

  OrgPool loss = prod_pools.get_direct_loss_rate();
  set(AGGREGATED_TILE_ANNUAL_PROD_LOSS_0_C, loss.c12);
  set(AGGREGATED_TILE_ANNUAL_PROD_LOSS_0_N, loss.n14);
  loss = prod_pools.get_loss_rates(1);
  set(AGGREGATED_TILE_ANNUAL_PROD_LOSS_1_C, loss.c12);
  set(AGGREGATED_TILE_ANNUAL_PROD_LOSS_1_N, loss.n14);
  loss = prod_pools.get_loss_rates(2);
  set(AGGREGATED_TILE_ANNUAL_PROD_LOSS_2_C, loss.c12);
  set(AGGREGATED_TILE_ANNUAL_PROD_LOSS_2_N, loss.n14);
}

void AggregatedTile::populate_outcohorts(int year_idx,
                                       std::vector<double>& out_annual_cohorts) const {
  if (inputs == nullptr) return;
  const int n_lu = static_cast<int>(tiles.size());
  const int n_annual_trans = inputs->params_siml.steering.nyeartrend;

  for (int lu = 0; lu < n_lu; ++lu) {
    if (!tiles[lu].non_empty()) continue;
    const auto& src = tiles[lu].vegn.out_annual_cohorts;
    for (int c = 0; c < n_cohort_cols; ++c) {
      for (int i = 0; i < n_cohort_max; ++i) {
        const size_t src_idx = static_cast<size_t>(c) * n_cohort_max + i;
        const size_t dst_idx =
            static_cast<size_t>(lu) * n_cohort_max * n_annual_trans * n_cohort_cols +
            static_cast<size_t>(c) * n_cohort_max * n_annual_trans +
            static_cast<size_t>(year_idx - 1) * n_cohort_max + i;
        out_annual_cohorts[dst_idx] = src[src_idx];
      }
    }
  }
}

void AggregatedTile::populate_outdaily(int day_start,
                                       std::vector<double>& out_daily_tiles) const {
  if (inputs == nullptr) return;
  const int n_lu = static_cast<int>(tiles.size());
  const int n_daily = inputs->params_siml.steering.nyeartrend * ndayyear;

  for (int lu = 0; lu < n_lu; ++lu) {
    if (!tiles[lu].non_empty()) continue;
    const auto& src = tiles[lu].vegn.out_daily_tile;
    for (int c = 0; c < n_daily_tile_cols; ++c) {
      for (int d = 0; d < ndayyear; ++d) {
        const size_t src_idx = static_cast<size_t>(c) * ndayyear + d;
        const size_t dst_idx =
            static_cast<size_t>(lu) * n_daily * n_daily_tile_cols +
            static_cast<size_t>(c) * n_daily +
            static_cast<size_t>(day_start - 1 + d);
        out_daily_tiles[dst_idx] = src[src_idx];
      }
    }
  }
}

}  // namespace biomee
}  // namespace rsofuncpp
