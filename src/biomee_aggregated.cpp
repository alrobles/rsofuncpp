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
    const std::vector<double>& luc_forcing_year) {
  if (inputs == nullptr) return OrgPool();

  const int n_lu = static_cast<int>(tiles.size());

  // Transfer pools indexed by receiving LU.  Indices match the Fortran
  // convention: transfer(..., PMICR), INORG, PSOIL_FS, PSOIL_SL.
  constexpr int PMICR = 0, INORG = 1, PSOIL_FS = 2, PSOIL_SL = 3;
  std::vector<std::array<OrgPool, 4>> transfer(n_lu);
  for (auto& arr : transfer) {
    arr = {OrgPool(), OrgPool(), OrgPool(), OrgPool()};
  }
  std::vector<std::array<double, MAX_LEVELS>> transfer_water(n_lu);
  for (auto& arr : transfer_water) arr.fill(0.0);

  OrgPool export_total;
  std::vector<double> lu_fractions(n_lu), old_lu_fractions(n_lu);
  std::vector<double> received(n_lu, 0.0), lost(n_lu, 0.0);
  for (int i = 0; i < n_lu; ++i) {
    lu_fractions[i] = old_lu_fractions[i] = tiles[i].fraction;
  }

  // Compute transfers between LU tiles.
  // luc_forcing_year[j * n_lu + i] is the transition from source i to dest j.
  for (int i = 0; i < n_lu; ++i) {
    if (tiles[i].fraction <= 0.0) continue;
    const VegetationTile& src = tiles[i].vegn;
    const double oxidized_litter = src.lu_props().oxidized_litter_fraction;
    for (int j = 0; j < n_lu; ++j) {
      const double delta = luc_forcing_year[j * n_lu + i];
      if (delta <= 0.0) continue;

      transfer[j][PMICR] = transfer[j][PMICR] + src.pmicr * delta;
      transfer[j][INORG] = transfer[j][INORG] + src.inorg * delta;
      transfer[j][PSOIL_SL] = transfer[j][PSOIL_SL] + src.psoil_sl * delta;
      transfer[j][PSOIL_FS] =
          transfer[j][PSOIL_FS] +
          (src.psoil_fs + src.proot + src.pseed + src.plabl + src.pleaf) *
              delta * (1.0 - oxidized_litter);
      export_total = export_total + (src.pwood + src.psapw) * delta;

      for (int k = 0; k < MAX_LEVELS; ++k) {
        transfer_water[j][k] += src.wcl[k] * delta;
      }

      received[j] += delta;
      lost[i] += delta;
    }
  }

  // Update LU fractions.
  for (int j = 0; j < n_lu; ++j) {
    lu_fractions[j] = lu_fractions[j] + received[j] - lost[j];
  }

  // Apply transfers and re-normalise by the new fractions.
  for (int j = 0; j < n_lu; ++j) {
    LuTile& lu = tiles[j];

    if (lu_fractions[j] < eps) {
      // Kill the tile.
      lu_fractions[j] = 0.0;
      lu.shut_down();
      lu.fraction = 0.0;
      continue;
    }

    if (old_lu_fractions[j] <= 0.0 && lu_fractions[j] > 0.0) {
      // A new tile appears: initialise it from the driver defaults.
      lu.vegn.initialize_vegn_tile(j + 1);
    } else {
      // Scale existing cohort densities by the remaining area and re-aggregate.
      for (auto& cc : lu.vegn.cohorts) {
        cc.density = cc.density * (old_lu_fractions[j] - lost[j]) /
                     lu_fractions[j];
      }
      lu.vegn.aggregate_cohorts();
    }

    const double denom = old_lu_fractions[j] - lost[j];
    lu.vegn.pmicr =
        (lu.vegn.pmicr * denom + transfer[j][PMICR]) / lu_fractions[j];
    lu.vegn.inorg =
        (lu.vegn.inorg * denom + transfer[j][INORG]) / lu_fractions[j];
    lu.vegn.psoil_fs =
        (lu.vegn.psoil_fs * denom + transfer[j][PSOIL_FS]) / lu_fractions[j];
    lu.vegn.psoil_sl =
        (lu.vegn.psoil_sl * denom + transfer[j][PSOIL_SL]) / lu_fractions[j];
    for (int k = 0; k < MAX_LEVELS; ++k) {
      lu.vegn.wcl[k] =
          (lu.vegn.wcl[k] * denom + transfer_water[j][k]) / lu_fractions[j];
    }

    lu.fraction = lu_fractions[j];
  }

  return export_total;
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
      // Empty LU tiles keep NaN everywhere except lu_fraction = 0.0, matching
      // rsofun's Fortran output layout.
      out_annual_tiles[tile_offset + (ANNUAL_TILE_LU_FRACTION - 1) * n_annual +
                       (year - 1)] = 0.0;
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
    // The original Fortran code uses MAX(max_age, ...) for the landscape-level
    // MaxVolume and MaxDBH aggregates; reproduce that to preserve parity.
    max_volume = std::max(
        max_volume,
        std::max(max_age,
                 t.vegn.out_annual_tile[ANNUAL_TILE_MAX_VOLUME - 1]));
    max_dbh = std::max(
        max_dbh,
        std::max(max_age,
                 t.vegn.out_annual_tile[ANNUAL_TILE_MAX_DBH - 1]));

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
  // ANNUAL_TILE_TOT_C is intentionally not set for the aggregated cell in the
  // original Fortran output; leave it as the NaN-initialised value.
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
