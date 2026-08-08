# Fortran → C++17 source-code dictionary for `rsofuncpp`

This file maps the original `geco-bern/rsofun` Fortran modules/subroutines to the `rsofuncpp` C++17 files, functions, structs and classes. It is intended as a developer reference for anyone moving between the two code bases.

**Conventions**

- Fortran names are kept in lower case for readability (`md_photosynth` = `src/rsofun/src/photosynth_pmodel.mod.f90`).
- `R/` names refer to `rsofuncpp` R wrappers (the `rsofun` R names are shown in the dispatch tables).
- C++ symbols are in `namespace rsofuncpp::{pmodel,biomee}` unless stated otherwise.
- Public R entry points live in `NAMESPACE` and call the `*_cpp` wrappers.

---

## 1. Top-level dispatch: R API → C++ entry point

| `rsofun` R function | `rsofuncpp` R function | C++ Rcpp export | Orchestrator C++ function | Fortran main module |
|---|---|---|---|---|
| `rsofun::run_pmodel_f_bysite()` | `rsofuncpp::run_pmodel_bysite()` | `run_pmodel_cpp_bysite_impl()` | `src/pmodel_bysite.cpp` | `pmodel_mod::pmodel_f()` (`main_pmodel.mod.f90`) |
| `rsofun::runread_pmodel_f()` | `rsofuncpp::runread_pmodel()` | same as above (per site) | `R/pmodel_bysite_cpp.R` `runread_pmodel_cpp()` | `pmodel_mod::pmodel_f()` |
| `rsofun::pmodel()` (one-step) | `rsofuncpp::pmodel()`? | `calc_pmodel_cpp()` | `src/pmodel.cpp` | `pmodel_mod::pmodel_onestep_f()` |
| `rsofun::run_biomee_f_bysite()` | `rsofuncpp::run_biomee_bysite()` | `run_biomee_bysite_impl()` | `src/biomee_bysite.cpp` `run_biomee_bysite_core()` | `biomee_mod::biomee_f()` (`main_biomee.mod.f90`) |
| `rsofun::runread_biomee_f()` | `rsofuncpp::runread_biomee()` | same as above (per site) | `R/run_biomee_bysite_cpp.R` | `biomee_mod::biomee_f()` |

---

## 2. P-model core

All P-model constants and photosynthesis math are in `src/pmodel.h` (header-only, `namespace rsofuncpp::pmodel`). The daily site-run orchestrator is `src/pmodel_bysite.cpp`. The one-step vectorized leaf kernel is `src/pmodel.cpp`.

### 2.1 Constants and utilities

| Fortran file | Fortran module / symbol | `rsofuncpp` file(s) | `rsofuncpp` symbol(s) | Notes |
|---|---|---|---|---|
| `params_core.mod.f90` | `module md_params_core` (constants: `eps`, `c_molmass`, `pi`, `kPo`, etc.) | `src/pmodel.h` | `constexpr` constants in `namespace pmodel` | Header-only; used by all P-model `.cpp` files. |
| `params_siml_pmodel.mod.f90` | `module md_params_siml_pmodel` | `src/pmodel_bysite.cpp` | `struct ParamsCalib`, `struct Steering` | Holds the 9 calibratable parameters and spin-up/recycle state. |
| `sofunutils.mod.f90` | `calc_patm()` | `src/pmodel.h` | `calc_patm()` | Atmospheric pressure from elevation. |
| `sofunutils.mod.f90` | `running()` | `src/pmodel.h` | `running_mean()` | Running mean over previous-year buffer. |
| `grid_siterun.mod.f90` | `module md_grid` (grid type) | `src/pmodel_bysite.cpp` | `struct Grid` | Lat/lon, solar geometry (`nu`, `lambda`, `decl_angle`, `ru`, `rv`, `dayl`). |
| `interface_biosphere_pmodel.mod.f90` | `interfacetype_biosphere`, `outtype_biosphere`, `myinterface` | `src/pmodel_bysite.cpp` | `struct Tile`, `struct Soil`, `struct Plant`, `struct ClimateDay`, `struct TileFluxes` | In-memory state and daily output holders. |

### 2.2 Photosynthesis helpers (`md_photosynth`)

| Fortran file | Fortran function / subroutine | `rsofuncpp` file | `rsofuncpp` symbol | Notes |
|---|---|---|---|---|
| `photosynth_pmodel.mod.f90` | `pmodel()` | `src/pmodel.h` | `pmodel_core()` | Leaf-level P-model. Returns `PmodelResult` (gpp, vcmax, jmax, chi, etc.). |
| `photosynth_pmodel.mod.f90` | `calc_optimal_chi()` | `src/pmodel.h` | `calc_optimal_chi()` | Returns `OptimalChi` struct. |
| `photosynth_pmodel.mod.f90` | `calc_chi_c4()` | `src/pmodel.h` | branch inside `calc_optimal_chi()` (`if (c4)`) | C4 flag sets `chi = gammastar/ca` etc. |
| `photosynth_pmodel.mod.f90` | `calc_mprime()` | `src/pmodel.h` | `calc_mprime()` | Jmax limitation factor. |
| `photosynth_pmodel.mod.f90` | `calc_omega()` | `src/pmodel.h` | not used directly | Absorbed in `pmodel_core()` / `calc_mprime()`. |
| `photosynth_pmodel.mod.f90` | `co2_to_ca()` | `src/pmodel.h` | `co2_to_ca()` | Convert CO2 ppm to partial pressure. |
| `photosynth_pmodel.mod.f90` | `calc_kmm()` | `src/pmodel.h` | `calc_kmm()` | Michaelis-Menten constant. |
| `photosynth_pmodel.mod.f90` | `calc_gammastar()` | `src/pmodel.h` | `calc_gammastar()` | CO2 compensation point. |
| `photosynth_pmodel.mod.f90` | `calc_soilmstress()` | `src/pmodel.h` / `src/pmodel_bysite.cpp` | `calc_soilmstress()` inline, and `gpp_bysite()` guard | Soil moisture stress. |
| `photosynth_pmodel.mod.f90` | `calc_kphio_temp()` | `src/pmodel.h` | `calc_kphio_temp()` | Temperature modifier for quantum yield. |
| `photosynth_pmodel.mod.f90` | `calc_ftemp_inst_rd()` | `src/pmodel.h` | `calc_ftemp_inst_rd()` | Instantaneous Rd temperature factor. |
| `photosynth_pmodel.mod.f90` | `calc_ftemp_inst_vcmax()` | `src/pmodel.h` | `calc_ftemp_inst_vcmax()` | Instantaneous Vcmax temperature factor. |
| `photosynth_pmodel.mod.f90` | `calc_ftemp_inst_jmax()` | `src/pmodel.h` | `calc_ftemp_inst_jmax()` | Instantaneous Jmax temperature factor. |
| `photosynth_pmodel.mod.f90` | `calc_ftemp_arrhenius()` | `src/pmodel.h` | `ftemp_arrhenius()` | Arrhenius temperature response. |
| `photosynth_pmodel.mod.f90` | `calc_density_h2o()` | `src/pmodel.h` | `calc_density_h2o()` | Water density. |
| `photosynth_pmodel.mod.f90` | `calc_viscosity_h2o()` | `src/pmodel.h` | `calc_viscosity_h2o()` | Water viscosity. |
| `photosynth_pmodel.mod.f90` | `zero_pmodel()` | — | not needed | C++ uses value initialization. |

The same physics also appears in the older `src/pmodel.cpp` one-step kernel (`calc_pmodel_cpp`).

### 2.3 Daily P-model site run

| Fortran file | Fortran module / symbol | `rsofuncpp` file | `rsofuncpp` symbol | Notes |
|---|---|---|---|---|
| `main_pmodel.mod.f90` | `pmodel_f()` | `src/pmodel_bysite.cpp` | `run_pmodel_cpp_bysite_impl()` | Main C++ Rcpp export for daily time series. |
| `main_pmodel.mod.f90` | `pmodel_onestep_f()` | `src/pmodel.cpp` | `calc_pmodel_cpp()` | Vectorized one-step kernel (not the time-series backend). |
| `biosphere_pmodel.mod.f90` | `biosphere_annual()` | `src/pmodel_bysite.cpp` | `run_pmodel_cpp_bysite_impl()` year/day loop | Calls `solar`, `vegdynamics`, `gpp_bysite`, `track_vegetation_d13c`, `waterbal`, `soiltemp`, `diag_daily` equivalent. |
| `gpp_pmodel.mod.f90` | `gpp()` | `src/pmodel_bysite.cpp` | `gpp_bysite()` | Daily GPP: applies `pmodel_core()`, memory (`GppMemory`) and soil-moisture guard. |
| `gpp_pmodel.mod.f90` | `getpar_modl_gpp()` | `src/pmodel.h` | `constexpr` parameters; `ParamsCalib` | Calibration parameters are passed in from R. |
| `waterbal_splash.mod.f90` | `waterbal()` | `src/pmodel_bysite.cpp` | `waterbal()` | Soil water balance and runoff. |
| `waterbal_splash.mod.f90` | `solar()` | `src/pmodel_bysite.cpp` | `solar()` | Solar geometry and net radiation. |
| `waterbal_splash.mod.f90` | `calc_et()` | `src/pmodel_bysite.cpp` | `calc_et()` | Evapotranspiration. |
| `waterbal_splash.mod.f90` | `get_snow_rain()` | `src/pmodel_bysite.cpp` | `get_snow_rain()` | Snow/rain partition. |
| `waterbal_splash.mod.f90` | `calc_dr()`, `calc_decl_angle()`, `calc_hs()`, `calc_tau()`, `calc_ru_rv()`, `calc_sat_slope()`, `calc_enthalpy_vap()`, `density_h2o()`, `psychro()`, `get_berger_tls()` | `src/pmodel_bysite.cpp` | Same-name inline helpers (`calc_dr`, `calc_decl_angle`, `calc_hs`, `calc_tau`, `calc_ru_rv`, `calc_sat_slope`, `calc_enthalpy_vap`, `calc_psychro`, `get_berger_tls`) | Solar / water-balance sub-functions. |
| `waterbal_splash.mod.f90` | `getpar_modl_waterbal()` | `src/pmodel_bysite.cpp` | hard-coded `SoilParams` | `whc` from input; `thdiff_*` fixed. |
| `tile_pmodel.mod.f90` | `tile_type`, `tile_fluxes_type`, `init_tile()`, `init_soil()`, `init_canopy()`, `init_soil_phy()`, `init_soil_params()`, `initdaily_tile_fluxes()`, `diag_daily()`, `getpar_modl_tile()`, `getpar_modl_canopy()` | `src/pmodel_bysite.cpp` | `struct Tile`, `struct Soil`, `struct Plant`, `struct CanopyFluxes`, `struct PlantFluxes`, `struct TileFluxes`; initialization inside `run_pmodel_cpp_bysite_impl()`; output population in the same function | `diag_daily` output is written directly to the 21 output vectors. |
| `plant_pmodel.mod.f90` | `getpar_modl_plant()`, `getpftparams()`, `init_plant()` | `src/pmodel_bysite.cpp` | `Plant` struct init, PFT activation flags (`c3`, `c4`, `grass`, `tree`) | PFT parameters come from the R driver list. |
| `vegdynamics_pmodel.mod.f90` | `vegdynamics()` | `src/pmodel_bysite.cpp` | `vegdynamics()` | Sets `fapar`, `fpc_grid`, `fapar_ind`. |
| `soiltemp_sitch.mod.f90` | `soiltemp()` | `src/pmodel_bysite.cpp` | `soiltemp()` | Soil temperature (LPJ/Sitch). |
| `track_vegetation_d13c.mod.f90` | `track_vegetation_d13c()` | `src/pmodel_bysite.cpp` | `track_vegetation_d13c()` | Updates `pleaf_d13`. |
| `forcing_siterun_pmodel.mod.f90` | `getclimate()`, `getco2()`, `getfapar()`, `get_fpc_grid()` | `R/pmodel_bysite_cpp.R` + `src/pmodel_bysite.cpp` | `run_pmodel_cpp_bysite()` assembles the `force_mat`; `run_pmodel_cpp_bysite_impl()` extracts columns 0–12 | Forcing extraction is inlined in the C++ loop. |

---

## 3. BiomeE core

BiomeE C++ code is split by concern:

- `src/biomee.h` — shared data model (`structs` for pools, cohorts, tiles, inputs).
- `src/biomee_bysite.cpp` — main entry point, input population, steering loop, LULUC and output plumbing.
- `src/biomee_tile.cpp` — `VegetationTile` methods and `biosphere_annual()`.
- `src/biomee_annual.cpp` — annual/daily vegetation processes (`vegn_*`).
- `src/biomee_gpp_soil.cpp` — fast-step `gpp()`, `gs_leuning()`, soil water.
- `src/biomee_cohort.cpp` — `Cohort` methods.
- `src/biomee_aggregated.cpp` — multi-LU `AggregatedTile`, `ProductPools`, output copying.

### 3.1 Types and interfaces

| Fortran file | Fortran module / symbol | `rsofuncpp` file | `rsofuncpp` symbol | Notes |
|---|---|---|---|---|
| `params_core.mod.f90` | constants (`kTkelvin`, `ndayyear`, `secs_per_day`, etc.) | `src/biomee.h` | top-level `constexpr` constants | Shared between all BiomeE `.cpp` files. |
| `interface_in_biosphere_biomee.mod.f90` | `md_interface_in_biomee` derived types (`input_data` etc.) | `src/biomee.h` | `struct BiomeEInputs`, `struct ParamsSiml`, `struct SiteInfo`, `struct ParamsTile`, `struct ParamsSpecies`, `struct InitCohort`, `struct InitSoil`, `struct InitLu`, `struct ForcingStep`, `struct ClimateStep` | Populated by `populate_inputs()` in `src/biomee_bysite.cpp`. |
| `interface_in_biosphere_biomee.mod.f90` | `populate()`, `populate_init_lu()`, `populate_params_siml()`, `populate_init_cohort()`, `populate_init_soil()`, `populate_params_tile()`, `populate_site_info()`, `populate_spec_data()`, `init_pft_data()`, `init_derived_species_data()`, `shut_down()` | `R/run_biomee_bysite_r.R` / `R/run_biomee_bysite_cpp.R` `.biomee_prepare_*()` helpers; `src/biomee_bysite.cpp` `populate_inputs()` | `biomee_prepare_params_siml`, `biomee_prepare_site_info`, etc. + `biomee_derived_species_cpp()`, `biomee_steering_cpp()` | Preparation is partly in R, partly in C++ helper exports. |
| `interface_out_biosphere_biomee.mod.f90` | `md_interface_out_biomee` (output arrays) | `src/biomee_bysite.cpp` `run_biomee_bysite_impl()` | R list construction from `out_daily_tile`, `out_annual_tile`, `out_annual_cohort`, `out_aggregated` | Output layouts mirror Fortran. |
| `orgpool.mod.f90` | `module md_orgpool`, `type(orgpool)`, `add()`, `sub()`, `scale_mul()`, `scale_div()`, `add_carbon()`, `add_c12()`, `add_n14()` | `src/biomee.h` | `struct OrgPool` and operators (`operator+`, `-`, `*`, `/`), `OrgPool::add`, `::sub`, `::scale`, `::scale_div`, `add_carbon()`, `add_c12()`, `add_n14()` | C/N isotope-aware carbon/nitrogen pool. |
| `common_fluxes.mod.f90` | `module md_common_fluxes`, `type(common_fluxes)` | `src/biomee.h` | `struct CommonFluxes` | Fast/daily/annual flux accumulator. |
| `product_pools_biomee.mod.f90` | `module md_product_pools` | `src/biomee.h` + `src/biomee_aggregated.cpp` | `struct ProductPools` | LULUC harvest product pools. |
| `grid_siterun.mod.f90` | grid type | `src/biomee.h` | `struct SiteInfo` (lon, lat, elv, tc_home) |  |

### 3.2 Main entry and steering

| Fortran file | Fortran module / symbol | `rsofuncpp` file | `rsofuncpp` symbol | Notes |
|---|---|---|---|---|
| `main_biomee.mod.f90` | `biomee_f()` | `src/biomee_bysite.cpp` | `run_biomee_bysite_impl()` (Rcpp export) | Allocates output arrays, calls `run_biomee_bysite_core()`. |
| `main_biomee.mod.f90` | parameter unpacking | `src/biomee_bysite.cpp` | `populate_inputs()` | Converts R matrices into `BiomeEInputs`. |
| `sofunutils.mod.f90` | `running()`, `aggregate()` | `src/biomee_tile.cpp` `running()`; `src/biomee.h` `aggregate_daily()` | `running()`, `aggregate_daily()` | Daily averaging of sub-daily forcing and running means. |
| `forcing_siterun_biomee.mod.f90` | `getclimate()`, `calc_rh_vpd()` | `src/biomee_bysite.cpp` `getclimate()`; `src/biomee.h` `calc_rh_vpd()` | `getclimate()`, `calc_rh_vpd()` | Builds `std::vector<ClimateStep>` from forcing. |

### 3.3 Annual BiomeE driver

| Fortran file | Fortran module / symbol | `rsofuncpp` file | `rsofuncpp` symbol | Notes |
|---|---|---|---|---|
| `biosphere_biomee.mod.f90` | `biosphere_annual()` | `src/biomee_tile.cpp` | `biosphere_annual()` | Year loop: aggregate daily temp → fast loop → daily diagnostics → phenology/growth → annual diagnostics → mortality/reproduction → relayer/reduce. |
| `biosphere_biomee.mod.f90` | fast loop (`vegn_CNW_budget` + `hourly_diagnostics`) | `src/biomee_tile.cpp` `biosphere_annual()` | calls `vegn_CNW_budget()` and `vegn.hourly_diagnostics()` |  |
| `soiltemp_sitch.mod.f90` | `air_to_soil_temp()` | `src/biomee_tile.cpp` | `air_to_soil_temp()` | Called inside `biosphere_annual()` to set `vegn.tc_soil`. |

### 3.4 Vegetation tile methods (`md_vegetation_tile_biomee`)

| Fortran file | Fortran function / subroutine | `rsofuncpp` file | `rsofuncpp` symbol | Notes |
|---|---|---|---|---|
| `vegetation_tile_biomee.mod.f90` | `n_cohorts()` | `src/biomee_tile.cpp` | `VegetationTile::n_cohorts()` |  |
| `vegetation_tile_biomee.mod.f90` | `split_cohort()` | `src/biomee_tile.cpp` | `VegetationTile::split_cohort()` |  |
| `vegetation_tile_biomee.mod.f90` | `merge_cohorts()` | `src/biomee_tile.cpp` | `VegetationTile::merge_cohorts()` |  |
| `vegetation_tile_biomee.mod.f90` | `cohorts()` | `src/biomee_tile.cpp` | `VegetationTile::cohorts` (`std::list<Cohort>`) |  |
| `vegetation_tile_biomee.mod.f90` | `killed_cohort_fractions()` | `src/biomee_tile.cpp` | `VegetationTile::killed_cohorts` |  |
| `vegetation_tile_biomee.mod.f90` | `thin_cohort()` | `src/biomee_tile.cpp` | `VegetationTile::thin_cohort()` |  |
| `vegetation_tile_biomee.mod.f90` | `shut_down()` | `src/biomee_tile.cpp` | `VegetationTile::shut_down()` |  |
| `vegetation_tile_biomee.mod.f90` | `sort_cohorts_by_height()` | `src/biomee_tile.cpp` | `VegetationTile::sort_cohorts_by_height()` |  |
| `vegetation_tile_biomee.mod.f90` | `sort_cohorts_by_uid()` | `src/biomee_tile.cpp` | `VegetationTile::sort_cohorts_by_uid()` |  |
| `vegetation_tile_biomee.mod.f90` | `create_cohort()` | `src/biomee_tile.cpp` | `VegetationTile::create_cohort()` |  |
| `vegetation_tile_biomee.mod.f90` | `kill_cohort()` | `src/biomee_tile.cpp` | `VegetationTile::kill_cohort()` (helper around `kill_lowdensity_cohorts` / mortality) |  |
| `vegetation_tile_biomee.mod.f90` | `relayer()` | `src/biomee_tile.cpp` | `VegetationTile::relayer()` |  |
| `vegetation_tile_biomee.mod.f90` | `reduce()` | `src/biomee_tile.cpp` | `VegetationTile::reduce()` |  |
| `vegetation_tile_biomee.mod.f90` | `kill_lowdensity_cohorts()` | `src/biomee_tile.cpp` | `VegetationTile::kill_lowdensity_cohorts()` |  |
| `vegetation_tile_biomee.mod.f90` | `zero_diagnostics()` | `src/biomee_tile.cpp` | `VegetationTile::zero_diagnostics()` |  |
| `vegetation_tile_biomee.mod.f90` | `zero_daily_diagnostics()` | `src/biomee_tile.cpp` | `VegetationTile::zero_daily_diagnostics()` |  |
| `vegetation_tile_biomee.mod.f90` | `hourly_diagnostics()` | `src/biomee_tile.cpp` | `VegetationTile::hourly_diagnostics()` |  |
| `vegetation_tile_biomee.mod.f90` | `daily_diagnostics()` | `src/biomee_tile.cpp` | `VegetationTile::daily_diagnostics()` |  |
| `vegetation_tile_biomee.mod.f90` | `annual_diagnostics()` | `src/biomee_tile.cpp` | `VegetationTile::annual_diagnostics()` |  |
| `vegetation_tile_biomee.mod.f90` | `annual_diagnostics_post_mortality()` | `src/biomee_tile.cpp` | `VegetationTile::annual_diagnostics_post_mortality()` |  |
| `vegetation_tile_biomee.mod.f90` | `plant2soil()` | `src/biomee_tile.cpp` | `VegetationTile::plant2soil()` |  |
| `vegetation_tile_biomee.mod.f90` | `initialize_vegn_tile()` | `src/biomee_tile.cpp` | `VegetationTile::initialize_vegn_tile()` |  |
| `vegetation_tile_biomee.mod.f90` | `aggregate_pools()` | `src/biomee_tile.cpp` | `VegetationTile::aggregate_pools()` |  |
| `vegetation_tile_biomee.mod.f90` | `aggregate_cohorts()` | `src/biomee_tile.cpp` | `VegetationTile::aggregate_cohorts()` |  |
| `vegetation_tile_biomee.mod.f90` | `lu_props()` | `src/biomee_tile.cpp` | `VegetationTile::lu_props()` |  |
| `vegetation_tile_biomee.mod.f90` | `recover_N_balance()` | `src/biomee_tile.cpp` | `VegetationTile::recover_N_balance()` |  |

### 3.5 Cohort state and linked list (`md_cohort`, `md_cohort_linked_list`)

| Fortran file | Fortran module / symbol | `rsofuncpp` file | `rsofuncpp` symbol | Notes |
|---|---|---|---|---|
| `cohort_biomee.mod.f90` | `module md_cohort`, `type(cohort)`, `can_be_merged_with()` | `src/biomee_cohort.cpp` + `src/biomee.h` | `struct Cohort`, `Cohort::can_be_merged_with()` | Also `Cohort::merge_in()`, `reset_cohort()`, `initialize_cohort_from_biomass()`, `init_bl_br()`. |
| `cohort_linked_list_biomee.mod.f90` | `module md_cohort_linked_list`, `length()`, `head()`, `detach_item()`, `destroy_item()`, `insert_item()`, `create_uid()`, `next()` | `src/biomee_tile.cpp` + `src/biomee.h` | `std::list<Cohort> cohorts` and `killed_cohorts`; `VegetationTile::create_cohort()` (uid generator), `split/merge/thin/relayer/reduce` | C++ uses `std::list` plus `std::vector` output buffers. |

### 3.6 Annual vegetation processes (`md_vegetation_processes_biomee`)

| Fortran file | Fortran function / subroutine | `rsofuncpp` file | `rsofuncpp` symbol | Notes |
|---|---|---|---|---|
| `vegetation_processes_biomee.mod.f90` | `vegn_CNW_budget()` | `src/biomee_annual.cpp` | `vegn_CNW_budget()` | Fast-step C, N, water budget. |
| `vegetation_processes_biomee.mod.f90` | `plant_respiration()` | `src/biomee_annual.cpp` | `plant_respiration()` |  |
| `vegetation_processes_biomee.mod.f90` | `fetch_CN_for_growth()` | `src/biomee_annual.cpp` | `fetch_CN_for_growth()` |  |
| `vegetation_processes_biomee.mod.f90` | `vegn_growth_EW()` | `src/biomee_annual.cpp` | `vegn_growth_EW()` |  |
| `vegetation_processes_biomee.mod.f90` | `vegn_phenology()` | `src/biomee_annual.cpp` | `vegn_phenology()` |  |
| `vegetation_processes_biomee.mod.f90` | `Seasonal_fall()` | `src/biomee_annual.cpp` | `Seasonal_fall()` |  |
| `vegetation_processes_biomee.mod.f90` | `vegn_nat_mortality()` | `src/biomee_annual.cpp` | `vegn_nat_mortality()` |  |
| `vegetation_processes_biomee.mod.f90` | `vegn_annual_starvation()` | `src/biomee_annual.cpp` | `vegn_annual_starvation()` |  |
| `vegetation_processes_biomee.mod.f90` | `vegn_reproduction()` | `src/biomee_annual.cpp` | `vegn_reproduction()` |  |
| `vegetation_processes_biomee.mod.f90` | `cohort_can_reproduce()` | `src/biomee_annual.cpp` | `cohort_can_reproduce()` |  |
| `vegetation_processes_biomee.mod.f90` | `update_plant_pools()` | `src/biomee_annual.cpp` | `update_plant_pools()` |  |
| `vegetation_processes_biomee.mod.f90` | `vegn_tissue_turnover()` | `src/biomee_annual.cpp` | `vegn_tissue_turnover()` |  |
| `vegetation_processes_biomee.mod.f90` | `vegn_N_uptake()` | `src/biomee_annual.cpp` | `vegn_N_uptake()` |  |
| `vegetation_processes_biomee.mod.f90` | `SOMdecomposition()` | `src/biomee_annual.cpp` | `SOMdecomposition()` |  |
| `vegetation_processes_biomee.mod.f90` | `A_function()` | `src/biomee_annual.cpp` | `A_function()` | Soil decomposition temperature/moisture. |
| `vegetation_processes_biomee.mod.f90` | `kill_old_grass()` | `src/biomee_annual.cpp` | `kill_old_grass()` |  |

### 3.7 Fast GPP and soil water (`md_gpp_biomee`, `md_soil_biomee`)

| Fortran file | Fortran module / symbol | `rsofuncpp` file | `rsofuncpp` symbol | Notes |
|---|---|---|---|---|
| `gpp_biomee.mod.f90` | `gpp()` | `src/biomee_gpp_soil.cpp` | `gpp()` | Fast-step C/N/water budget calls this per cohort. |
| `gpp_biomee.mod.f90` | `gs_leuning()` | `src/biomee_gpp_soil.cpp` | `gs_leuning()` | Farquhar–Leuning photosynthesis branch (`method_photosynth == "gs_leuning"`). |
| `gpp_biomee.mod.f90` | `qscomp()` | `src/biomee_gpp_soil.cpp` | `qscomp()` | Saturated specific humidity. |
| `soil_biomee.mod.f90` | `water_supply_layer()` | `src/biomee_gpp_soil.cpp` | `water_supply_layer()` |  |
| `soil_biomee.mod.f90` | `SoilWaterDynamicsLayer()` | `src/biomee_gpp_soil.cpp` | `SoilWaterDynamicsLayer()` |  |

### 3.8 Multi-LU / LULUC / output plumbing

| Fortran file | Fortran module / symbol | `rsofuncpp` file | `rsofuncpp` symbol | Notes |
|---|---|---|---|---|
| `aggregated_tile_biomee.mod.f90` | `module md_aggregated_tile_biomee`, `initialize()`, `shut_down()`, `update_lu_fractions()`, `populate_outarrays()`, `populate_outcohorts()`, `populate_outdaily()` | `src/biomee_aggregated.cpp` | `class AggregatedTile` methods | Landscape-level container, LULUC transitions and output copy. |
| `lu_tile_biomee.mod.f90` | `module md_lu_tile_biomee`, `type(lu_tile_type)`, `shut_down()` | `src/biomee_aggregated.cpp` + `src/biomee.h` | `struct LuTile`, `LuTile::shut_down()` | Single fractional land-use tile. |

---

## 4. Calibration and cost functions (R layer)

| `rsofun` R file | `rsofun` function | `rsofuncpp` R file | `rsofuncpp` function | Notes |
|---|---|---|---|---|
| `R/calib_sofun.R` | `calib_sofun()` | `R/calib_sofun.R` | `calib_sofun()` | `GenSA` / `BayesianTools` dispatcher. |
| `R/cost_rmse_pmodel.R` | `cost_rmse_pmodel()` | `R/cost_pmodel.R` | `cost_rmse_pmodel()` |  |
| `R/cost_likelihood_pmodel.R` | `cost_likelihood_pmodel()` | `R/cost_pmodel.R` | `cost_likelihood_pmodel()` |  |
| `R/cost_rmse_biomee.R` | `cost_rmse_biomee()` | `R/cost_biomee.R` | `cost_rmse_biomee()` |  |
| `R/cost_likelihood_biomee.R` | `cost_likelihood_biomee()` | `R/cost_biomee.R` | `cost_likelihood_biomee()` |  |

These are pure R; they call the model functions and optimizers, not the compiled Fortran directly.

---

## 5. Files that are *not* ported / intentionally absent

| `rsofun` file / feature | Status in `rsofuncpp` | Notes |
|---|---|---|
| `main_pmodel.mod.f90` `pmodel_onestep_f()` big-Δ13C / leaf-trait mode | Partially via `src/pmodel.cpp` `calc_pmodel_cpp()` | The full one-step `rsofun::pmodel()` interface (isotope, big delta) is not yet exported as a public R function. |
| `p-hydro` / hydraulic trait routines | Not implemented | Intentionally out of scope for this port. |
| `rsofun_doc` external data | Optional test-only | Referenced via `RSOFUN_DOC_DIR` environment variable. |

---

## 6. How to use this dictionary

1. Locate the Fortran module/subroutine you are interested in.
2. The *C++ file* column tells you where the modern implementation lives.
3. The *C++ symbol* column gives the function, method or struct name to search for (case-sensitive).
4. If the C++ side is split across several files, the *Notes* column indicates which part of the logic is where.

For example, to find the Fortran `md_gpp_biomee::gpp()` implementation in C++:

```bash
cd /home/ubuntu/repos/rsofuncpp
grep -n "void gpp" src/biomee_gpp_soil.cpp
```

For the P-model leaf-level math:

```bash
grep -n "pmodel_core\|calc_optimal_chi" src/pmodel.h
```

For the BiomeE steering loop:

```bash
grep -n "run_biomee_bysite_core\|biosphere_annual" src/biomee_bysite.cpp src/biomee_tile.cpp
```
