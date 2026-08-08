# Consistency tests

This document summarises the numerical consistency tests between `rsofuncpp` and the upstream `rsofun` Fortran backend, and the forcing combinations / model setups they cover.

## P-model

### Drivers and forcing

- **Built-in test drivers:** `p_model_drivers` (four FLUXNET sites).
- **Large-scale benchmark:** FluxDataKit v3.4.2 (Zenodo 14808331) — 337 FLUXNET/ICOS eddy-covariance sites with daily forcing.
- **Forcing variables used by the P-model:**
  - `date`, `year_dec`
  - Photosynthetic photon flux density (`ppfd`)
  - Air temperature (`tc`)
  - Vapour pressure deficit (`vpd`)
  - Atmospheric CO2 (`co2`)
  - Atmospheric pressure (`patm`)
  - Fraction of absorbed photosynthetically active radiation (`fapar`)
  - Soil moisture (`soilm`)
  - Precipitation, snow, minimum/maximum temperature (used by SPLASH soil-water balance)

### Model setup

- P-model daily time series (`params_siml$onestep = FALSE`).
- ORG parameter set from Stocker et al. 2020 GMD (`kphio`, `beta_unitcostratio = 146`, `soilm_thetastar = 0.6 * whc`, etc.).
- Optional spin-up and recycling years configured per site.

### Tests

| Test file | What it compares | Tolerance |
|-----------|------------------|-----------|
| `tests/testthat/test-pmodel_bysite_r_vs_fortran.R` | Pure-R reference (`run_pmodel_r_bysite`) vs `rsofun` Fortran `.Call` | `1e-10` |
| `tests/testthat/test-pmodel_cpp_vs_r.R` | C++17 backend (`run_pmodel_cpp_bysite`) vs pure-R reference | `1e-10` |
| `tests/testthat/test-pmodel_bysite_cpp_vs_r.R` | Public `run_pmodel_bysite()` vs reference | `1e-10` |
| `tests/testthat/test-pmodel_transparency.R` | Cross-package comparison with `rsofun::run_pmodel_f_bysite` on identical drivers | `1e-10` |
| `tests/testthat/test-rsofun_doc_gpp.R` | `runread_pmodel()` on `rsofun_doc` daily GPP drivers | `1e-10` |
| `inst/benchmarks/fluxdatakit_benchmark.R` + `rsofun_direct_baseline.R` | Per-site `kphio` calibration, 337 sites, C++ vs Fortran | `kphio` diff < 1e-5; RMSE diff < 1e-5 |

### Results

- P-model outputs (GPP, `vcmax`, `jmax`, `vcmax25`, `jmax25`, `chi`, `iwue`, `wscal`, etc.) match the Fortran reference to ~1e-13 relative tolerance for the built-in drivers.
- FluxDataKit calibration: `kphio` mean absolute difference = 1.18e-06; max = 2.32e-05 across 337 sites; final RMSE max difference = 8.52e-06.

## BiomeE

### Drivers and forcing

- `biomee_p_model_drivers` — 250-year spin-up, P-model photosynthesis.
- `biomee_gs_leuning_drivers` — Farquhar/Leuning (`gs_leuning`) photosynthesis branch.
- `biomee_p_model_luluc_drivers` — P-model photosynthesis with land-use/land-cover change (LULUC) transitions.

### Model setup

- Daily climate forcing (temperature, precipitation, VPD, CO2, PPFD, etc.).
- Site info: latitude, elevation, soil water holding capacity.
- Cohort initialisation (`init_cohort`) with species parameters (`params_species`).
- Tile parameters (`params_tile`).
- Soil initial pools (`init_soil`).
- For LULUC: `init_lu` and `luc_forcing` arrays.

### Tests

| Test file | What it compares | Tolerance |
|-----------|------------------|-----------|
| `tests/testthat/test-biomee_r_vs_fortran.R` | Pure-R reference vs `rsofun` `biomee_f_C` | site-dependent; documented per variable |
| `tests/testthat/test-biomee_cpp_vs_r.R` | C++17 backend vs pure-R reference | `1e-6` for most variables |

### Results

- BiomeE outputs agree with the Fortran reference within the tolerances used in `rsofun`'s own test snapshots.
- The largest remaining residual is in `output_annual_tile$Density` (~0.31 % relative difference at year 54 of the `biomee_p_model_drivers` run). This has been traced to a `real32` accumulation difference in the original Fortran and is documented in `biomee-density-parity.md`.

## Multi-site parallelism

- **Dataset:** FluxDataKit v3.4.2, 337 sites.
- **Test:** `runread_pmodel(..., parallel = TRUE, ncores = k)` for `k = 1, 2, 4, 8, 16, 32`.
- **Check:** `all.equal()` between sequential and parallel outputs.
- **Result:** Outputs are identical across all core counts. Wall time drops from ~11.8 s (1 core) to ~0.8 s (32 cores) on the KU HPC cluster.

## Calibration

- **Optimiser:** `GenSA`.
- **Target variables:**
  - P-model: daily GPP (`gpp`).
  - BiomeE: tile-level GPP, LAI, `Density`, `Biomass` (configurable per cost function).
- **Cost functions:** `cost_rmse_pmodel()`, `cost_likelihood_pmodel()`, `cost_rmse_biomee()`, `cost_likelihood_biomee()`.
- **Cross-check:** Calibrated parameters and final RMSE from `rsofuncpp` are compared against `rsofun` Fortran calibration on the same drivers.

## Notes

- All tolerance values are relative unless stated otherwise.
- The pure-R `_r` reference implementations are retained in the package and are the ground truth for the C++ parity tests.
- `rsofuncpp` does **not** currently implement `run_pmodel_onestep_f_bysite()` (leaf trait / big-D13C one-step mode); the P-model support is for the daily time-series mode.
