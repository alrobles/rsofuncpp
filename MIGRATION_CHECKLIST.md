# rsofuncpp migration checklist

Checklist of remaining work to consider the `rsofun` → `rsofuncpp` migration complete and CRAN-ready.

## Done

- [x] P-model time series (`run_pmodel_bysite` / `runread_pmodel`) in C++17 with parity ~1e-13 vs Fortran.
- [x] P-model cost functions (`cost_rmse_pmodel`, `cost_likelihood_pmodel`) and `calib_sofun()` with GenSA.
- [x] BiomeE full C++17 backend (daily GPP/soil, annual vegetation, mortality, reproduction, SOM, N uptake, LULUC).
- [x] BiomeE `gs_leuning` and LULUC driver tests passing within `rsofun` tolerances.
- [x] Cross-language parity tests and transparency tests against `rsofun`.
- [x] FluxDataKit v3.4.2 per-site `kphio` benchmark (Devin + KU HPC cluster) confirming parity and speedup.
- [x] Benchmark boxplots and mini-report in `inst/benchmarks/`.
- [x] GitHub Actions CI (R-CMD-check multi-OS, test-coverage, pkgdown) green.
- [x] `R CMD check --as-cran --no-manual` passing with 0 errors, 0 warnings.

## Priorities (current)

| Priority | Item | Status |
|----------|------|--------|
| 1 | BiomeE calibration in `calib_sofun()` | Done |
| 2 | Vignette: P-model usage replicating `rsofun` | Done |
| 3 | OpenMP parallel multi-site runs for dramatic speedup | Done |
| 4 | BiomeE `Density` 0.31 % → 0 % with `real32` emulation | Pending |
| 5 | Stan prototype for Bayesian calibration | Pending |

## Pending

### 1. BiomeE `Density` parity to 1e-5

- [ ] Decide whether to emulate Fortran `real32` arithmetic across the BiomeE core or keep the documented 0.3 % residual.
- [ ] If emulating `real32`: templatise or cast state variables, allometry, `bl_max`/`plabl`, and soil pools to `float`.
- [ ] Re-run `biomee_p_model_drivers` parity test and verify `Density` diff < 1e-5.

### 2. BiomeE calibration infrastructure

- [x] Implement `cost_rmse_biomee()`.
- [x] Implement `cost_likelihood_biomee()`.
- [x] Extend `calib_sofun()` to accept BiomeE targets and dispatch to the new cost functions.
- [x] Add tests with a small BiomeE driver subset (short spin-up) for calibration.

### 3. Bayesian / Stan calibration (optional, pending PI decision)

- [ ] Decide: keep `GenSA`/`BayesianTools` or integrate `cmdstanr`/`rstan`.
- [ ] If Stan: either rewrite likelihood in Stan or expose the C++ core as an external function with autodiff support.
- [ ] Add `method = "stan"` to `calib_sofun()` with tests.

### 4. CRAN preflight

- [x] Write `pmodel_use` vignette.
- [ ] Write `biomee_use` vignette.
- [ ] Review and publish `pkgdown` site.
- [ ] Test on `win-builder` and `R-hub`.
- [x] Resolve or document the `R CMD check` NOTEs in `cran-comments.md`.
- [x] Verify installed package size; current build is below the NOTE threshold.

### 5. Documentation & release

- [x] Update `README.md` status table with final BiomeE parity and calibration status.
- [x] Finalise `NEWS.md` and keep version at `0.1.0` until CRAN release (bump to `0.2.0` if BiomeE calibration is added before release).
- [ ] Archive a release on Zenodo with a persistent DOI.

## Notes

- Priority order is now `4 (Density real32) > 5 (CRAN release) > 3 (Stan)`. `1`, `2` and `3` of the previous list are complete; `3` corresponds to old `5` (Stan).
- The Fortran `real32` `Density` residual is documented as a numerical artifact of the less-precise Fortran reference in `inst/parity-notes/biomee-density-parity.md`.
