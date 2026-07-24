# rsofuncpp project status report

## Summary

`rsofuncpp` is a drop-in, C++17/Rcpp replacement for the `rsofun` ecosystem model package. It preserves the public R API, removes the Fortran 90 build dependency, and follows the SSDLC (pure-R `_r` reference, C++17 `_cpp` implementation, parity tests `_cpp_vs_r`).

This report was generated on 2026-07-23. It covers the state of the P-model, BiomeE, calibration infrastructure, testing, CI/CD, and the remaining work to reach CRAN readiness.

## Executive status

| Component | Status | Backend | Parity vs Fortran | Notes |
|-----------|--------|---------|-------------------|-------|
| P-model time series | Ready | C++17 / Rcpp | ~1e-13 relative | Public wrappers `run_pmodel_bysite()` / `runread_pmodel()` dispatch to C++ |
| P-model cost functions | Ready | Pure R | N/A | `cost_rmse_pmodel()` / `cost_likelihood_pmodel()` |
| P-model calibration | Ready | `GenSA` (+ optional `BayesianTools`) | N/A | `calib_sofun()` supports P-model calibration; Stan design skeleton exists |
| BiomeE ecosystem model | Ready | C++17 / Rcpp | within `rsofun` snapshot tolerances | Public wrappers dispatch to C++ |
| BiomeE `gs_leuning` photosynthesis | Ready | C++17 / Rcpp | within tolerances | Farquhar/Leuning branch |
| BiomeE LULUC transitions | Ready | C++17 / Rcpp | within tolerances | Multi-LU fraction tracking and `output_annual_cell` |
| BiomeE cost functions | Not started | N/A | N/A | `cost_rmse_biomee()` / `cost_likelihood_biomee()` pending |
| BiomeE calibration | Not started | N/A | N/A | `calib_sofun()` does not yet expose a BiomeE target |
| Stan / Bayesian modernisation | Design | `inst/stan/` skeleton | N/A | `cmdstanr` / `rstan` integration planned |
| CRAN readiness | In progress | N/A | N/A | `R CMD check --as-cran` clean; vignettes / pkgdown / win-builder pending |

## What is complete

### P-model

- Pure-R reference (`R/pmodel_r.R`, `R/pmodel_bysite_r.R`) that calls `rsofun`'s compiled Fortran core.
- C++17 kernel (`src/pmodel.cpp`, `src/pmodel_bysite.cpp`) exposed via `Rcpp`.
- Public wrappers `run_pmodel_bysite()` and `runread_pmodel()` dispatch to C++ by default.
- Cost functions for calibration: `cost_rmse_pmodel()` and `cost_likelihood_pmodel()`.
- `calib_sofun()` driver with `GenSA` and optional `BayesianTools` support.
- Cross-language parity tests (`tests/testthat/test-pmodel_*.R`) and transparency tests against `rsofun`.

### BiomeE

- Pure-R reference (`R/run_biomee_bysite_r.R`) that builds the arguments for `rsofun`'s `biomee_f_C` Fortran routine.
- Full C++17 backend:
  - Cohort data model and allometry (`src/biomee_cohort.cpp`, `src/biomee.h`).
  - Vegetation tile / cohort management (`src/biomee_tile.cpp`).
  - Daily GPP and soil-water routines (`src/biomee_gpp_soil.cpp`), including P-model and `gs_leuning` branches.
  - Annual vegetation processes (`src/biomee_annual.cpp`): phenology, growth/allocation, mortality, reproduction, SOM, N uptake.
  - LULUC aggregation (`src/biomee_aggregated.cpp`).
  - Annual driver and output plumbing (`src/biomee_bysite.cpp`).
- Public wrappers `run_biomee_bysite()` and `runread_biomee()` dispatch to C++ by default.
- Cross-language parity tests for `biomee_p_model_drivers`, `biomee_gs_leuning_drivers`, and `biomee_p_model_luluc_drivers`.

### Quality gates

- `R CMD check --as-cran --no-manual` passes with **0 errors, 0 warnings** (5 expected NOTEs: new submission, private GitHub URLs, `BayesianTools` Suggests not installed, installed size ~5.5 Mb, GNU make).
- `devtools::test()` passes with **1210 tests**.
- GitHub Actions: `R-CMD-check` (Ubuntu, macOS, Windows), `test-coverage`, and `pkgdown` are green.

## Merged PRs

| PR | Summary | Date |
|----|---------|------|
| #1 | Improved migration `DESIGN.md` with SSDLC and CI plan | 2026-07-22 |
| #2 | Package skeleton + P-model C++17 kernel with R reference parity | 2026-07-22 |
| #3 | Pure-R P-model time series parity with `rsofun` Fortran API | 2026-07-22 |
| #4 | Cross-package transparency tests with `rsofun` Fortran helper | 2026-07-22 |
| #5 | Public P-model wrappers switched to C++ backend | 2026-07-22 |
| #6 | Cost functions for P-model (`cost_rmse_pmodel`, `cost_likelihood_pmodel`) | 2026-07-22 |
| #7 | `calib_sofun` dispatcher with `GenSA` and optional `BayesianTools` | 2026-07-22 |
| #8 | BiomeE Stage 1 pure-R reference + Stage 2 C++17 scaffold | 2026-07-23 |
| #9 | BiomeE Stage 2 C++17 data model + deterministic core | 2026-07-23 |
| #10 | BiomeE C++17 tile data model, output plumbing and `biosphere_annual` skeleton | 2026-07-23 |
| #11 | BiomeE fast-step GPP and soil-water routines | 2026-07-23 |
| #12 | BiomeE daily/annual vegetation processes (CNW budget, phenology, growth, mortality, etc.) | 2026-07-23 |
| #13 | Documented BiomeE `Density` parity caveat and parked 1e-5 work | 2026-07-23 |
| #14 | Added placeholder tests for `gs_leuning` and LULUC drivers | 2026-07-23 |
| #15 | Implemented `gs_leuning` photosynthesis and LULUC transitions in C++17 | 2026-07-23 |
| #16 | Aligned Fortran-style threshold guards; reduced `Density` transient from ~6% to ~0.3% | 2026-07-23 |
| #17 | Added `Density` parity report showing Fortran `real32` artifact | 2026-07-23 |

## Known pending issues

### 1. BiomeE `Density` 1e-5 parity

- **Current residual:** `output_annual_tile$Density` max relative diff ~0.31 % at year 54 of the `biomee_p_model_drivers` 250-year spin-up.
- **Root cause:** The Fortran reference uses `real32` (`float`) for all cohort and soil state variables. The C++17 backend uses `double`. A single understory cohort (`cID = 29`) crosses the `vegn_annual_starvation()` threshold one year earlier in C++ because `bl_max`/`plabl` differ at the 6th–7th significant digit after 50+ years of daily C/N fluxes.
- **Implication:** This is a numerical artifact of the less-precise Fortran reference, not a logic bug. The C++17 result is mathematically more accurate.
- **Path to 1e-5:** Emulate Fortran `real32` arithmetic across the BiomeE core (state variables, allometry, soil pools). Documented in `inst/parity-notes/biomee-density-parity.md`.

### 2. BiomeE cost functions

- `cost_rmse_biomee()` and `cost_likelihood_biomee()` are not implemented.
- `calib_sofun()` currently only dispatches to P-model targets.
- This is the next functional block after the `Density` parity decision.

### 3. Bayesian / Stan calibration

- A design skeleton exists in `inst/stan/pmodel_calibration.stan` and `inst/stan/README.md`.
- No runtime `cmdstanr` / `rstan` integration is wired yet.
- Decision needed: whether to modernise the calibration layer with Stan or keep `GenSA`/`BayesianTools`.

### 4. CRAN / pkgdown / vignettes

- `R CMD check --as-cran --no-manual` is clean.
- Vignettes (`pmodel_use`, `biomee_use`) are TODOs in README.
- `pkgdown` workflow is present but the site needs review before going public.
- `win-builder` / `R-hub` testing not yet performed.
- Installed package size is 5.5 Mb (NOTE); acceptable but should be watched.

## Metrics

| Metric | Value |
|--------|-------|
| Version | 0.1.0 |
| Exported R functions | 17 |
| C++ source files | 8 (`*.cpp`) + headers |
| Tests | 1210 |
| `R CMD check` errors | 0 |
| `R CMD check` warnings | 0 |
| GitHub Actions checks | 5 / 5 passing |
| Open pull requests | 0 |

## Next steps (prioritised)

1. **Decide on `Density` 1e-5 parity.** Either invest in Fortran `real32` emulation or accept the documented 0.3 % residual as a numerical artifact and move on.
2. **Implement BiomeE cost functions** (`cost_rmse_biomee`, `cost_likelihood_biomee`) and extend `calib_sofun()` to BiomeE targets.
3. **Finish Stan / Bayesian calibration integration** if the PI decides to modernise this layer.
4. **CRAN preflight:** vignettes, pkgdown review, `win-builder` / `R-hub`, address the five expected NOTEs in `cran-comments.md`.

## References

- `DESIGN.md` — migration architecture and SSDLC plan.
- `inst/parity-notes/biomee-density-parity.md` — detailed `Density` parity analysis.
- `NEWS.md` — per-PR changelog.
- `cran-comments.md` — CRAN submission notes.
