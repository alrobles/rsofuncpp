# rsofuncpp 0.1.0 (development)

* Add `calib_sofun()` dispatcher with `method = "GenSA"` and optional
  `method = "BayesianTools"`, using pure-R cost functions
  `cost_rmse_pmodel()` and `cost_likelihood_pmodel()`.
* Input validation with `checkmate` in `run_pmodel_bysite()`,
  `runread_pmodel()`, `cost_rmse_pmodel()`, `cost_likelihood_pmodel()`
  and `calib_sofun()`.
* Bundle BiomeE example drivers and validation data
  (`biomee_p_model_drivers`, `biomee_validation`, etc.).
* GitHub Actions workflows for `R-CMD-check` (Ubuntu, macOS, Windows),
  `test-coverage`, and `pkgdown`.
* Add `cran-comments.md` and refine `DESCRIPTION` for CRAN preflight.
* Stan calibration design in `inst/stan/README.md` and skeleton
  `inst/stan/pmodel_calibration.stan`.
* C++17 time-series P-model backend `run_pmodel_cpp_bysite()` and
  `runread_pmodel_cpp()` (Rcpp export `run_pmodel_cpp_bysite_impl()`),
  porting the pure-R reference `.run_pmodel_r_bysite()` (solar, water
  balance, gpp, isotope tracking, soil temperature, daily diagnostics and
  the spinup/recycle year-doy driver loop) to C++ with machine-precision
  parity against `run_pmodel_r_bysite()` on the bundled `p_model_drivers`.
* Rename `src/pmodel.hpp` to `src/pmodel.h` (CRAN-recognised header
  extension); it now also backs the time-series kernel.
* Public P-model API `run_pmodel_bysite()` and `runread_pmodel()` matching
  `rsofun::run_pmodel_f_bysite()` / `runread_pmodel_f()` signatures and
  output columns.
* Pure-R Stage 1 reference `run_pmodel_r_bysite()` and `runread_pmodel_r()`
  that reproduce Fortran outputs to ~1e-5 relative for the bundled
  `p_model_drivers` example (spinup + 6-year transient).
* Bundle `p_model_drivers` example data and a Fortran reference output in
  `inst/extdata/pmodel_f_ref.rds` for regression tests.
* Fix package-level constant collision that caused `calc_patm_r()` to use
  the wrong reference temperature when `R/pmodel_r.R` and
  `R/pmodel_bysite_r.R` were loaded together.
* Add `tests/testthat/helper-compare.R` with a direct `.Call` to the
  `rsofun` Fortran `.so` and a `test-pmodel_transparency.R` test that
  compares `rsofuncpp::run_pmodel_bysite()` against the live `rsofun`
  Fortran output (the `rsofun` R wrappers depend on an older `dplyr`
  stack, so the helpers bypass them).

# rsofuncpp 0.0.0.9000 (development)

* Initial package skeleton with C++17 / Rcpp / RcppParallel build setup.
