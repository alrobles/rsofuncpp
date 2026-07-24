# rsofuncpp 0.1.0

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
