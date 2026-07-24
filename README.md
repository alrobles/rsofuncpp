# rsofuncpp

<!-- badges: start -->
[![R-CMD-check](https://github.com/alrobles/rsofuncpp/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/alrobles/rsofuncpp/actions/workflows/R-CMD-check.yaml)
[![test-coverage](https://github.com/alrobles/rsofuncpp/actions/workflows/test-coverage.yaml/badge.svg)](https://github.com/alrobles/rsofuncpp/actions/workflows/test-coverage.yaml)
<!-- badges: end -->

`rsofuncpp` is a drop-in, C++17/Rcpp replacement for the [`rsofun`](https://github.com/geco-bern/rsofun) ecosystem model package. It preserves the public R API and bundled validation data while removing the Fortran 90 build dependency.

## Status

| Model | Status | Backend | Parity |
|-------|--------|---------|--------|
| P-model | Ready | C++17 / Rcpp | vs `rsofun` Fortran output |
| BiomeE  | In progress | Stage 1 R reference + Stage 2 C++17 scaffold | vs bundled Fortran outputs |
| Calibration | Partial | R wrappers (`GenSA`, optional `BayesianTools`) | Stan design in `inst/stan/` |

The package follows the SSDLC used across the alrobles R portfolio: a pure-R reference (`_r`) is retained, a C++17 implementation (`_cpp`) is added, and `testthat` parity tests (`test-*_cpp_vs_r.R`) gate public dispatch.

## Installation

```r
# install.packages("remotes")
remotes::install_github("alrobles/rsofuncpp")
```

## Quick start

```r
library(rsofuncpp)

data(p_model_drivers)
out <- runread_pmodel(drivers = p_model_drivers, par = list(
  kphio           = 0.04998,
  kphio_par_a     = 0.0,
  kphio_par_b     = 1.0,
  soilm_thetastar = 144.0,
  soilm_betao     = 0.0,
  beta_unitcostratio = 146.0,
  rd_to_vcmax     = 0.014,
  tau_acclim      = 30.0,
  kc_jmax         = 0.41
))

head(out$data[[1]])
```

See `vignette("pmodel_use")` (TODO) and `?run_pmodel_bysite` for details.

## Development

```r
R CMD build .
R CMD check --as-cran --no-manual .
```

## License

GPL (>= 3)

## References

Stocker, B. D., Wang, H., Smith, N. G., et al. (2020). Development and evaluation of a geographically scalable plant phenology model. *Geoscientific Model Development*, 13, 1545–1581. <doi:10.5194/gmd-13-1545-2020>.
