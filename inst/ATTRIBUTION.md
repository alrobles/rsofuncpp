# Attribution

`rsofuncpp` is an independent downstream reimplementation of the `rsofun` R package. All scientific concepts, model equations, parameter defaults, and validation data originate from the `rsofun` project and the publications listed below.

## Original software and source code

- `rsofun` on GitHub: https://github.com/geco-bern/rsofun
- `rsofun` CRAN package: https://cran.r-project.org/package=rsofun
- Original authors and maintainers (from `rsofun` DESCRIPTION):
  - Benjamin D. Stocker
  - Koen Hufkens
  - Fabian Bernhard
  - Josefa Arán Paredes
  - Tyler W. Davis (earlier releases)

## Key references

1. **Paredes, J. A., Bernhard, F., Hufkens, K., Marcadella, M., & Stocker, B. D. (2025).** rsofun v5.1: a model-data integration framework for simulating ecosystem processes. *Geoscientific Model Development*, 18, 9855–9884. https://doi.org/10.5194/gmd-18-9855-2025

2. **Stocker, B. D., Wang, H., Smith, N. G., et al. (2020).** Development and evaluation of a geographically scalable plant phenology model. *Geoscientific Model Development*, 13, 1545–1581. https://doi.org/10.5194/gmd-13-1545-2020

## What `rsofuncpp` adds

- A C++17/Rcpp implementation of the P-model and BiomeE simulation kernels.
- Pure-R reference implementations (`*_r`) retained for cross-language parity testing.
- Multi-site parallel execution for the P-model.
- Calibration cost functions and a `calib_sofun()` dispatcher compatible with `GenSA` and `BayesianTools`.
- A numerical parity and benchmark suite against the original Fortran backend.

This package is distributed under the same license as `rsofun` (GPL >= 3) and is not an official release or fork of the upstream project.
