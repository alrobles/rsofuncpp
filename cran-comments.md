## CRAN submission comments

## Test environments

* Local: Ubuntu 22.04, R 4.1.2, x86_64-pc-linux-gnu
* (Planned) win-builder: R-devel
* (Planned) R-hub: Ubuntu, Windows, macOS

## R CMD check results

0 errors | 0 warnings | 5 notes

### Notes

* New submission.
* Possibly invalid URLs in `DESCRIPTION`/`man/rsofuncpp-package.Rd`: the GitHub
  repository is currently private and will be made public before release; the
  URLs are otherwise correct.
* `GNU make` is listed in `SystemRequirements` because the package uses a
  `src/Makevars` file.
* Packages suggested but not available in the local check environment:
  `BayesianTools` and `rsofun`. Both are optional dependencies used only for
  calibration (`BayesianTools`) and cross-package transparency tests
  (`rsofun`). They are not required to install or load the package, and are
  available from CRAN.
* Installed size is 5.3 MB, primarily the compiled C++17 backend (4.1 MB
  shared object).
