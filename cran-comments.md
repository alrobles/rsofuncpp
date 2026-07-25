## CRAN submission comments

## Test environments

* Local: Ubuntu 22.04, R 4.1.2, x86_64-pc-linux-gnu
* GitHub Actions: Ubuntu release/devel, macOS release, Windows release
* (Planned) win-builder: R-devel
* (Planned) R-hub: Ubuntu, Windows, macOS

## R CMD check results

`R CMD check --as-cran --no-manual` passes with:

0 errors | 0 warnings | 4 notes

### Notes

* **New submission.**
* **Possibly invalid URLs in `DESCRIPTION`/`man/rsofuncpp-package.Rd`:**
  `https://github.com/alrobles/rsofuncpp` and
  `https://github.com/alrobles/rsofuncpp/issues` return 404 in the local
  checker because the repository is currently private. The repository will be
  made public before CRAN release and the URLs are otherwise correct.
* **Suggested package not available for checking:** `BayesianTools` is an
  optional dependency used only when `calib_sofun(..., method = "BayesianTools")`
  is requested. It is available from CRAN and will be present in CRAN's check
  environment; the local test environment uses an older R toolchain that cannot
  build its current dependency chain.
* **Installed package size:** `libs/` is ~4.2 Mb (total ~5.8 Mb) due to the
  C++17 backend. Debug symbols are now stripped in `src/Makevars` on Linux to
  keep the size as small as possible.
* **GNU make:** `SystemRequirements` already lists `GNU make` because the
  package uses `src/Makevars` with GNU-make conditionals.
* **Time verification:** The `unable to verify current time` note is an
  environment artefact of the local container and does not affect the package.
