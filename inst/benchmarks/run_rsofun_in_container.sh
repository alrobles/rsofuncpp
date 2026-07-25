#!/bin/bash
# This script runs inside the Apptainer container on the KU HPC cluster.
REPO="$1"
DATA_DIR="$2"

set -euo pipefail

export FLUXDATAKIT_DATA="${DATA_DIR}/rsofun_driver_data_v3.4.2.rds"

cd "${REPO}"

lib="${DATA_DIR}/R_libs_rsofun_cran"
rm -rf "${lib}/rsofun" "${lib}/00LOCK-rsofun" "${lib}/multidplyr" "${lib}/00LOCK-multidplyr"

cat > /tmp/install_rsofun.R <<'EOF'
lib <- Sys.getenv("R_LIBS_USER")
if (nchar(lib) == 0 || !dir.exists(lib)) {
  stop("R_LIBS_USER is not set or does not exist")
}
message("Using user library: ", lib)

# The geospatial container ships with dplyr 1.1.4.  Previous remotes/GitHub
# installs pulled a dev version of multidplyr that required dplyr >= 1.2.0,
# which is not released.  We therefore install multidplyr from CRAN explicitly
# before rsofun, and use install.packages("rsofun") instead of remotes from
# GitHub.
if (!requireNamespace("multidplyr", quietly = TRUE)) {
  message("Installing multidplyr from CRAN")
  install.packages("multidplyr", repos = "https://cloud.r-project.org", lib = lib)
}

# Always reinstall rsofun from CRAN so the baseline uses the published
# Fortran .so and not a stale local build.
if (requireNamespace("rsofun", quietly = TRUE)) {
  message("Removing existing rsofun installation")
  remove.packages("rsofun", lib = lib)
}
message("Installing rsofun from CRAN")
install.packages(
  "rsofun",
  repos        = "https://cloud.r-project.org",
  lib          = lib,
  dependencies = TRUE,
  INSTALL_opts = c("--no-staged-install")
)
EOF

Rscript /tmp/install_rsofun.R

cd "${REPO}/inst/benchmarks"
Rscript rsofun_direct_baseline.R 337 "${DATA_DIR}/rsofun_direct_baseline_results.csv"
