#!/bin/bash
# This script runs inside the Apptainer container on the KU HPC cluster.
REPO="$1"
DATA_DIR="$2"

set -euo pipefail

export FLUXDATAKIT_DATA="${DATA_DIR}/rsofun_driver_data_v3.4.2.rds"

cd "${REPO}"

lib="${DATA_DIR}/R_libs"
rm -rf "${lib}/rsofuncpp" "${lib}/00LOCK-rsofuncpp"

cat > /tmp/install_rsofuncpp.R <<'EOF'
lib <- Sys.getenv("R_LIBS_USER")
if (nchar(lib) == 0 || !dir.exists(lib)) {
  stop("R_LIBS_USER is not set or does not exist")
}
message("Using user library: ", lib)
required <- c("Rcpp", "RcppParallel", "checkmate", "GenSA", "testthat")
missing <- required[!sapply(required, requireNamespace, quietly = TRUE)]
if (length(missing) > 0) {
  message("Installing missing packages: ", paste(missing, collapse = ", "))
  install.packages(missing, repos = "https://cloud.r-project.org", lib = lib)
}

# Always reinstall rsofuncpp from source so the container uses the exact
# code in this checkout (the installed user library may be stale).
if (requireNamespace("rsofuncpp", quietly = TRUE)) {
  message("Removing existing rsofuncpp installation")
  remove.packages("rsofuncpp", lib = lib)
}
message("Installing rsofuncpp from ", getwd(), " into ", lib)
install.packages(".", repos = NULL, type = "source", lib = lib,
                 INSTALL_opts = c("--no-staged-install"))
EOF

Rscript /tmp/install_rsofuncpp.R

cd "${REPO}/inst/benchmarks"
Rscript fluxdatakit_benchmark.R 337 "${DATA_DIR}/fluxdatakit_benchmark_results.csv"
