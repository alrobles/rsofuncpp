#!/bin/bash
#SBATCH --job-name=rsofuncpp_pmodel_scaling
#SBATCH --partition=sixhour
#SBATCH --account=kbs
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=16G
#SBATCH --output=rsofuncpp_pmodel_scaling_%j.out
#SBATCH --error=rsofuncpp_pmodel_scaling_%j.err
#
# FluxDataKit v3.4.2 P-model parallel scaling benchmark for rsofuncpp.
# Submits a single job with 32 CPUs and runs the R script, which internally
# benchmarks 1, 2, 4, 8, 16 and 32 cores.

set -euo pipefail

REPO="${SLURM_SUBMIT_DIR}"
DATA_DIR="/home/a474r867/work/fluxdatakit_data"
SIF="${HOME}/geospatial-rserver/geospatial_latest.sif"
OUT_DIR="${REPO}/inst/benchmarks"

export FLUXDATAKIT_DATA="${DATA_DIR}/rsofun_driver_data_v3.4.2.rds"
export APPTAINERENV_FLUXDATAKIT_DATA="${FLUXDATAKIT_DATA}"
export APPTAINERENV_R_LIBS_USER="${HOME}/R/rocker-rstudio/4.2"
export APPTAINERENV_OMP_NUM_THREADS=1

if [[ ! -f "${SIF}" ]]; then
  echo "Container not found: ${SIF}" >&2
  exit 1
fi

if [[ ! -f "${FLUXDATAKIT_DATA}" ]]; then
  echo "FluxDataKit data not found: ${FLUXDATAKIT_DATA}" >&2
  exit 1
fi

mkdir -p "${OUT_DIR}"

cat > /tmp/install_rsofuncpp_scaling.R <<'EOF'
lib <- Sys.getenv("R_LIBS_USER")
if (nchar(lib) == 0 || !dir.exists(lib)) {
  stop("R_LIBS_USER is not set or does not exist")
}
message("Using user library: ", lib)
required <- c("Rcpp", "RcppParallel", "checkmate", "GenSA", "testthat", "knitr", "rmarkdown")
missing <- required[!sapply(required, requireNamespace, quietly = TRUE)]
if (length(missing) > 0) {
  message("Installing missing packages: ", paste(missing, collapse = ", "))
  install.packages(missing, repos = "https://cloud.r-project.org", lib = lib)
}

if (requireNamespace("rsofuncpp", quietly = TRUE)) {
  message("Removing existing rsofuncpp installation")
  remove.packages("rsofuncpp", lib = lib)
}
repo <- Sys.getenv("RSOFUNCPP_REPO", ".")
message("Installing rsofuncpp from ", repo, " into ", lib)
install.packages(repo, repos = NULL, type = "source", lib = lib,
                 INSTALL_opts = c("--no-staged-install"))
EOF

cd "${REPO}"

echo "Installing rsofuncpp from ${REPO}"
apptainer exec --cleanenv \
  --bind "${DATA_DIR}:${DATA_DIR}" \
  --bind "${REPO}:${REPO}" \
  "${SIF}" \
  Rscript /tmp/install_rsofuncpp_scaling.R

cd "${OUT_DIR}"

echo "Running parallel scaling benchmark"
apptainer exec --cleanenv \
  --bind "${DATA_DIR}:${DATA_DIR}" \
  --bind "${REPO}:${REPO}" \
  --env "FLUXDATAKIT_DATA=${FLUXDATAKIT_DATA}" \
  --env "R_LIBS_USER=${APPTAINERENV_R_LIBS_USER}" \
  "${SIF}" \
  Rscript "${OUT_DIR}/fluxdatakit_runread_parallel.R" \
    337 "1,2,4,8,16,32" \
    "${OUT_DIR}/fluxdatakit_runread_parallel_cluster.csv"

echo "Done. Output files:"
ls -l "${OUT_DIR}"/fluxdatakit_runread_parallel_cluster.*
