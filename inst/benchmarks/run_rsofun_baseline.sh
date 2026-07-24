#!/bin/bash
#SBATCH --job-name=rsofun_fluxdatakit_baseline
#SBATCH --partition=sixhour
#SBATCH --account=kbs
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=2:00:00
#SBATCH --output=/home/a474r867/work/fluxdatakit_data/rsofun_baseline_%j.log
#SBATCH --error=/home/a474r867/work/fluxdatakit_data/rsofun_baseline_%j.err

set -euo pipefail

REPO="/home/a474r867/work/rsofuncpp"
DATA_DIR="/home/a474r867/work/fluxdatakit_data"
SIF="/home/a474r867/geospatial-rserver/geospatial_latest.sif"

# Use a fresh user library to avoid a broken dev multidplyr from previous attempts.
mkdir -p "${DATA_DIR}/R_libs_rsofun_cran"

export APPTAINERENV_R_LIBS_USER="${DATA_DIR}/R_libs_rsofun_cran"

apptainer exec --cleanenv \
  --bind "${REPO}:${REPO}" \
  --bind "${DATA_DIR}:${DATA_DIR}" \
  "${SIF}" \
  bash "${REPO}/inst/benchmarks/run_rsofun_in_container.sh" "${REPO}" "${DATA_DIR}"
