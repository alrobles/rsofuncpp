#!/bin/bash
#SBATCH --job-name=rsofuncpp_fluxdatakit
#SBATCH --partition=sixhour
#SBATCH --account=kbs
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=1:00:00
#SBATCH --output=/home/a474r867/work/fluxdatakit_data/benchmark_%j.log
#SBATCH --error=/home/a474r867/work/fluxdatakit_data/benchmark_%j.err

set -euo pipefail

REPO="/home/a474r867/work/rsofuncpp"
DATA_DIR="/home/a474r867/work/fluxdatakit_data"
SIF="/home/a474r867/geospatial-rserver/geospatial_latest.sif"

mkdir -p "${DATA_DIR}"
mkdir -p "${DATA_DIR}/R_libs"

# Pass the user library path into the Apptainer container
export APPTAINERENV_R_LIBS_USER="${DATA_DIR}/R_libs"

# Run inside the geospatial container. $HOME is auto-mounted.
# Bind the work directories explicitly.
apptainer exec --cleanenv \
  --bind "${REPO}:${REPO}" \
  --bind "${DATA_DIR}:${DATA_DIR}" \
  "${SIF}" \
  bash "${REPO}/inst/benchmarks/run_in_container.sh" "${REPO}" "${DATA_DIR}"
