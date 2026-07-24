# FluxDataKit P-model calibration benchmark

This directory contains the scripts and results for the reproducible benchmark
of `rsofuncpp` (C++17) on the full FluxDataKit v3.4.2 driver set
(Zenodo record 14808331, file `rsofun_driver_data_v3.4.2.rds`).

## Data

The raw `.rds` data are **not** committed; they are downloaded separately on
the KU HPC cluster to `/home/a474r867/work/fluxdatakit_data/`.  The `.gitignore`
in this folder enforces this.

```bash
# On the KU HPC cluster:
mkdir -p /home/a474r867/work/fluxdatakit_data/
# Zenodo 14808331 -> rsofun_driver_data_v3.4.2.rds (ca. 60 MB)
```

## Running the benchmark

`run_benchmark.sh` is a Slurm (`sixhour`/`kbs`) wrapper that runs the benchmark
inside the `geospatial_latest.sif` Apptainer image, using a user R library under
`fluxdatakit_data/R_libs`.

```bash
cd inst/benchmarks
sbatch run_benchmark.sh
```

`run_in_container.sh` is executed inside the container: it installs `rsofuncpp`
from source (only if missing) and runs `fluxdatakit_benchmark.R`.

## What the R benchmark does

1. Loads the 337-site `rsofun_driver_data_v3.4.2.rds`.
2. Extracts observed GPP from the embedded `forcing` column (FluxDataKit stores
   drivers and observations in one data frame; `rsofuncpp` expects a separate
   `obs` list-column, so `date`, `gpp`, and `gpp_qc` are pulled out).
3. For each site:
   * runs one forward simulation with default `kphio = 0.04998`,
   * calibrates `kphio` with `GenSA` (`maxit = 30`, `nb.stop.improvement = 5`),
   * records run/calibration time, calibrated `kphio`, and RMSE before/after.

## Results

Latest run: job `25252196` on the KU HPC cluster, completed in **8 min 45 s**
walltime (one node, 4 cores, `sixhour` partition).

| Metric                              | Value                |
|:------------------------------------|:---------------------|
| Sites processed                     | 337 / 337            |
| Successful calibrations             | 335                  |
| Skipped (fewer than 30 valid GPP obs) | 2                  |
| Mean forward-run time per site      | 0.033 s              |
| Mean calibration time per site      | 1.32 s               |
| Total calibration time, 335 sites   | **7.4 min**          |
| Median calibrated `kphio`           | 0.0493               |
| `kphio` range (successful sites)    | [0.0100, 0.2000]     |

### Example calibrated `kphio` for well-known sites

| Site      | `n_obs` | `kphio`  | `calib_time_sec` | RMSE init | RMSE final |
|:----------|:-------:|:--------:|:----------------:|:---------:|:----------:|
| AT-Neu   | 4015    | 0.0775   | 1.76             | 4.93      | 4.20       |
| CH-Lae   | 6205    | 0.0428   | 2.35             | 3.82      | 3.72       |
| DE-Hai   | 7665    | 0.0621   | 2.78             | 3.87      | 3.74       |
| FR-Pue   | 5475    | 0.0381   | 2.13             | 1.78      | 1.41       |
| US-Ha1   | 10950   | 0.0451   | 3.37             | 4.05      | 4.02       |

*Only two sites (`DK-Gds` and `ES-Cnd`) had zero valid GPP observations and
were skipped; their `kphio` and RMSE values are recorded as 0 / NaN.*

## Fortran comparison

The C++ results are designed to be bit-for-bit comparable with the Fortran
`rsofun` reference for the P-model.  A direct `rsofun` Fortran calibration run
on the same driver set is the next step to quantify the exact speedup and
parameter equivalence; the table above gives the `rsofuncpp` side of that
comparison.

## Files

| File                                    | Purpose                                        |
|:----------------------------------------|:-----------------------------------------------|
| `fluxdatakit_benchmark.R`               | Main benchmark script                          |
| `run_benchmark.sh`                      | Slurm / Apptainer wrapper                      |
| `run_in_container.sh`                   | In-container install + run step                |
| `.gitignore`                            | Ignore raw `.rds`/`.tar.gz`/Slurm logs/data     |
| `fluxdatakit_benchmark_results.csv`     | Per-site results from the latest run           |
| `README.md`                             | This file                                      |
