# FluxDataKit v3.4.2 P-model calibration parity report

Summary of the per-site `kphio` calibration benchmark comparing `rsofuncpp`
(C++17 backend) against the original `rsofun` Fortran P-model invoked directly
via `.Call("pmodel_f_C", ...)`.

## Method

- Driver data: `rsofun_driver_data_v3.4.2.rds` (337 FluxDataKit sites).
- Calibration parameter: `kphio` only.
- Fixed parameters from the Stocker et al. 2020 ORG setup.
- Optimiser: `GenSA` with `lower = 0.01`, `upper = 0.20`, `maxit = 30`,
  `nb.stop.improvement = 5`.
- Cost: RMSE of simulated daily GPP against observed GPP embedded in the
  forcing data frames.

## Files

- `fluxdatakit_benchmark.R` — C++17 benchmark script.
- `rsofun_direct_baseline.R` — Fortran `.Call` baseline script.
- `fluxdatakit_benchmark_results_v4.csv` — `rsofuncpp` results.
- `rsofun_direct_baseline_results_v3.csv` — Fortran baseline results.

## Results

| Metric | Value |
|---|---|
| Sites | 337 |
| `kphio` max absolute difference | 2.32e-05 |
| `kphio` mean absolute difference | 1.18e-06 |
| Sites with `kphio` difference > 1e-5 | 6 |
| Final RMSE max absolute difference | 8.52e-06 |
| Mean forward-run time C++ | 0.0215 s |
| Mean forward-run time Fortran | 0.0101 s |
| Mean calibration time C++ | 0.677 s |
| Mean calibration time Fortran | 1.101 s |
| Calibration speedup (Fortran / C++) | 1.62x |

The remaining `kphio` differences are within the tolerance of the GenSA
stopping criterion; the final RMSE values agree to better than 1e-5 for all
sites, confirming numerical parity of the P-model implementation.

## KU HPC cluster run

The same benchmark was also executed on the KU HPC cluster (Slurm, `sixhour`
partition, Apptainer `geospatial_latest.sif`):

| Metric | Value |
|---|---|
| C++ Slurm job | 25253930 |
| Fortran Slurm job | 25253931 |
| Sites | 337 |
| `kphio` max absolute difference | 2.32e-05 |
| `kphio` mean absolute difference | 1.18e-06 |
| Sites with `kphio` difference > 1e-5 | 6 |
| Final RMSE max absolute difference | 8.52e-06 |
| Mean C++ calibration time | 1.42 s |
| Mean Fortran calibration time | 2.61 s |
| Calibration speedup (Fortran / C++) | 1.84x |

The cluster confirms the Devin results. The raw `.rds` forcing data is
`gitignore`d on the cluster; the benchmark scripts and result CSVs live in
`inst/benchmarks/`.

## Notes

- The Fortran `calc_optimal_chi` local variable `mj` has an implicit `SAVE`
  attribute (default `real` initialiser), so it retains its previous value when
  `vbkg <= 0`. The C++17 implementation now replicates this behaviour with a
  `static double mj_prev`, which was the last piece needed to close the residual
  `kphio` divergence on sites such as `GL-Dsk` that contain negative `patm`
  outliers in the FluxDataKit forcing.
- Climate-memory variables in `gpp_bysite` are stored and dampened in
  single-precision `float` to match Fortran's default `real` arithmetic.
