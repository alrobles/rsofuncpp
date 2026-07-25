# FluxDataKit v3.4.2 P-model parallel scaling — KU HPC

Scaling benchmark for `rsofuncpp::runread_pmodel()` over 337 FluxDataKit sites
using the KU HPC cluster (`sixhour` partition, 32 CPUs per job, Apptainer
`geospatial_latest.sif`).

## Results

| n_sites | ncores | elapsed (s) | speedup |
|---------|--------|-------------|---------|
| 337     | 1      | 11.816      | 1.00    |
| 337     | 2      | 5.986       | 1.97    |
| 337     | 4      | 3.158       | 3.74    |
| 337     | 8      | 1.733       | 6.82    |
| 337     | 16     | 1.052       | 11.23   |
| 337     | 32     | 0.805       | 14.68   |

![P-model parallel speedup](fluxdatakit_runread_parallel_cluster.png)

## Interpretation

- The multi-site P-model run is embarrassingly parallel across sites.
- With 32 cores, `runread_pmodel()` completes 337 sites in **0.8 s**, a
  **~15x speedup** over the single-core run (11.8 s).
- Scaling is close to linear up to ~8 cores, then sub-linear due to per-site
  setup and `makecheck` validation overhead.
- Output is identical across all core counts (verified with `all.equal()` in the
  benchmark script).

## Reproduce

```bash
sbatch inst/benchmarks/fluxdatakit_runread_parallel_scaling.sh
```

The Slurm script uses the Apptainer container at
`~/geospatial-rserver/geospatial_latest.sif` and the FluxDataKit driver data at
`/home/a474r867/work/fluxdatakit_data/rsofun_driver_data_v3.4.2.rds`.
