# FluxDataKit v3.4.2 multi-site `runread_pmodel()` parallel benchmark

Run the C++17 `runread_pmodel()` over all 337 sites in FluxDataKit v3.4.2,
comparing sequential execution with parallel execution using 2, 4, 6 and 8
cores. Parallelism is embarrassingly parallel across sites, using the `parallel`
package (`mclapply` on Unix, `parLapply` on Windows).

## Environment

| Item | Value |
|------|-------|
| Machine | Devin VM |
| OS | Ubuntu 22.04 |
| R | 4.1.2 |
| CPU cores | 8 |
| Sites | 337 |
| `makecheck` | `TRUE` |

## Results

```text
  n_sites ncores elapsed  speedup
1     337      1   7.556 1.000000
2     337      2   4.162 1.815473
3     337      4   2.118 3.567517
4     337      6   1.577 4.791376
5     337      8   1.271 5.944925
```

## Interpretation

- Sequential run over 337 sites takes about **7.6 s**.
- With **8 cores** wall-clock time drops to about **1.3 s**, a **~6x speedup**.
- Outputs are identical between sequential and parallel runs (verified with
  `all.equal()` on the nested `data` list).

Speedup is primarily limited by per-site setup and the single-threaded
`makecheck` validation in each worker. Further gains can be obtained with a
native C++ OpenMP multi-site loop or by reducing validation overhead.

## Reproduce

```bash
export FLUXDATAKIT_DATA=/path/to/rsofun_driver_data_v3.4.2.rds
Rscript inst/benchmarks/fluxdatakit_runread_parallel.R
```

The script writes `fluxdatakit_runread_parallel.csv` in the working directory.
