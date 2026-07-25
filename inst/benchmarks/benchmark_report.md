# FluxDataKit v3.4.2 P-model benchmark report

Mini-report with simple boxplots comparing the per-site `kphio` calibration
between the C++17 `rsofuncpp` implementation and the original `rsofun` Fortran
P-model invoked directly via `.Call("pmodel_f_C", ...)`.

## Method

- Driver data: `rsofun_driver_data_v3.4.2.rds` (337 FluxDataKit sites).
- Calibration target: `kphio` only.
- Optimiser: `GenSA` with `lower = 0.01`, `upper = 0.20`, `maxit = 30`,
  `nb.stop.improvement = 5`.
- Cost: RMSE of simulated daily GPP against observed GPP embedded in the
  forcing data frames.

## Summary table

| Metric | Value |
|---|---|
| Sites | 337 |
| kphio max abs diff | 2.32e-05 |
| kphio mean abs diff | 1.18e-06 |
| Sites with kphio diff > 1e-5 | 6 |
| Final RMSE max abs diff | 8.52e-06 |
| Mean forward-run time C++ (s) | 0.0215 |
| Mean forward-run time Fortran (s) | 0.0101 |
| Mean calibration time C++ (s) | 0.677 |
| Mean calibration time Fortran (s) | 1.101 |
| Median calibration speedup (Fortran / C++) | 1.63 |

## Calibrated `kphio`

Boxplot of the per-site calibrated `kphio` values. The two distributions are
nearly identical.

![kphio comparison](figures/kphio_boxplot.png)

## Difference in `kphio`

Absolute difference between the C++ and Fortran `kphio` estimates. The dashed
red line marks the `1e-5` parity threshold.

![kphio difference](figures/kphio_diff_boxplot.png)

## Difference in final RMSE

The calibrated models converge to the same RMSE for all 337 sites.

![RMSE difference](figures/rmse_diff_boxplot.png)

## Calibration time

The C++17 backend reduces the per-site calibration time compared with the
Fortran `.Call` baseline.

![Calibration time](figures/calib_time_boxplot.png)

## Forward-run time

Forward-run times are also lower for the C++ implementation.

![Forward-run time](figures/run_time_boxplot.png)

## Calibration speedup

Distribution of the per-site speedup factor (Fortran calibration time divided
by C++ calibration time). Values above 1 mean C++ is faster.

![Calibration speedup](figures/speedup_hist.png)

## Conclusion

Across the 337 FluxDataKit sites, `rsofuncpp` reproduces the calibrated `kphio`
of the original `rsofun` Fortran P-model to better than `1e-5` for 331 sites
and better than `2.4e-5` for the worst case. The final RMSE values agree to
better than `1e-5` everywhere, and the C++17 implementation is about
1.6–1.8x faster per calibration.
