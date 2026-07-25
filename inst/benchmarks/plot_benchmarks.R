# Generate benchmark boxplot figures for the FluxDataKit v3.4.2 report.
# Run from the inst/benchmarks directory.

out_dir <- "figures"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

cpp <- read.csv("fluxdatakit_benchmark_results_v4.csv", stringsAsFactors = FALSE)
fort <- read.csv("rsofun_direct_baseline_results_v3.csv", stringsAsFactors = FALSE)

m <- merge(cpp, fort, by = "sitename", suffixes = c("_cpp", "_f"))
m$kphio_diff <- abs(m$kphio_cpp - m$kphio_f)
m$rmse_final_diff <- abs(m$rmse_final_cpp - m$rmse_final_f)
m$speedup <- m$calib_time_sec_f / m$calib_time_sec_cpp

# Boxplot of calibrated kphio: C++ vs Fortran ---------------------------------
png(file.path(out_dir, "kphio_boxplot.png"), width = 600, height = 400, res = 100)
boxplot(list(Cpp = m$kphio_cpp, Fortran = m$kphio_f),
        main = "Calibrated kphio per site (337 FluxDataKit sites)",
        ylab = "kphio",
        col = c("#4E79A7", "#F28E2B"))
dev.off()

# Boxplot of absolute kphio difference ------------------------------------------
png(file.path(out_dir, "kphio_diff_boxplot.png"), width = 600, height = 400, res = 100)
boxplot(m$kphio_diff,
        main = "Absolute difference in calibrated kphio",
        ylab = "abs(kphio_cpp - kphio_fortran)",
        col = "#76B7B2")
abline(h = 1e-5, col = "red", lty = 2)
legend("topright", legend = "1e-5 threshold", col = "red", lty = 2, bty = "n")
dev.off()

# Boxplot of calibration times --------------------------------------------------
png(file.path(out_dir, "calib_time_boxplot.png"), width = 600, height = 400, res = 100)
boxplot(list(Cpp = m$calib_time_sec_cpp, Fortran = m$calib_time_sec_f),
        main = "Per-site calibration time (GenSA, 337 sites)",
        ylab = "seconds",
        col = c("#4E79A7", "#F28E2B"))
dev.off()

# Boxplot of forward-run times --------------------------------------------------
png(file.path(out_dir, "run_time_boxplot.png"), width = 600, height = 400, res = 100)
boxplot(list(Cpp = m$run_time_sec_cpp, Fortran = m$run_time_sec_f),
        main = "Per-site forward-run time (337 sites)",
        ylab = "seconds",
        col = c("#4E79A7", "#F28E2B"))
dev.off()

# Histogram of calibration speedup ----------------------------------------------
png(file.path(out_dir, "speedup_hist.png"), width = 600, height = 400, res = 100)
hist(m$speedup,
     main = "Calibration speedup per site (Fortran / C++ time)",
     xlab = "speedup factor",
     breaks = 20,
     col = "#59A14F",
     border = "white")
abline(v = median(m$speedup, na.rm = TRUE), col = "red", lwd = 2, lty = 2)
legend("topright", legend = paste("median =", round(median(m$speedup, na.rm = TRUE), 2)),
       col = "red", lty = 2, bty = "n")
dev.off()

# Boxplot of final RMSE difference ----------------------------------------------
png(file.path(out_dir, "rmse_diff_boxplot.png"), width = 600, height = 400, res = 100)
boxplot(m$rmse_final_diff,
        main = "Absolute difference in final RMSE",
        ylab = "abs(RMSE_cpp - RMSE_fortran)",
        col = "#EDC948")
dev.off()

# Summary table -----------------------------------------------------------------
summary_df <- data.frame(
  Metric = c("Sites", "kphio max abs diff", "kphio mean abs diff",
             "Sites with kphio diff > 1e-5", "Final RMSE max abs diff",
             "Mean forward-run time C++ (s)", "Mean forward-run time Fortran (s)",
             "Mean calibration time C++ (s)", "Mean calibration time Fortran (s)",
             "Median calibration speedup (Fortran / C++)"),
  Value = c(
    nrow(m),
    format(max(m$kphio_diff, na.rm = TRUE), digits = 3, scientific = TRUE),
    format(mean(m$kphio_diff, na.rm = TRUE), digits = 3, scientific = TRUE),
    sum(m$kphio_diff > 1e-5, na.rm = TRUE),
    format(max(m$rmse_final_diff, na.rm = TRUE), digits = 3, scientific = TRUE),
    format(mean(m$run_time_sec_cpp, na.rm = TRUE), digits = 3),
    format(mean(m$run_time_sec_f, na.rm = TRUE), digits = 3),
    format(mean(m$calib_time_sec_cpp, na.rm = TRUE), digits = 3),
    format(mean(m$calib_time_sec_f, na.rm = TRUE), digits = 3),
    format(median(m$speedup, na.rm = TRUE), digits = 3)
  )
)
write.csv(summary_df, file.path(out_dir, "summary_table.csv"), row.names = FALSE)
