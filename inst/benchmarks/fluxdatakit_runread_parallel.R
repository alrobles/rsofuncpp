# FluxDataKit v3.4.2 multi-site runread_pmodel parallel benchmark
#
# Measures wall-clock time for running runread_pmodel() over all (or a subset
# of) the 337 FluxDataKit sites, comparing sequential execution with parallel
# execution using a configurable list of core counts.
#
# Usage:
#   Rscript fluxdatakit_runread_parallel.R [n_sites] [ncores_csv] [out_csv]
#
# Defaults:
#   n_sites   = all 337 sites
#   ncores    = 1,2,4,8,16,32
#   out_csv   = fluxdatakit_runread_parallel.csv in the working directory

args <- commandArgs(trailingOnly = TRUE)

n_sites_arg <- if (length(args) >= 1) as.integer(args[1]) else NULL
ncores_str  <- if (length(args) >= 2) args[2] else "1,2,4,8,16,32"
out_csv     <- if (length(args) >= 3) args[3] else "fluxdatakit_runread_parallel.csv"

fluxdatakit_data <- Sys.getenv(
  "FLUXDATAKIT_DATA",
  "/home/ubuntu/work/fluxdatakit_data/rsofun_driver_data_v3.4.2.rds"
)
stopifnot(file.exists(fluxdatakit_data))

cat("Loading FluxDataKit data from", fluxdatakit_data, "\n")
drv <- readRDS(fluxdatakit_data)

n_total <- nrow(drv)
n_sites <- if (is.null(n_sites_arg)) n_total else min(n_sites_arg, n_total)
cat("Sites to benchmark:", n_sites, "/", n_total, "\n")

d <- drv[seq_len(n_sites), c("sitename", "params_siml", "site_info", "forcing")]

params_modl <- list(
  kphio              = 0.05,
  kphio_par_a        = 0.0,
  kphio_par_b        = 1.0,
  soilm_thetastar    = 0.6 * 240,
  soilm_betao        = 0.0,
  beta_unitcostratio = 146.0,
  rd_to_vcmax        = 0.014,
  tau_acclim         = 14.0,
  kc_jmax            = 0.41
)

parse_cores <- function(s) {
  as.integer(strsplit(gsub(" ", "", s), ",")[[1]])
}
cores <- parse_cores(ncores_str)
stopifnot(all(cores >= 1L))

# Sequential baseline (parallel = FALSE)
cat("Running sequential benchmark\n")
t_seq <- system.time(
  out_seq <- rsofuncpp::runread_pmodel(
    drivers  = d,
    par      = params_modl,
    makecheck = TRUE,
    parallel = FALSE
  )
)[[3]]

times <- numeric(length(cores))
for (j in seq_along(cores)) {
  nc <- cores[j]
  cat("Running parallel benchmark with", nc, "core(s)\n")
  t_par <- system.time(
    out_par <- rsofuncpp::runread_pmodel(
      drivers  = d,
      par      = params_modl,
      makecheck = TRUE,
      parallel = TRUE,
      ncores   = nc
    )
  )[[3]]
  times[j] <- t_par
  stopifnot(isTRUE(all.equal(out_seq$data, out_par$data, check.attributes = FALSE)))
}

results <- data.frame(
  n_sites = n_sites,
  ncores  = cores,
  elapsed = times,
  speedup = t_seq / times,
  stringsAsFactors = FALSE
)

# Insert the sequential baseline as ncores = 1 reference
results <- rbind(
  data.frame(n_sites = n_sites, ncores = 1L, elapsed = t_seq, speedup = 1.0,
             stringsAsFactors = FALSE),
  results[results$ncores != 1L, , drop = FALSE]
)

cat("Results:\n")
print(results)

write.csv(results, out_csv, row.names = FALSE)
cat("Wrote results to", out_csv, "\n")

# Generate a simple scaling plot
png_file <- sub("\\.csv$", ".png", out_csv)
png(png_file, width = 800, height = 600, res = 100)
par(mfrow = c(1, 2))
plot(results$ncores, results$elapsed, type = "b", pch = 19, col = "steelblue",
     xlab = "Cores", ylab = "Elapsed time (s)", main = "P-model FluxDataKit runtime")
plot(results$ncores, results$speedup, type = "b", pch = 19, col = "darkgreen",
     xlab = "Cores", ylab = paste0("Speedup (", results$n_sites[1], " sites)"),
     main = "P-model parallel speedup")
abline(a = 0, b = 1, col = "gray", lty = 2)
dev.off()
cat("Wrote plot to", png_file, "\n")
