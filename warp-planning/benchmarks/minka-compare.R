#!/usr/bin/env Rscript
# minka-compare.R --- the gate for Minka estimation (roadmap 6.9)
#
#   Rscript warp-planning/benchmarks/minka-compare.R \
#     run-warp-fixed.rds run-warp-minka.rds
#
# The question is D14's, asked of estimation: are models fitted with
# estimate_alpha = estimate_eta = 10 no worse than models fitted with the fixed
# default priors, on R^2 and mean coherence? Same one-sided non-inferiority test
# and 5% margin as every earlier gate.
#
# Both arms run on the same seeds and the same installed build, and estimation
# consumes no random numbers before its first update, so seed i gives both arms
# the identical initial state. That makes the comparison genuinely paired, the
# same structural pairing tlda-compare.R relies on. The unpaired test is
# reported too; the verdict is the unpaired test, as in D14, with the paired
# test as the sharper diagnostic.
#
# Beyond the gate: the priors the estimation arm settled on, per cell.

suppressPackageStartupMessages(library(dplyr))
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
source(file.path(here, "bench-lib.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: minka-compare.R <fixed.rds> <minka.rds>", call. = FALSE)
base <- readRDS(args[1])
new  <- readRDS(args[2])
cat(sprintf("fixed: %s (%s)\nminka: %s (%s)\n\n", args[1], base$git_head, args[2], new$git_head))

cat("=== Unpaired non-inferiority (the gate) ===\n\n")
passed <- report(compare_runs(base$metrics, new$metrics))
cat("\nUnpaired overall:", if (passed) "PASS" else "FAIL", "\n")

cat("\n=== Paired by seed ===\n\n")
joined <- inner_join(base$metrics, new$metrics, by = c("corpus", "k", "seed"),
                     suffix = c("_fixed", "_minka"))
paired <- list()
for (cell in split(joined, list(joined$corpus, joined$k), drop = TRUE)) {
  for (nm in names(METRICS)) {
    col <- METRICS[[nm]]
    paired[[length(paired) + 1]] <- bind_cols(
      tibble::tibble(corpus = cell$corpus[1], k = cell$k[1], metric = nm),
      noninf_test_paired(cell[[paste0(col, "_minka")]], cell[[paste0(col, "_fixed")]])
    )
  }
}
paired <- bind_rows(paired)
print(as.data.frame(mutate(paired, across(where(is.double), ~ signif(.x, 3)))))
cat("\nPaired overall:", if (all(paired$pass)) "PASS" else "FAIL", "\n")

cat("\n=== Priors the estimation arm settled on ===\n\n")
pri <- new$metrics |>
  group_by(corpus, k) |>
  summarise(alpha_sum_mean = mean(alpha_sum), alpha_sum_sd = sd(alpha_sum),
            eta_mag_mean = mean(eta_magnitude), eta_mag_sd = sd(eta_magnitude),
            .groups = "drop")
fixed_pri <- base$metrics |> group_by(corpus, k) |>
  summarise(alpha_sum_fixed = mean(alpha_sum), eta_mag_fixed = mean(eta_magnitude),
            .groups = "drop")
print(as.data.frame(left_join(pri, fixed_pri, by = c("corpus", "k"))))

cat("\n=== Wall clock, median seconds per fit (installed build, 9 workers) ===\n\n")
tm <- bind_rows(fixed = base$metrics, minka = new$metrics, .id = "arm") |>
  group_by(corpus, k, arm) |>
  summarise(sec = median(elapsed_sec), .groups = "drop") |>
  tidyr::pivot_wider(names_from = arm, values_from = sec) |>
  mutate(ratio = minka / fixed)
print(as.data.frame(tm))

saveRDS(list(paired = paired, priors = pri, timing = tm),
        file.path(here, "minka-compare.rds"))
quit(status = if (passed) 0 else 1)
