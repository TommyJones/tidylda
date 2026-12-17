#!/usr/bin/env Rscript
# minka-bias-diagnostic.R --- where does the fitted eta magnitude's bias come from?
#
#   Rscript warp-planning/benchmarks/minka-bias-diagnostic.R --lib=PATH \
#     [--seeds=10] [--cores=8]
#
# NEEDS AN INSTRUMENTED BUILD: --lib must point at tidylda built with
# minka-bias-snapshot.patch applied, which writes the count matrices to disk at
# chosen iterations (TIDYLDA_DUMP_DIR / _EVERY / _START). The shipped engine
# has no such hook.
#
# THE QUESTION (roadmap 6.9, minka-review.md). With estimation on, the fitted
# eta magnitude runs about 10% above the ORACLE (the same estimator applied to
# the simulation's true counts), and alpha_0 runs 3-8% below. Two candidate
# causes need different responses:
#
#   1. The target. Re-estimating from assignments sampled under the current
#      prior is an EM-type algorithm; exact EM converges to the maximum of the
#      likelihood of the WORDS ALONE, which need not equal the oracle, an
#      estimate from information the model never has. Nothing to fix.
#   2. One sample per update. Each update fully maximizes one sampled count
#      matrix's likelihood; the average of those maxima is not the maximum of
#      the averaged likelihood (the M-step is nonlinear). The known small-sample
#      bias of stochastic EM. Fixable (stochastic-approximation EM).
#
# THE DESIGN. Fix alpha and eta at the truth, run the sampler, and snapshot
# the counts every 5 iterations after 300 (100 snapshots). Then, from the
# snapshots, with the R reference estimators:
#
#   single   the estimate from each snapshot alone, averaged over snapshots:
#            what the shipped loop does, one sample per update
#   M = 1, 5, 20, 100
#            the estimate maximizing the likelihood AVERAGED over the last M
#            snapshots: M = 100 approximates one exact EM step from the truth
#
# Reading it:
#   single >> M = 100            cause 2: single-sample nonlinearity
#   M = 100 >> oracle            cause 1: the words-only target sits above
#   neither, loop still biased   something else (mixing, the sampler)
#
# Corpora are minka-recovery.R's, seed for seed, so the loop's own estimates
# can be lined up from minka-recovery.rds.

here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
repo <- normalizePath(file.path(here, "..", ".."))
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit) == 0) default else sub(paste0("^--", name, "="), "", hit[1])
}
lib <- opt("lib", NA_character_)
n_seeds <- as.integer(opt("seeds", 10))
cores <- as.integer(opt("cores", 8))
if (is.na(lib)) stop("--lib=PATH is required: an instrumented build")

suppressMessages(library(tidylda, lib.loc = lib))
source(file.path(repo, "tests", "testthat", "helper-simulate-lda.R"))

k <- 8
v <- 1000
alpha <- seq(0.05, 0.8, length.out = k)
truth_s <- c(matrix = 200, flat = 100)
EVERY <- 5
START <- 300
ITER <- START + EVERY * 100
MS <- c(1, 5, 20, 100)

# Root in s of the AVERAGED eta score over a list of count matrices.
eta_root <- function(cv_list, shp, rho, s0) {
  g <- function(u) {
    ab <- rowMeans(vapply(cv_list, function(cv)
      minka_eta_g(cv, shp, exp(u), rho = rho), numeric(2)))
    ab[["A"]] - ab[["B"]]
  }
  lo <- log(s0) - 1
  while (g(lo) < 0) lo <- lo - 1
  hi <- log(s0) + 1
  while (g(hi) > 0) hi <- hi + 1
  exp(stats::uniroot(g, c(lo, hi), tol = 1e-12)$root)
}

# Minka's alpha fixed point on sums AVERAGED over a list of Cd matrices
# (document lengths are the same in every snapshot), run to convergence.
alpha_avg <- function(cd_list, a) {
  n_d <- rowSums(cd_list[[1]])
  keep <- n_d > 0
  n_d <- n_d[keep]
  cd_list <- lapply(cd_list, function(x) x[keep, , drop = FALSE])
  for (it in 1:5000) {
    a0 <- sum(a)
    den <- sum(digamma(n_d + a0) - digamma(a0))
    num <- Reduce(`+`, lapply(cd_list, function(cd)
      colSums(digamma(sweep(cd, 2, a, "+"))) - nrow(cd) * digamma(a))) /
      length(cd_list)
    new <- pmax(1e-6, a * num / den)
    if (max(abs(new / a - 1)) < 1e-10) { a <- new; break }
    a <- new
  }
  a
}

read_snaps <- function(dir, D, V) {
  its <- sort(as.integer(sub("_cd.bin$", "", list.files(dir, "_cd.bin$"))))
  lapply(its, function(i) {
    cd <- t(matrix(readBin(file.path(dir, paste0(i, "_cd.bin")), "integer", D * k), nrow = k))
    cv <- t(matrix(readBin(file.path(dir, paste0(i, "_cv.bin")), "integer", V * k), nrow = k))
    list(cd = cd, cv = cv)
  })
}

one <- function(case, seed) {
  # Identical RNG path to minka-recovery.R, so the same corpus.
  set.seed(seed)
  shape <- if (case == "matrix") power_law_shape(k, v) else NULL
  sim <- simulate_lda_corpus(2000, v, alpha, truth_s[[case]], shape, 150)
  rs <- rowSums(sim$shape)
  shp <- sim$shape / rs
  rho <- rs / mean(rs)               # D25: rows keep relative totals
  s_true <- truth_s[[case]] * mean(rs)
  eta_true <- if (case == "matrix") sim$shape * truth_s[[case]] else truth_s[[case]] / v

  dir <- file.path(tempdir(), paste0("snap_", case, "_", seed))
  dir.create(dir, showWarnings = FALSE)
  Sys.setenv(TIDYLDA_DUMP_DIR = dir, TIDYLDA_DUMP_EVERY = EVERY,
             TIDYLDA_DUMP_START = START)
  set.seed(seed + 5000)
  tidylda(sim$dtm, k = k, iterations = ITER, alpha = alpha, eta = eta_true,
          threads = 1, verbose = FALSE, calc_likelihood = FALSE)
  Sys.unsetenv(c("TIDYLDA_DUMP_DIR", "TIDYLDA_DUMP_EVERY", "TIDYLDA_DUMP_START"))
  snaps <- read_snaps(dir, nrow(sim$dtm), ncol(sim$dtm))
  unlink(dir, recursive = TRUE)
  cvs <- lapply(snaps, `[[`, "cv")
  cds <- lapply(snaps, `[[`, "cd")

  s_or <- eta_root(list(sim$Cv), shp, rho, s_true)
  s_single <- vapply(cvs, function(cv) eta_root(list(cv), shp, rho, s_true), 0)
  s_m <- vapply(MS, function(m) eta_root(utils::tail(cvs, m), shp, rho, s_true), 0)

  a_or <- sum(alpha_avg(list(sim$Cd), alpha))
  a_single <- vapply(cds, function(cd) sum(alpha_avg(list(cd), alpha)), 0)
  a_m <- vapply(MS, function(m) sum(alpha_avg(utils::tail(cds, m), alpha)), 0)

  rel <- function(x, y) 100 * (x / y - 1)
  out <- data.frame(case, seed, n_snaps = length(snaps),
                    s_oracle_vs_true = rel(s_or, s_true),
                    s_single_vs_oracle = rel(mean(s_single), s_or),
                    a0_oracle_vs_true = rel(a_or, sum(alpha)),
                    a0_single_vs_oracle = rel(mean(a_single), a_or))
  for (i in seq_along(MS)) {
    out[[paste0("s_M", MS[i], "_vs_oracle")]] <- rel(s_m[i], s_or)
    out[[paste0("a0_M", MS[i], "_vs_oracle")]] <- rel(a_m[i], a_or)
  }
  out
}

cat(sprintf("bias diagnostic: %d seeds x 2 shapes, priors fixed at truth, %d snapshots\n",
            n_seeds, (ITER - START) / EVERY))
jobs <- expand.grid(seed = seq_len(n_seeds), case = c("matrix", "flat"),
                    stringsAsFactors = FALSE)
res <- parallel::mclapply(seq_len(nrow(jobs)), function(i)
  one(jobs$case[i], jobs$seed[i]), mc.cores = cores)
bad <- vapply(res, inherits, NA, "try-error")
if (any(bad)) { print(res[bad]); stop("some jobs failed") }
res <- do.call(rbind, res)

# The loop's own estimates for the same corpora, from minka-recovery.rds.
rec_file <- file.path(here, "minka-recovery.rds")
if (file.exists(rec_file)) {
  rec <- readRDS(rec_file)$recovery
  rec <- rec[, c("case", "seed", "s_fit_vs_oracle", "alpha0_fit", "alpha0_oracle")]
  rec$loop_a0_vs_oracle <- 100 * ((1 + rec$alpha0_fit / 100) /
                                    (1 + rec$alpha0_oracle / 100) - 1)
  names(rec)[names(rec) == "s_fit_vs_oracle"] <- "loop_s_vs_oracle"
  res <- merge(res, rec[, c("case", "seed", "loop_s_vs_oracle", "loop_a0_vs_oracle")],
               by = c("case", "seed"), all.x = TRUE)
}

summ <- function(x) sprintf("%+6.1f (%4.1f)", mean(x), stats::sd(x))
cat("\nmean (sd) over seeds, percent:\n")
for (cs in c("matrix", "flat")) {
  r <- res[res$case == cs, ]
  cat("\n", cs, "\n", sep = "")
  cat("  eta magnitude, against the oracle:\n")
  if (!is.null(r$loop_s_vs_oracle))
    cat(sprintf("    the estimation loop (recovery)  %s\n", summ(r$loop_s_vs_oracle)))
  cat(sprintf("    single-sample, mean             %s\n", summ(r$s_single_vs_oracle)))
  for (m in MS) cat(sprintf("    averaged over M = %-3d          %s\n", m,
                            summ(r[[paste0("s_M", m, "_vs_oracle")]])))
  cat(sprintf("    (oracle against truth           %s)\n", summ(r$s_oracle_vs_true)))
  cat("  alpha_0, against the oracle:\n")
  if (!is.null(r$loop_a0_vs_oracle))
    cat(sprintf("    the estimation loop (recovery)  %s\n", summ(r$loop_a0_vs_oracle)))
  cat(sprintf("    single-sample, mean             %s\n", summ(r$a0_single_vs_oracle)))
  for (m in MS) cat(sprintf("    averaged over M = %-3d          %s\n", m,
                            summ(r[[paste0("a0_M", m, "_vs_oracle")]])))
  cat(sprintf("    (oracle against truth           %s)\n", summ(r$a0_oracle_vs_true)))
}

saveRDS(list(results = res, lib = lib, run_at = Sys.time(),
             session = utils::sessionInfo()),
        file.path(here, "minka-bias-diagnostic.rds"))
cat("\nwrote", file.path(here, "minka-bias-diagnostic.rds"), "\n")
