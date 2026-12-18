#!/usr/bin/env Rscript
# minka-bias-trueinit.R --- is the estimation bias the sampler's stationary
# distribution, or initialization and mixing?
#
#   Rscript warp-planning/benchmarks/minka-bias-trueinit.R --lib=PATH \
#     [--seeds=20] [--cores=8] [--exact]
#
# --exact sets TIDYLDA_EXACT for every chain: the scratch build's exact
# Metropolis-within-Gibbs sampler (see minka-bias-snapshot.patch). Results then
# go to minka-bias-trueinit-exact.rds.
#
# NEEDS AN INSTRUMENTED BUILD: --lib must point at tidylda built with
# minka-bias-snapshot.patch applied (count snapshots, TIDYLDA_DUMP_*, and
# initialization from given assignments, TIDYLDA_INIT_Z). Not shipped.
#
# Follows minka-bias-diagnostic.R, which found the bias present with the priors
# held at the truth, and unchanged by averaging over samples. Here, priors at
# the truth again, two chains per corpus, 1000 iterations, snapshots every 10:
#
#   truth     starts at the simulation's TRUE assignments (the oracle's counts)
#   informed  starts at tidylda's usual informed initialization
#
# Estimates from each snapshot, averaged within windows of iterations, against
# the oracle. Reading it:
#   truth stays near 0, informed stays biased   mixing / local mode
#   both converge to the same bias              the sampler's stationary
#                                               distribution is not the posterior
#   informed drifts toward 0 over the windows    slow mixing; burn-in too short

here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
repo <- normalizePath(file.path(here, "..", ".."))
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit) == 0) default else sub(paste0("^--", name, "="), "", hit[1])
}
lib <- opt("lib", NA_character_)
n_seeds <- as.integer(opt("seeds", 20))
cores <- as.integer(opt("cores", 8))
exact <- "--exact" %in% args
if (is.na(lib)) stop("--lib=PATH is required: an instrumented build")

suppressMessages(library(tidylda, lib.loc = lib))
source(file.path(repo, "tests", "testthat", "helper-simulate-lda.R"))

k <- 8
v <- 1000
alpha <- seq(0.05, 0.8, length.out = k)
truth_s <- c(matrix = 200, flat = 100)
EVERY <- 10
ITER <- 1000
WINDOWS <- list(`10-50` = c(10, 50), `60-100` = c(60, 100), `110-300` = c(110, 300),
                `310-600` = c(310, 600), `610-1000` = c(610, 1000))

source(file.path(here, "minka-bias-lib.R"))

one <- function(case, seed, arm) {
  set.seed(seed)
  shape <- if (case == "matrix") power_law_shape(k, v) else NULL
  sim <- simulate_with_z(2000, v, alpha, truth_s[[case]], shape, 150)
  rs <- rowSums(sim$shape)
  shp <- sim$shape / rs
  rho <- rs / mean(rs)
  s_true <- truth_s[[case]] * mean(rs)
  eta_true <- if (case == "matrix") sim$shape * truth_s[[case]] else truth_s[[case]] / v

  dir <- file.path(tempdir(), paste("snap", case, seed, arm, sep = "_"))
  dir.create(dir, showWarnings = FALSE)
  env <- c(TIDYLDA_DUMP_DIR = dir, TIDYLDA_DUMP_EVERY = EVERY, TIDYLDA_DUMP_START = 0)
  if (exact) env <- c(env, TIDYLDA_EXACT = "1")
  if (arm == "truth") {
    zf <- file.path(dir, "z.bin")
    writeBin(as.integer(t(sim$quads)), zf)
    env <- c(env, TIDYLDA_INIT_Z = zf)
  }
  do.call(Sys.setenv, as.list(env))
  set.seed(seed + 5000)
  tidylda(sim$dtm, k = k, iterations = ITER, alpha = alpha, eta = eta_true,
          threads = 1, verbose = FALSE, calc_likelihood = FALSE)
  Sys.unsetenv(names(env))

  D <- nrow(sim$dtm); V <- ncol(sim$dtm)
  its <- seq(EVERY, ITER, by = EVERY)
  s_or <- eta_root(sim$Cv, shp, rho, s_true)
  a_or <- alpha0_fit(sim$Cd, alpha)
  est <- t(vapply(its, function(i) {
    cd <- t(matrix(readBin(file.path(dir, paste0(i, "_cd.bin")), "integer", D * k), nrow = k))
    cv <- t(matrix(readBin(file.path(dir, paste0(i, "_cv.bin")), "integer", V * k), nrow = k))
    c(s = 100 * (eta_root(cv, shp, rho, s_true) / s_or - 1),
      a0 = 100 * (alpha0_fit(cd, alpha) / a_or - 1))
  }, numeric(2)))
  unlink(dir, recursive = TRUE)
  out <- data.frame(case, seed, arm)
  for (w in names(WINDOWS)) {
    sel <- its >= WINDOWS[[w]][1] & its <= WINDOWS[[w]][2]
    out[[paste0("s_", w)]] <- mean(est[sel, "s"])
    out[[paste0("a0_", w)]] <- mean(est[sel, "a0"])
  }
  out
}

cat(sprintf("true-assignment check%s: %d seeds x 2 shapes x 2 starts, priors at truth, %d iterations\n",
            if (exact) " (EXACT sampler)" else "", n_seeds, ITER))
jobs <- expand.grid(seed = seq_len(n_seeds), case = c("matrix", "flat"),
                    arm = c("truth", "informed"), stringsAsFactors = FALSE)
res <- parallel::mclapply(seq_len(nrow(jobs)), function(i)
  try(one(jobs$case[i], jobs$seed[i], jobs$arm[i])), mc.cores = cores)
bad <- vapply(res, inherits, NA, "try-error")
if (any(bad)) { print(res[bad]); stop("some jobs failed") }
res <- do.call(rbind, res)

cat("\npercent against the oracle, single-sample estimates averaged within each\n",
    "window of iterations; mean (sd) over seeds\n", sep = "")
for (cs in c("matrix", "flat")) for (what in c("s", "a0")) {
  cat(sprintf("\n%s, %s\n  %-9s", cs, if (what == "s") "eta magnitude" else "alpha_0", "start"))
  cat(sprintf("%15s", names(WINDOWS)), "\n")
  for (arm in c("truth", "informed")) {
    r <- res[res$case == cs & res$arm == arm, ]
    cat(sprintf("  %-9s", arm))
    for (w in names(WINDOWS)) {
      x <- r[[paste0(what, "_", w)]]
      cat(sprintf("%15s", sprintf("%+.1f (%.1f)", mean(x), stats::sd(x))))
    }
    cat("\n")
  }
}

saveRDS(list(results = res, lib = lib, run_at = Sys.time(),
             session = utils::sessionInfo()),
        out_file <- file.path(here, if (exact) "minka-bias-trueinit-exact.rds" else "minka-bias-trueinit.rds"))
cat("\nwrote", out_file, "\n")
