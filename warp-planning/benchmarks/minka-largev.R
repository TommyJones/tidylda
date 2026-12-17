#!/usr/bin/env Rscript
# minka-largev.R --- cost of a settled eta update at a 100k vocabulary
#
#   Rscript warp-planning/benchmarks/minka-largev.R --lib=PATH [--threads=8]
#
# Question: at V = 100k, does the eta-magnitude update cost enough, next to a
# sweep, that running it on the thread pool would pay?
#
# minka-overhead.R measured updates run every iteration FROM ITERATION 1, while
# the estimate was still moving, which overstates what an update costs once it
# settles (early updates cost about twice as much). Here updates still run every
# iteration, but the per-iteration difference is taken between iterations n1
# and n2, so only settled, warm-started updates are measured. Same rules as
# minka-overhead.R otherwise: installed build, interleaved, minimum over reps.
#
# Three measurements:
#   1. tidylda(), vector eta and scalar eta: sweep vs settled eta update,
#      everything an update does (C^v rebuild, estimator, rescale).
#   2. The estimator alone, serial, on the settled counts, through the test
#      shim: its time is the most parallelism could ever remove.
#   3. refit() with added topics (the compact-list path): settled eta update.
#
# Run on an otherwise idle machine. Needs roughly 6 GB of memory.

here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit) == 0) default else sub(paste0("^--", name, "="), "", hit[1])
}
lib <- opt("lib", NA_character_)
if (is.na(lib)) stop("--lib=PATH is required: benchmark an installed build")
threads <- as.integer(opt("threads", "8"))
suppressMessages(library(tidylda, lib.loc = lib))
suppressMessages(library(Matrix))

# simulate_large() is shared with minka-overhead.R; take it from there.
ov <- readLines(file.path(here, "minka-overhead.R"))
a <- grep("^simulate_large <- function", ov)
b <- which(ov == "}" & seq_along(ov) > a)[1]
eval(parse(text = ov[a:b]))

# --dry-run: the same steps on a tiny corpus, to check the script, not to time.
dry <- "--dry-run" %in% args
K <- if (dry) 20 else 200
cat("simulating...\n")
big <- if (dry) {
  simulate_large(d = 2000, v = 3000, k = K, mean_len = 50)
} else {
  simulate_large(d = 200000, v = 100000, k = K, mean_len = 150)
}
V <- ncol(big)
cat(sprintf("D = %d, V = %d, N = %.1fM, K = %d, threads = %d\n",
            nrow(big), V, sum(big) / 1e6, K, threads))

vec_eta <- function(dtm) {
  f <- colSums(dtm)
  e <- (f / sum(f))^0.5
  e / sum(e) * 0.05 * ncol(dtm)
}

N1 <- 10
N2 <- 25
REPS <- 2

fit_t <- function(fun, iterations, est_eta) {
  set.seed(1)
  unname(system.time(fun(iterations, est_eta))[["elapsed"]])
}

# Per-iteration seconds for fixed and estimated eta, from iterations N1..N2.
measure <- function(label, fun) {
  t <- array(Inf, c(REPS, 2, 2), dimnames = list(NULL, c("n1", "n2"), c("fixed", "eta")))
  for (r in seq_len(REPS)) for (cfg in c("fixed", "eta")) {
    e <- if (cfg == "eta") 1 else 0
    t[r, "n1", cfg] <- fit_t(fun, N1, e)
    t[r, "n2", cfg] <- fit_t(fun, N2, e)
    invisible(gc())
  }
  per <- (apply(t[, "n2", , drop = FALSE], 3, min) -
            apply(t[, "n1", , drop = FALSE], 3, min)) / (N2 - N1)
  out <- data.frame(case = label, sweep_ms = 1000 * per[["fixed"]],
                    eta_update_ms = 1000 * (per[["eta"]] - per[["fixed"]]))
  out$update_x_sweep <- out$eta_update_ms / out$sweep_ms
  print(format(out, digits = 3), row.names = FALSE)
  out
}

res <- list()

cat("\n== 1. tidylda(), settled updates ==\n")
ve <- vec_eta(big)
tid <- function(eta) function(iterations, est_eta) {
  tidylda(big, k = K, iterations = iterations, burnin = -1, eta = eta,
          estimate_eta = est_eta, threads = threads,
          calc_likelihood = FALSE, verbose = FALSE)
}
res$vector <- measure("tidylda vector eta", tid(ve))
res$scalar <- measure("tidylda scalar eta", tid(0.05))

cat("\n== 2. the estimator alone, serial, on settled counts ==\n")
set.seed(1)
m <- tid(ve)(N2, 1)
cv <- as.matrix(tidylda:::counts_cv(m))
storage.mode(cv) <- "integer"
# tidylda() keeps a vector eta a vector; the shim wants topics x words.
shape <- matrix(rep(m$eta / sum(m$eta), each = K), K, V)
s_settled <- tail(m$hyperparameter_trace$eta_magnitude, 1)
cd_dummy <- matrix(1L, 2, K)
time_shim <- function(s0, mask, shp = shape) {
  best <- Inf
  for (r in 1:3) {
    tt <- system.time(out <- tidylda:::minka_estimators_cpp(
      cd_dummy, rep(0.1, K), cv, shp, s0, mask))[["elapsed"]]
    best <- min(best, tt)
  }
  list(sec = best, out = out)
}
base <- time_shim(s_settled, rep(FALSE, K))   # copying Cv in and out, no estimate
warm <- time_shim(s_settled * 1.05, rep(TRUE, K))
cold <- time_shim(s_settled * 3, rep(TRUE, K))
flat <- time_shim(s_settled * 1.05, rep(TRUE, K), matrix(0, 0, 0))
nnz <- sum(cv > 0)
est <- data.frame(
  start = c("warm (5% off)", "cold (3x off)", "warm, flat shape"),
  estimator_ms = 1000 * c(warm$sec, cold$sec, flat$sec) - 1000 * base$sec,
  iterations = c(warm$out$eta_inner, cold$out$eta_inner, flat$out$eta_inner)
)
est$ns_per_nonzero_iter <- 1e6 * est$estimator_ms / (nnz * est$iterations)
cat(sprintf("nonzeros in Cv: %.1fM of %.1fM (%.1f%%); shim copy overhead %.0f ms\n",
            nnz / 1e6, V * K / 1e6, 100 * nnz / (V * K), 1000 * base$sec))
print(format(est, digits = 3), row.names = FALSE)
res$estimator <- est
res$nnz <- nnz
rm(m, cv)
invisible(gc())

cat("\n== 3. refit(), settled updates of the added topics' magnitude ==\n")
half <- seq_len(nrow(big) %/% 2)
set.seed(3)
base_model <- tidylda(big[half, ], k = K, iterations = 20, eta = ve,
                      threads = threads, calc_likelihood = FALSE, verbose = FALSE)
rest <- big[-half, ]
for (ak in if (dry) 2 else c(5, 20)) {
  res[[paste0("refit", ak)]] <- measure(
    sprintf("refit K=%d+%d", K, ak),
    function(iterations, est_eta) {
      suppressWarnings(refit(base_model, rest, iterations = iterations,
                             additional_k = ak, estimate_eta = est_eta,
                             threads = threads, calc_likelihood = FALSE,
                             verbose = FALSE))
    }
  )
}

saveRDS(list(results = res, lib = lib, threads = threads, run_at = Sys.time(),
             session = utils::sessionInfo()),
        file.path(here, if (dry) "minka-largev-dry.rds" else "minka-largev.rds"))
cat("\ndone\n")
