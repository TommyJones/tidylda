#!/usr/bin/env Rscript
# minka-overhead.R --- cost of one hyperparameter update against one sweep
#
#   Rscript warp-planning/benchmarks/minka-overhead.R --lib=PATH
#
# METHODOLOGY, because roadmap 6.7 records three ways this goes wrong:
#
# 1. INSTALLED BUILD ONLY. load_all() compiles at -O0, which inflates the dense
#    loops and changes what is being measured. --lib is required.
# 2. DIFFERENCE ITERATION COUNTS, never time one end-to-end call. A fit's fixed
#    setup (DTM conversion, the O(N K) initialization) is paid once and would
#    otherwise be smeared into the per-iteration number. Per-iteration cost is
#    (T(n2) - T(n1)) / (n2 - n1).
# 3. INTERLEAVE AND TAKE THE MINIMUM. Configurations are run in rotation, not in
#    blocks, so drift (thermal, other load) hits all of them alike; the minimum
#    over repetitions estimates the uncontended cost.
#
# Updates run every iteration (t = 1) with burnin = -1, so the per-iteration
# difference from the fixed-prior run is the cost of one update. That includes
# everything an update does: rebuilding C^v, the estimators, rebuilding the
# alias table and eta, and redrawing the pending doc-proposals.
#
# Run it on an otherwise idle machine.

here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit) == 0) default else sub(paste0("^--", name, "="), "", hit[1])
}
lib <- opt("lib", NA_character_)
if (is.na(lib)) stop("--lib=PATH is required: benchmark an installed build")
suppressMessages(library(tidylda, lib.loc = lib))
suppressMessages(library(Matrix))

# A large corpus, drawn token by token: faster than the count-matrix simulator
# in the test helpers at this size, and only its size matters here.
simulate_large <- function(d, v, k, mean_len, seed = 1) {
  set.seed(seed)
  zipf <- seq_len(v)^-1.1
  phi <- t(vapply(seq_len(k), function(i) {
    g <- stats::rgamma(v, shape = 0.05 * v * zipf[sample.int(v)] / sum(zipf))
    g / sum(g)
  }, numeric(v)))
  len <- pmax(1L, stats::rpois(d, mean_len))
  doc <- rep.int(seq_len(d), len)
  topic <- integer(length(doc))
  # topic per token, from a sparse-ish theta per document
  theta <- matrix(stats::rgamma(d * k, 0.1), d, k)
  end <- cumsum(len)
  start <- end - len + 1L
  for (i in seq_len(d)) {   # documents are contiguous runs of `doc`
    topic[start[i]:end[i]] <- sample.int(k, len[i], replace = TRUE, prob = theta[i, ])
  }
  word <- integer(length(doc))
  for (j in seq_len(k)) {
    idx <- which(topic == j)
    if (length(idx)) word[idx] <- sample.int(v, length(idx), replace = TRUE, prob = phi[j, ])
  }
  dtm <- sparseMatrix(i = doc, j = word, x = 1, dims = c(d, v))
  dtm <- dtm[, colSums(dtm) > 0]
  dimnames(dtm) <- list(paste0("d", seq_len(nrow(dtm))), paste0("w", seq_len(ncol(dtm))))
  dtm
}

configs <- list(
  fixed = c(0, 0),
  alpha = c(1, 0),
  eta   = c(0, 1),
  both  = c(1, 1)
)

time_fit <- function(dtm, k, eta, iterations, cfg, threads) {
  set.seed(1)
  unname(system.time(tidylda(
    dtm, k = k, iterations = iterations, burnin = -1, eta = eta,
    estimate_alpha = cfg[1], estimate_eta = cfg[2], threads = threads,
    calc_likelihood = FALSE, verbose = FALSE
  ))[["elapsed"]])
}

measure <- function(label, dtm, k, eta_kind, threads, n1, n2, reps) {
  v <- ncol(dtm)
  eta <- if (eta_kind == "scalar") {
    0.05
  } else {
    set.seed(2)
    shape <- t(vapply(seq_len(k), function(i) sample(seq_len(v)^-1.1), numeric(v)))
    shape / rowSums(shape) * (0.05 * v)
  }

  t1 <- t2 <- matrix(Inf, reps, length(configs), dimnames = list(NULL, names(configs)))
  for (r in seq_len(reps)) {
    for (cn in names(configs)) {          # interleaved: every config each rep
      t1[r, cn] <- time_fit(dtm, k, eta, n1, configs[[cn]], threads)
      t2[r, cn] <- time_fit(dtm, k, eta, n2, configs[[cn]], threads)
    }
  }
  per_iter <- (apply(t2, 2, min) - apply(t1, 2, min)) / (n2 - n1)
  sweep <- per_iter[["fixed"]]
  out <- data.frame(
    corpus = label, k = k, eta = eta_kind, threads = threads,
    sweep_ms = 1000 * sweep,
    alpha_update_ms = 1000 * (per_iter[["alpha"]] - sweep),
    eta_update_ms = 1000 * (per_iter[["eta"]] - sweep),
    both_update_ms = 1000 * (per_iter[["both"]] - sweep)
  )
  out$alpha_x_sweep <- out$alpha_update_ms / out$sweep_ms
  out$eta_x_sweep <- out$eta_update_ms / out$sweep_ms
  out$both_x_sweep <- out$both_update_ms / out$sweep_ms
  print(format(out, digits = 3), row.names = FALSE)
  out
}

res <- list()

cat("== nih_sample_dtm ==\n")
small <- nih_sample_dtm
cat(sprintf("D = %d, V = %d, N = %d\n", nrow(small), ncol(small), sum(small)))
for (k in c(10, 50)) for (ek in c("scalar", "matrix")) for (th in c(1, 8)) {
  res[[length(res) + 1]] <- measure("nih_sample", small, k, ek, th, n1 = 20, n2 = 220, reps = 7)
}

cat("\n== simulated large corpus ==\n")
big <- simulate_large(d = 50000, v = 20000, k = 50, mean_len = 100)
cat(sprintf("D = %d, V = %d, N = %d\n", nrow(big), ncol(big), sum(big)))
for (k in c(50, 200)) for (ek in c("scalar", "matrix")) for (th in c(1, 8)) {
  res[[length(res) + 1]] <- measure("simulated_large", big, k, ek, th, n1 = 2, n2 = 10, reps = 3)
}

res <- do.call(rbind, res)
saveRDS(list(results = res, lib = lib, run_at = Sys.time(), session = utils::sessionInfo()),
        file.path(here, "minka-overhead.rds"))
cat("\nwrote", file.path(here, "minka-overhead.rds"), "\n")
