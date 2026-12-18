#!/usr/bin/env Rscript
# minka-exact-check.R --- does an EXACT sampler remove the estimation bias, and
# what does exactness cost?
#
#   Rscript warp-planning/benchmarks/minka-exact-check.R --lib=PATH \
#     [--seeds=20] [--cores=8] [--part=recovery|timing|both]
#
# NEEDS THE SCRATCH BUILD (minka-bias-snapshot.patch): TIDYLDA_EXACT switches the
# engine to exact Metropolis-within-Gibbs. Each proposal is drawn fresh from the
# CURRENT counts without the token itself, by copying the topic of a random
# other token of the same word (doc pass) or document (word pass), or from the
# prior part, and accepted with warpLDA's ratio with the "-1" restored and a
# current C_k. Single thread only. Without the variable the build is the
# shipped sampler.
#
# recovery: minka-recovery.R's fit (estimate_alpha = estimate_eta = 5, 1200
#   iterations, burnin 900), same corpora and random-number path, run with the
#   shipped sampler and with the exact one. The shipped rows should reproduce
#   minka-recovery.rds.
# timing: seconds per iteration, both samplers, one thread, scalar eta, by
#   differencing 20- and 40-iteration fits, interleaved, minimum of 3. On the
#   recovery-size corpus and on a larger one (D = V = 20000, about 3M tokens,
#   K = 50). The exact mode still draws the shipped proposals it then ignores,
#   so its cost is slightly overstated.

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
part <- opt("part", "both")
if (is.na(lib)) stop("--lib=PATH is required: the scratch build")

suppressMessages(library(tidylda, lib.loc = lib))
source(file.path(repo, "tests", "testthat", "helper-simulate-lda.R"))

k <- 8
v <- 1000
alpha <- seq(0.05, 0.8, length.out = k)
truth_s <- c(matrix = 200, flat = 100)
rel <- function(x, y) 100 * (x / y - 1)

with_exact <- function(on, expr) {
  if (on) Sys.setenv(TIDYLDA_EXACT = "1") else Sys.unsetenv("TIDYLDA_EXACT")
  on.exit(Sys.unsetenv("TIDYLDA_EXACT"))
  expr
}

# minka-recovery.R's one(), with the sampler as a switch.
recovery_one <- function(case, seed, exact) {
  set.seed(seed)
  shape <- if (case == "matrix") power_law_shape(k, v) else NULL
  sim <- simulate_lda_corpus(2000, v, alpha, truth_s[[case]], shape, 150)
  shp <- sim$shape / rowSums(sim$shape)
  a_or <- rep(0.1, k)
  for (i in 1:50) a_or <- minka_alpha_reference(sim$Cd, a_or)
  s_or <- minka_eta_reference(sim$Cv, shp, 50)
  t0 <- proc.time()[["elapsed"]]
  m <- with_exact(exact, tidylda(sim$dtm, k = k, iterations = 1200, burnin = 900, alpha = 0.1,
               eta = if (case == "matrix") sim$shape * 50 else 0.05,
               estimate_alpha = 5, estimate_eta = 5, threads = 1,
               verbose = FALSE, calc_likelihood = FALSE))
  secs <- proc.time()[["elapsed"]] - t0
  mt <- match_topics(m$beta, sim$phi)
  s_hat <- if (case == "matrix") mean(rowSums(m$eta)) else m$eta * ncol(sim$dtm)
  data.frame(case, seed, sampler = if (exact) "exact" else "shipped",
             s_vs_oracle = rel(s_hat, s_or),
             a0_vs_oracle = rel(sum(m$alpha[mt]), sum(a_or)),
             min_topic_match_cor = min(diag(stats::cor(t(sim$phi), t(m$beta[mt, ])))),
             secs)
}

if (part %in% c("recovery", "both")) {
  cat(sprintf("recovery, shipped vs exact sampler: %d seeds x 2 shapes\n", n_seeds))
  jobs <- expand.grid(seed = seq_len(n_seeds), case = c("matrix", "flat"),
                      exact = c(FALSE, TRUE), stringsAsFactors = FALSE)
  res <- parallel::mclapply(seq_len(nrow(jobs)), function(i)
    try(recovery_one(jobs$case[i], jobs$seed[i], jobs$exact[i])), mc.cores = cores)
  bad <- vapply(res, inherits, NA, "try-error")
  if (any(bad)) { print(res[bad]); stop("some jobs failed") }
  rec <- do.call(rbind, res)
  f <- function(x) sprintf("%+6.1f (%.1f)", mean(x), stats::sd(x))
  cat("\npercent against the oracle, mean (sd) over seeds\n")
  for (cs in c("matrix", "flat")) for (smp in c("shipped", "exact")) {
    r <- rec[rec$case == cs & rec$sampler == smp, ]
    cat(sprintf("  %-6s %-8s eta %s   alpha_0 %s   topics recovered %2d/%d\n", cs, smp,
                f(r$s_vs_oracle), f(r$a0_vs_oracle),
                sum(r$min_topic_match_cor > 0.9), nrow(r)))
  }
  old <- file.path(here, "minka-recovery.rds")
  if (file.exists(old)) {
    o <- readRDS(old)$recovery
    m <- merge(rec[rec$sampler == "shipped", ], o[, c("case", "seed", "s_fit_vs_oracle")],
               by = c("case", "seed"))
    cat(sprintf("  shipped rows vs minka-recovery.rds, max |difference| in eta: %.2g points\n",
                max(abs(m$s_vs_oracle - m$s_fit_vs_oracle))))
  }
  saveRDS(list(results = rec, lib = lib, run_at = Sys.time(), session = utils::sessionInfo()),
          file.path(here, "minka-exact-recovery.rds"))
}

if (part %in% c("timing", "both")) {
  # A sparse corpus without simulate_lda_corpus()'s dense D x V matrix.
  big_corpus <- function(D, V, K, len, seed) {
    set.seed(seed)
    phi <- t(apply(matrix(0.05, K, V), 1, rdirichlet_row))
    a <- rep(0.1, K)
    ii <- jj <- xx <- vector("list", D)
    for (d in seq_len(D)) {
      z <- sample.int(K, stats::rpois(1, len) + 1, replace = TRUE, prob = rdirichlet_row(a))
      w <- unlist(lapply(split(z, z), function(zz) sample.int(V, length(zz), TRUE, phi[zz[1], ])))
      tw <- tabulate(w, V)
      nz <- which(tw > 0)
      ii[[d]] <- rep(d, length(nz)); jj[[d]] <- nz; xx[[d]] <- tw[nz]
    }
    dtm <- Matrix::sparseMatrix(unlist(ii), unlist(jj), x = unlist(xx), dims = c(D, V))
    dtm <- dtm[, Matrix::colSums(dtm) > 0]
    dimnames(dtm) <- list(paste0("d", seq_len(nrow(dtm))), paste0("w", seq_len(ncol(dtm))))
    dtm
  }
  set.seed(1)
  small <- simulate_lda_corpus(2000, v, alpha, 100, NULL, 150)$dtm
  corpora <- list(list(name = "recovery-size", dtm = small, k = 8),
                  list(name = "D=V=20000", dtm = big_corpus(20000, 20000, 50, 150, 2), k = 50))
  fit_time <- function(dtm, kk, iters, exact) {
    set.seed(9)
    t0 <- proc.time()[["elapsed"]]
    with_exact(exact, tidylda(dtm, k = kk, iterations = iters, alpha = 0.1, eta = 0.05,
                              threads = 1, verbose = FALSE, calc_likelihood = FALSE))
    proc.time()[["elapsed"]] - t0
  }
  timing <- NULL
  for (cp in corpora) {
    tm <- array(NA, c(3, 2, 2), dimnames = list(NULL, c("shipped", "exact"), c("20", "40")))
    for (rep in 1:3) for (smp in c("shipped", "exact")) for (it in c(20, 40))
      tm[rep, smp, as.character(it)] <- fit_time(cp$dtm, cp$k, it, smp == "exact")
    per <- (apply(tm[, , "40"], 2, min) - apply(tm[, , "20"], 2, min)) / 20
    timing <- rbind(timing, data.frame(corpus = cp$name, tokens = sum(cp$dtm), K = cp$k,
                                       shipped_s = per[["shipped"]], exact_s = per[["exact"]],
                                       ratio = per[["exact"]] / per[["shipped"]]))
  }
  cat("\nseconds per iteration, one thread, scalar eta (min of 3, differenced 40 - 20):\n")
  print(timing, row.names = FALSE, digits = 3)
  saveRDS(list(timing = timing, lib = lib, run_at = Sys.time(), session = utils::sessionInfo()),
          file.path(here, "minka-exact-timing.rds"))
}
