#!/usr/bin/env Rscript
# minka-recovery.R --- how well Minka estimation recovers known priors
#
#   Rscript warp-planning/benchmarks/minka-recovery.R --lib=PATH [--seeds=20]
#
# Simulates corpora from the LDA generative model with a known asymmetric alpha
# and a known eta magnitude, fits with estimate_alpha = estimate_eta = 5, and
# reports the errors. Two eta shapes:
#
#   matrix  power law (exponent 1.1), permuted per topic; the fit is given the
#           true shape at a quarter of the true magnitude
#   flat    symmetric eta; the fit starts from eta = 0.05 per entry
#
# Each fit is also compared with an ORACLE: the same estimators run exactly
# on the simulation's TRUE topic counts, using the R reference in
# tests/testthat/helper-simulate-lda.R. That separates two error sources: the
# oracle's gap from the truth is the estimator's own finite-sample error (8
# topics are 8 draws for eta's magnitude), and the fit's gap from the oracle is
# what estimating from sampled rather than true assignments adds.
#
# Then refit() with additional_k = 2 and estimate_alpha = 1, against the same
# refit with alpha fixed, to check that new topics do not collapse.

here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
repo <- normalizePath(file.path(here, "..", ".."))
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit) == 0) default else sub(paste0("^--", name, "="), "", hit[1])
}
lib <- opt("lib", NA_character_)
n_seeds <- as.integer(opt("seeds", 20))
if (is.na(lib)) stop("--lib=PATH is required: benchmark an installed build")

suppressMessages(library(tidylda, lib.loc = lib))
source(file.path(repo, "tests", "testthat", "helper-simulate-lda.R"))

k <- 8
v <- 1000
alpha <- seq(0.05, 0.8, length.out = k)
truth_s <- c(matrix = 200, flat = 100)

one <- function(case, seed) {
  set.seed(seed)
  shape <- if (case == "matrix") power_law_shape(k, v) else NULL
  sim <- simulate_lda_corpus(2000, v, alpha, truth_s[[case]], shape, 150)
  s_true <- truth_s[[case]] * mean(rowSums(sim$shape))
  shp <- sim$shape / rowSums(sim$shape)

  # Oracle, iterated to its fixed point from a poor start.
  a_or <- rep(0.1, k)
  for (i in 1:50) a_or <- minka_alpha_reference(sim$Cd, a_or)
  s_or <- 50
  s_or <- minka_eta_reference(sim$Cv, shp, s_or)  # exact root, by uniroot()

  m <- tidylda(sim$dtm, k = k, iterations = 1200, burnin = 900, alpha = 0.1,
               eta = if (case == "matrix") sim$shape * 50 else 0.05,
               estimate_alpha = 5, estimate_eta = 5, threads = 1,
               verbose = FALSE, calc_likelihood = FALSE)
  mt <- match_topics(m$beta, sim$phi)
  a_hat <- m$alpha[mt]
  s_hat <- if (case == "matrix") mean(rowSums(m$eta)) else m$eta * ncol(sim$dtm)
  rel <- function(x, y) 100 * (x / y - 1)

  data.frame(
    case, seed,
    alpha0_fit = rel(sum(a_hat), sum(alpha)),
    alpha0_oracle = rel(sum(a_or), sum(alpha)),
    alphak_fit_med = stats::median(abs(rel(a_hat, alpha))),
    alphak_fit_max_excl_smallest = max(abs(rel(a_hat, alpha))[-1]),
    alphak_fit_smallest = rel(a_hat[1], alpha[1]),
    alphak_oracle_max = max(abs(rel(a_or, alpha))),
    s_fit = rel(s_hat, s_true),
    s_oracle = rel(s_or, s_true),
    s_fit_vs_oracle = rel(s_hat, s_or),
    min_topic_match_cor = min(diag(stats::cor(t(sim$phi), t(m$beta[mt, ]))))
  )
}

cat(sprintf("recovery: %d seeds x 2 shapes, K = %d, V = %d, D = 2000\n", n_seeds, k, v))
res <- do.call(rbind, lapply(c("matrix", "flat"), function(cs) {
  do.call(rbind, lapply(seq_len(n_seeds), function(sd) one(cs, sd)))
}))

summ <- function(x) sprintf("%+6.1f (%5.1f, %+6.1f..%+6.1f)", mean(x), stats::sd(x), min(x), max(x))
cols <- setdiff(names(res), c("case", "seed"))
cat("\nmean (sd, min..max), percent error unless noted:\n")
for (cs in c("matrix", "flat")) {
  cat("\n", cs, "\n", sep = "")
  for (cl in cols) cat(sprintf("  %-30s %s\n", cl, summ(res[res$case == cs, cl])))
}

# ---- refit(): new topics under alpha estimation -------------------------------

cat("\nrefit(additional_k = 2): new topics' alpha and token share\n")
rf <- do.call(rbind, lapply(seq_len(n_seeds), function(seed) {
  set.seed(seed)
  sim <- simulate_lda_corpus(1500, v, alpha, 100, NULL, 150)
  base <- tidylda(sim$dtm[1:750, ], k = 6, iterations = 600, burnin = 450,
                  verbose = FALSE, calc_likelihood = FALSE)
  set.seed(seed + 1000)
  fixed <- refit(base, sim$dtm[751:1500, ], iterations = 600, burnin = 450,
                 additional_k = 2, verbose = FALSE)
  set.seed(seed + 1000)
  est <- refit(base, sim$dtm[751:1500, ], iterations = 600, burnin = 450,
               additional_k = 2, estimate_alpha = 1, verbose = FALSE)
  share <- function(m) sum(colSums(m$counts$Cd)[7:8]) / sum(m$counts$Cd)
  data.frame(seed, new_alpha_min = min(est$alpha[7:8]),
             share_fixed = share(fixed), share_est = share(est))
}))
cat(sprintf("  min new-topic alpha over seeds: %.4f (floor 1e-6)\n", min(rf$new_alpha_min)))
cat(sprintf("  new topics' token share: fixed alpha %.3f, estimated %.3f (means)\n",
            mean(rf$share_fixed), mean(rf$share_est)))
cat(sprintf("  seeds where estimated share < fixed / 3: %d of %d\n",
            sum(rf$share_est < rf$share_fixed / 3), nrow(rf)))

saveRDS(list(recovery = res, refit = rf, lib = lib, run_at = Sys.time(),
             session = utils::sessionInfo()),
        file.path(here, "minka-recovery.rds"))
cat("\nwrote", file.path(here, "minka-recovery.rds"), "\n")
