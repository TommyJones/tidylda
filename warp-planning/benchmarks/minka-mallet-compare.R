#!/usr/bin/env Rscript
# minka-mallet-compare.R --- the same flat corpora through MALLET, whose sampler
# (collapsed Gibbs) uses the exact conditional.
#
#   Rscript warp-planning/benchmarks/minka-mallet-compare.R --mallet=PATH \
#     [--java-home=PATH] [--seeds=20] [--cores=8]
#
# --mallet is MALLET's bin/mallet launcher (tested with 2.1.1). Flat eta only:
# MALLET estimates a symmetric beta, which is tidylda's flat case. Corpora are
# minka-recovery.R's flat ones, seed for seed.
#
# Three arms per corpus, 1000 iterations each:
#   estimate   MALLET as users run it: random start, alpha sum 5 and beta 0.01
#              to begin, optimized every 10 iterations after 200 (to the end)
#   truth      priors fixed at the truth, started at the TRUE assignments
#   random     priors fixed at the truth, started at MALLET's random assignments
# The fixed-prior arms load the priors and assignments through --input-state,
# which takes the asymmetric alpha from the state file's header. The state is
# saved every 100 iterations and our R reference estimators applied to it, as in
# minka-bias-trueinit.R, so the two samplers are measured the same way.
#
# Reading it, against tidylda (minka-bias-trueinit.rds, minka-recovery.rds):
#   truth arm stays at the oracle      MALLET's sampler is exact, as it should be,
#                                      and the warpLDA drift is warpLDA's
#   estimate arm lands on the oracle   Minka's estimators are unbiased given an
#                                      exact sampler; the residual is the sampler

here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
repo <- normalizePath(file.path(here, "..", ".."))
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit) == 0) default else sub(paste0("^--", name, "="), "", hit[1])
}
mallet <- opt("mallet", NA_character_)
java_home <- opt("java-home", "/opt/homebrew/opt/openjdk")
n_seeds <- as.integer(opt("seeds", 20))
cores <- as.integer(opt("cores", 8))
if (is.na(mallet)) stop("--mallet=PATH to MALLET's bin/mallet is required")
Sys.setenv(JAVA_HOME = java_home,
           PATH = paste(file.path(java_home, "bin"), Sys.getenv("PATH"), sep = ":"))

source(file.path(repo, "tests", "testthat", "helper-simulate-lda.R"))
source(file.path(here, "minka-bias-lib.R"))

k <- 8
v <- 1000
alpha <- seq(0.05, 0.8, length.out = k)
truth_s <- 100
ITER <- 1000
STATE_EVERY <- 100
WINDOWS <- list(`100` = c(100, 100), `100-300` = c(100, 300), `600-1000` = c(600, 1000))

run_mallet <- function(...) {
  out <- system2(mallet, c(...), stdout = TRUE, stderr = TRUE)
  st <- attr(out, "status")
  if (!is.null(st) && st != 0) stop("mallet failed:\n", paste(utils::tail(out, 20), collapse = "\n"))
  invisible(out)
}

read_state <- function(file) {
  hdr <- readLines(gzfile(file), n = 3)
  x <- utils::read.table(gzfile(file), comment.char = "#", header = FALSE,
                         colClasses = c("integer", "NULL", "integer", "integer",
                                        "character", "integer"))
  names(x) <- c("doc", "pos", "typeindex", "type", "topic")
  list(header = hdr, x = x,
       alpha = as.numeric(strsplit(sub("^#alpha : ", "", hdr[2]), " ")[[1]]),
       beta = as.numeric(sub("^#beta : ", "", hdr[3])))
}

counts_from_state <- function(x, words, D) {
  cd <- matrix(tabulate(x$doc * k + x$topic + 1, D * k), D, k, byrow = TRUE)
  w <- match(x$type, words)
  cv <- matrix(tabulate((w - 1) * k + x$topic + 1, length(words) * k),
               length(words), k, byrow = TRUE)
  list(cd = cd, cv = cv)
}

write_state <- function(file, x, alpha, beta) {
  con <- gzfile(file, "w")
  writeLines(c("#doc source pos typeindex type topic",
               paste("#alpha :", paste(format(alpha, digits = 17), collapse = " ")),
               paste("#beta :", format(beta, digits = 17))), con)
  writeLines(paste(x$doc, "NA", x$pos, x$typeindex, x$type, x$topic), con)
  close(con)
}

one <- function(seed) {
  set.seed(seed)
  sim <- simulate_with_z(2000, v, alpha, truth_s, NULL, 150)
  words <- colnames(sim$dtm)
  D <- nrow(sim$dtm); V <- length(words)
  shp <- matrix(1 / V, k, V)
  rho <- rep(1, k)
  s_true <- truth_s * V / v
  beta_true <- truth_s / v
  s_or <- eta_root(sim$Cv, shp, rho, s_true)
  a_or <- alpha0_fit(sim$Cd, alpha)

  dir <- file.path(tempdir(), paste0("mallet_", seed))
  dir.create(dir, showWarnings = FALSE)
  on.exit(unlink(dir, recursive = TRUE))

  # The corpus in a known token order: each document's (word, topic, count)
  # entries in turn, so the true topic of every position is known.
  q <- sim$quads
  tok_word <- words[q[, 2] + 1]
  lines <- vapply(seq_len(D), function(d) {
    r <- q[, 1] == d - 1
    paste0("d", d, "\tX\t", paste(rep(tok_word[r], q[r, 4]), collapse = " "))
  }, "")
  true_topic <- rep(q[, 3], q[, 4])
  txt <- file.path(dir, "corpus.txt")
  writeLines(lines, txt)
  inst <- file.path(dir, "corpus.mallet")
  run_mallet("import-file", "--input", txt, "--output", inst, "--keep-sequence",
             "--token-regex", shQuote("\\S+"), "--remove-stopwords", "false")

  # MALLET's own random initialization, to read token order and as the random arm.
  s0 <- file.path(dir, "s0.gz")
  run_mallet("train-topics", "--input", inst, "--num-topics", k, "--num-iterations", 0,
             "--random-seed", seed, "--num-threads", 1, "--output-state", s0)
  init <- read_state(s0)$x
  if (nrow(init) != length(true_topic) || !identical(init$type, rep(tok_word, q[, 4])))
    stop("MALLET's token order does not match the corpus written")

  est_window <- function(prefix) {
    its <- seq(STATE_EVERY, ITER, by = STATE_EVERY)
    e <- t(vapply(its, function(i) {
      cs <- counts_from_state(read_state(paste0(prefix, ".", i))$x, words, D)
      c(s = 100 * (eta_root(cs$cv, shp, rho, s_true) / s_or - 1),
        a0 = 100 * (alpha0_fit(cs$cd, alpha) / a_or - 1))
    }, numeric(2)))
    out <- list()
    for (w in names(WINDOWS)) {
      sel <- its >= WINDOWS[[w]][1] & its <= WINDOWS[[w]][2]
      out[[paste0("s_", w)]] <- mean(e[sel, "s"])
      out[[paste0("a0_", w)]] <- mean(e[sel, "a0"])
    }
    out
  }

  res <- list()
  for (arm in c("truth", "random")) {
    x <- init
    if (arm == "truth") x$topic <- true_topic
    sf <- file.path(dir, paste0(arm, "_in.gz"))
    write_state(sf, x, alpha, beta_true)
    prefix <- file.path(dir, paste0(arm, "_state"))
    run_mallet("train-topics", "--input", inst, "--num-topics", k, "--input-state", sf,
               "--num-iterations", ITER, "--optimize-interval", 0, "--num-threads", 1,
               "--random-seed", seed + 5000, "--output-state", prefix,
               "--output-state-interval", STATE_EVERY)
    final <- read_state(paste0(prefix, ".", ITER))
    if (max(abs(final$alpha / alpha - 1)) > 1e-9 || abs(final$beta / beta_true - 1) > 1e-9)
      stop("the fixed priors did not survive the run")
    res[[arm]] <- data.frame(seed, arm, est_window(prefix), check.names = FALSE)
  }

  ef <- file.path(dir, "est.gz")
  run_mallet("train-topics", "--input", inst, "--num-topics", k, "--num-iterations", ITER,
             "--optimize-interval", 10, "--optimize-burn-in", 200, "--num-threads", 1,
             "--random-seed", seed + 5000, "--output-state", ef)
  est <- read_state(ef)
  res$estimate <- data.frame(seed, arm = "estimate",
                             s_est = 100 * (est$beta * V / s_or - 1),
                             a0_est = 100 * (sum(est$alpha) / a_or - 1))
  res
}

cat(sprintf("MALLET comparison: %d flat corpora, 3 arms, %d iterations\n", n_seeds, ITER))
out <- parallel::mclapply(seq_len(n_seeds), function(s) try(one(s)), mc.cores = cores)
bad <- vapply(out, inherits, NA, "try-error")
if (any(bad)) { print(out[bad]); stop("some jobs failed") }
fixed <- do.call(rbind, lapply(out, function(o) rbind(o$truth, o$random)))
est <- do.call(rbind, lapply(out, `[[`, "estimate"))

f <- function(x) sprintf("%+6.1f (%.1f)", mean(x), stats::sd(x))
cat("\npercent against the oracle, mean (sd) over seeds\n")
cat("\nMALLET estimating (final values):   eta", f(est$s_est), "  alpha_0", f(est$a0_est), "\n")
rec_file <- file.path(here, "minka-recovery.rds")
if (file.exists(rec_file)) {
  rec <- readRDS(rec_file)$recovery
  rec <- rec[rec$case == "flat" & rec$seed %in% seq_len(n_seeds), ]
  a0 <- 100 * ((1 + rec$alpha0_fit / 100) / (1 + rec$alpha0_oracle / 100) - 1)
  cat("tidylda estimating (recovery study): eta", f(rec$s_fit_vs_oracle), "  alpha_0", f(a0), "\n")
}
cat("\npriors fixed at the truth, estimates from the sampled state:\n")
for (what in c("s", "a0")) {
  cat(sprintf("\n%s\n  %-8s", if (what == "s") "eta magnitude" else "alpha_0", "start"))
  cat(sprintf("%15s", paste("iter", names(WINDOWS))), "\n")
  for (arm in c("truth", "random")) {
    r <- fixed[fixed$arm == arm, ]
    cat(sprintf("  %-8s", arm))
    for (w in names(WINDOWS)) cat(sprintf("%15s", f(r[[paste0(what, "_", w)]])))
    cat("\n")
  }
}

saveRDS(list(fixed = fixed, estimate = est, mallet = mallet, run_at = Sys.time(),
             mallet_version = "2.1.1", session = utils::sessionInfo()),
        file.path(here, "minka-mallet-compare.rds"))
cat("\nwrote", file.path(here, "minka-mallet-compare.rds"), "\n")
