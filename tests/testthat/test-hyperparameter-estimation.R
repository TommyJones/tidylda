# Minka fixed-point estimation of alpha and of eta's magnitude.
# Design and decisions: warp-planning/warplda-roadmap.md, D7 (amended), D21-D23.

small_dtm <- nih_sample_dtm[1:40, ]

fit_small <- function(..., calc_likelihood = FALSE) {
  tidylda(small_dtm, k = 4, iterations = 30, verbose = FALSE,
          calc_likelihood = calc_likelihood, ...)
}

rate_message <- "must be a single non-negative whole number"

bad_rates <- list(
  negative = -1, na = NA, na_real = NA_real_, inf = Inf, decimal = 2.5,
  character = "1", logical = TRUE, too_long = c(1, 1), empty = numeric(0),
  null = NULL
)

# ---- 1. Validation -----------------------------------------------------------

test_that("illegal estimation rates error in tidylda() before any work", {
  # `data` is not a DTM, so convert_dtm() would fail with a different message
  # if it ran first. Getting the rate message proves the rate is checked first.
  for (nm in names(bad_rates)) {
    for (arg in c("estimate_alpha", "estimate_eta")) {
      args <- list(data = "not a dtm", k = 4, iterations = 10)
      args[arg] <- list(bad_rates[[nm]])
      expect_error(do.call(tidylda, args), regexp = rate_message,
                   label = paste(arg, nm))
    }
  }
})

test_that("illegal estimation rates error in refit() before any work", {
  set.seed(1)
  m <- fit_small()
  for (nm in names(bad_rates)) {
    for (arg in c("estimate_alpha", "estimate_eta")) {
      args <- list(object = m, new_data = "not a dtm", iterations = 10)
      args[arg] <- list(bad_rates[[nm]])
      expect_error(do.call(refit, args), regexp = rate_message,
                   label = paste(arg, nm))
    }
  }
})

test_that("a rate no update can reach warns rather than errors", {
  expect_warning(fit_small(estimate_alpha = 31), "no update will run")
  expect_warning(fit_small(estimate_eta = 31), "no update will run")
  # With burnin set, updates stop at burnin, so that is the limit.
  expect_warning(fit_small(burnin = 10, estimate_alpha = 11),
                 "greater than burnin")
  expect_silent(fit_small(burnin = 10, estimate_alpha = 10))
})

test_that("optimize_alpha = TRUE maps to estimate_alpha = 1, with a warning", {
  # The mapping warns once per session; make it warn every time here.
  op <- options(rlib_warning_verbosity = "verbose")
  on.exit(options(op), add = TRUE)

  set.seed(2)
  expect_warning(m <- fit_small(optimize_alpha = TRUE), "estimate_alpha = 1")
  expect_equal(nrow(m$hyperparameter_trace), 30)
  expect_length(m$alpha, 4)

  # estimate_alpha wins when both are set
  set.seed(2)
  expect_warning(m2 <- fit_small(optimize_alpha = TRUE, estimate_alpha = 5),
                 "estimate_alpha is also set")
  expect_equal(nrow(m2$hyperparameter_trace), 6)

  expect_error(fit_small(optimize_alpha = "yes"), "must be logical")
})

# ---- 2. Defaults reproduce main exactly --------------------------------------

test_that("defaults of 0 reproduce main at bdf8f70 bit for bit", {
  skip_on_cran()
  source(test_path("fixtures", "reference-cases.R"), local = TRUE)
  ref <- readRDS(test_path("fixtures", "main-bdf8f70.rds"))
  new <- run_reference_cases()
  for (nm in names(ref)) {
    expect_identical(new[[nm]], ref[[nm]], label = nm)
  }
})

test_that("defaults add no slot and explicit zeros change nothing", {
  set.seed(3)
  a <- fit_small()
  set.seed(3)
  b <- fit_small(estimate_alpha = 0, estimate_eta = 0)
  expect_null(a$hyperparameter_trace)
  expect_identical(a$beta, b$beta)
  expect_identical(a$alpha, b$alpha)
  expect_identical(a$eta, b$eta)
})

# ---- 3. Recovery on a simulated corpus ---------------------------------------

test_that("alpha and eta's magnitude are recovered from a simulated corpus", {
  skip_on_cran()

  k <- 8
  v <- 1000
  alpha <- seq(0.05, 0.8, length.out = k)

  # Power-law shape, permuted per topic so topics are identifiable. The fit is
  # given the true shape at the wrong magnitude (50 rather than 200) and has to
  # find the magnitude.
  set.seed(1)
  shape <- power_law_shape(k, v)
  sim <- simulate_lda_corpus(2000, v, alpha, eta_magnitude = 200, shape = shape)
  s_true <- 200 * mean(rowSums(sim$shape))

  m <- tidylda(sim$dtm, k = k, iterations = 400, burnin = 300, alpha = 0.1,
               eta = sim$shape * 50, estimate_alpha = 5, estimate_eta = 5,
               threads = 2, verbose = FALSE, calc_likelihood = FALSE)

  matched <- match_topics(m$beta, sim$phi)
  alpha_hat <- m$alpha[matched]
  s_hat <- mean(rowSums(m$eta))

  # Tolerances from the 6-seed study in warp-planning (roadmap 6.9): alpha_0
  # lands within 7% and s 2-16% high. The upward bias in s is a property of
  # estimating from sampled rather than true assignments, not of the code: on
  # identical counts the engine matches an R reference to 1e-15 (test 7).
  expect_lt(abs(sum(alpha_hat) / sum(alpha) - 1), 0.10)
  expect_lt(abs(s_hat / s_true - 1), 0.20)
  # The smallest topic holds ~1.5% of tokens and is the least identifiable;
  # hold the rest to 35% each, and the ordering to near-exact.
  big <- alpha >= 0.15
  expect_lt(max(abs(alpha_hat[big] / alpha[big] - 1)), 0.35)
  expect_gt(stats::cor(alpha_hat, alpha, method = "spearman"), 0.9)

  # Every row keeps its shape and they share one magnitude.
  expect_equal(unname(rowSums(m$eta)), rep(s_hat, k), tolerance = 1e-12)
  expect_equal(unname(m$eta / rowSums(m$eta)),
               unname(sim$shape / rowSums(sim$shape)), tolerance = 1e-12)
})

test_that("a scalar eta stays scalar, and a vector eta stays a vector", {
  set.seed(4)
  m <- fit_small(eta = 0.05, estimate_eta = 3)
  expect_length(m$eta, 1)
  expect_false(m$eta == 0.05)

  set.seed(4)
  ev <- seq(0.01, 0.1, length.out = ncol(small_dtm))
  m2 <- fit_small(eta = ev, estimate_eta = 3)
  expect_length(m2$eta, ncol(small_dtm))
  expect_equal(m2$eta / sum(m2$eta), ev / sum(ev), tolerance = 1e-12)
})

# ---- 4. refit() rules --------------------------------------------------------

test_that("refit() never changes transferred topics' eta; new topics' does", {
  set.seed(5)
  base <- tidylda(nih_sample_dtm[1:50, ], k = 4, iterations = 40,
                  verbose = FALSE, calc_likelihood = FALSE)
  new_docs <- nih_sample_dtm[51:100, ]

  for (pw in list(1, NA)) {
    set.seed(6)
    fixed <- refit(base, new_docs, iterations = 30, prior_weight = pw,
                   additional_k = 2, verbose = FALSE)
    set.seed(6)
    est <- refit(base, new_docs, iterations = 30, prior_weight = pw,
                 additional_k = 2, estimate_eta = 3, verbose = FALSE)

    label <- paste("prior_weight =", pw)
    expect_identical(est$eta[1:4, ], fixed$eta[1:4, ], label = label)
    expect_false(isTRUE(all.equal(est$eta[5:6, ], fixed$eta[5:6, ])),
                 label = label)
    # new topics: one shared magnitude, shape kept
    expect_equal(rowSums(est$eta)[5], rowSums(est$eta)[6], tolerance = 1e-12,
                 ignore_attr = TRUE, label = label)
    expect_equal(est$eta[5:6, ] / rowSums(est$eta[5:6, ]),
                 fixed$eta[5:6, ] / rowSums(fixed$eta[5:6, ]),
                 tolerance = 1e-12, label = label)
  }
})

test_that("refit() estimate_eta with no new topics warns and does nothing", {
  set.seed(7)
  base <- fit_small()
  set.seed(8)
  expect_warning(
    a <- refit(base, nih_sample_dtm[41:80, ], iterations = 20,
               estimate_eta = 2, verbose = FALSE),
    "no effect because additional_k = 0"
  )
  set.seed(8)
  b <- refit(base, nih_sample_dtm[41:80, ], iterations = 20, verbose = FALSE)
  expect_identical(a$eta, b$eta)
  expect_identical(a$beta, b$beta)
})

test_that("refit() estimates alpha for all topics without collapsing new ones", {
  set.seed(9)
  base <- tidylda(nih_sample_dtm[1:50, ], k = 4, iterations = 40,
                  verbose = FALSE, calc_likelihood = FALSE)
  set.seed(10)
  fixed <- refit(base, nih_sample_dtm[51:100, ], iterations = 60,
                 additional_k = 2, verbose = FALSE)
  set.seed(10)
  est <- refit(base, nih_sample_dtm[51:100, ], iterations = 60,
               additional_k = 2, estimate_alpha = 1, verbose = FALSE)

  # Every topic moved, transferred and new.
  expect_true(all(est$alpha != fixed$alpha))
  # New topics are well clear of the floor and keep a comparable share of
  # tokens to a fixed-alpha refit: a collapse would send both toward zero.
  expect_true(all(est$alpha[5:6] > 1e-3))
  share <- function(m) colSums(m$counts$Cd)[5:6] / sum(m$counts$Cd)
  expect_true(all(share(est) > share(fixed) / 3))
})

# ---- 5. Trace ----------------------------------------------------------------

test_that("trace length is floor(iterations / t), or floor(burnin / t)", {
  set.seed(11)
  m <- tidylda(small_dtm, k = 4, iterations = 50, verbose = FALSE,
               estimate_alpha = 7, estimate_eta = 7, calc_likelihood = FALSE)
  expect_equal(nrow(m$hyperparameter_trace), floor(50 / 7))
  expect_equal(m$hyperparameter_trace$iteration, 7 * seq_len(7))
  expect_named(m$hyperparameter_trace,
               c("iteration", "alpha_sum", "eta_magnitude"))
  expect_equal(tail(m$hyperparameter_trace$alpha_sum, 1), sum(m$alpha))

  set.seed(11)
  m2 <- tidylda(small_dtm, k = 4, iterations = 50, burnin = 30,
                verbose = FALSE, estimate_alpha = 7, calc_likelihood = FALSE)
  expect_equal(nrow(m2$hyperparameter_trace), floor(30 / 7))

  # Different rates: one row per iteration at which either updates.
  set.seed(11)
  m3 <- tidylda(small_dtm, k = 4, iterations = 50, verbose = FALSE,
                estimate_alpha = 5, estimate_eta = 10, calc_likelihood = FALSE)
  expect_equal(m3$hyperparameter_trace$iteration, 5 * seq_len(10))
  # eta's magnitude changes only at multiples of 10: iteration 5 still shows
  # the starting magnitude, and iteration 15 the one set at iteration 10.
  mag <- m3$hyperparameter_trace$eta_magnitude
  expect_equal(mag[1], 0.05 * ncol(small_dtm), tolerance = 1e-12)
  expect_false(mag[2] == mag[1])
  expect_identical(mag[3], mag[2])
})

# ---- 6. Thread invariance ----------------------------------------------------

test_that("estimation is identical at any thread count", {
  fit <- function(threads) {
    set.seed(12)
    tidylda(nih_sample_dtm, k = 6, iterations = 40, burnin = 30,
            estimate_alpha = 3, estimate_eta = 4, threads = threads,
            verbose = FALSE)
  }
  a <- fit(1)
  b <- fit(4)
  expect_identical(a$alpha, b$alpha)
  expect_identical(a$eta, b$eta)
  expect_identical(a$beta, b$beta)
  expect_identical(a$hyperparameter_trace, b$hyperparameter_trace)
  expect_identical(a$log_likelihood, b$log_likelihood)
})

test_that("the log joint stays a probability mass with estimated priors", {
  set.seed(13)
  m <- fit_small(estimate_alpha = 2, estimate_eta = 2, calc_likelihood = TRUE,
                 likelihood_every = 2)
  expect_true(all(m$log_likelihood$log_joint < 0))
})

# ---- 7. The estimators against an independent R reference ---------------------

test_that("engine estimators match a direct digamma implementation", {
  set.seed(14)
  k <- 6
  v <- 300
  alpha <- seq(0.05, 0.6, length.out = k)
  sim <- simulate_lda_corpus(300, v, alpha, eta_magnitude = 80,
                             shape = power_law_shape(k, v), mean_length = 60)
  storage.mode(sim$Cd) <- "integer"
  storage.mode(sim$Cv) <- "integer"
  shp <- sim$shape / rowSums(sim$shape)
  est <- c(FALSE, FALSE, TRUE, TRUE, TRUE, TRUE)

  for (a0 in list(rep(0.1, k), alpha * 3)) {
    cpp <- minka_estimators_cpp(sim$Cd, a0, sim$Cv, shp, 30, est)
    expect_equal(cpp$alpha, minka_alpha_reference(sim$Cd, a0), tolerance = 1e-10)
    expect_equal(cpp$s, minka_eta_reference(sim$Cv, shp, 30, est),
                 tolerance = 1e-10)
  }

  # Flat shape: the histogram path.
  flat <- matrix(1 / nrow(sim$Cv), k, nrow(sim$Cv))
  cpp <- minka_estimators_cpp(sim$Cd, rep(0.1, k), sim$Cv, matrix(0, 0, 0),
                              30, rep(TRUE, k))
  expect_equal(cpp$s, minka_eta_reference(sim$Cv, flat, 30), tolerance = 1e-10)
})

test_that("alpha is floored at 1e-6, where zero would be absorbing", {
  Cd <- matrix(c(5L, 3L, 0L, 4L, 6L, 0L, 2L, 2L, 0L), nrow = 3, byrow = TRUE)
  Cv <- matrix(1L, 2, 3)
  out <- minka_estimators_cpp(Cd, c(0.5, 0.5, 0.5), Cv, matrix(0, 0, 0), 1,
                              rep(TRUE, 3))
  expect_equal(out$alpha[3], 1e-6)
  expect_true(all(out$alpha[1:2] > 1e-6))
})
