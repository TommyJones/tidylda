# Minka fixed-point estimation of alpha and of eta's magnitude.
# Design and decisions: warp-planning/warplda-roadmap.md, D7 (amended), D21-D23
# and D27.

small_dtm <- nih_sample_dtm[1:40, ]

fit_small <- function(..., calc_likelihood = FALSE) {
  tidylda(small_dtm, k = 4, iterations = 30, verbose = FALSE,
          calc_likelihood = calc_likelihood, ...)
}

rate_message <- "must be a single non-negative whole number"

bad_rates <- list(
  negative = -1, na = NA, na_real = NA_real_, inf = Inf, decimal = 2.5,
  character = "1", logical = TRUE, too_long = c(1, 1, 1), empty = numeric(0),
  null = NULL,
  # c(rate, delay), D27
  delay_negative = c(10, -1), delay_na = c(10, NA), delay_inf = c(10, Inf),
  delay_decimal = c(10, 2.5), delay_character = c("10", "20"),
  rate_negative = c(-1, 10), rate_na = c(NA, 10)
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

# ---- 2. Defaults reproduce the pinned engine exactly -------------------------

# The fixture first pinned main at bdf8f70; D26 (issue #85) changed the sampler
# on purpose and it was regenerated. See fixtures/make-engine-reference.R.
#
# The fixture is made on one machine and checked on others, so the test
# separates what must be exact from what only has to match to rounding:
#   - counts (Cd, Cv) are the sampler's state. Any change to the chain changes
#     them, so they are compared exactly.
#   - beta, theta, alpha, eta and the log-likelihood are floating-point
#     functions of the counts. R, BLAS and libm versions may move their last
#     bits (CI saw exactly that: chains identical, doubles "equal but not
#     identical"), so they get a 1e-10 relative tolerance.
# Thread-count invariance is a same-machine property and stays exact: below,
# and in test-warp-engine.R.
test_that("defaults of 0 reproduce the D26 engine", {
  skip_on_cran()
  source(test_path("fixtures", "reference-cases.R"), local = TRUE)
  ref <- readRDS(test_path("fixtures", "engine-d26.rds"))
  new <- run_reference_cases()
  expect_setequal(names(new), names(ref))

  for (nm in names(ref)) {
    expect_identical(names(new[[nm]]), names(ref[[nm]]), label = nm)

    # exact: the chain
    expect_identical(new[[nm]]$counts, ref[[nm]]$counts,
                     label = paste0(nm, "$counts"))

    # to rounding: everything computed from it
    for (s in c("beta", "theta", "alpha", "eta")) {
      expect_equal(new[[nm]][[s]], ref[[nm]][[s]], tolerance = 1e-10,
                   label = paste0(nm, "$", s))
    }
    expect_equal(as.data.frame(new[[nm]]$log_likelihood),
                 as.data.frame(ref[[nm]]$log_likelihood), tolerance = 1e-10,
                 label = paste0(nm, "$log_likelihood"))
  }

  # Same machine, so exact: 4 threads must give what 1 thread gives (D12).
  for (case in c("tidylda_noburn", "tidylda_burn", "refit")) {
    expect_identical(new[[paste0(case, "_t4")]], new[[paste0(case, "_t1")]],
                     label = paste0(case, " at 4 threads"))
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

  # Every row keeps its shape, and all rows are scaled by one multiplier (D25).
  mult <- rowSums(m$eta) / rowSums(sim$shape * 50)
  expect_equal(unname(mult), rep(mult[[1]], k), tolerance = 1e-12)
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

test_that("a matrix eta is scaled by one multiplier: rows keep relative totals", {
  # Expert-seeded topics: each row's total is how strongly that topic is
  # believed in. Estimation must scale the whole matrix, not equalize rows.
  set.seed(24)
  k <- 4
  v <- ncol(small_dtm)
  shp <- matrix(stats::rgamma(k * v, 0.5), k, v)
  shp <- shp / rowSums(shp)
  strength <- c(5, 20, 50, 200)
  eta_in <- shp * strength
  m <- fit_small(eta = eta_in, estimate_eta = 3)  # fit_small uses k = 4

  mult <- rowSums(m$eta) / strength
  expect_equal(unname(mult), rep(mult[[1]], k), tolerance = 1e-12)
  expect_false(isTRUE(all.equal(mult[[1]], 1)))
  expect_equal(unname(m$eta / rowSums(m$eta)), unname(shp), tolerance = 1e-12)
  # The trace reports the mean row total.
  expect_equal(utils::tail(m$hyperparameter_trace$eta_magnitude, 1),
               mean(rowSums(m$eta)), tolerance = 1e-6)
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
  b <- fit(2) # CRAN allows checks at most 2 cores
  expect_identical(a$alpha, b$alpha)
  expect_identical(a$eta, b$eta)
  expect_identical(a$beta, b$beta)
  expect_identical(a$hyperparameter_trace, b$hyperparameter_trace)
  expect_identical(a$log_likelihood, b$log_likelihood)
})

test_that("the parallel eta update is identical at any thread count", {
  # V x K must reach the engine's parallel threshold (2^20 entries) for the
  # estimator to use the pool at all; nih_sample_dtm has 5210 words, so k = 210.
  # threads = 1 runs it serially; 3 and 4 split the words differently.
  # Covers all three paths: flat histogram (scalar eta), full matrix (vector
  # eta), and refit()'s compact list of the added topics.
  skip_on_cran()
  k <- 210
  expect_gte(ncol(nih_sample_dtm) * k, 2^20)
  v_eta <- (Matrix::colSums(nih_sample_dtm) + 1)^0.5
  v_eta <- v_eta / sum(v_eta) * 0.05 * ncol(nih_sample_dtm)

  fit <- function(threads, eta) {
    set.seed(21)
    tidylda(nih_sample_dtm, k = k, iterations = 6, eta = eta,
            estimate_eta = 2, threads = threads, verbose = FALSE,
            calc_likelihood = FALSE)
  }
  for (eta in list(0.05, v_eta)) {
    a <- fit(1, eta)
    for (th in c(3, 4)) {
      b <- fit(th, eta)
      expect_identical(a$eta, b$eta)
      expect_identical(a$beta, b$beta)
      expect_identical(a$hyperparameter_trace, b$hyperparameter_trace)
    }
  }

  set.seed(22)
  base <- tidylda(nih_sample_dtm[1:50, ], k = k, iterations = 4,
                  verbose = FALSE, calc_likelihood = FALSE)
  rf <- function(threads) {
    set.seed(23)
    refit(base, nih_sample_dtm[51:100, ], iterations = 6, additional_k = 5,
          estimate_eta = 2, threads = threads, verbose = FALSE,
          calc_likelihood = FALSE)
  }
  a <- rf(1)
  b <- rf(4)
  expect_identical(a$eta, b$eta)
  expect_identical(a$beta, b$beta)
  expect_identical(a$hyperparameter_trace, b$hyperparameter_trace)
})

test_that("the engine's digamma and trigamma match R's", {
  x <- c(1e-8, 1e-6, 1e-3, 0.05, 0.5, 1, 2.5, 9.99, 10, 10.01, 17, 123.4,
         1e4, 1e7)
  out <- tidylda:::warp_polygamma_cpp(x)
  expect_equal(out$digamma, digamma(x), tolerance = 1e-13)
  expect_equal(out$trigamma, trigamma(x), tolerance = 1e-13)
})

test_that("the log joint stays a probability mass with estimated priors", {
  set.seed(13)
  m <- fit_small(estimate_alpha = 2, estimate_eta = 2, calc_likelihood = 2)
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
  }

  # Eta magnitude: Newton in the engine against uniroot() in R, from starting
  # points on both sides of the root. Partial mask (the compact-list path that
  # refit() uses) and full mask (tidylda()'s path).
  for (s0 in c(3, 30, 3000)) {
    for (mask in list(est, rep(TRUE, k))) {
      cpp <- minka_estimators_cpp(sim$Cd, rep(0.1, k), sim$Cv, shp, s0, mask)
      expect_equal(cpp$s, minka_eta_reference(sim$Cv, shp, s0, mask),
                   tolerance = 1e-9)
      expect_lte(cpp$eta_inner, 10)
      expect_false(cpp$eta_at_bound)
    }
  }

  # Flat shape: the histogram path.
  flat <- matrix(1 / nrow(sim$Cv), k, nrow(sim$Cv))
  for (s0 in c(3, 30, 3000)) {
    cpp <- minka_estimators_cpp(sim$Cd, rep(0.1, k), sim$Cv, matrix(0, 0, 0),
                                s0, rep(TRUE, k))
    expect_equal(cpp$s, minka_eta_reference(sim$Cv, flat, s0), tolerance = 1e-9)
    expect_lte(cpp$eta_inner, 10)
  }
})

test_that("the weighted eta update (unequal row totals) matches the reference", {
  set.seed(25)
  k <- 6
  v <- 300
  sim <- simulate_lda_corpus(300, v, seq(0.05, 0.6, length.out = k),
                             eta_magnitude = 80,
                             shape = power_law_shape(k, v), mean_length = 60)
  storage.mode(sim$Cd) <- "integer"
  storage.mode(sim$Cv) <- "integer"
  shp <- sim$shape / rowSums(sim$shape)
  rho <- c(0.2, 0.5, 1, 1.3, 1.5, 1.5)
  for (mask in list(c(FALSE, FALSE, TRUE, TRUE, TRUE, TRUE), rep(TRUE, k))) {
    for (s0 in c(3, 30, 3000)) {
      cpp <- minka_estimators_cpp(sim$Cd, rep(0.1, k), sim$Cv, shp, s0, mask,
                                  rho)
      expect_equal(cpp$s, minka_eta_reference(sim$Cv, shp, s0, mask, rho = rho),
                   tolerance = 1e-9)
      expect_lte(cpp$eta_inner, 10)
    }
  }
  # All-ones weights are the unweighted update exactly.
  a <- minka_estimators_cpp(sim$Cd, rep(0.1, k), sim$Cv, shp, 30, rep(TRUE, k))
  b <- minka_estimators_cpp(sim$Cd, rep(0.1, k), sim$Cv, shp, 30, rep(TRUE, k),
                            rep(1, k))
  expect_identical(a$s, b$s)
})

test_that("Newton and Minka's fixed point reach the same eta magnitude", {
  # The engine's Newton solves the fixed point's own stationarity equation, so
  # the fixed point, run long enough to converge, must land on the same s.
  set.seed(14)
  k <- 6
  v <- 300
  sim <- simulate_lda_corpus(300, v, seq(0.05, 0.6, length.out = k),
                             eta_magnitude = 80,
                             shape = power_law_shape(k, v), mean_length = 60)
  shp <- sim$shape / rowSums(sim$shape)
  fixed <- minka_eta_reference(sim$Cv, shp, 30, method = "fixed",
                               tol = 1e-12, max_iter = 5000)
  root <- minka_eta_reference(sim$Cv, shp, 30)
  expect_equal(fixed, root, tolerance = 1e-8)
})

test_that("an unbounded eta magnitude stops at its bound and says so", {
  # Every topic's counts exactly proportional to the flat shape: no
  # overdispersion at all, so the likelihood rises in s without limit.
  v <- 20
  Cv <- matrix(5L, v, 3)
  Cd <- matrix(c(50L, 50L, 0L, 50L, 0L, 50L), 2, 3, byrow = TRUE)
  out <- minka_estimators_cpp(Cd, c(0.5, 0.5, 0.5), Cv, matrix(0, 0, 0), 10,
                              rep(TRUE, 3))
  expect_true(out$eta_at_bound)
  expect_equal(out$s, 1e4 * sum(Cv))
})

test_that("alpha is floored at 1e-6, where zero would be absorbing", {
  Cd <- matrix(c(5L, 3L, 0L, 4L, 6L, 0L, 2L, 2L, 0L), nrow = 3, byrow = TRUE)
  Cv <- matrix(1L, 2, 3)
  out <- minka_estimators_cpp(Cd, c(0.5, 0.5, 0.5), Cv, matrix(0, 0, 0), 1,
                              rep(TRUE, 3))
  expect_equal(out$alpha[3], 1e-6)
  expect_true(all(out$alpha[1:2] > 1e-6))
})

# ---- 8. Delay before the first update (D27, experimental) --------------------

# The iterations at which updates should run, from the definition: multiples of
# the rate, after the delay, up to the limit.
expected_updates <- function(rate, delay, limit) {
  its <- seq_len(limit)
  its[its %% rate == 0 & its > delay]
}

# Everything the sampler determines, leaving out the call and the slots that
# only say estimation was asked for.
fitted_part <- function(m) {
  m[c("beta", "theta", "lambda", "eta", "counts", "summary", "log_likelihood")]
}

count_warnings <- function(expr) {
  n <- 0L
  value <- withCallingHandlers(expr, warning = function(w) {
    n <<- n + 1L
    invokeRestart("muffleWarning")
  })
  list(value = value, n = n)
}

test_that("a delay of 0 is the same as no delay", {
  for (burnin in c(-1, 20)) {
    set.seed(21)
    a <- fit_small(burnin = burnin, estimate_alpha = 3, estimate_eta = 4,
                   calc_likelihood = 5)
    set.seed(21)
    b <- fit_small(burnin = burnin, estimate_alpha = c(3, 0),
                   estimate_eta = c(4, 0), calc_likelihood = 5)
    a$call <- b$call <- NULL
    expect_identical(a, b)
  }
})

test_that("updates run at multiples of the rate after the delay", {
  # Delays below, equal to, between and at multiples of the rate.
  settings <- list(c(1, 0), c(1, 7), c(5, 3), c(5, 5), c(5, 12), c(6, 12),
                   c(10, 19))
  for (burnin in c(-1, 20)) {
    limit <- if (burnin > -1) burnin else 30
    for (x in settings) {
      label <- paste0("c(", x[1], ", ", x[2], "), burnin = ", burnin)
      want <- expected_updates(x[1], x[2], limit)
      expect_gt(length(want), 0)

      set.seed(22)
      m_a <- fit_small(burnin = burnin, estimate_alpha = x)
      set.seed(22)
      m_e <- fit_small(burnin = burnin, estimate_eta = x)
      set.seed(22)
      m_b <- fit_small(burnin = burnin, estimate_alpha = x, estimate_eta = x)

      expect_identical(m_a$hyperparameter_trace$iteration, want, label = label)
      expect_identical(m_e$hyperparameter_trace$iteration, want, label = label)
      expect_identical(m_b$hyperparameter_trace$iteration, want, label = label)
    }
  }
})

test_that("alpha and eta can have different delays", {
  set.seed(23)
  m <- fit_small(estimate_alpha = 5, estimate_eta = c(5, 15))
  tr <- m$hyperparameter_trace
  expect_identical(tr$iteration, seq(5L, 30L, by = 5L))
  # eta keeps the supplied magnitude through iteration 15, and moves at 20.
  expect_equal(tr$eta_magnitude[1:3], rep(0.05 * ncol(small_dtm), 3),
               tolerance = 1e-12)
  expect_false(tr$eta_magnitude[4] == tr$eta_magnitude[3])
  # alpha has been moving since iteration 5.
  expect_false(tr$alpha_sum[1] == 4 * 0.1)
  expect_identical(m$estimate_delay, c(alpha = 0L, eta = 15L))
})

test_that("with no update left, the fit equals one with estimation off", {
  for (burnin in c(-1, 20)) {
    limit <- if (burnin > -1) burnin else 30
    set.seed(24)
    off <- fit_small(burnin = burnin, calc_likelihood = 5)

    # A delay at the limit, and a larger one than any integer.
    for (delay in c(limit, 1e10)) {
      x <- c(5, delay)
      runs <- list(
        alpha = quote(fit_small(burnin = burnin, estimate_alpha = x,
                                calc_likelihood = 5)),
        eta = quote(fit_small(burnin = burnin, estimate_eta = x,
                              calc_likelihood = 5)),
        both = quote(fit_small(burnin = burnin, estimate_alpha = x,
                               estimate_eta = x, calc_likelihood = 5))
      )
      for (nm in names(runs)) {
        label <- paste0(nm, ", delay = ", delay, ", burnin = ", burnin)
        set.seed(24)
        res <- count_warnings(eval(runs[[nm]]))
        expect_identical(res$n, 1L, label = label)
        expect_identical(fitted_part(res$value), fitted_part(off), label = label)
        # alpha comes back as a vector when it was to be estimated; every
        # element must still be the scalar supplied.
        expect_true(all(res$value$alpha == off$alpha), label = label)
        expect_null(res$value$hyperparameter_trace)
      }
    }
  }
})

test_that("the no-update warning covers rate and delay, and names the prior", {
  # Rate and delay each reach an update alone; together the first is at 30.
  expect_warning(fit_small(burnin = 20, estimate_eta = c(15, 15)),
                 "estimate_eta = c\\(15, 15\\) first updates at iteration 30")
  expect_silent(fit_small(burnin = 20, estimate_eta = c(15, 14)))
  # Only the prior that cannot update is named.
  w <- capture_warnings(fit_small(estimate_alpha = 5, estimate_eta = c(5, 30)))
  expect_length(w, 1)
  expect_match(w, "estimate_eta")
  expect_no_match(w, "estimate_alpha")
  # Both, from the rates alone: still one warning.
  w <- capture_warnings(fit_small(estimate_alpha = 31, estimate_eta = 40))
  expect_length(w, 1)
  expect_match(w, "estimate_alpha = 31 .* and estimate_eta = 40 ")
})

test_that("the delay is recorded for the priors that were estimated", {
  set.seed(25)
  expect_null(fit_small()$estimate_delay)
  expect_null(fit_small(estimate_alpha = c(0, 10))$estimate_delay)
  expect_identical(fit_small(estimate_alpha = 5)$estimate_delay, c(alpha = 0L))
  expect_identical(fit_small(estimate_eta = c(5, 10))$estimate_delay,
                   c(eta = 10L))
  expect_identical(
    fit_small(estimate_alpha = c(5, 12), estimate_eta = c(5, 10))$estimate_delay,
    c(alpha = 12L, eta = 10L)
  )
})

test_that("results with a delay are identical at any thread count", {
  fit <- function(threads) {
    set.seed(26)
    m <- tidylda(nih_sample_dtm, k = 6, iterations = 40, burnin = 30,
                 estimate_alpha = c(3, 10), estimate_eta = c(4, 17),
                 threads = threads, verbose = FALSE)
    m$call <- NULL
    m
  }
  expect_identical(fit(1), fit(2)) # CRAN allows checks at most 2 cores
})

test_that("refit() respects the delay and estimates only added topics' eta", {
  set.seed(27)
  base <- tidylda(nih_sample_dtm[1:50, ], k = 4, iterations = 40,
                  verbose = FALSE, calc_likelihood = FALSE)
  new_docs <- nih_sample_dtm[51:100, ]
  fit <- function(...) {
    set.seed(28)
    refit(base, new_docs, iterations = 30, additional_k = 2, verbose = FALSE,
          ...)
  }
  off <- fit()

  m <- fit(estimate_alpha = c(5, 10), estimate_eta = c(5, 17))
  expect_identical(m$hyperparameter_trace$iteration, c(15L, 20L, 25L, 30L))
  # The added topics' magnitude is untouched at 15 and estimated from 20.
  expect_equal(m$hyperparameter_trace$eta_magnitude[1], 250, tolerance = 1e-6)
  expect_false(isTRUE(all.equal(m$hyperparameter_trace$eta_magnitude[2], 250)))
  expect_identical(m$estimate_delay, c(alpha = 10L, eta = 17L))
  expect_identical(m$eta[1:4, ], off$eta[1:4, ])
  expect_false(isTRUE(all.equal(m$eta[5:6, ], off$eta[5:6, ])))

  # No update left: one warning, same fit.
  res <- count_warnings(fit(estimate_alpha = c(5, 30), estimate_eta = c(5, 30)))
  expect_identical(res$n, 1L)
  expect_identical(fitted_part(res$value), fitted_part(off))
  expect_true(all(res$value$alpha == off$alpha))

  # No topics added: eta is off, for that reason only.
  w <- capture_warnings(
    m0 <- refit(base, new_docs, iterations = 30, estimate_eta = c(5, 30),
                verbose = FALSE)
  )
  expect_length(w, 1)
  expect_match(w, "no effect because additional_k = 0")
  expect_null(m0$estimate_delay)
})
