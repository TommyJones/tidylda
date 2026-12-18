# reference-cases.R --- the fits pinned by engine-d26.rds
#
# Sourced both by make-engine-reference.R (against an installed build) and by
# test-hyperparameter-estimation.R (against the package under test), so the two
# sides cannot drift apart. Uses only arguments that exist on main.
keep_slots <- function(m) {
  m[c("beta", "theta", "alpha", "eta", "counts", "log_likelihood")]
}

run_reference_cases <- function() {
  # Top 300 terms only, so the fixture stays small enough to ship.
  dtm <- nih_sample_dtm[, order(-Matrix::colSums(nih_sample_dtm))[1:300]]
  dtm <- dtm[Matrix::rowSums(dtm) > 0, ]
  out <- list()
  for (thr in c(1, 4)) {
    set.seed(8675309)
    m <- tidylda(dtm, k = 5, iterations = 40, burnin = -1, threads = thr,
                 verbose = FALSE, calc_likelihood = TRUE, likelihood_every = 5)
    out[[paste0("tidylda_noburn_t", thr)]] <- keep_slots(m)

    set.seed(8675309)
    m2 <- tidylda(dtm[1:60, ], k = 5, iterations = 40, burnin = 20,
                  threads = thr, verbose = FALSE, alpha = seq(0.05, 0.25, length.out = 5))
    out[[paste0("tidylda_burn_t", thr)]] <- keep_slots(m2)

    set.seed(8675309)
    # suppressWarnings: refit() warns about documents per thread at threads = 4,
    # a stale warning unrelated to what this fixture pins.
    r <- suppressWarnings(refit(m2, dtm[61:nrow(dtm), ], iterations = 30, burnin = 10,
               additional_k = 2, prior_weight = 1, threads = thr,
               verbose = FALSE, calc_likelihood = TRUE))
    out[[paste0("refit_t", thr)]] <- keep_slots(r)
  }
  out
}
