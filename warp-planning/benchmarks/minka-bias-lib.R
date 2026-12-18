# minka-bias-lib.R --- helpers shared by minka-bias-trueinit.R and
# minka-mallet-compare.R. Source after tests/testthat/helper-simulate-lda.R.

# simulate_lda_corpus() with the same random-number calls in the same order (so
# the same corpus as minka-recovery.R for a seed), also keeping the true
# assignments as (doc, word, topic, count) quadruples.
simulate_with_z <- function(d, v, alpha, eta_magnitude, shape = NULL, mean_length = 150) {
  k <- length(alpha)
  if (is.null(shape)) shape <- matrix(1 / v, nrow = k, ncol = v)
  phi <- t(apply(shape * eta_magnitude, 1, rdirichlet_row))
  theta <- t(replicate(d, rdirichlet_row(alpha)))
  doc_len <- pmax(1, stats::rpois(d, mean_length))
  Cd <- matrix(0, d, k)
  Cv <- matrix(0, v, k)
  counts <- matrix(0, d, v)
  quads <- vector("list", d)
  for (i in seq_len(d)) {
    n_dk <- as.numeric(stats::rmultinom(1, doc_len[i], theta[i, ]))
    Cd[i, ] <- n_dk
    qi <- list()
    for (j in which(n_dk > 0)) {
      w <- as.numeric(stats::rmultinom(1, n_dk[j], phi[j, ]))
      Cv[, j] <- Cv[, j] + w
      counts[i, ] <- counts[i, ] + w
      nz <- which(w > 0)
      qi[[length(qi) + 1]] <- cbind(i, nz, j, w[nz])
    }
    quads[[i]] <- do.call(rbind, qi)
  }
  dtm <- Matrix::Matrix(counts, sparse = TRUE)
  rownames(dtm) <- paste0("d", seq_len(d))
  colnames(dtm) <- paste0("w", seq_len(v))
  keep <- Matrix::colSums(dtm) > 0
  quads <- do.call(rbind, quads)
  quads[, 2] <- cumsum(keep)[quads[, 2]]           # index among kept words
  quads <- quads[order(quads[, 1], quads[, 2]), , drop = FALSE]
  quads[, 1:3] <- quads[, 1:3] - 1                 # 0-based for the engine
  list(dtm = dtm[, keep], Cd = Cd, Cv = Cv[keep, , drop = FALSE],
       shape = shape[, keep, drop = FALSE], quads = quads)
}

eta_root <- function(cv, shp, rho, s0) {
  g <- function(u) { ab <- minka_eta_g(cv, shp, exp(u), rho = rho); ab[["A"]] - ab[["B"]] }
  lo <- log(s0) - 1
  while (g(lo) < 0) lo <- lo - 1
  hi <- log(s0) + 1
  while (g(hi) > 0) hi <- hi + 1
  exp(stats::uniroot(g, c(lo, hi), tol = 1e-12)$root)
}

alpha0_fit <- function(cd, a) {
  n_d <- rowSums(cd)
  cd <- cd[n_d > 0, , drop = FALSE]
  n_d <- n_d[n_d > 0]
  for (it in 1:5000) {
    den <- sum(digamma(n_d + sum(a)) - digamma(sum(a)))
    num <- colSums(digamma(sweep(cd, 2, a, "+"))) - nrow(cd) * digamma(a)
    new <- pmax(1e-6, a * num / den)
    if (max(abs(new / a - 1)) < 1e-10) { a <- new; break }
    a <- new
  }
  sum(a)
}

