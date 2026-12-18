# helper-simulate-lda.R --- simulate a corpus from the LDA generative model
#
# Used by test-hyperparameter-estimation.R (recovery of alpha and of eta's
# magnitude) and sourced by warp-planning/benchmarks/minka-recovery.R, which
# runs the same simulation over many seeds.

# A power-law shape over v words, rows permuted per topic so that topics put
# their mass on different words and are identifiable. Rows sum to 1.
power_law_shape <- function(k, v, exponent = 1.1) {
  base <- seq_len(v)^(-exponent)
  base <- base / sum(base)
  t(vapply(seq_len(k), function(i) base[sample.int(v)], numeric(v)))
}

rdirichlet_row <- function(a) {
  g <- stats::rgamma(length(a), shape = a)
  # A draw can underflow to all zeros when every entry of a is tiny; put the
  # mass on one coordinate drawn proportional to a, the limiting distribution.
  if (sum(g) == 0) {
    g[sample.int(length(a), 1, prob = a)] <- 1
  }
  g / sum(g)
}

# shape: k x v matrix of row-normalized shapes (or NULL for a flat shape).
# eta_magnitude: s, so that topic k's prior is s * shape[k, ].
simulate_lda_corpus <- function(d, v, alpha, eta_magnitude, shape = NULL,
                                mean_length = 150) {
  k <- length(alpha)
  if (is.null(shape)) shape <- matrix(1 / v, nrow = k, ncol = v)

  phi <- t(apply(shape * eta_magnitude, 1, rdirichlet_row))
  theta <- t(replicate(d, rdirichlet_row(alpha)))
  doc_len <- pmax(1, stats::rpois(d, mean_length))

  # Draw each document's topic counts, then each topic's words. Same
  # distribution as drawing token by token, and it keeps the TRUE count
  # matrices, so an estimator can be checked on the real assignments as well
  # as on the sampler's.
  Cd <- matrix(0, d, k)
  Cv <- matrix(0, v, k)
  counts <- matrix(0, d, v)
  for (i in seq_len(d)) {
    n_dk <- as.numeric(stats::rmultinom(1, doc_len[i], theta[i, ]))
    Cd[i, ] <- n_dk
    for (j in which(n_dk > 0)) {
      w <- as.numeric(stats::rmultinom(1, n_dk[j], phi[j, ]))
      Cv[, j] <- Cv[, j] + w
      counts[i, ] <- counts[i, ] + w
    }
  }

  dtm <- Matrix::Matrix(counts, sparse = TRUE)
  rownames(dtm) <- paste0("d", seq_len(d))
  colnames(dtm) <- paste0("w", seq_len(v))

  # Drop words no document used: tidylda would never see them either.
  keep <- Matrix::colSums(dtm) > 0

  list(dtm = dtm[, keep], phi = phi[, keep, drop = FALSE],
       Cd = Cd, Cv = Cv[keep, , drop = FALSE],
       shape = shape[, keep, drop = FALSE], theta = theta, alpha = alpha,
       eta_magnitude = eta_magnitude, keep = keep)
}

# Match fitted topics to true ones, greedily by correlation of beta with phi.
# Returns, for each true topic, the index of its fitted topic.
match_topics <- function(beta, phi) {
  r <- stats::cor(t(phi), t(beta))
  k <- nrow(phi)
  out <- integer(k)
  for (step in seq_len(k)) {
    idx <- which(r == max(r, na.rm = TRUE), arr.ind = TRUE)[1, ]
    out[idx[1]] <- idx[2]
    r[idx[1], ] <- -Inf
    r[, idx[2]] <- -Inf
  }
  out
}


# ---- Independent R reference for Minka's fixed point -------------------------
#
# Written from the formulas with base::digamma, in the direct form: no
# histograms, no reciprocal sums. It shares nothing with warp_hyper.h, so the
# two agreeing checks the C++ tricks, not just the algebra.

minka_alpha_reference <- function(Cd, alpha, floor_value = 1e-6,
                                  tol = 1e-6, max_iter = 20) {
  n_d <- rowSums(Cd)
  Cd <- Cd[n_d > 0, , drop = FALSE]
  n_d <- n_d[n_d > 0]
  for (it in seq_len(max_iter)) {
    a0 <- sum(alpha)
    denom <- sum(digamma(n_d + a0) - digamma(a0))
    num <- colSums(digamma(sweep(Cd, 2, alpha, "+")) -
                     matrix(digamma(alpha), nrow(Cd), length(alpha), byrow = TRUE))
    new <- pmax(floor_value, alpha * num / denom)
    rel <- max(abs(new - alpha) / alpha)
    alpha <- new
    if (rel < tol) break
  }
  alpha
}

# Cv is V x K counts; shape is K x V (rows sum to 1); estimate is a logical
# K-vector. Returns the pooled magnitude s.
#
# The engine solves g(s) = A(s) - B(s) = 0 by safeguarded Newton. This reference
# solves it differently on purpose: method = "root" brackets the root of g in
# log s and calls uniroot(); method = "fixed" runs Minka's fixed point
# s <- s A / B, to show it reaches the same root.
minka_eta_g <- function(Cv, shape, s, estimate = rep(TRUE, ncol(Cv)),
                        rho = rep(1, ncol(Cv))) {
  # Topic k's prior is s * rho_k * shape[k, ]: one multiplier across topics
  # that keep their relative totals rho_k (all ones: the plain pooled update).
  n_k <- colSums(Cv)
  a_sum <- 0
  for (k in which(estimate)) {
    nz <- which(Cv[, k] > 0 & shape[k, ] > 0)
    w <- rho[k] * shape[k, nz]
    a <- s * w
    a_sum <- a_sum + sum(w * (digamma(Cv[nz, k] + a) - digamma(a)))
  }
  r <- rho[estimate]
  b_sum <- sum(r * (digamma(n_k[estimate] + s * r) - digamma(s * r)))
  c(A = a_sum, B = b_sum)
}

minka_eta_reference <- function(Cv, shape, s, estimate = rep(TRUE, ncol(Cv)),
                                method = c("root", "fixed"),
                                tol = 1e-6, max_iter = 20,
                                rho = rep(1, ncol(Cv))) {
  method <- match.arg(method)
  if (method == "fixed") {
    for (it in seq_len(max_iter)) {
      ab <- minka_eta_g(Cv, shape, s, estimate, rho)
      new <- s * ab[["A"]] / ab[["B"]]
      rel <- abs(new - s) / s
      s <- new
      if (rel < tol) break
    }
    return(s)
  }
  g <- function(u) {
    ab <- minka_eta_g(Cv, shape, exp(u), estimate, rho)
    ab[["A"]] - ab[["B"]]
  }
  lo <- log(s) - 1
  while (g(lo) < 0) lo <- lo - 1
  hi <- log(s) + 1
  while (g(hi) > 0) hi <- hi + 1
  exp(stats::uniroot(g, c(lo, hi), tol = 1e-13)$root)
}
