context("tests of predict method for tidylda")

dtm <- nih_sample_dtm

d1 <- dtm[1:50, ]

d2 <- dtm[51:100, ]

# make sure we have different vocabulary for each data set
d1 <- d1[, Matrix::colSums(d1) > 0]

d2 <- d2[, Matrix::colSums(d2) > 0]

lda <- tidylda(
  data = d1,
  k = 4,
  iterations = 20, burnin = 10,
  alpha = 0.1, eta = 0.05,
  optimize_alpha = TRUE,
  calc_likelihood = TRUE,
  calc_r2 = TRUE,
  return_data = FALSE,
  verbose = FALSE
)

### Tests for predictions ----

test_that("can make predictions without error", {
  # one row gibbs with burnin
  p <- predict(
    object = lda, 
    new_data = d2[1, ], 
    method = "mh", 
    iterations = 20, 
    burnin = 10,
    verbose = FALSE
  )
  
  expect_equal(nrow(p), 1)
  
  expect_equal(ncol(p), ncol(lda$theta))
  
  expect_setequal(colnames(p), colnames(lda$theta))
  
  # multi-row gibbs with burnin
  p <- predict(
    object = lda, 
    new_data = d2, 
    method = "mh", 
    iterations = 20, 
    burnin = 10,
    verbose = FALSE
  )
  
  expect_equal(nrow(p), nrow(d2))
  
  expect_equal(ncol(p), ncol(lda$theta))
  
  expect_setequal(colnames(p), colnames(lda$theta))
  
  # single row dot method
  p <- predict(object = lda, new_data = d2[1, ], method = "dot")
  
  expect_equal(nrow(p), 1)
  
  expect_equal(ncol(p), ncol(lda$theta))
  
  expect_setequal(colnames(p), colnames(lda$theta))
  
  # multi-row dot method
  p <- predict(object = lda, new_data = d2, method = "dot")
  
  expect_equal(nrow(p), nrow(d2))
  
  expect_equal(ncol(p), ncol(lda$theta))
  
  expect_setequal(colnames(p), colnames(lda$theta))
  
  # multi row parallel 
  # (no longer parallel, but checks that threads arg doesn't cause an error)
  p <- predict(
    object = lda, 
    new_data = d2, 
    method = "mh", 
    iterations = 20, 
    burnin = 10,
    threads = 2,
    verbose = FALSE
  )  
  
  expect_true(inherits(p, "matrix"))
  
  # single row class with dot
  p <- predict(
    object = lda,
    new_data = d2[1, ],
    type = "class",
    method = "dot"
  )
  
  expect_equal(length(p), 1)
  
  expect_true(inherits(p, "integer"))
  
  # multi row class with dot
  p <- predict(
    object = lda,
    new_data = d2,
    type = "class",
    method = "dot"
  )
  
  expect_equal(length(p), nrow(d2))
  
  expect_true(inherits(p, "integer"))
  
  # single row distribution with gibbs
  p <- predict(
    object = lda, 
    new_data = d2[1, ],
    type = "distribution",
    method = "mh", 
    iterations = 20, 
    burnin = 10,
    times = 10,
    threads = 1,
    verbose = FALSE
  )  
  
  expect_true(inherits(p, "tbl"))
  
  # multi row distribution with dot
  p <- predict(
    object = lda,
    new_data = d2,
    type = "distribution",
    method = "dot",
    times = 10
  )
  expect_true(inherits(p, "tbl"))
  
})



test_that("malformed args in predict throw errors", {
  
  # threads > nrow(dtm). One document, so this exceeds it at 2 threads: CRAN
  # allows checks at most 2 cores, and predict() would otherwise run with as
  # many threads as there are documents.
  expect_message(
    predict(
      object = lda, 
      new_data = d2[1, , drop = FALSE], 
      method = "mh", 
      iterations = 20, 
      burnin = 10,
      threads = 2,
      verbose = FALSE
    ), label = "threads > nrow(dtm)"
  )
  # no iterations specified
  expect_error(
    predict(object = lda, new_data = d2, method = "mh")
  )
  
  # burnin >= iterations
  expect_error(
    predict(object = lda, new_data = d2, method = "mh", iterations = 5, burnin = 6)
  )
  
  # incorrect method
  expect_error(
    predict(object = lda, new_data = d2, method = "oops")
  )
  
  # no overlap in vocabulary throws warning on "dot" by default
  nd <- numeric(10)
  
  names(nd) <- seq_along(nd) # numbers means no vocab overlap
  
  expect_warning(
    predict(object = lda, new_data = nd, method = "dot")
  )
  # no overlap in vocabulary doesn't throw warning on "dot" if specified
  expect_message(
    predict(object = lda, new_data = nd, method = "dot", no_common_tokens = "zero")
  )
  
  # no overlap in vocabulary sets every topic to 1/k and no message or warning
  p <- predict(object = lda, new_data = nd, method = "dot", no_common_tokens = "uniform")
  
  expect_equal(mean(p), 1 / nrow(lda$beta))
  
  # no_common_tokens has illegal value
  expect_error(
    predict(object = lda, new_data = nd, method = "dot", no_common_tokens = "WRONG!")
  )
  
  # type misspecified
  expect_error(
    predict(object = lda, new_data = d2, type = "blah", method = "dot")
  )
  
  # times misspecified while type = "distribution"
  expect_error(
    predict(
      object = lda, 
      new_data = d2, 
      type = "distribution", 
      method = "dot",
      times = NA
    )
  )
  
  expect_error(
    predict(
      object = lda, 
      new_data = d2, 
      type = "distribution", 
      method = "dot",
      times = "yeet"
    )
  )
  
  expect_error(
    predict(
      object = lda, 
      new_data = d2, 
      type = "distribution", 
      method = "dot",
      times = 0
    )
  )
  
})



test_that('method = "gibbs" still works but is deprecated', {
  # The sampler stopped being collapsed Gibbs in 0.1.0. The string is public API
  # so it keeps working, but it names something that no longer exists. Warned
  # once per session, so this test asserts the mapping rather than the warning --
  # which may already have fired elsewhere in the run.
  p_old <- predict(lda, d2[1:3, ], method = "gibbs", iterations = 20, burnin = 5,
                   verbose = FALSE)
  p_new <- predict(lda, d2[1:3, ], method = "mh", iterations = 20, burnin = 5,
                   verbose = FALSE)

  expect_equal(dim(p_old), dim(p_new))
  expect_equal(unname(rowSums(p_old)), rep(1, 3))

  # And "mh" is the default, so ordinary callers never trip the deprecation.
  expect_equal(formals(tidylda:::predict.tidylda)$method[[2]], "mh")
})

### Documents sharing no vocabulary with the model ----

# Rows 3 and 7 keep only terms the model has never seen. Everything else is an
# ordinary slice of d2.
no_overlap_dtm <- function() {
  nd <- d2[1:20, ]
  nd[c(3, 7), ] <- 0
  novel <- Matrix::Matrix(
    0, nrow(nd), 2, sparse = TRUE,
    dimnames = list(NULL, c("zz_novel_term_1", "zz_novel_term_2"))
  )
  novel[c(3, 7), 1] <- 2
  novel[7, 2] <- 3
  Matrix::drop0(cbind(nd, novel))
}

test_that('method = "dot" handles documents with no model vocabulary', {
  nd <- no_overlap_dtm()
  empty <- c(3, 7)
  k <- nrow(lda$beta)

  # The non-empty rows match a dense reference computed by hand.
  vocab <- colnames(lda$beta)
  x <- as.matrix(nd[, intersect(vocab, colnames(nd))])
  x <- x[, vocab[vocab %in% colnames(x)], drop = FALSE]
  ref <- (x / rowSums(x)) %*% t(lda$lambda[, colnames(x)])

  p_uniform <- predict(lda, nd, method = "dot", no_common_tokens = "uniform")
  p_zero <- suppressMessages(
    predict(lda, nd, method = "dot", no_common_tokens = "zero")
  )

  expect_true(is.matrix(p_uniform))
  expect_equal(dim(p_uniform), c(nrow(nd), k))
  expect_equal(unname(p_uniform[-empty, ]), unname(ref[-empty, ]))

  expect_false(anyNA(p_uniform))
  expect_equal(unname(p_uniform[empty, ]), matrix(1 / k, length(empty), k))
  expect_equal(unname(p_zero[empty, ]), matrix(0, length(empty), k))
  expect_equal(p_zero[-empty, ], p_uniform[-empty, ])

  # "default" still warns once per empty document.
  n_warn <- 0
  p_default <- withCallingHandlers(
    predict(lda, nd, method = "dot"),
    warning = function(w) {
      n_warn <<- n_warn + 1
      invokeRestart("muffleWarning")
    }
  )
  expect_equal(n_warn, length(empty))
  expect_equal(p_default, p_zero)
})

test_that('method = "dot" does not densify the document term matrix', {
  # Regression test. Normalizing by row sums used to divide an empty document
  # by zero, and Matrix answers a sparse matrix holding NaN by coercing all of
  # it to a dense D x V matrix. refit() calls this every update, and a chain of
  # refits grows V, so this exhausted memory on a 7,000-document corpus. The
  # output was correct either way, so only the allocations show the defect:
  # nothing here should be anywhere near the size of a dense D x V matrix.
  skip_if_not(capabilities("profmem"), "R built without memory profiling")

  nd <- no_overlap_dtm()
  dense_bytes <- 8 * nrow(nd) * ncol(lda$beta)

  # A K x V allocation is legitimate (lambda is transposed), so the corpus must
  # have clearly more documents than topics for the threshold to discriminate.
  expect_gt(nrow(nd), 3 * nrow(lda$beta))

  log <- tempfile()
  on.exit(unlink(log), add = TRUE)

  utils::Rprofmem(log, threshold = 0.9 * dense_bytes)
  p <- predict(lda, nd, method = "dot", no_common_tokens = "uniform")
  utils::Rprofmem(NULL)

  big <- grep("^[0-9]+ ?:", readLines(log), value = TRUE)
  expect_length(big, 0)
})
