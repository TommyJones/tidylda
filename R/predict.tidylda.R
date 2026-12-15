### Predict method for LDA objects
#' Get predictions from a Latent Dirichlet Allocation model
#' @description Obtains predictions of topics for new documents from a fitted LDA model
#' @param object a fitted object of class \code{tidylda}
#' @param new_data a DTM or TCM of class \code{dgCMatrix} or a numeric vector
#' @param type one of "prob", "class", or "distribution". Defaults to "prob".
#' @param method one of either "mh" or "dot". If "mh", the model's
#'        Metropolis-Hastings sampler is used
#'        and \code{iterations} must be specified.
#' @param iterations If \code{method = "mh"}, an integer number of sampling
#'        iterations to run. A future version may include automatic stopping criteria.
#' @param burnin If \code{method = "mh"}, an integer number of burnin iterations.
#'        If \code{burnin} is greater than -1, the entries of the resulting "theta" matrix
#'        are an average over all iterations greater than \code{burnin}.
#'        Behavior is the same as documented in \code{\link[tidylda]{tidylda}}.
#' @param no_common_tokens behavior when encountering documents that have no tokens
#'        in common with the model. Options are "\code{default}", "\code{zero}",
#'        or "\code{uniform}". See 'details', below for explanation of behavior. 
#' @param times Integer, number of samples to draw if \code{type = "distribution"}.
#'   Ignored if \code{type} is "class" or "prob". Defaults to 100.
#' @param threads Number of parallel threads, defaults to 1. Used when
#'   \code{method = "mh"} and capped at the number of documents in
#'   \code{new_data}. Results are identical at any thread count. Ignored when
#'   \code{method = "dot"}.
#' @param verbose Logical. Do you want to print a progress bar out to the console?
#'        Only active if \code{method = "mh"}. Defaults to \code{TRUE}.
#' @param mh_steps Integer. Metropolis-Hastings proposals per token per pass
#'        when \code{method = "mh"}. Defaults to 1.
#' @param ... Additional arguments, currently unused
#' @return \code{type} gives different outputs depending on whether the user selects
#'   "prob", "class", or "distribution". If "prob", the default, returns a
#'   a "theta" matrix with one row per document and one column per topic. If
#'   "class", returns a vector with the topic index of the most likely topic in
#'   each document. If "distribution", returns a tibble with one row per
#'   parameter per sample. Number of samples is set by the \code{times} argument.
#' @details
#'   If \code{predict.tidylda} encounters documents that have no tokens in common
#'   with the model in \code{object} it will engage in one of three behaviors based
#'   on the setting of \code{no_common_tokens}.
#'   
#'   \code{default} (the default) sets all topics to 0 for offending documents. This 
#'   enables continued computations downstream in a way that \code{NA} would not.
#'   However, if \code{no_common_tokens == "default"}, then \code{predict.tidylda}
#'   will emit a warning for every such document it encounters.
#'   
#'   \code{zero} has the same behavior as \code{default} but it emits a message
#'   instead of a warning.
#'   
#'   \code{uniform} sets all topics to 1/k for every topic for offending documents.
#'   it does not emit a warning or message.
#' @examples
#' \donttest{
#' # load some data
#' data(nih_sample_dtm)
#'
#' # fit a model
#' set.seed(12345)
#'
#' m <- tidylda(
#'   data = nih_sample_dtm[1:20, ], k = 5,
#'   iterations = 200, burnin = 175
#' )
#'
#' str(m)
#'
#' # predict on held-out documents using Metropolis-Hastings "fold in"
#' p1 <- predict(m, nih_sample_dtm[21:100, ],
#'   method = "mh",
#'   iterations = 200, burnin = 175
#' )
#'
#' # predict on held-out documents using the dot product
#' p2 <- predict(m, nih_sample_dtm[21:100, ], method = "dot")
#'
#' # compare the methods
#' barplot(rbind(p1[1, ], p2[1, ]), beside = TRUE, col = c("red", "blue"))
#' 
#' # predict classes on held out documents
#' p3 <- predict(m, nih_sample_dtm[21:100, ],
#'   method = "mh",
#'   type = "class",
#'   iterations = 100, burnin = 75
#' )
#' 
#' # predict distribution on held out documents
#' p4 <- predict(m, nih_sample_dtm[21:100, ],
#'   method = "mh",
#'   type = "distribution",
#'   iterations = 100, burnin = 75,
#'   times = 10
#' )
#' }
#' @export
predict.tidylda <- function(
  object, 
  new_data, 
  type = c("prob", "class", "distribution"),
  method = c("mh", "dot", "gibbs"),
  iterations = NULL, 
  burnin = -1, 
  no_common_tokens = c("default", "zero", "uniform"),
  times = 100,
  threads = 1,
  verbose = TRUE,
  mh_steps = 1,
  ...
){
  
  ### Check inputs ----
  if (! type[1] %in% c("prob", "class", "distribution")) {
    stop("type must be one of 'prob', 'class', or 'distribution'. I see type = ", type[1])
  }
  
  if (type[1] == "distribution") {
    if (is.na(times[1]) | is.infinite(times[1])) {
      stop("times must be a number 1 or greater. I see times = ", times)
    }
    
    if (! is.numeric(times[1])) {
      stop("times must be a number 1 or greater. I see times = ", times)
    }
    
    if (times[1] < 1) {
      stop("times must be a number 1 or greater. I see times = ", times)
    }
    
    times <- round(times[1])
  }
  
  method <- match.arg(method)

  # The sampler stopped being collapsed Gibbs in 0.1.0; it is now warpLDA's
  # Metropolis-Hastings scheme. "gibbs" is kept working because it is public
  # API, but it names something that no longer exists. Warned once per session
  # rather than per call, so a loop of predictions does not produce a wall of
  # identical warnings.
  if (method == "gibbs") {
    rlang::warn(
      paste0(
        'predict(method = "gibbs") is deprecated; use method = "mh".\n',
        "  The sampler is warpLDA's Metropolis-Hastings scheme as of 0.1.0, not\n",
        "  collapsed Gibbs. The behavior is unchanged -- only the name is."
      ),
      .frequency = "once",
      .frequency_id = "tidylda_predict_method_gibbs"
    )
    method <- "mh"
  }

  if (method == "mh") {
    if (is.null(iterations)) {
      stop("when using method 'gibbs' iterations must be specified.")
    }

    if (burnin >= iterations) {
      stop("burnin must be less than iterations")
    }
  }

  # handle dtm
  new_data <- convert_dtm(dtm = new_data)

  # match.arg() above already rejected anything unrecognized, and normalized
  # "gibbs" to "mh". This check was doing that job before match.arg was used.

  dtm_new_data <- new_data

  if (sum(no_common_tokens %in% c("default", "zero", "uniform")) <= 0) {
    stop(
      "no_common_tokens must be one of 'default', 'zero', or 'uniform'."
    )
  }
  
  # check threads against nrow(dtm_new_data)
  # only matters if method = "mh"
  if (threads > 1)
    threads <- as.integer(max(floor(threads), 1)) # prevent any decimal inputs
  
  if (method == "mh" & threads > nrow(dtm_new_data)) {
    message("User-supplied 'threads' argument greater than number of documents.\n",
            "Setting threads equal to number of documents.")
    threads <- as.integer(nrow(dtm_new_data))
  }
  
  ### Align vocabulary ----
  # this is fancy because of how we do indexing in the sampler
  vocab_original <- colnames(object$beta) # tokens in training set

  vocab_intersect <- intersect(vocab_original, colnames(dtm_new_data))

  vocab_add <- setdiff(vocab_original, vocab_intersect)

  dtm_new_data <- pad_vocabulary(dtm_new_data, vocab_add)

  if (nrow(dtm_new_data) == 1) {
    dtm_new_data <- Matrix::Matrix(dtm_new_data[, vocab_original], nrow = 1, sparse = TRUE)

    colnames(dtm_new_data) <- vocab_original

    rownames(dtm_new_data) <- 1
  } else {
    dtm_new_data <- dtm_new_data[, vocab_original]
  }

  ### Get predictions ----

  if (method == "dot") { # dot product method

    # Already subset to vocab_original above.
    result <- dtm_new_data

    # NORMALIZE WITHOUT DIVIDING BY ZERO. A document sharing no vocabulary with
    # the model has a row sum of 0. `result / Matrix::rowSums(result)` turned
    # that row into 0/0 = NaN in every structural zero, and Matrix answers a
    # sparse matrix holding NaNs by coercing the WHOLE matrix to dense --- D by
    # V, copied several times. refit() calls this on every update, and in a
    # chain of refits V only grows: on the SBIR corpus the 2019 update peaked
    # at 37 GB from a 4.4 GB dense copy, where this form peaks under 2 GB.
    #
    # Dividing the stored nonzeros by their row sum is the same arithmetic as
    # before, so results are bit-identical. Empty rows stay all-zero here and
    # are flagged through `rs` below, where they used to be found as NaN.
    rs <- Matrix::rowSums(result)
    rs[rs == 0] <- NA

    if (nrow(dtm_new_data) == 1) {
      result <- result / rs
    } else {
      result <- methods::as(result, "CsparseMatrix")
      result@x <- result@x / rs[result@i + 1L]
    }

    result <- result %*% t(object$lambda[, vocab_original])
    result <- as.matrix(result)

    repl <- is.na(result)
    repl[is.na(rs), ] <- TRUE # empty documents: zeros now, not NaN

    bad_docs <- which(rowSums(repl) > 0)
    
    rownames(result) <- rownames(dtm_new_data)
    colnames(result) <- rownames(object$beta)
    
    # how do you want to handle empty documents?
    if (no_common_tokens[1] %in% c("default", "zero")) {
      if (length(bad_docs) > 0) {
        result[repl] <- 0
        if (no_common_tokens[1] == "default") {
          for (bad in bad_docs) {
            warning(
              "Document ", bad, " has no tokens in common with the model. ",
              "Setting predictions to 0 for all topics. To change this behavior ",
              "or silence this warning, change the value of 'no_common_tokens' in ",
              "the call to predict.tidylda."
            )
          }
        } else {
          for (bad in bad_docs) {
            message(
              "Document ", bad, " has no tokens in common with the model. ",
              "Setting predictions to 0 for all topics."
            )
          }
        } 
      } 
    } else { # means no_common_tokens == "uniform"
      result[bad_docs, ] <- 1 / ncol(object$theta)
    }
  } else { # "mh" method
    # format inputs

    # get initial distribution with recursive call to "dot" method
    theta_initial <- predict.tidylda(
      object = object, 
      new_data = new_data, 
      method = "dot", 
      no_common_tokens = "uniform"
    )

    # NO eta HERE, DELIBERATELY. Prediction holds topics fixed, and nothing in
    # this path reads the prior: initialize_topic_counts() is handed both
    # beta_initial and theta_initial, so every branch that would touch eta is
    # skipped, and the engine builds an empty Eta when freeze_topics is set
    # (warp_lda.cpp:281) without looking at eta_in at all.
    #
    # format_eta() used to be called here regardless. For a vector prior it
    # expands to a dense k by Nv matrix --- 8 GB at k = 1000, Nv = 1e6 --- to
    # produce a value that is then discarded.
    alpha <- format_alpha(object$alpha, k = nrow(object$beta))

    # get initial counts
    counts <- initialize_topic_counts(
      dtm = dtm_new_data,
      k = nrow(object$beta),
      alpha = alpha$alpha,
      eta = NULL, # unused: beta_initial and theta_initial are both supplied
      beta_initial = object$beta,
      theta_initial = theta_initial,
      freeze_topics = TRUE,
      threads = threads,
    )

    # pass inputs to C++ function for prediciton
    lda <- fit_lda_warp(
      dtm_in = dtm_new_data,
      Cd_start = counts$Cd_start,
      alpha_in = alpha$alpha,
      # Placeholder. freeze_topics is checked before the 1x1 scalar test, so
      # the engine discards this without inspecting it (warp_lda.cpp:280-283).
      eta_in = matrix(0, 1, 1),
      iterations = iterations,
      burnin = burnin,
      calc_likelihood = FALSE,
      Beta_in = counts$beta_initial,
      freeze_topics = TRUE,
      mh_steps = as.integer(mh_steps),
      threads = as.integer(threads),
      verbose = verbose
    )
    

    # format posterior prediction
    result <- new_tidylda(
      lda = lda, 
      dtm = dtm_new_data,
      burnin = burnin,
      is_prediction = TRUE,
      threads = threads
    )
  }

  # If type is "class" or "distribution", format further
  if (type[1] == "class") {
    
    # max.col() rather than apply(., 1, which.max), which copies the whole
    # D by k matrix before iterating. ties.method = "first" matches which.max().
    #
    # apply() carried the rownames through and max.col() does not, so they are
    # restored explicitly: the document labels are how a caller tells which
    # prediction belongs to which document.
    doc_names <- rownames(result)
    
    result <- max.col(result, ties.method = "first")
    
    names(result) <- doc_names
    
  } else if (type[1] == "distribution") {
    
    dir_par <- result * (Matrix::rowSums(dtm_new_data) + sum(object$alpha))
    
    dir_par <- t(dir_par)
    
    result <- generate_sample(
      dir_par = dir_par,
      matrix = "theta",
      times = times
    )
    
  }
  
  # return result
  result
}
