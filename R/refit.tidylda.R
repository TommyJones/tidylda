#' Update a Latent Dirichlet Allocation topic model
#' @description Update an LDA model using warpLDA's Metropolis-Hastings sampler.
#' @param object a fitted object of class \code{tidylda}.
#' @param new_data A document term matrix or term co-occurrence matrix of class dgCMatrix.
#' @param iterations Integer number of sampling iterations to run.
#' @param burnin Integer number of burnin iterations. If \code{burnin} is greater than -1,
#'        the resulting "beta" and "theta" matrices are an average over all iterations
#'        greater than \code{burnin}.
#' @param prior_weight Numeric, 0 or greater or \code{NA}. The weight of the 
#'        \code{beta} as a prior from the base model. See Details, below.
#' @param additional_k Integer number of topics to add, defaults to 0.
#' @param additional_eta_sum Numeric magnitude of prior for additional topics.
#'        Ignored if \code{additional_k} is 0. Defaults to 250.
#' @param optimize_alpha Deprecated. \code{TRUE} is mapped to
#'        \code{estimate_alpha = 1}. See \code{\link[tidylda]{tidylda}}.
#' @param calc_likelihood Non-negative whole number: how often to record the
#'        log likelihood. \code{0}, the default, turns it off. \code{TRUE}
#'        and \code{FALSE} still work and mean \code{10} and \code{0}. The
#'        deprecated \code{likelihood_every} still works, as in
#'        \code{\link[tidylda]{tidylda}}.
#' @param calc_r2 Logical. Do you want to calculate R-squared after the model is trained?
#'        Defaults to \code{FALSE}.
#' @param return_data Logical. Do you want \code{new_data} returned as part of the model object?
#' @param threads Number of parallel threads, defaults to 1. Results are
#'        identical at any thread count; see \code{\link[tidylda]{tidylda}}.
#' @param verbose Logical. Do you want to print a progress bar out to the console?
#'        Defaults to \code{TRUE}.
#' @param mh_steps Integer. Metropolis-Hastings proposals per token per pass.
#'        Defaults to 1. See \code{\link[tidylda]{tidylda}}.
#' @param estimate_alpha Non-negative whole number. \code{0}, the default,
#'        keeps \code{alpha} fixed. A positive value \code{t} re-estimates
#'        \code{alpha} for every topic, transferred and new, every \code{t}
#'        iterations. See Details, below, and \code{\link[tidylda]{tidylda}}.
#' @param estimate_eta Non-negative whole number. \code{0}, the default, keeps
#'        \code{eta} fixed. A positive value \code{t} re-estimates the
#'        magnitude of \code{eta} for the topics added by \code{additional_k}
#'        only. See Details, below.
#' @param ... Additional arguments, currently unused
#' @return Returns an S3 object of class c("tidylda").
#' @details
#'   \code{refit} allows you to (a) update the probabilities (i.e. weights) of
#'   a previously-fit model with new data or additional iterations and (b) optionally
#'   use \code{beta} of a previously-fit LDA topic model as the \code{eta} prior
#'   for the new model. This is tuned by setting \code{beta_as_prior = FALSE} or
#'   \code{beta_as_prior = TRUE} respectively.
#'   
#'   \code{prior_weight} tunes how strong the base model is represented in the prior.
#'   If \code{prior_weight = 1}, then the tokens from the base model's training data
#'   have the same relative weight as tokens in \code{new_data}. In other words,
#'   it is like just adding training data. If \code{prior_weight} is less than 1,
#'   then tokens in \code{new_data} are given more weight. If \code{prior_weight}
#'   is greater than 1, then the tokens from the base model's training data are
#'   given more weight.
#'
#'   If \code{prior_weight} is \code{NA}, then the new \code{eta} is equal to 
#'   \code{eta} from the old model, with new tokens folded in. 
#'   (For handling of new tokens, see below.) Effectively, this just controls
#'   how the sampler initializes (described below), but does not give prior
#'   weight to the base model.
#'
#'   Instead of initializing token-topic assignments in the manner for new
#'   models (see \code{\link[tidylda]{tidylda}}), the update initializes in 2
#'   steps:
#'
#'   First, topic-document probabilities (i.e. \code{theta}) are obtained by a
#'   call to \code{\link[tidylda]{predict.tidylda}} using \code{method = "dot"}
#'   for the documents in \code{new_data}. Next, both \code{beta} and \code{theta} are
#'   passed to an internal function, \code{\link[tidylda]{initialize_topic_counts}},
#'   which assigns topics to tokens in a manner approximately proportional to 
#'   the posteriors and executes a single sampling iteration.
#'
#'   \code{refit} handles the addition of new vocabulary by adding a flat prior
#'   over new tokens. Specifically, each entry in the new prior is equal to the
#'   10th percentile of \code{eta} from the old model. The resulting model will
#'   have the total vocabulary of the old model plus any new vocabulary tokens.
#'   In other words, after running \code{refit.tidylda} \code{ncol(beta) >= ncol(new_data)}
#'   where \code{beta} is from the new model and \code{new_data} is the additional data.
#'
#'   You can add additional topics by setting the \code{additional_k} parameter
#'   to an integer greater than zero. New entries to \code{alpha} have a flat
#'   prior equal to the median value of \code{alpha} in the old model. (Note that
#'   if \code{alpha} itself is a flat prior, i.e. scalar, then the new topics have
#'   the same value for their prior.) New entries to \code{eta} have a shape 
#'   from the average of all previous topics in \code{eta} and scaled by
#'   \code{additional_eta_sum}.
#'
#'   \strong{Estimating the priors.} \code{estimate_alpha} and
#'   \code{estimate_eta} work as in \code{\link[tidylda]{tidylda}}, with two
#'   rules specific to updating a model:
#'
#'   \code{estimate_alpha} re-estimates \code{alpha} for \emph{all} topics,
#'   transferred and new alike. A new corpus can have a different average topic
#'   distribution from the one the base model was fit on.
#'
#'   \code{estimate_eta} re-estimates only the topics added by
#'   \code{additional_k}: one multiplier on the new topics' \code{eta}, which
#'   starts with each new topic's total at \code{additional_eta_sum}. The transferred topics' \code{eta}
#'   is never changed, whatever \code{prior_weight} is, because its magnitude
#'   is what \code{prior_weight} sets; estimating it would override that
#'   choice. With \code{additional_k = 0} there is nothing to estimate, so
#'   \code{estimate_eta} has no effect and gives a warning.
#'
#'   As in \code{\link[tidylda]{tidylda}}, the estimates come from a single
#'   chain and carry its Monte Carlo noise.
#' @export
#' @examples
#' \donttest{
#' # load a document term matrix
#' data(nih_sample_dtm)
#'
#' d1 <- nih_sample_dtm[1:50, ]
#'
#' d2 <- nih_sample_dtm[51:100, ]
#'
#' # fit a model
#' m <- tidylda(d1,
#'   k = 10,
#'   iterations = 200, burnin = 175
#' )
#'
#' # update an existing model by adding documents using old model as prior
#' m2 <- refit(
#'   object = m,
#'   new_data = rbind(d1, d2),
#'   iterations = 200,
#'   burnin = 175,
#'   prior_weight = 1
#' )
#'
#' # use an old model to initialize new model and not use old model as prior
#' m3 <- refit(
#'   object = m,
#'   new_data = d2, # new documents only
#'   iterations = 200,
#'   burnin = 175,
#'   prior_weight = NA
#' )
#'
#' # add topics while updating a model by adding documents
#' m4 <- refit(
#'   object = m,
#'   new_data = rbind(d1, d2),
#'   additional_k = 3,
#'   iterations = 200,
#'   burnin = 175
#' )
#' }
refit.tidylda <- function(
    object, 
    new_data, 
    iterations = NULL, 
    burnin = -1,
    prior_weight = 1,
    additional_k = 0, 
    additional_eta_sum = 250,
    optimize_alpha = FALSE, 
    calc_likelihood = 0,
    calc_r2 = FALSE, 
    return_data = FALSE,
    threads = 1,
    verbose = TRUE,
    mh_steps = 1,
    estimate_alpha = 0,
    estimate_eta = 0,
    ...
) {
  
  # first, get the call for reproducibility
  mc <- match.call()

  
  ### Check inputs are of correct dimensionality ----

  # Checked first, before the DTM is converted or anything is initialized.
  validate_estimate_rate(estimate_alpha, "estimate_alpha")
  validate_estimate_rate(estimate_eta, "estimate_eta")

  # Either may be c(rate, delay) (experimental, D27). From here on the rates are
  # single numbers, as they are for everything downstream.
  alpha_delay <- split_estimate_rate(estimate_alpha)$delay
  estimate_alpha <- split_estimate_rate(estimate_alpha)$rate
  eta_delay <- split_estimate_rate(estimate_eta)$delay
  estimate_eta <- split_estimate_rate(estimate_eta)$rate

  estimate_alpha <- map_optimize_alpha(optimize_alpha, estimate_alpha)

  # likelihood_every is deprecated and no longer an argument; old code that
  # passes it arrives here in the dots.
  likelihood_rate <- resolve_likelihood_rate(
    calc_likelihood, list(...)[["likelihood_every"]]
  )

  # Only topics added by additional_k have their eta magnitude estimated (the
  # transferred topics' magnitude encodes prior_weight). With none added, the
  # argument does nothing, and silently doing nothing would mislead.
  if (estimate_eta > 0 && is.numeric(additional_k) && length(additional_k) >= 1 &&
      !is.na(additional_k[1]) && floor(additional_k[1]) < 1) {
    warning(
      "estimate_eta has no effect because additional_k = 0. refit() estimates ",
      "eta only for added topics; the transferred topics' eta is set by ",
      "prior_weight and is never re-estimated.",
      call. = FALSE
    )
    estimate_eta <- 0
  }

  # After the check above, so an eta that is off for that reason warns once.
  warn_estimate_rate(
    rates = list(estimate_alpha = estimate_alpha, estimate_eta = estimate_eta),
    delays = list(estimate_alpha = alpha_delay, estimate_eta = eta_delay),
    iterations = iterations,
    burnin = burnin
  )
  
  # iterations and burnin acceptable?
  if (burnin >= iterations) {
    stop("burnin must be less than iterations")
  }
  
  # Ensure dtm is of class dgCMatrix
  dtm <- convert_dtm(dtm = new_data)
  
  # Ensure dtm has column names
  if (is.null(colnames(dtm))) {
    stop("new_data must have names for tokens. Did you pass a matrix without colnames?")
  }
  
  # is prior weight formatted correctly?
  if (! (is.na(prior_weight) | is.numeric(prior_weight))) {
    stop("prior_weight must be numeric greater than 0 or NA.")
  }
  
  if (! is.na(prior_weight)) {
    if (prior_weight <= 0) {
      stop("prior_weight must be numeric greater than 0 or NA.")
    }
  }
  
  # is k formatted correctly?
  if (!is.numeric(additional_k)) {
    stop("additional_k must be an integer >= 0")
  } else if (length(additional_k) > 1) {
    warning("length(additional_k) > 1, only the first element will be used.")
    additional_k <- additional_k[1]
  } else if (additional_k < 0) {
    stop("additional_k must be an integer >= 0")
  }
  
  additional_k <- floor(additional_k) # in case somebody is cheeky and passes a decimal
  
  # iterations?
  if (is.null(iterations)) {
    stop("You must specify number of iterations")
  }
  
  # check on threads
  if (threads > 1)
    threads <- as.integer(max(floor(threads), 1)) # prevent any decimal inputs
  
  # No documents-per-thread warning and no threads <= nrow(dtm) bound, for the
  # reasons given at the same spot in tidylda(): both described the abandoned
  # batched Gibbs implementation. The warpLDA engine gives identical results at
  # any thread count (D12), and its word pass parallelizes over the vocabulary,
  # so a small batch of new documents is no reason to refuse threads.

  # are you being logical
  if (!is.logical(calc_r2)) {
    stop("calc_r2 must be logical")
  }
  
  
  if (!is.logical(return_data)) {
    stop("return_data must be logical")
  }
  
  ### Pull out objects used for update ----
  
  # get base model eta into a matrix for downstream formatting
  eta <- format_eta(
    eta = object$eta, 
    k = nrow(object$beta), 
    Nv = ncol(object$beta)
  )  
  
  
  # if necessary, re-scale so that new eta has the weight prescribed by prior-weight
  if (! is.na(prior_weight)) {
    # Cv is words-by-topics (D17), so the per-topic total is a column sum.
    # counts_cv() transposes a model saved by an earlier version.
    w_star <- Matrix::colSums(counts_cv(object)) +
      eta_row_sums(eta, nrow(object$beta), ncol(object$beta))
    
    eta$eta <- prior_weight * w_star * object$beta
    
    eta$eta_class <- "matrix" # always a matrix for refits using eta as prior
  }
  
  # Everything below manipulates eta as a matrix -- adding vocabulary, adding
  # topics -- so materialize a scalar prior here rather than at each site.
  eta$eta <- eta_matrix(eta, nrow(object$beta), ncol(object$beta))

  dimnames(eta$eta) <- dimnames(object$beta)
  
  # beta_initial and theta_initial
  beta_initial <- object$beta
  
  theta_initial <- predict.tidylda(
    object = object,
    new_data = dtm,
    method = "dot",
    no_common_tokens = "uniform",
    threads = threads
  )
  
  # pull out alpha
  alpha <- format_alpha(
    alpha = object$alpha,
    k = nrow(object$beta)
  )
  
  ### Vocabulary alignment and new topic (if any) alignment ----
  
  # align vocab in intelligent way for adding new vocab
  total_vocabulary <- union(colnames(dtm), colnames(beta_initial))
  
  add_to_dtm <- setdiff(total_vocabulary, colnames(dtm))
  
  add_to_model <- setdiff(total_vocabulary, colnames(beta_initial))
  
  # Sparse filler: the dense one used to be 5.4 GB on a 48,508-document corpus
  # with 15,000 model-only terms, for a block of zeros cbind() discards anyway.
  dtm <- pad_vocabulary(dtm, add_to_dtm)
  
  # The model side is padded with a CONSTANT rather than zeros --- a flat prior
  # over vocabulary the base model never saw --- so it is dense either way.
  # Built at its final value instead of as zeros that are then added to, which
  # halves the allocation. 0 + q is exactly q, so this is unchanged numerically.
  filled <- function(value, k, cols) {
    m <- matrix(value, nrow = k, ncol = length(cols))
    colnames(m) <- cols
    m
  }
  
  # uniform prior over new words
  eta$eta <- cbind(
    eta$eta,
    filled(stats::quantile(eta$eta, 0.1), nrow(eta$eta), add_to_model)
  )
  
  eta$eta <- eta$eta[, colnames(dtm)]
  
  beta_initial <- cbind(
    beta_initial,
    filled(stats::quantile(beta_initial, 0.1), nrow(beta_initial), add_to_model)
  )
  
  # Subset once. This used to compute beta_initial[, colnames(dtm)] twice, which
  # is two dense k by V temporaries where one will do.
  beta_initial <- beta_initial[, colnames(dtm)]
  
  beta_initial <- beta_initial / rowSums(beta_initial)
  
  
  # add topics to eta and beta_initial
  # prior for topics inherets from eta, specifically colMeans(eta)
  # basically means that new topics are an average of old topics. If you used
  # a scalar or vector for object$eta, then prior for new topics will be
  # identical to prior for old topics. If object$eta was a matrix where rows
  # were not identical (i.e. you seeded specific topics), then your new topics
  # will have a prior that is the average of all old topics.
  m_add <- matrix(0,
                  nrow = additional_k,
                  ncol = ncol(eta$eta)
  )
  
  m_add <- t(t(m_add) + colMeans(eta$eta))
  
  m_add <- m_add / rowSums(m_add) * additional_eta_sum
  
  eta$eta <- rbind(eta$eta, m_add) # add new topics to eta
  
  beta_initial <- rbind(beta_initial, m_add / rowSums(m_add)) # new topics to beta
  
  # add topics to alpha and theta_initial
  # prior for new topics is uniform, similar to eta, it's the median of alpha
  # adding new topics to theta_inital is a little more complicated. We take the
  # median of each row of theta_initial, add that to the new topics and then
  # reweight so each row still sums to 1.
  alpha$alpha <- c(alpha$alpha, rep(median(alpha$alpha), additional_k)) # uniform prior for new topics
  
  m_add <- apply(theta_initial, 1, function(x) {
    rep(median(x), additional_k)
  })
  
  # handle cases on what m_add could be
  if (is.matrix(m_add)) { # if we add more than one topic
    
    m_add <- t(m_add)
    
    colnames(m_add) <- (max(as.numeric(colnames(theta_initial))) + 1):
      (max(as.numeric(colnames(theta_initial))) + additional_k)
    
    theta_initial <- cbind(theta_initial, m_add)
    
    theta_initial <- theta_initial / rowSums(theta_initial)
  } else if (length(m_add) == 0) { # we add no topics and get nothing back
    
    # do nothing, actually
  } else { # we add only one topic and get a vector back
    
    theta_initial <- cbind(theta_initial, m_add)
    
    theta_initial <- theta_initial / rowSums(theta_initial)
  }
  
  
  # The class of eta decides how new_tidylda() reports it: "scalar" keeps one
  # number and "vector" keeps one row. Both are only true if adding vocabulary
  # and topics above left the matrix in that form. With prior_weight = NA the
  # class is the base model's, so a scalar or vector base plus additional_k
  # topics used to come back collapsed, losing the new topics' prior, which the
  # sampler had used and a later refit() would need.
  if (eta$eta_class != "matrix") {
    rows_same <- all(eta$eta == rep(eta$eta[1, ], each = nrow(eta$eta)))
    all_same <- rows_same && all(eta$eta == eta$eta[1, 1])
    if (!rows_same || (eta$eta_class == "scalar" && !all_same)) {
      eta$eta_class <- "matrix"
    }
  }

  ### get the priors the sampler initializes from ----
  counts <- initialize_topic_counts(
    dtm = dtm,
    k = nrow(beta_initial),
    alpha = alpha$alpha,
    eta = eta$eta,
    beta_initial = beta_initial,
    theta_initial = theta_initial,
    freeze_topics = FALSE, # false because this is an update
    threads = threads
  )
  
  ### run the C++ sampler ----
  lda <- fit_lda_warp(
    dtm_in = dtm,
    Cd_start = counts$Cd_start,
    alpha_in = alpha$alpha,
    eta_in = as.matrix(eta$eta), # 1 x 1 when scalar; the engine detects it (D20)
    iterations = iterations,
    burnin = burnin,
    calc_likelihood = likelihood_rate > 0,
    Beta_in = counts$beta_initial,
    freeze_topics = FALSE,
    likelihood_every = max(likelihood_rate, 1L),
    mh_steps = as.integer(mh_steps),
    threads = as.integer(threads),
    verbose = verbose,
    estimate_alpha = as.integer(estimate_alpha),
    estimate_eta = as.integer(estimate_eta),
    # transferred topics first, then the additional_k new ones (rbind above)
    eta_estimate_topics = c(
      rep(FALSE, nrow(beta_initial) - additional_k),
      rep(TRUE, additional_k)
    ),
    alpha_delay = as.integer(alpha_delay),
    eta_delay = as.integer(eta_delay)
  )
  
  ### Format output correctly ----
  result <- new_tidylda(
    lda = lda, 
    dtm = dtm, 
    burnin = burnin,
    is_prediction = FALSE,
    alpha = alpha, 
    eta = eta,
    estimate_alpha = estimate_alpha,
    estimate_delay = c(
      alpha = if (estimate_alpha > 0) as.integer(alpha_delay),
      eta = if (estimate_eta > 0) as.integer(eta_delay)
    ),
    calc_r2 = calc_r2,
    calc_likelihood = likelihood_rate > 0,
    call = mc, 
    threads = threads
  )
  
  ### return the result ----
  result
}
