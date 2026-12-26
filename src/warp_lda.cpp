// warp_lda.cpp --- warpLDA sampler, single-threaded, scalar prior (Phase 2)
//
// Replaces fit_lda_c()'s O(N*K) collapsed Gibbs sweep with warpLDA's
// O(V*K + N) alternating Metropolis-Hastings scheme. See
// warp-planning/warplda-design-notes.md sections 2-4 for the derivation and
// warp-planning/warplda-roadmap.md section 6 for the phase plan.
//
// THE TWO PASSES, AND WHICH PROPOSAL EACH ONE HANDLES. Every token carries its
// current topic (old_z) plus one or more pending proposals. A pass DRAWS
// proposals of its own type and RESOLVES the ones the other pass left:
//
//   doc pass   working set C_doc[d]  | resolves WORD-proposals via pi_w
//                                    | draws    DOC-proposals  from q_d
//   word pass  working set C_word[w] | resolves DOC-proposals  via pi_d
//                                    | draws    WORD-proposals from q_w
//
// The cancellations that make this cheap (D26; issue #85). For a token at
// topic k proposing k', with the token ITSELF EXCLUDED from every count:
//
//   pi_w = (C_doc[d][k'] + alpha[k']) / (C_doc[d][k] - 1 + alpha[k])
//          * (C_k - 1 + eta_bar) / (C_k' + eta_bar)
//
//        -- evaluated in the DOC pass, and NO v-indexed quantity survives. This
//           is what keeps the doc pass cache-resident, and it is a constraint to
//           preserve rather than a coincidence: it holds because q_w matches the
//           word factor of p exactly. Replacing q_w with a cheaper approximation
//           that ignores eta would resurrect eta_{kv} inside pi_w, where v varies
//           token to token, and defeat the whole design.
//
//   pi_d = (C_word[w][k'] + eta) / (C_word[w][k] - 1 + eta)
//          * (C_k - 1 + eta_bar) / (C_k' + eta_bar)
//
//        -- evaluated in the WORD pass, where C_word[w] and (from Phase 3) the
//           eta column for w are both already in cache.
//
// THE "-1" IS NOT OPTIONAL. The warpLDA paper's Eq. (7) uses counts that
// include the token; that is MCEM for a MAP estimate under priors alpha+1 and
// eta+1, not a sampler for the collapsed posterior. thu-ml's own code
// subtracts the token, as here. Without it alpha_0 is underestimated, badly
// for short documents.
//
// THE PROPOSALS ARE POLYA URNS, NOT IID DRAWS. "q_w matches the word factor
// exactly" is only true for a proposal drawn from a word-local auxiliary
// psi_w ~ Dir(C_word[w] + eta[.][w]) that is then held fixed until the doc pass
// resolves it. Integrating psi_w out, the proposals for word w's tokens are
// the Polya-urn (Dirichlet-multinomial) sequence over C_word[w] + eta: each
// draw comes from the base with probability A / (A + j), otherwise it copies
// one of the j earlier draws. The doc proposals are the same over
// C_doc[d] + alpha, with theta_d as the auxiliary. IID draws from the counts
// (what the paper and text2vec do) match no valid auxiliary, and leave the
// chain targeting the wrong distribution -- eta's magnitude came out ~10% high.
// Proof: warp-planning/warplda-design-notes.md, "Exactness".
//
// C_k is the one remaining approximation: each pass reads the snapshot taken
// before it (D12), as AD-LDA does. With mh_steps > 1 the snapshot still counts
// the token at its ORIGINAL topic, so the "-1" on C_k follows that topic, not
// the current one.
//
// THE TWO PRIOR SUMS ARE OVER DIFFERENT INDICES. alpha_bar is a sum over topics,
// sum_k alpha_k. eta_bar is a K-vector summed over the VOCABULARY,
// eta_bar[k] = sum_v eta_{kv}. They are easy to conflate and the second is
// load-bearing: eta_bar appears only as an addition to C_k, so getting it wrong
// leaves a perfectly well-behaved MCMC chain that converges to a different
// posterior.
//
// FROZEN TOPICS (prediction). With beta held fixed the target becomes
// p(k) ~ beta_hat[k][v] * (C^d_dk + alpha_k), and both acceptance ratios get
// simpler rather than harder:
//
//   pi_w = (C^d_dk' + alpha_k') / (C^d_dk - 1 + alpha_k)  -- doc pass
//   pi_d = beta_hat[k'][v] / beta_hat[k][v]               -- word pass
//
// The word proposals are then exact iid draws from the fixed beta_hat (no urn:
// beta_hat itself plays psi's part), but the doc proposals are still the urn.
//
// No C_k, no eta_bar, no C^v: those terms exist in training only because beta is
// being re-estimated. And because q_w ~ beta_hat[.][v] is fixed for the whole
// run, its alias tables are built once instead of per word per iteration, which
// is where the prediction path's speed actually comes from. All of this is
// selected by a runtime flag rather than a separate kernel -- measured at R's
// -O2 the branch is free (the loop is divides and scattered loads, and a
// loop-invariant branch predicts perfectly against that), and one kernel keeps
// the MH bookkeeping in a single copy that cannot drift out of sync.

#include <RcppArmadillo.h>
#include <progress.hpp>
#include <RcppThread.h>
#include <algorithm>
#include <memory>
#include <vector>
#include <cmath>

#include "warp_rng.h"
#include "warp_alias.h"
#include "warp_corpus.h"
#include "warp_eta.h"
#include "warp_init_sample.h"
#include "warp_hyper.h"
#include "matrix_conversions.h"

using namespace Rcpp;
using namespace warp;

namespace {

// Draw a 64-bit master seed from R's stream, on the main thread, so that
// set.seed() governs the entire run (D12). Every per-work-item stream is
// derived from this value and never touches R's RNG again.
uint64_t draw_master_seed() {
  const uint64_t hi = static_cast<uint64_t>(R::unif_rand() * 4294967296.0);
  const uint64_t lo = static_cast<uint64_t>(R::unif_rand() * 4294967296.0);
  return (hi << 32) ^ lo;
}

}  // namespace


//' Fit an LDA model with the warpLDA sampler
//' @keywords internal
//' @description Metropolis-Hastings replacement for \code{fit_lda_c}. Phase 2:
//'   single-threaded, scalar \code{eta} only.
//' @param dtm_in arma::sp_mat document term matrix, documents by words
//' @param Cd_start IntegerMatrix, documents by topics. Initial document-topic
//'   counts, \code{theta_initial * rowSums(dtm)} from the R side
//' @param alpha_in Vector of prior parameters for topics over documents
//' @param eta_in NumericMatrix, topics by words. Prior for words over topics
//' @param iterations int number of sampling iterations. Zero initializes and
//'   returns without sampling, which is how the initialization is inspected
//' @param burnin int number of burn in iterations, -1 to disable averaging
//' @param calc_likelihood bool, calculate log likelihood?
//' @param likelihood_every int, evaluate the likelihood every n-th iteration
//' @param mh_steps int, Metropolis-Hastings proposals per token per pass
//' @param freeze_topics bool, hold topics fixed for prediction?
//' @param Beta_in NumericMatrix, topics by words. The fitted beta, used only
//'   when \code{freeze_topics = TRUE}
//' @param threads int, number of worker threads. Results are identical at any
//'   thread count (D12), so this trades wall clock for cores and nothing else
//' @param verbose bool, show a progress bar?
//' @param estimate_alpha int, run Minka's fixed-point update of alpha every
//'   this many iterations (at 1-based iterations t, 2t, ...). 0 is off. Updates
//'   stop at \code{burnin} when \code{burnin > -1}.
//' @param estimate_eta int, as \code{estimate_alpha}, for the pooled magnitude
//'   of eta over the topics flagged in \code{eta_estimate_topics}, solved by a
//'   safeguarded Newton iteration on the same equation as Minka's fixed point.
//' @param eta_estimate_topics logical vector of length K, or NULL for all
//'   topics: which topics' eta magnitude is estimated.
//' @param alpha_delay,eta_delay int, EXPERIMENTAL (D27): skip any update of
//'   that prior at a 1-based iteration at or below this. Updates still fall on
//'   multiples of the rate, so a rate of 10 and a delay of 240 updates first at
//'   iteration 250. 0 is no delay.
//' @return Returns a list of counts and diagnostics. \code{Cd} and
//'   \code{Cd_mean} are documents by topics; \code{Cv} and \code{Cv_mean} are
//'   words by topics (D17). Only the pair the caller can use is materialized:
//'   \code{Cd}/\code{Cv} when \code{burnin} is -1, \code{Cd_mean}/
//'   \code{Cv_mean} otherwise. The other pair comes back 0 x 0.
//'   \code{eta_at_bound} is TRUE when the last eta update stopped at a bound
//'   of the magnitude, which happens when the data put no limit on it.
// [[Rcpp::export]]
Rcpp::List fit_lda_warp(
    const arma::sp_mat&                           dtm_in,
    const IntegerMatrix&                          Cd_start,
    const std::vector<double>&                    alpha_in,
    const NumericMatrix&                          eta_in,
    const std::size_t&                            iterations,
    const int&                                    burnin,
    const bool&                                   calc_likelihood,
    const NumericMatrix&                          Beta_in,
    const bool&                                   freeze_topics = false,
    const std::size_t&                            likelihood_every = 10,
    const std::size_t&                            mh_steps = 1,
    const std::size_t&                            threads = 1,
    const bool&                                   verbose = true,
    const std::size_t&                            estimate_alpha = 0,
    const std::size_t&                            estimate_eta = 0,
    Rcpp::Nullable<Rcpp::LogicalVector>           eta_estimate_topics = R_NilValue,
    const std::size_t&                            alpha_delay = 0,
    const std::size_t&                            eta_delay = 0
) {

  const std::size_t K = alpha_in.size();
  const std::size_t D = dtm_in.n_rows;
  const std::size_t V = dtm_in.n_cols;

  if (K > 65535) stop("warpLDA engine supports at most 65535 topics");
  if (mh_steps < 1) stop("mh_steps must be at least 1");
  if (burnin >= 0 && static_cast<std::size_t>(burnin) >= iterations) {
    stop("burnin must be less than iterations");
  }
  if (freeze_topics && (estimate_alpha > 0 || estimate_eta > 0)) {
    stop("hyperparameter estimation is not available with frozen topics");
  }

  // =========================================================================
  // Parallel scaffolding (Phases 5 and 5.5)
  // =========================================================================
  // Both the initialization and the two sampling passes partition cleanly on
  // their own index. Chunk count is sized for load balance only: more chunks
  // than threads lets the pool even out documents and words of very different
  // lengths, which matters because word frequencies are Zipfian.
  const std::size_t n_chunks =
      std::max<std::size_t>(1, std::min<std::size_t>(std::max(D, V), threads * 4));

  auto chunk_lo = [&](std::size_t total, std::size_t c) { return (total * c) / n_chunks; };
  auto chunk_hi = [&](std::size_t total, std::size_t c) { return (total * (c + 1)) / n_chunks; };

  std::unique_ptr<RcppThread::ThreadPool> pool;
  if (threads > 1) pool.reset(new RcppThread::ThreadPool(threads));

  auto run_parallel = [&](auto&& body) {
    if (pool) {
      pool->parallelFor(0, static_cast<int>(n_chunks), body);
      pool->wait();
    } else {
      for (std::size_t c = 0; c < n_chunks; c++) body(static_cast<int>(c));
    }
  };

  // Drawn on the main thread so set.seed() governs the whole run, and drawn
  // here because initialization now needs it too (Phase 5.5).
  const uint64_t master = draw_master_seed();

  // =========================================================================
  // Initialization (D16): build the token structure and sample each token's
  // starting topic, in one walk of the sparse DTM.
  //
  // This was create_lexicon(), which returned Docs and Zd to R as
  // vector<vector<size_t>> -- 16 bytes per token out and straight back in.
  // Nothing of the kind is materialized now.
  //
  // The initialization is INFORMED, not uniform (D8): each token is drawn from
  // P(z) proportional to beta_hat[k][v] * theta_hat[d][k], in log space. That is
  // what makes seeded and transfer-learned models work, and it is why warpLDA's
  // own uniform init is discarded wholesale.
  //
  // The draw order is load-bearing. qz is computed once per distinct (d,v) pair
  // and reused for every repeat of that word, C_doc is NOT updated within a
  // document, and tokens are visited documents-ascending then words-ascending.
  // Changing any of that changes which random numbers each token consumes.
  //
  // One uniform per token, drawn from the work item's own stream (D12) rather
  // than R's. That is what makes this parallel: R's RNG is main-thread-only
  // (section 5 invariant), so as long as initialization drew from it, it could
  // not be threaded -- and being O(N*K) and serial it capped total speedup near
  // 2x at K=200 however well the sampler scaled.
  //
  // Pass::init keeps this off the doc pass's iteration-0 stream. Sharing it
  // would drive a token's starting topic and its first proposal from the same
  // uniform.
  // =========================================================================
  const arma::sp_mat dtm = dtm_in.t();   // V x D: a column is now a document

  // Raw CSC arrays rather than iterators. arma's sparse iterators can trigger
  // lazy synchronization, which is not something to invoke from several threads
  // at once; after an explicit sync these are plain reads.
  dtm.sync();
  const arma::uword* col_ptr = dtm.col_ptrs;
  const arma::uword* row_idx = dtm.row_indices;
  const double*      val     = dtm.values;

  auto Cd0  = mat_to_vec(Cd_start, true);   // Cd0[d][k]
  auto Beta = mat_to_vec(Beta_in, true);    // Beta[k][v]

  double sum_alpha = 0.0;
  for (std::size_t k = 0; k < K; k++) sum_alpha += alpha_in[k];

  // Document lengths, then the CSR layout. O(nnz) and serial, but memory-bound
  // and roughly K times cheaper than the sampling it precedes. finalize()'s
  // counting sort below is the other serial piece; both are the next candidates
  // if initialization ever shows up in a profile again.
  std::vector<token_t> doc_len(D, 0);
  std::size_t N = 0;
  for (std::size_t d = 0; d < D; d++) {
    double nd = 0.0;
    for (arma::uword p = col_ptr[d]; p < col_ptr[d + 1]; p++) nd += val[p];
    doc_len[d] = static_cast<token_t>(nd);
    N += doc_len[d];
  }

  Corpus corpus(D, V, N, mh_steps);
  corpus.begin_build(doc_len);

  {
    // Per-chunk buffers, so nothing is allocated per token or shared.
    std::vector<std::vector<double>> qz_buf(n_chunks, std::vector<double>(K));
    std::vector<std::vector<double>> sc_buf(n_chunks, std::vector<double>(K));

    run_parallel([&](int c) {
      std::vector<double>& qz = qz_buf[c];
      std::vector<double>& scratch = sc_buf[c];

      for (std::size_t d = chunk_lo(D, c); d < chunk_hi(D, c); d++) {
        // Each document owns a disjoint slot range, so the fill needs no
        // coordination at all.
        Xoshiro256pp rng = work_item_rng(master, 0, Pass::init, d);
        token_t at = corpus.doc_begin(d);

        const double denom_term =
            std::log(static_cast<double>(doc_len[d]) + sum_alpha - 1.0);

        for (arma::uword pp = col_ptr[d]; pp < col_ptr[d + 1]; pp++) {
          const std::size_t v = row_idx[pp];
          const std::size_t count = static_cast<std::size_t>(val[pp]);
          if (count == 0) continue;

          for (std::size_t k = 0; k < K; k++) {
            qz[k] = std::log(Beta[k][v]) +
                    std::log(Cd0[d][k] + alpha_in[k]) - denom_term;
          }

          for (std::size_t i = 0; i < count; i++) {
            corpus.set_token(at++, static_cast<word_t>(v),
                             static_cast<topic_t>(
                                 sample_log_weights(qz, rng.unif(), scratch)));
          }
        }
      }
    });
    corpus.finalize();
  }

  // ---- priors ----
  // Not const: Minka estimation (warp_hyper.h) updates both priors in place.
  // When estimate_alpha and estimate_eta are 0, neither is ever touched.
  std::vector<double> alpha = alpha_in;
  double alpha_bar = 0.0;
  for (std::size_t k = 0; k < K; k++) alpha_bar += alpha[k];

  // eta and its per-topic vocabulary sums. Unused when topics are frozen, so
  // skip building them: at K=500, V=1e5 that is 200MB not allocated.
  // D20: a 1 x 1 eta_in means the user passed a scalar, and format_eta() did not
  // materialize K x V for it. Scalar mode holds one K-length array instead.
  const bool eta_is_scalar = (eta_in.nrow() == 1 && eta_in.ncol() == 1);
  Eta eta =
      freeze_topics   ? Eta(nullptr, 0, 0)
      : eta_is_scalar ? Eta(static_cast<double>(eta_in(0, 0)), K, V)
                      : Eta(eta_in.begin(), K, V);

  // With topics frozen the word-proposal is q_w(k) ~ beta_hat[k][v], fixed for
  // the whole run. Same column-major reasoning as eta: R's K x V matrix already
  // stores each word's K values contiguously.
  const double* beta_hat = freeze_topics ? Beta_in.begin() : nullptr;

  // D19: alias table over alpha for the doc-proposal's prior branch. That
  // branch must draw proportional to alpha_k, which a uniform draw achieves only
  // when alpha is symmetric -- and tidylda permits a vector. alpha is fixed
  // between hyperparameter updates (D7 as amended), so this is built once and
  // rebuilt only on iterations where alpha is re-estimated.
  AliasTable alpha_alias;
  alpha_alias.setup(alpha);

  // ---- Minka hyperparameter estimation (warp_hyper.h) ----
  //
  // Which topics' eta magnitude is estimated. tidylda() estimates all of them;
  // refit() only those added by additional_k, because a transferred topic's
  // magnitude encodes prior_weight and estimating it would override that.
  std::vector<bool> eta_est(K, true);
  if (eta_estimate_topics.isNotNull()) {
    Rcpp::LogicalVector m(eta_estimate_topics);
    if (static_cast<std::size_t>(m.size()) != K)
      stop("eta_estimate_topics must have one entry per topic");
    for (std::size_t k = 0; k < K; k++) eta_est[k] = (m[k] == TRUE);
  }
  std::size_t n_eta_est = 0;
  for (std::size_t k = 0; k < K; k++) n_eta_est += eta_est[k] ? 1 : 0;

  // Scalar eta is a flat shape shared by every topic, so a pooled magnitude
  // keeps it scalar -- but only if every topic is pooled together.
  if (estimate_eta > 0 && eta_is_scalar && n_eta_est != K) {
    stop("a scalar eta can only be estimated across all topics");
  }

  // Shape and magnitude bookkeeping. A row's shape m_k = eta_in[k, ] / row0[k]
  // is never changed; only factor[k] moves, and the prior is always rebuilt as
  // eta_in * factor from the original doubles (Eta::rescale_rows). Every
  // estimated topic gets the SAME factor (D25), so the estimate is one
  // multiplier on the eta the caller supplied and rows keep their relative
  // totals.
  std::vector<double> eta_row0((estimate_eta > 0 && !eta_is_scalar) ? K : 0, 0.0);
  std::vector<double> eta_factor(eta_row0.size(), 1.0);
  double eta_scalar_value = eta_is_scalar ? static_cast<double>(eta_in(0, 0)) : 0.0;
  if (!eta_row0.empty()) {
    const double* e = eta_in.begin();
    for (std::size_t v = 0; v < V; v++)
      for (std::size_t k = 0; k < K; k++) eta_row0[k] += e[v * K + k];
  }
  // rho_k = row0[k] / (mean of row0 over the estimated topics): topic k's share
  // of the pooled magnitude (warp_hyper.h). Left empty -- all ones -- when the
  // estimated rows have identical totals, as for a vector eta and for refit()'s
  // added topics, so those cases compute exactly what they did before D25.
  std::vector<double> eta_rho;
  if (!eta_row0.empty() && n_eta_est > 0) {
    bool equal = true;
    double first = -1.0, total = 0.0;
    for (std::size_t k = 0; k < K; k++) {
      if (!eta_est[k]) continue;
      if (first < 0.0) first = eta_row0[k];
      else if (eta_row0[k] != first) equal = false;
      total += eta_row0[k];
    }
    if (!equal) {
      const double mean = total / static_cast<double>(n_eta_est);
      eta_rho.assign(K, 1.0);
      for (std::size_t k = 0; k < K; k++)
        if (eta_est[k]) eta_rho[k] = eta_row0[k] / mean;
    }
  }
  bool eta_was_estimated = false;
  // Whether the LAST eta update stopped at a bound of the magnitude (see
  // minka_eta_magnitude): the R side warns, since the data then set no limit.
  bool eta_at_bound = false;

  // The trace: (1-based iteration, alpha_0, eta magnitude) at every update.
  // The magnitude is the mean row sum over the topics being estimated, or over
  // all topics when eta is not estimated.
  std::vector<double> hyper_trace;

  // ---- counts ----
  // Cd is document-major, Cv is WORD-major internally so that the K counts for
  // one word are contiguous -- that contiguity is the word pass's whole point.
  // Output is transposed to the K x V the R side currently expects; D17 removes
  // that transpose in Phase 6.
  std::vector<int> Cd(D * K, 0);
  std::vector<int> Cv(freeze_topics ? 0 : V * K, 0);

  // Derive all three count views from the topics just sampled.
  //
  // Ck is the one that MUST be built here: it is never rebuilt during a pass,
  // only maintained incrementally on every acceptance, so it has to start
  // exactly right. Cd and Cv are rebuilt by their own passes and would be
  // filled anyway -- deriving them now costs one O(N) sweep and makes the state
  // well defined at iterations = 0, which is what lets the initialization be
  // inspected and tested on its own.
  std::vector<long> Ck(K, 0);
  for (token_t i = 0; i < N; i++) Ck[corpus.old_z(i)]++;

  for (std::size_t d = 0; d < D; d++)
    for (token_t i = corpus.doc_begin(d); i < corpus.doc_end(d); i++)
      Cd[d * K + corpus.old_z(i)]++;

  if (!freeze_topics)
    for (token_t i = 0; i < N; i++)
      Cv[corpus.word_of(i) * K + corpus.old_z(i)]++;


  const bool averaging = (burnin > -1);
  std::vector<long> Cd_sum(averaging ? D * K : 0, 0);
  std::vector<long> Cv_sum((averaging && !freeze_topics) ? V * K : 0, 0);

  // C_k is READ-ONLY within a sampling pass. Each chunk accumulates its own
  // delta and the deltas are summed in afterwards. Three consequences, all
  // wanted:
  //
  //   * every work item sees the same C_k however chunks land on threads;
  //   * integer addition is associative and exact, so merge order is irrelevant;
  //   * a work item's delta contribution depends only on its own state and the
  //     snapshot, so even the CHUNK COUNT cannot change the result.
  //
  // Results therefore do not depend on `threads`, which is what D12 asks for.
  //
  // ATOMICS WOULD NOT DO. They remove the race but leave what each work item
  // READS dependent on interleaving, so results would drift with thread count --
  // exactly what D12 forbids. The requirement is determinism, not just safety.
  struct Scratch {
    std::vector<double> prob;      // q_w construction buffer
    AliasTable          alias;     // per-word proposal table
    std::vector<long>   ck_delta;  // this chunk's contribution to C_k
    void reset(std::size_t k) { prob.assign(k, 0.0); ck_delta.assign(k, 0); }
    void clear_delta() { std::fill(ck_delta.begin(), ck_delta.end(), 0); }
  };

  std::vector<Scratch> scratch(n_chunks);
  for (auto& sc : scratch) sc.reset(K);

  auto run_chunks = [&](auto&& body) {
    for (auto& sc : scratch) sc.clear_delta();
    run_parallel(body);
    for (const auto& sc : scratch)
      for (std::size_t k = 0; k < K; k++) Ck[k] += sc.ck_delta[k];
  };

  // ---- likelihood scratch ----
  std::vector<double> beta_prob((calc_likelihood && !freeze_topics) ? V * K : 0);  // word-major
  std::vector<double> theta_prob(calc_likelihood ? K : 0);
  std::vector<double> beta_denom(calc_likelihood ? K : 0);
  std::vector<double> log_likelihood;

  // lgamma of each prior entry, for the collapsed joint below. Precomputed
  // because the joint subtracts one of these per nonzero count, and under a
  // scalar prior (D20) there is exactly one distinct value to compute.
  std::vector<double> lg_alpha(calc_likelihood ? K : 0);
  std::vector<double> lg_eta((calc_likelihood && !freeze_topics)
                                 ? (eta.is_scalar() ? K : V * K)
                                 : 0);
  if (calc_likelihood) {
    for (std::size_t k = 0; k < K; k++) lg_alpha[k] = lgamma(alpha[k]);
    if (!freeze_topics) {
      if (eta.is_scalar()) {
        const float* e = eta.column(0);
        for (std::size_t k = 0; k < K; k++) lg_eta[k] = lgamma(static_cast<double>(e[k]));
      } else {
        for (std::size_t v = 0; v < V; v++) {
          const float* e = eta.column(v);
          for (std::size_t k = 0; k < K; k++)
            lg_eta[v * K + k] = lgamma(static_cast<double>(e[k]));
        }
      }
    }
  }

  std::vector<double> prob(K);  // used only for the one-time frozen build below

  // D9: with topics frozen, q_w(k) ~ beta_hat[k][v] does not change from one
  // iteration to the next, so its alias tables are built ONCE here rather than
  // rebuilt per word per iteration -- the dominant cost of the word pass, and
  // the real saving on the prediction path.
  //
  // Built only for words that actually occur. The prediction DTM is aligned to
  // the model's full vocabulary, but a word with no tokens is never sampled, so
  // the table count is bounded by distinct words present rather than by V.
  std::vector<AliasTable> frozen_alias;
  if (freeze_topics) {
    frozen_alias.resize(V);
    for (std::size_t w = 0; w < V; w++) {
      if (corpus.word_begin(w) == corpus.word_end(w)) continue;
      const double* bw = beta_hat + w * K;
      for (std::size_t k = 0; k < K; k++) prob[k] = bw[k];
      frozen_alias[w].setup(prob);
    }
  }

  // Doc-proposals for document d: the Polya urn over C_doc[d] + alpha (D26).
  // Used by doc-pass step 2 and by the redraw after an alpha update.
  //
  // Draw j (0-based, over the doc's Ld * mh_steps proposals in storage order)
  // takes ONE uniform u on [0, A + j), A = Ld + alpha_bar, and every branch
  // reads what it needs from u itself:
  //   u < Ld        copy token floor(u)'s current topic: a uniformly random
  //                 token, distributed exactly as C_doc[d][k] / Ld;
  //   u < A         the alpha alias table, with (u - Ld) / alpha_bar as its
  //                 first uniform;
  //   otherwise     copy earlier proposal floor(u - A), uniform on the j so far.
  // The first two branches together are the old iid q_d. The third is the
  // urn, and it reads only this doc's own z_ slots, which are contiguous and
  // were just written: no buffer and no scattered read.
  //
  // WHY floor(u) AND NOT rng.below(). Given its branch, u is uniform on the
  // branch's interval, so floor() of the offset is a uniform index -- up to
  // the 2^-53 granularity of unif(), far below anything a chain can detect.
  // below() is exact but costs two 64-bit divisions per call (its rejection
  // threshold and the final %), and with the urn about half of all draws
  // copy: measured, below() here and in the word urn made the sampler
  // ~1.3x slower than the iid draw it replaced. The min() clamps guard the
  // rounding of u to the top of its interval.
  //
  // Reads old_z, so it must run after the doc's proposals have been resolved.
  auto draw_doc_proposals = [&](token_t begin, token_t end, Xoshiro256pp& rng) {
    const std::size_t Ld = end - begin;
    const double Ldd = static_cast<double>(Ld);
    const double A = Ldd + alpha_bar;
    const double inv_alpha_bar = 1.0 / alpha_bar;
    std::size_t j = 0;
    for (token_t i = begin; i < end; i++) {
      for (std::size_t m = 0; m < mh_steps; m++, j++) {
        const double u = rng.unif() * (A + static_cast<double>(j));
        topic_t kk;
        if (u < Ldd) {
          const std::size_t r = std::min(static_cast<std::size_t>(u), Ld - 1);
          kk = corpus.old_z(begin + r);
        } else if (u < A) {
          kk = static_cast<topic_t>(
              alpha_alias.sample((u - Ldd) * inv_alpha_bar, rng.unif()));
        } else {
          const std::size_t r = std::min(static_cast<std::size_t>(u - A), j - 1);
          kk = (mh_steps == 1) ? corpus.proposal(begin + r, 0)
                               : corpus.proposal(begin + r / mh_steps, r % mh_steps);
        }
        corpus.proposal(i, m) = kk;
      }
    }
  };

  // Word-proposal urn buffer, per chunk (see word-pass step 2). Word w's
  // proposals are written through word_token(), i.e. scattered, so the urn
  // keeps its own cache-hot copy of the draws so far.
  std::vector<std::vector<topic_t>> word_urn(freeze_topics ? 0 : n_chunks);

  Progress progress(iterations, verbose);

  // =========================================================================
  // Main loop
  // =========================================================================
  for (std::size_t t = 0; t < iterations; t++) {

    const bool accumulate = averaging && static_cast<int>(t) >= burnin;

    // -----------------------------------------------------------------------
    // DOC PASS: resolve word-proposals, draw doc-proposals
    // -----------------------------------------------------------------------
    run_chunks([&](int c) {
    Scratch& sc = scratch[c];
    long* ck_delta = sc.ck_delta.data();
    for (std::size_t d = chunk_lo(D, c); d < chunk_hi(D, c); d++) {
      Xoshiro256pp rng = work_item_rng(master, t, Pass::doc, d);

      const token_t begin = corpus.doc_begin(d);
      const token_t end   = corpus.doc_end(d);
      const std::size_t Ld = end - begin;
      if (Ld == 0) continue;

      int* Cd_d = &Cd[d * K];
      const double* eta_bar = freeze_topics ? nullptr : eta.bar().data();

      // 0. Rebuild C_doc[d] from old_z.
      for (std::size_t k = 0; k < K; k++) Cd_d[k] = 0;
      for (token_t i = begin; i < end; i++) Cd_d[corpus.old_z(i)]++;

      // 1. Resolve pending word-proposals via pi_w.
      for (token_t i = begin; i < end; i++) {
        // The token's topic when this pass's snapshot of C_k was taken; see
        // the header on mh_steps > 1.
        const topic_t k0 = corpus.old_z(i);
        for (std::size_t m = 0; m < mh_steps; m++) {
          const topic_t k  = corpus.old_z(i);
          const topic_t kp = corpus.proposal(i, m);
          if (kp == k) continue;

          // pi_w, with the token excluded from every count (D26): C_doc[d] is
          // current, so it counts the token at k; the C_k snapshot counts it
          // at k0. The (C_k + eta_bar) factor exists only because beta is
          // being re-estimated; with topics frozen the word factor of p is the
          // fixed beta_hat, which cancels against q_w exactly, leaving just the
          // document ratio.
          const double doc_ratio =
              (Cd_d[kp] + alpha[kp]) / (Cd_d[k] - 1 + alpha[k]);
          const double accept =
              freeze_topics
                  ? doc_ratio
                  : doc_ratio *
                    ((static_cast<double>(Ck[k] - (k == k0)) + eta_bar[k]) /
                     (static_cast<double>(Ck[kp] - (kp == k0)) + eta_bar[kp]));

          if (rng.unif() < accept) {
            // C_doc must be maintained here, not just rebuilt in step 0: it is
            // accumulated into Cd_sum below and exported, so it has to keep
            // matching old_z through the whole accept loop. Dropping these two
            // lines biases the posterior mean without changing anything the
            // sampler itself reads.
            Cd_d[kp]++;
            Cd_d[k]--;

            if (!freeze_topics) {
              ck_delta[kp]++;
              ck_delta[k]--;
            }

            corpus.old_z(i) = kp;
          }
        }
      }

      // D10: accumulate now, while C_doc[d] is exactly the counts of old_z.
      if (accumulate) {
        long* s = &Cd_sum[d * K];
        for (std::size_t k = 0; k < K; k++) s[k] += Cd_d[k];
      }

      // 2. Draw doc-proposals: the Polya urn over C_doc[d] + alpha (D26).
      draw_doc_proposals(begin, end, rng);
    }
    });

    // -----------------------------------------------------------------------
    // HYPERPARAMETER UPDATE (Minka), at the doc -> word boundary
    // -----------------------------------------------------------------------
    // Runs at 1-based iterations t, 2t, 3t, ... and never inside the averaging
    // window: with burnin > -1 the posterior means average post-burnin counts,
    // and they must all come from one fixed (alpha, eta). Updates therefore stop
    // at iteration `burnin` (D22).
    //
    // alpha_delay and eta_delay (D27, experimental) skip the updates at or
    // before that iteration, while topics are still forming. Skipping one
    // shifts no other draw: every RNG stream is seeded by iteration (D12).
    //
    // WHY HERE, AND WHAT IT HAS TO REPAIR (D21).
    //
    // State at this boundary: C_doc is exact -- the doc pass rebuilt it and kept
    // it in step with every acceptance (D10) -- and C_k is exact. C_word is
    // STALE: the doc pass moved tokens and C_word is only rebuilt by the word
    // pass. So before eta is estimated, C_word is rebuilt from old_z, and then
    // all three count views describe the same assignment.
    //
    // Every token now holds a pending DOC-proposal, drawn from
    // q_d ~ C_doc + alpha_OLD. The word pass resolves it with pi_d, whose
    // cancellation assumes q_d used the CURRENT alpha. So if alpha changes here
    // the pending proposals are redrawn under the new alpha; otherwise one round
    // of MH would target the wrong distribution. Changing eta here needs no
    // repair: q_d does not involve eta, and the word pass rebuilds q_w with it.
    {
      const std::size_t it1 = t + 1;
      const bool in_window =
          (burnin < 0) || (it1 <= static_cast<std::size_t>(burnin));
      const bool do_alpha =
          estimate_alpha > 0 && in_window && it1 > alpha_delay &&
          it1 % estimate_alpha == 0;
      const bool do_eta =
          estimate_eta > 0 && n_eta_est > 0 && in_window && it1 > eta_delay &&
          it1 % estimate_eta == 0;

      if (do_alpha) {
        const AlphaHistograms h =
            build_alpha_histograms(Cd.data(), doc_len.data(), D, K);
        minka_alpha(h, alpha);

        alpha_bar = 0.0;
        for (std::size_t k = 0; k < K; k++) alpha_bar += alpha[k];
        alpha_alias.setup(alpha);
        if (calc_likelihood)
          for (std::size_t k = 0; k < K; k++) lg_alpha[k] = lgamma(alpha[k]);

        // Redraw the pending doc-proposals from the urn under the new alpha
        // (in the proof's terms, theta | z under the new target): the same
        // draw as doc-pass step 2, on its own stream (Pass::hyper) so it
        // shares no uniforms with the doc pass and stays thread-count
        // invariant (D12).
        run_parallel([&](int c) {
          for (std::size_t d = chunk_lo(D, c); d < chunk_hi(D, c); d++) {
            Xoshiro256pp rng = work_item_rng(master, t, Pass::hyper, d);
            const token_t begin = corpus.doc_begin(d);
            const token_t end   = corpus.doc_end(d);
            if (begin == end) continue;
            draw_doc_proposals(begin, end, rng);
          }
        });
      }

      if (do_eta) {
        // Bring C_word up to date with old_z (see above). By word, through the
        // word pass's own index: each word rebuilds only its own row, and
        // integer counts are exact however the words are split, so this is
        // thread-count invariant.
        run_parallel([&](int c) {
          for (std::size_t w = chunk_lo(V, c); w < chunk_hi(V, c); w++) {
            int* row = &Cv[w * K];
            std::fill(row, row + K, 0);
            for (token_t i = corpus.word_begin(w); i < corpus.word_end(w); i++)
              row[corpus.old_z(corpus.word_token(i))]++;
          }
        });

        // The estimator's per-word loops go to the pool too, except on small
        // problems, where a fork and join per Newton iteration would cost
        // more than the work. The result is identical either way.
        const bool hyper_parallel =
            static_cast<bool>(pool) && V * K >= kHyperParallelMin;
        auto run_words = [&](auto&& fn) {
          run_parallel([&](int c) {
            fn(static_cast<std::size_t>(c), chunk_lo(V, c), chunk_hi(V, c));
          });
        };

        if (eta_is_scalar) {
          // Flat shape: m_kv = 1/V everywhere, eta per entry = s / V.
          const double s0 = eta_scalar_value * static_cast<double>(V);
          auto flat_shape = [](std::size_t, std::size_t) { return 0.0; };
          const EtaMagnitudeResult r = hyper_parallel
              ? minka_eta_magnitude(Cv.data(), Ck.data(), V, K, eta_est,
                                    flat_shape, true, s0, run_words, n_chunks)
              : minka_eta_magnitude(Cv.data(), Ck.data(), V, K, eta_est,
                                    flat_shape, true, s0, SerialWords{V}, 1);
          const double s1 = r.s;
          eta_at_bound = r.at_bound;
          eta_scalar_value = s1 / static_cast<double>(V);
          eta.set_scalar(eta_scalar_value);
        } else {
          double s0 = 0.0;
          for (std::size_t k = 0; k < K; k++)
            if (eta_est[k]) s0 += eta_row0[k] * eta_factor[k];
          s0 /= static_cast<double>(n_eta_est);

          const double* e = eta_in.begin();
          const double* row0 = eta_row0.data();
          const double* rho = eta_rho.empty() ? nullptr : eta_rho.data();
          // The estimator's weight w_kv = rho_k m_kv (warp_hyper.h).
          auto shape = [e, row0, rho, K](std::size_t v, std::size_t k) {
            if (!(row0[k] > 0.0)) return 0.0;
            const double m = e[v * K + k] / row0[k];
            return rho ? rho[k] * m : m;
          };
          const EtaMagnitudeResult r = hyper_parallel
              ? minka_eta_magnitude(Cv.data(), Ck.data(), V, K, eta_est,
                                    shape, false, s0, run_words, n_chunks, rho)
              : minka_eta_magnitude(Cv.data(), Ck.data(), V, K, eta_est,
                                    shape, false, s0, SerialWords{V}, 1, rho);
          const double s1 = r.s;
          eta_at_bound = r.at_bound;

          // Topic k's new total is s1 * rho_k, so factor[k] = s1 rho_k / row0[k]
          // = s1 / mean(row0): the same multiplier for every estimated topic.
          for (std::size_t k = 0; k < K; k++)
            if (eta_est[k] && eta_row0[k] > 0.0)
              eta_factor[k] = rho ? s1 * rho[k] / eta_row0[k] : s1 / eta_row0[k];
          eta.rescale_rows(e, eta_factor);
        }
        eta_was_estimated = true;

        if (calc_likelihood) {
          if (eta.is_scalar()) {
            const float* ev = eta.column(0);
            for (std::size_t k = 0; k < K; k++) lg_eta[k] = lgamma(static_cast<double>(ev[k]));
          } else {
            for (std::size_t v = 0; v < V; v++) {
              const float* ev = eta.column(v);
              for (std::size_t k = 0; k < K; k++)
                lg_eta[v * K + k] = lgamma(static_cast<double>(ev[k]));
            }
          }
        }
      }

      if (do_alpha || do_eta) {
        double mag = 0.0;
        std::size_t n_mag = 0;
        for (std::size_t k = 0; k < K; k++) {
          if (n_eta_est == 0 || estimate_eta == 0 || eta_est[k]) {
            mag += eta.bar(k);
            n_mag++;
          }
        }
        hyper_trace.push_back(static_cast<double>(it1));
        hyper_trace.push_back(alpha_bar);
        hyper_trace.push_back(n_mag > 0 ? mag / static_cast<double>(n_mag) : 0.0);
      }
    }

    // -----------------------------------------------------------------------
    // WORD PASS: resolve doc-proposals, draw word-proposals
    // -----------------------------------------------------------------------
    run_chunks([&](int c) {
    Scratch& sc = scratch[c];
    long* ck_delta = sc.ck_delta.data();
    for (std::size_t w = chunk_lo(V, c); w < chunk_hi(V, c); w++) {
      Xoshiro256pp rng = work_item_rng(master, t, Pass::word, w);

      const token_t begin = corpus.word_begin(w);
      const token_t end   = corpus.word_end(w);

      if (begin == end) continue;  // word absent from this corpus

      int* Cv_w = freeze_topics ? nullptr : &Cv[w * K];
      const double* beta_w = freeze_topics ? beta_hat + w * K : nullptr;

      // Hoist the row-invariant pointers. w is fixed for this whole block, so
      // recomputing w*K inside the token loop -- which runs once per token per
      // MH step -- is pure overhead against a matrix prior.
      //
      // eta_w points at FLOATS (D5 stores eta single-precision to halve the
      // largest allocation). Every read below is cast to double before entering
      // any arithmetic: `int + float` would otherwise evaluate the entire
      // acceptance ratio in single precision, which is exactly the drift D5
      // requires be kept out of the MH accept decision.
      const float*  eta_w   = freeze_topics ? nullptr : eta.column(w);
      const double* eta_bar = freeze_topics ? nullptr : eta.bar().data();

      // 0. Rebuild C_word[w] from old_z. Frozen topics never touch C^v.
      if (!freeze_topics) {
        for (std::size_t k = 0; k < K; k++) Cv_w[k] = 0;
        for (token_t i = begin; i < end; i++) Cv_w[corpus.old_z(corpus.word_token(i))]++;
      }

      // 1. Resolve pending doc-proposals via pi_d.
      for (token_t i = begin; i < end; i++) {
        const token_t tok = corpus.word_token(i);
        const topic_t k0 = corpus.old_z(tok);  // topic in the C_k snapshot
        for (std::size_t m = 0; m < mh_steps; m++) {
          const topic_t k  = corpus.old_z(tok);
          const topic_t kp = corpus.proposal(tok, m);
          if (kp == k) continue;

          // pi_d, with the token excluded from every count (D26): C_word[w] is
          // current, so it counts the token at k; the C_k snapshot counts it
          // at k0. Frozen topics reduce to the ratio of fixed beta_hat entries:
          // the document factor of p is exactly q_d and cancels, and there is no
          // C_k normalizer because beta_hat is already a distribution.
          const double e_kp = freeze_topics ? 0.0 : static_cast<double>(eta_w[kp]);
          const double e_k  = freeze_topics ? 0.0 : static_cast<double>(eta_w[k]);

          const double accept =
              freeze_topics
                  ? (beta_w[kp] / beta_w[k])
                  : ((Cv_w[kp] + e_kp) / (Cv_w[k] - 1 + e_k)) *
                    ((static_cast<double>(Ck[k] - (k == k0)) + eta_bar[k]) /
                     (static_cast<double>(Ck[kp] - (kp == k0)) + eta_bar[kp]));

          if (rng.unif() < accept) {
            if (!freeze_topics) {
              Cv_w[kp]++;
              Cv_w[k]--;

              ck_delta[kp]++;
              ck_delta[k]--;
            }

            corpus.old_z(tok) = kp;
          }
        }
      }

      // D10: accumulate now, while C_word[w] is exactly the counts of old_z.
      if (accumulate && !freeze_topics) {
        long* s = &Cv_sum[w * K];
        for (std::size_t k = 0; k < K; k++) s[k] += Cv_w[k];
      }

      // 2. Draw word-proposals from q_w proportional to C_word[w][k] + eta.
      //
      // D15: this is the O(V*K) formulation -- a dense pass over all K topics
      // for every word type, every iteration. The O(N) alternative from the
      // warpLDA paper splits q_w into a sparse count part (C_word has at most
      // min(n_w, K) nonzeros) plus a dense prior part served by a precomputed
      // table, built once because eta is fixed.
      //
      // THAT ALTERNATIVE WAS BUILT AND MEASURED IN PHASE 7, AND IT IS SLOWER.
      // Do not try it again without reading roadmap 6.7 first.
      //
      // The mixture draw is what the doc pass uses (step 2 there), and porting
      // it here made the sampler 3-4x SLOWER at every K from 10 to 1000, on both
      // the medium and large benchmark corpora. The reason is the thing this
      // build gets right by accident: the table below is constructed immediately
      // before it is used, so it is in L1 for every one of the word's draws. The
      // mixture replaces that cache-hot lookup with old_z(word_token(begin +
      // random)) -- a scattered read into an N-element array, once per token.
      // At 14.7M tokens that is a miss per draw, and no amount of saved setup
      // pays for it. The new code was flat in K at ~1.56 s per iteration, which
      // is the signature of a cost that is pure memory latency.
      //
      // The premise was wrong too. Profiling at -O2 shows per-iteration cost is
      // FLAT in K (0.36-0.52 s from K=10 to K=1000 on the large corpus), so the
      // O(V*K) term this was meant to remove is not a bottleneck at all. An
      // earlier profile that found it growing had been built at -O0, where these
      // dense K-loops do not vectorize and look far more expensive than they are.
      //
      // D15 stands, now on evidence rather than estimate.
      //
      // D26: in training the draws are the Polya urn over C_word[w] + eta, not
      // iid (see the header). Draw j takes one uniform u on [0, A + j), with
      // A = n_w + sum_k eta_kw: below A it is the alias draw, with u / A as
      // the table's first uniform; above, it copies earlier draw floor(u - A). Word w's proposals live behind
      // word_token(), so the earlier draws are kept in a per-chunk buffer
      // rather than re-read from scattered z_ slots (the 6.7 lesson above).
      // The buffers' total size is bounded by the proposal array: a chunk's
      // buffer never exceeds its own words' tokens times mh_steps.
      //
      // Frozen topics keep iid draws: beta_hat is fixed, so it is exactly the
      // proposal the doc pass's cancellation assumes.
      if (!freeze_topics) {
        double A = 0.0;
        for (std::size_t k = 0; k < K; k++) {
          sc.prob[k] = Cv_w[k] + static_cast<double>(eta_w[k]);
          A += sc.prob[k];
        }
        sc.alias.setup(sc.prob);

        std::vector<topic_t>& urn = word_urn[c];
        const std::size_t n_draws = (end - begin) * mh_steps;
        if (urn.size() < n_draws) urn.resize(n_draws);

        // One uniform per draw, as in draw_doc_proposals (see there for why
        // floor() and not rng.below()).
        const double inv_A = 1.0 / A;
        std::size_t j = 0;
        for (token_t i = begin; i < end; i++) {
          const token_t tok = corpus.word_token(i);
          for (std::size_t m = 0; m < mh_steps; m++, j++) {
            const double u = rng.unif() * (A + static_cast<double>(j));
            const topic_t kk =
                (u < A) ? static_cast<topic_t>(sc.alias.sample(u * inv_A, rng.unif()))
                        : urn[std::min(static_cast<std::size_t>(u - A), j - 1)];
            urn[j] = kk;
            corpus.proposal(tok, m) = kk;
          }
        }
      } else {
        const AliasTable& tbl = frozen_alias[w];
        for (token_t i = begin; i < end; i++) {
          const token_t tok = corpus.word_token(i);
          for (std::size_t m = 0; m < mh_steps; m++) {
            corpus.proposal(tok, m) =
                static_cast<topic_t>(tbl.sample(rng.unif(), rng.unif()));
          }
        }
      }
    }
    });

    // -----------------------------------------------------------------------
    // Log likelihood (D11)
    // -----------------------------------------------------------------------
    // Evaluated every likelihood_every-th iteration. THIS IS NOT THINNING: the
    // chain advances every iteration and every post-burnin iteration still
    // contributes to Cd_sum and Cv_sum above. Only this read-only diagnostic,
    // which feeds nothing the sampler uses, runs less often.
    if (calc_likelihood && !freeze_topics &&
        (t % likelihood_every == 0 || t == iterations - 1)) {

      // The count averages are marginal and need no synchronized joint sample,
      // but the likelihood does: theta comes from C_doc and beta from C_word at
      // the SAME point in the chain. C_word is current -- the word pass just
      // rebuilt and maintained every column. C_doc is stale, because the word
      // pass moved tokens after the doc pass last touched it. One O(N) sweep
      // with sequential access fixes that; it is roughly a sixth of an
      // iteration and is not the expensive part of this block.
      std::fill(Cd.begin(), Cd.end(), 0);
      for (std::size_t d = 0; d < D; d++) {
        for (token_t i = corpus.doc_begin(d); i < corpus.doc_end(d); i++) {
          Cd[d * K + corpus.old_z(i)]++;
        }
      }

      // Word-major outer loop. eta, Cv and beta_prob all store a word's K values
      // contiguously, so iterating topics inside words walks all three
      // sequentially; the transpose of this nest strides every one of them by K.
      for (std::size_t k = 0; k < K; k++) {
        beta_denom[k] = static_cast<double>(Ck[k]) + eta.bar(k);
      }

      // The word half of the collapsed joint (see the block comment below):
      //
      //   sum_k [ sum_v lgamma(Cv[v][k] + eta) - lgamma(Ck[k] + eta_bar[k]) ]
      //        + sum_k [ lgamma(eta_bar[k]) - sum_v lgamma(eta) ]
      //
      // accumulated in the form where the two sums over v cancel term by term
      // wherever the count is zero, since lgamma(0 + eta) - lgamma(eta) = 0.
      // Only nonzero counts reach lgamma, which is the expensive part.
      double joint_w = 0.0;
      const bool eta_scalar = eta.is_scalar();
      for (std::size_t v = 0; v < V; v++) {
        const float*  ev = eta.column(v);
        const double* lg = eta_scalar ? lg_eta.data() : &lg_eta[v * K];
        const int*    cv = &Cv[v * K];
        double*       bp = &beta_prob[v * K];
        for (std::size_t k = 0; k < K; k++) {
          const double e = static_cast<double>(ev[k]);
          const double c = static_cast<double>(cv[k]);
          bp[k] = (c + e) / beta_denom[k];
          if (cv[k] != 0) joint_w += lgamma(c + e) - lg[k];
        }
      }
      for (std::size_t k = 0; k < K; k++) {
        joint_w += lgamma(eta.bar(k)) - lgamma(beta_denom[k]);
      }

      double joint_d = 0.0;
      double lpd = 0.0;

      const double lg_alpha_bar = lgamma(alpha_bar);

      for (std::size_t d = 0; d < D; d++) {
        const int* Cd_d = &Cd[d * K];

        double denom = 0.0;
        for (std::size_t k = 0; k < K; k++) denom += Cd_d[k] + alpha[k];
        for (std::size_t k = 0; k < K; k++) {
          theta_prob[k] = (Cd_d[k] + alpha[k]) / denom;
          // Document half of the collapsed joint, same cancellation as above.
          if (Cd_d[k] != 0) joint_d += lgamma(Cd_d[k] + alpha[k]) - lg_alpha[k];
        }
        joint_d += lg_alpha_bar - lgamma(denom);

        // Design notes section 7, mitigation 1: take the inner sum once per
        // distinct (d, v) pair rather than once per token occurrence, giving
        // O(nnz * K) instead of O(N * K). Tokens are word-sorted within a
        // document, so the distinct pairs are just the runs.
        token_t i = corpus.doc_begin(d);
        const token_t end = corpus.doc_end(d);
        while (i < end) {
          const word_t v = corpus.word_of(i);
          token_t j = i;
          while (j < end && corpus.word_of(j) == v) j++;
          const double count = static_cast<double>(j - i);

          const double* bp = &beta_prob[v * K];
          double p = 0.0;
          for (std::size_t k = 0; k < K; k++) p += theta_prob[k] * bp[k];

          lpd += count * std::log(p);
          i = j;
        }
      }
      // Row 3 is the COLLAPSED JOINT, log p(w, z | alpha, eta), with theta and
      // Phi analytically integrated out:
      //
      //   sum_d [ sum_k lgamma(Cd[d][k] + alpha_k) - lgamma(n_d + alpha_bar) ]
      //     + D [ lgamma(alpha_bar) - sum_k lgamma(alpha_k) ]
      //   + sum_k [ sum_v lgamma(Cv[v][k] + eta_kv) - lgamma(Ck[k] + eta_bar_k) ]
      //     + sum_k [ lgamma(eta_bar_k) - sum_v lgamma(eta_kv) ]
      //
      // This replaced a plug-in quantity -- row 2 plus Dirichlet log-densities
      // evaluated at theta_hat and beta_hat -- which was wrong twice over. It
      // had a sign error on both normalizers, and even corrected it was a
      // density, so it was unbounded above and routinely reported positive
      // numbers that meant nothing.
      //
      // The joint is a probability MASS: integrating out theta and Phi leaves a
      // discrete distribution over (w, z), so this is always <= 0. It is also
      // the unnormalized log target of a collapsed sampler, which makes it the
      // ordinary thing to watch for convergence, and marginalizing gives it an
      // Occam factor that row 2 lacks.
      //
      // It conditions on z, so it is a within-model diagnostic. Comparing it
      // ACROSS models is not valid -- that needs log p(w | alpha, eta) with z
      // marginalized too, which is intractable and wants the held-out
      // estimators of Wallach et al. (2009).
      log_likelihood.push_back(static_cast<double>(t));
      log_likelihood.push_back(lpd);
      log_likelihood.push_back(joint_d + joint_w);
    }

    if (verbose) progress.increment();
    RcppThread::checkUserInterrupt();  // main thread only, between iterations
  }

  // =========================================================================
  // Assemble the return value, matching fit_lda_c's contract exactly
  // =========================================================================

  // EXPORT ONLY WHAT new_tidylda() CAN READ. It takes Cd_mean/Cv_mean when
  // burnin > -1 and Cd/Cv otherwise, so exactly one of those pairs is reachable
  // on any given run. Copying out the other pair costs a full D*K and V*K R
  // allocation for nothing: at V = 81k, K = 1000 that is about 1.2 GB of peak
  // memory freed the moment the call returns.
  //
  // The averaging side was already gated this way; the raw side was not, which
  // is the whole of the asymmetry. Both are now.
  //
  // Cd_sum and Cv_sum used to be exported too. No R code has ever read them --
  // Cd_mean and Cv_mean are computed here from the same accumulators -- so they
  // are gone rather than gated.
  const bool raw_out = !averaging;                       // Cd/Cv reachable
  const bool cv_raw  = raw_out && !freeze_topics;
  const bool cv_mean = averaging && !freeze_topics;

  // C_word is current -- the word pass rebuilt and maintained every column and
  // nothing has moved since. C_doc is not: the word pass reassigned tokens after
  // the doc pass last touched it. The likelihood block above happens to leave a
  // fresh C_doc behind, but only when calc_likelihood is TRUE, so rebuild it
  // here. Only needed when Cd is actually going out.
  IntegerMatrix Cd_out(raw_out ? D : 0, raw_out ? K : 0);
  if (raw_out) {
    std::fill(Cd.begin(), Cd.end(), 0);
    for (std::size_t d = 0; d < D; d++) {
      for (token_t i = corpus.doc_begin(d); i < corpus.doc_end(d); i++) {
        Cd[d * K + corpus.old_z(i)]++;
      }
    }
    for (std::size_t d = 0; d < D; d++)
      for (std::size_t k = 0; k < K; k++) Cd_out(d, k) = Cd[d * K + k];
  }

  // D17: C^v goes out as V x K, the orientation the engine already holds it in.
  // The K x V transpose this used to do was a stopgap for the old R contract;
  // R's consumers were rewritten in Phase 6 to match instead. new_tidylda()
  // stores it as a dgCMatrix, and V x K is the orientation that makes each
  // word's topic counts one contiguous column of it.
  //
  // Frozen topics never build C^v, so it goes out empty rather than as a zero
  // matrix that could be mistaken for a real count.
  IntegerMatrix Cv_out(cv_raw ? V : 0, cv_raw ? K : 0);
  if (cv_raw)
    for (std::size_t v = 0; v < V; v++)
      for (std::size_t k = 0; k < K; k++) Cv_out(v, k) = Cv[v * K + k];

  NumericMatrix Cd_mean(averaging ? D : 0, averaging ? K : 0);
  NumericMatrix Cv_mean(cv_mean ? V : 0, cv_mean ? K : 0);

  if (averaging) {
    const double n_post = static_cast<double>(iterations - burnin);
    for (std::size_t d = 0; d < D; d++)
      for (std::size_t k = 0; k < K; k++)
        Cd_mean(d, k) = static_cast<double>(Cd_sum[d * K + k]) / n_post;

    if (cv_mean) {
      for (std::size_t v = 0; v < V; v++)
        for (std::size_t k = 0; k < K; k++)
          Cv_mean(v, k) = static_cast<double>(Cv_sum[v * K + k]) / n_post;
    }
  }

  const std::size_t n_eval = log_likelihood.size() / 3;
  NumericMatrix ll_out(3, n_eval);
  for (std::size_t i = 0; i < n_eval; i++)
    for (std::size_t r = 0; r < 3; r++) ll_out(r, i) = log_likelihood[i * 3 + r];

  // eta is not modified unless it was estimated, so in the ordinary case hand
  // back the input rather than spending a K x V copy on it. When it was
  // estimated, return it in double precision -- eta_in times each row's factor
  // -- not the float copy the sampler used (D5), so it reads like an input.
  NumericMatrix eta_out;
  if (!eta_was_estimated) {
    eta_out = eta_in;
  } else if (eta_is_scalar) {
    eta_out = NumericMatrix(1, 1);
    eta_out(0, 0) = eta_scalar_value;
  } else {
    eta_out = NumericMatrix(K, V);
    const double* e = eta_in.begin();
    double* o = eta_out.begin();
    for (std::size_t v = 0; v < V; v++)
      for (std::size_t k = 0; k < K; k++) o[v * K + k] = e[v * K + k] * eta_factor[k];
    // Keep the input's labels: refit() relies on topic and word names.
    if (eta_in.hasAttribute("dimnames")) eta_out.attr("dimnames") = eta_in.attr("dimnames");
  }

  const std::size_t n_trace = hyper_trace.size() / 3;
  NumericMatrix trace_out(3, n_trace);
  for (std::size_t i = 0; i < n_trace; i++)
    for (std::size_t r = 0; r < 3; r++) trace_out(r, i) = hyper_trace[i * 3 + r];

  return Rcpp::List::create(
    _["Cd"]             = Cd_out,
    _["Cv"]             = Cv_out,
    _["Ck"]             = Ck,
    _["Cd_mean"]        = Cd_mean,
    _["Cv_mean"]        = Cv_mean,
    _["log_likelihood"] = ll_out,
    _["alpha"]          = alpha,
    _["eta"]            = eta_out,
    _["hyper_trace"]    = trace_out,
    _["eta_at_bound"]   = eta_at_bound
  );
}
