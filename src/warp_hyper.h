// warp_hyper.h --- Minka fixed-point estimation of alpha and of eta's magnitude
//
// Two estimators, both Minka (2000) "Estimating a Dirichlet distribution",
// section on the Dirichlet-multinomial (Polya) likelihood, and both in the
// form MALLET uses (cc.mallet.types.Dirichlet.learnParameters):
//
// ALPHA, full asymmetric vector. Documents are the draws:
//
//   alpha_k <- alpha_k * sum_d [psi(n_dk + alpha_k) - psi(alpha_k)]
//                      / sum_d [psi(N_d  + alpha_0) - psi(alpha_0)]
//
// ETA, magnitude only. Topics are the draws; each topic's shape m_k (its eta
// row normalized to sum to one) is held fixed and one pooled precision s is
// estimated, so eta_k = s * m_k. This is Minka's fixed-mean precision update:
//
//   s <- s * sum_k sum_v m_kv [psi(n_kv + s m_kv) - psi(s m_kv)]
//          / sum_k [psi(n_k + s) - psi(s)]
//
// Free asymmetric eta would estimate V parameters per topic from one draw
// each, which is ill-posed; that is why only the magnitude is estimated.
//
// THE DIGAMMA DIFFERENCE. For integer n, psi(n + a) - psi(a) is exactly
// sum_{i=0}^{n-1} 1/(a + i). MALLET's histogram trick exploits that: when many
// terms share the same a, histogram the counts n and accumulate the reciprocal
// sum cumulatively, so each inner iteration costs O(max n) per distinct a
// instead of O(number of observations). It applies to alpha (a = alpha_k is
// shared by every document) and to eta under a FLAT shape (a = s/V is shared by
// every nonzero). A non-flat eta shape gives each (k, v) its own a, so those
// terms are computed one at a time -- a short reciprocal sum for small n and two
// digamma calls otherwise.
//
// Zero counts contribute exactly 0 to every numerator, so only nonzeros are
// visited, and documents of length zero contribute 0 to both sums.
//
// DETERMINISM (D12). Everything here is a pure function of its inputs, with a
// fixed summation order. Callers that parallelize a reduction must partition on
// something independent of the thread count -- per word, per document -- and
// combine in index order, never per chunk.

#pragma once

#include <Rmath.h>   // R::digamma: called only on the main thread
#include <vector>
#include <cstddef>
#include <cmath>
#include <algorithm>

namespace warp {

// Settled by the user's spec: stop when the largest relative change is below
// 1e-6, or after 20 inner iterations.
constexpr double kMinkaTol      = 1e-6;
constexpr int    kMinkaMaxIter  = 20;

// alpha_k = 0 is absorbing under the update -- its numerator is then 0 for
// ever -- so alpha is floored. 1e-6 keeps a topic recoverable: if any document
// gives it a single token, the numerator picks up a 1/alpha_k = 1e6 term and
// the next update pulls it straight back up.
constexpr double kAlphaFloor    = 1e-6;

// psi(n + a) - psi(a) for integer n >= 0. Exact reciprocal sum when n is small,
// where it is both cheaper than two digamma calls and free of cancellation.
inline double digamma_diff(double n, double a) {
  if (n <= 0.0) return 0.0;
  if (n <= 16.0) {
    double s = 0.0;
    const int ni = static_cast<int>(n);
    for (int i = 0; i < ni; i++) s += 1.0 / (a + i);
    return s;
  }
  return R::digamma(n + a) - R::digamma(a);
}


// Histograms for the alpha update, built once per update from Cd.
//
// topic_hist[k][n] = number of documents with n_dk == n (index 0 unused), sized
// to that topic's own maximum, so a rare topic costs little. len_hist[n] =
// number of documents of length n.
struct AlphaHistograms {
  std::vector<std::vector<long>> topic_hist;
  std::vector<long>              len_hist;
};

// Cd is D x K, document-major (Cd[d * K + k]); doc_len holds N_d.
template <typename CountT, typename LenT>
AlphaHistograms build_alpha_histograms(const CountT* Cd,
                                       const LenT* doc_len,
                                       std::size_t D, std::size_t K) {
  AlphaHistograms h;
  std::vector<std::size_t> max_k(K, 0);
  std::size_t max_len = 0;
  for (std::size_t d = 0; d < D; d++) {
    max_len = std::max<std::size_t>(max_len, static_cast<std::size_t>(doc_len[d]));
    const CountT* row = Cd + d * K;
    for (std::size_t k = 0; k < K; k++)
      max_k[k] = std::max<std::size_t>(max_k[k], static_cast<std::size_t>(row[k]));
  }
  h.topic_hist.resize(K);
  for (std::size_t k = 0; k < K; k++) h.topic_hist[k].assign(max_k[k] + 1, 0);
  h.len_hist.assign(max_len + 1, 0);
  for (std::size_t d = 0; d < D; d++) {
    if (doc_len[d] == 0) continue;
    h.len_hist[static_cast<std::size_t>(doc_len[d])]++;
    const CountT* row = Cd + d * K;
    for (std::size_t k = 0; k < K; k++)
      if (row[k] > 0) h.topic_hist[k][static_cast<std::size_t>(row[k])]++;
  }
  return h;
}

// sum_n hist[n] * (psi(n + a) - psi(a)), by the cumulative reciprocal sum.
inline double hist_digamma_sum(const std::vector<long>& hist, double a) {
  double total = 0.0, diff = 0.0;
  for (std::size_t n = 1; n < hist.size(); n++) {
    diff += 1.0 / (a + static_cast<double>(n - 1));
    if (hist[n] != 0) total += static_cast<double>(hist[n]) * diff;
  }
  return total;
}

// One Minka alpha update, iterated to convergence. alpha is updated in place.
// Returns the number of inner iterations run.
inline int minka_alpha(const AlphaHistograms& h, std::vector<double>& alpha,
                       double floor_value = kAlphaFloor) {
  const std::size_t K = alpha.size();
  int it = 0;
  for (; it < kMinkaMaxIter; it++) {
    double alpha0 = 0.0;
    for (std::size_t k = 0; k < K; k++) alpha0 += alpha[k];

    const double denom = hist_digamma_sum(h.len_hist, alpha0);
    if (!(denom > 0.0)) return it;  // no tokens at all: nothing to estimate

    double max_rel = 0.0;
    for (std::size_t k = 0; k < K; k++) {
      const double old = alpha[k];
      const double num = hist_digamma_sum(h.topic_hist[k], old);
      const double upd = std::max(floor_value, old * num / denom);
      alpha[k] = upd;
      max_rel = std::max(max_rel, std::fabs(upd - old) / old);
    }
    if (max_rel < kMinkaTol) { it++; break; }
  }
  return it;
}


// One Minka eta-magnitude update, iterated to convergence.
//
//   numer(s) = sum over estimated topics k, nonzero Cv[v][k]:
//                m_kv * (psi(n_kv + s m_kv) - psi(s m_kv))
//   denom(s) = sum over estimated topics k: psi(n_k + s) - psi(s)
//
// `shape(v, k)` returns m_kv; `flat` says every m_kv equals 1/V, which enables
// the histogram path. Cv is V x K word-major. Returns the new s.
//
// The non-flat numerator is accumulated per word into `per_word`, then summed in
// word order, so the result is independent of how a caller might parallelize
// the per-word loop (here it runs serially on the main thread).
template <typename ShapeFn>
double minka_eta_magnitude(const int* Cv, const long* Ck,
                           std::size_t V, std::size_t K,
                           const std::vector<bool>& estimate,
                           ShapeFn shape, bool flat, double s) {
  if (!(s > 0.0)) return s;

  // Count histogram for the flat path: every nonzero count in an estimated
  // topic, regardless of word.
  std::vector<long> hist;
  if (flat) {
    std::size_t max_n = 0;
    for (std::size_t v = 0; v < V; v++)
      for (std::size_t k = 0; k < K; k++)
        if (estimate[k]) max_n = std::max<std::size_t>(max_n, static_cast<std::size_t>(Cv[v * K + k]));
    hist.assign(max_n + 1, 0);
    for (std::size_t v = 0; v < V; v++)
      for (std::size_t k = 0; k < K; k++)
        if (estimate[k] && Cv[v * K + k] > 0) hist[static_cast<std::size_t>(Cv[v * K + k])]++;
  }

  std::vector<double> per_word(flat ? 0 : V, 0.0);

  for (int it = 0; it < kMinkaMaxIter; it++) {
    double denom = 0.0;
    for (std::size_t k = 0; k < K; k++)
      if (estimate[k]) denom += digamma_diff(static_cast<double>(Ck[k]), s);
    if (!(denom > 0.0)) return s;  // the estimated topics hold no tokens

    double numer = 0.0;
    if (flat) {
      const double m = 1.0 / static_cast<double>(V);
      numer = m * hist_digamma_sum(hist, s * m);
    } else {
      for (std::size_t v = 0; v < V; v++) {
        double acc = 0.0;
        const int* cv = Cv + v * K;
        for (std::size_t k = 0; k < K; k++) {
          if (!estimate[k] || cv[k] == 0) continue;
          const double m = shape(v, k);
          if (m <= 0.0) continue;
          acc += m * digamma_diff(static_cast<double>(cv[k]), s * m);
        }
        per_word[v] = acc;
      }
      for (std::size_t v = 0; v < V; v++) numer += per_word[v];
    }

    const double upd = s * numer / denom;
    if (!(upd > 0.0) || !std::isfinite(upd)) return s;
    const double rel = std::fabs(upd - s) / s;
    s = upd;
    if (rel < kMinkaTol) break;
  }
  return s;
}

}  // namespace warp
