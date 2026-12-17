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
// The eta magnitude is NOT solved by that fixed point but by a safeguarded
// Newton iteration on the same stationarity equation, A(s) = B(s), where A and
// B are the numerator and denominator above (see minka_eta_magnitude). Both
// converge to the same s. Measured on 5M-token corpora, the fixed point needed
// 11-17 inner iterations in tidylda() and hit the 20-iteration cap on every
// update in refit(); Newton needs a handful. Alpha keeps MALLET's fixed point:
// its estimator costs about 0.1 ms.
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

#include <vector>
#include <cstddef>
#include <cmath>
#include <algorithm>
#include <limits>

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

// Digamma and trigamma, local and thread-safe. R's nmath versions are plain C
// but can reach R's warning machinery on edge cases, which must never happen
// on a worker thread; these touch nothing but their argument. Recurrence up to
// x >= 10, then the asymptotic series, whose first omitted term there is below
// 1e-15 relative. Arguments here are always positive (a prior entry, or one
// plus a count).
inline double digamma_pos(double x) {
  double r = 0.0;
  while (x < 10.0) { r -= 1.0 / x; x += 1.0; }
  const double f = 1.0 / (x * x);
  // B_2k / (2k) for k = 1..6: 1/12, 1/120, 1/252, 1/240, 1/132, 691/32760
  const double series =
      f * (1.0 / 12 - f * (1.0 / 120 - f * (1.0 / 252 - f * (1.0 / 240 -
      f * (1.0 / 132 - f * (691.0 / 32760))))));
  return r + std::log(x) - 0.5 / x - series;
}

inline double trigamma_pos(double x) {
  double r = 0.0;
  while (x < 10.0) { r += 1.0 / (x * x); x += 1.0; }
  const double f = 1.0 / (x * x);
  // 1/x + 1/(2x^2) + sum_k B_2k / x^(2k+1), B_2k = 1/6, -1/30, 1/42, -1/30,
  // 5/66, -691/2730, 7/6
  const double series =
      (1.0 / 6 - f * (1.0 / 30 - f * (1.0 / 42 - f * (1.0 / 30 -
      f * (5.0 / 66 - f * (691.0 / 2730 - f * (7.0 / 6))))))) / (x * x * x);
  return r + 1.0 / x + 0.5 * f + series;
}

// psi(n + a) - psi(a) and psi'(a) - psi'(n + a) for integer n >= 0. Both come
// from the same reciprocal sum, sum 1/(a+i) and sum 1/(a+i)^2, exact and free
// of cancellation for small n, so the Newton update gets its second
// derivative almost free.
inline void digamma_trigamma_diff(double n, double a, double& d1, double& d2) {
  d1 = 0.0; d2 = 0.0;
  if (n <= 0.0) return;
  if (n <= 16.0) {
    const int ni = static_cast<int>(n);
    for (int i = 0; i < ni; i++) {
      const double r = 1.0 / (a + i);
      d1 += r;
      d2 += r * r;
    }
    return;
  }
  d1 = digamma_pos(n + a) - digamma_pos(a);
  d2 = trigamma_pos(a) - trigamma_pos(n + a);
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


// The eta-magnitude estimate: s maximizing the Dirichlet-multinomial
// likelihood of the estimated topics' counts, with topic k's prior
// eta_k = s rho_k m_k. The shape m_k (summing to one) and the relative weight
// rho_k are fixed; only s moves. The caller sets rho_k to topic k's original
// row total over the mean of those totals, so the update scales the supplied
// eta by ONE MULTIPLIER and topics keep their relative strengths -- which is
// what an expert-seeded matrix prior means (D25). When every row has the same
// total, rho is null (all ones) and this is the plain pooled-precision update.
// Writing w_kv = rho_k m_kv, the weight `shape(v, k)` must return:
//
//   A(s)  = sum over estimated k, nonzero n_kv:  w_kv [psi(n_kv + s w_kv) - psi(s w_kv)]
//   B(s)  = sum over estimated k:                rho_k [psi(n_k + s rho_k) - psi(s rho_k)]
//   g(s)  = A(s) - B(s)          (the derivative of the log likelihood in s)
//   g'(s) = -sum w_kv^2 [psi'(s w_kv) - psi'(n_kv + s w_kv)]
//           + sum_k rho_k^2 [psi'(s rho_k) - psi'(n_k + s rho_k)]
//
// Minka's fixed point s <- s A/B stops where g = 0; so does this. Newton runs in
// u = log s (s stays positive; Minka's advice for precision parameters):
// u <- u - g / (s g'). It is safeguarded with a bracket: g > 0 means the root
// lies above, g < 0 below. Once the root is bracketed on both sides, a Newton
// step that leaves the bracket is replaced by bisection. Before that, steps are
// capped at a factor of 10; where g' >= 0 (not locally concave, as far from
// the root) a factor-of-10 step toward the root replaces Newton; and if
// Newton's steps stop shrinking, the step doubles. The fixed point is no use
// as a fallback: far from the root it moves s by a tiny fraction per step.
//
// BOUNDS. s is kept in [kEtaMagMin, s_max], s_max = max(kEtaMagMaxPerToken *
// tokens in the estimated topics, starting s). If the estimated topics' counts
// are no more spread out than multinomial draws from their shapes, g stays
// positive for every s: the likelihood keeps rising toward infinity, and the
// prior should pin the topics to their shapes. Past s_max the prior outweighs
// the data ten thousand to one and the likelihood is flat to machine precision,
// so s stops there and at_bound reports it, for the caller to tell the user.
//
// Convergence: |change in u| < kMinkaTol (a relative change in s), or
// kMinkaMaxIter iterations. The rule is the same as for alpha; quadratic
// convergence makes the final error far smaller than the tolerance.
//
// WHICH TERMS. Cv is V x K word-major. With every topic estimated (tidylda()),
// the nonzeros are read straight from Cv on each iteration. With some topics
// estimated (refit(): only the added ones), the few relevant nonzeros are
// collected once into a compact list first: scanning all of Cv on each
// iteration to find them cost more than the arithmetic. `shape(v, k)` returns
// w_kv; `flat` says every w_kv is 1/V (scalar eta, rho null), which allows MALLET's histogram trick
// (one histogram of the counts, cumulative reciprocal sums). The per-word
// loops run in parallel through `run_words`; see PARALLELISM below.
constexpr double kEtaMagMin          = 1e-6;
constexpr double kEtaMagMaxPerToken  = 1e4;

struct EtaMagnitudeResult {
  double s;
  int    iterations;
  bool   at_bound;   // stopped at a bound with g pushing past it
};

// PARALLELISM. Every per-word loop below goes through `run_words`, called as
// run_words(fn) and expected to call fn(c, v_lo, v_hi) once for each of
// `n_chunks` contiguous word ranges that together cover [0, V) -- in any
// order, on any thread. Each call writes only to its own words' slots (or to
// chunk c's own histogram), and every reduction happens afterwards, serially,
// in word (or chunk) order. Integer partial results (histograms, counts) are
// exact however they are split. So the result is identical for any chunking,
// including SerialWords below, and therefore for any thread count (D12).
// Below this many V x K entries the engine runs the estimator serially.
constexpr std::size_t kHyperParallelMin = std::size_t(1) << 20;

struct SerialWords {
  std::size_t V;
  template <typename F> void operator()(F&& fn) const { fn(0, std::size_t(0), V); }
};

template <typename ShapeFn, typename RunWords>
EtaMagnitudeResult minka_eta_magnitude(const int* Cv, const long* Ck,
                                       std::size_t V, std::size_t K,
                                       const std::vector<bool>& estimate,
                                       ShapeFn shape, bool flat, double s,
                                       RunWords run_words, std::size_t n_chunks,
                                       const double* rho = nullptr) {
  EtaMagnitudeResult res{s, 0, false};
  if (!(s > 0.0) || !std::isfinite(s)) return res;

  double n_tokens = 0.0;
  std::size_t n_est = 0;
  for (std::size_t k = 0; k < K; k++)
    if (estimate[k]) { n_tokens += static_cast<double>(Ck[k]); n_est++; }
  if (!(n_tokens > 0.0)) return res;  // the estimated topics hold no tokens

  // Flat shape: one histogram of every nonzero count in an estimated topic,
  // built per chunk and merged in chunk order.
  std::vector<long> hist;
  if (flat) {
    std::vector<std::vector<long>> part(n_chunks);
    run_words([&](std::size_t c, std::size_t lo, std::size_t hi) {
      std::vector<long>& h = part[c];
      for (std::size_t v = lo; v < hi; v++) {
        const int* cv = Cv + v * K;
        for (std::size_t k = 0; k < K; k++) {
          if (!estimate[k] || cv[k] == 0) continue;
          const std::size_t n = static_cast<std::size_t>(cv[k]);
          if (n >= h.size()) h.resize(n + 1, 0);
          h[n]++;
        }
      }
    });
    std::size_t len = 0;
    for (const auto& h : part) len = std::max(len, h.size());
    hist.assign(len, 0);
    for (const auto& h : part)
      for (std::size_t n = 0; n < h.size(); n++) hist[n] += h[n];
  }

  // Partial mask, non-flat shape: compact list of the relevant nonzeros, in
  // word order, with offsets per word. Two passes: count per word, prefix sum,
  // fill -- each word writes only its own slots.
  const bool compact = !flat && n_est < K;
  std::vector<std::size_t> word_start;
  std::vector<int> term_n;
  std::vector<double> term_m;
  if (compact) {
    word_start.assign(V + 1, 0);
    run_words([&](std::size_t, std::size_t lo, std::size_t hi) {
      for (std::size_t v = lo; v < hi; v++) {
        const int* cv = Cv + v * K;
        std::size_t n = 0;
        for (std::size_t k = 0; k < K; k++)
          if (estimate[k] && cv[k] != 0 && shape(v, k) > 0.0) n++;
        word_start[v + 1] = n;
      }
    });
    for (std::size_t v = 0; v < V; v++) word_start[v + 1] += word_start[v];
    term_n.resize(word_start[V]);
    term_m.resize(word_start[V]);
    run_words([&](std::size_t, std::size_t lo, std::size_t hi) {
      for (std::size_t v = lo; v < hi; v++) {
        const int* cv = Cv + v * K;
        std::size_t j = word_start[v];
        for (std::size_t k = 0; k < K; k++) {
          if (!estimate[k] || cv[k] == 0) continue;
          const double m = shape(v, k);
          if (m <= 0.0) continue;
          term_n[j] = cv[k];
          term_m[j] = m;
          j++;
        }
      }
    });
  }

  std::vector<double> per_word_a(flat ? 0 : V), per_word_h(flat ? 0 : V);

  // A(s) and the A part of g'(s), i.e. -sum m^2 [psi'(sm) - psi'(n+sm)].
  auto eval_a = [&](double s_now, double& A, double& Ap) {
    A = 0.0; Ap = 0.0;
    if (flat) {
      // Serial: O(max count), independent of V.
      const double m = 1.0 / static_cast<double>(V), a = s_now * m;
      double c1 = 0.0, c2 = 0.0, t1 = 0.0, t2 = 0.0;
      for (std::size_t n = 1; n < hist.size(); n++) {
        const double r = 1.0 / (a + static_cast<double>(n - 1));
        c1 += r; c2 += r * r;
        if (hist[n] != 0) {
          t1 += static_cast<double>(hist[n]) * c1;
          t2 += static_cast<double>(hist[n]) * c2;
        }
      }
      A = m * t1; Ap = -m * m * t2;
      return;
    }
    run_words([&](std::size_t, std::size_t lo, std::size_t hi) {
      for (std::size_t v = lo; v < hi; v++) {
        double acc1 = 0.0, acc2 = 0.0, d1, d2;
        if (compact) {
          for (std::size_t j = word_start[v]; j < word_start[v + 1]; j++) {
            const double m = term_m[j];
            digamma_trigamma_diff(static_cast<double>(term_n[j]), s_now * m, d1, d2);
            acc1 += m * d1; acc2 += m * m * d2;
          }
        } else {
          const int* cv = Cv + v * K;
          for (std::size_t k = 0; k < K; k++) {
            if (!estimate[k] || cv[k] == 0) continue;
            const double m = shape(v, k);
            if (m <= 0.0) continue;
            digamma_trigamma_diff(static_cast<double>(cv[k]), s_now * m, d1, d2);
            acc1 += m * d1; acc2 += m * m * d2;
          }
        }
        per_word_a[v] = acc1; per_word_h[v] = acc2;
      }
    });
    for (std::size_t v = 0; v < V; v++) { A += per_word_a[v]; Ap -= per_word_h[v]; }
  };

  const double u_min = std::log(kEtaMagMin);
  const double u_max = std::log(std::max(kEtaMagMaxPerToken * n_tokens, s));
  const double max_step = std::log(10.0);
  const double inf = std::numeric_limits<double>::infinity();

  double u = std::min(u_max, std::max(u_min, std::log(s)));
  double lo = -inf, hi = inf;
  double g = 0.0;
  double prev_step = 0.0;

  int it = 0;
  for (; it < kMinkaMaxIter; it++) {
    const double s_now = std::exp(u);
    double A, Ap;
    eval_a(s_now, A, Ap);
    double B = 0.0, Bp = 0.0;
    for (std::size_t k = 0; k < K; k++) {
      if (!estimate[k]) continue;
      // With rho_k = 1 (rho == nullptr) every product below is exact, so this
      // is bit-for-bit the unweighted update.
      const double rk = rho ? rho[k] : 1.0;
      if (!(rk > 0.0)) continue;   // an all-zero prior row: nothing to scale
      double d1, d2;
      digamma_trigamma_diff(static_cast<double>(Ck[k]), s_now * rk, d1, d2);
      B += rk * d1; Bp += rk * rk * d2;   // g' gets +sum rho^2 [psi'(s rho) - psi'(n_k + s rho)]
    }
    g = A - B;
    const double gp = Ap + Bp;
    if (!std::isfinite(g) || !std::isfinite(gp)) break;
    if (g == 0.0) { it++; break; }
    if (g > 0.0) lo = u; else hi = u;

    // Newton's step, where it is valid: g' < 0 (locally concave), so the step
    // points the way g says the root lies.
    const double dir = (g > 0.0) ? 1.0 : -1.0;
    const bool bracketed = std::isfinite(lo) && std::isfinite(hi);
    double step = (gp < 0.0) ? -g / (s_now * gp) : inf;
    double u_new;
    if (bracketed) {
      u_new = u + step;
      if (!std::isfinite(u_new) || !(u_new > lo && u_new < hi))
        u_new = 0.5 * (lo + hi);  // bisection
    } else {
      // Still searching for the far side of the root. Without a valid Newton
      // step, move a factor of 10 toward it. With one, take it -- unless the
      // steps have stopped shrinking (Newton converges quadratically, so they
      // shrink fast near a root; steady steps mean g is decaying toward an
      // unbounded maximum), and then double the previous step instead.
      if (!std::isfinite(step)) {
        step = dir * max_step;
      } else if (prev_step * dir > 0.0 && std::fabs(step) >= 0.5 * std::fabs(prev_step)) {
        step = dir * std::max(std::fabs(step), 2.0 * std::fabs(prev_step));
      }
      step = dir * std::min(std::fabs(step), max_step);
      u_new = u + step;
    }
    u_new = std::min(u_max, std::max(u_min, u_new));
    const double change = std::fabs(u_new - u);
    prev_step = u_new - u;
    u = u_new;
    if (change < kMinkaTol) { it++; break; }
  }

  res.s = std::exp(u);
  res.iterations = it;
  res.at_bound = (u >= u_max && g > 0.0) || (u <= u_min && g < 0.0);
  return res;
}

}  // namespace warp
