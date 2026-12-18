// warp_hyper_shim.cpp --- expose the Minka estimators to R, for testing only
//
// The engine calls warp_hyper.h on counts it samples, so a test of the engine
// alone cannot tell an estimator bug from a sampler effect. This shim runs
// the same functions on counts the caller supplies -- for example the TRUE
// counts of a simulated corpus -- so they can be compared with an independent
// R implementation on identical input.

#include <Rcpp.h>
#include <vector>
#include "warp_hyper.h"

using namespace Rcpp;

//' Run the engine's Minka estimators on supplied counts (testing only)
//' @keywords internal
//' @param Cd IntegerMatrix, documents by topics
//' @param alpha NumericVector, starting alpha
//' @param Cv IntegerMatrix, words by topics
//' @param shape NumericMatrix, topics by words, rows summing to 1; a 0 x 0
//'   matrix means a flat shape (1 / V everywhere)
//' @param s double, starting eta magnitude
//' @param estimate LogicalVector, which topics' magnitude is estimated
//' @param rho NumericVector, each topic's relative weight in the pooled
//'   magnitude (topic k's prior total is s * rho_k); NULL means all ones
//' @return list with the updated \code{alpha}, the updated magnitude \code{s},
//'   the inner iterations each update used, and whether the magnitude stopped
//'   at a bound
// [[Rcpp::export]]
Rcpp::List minka_estimators_cpp(const IntegerMatrix& Cd,
                                const NumericVector& alpha,
                                const IntegerMatrix& Cv,
                                const NumericMatrix& shape,
                                double s,
                                const LogicalVector& estimate,
                                Rcpp::Nullable<Rcpp::NumericVector> rho = R_NilValue) {
  const std::size_t D = Cd.nrow(), K = Cd.ncol(), V = Cv.nrow();

  // The engine's layouts: Cd document-major, Cv word-major.
  std::vector<int> cd(D * K), cv(V * K);
  std::vector<long> doc_len(D, 0), ck(K, 0);
  for (std::size_t d = 0; d < D; d++)
    for (std::size_t k = 0; k < K; k++) {
      cd[d * K + k] = Cd(d, k);
      doc_len[d] += Cd(d, k);
    }
  for (std::size_t v = 0; v < V; v++)
    for (std::size_t k = 0; k < K; k++) {
      cv[v * K + k] = Cv(v, k);
      ck[k] += Cv(v, k);
    }

  std::vector<double> a(alpha.begin(), alpha.end());
  const warp::AlphaHistograms h =
      warp::build_alpha_histograms(cd.data(), doc_len.data(), D, K);
  const int inner = warp::minka_alpha(h, a);

  std::vector<bool> est(K);
  for (std::size_t k = 0; k < K; k++) est[k] = (estimate[k] == TRUE);

  // NULL rho means all ones. With rho given, the estimator's weight is
  // rho_k * shape[k, v], as the engine passes it.
  const bool flat = shape.nrow() == 0;
  const double* sp = flat ? nullptr : shape.begin();
  std::vector<double> rv;
  if (rho.isNotNull()) {
    Rcpp::NumericVector r0(rho);
    rv.assign(r0.begin(), r0.end());
  }
  const double* rp = rv.empty() ? nullptr : rv.data();
  const warp::EtaMagnitudeResult r = warp::minka_eta_magnitude(
      cv.data(), ck.data(), V, K, est,
      [sp, rp, K](std::size_t v, std::size_t k) {
        return rp ? rp[k] * sp[v * K + k] : sp[v * K + k];
      },
      flat, s, warp::SerialWords{V}, 1, rp);

  return List::create(_["alpha"] = a, _["s"] = r.s, _["alpha_inner"] = inner,
                      _["eta_inner"] = r.iterations,
                      _["eta_at_bound"] = r.at_bound);
}

//' Local digamma and trigamma, as the engine uses them (testing only)
//' @keywords internal
//' @param x NumericVector of positive values
//' @return list with \code{digamma} and \code{trigamma} of \code{x}
// [[Rcpp::export]]
Rcpp::List warp_polygamma_cpp(const NumericVector& x) {
  NumericVector d(x.size()), t(x.size());
  for (R_xlen_t i = 0; i < x.size(); i++) {
    d[i] = warp::digamma_pos(x[i]);
    t[i] = warp::trigamma_pos(x[i]);
  }
  return List::create(_["digamma"] = d, _["trigamma"] = t);
}
