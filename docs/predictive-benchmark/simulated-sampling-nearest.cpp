#define ACCELERATE_NEW_LAPACK
#include <vecLib/cblas.h>
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

// Blocked exact Euclidean nearest neighbours for dense, high-dimensional
// simulated designs on macOS. Check near ties in the original coordinates.
// [[Rcpp::export]]
Rcpp::List sampling_nearest_blas(Rcpp::NumericMatrix points, Rcpp::NumericMatrix queries) {
  const int n = points.nrow(), m = queries.nrow(), p = points.ncol();
  const int block = std::max(1, std::min(128, 2000000 / n));
  std::vector<double> norm(n, 0.0), work(static_cast<size_t>(n) * block);
  Rcpp::NumericVector distance(m);
  Rcpp::IntegerVector index(m);
  for (int j = 0; j < p; ++j) {
    for (int i = 0; i < n; ++i) norm[i] += points(i, j) * points(i, j);
  }
  const double max_norm = *std::max_element(norm.begin(), norm.end());
  for (int first = 0; first < m; first += block) {
    Rcpp::checkUserInterrupt();
    const int width = std::min(block, m - first);
    cblas_dgemm(CblasColMajor, CblasNoTrans, CblasTrans, n, width, p,
                -2.0, points.begin(), n, queries.begin() + first, m,
                0.0, work.data(), n);
    for (int j = 0; j < width; ++j) {
      const int query = first + j;
      const double* product = work.data() + static_cast<size_t>(j) * n;
      double minimum = std::numeric_limits<double>::infinity(), query_norm = 0.0;
      for (int c = 0; c < p; ++c) query_norm += queries(query, c) * queries(query, c);
      for (int i = 0; i < n; ++i) minimum = std::min(minimum, product[i] + norm[i]);
      const double guard = 32.0 * p * std::numeric_limits<double>::epsilon() *
                           (1.0 + max_norm + query_norm);
      double best = std::numeric_limits<double>::infinity();
      for (int i = 0; i < n; ++i) {
        if (product[i] + norm[i] > minimum + guard) continue;
        double squared = 0.0;
        for (int c = 0; c < p; ++c) {
          const double delta = points(i, c) - queries(query, c);
          squared += delta * delta;
        }
        if (squared < best) {
          best = squared;
          index[query] = i + 1;
        }
      }
      distance[query] = std::sqrt(best);
    }
  }
  return Rcpp::List::create(Rcpp::Named("index") = index, Rcpp::Named("distance") = distance);
}
