// Kernels of the spatiotemporal joint model: combination configuration and dissimilarity of arbitrary combinations of observed communities.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
using namespace Rcpp;

// Sort the members of each combination so that duplicated unordered sets are recognisable.
// [[Rcpp::export]]
IntegerMatrix zst_sort_rows(IntegerMatrix x) {
  IntegerMatrix out = clone(x);
  std::vector<int> v(x.ncol());
  for (int i = 0; i < x.nrow(); ++i) {
    for (int j = 0; j < x.ncol(); ++j) v[j] = x(i, j);
    std::sort(v.begin(), v.end());
    for (int j = 0; j < x.ncol(); ++j) out(i, j) = v[j];
  }
  return out;
}

namespace {
double geo_distance(const NumericMatrix& xy, int a, int b, bool sphere) {
  if (!sphere) {
    double d = 0;
    for (int j = 0; j < xy.ncol(); ++j) d += std::pow(xy(a, j) - xy(b, j), 2);
    return std::sqrt(d);
  }
  // Columns are latitude and longitude in degrees. Distance is in kilometres.
  const double r = M_PI / 180, p = r * xy(a, 0), q = r * xy(b, 0);
  const double s = std::pow(std::sin((q - p) / 2), 2) +
    std::cos(p) * std::cos(q) * std::pow(std::sin(r * (xy(b, 1) - xy(a, 1)) / 2), 2);
  return 2 * 6371.0088 * std::asin(std::sqrt(std::min(1.0, s)));
}

}  // namespace

// [[Rcpp::export]]
NumericMatrix zst_configuration_cpp(IntegerMatrix idx, IntegerVector site, NumericVector time,
                                    NumericMatrix xy, bool sphere) {
  const int n = idx.nrow(), q = idx.ncol();
  const double pairs = q * (q - 1) / 2.0;
  NumericMatrix out(n, 8);
  std::vector<int> s(q);
  std::vector<double> t(q);
  for (int i = 0; i < n; ++i) {
    double counts[3] = {0, 0, 0}, lag = 0, geo = 0;
    for (int a = 0; a < q; ++a) { s[a] = site[idx(i, a) - 1]; t[a] = time[idx(i, a) - 1]; }
    for (int a = 0; a < q; ++a) for (int b = a + 1; b < q; ++b) {
      const bool ss = s[a] == s[b], tt = t[a] == t[b];
      if (ss && tt) stop("A combination repeats an observation.");
      ++counts[tt ? 0 : (ss ? 1 : 2)];
      lag += std::fabs(t[a] - t[b]);
      if (xy.nrow()) geo += geo_distance(xy, idx(i, a) - 1, idx(i, b) - 1, sphere);
    }
    std::sort(s.begin(), s.end());
    std::sort(t.begin(), t.end());
    out(i, 0) = std::unique(s.begin(), s.end()) - s.begin();
    out(i, 7) = t[q - 1] - t[0];
    out(i, 1) = std::unique(t.begin(), t.end()) - t.begin();
    for (int j = 0; j < 3; ++j) out(i, 2 + j) = counts[j] / pairs;
    out(i, 5) = lag / pairs;
    out(i, 6) = xy.nrow() ? geo / pairs : NA_REAL;
  }
  colnames(out) = CharacterVector::create("k", "m", "pi_spatial", "pi_temporal", "pi_mixed",
                                          "L", "G", "duration");
  return out;
}
