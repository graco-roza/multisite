#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
using namespace Rcpp;

// Sort the members of each combination so that duplicated unordered sets are recognisable.
// [[Rcpp::export]]
IntegerMatrix st6_sort_rows(IntegerMatrix x) {
  IntegerMatrix out = clone(x);
  std::vector<int> v(x.ncol());
  for (int i = 0; i < x.nrow(); ++i) {
    for (int j = 0; j < x.ncol(); ++j) v[j] = x(i, j);
    std::sort(v.begin(), v.end());
    for (int j = 0; j < x.ncol(); ++j) out(i, j) = v[j];
  }
  return out;
}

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

// [[Rcpp::export]]
NumericMatrix st6_configuration_cpp(IntegerMatrix idx, IntegerVector site, NumericVector time,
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

// Native mean pairwise spline spread, split by the configuration of each constituent pair.
// [[Rcpp::export]]
NumericMatrix st6_spread_cpp(NumericMatrix B, IntegerMatrix idx, IntegerVector site, NumericVector time) {
  const int n = idx.nrow(), q = idx.ncol(), h = B.ncol();
  const double pairs = q * (q - 1) / 2.0;
  NumericMatrix out(n, 3 * h);
  for (int i = 0; i < n; ++i)
    for (int a = 0; a < q; ++a) for (int b = a + 1; b < q; ++b) {
      const int u = idx(i, a) - 1, v = idx(i, b) - 1;
      const int c = time[u] == time[v] ? 0 : (site[u] == site[v] ? 1 : 2);
      for (int j = 0; j < h; ++j) out(i, c * h + j) += std::fabs(B(u, j) - B(v, j)) / pairs;
    }
  return out;
}

struct Entry { int taxon; double share; };

// x: positive occurrence weights per observation. Relative shares are closed here when use_abundance.
// [[Rcpp::export]]
NumericMatrix st6_diversity_cpp(NumericMatrix x, IntegerMatrix idx, bool use_abundance,
                                IntegerMatrix dominant) {
  const int N = x.nrow(), S = x.ncol(), n = idx.nrow(), q = idx.ncol();
  const bool dom = dominant.nrow() > 0;
  std::vector<std::vector<Entry>> sample(N);
  std::vector<char> needed(N, 0);
  for (int j = 0; j < q; ++j) for (int i = 0; i < n; ++i) needed[idx(i, j) - 1] = 1;
  std::vector<double> total(N, 0);
  for (int s = 0; s < S; ++s) for (int i = 0; i < N; ++i)
    if (needed[i] && x(i, s) > 0) { sample[i].push_back({s, x(i, s)}); total[i] += x(i, s); }
  if (use_abundance) for (int i = 0; i < N; ++i) for (auto& e : sample[i]) e.share /= total[i];
  std::vector<int> count(S, 0), dcount(S, 0), touched;
  std::vector<double> sum(S, 0), mn(S, R_PosInf);
  NumericMatrix out(n, 10);
  std::fill(out.begin(), out.end(), NA_REAL);
  for (int i = 0; i < n; ++i) {
    double rich = 0, least = R_PosInf, dmean = 0;
    bool defined = true;
    touched.clear();
    for (int j = 0; j < q; ++j) {
      const int id = idx(i, j) - 1;
      const auto& a = sample[id];
      rich += a.size();
      least = std::min(least, double(a.size()));
      defined &= !a.empty();
      for (const auto& e : a) {
        if (count[e.taxon]++ == 0) touched.push_back(e.taxon);
        sum[e.taxon] += e.share;
        mn[e.taxon] = std::min(mn[e.taxon], e.share);
        if (dom && dominant(id, e.taxon)) { ++dcount[e.taxon]; ++dmean; }
      }
    }
    rich /= q; dmean /= q;
    double shared = 0, za = 0, occ = 0, num = 0, zd = 0;
    for (int s : touched) {
      const bool h = count[s] == q;
      shared += h;
      if (h) za += mn[s];
      occ += (double(count[s]) / q - h) * mn[s];
      num += std::max(0.0, sum[s] - count[s] * mn[s]) / q;
      zd += dcount[s] == q;
      count[s] = dcount[s] = 0; sum[s] = 0; mn[s] = R_PosInf;
    }
    out(i, 0) = shared; out(i, 1) = rich; out(i, 2) = least;
    if (rich > 0) out(i, 3) = 1 - shared / rich;
    if (least > 0) { out(i, 4) = 1 - shared / least; out(i, 5) = out(i, 3) - out(i, 4); }
    if (use_abundance && defined) { out(i, 6) = 1 - za; out(i, 7) = occ; out(i, 8) = num; }
    if (dom && dmean > 0) out(i, 9) = 1 - zd / dmean;
  }
  colnames(out) = CharacterVector::create("zeta", "richness_mean", "richness_min", "incidence",
    "turnover", "nestedness", "abundance", "occupancy", "numerical", "dominance");
  return out;
}
