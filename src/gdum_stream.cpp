#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

using namespace Rcpp;

namespace {
// The feature of a group is the average site position plus the average
// pairwise environmental contrast. Geographic splines act on mean distance.
class StreamDesign {
public:
  const IntegerMatrix groups;
  const NumericMatrix pair, site;
  const NumericVector geo;
  const int k, pairs, n, p, q, dimension;
  const double pair_weight, site_weight;
  std::vector<int> sites, pair_ids;

  explicit StreamDesign(const List& design) :
    groups(design["idx"]), pair(design["pair"]), site(design["site"]), geo(design["distance"]),
    k(groups.ncol()), pairs(k * (k - 1) / 2), n(groups.nrow()),
    p(pair.nrow()), q(site.nrow()), dimension(1 + p + q + (geo.size() ? 3 : 0)),
    pair_weight(1.0 / pairs), site_weight(1.0 / k), sites(k), pair_ids(pairs) {}

  void group(int i, double* g) {
    for (int j = 0; j < k; ++j) sites[j] = groups(i, j) - 1;
    int at = 0;
    for (int j = 0; j < k; ++j) {
      for (int l = 0; l < j; ++l) {
        int upper = std::max(sites[j], sites[l]);
        // The fit uses compact pair tables only for moderate site pools.
        pair_ids[at++] = upper * (upper - 1) / 2 + std::min(sites[j], sites[l]);
      }
    }
    if (geo.size()) {
      double z = 0;
      for (int j : pair_ids) z += geo[j];
      z = std::max(0.0, std::min(1.0, z * pair_weight));
      double z2 = z*z;
      // Integrated degree-two Bernstein basis on [0, 1].
      g[0] = z * (3 - 3*z + z2);
      g[1] = z2 * (3 - 2*z);
      g[2] = z2 * z;
    }
  }

  void features(double* out, const double* g) const {
    out[0] = 1;
    std::fill(out + 1, out + dimension, 0);
    for (int id : pair_ids) {
      const double* row = pair.begin() + static_cast<std::size_t>(id) * p;
      for (int j = 0; j < p; ++j) out[j + 1] += row[j];
    }
    for (int j = 0; j < p; ++j) out[j + 1] *= pair_weight;
    int start = 1 + p;
    if (geo.size()) {
      std::copy(g, g + 3, out + start);
      start += 3;
    }
    for (int id : sites) {
      const double* row = site.begin() + static_cast<std::size_t>(id) * q;
      for (int j = 0; j < q; ++j) out[start + j] += row[j];
    }
    for (int j = 0; j < q; ++j) out[start + j] *= site_weight;
  }
};

double dot(const double* x, const double* b, int n) {
  double z = 0;
  for (int i = 0; i < n; ++i) z += x[i] * b[i];
  return z;
}
}

// [[Rcpp::export]]
IntegerMatrix gdum_pairs_cpp(int n) {
  IntegerMatrix pairs(no_init(n * (n - 1) / 2, 2));
  int at = 0;
  for (int j = 2; j <= n; ++j) {
    for (int i = 1; i < j; ++i) {
      pairs(at, 0) = i;
      pairs(at++, 1) = j;
    }
  }
  return pairs;
}

// [[Rcpp::export]]
List gdum_stream_scale_cpp(List parts, NumericVector w) {
  StreamDesign design(parts);
  NumericVector centre(design.dimension), variance(design.dimension);
  std::vector<double> x(design.dimension);
  double g[3], total = 0;
  for (int i = 0; i < design.n; ++i) {
    if ((i & 65535) == 0) checkUserInterrupt();
    if (w[i] == 0) continue;
    design.group(i, g);
    design.features(x.data(), g);
    total += w[i];
    double ratio = w[i] / total;
    // Weighted online variance retains accuracy for near-constant columns.
    for (int j = 1; j < design.dimension; ++j) {
      double old_delta = x[j] - centre[j];
      centre[j] += ratio * old_delta;
      variance[j] += w[i] * old_delta * (x[j] - centre[j]);
    }
  }
  NumericVector scale(design.dimension, 1.0);
  for (int j = 1; j < design.dimension; ++j) {
    double s = std::sqrt(std::max(variance[j] / total, 0.0));
    if (std::isfinite(s) && s >= 1e-12) scale[j] = s;
  }
  return List::create(_["centre"] = centre, _["scale"] = scale);
}

// [[Rcpp::export]]
List gdum_stream_score_cpp(List parts, NumericVector b, NumericVector y, NumericVector w,
                           int mode = 0) {
  StreamDesign design(parts);
  const int p = design.p, q = design.q;
  const bool geographic = design.geo.size() > 0;
  const int pos = 1 + p + (geographic ? 3 : 0);
  std::vector<double> eta_pair(design.pair.ncol()), eta_site(design.site.ncol());
  std::vector<double> aggregate_pair(mode == 0 ? eta_pair.size() : 0),
    aggregate_site(mode == 0 ? eta_site.size() : 0);
  for (std::size_t j = 0; j < eta_pair.size(); ++j)
    eta_pair[j] = dot(design.pair.begin() + j*p, b.begin() + 1, p) * design.pair_weight;
  for (std::size_t j = 0; j < eta_site.size(); ++j)
    eta_site[j] = dot(design.site.begin() + j*q, b.begin() + pos, q) * design.site_weight;
  NumericVector score(design.dimension);
  NumericVector prediction(no_init(mode ? design.n : 0));
  long double loss = 0;
  double g[3];
  for (int i = 0; i < design.n; ++i) {
    if ((i & 65535) == 0) checkUserInterrupt();
    if (!mode && w[i] == 0) continue;
    design.group(i, g);
    double eta = b[0];
    for (int id : design.pair_ids) eta += eta_pair[id];
    for (int id : design.sites) eta += eta_site[id];
    if (geographic) eta += dot(g, b.begin() + 1 + p, 3);
    if (mode == 1) {
      prediction[i] = eta;
      continue;
    }
    double e = std::exp(-std::abs(eta));
    double mean = eta > 0 ? 1 / (1 + e) : e / (1 + e);
    if (mode == 2) {
      prediction[i] = mean;
      continue;
    }
    loss += w[i] * (std::log1p(e) + (eta > 0 ? (1 - y[i]) * eta : -y[i] * eta));
    double err = w[i] * (mean - y[i]);
    score[0] += err;
    for (int id : design.pair_ids) aggregate_pair[id] += err * design.pair_weight;
    for (int id : design.sites) aggregate_site[id] += err * design.site_weight;
    if (geographic)
      for (int j = 0; j < 3; ++j) score[1 + p + j] += err * g[j];
  }
  if (mode) return List::create(_["prediction"] = prediction);
  for (std::size_t i = 0; i < aggregate_pair.size(); ++i) {
    const double* row = design.pair.begin() + i*p;
    for (int j = 0; j < p; ++j) score[1 + j] += aggregate_pair[i] * row[j];
  }
  for (std::size_t i = 0; i < aggregate_site.size(); ++i) {
    const double* row = design.site.begin() + i*q;
    for (int j = 0; j < q; ++j) score[pos + j] += aggregate_site[i] * row[j];
  }
  return List::create(_["loss"] = static_cast<double>(loss), _["score"] = score);
}
