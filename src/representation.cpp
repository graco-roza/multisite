#include <Rcpp.h>
#include <algorithm>
#include <vector>
using namespace Rcpp;

// Compositional summaries of each site set in one sparse pass.
// Columns: shared species, shared species in three occupancy classes,
// incidence dissimilarity, shared minimum abundance, mean abundance of species
// occurring at every site, and the sum of squared species minima.
// [[Rcpp::export]]
NumericMatrix representation_sets_cpp(const NumericMatrix& q, const IntegerVector& group,
                                      const IntegerMatrix& idx) {
  const int k = idx.ncol(), sites = q.nrow(), taxa = q.ncol();
  std::vector<std::vector<int>> present(sites);
  for (int s = 0; s < taxa; ++s)
    for (int i = 0; i < sites; ++i) if (q(i, s) > 0) present[i].push_back(s);
  NumericMatrix out(idx.nrow(), 8);
  for (int r = 0; r < idx.nrow(); ++r) {
    if ((r & 1023) == 0) checkUserInterrupt();
    // Starting from the poorest site keeps the candidate list short.
    int first = idx(r, 0) - 1;
    double richness = 0;
    for (int j = 0; j < k; ++j) {
      const int i = idx(r, j) - 1;
      richness += present[i].size();
      if (present[i].size() < present[first].size()) first = i;
    }
    for (int s : present[first]) {
      double minimum = q(first, s), sum = 0;
      int j = 0;
      for (; j < k; ++j) {
        const double value = q(idx(r, j) - 1, s);
        if (value <= 0) break;
        minimum = std::min(minimum, value);
        sum += value;
      }
      if (j < k) continue;
      out(r, 0) += 1;
      if (group[s] > 0) out(r, group[s]) += 1;
      out(r, 5) += minimum;
      out(r, 6) += sum / k;
      out(r, 7) += minimum * minimum;
    }
    out(r, 4) = 1 - out(r, 0) * k / richness;
  }
  return out;
}
