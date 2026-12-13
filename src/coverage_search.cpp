#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>

namespace {
class ReferenceIndex {
  struct Node {
    int first, end, left = -1, right = -1, active;
    std::vector<double> lower, upper;
    Node(int a, int b, int q) : first(a), end(b), active(b-a),
      lower(q, std::numeric_limits<double>::infinity()),
      upper(q, -std::numeric_limits<double>::infinity()) {}
  };
  int d, q;
  std::vector<int> rows;
  std::vector<double> full, projected;
  std::vector<unsigned char> covered;
  std::vector<Node> nodes;
  double reference_max = 0;

  int build(int first, int end) {
    int id = nodes.size();
    nodes.emplace_back(first, end, q);
    for (int i = first; i < end; ++i) {
      for (int j = 0; j < q; ++j) {
        double x = projected[rows[i] * q + j];
        nodes[id].lower[j] = std::min(nodes[id].lower[j], x);
        nodes[id].upper[j] = std::max(nodes[id].upper[j], x);
      }
    }
    if (end - first <= 12) return id;
    int axis = 0;
    for (int j = 1; j < q; ++j) {
      if (nodes[id].upper[j] - nodes[id].lower[j] >
          nodes[id].upper[axis] - nodes[id].lower[axis]) axis = j;
    }
    int middle = first + (end - first) / 2;
    std::nth_element(rows.begin()+first, rows.begin()+middle, rows.begin()+end,
      [&](int i, int j) { return projected[i*q+axis] < projected[j*q+axis]; });
    int left = build(first, middle);
    int right = build(middle, end);
    nodes[id].left = left;
    nodes[id].right = right;
    return id;
  }

  void visit(int id, const double* x, const double* z, double bound, double tolerance) {
    Node& node = nodes[id];
    if (!node.active) return;
    double box = 0;
    for (int j = 0; j < q; ++j) {
      double gap = std::max(0.0, std::max(node.lower[j] - z[j], z[j] - node.upper[j]));
      box += gap * gap;
    }
    if (box > bound) return;
    if (node.left >= 0) {
      visit(node.left, x, z, bound, tolerance);
      visit(node.right, x, z, bound, tolerance);
      node.active = nodes[node.left].active + nodes[node.right].active;
      return;
    }
    for (int i = node.first; i < node.end; ++i) {
      int row = rows[i];
      if (covered[row]) continue;
      const double* candidate = projected.data() + row*q;
      double sum = 0;
      for (int j = 0; j < q; ++j) {
        double gap = candidate[j] - z[j];
        sum += gap * gap;
      }
      if (sum > bound) continue;
      const double* original = full.data() + row*d;
      sum = 0;
      for (int j = 0; j < d; ++j) {
        double gap = original[j] - x[j];
        sum += gap * gap;
      }
      if (std::sqrt(sum) / std::sqrt(static_cast<double>(d)) <= tolerance) {
        covered[row] = true;
        --node.active;
      }
    }
  }

public:
  ReferenceIndex(const Rcpp::NumericMatrix& ref, const Rcpp::NumericMatrix& projection) :
    d(ref.ncol()), q(projection.ncol()), rows(ref.nrow()),
    full(static_cast<std::size_t>(ref.nrow()) * d),
    projected(static_cast<std::size_t>(ref.nrow()) * q), covered(ref.nrow(), false) {
    std::iota(rows.begin(), rows.end(), 0);
    for (int i : rows) {
      for (int j = 0; j < d; ++j) {
        full[i*d+j] = ref(i,j);
        reference_max = std::max(reference_max, std::abs(ref(i,j)));
      }
      for (int j = 0; j < q; ++j) projected[i*q+j] = projection(i,j);
    }
    build(0, rows.size());
  }

  Rcpp::LogicalVector update(const Rcpp::NumericMatrix& sample,
      const Rcpp::NumericMatrix& projection, double tolerance) {
    int n = sample.nrow();
    std::vector<double> x(d), z(q);
    double radius = tolerance * std::sqrt(static_cast<double>(d));
    for (int i = 0; i < n && nodes[0].active; ++i) {
      if ((i & 8191) == 0) Rcpp::checkUserInterrupt();
      double magnitude = reference_max;
      for (int j = 0; j < d; ++j) {
        x[j] = sample(i,j);
        magnitude = std::max(magnitude, std::abs(x[j]));
      }
      for (int j = 0; j < q; ++j) z[j] = projection(i,j);
      double guard = 128 * std::numeric_limits<double>::epsilon() * d *
        (1 + magnitude + radius);
      double adjusted = radius + guard;
      visit(0, x.data(), z.data(), adjusted * adjusted, tolerance);
    }
    return Rcpp::LogicalVector(covered.begin(), covered.end());
  }
};
}

// [[Rcpp::export]]
SEXP coverage_reference_index_cpp(Rcpp::NumericMatrix reference, Rcpp::NumericMatrix projected) {
  return Rcpp::XPtr<ReferenceIndex>(new ReferenceIndex(reference, projected), true);
}

// [[Rcpp::export]]
Rcpp::LogicalVector coverage_projected_update_cpp(SEXP index, Rcpp::NumericMatrix sample,
    Rcpp::NumericMatrix projected, double tolerance) {
  return Rcpp::XPtr<ReferenceIndex>(index)->update(sample, projected, tolerance);
}
