#include <Rcpp.h>
#include <R_ext/Random.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <memory>
#include <unordered_map>
#include <unordered_set>
#include <vector>

using namespace Rcpp;

namespace {
using Rank = std::uint64_t;
constexpr Rank rank_limit = Rank(1) << 53;

// A bit for each population rank, with a Fenwick index over 512-rank
// blocks. Select the j-th surviving rank exactly, including near exhaustion.
class AvailableRanks {
  static constexpr int words = 8;
  std::vector<Rank> bits;
  std::vector<std::uint32_t> blocks;

public:
  explicit AvailableRanks(Rank size) :
    bits((size + 63) / 64, ~Rank(0)), blocks((size + 511) / 512 + 1) {
    if (size % 64) bits.back() = (Rank(1) << (size % 64)) - 1;
    for (std::size_t i = 1; i < blocks.size(); ++i) {
      std::size_t first = i - (i & -i);
      blocks[i] = std::min<Rank>(i * 512, size) - first * 512;
    }
  }

  Rank take(Rank target) {
    std::size_t block = 0, stride = 1;
    while (stride * 2 < blocks.size()) stride *= 2;
    for (; stride; stride /= 2) {
      std::size_t next = block + stride;
      if (next < blocks.size() && blocks[next] <= target) {
        target -= blocks[next];
        block = next;
      }
    }
    std::size_t word = block * words;
    for (;; ++word) {
      Rank population = __builtin_popcountll(bits[word]);
      if (target < population) break;
      target -= population;
    }
    Rank available = bits[word];
    for (; target; --target) available &= available - 1;
    int bit = __builtin_ctzll(available);
    bits[word] &= ~(Rank(1) << bit);
    for (std::size_t i = block + 1; i < blocks.size(); i += i & -i) --blocks[i];
    return static_cast<Rank>(word) * 64 + bit;
  }
};

struct SetHash {
  std::size_t operator()(const std::vector<int>& sites) const {
    std::size_t hash = 0;
    for (int site : sites) {
      hash ^= std::hash<int>{}(site) + 0x9e3779b9 + (hash << 6) + (hash >> 2);
    }
    return hash;
  }
};

void uniform_subset(int n, int size, std::vector<int>& sites) {
  // Floyd's algorithm needs only one random index per selected site.
  sites.clear();
  if (size <= 32) {
    for (int j = n - size; j < n; ++j) {
      int selected = static_cast<int>(R_unif_index(static_cast<double>(j) + 1));
      sites.push_back(std::find(sites.begin(), sites.end(), selected) == sites.end() ?
                      selected : j);
    }
  } else {
    std::unordered_set<int> chosen;
    chosen.reserve(size);
    for (int j = n - size; j < n; ++j) {
      int selected = static_cast<int>(R_unif_index(static_cast<double>(j) + 1));
      if (!chosen.insert(selected).second) chosen.insert(j);
    }
    sites.assign(chosen.begin(), chosen.end());
  }
  std::sort(sites.begin(), sites.end());
}

void uniform_set(int n, int k, std::vector<int>& sites) {
  if (k <= n / 2) {
    uniform_subset(n, k, sites);
  } else {
    // At high orders it is cheaper to select the omitted sites.
    std::vector<int> omitted;
    uniform_subset(n, n - k, omitted);
    sites.clear();
    auto next = omitted.begin();
    for (int j = 0; j < n; ++j) {
      if (next != omitted.end() && *next == j) ++next;
      else sites.push_back(j);
    }
  }
}

class UniqueSets {
  int n, k, width;
  Rank remaining = 0;
  bool ranked;
  std::vector<Rank> binomial;
  std::unordered_map<Rank, Rank> swaps;
  std::vector<std::uint32_t> dense_swaps;
  std::unique_ptr<AvailableRanks> available;
  std::unordered_set<std::vector<int>, SetHash> seen;

  Rank count(int a, int b) const {
    return binomial[static_cast<std::size_t>(a) * (width + 1) + b];
  }

  Rank value_at(Rank index) const {
    if (!dense_swaps.empty()) return dense_swaps[index];
    auto entry = swaps.find(index);
    return entry == swaps.end() ? index : entry->second;
  }

  void compact_swaps() {
    // When the sparse Fisher-Yates table grows large, its hash nodes are
    // costlier than a dense table for moderate-sized finite populations.
    // The rank at every active index and the RNG stream are unchanged.
    constexpr Rank max_dense_ranks = Rank(1) << 27;
    if (!dense_swaps.empty() || count(n, width) > max_dense_ranks ||
        swaps.size() < 65536 || swaps.size() < remaining / 8) return;
    dense_swaps.resize(static_cast<std::size_t>(remaining));
    std::iota(dense_swaps.begin(), dense_swaps.end(), std::uint32_t{0});
    for (const auto& entry : swaps) dense_swaps[entry.first] = entry.second;
    decltype(swaps)().swap(swaps);
  }

  void decode(Rank rank, std::vector<int>& sites) const {
    int upper = n - 1;
    for (int j = width; j >= 1; --j) {
      int lower = j - 1;
      while (lower < upper) {
        int mid = lower + (upper - lower + 1) / 2;
        if (count(mid, j) <= rank) lower = mid;
        else upper = mid - 1;
      }
      sites[j - 1] = lower;
      rank -= count(lower, j);
      upper = lower - 1;
    }
  }

public:
  UniqueSets(int n_, int k_, double log_total) : n(n_), k(k_),
    width(std::min(k, n-k)), ranked(log_total <= std::log(static_cast<double>(rank_limit))) {
    if (ranked) {
      binomial.resize((static_cast<std::size_t>(n) + 1) * (width + 1));
      for (int a = 0; a <= n; ++a) {
        binomial[static_cast<std::size_t>(a) * (width + 1)] = 1;
        for (int b = 1; b <= std::min(a, width); ++b) {
          binomial[static_cast<std::size_t>(a) * (width + 1) + b] =
            std::min(rank_limit + 1, count(a - 1, b - 1) + count(a - 1, b));
        }
      }
      remaining = count(n, width);
      ranked = remaining <= rank_limit;
      // The bitmap uses 24.7 MiB for the 1,055-site triplet population.
      // Use sparse state for huge populations and preserve the original
      // Fisher-Yates stream where the population is smaller.
      if (remaining > (Rank(1) << 27) && remaining <= (Rank(1) << 29))
        available.reset(new AvailableRanks(remaining));
    }
  }

  IntegerMatrix draw(int requested) {
    int rows = ranked ? static_cast<int>(std::min<Rank>(requested, remaining)) : requested;
    IntegerMatrix out(no_init(rows, k));
    std::vector<int> sites(ranked ? width : k);
    for (int i = 0; i < rows; ++i) {
      if ((i & 8191) == 0) {
        checkUserInterrupt();
        if (ranked && !available) compact_swaps();
      }
      if (ranked) {
        Rank selected = static_cast<Rank>(R_unif_index(static_cast<double>(remaining)));
        Rank rank = available ? available->take(selected) : value_at(selected);
        --remaining;
        if (!available) {
          if (dense_swaps.empty()) {
            if (selected != remaining) swaps[selected] = value_at(remaining);
            swaps.erase(remaining);
          } else if (selected != remaining) {
            dense_swaps[selected] = dense_swaps[remaining];
          }
        }
        decode(rank, sites);
      } else {
        do { uniform_set(n, k, sites); } while (!seen.insert(sites).second);
      }
      if (!ranked || width == k) {
        for (int j = 0; j < k; ++j) out(i, j) = sites[j] + 1;
      } else {
        int excluded = 0, selected = 0;
        for (int j = 0; j < n; ++j) {
          if (excluded < width && sites[excluded] == j) ++excluded;
          else out(i, selected++) = j + 1;
        }
      }
    }
    return out;
  }
};
}

// [[Rcpp::export]]
SEXP coverage_sampler_cpp(int n, int k, double log_total) {
  return XPtr<UniqueSets>(new UniqueSets(n, k, log_total), true);
}

// [[Rcpp::export]]
IntegerMatrix coverage_draw_cpp(SEXP sampler, int size) {
  return XPtr<UniqueSets>(sampler)->draw(size);
}

// [[Rcpp::export]]
void coverage_close_cpp(SEXP sampler) {
  XPtr<UniqueSets> ptr(sampler);
  ptr.release();
}

// [[Rcpp::export]]
IntegerMatrix coverage_reference_cpp(int n, int k, int size) {
  IntegerMatrix out(no_init(size, k));
  std::vector<int> sites(k);
  for (int i = 0; i < size; ++i) {
    if ((i & 8191) == 0) checkUserInterrupt();
    uniform_set(n, k, sites);
    for (int j = 0; j < k; ++j) out(i, j) = sites[j] + 1;
  }
  return out;
}

// [[Rcpp::export]]
IntegerMatrix uniform_model_sets_cpp(int n, int k, int size) {
  IntegerMatrix out(no_init(size, k));
  std::vector<int> locations(k), values(k);
  for (int i = 0; i < size; ++i) {
    if ((i & 65535) == 0) checkUserInterrupt();
    int changed = 0;
    for (int j = 0; j < k; ++j) {
      // sample.int() exchanges the chosen index with the last active
      // index. Keep only the changed indices in each independent draw.
      int at = static_cast<int>(R_unif_index(n - j));
      int last = n - j - 1;
      int value = at, substitute = last, existing = -1;
      for (int t = 0; t < changed; ++t) {
        if (locations[t] == at) {
          value = values[t];
          existing = t;
        }
        if (locations[t] == last) substitute = values[t];
      }
      out(i, j) = value + 1;
      if (existing < 0) {
        existing = changed++;
        locations[existing] = at;
      }
      values[existing] = substitute;
    }
  }
  return out;
}

// [[Rcpp::export]]
IntegerMatrix coverage_enumerate_cpp(int n, int k, int size) {
  IntegerMatrix out(no_init(size, k));
  std::vector<int> sites(k);
  std::iota(sites.begin(), sites.end(), 1);
  for (int i = 0; i < size; ++i) {
    if ((i & 8191) == 0) checkUserInterrupt();
    for (int j = 0; j < k; ++j) out(i, j) = sites[j];
    int last = k - 1;
    while (last >= 0 && sites[last] == n - k + last + 1) --last;
    if (last < 0) break;
    ++sites[last];
    for (int j = last + 1; j < k; ++j) sites[j] = sites[j - 1] + 1;
  }
  return out;
}
