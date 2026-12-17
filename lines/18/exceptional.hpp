#pragma once
#include <algorithm>
#include <array>
#include <stdexcept>
#include <unordered_map>
#include <vector>
#include "exceptional_data.hpp"

// k = P+R, P divides W and P does not divide H. The candidate widths must
// be distinct and strictly between 0 and W. The callback receives indices
// ordered by normalized height residue, then by index within ties. A subset
// may be emitted more than once if it satisfies several necessary systems.
template<int P, int R, class F>
void exceptional(const std::vector<long long> &x, const std::vector<long long> &y,
                 long long w, long long h, F emit) {
  using Rules = exceptional_detail::Table<P, R>;
  if (w <= 0 || h <= 0 || w % P || h % P == 0 || x.size() != y.size())
    throw std::logic_error("invalid orientation or dimensions for exceptional()");
  int inv = 1;
  while ((h % P) * inv % P != 1) ++inv;
  std::vector<int> bucket[P];
  std::unordered_map<long long, int> index;
  for (int i = 0; i < int(x.size()); ++i) {
    if (x[i] % P) continue;
    bucket[y[i] % P * inv % P].push_back(i);
    index.emplace(x[i], i);
  }
  if (index.size() < R) return;
  for (const auto &rule : Rules::rules) {
    bool enough = true;
    for (int i = 0, start = 0; i < R; ++i) {
      if (!i || rule.a[i] != rule.a[i-1]) start = i;
      if (int(bucket[rule.a[i]].size()) <= i - start) {
        enough = false;
        break;
      }
    }
    if (!enough) continue;
    std::array<int, R> selected{};
    auto search = [&](auto &&self, int i) -> void {
      if (i == R) {
        emit(selected);
        return;
      }
      int low = (i && rule.a[i] == rule.a[i-1]) ? selected[i-1]+1 : 0;
      const auto &row = rule.coeff[i];
      if (row[i+1]) {
        // Each equation's final nonzero coefficient equals one. Earlier
        // labels therefore determine this width exactly.
        __int128 target = -__int128(w) * row[0];
        for (int j = 0; j < i; ++j)
          target -= __int128(x[selected[j]]) * row[j+1];
        if (target <= 0 || target >= w) return;
        auto q = index.find(static_cast<long long>(target));
        if (q == index.end() || q->second < low ||
            y[q->second] % P * inv % P != rule.a[i]) return;
        selected[i] = q->second;
        self(self, i+1);
      } else {
        const auto &v = bucket[rule.a[i]];
        for (auto it = std::lower_bound(v.begin(), v.end(), low); it != v.end(); ++it) {
          selected[i] = *it;
          self(self, i+1);
        }
      }
    };
    search(search, 0);
  }
}
