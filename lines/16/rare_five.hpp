#pragma once
#include "rare5_data.hpp"
#include <array>
#include <stdexcept>
#include <unordered_map>
#include <vector>

// k=16, 11|w, 11 does not divide h. Call emit with the five zero-based
// indices for every subset meeting one of the necessary linear systems.
template <class F>
void rare_five(const std::vector<long long> &x, const std::vector<long long> &y,
               long long w, long long h, F emit) {
  if (w % 11 || h % 11 == 0 || x.size() != y.size())
    throw std::logic_error(
        "rare_five requires k=16, 11|w, 11 does not divide h");
  int inv = 1;
  while ((h % 11) * inv % 11 != 1)
    ++inv;
  std::vector<int> bucket[11];
  std::unordered_map<long long, int> index;
  for (int i = 0; i < int(x.size()); i++)
    if (x[i] % 11 == 0) {
      bucket[(y[i] % 11) * inv % 11].push_back(i);
      index.emplace(x[i], i);
    }
  for (const auto &rule : rare5_detail::rules) {
    bool enough = true;
    for (int i = 0, start = 0; i < 5; ++i) {
      if (!i || rule.a[i] != rule.a[i - 1])
        start = i;
      if (int(bucket[rule.a[i]].size()) <= i - start) {
        enough = false;
        break;
      }
    }
    if (!enough)
      continue;
    std::array<int, 5> sel;
    auto search = [&](auto &&self, int i) -> void {
      if (i == 5) {
        emit(sel);
        return;
      }
      int low = (i && rule.a[i] == rule.a[i - 1]) ? sel[i - 1] + 1 : 0;
      auto const &row = rule.coeff[i];
      if (row[i + 1]) {
        __int128 target = -__int128(w) * row[0];
        for (int j = 0; j < i; ++j)
          target -= __int128(x[sel[j]]) * row[j + 1];
        if (target <= 0 || target >= w || target % row[i + 1])
          return;
        auto q = index.find((long long)(target / row[i + 1]));
        if (q == index.end() || q->second < low ||
            y[q->second] % 11 * inv % 11 != rule.a[i])
          return;
        sel[i] = q->second;
        self(self, i + 1);
      } else {
        for (int j : bucket[rule.a[i]])
          if (j >= low) {
            sel[i] = j;
            self(self, i + 1);
          }
      }
    };
    search(search, 0);
  }
}
