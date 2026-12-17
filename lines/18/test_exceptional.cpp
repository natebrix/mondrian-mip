#include <algorithm>
#include <array>
#include <iostream>
#include <random>
#include <set>
#include "fast_exceptional.hpp"

using Dimensions = std::vector<long long>;

template<int P, int R>
struct Test {
  using Rules = exceptional_detail::Table<P, R>;
  using Choice = std::array<int, R>;
  using Results = std::set<Choice>;

  // Directly evaluate every equation on all tuples of matching residues.
  static Results direct(const Dimensions &x, const Dimensions &y, long long w, long long h) {
    Results result;
    for (const auto &rule : Rules::rules) {
      Choice idx{};
      auto rec = [&](auto &&self, int i) -> void {
        if (i == R) {
          for (const auto &row : rule.coeff) {
            __int128 sum = __int128(w) * row[0];
            for (int j = 0; j < R; ++j) sum += __int128(x[idx[j]]) * row[j+1];
            if (sum) return;
          }
          result.insert(idx);
          return;
        }
        for (int j = 0; j < int(x.size()); ++j) {
          if (x[j] % P || (rule.a[i] * h - y[j]) % P) continue;
          if (i && rule.a[i] == rule.a[i-1] && j <= idx[i-1]) continue;
          idx[i] = j;
          self(self, i+1);
        }
      };
      rec(rec, 0);
    }
    return result;
  }

  static Results check(const Dimensions &x, const Dimensions &y, long long w, long long h) {
    Results result;
    std::vector<Choice> baseline, accelerated;
    exceptional<P, R>(x, y, w, h, [&](auto idx) {
      baseline.push_back(idx);
      result.insert(idx);
    });
    fast_exceptional<P, R>(x, y, w, h, [&](auto idx) { accelerated.push_back(idx); });
    if (baseline != accelerated)
      throw std::runtime_error("accelerated output differs from baseline");
    if (result != direct(x, y, w, h))
      throw std::runtime_error("indexed lookup disagrees with full tuple evaluation");
    return result;
  }

  static void run() {
    std::mt19937 g(42);
    int total = 0;
    for (int iter = 0; iter < 100; ++iter) {
      Dimensions x, y;
      for (int j = 1; j <= 31; ++j) x.push_back(P*j);
      for (int j = 1; j <= 5; ++j) x.push_back(j);
      std::shuffle(x.begin(), x.end(), g);
      for (int j = 0; j < int(x.size()); ++j) y.push_back(1 + g()%(P-1));
      long long w = P*35, h = P*2 + 1 + g()%(P-1);
      total += int(check(x, y, w, h).size());
    }
    for (const auto &rule : Rules::rules) {
      int p, r;
      long long w, h;
      if (!(std::cin >> p >> r >> w >> h) || p != P || r != R)
        throw std::runtime_error("missing witness or wrong table");
      Dimensions x(R), y(R);
      for (auto &v : x) std::cin >> v;
      for (auto &v : y) std::cin >> v;
      if (!std::cin || check(x, y, w, h).size() != 1)
        throw std::runtime_error("invalid witness");
      for (int i = 0; i < R; ++i)
        if ((rule.a[i]*h-y[i]) % P) throw std::runtime_error("wrong residue");
      for (const auto &row : rule.coeff) {
        long long sum = w * row[0];
        for (int i = 0; i < R; ++i) sum += x[i] * row[i+1];
        if (sum) throw std::runtime_error("wrong width relation");
      }
    }
    std::cout << "p=" << P << " r=" << R << " random matches=" << total
              << " witnesses=" << std::size(Rules::rules) << std::endl;
  }
};

int main() {
  Test<11, 5>::run();
  Test<11, 6>::run();
  Test<13, 5>::run();
  Test<11, 7>::run();
  std::string extra;
  if (std::cin >> extra) throw std::runtime_error("extra witness");
}
