#pragma once
#include <array>
#include <unordered_map>
namespace extra7 {
using Seven = std::array<int, 7>;
using Pair = std::array<int, 2>;
struct Result {
  std::vector<Seven> sept;
  std::vector<Pair> pairs;
  bool complete = true;
};
inline Result scan(const std::vector<ll> &x, const std::vector<ll> &y, ll w,
                   ll h, int budget = 30000) {
  Result ans;
  if (w % 7)
    return ans;
  int unit = 0;
  bool doubled = w % 49 == 0;
  // When only this axis contains seven, fourteen units are possible.
  // For doubled, exactly two terms have valuation 2 and sum to w.
  if (h % 7) {
    int q = doubled ? 49 : 7;
    for (int i = 0; i < (int)x.size(); ++i)
      if (x[i] % q == 0 && (2 * (x[i] / q) - w / q) % 7 == 0)
        for (int j = 0; j < i; ++j)
          if (x[i] + x[j] == w)
            ans.pairs.push_back({i, j});
    if (doubled && ans.pairs.empty())
      return ans;
  }
  for (auto a : x)
    unit += a % 7 != 0;
  if (unit < 7)
    return ans;

  using Term = std::pair<ll, int>;
  for (int b = 1; b <= 3; ++b) {
    int inv = 1;
    while ((inv * b) % 7 != 1)
      inv++;
    std::vector<Term> V[4];
    for (int i = 0; i < (int)x.size(); ++i) {
      ll r = x[i] % 7 * inv % 7;
      if (r)
        V[std::min(r, 7 - r)].push_back({r <= 3 ? y[i] : -y[i], i});
    }
    std::unordered_map<ll, int> single, third;
    std::unordered_map<ll, std::vector<Pair>> sums, first;
    for (auto [v, i] : V[2])
      single[v] = i;
    for (auto [v, i] : V[3])
      third[v] = i;
    for (auto [v, i] : V[3])
      for (auto [u, j] : V[3])
        if (i < j)
          sums[v + u].push_back({i, j});
    for (auto [v, i] : V[1])
      for (auto [u, j] : V[1])
        if (i < j)
          first[v + u].push_back({i, j});
    auto emit = [&](Seven a) {
      if (int(ans.sept.size()) >= budget) {
        ans.complete = false;
        return;
      }
      ans.sept.push_back(a);
    };
    // Three ordinary patterns. Split C7 into 4+3 and the six-one
    // pattern into 3+3+1, in ascending order within the first class.
    auto &v = V[1];
    int n = int(v.size());
    if (n > 42) {
      ans.complete = false;
      return ans;
    }
    using Triple = std::array<int, 3>;
    std::unordered_map<ll, std::vector<Triple>> three;
    auto by_three = [&](auto emit3) {
      for (int a = 0; a < n && ans.complete; a++)
        for (int b = a + 1; b < n && ans.complete; b++)
          for (int c = b + 1; c < n && ans.complete; c++)
            emit3(a, b, c, v[a].first + v[b].first + v[c].first);
    };
    by_three([&](int a, int b, int c, ll s) { three[s].push_back({a, b, c}); });
    by_three([&](int a, int b, int c, ll s) {
      for (auto [z, i] : V[2]) {
        auto hit = three.find(-s - 2 * z);
        if (hit != three.end())
          for (auto [d, e, f] : hit->second)
            if (d > c)
              emit({v[a].second, v[b].second, v[c].second, v[d].second,
                    v[e].second, v[f].second, i});
      }
      for (int d = c + 1; d < n; d++) {
        ll total = s + v[d].first;
        auto hit = three.find(-total);
        if (hit != three.end())
          for (auto [e, f, g] : hit->second)
            if (e > d)
              emit({v[a].second, v[b].second, v[c].second, v[d].second,
                    v[e].second, v[f].second, v[g].second});
        auto it = single.find(total);
        if (it == single.end())
          continue;
        auto jt = sums.find(-total);
        if (jt != sums.end())
          for (auto [q, r] : jt->second)
            emit({v[a].second, v[b].second, v[c].second, v[d].second,
                  it->second, q, r});
      }
    });
    if (!ans.complete)
      return ans;
    // Two extra theta classes. Equal-sum pairs are automatically disjoint.
    for (auto &[s, P] : first)
      if (P.size() >= 2) {
        for (int i = 0; i < int(P.size()); i++)
          for (int j = 0; j < i; j++) {
            auto [a, b0] = P[i];
            auto [c, d] = P[j];
            auto it = third.find(-s);
            if (it != third.end())
              for (int t = 0; t < j; t++)
                emit({a, b0, c, d, P[t][0], P[t][1], it->second});
            for (auto [r, e] : V[2])
              for (auto [v, f] : V[2])
                if (e < f) {
                  auto z = single.find(-s - r - v);
                  if (z != single.end() && f < z->second)
                    emit({a, b0, c, d, e, f, z->second});
                }
          }
      }
  }
  return ans;
}
} // namespace extra7
