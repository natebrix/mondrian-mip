#include <algorithm>
#include <cassert>
#include <iostream>
#include <random>
#include <set>
#include <vector>
using namespace std;
using ll = long long;
ll W, H;
vector<ll> X, Y;
#include "../common/profiles.hpp"
int k = 18, m = 0;
power S[24];
#include "pre.hpp"

int comparisons = 0;
// Compare the fixed-label join with the general generator for every mandatory
// submask on seven-label probes, and with sampled submasks on larger pools.
void compare(const vector<ll> &x, const vector<ll> &y, const set<int> &all,
             int req) {
  int n = x.size();
  Mask live((1u << n) - 1), forced(req);
  set<int> need, hits;
  for (int z : all)
    if ((z & req) == req)
      need.insert(z);
  fixed7::enumerate(x, y, live, forced,
                    [&](Mask z) { hits.insert(z.to_ulong()); });
  if (hits != need)
    throw runtime_error("mismatched fixed-label candidates");
  ++comparisons;
}

// Independently run the short marked-edge proof on all labelled simple graphs
// with vertices in actual left-to-right order. Assign arbitrary residues to
// interior positions. KCL determines which assignments are admitted.
int check_short(int p, int mult) {
  const int r = p == 5 ? 3 : 4;
  int count = 0;
  Test test;
  for (int n = 3; n <= r + 1; ++n) {
    vector<pair<int, int>> choices;
    for (int i = 0; i < n; i++)
      for (int j = i + 1; j < n; j++)
        if (i || j < n - 1)
          choices.emplace_back(i, j);
    for (int bits = 0; bits < (1 << int(choices.size())); ++bits) {
      if (__builtin_popcount(bits) != r)
        continue;
      int degree[5] = {};
      degree[0] = degree[n - 1] = 1; // board edge
      vector<pair<int, int>> edges;
      for (int t = 0; t < int(choices.size()); ++t)
        if (bits & (1 << t)) {
          auto [a, b] = choices[t];
          degree[a]++;
          degree[b]++;
          edges.emplace_back(a, b);
        }
      if (*min_element(degree, degree + n) < 2)
        continue;
      int N = 1;
      for (int i = 1; i < n - 1; i++)
        N *= p;
      for (int c = 0; c < N; c++) {
        int seed = c;
        ll z[5] = {};
        // Scaled positions have residues 0 and 1 at the terminals.
        for (int i = 1; i < n; i++) {
          z[i] = p * (1 << (2 * i)) + (i == n - 1 ? 1 : seed % p);
          seed /= p;
        }
        vector<ll> x, y;
        int bal[5] = {};
        bal[0] = -1;
        bal[n - 1] = 1;
        for (auto [i, j] : edges) {
          ll dx = z[j] - z[i];
          if (dx % p == 0)
            break;
          int a = 1;
          while (k * dx * a % p != 1)
            a++;
          bal[i] += a;
          bal[j] -= a;
          x.push_back(dx * mult);
          y.push_back(a + int(y.size()) * p);
        }
        if (int(x.size()) != r ||
            any_of(bal, bal + n, [&](int v) { return v % p != 0; }))
          continue;
        ll w = z[n - 1] * mult, h = 10 * p + 1;
        auto t = p == 5 ? test.triple5(x, y, w, h) : test.four7(x, y, w, h);
        if (t.yes.empty())
          throw runtime_error("lost admissible marked path");
        count++;
      }
    }
  }
  if (!count)
    throw runtime_error("empty marked graph test");
  return count;
}

// These probes check every signed identity on a nonempty synthetic example.
void probe(vector<int> cls, vector<int> signed_values) {
  vector<ll> x, y;
  for (int i = 0; i < 7; i++) {
    x.push_back(7 * i + (signed_values[i] < 0 ? 7 - cls[i] : cls[i]));
    y.push_back(abs(signed_values[i]));
  }
  auto r = extra7::scan(x, y);
  if (!r.complete || r.sept.empty())
    throw runtime_error("missing seven-unit pattern");
  for (int req = 0; req < 128; req++)
    if (__builtin_popcount(req) >= 3)
      compare(x, y, {127}, req);
}
int main() {
  probe({1, 1, 1, 1, 1, 1, 1}, {1, 2, 3, 4, 5, 6, -21});
  probe({1, 1, 1, 1, 1, 1, 2}, {1, 2, 3, 4, 5, 7, -11});
  probe({1, 1, 1, 1, 2, 3, 3}, {1, 2, 3, 4, 10, -15, 5});
  probe({1, 1, 1, 1, 1, 1, 3}, {1, 9, 2, 8, 3, 7, -10});
  probe({1, 1, 1, 1, 2, 2, 2}, {1, 9, 2, 8, -3, -12, 5});
  mt19937 rng(8);
  for (int run = 0; run < 35; run++) {
    int n = run % 7 + 7;
    X.clear();
    Y.clear();
    for (int i = 0; i < n; i++) {
      X.push_back(7 * i + 1 + rng() % 6);
      int y;
      do {
        y = 1 + rng() % 30;
      } while (find(Y.begin(), Y.end(), y) != Y.end());
      Y.push_back(y);
    }
    auto r = extra7::scan(X, Y);
    assert(r.complete);
    set<int> masks;
    for (auto I : r.sept) {
      int z = 0;
      for (auto i : I)
        z |= 1 << i;
      assert(__builtin_popcount(z) == 7);
      masks.insert(z);
    }
    set<int> slow;
    for (int z = 0; z < 1 << n; z++)
      if (__builtin_popcount(z) == 7) {
        for (int m = 1; m <= 3; m++) {
          vector<ll> V[4];
          ll s[4] = {};
          for (int i = 0; i < n; i++)
            if (z >> i & 1) {
              int a = X[i] * m % 7, b = min(a, 7 - a);
              ll v = a == b ? Y[i] : -Y[i];
              V[b].push_back(v);
              s[b] += v;
            }
          auto a = V[1].size(), b = V[2].size(), c = V[3].size();
          bool hit =
              (a == 7 && s[1] == 0) ||
              (a == 6 && b == 1 && s[1] + 2 * s[2] == 0) ||
              (a == 4 && b == 1 && c == 2 && s[1] == s[2] && s[1] + s[3] == 0);
          if ((a == 4 && b == 3) || (a == 6 && c == 1)) {
            auto Q = V[1];
            sort(Q.begin(), Q.end());
            bool pair = true;
            ll t = b == 3 ? -s[2] : -s[3];
            for (int j = 0; j < int(a); j++)
              if (Q[j] + Q[a - 1 - j] != t)
                pair = false;
            hit |= pair;
          }
          if (hit)
            slow.insert(z);
        }
      }
    if (masks != slow)
      throw runtime_error("unrestricted generator mismatch");
    for (int j = 0; j < 80; j++) {
      int req = int(rng()) & ((1 << n) - 1);
      if (__builtin_popcount(req) >= 3)
        compare(X, Y, slow, req);
    }
  }
  cout << "Checks of mandatory sets " << comparisons << "\n";
  for (int u : {7, 49, 125})
    cout << "Marked path checks at " << u << " "
         << check_short(u == 125 ? 5 : 7, u) << "\n";
  cout << "Five positive and 35 exhaustive signed-group tests passed." << endl;
}
