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
#include "seven17.hpp"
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
    assert(masks == slow);
  }
  cout << "Five positive and 35 exhaustive signed-group tests passed." << endl;
}
