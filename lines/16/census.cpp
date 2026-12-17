// Primitive boards and mandatory tile choices at 16. See README.md.
#include <algorithm>
#include <array>
#include <climits>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using ll = long long;
#include "../common/profiles.hpp"
int k, m, n;
vector<power> D[24];
power S[24];
ll W, H, A;
ll powi(int p, int a) {
  ll z = 1;
  while (a--)
    z *= p;
  return z;
}
vector<ll> X, Y;

#include "pre.hpp"
// Keep the union of the signed triples at p=13 before assigning
// bit indices. The unfiltered domain can exceed the mask capacity.
bool triples() {
  if (W % 13 && H % 13)
    return true;
  auto &x = W % 13 ? Y : X;
  auto &y = W % 13 ? X : Y;
  ll w = W % 13 ? H : W, h = W % 13 ? W : H;
  set<ll> keep;
  vector<ll> pos, neg;
  for (int i = 0; i < int(x.size()); ++i)
    if (x[i] % 13 == 0) {
      if ((y[i] - h) % 13 == 0)
        pos.push_back(x[i]);
      if ((y[i] + h) % 13 == 0)
        neg.push_back(x[i]);
    }
  for (ll a : pos)
    for (ll b : pos)
      if (a < b) {
        for (ll c : pos)
          if (b < c && a + b + c == w)
            keep.insert({a, b, c});
        for (ll c : neg)
          if (a + b - c == w)
            keep.insert({a, b, c});
      }
  if (keep.empty())
    return false;
  int alive = 0;
  for (int i = 0; i < int(x.size()); i++) {
    if (x[i] % 13 == 0 && !keep.count(x[i]))
      continue;
    x[alive] = x[i];
    y[alive++] = y[i];
  }
  x.resize(alive);
  y.resize(alive);
  return true;
}
void divisors(int i, ll d) {
  if (d >= W)
    return;
  if (i == m) {
    if (A / d < H) {
      X.push_back(d);
      Y.push_back(A / d);
    }
    return;
  }
  for (int a = 0; a <= S[i].a; a++) {
    divisors(i + 1, d);
    if (a < S[i].a)
      d *= S[i].p;
  }
}

void process() {
  if (boards++ % modulo != shard)
    return;
  X.clear();
  Y.clear();
  if (W > LLONG_MAX / H)
    throw overflow_error("board area");
  if (W * H % k)
    throw logic_error("nonintegral tile area");
  A = W * H / k;
  divisors(0, 1);
  if (X.size() < size_t(k))
    return;
  if (!triples())
    return;
  {
    // Filter exponent profiles before assigning mask indices, since
    // the unfiltered set of possible widths can exceed 127 labels.
    for (;;) {
      int before = X.size();
      for (int l = 0; l < m; l++) {
        int have[48] = {}, ok[48] = {};
        vector<int> t;
        for (auto w : X) {
          int q = 0;
          while (w % S[l].p == 0) {
            q++;
            w /= S[l].p;
          }
          have[q]++;
          t.push_back(q);
        }
        for (auto &a : S[l].Q) {
          bool works = true;
          for (int i = 0; i <= S[l].a; i++)
            if (a[i] > have[i])
              works = false;
          if (works)
            for (int i = 0; i <= S[l].a; i++)
              ok[i] |= a[i];
        }
        int keep = 0;
        for (int i = 0; i < (int)X.size(); i++)
          if (ok[t[i]]) {
            X[keep] = X[i];
            Y[keep++] = Y[i];
          }
        X.resize(keep);
        Y.resize(keep);
      }
      if (int(X.size()) == before)
        break;
    }
  }
  n = X.size();
  if (n < k)
    return;

  handle();
}
void rec(int l, ll w, ll h) {
  if (l == m) {
    if (w < h)
      return;
    W = w;
    H = h;
    process();
    return;
  }
  for (auto &d : D[l]) {
    S[l] = d;
    rec(l + 1, w * powi(d.p, d.x), h * powi(d.p, d.y));
  }
}
int main(int argc, char **argv) {
  k = 16;
  if (argc != 1 && argc != 3)
    throw invalid_argument("usage: census [shard total_shards]");
  if (argc == 3) {
    shard = stoi(argv[1]);
    modulo = stoi(argv[2]);
  }
  if (shard < 0 || shard >= modulo)
    throw invalid_argument("shard out of range");
  {
    m = 0;
    for (int p = 2; p <= k; p++) {
      bool isprime = true;
      for (int i = 2; i < p; i++)
        if (p % i == 0)
          isprime = false;
      if (!isprime)
        continue;
      int v = 0;
      for (int i = 1; i <= k; i++)
        v += valuation(i, p);
      D[m].clear();
      for (int x = 0; x <= v; x++)
        for (int y = 0; y <= v; y++) {
          int a = x + y - valuation(k, p);
          if (a < 0)
            continue;
          if (a >= 48)
            throw overflow_error("prime power capacity");
          power d{p, x, y, a, {}};
          counts(d, 0, 0, profile{});
          if (a >= 25 && !d.Q.empty())
            throw overflow_error("bin capacity");
          if (!d.Q.empty())
            D[m].push_back(d);
        }
      m++;
    }
    rec(0, 1, 1);
  }
  stats();
  cout.flush();
  if (!cout || boards != 523830 || overflow)
    return 2;
}
