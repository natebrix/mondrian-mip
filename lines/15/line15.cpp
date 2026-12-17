// Exact exclusion at 15 pieces, assuming smaller counts have been excluded.
// Compile with GCC 10 or later and C++17. See README.md.
#include <unordered_map>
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
using B = __uint128_t;
int pc(B m) { return __builtin_popcountll(m) + __builtin_popcountll(m >> 64); }
int low(B m) {
  return (uint64_t)m ? __builtin_ctzll(m) : 64 + __builtin_ctzll(m >> 64);
}
B bit(int i) { return B(1) << i; }
using profile = array<int, 24>;
struct power {
  int p, x, y, a;
  vector<profile> Q;
};
int k, m, n;
vector<power> D[24];
power S[24];
B group[24][24];
ll W, H, A;
ll powi(int p, int a) {
  ll z = 1;
  while (a--)
    z *= p;
  return z;
}
vector<ll> X, Y;
vector<B> rows, cols;
vector<B> R[200], C[200];

int boards = 0, dense = 0, prime = 0, notrivial = 0, stable = 0, support = 0;
// A mask "wanted" is mandatory. Filter "allowed" by every compatible
// count profile. If a profile exactly meets a bin's required count,
// that bin supports no additional tile under this profile.
bool possible(B &allowed, B wanted = 0) {
  if ((wanted & allowed) != wanted || pc(wanted) > k)
    return false;
  for (int l = 0; l < m; l++) {
    auto &s = S[l];
    if (!s.a)
      continue;
    int a = s.a;
    int need[24], have[24];
    B ok = 0;
    for (int t = 0; t <= a; t++) {
      need[t] = pc(wanted & group[l][t]);
      have[t] = pc(allowed & group[l][t]);
    }
    for (auto &q : s.Q) {
      bool fine = true;
      for (int t = 0; t <= a; t++)
        if (q[t] < need[t] || q[t] > have[t]) {
          fine = false;
          break;
        }
      if (!fine)
        continue;
      for (int t = 0; t <= a; t++)
        if (q[t] > need[t])
          ok |= group[l][t];
      ok |= wanted;
      if (ok == allowed)
        break;
    }
    if (!ok)
      return false;
    allowed &= ok | wanted;
  }
  return pc(allowed) >= k;
}
template <class F> void each(B b, F f) {
  while (b) {
    int i = low(b);
    f(i);
    b &= b - 1;
  }
}
ll gcdleft[200], sumleft[200];
// Enumerate distinct-label subsets of the target length. Suffix
// length and gcd provide safe pruning.
extern B mates[128];
void lines(ll size, vector<ll> &X, vector<B> &lines, B allow) {
  lines.clear();
  vector<int> idx;
  each(allow, [&](int i) { idx.push_back(i); });
  sort(idx.begin(), idx.end(), [&](int i, int j) { return X[i] > X[j]; });
  ll g = 0, s = 0;
  for (int j = idx.size() - 1; j >= 0; j--) {
    int i = idx[j];
    g = gcd(g, X[i]);
    s += X[i];
    gcdleft[j] = g;
    sumleft[j] = s;
  }
  auto run = [&](auto &&self, int j, ll w, B z, int cnt) -> void {
    if (w == 0) {
      lines.push_back(z);
      return;
    }
    // Each r+1 endpoints needs another tile endpoint.
    if (cnt >= (2 * k - 1) / 3)
      return;
    for (; j < (int)idx.size() && sumleft[j] >= w && w % gcdleft[j] == 0; j++) {
      int i = idx[j];
      if (X[i] <= w && (z & ~mates[i]) == 0)
        self(self, j + 1, w - X[i], z | bit(i), cnt + 1);
    }
  };
  run(run, 0, size, 0, 0);
}
// Delete lines whose prime counts cannot be completed, or whose
// transverse line supports cannot jointly cover k candidate tiles.
B filter(vector<B> &L, B allow, vector<B> *column) {
  B ans = 0;
  int r = 0;
  for (auto l : L) {
    if ((l & allow) != l)
      continue;
    B a = allow;
    if (!possible(a, l))
      continue;
    if (column) {
      bool ok = true;
      B all = 0;
      each(l, [&](int i) {
        if (!ok)
          return;
        bool done = false;
        for (B c : column[i]) {
          if ((c & l) != bit(i) || (c & a) != c || pc(c | l) > k)
            continue;
          B next = a;
          if (!possible(next, l | c))
            continue;
          done = true;
          all |= c;
          if (all == a)
            break;
        }
        if (!done)
          ok = false;
      });
      if (!ok || pc(all) < k || !possible(all, l))
        continue;
    }
    L[r++] = l;
    ans |= l;
  }
  L.resize(r);
  return ans;
}
void indexlines(vector<B> &L, vector<B> *bucket) {
  for (int i = 0; i < n; i++)
    bucket[i].clear();
  for (B l : L)
    each(l, [&](int i) { bucket[i].push_back(l); });
}

// Optional machine-readable export of the residual row and column MILP.
bool dump = false;
void emit(B allowed) {
  if (!dump)
    return;
  cout << "{\"k\":" << k << ",\"W\":" << W << ",\"H\":" << H << ",\"widths\":[";
  int next = 0;
  int index[128];
  each(allowed, [&](int i) {
    index[i] = next++;
    cout << (index[i] ? "," : "") << X[i];
  });
  for (auto L : {&rows, &cols}) {
    cout << "],\"" << (L == &rows ? "rows" : "cols") << "\":[";
    bool first = true;
    for (B b : *L) {
      if (b & ~allowed)
        throw logic_error("line contains a pruned label");
      cout << (first ? "" : ",") << "[";
      first = false;
      bool start = true;
      each(b, [&](int i) {
        cout << (start ? "" : ",") << index[i];
        start = false;
      });
      cout << "]";
    }
  }
  cout << "],\"profiles\":{";
  for (int l = 0; l < m; l++) {
    auto &s = S[l];
    cout << (l ? "," : "") << "\"" << s.p << "\":[";
    bool first = true;
    for (auto &q : s.Q) {
      cout << (first ? "" : ",") << "[";
      first = false;
      for (int t = 0; t <= s.a; t++)
        cout << (t ? "," : "") << q[t];
      cout << "]";
    }
    cout << "]";
  }
  cout << "}}\n";
}

// Algebraic support cut for p=k-2, k-3 or k-4 when p>k/2 divides board.
bool rare(int p) {
  if (W % p && H % p)
    return true;
  if (!(W % p || H % p))
    throw logic_error("impossible exponent profile");
  auto &x = W % p ? Y : X;
  auto &y = W % p ? X : Y;
  ll w = W % p ? H : W, h = W % p ? W : H;
  int count = k - p;
  set<ll> keep;
  vector<ll> residue[20];
  for (int i = 0; i < int(x.size()); i++) {
    if (x[i] % p)
      continue;
    int s = 1;
    while ((s * h - y[i]) % p)
      s++;
    residue[s].push_back(x[i]);
  }
  auto hit = [&](ll a, ll b, ll c = 0, ll d = 0) {
    if (a == b || a == c || a == d || b == c || b == d || (c && c == d))
      return;
    keep.insert(a);
    keep.insert(b);
    if (c)
      keep.insert(c);
    if (d)
      keep.insert(d);
  };
  // Simple cycle through the marked edge. First and last edges positive.
  for (ll a : residue[1])
    for (ll b : residue[1]) {
      if (a == b)
        continue;
      if (count == 2 && a + b == w)
        hit(a, b);
      if (count == 3) {
        for (ll c : residue[1])
          if (a + b + c == w)
            hit(a, b, c);
        for (ll c : residue[p - 1])
          if (a + b - c == w)
            hit(a, b, c);
      }
      if (count == 4)
        for (int s : {1, -1})
          for (int t : {1, -1}) {
            for (ll c : residue[(p + s) % p])
              for (ll d : residue[(p + t) % p])
                if (a + b + s * c + t * d == w)
                  hit(a, b, c, d);
          }
    }
  if (count == 4) {
    int half = (p + 1) / 2, third = 1;
    while (3 * third % p != 1)
      third++;
    int two = 2 * third % p;
    // Diamond with marked edge shared by the two triangles.
    vector<pair<ll, ll>> paths;
    for (ll a : residue[half])
      for (ll b : residue[half])
        if (a < b && a + b == w)
          paths.emplace_back(a, b);
    if (paths.size() >= 2)
      for (auto [a, b] : paths)
        hit(a, b);
    // Diamond with marked edge incident to a degree-two vertex.
    for (ll a : residue[1])
      for (ll b : residue[third])
        if (a + b == w)
          for (ll c : residue[two]) {
            for (ll d : residue[two])
              if (c + d == b)
                hit(a, b, c, d);
            for (ll d : residue[p - two])
              if (c - d == b)
                hit(a, b, c, d);
          }
  }
  if (keep.empty())
    return false;
  int alive = 0;
  for (int i = 0; i < int(x.size()); i++) {
    if (x[i] % p == 0 && !keep.count(x[i]))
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
    d *= S[i].p;
  }
}

// For k=15 and p=7 find all feasible sets of seven widths (or heights)
// indivisible by 7. Signed sums are computed in the opposite dimension.
using Septet = array<int, 7>;
vector<Septet> septets(const vector<ll> &x, const vector<ll> &y) {
  vector<Septet> ans;
  for (int b = 1; b <= 3; b++) {
    int inv = 1;
    while ((inv * b) % 7 != 1)
      inv++;
    vector<pair<ll, int>> V[4];
    for (int i = 0; i < (int)x.size(); i++) {
      int residue = x[i] * inv % 7;
      if (residue)
        V[min(residue, 7 - residue)].emplace_back(residue <= 3 ? y[i] : -y[i],
                                                  i);
    }
    Septet I;
    unordered_map<ll, int> single;
    unordered_map<ll, vector<pair<int, int>>> pairs;
    for (auto [value, i] : V[2])
      single[value] = i;
    for (auto [value, i] : V[3])
      for (auto [other, j] : V[3])
        if (i < j)
          pairs[value + other].emplace_back(i, j);
    auto rec = [&](auto &&self, int start, int n, ll sum) -> void {
      if (n == 7) {
        if (!sum)
          ans.push_back(I);
        return;
      }
      if (n == 6 && sum % 2 == 0) {
        auto found = single.find(-sum / 2);
        if (found != single.end()) {
          I[6] = found->second;
          ans.push_back(I);
        }
      }
      if (n == 4) {
        auto found = single.find(sum);
        auto Q = pairs.find(-sum);
        if (found != single.end() && Q != pairs.end()) {
          I[4] = found->second;
          for (auto [u, v] : Q->second) {
            I[5] = u;
            I[6] = v;
            ans.push_back(I);
          }
        }
      }
      for (int j = start; j < int(V[1].size()); j++) {
        I[n] = V[1][j].second;
        self(self, j + 1, n + 1, sum + V[1][j].first);
      }
    };
    rec(rec, 0, 0, 0);
  }
  return ans;
}
bool seven() {
  if (W % 7 && H % 7)
    return true;
  vector<int> yes(X.size());
  if (W % 7 == 0) {
    auto v = septets(X, Y);
    if (v.empty())
      return false;
    for (auto &I : v)
      for (auto i : I)
        yes[i] = 1;
  }
  if (H % 7 == 0) {
    auto v = septets(Y, X);
    if (v.empty())
      return false;
    for (auto &I : v)
      for (auto i : I)
        yes[i] = 1;
  }
  int j = 0;
  for (int i = 0; i < (int)X.size(); i++) {
    if ((W % 7 == 0 && X[i] % 7) || (H % 7 == 0 && Y[i] % 7)) {
      if (!yes[i])
        continue;
    } else if (W % 7 == 0 && H % 7 == 0) {
      if ((W - X[i]) % 49 || (H - Y[i]) % 49)
        continue;
    }
    X[j] = X[i];
    Y[j++] = Y[i];
  }
  X.resize(j);
  Y.resize(j);
  return j >= k;
}

#include "../common/projection.hpp"
#include "table.hpp"
void process() {
  boards++;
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
  if (k == 15 && !rare(13))
    return;
  if (!rare(11))
    return;
  {
    // Filter exponent profiles before assigning mask indices, since
    // the unfiltered set of possible widths can exceed 127 labels.
    for (;;) {
      int before = X.size();
      for (int l = 0; l < m; l++) {
        int have[32] = {}, ok[32] = {};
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
  if (k == 15 && !seven())
    return;
  n = X.size();
  if (n < k)
    return;
  dense++;
  if (n > 127)
    throw overflow_error("bitset capacity");
  memset(group, 0, sizeof(group));
  for (int i = 0; i < n; i++) {
    ll v = X[i];
    for (int l = 0; l < m; l++) {
      int t = 0;
      while (v % S[l].p == 0) {
        v /= S[l].p;
        t++;
      }
      group[l][t] |= bit(i);
    }
  }
  B avail = bit(n) - 1, old;
  do {
    old = avail;
    if (!possible(avail))
      return;
  } while (avail != old);
  if (!tighten(avail))
    return;
  prime++;
  lines(W, X, rows, avail);
  avail &= filter(rows, avail, nullptr);
  if (!possible(avail))
    return;
  lines(H, Y, cols, avail);
  avail &= filter(cols, avail, nullptr);
  if (!possible(avail))
    return;
  notrivial++;

  if (!weighted(avail))
    return;
  stable++;
  emit(avail);
  if (!edge_check(avail))
    return;
  support++;
  cerr << "Unresolved " << W << " x " << H << endl;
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
int valuation(int i, int p) {
  int u = 0;
  while (i % p == 0) {
    i /= p;
    u++;
  }
  return u;
}

// Generate support levels for the width exponents of this prime, in
// increasing order. Each recursive step fixes one new multiplicity.
void counts(power &s, int t, int seen, profile Q) {
  if (t == s.a) {
    Q[t] = k - seen;
    s.Q.push_back(Q);
    return;
  }
  for (int j = seen + 1; j < k; j++) {
    if (t < s.x && (j < 3 || j > k - 2))
      continue;
    for (int z = t + 1; z <= s.a; z++) {
      if (z > s.a - s.y && (k - j < 3 || k - j > k - 2))
        continue;
      if (min(z, s.x) - t > valuation(j, s.p))
        continue;
      if (z - max(t, s.a - s.y) > valuation(k - j, s.p))
        continue;
      Q[t] = j - seen;
      counts(s, z, j, Q);
    }
  }
}

int main(int argc, char **argv) {
  if (argc > 2 || (argc == 2 && string(argv[1]) != "--models"))
    throw invalid_argument("Expected --models");
  dump = argc == 2;
  if (!dump)
    cout << "k boards prefilters tables both-axes weighted survivors\n";
  k = 15;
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
          if (a >= 24)
            throw overflow_error("prime power capacity");
          power d{p, x, y, a, {}};
          counts(d, 0, 0, profile{});
          if (!d.Q.empty())
            D[m].push_back(d);
        }
      m++;
    }
    boards = dense = prime = notrivial = stable = support = 0;
    rec(0, 1, 1);
    if (!dump)
      cout << k << " " << boards << " " << dense << " " << prime << " "
           << notrivial << " " << stable << " " << support << endl;
    if (support) {
      cerr << "Unresolved candidates at k=" << k << "\n";
      return 1;
    }
  }
  if (!dump)
    cout << "No 15-piece tiling, assuming the 2 through 14 exclusion.\n";
}
