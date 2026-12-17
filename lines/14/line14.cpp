// All-board exclusion at 14, assuming 2 through 13 have been excluded.
// Run with --models to export the remaining 21 mixed-integer models.
// See README.md for the proof and the earlier line-bound notes for
// the prime-multiplicity and nonspanning arguments.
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
int residual = 0;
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
    if (cnt >= (2 * k - 1) / 3)
      return;
    for (; j < (int)idx.size() && sumleft[j] >= w && w % gcdleft[j] == 0; j++) {
      int i = idx[j];
      if (X[i] <= w)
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

struct side {
  B covered = 0;
  vector<B> lines;
};
// Branch on one still-uncovered tile and enumerate its possible
// transverse lines. A genuine layout always provides such a line.
bool dfs(side &r, side &c, B allowed) {
  B must = r.covered | c.covered;
  if ((must & allowed) != must || pc(must) > k || !possible(allowed, must))
    return false;
  if (r.covered == c.covered) {
    if (pc(must) == k) {
      cerr << "closed " << W << " " << H << " ";
      each(must, [&](int i) { cerr << X[i] << ","; });
      cerr << "\n";
      return true;
    }
    for (B l : rows) {
      if (!(l & ~must) || (l & allowed) != l)
        continue;
      bool ok = true;
      for (B a : c.lines)
        if (pc(a & l) != 1) {
          ok = false;
          break;
        }
      if (!ok)
        continue;
      side nxt = r;
      nxt.covered |= l;
      nxt.lines.push_back(l);
      if (dfs(nxt, c, allowed))
        return true;
    }
    return false;
  }
  bool row = pc(c.covered & ~r.covered) > 0;
  side &u = row ? r : c, &v = row ? c : r;
  auto bucket = row ? R : C;
  int best = INT_MAX;
  vector<B> trylines;
  for (B need = v.covered & ~u.covered; need; need &= need - 1) {
    int i = low(need);
    vector<B> options;
    for (B l : bucket[i]) {
      if ((l & allowed) != l || pc(l | must) > k)
        continue;
      bool ok = true;
      for (B a : v.lines)
        if (pc(a & l) != 1) {
          ok = false;
          break;
        }
      if (!ok)
        continue;
      options.push_back(l);
      if ((int)options.size() >= best)
        break;
    }
    if (options.empty())
      return false;
    if ((int)options.size() < best) {
      best = options.size();
      trylines.swap(options);
    }
  }
  for (B l : trylines) {
    B save = u.covered;
    u.covered |= l;
    u.lines.push_back(l);
    if (dfs(r, c, allowed))
      return true;
    u.lines.pop_back();
    u.covered = save;
  }
  return false;
}
// All divisor orientations, then alternating support propagation,
// two disjoint opposite boundaries in each direction, and DFS.
// Optional machine-readable export of the residual row and column MILP.
bool dump = false;
void emit() {
  if (!dump)
    return;
  cout << "{\"k\":" << k << ",\"W\":" << W << ",\"H\":" << H << ",\"widths\":[";
  for (int i = 0; i < n; i++)
    cout << (i ? "," : "") << X[i];
  for (auto L : {&rows, &cols}) {
    cout << "],\"" << (L == &rows ? "rows" : "cols") << "\":[";
    bool first = true;
    for (B b : *L) {
      cout << (first ? "" : ",") << "[";
      first = false;
      bool start = true;
      each(b, [&](int i) {
        cout << (start ? "" : ",") << i;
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

// If 11 divides W, three tiles have width divisible by 11. Their x
// intervals, together with a marked edge from W to 0, form a 4-cycle.
// Record all labels that have two admissible partners. Reflect across
// the diagonal if instead 11 divides H.
bool exceptional_triples() {
  const int p = 11;
  if (W % p && H % p)
    return true;
  if (!(W % p || H % p))
    throw logic_error("impossible exponent profile");
  auto &x = W % p ? Y : X;
  auto &y = W % p ? X : Y;
  ll w = W % p ? H : W, h = W % p ? W : H;
  set<ll> keep;
  vector<ll> plus, minus;
  for (int i = 0; i < int(x.size()); i++) {
    if (x[i] % p)
      continue;
    if (y[i] % p == h % p)
      plus.push_back(x[i]);
    if ((y[i] + h) % p == 0)
      minus.push_back(x[i]);
  }
  for (ll a : plus)
    for (ll b : plus)
      if (a != b) {
        for (ll c : plus)
          if (c != a && c != b && a + b + c == w) {
            keep.insert(a);
            keep.insert(b);
            keep.insert(c);
          }
        for (ll c : minus)
          if (a + b - c == w) {
            keep.insert(a);
            keep.insert(b);
            keep.insert(c);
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

B weighted_filter(vector<B> &lines, B allowed, vector<B> *cross,
                  const vector<ll> &lengths) {
  B any = 0;
  int out = 0;
  for (B pivot : lines) {
    B pool = allowed, must = pivot;
    if (!possible(pool, must))
      continue;
    bool viable = true;
    B oldpool, oldmust;
    do {
      oldpool = pool;
      oldmust = must;
      B next = 0;
      ll upper[128] = {}, lower[128] = {};
      for (B z = pivot; z; z &= z - 1) {
        int i = low(z);
        B some = 0, all = pool;
        for (B c : cross[i]) {
          if ((c & pivot) != bit(i) || (c & pool) != c || pc(c | must) > k)
            continue;
          B copy = pool;
          if (!possible(copy, c | must))
            continue;
          some |= c;
          all &= c;
        }
        if (!some) {
          viable = false;
          break;
        }
        next |= some;
        must |= all;
        each(some, [&](int j) { upper[j] += lengths[i]; });
        each(all, [&](int j) { lower[j] += lengths[i]; });
      }
      if (!viable)
        break;
      pool &= next;
      each(pool, [&](int j) {
        if (lengths[j] > upper[j] || lengths[j] < lower[j])
          pool &= ~bit(j);
      });
      if (!possible(pool, must)) {
        viable = false;
        break;
      }
    } while (oldpool != pool || oldmust != must);
    if (viable) {
      lines[out++] = pivot;
      any |= pivot;
    }
  }
  lines.resize(out);
  return any;
}
bool weighted(B &allowed) {
  int prev;
  do {
    prev = rows.size() + cols.size();
    indexlines(cols, C);
    allowed &= weighted_filter(rows, allowed, C, X);
    if (!possible(allowed))
      return false;
    indexlines(rows, R);
    allowed &= weighted_filter(cols, allowed, R, Y);
    if (!possible(allowed))
      return false;
  } while (prev != (int)(rows.size() + cols.size()));
  return true;
}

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
  if (!exceptional_triples())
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
  int oldsize;
  do {
    oldsize = rows.size() + cols.size();
    indexlines(cols, C);
    avail &= filter(rows, avail, C);
    if (!possible(avail))
      return;
    indexlines(rows, R);
    avail &= filter(cols, avail, R);
    if (!possible(avail))
      return;
  } while (oldsize != (int)(rows.size() + cols.size()));
  stable++;

  if (!weighted(avail))
    return;
  residual++;
  emit();
  if (cols.size() < rows.size())
    swap(rows, cols);
  indexlines(rows, R);
  indexlines(cols, C);
  bool ok = false;
  for (int i = 0; !ok && i < (int)rows.size(); i++) {
    for (int j = 0; !ok && j < i; j++) {
      B a = rows[i], b = rows[j], u = avail;
      if ((a & b) || pc(a | b) > k || !possible(u, a | b))
        continue;
      B cover = 0;
      for (B c : cols) {
        if ((c & u) != c || pc(c & a) != 1 || pc(c & b) != 1 ||
            pc(a | b | c) > k)
          continue;
        B s = u;
        if (!possible(s, a | b | c))
          continue;
        cover |= c;
      }
      if (((a | b) & cover) != (a | b) || pc(cover) < k ||
          !possible(cover, a | b))
        continue;
      side r{a | b, {a, b}};
      for (int uidx = 0; !ok && uidx < (int)cols.size(); uidx++) {
        B c = cols[uidx];
        if (pc(c & a) != 1 || pc(c & b) != 1 || (c & cover) != c)
          continue;
        for (int v = 0; !ok && v < uidx; v++) {
          B d = cols[v];
          if ((c & d) || pc(d & a) != 1 || pc(d & b) != 1 || (d & cover) != d)
            continue;
          side s{c | d, {c, d}};
          ok = dfs(r, s, cover);
        }
      }
    }
  }
  if (!ok)
    return;
  support++;
  cout << "survive " << k << " " << W << " " << H << " " << n << " "
       << pc(avail) << " " << rows.size() << " " << cols.size() << "\n";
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
    cout << "k boards labels profiles both-axes cross-support weighted "
            "survivors\n";
  k = 14;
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
           << notrivial << " " << stable << " " << residual << " " << support
           << endl;
    if (support) {
      cerr << "Unresolved candidates at k=" << k << "\n";
      return 1;
    }
  }
  if (!dump)
    cout << "No 14-piece tiling, assuming the 2 through 13 exclusion.\n";
}
