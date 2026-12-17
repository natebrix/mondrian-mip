// All-board exclusion for 2..12, and for 13 given 2..12.
// Use --thirteen to test 13. Use --models to export the residual MILPs.
// See README.md and thirteen.md for derivations.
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
    if (cnt >= k - 2)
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

void process() {
  boards++;
  X.clear();
  Y.clear();
  if (W > LLONG_MAX / H)
    throw overflow_error("board area");
  if (W * H % k)
    throw logic_error("nonintegral tile area");
  A = W * H / k;
  for (ll i = 1; i * i <= A; i++)
    if (A % i == 0) {
      if (i < W && A / i < H) {
        X.push_back(i);
        Y.push_back(A / i);
      }
      if (i * i != A && i < H && A / i < W) {
        Y.push_back(i);
        X.push_back(A / i);
      }
    }

  if (k == 13) {
    // There are exactly two exceptional tiles when 11 divides one axis.
    // Their lengths on that axis sum to its full extent. The other two
    // lengths equal the opposite extent modulo 11.
    if (W % 11 == 0 && H % 11 == 0)
      throw logic_error("inconsistent prime profile");
    bool special = W % 11 == 0 || H % 11 == 0;
    bool horizontal = W % 11 == 0;
    auto &A1 = horizontal ? X : Y;
    auto &A2 = horizontal ? Y : X;
    ll S1 = horizontal ? W : H, S2 = horizontal ? H : W;
    if (special) {
      set<ll> keep;
      for (int i = 0; i < (int)A1.size(); i++) {
        if (A1[i] % 11 != 0 || A2[i] % 11 != S2 % 11)
          continue;
        if (A % (S1 - A1[i]) || A / (S1 - A1[i]) >= S2)
          continue;
        keep.insert(A1[i]);
      }
      if (keep.empty())
        return;
      int n = 0;
      for (int i = 0; i < (int)A1.size(); i++) {
        if (A1[i] % 11 == 0 && !keep.count(A1[i]))
          continue;
        A1[n] = A1[i];
        A2[n++] = A2[i];
      }
      X.resize(n);
      Y.resize(n);
    }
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
  bool thirteen = false;
  for (int i = 1; i < argc; i++) {
    const string flag = argv[i];
    if (flag == "--models")
      dump = true;
    else if (flag == "--thirteen")
      thirteen = true;
    else
      throw invalid_argument("Expected --models or --thirteen");
  }
  if (!dump) {
    if (thirteen)
      cout << "k boards mod11-and-profile masks both-line-families fixed-point "
              "surviving\n";
    else
      cout << "k boards enough-labels valuation-support both-line-families "
              "fixed-point surviving\n";
  }
  for (k = thirteen ? 13 : 2; k <= (thirteen ? 13 : 12); k++) {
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
  if (!dump) {
    if (thirteen)
      cout << "No 13-piece width-distinct rational tiling, given the 2 through "
              "12 exclusion.\n";
    else
      cout << "No width-distinct rational tiling with 2 through 12 pieces.\n";
  }
}
