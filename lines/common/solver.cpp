// Exact tests on a stream of primitive boards and mandatory labels.
// See the adjacent count-specific census and proof for coverage.
#include <algorithm>
#include <array>
#include <climits>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
using namespace std;
using ll = long long;
using B = __uint128_t;
int pc(B m) { return __builtin_popcountll(m) + __builtin_popcountll(m >> 64); }
int low(B m) {
  return (uint64_t)m ? __builtin_ctzll(m) : 64 + __builtin_ctzll(m >> 64);
}
B bit(int i) { return B(1) << i; }
#include "profiles.hpp"
int k, m, n;

power S[24];
B group[24][24];
ll W, H, A;
vector<ll> X, Y;
vector<B> rows, cols;
vector<B> R[200], C[200];
ll branches, domains, both, stable, support, survivors, peak;
// A mask "wanted" is mandatory. Filter "allowed" by every compatible
// count profile. If a profile exactly meets a bin's required count,
// that bin supports no additional tile under this profile.
B forced;
bool possible(B &allowed, B wanted = 0) {
  wanted |= forced;
  if ((wanted & allowed) != wanted || pc(wanted) > k)
    return false;
  for (int l = m - 1; l >= 0; --l) {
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
  if (pc(wanted) == k)
    allowed = wanted;
  return pc(allowed) >= k;
}
template <class F> void each(B b, F f) {
  while (b) {
    int i = low(b);
    f(i);
    b &= b - 1;
  }
}
B mates[128];
constexpr int LIM = 65536;
using u64 = uint64_t;
u64 dp[129][LIM / 64];
void lines(ll size, vector<ll> &X, vector<B> &lines, B allow) {
  int idx[128], count = 0;
  lines.clear();
  each(allow, [&](int i) { idx[count++] = i; });
  sort(idx, idx + count, [&](int i, int j) { return X[i] > X[j]; });
  ll g = 0, W[129], G[129], S[129];
  S[count] = 0;
  for (int j = count - 1; j >= 0; j--) {
    W[j] = X[idx[j]];
    g = gcd(g, W[j]);
    G[j] = g;
    S[j] = min(size, S[j + 1] + W[j]);
  }
  // The suffix DP certifies unreachable sums below LIM. Above this
  // threshold use only the suffix total and divisibility conditions.
  const int cap = min(size, (ll)LIM - 1);

  dp[count][0] = 1;
  for (int j = count - 1; j >= 0; j--) {
    const int nb = min(S[j], ll(cap)) / 64 + 1,
              prev = min(S[j + 1], ll(cap)) / 64 + 1;
    memcpy(dp[j], dp[j + 1], prev * sizeof(u64));
    memset(dp[j] + prev, 0, (nb - prev) * sizeof(u64));
    if (W[j] > cap)
      continue;
    int shift = W[j] / 64, off = W[j] % 64;
    for (int w = 0; w < prev && w + shift < nb; w++) {
      u64 v = dp[j + 1][w];
      dp[j][w + shift] |= v << off;
      if (off && w + shift + 1 < nb)
        dp[j][w + shift + 1] |= v >> (64 - off);
    }
  }
  auto run = [&](auto &&self, int j, ll rem, B selected, B rest,
                 int left) -> void {
    if (!rem) {
      B labels = allow;
      if (possible(labels, selected))
        lines.push_back(selected);
      return;
    }
    if (!left || rem < W[count - 1] || pc(selected | forced) > k)
      return;
    for (; j < count; j++) {
      if (W[j] * left < rem || rem > S[j] || rem % G[j])
        break;
      if (rem <= cap && !(dp[j][rem / 64] >> (rem % 64) & 1))
        break;
      if (W[j] > rem)
        continue;
      int i = idx[j];
      if ((rest & bit(i)) != 0)
        self(self, j + 1, rem - W[j], selected | bit(i), rest & mates[i],
             left - 1);
    }
  };
  run(run, 0, size, 0, allow, (2 * k - 1) / 3);
}
void indexlines(vector<B> &L, vector<B> *bucket) {
  for (int i = 0; i < n; i++)
    bucket[i].clear();
  for (B l : L)
    each(l, [&](int i) { bucket[i].push_back(l); });
}

#include "dfs.hpp"
#include "projection.hpp"

using Key = tuple<int, int, int>;
map<Key, vector<profile>> cache;
void profiles() {
  m = 0;
  for (int p : {2, 3, 5, 7, 11, 13, 17}) {
    int a = valuation(A, p);
    if (!a)
      continue;
    int x = valuation(W, p), y = valuation(H, p);
    if (a >= 24)
      throw logic_error("too many levels");
    auto [it, fresh] = cache.try_emplace({p, x, y});
    auto &s = S[m];
    s = {p, x, y, a, {}};
    if (fresh) {
      counts(s, 0, 0, profile{});
      it->second = s.Q;
    } else
      s.Q = it->second;
    fill(group[m], group[m] + a + 1, B(0));
    for (int j = 0; j < n; ++j)
      group[m][valuation(X[j], p)] |= bit(j);
    m++;
  }
}

#include "path.hpp"
// The state network at 18 will query these same profiles repeatedly.
// Delete profiles already impossible on the original branch, working on
// the local copy. Earlier counts retain the original model exports.
long long tested_sweeps = 0, row_paths = 0;
void restrict_profiles(B pool) {
  for (int l = 0; l < m; ++l) {
    auto &s = S[l];
    int lo[24], hi[24];
    for (int i = 0; i <= s.a; ++i) {
      lo[i] = pc(group[l][i] & forced);
      hi[i] = pc(group[l][i] & pool);
    }
    auto incompatible = [&](const profile &q) {
      for (int i = 0; i <= s.a; ++i)
        if (q[i] < lo[i] || q[i] > hi[i])
          return true;
      return false;
    };
    s.Q.erase(remove_if(s.Q.begin(), s.Q.end(), incompatible), s.Q.end());
  }
}
void process(const string &line) {
  istringstream in(line);
  int req = 0;
  if (!(in >> W >> H >> n >> req) || n < k || req > k || req < 0 || n > 127 ||
      W <= 0 || H <= 0)
    throw logic_error("bad input or mask capacity");
  if (W > LLONG_MAX / H || W * H % k || W > LLONG_MAX / 128 ||
      H > LLONG_MAX / 128)
    throw overflow_error("invalid board or arithmetic range");
  A = W * H / k;
  X.resize(n);
  Y.resize(n);
  for (int i = 0; i < n; i++) {
    if (!(in >> X[i]) || X[i] <= 0 || X[i] >= W || A % X[i] || A / X[i] >= H)
      throw logic_error("width");
    Y[i] = A / X[i];
  }
  in >> ws;
  if (!in.eof())
    throw logic_error("extra data");
  forced = bit(req) - 1;
  profiles();
  B avail = bit(n) - 1, old;
  if (k == 18)
    restrict_profiles(avail);
  do {
    old = avail;
    if (!possible(avail))
      return;
    each(avail, [&](int i) {
      mates[i] = avail;
      if (!possible(mates[i], bit(i)))
        avail &= ~bit(i);
    });
  } while (old != avail);
  domains++;

  for (int j = 0; j < 2; j++) {
    auto &ls = j ? cols : rows;
    auto &dims = j ? Y : X;
    lines(j ? H : W, dims, ls, avail);
    B mask = 0;
    for (auto z : ls)
      mask |= z;
    avail &= mask;
    if (!possible(avail))
      return;
    if (k != 18)
      continue;
    peak = max(peak, ll(ls.size()));
    if (!j)
      ++tested_sweeps;
    Sweep test{j ? X : Y, j ? W : H, j ? C : R};
    if (!test.run(ls, avail))
      return;
    if (!j)
      ++row_paths;
  }
  ++both;
  peak = max(peak, ll(rows.size() + cols.size()));
  if (!weighted(avail))
    return;
  ++stable;
  emit();
  if (!edge_check(avail))
    return;
  ++support;
  if (full_check(avail)) {
    ++survivors;
    cerr << "unresolved " << line << "\n";
  }
}
int main(int argc, char **argv) {
  if (argc < 2 || argc > 3 || (argc == 3 && string(argv[2]) != "--models"))
    throw invalid_argument("usage: solver k [--models]");
  k = stoi(argv[1]);
  if (k < 16 || k > 18)
    throw invalid_argument("expected k from 16 through 18");
  dump = argc == 3;
  string line;
  while (getline(cin, line)) {
    ++branches;
    process(line);
  }
  if (!branches || !cin.eof() || !cout.flush())
    throw logic_error("incomplete stream");
  if (k == 18)
    cerr << "sweeps " << tested_sweeps << " row paths " << row_paths
         << " states " << states << endl;
  cerr << "k " << k << " branches " << branches << " domains " << domains
       << " both " << both << " weighted " << stable << " edge " << support
       << " open " << survivors << " peak " << peak << endl;
  return survivors ? 2 : 0;
}
