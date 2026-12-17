// Feed only 17-piece census records with 128 or more labels to this stage.
// Replace each input record with the complete output for it, including
// the possibility of no replacement. See README.md.
#include <algorithm>
#include <array>
#include <climits>
#include <ctime>
#include <iostream>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using ll = long long;
#include "../common/profiles.hpp"
int k = 17, m = 0;
power S[24];
ll W, H;
vector<ll> X, Y;
#include "pre.hpp"

void refine(const string &line) {
  istringstream in(line);
  int n, f;
  if (!(in >> W >> H >> n >> f) || W < 1 || H < 1 || W > LLONG_MAX / H ||
      W * H % k || n < 128 || n > cap || f < 0 || f > k)
    throw invalid_argument("expected one oversized 17-piece case");
  ll A = W * H / k;
  X.resize(n);
  Y.resize(n);
  Mask forced;
  set<ll> unique;
  for (int i = 0; i < n; i++) {
    ll w;
    if (!(in >> w) || w <= 0 || w >= W || A % w || A / w >= H ||
        !unique.insert(w).second)
      throw invalid_argument("invalid label");
    X[i] = w;
    Y[i] = A / w;
    if (i < f)
      forced.set(i);
  }
  string extra;
  if (in >> extra)
    throw invalid_argument("extra input");
  m = 0;
  ll rest = A;
  for (int p : {2, 3, 5, 7, 11, 13, 17}) {
    int a = valuation(A, p);
    if (a >= 25)
      throw overflow_error("exponent capacity");
    for (int j = 0; j < a; j++)
      rest /= p;
    power s{p, valuation(W, p), valuation(H, p), a, {}};
    counts(s, 0, 0, profile{});
    S[m++] = move(s);
  }
  if (rest != 1)
    throw invalid_argument("unexpected prime");
  Test t;
  t.initialize();
  t.max_bucket = cap;
  t.septet_budget = 5000000;
  auto before = consistent;
  t.sevens(0, t.base, forced);
  if (heavy || overflow)
    throw runtime_error("refinement capacity exceeded");
  cerr << W << " x " << H << " from " << n << " labels, forced " << f
       << ", emitted " << consistent - before << '\n';
}

int main() {
  string line;
  int count = 0;
  while (getline(cin, line)) {
    refine(line);
    count++;
  }
  cout.flush();
  if (!cin.eof() || !cout)
    throw runtime_error("input or output failure");
  cerr << "Input cases " << count << " output " << consistent << " largest "
       << big << "\n";
}
