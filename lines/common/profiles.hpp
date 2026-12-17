#pragma once
#include <array>
#include <vector>
using profile = array<int, 48>;
struct power {
  int p, x, y, a;
  vector<profile> Q;
};

extern int k;
int valuation(ll i, int p) {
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
