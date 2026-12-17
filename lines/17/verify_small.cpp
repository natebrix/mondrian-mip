// Positive check of the arithmetic rules using the known 24-label solution.
// Only the labels and their actual exponent counts are used in this test.
// The 17-piece census never reads this data.
#include <algorithm>
#include <array>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>
using namespace std;
using ll = long long;
#include "../common/profiles.hpp"
int k = 24, m = 5;
power S[24];
ll W = 16128, H = 6600;
vector<ll> X, Y;
#include "pre.hpp"

int main() {
  mt19937 gen(27);
  X = {768,  1280, 14080, 1408, 12672, 1584, 11088, 1848,
       7700, 1540, 5775,  1925, 4200,  1575, 1920,  6720,
       1680, 3465, 2688,  1792, 2240,  5040, 5376,  8960};
  ll A = W * H / k;
  for (ll w : X)
    Y.push_back(A / w);
  Mask actual;
  for (int i = 0; i < k; i++)
    actual.set(i);
  for (int axis = 0; axis < 2; axis++) {
    const int primes[] = {2, 3, 5, 7, 11};
    for (int l = 0; l < m; l++) {
      int p = primes[l];
      power s{p, valuation(W, p), valuation(H, p), valuation(A, p), {}};
      profile q{};
      for (int i = 0; i < k; i++)
        q[valuation(X[i], p)]++;
      s.Q.push_back(q);
      S[l] = s;
    }
    for (int trial = 0; trial < 60; trial++) {
      X.resize(k);
      Y.resize(k);
      for (ll w = 1; w < W; w++)
        if (A % w == 0 && A / w < H && find(X.begin(), X.end(), w) == X.end() &&
            gen() % 5 == 0) {
          X.push_back(w);
          Y.push_back(A / w);
        }
      Test t;
      t.initialize();
      Mask required;
      for (int j = 0; j < k; j++)
        if (trial == 0 || gen() % 3)
          required.set(j);
      Mask pool = t.base;
      if (!t.small(pool, required) || (actual & ~pool).any() ||
          (required & ~actual).any())
        throw runtime_error("valid labels removed or false requirement added");
    }
    swap(W, H);
    swap(X, Y);
  }
  cout << "Both axes passed on 120 selections of optional labels.\n";
}
