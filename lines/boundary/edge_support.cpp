// Alternative check of exported models. Read the integer stream produced by
// edge_replay.py, without relying on the enumeration program's search code.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
using Bits = uint64_t;
using Length = int64_t;

int count_bits(Bits b) { return __builtin_popcountll(b); }
int first(Bits b) { return __builtin_ctzll(b); }
Bits flag(int i) { return Bits(1) << i; }

struct Profile {
  vector<Bits> bins;
  vector<vector<int>> options;
};

struct Boundary {
  Bits outer, inner, allowed;
  int ending;
  Bits labels() const { return outer | inner; }
};

struct Board {
  int k, n;
  Length extent[2];
  vector<Length> size[2];
  vector<Bits> lines[2];
  vector<Profile> profiles;
  // Check the prime count vectors and delete labels with no support.
  bool profile(Bits &pool, Bits required) const {
    if ((required & ~pool) || count_bits(required) > k || count_bits(pool) < k)
      return false;
    for (const Profile &p : profiles) {
      if (p.bins.size() == 1)
        continue;
      int lo[64], hi[64];
      int len = p.bins.size();
      for (int i = 0; i < len; i++) {
        lo[i] = count_bits(p.bins[i] & required);
        hi[i] = count_bits(p.bins[i] & pool);
      }
      bool found = false;
      Bits keep = required;
      for (auto &q : p.options) {
        int i = 0;
        while (i < len && lo[i] <= q[i] && q[i] <= hi[i])
          i++;
        if (i != len)
          continue;
        found = true;

        for (i = 0; i < len; i++)
          if (lo[i] < q[i])
            keep |= p.bins[i];
        if (!(pool & ~keep))
          break;
      }
      if (!found)
        return false;
      pool &= keep;
    }
    return count_bits(pool) >= k;
  }

  // Classify transverse patterns by their intersection with the inner row
  // of the first boundary. Class i has the known total thickness size[d][i].
  struct Pair {
    Bits must, pool, pivot;
    vector<Bits> columns;
  };
  Bits reduce(int d, const Boundary &a, const Boundary *b = nullptr,
              vector<Pair> *output = nullptr) const {
    Bits pool = a.allowed, required = a.labels();
    if (b) {
      pool &= b->allowed;
      required |= b->labels();
    }
    vector<Bits> candidates;
    for (Bits v : lines[1 - d]) {
      if (v & ~pool || count_bits(v & a.outer) != 1 ||
          count_bits(v & a.inner) != 1)
        continue;
      if (b && (count_bits(v & b->outer) != 1 || count_bits(v & b->inner) != 1))
        continue;
      candidates.push_back(v);
    }
    // A small option goes to HiGHS unchanged. For a large list, first
    // filter transverse patterns by elementary count compatibility.
    if (output && candidates.size() <= 12) {
      output->push_back({required, pool, a.inner, candidates});
      output = nullptr;
    }
    if (!profile(pool, required))
      return 0;
    for (;;) {
      Bits oldpool = pool, oldrequired = required;
      Bits some[64] = {}, every[64];
      fill(every, every + n, pool);
      size_t kept = 0;
      for (Bits v : candidates) {
        Bits copy = pool;
        if (!profile(copy, required | v))
          continue;
        int i = first(v & a.inner);
        some[i] |= v;
        every[i] &= v;
        candidates[kept++] = v;
      }
      candidates.resize(kept);
      if (output) {
        // The mixed-integer model receives all patterns before applying
        // any of the joint thickness bounds for this boundary pair.
        output->push_back({required, pool, a.inner, candidates});
        output = nullptr;
      }
      Length lower[64] = {}, upper[64] = {};
      for (Bits t = a.inner; t; t &= t - 1) {
        int i = first(t);
        if (!some[i])
          return 0;
        required |= every[i];
        for (Bits v = some[i]; v; v &= v - 1)
          upper[first(v)] += size[d][i];
        for (Bits v = every[i]; v; v &= v - 1)
          lower[first(v)] += size[d][i];
      }
      for (Bits v = pool; v; v &= v - 1) {
        int j = first(v);
        if (lower[j] > size[d][j] || upper[j] < size[d][j])
          pool ^= flag(j);
      }
      if (!profile(pool, required))
        return 0;
      if (oldpool == pool && oldrequired == required)
        return pool;
    }
  }

  bool fits(int d, const Boundary &a, const Boundary &b) const {
    if (a.outer & b.outer || a.labels() & ~b.allowed || b.labels() & ~a.allowed)
      return false;
    const auto &depth = size[1 - d];
    for (Bits x = a.labels() & b.labels(); x; x &= x - 1) {
      int i = first(x);
      Length from_a = (a.outer & flag(i)) ? 0 : depth[a.ending];
      Length from_b = (b.outer & flag(i)) ? 0 : depth[b.ending];
      if (from_a + depth[i] + from_b != extent[1 - d])
        return false;
    }
    return true;
  }

  struct Survivor {
    array<Bits, 4> patterns;
    Bits allowed;
  };
  vector<Survivor> axis(int d) const {
    vector<Survivor> survivors;
    vector<Boundary> candidates;
    for (Bits outer : lines[d]) {
      int widest = first(outer);
      for (Bits t = outer; t; t &= t - 1)
        if (size[d][first(t)] > size[d][widest])
          widest = first(t);
      Bits rest = outer ^ flag(widest);
      for (Bits inner : lines[d]) {
        if ((inner & outer) != rest || count_bits(inner & ~outer) < 2)
          continue;
        Boundary q{outer, inner, flag(n) - 1, widest};
        q.allowed = reduce(d, q);
        if (q.allowed)
          candidates.push_back(q);
      }
    }
    int pairs = 0, left = 0;
    vector<Pair> model;
    for (size_t i = 0; i < candidates.size(); i++)
      for (size_t j = 0; j < i; j++) {
        const auto &a = candidates[i], &b = candidates[j];
        if (!fits(d, a, b))
          continue;
        pairs++;
        Bits allowed = reduce(d, a, &b, &model);
        if (allowed) {
          left++;
          survivors.push_back({{a.outer, a.inner, b.outer, b.inner}, allowed});
        }
      }
    cout << extent[0] << " " << extent[1] << " " << d << " "
         << candidates.size() << " " << pairs << " " << left << " "
         << model.size() << "\n";
    for (const auto &p : model) {
      cout << p.must << " " << p.pool << " " << p.pivot << " "
           << p.columns.size();
      for (Bits col : p.columns)
        cout << " " << col;
      cout << "\n";
    }
    return survivors;
  }
  bool joint(const vector<Survivor> &r, const vector<Survivor> &c) const {
    for (const auto &a : r)
      for (const auto &b : c) {
        Bits pool = a.allowed & b.allowed;
        Bits required = 0;
        bool ok = true;
        for (Bits row : a.patterns) {
          required |= row;
          for (Bits col : b.patterns) {
            required |= col;
            if (count_bits(row & col) != 1)
              ok = false;
          }
        }
        if (ok && profile(pool, required))
          return true;
      }
    return false;
  }
  void read() {
    cin >> extent[0] >> extent[1] >> n;
    if (k < 2 || n < k || n > 63)
      throw runtime_error("invalid label count");
    Length area = extent[0] * extent[1] / k;
    for (int j = 0; j < n; ++j) {
      Length w;
      cin >> w;
      if (w <= 0 || area % w)
        throw runtime_error("bad width");
      size[0].push_back(w);
      size[1].push_back(area / w);
    }
    for (auto &array : lines) {
      int r;
      cin >> r;
      for (int j = 0; j < r; j++) {
        int len;
        cin >> len;
        if (len < 2 || len > k)
          throw runtime_error("invalid line length");
        Bits pattern = 0;
        while (len--) {
          int x;
          cin >> x;
          if (x < 0 || x >= n)
            throw runtime_error("bad index");
          pattern |= flag(x);
        }
        array.push_back(pattern);
      }
    }
    int m;
    cin >> m;
    while (m--) {
      int p, r, a;
      cin >> p >> r >> a;
      if (a < 1 || a > 64 || p < 2)
        throw runtime_error("bad profile");
      Profile q;
      q.bins.resize(a);
      for (int i = 0; i < n; i++) {
        int u = 0;
        for (Length w = size[0][i]; w % p == 0; w /= p)
          u++;
        q.bins.at(u) |= flag(i);
      }
      q.options.assign(r, vector<int>(a));
      for (auto &v : q.options)
        for (int &t : v)
          cin >> t;
      profiles.push_back(q);
    }
  }
};
int main() {
  ios::sync_with_stdio(false);
  int k;
  while (cin >> k) {
    Board b;
    b.k = k;
    cin.exceptions(ios::failbit | ios::badbit);
    b.read();
    cin.exceptions(ios::badbit);
    auto r = b.axis(0);
    auto c = b.axis(1);
    cout << "joint " << b.joint(r, c) << "\n";
  }
}
