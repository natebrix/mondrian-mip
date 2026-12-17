#include "fast_exceptional.hpp"
#include "seven17.hpp"
#include <bitset>
constexpr int cap = 512;
using Mask = bitset<cap>;
using Choices = vector<Mask>;
template <class T> void foreach_set(const Mask &v, T func) {
  for (int i = v._Find_first(); i < cap; i = v._Find_next(i))
    func(i);
}
long long nactive, ntested, visited, consistent, ot, overflow, heavy, early;
int modulo = 1, shard = 0;
long long boards = 0;
int big = 0;
void stats() {
  cerr << "k " << k << " b " << boards << " tested " << ntested << " base "
       << nactive << " early " << early << " huge " << heavy << " visits "
       << visited << " to7 " << ot << " ok " << consistent << " over "
       << overflow << " big " << big << " time "
       << double(clock()) / CLOCKS_PER_SEC << endl;
}
// A genuine label set must intersect domain in an entry of yes.
struct Row {
  int p, e;
  Mask domain;
  Choices yes;
};
struct Test {
  int septet_budget = 15000, max_bucket = 42;
  int n;
  Mask bin[9][25], base;

  vector<Row> bigp;
  vector<profile> profiles[9];
  vector<int> active;
  void initialize() {
    n = X.size();
    if (n > cap)
      throw logic_error("mask capacity");
    for (int i = 0; i < n; i++) {
      base[i] = true;
      ll d = X[i];
      for (int l = 0; l < m; l++) {
        int t = 0;
        while (d % S[l].p == 0) {
          d /= S[l].p;
          t++;
        }
        if (t >= 25)
          throw logic_error("profile");

        bin[l][t][i] = 1;
      }
    }
    for (int l = m - 1; l >= 0; l--) {
      auto &s = S[l];
      if (!s.a)
        continue;
      if (s.a >= 25)
        throw logic_error("exponent capacity");
      int c[25];
      for (int t = 0; t <= s.a; t++)
        c[t] = bin[l][t].count();
      for (auto &p : s.Q) {
        bool ok = true;
        for (int t = 0; t <= s.a; t++)
          if (p[t] > c[t]) {
            ok = false;
            break;
          }
        if (ok)
          profiles[l].push_back(p);
      }
      active.push_back(l);
    }
  }
  // Retain every label that lies in a compatible multiplicity bin.
  bool trim(Mask &live, const Mask &forced) {
    if ((forced & ~live).any() || forced.count() > size_t(k))
      return false;
    for (int l : active) {
      int a = S[l].a;
      int lo[25], hi[25];
      unsigned ok = 0;
      for (int t = 0; t <= a; t++) {
        lo[t] = (bin[l][t] & forced).count();
        hi[t] = (bin[l][t] & live).count();
      }
      bool any = false;
      for (auto &q : profiles[l]) {
        bool good = true;
        for (int t = 0; t <= a; t++)
          if (q[t] < lo[t] || q[t] > hi[t]) {
            good = false;
            break;
          }
        if (!good)
          continue;
        any = true;
        for (int t = 0; t <= a; t++)
          if (q[t] > lo[t])
            ok |= 1u << t;
      }
      if (!any)
        return false;
      for (int t = 0; t <= a; t++)
        if (!(ok >> t & 1))
          live &= ~bin[l][t] | forced;
    }
    return live.count() >= size_t(k);
  }
  // Complete choices at 13, now stored as masks.
  void get13(const vector<ll> &x, const vector<ll> &y, ll w, ll h) {
    if (h % 13 == 0)
      throw logic_error("unexpected 13 profile");
    Row t{13, 1, {}, {}};
    vector<int> r[13];
    int inv = 1;
    while (h % 13 * inv % 13 != 1)
      inv++;
    for (int i = 0; i < n; i++)
      if (x[i] % 13 == 0) {
        t.domain[i] = 1;
        r[y[i] % 13 * inv % 13].push_back(i);
      }
    auto add = [&](int a, int b, int c, int d) {
      Mask v;
      v.set(a).set(b).set(c).set(d);
      if (v.count() == 4)
        t.yes.push_back(v);
    };
    // Four-edge open path. Group by number of negative edges.
    for (int a : r[1])
      for (int b : r[1])
        if (a < b) {
          for (int c : r[1])
            if (b < c) {
              for (int d : r[1])
                if (c < d && x[a] + x[b] + x[c] + x[d] == w)
                  add(a, b, c, d);
              for (int d : r[12])
                if (x[a] + x[b] + x[c] - x[d] == w)
                  add(a, b, c, d);
            }
          for (int c : r[12])
            for (int d : r[12])
              if (c < d && x[a] + x[b] - x[c] - x[d] == w)
                add(a, b, c, d);
        }
    // Diamond. Modulo 13, 1/2=7, 1/3=9, 2/3=5.
    vector<pair<int, int>> paths;
    for (int a : r[7])
      for (int b : r[7])
        if (a < b && x[a] + x[b] == w) {
          for (auto [c, d] : paths)
            add(a, b, c, d);
          paths.emplace_back(a, b);
        }
    for (int a : r[1])
      for (int b : r[9])
        if (x[a] + x[b] == w)
          for (int c : r[5]) {
            for (int d : r[5])
              if (c < d && x[c] + x[d] == x[b])
                add(a, b, c, d);
            for (int d : r[8])
              if (x[c] - x[d] == x[b])
                add(a, b, c, d);
          }
    bigp.push_back(move(t));
  }
  // Apply the six-label systems to the remaining 11-divisible widths.
  void get11(const vector<ll> &x, const vector<ll> &y, ll w, ll h) {
    Row t{11, 1, {}, {}};
    for (int i = 0; i < n; i++)
      if (x[i] % 11 == 0)
        t.domain[i] = 1;
    vector<ll> a, b;
    vector<int> ids;
    foreach_set(base & t.domain, [&](int i) {
      a.push_back(x[i]);
      b.push_back(y[i]);
      ids.push_back(i);
    });
    fast_exceptional<11, 6>(a, b, w, h, [&](array<int, 6> I) {
      Mask o;
      for (int i : I)
        o.set(ids[i]);
      t.yes.push_back(o);
    });
    bigp.push_back(move(t));
  }
  // For a 14-unit width profile use 7. For a doubled board exponent use 49.
  Row triple7(const vector<ll> &x, const vector<ll> &y, ll w, ll h) {
    if (h % 7 == 0)
      throw logic_error("unexpected 7 profile");
    Row t{7, 2, {}, {}};
    int unit = (w % 49) ? 7 : 49;
    vector<int> a, c;
    for (int i = 0; i < int(x.size()); i++)
      if (x[i] % unit == 0) {
        t.domain[i] = 1;
        if ((y[i] - h) % 7 == 0)
          a.push_back(i);
        if ((y[i] + h) % 7 == 0)
          c.push_back(i);
      }
    for (int i : a)
      for (int j : a)
        if (i < j) {
          for (int b : a)
            if (j < b && x[i] + x[j] + x[b] == w)
              t.yes.push_back(Mask().set(i).set(j).set(b));
          for (int b : c)
            if (x[i] + x[j] - x[b] == w)
              t.yes.push_back(Mask().set(i).set(j).set(b));
        }
    return t;
  }
#include "small.hpp"
  struct Cache {
    Mask domain;
    Choices sept, trip;
    bool ready = false;
  };
  Cache cache[2];
  // Cache results on small domains. A budget overrun leaves the choice for
  // sevens().
  bool prepare7(int d) {
    auto &c = cache[d];
    ll w = d ? H : W, h = d ? W : H;
    if (w % 7)
      return true;
    const auto &x = d ? Y : X, &y = d ? X : Y;
    vector<int> ids;
    vector<ll> a, b;
    foreach_set(base, [&](int i) {
      if (x[i] % 7) {
        ids.push_back(i);
        a.push_back(x[i]);
        b.push_back(y[i]);
        c.domain.set(i);
      }
    });
    if (c.domain.count() < 7)
      return false;
    if (c.domain.count() > 69)
      return true;
    bool can14 = w % 49 && h % 7 && c.domain.count() >= 14;
    auto r = extra7::scan(a, b, 7000);
    if (!r.complete)
      return true;
    Mask avail;
    auto add = [&](Mask z, Mask pool, Choices &keep) {
      if (trim(pool, z)) {
        keep.push_back(z);
        avail |= pool;
      }
    };
    if (can14) {
      auto t = triple7(x, y, w, h);
      for (auto &z : t.yes)
        if (!(z & ~base).any())
          add(z, (base & c.domain) | z, c.trip);
    }
    for (auto &u : r.sept) {
      Mask z;
      for (int i : u)
        z.set(ids[i]);
      add(z, (base & ~c.domain) | z, c.sept);
    }
    c.ready = true;
    base &= avail;
    return trim(base, {});
  }
  bool early_tables() {
    // Early support from 13/49. Each valid combination induces a survivor.
    for (auto &r : bigp) {
      Mask avail;
      for (auto &z : r.yes) {
        auto pool = (base & ~r.domain) | (base & z);
        if (trim(pool, z))
          avail |= pool;
      }
      base &= avail;
      if (!trim(base, {}))
        return false;
    }
    return true;
  }
  // Choose seven units or, where applicable, their three-label complement.
  void sevens(int axis, Mask live, Mask forced) {
    if (axis == 2) {
      while (true) {
        auto was = live;
        if (!trim(live, forced))
          return;
        if (live == was)
          break;
      }
      if (!small(live, forced))
        return;
      ++consistent;
      cout << W << " " << H << " " << live.count() << " " << forced.count();
      foreach_set(forced, [&](int i) { cout << " " << X[i]; });
      foreach_set(live & ~forced, [&](int i) { cout << " " << X[i]; });
      cout << "\n";
      big = max(big, int(live.count()));
      if (live.count() >= 128)
        overflow++;
      return;
    }
    ll w = axis ? H : W, h = axis ? W : H;
    if (w % 7) {
      sevens(axis + 1, live, forced);
      return;
    }
    auto &c = cache[axis];
    if (c.ready) {
      auto join = [&](Mask dom, Choices &lst) {
        Mask need = forced & dom;
        for (auto &z : lst)
          if ((need & ~z).none() && (z & ~live).none()) {
            Mask allowed = (live & ~dom) | z;
            Mask req = forced | z;
            if (trim(allowed, req))
              sevens(axis + 1, allowed, req);
          }
      };
      join(c.domain, c.sept);
      join(~c.domain, c.trip);
      return;
    }
    vector<ll> x, y;
    int index[cap]{};
    Mask units;
    foreach_set(live, [&](int i) {
      index[x.size()] = i;
      x.push_back(axis ? Y[i] : X[i]);
      y.push_back(axis ? X[i] : Y[i]);
      if (x.back() % 7)
        units.set(i);
    });
    auto r = extra7::scan(x, y, septet_budget, max_bucket);
    // If this larger budget still fails, skip this cut while keeping the
    // branch.
    if (!r.complete) {
      heavy++;
      sevens(axis + 1, live, forced);
      return;
    }
    auto branch = [&](Mask z, Mask restriction) {
      Mask q = forced | z;
      Mask a = live & (~restriction | z);
      if (trim(a, q))
        sevens(axis + 1, a, q);
    };
    for (auto &a : r.sept) {
      Mask z;
      for (int i : a)
        z.set(index[i]);
      if ((forced & units & ~z).none())
        branch(z, units);
    }
    if (w % 49 && h % 7) {
      auto triples = triple7(x, y, w, h);
      for (auto &a : triples.yes) {
        Mask z;
        foreach_set(a, [&](int i) { z.set(index[i]); });
        branch(z, live & ~units);
      }
    }
  }
  // Branch on mandatory groups. Every retained option restricts only its
  // domain.
  void reduce(int pos, Mask live, Mask forced) {
    visited++;
    if (pos < int(bigp.size())) {
      const auto &t = bigp[pos];
      Mask fixed = t.domain & forced;
      for (const auto &choice : t.yes) {
        if ((fixed & ~choice).any() || (choice & ~live).any())
          continue;
        Mask req = forced | choice, avail = (live & ~t.domain) | choice;
        if (trim(avail, req))
          reduce(pos + 1, avail, req);
      }
      return;
    }
    ++ot;
    sevens(0, live, forced);
  }
  void run() {
    initialize();
    if (W % 13 == 0)
      get13(X, Y, W, H);
    if (H % 13 == 0)
      get13(Y, X, H, W);
    if (!bigp.empty() && bigp.back().yes.empty())
      return;

    if (W % 49 == 0)
      bigp.push_back(triple7(X, Y, W, H));
    if (H % 49 == 0)
      bigp.push_back(triple7(Y, X, H, W));
    if (!early_tables())
      return;
    if (!prepare7(0) || !prepare7(1))
      return;
    if (W % 11 == 0)
      get11(X, Y, W, H);
    if (H % 11 == 0)
      get11(Y, X, H, W);
    sort(bigp.begin(), bigp.end(),
         [](auto &a, auto &b) { return a.yes.size() < b.yes.size(); });
    if (!bigp.empty() && !bigp[0].yes.size())
      return;
    early++;
    if (!trim(base, {}))
      return;

    reduce(0, base, {});
  }
};
void handle() {
  ntested++;
  if (++nactive % 5000 == 0)
    stats();
  Test a;
  a.run();
}
