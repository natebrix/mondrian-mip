#include "fan_projection.hpp"
#include "fast_exceptional.hpp"
#include "seven18.hpp"
#include <bitset>
#include <ctime>
constexpr int cap = 1156;
using Mask = bitset<cap>;
using Choices = vector<Mask>;
template <class T> void foreach_set(const Mask &v, T func) {
  for (int i = v._Find_first(); i < cap; i = v._Find_next(i))
    func(i);
}
#include "fixed7.hpp"
long long sampled = 0;
int peak = 0;
long long ntested, visited, consistent, ot, overflow, heavy, early;
int modulo = 1, shard = 0;
long long boards = 0;
int big = 0;
void stats() {
  cerr << "k " << k << " b " << boards << " sampled " << sampled << " peak "
       << peak << " tested " << ntested << " early " << early << " huge "
       << heavy << " visits " << visited << " to7 " << ot << " ok "
       << consistent << " over " << overflow << " big " << big << " time "
       << double(clock()) / CLOCKS_PER_SEC << endl;
}
// Every valid label set intersects domain in one of the entries of yes.
struct Row {
  int p, e;
  Mask domain;
  Choices yes;
};
struct Test {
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
  // Retain all labels that could occur in a compatible multiplicity profile.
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

  template <int P, int R>
  // Enumerate exceptional label choices via balanced currents, then require a
  // boundary fan.
  void large(const vector<ll> &x, const vector<ll> &y, ll w, ll h) {
    Row t{P, 1, {}, {}};
    for (int i = 0; i < n; i++)
      if (x[i] % P == 0)
        t.domain[i] = 1;
    vector<array<int, R>> choices;
    vector<ll> x0, y0;
    vector<int> labels;
    foreach_set(t.domain & base, [&](int i) {
      x0.push_back(x[i]);
      y0.push_back(y[i]);
      labels.push_back(i);
    });
    fast_exceptional<P, R>(x0, y0, w, h, [&](array<int, R> I) {
      for (int &a : I)
        a = labels[a];
      sort(I.begin(), I.end());
      choices.push_back(I);
    });
    sort(choices.begin(), choices.end());
    choices.erase(unique(choices.begin(), choices.end()), choices.end());
    FanProjection<P, R> proj(x, y, w, h);
    foreach_set(base, [&](int i) { proj.add(i); });
    for (auto &I : choices)
      if (proj.check(I)) {
        Mask z;
        for (int i : I)
          z.set(i);
        t.yes.push_back(z);
      }
    bigp.push_back(move(t));
  }
  // Four unit heights for prime 7: either 7|w with fourteen unit
  // widths, or 49|w with seven unit widths and seven at valuation one.
  Row four7(const vector<ll> &x, const vector<ll> &y, ll w, ll h) {
    if (h % 7 == 0 || w % 7 != 0)
      throw logic_error("unexpected 7 profile");
    Row t{7, 2, {}, {}};
    int unit = (w % 49) ? 7 : 49;
    vector<int> r[7];
    int inv = 1;
    while (h % 7 * inv % 7 != 1)
      inv++;
    for (int i = 0; i < int(x.size()); i++)
      if (x[i] % unit == 0) {
        t.domain[i] = 1;
        r[y[i] % 7 * inv % 7].push_back(i);
      }
    auto add = [&](int a, int b, int c, int d) {
      Mask v;
      v.set(a).set(b).set(c).set(d);
      if (v.count() == 4)
        t.yes.push_back(v);
    };
    // Three possibilities for the number of reversed interior edges.
    for (int a : r[1])
      for (int b : r[1])
        if (a < b) {
          for (int c : r[1])
            if (b < c) {
              for (int d : r[1])
                if (c < d && x[a] + x[b] + x[c] + x[d] == w)
                  add(a, b, c, d);
              for (int d : r[6])
                if (x[a] + x[b] + x[c] - x[d] == w)
                  add(a, b, c, d);
            }
          for (int c : r[6])
            for (int d : r[6])
              if (c < d && x[a] + x[b] - x[c] - x[d] == w)
                add(a, b, c, d);
        }
    // Diamond. Modulo 7, 1/2=4, 1/3=5, 2/3=3.
    vector<pair<int, int>> paths;
    for (int a : r[4])
      for (int b : r[4])
        if (a < b && x[a] + x[b] == w) {
          for (auto [c, d] : paths)
            add(a, b, c, d);
          paths.emplace_back(a, b);
        }
    for (int a : r[1])
      for (int b : r[5])
        if (x[a] + x[b] == w)
          for (int c : r[3]) {
            for (int d : r[3])
              if (c < d && x[c] + x[d] == x[b])
                add(a, b, c, d);
            for (int d : r[4])
              if (x[c] - x[d] == x[b])
                add(a, b, c, d);
          }
    return t;
  }
  // At 5^3 the three exceptional widths must trace a signed path across the
  // board.
  Row triple5(const vector<ll> &x, const vector<ll> &y, ll w, ll h) {
    if (h % 5 == 0)
      throw logic_error("unexpected 5 profile");
    Row t{5, 3, {}, {}};
    int unit = 125;
    vector<int> a, c;
    for (int i = 0; i < int(x.size()); i++)
      if (x[i] % unit == 0) {
        t.domain[i] = 1;
        if ((y[i] - h) % 5 == 0)
          a.push_back(i);
        if ((y[i] + h) % 5 == 0)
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
#include "../17/small.hpp"
  bool reduce_tables() {

    for (auto &t : bigp) {
      Mask net;
      int j = 0;
      for (const auto &z : t.yes) {
        if ((z & ~base).any())
          continue;
        Mask live = (base & ~t.domain) | z;
        if (!trim(live, z))
          continue;
        t.yes[j++] = z;
        net |= live;
      }
      t.yes.resize(j);
      if (!j)
        return false;
      base &= net;
    }
    return true;
  }
  struct Septets {
    bool tried = false, ready = false;
    Choices choices;
  };
  Septets cache[2];
  // Cache complete septet lists on small domains. Otherwise try the narrowed
  // domain.
  bool cached(int axis) {
    auto &c = cache[axis];
    if (c.tried)
      return c.ready;
    c.tried = true;
    const auto &x = axis ? Y : X, &y = axis ? X : Y;
    ll h = axis ? W : H;
    Mask all;
    foreach_set(base, [&](int i) {
      if (x[i] % 7)
        all.set(i);
    });
    if (all.count() > (h % 7 ? 66 : 105))
      return false;
    vector<ll> x0, y0;
    vector<int> ids;
    foreach_set(all, [&](int i) {
      ids.push_back(i);
      x0.push_back(x[i]);
      y0.push_back(y[i]);
    });
    auto r = extra7::scan(x0, y0, 15000);
    if (!r.complete)
      return false;
    for (auto &a : r.sept) {
      Mask z;
      for (int i : a)
        z.set(ids[i]);
      c.choices.push_back(z);
    }
    return c.ready = true;
  }
  // Seven units or, if feasible, the four-label complement of fourteen units.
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
    auto &x = axis ? Y : X;
    auto &y = axis ? X : Y;
    Mask units;
    foreach_set(live, [&](int i) {
      if (x[i] % 7)
        units.set(i);
    });
    auto branch = [&](Mask z, Mask restriction) {
      Mask q = forced | z;
      Mask a = live & (~restriction | z);
      if (trim(a, q))
        sevens(axis + 1, a, q);
    };
    int f = (units & forced).count();
    if (f >= 3) {
      fixed7::enumerate(x, y, units, forced, [&](Mask z) { branch(z, units); });
    } else if (units.count() >= 7 && cached(axis)) {
      Mask need = forced & units;
      for (auto &z : cache[axis].choices)
        if ((need & ~z).none() && (z & ~units).none())
          branch(z, units);
    } else if (units.count() >= 7) {
      vector<ll> x0, y0;
      vector<int> index;
      foreach_set(units, [&](int i) {
        index.push_back(i);
        x0.push_back(x[i]);
        y0.push_back(y[i]);
      });
#ifdef EXPAND_SEPTETS
      auto r = extra7::scan(x0, y0, 5000000);
#else
      auto r = extra7::scan(x0, y0, 15000);
#endif
      // On a scan budget overrun retain the branch without this filter.
      if (!r.complete) {
        heavy++;
        sevens(axis + 1, live, forced);
        return;
      }
      for (auto &a : r.sept) {
        Mask z;
        for (int i : a)
          z.set(index[i]);
        if ((forced & units & ~z).none())
          branch(z, units);
      }
    }
    if (w % 49 && h % 7 && units.count() >= 14 &&
        (forced & ~units).count() <= 4) {
      if (!four_ready) {
        opt4 = four7(x, y, w, h).yes;
        four_ready = true;
      }
      for (auto &z : opt4) {
        if ((z & ~live).any() || (forced & ~units & ~z).any())
          continue;
        branch(z, live & ~units);
      }
    }
  }
  Choices opt4;
  bool four_ready = false;
  // Branch on required groups. Each choice restricts only its own domain.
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
    if (W % 125 == 0)
      bigp.push_back(triple5(X, Y, W, H));
    if (H % 125 == 0)
      bigp.push_back(triple5(Y, X, H, W));
    if (!bigp.empty() && !bigp.back().yes.size())
      return;
    if (W % 13 == 0)
      large<13, 5>(X, Y, W, H);
    if (H % 13 == 0)
      large<13, 5>(Y, X, H, W);
    if (!bigp.empty() && bigp.back().yes.empty())
      return;
    if (W % 49 == 0)
      bigp.push_back(four7(X, Y, W, H));
    if (H % 49 == 0)
      bigp.push_back(four7(Y, X, H, W));
    if (!bigp.empty() && bigp.back().yes.empty())
      return;
    if (!reduce_tables())
      return;
    if (W % 11 == 0)
      large<11, 7>(X, Y, W, H);
    if (H % 11 == 0)
      large<11, 7>(Y, X, H, W);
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
  if (++ntested % 5000 == 0)
    stats();
  Test a;
  a.run();
}
