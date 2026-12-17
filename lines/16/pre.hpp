#include "rare_five.hpp"
#include "seven16.hpp"
#include <bitset>
constexpr int cap = 512;
using Mask = bitset<cap>;
using Choices = vector<Mask>;
template <class T> void foreach_set(const Mask &v, T func) {
  for (int i = v._Find_first(); i < cap; i = v._Find_next(i))
    func(i);
}
long long ntested, visited, consistent, ot, overflow, heavy, early;
int modulo = 1, shard = 0;
long long boards = 0;
int big = 0;
void stats() {
  cerr << "k " << k << " b " << boards << " tested " << ntested << " early "
       << early << " huge " << heavy << " visits " << visited << " to7 " << ot
       << " ok " << consistent << " over " << overflow << " big " << big
       << " time " << double(clock()) / CLOCKS_PER_SEC << endl;
}
struct Row {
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
    if (n >= cap)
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
  // A bin with no remaining slack admits only mandatory labels.
  bool trim(Mask &live, const Mask &forced) {
    if ((forced & ~live).any() || forced.count() > 16)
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
    return live.count() >= 16;
  }
  void get13(const vector<ll> &x, const vector<ll> &y, ll w, ll h) {
    Row t{{}, {}};
    vector<int> a, c;
    for (int i = 0; i < n; i++)
      if (x[i] % 13 == 0) {
        t.domain[i] = 1;
        if ((y[i] - h) % 13 == 0)
          a.push_back(i);
        if ((y[i] + h) % 13 == 0)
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
    bigp.push_back(move(t));
  }
  void get11(const vector<ll> &x, const vector<ll> &y, ll w, ll h) {
    Row t{{}, {}};
    for (int i = 0; i < n; i++)
      if (x[i] % 11 == 0)
        t.domain[i] = 1;
    rare_five(x, y, w, h, [&](array<int, 5> I) {
      Mask o;
      for (int i : I)
        o.set(i);
      t.yes.push_back(o);
    });
    bigp.push_back(move(t));
  }
  void pair7(const vector<ll> &x, const vector<ll> &y, ll w, ll h) {
    Row t{{}, {}};
    int unit = (w % 49) ? 7 : 49;
    for (int i = 0; i < n; i++)
      if (x[i] % unit == 0) {
        t.domain[i] = 1;
        if ((y[i] - h) % 7)
          continue;
        for (int j = 0; j < i; j++)
          if (x[j] + x[i] == w && (y[j] - h) % 7 == 0)
            t.yes.push_back(Mask().set(i).set(j));
      }
    bigp.push_back(move(t));
  }
  // Fix a seven-unit group or the alternative pair on this axis.
  // A skipped cut keeps the whole domain and forces no extra label.
  void sevens(int axis, Mask live, Mask forced) {
    if (axis == 2) {
      while (true) {
        auto was = live;
        if (!trim(live, forced))
          return;
        if (live == was)
          break;
      }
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
    auto r = extra7::scan(x, y, w, h, 15000);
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
    if (w % 49 && h % 7)
      for (auto &a : r.pairs) {
        Mask z;
        for (int i : a)
          z.set(index[i]);
        branch(z, live & ~units);
      }
  }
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
    if (W % 11 == 0)
      get11(X, Y, W, H);
    if (H % 11 == 0)
      get11(Y, X, H, W);
    if (W % 49 == 0)
      pair7(X, Y, W, H);
    if (H % 49 == 0)
      pair7(Y, X, H, W);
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

  Test a;
  a.run();
}
