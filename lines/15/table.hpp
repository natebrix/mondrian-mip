// Prime-group table consistency for k=15. Requires septets(), possible(),
// group, X,Y,W,H, each() and the bitmask helpers defined in line15.cpp.
#pragma once
B mates[128];
namespace tabs {
struct Option {
  B mask, pool;
};
struct Table {
  B domain = 0;
  vector<Option> options;
  void insert(B z) { options.push_back({z, ~B(0)}); }
};
vector<Table> tables;
void rare_table(int p, B allowed) {
  if (W % p && H % p)
    return;
  auto &x = W % p ? Y : X;
  auto &y = W % p ? X : Y;
  ll w = W % p ? H : W, h = W % p ? W : H;
  Table t;
  vector<int> residue[20];
  each(allowed, [&](int i) {
    if (x[i] % p)
      return;
    int q = 1;
    while ((q * h - y[i]) % p)
      q++;
    residue[q].push_back(i);
    t.domain |= bit(i);
  });
  vector<B> paths;
  for (int a : residue[1])
    for (int b : residue[1])
      if (a < b) {
        if (k - p == 2 && x[a] + x[b] == w)
          t.insert(bit(a) | bit(b));
        if (k - p == 4)
          for (int s : {1, -1})
            for (int u : {1, -1})
              for (int c : residue[(p + s) % p])
                for (int d : residue[(p + u) % p]) {
                  if (c == a || c == b || d == a || d == b || c == d)
                    continue;
                  if (x[a] + x[b] + s * x[c] + u * x[d] == w)
                    t.insert(bit(a) | bit(b) | bit(c) | bit(d));
                }
      }
  if (k - p == 4) {
    int half = (p + 1) / 2, third = 1;
    while (3 * third % p != 1)
      third++;
    int two = 2 * third % p;
    for (int a : residue[half])
      for (int b : residue[half])
        if (a < b && x[a] + x[b] == w) {
          B z = bit(a) | bit(b);
          for (B prev : paths)
            if (!(prev & z))
              t.insert(z | prev);
          paths.push_back(z);
        }
    for (int a : residue[1])
      for (int b : residue[third])
        if (x[a] + x[b] == w)
          for (int c : residue[two])
            for (int s : {1, -1})
              for (int d : residue[(p + s * two) % p])
                if (c != d && x[c] + s * x[d] == x[b])
                  t.insert(bit(a) | bit(b) | bit(c) | bit(d));
  }
  sort(t.options.begin(), t.options.end(),
       [](auto a, auto b) { return a.mask < b.mask; });
  t.options.erase(unique(t.options.begin(), t.options.end(),
                         [](auto a, auto b) { return a.mask == b.mask; }),
                  t.options.end());
  tables.push_back(move(t));
}
void low_group(const vector<ll> &x, const vector<ll> &y, int p, B allowed) {
  Table t;
  each(allowed, [&](int i) {
    if (x[i] % p)
      t.domain |= bit(i);
  });
  if (p == 7) {
    for (auto &I : septets(x, y)) {
      B z = 0;
      for (int i : I)
        z |= bit(i);
      if ((z & allowed) == z)
        t.insert(z);
    }
  } else {
    for (int b = 1; b <= (p - 1) / 2; b++) {
      vector<pair<int, ll>> V[4];
      int inv = 1;
      while (inv * b % p != 1)
        inv++;
      each(t.domain, [&](int i) {
        int r = x[i] * inv % p;
        V[min(r, p - r)].emplace_back(i, r <= p / 2 ? y[i] : -y[i]);
      });
      unordered_map<ll, int> missing;
      for (auto [i, a] : V[2])
        missing[a] = i;
      auto rec = [&](auto &&self, int start, int count, ll sum, B z) -> void {
        if (count == p) {
          if (!sum)
            t.insert(z);
          return;
        }
        if (p == 5 && count == 4 && sum % 2 == 0) {
          auto it = missing.find(-sum / 2);
          if (it != missing.end())
            t.insert(z | bit(it->second));
        }
        for (int j = start; j < (int)V[1].size(); j++)
          self(self, j + 1, count + 1, sum + V[1][j].second,
               z | bit(V[1][j].first));
      };
      rec(rec, 0, 0, 0, 0);
    }
  }
  tables.push_back(move(t));
}
B narrow(B pool, B must) {
  each(must, [&](int i) { pool &= mates[i]; });
  if (!possible(pool, must))
    return 0;
  return pool;
}
bool pair_support(Table &a, Table &b) {
  if (a.options.size() * b.options.size() > 50000)
    return true;
  vector<B> u(b.options.size(), 0);
  for (auto &s : a.options) {
    B keep = 0;
    for (int j = 0; j < (int)b.options.size(); j++) {
      auto &[z, pool] = b.options[j];
      B must = s.mask | z;
      if ((s.mask & ~pool) || (z & ~s.pool) || pc(must) > k)
        continue;
      B ok = s.pool & pool;
      if (!possible(ok, must))
        continue;
      keep |= ok;
      u[j] |= ok;
    }
    s.pool &= keep;
  }
  bool ok = false;
  for (int j = 0; j < (int)b.options.size(); j++)
    if (b.options[j].pool &= u[j])
      ok = true;
  return ok;
}
} // namespace tabs
bool tighten(B &allowed) {
  using namespace tabs;
  each(allowed, [&](int i) { mates[i] = allowed; });
  if (k != 15)
    return true;
  tables.clear();
  rare_table(13, allowed);
  rare_table(11, allowed);
  if (W % 7 == 0)
    low_group(X, Y, 7, allowed);
  if (H % 7 == 0)
    low_group(Y, X, 7, allowed);
  for (int i = 0; i < m; i++) {
    int p = S[i].p;
    if (p != 3 && p != 5)
      continue;
    for (int d : {0, 1}) {
      if ((d ? H : W) % p)
        continue;
      int j = d ? S[i].a : 0;
      bool mandatory = true;
      for (auto &q : S[i].Q)
        if (q[j] != p) {
          mandatory = false;
          break;
        }
      if (mandatory)
        low_group(d ? Y : X, d ? X : Y, p, allowed);
    }
  }
  if (W % 7 == 0 && H % 7 == 0) {
    Table t;
    each(allowed, [&](int i) {
      if (X[i] % 7 == 0 && Y[i] % 7 == 0) {
        t.domain |= bit(i);
        t.insert(bit(i));
      }
    });
    tables.push_back(move(t));
  }
  for (int r = 0; r < 4; r++) {
    for (auto &t : tables) {
      int keep = 0;
      for (auto o : t.options) {
        o.pool = narrow(allowed & o.pool & (~t.domain | o.mask), o.mask);
        if (o.pool)
          t.options[keep++] = o;
      }
      if (!keep)
        return false;
      t.options.resize(keep);
    }
    for (int i = 0; i < (int)tables.size(); i++)
      for (int j = 0; j < i; j++)
        if (!pair_support(tables[i], tables[j]))
          return false;
    bool changed = false;
    for (auto &t : tables) {
      B support[128] = {}, all = 0;
      for (auto &[z, pool] : t.options) {
        all |= pool;
        each(z, [&](int i) { support[i] |= pool; });
      }
      if ((allowed & all) != allowed)
        changed = true;
      allowed &= all;
      each(t.domain & allowed, [&](int i) {
        B gone = mates[i] & ~support[i];
        if (gone)
          changed = true;
        mates[i] &= support[i];
        each(gone, [&](int j) { mates[j] &= ~bit(i); });
      });
      if (!possible(allowed))
        return false;
    }
    each(allowed, [&](int i) {
      B old = mates[i];
      mates[i] &= allowed;
      if (!possible(mates[i], bit(i)))
        allowed &= ~bit(i);
      if (old != mates[i])
        changed = true;
    });
    if (!possible(allowed))
      return false;
    if (!changed)
      break;
  }
  return true;
}
