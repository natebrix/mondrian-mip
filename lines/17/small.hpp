// Methods of Test. All cuts use necessary local conditions.
// Check signed sums on small completed unit groups.
bool signed_group(int p, int d, const int *ids, int count) {
  const auto &x = d ? Y : X;
  const auto &y = d ? X : Y;
  ll s[20] = {};
  if (p == 2) {
    if (count <= 0 || count > 8)
      return true;
    ll total = 0;
    for (int j = 0; j < count; j++) {
      s[j] = y[ids[j]];
      total += s[j];
    }
    if (total % 2)
      return false;
    // Opposite signs on the two parities, up to an overall sign.
    ll vals[256] = {};
    for (unsigned m = 1; m < (1u << (count - 1)); m++) {
      vals[m] = vals[m & (m - 1)] + s[__builtin_ctz(m)];
      if (2 * vals[m] == total)
        return true;
    }
    return false;
  }
  if (p == 3 && (count == 3 || count == 6)) {
    ll total = 0;
    for (int i = 0; i < count; i++) {
      s[i] = x[ids[i]] % 3 == 1 ? y[ids[i]] : -y[ids[i]];
      total += s[i];
    }
    if (total == 0)
      return true;
    if (count == 3 || total % 3)
      return false;
    sort(s, s + count);
    return s[0] + s[5] == total / 3 && s[1] + s[4] == total / 3 &&
           s[2] + s[3] == total / 3;
  }
  if (p == 5 && count == 5) {
    for (int inv : {1, 2}) {
      ll total = 0;
      int twos = 0;
      for (int i = 0; i < count; i++) {
        int r = x[ids[i]] % 5 * inv % 5;
        if (r >= 3)
          r -= 5;
        total += r * y[ids[i]];
        twos += abs(r) == 2;
      }
      if (twos <= 1 && total == 0)
        return true;
    }
    return false;
  }
  return true;
}
bool small(Mask &live, Mask &forced) {
  for (int round = 0; round < 3; round++) {
    Mask old = live, prior = forced;
    if (!trim(live, forced))
      return false;
    for (int l : active) {
      auto &s = S[l];
      int need[25], have[25], minq[25], maxq[25] = {};
      for (int t = 0; t <= s.a; t++) {
        need[t] = (forced & bin[l][t]).count();
        have[t] = (live & bin[l][t]).count();
        minq[t] = k + 1;
        maxq[t] = -1;
      }
      for (auto &q : profiles[l]) {
        bool ok = true;
        for (int t = 0; t <= s.a; t++)
          if (q[t] < need[t] || q[t] > have[t]) {
            ok = false;
            break;
          }
        if (ok)
          for (int t = 0; t <= s.a; t++) {
            minq[t] = min(minq[t], q[t]);
            maxq[t] = max(maxq[t], q[t]);
          }
      }
      if (maxq[0] < 0)
        return false;
      for (int t = 0; t <= s.a; t++)
        if (minq[t] == have[t])
          forced |= live & bin[l][t];
      if (s.p > 5)
        continue;
      for (int d : {0, 1}) {
        if ((d ? H : W) % s.p)
          continue;
        int t = d ? s.a : 0;
        if (minq[t] != maxq[t])
          continue;
        int nreq = minq[t];
        if ((s.p == 5 && nreq != 5) || (s.p == 3 && nreq > 6) ||
            (s.p == 2 && nreq > 8))
          continue;
        Mask group = bin[l][t] & live;
        int m = 0, ids[20] = {};
        foreach_set(group & forced, [&](int i) {
          if (m < 20)
            ids[m] = i;
          m++;
        });
        if (m > nreq)
          return false;
        if (m == nreq) {
          if (!signed_group(s.p, d, ids, m))
            return false;
          live &= ~group | forced;
          continue;
        }
        Mask optional = group & ~forced;
        if (nreq > m + 2 || (nreq == m + 2 && optional.count() > 20))
          continue;
        Mask keep;
        foreach_set(optional, [&](int i) {
          ids[m] = i;
          if (nreq == m + 1) {
            if (signed_group(s.p, d, ids, nreq))
              keep.set(i);
          } else
            for (int j = optional._Find_next(i); j < cap;
                 j = optional._Find_next(j)) {
              ids[m + 1] = j;
              if (signed_group(s.p, d, ids, nreq))
                keep.set(i).set(j);
            }
        });
        if (keep.none())
          return false;
        live &= ~optional | keep;
      }
    }
    // Every forced tile whose q-adic width is uniquely maximal among
    // candidate p-unit widths must be absent, by reciprocal balance.
    for (int l : active)
      for (int d : {0, 1}) {
        const auto &s = S[l];
        if ((d ? H : W) % s.p)
          continue;
        Mask group = live & bin[l][d ? s.a : 0];
        if ((group & forced).none())
          continue;
        for (int j : active)
          if (j != l) {
            int top = -1;
            for (int z = S[j].a; z >= 0; z--) {
              int e = d ? S[j].a - z : z;
              if ((group & forced & bin[j][e]).any()) {
                top = z;
                break;
              }
            }
            if (top < 0)
              throw logic_error("missing exponent");
            int above = 0;
            for (int z = S[j].a; z >= top; z--) {
              int e = d ? S[j].a - z : z;
              if ((group & bin[j][e]).count() >= 2) {
                above = 1;
                break;
              }
            }
            if (!above)
              return false;
          }
      }
    if (old == live && prior == forced)
      return true;
  }
  return trim(live, forced);
}
