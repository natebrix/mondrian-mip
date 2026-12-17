#pragma once
#include <algorithm>
#include <array>
#include <vector>

// Every septet template obeys S1+2*S2+3*S3=0, with S_j the sum
// of signed complementary lengths at centered residue +/-j.  With three
// or more forced units, at most four additional labels need to be joined.
namespace fixed7 {
struct Term {
  ll value;
  int group, id;
};
inline bool check(const std::array<Term, 7> &a) {
  int c[4] = {};
  ll sum[4] = {};
  ll v[7];
  for (auto t : a) {
    if (t.group == 1)
      v[c[1]] = t.value;
    sum[t.group] += t.value;
    ++c[t.group];
  }
  if (c[1] == 7)
    return sum[1] == 0;
  if (c[1] == 6 && c[2] == 1)
    return sum[1] + 2 * sum[2] == 0;
  if (c[1] == 4 && c[2] == 1)
    return sum[1] == sum[2] && sum[1] == -sum[3];
  if ((c[1] == 4 && c[2] == 3) || (c[1] == 6 && c[3] == 1)) {
    for (int i = 1; i < c[1]; ++i)
      for (int j = i; j > 0 && v[j - 1] > v[j]; --j)
        std::swap(v[j - 1], v[j]);
    ll pair = -(sum[2] + sum[3]);
    for (int j = 0; j < c[1] / 2; ++j)
      if (v[j] + v[c[1] - 1 - j] != pair)
        return false;
    return true;
  }
  return false;
}
template <class Mask, class Emit>
inline void enumerate(const std::vector<ll> &x, const std::vector<ll> &y,
                      const Mask &units, const Mask &forced, Emit emit) {
  int fixed = (units & forced).count();
  if (fixed > 7 || units.count() < 7)
    return;
  if (fixed < 3)
    throw std::logic_error("not enough fixed labels");
  for (int scale = 1; scale <= 3; scale++) {
    int count[4] = {}, have[4] = {};
    std::array<Term, 7> chosen{};
    std::vector<Term> rest;
    int used = 0;
    ll target = 0;
    foreach_set(units, [&](int i) {
      int r = x[i] % 7 * scale % 7;
      Term t{r <= 3 ? y[i] : -y[i], std::min(r, 7 - r), i};
      ++have[t.group];
      if (forced.test(i)) {
        chosen[used++] = t;
        ++count[t.group];
        target -= t.value * t.group;
      } else
        rest.push_back(t);
    });
    bool viable = false;
    int allow[4] = {};
    constexpr int hist[][4] = {
        {0, 7, 0, 0}, {0, 6, 1, 0}, {0, 4, 1, 2}, {0, 4, 3, 0}, {0, 6, 0, 1}};
    for (auto &p : hist) {
      bool ok = true;
      for (int b = 1; b <= 3; b++)
        if (count[b] > p[b] || have[b] < p[b])
          ok = false;
      if (!ok)
        continue;
      viable = true;
      for (int b = 1; b <= 3; b++)
        allow[b] |= count[b] < p[b];
    }
    if (!viable)
      continue;
    auto hit = [&]() {
      if (check(chosen)) {
        Mask z;
        for (auto t : chosen)
          z.set(t.id);
        emit(z);
      }
    };
    if (fixed == 7) {
      if (target == 0)
        hit();
      continue;
    }
    int n = 0;
    for (auto t : rest)
      if (allow[t.group])
        rest[n++] = t;
    if (n < 7 - fixed)
      continue;
    auto val = [&](int i) { return rest[i].value * rest[i].group; };
    if (fixed == 6) {
      for (int i = 0; i < n; i++)
        if (val(i) == target) {
          chosen[6] = rest[i];
          hit();
        }
      continue;
    }
    if (fixed == 5) {
      for (int i = 0; i < n; i++)
        for (int j = 0; j < i; j++)
          if (val(i) + val(j) == target) {
            chosen[5] = rest[j];
            chosen[6] = rest[i];
            hit();
          }
      continue;
    }
    // Hash left halves on one or two terms. Requiring j < l makes the
    // halves disjoint and visits each sorted combination exactly once.
    struct Slot {
      ll key;
      int i, j, next;
    };
    size_t size = 1, maxslots = (fixed == 3) ? size_t(n) * (n - 1) / 2 : n;
    while (size < maxslots * 2)
      size *= 2;
    std::vector<int> heads(size, -1);
    std::vector<Slot> slots;
    slots.reserve(maxslots);
    auto hash = [&](ll z) {
      return ((std::uint64_t(z) * 11400714819323198485ULL) >> 24) & (size - 1);
    };
    auto add = [&](ll key, int i, int j) {
      auto h = hash(key);
      slots.push_back({key, i, j, heads[h]});
      heads[h] = int(slots.size()) - 1;
    };
    for (int l = 0; l < n - 1; l++) {
      int j = l - 1;
      if (j >= 0) {
        if (fixed == 4)
          add(val(j), j, j);
        else
          for (int i = 0; i < j; i++)
            add(val(i) + val(j), i, j);
      }
      for (int r = l + 1; r < n; r++) {
        ll key = target - val(l) - val(r);
        for (int v = heads[hash(key)]; v >= 0; v = slots[v].next) {
          auto &s = slots[v];
          if (s.key != key)
            continue;
          if (fixed == 3)
            chosen[3] = rest[s.i];
          chosen[4] = rest[s.j];
          chosen[5] = rest[l];
          chosen[6] = rest[r];
          hit();
        }
      }
    }
  }
}
} // namespace fixed7
