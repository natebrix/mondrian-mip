#pragma once
// Number of network nodes expanded, counting different paths separately.
long long states = 0;
// A line pattern moves from one boundary towards the other. Every tile
// remains present for its entire depth and can start only once. Ignore
// the horizontal order of the active tiles. This can only add possibilities.
struct Sweep {
  const vector<ll> &depth;
  ll length;
  vector<B> *through;
  ll end[128] = {};

  bool visit(B current, B used, B allowed, ll time) {
    ++states;
    if (!possible(allowed, used))
      return false;
    ll next = length;
    each(current, [&](int j) { next = min(next, end[j]); });
    if (next == length)
      return pc(used) == k;
    if (pc(used) == k || time >= next)
      return false;
    B carry = current;
    each(current, [&](int j) {
      if (end[j] == next)
        carry ^= bit(j);
    });
    // A full interior cut splits a genuine tiling into two smaller ones.
    // With no spanning tile each nonempty part has at least two tiles.
    if (!carry)
      return false;
    int pivot = low(carry);
    each(carry, [&](int j) {
      if (through[j].size() < through[pivot].size())
        pivot = j;
    });
    B rest = allowed & ~used;
    each(rest, [&](int j) {
      if (depth[j] > length - next)
        rest &= ~bit(j);
    });
    B all = rest | used;
    if (pc(all) < k || (forced & ~all))
      return false;
    for (B line : through[pivot]) {
      if ((line & ~rest) != carry)
        continue;
      B add = line & ~carry;
      if (!add || pc(used | add | forced) > k)
        continue;

      // No restoration is needed. A descendant can assign deadlines
      // only to labels outside its ancestor's used set.
      each(add, [&](int j) { end[j] = next + depth[j]; });
      if (visit(line, used | add, all, next))
        return true;
    }
    return false;
  }
  bool run(vector<B> &ls, B pool) {
    indexlines(ls, through);
    for (B line : ls) {
      if (line & ~pool)
        continue;
      each(line, [&](int j) { end[j] = depth[j]; });
      if (visit(line, line, pool, 0))
        return true;
    }
    return false;
  }
};
