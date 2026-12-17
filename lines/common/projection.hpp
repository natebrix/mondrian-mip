// Exact consequences of line thickness and the first change after an edge.
// Include after possible(), each(), and indexlines().
#pragma once

namespace projection {
struct Edge {
  B outer, inner;
};

// Fix a pivot line. Any transverse line must meet it in exactly one tile i.
// These classes have total thickness lengths[i]. If edge lines are supplied,
// they too must be crossed exactly once. The pool only shrinks.
bool consistent(B pivot, B &pool, vector<B> *cross, const vector<ll> &lengths,
                Edge near = {0, 0}, Edge far = {0, 0}) {
  B must = pivot | near.outer | near.inner | far.outer | far.inner;
  if (!possible(pool, must))
    return false;
  B oldpool, oldmust;
  do {
    oldpool = pool;
    oldmust = must;
    B next = 0;
    ll upper[8 * sizeof(B)] = {}, lower[8 * sizeof(B)] = {};
    for (B z = pivot; z; z &= z - 1) {
      int i = low(z);
      B some = 0, all = pool;
      for (B c : cross[i]) {
        if ((c & pivot) != bit(i) || (c & pool) != c || pc(c | must) > k)
          continue;
        if (near.outer) {
          // The pivot is the first interior line of near.
          if (pc(c & near.outer) != 1)
            continue;
          if (far.outer && (pc(c & far.outer) != 1 || pc(c & far.inner) != 1))
            continue;
          B copy = pool;
          if (!possible(copy, c | must))
            continue;
        }
        some |= c;
        all &= c;
      }
      if (!some)
        return false;
      next |= some;
      must |= all;
      each(some, [&](int j) { upper[j] += lengths[i]; });
      each(all, [&](int j) { lower[j] += lengths[i]; });
    }
    pool &= next;
    each(pool, [&](int j) {
      if (lengths[j] > upper[j] || lengths[j] < lower[j])
        pool &= ~bit(j);
    });
    if (!possible(pool, must))
      return false;
  } while (oldpool != pool || oldmust != must);
  return true;
}

B filter_lines(vector<B> &lines, B allowed, vector<B> *cross,
               const vector<ll> &lengths) {
  B any = 0;
  size_t out = 0;
  for (B pivot : lines) {
    B pool = allowed;
    if (consistent(pivot, pool, cross, lengths)) {
      lines[out++] = pivot;
      any |= pivot;
    }
  }
  lines.resize(out);
  return any;
}

// The first disappearing tile is the widest on the outer row. Any shared
// label must have the same position when measured from the opposite edges.
bool fits(Edge near, Edge far, const vector<ll> &depth, ll limit) {
  if (near.outer & far.outer)
    return false;
  ll u = depth[low(near.outer & ~near.inner)];
  ll v = depth[low(far.outer & ~far.inner)];
  bool ok = true;
  each((near.outer | near.inner) & (far.outer | far.inner), [&](int z) {
    ll from_near = (near.outer & bit(z)) ? 0 : u;
    ll from_far = (far.outer & bit(z)) ? 0 : v;
    if (from_near + depth[z] + from_far != limit)
      ok = false;
  });
  return ok;
}

bool opposite_pair(const vector<B> &lines, B allowed, vector<B> *self,
                   vector<B> *cross, const vector<ll> &lengths,
                   const vector<ll> &depth, ll limit) {
  struct Candidate {
    Edge edge;
    B pool;
  };
  vector<Candidate> found;
  for (B outer : lines) {
    if (pc(outer) < 2 || (outer & allowed) != outer)
      continue;
    int i = low(outer);
    each(outer, [&](int j) {
      if (lengths[j] > lengths[i])
        i = j;
    });
    B rest = outer ^ bit(i);
    // Every remaining label is still present. Pick the shortest index.
    int rare = low(rest);
    each(rest, [&](int j) {
      if (self[j].size() < self[rare].size())
        rare = j;
    });
    for (B inner : self[rare]) {
      if ((inner & outer) != rest || pc(inner) <= pc(outer))
        continue;
      Edge near{outer, inner};
      B pool = allowed;
      if (!consistent(inner, pool, cross, lengths, near))
        continue;
      for (const auto &candidate : found) {
        Edge far = candidate.edge;
        if (((outer | inner) & ~candidate.pool) ||
            ((far.outer | far.inner) & ~pool))
          continue;
        if (!fits(near, far, depth, limit))
          continue;
        B common = pool & candidate.pool;
        if (consistent(inner, common, cross, lengths, near, far))
          return true;
      }
      found.push_back({near, pool});
    }
  }
  return false;
}
} // namespace projection

// Inputs contain the row and column label sets and all available labels.
bool weighted(B &allowed) {
  size_t prev;
  do {
    prev = rows.size() + cols.size();
    indexlines(cols, C);
    allowed &= projection::filter_lines(rows, allowed, C, X);
    if (!possible(allowed))
      return false;
    indexlines(rows, R);
    allowed &= projection::filter_lines(cols, allowed, R, Y);
    if (!possible(allowed))
      return false;
  } while (prev != rows.size() + cols.size());
  return true;
}

bool edge_check(B allowed) {
  indexlines(rows, R);
  indexlines(cols, C);
  auto horizontal = [&] {
    return projection::opposite_pair(rows, allowed, R, C, X, Y, H);
  };
  auto vertical = [&] {
    return projection::opposite_pair(cols, allowed, C, R, Y, X, W);
  };
  if (rows.size() <= cols.size())
    return horizontal() && vertical();
  return vertical() && horizontal();
}

bool projections(B &allowed) {
  return weighted(allowed) && edge_check(allowed);
}
