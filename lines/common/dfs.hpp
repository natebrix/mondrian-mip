struct side {
  B covered = 0;
  vector<B> lines;
};
// Branch on one still-uncovered tile and enumerate its possible
// transverse lines. A genuine layout always provides such a line.
bool dfs(side &r, side &c, B allowed) {
  B must = r.covered | c.covered;
  if ((must & allowed) != must || pc(must) > k || !possible(allowed, must))
    return false;
  if (r.covered == c.covered) {
    if (pc(must) == k) {
      cerr << "closed " << W << " " << H << " ";
      each(must, [&](int i) { cerr << X[i] << ","; });
      cerr << "\n";
      return true;
    }
    for (B l : rows) {
      if (!(l & ~must) || (l & allowed) != l)
        continue;
      bool ok = true;
      for (B a : c.lines)
        if (pc(a & l) != 1) {
          ok = false;
          break;
        }
      if (!ok)
        continue;
      side nxt = r;
      nxt.covered |= l;
      nxt.lines.push_back(l);
      if (dfs(nxt, c, allowed))
        return true;
    }
    return false;
  }
  bool row = pc(c.covered & ~r.covered) > 0;
  side &u = row ? r : c, &v = row ? c : r;
  auto bucket = row ? R : C;
  int best = INT_MAX;
  vector<B> trylines;
  for (B need = v.covered & ~u.covered; need; need &= need - 1) {
    int i = low(need);
    vector<B> options;
    for (B l : bucket[i]) {
      if ((l & allowed) != l || pc(l | must) > k)
        continue;
      bool ok = true;
      for (B a : v.lines)
        if (pc(a & l) != 1) {
          ok = false;
          break;
        }
      if (!ok)
        continue;
      options.push_back(l);
      if ((int)options.size() >= best)
        break;
    }
    if (options.empty())
      return false;
    if ((int)options.size() < best) {
      best = options.size();
      trylines.swap(options);
    }
  }
  for (B l : trylines) {
    B save = u.covered;
    u.covered |= l;
    u.lines.push_back(l);
    if (dfs(r, c, allowed))
      return true;
    u.lines.pop_back();
    u.covered = save;
  }
  return false;
}
bool dump = false;
void emit() {
  if (!dump)
    return;
  cout << "{\"k\":" << k << ",\"W\":" << W << ",\"H\":" << H << ",\"widths\":[";
  for (int i = 0; i < n; i++)
    cout << (i ? "," : "") << X[i];
  for (auto L : {&rows, &cols}) {
    cout << "],\"" << (L == &rows ? "rows" : "cols") << "\":[";
    bool first = true;
    for (B b : *L) {
      cout << (first ? "" : ",") << "[";
      first = false;
      bool start = true;
      each(b, [&](int i) {
        cout << (start ? "" : ",") << i;
        start = false;
      });
      cout << "]";
    }
  }
  cout << "],\"profiles\":{";
  for (int l = 0; l < m; l++) {
    auto &s = S[l];
    cout << (l ? "," : "") << "\"" << s.p << "\":[";
    bool first = true;
    for (auto &q : s.Q) {
      cout << (first ? "" : ",") << "[";
      first = false;
      for (int t = 0; t <= s.a; t++)
        cout << (t ? "," : "") << q[t];
      cout << "]";
    }
    cout << "]";
  }
  cout << "}}\n";
}

bool full_check(B avail) {
  if (cols.size() < rows.size())
    swap(rows, cols);
  indexlines(rows, R);
  indexlines(cols, C);
  bool ok = false;
  for (int i = 0; !ok && i < (int)rows.size(); i++) {
    for (int j = 0; !ok && j < i; j++) {
      B a = rows[i], b = rows[j], u = avail;
      if ((a & b) || pc(a | b) > k || !possible(u, a | b))
        continue;
      B cover = 0;
      for (B c : cols) {
        if ((c & u) != c || pc(c & a) != 1 || pc(c & b) != 1 ||
            pc(a | b | c) > k)
          continue;
        B s = u;
        if (!possible(s, a | b | c))
          continue;
        cover |= c;
      }
      if (((a | b) & cover) != (a | b) || pc(cover) < k ||
          !possible(cover, a | b))
        continue;
      side r{a | b, {a, b}};
      for (int uidx = 0; !ok && uidx < (int)cols.size(); uidx++) {
        B c = cols[uidx];
        if (pc(c & a) != 1 || pc(c & b) != 1 || (c & cover) != c)
          continue;
        for (int v = 0; !ok && v < uidx; v++) {
          B d = cols[v];
          if ((c & d) || pc(d & a) != 1 || pc(d & b) != 1 || (d & cover) != d)
            continue;
          side s{c | d, {c, d}};
          ok = dfs(r, s, cover);
        }
      }
    }
  }
  return ok;
}
