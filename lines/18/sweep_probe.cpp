// Exercise the actual transition routine independently of profile generation.
#define main solver_entry_for_test
#include "../common/solver.cpp"
#undef main

int main() {
  ll length;
  int nlines, nforced;
  // Deliberately disable the prime-profile filters in this isolated unit test.
  m = 0;
  while (cin >> n >> k >> length >> nforced >> nlines) {
    if (n < 2 || n > 127 || k < 2 || k > n || length <= 1)
      throw runtime_error("bad dimensions");
    vector<ll> depth(n);
    for (ll &d : depth)
      if (!(cin >> d) || d <= 0 || d >= length)
        throw runtime_error("bad depth");
    forced = 0;
    while (nforced--) {
      int j;
      if (!(cin >> j) || j < 0 || j >= n)
        throw runtime_error("bad required label");
      forced |= bit(j);
    }
    vector<B> input;
    while (nlines--) {
      int count;
      if (!(cin >> count) || count < 2 || count > k)
        throw runtime_error("bad pattern size");
      B mask = 0;
      while (count--) {
        int j;
        if (!(cin >> j) || j < 0 || j >= n)
          throw runtime_error("bad pattern label");
        mask |= bit(j);
      }
      input.push_back(mask);
    }
    Sweep sweep{depth, length, R};
    cout << sweep.run(input, bit(n) - 1) << "\n";
  }
  return cin.eof() ? 0 : 1;
}
