// Cross-check utility for modular.hpp. See crosscheck.py.
#include "modular.hpp"
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using modular::Edge;
using modular::Engine;
using modular::u32;
using modular::u64;

static void require(bool good, const char *what) {
    if (!good) throw std::runtime_error(what);
}

// Direct Cartesian product of all labels, fixing the actual ordered poles.
// Compute reciprocals by a separate lookup and check the weighted equations
// at all vertices. Only used on small graphs.
static u64 brute(const std::vector<Edge> &edges, int n, int k, int p, int pole) {
    auto [a, b] = edges.at(pole);
    std::vector<int> x(n), inverse(p), residual(n);
    x[b] = 1;
    for (int d = 1; d < p; ++d)
        for (int r = 1; r < p; ++r)
            if (d * r % p == 1) inverse[d] = r;
    u64 roots = 0;
    for (;;) {
        bool ok = true;
        std::fill(residual.begin(), residual.end(), 0);
        for (int e = 0; e <= k; ++e) {
            auto [i, j] = edges[e];
            if (x[i] == x[j]) {
                ok = false;
                break;
            }
            int flow = inverse[(x[i] + p - x[j]) % p] * (e == pole ? -k : 1);
            residual[i] += flow;
            residual[j] -= flow;
        }
        if (ok) {
            for (int v : residual)
                if (v % p) ok = false;
            if (ok) ++roots;
        }
        int i = 0;
        for (; i < n; ++i) {
            if (i == a || i == b) continue;
            if (++x[i] < p) break;
            x[i] = 0;
        }
        if (i == n) return roots;
    }
}

int main(int argc, char **argv) {
    if (argc != 3) return 1;
    int k = std::stoi(argv[1]), limit = std::stoi(argv[2]);
    Engine engine(k);
    int n;
    std::string s;
    while (std::cin >> n >> s) {
        std::vector<Edge> edges;
        int i = 0;
        for (char c : s) {
            if (c == ',') ++i;
            else if (i < c - 'a') edges.emplace_back(i, c - 'a');
        }
        engine.prepare(n, edges);
        u64 roots = engine.roots, singular = engine.singular;
        u32 mask = engine.test_all(~u32(0), limit);
        std::cout << mask << ' ' << engine.roots - roots << ' '
                  << engine.singular - singular << '\n';
        if (k <= 11 && n <= 7) {
            // First usable prime for each k, tested against the direct search.
            int p = 0;
            for (int q : {2, 3, 5, 7, 11, 13})
                if (q > k-2 && k%q) {p=q;break;}
            require(p > 0, "bad prime");
            u32 all = engine.test_all(~u32(0),p), separate = 0;
            for (int m = 0; m <= k; ++m) {
                u64 count = brute(edges, n, k, p, m);
                u64 before = engine.roots;
                u32 flag = engine.test_all(u32(1) << m, p);
                u64 visited = engine.roots - before;
                // OPEN can short-circuit after the first inconclusive root.
                require(flag ? (visited && visited <= count) : visited == count,
                        "wrong modular root count");
                separate |= flag;
            }
            require(all == separate, "mark batching mismatch");
        }
    }
}
