// Unweighted convex log-barrier sweep over blind 3-connected planar bipolar topologies.
// Compile: g++ -O3 -std=c++17 -fopenmp barrier_sweep.cpp -o barrier_sweep
// Usage:   ./barrier_sweep [--trials N] [--threads T] [--min-k A] [--max-k B] [--max-core D] [--seed S]
//
// Starts from K4 (the unique minimal 3-connected planar graph), grows embedded bipolar
// topologies via Tutte operations (face-chord and edge-split+chord), filters by greedy
// zero-forcing dimension, solves min_{x_0=0, x_1=1} -sum ln(x_v - x_u) via Cholesky
// Newton, and verifies any near-rational hits in exact 128-bit Fraction arithmetic.

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <omp.h>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using i128 = __int128_t;
using u64 = uint64_t;

static i128 abs128(i128 x) { return x < 0 ? -x : x; }
static i128 gcd128(i128 a, i128 b) {
    a = abs128(a);
    b = abs128(b);
    while (b) {
        i128 t = a % b;
        a = b;
        b = t;
    }
    return a;
}

struct Frac {
    i128 p, q;
    Frac(i128 p_ = 0, i128 q_ = 1) : p(p_), q(q_) {
        if (q < 0) {
            p = -p;
            q = -q;
        }
        i128 g = gcd128(p, q);
        if (g > 1) {
            p /= g;
            q /= g;
        }
    }
    bool bad() const {
        constexpr i128 LIM = (i128(1) << 100);
        return q == 0 || abs128(p) > LIM || q > LIM;
    }
    Frac operator+(const Frac& o) const {
        i128 g = gcd128(q, o.q);
        return Frac(p * (o.q / g) + o.p * (q / g), (q / g) * o.q);
    }
    Frac operator-(const Frac& o) const {
        i128 g = gcd128(q, o.q);
        return Frac(p * (o.q / g) - o.p * (q / g), (q / g) * o.q);
    }
    Frac inv() const { return Frac(q, p); }
    bool operator<(const Frac& o) const { return p * o.q < o.p * q; }
    bool operator==(const Frac& o) const { return p == o.p && q == o.q; }
    bool operator!=(const Frac& o) const { return !(*this == o); }
};

static std::pair<long long, long long> approx_cf(double x, long long max_den) {
    long long a0 = (long long)std::floor(x);
    long long p0 = 1, q0 = 0, p1 = a0, q1 = 1;
    double rem = x - a0;
    for (int it = 0; it < 40 && rem > 1e-13; ++it) {
        double inv = 1.0 / rem;
        long long a = (long long)std::floor(inv);
        if (a > (max_den - q0) / std::max(1LL, q1)) {
            long long k = (max_den - q0) / std::max(1LL, q1);
            if (k > 0) {
                long long pc = k * p1 + p0, qc = k * q1 + q0;
                if (std::abs(x - (double)pc / qc) < std::abs(x - (double)p1 / q1))
                    return {pc, qc};
            }
            break;
        }
        long long p2 = a * p1 + p0, q2 = a * q1 + q0;
        p0 = p1;
        q0 = q1;
        p1 = p2;
        q1 = q2;
        rem = inv - a;
    }
    return {p1, q1};
}

static bool grow_3conn(int target_k, std::mt19937_64& rng, int& out_n,
                       std::vector<std::pair<int, int>>& out_edges) {
    int n = 4;
    std::vector<std::vector<int>> faces = {{0, 3, 2}, {2, 3, 1}, {0, 2, 1}, {0, 1, 3}};
    std::vector<double> rank = {0.0, 1.0, 0.35, 0.65};
    std::set<std::pair<int, int>> edges = {{0, 2}, {0, 3}, {2, 3}, {1, 2}, {1, 3}};
    auto norm = [](int a, int b) { return a < b ? std::make_pair(a, b) : std::make_pair(b, a); };
    auto has_e = [&](int a, int b) {
        auto e = norm(a, b);
        return e == std::make_pair(0, 1) || edges.count(e) > 0;
    };
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int guard = 0;
    while ((int)edges.size() < target_k && ++guard < 250) {
        int rem = target_k - (int)edges.size();
        struct Chord {
            int fi, i, j;
        };
        std::vector<Chord> chords;
        for (int fi = 0; fi < (int)faces.size(); ++fi) {
            int L = (int)faces[fi].size();
            if (L >= 4) {
                for (int i = 0; i < L; ++i)
                    for (int j = i + 2; j < L; ++j)
                        if (!(i == 0 && j == L - 1) && !has_e(faces[fi][i], faces[fi][j]))
                            chords.push_back({fi, i, j});
            }
        }
        if (rem == 1 || (!chords.empty() && U(rng) < 0.48)) {
            if (chords.empty()) return false;
            auto c = chords[rng() % chords.size()];
            auto f = faces[c.fi];
            edges.insert(norm(f[c.i], f[c.j]));
            std::vector<int> f1(f.begin() + c.i, f.begin() + c.j + 1);
            std::vector<int> f2(f.begin() + c.j, f.end());
            f2.insert(f2.end(), f.begin(), f.begin() + c.i + 1);
            faces[c.fi] = std::move(f1);
            faces.push_back(std::move(f2));
        } else {
            int fi = rng() % faces.size();
            auto f = faces[fi];
            int L = (int)f.size();
            int i = rng() % L;
            int u = f[i], v = f[(i + 1) % L];
            if ((u == 0 && v == 1) || (u == 1 && v == 0)) continue;
            int fj = -1, jpos = -1;
            for (int k = 0; k < (int)faces.size(); ++k) {
                if (k == fi) continue;
                int L2 = (int)faces[k].size();
                for (int p2 = 0; p2 < L2; ++p2) {
                    if (faces[k][p2] == v && faces[k][(p2 + 1) % L2] == u) {
                        fj = k;
                        jpos = p2;
                        break;
                    }
                }
                if (fj >= 0) break;
            }
            if (fj < 0) return false;
            std::vector<int> zc;
            for (int idx = 0; idx < L; ++idx)
                if (idx != i && idx != (i + 1) % L) zc.push_back(idx);
            int zi = zc[rng() % zc.size()];
            int z = f[zi];
            int w = n++;
            if (n > 22) return false;
            double lo = std::min(rank[u], rank[v]), hi = std::max(rank[u], rank[v]);
            double rw = 0.5 * (lo + hi) + (U(rng) - 0.5) * 0.1 * (hi - lo);
            rank.push_back(rw);
            edges.erase(norm(u, v));
            edges.insert(norm(u, w));
            edges.insert(norm(w, v));
            edges.insert(norm(w, z));
            std::vector<int> fnew;
            for (int idx = 0; idx < L; ++idx) {
                fnew.push_back(f[idx]);
                if (idx == i) fnew.push_back(w);
            }
            int iw = i + 1;
            int iz = (zi <= i) ? zi : zi + 1;
            int a = std::min(iw, iz), b = std::max(iw, iz);
            std::vector<int> f1(fnew.begin() + a, fnew.begin() + b + 1);
            std::vector<int> f2(fnew.begin() + b, fnew.end());
            f2.insert(f2.end(), fnew.begin(), fnew.begin() + a + 1);
            faces[fi] = std::move(f1);
            faces.push_back(std::move(f2));
            auto& fother = faces[fj];
            fother.insert(fother.begin() + jpos + 1, w);
        }
    }
    if ((int)edges.size() != target_k) return false;
    out_n = n;
    out_edges.clear();
    out_edges.reserve(target_k);
    for (auto [u, v] : edges) {
        if (rank[u] < rank[v])
            out_edges.push_back({u, v});
        else
            out_edges.push_back({v, u});
    }
    return true;
}

static int forcing_dim(int n, const std::vector<std::pair<int, int>>& edges) {
    uint32_t adj[24] = {};
    for (auto [u, v] : edges) {
        adj[u] |= (1u << v);
        adj[v] |= (1u << u);
    }
    uint32_t known = 3u;
    uint32_t all = (1u << n) - 1u;
    int seeds = 0;
    while (known != all) {
        bool ch = true;
        while (ch) {
            ch = false;
            for (int u = 0; u < n; ++u)
                if (known & (1u << u)) {
                    uint32_t unk = adj[u] & ~known;
                    if (unk && !(unk & (unk - 1))) {
                        known |= unk;
                        ch = true;
                    }
                }
        }
        if (known == all) break;
        int best = -1, best_unk = 99;
        for (int v = 0; v < n; ++v)
            if (!(known & (1u << v))) {
                int c = __builtin_popcount(adj[v] & ~known);
                if (c < best_unk) {
                    best_unk = c;
                    best = v;
                }
            }
        known |= (1u << best);
        ++seeds;
    }
    return seeds;
}

static bool solve_barrier(int n, const std::vector<std::pair<int, int>>& edges, double* x) {
    int indeg[24] = {};
    for (auto [u, v] : edges) ++indeg[v];
    int order[24], head = 0, tail = 0;
    for (int i = 0; i < n; ++i)
        if (indeg[i] == 0) order[tail++] = i;
    while (head < tail) {
        int u = order[head++];
        for (auto [a, b] : edges)
            if (a == u && --indeg[b] == 0) order[tail++] = b;
    }
    if (tail != n) return false;
    int m = n - 2;
    x[0] = 0.0;
    x[1] = 1.0;
    int pos = 1;
    for (int i = 0; i < n; ++i)
        if (order[i] >= 2) x[order[i]] = double(pos++) / double(m + 1);
    for (auto [u, v] : edges)
        if (x[v] <= x[u] + 1e-12) return false;

    double g[22], H[22][22], L[22][22], y[22], dx[22];
    const int ne = (int)edges.size();
    for (int it = 0; it < 28; ++it) {
        for (int i = 0; i < m; ++i) {
            g[i] = 0.0;
            for (int j = 0; j < m; ++j) H[i][j] = 0.0;
        }
        for (int e = 0; e < ne; ++e) {
            int u = edges[e].first, v = edges[e].second;
            double d = x[v] - x[u];
            double inv = 1.0 / d;
            double c = inv * inv;
            if (u >= 2) {
                g[u - 2] += inv;
                H[u - 2][u - 2] += c;
            }
            if (v >= 2) {
                g[v - 2] -= inv;
                H[v - 2][v - 2] += c;
            }
            if (u >= 2 && v >= 2) {
                H[u - 2][v - 2] -= c;
                H[v - 2][u - 2] -= c;
            }
        }
        double maxg = 0.0;
        for (int i = 0; i < m; ++i) maxg = std::max(maxg, std::abs(g[i]));
        if (maxg < 1e-12) return true;
        for (int i = 0; i < m; ++i) {
            for (int j = 0; j <= i; ++j) {
                double s = H[i][j];
                for (int k = 0; k < j; ++k) s -= L[i][k] * L[j][k];
                if (i == j) {
                    if (s <= 1e-18) return false;
                    L[i][j] = std::sqrt(s);
                } else
                    L[i][j] = s / L[j][j];
            }
        }
        for (int i = 0; i < m; ++i) {
            double s = -g[i];
            for (int k = 0; k < i; ++k) s -= L[i][k] * y[k];
            y[i] = s / L[i][i];
        }
        for (int i = m - 1; i >= 0; --i) {
            double s = y[i];
            for (int k = i + 1; k < m; ++k) s -= L[k][i] * dx[k];
            dx[i] = s / L[i][i];
        }
        double E0 = 0.0;
        for (int e = 0; e < ne; ++e) E0 -= std::log(x[edges[e].second] - x[edges[e].first]);
        double step = 1.0;
        bool moved = false;
        while (step > 1e-12) {
            double xn[24];
            xn[0] = 0.0;
            xn[1] = 1.0;
            for (int i = 0; i < m; ++i) xn[i + 2] = x[i + 2] + step * dx[i];
            bool ok = true;
            double En = 0.0;
            for (int e = 0; e < ne; ++e) {
                double d = xn[edges[e].second] - xn[edges[e].first];
                if (d <= 1e-15) {
                    ok = false;
                    break;
                }
                En -= std::log(d);
            }
            if (ok && En <= E0 + 1e-12) {
                for (int i = 2; i < n; ++i) x[i] = xn[i];
                moved = true;
                break;
            }
            step *= 0.5;
        }
        if (!moved) break;
    }
    return true;
}

int main(int argc, char** argv) {
    long long trials_per_thread = 150000;
    int threads = 4;
    int min_k = 24, max_k = 36, max_core = 2;
    u64 seed = 0xfeedface1234ULL;

    for (int i = 1; i < argc; ++i) {
        std::string flag = argv[i];
        auto need = [&]() {
            if (i + 1 >= argc) throw std::invalid_argument("Missing value for " + flag);
            return std::string(argv[++i]);
        };
        if (flag == "--trials")
            trials_per_thread = std::stoll(need());
        else if (flag == "--threads")
            threads = std::stoi(need());
        else if (flag == "--min-k")
            min_k = std::stoi(need());
        else if (flag == "--max-k")
            max_k = std::stoi(need());
        else if (flag == "--max-core")
            max_core = std::stoi(need());
        else if (flag == "--seed")
            seed = std::stoull(need());
        else
            throw std::invalid_argument("Unknown option: " + flag);
    }
    if (min_k < 5 || min_k > max_k || max_k > 42 || threads < 1 || threads > 128)
        throw std::invalid_argument("Invalid parameters");

    const auto t0 = std::chrono::steady_clock::now();
    std::atomic<long long> grown{0}, solved{0}, rat_any{0}, perfect{0}, max_partial{0};

    #pragma omp parallel num_threads(threads)
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(seed ^ (u64(tid + 1) * 0x9e3779b97f4a7c15ULL));
        std::vector<std::pair<int, int>> edges;
        double x[24];
        for (long long t = 0; t < trials_per_thread; ++t) {
            int k = min_k + int(rng() % u64(max_k - min_k + 1));
            int n = 0;
            if (!grow_3conn(k, rng, n, edges)) continue;
            grown.fetch_add(1, std::memory_order_relaxed);
            if (forcing_dim(n, edges) > max_core) continue;
            if (!solve_barrier(n, edges, x)) continue;
            solved.fetch_add(1, std::memory_order_relaxed);

            int nrat = 0;
            bool all_rat = true;
            long long ps[24], qs[24];
            for (int i = 2; i < n; ++i) {
                auto [p, q] = approx_cf(x[i], 5000);
                if (std::abs(x[i] - (double)p / q) < 1e-11) {
                    ++nrat;
                    ps[i] = p;
                    qs[i] = q;
                } else {
                    all_rat = false;
                    if (i >= 4 && nrat == 0) break;
                }
            }
            long long prev = max_partial.load(std::memory_order_relaxed);
            while (nrat > prev && !max_partial.compare_exchange_weak(prev, nrat)) {}
            if (all_rat) {
                std::vector<Frac> qf(n);
                qf[0] = Frac(0, 1);
                qf[1] = Frac(1, 1);
                for (int i = 2; i < n; ++i) qf[i] = Frac(ps[i], qs[i]);
                std::vector<Frac> bal(n, Frac(0, 1));
                std::vector<Frac> ws;
                bool ok = true;
                for (auto [u, v] : edges) {
                    Frac d = qf[v] - qf[u];
                    if (d.p <= 0) {
                        ok = false;
                        break;
                    }
                    ws.push_back(d);
                    Frac inv = d.inv();
                    bal[u] = bal[u] + inv;
                    bal[v] = bal[v] - inv;
                    if (bal[u].bad() || bal[v].bad()) {
                        ok = false;
                        break;
                    }
                }
                for (int i = 2; ok && i < n; ++i)
                    if (bal[i].p != 0) ok = false;
                if (ok) {
                    rat_any.fetch_add(1, std::memory_order_relaxed);
                    std::sort(ws.begin(), ws.end());
                    int dist = 1;
                    for (size_t i = 1; i < ws.size(); ++i)
                        if (ws[i] != ws[i - 1]) ++dist;
                    if (dist == k) {
                        perfect.fetch_add(1, std::memory_order_relaxed);
                        #pragma omp critical
                        std::cout << "PERFECT k=" << k << " n=" << n << "\n" << std::flush;
                    }
                }
            }
        }
    }
    double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "SUMMARY seconds=" << secs << " grown=" << grown.load()
              << " solved=" << solved.load() << " max_partial_rat=" << max_partial.load()
              << " rat_any=" << rat_any.load() << " perfect=" << perfect.load() << "\n";
}
