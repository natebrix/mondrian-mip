// Weighted convex log-barrier macro-topology harvester (C++17 + OpenMP).
// Compile: g++ -O3 -std=c++17 -fopenmp harvest_macro.cpp -o harvest_macro
// Usage:
//   ./harvest_macro --mode small   [--threads T] [--min-k A] [--max-k B]
//   ./harvest_macro --mode general [--threads T] [--trials N] [--min-k A] [--max-k B] [--seed S]
//
// Solves min_{x_0=0, x_1=1} -sum c_e ln(x_v - x_u) for integer room weights c_e >= 1 on
// 3-connected planar embedded bipolar topologies:
//   - small:   universal minimal topologies K4 (M=5), W4 (M=7), triangular prism (M=8)
//   - general: blind Tutte-grown topologies with M in [10, 18] and forcing_dim <= 2
// Emits exact rational macro-floorplans (verified in 128-bit Fraction arithmetic, with
// pairwise distinct unit-room widths) as JSON lines suitable for solve_hole_mip.py.

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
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
    Frac operator/(const Frac& o) const {
        i128 g1 = gcd128(p, o.p), g2 = gcd128(q, o.q);
        return Frac((p / g1) * (o.q / g2), (q / g2) * (o.p / g1));
    }
    bool operator<(const Frac& o) const { return p * o.q < o.p * q; }
    bool operator==(const Frac& o) const { return p == o.p && q == o.q; }
    bool operator!=(const Frac& o) const { return !(*this == o); }
};

static std::string to_str(const Frac& f) {
    auto s128 = [](i128 v) {
        if (v == 0) return std::string("0");
        bool neg = v < 0;
        if (neg) v = -v;
        std::string s;
        while (v > 0) {
            s.push_back('0' + int(v % 10));
            v /= 10;
        }
        if (neg) s.push_back('-');
        std::reverse(s.begin(), s.end());
        return s;
    };
    return s128(f.p) + "/" + s128(f.q);
}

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

struct Topo {
    std::string name;
    int n;
    std::vector<std::pair<int, int>> edges;
    std::vector<std::vector<int>> faces;
    std::vector<std::vector<int>> room_adj;
};

static void build_room_adj(Topo& tp) {
    int M = (int)tp.edges.size();
    std::map<std::pair<int, int>, int> lface;
    for (int fi = 0; fi < (int)tp.faces.size(); ++fi) {
        int L = (int)tp.faces[fi].size();
        for (int i = 0; i < L; ++i)
            lface[{tp.faces[fi][i], tp.faces[fi][(i + 1) % L]}] = fi;
    }
    tp.room_adj.assign(M, {});
    for (int i = 0; i < M; ++i) {
        auto [u1, v1] = tp.edges[i];
        int f1a = lface[{u1, v1}], f1b = lface[{v1, u1}];
        for (int j = i + 1; j < M; ++j) {
            auto [u2, v2] = tp.edges[j];
            int f2a = lface[{u2, v2}], f2b = lface[{v2, u2}];
            bool share_v = (u1 == u2 || u1 == v2 || v1 == u2 || v1 == v2);
            bool share_f = (f1a == f2a || f1a == f2b || f1b == f2a || f1b == f2b);
            if (share_v || share_f) {
                tp.room_adj[i].push_back(j);
                tp.room_adj[j].push_back(i);
            }
        }
    }
}

static bool grow_topo(int target_m, std::mt19937_64& rng, Topo& out) {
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
    while ((int)edges.size() < target_m && ++guard < 200) {
        int rem = target_m - (int)edges.size();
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
        if (rem == 1 || (!chords.empty() && U(rng) < 0.45)) {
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
    if ((int)edges.size() != target_m || n > 16) return false;
    out.name = "tutte_M" + std::to_string(target_m);
    out.n = n;
    out.faces = std::move(faces);
    out.edges.clear();
    for (auto [u, v] : edges) {
        if (rank[u] < rank[v])
            out.edges.push_back({u, v});
        else
            out.edges.push_back({v, u});
    }
    build_room_adj(out);
    return true;
}

static int forcing_dim(int n, const std::vector<std::pair<int, int>>& edges) {
    uint32_t adj[20] = {};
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

static bool solve_barrier(int n, const std::vector<std::pair<int, int>>& edges, const int* w,
                          double* x) {
    int indeg[20] = {};
    for (auto [u, v] : edges) ++indeg[v];
    int order[20], head = 0, tail = 0;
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

    double g[18], H[18][18], L[18][18], y[18], dx[18];
    const int ne = (int)edges.size();
    for (int it = 0; it < 28; ++it) {
        for (int i = 0; i < m; ++i) {
            g[i] = 0.0;
            for (int j = 0; j < m; ++j) H[i][j] = 0.0;
        }
        for (int e = 0; e < ne; ++e) {
            int u = edges[e].first, v = edges[e].second;
            double d = x[v] - x[u];
            double inv = w[e] / d;
            double c = inv / d;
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
        for (int e = 0; e < ne; ++e) E0 -= w[e] * std::log(x[edges[e].second] - x[edges[e].first]);
        double step = 1.0;
        bool moved = false;
        while (step > 1e-12) {
            double xn[20];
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
                En -= w[e] * std::log(d);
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

static bool exact_check(int n, const std::vector<std::pair<int, int>>& edges, const int* w,
                        const double* x, std::vector<Frac>& qf, long long max_den = 25000) {
    qf.resize(n);
    qf[0] = Frac(0, 1);
    qf[1] = Frac(1, 1);
    for (int i = 2; i < n; ++i) {
        auto [p, q] = approx_cf(x[i], max_den);
        if (std::abs(x[i] - (double)p / q) > 1e-11) return false;
        qf[i] = Frac(p, q);
    }
    std::vector<Frac> bal(n, Frac(0, 1));
    for (size_t e = 0; e < edges.size(); ++e) {
        int u = edges[e].first, v = edges[e].second;
        Frac d = qf[v] - qf[u];
        if (d.p <= 0) return false;
        Frac cur = Frac(w[e], 1) / d;
        bal[u] = bal[u] + cur;
        bal[v] = bal[v] - cur;
        if (bal[u].bad() || bal[v].bad()) return false;
    }
    for (int i = 2; i < n; ++i)
        if (bal[i].p != 0) return false;
    std::vector<Frac> uw;
    for (size_t e = 0; e < edges.size(); ++e)
        if (w[e] == 1) uw.push_back(qf[edges[e].second] - qf[edges[e].first]);
    std::sort(uw.begin(), uw.end());
    for (size_t i = 1; i < uw.size(); ++i)
        if (uw[i] == uw[i - 1]) return false;
    return true;
}

static void emit_json(const Topo& tp, int k, int r, const int* w, const std::vector<Frac>& qf) {
    int M = (int)tp.edges.size();
    std::cout << "{\"name\":\"" << tp.name << "\",\"M\":" << M << ",\"n\":" << tp.n
              << ",\"k\":" << k << ",\"r\":" << r << ",\"edges\":[";
    for (int e = 0; e < M; ++e)
        std::cout << (e ? "," : "") << "[" << tp.edges[e].first << "," << tp.edges[e].second << "]";
    std::cout << "],\"faces\":[";
    for (size_t fi = 0; fi < tp.faces.size(); ++fi) {
        std::cout << (fi ? ",[" : "[");
        for (size_t j = 0; j < tp.faces[fi].size(); ++j)
            std::cout << (j ? "," : "") << tp.faces[fi][j];
        std::cout << "]";
    }
    std::cout << "],\"w\":[";
    for (int e = 0; e < M; ++e) std::cout << (e ? "," : "") << w[e];
    std::cout << "],\"x\":[";
    for (int i = 0; i < tp.n; ++i) std::cout << (i ? ",\"" : "\"") << to_str(qf[i]) << "\"";
    std::cout << "]}\n" << std::flush;
}

int main(int argc, char** argv) {
    std::string mode = "small";
    int threads = 4;
    int trials_per_thread = 3500;
    int min_k = 20, max_k = 34;
    u64 seed = 0x77cc9911223344ULL;

    for (int i = 1; i < argc; ++i) {
        std::string flag = argv[i];
        auto need = [&]() {
            if (i + 1 >= argc) throw std::invalid_argument("Missing value for " + flag);
            return std::string(argv[++i]);
        };
        if (flag == "--mode")
            mode = need();
        else if (flag == "--threads")
            threads = std::stoi(need());
        else if (flag == "--trials")
            trials_per_thread = std::stoi(need());
        else if (flag == "--min-k")
            min_k = std::stoi(need());
        else if (flag == "--max-k")
            max_k = std::stoi(need());
        else if (flag == "--seed")
            seed = std::stoull(need());
        else
            throw std::invalid_argument("Unknown option: " + flag);
    }
    if (mode != "small" && mode != "general")
        throw std::invalid_argument("Expected --mode small or --mode general");

    const auto t0 = std::chrono::steady_clock::now();
    std::atomic<long long> total_topos{0}, total_evals{0}, total_hits{0};

    if (mode == "small") {
        std::vector<Topo> topos = {
            {"K4",
             4,
             {{0, 2}, {0, 3}, {3, 1}, {2, 1}, {2, 3}},
             {{0, 3, 2}, {2, 3, 1}, {0, 2, 1}, {0, 1, 3}},
             {}},
            {"W4_rim",
             5,
             {{0, 2}, {0, 3}, {3, 2}, {3, 4}, {2, 4}, {2, 1}, {4, 1}},
             {{0, 1, 4, 3}, {0, 3, 2}, {3, 4, 2}, {4, 1, 2}, {1, 0, 2}},
             {}},
            {"W4_spoke",
             5,
             {{0, 2}, {0, 3}, {0, 4}, {2, 3}, {3, 4}, {2, 1}, {4, 1}},
             {{1, 4, 3, 2}, {0, 1, 2}, {0, 2, 3}, {0, 3, 4}, {0, 4, 1}},
             {}},
            {"Prism_tri",
             6,
             {{0, 2}, {0, 3}, {2, 5}, {2, 1}, {3, 5}, {3, 4}, {5, 4}, {4, 1}},
             {{0, 1, 2}, {3, 5, 4}, {0, 3, 4, 1}, {1, 4, 5, 2}, {2, 5, 3, 0}},
             {}},
            {"Prism_side",
             6,
             {{0, 2}, {0, 3}, {2, 3}, {2, 4}, {3, 5}, {4, 5}, {4, 1}, {5, 1}},
             {{0, 2, 3}, {1, 5, 4}, {0, 1, 4, 2}, {2, 4, 5, 3}, {3, 5, 1, 0}},
             {}},
        };
        for (auto& tp : topos) {
            build_room_adj(tp);
            total_topos.fetch_add(1, std::memory_order_relaxed);
            int M = (int)tp.edges.size();
            std::vector<std::array<int, 3>> clusters;
            for (int a = 0; a < M; ++a)
                for (int b : tp.room_adj[a]) {
                    if (b <= a) continue;
                    clusters.push_back({a, b, -1});
                    if (M >= 7) {
                        for (int c : tp.room_adj[b])
                            if (c > b && c != a) clusters.push_back({a, b, c});
                    }
                }
            std::sort(clusters.begin(), clusters.end());
            clusters.erase(std::unique(clusters.begin(), clusters.end()), clusters.end());

            #pragma omp parallel for schedule(dynamic) num_threads(threads)
            for (int ci_idx = 0; ci_idx < (int)clusters.size(); ++ci_idx) {
                auto cl = clusters[ci_idx];
                int w[16];
                for (int e = 0; e < M; ++e) w[e] = 1;
                double x[16];
                std::vector<Frac> qf;
                if (cl[2] < 0) {
                    int lim = (M == 5) ? 20 : 14;
                    for (int ca = 2; ca <= lim; ++ca)
                        for (int cb = 2; cb <= lim; ++cb) {
                            int r = ca + cb;
                            int k = M - 2 + r;
                            if (k < min_k || k > max_k) continue;
                            w[cl[0]] = ca;
                            w[cl[1]] = cb;
                            total_evals.fetch_add(1, std::memory_order_relaxed);
                            if (!solve_barrier(tp.n, tp.edges, w, x)) continue;
                            if (exact_check(tp.n, tp.edges, w, x, qf, 25000)) {
                                total_hits.fetch_add(1, std::memory_order_relaxed);
                                #pragma omp critical
                                emit_json(tp, k, r, w, qf);
                            }
                        }
                } else {
                    for (int ca = 2; ca <= 9; ++ca)
                        for (int cb = 2; cb <= 9; ++cb)
                            for (int cc = 2; cc <= 9; ++cc) {
                                int r = ca + cb + cc;
                                int k = M - 3 + r;
                                if (k < min_k || k > max_k) continue;
                                w[cl[0]] = ca;
                                w[cl[1]] = cb;
                                w[cl[2]] = cc;
                                total_evals.fetch_add(1, std::memory_order_relaxed);
                                if (!solve_barrier(tp.n, tp.edges, w, x)) continue;
                                if (exact_check(tp.n, tp.edges, w, x, qf, 20000)) {
                                    total_hits.fetch_add(1, std::memory_order_relaxed);
                                    #pragma omp critical
                                    emit_json(tp, k, r, w, qf);
                                }
                            }
                }
            }
        }
    } else {
        #pragma omp parallel num_threads(threads)
        {
            int tid = omp_get_thread_num();
            std::mt19937_64 rng(seed ^ (u64(tid + 1) * 0x9e3779b97f4a7c15ULL));
            for (int t = 0; t < trials_per_thread; ++t) {
                int M = 10 + int(rng() % 9);
                Topo tp;
                if (!grow_topo(M, rng, tp)) continue;
                if (forcing_dim(tp.n, tp.edges) > 2) continue;
                total_topos.fetch_add(1, std::memory_order_relaxed);
                std::vector<std::array<int, 3>> clusters;
                for (int a = 0; a < M; ++a)
                    for (int b : tp.room_adj[a]) {
                        if (b <= a) continue;
                        clusters.push_back({a, b, -1});
                        for (int c : tp.room_adj[b])
                            if (c > b && c != a) clusters.push_back({a, b, c});
                    }
                if (clusters.empty()) continue;
                std::shuffle(clusters.begin(), clusters.end(), rng);
                if (clusters.size() > 14) clusters.resize(14);
                int w[24];
                double x[20];
                std::vector<Frac> qf;
                for (auto cl : clusters) {
                    for (int e = 0; e < M; ++e) w[e] = 1;
                    if (cl[2] < 0) {
                        for (int ca = 2; ca <= 9; ++ca)
                            for (int cb = 2; cb <= 9; ++cb) {
                                int r = ca + cb;
                                int k = M - 2 + r;
                                if (k < min_k || k > max_k || r > 14) continue;
                                w[cl[0]] = ca;
                                w[cl[1]] = cb;
                                total_evals.fetch_add(1, std::memory_order_relaxed);
                                if (!solve_barrier(tp.n, tp.edges, w, x)) continue;
                                if (exact_check(tp.n, tp.edges, w, x, qf, 25000)) {
                                    total_hits.fetch_add(1, std::memory_order_relaxed);
                                    #pragma omp critical
                                    emit_json(tp, k, r, w, qf);
                                }
                            }
                    } else {
                        for (int ca = 2; ca <= 6; ++ca)
                            for (int cb = 2; cb <= 6; ++cb)
                                for (int cc = 2; cc <= 6; ++cc) {
                                    int r = ca + cb + cc;
                                    int k = M - 3 + r;
                                    if (k < min_k || k > max_k || r > 14) continue;
                                    w[cl[0]] = ca;
                                    w[cl[1]] = cb;
                                    w[cl[2]] = cc;
                                    total_evals.fetch_add(1, std::memory_order_relaxed);
                                    if (!solve_barrier(tp.n, tp.edges, w, x)) continue;
                                    if (exact_check(tp.n, tp.edges, w, x, qf, 25000)) {
                                        total_hits.fetch_add(1, std::memory_order_relaxed);
                                        #pragma omp critical
                                        emit_json(tp, k, r, w, qf);
                                    }
                                }
                    }
                }
            }
        }
    }

    double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cerr << "SUMMARY mode=" << mode << " seconds=" << secs << " topos=" << total_topos.load()
              << " evals=" << total_evals.load() << " hits=" << total_hits.load() << "\n";
}
