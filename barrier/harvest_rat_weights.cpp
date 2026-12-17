// Rational-weight convex log-barrier macro-topology harvester (C++17 + OpenMP).
//
// Build:
//   g++ -O3 -std=c++17 -fopenmp harvest_rat_weights.cpp -o harvest_rat_weights
//
// Sweeps ALL verified bipolar orientations of universal minimal 3-connected planar
// graphs through M = 9 rooms:
//   M = 5: K4 (tetrahedron)
//   M = 7: W4 (square pyramid: rim-marked & spoke-marked)
//   M = 8: Triangular Prism (tri-marked & side-marked)
//   M = 9: W5 (pentagonal pyramid: rim-marked & spoke-marked)
//          Prism + 1 diagonal (all 5 marked-edge orbits)
//
// Relaxation vs integer-weight harvesting (harvest_macro.cpp):
//   Unit rooms carry integer weight q (denominator q in 1..q_max), while a connected
//   3-room hole carries integer weights wa, wb, wc >= 1 summing to q * r. Each hole
//   room therefore has rational area w_i / q while the total hole area r remains an
//   exact integer.
//
// Exact rational hits (verified in 128-bit Fraction arithmetic, with pairwise distinct
// unit-room widths and coordinate LCM <= max_lcm) are emitted as JSON lines to stdout.

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <omp.h>
#include <set>
#include <string>
#include <utility>
#include <vector>

using i128 = __int128_t;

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

static bool verify_embedding(const Topo& tp) {
    std::map<std::pair<int, int>, int> cnt;
    for (const auto& f : tp.faces) {
        int L = (int)f.size();
        for (int i = 0; i < L; ++i) ++cnt[{f[i], f[(i + 1) % L]}];
    }
    if (cnt[{0, 1}] != 1 || cnt[{1, 0}] != 1) return false;
    for (auto [u, v] : tp.edges)
        if (cnt[{u, v}] != 1 || cnt[{v, u}] != 1) return false;
    return (int)cnt.size() == 2 * ((int)tp.edges.size() + 1) &&
           tp.n - ((int)tp.edges.size() + 1) + (int)tp.faces.size() == 2;
}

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

static std::vector<Topo> all_bipolar_orientations(
    const std::string& base_name, int n,
    const std::vector<std::pair<int, int>>& undir_edges,
    const std::vector<std::vector<int>>& faces) {
    std::vector<int> perm;
    for (int i = 2; i < n; ++i) perm.push_back(i);
    std::set<std::vector<std::pair<int, int>>> seen;
    std::vector<Topo> out;
    do {
        int rank[10];
        rank[0] = 0;
        rank[1] = n - 1;
        for (int i = 0; i < n - 2; ++i) rank[perm[i]] = i + 1;
        std::vector<std::pair<int, int>> dir;
        int indeg[10] = {}, outdeg[10] = {};
        for (auto [u, v] : undir_edges) {
            if (rank[u] < rank[v]) {
                dir.push_back({u, v});
                ++outdeg[u];
                ++indeg[v];
            } else {
                dir.push_back({v, u});
                ++outdeg[v];
                ++indeg[u];
            }
        }
        bool ok = true;
        for (int i = 2; i < n; ++i)
            if (indeg[i] == 0 || outdeg[i] == 0) ok = false;
        if (!ok) continue;
        std::sort(dir.begin(), dir.end());
        if (seen.insert(dir).second) {
            Topo tp{base_name + "_o" + std::to_string(out.size()), n, dir, faces, {}};
            build_room_adj(tp);
            out.push_back(std::move(tp));
        }
    } while (std::next_permutation(perm.begin(), perm.end()));
    return out;
}

static bool solve_barrier(int n, const std::vector<std::pair<int, int>>& edges, const int* w,
                          double* x) {
    int indeg[12] = {};
    for (auto [u, v] : edges) ++indeg[v];
    int order[12], head = 0, tail = 0;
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

    double g[10], H[10][10], L[10][10], y[10], dx[10];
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
            double xn[12];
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
                        const std::array<int, 3>& cl, const double* x, std::vector<Frac>& qf,
                        long long max_den) {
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
    for (int e = 0; e < (int)edges.size(); ++e) {
        if (e == cl[0] || e == cl[1] || e == cl[2]) continue;
        uw.push_back(qf[edges[e].second] - qf[edges[e].first]);
    }
    std::sort(uw.begin(), uw.end());
    for (size_t i = 1; i < uw.size(); ++i)
        if (uw[i] == uw[i - 1]) return false;
    return true;
}

int main(int argc, char** argv) {
    int q_max = 4;
    int k_min = 24;
    int k_max = 26;
    long long max_lcm = 500;
    int threads = 4;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto need = [&]() -> const char* {
            if (i + 1 >= argc) {
                std::cerr << "Missing value for " << arg << "\n";
                std::exit(2);
            }
            return argv[++i];
        };
        if (arg == "--q-max") q_max = std::stoi(need());
        else if (arg == "--min-k") k_min = std::stoi(need());
        else if (arg == "--max-k") k_max = std::stoi(need());
        else if (arg == "--max-lcm") max_lcm = std::stoll(need());
        else if (arg == "--threads") threads = std::stoi(need());
        else if (arg == "--help" || arg == "-h") {
            std::cerr << "Usage: harvest_rat_weights [--q-max 4] [--min-k 24] [--max-k 26] "
                         "[--max-lcm 500] [--threads 4]\n";
            return 0;
        } else {
            std::cerr << "Unknown option: " << arg << "\n";
            return 2;
        }
    }

    std::vector<Topo> topos;
    auto add_graph = [&](const std::string& name, int n,
                         std::vector<std::pair<int, int>> undir,
                         std::vector<std::vector<int>> faces) {
        auto list = all_bipolar_orientations(name, n, undir, faces);
        for (auto& tp : list) {
            if (!verify_embedding(tp)) {
                std::cerr << "BAD EMBEDDING: " << tp.name << "\n";
                std::exit(1);
            }
            topos.push_back(std::move(tp));
        }
    };

    // 0. K4 (M=5)
    add_graph("K4", 4,
              {{0, 2}, {0, 3}, {2, 3}, {2, 1}, {3, 1}},
              {{0, 1, 2}, {0, 2, 3}, {0, 3, 1}, {1, 3, 2}});

    // 1. W4 (M=7): rim-marked & spoke-marked
    add_graph("W4_rim", 5,
              {{0, 2}, {0, 3}, {2, 3}, {3, 4}, {2, 4}, {2, 1}, {4, 1}},
              {{0, 1, 4, 3}, {0, 3, 2}, {3, 4, 2}, {4, 1, 2}, {1, 0, 2}});
    add_graph("W4_spoke", 5,
              {{0, 2}, {0, 3}, {0, 4}, {2, 3}, {3, 4}, {2, 1}, {4, 1}},
              {{1, 4, 3, 2}, {0, 1, 2}, {0, 2, 3}, {0, 3, 4}, {0, 4, 1}});

    // 2. Prism (M=8): tri-marked & side-marked
    add_graph("Prism_tri", 6,
              {{0, 2}, {0, 3}, {2, 5}, {2, 1}, {3, 5}, {3, 4}, {4, 5}, {4, 1}},
              {{0, 1, 2}, {3, 5, 4}, {0, 3, 4, 1}, {1, 4, 5, 2}, {2, 5, 3, 0}});
    add_graph("Prism_side", 6,
              {{0, 2}, {0, 3}, {2, 3}, {2, 4}, {3, 5}, {4, 5}, {4, 1}, {5, 1}},
              {{0, 2, 3}, {1, 5, 4}, {0, 1, 4, 2}, {2, 4, 5, 3}, {3, 5, 1, 0}});

    // 3. W5 (M=9, pentagonal pyramid): rim-marked & spoke-marked
    add_graph("W5_rim", 6,
              {{0, 2}, {0, 3}, {2, 3}, {3, 4}, {2, 4}, {4, 5}, {2, 5}, {5, 1}, {2, 1}},
              {{0, 1, 5, 4, 3}, {0, 3, 2}, {3, 4, 2}, {4, 5, 2}, {5, 1, 2}, {1, 0, 2}});
    add_graph("W5_spoke", 6,
              {{0, 2}, {0, 3}, {0, 4}, {0, 5}, {1, 2}, {2, 3}, {3, 4}, {4, 5}, {5, 1}},
              {{1, 5, 4, 3, 2}, {0, 1, 2}, {0, 2, 3}, {0, 3, 4}, {0, 4, 5}, {0, 5, 1}});

    // 4. Prism + 1 diagonal (M=9): all 5 marked-edge orbits
    add_graph("Pdiag_a", 6,
              {{0, 2}, {0, 3}, {2, 3}, {2, 4}, {2, 5}, {3, 5}, {4, 5}, {4, 1}, {5, 1}},
              {{0, 2, 3}, {1, 5, 4}, {0, 1, 4, 2}, {2, 4, 5}, {2, 5, 3}, {3, 5, 1, 0}});
    auto relabel_add = [&](const std::string& nm, std::array<int, 6> mp) {
        std::vector<std::pair<int, int>> all_e = {
            {0, 1}, {0, 2}, {0, 3}, {2, 3}, {2, 4}, {2, 5}, {3, 5}, {4, 5}, {4, 1}, {5, 1}};
        std::vector<std::vector<int>> base_f = {
            {0, 2, 3}, {1, 5, 4}, {0, 1, 4, 2}, {2, 4, 5}, {2, 5, 3}, {3, 5, 1, 0}};
        std::vector<std::pair<int, int>> ne;
        for (auto [u, v] : all_e) {
            int a = mp[u], b = mp[v];
            if (a > b) std::swap(a, b);
            if (a == 0 && b == 1) continue;
            ne.push_back({a, b});
        }
        std::vector<std::vector<int>> nf;
        for (const auto& f : base_f) {
            std::vector<int> g;
            for (int v : f) g.push_back(mp[v]);
            nf.push_back(std::move(g));
        }
        add_graph(nm, 6, ne, nf);
    };
    relabel_add("Pdiag_b", {2, 5, 0, 3, 4, 1});
    relabel_add("Pdiag_c", {2, 4, 0, 3, 1, 5});
    relabel_add("Pdiag_d", {0, 2, 1, 3, 4, 5});
    relabel_add("Pdiag_e", {0, 3, 2, 1, 4, 5});

    std::cerr << "Built " << topos.size() << " verified bipolar orientations across all M=5..9 graphs"
              << " (q_max=" << q_max << " k=" << k_min << ".." << k_max
              << " max_lcm=" << max_lcm << " threads=" << threads << ")\n";

    const auto t0 = std::chrono::steady_clock::now();
    std::atomic<long long> evals{0}, hits{0};

    #pragma omp parallel for schedule(dynamic) num_threads(threads)
    for (int ti = 0; ti < (int)topos.size(); ++ti) {
        const auto& tp = topos[ti];
        int M = (int)tp.edges.size();
        std::vector<std::array<int, 3>> clusters;
        for (int mid = 0; mid < M; ++mid) {
            const auto& nb = tp.room_adj[mid];
            for (size_t i = 0; i < nb.size(); ++i) {
                for (size_t j = i + 1; j < nb.size(); ++j) {
                    std::array<int, 3> cl = {mid, nb[i], nb[j]};
                    std::sort(cl.begin(), cl.end());
                    clusters.push_back(cl);
                }
            }
        }
        std::sort(clusters.begin(), clusters.end());
        clusters.erase(std::unique(clusters.begin(), clusters.end()), clusters.end());

        int w[16];
        double x[12];
        std::vector<Frac> qf;

        for (auto cl : clusters) {
            for (int q = 1; q <= q_max; ++q) {
                for (int e = 0; e < M; ++e) w[e] = q;
                for (int k = k_min; k <= k_max; ++k) {
                    int r = k - (M - 3);
                    if (r < 2) continue;
                    int qr = q * r;
                    for (int wa = 1; wa <= qr - 2; ++wa) {
                        for (int wb = 1; wb <= qr - wa - 1; ++wb) {
                            int wc = qr - wa - wb;
                            if (q > 1 && std::gcd(std::gcd(q, wa), std::gcd(wb, wc)) > 1)
                                continue;
                            w[cl[0]] = wa;
                            w[cl[1]] = wb;
                            w[cl[2]] = wc;
                            evals.fetch_add(1, std::memory_order_relaxed);
                            if (!solve_barrier(tp.n, tp.edges, w, x)) continue;
                            if (exact_check(tp.n, tp.edges, w, cl, x, qf, max_lcm)) {
                                i128 L = 1;
                                for (int i = 2; i < tp.n; ++i) L = (L / gcd128(L, qf[i].q)) * qf[i].q;
                                if (L > max_lcm) continue;
                                hits.fetch_add(1, std::memory_order_relaxed);
                                #pragma omp critical
                                {
                                    std::cout << "{\"name\":\"" << tp.name << "\",\"M\":" << M
                                              << ",\"n\":" << tp.n << ",\"k\":" << k << ",\"r\":" << r
                                              << ",\"q\":" << q << ",\"lcm\":" << (long long)L
                                              << ",\"hole_idx\":[" << cl[0] << "," << cl[1] << "," << cl[2] << "]"
                                              << ",\"edges\":[";
                                    for (int e = 0; e < M; ++e)
                                        std::cout << (e ? "," : "") << "[" << tp.edges[e].first
                                                  << "," << tp.edges[e].second << "]";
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
                                    for (int i = 0; i < tp.n; ++i)
                                        std::cout << (i ? ",\"" : "\"") << to_str(qf[i]) << "\"";
                                    std::cout << "]}\n";
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cerr << "SUMMARY seconds=" << secs << " topos=" << topos.size()
              << " evals=" << evals.load() << " hits=" << hits.load() << "\n";
    return 0;
}
