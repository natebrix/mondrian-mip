// 1-parameter L-shape peeling topology sweep (C++17 + OpenMP).
// Compile: g++ -O3 -std=c++17 -fopenmp lpeel.cpp -o lpeel
// Usage:   ./lpeel [--trials N] [--threads T] [--min-k A] [--max-k B] [--allow-spanning] [--seed S]
//
// Starts on a 1 x k board with two left-edge tiles of heights y1 and k - y1, leaving a
// 2-band L-shape of area k - 2. A peeling word S in {T, B, R, L}^(k-4) plus horizontal (H)
// or vertical (V) 2-tile closure defines a complete floorplan topology whose exact convex
// log-barrier stationary point reduces to 1D root-finding f(y1) = 0.

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <omp.h>
#include <random>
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
    bool overflow() const {
        constexpr i128 LIM = (i128(1) << 100);
        return abs128(p) > LIM || q > LIM;
    }
    Frac operator+(const Frac& o) const {
        i128 g = gcd128(q, o.q);
        return Frac(p * (o.q / g) + o.p * (q / g), (q / g) * o.q);
    }
    Frac operator-(const Frac& o) const {
        i128 g = gcd128(q, o.q);
        return Frac(p * (o.q / g) - o.p * (q / g), (q / g) * o.q);
    }
    Frac operator*(const Frac& o) const {
        i128 g1 = gcd128(p, o.q), g2 = gcd128(o.p, q);
        return Frac((p / g1) * (o.p / g2), (q / g2) * (o.q / g1));
    }
    Frac inv() const { return Frac(q, p); }
    bool operator<(const Frac& o) const { return p * o.q < o.p * q; }
    bool operator<=(const Frac& o) const { return p * o.q <= o.p * q; }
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

// Move codes: 0=T, 1=B, 2=R, 3=L
static bool eval_word(int k, double y1, const uint8_t* word, int len, int close_type,
                      double& out, int& dups) {
    if (y1 <= 1.0001 || y1 >= k - 1.0001) return false;
    double L1 = 1.0 / (k - y1);
    double L2 = 1.0 / y1;
    if (L1 >= 1.0 || L2 >= 1.0) return false;
    double R = 1.0, B = 0.0, M = y1, T = (double)k;
    double ws[64];
    int nw = 0;
    ws[nw++] = L1;
    ws[nw++] = L2;
    for (int i = 0; i < len; ++i) {
        uint8_t ch = word[i];
        if (ch == 0) {
            double w = R - L1;
            ws[nw++] = w;
            T -= 1.0 / w;
            if (T <= M + 1e-12) return false;
        } else if (ch == 1) {
            double w = R - L2;
            ws[nw++] = w;
            B += 1.0 / w;
            if (B >= M - 1e-12) return false;
        } else if (ch == 2) {
            double w = 1.0 / (T - B);
            ws[nw++] = w;
            R -= w;
            if (R <= std::max(L1, L2) + 1e-12) return false;
        } else {
            if (L1 < L2) {
                double w = 1.0 / (T - M);
                ws[nw++] = w;
                L1 += w;
                if (L1 >= R - 1e-12) return false;
            } else {
                double w = 1.0 / (M - B);
                ws[nw++] = w;
                L2 += w;
                if (L2 >= R - 1e-12) return false;
            }
        }
    }
    if (close_type == 0) {
        ws[nw++] = R - L1;
        ws[nw++] = R - L2;
        out = (R - L1) * (T - M) - 1.0;
    } else {
        if (L1 < L2) {
            ws[nw++] = L2 - L1;
            ws[nw++] = R - L2;
            out = (L2 - L1) * (T - M) - 1.0;
        } else {
            ws[nw++] = L1 - L2;
            ws[nw++] = R - L1;
            out = (L1 - L2) * (M - B) - 1.0;
        }
    }
    std::sort(ws, ws + nw);
    dups = 0;
    for (int i = 0; i + 1 < nw; ++i)
        if (ws[i + 1] - ws[i] < 1e-8) ++dups;
    return true;
}

static int verify_exact(int k, Frac y1, const uint8_t* word, int len, int close_type) {
    if (y1 <= Frac(1) || Frac(k - 1) <= y1) return -1;
    Frac L1 = (Frac(k) - y1).inv();
    Frac L2 = y1.inv();
    Frac R(1), B(0), M = y1, T(k);
    std::vector<Frac> ws;
    ws.reserve(k);
    ws.push_back(L1);
    ws.push_back(L2);
    for (int i = 0; i < len; ++i) {
        uint8_t ch = word[i];
        if (ch == 0) {
            Frac w = R - L1;
            if (w.overflow()) return -2;
            ws.push_back(w);
            T = T - w.inv();
            if (T <= M || T.overflow()) return -1;
        } else if (ch == 1) {
            Frac w = R - L2;
            if (w.overflow()) return -2;
            ws.push_back(w);
            B = B + w.inv();
            if (M <= B || B.overflow()) return -1;
        } else if (ch == 2) {
            Frac w = (T - B).inv();
            if (w.overflow()) return -2;
            ws.push_back(w);
            R = R - w;
            if (R <= (L1 < L2 ? L2 : L1) || R.overflow()) return -1;
        } else {
            if (L1 < L2) {
                Frac w = (T - M).inv();
                if (w.overflow()) return -2;
                ws.push_back(w);
                L1 = L1 + w;
                if (R <= L1 || L1.overflow()) return -1;
            } else {
                Frac w = (M - B).inv();
                if (w.overflow()) return -2;
                ws.push_back(w);
                L2 = L2 + w;
                if (R <= L2 || L2.overflow()) return -1;
            }
        }
    }
    if (close_type == 0) {
        if ((R - L1) * (T - M) != Frac(1)) return -1;
        ws.push_back(R - L1);
        ws.push_back(R - L2);
    } else {
        if (L1 < L2) {
            if ((L2 - L1) * (T - M) != Frac(1)) return -1;
            ws.push_back(L2 - L1);
            ws.push_back(R - L2);
        } else {
            if ((L1 - L2) * (M - B) != Frac(1)) return -1;
            ws.push_back(L1 - L2);
            ws.push_back(R - L1);
        }
    }
    std::sort(ws.begin(), ws.end());
    int distinct = 1;
    for (size_t i = 1; i < ws.size(); ++i)
        if (ws[i] != ws[i - 1]) ++distinct;
    return distinct;
}

static bool sample_clean_word(int k, std::mt19937_64& rng, uint8_t* word, int maxR,
                              bool allow_spanning) {
    std::uniform_real_distribution<double> U(1.15, k * 0.5 - 0.15);
    double y1 = U(rng);
    double L1 = 1.0 / (k - y1), L2 = 1.0 / y1;
    double R = 1.0, B = 0.0, M = y1, T = (double)k;
    double used[64];
    int nu = 0;
    used[nu++] = L1;
    used[nu++] = L2;
    auto is_used = [&](double w) {
        for (int i = 0; i < nu; ++i)
            if (std::abs(w - used[i]) < 1e-6) return true;
        return false;
    };
    int rcnt = 0;
    for (int step = 0; step < k - 4; ++step) {
        struct Opt {
            uint8_t ch;
            double w, L1, L2, R, B, T;
        };
        Opt opts[4];
        int no = 0;
        {
            double w = R - L1, h = 1.0 / w;
            if (!is_used(w) && T - h > M + 1e-4) opts[no++] = {0, w, L1, L2, R, B, T - h};
        }
        {
            double w = R - L2, h = 1.0 / w;
            if (!is_used(w) && B + h < M - 1e-4) opts[no++] = {1, w, L1, L2, R, B + h, T};
        }
        if (rcnt < maxR && (allow_spanning || (T - B) < k - 1e-6)) {
            double w = 1.0 / (T - B);
            if (!is_used(w) && R - w > std::max(L1, L2) + 1e-4)
                opts[no++] = {2, w, L1, L2, R - w, B, T};
        }
        if (L1 < L2) {
            double w = 1.0 / (T - M);
            if (!is_used(w) && L1 + w < R - 1e-4) opts[no++] = {3, w, L1 + w, L2, R, B, T};
        } else {
            double w = 1.0 / (M - B);
            if (!is_used(w) && L2 + w < R - 1e-4) opts[no++] = {3, w, L1, L2 + w, R, B, T};
        }
        if (no == 0) return false;
        auto& o = opts[rng() % no];
        word[step] = o.ch;
        if (o.ch == 2) ++rcnt;
        used[nu++] = o.w;
        L1 = o.L1;
        L2 = o.L2;
        R = o.R;
        B = o.B;
        T = o.T;
    }
    return rcnt >= 1;
}

int main(int argc, char** argv) {
    long long trials_per_thread = 300000;
    int threads = 4;
    int min_k = 24, max_k = 44;
    bool allow_spanning = false;
    u64 seed = 0xabcdef123456789ULL;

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
        else if (flag == "--allow-spanning")
            allow_spanning = true;
        else if (flag == "--seed")
            seed = std::stoull(need());
        else
            throw std::invalid_argument("Unknown option: " + flag);
    }
    if (min_k < 6 || min_k > max_k || max_k > 60 || threads < 1 || threads > 128)
        throw std::invalid_argument("Invalid parameters");

    const auto t0 = std::chrono::steady_clock::now();
    std::atomic<u64> tested{0}, roots{0}, zero_dup_roots{0}, rat_any{0}, perfect{0};

    #pragma omp parallel num_threads(threads)
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(seed ^ (u64(tid + 1) * 0x9e3779b97f4a7c15ULL));
        uint8_t word[64];
        const char* names = "TBRL";
        for (long long trial = 0; trial < trials_per_thread; ++trial) {
            int k = min_k + int(rng() % u64(max_k - min_k + 1));
            int maxR = 1 + int(rng() % 4);
            if (!sample_clean_word(k, rng, word, maxR, allow_spanning)) continue;
            int len = k - 4;
            tested.fetch_add(1, std::memory_order_relaxed);
            for (int cl = 0; cl < 2; ++cl) {
                if (!allow_spanning && cl == 0 && (word[len - 1] == 0 || word[len - 1] == 1))
                    continue;
                const int NP = 10;
                double pts[NP], vals[NP];
                bool okv[NP];
                double ylo = 1.05, yhi = k * 0.5 - 0.05;
                for (int i = 0; i < NP; ++i) {
                    pts[i] = ylo + (yhi - ylo) * i / (NP - 1);
                    int d = 0;
                    okv[i] = eval_word(k, pts[i], word, len, cl, vals[i], d);
                }
                for (int i = 0; i + 1 < NP; ++i) {
                    if (!okv[i] || !okv[i + 1] || vals[i] * vals[i + 1] > 0.0) continue;
                    double a = pts[i], b = pts[i + 1], fa = vals[i];
                    bool ok = true;
                    int dups = 0;
                    for (int it = 0; it < 50; ++it) {
                        double mid = 0.5 * (a + b), fm = 0;
                        if (!eval_word(k, mid, word, len, cl, fm, dups)) {
                            ok = false;
                            break;
                        }
                        if (fa * fm <= 0.0)
                            b = mid;
                        else {
                            a = mid;
                            fa = fm;
                        }
                    }
                    if (!ok) continue;
                    double yr = 0.5 * (a + b), fv = 0;
                    if (!eval_word(k, yr, word, len, cl, fv, dups) || std::abs(fv) > 1e-10)
                        continue;
                    roots.fetch_add(1, std::memory_order_relaxed);
                    if (dups == 0) zero_dup_roots.fetch_add(1, std::memory_order_relaxed);
                    auto [p, q] = approx_cf(yr, 100000);
                    if (std::abs(yr - (double)p / q) < 1e-11) {
                        int ndist = verify_exact(k, Frac(p, q), word, len, cl);
                        if (ndist > 0) {
                            rat_any.fetch_add(1, std::memory_order_relaxed);
                            if (ndist == k) {
                                perfect.fetch_add(1, std::memory_order_relaxed);
                                #pragma omp critical
                                {
                                    std::string w;
                                    for (int j = 0; j < len; ++j) w.push_back(names[word[j]]);
                                    std::cout << "PERFECT k=" << k << " y1=" << p << "/" << q
                                              << " word=" << w << " close=" << (cl ? 'V' : 'H')
                                              << "\n" << std::flush;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "SUMMARY seconds=" << secs << " allow_spanning=" << (allow_spanning ? 1 : 0)
              << " tested=" << tested.load() << " roots=" << roots.load()
              << " zero_dup_roots=" << zero_dup_roots.load() << " rat_any=" << rat_any.load()
              << " perfect=" << perfect.load() << "\n";
}
