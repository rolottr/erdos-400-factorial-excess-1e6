#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <thread>
#include <vector>
using namespace std;
using u64 = uint64_t;
using u32 = uint32_t;

// Engine B for Erdos #400 (completely independent implementation):
// - Direct Legendre factorial valuation v_p(a!) + v_p(b!) <= v_p(n!) (NO digit-sum formula for p >= 11!)
// - Independent prefilter on (s3, s5) reversed arrays instead of (s2, s3)
// - Independent DESCENDING search on e (starting from Jacob Branch's upper bound floor(1.671*log(n))+3 down to 1,
//   NO warm-start g_2(n) >= g_2(n-1) - 1!) and DESCENDING b scan!

static inline u32 vp_fact_2(u32 m) {
    u32 s = 0;
    while (m >>= 1) s += m;
    return s;
}

static inline u32 vp_fact(u32 m, u32 p) {
    u32 s = 0;
    while (m >= p) { m /= p; s += m; }
    return s;
}

int main(int argc, char** argv) {
    u32 N = (argc > 1) ? (u32)strtoul(argv[1], nullptr, 10) : 10000U;
    auto t0 = chrono::steady_clock::now();

    vector<uint8_t> comp(N + 1, 0);
    vector<u32> primes;
    for (u32 i = 2; i <= N; ++i) {
        if (!comp[i]) {
            primes.push_back(i);
            if ((u64)i * i <= N)
                for (u32 j = i * i; j <= N; j += i) comp[j] = 1;
        }
    }

    // Precompute v_p(m!) for p = 2, 3, 5, 7 via direct Legendre recurrence? Even simpler:
    // v_3(a!) + v_3(b!) <= v_3(n!) <=> s_3(a) + s_3(b) >= s_3(n) + e,
    // and for Engine B we verify ALL primes p <= b using direct vp_fact(a,p) + vp_fact(b,p) <= vp_fact(n,p)!
    // Use (s3, s5) for fast vectorized filter, then direct vp_fact for ALL primes p >= 2!
    u32 M = N + 64;
    vector<uint8_t> s3(M + 64, 0), s5(M + 64, 0), s7(M + 64, 0);
    vector<uint8_t> s3_rev(M + 64, 0), s5_rev(M + 64, 0), s7_rev(M + 64, 0);
    for (u32 i = 0; i <= N; ++i) {
        s3[i] = (uint8_t)((i < 3) ? i : (s3[i / 3] + i % 3));
        s5[i] = (uint8_t)((i < 5) ? i : (s5[i / 5] + i % 5));
        s7[i] = (uint8_t)((i < 7) ? i : (s7[i / 7] + i % 7));
        s3_rev[M - i] = s3[i];
        s5_rev[M - i] = s5[i];
        s7_rev[M - i] = s7[i];
    }

    const uint8_t* p_s3 = s3.data();
    const uint8_t* p_s5 = s5.data();
    const uint8_t* p_s7 = s7.data();
    const uint8_t* p_s3r = s3_rev.data();
    const uint8_t* p_s5r = s5_rev.data();
    const uint8_t* p_s7r = s7_rev.data();

    auto check_legendre_all = [&](u32 n, u32 a, u32 b) -> bool {
        // Direct Legendre valuation check: p = 2 via bitshift, then p = 3, 5, 7, ... up to b
        if (vp_fact_2(a) + vp_fact_2(b) > vp_fact_2(n)) return false;
        for (size_t idx = 1; idx < primes.size(); ++idx) {
            u32 p = primes[idx];
            if (p > b) break;
            if (vp_fact(a, p) + vp_fact(b, p) > vp_fact(n, p)) return false;
        }
        return true;
    };

    auto can_achieve = [&](u32 n, u32 e) -> bool {
        if (e == 1) return true;
        u32 t3 = s3[n] + e;
        u32 t5 = s5[n] + e;
        u32 t7 = s7[n] + e;
        u32 half = (n + e) >> 1;
        u32 ne = n + e;
        u32 off = M - ne;
        u32 b = e;
        for (; b + 64 <= half + 1; b += 64) {
            uint8_t hit = 0;
            const uint8_t* a3 = p_s3 + b;
            const uint8_t* b3 = p_s3r + off + b;
            const uint8_t* a5 = p_s5 + b;
            const uint8_t* b5 = p_s5r + off + b;
            const uint8_t* a7 = p_s7 + b;
            const uint8_t* b7 = p_s7r + off + b;
            for (int k = 0; k < 64; ++k) {
                hit |= (uint8_t)(((u32)a3[k] + b3[k] >= t3) & ((u32)a5[k] + b5[k] >= t5) & ((u32)a7[k] + b7[k] >= t7));
            }
            if (hit) {
                for (int k = 63; k >= 0; --k) {
                    if ((u32)a3[k] + b3[k] >= t3 && (u32)a5[k] + b5[k] >= t5 && (u32)a7[k] + b7[k] >= t7) {
                        u32 bk = b + (u32)k;
                        if (check_legendre_all(n, ne - bk, bk)) return true;
                    }
                }
            }
        }
        for (; b <= half; ++b) {
            u32 a = ne - b;
            if ((u32)s3[b] + s3[a] >= t3 && (u32)s5[b] + s5[a] >= t5 && (u32)s7[b] + s7[a] >= t7) {
                if (check_legendre_all(n, a, b)) return true;
            }
        }
        return false;
    };

    vector<uint16_t> g2(N + 1, 0);
    g2[0] = 2;
    const u32 CHUNK = 2000;
    u32 n_ch = (N + CHUNK - 1) / CHUNK;
    atomic<u32> next_ch{0};

    auto worker = [&]() {
        while (true) {
            u32 cid = next_ch.fetch_add(1);
            if (cid >= n_ch) break;
            u32 lo = cid * CHUNK + 1;
            u32 hi = min(N, (cid + 1) * CHUNK);
            // Independent BACKWARD walk from hi down to lo using exact reverse bound g_2(n) <= g_2(n+1) + 1!
            u32 e_hi = (hi <= 2) ? 1U : ((u32)(1.671 * log((double)hi)) + 3U);
            while (can_achieve(hi, e_hi + 1)) ++e_hi;
            u32 cur = e_hi;
            while (cur > 1 && !can_achieve(hi, cur)) --cur;
            g2[hi] = (uint16_t)cur;
            for (u32 n = hi; n > lo; --n) {
                u32 m = n - 1;
                u32 e = cur + 1;
                while (e > 1 && !can_achieve(m, e)) --e;
                g2[m] = (uint16_t)e;
                cur = e;
            }
        }
    };

    thread tA(worker), tB(worker);
    tA.join(); tB.join();

    u64 sum = 0;
    u64 fnv = 14695981039346656037ULL;
    for (u32 n = 0; n <= N; ++n) {
        sum += g2[n];
        fnv ^= ((u64)n << 16) | g2[n];
        fnv *= 1099511628211ULL;
    }
    auto t1 = chrono::steady_clock::now();
    cout << "ENGINE=B N=" << N << " A400979=" << g2[N] << " A400980=" << sum
         << " HASH=" << hex << fnv << dec
         << " elapsed_s=" << fixed << setprecision(3)
         << chrono::duration<double>(t1 - t0).count() << "\n";
    return 0;
}
