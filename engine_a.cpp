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

// Engine A for Erdos #400:
// Exact g_2(n) = max{a + b - n : a, b >= 1, a! * b! | n!} for 0 <= n <= N.
// Uses Legendre digit-sum characterization s_p(a) + s_p(b) >= s_p(n) + e for all primes p <= b,
// reversed-array contiguous SIMD-vectorizable prefilter on (s2, s3) in 64-byte tiles,
// and exact warm-start monotonicity g_2(n) >= max(1, g_2(n-1) - 1).

static inline u32 digit_sum(u32 x, u32 p) {
    u32 s = 0;
    while (x) { s += x % p; x /= p; }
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

    // Pad by 64 so SIMD block loads never read out of bounds
    u32 PAD = N + 128;
    vector<uint8_t> s2(PAD, 0), s3(PAD, 0), s5(PAD, 0), s7(PAD, 0), s11(PAD, 0), s13(PAD, 0);
    vector<uint8_t> s2_rev(PAD, 0), s3_rev(PAD, 0);
    for (u32 i = 0; i <= N; ++i) {
        s2[i] = (uint8_t)__builtin_popcount(i);
        s3[i] = (uint8_t)((i < 3) ? i : (s3[i / 3] + i % 3));
        s5[i] = (uint8_t)((i < 5) ? i : (s5[i / 5] + i % 5));
        s7[i] = (uint8_t)((i < 7) ? i : (s7[i / 7] + i % 7));
        s11[i] = (uint8_t)((i < 11) ? i : (s11[i / 11] + i % 11));
        s13[i] = (uint8_t)((i < 13) ? i : (s13[i / 13] + i % 13));
    }
    // s2_rev[k] = s2[N - k], so for a = ne - b <= N, s2[a] = s2_rev[(N - ne) + b]
    // Wait: ne = n + e can exceed N (for n near N), so shift origin to M = N + 64!
    u32 M = N + 64;
    s2_rev.assign(M + 64, 0);
    s3_rev.assign(M + 64, 0);
    for (u32 i = 0; i <= N; ++i) {
        s2_rev[M - i] = s2[i];
        s3_rev[M - i] = s3[i];
    }

    const uint8_t* p_s2 = s2.data();
    const uint8_t* p_s3 = s3.data();
    const uint8_t* p_s2r = s2_rev.data();
    const uint8_t* p_s3r = s3_rev.data();

    auto verify_candidate = [&](u32 n, u32 e, u32 b, u32 a, u32 t5, u32 t7, u32 t11, u32 t13) -> bool {
        if ((u32)s5[b] + s5[a] < t5) return false;
        if ((u32)s7[b] + s7[a] < t7) return false;
        if ((u32)s11[b] + s11[a] < t11) return false;
        if ((u32)s13[b] + s13[a] < t13) return false;
        for (size_t idx = 6; idx < primes.size(); ++idx) {
            u32 p = primes[idx];
            if (p > b) break;
            if ((u64)p * p > n) {
                if (a / p + b / p > n / p) return false;
            } else {
                if (digit_sum(a, p) + digit_sum(b, p) < digit_sum(n, p) + e) return false;
            }
        }
        return true;
    };

    auto can_achieve = [&](u32 n, u32 e) -> bool {
        if (e == 1) return true;
        u32 t2 = s2[n] + e;
        u32 t3 = s3[n] + e;
        u32 t5 = s5[n] + e;
        u32 t7 = s7[n] + e;
        u32 t11 = s11[n] + e;
        u32 t13 = s13[n] + e;
        u32 half = (n + e) >> 1;
        u32 ne = n + e;
        u32 off = M - ne; // since a = ne - b <= n <= N, off + b = M - a >= 64

        // Process in vectorizable 64-byte chunks (s2[b] + s2_rev[off+b] >= t2 AND s3[b] + s3_rev[off+b] >= t3)
        // Note: max s2 <= 20, max s3 <= 26, so sums <= 52 < 128 (fits cleanly in int8_t / uint8_t without overflow!)
        u32 b = e;
        for (; b + 64 <= half + 1; b += 64) {
            uint8_t hit = 0;
            const uint8_t* a2 = p_s2 + b;
            const uint8_t* b2 = p_s2r + off + b;
            const uint8_t* a3 = p_s3 + b;
            const uint8_t* b3 = p_s3r + off + b;
            for (int k = 0; k < 64; ++k) {
                hit |= (uint8_t)(((u32)a2[k] + b2[k] >= t2) & ((u32)a3[k] + b3[k] >= t3));
            }
            if (hit) {
                for (int k = 0; k < 64; ++k) {
                    if ((u32)a2[k] + b2[k] >= t2 && (u32)a3[k] + b3[k] >= t3) {
                        u32 bk = b + (u32)k;
                        if (verify_candidate(n, e, bk, ne - bk, t5, t7, t11, t13)) return true;
                    }
                }
            }
        }
        for (; b <= half; ++b) {
            u32 a = ne - b;
            if ((u32)s2[b] + s2[a] >= t2 && (u32)s3[b] + s3[a] >= t3) {
                if (verify_candidate(n, e, b, a, t5, t7, t11, t13)) return true;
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
            u32 cur = 1;
            while (can_achieve(lo, cur + 1)) ++cur;
            g2[lo] = (uint16_t)cur;
            for (u32 n = lo + 1; n <= hi; ++n) {
                u32 e = (cur > 1) ? (cur - 1) : 1;
                while (can_achieve(n, e + 1)) ++e;
                g2[n] = (uint16_t)e;
                cur = e;
            }
        }
    };

    thread tA(worker), tB(worker);
    tA.join(); tB.join();

    u64 sum = 0;
    u64 fnv = 14695981039346656037ULL;
    u32 max_g = 0, max_n = 0;
    double max_rat = 0.0; u32 max_rat_n = 0, max_rat_g = 0;
    for (u32 n = 0; n <= N; ++n) {
        sum += g2[n];
        fnv ^= ((u64)n << 16) | g2[n];
        fnv *= 1099511628211ULL;
        if (n >= 1 && g2[n] > max_g) {
            max_g = g2[n]; max_n = n;
            cout << "GREC n=" << n << " g2=" << max_g << "\n";
        }
        if (n >= 2) {
            double r = (double)g2[n] / log((double)n);
            if (r > max_rat) { max_rat = r; max_rat_n = n; max_rat_g = g2[n]; }
        }
        if (n == 100 || n == 1000 || n == 10000 || n == 50000 || n == 100000 ||
            n == 250000 || n == 524928 || n == 550000 || n == 1000000 || n == N) {
            double c_emp = (n >= 2) ? ((double)sum / ((double)n * log((double)n))) : 0.0;
            cout << "DEC N=" << n << " A400979=" << g2[n] << " A400980=" << sum
                 << " sum/(N*logN)=" << fixed << setprecision(6) << c_emp
                 << " max_g=" << max_g << "@" << max_n
                 << " max_g/logN=" << max_rat << "@" << max_rat_n << "(" << max_rat_g << ")\n";
        }
    }
    auto t1 = chrono::steady_clock::now();
    cout << "ENGINE=A N=" << N << " HASH=" << hex << fnv << dec
         << " elapsed_s=" << setprecision(3) << chrono::duration<double>(t1 - t0).count() << "\n";
    return 0;
}
