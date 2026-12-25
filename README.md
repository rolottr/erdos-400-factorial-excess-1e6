# Erdős Problem #400 — Dual-Verified Exact Computation of $g_2(n)$ and $\sum_{n \le N} g_2(n)$ through $N = 1{,}000{,}000$

A dual-verified exact computational partial result for [Erdős Problem #400](https://www.erdosproblems.com/400) (OEIS [A400979](https://oeis.org/A400979) and [A400980](https://oeis.org/A400980)), extending the OEIS exact tables ($N = 10{,}000$) by a factor of **100×** to $N = 1{,}000{,}000$. The asymptotic concentration conjecture ($g_k(n) \sim c_k \log n$ on average) remains open.

## Problem Definition

For $k = 2$ and $n \ge 1$, define:

$$g_2(n) = \max\bigl\{a + b - n : a, b \ge 1,\; a!\,b! \mid n!\bigr\}$$

with the OEIS convention $g_2(0) = 2$ (from $1!\,1! \mid 0!$, so $\sum_{m=0}^{n} g_2(m)$ matches OEIS A400980 exactly).

## Key Findings through $N = 1{,}000{,}000$

- **Exact OEIS baseline match at $N = 10{,}000$:** `A400979(10000) = 13`, `A400980(10000) = 91,363`.
- **Exact cumulative sum through $N = 1{,}000{,}000$:** `A400979(1,000,000) = 21`, **`A400980(1,000,000) = 16,223,830`** (`FNV-1a HASH = 6a42a24a696b46e3`).
- **Global extremal point up to $10^6$:** Exhaustively confirms **Elkies' extremal point** $n = 524{,}928$ with $g_2(524{,}928) = 22$ (`294839! * 230111! | 524928!`) as the unique global maximizer of both $g_2(n)$ and $g_2(n)/\log n = 1.670334$ across $2 \le n \le 1{,}000{,}000$.
- **Exact decade checkpoints:**

| $N$ | $g_2(N)$ (A400979) | $\sum_{m=0}^{N} g_2(m)$ (A400980) | $\frac{1}{N \log N}\sum g_2$ | $\max_{1 \le m \le N} g_2(m)$ |
| ---: | ---: | ---: | ---: | --- |
| `100` | `6` | `285` | `0.618870` | `6 @ 100` |
| `1,000` | `7` | `5,853` | `0.847309` | `10 @ 416` |
| `10,000` *(OEIS)* | `13` | `91,363` | `0.991961` | `14 @ 4,384` |
| `50,000` | `14` | `577,223` | `1.066978` | `16 @ 32,808` |
| `100,000` | `16` | `1,269,755` | `1.102895` | `18 @ 65,536` |
| `250,000` | `17` | `3,534,317` | `1.137422` | `18 @ 65,536` |
| `524,928` | `22` | `7,958,235` | `1.151059` | **`22 @ 524,928`** |
| `1,000,000` | `21` | `16,223,830` | `1.174320` | `22 @ 524,928` |

## Dual Independent Verification

Two completely independent C++20 engines agree bit-for-bit across all $1{,}000{,}001$ exact values $g_2(0), \dots, g_2(1{,}000{,}000)$ (`HASH = 6a42a24a696b46e3`):

| Engine | Walk & Monotonicity | SIMD Prefilter | Exact Primality Valuation Check | Runtime (2 cores) | Exact Hash |
| --- | --- | --- | --- | ---: | --- |
| `engine_a.cpp` | Forward chunk walk ($g_2(n) \ge g_2(n-1)-1$), ascending $b$ | Reversed-array $(s_2, s_3)$ | Base-$p$ digit-sum formula $s_p(a)+s_p(b) \ge s_p(n)+e$ | `59.559 s` | `6a42a24a696b46e3` |
| `engine_b.cpp` | Backward chunk walk ($g_2(n) \le g_2(n+1)+1$), descending $b$ | Reversed-array $(s_3, s_5, s_7)$ | Direct Legendre division $v_p(a!)+v_p(b!) \le v_p(n!)$ | `274.602 s` | `6a42a24a696b46e3` |

## Quick Verification (< 2 s, Python stdlib only)

```sh
python3 verify.py
python3 verify.py --self-test
```

`verify.py` verifies all exact factorial-divisibility witnesses $(a, b)$ directly via Legendre's formula (including `294839! * 230111! | 524928!` and `524150! * 475871! | 1000000!`), checks the OEIS baseline and dual-engine agreement, and independently recomputes $g_2(0 \dots 100)$ in pure Python.

To reproduce the full $N = 1{,}000{,}000$ dual computation:

```sh
g++ -O3 -march=native -pthread -std=c++20 engine_a.cpp -o engine_a
g++ -O3 -march=native -pthread -std=c++20 engine_b.cpp -o engine_b
./engine_a 1000000
./engine_b 1000000
```

## Credits

- **OEIS [A400979](https://oeis.org/A400979) / [A400980](https://oeis.org/A400980)**: Exact tables for $g_2(n)$ and its partial sums through $n = 10{,}000$.
- **Noam Elkies / Erdős–Graham**: Extremal point $n = 524{,}928$ ($g_2 = 22$) and upper-bound analysis.
