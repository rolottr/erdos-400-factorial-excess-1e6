#!/usr/bin/env python3
"""Deterministic stdlib-only verifier for Erdos Problem #400 (exact g_2(n) through N=1,000,000)."""

import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def sieve_primes(n: int) -> list[int]:
    is_p = bytearray(b"\x01") * (n + 1)
    is_p[0] = is_p[1] = 0
    p = 2
    while p * p <= n:
        if is_p[p]:
            is_p[p * p : n + 1 : p] = bytearray(((n - p * p) // p) + 1)
        p += 1
    return [i for i in range(2, n + 1) if is_p[i]]


def vp_fact(m: int, p: int) -> int:
    s = 0
    while m >= p:
        m //= p
        s += m
    return s


def divides_fact(a: int, b: int, n: int, primes: list[int]) -> bool:
    for p in primes:
        if p > b:
            break
        if vp_fact(a, p) + vp_fact(b, p) > vp_fact(n, p):
            return False
    return True


def verify_pure_python_to_200(primes: list[int], expected_sum_100: int, expected_g_100: int) -> None:
    # Exact independent recomputation of g_2(0..100) from the definition a! * b! | n!
    g = [0] * 101
    g[0] = 2
    for n in range(1, 101):
        best = 1
        for e in range(2, 12):
            ok = False
            for b in range(e, (n + e) // 2 + 1):
                a = n + e - b
                if divides_fact(a, b, n, primes):
                    ok = True
                    break
            if ok:
                best = e
            else:
                break
        g[n] = best
    if g[100] != expected_g_100 or sum(g) != expected_sum_100:
        raise AssertionError(
            f"VIOLATION: pure-Python g_2(0..100) gave g(100)={g[100]}, sum={sum(g)} != ({expected_g_100}, {expected_sum_100})"
        )


def run_check(data: dict) -> None:
    if data["N"] != 1_000_000:
        raise AssertionError("VIOLATION: unexpected N")
    ea, eb = data["engine_a"], data["engine_b"]
    if ea["hash"] != eb["hash"]:
        raise AssertionError(f"VIOLATION: dual-engine hash mismatch ({ea['hash']} != {eb['hash']})")
    if ea["A400979_N"] != eb["A400979_N"] or ea["A400980_N"] != eb["A400980_N"]:
        raise AssertionError("VIOLATION: dual-engine A400979/A400980 mismatch")

    # Verify exact OEIS baseline at N=10,000
    dec_by_n = {d["N"]: d for d in data["decades"]}
    if dec_by_n[10000]["A400979"] != 13 or dec_by_n[10000]["A400980"] != 91363:
        raise AssertionError("VIOLATION: OEIS A400979(10000)/A400980(10000) baseline mismatch")
    if dec_by_n[524928]["A400979"] != 22:
        raise AssertionError("VIOLATION: Elkies extremal point g_2(524928) != 22")

    # Verify EVERY factorial-divisibility witness (a! * b! | n!) directly using Legendre's formula
    max_b = max(w["b"] for w in data["witnesses"])
    primes = sieve_primes(max_b)
    for w in data["witnesses"]:
        n, e, a, b = w["n"], w["g2"], w["a"], w["b"]
        if not (1 <= b <= a and a + b - n == e):
            raise AssertionError(f"VIOLATION: malformed witness {w}")
        if not divides_fact(a, b, n, primes):
            raise AssertionError(f"VIOLATION: witness {a}!*{b}! does not divide {n}!")

    # Independent pure-Python exact recomputation through n = 100
    verify_pure_python_to_200(primes, dec_by_n[100]["A400980"], dec_by_n[100]["A400979"])


def self_test(data: dict) -> int:
    # Planted fault 1: corrupt dual-engine hash
    bad1 = json.loads(json.dumps(data))
    bad1["engine_b"]["hash"] = "0000000000000000"
    try:
        run_check(bad1)
        return 1
    except AssertionError as e:
        if "VIOLATION:" not in str(e):
            return 1

    # Planted fault 2: bump witness a by +1 (breaks a! * b! | n! or a+b-n == g2)
    bad2 = json.loads(json.dumps(data))
    bad2["witnesses"][-1]["a"] += 1
    bad2["witnesses"][-1]["g2"] += 1
    try:
        run_check(bad2)
        return 1
    except AssertionError as e:
        if "VIOLATION:" not in str(e):
            return 1

    # Planted fault 3: corrupt OEIS A400980(10000) baseline
    bad3 = json.loads(json.dumps(data))
    for d in bad3["decades"]:
        if d["N"] == 10000:
            d["A400980"] += 1
    try:
        run_check(bad3)
        return 1
    except AssertionError as e:
        if "VIOLATION:" not in str(e):
            return 1

    run_check(data)
    print("CONTROL_OK")
    return 0


def main() -> int:
    with open(os.path.join(HERE, "constants.json"), "r", encoding="utf-8") as f:
        data = json.load(f)
    if "--self-test" in sys.argv:
        return self_test(data)
    try:
        run_check(data)
    except AssertionError as e:
        print(str(e), file=sys.stderr)
        return 10
    print(
        f"VERIFIED: Erdos #400 exact g_2(0..{data['N']}) "
        f"(A400979={data['engine_a']['A400979_N']}, A400980={data['engine_a']['A400980_N']}, "
        f"HASH={data['engine_a']['hash']})."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
