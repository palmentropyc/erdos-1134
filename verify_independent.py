#!/usr/bin/env python3
"""Independent verification script for Erdős Problem #1134 Theorems 1, 2, and 3.

Uses completely separate algorithms and exact arithmetic (fractions.Fraction,
decimal.Decimal at 50-digit precision, memoized recursion, bottom-up integer
membership sieve, and 2-variable exponent DP up to N = 10^18).
Pure Python 3 standard library only. Zero assert statements.
"""

import decimal
import fractions
import functools
import math
import sys
import time


def require(ok, msg):
    if not ok:
        print(f"INDEPENDENT CHECK FAILED: {msg}", file=sys.stderr)
        raise SystemExit(1)


def independent_test_theorem_1():
    print("=== Independent Check 1 (Memoized Recursion & Exact Fractions) ===")

    # Exact recursive computation of N(y) for rational slopes using Fraction
    def exact_N_recursive(slopes_frac, y_frac):
        @functools.lru_cache(maxsize=None)
        def rec(val):
            if val < 1:
                return 0
            tot = 1
            for a in slopes_frac:
                tot += rec(val / a)
            return tot
        return rec(y_frac)

    # Check exact equality for a_1 = ... = a_n = 3/2 (n=3) and a_i = 2 (n=2)
    for n, a_fr in [(2, fractions.Fraction(2, 1)), (3, fractions.Fraction(3, 2))]:
        slopes = [a_fr] * n
        sigma = math.log(n) / math.log(float(a_fr))
        gamma = float(a_fr)
        for k in range(0, 7):
            y_fr = a_fr ** k
            n_val = exact_N_recursive(tuple(slopes), y_fr)
            u_val = (gamma ** sigma) / (n - 1) * (float(y_fr) ** sigma) - 1.0 / (n - 1)
            require(abs(n_val - u_val) < 1e-9, f"Sharpness failed for a={a_fr}, k={k}")

    # Check mixed rational slopes {2, 3, 6} (sigma = 1) and {3/2, 2, 5}
    for slopes_fr, ys in [
        ((fractions.Fraction(2), fractions.Fraction(3), fractions.Fraction(6)), [1, 6, 36, 100, 300]),
        ((fractions.Fraction(3, 2), fractions.Fraction(2), fractions.Fraction(5)), [1, 5, 20, 60]),
    ]:
        n = len(slopes_fr)
        lo, hi = 0.0, 5.0
        for _ in range(120):
            mid = 0.5 * (lo + hi)
            if sum(float(a) ** (-mid) for a in slopes_fr) > 1.0:
                lo = mid
            else:
                hi = mid
        sigma = 0.5 * (lo + hi)
        gamma = max(float(a) for a in slopes_fr)
        for y in ys:
            y_fr = fractions.Fraction(y)
            n_val = exact_N_recursive(slopes_fr, y_fr)
            u_val = (gamma ** sigma) / (n - 1) * (y ** sigma) - 1.0 / (n - 1)
            require(n_val <= u_val + 1e-9, f"N({y})={n_val} > U({y})={u_val}")

    # Negative control: dropping the -1/(n-1) subtraction breaks the induction step at y = delta
    # Because 1 + sum C (y/a_i)^sigma = 1 + C y^sigma > C y^sigma!
    # Also verify directly that C = 1/(n-1) (omitting gamma^sigma) fails for {2, 3, 6} at y = 100.
    n_100 = exact_N_recursive((fractions.Fraction(2), fractions.Fraction(3), fractions.Fraction(6)), fractions.Fraction(100))
    bad_ub_100 = (1.0 / 2.0) * 100.0
    require(n_100 > bad_ub_100, f"Negative control failed: N(100)={n_100} should exceed {bad_ub_100}")
    print("  PASS: Independent Theorem 1 checks and negative control succeeded.")


def independent_test_theorem_2():
    print("=== Independent Check 2 (Exact Fraction Ping-Pong & Bottom-Up Sieve) ===")
    F = fractions.Fraction

    # Exact Fraction Ping-Pong tiling verification on I = (-1, 0) for F1 and F2
    def verify_ping_pong_tiling(funcs):
        intervals = []
        for a, b in funcs:
            lo = (F(-1) - F(b)) / F(a)
            hi = (F(0) - F(b)) / F(a)
            require(F(-1) <= lo < hi <= F(0), f"Interval ({lo}, {hi}) not inside (-1, 0)")
            intervals.append((lo, hi))
        intervals.sort()
        for idx in range(len(intervals) - 1):
            require(intervals[idx][1] <= intervals[idx + 1][0],
                    f"Intervals overlap: {intervals[idx]} and {intervals[idx+1]}")
        return intervals

    ivs1 = verify_ping_pong_tiling([(2, 1), (4, 0), (4, 1)])
    ivs2 = verify_ping_pong_tiling([(2, 0), (4, 2), (4, 3)])
    # Also verify exact tiling of (-1, 0) for sum 1/a_i = 1
    require(sum(hi - lo for lo, hi in ivs1) == F(1), "F1 does not tile (-1, 0)")
    require(sum(hi - lo for lo, hi in ivs2) == F(1), "F2 does not tile (-1, 0)")

    # Independent bottom-up membership sieve (no tree traversal!) for F1 and F2 up to N = 50,000
    def bottom_up_orbit_count(funcs, N):
        mem = bytearray(N + 1)
        mem[1] = 1
        cnt = 1
        for x in range(2, N + 1):
            for a, b in funcs:
                if x >= b and (x - b) % a == 0:
                    prev = (x - b) // a
                    if prev >= 1 and mem[prev]:
                        mem[x] = 1
                        cnt += 1
                        break
        return cnt

    N_test = 50000
    c1 = bottom_up_orbit_count([(2, 1), (4, 0), (4, 1)], N_test)
    c2 = bottom_up_orbit_count([(2, 0), (4, 2), (4, 3)], N_test)
    require(c1 >= N_test / 16.0, f"F1 sieve count {c1} < {N_test/16.0}")
    require(c2 >= N_test / 32.0, f"F2 sieve count {c2} < {N_test/32.0}")
    print(f"  Bottom-up sieve at N={N_test}: |<F1:1>|={c1} (dens={c1/N_test:.4f} >= 1/16), |<F2:1>|={c2} (dens={c2/N_test:.4f} >= 1/32)")

    # Exact 1D slope DP for {2, 4, 4}: W(k) = number of words of slope 2^k
    # W(0)=1, W(1)=1, W(k) = W(k-1) + 2*W(k-2) => closed form (2^(k+1) + (-1)^k) / 3
    W = [1, 1]
    for k in range(2, 40):
        W.append(W[k - 1] + 2 * W[k - 2])
    for k in range(4, 35):
        # For M = 2^k, window (M/4, M] contains slopes 2^(k-1) and 2^k; single slope 2^k has W[k] words
        x1 = 2.0 * (2 ** k)  # kappa=2 for F1
        require(W[k] >= x1 / 16.0, f"Rank-1 DP single-slope failed at k={k}")

    # Negative control: rank-2 slopes {2, 3, 6} do NOT have O(1) distinct slopes in (M/6, M]!
    # Count distinct slopes 2^a 3^b in (M/6, M] for M = 10^3, 10^6, 10^9 and verify logarithmic growth.
    counts_r2 = []
    for exp10 in [3, 6, 9]:
        M = 10 ** exp10
        sl_cnt = 0
        b = 0
        while 3 ** b <= M:
            a = 0
            while (2 ** a) * (3 ** b) <= M:
                if (2 ** a) * (3 ** b) > M / 6.0:
                    sl_cnt += 1
                a += 1
            b += 1
        counts_r2.append(sl_cnt)
    require(counts_r2[0] < counts_r2[1] < counts_r2[2] and counts_r2[2] > 40,
            f"Negative control failed: rank-2 slope window count did not grow: {counts_r2}")
    print(f"  Negative control passed: rank-2 slopes in (M/6, M] grow as {counts_r2} (not O(1)).")
    print("  PASS: Independent Theorem 2 checks and negative control succeeded.")


def independent_test_theorem_3():
    print("=== Independent Check 3 (50-Digit Decimal, Bottom-Up Sieve, Exponent DP to 10^18) ===")

    # 1. 50-digit high-precision Decimal verification of EVERY numerical inequality in Theorem 3
    ctx = decimal.Context(prec=60)
    D = ctx.create_decimal

    def dpow(base_str, exp_dec):
        return ctx.exp(exp_dec * ctx.ln(D(base_str)))

    def dg(s):
        return (D(1) - dpow("2", -s)) * (D(1) - dpow("6", -s)) - dpow("3", -s)

    require(dg(D("0.9005")) < 0, "50-digit g(0.9005) < 0 failed")
    require(dg(D("0.9006")) > 0, "50-digit g(0.9006) > 0 failed")
    lo, hi = D("0.9005"), D("0.9006")
    for _ in range(180):
        mid = (lo + hi) / D(2)
        if dg(mid) < 0:
            lo = mid
        else:
            hi = mid
    t = (lo + hi) / D(2)

    ln2, ln3, ln6 = ctx.ln(D(2)), ctx.ln(D(3)), ctx.ln(D(6))
    p02 = dpow("2", -t) * (D(1) - dpow("6", -t))
    p03 = dpow("3", -t)
    p06 = dpow("6", -t)
    p22 = dpow("2", -t)
    p23 = D(1) - dpow("2", -t)
    mu0 = p02 * ln2 + p03 * ln3 + p06 * ln6
    mu2 = p22 * ln2 + p23 * ln3
    denom = mu0 * p23 + mu2 * p02
    beta = p23 / denom
    h = (mu0 * p23 - mu2 * (p03 + p06)) / denom
    v0 = p02 * (-beta * ln2 + h) ** 2 + p03 * (D(1) - beta * ln3) ** 2 + p06 * (D(1) - beta * ln6) ** 2
    v2 = p22 * (-beta * ln2) ** 2 + p23 * (D(1) - beta * ln3 - h) ** 2

    require(mu0 > mu2 and mu2 > D("0.881"), "50-digit mu_min > 0.881 failed")
    require(D("0.532") < beta < D("0.54"), "50-digit beta bracket failed")
    require(abs(h) < D("0.02"), "50-digit |h| < 0.02 failed")
    require(v0 < v2 and v2 < D("0.158"), "50-digit v_max < 0.158 failed")
    require(v2 / mu2 < D("0.18"), "50-digit v2/mu2 < 0.18 failed")
    require(dpow("12", -D("0.9006")) > D("0.1066"), "50-digit 12^(-0.9006) > 0.1066 failed")
    require(ctx.sqrt(ctx.ln(D(13))) > D("1.601"), "50-digit sqrt(log 13) > 1.601 failed")
    require(ctx.sqrt(ctx.ln(D(2))) > D("0.832"), "50-digit sqrt(log 2) > 0.832 failed")
    require(D("0.0710") / D("10.1") > D(1) / D(150), "50-digit final constant check failed")
    print(f"  50-digit Decimal verified: t = {str(t)[:22]}..., v2/mu2 = {str(v2/mu2)[:12]} < 0.18.")

    # 2. Completely independent bottom-up integer sieve for A = <1; 2x+1, 3x+1, 6x+1> up to N = 100,000
    N_sieve = 100000
    in_A = bytearray(N_sieve + 1)
    in_A[1] = 1
    running_D = 1
    t_flt = float(t)
    checkpoints = {10, 100, 1000, 10000, 50000, 100000}
    sieve_vals = {}
    for n in range(2, N_sieve + 1):
        nm1 = n - 1
        found = False
        if nm1 % 2 == 0 and in_A[nm1 // 2]:
            found = True
        elif nm1 % 3 == 0 and in_A[nm1 // 3]:
            found = True
        elif nm1 % 6 == 0 and in_A[nm1 // 6]:
            found = True
        if found:
            in_A[n] = 1
            running_D += 1
        lb = (n ** t_flt) / (150.0 * math.sqrt(math.log(n)))
        require(running_D >= lb, f"Sieve D({n})={running_D} < {lb}")
        if n in checkpoints:
            sieve_vals[n] = running_D
    print(f"  Bottom-up sieve verified D(N) >= N^t/(150*sqrt(log N)) for EVERY N in [2, {N_sieve}]; D(100000)={sieve_vals[100000]}.")

    # 3. Exact 2-variable exponent DP for canonical words of slope 2^a * 3^b up to N = 10^18!
    # C0[a][b] = canonical reversed paths ending in S0 (start, 3, or 6) of slope 2^a 3^b
    # C2[a][b] = canonical reversed paths ending in S2 (last op 2) of slope 2^a 3^b
    # Transitions (avoiding 2 -> 6):
    #   append 2: (C0 + C2) -> C2 at (a+1, b)
    #   append 3: (C0 + C2) -> C0 at (a, b+1)
    #   append 6: C0        -> C0 at (a+1, b+1)
    max_a = 62
    max_b = 40
    C0 = [[0] * (max_b + 1) for _ in range(max_a + 1)]
    C2 = [[0] * (max_b + 1) for _ in range(max_a + 1)]
    C0[0][0] = 1
    for a in range(max_a + 1):
        for b in range(max_b + 1):
            c0 = C0[a][b]
            c2 = C2[a][b]
            tot = c0 + c2
            if tot == 0:
                continue
            if a + 1 <= max_a:
                C2[a + 1][b] += tot
            if b + 1 <= max_b:
                C0[a][b + 1] += tot
            if a + 1 <= max_a and b + 1 <= max_b:
                C0[a + 1][b + 1] += c0

    # Verify exact single-slope canonical count >= N^t / (150 * sqrt(log N)) up to N = 10^18!
    for exp10 in [2, 4, 6, 9, 12, 15, 18]:
        N = 10 ** exp10
        best = 0
        best_ab = None
        for b in range(max_b + 1):
            p3 = 3 ** b
            if p3 > N // 2:
                break
            for a in range(max_a + 1):
                sl = (1 << a) * p3
                if sl > N // 2:
                    break
                if sl * 12 > N:
                    val = C0[a][b] + C2[a][b]
                    if val > best:
                        best = val
                        best_ab = (a, b)
        lb = (N ** t_flt) / (150.0 * math.sqrt(math.log(N)))
        ratio = best / ((N ** t_flt) / math.sqrt(math.log(N)))
        require(best >= lb, f"Exponent DP failed at N=10^{exp10}: {best} < {lb}")
        print(f"  N=10^{exp10:2d}: best_single_slope={best} at 2^{best_ab[0]}*3^{best_ab[1]}, eff_const={ratio:.5f} >= 0.00667")

    # Negative control 3-Ind-A: Corrupted DP (allowing 2 -> 6) overcounts at slope 12 (2^2 * 3^1)
    # True canonical count at slope 12 is C0[2][1] + C2[2][1]:
    # Canonical words of slope 12: (2,2,3), (2,3,2), (3,2,2), (2,6) -> 4 words! (Wait: (6,2) forbidden!)
    # Corrupted DP gives 5 words (includes (6,2) which collides with (2,2,3)).
    canon_12 = C0[2][1] + C2[2][1]
    require(canon_12 == 4, f"Expected 4 canonical words of slope 12, got {canon_12}")
    U = [[0] * 3 for _ in range(4)]
    U[0][0] = 1
    for a in range(4):
        for b in range(3):
            if a + 1 < 4:
                U[a + 1][b] += U[a][b]
            if b + 1 < 3:
                U[a][b + 1] += U[a][b]
            if a + 1 < 4 and b + 1 < 3:
                U[a + 1][b + 1] += U[a][b]
    require(U[2][1] == 5 and U[2][1] > canon_12, "Negative control 3-Ind-A failed: corrupted DP did not overcount")

    # Negative control 3-Ind-B: Inflating constant c0 from 1/150 to 1.0 MUST fail single-slope bound at N=10^18
    N18 = 10 ** 18
    best18 = max(
        C0[a][b] + C2[a][b]
        for b in range(max_b + 1)
        for a in range(max_a + 1)
        if N18 < 12 * (1 << a) * (3 ** b) <= 6 * N18
    )
    bad_lb18 = (N18 ** t_flt) / math.sqrt(math.log(N18))
    require(best18 < bad_lb18, f"Negative control 3-Ind-B failed: c0=1.0 did not fail ({best18} >= {bad_lb18})")
    print("  PASS: Independent Theorem 3 checks and negative controls succeeded.")


def main():
    t0 = time.time()
    independent_test_theorem_1()
    independent_test_theorem_2()
    independent_test_theorem_3()
    print(f"\nALL INDEPENDENT VERIFICATIONS PASSED in {time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()
