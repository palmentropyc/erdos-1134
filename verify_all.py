#!/usr/bin/env python3
"""Primary verification script for Erdős Problem #1134 Theorems 1, 2, and 3.

Pure Python 3 standard library only. No assert statements; all checks raise
SystemExit(1) on failure. Includes positive controls and negative controls.
"""

import collections
import itertools
import math
import sys
import time


def check(cond, msg):
    if not cond:
        print(f"FAIL: {msg}", file=sys.stderr)
        raise SystemExit(1)


def solve_sigma(slopes):
    """Solve sum_i a_i^(-sigma) = 1 for sigma > 0 by bisection."""
    if len(slopes) < 2:
        raise ValueError("Need at least two slopes > 1")
    lo, hi = 0.0, 1.0
    while sum(a ** (-hi) for a in slopes) > 1.0:
        hi *= 2.0
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if sum(a ** (-mid) for a in slopes) > 1.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def count_multiset_dfs(funcs, seeds, x):
    """Count |<F:S>^# cap [0, x]| by explicit DFS enumeration of all words."""
    total = 0
    stack = []
    for s in seeds:
        if s <= x:
            stack.append(s)
    while stack:
        val = stack.pop()
        total += 1
        for a, b in funcs:
            nxt = a * val + b
            if nxt <= x + 1e-12:
                stack.append(nxt)
    return total


def test_theorem_1():
    print("=== Theorem 1: Sharp Multiset Upper Bound (ST26 Remark 3) ===")

    # Positive control 1: Equal slopes a_1 = a_2 = 2, exact equality at y = 2^k
    for n, a in [(2, 2.0), (3, 3.0), (4, 2.0)]:
        slopes = [a] * n
        sigma = solve_sigma(slopes)
        gamma = max(slopes)
        funcs = [(a, 0.0)] * n
        for k in range(0, 7):
            y = a ** k
            exact_N = count_multiset_dfs(funcs, [1.0], y)
            formula_U = (gamma ** sigma) / (n - 1) * (y ** sigma) - 1.0 / (n - 1)
            expected = (n ** (k + 1) - 1) // (n - 1)
            check(exact_N == expected, f"Equal-slope N({y}) mismatch: {exact_N} != {expected}")
            check(abs(exact_N - formula_U) < 1e-9,
                  f"Equal-slope sharpness failed at n={n}, a={a}, k={k}: {exact_N} vs {formula_U}")

    # Positive control 2: Diverse systems including #1134 slopes, irrational slopes, multi-seed S
    cases = [
        ("Erdos #1134 slopes", [(2.0, 1.0), (3.0, 1.0), (6.0, 1.0)], [1.0], [10.0, 50.0, 200.0, 1000.0]),
        ("Multi-seed {1,2.5,7}", [(2.0, 0.5), (3.0, 2.0), (5.0, 0.0)], [1.0, 2.5, 7.0], [15.0, 100.0, 500.0]),
        ("Irrational slopes", [(math.sqrt(2.0), 0.3), (math.sqrt(3.0), 0.7), (2.0, 1.1)], [1.0], [10.0, 30.0, 80.0]),
        ("Rank-1 {2,4,4}", [(2.0, 1.0), (4.0, 0.0), (4.0, 1.0)], [1.0, 3.0], [20.0, 200.0, 1500.0]),
    ]
    for name, funcs, seeds, xs in cases:
        slopes = [a for a, _ in funcs]
        n = len(slopes)
        sigma = solve_sigma(slopes)
        gamma = max(slopes)
        for x in xs:
            m_val = count_multiset_dfs(funcs, seeds, x)
            active = [s for s in seeds if s <= x]
            ub = (gamma ** sigma) / (n - 1) * sum(s ** (-sigma) for s in active) * (x ** sigma) - len(active) / (n - 1)
            check(m_val <= ub + 1e-9, f"Thm 1 UB violated for {name} at x={x}: {m_val} > {ub}")
            # Also check ST26 Theorem 2 lower bound holds when x >= s + beta/(delta-1)
            delta = min(slopes)
            beta = max(b for _, b in funcs)
            lb_terms = [((s * (delta - 1.0) + beta) ** (-sigma)) for s in seeds if x * (delta - 1.0) >= s * (delta - 1.0) + beta]
            lb = ((delta - 1.0) / gamma) ** sigma * sum(lb_terms) * (x ** sigma)
            check(m_val + 1e-9 >= lb, f"ST26 Thm 2 LB violated for {name} at x={x}: {m_val} < {lb}")

    # Negative control 1A: Decreasing C below gamma^sigma/(n-1) violates bound on equal-slope system
    # For n=2, a=2, gamma^sigma/(n-1) = 2. Using C = 1.99 must fail at y = 2^8 = 256.
    y_neg = 256.0
    exact_neg = count_multiset_dfs([(2.0, 0.0), (2.0, 0.0)], [1.0], y_neg)
    bad_ub = 1.99 * y_neg - 1.0
    check(exact_neg > bad_ub, "Negative control 1A failed: C=1.99 unexpectedly bounded N(256)")

    # Negative control 1B: n=1 has sigma=0 and logarithmic growth, NOT O(x^0) = O(1)
    m_n1 = count_multiset_dfs([(2.0, 0.0)], [1.0], 1024.0)
    check(m_n1 == 11 and m_n1 > 10, "Negative control 1B failed: n=1 did not exhibit logarithmic growth")
    print("  PASS: Theorem 1 positive and negative controls verified.")


def check_freeness_exhaustive(funcs, max_len):
    """Return number of collisions among all words of length 1..max_len."""
    seen = {}
    collisions = 0
    k = len(funcs)
    for L in range(1, max_len + 1):
        for w in itertools.product(range(k), repeat=L):
            a, b = 1, 0
            for idx in w:
                ai, bi = funcs[idx]
                a, b = ai * a, ai * b + bi
            if (a, b) in seen:
                collisions += 1
            else:
                seen[(a, b)] = w
    return len(seen), collisions


def orbit_distinct_and_slope_max(funcs, s, x):
    """Enumerate all words with f_w(s) <= x; return (distinct_count, max_distinct_at_one_slope)."""
    distinct_vals = set()
    by_slope = collections.defaultdict(set)
    # State: (val, slope)
    stack = [(s, 1)]
    while stack:
        val, slope = stack.pop()
        if val <= x:
            distinct_vals.add(val)
            by_slope[slope].add(val)
            for a, b in funcs:
                nxt = a * val + b
                if nxt <= x:
                    stack.append((nxt, slope * a))
    max_single = max(len(v) for v in by_slope.values()) if by_slope else 0
    return len(distinct_vals), max_single


def test_theorem_2():
    print("=== Theorem 2: Multiplicative-Rank Lower Bounds for Free Systems ===")

    # Positive control 2A: Rank-1 non-covering Klarner tuples of {2,4,4} from ST26 eq. (18)
    f1 = [(2, 1), (4, 0), (4, 1)]  # (1, 0, 1): f3(Z) subset f1(Z), misses 4Z+2
    f2 = [(2, 0), (4, 2), (4, 3)]  # (0, 2, 3): f2(Z) subset f1(Z), misses 4Z+1
    for name, funcs, expected_denom in [("F1={2x+1,4x,4x+1}", f1, 16.0), ("F2={2x,4x+2,4x+3}", f2, 32.0)]:
        n_words, coll = check_freeness_exhaustive(funcs, 7)
        check(coll == 0, f"{name} unexpectedly had {coll} collisions up to length 7")
        # Verify non-covering mod 4
        imgs = [set((a * z + b) % 4 for z in range(4)) for a, b in funcs]
        union_mod4 = set().union(*imgs)
        check(len(union_mod4) < 4, f"{name} should miss a residue class mod 4")
        # Verify Theorem 2(1) explicit lower bound on BOTH distinct count and single-slope count
        for x in [200, 1000, 5000, 20000]:
            dist_cnt, single_max = orbit_distinct_and_slope_max(funcs, 1, x)
            lb = x / expected_denom
            check(single_max >= lb, f"{name} single-slope {single_max} < Thm 2(1) LB {lb} at x={x}")
            check(dist_cnt >= single_max, f"{name} distinct < single-slope at x={x}")
        print(f"  {name}: free (0 collisions in {n_words} words), non-covering mod 4, x=20000 -> distinct={dist_cnt}, single_slope={single_max} >= {20000/expected_denom:.1f}")

    # Positive control 2B: Rank-2 Klarner triples of {2,3,6} from ST26 eq. (17)
    # Basis g1=2, g2=3, so A_{i,1} = v_2(a_i), A_{i,2} = v_3(a_i):
    # a=(2,3,6) -> A_{.,1} = (1,0,1), A_{.,2} = (0,1,1); sigma=1, p=(1/2, 1/3, 1/6)
    klarner_236 = [
        ("K1={2x,3x+2,6x+3}", [(2, 0), (3, 2), (6, 3)]),
        ("K2={2x+1,3x,6x+2}", [(2, 1), (3, 0), (6, 2)]),
    ]
    p_236 = [0.5, 1.0 / 3.0, 1.0 / 6.0]
    a_236 = [2.0, 3.0, 6.0]
    mu_236 = sum(p * math.log(a) for p, a in zip(p_236, a_236))
    A1_236 = [1.0, 0.0, 1.0]  # exponent of g1=2; g2=3 has ceil(log 6 / log 3) = 2
    alpha1 = sum(p * c for p, c in zip(p_236, A1_236))
    sig1 = math.sqrt(sum(p * (c - (alpha1 / mu_236) * math.log(a)) ** 2 for p, c, a in zip(p_236, A1_236, a_236)))
    g2_mult = math.ceil(math.log(6.0) / math.log(3.0))  # = 2
    for name, funcs in klarner_236:
        _, coll = check_freeness_exhaustive(funcs, 7)
        check(coll == 0, f"{name} unexpectedly had {coll} collisions")
        beta = max(b for _, b in funcs)
        kappa = 1.0 + beta / (2.0 - 1.0)
        for x in [2000, 10000, 50000]:
            M = x / kappa
            R1 = sig1 * math.sqrt(2.0 / mu_236 * math.log(M)) + abs(alpha1) / mu_236 * math.log(6.0)
            lb = x / (2.0 * 6.0 * kappa * g2_mult * (2.0 * R1 + 1.0))
            dist_cnt, single_max = orbit_distinct_and_slope_max(funcs, 1, x)
            check(single_max >= lb, f"{name} single-slope {single_max} < Thm 2(2) LB {lb:.2f} at x={x}")
        print(f"  {name}: x=50000 -> distinct={dist_cnt}, single_slope={single_max} >= Thm 2(2) LB {lb:.2f}")

    # Positive control 2C: 4-map Rank-2 system (n=4, r=2, sigma > 1)
    # Use slopes {2, 3, 4, 6} with Ping-Pong disjoint intervals on (-1, 0):
    # Actually build free 4-map system by Ping-Pong on (-1, 0) with slopes {2, 6, 12, 12}:
    # 1/2 + 1/6 + 1/12 + 1/12 = 5/6 < 1, so sigma < 1, still r = 2, n = 4!
    # Check intervals on (-1, 0):
    # f1(x)=2x+1 -> f1^-1(-1,0) = (-1, -1/2)
    # f2(x)=6x+2 -> f2^-1(-1,0) = (-1/2, -1/3)
    # f3(x)=12x+3 -> f3^-1(-1,0) = (-1/3, -1/4)
    # f4(x)=12x+2 -> f4^-1(-1,0) = (-1/4, -1/6)
    # All 4 intervals are pairwise disjoint subintervals of (-1, 0)!
    f4_rank2 = [(2, 1), (6, 2), (12, 3), (12, 2)]
    _, coll4 = check_freeness_exhaustive(f4_rank2, 6)
    check(coll4 == 0, f"4-map rank-2 system had {coll4} collisions")
    slopes4 = [2.0, 6.0, 12.0, 12.0]
    sig4 = solve_sigma(slopes4)
    p4 = [a ** (-sig4) for a in slopes4]
    mu4 = sum(p * math.log(a) for p, a in zip(p4, slopes4))
    A1_4 = [1.0, 1.0, 2.0, 2.0]  # v_2(a_i); g2=3 has ceil(log 12 / log 3) = 3
    al1_4 = sum(p * c for p, c in zip(p4, A1_4))
    s1_4 = math.sqrt(sum(p * (c - (al1_4 / mu4) * math.log(a)) ** 2 for p, c, a in zip(p4, A1_4, slopes4)))
    kappa4 = 1.0 + 3.0 / 1.0
    g2_m4 = math.ceil(math.log(12.0) / math.log(3.0))
    x4 = 50000
    M4 = x4 / kappa4
    R1_4 = s1_4 * math.sqrt(2.0 / mu4 * math.log(M4)) + abs(al1_4) / mu4 * math.log(12.0)
    lb4 = (x4 ** sig4) / (2.0 * ((12.0 * kappa4) ** sig4) * g2_m4 * (2.0 * R1_4 + 1.0))
    d4, sm4 = orbit_distinct_and_slope_max(f4_rank2, 1, x4)
    check(sm4 >= lb4, f"4-map rank-2 single-slope {sm4} < LB {lb4:.2f}")
    print(f"  4-map rank-2 {{2,6,12,12}} (sigma={sig4:.5f}): x={x4} -> distinct={d4}, single_slope={sm4} >= {lb4:.2f}")

    # Negative control 2D: Non-free systems MUST fail freeness check
    _, coll_1134 = check_freeness_exhaustive([(2, 1), (3, 1), (6, 1)], 4)
    check(coll_1134 > 0, "Negative control 2D-1 failed: {2x+1,3x+1,6x+1} must have collision f6 o f2 = f2^2 o f3")
    _, coll_bad = check_freeness_exhaustive([(2, 0), (4, 1), (4, 2)], 3)
    check(coll_bad > 0, "Negative control 2D-2 failed: {2x,4x+1,4x+2} must have collision f1 o f2 = f3 o f1")
    print("  PASS: Theorem 2 positive and negative controls verified.")


def test_theorem_3():
    print("=== Theorem 3: Improved Explicit Lower Bound for Erdős #1134 ===")

    # Step 1: Verify exact bracket on t and all numerical inequalities in proof
    g = lambda s: (1.0 - 2.0 ** (-s)) * (1.0 - 6.0 ** (-s)) - 3.0 ** (-s)
    check(g(0.9005) < 0.0 and g(0.9006) > 0.0, "Bracket 0.9005 < t < 0.9006 failed")
    lo, hi = 0.9005, 0.9006
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if g(mid) < 0.0:
            lo = mid
        else:
            hi = mid
    t = 0.5 * (lo + hi)

    p02 = (2.0 ** (-t)) * (1.0 - 6.0 ** (-t))
    p03 = 3.0 ** (-t)
    p06 = 6.0 ** (-t)
    p22 = 2.0 ** (-t)
    p23 = 1.0 - 2.0 ** (-t)
    check(abs((p02 + p03 + p06) - 1.0) < 1e-14, "Row 0 probabilities do not sum to 1")
    check(abs((p22 + p23) - 1.0) < 1e-14, "Row 2 probabilities do not sum to 1")
    check(abs(p23 - (3.0 ** (-t)) / (1.0 - 6.0 ** (-t))) < 1e-14, "Doob h-transform p23 mismatch")

    ln2, ln3, ln6 = math.log(2.0), math.log(3.0), math.log(6.0)
    mu0 = p02 * ln2 + p03 * ln3 + p06 * ln6
    mu2 = p22 * ln2 + p23 * ln3
    check(mu0 > mu2 > 0.881, f"mu_min check failed: mu0={mu0}, mu2={mu2}")

    denom = mu0 * p23 + mu2 * p02
    beta = p23 / denom
    h = (mu0 * p23 - mu2 * (p03 + p06)) / denom
    # Check Poisson zero-drift equations
    drift0 = p02 * (-beta * ln2 + h) + p03 * (1.0 - beta * ln3) + p06 * (1.0 - beta * ln6)
    drift2 = p22 * (-beta * ln2) + p23 * (1.0 - beta * ln3 - h)
    check(abs(drift0) < 1e-14 and abs(drift2) < 1e-14, f"Poisson drift nonzero: {drift0}, {drift2}")
    check(0.532 < beta < 0.54 and abs(h) < 0.02, f"beta/h bounds failed: beta={beta}, h={h}")

    v0 = p02 * (-beta * ln2 + h) ** 2 + p03 * (1.0 - beta * ln3) ** 2 + p06 * (1.0 - beta * ln6) ** 2
    v2 = p22 * (-beta * ln2) ** 2 + p23 * (1.0 - beta * ln3 - h) ** 2
    check(v0 < v2 < 0.158, f"Variance bounds failed: v0={v0}, v2={v2}")
    check(v2 / mu2 < 0.18, f"v2/mu2 bound failed: {v2 / mu2}")
    check(12.0 ** (-0.9006) > 0.1066, "12^(-0.9006) > 0.1066 failed")
    check(math.sqrt(math.log(13.0)) > 1.601, "sqrt(log 13) > 1.601 failed")
    check(math.sqrt(math.log(2.0)) > 0.832, "sqrt(log 2) > 0.832 failed")
    check(0.0710 / 10.1 > 1.0 / 150.0, "Final constant 0.0710/10.1 > 1/150 failed")

    # Step 2: Verify Unique-Canonical-Word-Per-Slope Lemma and phi(w) intervals up to slope 10000
    # Generate canonical words w = (a_1, ..., a_L) avoiding (6, 2) by appending on the right:
    # State = (m_w, c_w, last_right_letter)
    max_slope_check = 10000
    seen_mc = set()
    stack = [(1, 0, 0)]  # empty word
    count_canon = 0
    while stack:
        m, c, last = stack.pop()
        count_canon += 1
        check((m, c) not in seen_mc, f"Duplicate (m, c) = ({m}, {c}) among canonical words!")
        seen_mc.add((m, c))
        check(0 <= c < m, f"c out of range [0, m): ({m}, {c})")
        if m >= 3:
            phi = c / m
            if last == 6:
                check(1.0 / 6.0 - 1e-15 <= phi < 1.0 / 3.0, f"last=6 phi={phi} out of [1/6, 1/3)")
            elif last == 3:
                check(1.0 / 3.0 - 1e-15 <= phi < 2.0 / 3.0, f"last=3 phi={phi} out of [1/3, 2/3)")
            elif last == 2:
                check(2.0 / 3.0 - 1e-15 <= phi < 1.0, f"last=2 phi={phi} out of [2/3, 1)")
        for a in (2, 3, 6):
            if last == 6 and a == 2:
                continue  # forbidden (6, 2)
            nm = m * a
            if nm <= max_slope_check:
                nc = m + c  # f_{u . a}(x) = f_u(a x + 1) = (a m) x + (m + c)
                stack.append((nm, nc, a))
    print(f"  Canonical injectivity & phi intervals verified on all {count_canon} words with slope <= {max_slope_check}.")

    # Step 3: Exact stopping-time Markov chain verification over all stopped paths W_M
    v_state = {0: 1.0, 2: 1.0 - 6.0 ** (-t)}
    h_state = {0: 0.0, 2: h}
    for M in [10.0, 25.0, 50.0, 100.0, 250.0, 500.0]:
        thresh = M / 6.0
        # Enumerate all stopped paths b = (b_1, ..., b_tau) avoiding (2, 6)
        prob_sum = 0.0
        e_tau = 0.0
        e_M = 0.0
        e_M2 = 0.0
        prob_good = 0.0
        good_count = 0
        good_slopes = set()
        # Stack entries: (slope, e3, state, prob, depth)
        st = [(1, 0, 0, 1.0, 0)]
        while st:
            sl, e3, state, pr, dep = st.pop()
            if dep > 0 and sl > thresh:
                # Stopped path! Verify telescoping probability identity (3)
                expected_pr = (sl ** (-t)) * v_state[state]
                check(abs(pr - expected_pr) < 1e-12 * max(1.0, expected_pr),
                      f"Telescoping prob mismatch at M={M}: {pr} vs {expected_pr}")
                check(M / 6.0 < sl <= M + 1e-9, f"Stopped slope {sl} out of (M/6, M]")
                M_val = e3 - beta * math.log(sl) + h_state[state]
                prob_sum += pr
                e_tau += pr * dep
                e_M += pr * M_val
                e_M2 += pr * (M_val ** 2)
                if M_val * M_val <= 0.54 * math.log(M):
                    prob_good += pr
                    good_count += 1
                    good_slopes.add(sl)
                continue
            if state == 0:
                trans = [(2, 2, p02), (3, 0, p03), (6, 0, p06)]
            else:
                trans = [(2, 2, p22), (3, 0, p23)]
            for b, nstate, tpr in trans:
                ne3 = e3 + (1 if b in (3, 6) else 0)
                st.append((sl * b, ne3, nstate, pr * tpr, dep + 1))
        check(abs(prob_sum - 1.0) < 1e-12, f"Total stopped prob != 1 at M={M}: {prob_sum}")
        check(abs(e_M) < 1e-11, f"E[M_tau] != 0 at M={M}: {e_M}")
        check(e_tau <= math.log(M) / mu2 + 1e-11, f"E[tau] bound violated at M={M}")
        check(e_M2 <= v2 * e_tau + 1e-11, f"Wald 2nd bound violated at M={M}: {e_M2} > {v2 * e_tau}")
        check(e_M2 < 0.18 * math.log(M), f"E[M_tau^2] < 0.18 log M violated at M={M}")
        check(prob_good > 2.0 / 3.0, f"Markov P(E) > 2/3 failed at M={M}: {prob_good}")
        N_eq = int(2 * M)
        check(len(good_slopes) < 10.1 * math.sqrt(math.log(N_eq)), f"|M_E| bound failed at M={M}")
    print("  Exact Doob h-transform, martingale E[M_tau]=0, Wald variance, and Markov P(E)>2/3 verified up to M=500.")

    # Step 4: Verify D(N) and single-slope canonical witness up to N = 200,000
    N_max = 200000
    # Generate all canonical words w with f_w(1) <= N_max by applying maps on the LEFT (b_1, b_2, ...)
    # State: (val, slope, last_applied_op) where (2, 6) forbidden
    A_set = set()
    slope_counts = collections.Counter()
    stack = [(1, 1, 0)]
    while stack:
        val, sl, last = stack.pop()
        A_set.add(val)
        slope_counts[sl] += 1
        y2 = 2 * val + 1
        if y2 <= N_max:
            stack.append((y2, sl * 2, 2))
        y3 = 3 * val + 1
        if y3 <= N_max:
            stack.append((y3, sl * 3, 3))
        if last != 2:
            y6 = 6 * val + 1
            if y6 <= N_max:
                stack.append((y6, sl * 6, 6))

    # Check every small N in [2, 100] and checkpoints up to 200,000
    sorted_A = sorted(A_set)
    idx = 0
    for N in range(2, 101):
        while idx < len(sorted_A) and sorted_A[idx] <= N:
            idx += 1
        lb = (N ** t) / (150.0 * math.sqrt(math.log(N)))
        check(idx >= lb, f"Small N={N}: D(N)={idx} < {lb}")

    for N in [13, 50, 100, 1000, 10000, 50000, 200000]:
        DN = sum(1 for a in sorted_A if a <= N)
        # Canonical words of slope m in (N/12, N/2] ALL have f_w(1) < 2m <= N!
        best_single = max(cnt for sl, cnt in slope_counts.items() if N / 12.0 < sl <= N / 2.0)
        lb = (N ** t) / (150.0 * math.sqrt(math.log(N)))
        check(best_single >= lb, f"Single-slope witness failed at N={N}: {best_single} < {lb}")
        check(DN >= best_single, f"D(N) < single-slope witness at N={N}")
        print(f"  N={N:7d}: D(N)={DN:6d}, best_single_slope={best_single:5d} >= Thm 3 LB {lb:8.2f}")

    # Negative control 3A: Removing (6,2) exclusion breaks phi-disjointness and slope injectivity at slope 12
    # f_6(f_2(x)) = 12x + 7 and f_2(f_2(f_3(x))) = 12x + 7 both have slope 12 and c = 7 (phi = 7/12)
    f62 = (6 * 2, 6 * 1 + 1)
    f223 = (2 * 2 * 3, 2 * (2 * 1 + 1) + 1)
    check(f62 == f223 == (12, 7), "Negative control 3A failed: expected f6 o f2 == f2^2 o f3 == 12x+7")

    # Negative control 3B: Perturbing h by +0.5 breaks martingale condition E[M_tau] = 0 at M = 50
    h_bad = {0: 0.0, 2: h + 0.5}
    e_M_bad = 0.0
    st = [(1, 0, 0, 1.0, 0)]
    while st:
        sl, e3, state, pr, dep = st.pop()
        if dep > 0 and sl > 50.0 / 6.0:
            e_M_bad += pr * (e3 - beta * math.log(sl) + h_bad[state])
            continue
        trans = [(2, 2, p02), (3, 0, p03), (6, 0, p06)] if state == 0 else [(2, 2, p22), (3, 0, p23)]
        for b, nstate, tpr in trans:
            st.append((sl * b, e3 + (1 if b in (3, 6) else 0), nstate, pr * tpr, dep + 1))
    check(abs(e_M_bad) > 0.1, f"Negative control 3B failed: perturbed h still gave E[M_tau]={e_M_bad}")
    print("  PASS: Theorem 3 positive and negative controls verified.")


def main():
    t0 = time.time()
    test_theorem_1()
    test_theorem_2()
    test_theorem_3()
    print(f"\nALL PRIMARY VERIFICATIONS PASSED in {time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()
