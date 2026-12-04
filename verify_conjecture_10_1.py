#!/usr/bin/env python3
"""
Independent symbolic and combinatorial verification of the proof of
Conjecture 10.1 of Alanazi, Kalita, Mahanta, and Saikia (arXiv:2611.38934v1):

    q_{ed}^{ou}(2k) <= p(k) <= q_{od}^{eu}(2k)   for all k >= 1,

with strict inequality q_{ed}^{ou}(2k) < p(k) for k = 2 and all k >= 4
(and hence q_{ed}^{ou}(n) < q_{od}^{eu}(n) for all even n > 6 in Convention (BW)).
"""

import sympy as sp


def generate_partitions(n, max_part=None):
    """Yield all partitions of n in nonincreasing order."""
    if max_part is None:
        max_part = n
    if n == 0:
        yield ()
        return
    for first in range(min(n, max_part), 0, -1):
        for rest in generate_partitions(n - first, first):
            yield (first,) + rest


def is_q_od_eu_bw(part):
    """Non-unitary (no 1s), odd parts distinct, even parts unrestricted, all even > all odd."""
    if any(p == 1 for p in part):
        return False
    odds = [p for p in part if p % 2 == 1]
    evens = [p for p in part if p % 2 == 0]
    if len(odds) != len(set(odds)):
        return False
    if odds and evens and min(evens) <= max(odds):
        return False
    return True


def is_q_ed_ou_bw(part):
    """Non-unitary (no 1s), even parts distinct, odd parts unrestricted, all odd > all even."""
    if any(p == 1 for p in part):
        return False
    odds = [p for p in part if p % 2 == 1]
    evens = [p for p in part if p % 2 == 0]
    if len(evens) != len(set(evens)):
        return False
    if odds and evens and min(odds) <= max(evens):
        return False
    return True


def inv_q_poch_list(M, Nmax):
    """Coefficients of 1 / (x; x)_M up to x^Nmax."""
    dp = [0] * (Nmax + 1)
    dp[0] = 1
    for p in range(1, M + 1):
        for k in range(p, Nmax + 1):
            dp[k] += dp[k - p]
    return dp


def neg_q_poch_list(M, Nmax):
    """Coefficients of (-x; x)_M up to x^Nmax."""
    dp = [0] * (Nmax + 1)
    dp[0] = 1
    for p in range(1, M + 1):
        for k in range(Nmax, p - 1, -1):
            dp[k] += dp[k - p]
    return dp


def inv_step_list(start, step, Nmax):
    """Coefficients of 1 / (q^start; q^step)_inf up to q^Nmax."""
    dp = [0] * (Nmax + 1)
    dp[0] = 1
    for p in range(start, Nmax + 1, step):
        for k in range(p, Nmax + 1):
            dp[k] += dp[k - p]
    return dp


def neg_step_list(start, step, count, Nmax):
    """Coefficients of (-q^start; q^step)_count up to q^Nmax."""
    dp = [0] * (Nmax + 1)
    dp[0] = 1
    for j in range(count):
        p = start + j * step
        if p > Nmax:
            break
        for k in range(Nmax, p - 1, -1):
            dp[k] += dp[k - p]
    return dp


def poly_mul(a, b, Nmax):
    res = [0] * (Nmax + 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j in range(min(len(b), Nmax - i + 1)):
            res[i + j] += ai * b[j]
    return res


def compute_gf_sequences(max_n):
    """Compute q_od^eu(n), q_ed^ou(n), and p(k) from exact generating functions."""
    od_eu = inv_step_list(2, 2, max_n)
    for m in range(1, max_n // 2 + 1):
        prod = poly_mul(neg_step_list(3, 2, m - 1, max_n), inv_step_list(2 * m + 2, 2, max_n), max_n)
        sh = 2 * m + 1
        for s in range(sh, max_n + 1):
            od_eu[s] += prod[s - sh]

    ed_ou = inv_step_list(3, 2, max_n)
    for m in range(1, max_n // 2 + 1):
        prod = poly_mul(neg_step_list(2, 2, m - 1, max_n), inv_step_list(2 * m + 1, 2, max_n), max_n)
        sh = 2 * m
        for s in range(sh, max_n + 1):
            ed_ou[s] += prod[s - sh]

    p_k = inv_q_poch_list(max_n // 2, max_n // 2)
    return od_eu, ed_ou, p_k


def verify_all():
    print("1. Brute-force partition enumeration check (n = 1..26)...")
    od_eu_gf, ed_ou_gf, p_k = compute_gf_sequences(300)
    for n in range(1, 27):
        parts = list(generate_partitions(n))
        c_od_eu = sum(1 for pt in parts if is_q_od_eu_bw(pt))
        c_ed_ou = sum(1 for pt in parts if is_q_ed_ou_bw(pt))
        assert c_od_eu == od_eu_gf[n], f"od_eu mismatch at n={n}: {c_od_eu} vs {od_eu_gf[n]}"
        assert c_ed_ou == ed_ou_gf[n], f"ed_ou mismatch at n={n}: {c_ed_ou} vs {ed_ou_gf[n]}"
    print("   PASSED: Brute-force matches generating functions identically for 1 <= n <= 26.")

    print("2. Lemma 1 (q-series telescoping identity) check for a = 1..12 up to x^80...")
    Kmax = 80
    for a in range(1, 13):
        lhs = [0] * (Kmax + 1)
        for m in range(1, Kmax // a + 1):
            p = neg_q_poch_list(m - 1, Kmax)
            sh = a * m
            for k in range(sh, Kmax + 1):
                lhs[k] += p[k - sh]

        rhs = [0] * (Kmax + 1)
        for j in range(1, Kmax + 1):
            sh = j * a + j * (j - 1) // 2
            if sh > Kmax:
                break
            den = [0] * (Kmax + 1)
            den[0] = 1
            for t in range(j):
                step = a + t
                for k in range(step, Kmax + 1):
                    den[k] += den[k - step]
            for k in range(sh, Kmax + 1):
                rhs[k] += den[k - sh]
        assert lhs == rhs, f"Lemma 1 failed for a={a}"
    print("   PASSED: Lemma 1 verified identically for a = 1..12 up to x^80.")

    print("3. Proposition 1 (collapsed representation of sum q_ed^ou(2k) x^k) check up to k=150 (n=300)...")
    K2 = 150
    collapsed = neg_q_poch_list(K2, K2)
    for N in range(2, K2 + 1):
        den = inv_q_poch_list(N, K2)
        exps = [N * (N + 1) // 2 - 2 * s * s for s in range(1, (N - 1) // 2 + 1)]
        if N % 2 == 0:
            exps.append(3 * (N // 2))
        for e in exps:
            if e <= K2:
                for k in range(e, K2 + 1):
                    collapsed[k] += den[k - e]
    for k in range(1, K2 + 1):
        assert collapsed[k] == ed_ou_gf[2 * k], f"Prop 1 mismatch at k={k}"
    print("   PASSED: Proposition 1 verified identically for all 1 <= k <= 150 (n <= 300).")

    print("4. Lemma 2 (algebraic non-negativity of Delta_N(x) for N >= 7) check...")
    x = sp.Symbol('x')
    m, j = sp.symbols('m j', integer=True)
    odd_gap = sp.expand((2 * m + 1) * (m + 1) - 2 * (m + 1 - j) ** 2 - j * (2 * m + 2))
    assert sp.expand(odd_gap - (2 * j * (m + 1 - j) - (m + 1))) == 0
    even_gap = sp.expand(m * (2 * m + 1) - 2 * (m + 1 - j) ** 2 - j * (2 * m + 1))
    assert sp.expand(even_gap - ((m - j) * (2 * j - 3) - 2)) == 0
    even_div_exp = sp.expand((2 * m ** 2 + m - 2) - (2 * m + 1) - (2 * m - 3) * (m + 1))
    assert even_div_exp == 0
    for N in range(7, 26):
        denN1 = inv_q_poch_list(N + 1, K2)
        denN = inv_q_poch_list(N, K2)
        t_pos = [0] * (K2 + 1)
        sh1 = N + 1
        sh2 = (N + 2) * (N + 1) // 2
        for k in range(sh1, K2 + 1):
            t_pos[k] += denN1[k - sh1]
        for k in range(sh2, K2 + 1):
            t_pos[k] -= denN1[k - sh2]
        exps = [N * (N + 1) // 2 - 2 * s * s for s in range(1, (N - 1) // 2 + 1)]
        if N % 2 == 0:
            exps.append(3 * (N // 2))
        for e in exps:
            for k in range(e, K2 + 1):
                t_pos[k] -= denN[k - e]
        assert min(t_pos) >= 0, f"Delta_{N} had negative coefficient!"
    print("   PASSED: Lemma 2 symbolic identities and Delta_N(x) >= 0 verified for N = 7..25.")

    print("5. Lemma 3 (exact symbolic identity for R_fin(x)) check in SymPy...")
    def qpoch(n):
        p = sp.Integer(1)
        for t in range(1, n + 1):
            p *= (1 - x ** t)
        return sp.expand(p)

    def A_star(N):
        expr = sp.Integer(0)
        if N % 2 == 0:
            expr += x ** (3 * (N // 2))
        for s in range(1, (N - 1) // 2 + 1):
            expr += x ** (N * (N + 1) // 2 - 2 * s * s)
        return expr

    R_fin = (x ** 2 - x ** 3) / qpoch(2)
    for N in range(2, 7):
        R_fin += (x ** (N + 1) - x ** ((N + 2) * (N + 1) // 2)) / qpoch(N + 1) - A_star(N) / qpoch(N)

    R_pos = (
        (x ** 2 + x ** 20) / ((1 - x ** 2) * (1 - x ** 3) * (1 - x ** 4) * (1 - x ** 5) * (1 - x ** 6))
        + (x ** 9 + x ** 12) / ((1 - x ** 2) * (1 - x ** 3) * (1 - x ** 4) * (1 - x ** 6))
        + x ** 11 / ((1 - x ** 2) * (1 - x ** 3) * (1 - x ** 5) * (1 - x ** 6))
    )
    assert sp.simplify(sp.together(R_fin - R_pos)) == 0, "Lemma 3 exact rational identity failed!"
    print("   PASSED: Lemma 3 exact rational identity verified symbolically (difference == 0).")

    print("6. Direct verification of Theorem 1 & Conjecture 10.1 for 1 <= k <= 150 (n <= 300)...")
    for k in range(1, 151):
        assert ed_ou_gf[2 * k] <= p_k[k] <= od_eu_gf[2 * k], f"Weak inequality failed at k={k}"
        if k == 2 or k >= 4:
            assert ed_ou_gf[2 * k] < p_k[k], f"Strict inequality failed at k={k}"
            assert ed_ou_gf[2 * k] < od_eu_gf[2 * k], f"Conjecture 10.1 failed at n={2*k}"
        else:
            assert ed_ou_gf[2 * k] == p_k[k] == od_eu_gf[2 * k], f"Equality case failed at k={k}"
    print("   PASSED: All checks succeeded with zero errors!")


if __name__ == "__main__":
    verify_all()
