"""Theorem 8.1 of main.tex for 10 <= n <= 16: the centroid bound (2) of Section 8 beats f_n.  Exact integer arithmetic.

  python centroid_small_n.py cert_v7b_D8_N8_7_5.pkl      (about 30-40 seconds)

With Delta_0 = 8, N_0 = 8, lambda = 7/5 and the certificate W of check_v7b.py (step A8, which proves the closure
conditions of Lemma 8.3, so that every rooted triangulation on s > 8 vertices with Delta <= 8 is covered by an
element of W), the lists L_s are Z_s (s <= 8, recomputed here exactly as in check_v7b.py: Pareto-minimal labelled
9-state vectors, divided by lambda^(s-1), rounded down to multiples of 2^-20, capped at 2^25) and W (s > 8).
For 10 <= n <= 16 the script evaluates the right-hand side of (2) (equations of main.tex are numbered globally),
    lambda^n  min_k  min { C(g', g'') : (l', g') in L_{k+2}, (l'', g'') in L_{n-k}, degree conditions },
    ceil((n-3)/3) <= k <= floor((n-2)/2),
exactly (int64 products with an asserted bound, then fractions.Fraction), and checks that it exceeds f_n.
Since mm(T) is an integer, mm(T) >= ceil(bound); the values are 53, 78, 121, 184, 258, 361, 543 against
f_n = 48, 71, 101, 147, 208, 297, 419.

Cross-checks (not needed for the proof): for n = 10, 11 every list used is a Z_s with s <= 8, and the bound is
recomputed with the exact unscaled Pareto-minimal vectors (no rounding); for 10 <= n <= 13 the bound is compared
with the exact minimum of mm over Delta(T) <= 8 (dynamic programming of bdeg_core_v7b.py); and the fan F_9 has
maximum degree 8 and mm(F_9) = f_9, so a statement "Delta(T) <= 8 => mm(T) > f_n" cannot hold for n = 9.
"""
import sys, time, pickle, math
from fractions import Fraction as Fr
import numpy as np
from bdeg_core_v7b import dp_min, B, BASE, mmc
from mmcore import CLOSE

T0 = time.time()
EXPECTED = {10: 53, 11: 78, 12: 121, 13: 184, 14: 258, 15: 361, 16: 543}


def ok(msg):
    print('OK  %s   [%.1fs]' % (msg, time.time() - T0), flush=True)


def fan(n):
    P = [1, 1, 1]
    while len(P) < n + 5:
        P.append(P[-2] + P[-3])
    return sum(P[i - 1] * P[n - 1 - i] for i in range(1, n)) + (n % 2)


def main(fn):
    d = pickle.load(open(fn, 'rb'))
    D, N0, PN, QD, K, CAPV = d['D'], d['N0'], d['PN'], d['QD'], d['K'], d['CAPV']
    assert (D, N0, PN, QD, K, CAPV) == (8, 8, 7, 5, 20, 1 << 25)
    lam = Fr(PN, QD)
    W = {tuple(L): np.array(G, dtype=np.int64).reshape(-1, 9) for L, G in d['W'].items()}
    W = {L: G for L, G in W.items() if len(G)}
    for (a, b), G in W.items():
        assert 1 <= a <= D and 1 <= b <= D and (G >= 0).all() and (G <= CAPV).all()
    res, F = dp_min(D, N0, keep=True)
    Z, Zex = {}, {}
    for i in range(2, N0 + 1):
        num, den = (QD ** (i - 1)) << K, PN ** (i - 1)
        dd, de = {}, {}
        for L, x in F[i]:
            dd.setdefault(L, []).append([min(v * num // den, CAPV) for v in x])
            de.setdefault(L, []).append(list(x))
        Z[i] = {L: np.array(v, dtype=np.int64) for L, v in dd.items()}
        Zex[i] = {L: np.array(v, dtype=np.int64) for L, v in de.items()}
    CLM = np.zeros((9, 9), dtype=np.int64)
    for (a, b), w in CLOSE.items():
        CLM[a, b] = w
    # overflow bound: entries <= 2^25, CLM entries <= 2, 81 terms: < 2^25 * 2^25 * 2 * 81 < 2^58
    assert CLM.max() <= 2 and CAPV == 1 << 25 and (1 << 50) * 2 * 81 < 2 ** 63
    # the closing form of mmcore is the closing form C of Lemma 7.2: C(v(T), e_UU) = chi . v(T)
    for k in range(9):
        e = [0] * 9; e[k] = 1
        assert sum(w * e[a] * BASE[b] for (a, b), w in CLOSE.items()) == mmc(e)

    def lists(s, exact=False):
        if s <= N0:
            return Zex[s] if exact else Z[s]
        assert not exact
        return W

    def minCL(s1, s2, exact=False):
        best = None
        for L1, X in lists(s1, exact).items():
            XM = X @ CLM
            for L2, Y in lists(s2, exact).items():
                if L1[0] + L2[1] - 1 <= D and L1[1] + L2[0] - 1 <= D:
                    v = int((XM @ Y.T).min())
                    best = v if best is None else min(best, v)
        return best

    def ks(n):
        return range(-(-(n - 3) // 3), (n - 2) // 2 + 1)

    bounds = {}
    rows = []
    for n in range(10, 17):
        splits = [(k + 2, n - k) for k in ks(n)]
        lb = lam ** n * min(Fr(minCL(s1, s2), 1 << (2 * K)) for s1, s2 in splits)
        c = math.ceil(lb)
        bounds[n] = lb
        assert lb > fan(n), (n, lb, fan(n))
        assert c == EXPECTED[n], (n, c)
        rows.append('n = %d: splits %s, bound %.3f, mm >= %d > f_n = %d' % (
            n, ', '.join('(%d,%d)' % s for s in splits), float(lb), c, fan(n)))
    print('\n'.join('    ' + r for r in rows))
    ok('centroid bound (2) for 10 <= n <= 16 with Z_2..Z_8 and W of %s: mm(T) >= 53, 78, 121, 184, 258, 361, 543 '
       '> f_n = 48, 71, 101, 147, 208, 297, 419 for every T with Delta(T) <= 8' % fn)
    # cross-checks
    for n in (10, 11):
        assert all(s <= N0 for k in ks(n) for s in (k + 2, n - k))
        ex = min(minCL(k + 2, n - k, exact=True) for k in ks(n))
        assert ex == EXPECTED[n] and ex >= bounds[n]
    exact = dp_min(D, 13)
    for n in range(10, 14):
        assert bounds[n] <= exact[n]
    print('    exact minimum of mm over Delta(T) <= 8 (dynamic programming):',
          ', '.join('n = %d: %d' % (n, exact[n]) for n in range(10, 14)))
    x = BASE
    for _ in range(7):
        x = B(x, BASE)        # the fan F_9 rooted at a side at its apex
    assert mmc(x) == fan(9) == 33
    ok('cross-checks: unscaled exact lists give the same bounds 53, 78 for n = 10, 11; bound <= exact minimum over '
       'Delta <= 8 for 10 <= n <= 13; Delta(F_9) = 8 and mm(F_9) = f_9 = 33')
    print('ALL OK  total runtime %.1fs' % (time.time() - T0))


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'cert_v7b_D8_N8_7_5.pkl')
