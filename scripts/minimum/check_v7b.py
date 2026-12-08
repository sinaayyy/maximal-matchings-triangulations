"""Exact checker for the bounded-degree lower-bound certificates of bounded_degree_v7b.tex.

  python check_v7b.py cert_v7b_D9_N10_71_50.pkl [more certificates]

For each certificate (D, N0, lam = PN/QD, K, W) it proves, in exact integer arithmetic:
  every triangulation T of a convex n-gon with Delta(T) <= D and n > N0 has mm(T) >= c0 * lam^(n-1),
  c0 = min_{(L, G) in W} c.G / 2^K,
and then mm(T) > f_n (fan count) for every n >= 17, Delta(T) <= D (finite check up to n1 plus an induction).
Steps:
 0. the 9-state gluing with degree labels against brute force (all rooted triangulations, n <= 9), and the exact DP
    minimum against brute force (n <= 10, D = 4, 5, 6, 9);
 1. exact DP (Pareto-minimal labelled vectors) for n <= N0, normalised by lam^(n-1) and rounded down to 2^-K;
 2. bounds 0 <= G <= CAPV = 2^(K+5) for all generators, so every int64 product below is exact (< 2^57);
 3. the three covering conditions (a) (b) (c) of closure_v7b.py, every product checked against W;
 4. the comparison with f_n.
"""
import sys, time, pickle
from fractions import Fraction as Fr
import numpy as np
from bdeg_core_v7b import TRANS, C, B, mmc, BASE, dp_min, J
from mmcore import CLOSE
T0 = time.time()


def ok(msg):
    print('OK  %s   [%.1fs]' % (msg, time.time() - T0), flush=True)


# ------------------------------------------------------------------ 0. gluing with labels vs brute force
def step0():
    from mmcore import trees, brute_mm, edges_of_tree, size

    def lab_vec(t):
        """(v, deg list) of the pocket tree t (None = edge); vertices 0..m+1, root edge (0, m+1)"""
        if t is None:
            return BASE, (1, 1)
        x, (a1, b1) = lab_vec(t[0])
        y, (a2, b2) = lab_vec(t[1])
        return B(x, y), (a1 + 1, b2 + 1)
    for m in range(0, 8):
        for t in trees(m):
            n = m + 2
            v, (a, b) = lab_vec(t)
            es = edges_of_tree(t)
            deg = [0] * n
            for u, w in es:
                deg[u] += 1; deg[w] += 1
            assert (a, b) == (deg[0], deg[n - 1])
            if n >= 3:
                assert mmc(v) == brute_mm(n, es), (t,)
    # inner-vertex degree rule: max degree of tree = max over gluings of b1 + a2 and the root labels
    def maxdeg_rule(t):
        if t is None:
            return (1, 1), 1
        (a1, b1), m1 = maxdeg_rule(t[0])
        (a2, b2), m2 = maxdeg_rule(t[1])
        return (a1 + 1, b2 + 1), max(m1, m2, b1 + a2, a1 + 1, b2 + 1)
    for m in range(1, 9):
        for t in trees(m):
            es = edges_of_tree(t); n = m + 2
            deg = [0] * n
            for u, w in es:
                deg[u] += 1; deg[w] += 1
            assert maxdeg_rule(t)[1] == max(deg)
    # closing along a diagonal: CL(v(P), v(Q)) = mm(P u Q), P rooted at (s,t), Q rooted at (t,s)
    def CL(x, y):
        return sum(w * x[a] * y[b] for (a, b), w in CLOSE.items())
    for mp in range(0, 8):
        for mq in range(0, 8 - mp):
            for tp in trees(mp):
                for tq in trees(mq):
                    p, q = mp + 2, mq + 2
                    n = p + q - 2
                    if n < 3:
                        continue
                    mp_ = {j: (p - 1 if j == 0 else 0 if j == q - 1 else p - 1 + j) for j in range(q)}
                    es = set(edges_of_tree(tp))
                    for u, w in edges_of_tree(tq):
                        e = tuple(sorted((mp_[u], mp_[w])))
                        es.add(e)
                    es = sorted(es)
                    assert len(es) == 2 * n - 3
                    vp, (ap, bp) = lab_vec(tp)
                    vq, (aq, bq) = lab_vec(tq)
                    assert CL(vp, vq) == brute_mm(n, es)
                    deg = [0] * n
                    for u, w in es:
                        deg[u] += 1; deg[w] += 1
                    assert (deg[0], deg[p - 1]) == (ap + bq - 1, bp + aq - 1)
    # the fan count formula f_n equals mm of the fan, computed with the gluing (n <= 60)
    x = BASE
    for n in range(3, 61):
        x = B(x, BASE)
        assert mmc(x) == fan(n), n
    for D in (4, 5, 6, 9):
        r = dp_min(D, 10)
        for m in range(1, 9):
            n = m + 2
            bf = None
            for t in trees(m):
                es = edges_of_tree(t)
                deg = [0] * n
                for u, w in es:
                    deg[u] += 1; deg[w] += 1
                if max(deg) <= D:
                    val = brute_mm(n, es)
                    bf = val if bf is None else min(bf, val)
            assert bf == r[n], (D, n, bf, r[n])
    ok('0: labelled gluing = brute force (mm and degrees, all pockets n <= 9; max degree rule n <= 10); '
       'closing CL(v_P, v_Q) = brute force (all pairs, n <= 9); '
       'f_n = mm(fan) for n <= 60; DP minimum = brute force for D in {4,5,6,9}, n <= 10')


def fan(n):
    P = [1, 1, 1]
    while len(P) < n + 5:
        P.append(P[-2] + P[-3])
    return sum(P[i - 1] * P[n - 1 - i] for i in range(1, n)) + (n % 2)


def compat(L1, L2, D):
    return L1[0] + 1 <= D and L2[1] + 1 <= D and L1[1] + L2[0] <= D


def check_cert(fn):
    d = pickle.load(open(fn, 'rb'))
    D, N0, PN, QD, K, CAPV = d['D'], d['N0'], d['PN'], d['QD'], d['K'], d['CAPV']
    assert CAPV == 1 << (K + 5) and K <= 26
    lam = Fr(PN, QD)
    W = {tuple(L): np.array(G, dtype=np.int64).reshape(-1, 9) for L, G in d['W'].items()}
    W = {L: G for L, G in W.items() if len(G)}
    for (a, b), G in W.items():
        assert 1 <= a <= D and 1 <= b <= D
        assert (G >= 0).all() and (G <= CAPV).all()
    # max number of terms per output coordinate (for the overflow bound)
    cnt = [0] * 9
    for i, j, o in TRANS:
        cnt[o] += 1
    assert max(cnt) * (CAPV ** 2) < 2 ** 63
    # 1. exact levels
    res, F = dp_min(D, N0, keep=True)
    Z = {}
    for i in range(2, N0 + 1):
        num, den = (QD ** (i - 1)) << K, PN ** (i - 1)
        dd = {}
        for L, x in F[i]:
            dd.setdefault(L, []).append([min(v * num // den, CAPV) for v in x])
        Z[i] = {L: np.array(v, dtype=np.int64) for L, v in dd.items()}

    def prod(X, Y):
        m, k = len(X), len(Y)
        out = np.zeros((m, k, 9), dtype=np.int64)
        for i, j, o in TRANS:
            out[:, :, o] += np.outer(X[:, i], Y[:, j])
        return (out >> K).reshape(m * k, 9)   # floor(B / 2^K); G <= this  <=>  G * 2^K <= B
    below = {}

    def gens_below(L):
        if L not in below:
            arr = [G for L2, G in W.items() if L2[0] <= L[0] and L2[1] <= L[1]]
            A = np.vstack(arr) if arr else np.zeros((0, 9), dtype=np.int64)
            below[L] = A[np.argsort(A.sum(axis=1), kind='stable')]
        return below[L]
    npairs = [0]

    def covered(L, P):
        G = gens_below(L)
        idx = np.arange(len(P))
        s, step = 0, 8
        while s < len(G) and len(idx):
            g = G[s:s + step]
            sub = P[idx]
            c = np.zeros(len(idx), dtype=bool)
            for r in range(0, len(idx), 20000):
                c[r:r + 20000] = (g[None, :, :] <= sub[r:r + 20000, None, :]).all(axis=2).any(axis=1)
            idx = idx[~c]
            s += step
            step = min(2 * step, 256)
        npairs[0] += len(P)
        return len(idx) == 0

    def check_sets(A, Bs):
        for L1, X in A.items():
            for L2, Y in Bs.items():
                if compat(L1, L2, D):
                    assert covered((L1[0] + 1, L2[1] + 1), prod(X, Y)), ('uncovered', L1, L2)
    # (a)
    for i in range(2, N0 + 1):
        for j in range(2, N0 + 1):
            if i + j - 1 > N0:
                check_sets(Z[i], Z[j])
    # (b) and (c)
    for i in range(2, N0 + 1):
        check_sets(Z[i], W)
        check_sets(W, Z[i])
    check_sets(W, W)
    nW = sum(len(G) for G in W.values())
    cvec = np.array(C, dtype=np.int64)
    c0 = Fr(int(min((G @ cvec).min() for G in W.values())), 1 << K)
    ok('%s: D = %d, N0 = %d, lam = %s, |W| = %d: all %d products covered => every T with Delta <= %d, n > %d has '
       'mm(T) >= c0 lam^(n-1), c0 = %.6f' % (fn, D, N0, lam, nW, npairs[0], D, N0, float(c0)))
    # 4. comparison with the fan count via a centroid split (Lemma "split" of bounded_degree_v7b.tex):
    # every T on n >= 4 vertices has a diagonal st cutting off a pocket P with k triangles,
    # ceil((n-3)/3) <= k <= floor((n-2)/2); with Q the rest (rooted at ts), mm(T) = CL(v_P, v_Q),
    # z = v / lam^(#vertices - 1), so mm(T) = lam^n CL(z_P, z_Q) >= lam^n min CL over the covering sets.
    CLM = np.zeros((9, 9), dtype=np.int64)
    for (a, b), w in CLOSE.items():
        CLM[a, b] = w

    def sets(s):
        return Z[s] if s <= N0 else W
    memo = {}

    def minCL(s1, s2):
        k1, k2 = min(s1, N0 + 1), min(s2, N0 + 1)
        if (k1, k2) not in memo:
            best = None
            for L1, X in sets(s1).items():
                XM = X @ CLM
                for L2, Y in sets(s2).items():
                    if L1[0] + L2[1] - 1 <= D and L1[1] + L2[0] - 1 <= D:
                        v = int((XM @ Y.T).min())
                        best = v if best is None else min(best, v)
            memo[(k1, k2)] = Fr(best, 1 << (2 * K))
        return memo[(k1, k2)]

    def bound(n):
        return lam ** n * min(minCL(k + 2, n - k) for k in range(-(-(n - 3) // 3), (n - 2) // 2 + 1))
    c1 = minCL(N0 + 1, N0 + 1)
    # sanity (not needed for the proof): the bound is below the exact minimum where the DP is cheap
    exact = dp_min(D, 13)
    for n in range(6, 14):
        assert bound(n) <= exact[n], ('sanity', n)
    print('    sanity: lower bound <= exact DP minimum for 6 <= n <= 13:',
          ', '.join('%d: %.1f <= %d' % (n, float(bound(n)), exact[n]) for n in range(10, 14)))
    et = Fr(1325, 1000)
    assert et ** 3 >= et + 1
    assert N0 < 17
    n = 17
    rows, fails = [], []
    while True:
        lb = bound(n)
        rows.append((n, float(lb), fan(n), '>' if lb > fan(n) else '<='))
        if not lb > fan(n):
            fails.append(n)
        if -(-(n - 3) // 3) >= N0 - 1 and lb > (n - 1) * et ** (n - 2) + 1 and lam * (n - 1) >= et * n:
            break
        n += 1
    print('    n, lower bound, f_n:', ', '.join('%d: %.0f %s %d' % (r[0], r[1], r[3], r[2]) for r in rows))
    if fails:
        print('PARTIAL  %s: the bound does NOT beat f_n at n in %s; it proves mm(T) > f_n for Delta <= %d and '
              'all n >= %d' % (fn, fails, D, max(fails) + 1), flush=True)
        return False
    ok('%s: mm(T) > f_n for 17 <= n <= %d (exact); for n >= %d: mm(T) >= c1 lam^n with c1 = min CL(W, W) = %.5f, '
       'and c1 lam^n > (n-1) eta1^(n-2) + 1 >= f_n by induction (lam (n-1) >= eta1 n, eta1 = 1.325)'
       % (fn, n, n, float(c1)))
    return True


if __name__ == '__main__':
    step0()
    full = [check_cert(fn) for fn in sys.argv[1:]]
    if all(full):
        print('ALL OK  %.1fs' % (time.time() - T0))
    else:
        print('OK for the certificates marked OK above; PARTIAL for %d certificate(s)  %.1fs'
              % (full.count(False), time.time() - T0))
