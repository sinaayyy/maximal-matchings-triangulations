"""Independent check of the 9-state machinery of Section 7 of main.tex (adapted from the referee audit).

  python bf_states.py [NMAX]        (default NMAX = 9; run from any folder)

The 9-state vector v(T) of every rooted triangulation with n <= NMAX vertices is computed by brute force from its
DEFINITION (Section 7: admissible matchings of G^- counted by the states M/U/F of the two root ends), by listing all
matchings of G^-.  It is compared with
  (1) a fresh implementation, written here from the TEXT of Lemma 7.1, of the gluing map G (itemised rule), and
      with the gluing tables of the paper's code (growth/core.py, minimum/mmcore.py);
  (2) the closing form C written here from the TEXT of Lemma 7.2, and the code's table (minimum/mmcore.py), against
      the brute-force number of maximal matchings, for every split of every triangulation with n <= min(NMAX, 9)
      along an edge (root of P at any position);
  (3) mm(T) = <chi, v(T)> against brute force, and J v(T) = v(T with the root ends exchanged).
Nothing here is used to derive the tables: the code is imported only to be compared with the text.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'growth'))
import core  # noqa: E402  (compared with, not used)
sys.path.insert(0, os.path.join(HERE, 'minimum'))
import mmcore  # noqa: E402  (compared with, not used)

ST = [(a, b) for a in 'MUF' for b in 'MUF']
IX = {s: i for i, s in enumerate(ST)}


def rooted(i, j):
    """all triangulations of the polygon i..j rooted at (i, j): yield the list of their edges other than the root"""
    if j - i == 1:
        yield []
        return
    for k in range(i + 1, j):
        for e1 in rooted(i, k):
            for e2 in rooted(k, j):
                yield e1 + e2 + [(i, k), (k, j)]


def matchings(edges):
    res = []

    def rec(idx, used, cur):
        if idx == len(edges):
            res.append(list(cur))
            return
        rec(idx + 1, used, cur)
        a, b = edges[idx]
        if not (used >> a) & 1 and not (used >> b) & 1:
            cur.append((a, b))
            rec(idx + 1, used | (1 << a) | (1 << b), cur)
            cur.pop()
    rec(0, 0, [])
    return res


def bf_vec(n, edges, u=None, v=None):
    """9-state vector from the definition. edges = G^- (root removed); root ends u (default 0), v (default n-1)."""
    u = 0 if u is None else u
    v = n - 1 if v is None else v
    nb = [[] for _ in range(n)]
    for a, b in edges:
        nb[a].append(b)
        nb[b].append(a)
    out = [0] * 9
    for N in matchings(edges):
        cov = set()
        for a, b in N:
            cov.add(a)
            cov.add(b)
        # admissible: every edge of G^- not incident to u or v is covered
        if any(a not in cov and b not in cov for a, b in edges if a not in (u, v) and b not in (u, v)):
            continue

        def st(x):
            if x in cov:
                return 'M'
            return 'U' if all(y in cov for y in nb[x]) else 'F'
        out[IX[(st(u), st(v))]] += 1
    return out


def bf_mm(edges):
    cnt = 0
    for N in matchings(edges):
        cov = set()
        for a, b in N:
            cov.add(a)
            cov.add(b)
        if all(a in cov or b in cov for a, b in edges):
            cnt += 1
    return cnt


# ---- the TEXT of Lemma 7.1
def G_text(s1, t1, s2, t2):
    out = []
    if t1 == 'M' and s2 == 'M':
        return out
    om = 'M' if 'M' in (t1, s2) else ('F' if 'F' in (t1, s2) else 'U')

    def bar(x):
        return 'M' if x == 'M' else 'F'
    if s1 != 'M' and om != 'M':
        out.append(('M', t2))
    if t2 != 'M' and om != 'M':
        out.append((s1, 'M'))
    if om == 'M':
        out.append((s1, t2))
    if om == 'U':
        out.append((bar(s1), bar(t2)))
    return out


def Gt(x, y):
    o = [0] * 9
    for i, (s1, t1) in enumerate(ST):
        for j, (s2, t2) in enumerate(ST):
            for k in G_text(s1, t1, s2, t2):
                o[IX[k]] += x[i] * y[j]
    return o


# ---- the TEXT of Lemma 7.2 (closing)
def C_text(st_P, st_Pp):
    (sg, ta), (tap, sgp) = st_P, st_Pp
    cnt = 0
    for eps in (0, 1):
        if sg == 'M' and sgp == 'M':
            continue
        if ta == 'M' and tap == 'M':
            continue
        if eps and 'M' in (sg, sgp, ta, tap):
            continue
        sc = 'M' in (sg, sgp) or eps
        tc = 'M' in (ta, tap) or eps
        if not sc and 'F' in (sg, sgp):
            continue
        if not tc and 'F' in (ta, tap):
            continue
        if not sc and not tc:
            continue
        cnt += 1
    return cnt


def Ct(x, y):
    return sum(C_text(ST[i], ST[j]) * x[i] * y[j] for i in range(9) for j in range(9))


def CL_code(x, y):
    return sum(w * x[a] * y[b] for (a, b), w in mmcore.CLOSE.items())


CHI = [1, 1, 0, 1, 1, 1, 0, 1, 1]
REFL = [IX[(b, a)] for a, b in ST]


def main():
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    # text versus code on the 81 pairs of basis vectors
    for i in range(9):
        for j in range(9):
            ei = [0] * 9
            ei[i] = 1
            ej = [0] * 9
            ej[j] = 1
            assert core.B(ei, ej) == Gt(ei, ej), (ST[i], ST[j])
            assert list(mmcore.glue(ei, ej)) == Gt(ei, ej), (ST[i], ST[j])
            assert C_text(ST[i], ST[j]) == mmcore.CLOSE.get((i, j), 0), (ST[i], ST[j])
    print('OK  text of Lemma 7.1 == core.TRANS == mmcore.GLUE on all 81 basis pairs; '
          'text of Lemma 7.2 == mmcore.CLOSE', flush=True)

    total = 0
    for n in range(2, nmax + 1):
        cnt = 0
        for es in rooted(0, n - 1):
            v = bf_vec(n, es)
            # reflection J: exchanging the root ends
            assert bf_vec(n, es, u=n - 1, v=0) == [v[REFL[k]] for k in range(9)], (n, es)
            if n == 2:
                assert v == [0, 0, 0, 0, 1, 0, 0, 0, 0]
            else:
                # root triangle (0, k, n-1); its two sides other than the root are sides or diagonals
                ks = [k for k in range(1, n - 1)
                      if ((0, k) in es or k == 1) and ((k, n - 1) in es or k == n - 2)]
                assert len(ks) == 1
                k = ks[0]
                e1 = [(a, b) for (a, b) in es if b <= k and (a, b) != (0, k)]
                e2 = [(a - k, b - k) for (a, b) in es if a >= k and (a, b) != (k, n - 1)]
                v1 = bf_vec(k + 1, e1)
                v2 = bf_vec(n - k, e2)
                assert v == Gt(v1, v2) == core.B(v1, v2) == list(mmcore.glue(v1, v2)), (n, es)
                m = bf_mm(es + [(0, n - 1)])
                assert m == sum(c * x for c, x in zip(CHI, v)) == core.mmc(v), (n, es)
            cnt += 1
        total += cnt
        print('    n=%d: %d rooted triangulations: brute-force v(T) == G(v(T1), v(T2)) (text and code), '
              'J v(T) == v(reversed root), <chi, v(T)> == brute-force mm' % (n, cnt), flush=True)
    print('OK  9-state vectors from the definition == gluing of Lemma 7.1, J and chi of Lemma 7.2, '
          'all %d rooted triangulations with n <= %d' % (total, nmax), flush=True)

    total = 0
    for n in range(3, min(nmax, 9) + 1):
        tot = 0
        for p in range(2, n + 1):
            q = n - p + 2
            for eP in rooted(0, p - 1):
                vP = bf_vec(p, eP)
                for eQ in rooted(0, q - 1):
                    # T'' rooted at (t, s): its vertex 0 -> t = p-1, its vertex q-1 -> s = 0, i -> p-1+i (T' = vertices 0..p-1)
                    def mp(i):
                        return 0 if i == q - 1 else p - 1 + i
                    eQm = [tuple(sorted((mp(a), mp(b)))) for a, b in eQ]
                    vQ = bf_vec(q, eQ)
                    E = sorted(set(eP + eQm + [(0, p - 1)]))
                    assert len(E) == 2 * n - 3, 'edge count'
                    m = bf_mm(E)
                    assert m == Ct(vP, vQ) == CL_code(vP, vQ), (n, p, eP, eQ)
                    tot += 1
        total += tot
        print("    closing n=%d: %d pairs (T', T''): C(v(T'), v(T'')) == brute-force mm (text and code)" % (n, tot),
              flush=True)
    print("OK  closing form of Lemma 7.2 == brute-force mm on all %d splits (T', T''), n <= %d"
          % (total, min(nmax, 9)), flush=True)
    print('ALL OK')


if __name__ == '__main__':
    main()
