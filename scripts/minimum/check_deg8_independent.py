"""Independent checker of the bounded-degree certificate (Theorem 5.1, "bounded degree", label thm:bdeg).

Statement proved (paper/main.tex, Section 5): every triangulation T of a convex n-gon with n >= 10 and
Delta(T) <= 8 has mm(T) > f_n.  With the parameters of the proof (Delta_0 = 8, N_0 = 8, lambda = 7/5, units of
2^-20) this script checks, in exact integer / Fraction arithmetic only, written from the text of the paper:

  0. Lemmas 2.7 (gluing G) and 2.8 (closing C): the 9-state vector v(T) of every rooted triangulation with
     n <= 9 vertices, computed from its definition by listing all matchings, equals the recursive gluing; the
     labels and the degree rule of the remark after Lemma 2.7 hold; C(v(T'), v(T'')) = mm(T) (brute force) for
     every edge split, and chi = (1,1,0,1,1,1,0,1,1).  (Cross-check of my reading of the definitions.)
  1. Z_2..Z_8: Pareto-minimal (lab(T), v(T)) over all rooted triangulations on i vertices (Delta <= 8), from the
     brute-force vectors, divided by lambda^(i-1) and rounded down to multiples of 2^-20.
  2. The certificate W (cert_v7b_D8_N8_7_5.pkl): parameters, |W| = 4466, integer entries in [0, 2^25].
  3. Lemma 5.3 (tail invariance): every product (a) Z_i x Z_j, i, j <= 8 < i + j - 1, (b) Z_i x W and W x Z_i,
     (c) W x W, with compatible labels, rounded down to 2^-20, is covered by an element of W.
  4. The bound (eq:bound) for 10 <= n <= 32, compared with f_n (Prop. 2.3); kappa_1 (min of C over W x W with
     the degree conditions); kappa_1 lambda^32 > 31 psi'^30 + 1 and 31 lambda >= 32 psi' with psi' = 1.325;
     psi'^3 >= psi' + 1 (Lemma 5.5).  Steps 3 and 4 for n >= 17 are step A8 of the paper; n = 10..16 is step A9.

Only the loading of the pickle (keys D, N0, PN, QD, K, CAPV, W; W maps a label (a, b) to a list of rows of 9
integers, coordinates in the order MM MU MF UM UU UF FM FU FF) follows check_v7b.py; the rest is written from
the paper.

Run (pure Python, no numpy):
  python3 -I check_deg8_independent.py [path/to/cert_v7b_D8_N8_7_5.pkl]
The default path is the pickle next to this script.  Ends with "ALL OK", or "FAILED: ..." and exit code 1.
"""
import os
import pickle
import sys
import time
from fractions import Fraction
from itertools import product as iproduct

M, U, F = 0, 1, 2
NAMES = 'MUF'
D0, N0_EXPECTED, LAM, KBITS, CAP = 8, 8, Fraction(7, 5), 20, 1 << 25
PSI1 = Fraction(1325, 1000)
FAILS = []


def fail(msg):
    FAILS.append(msg)
    print('FAIL:', msg, flush=True)


def ok(msg):
    print('OK', msg, flush=True)


# ----------------------------------------------------------------------------------------------------------
# Lemma 2.7: the gluing map G on basis vectors, literally from the text.
def gluing_table():
    """List of (i, j, o): G(e_i, e_j) has coefficient +1 on e_o (with multiplicity)."""
    tab = []
    bar = lambda x: M if x == M else F
    for s1, t1, s2, t2 in iproduct(range(3), repeat=4):
        if t1 == M and s2 == M:
            continue
        if M in (t1, s2):
            om = M
        elif F in (t1, s2):
            om = F
        else:
            om = U
        i, j = 3 * s1 + t1, 3 * s2 + t2
        if s1 != M and om != M:
            tab.append((i, j, 3 * M + t2))
        if t2 != M and om != M:
            tab.append((i, j, 3 * s1 + M))
        if om == M:
            tab.append((i, j, 3 * s1 + t2))
        if om == U:
            tab.append((i, j, 3 * bar(s1) + bar(t2)))
    return tab


GTAB = gluing_table()


def G_literal(x, y):
    out = [0] * 9
    for i, j, o in GTAB:
        out[o] += x[i] * y[j]
    return out


def split(x):
    """x as a 3x3 array x[s][t]; returns, for each first state s: (x[s][M], x[s][U] + x[s][F], x[s][U])."""
    return (x[0], x[1] + x[2], x[1], x[3], x[4] + x[5], x[4], x[6], x[7] + x[8], x[7])


def splitT(y):
    """same for the second argument, indexed by the last state t: (y[M][t], y[U][t] + y[F][t], y[U][t])."""
    return (y[0], y[3] + y[6], y[3], y[1], y[4] + y[7], y[4], y[2], y[5] + y[8], y[5])


def G_fast(xs, ys):
    """G(x, y) from split(x), splitT(y): the same bilinear map, grouped by omega (checked against G_literal
    on all 81 pairs of basis vectors, which proves equality by bilinearity)."""
    aM0, aN0, aU0, aM1, aN1, aU1, aM2, aN2, aU2 = xs
    bM0, bN0, bU0, bM1, bN1, bU1, bM2, bN2, bU2 = ys
    # omega = M: exactly one of tau1, sigma2 is M  ->  e_{s1 t2}
    # omega != M (tau1, sigma2 in {U, F}):  N[s][t] = aN[s] * bN[t]
    #   -> e_{M t2} if s1 != M ; e_{s1 M} if t2 != M
    # omega = U: P[s][t] = aU[s] * bU[t] -> e_{bar s1, bar t2}
    n = [[aN0 * bN0, aN0 * bN1, aN0 * bN2], [aN1 * bN0, aN1 * bN1, aN1 * bN2], [aN2 * bN0, aN2 * bN1, aN2 * bN2]]
    o = [aM0 * bN0 + aN0 * bM0, aM0 * bN1 + aN0 * bM1, aM0 * bN2 + aN0 * bM2,
         aM1 * bN0 + aN1 * bM0, aM1 * bN1 + aN1 * bM1, aM1 * bN2 + aN1 * bM2,
         aM2 * bN0 + aN2 * bM0, aM2 * bN1 + aN2 * bM1, aM2 * bN2 + aN2 * bM2]
    # uw added (s1 in {U, F}) -> row M, column t2
    o[0] += n[1][0] + n[2][0]
    o[1] += n[1][1] + n[2][1]
    o[2] += n[1][2] + n[2][2]
    # wv added (t2 in {U, F}) -> row s1, column M
    o[0] += n[0][1] + n[0][2]
    o[3] += n[1][1] + n[1][2]
    o[6] += n[2][1] + n[2][2]
    # omega = U, bar: M -> M, U, F -> F
    o[0] += aU0 * bU0
    o[2] += aU0 * (bU1 + bU2)
    o[6] += (aU1 + aU2) * bU0
    o[8] += (aU1 + aU2) * (bU1 + bU2)
    return o


# Lemma 2.8: the closing form C, literally from the text.  C(e_{sigma tau}, e_{tau' sigma'}).
def closing_table():
    tab = {}
    for sg, ta, tp, sp in iproduct(range(3), repeat=4):
        cnt = 0
        for eps in (0, 1):
            if sg == M and sp == M:
                continue
            if ta == M and tp == M:
                continue
            if eps == 1 and M in (sg, sp, ta, tp):
                continue
            s_cov = M in (sg, sp) or eps == 1
            t_cov = M in (ta, tp) or eps == 1
            if not s_cov and (sg == F or sp == F):
                continue
            if not t_cov and (ta == F or tp == F):
                continue
            if not s_cov and not t_cov:
                continue
            cnt += 1
        if cnt:
            tab[(3 * sg + ta, 3 * tp + sp)] = cnt
    return tab


CTAB = closing_table()


def C_form(x, y):
    return sum(c * x[i] * y[j] for (i, j), c in CTAB.items())


def C_matrix_times(y):
    """vector r with C(x, y) = sum_i x[i] r[i]."""
    r = [0] * 9
    for (i, j), c in CTAB.items():
        r[i] += c * y[j]
    return r


# ----------------------------------------------------------------------------------------------------------
# Brute force from the definitions of Section 2.
def tri_list(i, j, memo={}):
    """All triangulations of the convex polygon i, i+1, ..., j, as frozensets of edges (a, b), a < b, including
    the sides and the root (i, j)."""
    if (i, j) in memo:
        return memo[(i, j)]
    if j == i + 1:
        res = [frozenset([(i, j)])]
    else:
        res = []
        for w in range(i + 1, j):
            for t1 in tri_list(i, w):
                for t2 in tri_list(w, j):
                    res.append(t1 | t2 | {(i, j)})
    memo[(i, j)] = res
    return res


def matchings(edges):
    edges = list(edges)
    out = []

    def rec(k, used, cur):
        if k == len(edges):
            out.append(frozenset(cur))
            return
        rec(k + 1, used, cur)
        a, b = edges[k]
        if a not in used and b not in used:
            cur.append(edges[k])
            rec(k + 1, used | {a, b}, cur)
            cur.pop()

    rec(0, frozenset(), [])
    return out


def covered_vertices(N):
    s = set()
    for a, b in N:
        s.add(a)
        s.add(b)
    return s


def state_vector(edges, u, v):
    """v(T) from the definition: admissible matchings of G^- = T minus the root uv, counted by states."""
    root = (min(u, v), max(u, v))
    gm = [e for e in edges if e != root]
    nb = {}
    for a, b in gm:
        nb.setdefault(a, set()).add(b)
        nb.setdefault(b, set()).add(a)
    vec = [0] * 9
    for N in matchings(gm):
        cov = covered_vertices(N)
        if any(a not in cov and b not in cov for a, b in gm if u not in (a, b) and v not in (a, b)):
            continue

        def st(x):
            if x in cov:
                return M
            return U if all(y in cov for y in nb.get(x, ())) else F
        vec[3 * st(u) + st(v)] += 1
    return vec


def mm_brute(edges):
    return sum(1 for N in matchings(edges)
               if all(a in covered_vertices(N) or b in covered_vertices(N) for a, b in edges))


def degrees(edges):
    d = {}
    for a, b in edges:
        d[a] = d.get(a, 0) + 1
        d[b] = d.get(b, 0) + 1
    return d


def sub_edges(edges, verts):
    return frozenset(e for e in edges if e[0] in verts and e[1] in verts)


def step0(nmax=9):
    t0 = time.time()
    assert G_fast(split([1] * 9), splitT([1] * 9)) == G_literal([1] * 9, [1] * 9)
    for i in range(9):
        for j in range(9):
            x = [0] * 9
            y = [0] * 9
            x[i] = 1
            y[j] = 1
            if G_fast(split(x), splitT(y)) != G_literal(x, y):
                fail('G_fast != G_literal on e_%d, e_%d' % (i, j))
                return
    ok('step 0a: grouped form of G = literal Lemma 2.7 on all 81 pairs of basis vectors')
    chi = [C_form([int(k == i) for k in range(9)], [0, 0, 0, 0, 1, 0, 0, 0, 0]) for i in range(9)]
    if chi != [1, 1, 0, 1, 1, 1, 0, 1, 1]:
        fail('chi = %s' % chi)
    ntri = nsplit = 0
    for n in range(2, nmax + 1):
        for T in tri_list(0, n - 1):
            ntri += 1
            u, v = 0, n - 1
            vec = state_vector(T, u, v)
            deg = degrees(T)
            if n == 2:
                if vec != [0, 0, 0, 0, 1, 0, 0, 0, 0]:
                    fail('single edge vector')
            else:
                w = next(x for x in range(1, n - 1) if (0, x) in T and (x, n - 1) in T)
                T1 = sub_edges(T, set(range(0, w + 1)))
                T2 = sub_edges(T, set(range(w, n)))
                d1, d2 = degrees(T1), degrees(T2)
                a1, b1, a2, b2 = d1[0], d1[w], d2[w], d2[n - 1]
                glued = G_literal(state_vector(T1, 0, w), state_vector(T2, w, n - 1))
                if glued != vec:
                    fail('gluing != definition, n=%d, T=%s' % (n, sorted(T)))
                if (deg[0], deg[n - 1]) != (a1 + 1, b2 + 1) or deg[w] != b1 + a2:
                    fail('labels of Lemma 2.7, n=%d' % n)
            mmT = mm_brute(T)
            if sum(c * x for c, x in zip(chi, vec)) != mmT:
                fail('<chi, v(T)> != mm(T), n=%d' % n)
            # Lemma 2.8 for every edge st, s < t: T' on s..t rooted (s, t), T'' on t..n-1,0..s rooted (t, s)
            if n <= nmax:
                for (s, t) in T:
                    V1 = set(range(s, t + 1))
                    V2 = set(range(t, n)) | set(range(0, s + 1))
                    T1, T2 = sub_edges(T, V1), sub_edges(T, V2)
                    x1, x2 = state_vector(T1, s, t), state_vector(T2, t, s)
                    if C_form(x1, x2) != mmT:
                        fail('C != mm, n=%d edge %s' % (n, (s, t)))
                    d1, d2 = degrees(T1), degrees(T2)
                    if deg[s] != d1[s] + d2[s] - 1 or deg[t] != d1[t] + d2[t] - 1:
                        fail('degrees of Lemma 2.8')
                    nsplit += 1
    ok('step 0b: v(T) by definition = gluing G, labels, degree rule, <chi, v> = mm, C = mm on %d splits '
       '(%d rooted triangulations, n <= %d) [%.1f s]' % (nsplit, ntri, nmax, time.time() - t0))


# ----------------------------------------------------------------------------------------------------------
def leq(a, b):
    return all(x <= y for x, y in zip(a, b))


def pareto_min(items):
    """items: list of (label, vec); keep the minimal ones for the covering order (no duplicates)."""
    items = sorted(set((tuple(L), tuple(g)) for L, g in items), key=lambda it: (sum(it[0]) + sum(it[1]), it))
    keep = []
    for L, g in items:
        if not any(leq(L2, L) and leq(g2, g) for L2, g2 in keep):
            keep.append((L, g))
    return keep


def compute_Z():
    t0 = time.time()
    Z = {}
    for i in range(2, N0_EXPECTED + 1):
        items = []
        for T in tri_list(0, i - 1):
            deg = degrees(T)
            if max(deg.values()) > D0:
                continue
            items.append(((deg[0], deg[i - 1]), state_vector(T, 0, i - 1)))
        pm = pareto_min(items)
        num = (LAM.denominator ** (i - 1)) << KBITS   # g = floor(v * 2^20 / lambda^(i-1))
        den = LAM.numerator ** (i - 1)
        Z[i] = [(L, tuple(x * num // den for x in g)) for L, g in pm]
        print('   Z_%d: %d triangulations, %d Pareto-minimal' % (i, len(items), len(pm)))
    ok('step 1: Z_2..Z_%d [%.1f s]' % (N0_EXPECTED, time.time() - t0))
    return Z


def compatible(L1, L2):
    (a1, b1), (a2, b2) = L1, L2
    return a1 + 1 <= D0 and b2 + 1 <= D0 and b1 + a2 <= D0


class Cover:
    """W grouped by label; for a product label L, the candidates are the w with label <= L."""

    def __init__(self, W):
        self.by_label = {}
        for L, g in W:
            self.by_label.setdefault(L, []).append(g)
        self.cands = {}
        for a in range(1, D0 + 2):
            for b in range(1, D0 + 2):
                c = []
                for L, gs in sorted(self.by_label.items()):
                    if L[0] <= a and L[1] <= b:
                        c.extend(gs)
                self.cands[(a, b)] = c


def check_products(A, B, cover, tag, maxfail=5):
    """A, B: lists of (label, vec). Every compatible product, rounded down to 2^-20, covered by W?"""
    groupA, groupB = {}, {}
    for L, g in A:
        groupA.setdefault(L, []).append(split(g))
    for L, g in B:
        groupB.setdefault(L, []).append(splitT(g))
    nprod = nbad = 0
    for L1, xs_list in groupA.items():
        for L2, ys_list in groupB.items():
            if not compatible(L1, L2):
                continue
            Lp = (L1[0] + 1, L2[1] + 1)
            cands = list(cover.cands[Lp])
            nc = len(cands)
            for xs in xs_list:
                for ys in ys_list:
                    nprod += 1
                    o = G_fast(xs, ys)
                    p0, p1, p2, p3, p4, p5, p6, p7, p8 = [z >> KBITS for z in o]   # floor, entries >= 0
                    hit = -1
                    for k in range(nc):
                        w = cands[k]
                        if (w[0] <= p0 and w[4] <= p4 and w[3] <= p3 and w[1] <= p1 and w[8] <= p8
                                and w[2] <= p2 and w[5] <= p5 and w[6] <= p6 and w[7] <= p7):
                            hit = k
                            break
                    if hit < 0:
                        nbad += 1
                        if nbad <= maxfail:
                            fail('%s: product of labels %s x %s -> %s, vector %s not covered by W'
                                 % (tag, L1, L2, Lp, [p0, p1, p2, p3, p4, p5, p6, p7, p8]))
                    elif hit > 0:   # move to front (speed only)
                        cands.insert(0, cands.pop(hit))
    return nprod, nbad


def fan(n):
    p = [1, 1, 1]
    while len(p) < n + 2:
        p.append(p[-2] + p[-3])
    return sum(p[i - 1] * p[n - 1 - i] for i in range(1, n)) + (n % 2)


def min_C(A, B):
    """min C(g', g'') over (L', g') in A, (L'', g'') in B with a' + b'' - 1 <= D0, b' + a'' - 1 <= D0."""
    best = None
    rB = {}
    for L, g in B:
        rB.setdefault(L, []).append(C_matrix_times(g))
    gA = {}
    for L, g in A:
        gA.setdefault(L, []).append(g)
    for L1, gs in gA.items():
        for L2, rs in rB.items():
            if L1[0] + L2[1] - 1 > D0 or L1[1] + L2[0] - 1 > D0:
                continue
            for g in gs:
                for r in rs:
                    c = (g[0] * r[0] + g[1] * r[1] + g[2] * r[2] + g[3] * r[3] + g[4] * r[4] + g[5] * r[5]
                         + g[6] * r[6] + g[7] * r[7] + g[8] * r[8])
                    if best is None or c < best:
                        best = c
    return best


def dec(fr, digits=5):
    """exact decimal string of a nonnegative Fraction, truncated (display only)."""
    q = fr.numerator * 10 ** digits // fr.denominator
    return '%d.%0*d' % (q // 10 ** digits, digits, q % 10 ** digits)


def main():
    t_start = time.time()
    here = os.path.dirname(os.path.abspath(__file__))
    fn = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, 'cert_v7b_D8_N8_7_5.pkl')
    print('certificate:', fn)
    step0()

    # ---- certificate
    with open(fn, 'rb') as fh:
        d = pickle.load(fh)
    if (d['D'], d['N0'], Fraction(d['PN'], d['QD']), d['K']) != (D0, N0_EXPECTED, LAM, KBITS):
        fail('parameters %s' % ((d['D'], d['N0'], d['PN'], d['QD'], d['K']),))
    W = []
    for L, rows in d['W'].items():
        L = tuple(L)
        assert len(L) == 2 and all(type(a) is int for a in L)
        for g in rows:
            g = tuple(g)
            if len(g) != 9 or any(type(x) is not int for x in g):
                fail('W entry is not 9 Python ints: %s %s' % (L, g))
                continue
            if any(x < 0 or x > CAP for x in g):
                fail('W entry outside [0, 2^25]: %s %s' % (L, g))
            W.append((L, g))
    print('   |W| = %d, labels %s..%s, max entry %d (2^25 = %d)'
          % (len(W), min(L for L, _ in W), max(L for L, _ in W), max(max(g) for _, g in W), CAP))
    ok('step 2: certificate loaded, D = 8, N0 = 8, lambda = 7/5, units 2^-20, entries in [0, 2^25]')

    Z = compute_Z()
    print('   max entry of Z_i: %d' % max(max(g) for i in Z for _, g in Z[i]))
    cover = Cover(W)

    # ---- Lemma 5.3 (tail invariance)
    t0 = time.time()
    total = bad = 0
    for i in range(2, N0_EXPECTED + 1):
        for j in range(2, N0_EXPECTED + 1):
            if i + j - 1 > N0_EXPECTED:
                n_, b_ = check_products(Z[i], Z[j], cover, '(a) Z_%d x Z_%d' % (i, j))
                total += n_
                bad += b_
    print('   (a): %d products so far, %d uncovered [%.1f s]' % (total, bad, time.time() - t0), flush=True)
    for i in range(2, N0_EXPECTED + 1):
        for A, B, tag in ((Z[i], W, '(b) Z_%d x W' % i), (W, Z[i], '(b) W x Z_%d' % i)):
            n_, b_ = check_products(A, B, cover, tag)
            total += n_
            bad += b_
    print('   (a)+(b): %d products so far, %d uncovered [%.1f s]' % (total, bad, time.time() - t0), flush=True)
    n_, b_ = check_products(W, W, cover, '(c) W x W')
    total += n_
    bad += b_
    if bad:
        fail('Lemma 5.3: %d of %d products not covered' % (bad, total))
    else:
        ok('step 3: |W| = %d: all %d products (a) (b) (c) covered [%.1f s]' % (len(W), total, time.time() - t0))

    # ---- (eq:bound) for 10 <= n <= 32
    t0 = time.time()
    lists = {s: Z[s] for s in Z}
    memo = {}

    def mc(s1, s2):
        key = (min(s1, N0_EXPECTED + 1), min(s2, N0_EXPECTED + 1))
        if key not in memo:
            A = lists[s1] if s1 <= N0_EXPECTED else W
            B = lists[s2] if s2 <= N0_EXPECTED else W
            memo[key] = min_C(A, B)
        return memo[key]

    kappa = mc(N0_EXPECTED + 1, N0_EXPECTED + 1)          # in units of 2^-40
    kappa_fr = Fraction(kappa, 1 << (2 * KBITS))
    print('   kappa_1 = %s (exact %s / 2^40)' % (dec(kappa_fr), kappa))
    rhs = {}
    for n in range(10, 33):
        ks = range(-(-(n - 3) // 3), (n - 2) // 2 + 1)
        cmin = min(mc(k + 2, n - k) for k in ks)
        rhs[n] = LAM ** n * Fraction(cmin, 1 << (2 * KBITS))
        fn_ = fan(n)
        lb = -(-rhs[n].numerator // rhs[n].denominator)   # ceil: mm(T) is an integer >= rhs
        flo = rhs[n].numerator // rhs[n].denominator
        rel = '>' if rhs[n] > fn_ else '<='
        print('   n = %2d: sizes %s, rhs = %s (floor %d, integer lower bound %d) %s f_n = %d'
              % (n, [(k + 2, n - k) for k in ks], dec(rhs[n], 1), flo, lb, rel, fn_))
        if not rhs[n] > fn_:
            fail('bound <= f_%d' % n)
        if n >= 3 * N0_EXPECTED and cmin != kappa:
            fail('n = %d >= 3 N0 but rhs != kappa_1 lambda^n' % n)
    expected_small = {10: 53, 11: 78, 12: 121, 13: 184, 14: 258, 15: 361, 16: 543}
    got_small = {n: -(-rhs[n].numerator // rhs[n].denominator) for n in expected_small}
    print('   table of the proof (n = 10..16): %s' % ('equal' if got_small == expected_small else
                                                     'DIFFERENT: %s' % got_small))
    n1 = 32
    c1 = kappa_fr * LAM ** n1 > (n1 - 1) * PSI1 ** (n1 - 2) + 1
    c2 = LAM * (n1 - 1) >= PSI1 * n1
    c3 = PSI1 ** 3 >= PSI1 + 1 and LAM > PSI1 and LAM >= 1 and n1 >= 3 * N0_EXPECTED
    c4 = all(fan(n) <= (n - 1) * PSI1 ** (n - 2) + 1 for n in range(3, 60))   # Lemma 5.5, sanity only
    print('   kappa_1 lambda^32 = %s > 31 psi\'^30 + 1 = %s: %s; 31 lambda >= 32 psi\': %s; '
          'psi\'^3 >= psi\' + 1, lambda > psi\', 32 >= 3 N0: %s; f_n <= (n-1) psi\'^(n-2) + 1 for n < 60: %s'
          % (dec(kappa_fr * LAM ** n1, 1), dec((n1 - 1) * PSI1 ** (n1 - 2) + 1, 1), c1, c2, c3, c4))
    if not (c1 and c2 and c3 and c4):
        fail('final induction conditions')
    else:
        ok('step 4: (eq:bound) > f_n for 10 <= n <= 32, and the induction from n_1 = 32 [%.1f s]'
           % (time.time() - t0))

    print('total time %.1f s' % (time.time() - t_start))
    if FAILS:
        print('FAILED: %d failure(s); first: %s' % (len(FAILS), FAILS[0]))
        sys.exit(1)
    print('ALL OK')


if __name__ == '__main__':
    main()
