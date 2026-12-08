"""Exact verification for research_fan/fan_theorem_v6.tex.  Integer / Fraction arithmetic only; uses mmcore.py.

  python verify_fan_v6.py          sections A-G (about 4 minutes)

Notation as in fan_theorem_v5.tex.  New objects: pockets with m = 2 triangles have two shapes,
  'A' = tree (None, (None, None))  (diagonal w1 t: t is the apex of the pocket),
  'B' = tree ((None, None), None)  (diagonal s w2: s is the apex), the mirror image of 'A'.
Block sums: for a block length l and a set R of k positions in [1, l] containing 1,
  BS(l, R) = sum_{i in R} p_{i-1} p_{l-i};  Bmin(l, k) = min over such R;  blo(l, k) = analytic lower bound.
"""
import sys, time, itertools
from functools import lru_cache
from collections import Counter
from mmcore import trees, size, vec, glue, close, E, fan_formula
sys.setrecursionlimit(10000)
T0 = time.time()
def ok(msg): print(f"OK  {msg}   [{time.time() - T0:.1f}s]", flush=True)

P = [1, 1, 1]
while len(P) < 900: P.append(P[-2] + P[-3])
def p(k): return P[k] if k >= 0 else 0

# ------------------------------------------------------------------ shared machinery (as in verify_fan_v5.py)
Mi, Ui, Fi = 0, 1, 2
def ix(a, b): return 3 * a + b
def MQ_from_vec(y):
    Mx = [[0] * 3 for _ in range(3)]
    for tau in range(3):
        Mx[tau][Mi] = y[ix(Ui, tau)] + y[ix(Fi, tau)]; Mx[tau][Fi] = y[ix(Mi, tau)]
    Mx[Mi][Fi] += sum(y[ix(a, b)] for a in (Ui, Fi) for b in (Ui, Fi))
    for tau in range(3): Mx[tau][Ui] = Mx[tau][Fi]
    Mx[Mi][Ui] += y[ix(Ui, Mi)]; Mx[Fi][Ui] += y[ix(Ui, Ui)] + y[ix(Ui, Fi)]
    return Mx
A3 = [[0, 1, 1], [1, 0, 0], [0, 1, 0]]
def mul(X, Y): return [[sum(X[i][k] * Y[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
def app(X, v): return tuple(sum(X[i][j] * v[j] for j in range(3)) for i in range(3))
APOW = [[[1, 0, 0], [0, 1, 0], [0, 0, 1]]]
for _ in range(40): APOW.append(mul(A3, APOW[-1]))
XS = [(1, 0, 0)]
for _ in range(400): XS.append(app(A3, XS[-1]))
def Bf(x, y): return x[0] * (y[1] + y[2]) + x[1] * (y[0] + y[1]) + x[2] * y[0]
EV = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
@lru_cache(None)
def Gam(t):
    m = size(t); Mx = MQ_from_vec(vec(t))
    cols = [tuple(Mx[i][s] - APOW[m + 1][i][s] for i in range(3)) for s in range(3)]
    return tuple(tuple(Bf(cols[s], EV[u]) for u in range(3)) for s in range(3))
def gam(t, i, k):
    G = Gam(t); xi, xk = XS[i], XS[k]
    return sum(xi[s] * G[s][u] * xk[u] for s in range(3) for u in range(3))
def DQ_pos(t, n, S, a, b):
    """exact D_Q for the pocket t on z_a z_b, neighbour positions S (fan_theorem_v4, Lemma 3)"""
    g = sum((p(r - 1) * gam(t, a - r, n - b) if r <= a else p(n - 1 - r) * gam(t, a, r - b)) for r in S)
    return g - sum(p(i - 1) * p(n - 1 - i) for i in range(a + 1, b))
EAR, SA, SB = trees(1)[0], trees(2)[0], trees(2)[1]
assert SA == (None, (None, None)) and SB == ((None, None), None)
assert Gam(SA) == ((0, 1, 1), (0, 1, 2), (0, 1, 1)) and Gam(SB) == ((0, 0, 0), (1, 1, 1), (1, 2, 1))
assert Gam(EAR) == ((0, 0, 0), (0, 1, 1), (0, 1, 1))

def N0(m): return ((p(m), p(m - 1)), (p(m - 1), p(m) + p(m - 2)))
def U0(ms):
    v_ = [0, 1]
    for m in ms:
        N = N0(m)
        out = [v_[0] * N[0][0] + v_[1] * N[1][0], v_[0] * N[0][1] + v_[1] * N[1][1]]
        v_ = [out[1], out[0]]
    return v_[0]
def nof(ms): return 2 + len(ms) + sum(ms)
def comps(total, parts):
    if parts == 1: yield (total,); return
    for a in range(total + 1):
        for rest in comps(total - a, parts - 1): yield (a,) + rest

# ------------------------------------------------------------------ A. Padovan facts and the block lemma
for k in range(0, 800):
    assert p(k + 3) == p(k + 1) + p(k) and p(k + 1) >= p(k)
for x in range(1, 150):
    for y in range(1, 150):
        assert p(x) * p(y) >= p(x + y - 2)                       # (F4)
        if x != 2 and y != 2: assert p(x) * p(y) >= 2 * p(x + y - 4)   # Lemma 1(a)
# base cases of the induction proving Lemma 1(a) for x, y >= 3, x, y != 2 (then recurrence in x, in y)
for x in range(3, 6):
    for y in range(3, 6): assert p(x) * p(y) >= 2 * p(x + y - 4)
for l in range(5, 400): assert p(l - 1) >= 2 * p(l - 5)          # the term i = l is not exceptional
def blo(l, k):
    if k == 0: return 0
    return p(l - 1) + min(k - 1, 2) * p(l - 3) + max(0, k - 3) * 2 * p(l - 5)
@lru_cache(None)
def Bmin(l, k):
    """exact minimum of BS(l, R) over R subset [1, l], 1 in R, |R| = k (k = 0: empty set)"""
    if k == 0: return 0
    assert 1 <= k <= l
    w = sorted(p(i - 1) * p(l - i) for i in range(2, l + 1))
    return p(l - 1) + sum(w[:k - 1])
# Bmin by brute force over subsets for small l
for l in range(1, 13):
    for k in range(1, l + 1):
        bf = min(sum(p(i - 1) * p(l - i) for i in R) for R in itertools.combinations(range(1, l + 1), k) if 1 in R)
        assert bf == Bmin(l, k)
for l in range(1, 120):
    for k in range(1, l + 1): assert Bmin(l, k) >= blo(l, k)
ok("A: Padovan recurrence; p_x p_y >= p_{x+y-2}; p_x p_y >= 2 p_{x+y-4} (x, y != 2); block minima Bmin = brute force "
   "(l <= 12) and Bmin >= blo (l < 120)")

# ------------------------------------------------------------------ B. the m = 2 gain formula (Lemma 2)
def lowA(n, S, a):
    """right-hand side of Lemma 2 for shape A on z_a z_{a+3}: exact block form, extras dropped"""
    b = a + 3; al, be = a - 1, n - b - 1
    AL = [r for r in S if r < a] + [a]                  # positions 1..alpha, plus alpha + 1 = a
    SR = [n - r for r in S if r > b]                    # right positions counted from z_{n-1}
    return (p(be) * sum(p(r - 1) * p(al + 2 - r) for r in AL) + p(al + 2) * sum(p(r - 1) * p(be - r) for r in SR)
            - p(al + 1) * p(be + 2) - p(al + 2) * p(be + 1))
def extrasA(n, S, a):
    b = a + 3; c = n - b
    ex = sum(p(r - 1) * XS[a - r][1] * XS[c][2] for r in S if r < a)
    ex += sum(p(n - 1 - r) * XS[a][1] * XS[r - b][2] for r in S if r > b)
    return ex
cnt = 0
for n in range(7, 19):
    for a in range(1, n - 3):
        b = a + 3
        if b > n - 1: continue
        others = [r for r in range(1, n) if r not in (1, a, b, n - 1) and not (a < r < b)]
        for k in range(0, min(len(others), 4) + 1):
            for extra in itertools.combinations(others, k):
                S = sorted(set((1, a, b, n - 1)) | set(extra))
                DA = DQ_pos(SA, n, S, a, b)
                assert DA == lowA(n, S, a) + extrasA(n, S, a)
                # mirror: shape B at the reflected position
                Sm = sorted(n - r for r in S); am, bm = n - b, n - a
                assert DQ_pos(SB, n, Sm, am, bm) == DA
                cnt += 1
ok(f"B: Lemma 2 (exact gain formula of an m = 2 pocket, shape A) and the mirror symmetry A <-> B on {cnt} contexts, n <= 18")

# ------------------------------------------------------------------ C. Proposition 3: deg v >= 7 => D_Q >= 0 for m = 2
LSMALL = 12
def Bs(l, k): return Bmin(l, k) if l <= LSMALL else blo(l, k)
def G2(al, be, kL, kR):
    return p(be) * Bs(al + 2, kL + 1) + p(al + 2) * Bs(be, kR) - p(al + 1) * p(be + 2) - p(al + 2) * p(be + 1)
def admissible(al, be, kL, kR):
    return (al == 0) == (kL == 0) and (be == 0) == (kR == 0) and kL <= al and kR <= be
AL0, BE0 = LSMALL - 1, LSMALL + 1        # blo is used for alpha + 2 > 12 and beta > 12
nb = Counter()
for kL in range(0, 6):
    kR = 5 - kL
    # both small: direct
    for al in range(0, AL0):
        for be in range(0, BE0):
            if admissible(al, be, kL, kR): assert G2(al, be, kL, kR) >= 0; nb['direct'] += 1
    # alpha small, beta >= BE0: linear recurrence in beta (kR >= 1 here, blo indices >= 0)
    for al in range(0, AL0):
        if not admissible(al, BE0, kL, kR): continue
        for be in range(BE0, BE0 + 3): assert G2(al, be, kL, kR) >= 0
        for be in range(BE0, BE0 + 6):
            assert G2(al, be + 3, kL, kR) == G2(al, be + 1, kL, kR) + G2(al, be, kL, kR)
        nb['1D beta'] += 1
    # beta small, alpha >= AL0
    for be in range(0, BE0):
        if not admissible(AL0, be, kL, kR): continue
        for al in range(AL0, AL0 + 3): assert G2(al, be, kL, kR) >= 0
        for al in range(AL0, AL0 + 6):
            assert G2(al + 3, be, kL, kR) == G2(al + 1, be, kL, kR) + G2(al, be, kL, kR)
        nb['1D alpha'] += 1
    # both large: 2D base points
    if admissible(AL0, BE0, kL, kR):
        for al in range(AL0, AL0 + 3):
            for be in range(BE0, BE0 + 3): assert G2(al, be, kL, kR) >= 0
        for al in range(AL0, AL0 + 4):
            for be in range(BE0, BE0 + 4):
                assert G2(al + 3, be, kL, kR) == G2(al + 1, be, kL, kR) + G2(al, be, kL, kR)
                assert G2(al, be + 3, kL, kR) == G2(al, be + 1, kL, kR) + G2(al, be, kL, kR)
        nb['2D'] += 1
# admissibility of large regions does not depend on the exact value of alpha / beta beyond the thresholds
for kL in range(0, 6):
    for al in range(AL0, 200):
        assert admissible(al, BE0, kL, 5 - kL) == admissible(AL0, BE0, kL, 5 - kL)
# independent sanity check: exact D_Q of shape A in all contexts with d = 7, n <= 17
neg = 0
for n in range(10, 18):
    for a in range(1, n - 3):
        b = a + 3
        others = [r for r in range(1, n) if r not in (1, a, b, n - 1) and not (a < r < b)]
        need = 7 - len(set((1, a, b, n - 1)))
        if need < 0 or need > len(others): continue
        for extra in itertools.combinations(others, need):
            S = sorted(set((1, a, b, n - 1)) | set(extra))
            assert DQ_pos(SA, n, S, a, b) >= 0
print(f"    cases: {dict(nb)}")
ok("C: Proposition 3 -- if deg v >= 7, every pocket with m = 2 has D_Q >= 0 (all n; base points); "
   "direct check of all d = 7 contexts with n <= 17")

# ------------------------------------------------------------------ D. Theorem 5: compositions with <= 5 pockets
NMIN = 17
def tree_of(letter):
    return {1: EAR, 'A': SA, 'B': SB}[letter]
def small_D(ms, letters):
    """D_Q of every pocket with m <= 2 (ears and the two m = 2 shapes), by the exact gain formula"""
    n = nof(ms); S = [1]
    for m in ms: S.append(S[-1] + m + 1)
    assert S[-1] == n - 1
    out = {}
    for j, L in enumerate(letters):
        if L in (1, 'A', 'B'):
            out[j] = DQ_pos(tree_of(L), n, S, S[j], S[j + 1])
    return out
def inst(shape, var, vals):
    ms, letters = [], []
    for i, x in enumerate(shape):
        if i in var: m = vals[var.index(i)]; L = '*'
        elif isinstance(x, tuple): m = x[1]; L = '*'
        elif x in ('A', 'B'): m = 2; L = x
        else: m = x; L = x
        ms.append(m); letters.append(L)
    return tuple(ms), tuple(letters)
def Ffuncs(ms, letters):
    ED = small_D(ms, letters); u = U0(ms); ks = sorted(ED)
    return [4 * sum(ED[j] for j in s) + 3 * u for k in range(1, len(ks) + 1) for s in itertools.combinations(ks, k)]
st = Counter()
def check_box(shape, M):
    var = [i for i, x in enumerate(shape) if x == '*']
    ms0, L0 = inst(shape, var, M)
    if nof(ms0) < NMIN or U0(ms0) < 5: return False
    for e in itertools.product(range(3), repeat=len(var)):
        vals = [a + b for a, b in zip(M, e)]
        if min(Ffuncs(*inst(shape, var, vals)), default=0) < 0: return False
    for k in range(len(var)):                # sanity: the recurrence (Lemma 4) at the corner
        f = []
        for s in range(4):
            vals = list(M); vals[k] += s; f.append(Ffuncs(*inst(shape, var, vals)))
        assert all(f[3][i] == f[1][i] + f[0][i] for i in range(len(f[0])))
    return True
def leaf_ok(ms, letters):
    ED = small_D(ms, letters); negs = sum(min(x, 0) for x in ED.values())
    return negs == 0 or negs + U0(ms) - nof(ms) % 2 > 0
def verify(shape, M, depth=0):
    st['nodes'] += 1
    var = [i for i, x in enumerate(shape) if x == '*']
    if not var:
        ms, letters = inst(shape, var, [])
        if nof(ms) < NMIN: st['leaves n < 17 (not claimed)'] += 1; return True
        st['leaves n >= 17 checked directly'] += 1
        return leaf_ok(ms, letters)
    if check_box(shape, M): st['boxes by base points'] += 1; return True
    assert depth < 60
    k = min(range(len(var)), key=lambda t: M[t])
    sh = list(shape); sh[var[k]] = ('f', M[k])
    M3 = list(M); M3[k] += 1
    return verify(sh, M[:k] + M[k + 1:], depth + 1) and verify(shape, M3, depth + 1)
nsh = 0
for npk in range(2, 6):
    for shape in itertools.product([0, 1, 'A', 'B', '*'], repeat=npk):
        if not any(x in (1, 'A', 'B') for x in shape): continue
        nsh += 1
        assert verify(list(shape), [3] * shape.count('*')), shape
print(f"    {nsh} shapes, {dict(st)}")
ok("D: Theorem 5 -- n >= 17, at most 5 pockets: if some pocket with m <= 2 has D_Q < 0 then "
   "sum_{m_Q <= 2} min(D_Q, 0) + U0 - [n odd] > 0 (>= U0/4 - 1 >= 1/4 on every accepted box)")

# ------------------------------------------------------------------ E. independent cross-check by enumeration
worst = {}
for n in range(17, 21):
    w = None
    for d in range(3, 7):
        for ms in comps(n - 1 - d, d - 1):
            twos = [j for j, m in enumerate(ms) if m == 2]
            if not any(m in (1, 2) for m in ms): continue
            for ch in itertools.product('AB', repeat=len(twos)):
                letters = list(ms)
                for j, c in zip(twos, ch): letters[j] = c
                letters = tuple(x if (x in (1, 'A', 'B')) else ('*' if x >= 3 else x) for x in letters)
                ED = small_D(ms, letters); negs = sum(min(x, 0) for x in ED.values())
                if negs < 0:
                    sl = negs + U0(ms) - n % 2; assert sl > 0
                    w = sl if w is None else min(w, sl)
    worst[n] = w
print("    min slack by n (d <= 6):", worst)
# and: no pocket with m <= 2 is negative when d >= 7 (n <= 18)
for n in range(10, 19):
    for d in range(7, n - 1):
        for ms in comps(n - 1 - d, d - 1):
            twos = [j for j, m in enumerate(ms) if m == 2]
            for ch in itertools.product('AB', repeat=len(twos)):
                letters = list(ms)
                for j, c in zip(twos, ch): letters[j] = c
                letters = tuple(x if (x in (1, 'A', 'B')) else '*' for x in letters)
                assert min(small_D(ms, letters).values(), default=0) >= 0
ok("E: enumeration of all compositions and m = 2 shapes: Theorem 5 for 17 <= n <= 20; no negative pocket with m <= 2 "
   "when d >= 7 (n <= 18)")

# ------------------------------------------------------------------ F. (P2) for m >= 3: the collapse bound and its limit
mu_exact = {3: 4, 4: 5, 5: 10, 6: 15, 7: 24, 8: 36, 9: 55}
def mu(m): return mu_exact[m] if m in mu_exact else fan_formula(m + 2) - p(m + 3)
def collapse_ok(d, m, a, c):
    """mu_m * W_ear >= loss for every S with |S| = d (worst positions via exact block minima)"""
    L = sum(p(a + j - 1) * p(c + m - j) for j in range(1, m + 1))
    for kL in range(0, d - 1):
        kR = d - 2 - kL
        if (a == 1) != (kL == 0) or (c == 1) != (kR == 0) or kL > a - 1 or kR > c - 1: continue
        if mu(m) * (p(c - 1) * Bmin(a - 1, kL) + p(a - 1) * Bmin(c - 1, kR)) < L: return False
    return True
fails = Counter()
for d in (8, 9, 10):
    for m in range(3, 26):
        for a in range(1, 30):
            for c in range(1, 30):
                if not collapse_ok(d, m, a, c): fails[(d, 'm<=9' if m <= 9 else 'm>=10')] += 1
print("    collapse-bound failures (m < 26, a, c < 30):", dict(fails))
assert fails[(10, 'm<=9')] == 0 and fails[(10, 'm>=10')] == 0 and fails[(9, 'm>=10')] == 0
assert fails[(9, 'm<=9')] > 0
ok("F: (exploratory) the track1 collapse bound with exact block minima closes (P2) for d >= 10 (all m) and d >= 9 "
   "(m >= 10) in the tested range, and fails at d = 9 for m = 4 (mu_4 = 5)")

# ------------------------------------------------------------------ G. bounded maximum degree: exact minima of mm
def pareto(vs):
    vs = sorted(set(vs), key=sum); out = []
    for x in vs:
        if any(all(y[i] <= x[i] for i in range(9)) for y in out): continue
        out.append(x)
    return out
def min_mm_bounded(D, NMAX):
    Fm = [dict() for _ in range(NMAX)]; Fm[0][(1, 1)] = [E]; res = {}
    for m in range(1, NMAX - 1):
        cand = {}
        for i in range(m):
            j = m - 1 - i
            for (ds1, dt1), L1 in Fm[i].items():
                for (ds2, dt2), L2 in Fm[j].items():
                    if dt1 + ds2 > D or ds1 + 1 > D or dt2 + 1 > D: continue
                    lst = cand.setdefault((ds1 + 1, dt2 + 1), [])
                    for x in L1:
                        for y in L2: lst.append(glue(x, y))
        Fm[m] = {k: pareto(v) for k, v in cand.items()}
        res[m + 2] = min(close(x) for L in Fm[m].values() for x in L)
    return res
# sanity: brute force over all triangulations for n <= 10
def degs_of_tree(t):
    m = size(t); deg = [0] * (m + 2); deg[0] += 1; deg[m + 1] += 1
    def rec(t, i, j):
        if t is None: return
        k = i + size(t[0]) + 1
        for u, v in ((i, k), (k, j)): deg[u] += 1; deg[v] += 1
        rec(t[0], i, k); rec(t[1], k, j)
    rec(t, 0, m + 1); return deg
for D in (4, 5, 6):
    res = min_mm_bounded(D, 11)
    for n in range(5, 11):
        bf = min(close(vec(t)) for t in trees(n - 2) if max(degs_of_tree(t)) <= D)
        assert bf == res[n], (D, n)
tab = {}
for D, NM in ((5, 18), (6, 17), (8, 16)):
    res = min_mm_bounded(D, NM)
    tab[D] = {n: (res[n], fan_formula(n)) for n in sorted(res) if n >= 7}
    for n in range(10, NM): assert res[n] > fan_formula(n)
for D in tab: print(f"    Delta <= {D}: n: (min mm, f_n):", tab[D])
ok("G: (verified, not used in proofs) exact minimum of mm over triangulations with maximum degree <= D "
   "(D = 5: n <= 18, D = 6: n <= 17, D = 8: n <= 16) is > f_n for n >= 10; DP checked against brute force n <= 10")
print(f"ALL OK  total runtime {time.time() - T0:.1f}s")
