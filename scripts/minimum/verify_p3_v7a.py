"""Exact verification for research_fan/p3_v7a.tex.  Integer arithmetic only (one Fraction-free informational
section H uses integer ratios).  Uses mmcore.py (same folder).

  python verify_p3_v7a.py        sections A-H (about 1-3 minutes)

Notation (fan_theorem_v4/v5/v6, research_v5_antigravity/track1):
  p_k Padovan (p_0 = p_1 = p_2 = 1, p_k = 0 for k < 0); a pocket on z_a z_b with m = b - a - 1 triangles,
  c = n - b, alpha = a - 1, beta = c - 1;  loss L_m(a, c) = sum_{j=1}^m p_{a+j-1} p_{c+m-j};
  S_m = sum_{j=1}^m p_{j-1} p_{m-j};  block sums BS(l, R) = sum_{i in R} p_{i-1} p_{l-i};
  Bmin(l, k) = min BS(l, R) over R subset [1, l], 1 in R, |R| = k;
  Bstar(l, k) = p_{l-1} + min(k-1,2) p_{l-3} + min(max(k-3,0),2) 2 p_{l-5} + max(k-5,0) (2/3) p_{l-1}
  (we store B3 = 3 * Bstar, an integer);  W(alpha, beta) = p_beta B(alpha, kL) + p_alpha B(beta, kR) with
  B = Bmin for l < 12 and Bstar for l >= 12;  mu_m = exact min of M_Q^min (m <= 9), S_{m+1} - p_{m+3} (m >= 10).
"""
import sys, time, itertools
from functools import lru_cache
from mmcore import trees, size, vec, close, fan_formula
sys.setrecursionlimit(10000)
T0 = time.time()
def ok(msg): print(f"OK  {msg}   [{time.time() - T0:.1f}s]", flush=True)

P = [1, 1, 1]
while len(P) < 3000: P.append(P[-2] + P[-3])
def p(k): return P[k] if k >= 0 else 0
def Sconv(m): return sum(p(j - 1) * p(m - j) for j in range(1, m + 1))
def Lm(m, a, c): return sum(p(a + j - 1) * p(c + m - j) for j in range(1, m + 1))

# ------------------------------------------------------------------ gain matrices (as in verify_fan_v6.py)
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
for _ in range(600): XS.append(app(A3, XS[-1]))
def Bf(x, y): return x[0] * (y[1] + y[2]) + x[1] * (y[0] + y[1]) + x[2] * y[0]
EV = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
@lru_cache(None)
def Gam(t):
    m = size(t); Mx = MQ_from_vec(vec(t))
    cols = [tuple(Mx[i][s] - APOW[m + 1][i][s] for i in range(3)) for s in range(3)]
    return tuple(tuple(Bf(cols[s], EV[u]) for u in range(3)) for s in range(3))
def dot(x, G, y): return sum(x[s] * G[s][u] * y[u] for s in range(3) for u in range(3))
def gam(t, i, k): return dot(XS[i], Gam(t), XS[k])
def DQ_pos(t, n, S, a, b):
    """exact D_Q of the pocket t on z_a z_b with neighbour positions S (fan_theorem_v4, Lemma 3(3))"""
    g = sum((p(r - 1) * gam(t, a - r, n - b) if r <= a else p(n - 1 - r) * gam(t, a, r - b)) for r in S)
    return g - sum(p(i - 1) * p(n - 1 - i) for i in range(a + 1, b))
def Mmin(G):
    return min(G[1][1], G[0][1] + G[2][1], G[1][0] + G[1][2], G[0][0] + G[0][2] + G[2][0] + G[2][2])
def mirror(t): return None if t is None else (mirror(t[1]), mirror(t[0]))

# ------------------------------------------------------------------ A. Padovan lemmas
for k in range(-1, 2900): assert p(k + 3) == p(k + 1) + p(k)          # recurrence for k >= -1
for k in range(0, 2900): assert p(k + 1) >= p(k)
# Lemma 1 (kappa): 3 p_x p_y >= 2 p_{x+y} for x >= 1, y >= 0, x, y not in {2, 4}.
def kap(x, y): return 3 * p(x) * p(y) - 2 * p(x + y)
for x in range(5, 8):                        # quadrant x, y >= 5: 2D base points
    for y in range(5, 8): assert kap(x, y) >= 0
for x in (1, 3):                             # strips x in {1, 3}, y >= 5: 1D base points in y
    for y in range(5, 8): assert kap(x, y) >= 0
for y in (0, 1, 3):                          # strips y in {0, 1, 3}, x >= 5
    for x in range(5, 8): assert kap(x, y) >= 0
for x in (1, 3):
    for y in (0, 1, 3): assert kap(x, y) >= 0
for x in range(1, 400):                      # direct confirmation
    for y in range(0, 400):
        if x not in (2, 4) and y not in (2, 4): assert kap(x, y) >= 0
assert kap(7, 7) == 1                        # (2/3 is nearly sharp: inf p_x p_y / p_{x+y} = 25/37)
# p_{l-1} >= 3 p_{l-5} for l >= 12 (base l = 12, 13, 14) and p_{l-3} <= 2 p_{l-5} (monotonicity)
for l in range(12, 15): assert p(l - 1) >= 3 * p(l - 5)
for l in range(12, 2000): assert p(l - 1) >= 3 * p(l - 5) and p(l - 3) <= 2 * p(l - 5)
@lru_cache(None)
def Bmin(l, k):
    if k == 0: return 0
    assert 1 <= k <= l
    w = sorted(p(i - 1) * p(l - i) for i in range(2, l + 1))
    return p(l - 1) + sum(w[:k - 1])
for l in range(1, 14):                       # the sorted formula equals the brute-force minimum
    for k in range(1, l + 1):
        bf = min(sum(p(i - 1) * p(l - i) for i in R) for R in itertools.combinations(range(1, l + 1), k) if 1 in R)
        assert bf == Bmin(l, k)
def B3star(l, k):
    """3 * Bstar(l, k)"""
    if k == 0: return 0
    t = k - 1; u = min(t, 2); t -= u; w = min(t, 2); t -= w
    return 3 * p(l - 1) + 3 * u * p(l - 3) + 6 * w * p(l - 5) + 2 * t * p(l - 1)
for l in range(12, 400):
    for k in range(1, min(l, 30) + 1): assert B3star(l, k) <= 3 * Bmin(l, k)
for l in range(12, 30):                      # Bstar satisfies the recurrence in l (l >= 12)
    for k in range(1, 9): assert B3star(l + 3, k) == B3star(l + 1, k) + B3star(l, k)
L0 = 12
def B3(l, k): return 3 * Bmin(l, k) if l < L0 else B3star(l, k)
ok("A: Padovan recurrence; Lemma 1 (3 p_x p_y >= 2 p_{x+y}, x, y not in {2,4}; base points + direct x, y < 400); "
   "Bmin = brute force (l <= 13); Lemma 2 (Bmin >= Bstar for l >= 12, checked l < 400); Bstar recurrence")

# ------------------------------------------------------------------ B. scalar pocket gains, collapse, identities
MU = {}
for m in range(1, 10):
    vals = [Mmin(Gam(t)) for t in trees(m)]
    MU[m] = min(vals)
    for t in trees(m):                        # track1 Lemma (Gamma sums): M_Q^min >= mm(Q) - p_{m+3}
        assert Mmin(Gam(t)) >= close(vec(t)) - p(m + 3)
        assert all(x >= 0 for row in Gam(t) for x in row)
assert [MU[m] for m in range(1, 10)] == [1, 1, 4, 5, 10, 15, 24, 36, 55], MU
def mu(m): return MU[m] if m <= 9 else Sconv(m + 1) - p(m + 3)
for m in range(10, 17): assert fan_formula(m + 2) - p(m + 3) >= mu(m)          # f_{m+2} >= S_{m+1}
for m in range(10, 13): assert mu(m) >= 0
for m in range(13, 1500): assert mu(m) - mu(m - 2) - mu(m - 3) == p(m + 2)   # so mu(m) >= 0 for all m >= 10
for m in range(10, 1500): assert mu(m) > 0
# identities used in the m-recurrence
for m in range(3, 60): assert Sconv(m + 1) - Sconv(m - 1) - Sconv(m - 2) == p(m + 2)
for a in range(1, 25):
    for c in range(1, 25):
        for m in range(4, 40):
            assert Lm(m, a, c) - Lm(m - 2, a, c) - Lm(m - 3, a, c) == \
                p(a + m - 3) * p(c - 1) + p(a + m - 2) * p(c + 1) + p(a + m - 1) * p(c)
# the loss in D_Q equals L_m(a, c)
for n in range(6, 30):
    for a in range(1, n - 2):
        for b in range(a + 2, n):
            assert sum(p(i - 1) * p(n - 1 - i) for i in range(a + 1, b)) == Lm(b - a - 1, a, n - b)
# the collapse inequality (track1, Lemma 5) on all contexts with n <= 15, m <= 5, |S| <= 7
def Wear(n, a, b, S):
    al, be = a - 1, n - 1 - b
    return (p(be) * sum(p(r - 1) * p(a - 1 - r) for r in S if r < a)
            + p(al) * sum(p(n - 1 - r) * p(r - 1 - b) for r in S if r > b))
cnt = 0
for n in range(6, 16):
    for a in range(1, n - 2):
        for b in range(a + 2, min(a + 7, n)):
            m = b - a - 1
            others = [r for r in range(1, n) if r not in (1, a, b, n - 1) and not (a < r < b)]
            for k in range(0, min(len(others), 3) + 1):
                for extra in itertools.combinations(others, k):
                    S = sorted(set((1, a, b, n - 1)) | set(extra))
                    W = Wear(n, a, b, S); L = Lm(m, a, n - b)
                    for t in trees(m):
                        assert DQ_pos(t, n, S, a, b) >= Mmin(Gam(t)) * W - L
                        cnt += 1
ok(f"B: mu_m = 1,1,4,5,10,15,24,36,55 (m = 1..9, all {sum(len(trees(m)) for m in range(1, 10))} pockets); "
   f"M_Q^min >= mm(Q) - p_(m+3); mu_m >= 0 (m >= 10); S- and L-recurrences; collapse checked on {cnt} contexts")

# ------------------------------------------------------------------ C. Theorem 3 (m >= 3) at d = 9 and d = 10
def adm(al, be, kL, kR):
    return (al == 0) == (kL == 0) and (be == 0) == (kR == 0) and kL <= al and kR <= be
def W3(al, be, kL, kR): return p(be) * B3(al, kL) + p(al) * B3(be, kR)
GRID = range(0, L0 + 3)                      # Phi = [0, 14]^2
def special(d, m, al, be, kL, kR):
    """the cases handled by the exact gain matrices (Lemma 6): d = 9, m = 4, (alpha, kL) = (2, 1) or mirror"""
    return d == 9 and m == 4 and ((al == 2 and kL == 1) or (be == 2 and kR == 1))
MDIRECT = range(3, 13)                       # direct checks in m; recurrence from m = 13 on
def check_point(d, al, be, kL, kR):
    """G(m) = mu_m W - L_m(a, c) >= 1 for all m >= 3 (except the special m = 4 cases), at one point of Phi"""
    w3 = W3(al, be, kL, kR); a, c = al + 1, be + 1
    for m in MDIRECT:
        if special(d, m, al, be, kL, kR): continue
        assert mu(m) * w3 - 3 * Lm(m, a, c) >= 3, (d, al, be, kL, kR, m)
    for m in (13, 14, 15):                   # h(m) >= 0 at three base values -> for all m >= 13
        assert w3 * p(m + 2) - 3 * (p(c - 1) * p(a + m - 3) + p(c + 1) * p(a + m - 2) + p(c) * p(a + m - 1)) >= 0
    # sanity: G(m) = G(m-2) + G(m-3) + h(m) for m >= 13, and G >= 1 well beyond the direct range
    for m in range(13, 40):
        G = lambda mm: mu(mm) * w3 - 3 * Lm(mm, a, c)
        h = w3 * p(m + 2) - 3 * (p(c - 1) * p(a + m - 3) + p(c + 1) * p(a + m - 2) + p(c) * p(a + m - 1))
        assert G(m) == G(m - 2) + G(m - 3) + h and G(m) >= 3
    return min(mu(m) * w3 - 3 * Lm(m, a, c) for m in MDIRECT if not special(d, m, al, be, kL, kR))
for d in (9, 10):
    npts = 0; mn = None
    for kL in range(0, d - 1):
        kR = d - 2 - kL
        for al in GRID:
            for be in GRID:
                if not adm(al, be, kL, kR): continue
                g = check_point(d, al, be, kL, kR); npts += 1
                mn = g if mn is None else min(mn, g)
        # admissibility is constant for alpha >= 12 (resp. beta >= 12)
        for x in range(L0, 300):
            assert adm(x, L0, kL, kR) == adm(L0, L0, kL, kR) and adm(L0, x, kL, kR) == adm(L0, L0, kL, kR)
    # recurrence in alpha (resp. beta) of F_m for alpha >= 12 (resp. beta >= 12), sample check
    for kL in range(1, d - 2):
        kR = d - 2 - kL
        for m in (3, 4, 7, 12, 20):
            F = lambda al, be: mu(m) * W3(al, be, kL, kR) - 3 * Lm(m, al + 1, be + 1)
            for al in range(L0, L0 + 6):
                for be in list(range(kR, 8)) + list(range(L0, L0 + 6)):
                    if adm(al, be, kL, kR):
                        assert F(al + 3, be) == F(al + 1, be) + F(al, be)
            for be in range(L0, L0 + 6):
                for al in list(range(kL, 8)) + list(range(L0, L0 + 6)):
                    if adm(al, be, kL, kR):
                        assert F(al, be + 3) == F(al, be + 1) + F(al, be)
    print(f"    d = {d}: {npts} points of Phi x splits, min_(m <= 12) 3*G = {mn}")
ok("C: Theorem 3 core -- at every point of Phi = [0,14]^2 and every split kL + kR = d - 2 (d = 9, 10): "
   "mu_m W - L_m >= 1 for 3 <= m <= 12, h(13), h(14), h(15) >= 0; for d = 10 no exception, "
   "for d = 9 the only exceptions are m = 4 with (alpha, kL) = (2, 1) or (beta, kR) = (2, 1)")

# confirm that the exceptions are genuine failures of the collapse bound (so Lemma 6 is needed at d = 9)
fails = []
for kL, kR in ((1, 6),):
    for be in GRID:
        if adm(2, be, kL, kR):
            if 5 * W3(2, be, kL, kR) - 3 * Lm(4, 3, be + 1) < 3: fails.append(be)
assert fails, "expected collapse failures at d = 9, m = 4, alpha = 2"
print(f"    collapse bound fails at d = 9, m = 4, alpha = 2, kL = 1 for beta in {fails}")

# ------------------------------------------------------------------ D. Lemma 6: m = 4, alpha = 2, S_L = {1}, kR = 6
def special_low3(t, be):
    """3 * (lower bound of Lemma 6) for the pocket t (m = 4) at a = 3, c = be + 1, S_L = {1}, |S_R| = 6"""
    G = Gam(t); c = be + 1
    exact_part = dot(XS[2], G, XS[c]) + dot(XS[0], G, XS[c]) + p(be) * dot(XS[3], G, XS[0])
    return 3 * exact_part + 5 * p(2) * B3(be, 6) - 3 * Lm(4, 3, c)
mn = None
for t in trees(4):
    for be in range(6, L0 + 3): v = special_low3(t, be); assert v >= 3, (t, be, v); mn = v if mn is None else min(mn, v)
    for be in range(L0, L0 + 10): assert special_low3(t, be + 3) == special_low3(t, be + 1) + special_low3(t, be)
# the bound of Lemma 6 is below the exact D_Q in every context with n <= 20 (S_L = {1}, |S_R| = 6)
cnt = 0
for t in trees(4):
    for n in range(15, 21):
        a, b = 3, 8; c = n - b; be = c - 1
        right = [r for r in range(b + 1, n - 1)]
        for extra in itertools.combinations(right, 5):
            S = sorted({1, a, b, n - 1} | set(extra))
            assert len(S) == 9
            SR = [n - r for r in S if r > b]
            G = Gam(t)
            low = (dot(XS[2], G, XS[c]) + dot(XS[0], G, XS[c]) + p(be) * dot(XS[3], G, XS[0])
                   + 5 * p(2) * sum(p(i - 1) * p(be - i) for i in SR) - Lm(4, 3, c))
            D = DQ_pos(t, n, S, a, b)
            assert D >= low and 3 * low >= special_low3(t, be)
            # mirror: same value for the reflected pocket and context
            Sm = sorted(n - r for r in S)
            assert DQ_pos(mirror(t), n, Sm, n - b, n - a) == D
            cnt += 1
ok(f"D: Lemma 6 -- for the 14 pockets with m = 4 at alpha = 2, S_L = {{1}}, kR = 6: bound >= 1 (min 3*bound = {mn}) "
   f"for beta in [6,14] and recurrence beyond; bound <= exact D_Q and mirror symmetry on {cnt} contexts")

# ------------------------------------------------------------------ E. pockets with m <= 2 at d = 9 (strictness)
# ears: D = W_ear - p_a p_c exactly (track1, Section 3); with block minima: F1 = W - p_{alpha+1} p_{beta+1}
d = 9
for kL in range(0, d - 1):
    kR = d - 2 - kL
    for al in GRID:
        for be in GRID:
            if adm(al, be, kL, kR): assert W3(al, be, kL, kR) - 3 * p(al + 1) * p(be + 1) >= 3
# m = 2 (fan_theorem_v6, Lemma 2 and Lemma 1): G2 >= 1 at d = 9 by base points
def blo(l, k):
    if k == 0: return 0
    return p(l - 1) + min(k - 1, 2) * p(l - 3) + max(0, k - 3) * 2 * p(l - 5)
for l in range(1, 200):
    for k in range(1, min(l, 12) + 1): assert Bmin(l, k) >= blo(l, k)
def Bs(l, k): return Bmin(l, k) if l <= 12 else blo(l, k)
def G2(al, be, kL, kR):
    return p(be) * Bs(al + 2, kL + 1) + p(al + 2) * Bs(be, kR) - p(al + 1) * p(be + 2) - p(al + 2) * p(be + 1)
AL0, BE0 = 11, 13
for kL in range(0, d - 1):
    kR = d - 2 - kL
    for al in range(0, AL0 + 3):
        for be in range(0, BE0 + 3):
            if adm(al, be, kL, kR): assert G2(al, be, kL, kR) >= 1
    for al in range(0, AL0 + 6):
        for be in range(BE0, BE0 + 6):
            if adm(al, be, kL, kR): assert G2(al, be + 3, kL, kR) == G2(al, be + 1, kL, kR) + G2(al, be, kL, kR)
    for be in range(0, BE0 + 6):
        for al in range(AL0, AL0 + 6):
            if adm(al, be, kL, kR): assert G2(al + 3, be, kL, kR) == G2(al + 1, be, kL, kR) + G2(al, be, kL, kR)
    for x in range(AL0, 300): assert adm(x, BE0, kL, kR) == adm(AL0, BE0, kL, kR)
    for x in range(BE0, 300): assert adm(AL0, x, kL, kR) == adm(AL0, BE0, kL, kR)
ok("E: at d = 9, ears (F1 >= 1 on Phi) and pockets with m = 2 (G2 >= 1 on the base region of fan_theorem_v6, Prop. 3) "
   "have D_Q >= 1")

# ------------------------------------------------------------------ F. independent check: exact D_Q at degree 9
worst = {}
cnt = 0
for n in range(13, 19):
    for a in range(1, n - 4):
        for m in range(1, 7):
            b = a + m + 1
            if b > n - 1: continue
            others = [r for r in range(1, n) if r not in (1, a, b, n - 1) and not (a < r < b)]
            need = 9 - len({1, a, b, n - 1})
            if need < 0 or need > len(others): continue
            combos = list(itertools.combinations(others, need))
            for extra in combos:
                S = sorted({1, a, b, n - 1} | set(extra))
                for t in trees(m):
                    D = DQ_pos(t, n, S, a, b)
                    assert D >= 1, (n, a, b, S, t, D)
                    worst[m] = D if m not in worst else min(worst[m], D)
                    cnt += 1
print(f"    min D_Q by m (degree 9, n <= 18): {worst}")
ok(f"F: exact D_Q >= 1 for every pocket with 1 <= m <= 6 at a vertex of degree exactly 9, 13 <= n <= 18 ({cnt} cases)")

# ------------------------------------------------------------------ G. degree 8 is not reachable by this method
fails8 = 0
for kL in range(0, 7):
    kR = 6 - kL
    for al in GRID:
        for be in GRID:
            if not adm(al, be, kL, kR): continue
            w = p(be) * Bmin(al, kL) + p(al) * Bmin(be, kR)          # exact block minima, no Bstar loss
            for m in (3, 4, 10, 20):
                if mu(m) * w < Lm(m, al + 1, be + 1): fails8 += 1
assert fails8 > 0
ok(f"G: (exploratory) at d = 8 the collapse bound with exact block minima fails at {fails8} (point, m) pairs, "
   "m in {3, 4, 10, 20}")

# ------------------------------------------------------------------ H. (informational) asymptotic margins in m
# G(m) ~ c1^2 m eta^m (W - eta^{a+c-1}); the ratio W / eta^{a+c-1} is approximated by W p_N / p_{N+a+c-1}.
N = 400
for d in (9, 10):
    best = None
    for kL in range(0, d - 1):
        kR = d - 2 - kL
        for al in GRID:
            for be in GRID:
                if not adm(al, be, kL, kR): continue
                num = W3(al, be, kL, kR) * p(N); den = 3 * p(N + al + be + 1)
                if best is None or num * best[1] < best[0] * den: best = (num, den, kL, kR, al, be)
    print(f"    d = {d}: min over Phi of W / eta^(a+c-1) ~ {best[0] * 10**4 // best[1] / 10**4} at (kL, kR, alpha, beta) = "
          f"{best[2:]}")
ok("H: (informational) leading asymptotic coefficient in m is positive on Phi")
print(f"ALL OK  total runtime {time.time() - T0:.1f}s")
