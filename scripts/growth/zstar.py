"""The doubly capped zigzag Z_n** and the lower bound liminf mm_max(n) / rho^n >= c_* (Section 10.5: Lemma 10.8, Theorem 10.9).

  python zstar.py            (about 1-2 minutes, < 300 MB of memory)

 A. Spectral facts for the strip matrix A = J L (exact integers and rationals):
    the row UF of A is zero; the 8 x 8 matrix A' obtained by deleting the row and column UF is primitive
    (A'^8 > 0 entrywise); the characteristic polynomial of A is x P(x).  By the Perron-Frobenius theorem the
    spectral radius of A' is a simple eigenvalue of A', of strictly larger modulus than all its other eigenvalues;
    it is a positive real root of P, hence rho (the largest real root).  So rho is a simple eigenvalue of A and all
    other eigenvalues have modulus < rho (the ninth one is 0).  Quantitatively (Schur-Cohn test in exact rational
    arithmetic): P has exactly 7 roots in |z| < 1.1723 and 5 in |z| < 1.1722, so the other roots of P have
    modulus < 1.1723.  w_L > 0, r >= 0 with r_UF = 0, <w_L, r> = 1 exactly.
 B. With y = v(Y) = G(G(e,e), G(e,e)) (the pentagon rooted at the side opposite to the apex of its fan),
    v(Z_n**) = G(R y, J A^(n-10) y) for n >= 10, and c_* = rho^-10 <w_L, y> <chi, G(R y, J r)> in Q(rho):
    0.5792198975 < c_* < 0.5792198976, and c_* > c_0 = rho^-2 <chi, r> (zigzag constant, 0.5500337886...).
    Checks: Z_n** is the square P_(n-4)^2 of a path with an ear on each of the two boundary sides of each end
    triangle (10 <= n <= 17, comparison of diagonal sets up to the symmetries of the n-gon); the alternating
    construction alt(k) equals J A^k y (k <= 30); mm(Z_n**) from the 9-state vectors
    = brute force on the explicit triangulation for 10 <= n <= 13; mm(Z_n**) / rho^n is within 10^-6 of c_* at n = 60.
 C. Exact maxima mm_max(n) for 3 <= n <= 17 by dynamic programming over the 9-state vectors with a superset of
    the Pareto-maximal vectors (numpy int64, bound asserted).  This is exact for the maximum: G and chi have
    nonnegative coefficients, so if v <= v' componentwise then G(v, z) <= G(v', z), G(z, v) <= G(z, v') and
    chi.v <= chi.v'; the script only discards a vector that is dominated by another vector it keeps, and every kept
    vector is the vector of a rooted triangulation.  Result: 3, 3, 7, 11, 16, 29, 44, 76, 123, 196, 325, 519,
    851, 1385, 2243, and mm(Z_n**) = mm_max(n) for 11 <= n <= 17 (mm(Z_10**) = 75 < 76).
"""
import sys, time, pickle
from fractions import Fraction as Fr
import numpy as np
from core import TRANS, REFL, C, UU, B, J, BASE
from qrho import *

T0 = time.time()


def ok(msg):
    print('OK  %s   [%.1fs]' % (msg, time.time() - T0), flush=True)


# ---------------------------------------------------------------- A. spectral facts
Amat = [[J(B(BASE, [1 if k == j else 0 for k in range(9)]))[i] for j in range(9)] for i in range(9)]
UF = 5
assert all(Amat[UF][j] == 0 for j in range(9))
idx8 = [i for i in range(9) if i != UF]
A8 = np.array([[Amat[i][j] for j in idx8] for i in idx8], dtype=object)
P8 = A8.copy()
for _ in range(7):
    P8 = P8.dot(A8)
assert (P8 > 0).all()                                     # A'^8 > 0: A' is primitive
Fm = [[Fr(Amat[i][j]) for j in range(9)] for i in range(9)]
def mmul(X, Y): return [[sum(X[i][k] * Y[k][j] for k in range(9)) for j in range(9)] for i in range(9)]
Mk = [[Fr(0)] * 9 for _ in range(9)]; coef = [Fr(1)]
for k in range(1, 10):                                    # Faddeev-LeVerrier, exact
    Mk = mmul(Fm, Mk)
    for i in range(9): Mk[i][i] += coef[-1]
    AM = mmul(Fm, Mk)
    coef.append(-sum(AM[i][i] for i in range(9)) / k)
assert coef == [1, 0, -1, -2, -1, -1, 1, 0, 1, 0]          # x^9 - x^7 - 2x^6 - x^5 - x^4 + x^3 + x = x P(x)
PCOEF = [1, 0, 1, -1, -1, -2, -1, 0, 1]                  # P(x) = sum PCOEF[k] x^k


def schur_cohn_inside(a):
    """Number of zeros in the open unit disc of the real polynomial sum a[k] z^k (exact rationals), by the
    Schur-Cohn algorithm (P. Henrici, Applied and Computational Complex Analysis I, Ch. 6): with
    Tp = a_0 p - a_n p*, delta_k = T^k p(0); if all delta_k != 0 and k_1 < k_2 < ... are the k with delta_k < 0,
    then p has no zeros on |z| = 1 and the number inside is sum_i (-1)^(i-1) (n + 1 - k_i)."""
    p = [Fr(x) for x in a]
    n = len(p) - 1
    assert p[n] != 0
    neg = []
    for k in range(1, n + 1):
        m = len(p) - 1
        rev = p[::-1]                                     # p*(z) = z^m p(1/z) for real coefficients
        q = [p[0] * p[i] - p[m] * rev[i] for i in range(m + 1)]
        assert q[m] == 0
        p = q[:m]
        d = p[0]
        assert d != 0, 'singular case'
        if d < 0: neg.append(k)
    return sum((-1) ** i * (n + 1 - k) for i, k in enumerate(neg))


# self-test of the routine on polynomials with known roots (not needed for the proof)
import random
random.seed(1)
for _ in range(300):
    roots = []
    while len(roots) < 6:
        if random.random() < 0.5:
            x = Fr(random.randint(-300, 300), 100)
            if abs(abs(x) - 1) > Fr(1, 50): roots.append(('r', x))
        else:
            re, im = Fr(random.randint(-200, 200), 100), Fr(random.randint(1, 200), 100)
            if abs(re * re + im * im - 1) > Fr(1, 20): roots.append(('c', re, im))
    poly = [Fr(1)]
    deg_inside = 0
    for rt in roots:
        if rt[0] == 'r':
            f = [-rt[1], Fr(1)]; deg_inside += abs(rt[1]) < 1
        else:
            re, im = rt[1], rt[2]
            f = [re * re + im * im, -2 * re, Fr(1)]; deg_inside += 2 * (re * re + im * im < 1)
        new = [Fr(0)] * (len(poly) + len(f) - 1)
        for i, u in enumerate(poly):
            for j, v in enumerate(f): new[i + j] += u * v
        poly = new
    try:
        assert schur_cohn_inside(poly) == deg_inside
    except AssertionError as e:
        if 'singular' not in str(e): raise


def count_inside(R):
    return schur_cohn_inside([Fr(c) * R ** k for k, c in enumerate(PCOEF)])   # zeros of P(R z) in |z| < 1


assert count_inside(Fr(11723, 10000)) == 7 and count_inside(Fr(11722, 10000)) == 5
assert count_inside(Fr(19, 20)) == 5 and count_inside(Fr(16259, 10000)) == 7 and count_inside(Fr(1626, 1000)) == 8
r = pickle.load(open('r_exact.pkl', 'rb'))
s = ZERO
for a, b in zip(WL, r): s = add(s, mul(a, b))
assert s == ONE
for i in range(9):                                        # A r = rho r and w_L A = rho w_L, exactly
    Ar = ZERO; wA = ZERO
    for j in range(9):
        if Amat[i][j]: Ar = add(Ar, sc(r[j], Amat[i][j]))
        if Amat[j][i]: wA = add(wA, sc(WL[j], Amat[j][i]))
    assert Ar == mul(RHO, r[i]) and wA == mul(RHO, WL[i])
assert all(sign(x) > 0 for x in WL)
assert r[UF] == ZERO and all(sign(r[i]) > 0 for i in idx8)
ok('A: A\' (A without the zero row/column UF) is primitive (A\'^8 > 0) and char. poly of A = x P(x): rho is a simple '
   'eigenvalue of A and every other eigenvalue has modulus < rho; Schur-Cohn: P has 7 roots in |z| < 1.1723 and 5 '
   'in |z| < 1.1722; w_L > 0, r >= 0 (r_UF = 0), <w_L, r> = 1')

# ---------------------------------------------------------------- B. Z_n** and c_*
e = list(BASE)
y = B(B(e, e), B(e, e))
Ry = B(y, e)
def L_(x): return B(e, x)
def R_(x): return B(x, e)
def A_(x): return J(B(e, x))
# alternating construction: alt(0) = y; alt(k) = L alt'(k-1), alt'(k) = R alt(k-1)
altL, altR = y, y
a = y
for k in range(1, 31):
    altL, altR = L_(altR), R_(altL)
    a = A_(a)
    assert altL == J(a) and altR == a


def zstar_vec(n):
    x = y
    for _ in range(n - 10): x = A_(x)
    return B(Ry, J(x))
def mmv(v): return sum(C[i] * v[i] for i in range(9))
ZS = {n: mmv(zstar_vec(n)) for n in range(10, 18)}


# explicit triangulation: binary trees, None = single edge, (t1, t2) = root triangle with parts t1, t2
def tvec(t): return list(BASE) if t is None else B(tvec(t[0]), tvec(t[1]))
def mirror(t): return None if t is None else (mirror(t[1]), mirror(t[0]))
def tsize(t): return 2 if t is None else tsize(t[0]) + tsize(t[1]) - 1
def tedges(t, lo=0):
    if t is None: return lo + 1, {(lo, lo + 1)}
    mid, e1 = tedges(t[0], lo); hi, e2 = tedges(t[1], mid)
    return hi, e1 | e2 | {(lo, hi)}
T1 = (None, None); Yt = (T1, T1)
def zstar_tree(n):
    x = Yt
    for _ in range(n - 10): x = mirror((None, x))        # A x = J L x
    return ((Yt, None), mirror(x))
def count_mm(n, edges):
    adj = [[] for _ in range(n)]
    for u, v in edges: adj[u].append(v); adj[v].append(u)
    mate = [-1] * n; tot = 0
    def rec(v):
        nonlocal tot
        if v == n:
            if all(mate[u] >= 0 or mate[w] >= 0 for u, w in edges): tot += 1
            return
        if mate[v] >= 0: rec(v + 1); return
        for u in adj[v]:
            if u > v and mate[u] < 0:
                mate[v] = u; mate[u] = v; rec(v + 1); mate[v] = mate[u] = -1
        if all(mate[u] >= 0 for u in adj[v] if u < v): rec(v + 1)
    rec(0); return tot
for n in range(10, 14):
    t = zstar_tree(n)
    assert tsize(t) == n and tvec(t) == zstar_vec(n)
    hi, E = tedges(t)
    assert hi == n - 1 and len(E) == 2 * n - 3
    assert count_mm(n, sorted(E)) == ZS[n]


def described(n):
    """the square P_m^2 of the path w_1 ... w_m, m = n - 4, with an ear on each of the sides w_1w_2, w_1w_3,
    w_{m-1}w_m, w_{m-2}w_m; returned as the set of diagonals, vertices numbered along the boundary cycle"""
    m = n - 4
    up = list(range(2, m + 1, 2))
    down = list(range(m if m % 2 else m - 1, 2, -2))
    cyc = [('w', 1)] + [('w', k) for k in up] + [('w', k) for k in down]
    ends = {frozenset((1, 2)), frozenset((1, 3)), frozenset((m - 1, m)), frozenset((m - 2, m))}
    out = []
    for i, v in enumerate(cyc):
        out.append(v)
        u = cyc[(i + 1) % len(cyc)]
        if frozenset((v[1], u[1])) in ends: out.append(('ear', v[1], u[1]))
    assert len(out) == n
    pos = {v: i for i, v in enumerate(out)}
    E = {frozenset((pos[('w', i)], pos[('w', j)])) for i in range(1, m + 1) for j in (i + 1, i + 2) if j <= m}
    for v in out:
        if v[0] == 'ear': E |= {frozenset((pos[v], pos[('w', v[1])])), frozenset((pos[v], pos[('w', v[2])]))}
    assert len(E) == 2 * n - 3
    return {e for e in E if (max(e) - min(e)) % n not in (1, n - 1)}


for n in range(10, 18):
    diags = {frozenset(e) for e in tedges(zstar_tree(n))[1] if e[1] - e[0] not in (1, n - 1)}
    D = described(n)
    images = [{frozenset((s * u + o) % n for u in e) for e in D} for s in (1, -1) for o in range(n)]
    assert diags in images, n                    # same triangulation up to a symmetry of the n-gon
print('    diagonals of Z_14**:', sorted((u, v) for u, v in tedges(zstar_tree(14))[1] if v - u not in (1, 13)))


def dot(u, v):
    out = ZERO
    for a_, b_ in zip(u, v): out = add(out, mul(a_, b_))
    return out
yq = [const(x) for x in y]
Ryq = [const(x) for x in Ry]
Jr = [r[REFL[i]] for i in range(9)]
GRJr = [ZERO] * 9
for a_, b_, k in TRANS: GRJr[k] = add(GRJr[k], mul(Ryq[a_], Jr[b_]))
chi = [const(c) for c in C]
r10 = ONE
for _ in range(10): r10 = mul(r10, RINV)
cstar = mul(mul(dot(WL, yq), dot(chi, GRJr)), r10)
c0 = mul(mul(RINV, RINV), dot(chi, r))
assert sign(sub(cstar, const(Fr('0.5792198975')))) > 0 and sign(sub(const(Fr('0.5792198976')), cstar)) > 0
assert sign(sub(c0, const(Fr('0.5500337886')))) > 0 and sign(sub(const(Fr('0.5500337887')), c0)) > 0
assert sign(sub(cstar, c0)) > 0
lo, hi = bounds(cstar)
rho_f = (RLO + RHI) / 2
v60 = Fr(mmv(zstar_vec(60))) / rho_f ** 60
assert abs(v60 - (lo + hi) / 2) < Fr(1, 10 ** 6)
ok('B: v(Z_n**) = G(R y, J A^(n-10) y) is P_(n-4)^2 with four end ears (10 <= n <= 17), alt(k) = J A^k y '
   '(k <= 30), mm(Z_n**) = brute force (10 <= n <= 13); '
   'c_* = rho^-10 <w_L, y> <chi, G(R y, J r)> = %.10f... (exact in Q(rho)), c_* > c_0 = rho^-2 <chi, r> = %.10f...; '
   'mm(Z_n**) for n = 10..17: %s' % (float(lo), float(bounds(c0)[0]), [ZS[n] for n in range(10, 18)]))

# ---------------------------------------------------------------- C. exact maxima n <= 17
EXPECTED = {3: 3, 4: 3, 5: 7, 6: 11, 7: 16, 8: 29, 9: 44, 10: 76, 11: 123, 12: 196, 13: 325, 14: 519, 15: 851,
            16: 1385, 17: 2243}
NMAX = 17
Gt = np.zeros((9, 9, 9), dtype=np.int64)
for i, j, k in TRANS: Gt[i, j, k] += 1
chiv = np.array(C, dtype=np.int64)
BIG = 1 << 40


def products(PF, s):
    """all G(x, z), x in PF[n1], z in PF[s + 1 - n1], in chunks of <= ~10^6 vectors"""
    for n1 in range(2, s):
        X, Y = PF[n1], PF[s + 1 - n1]
        ch = max(1, 1_000_000 // len(Y))
        for c in range(0, len(X), ch):
            yield np.einsum('ai,bj,ijk->abk', X[c:c + ch], Y, Gt, optimize=True).reshape(-1, 9)


def prune(Z, ndom=3000):
    """drop vectors dominated by one of (at most) ndom mutually non-dominated vectors of largest sum; the result
    contains every Pareto-maximal vector of Z"""
    Z = np.unique(Z, axis=0)
    Z = Z[np.argsort(-Z.sum(axis=1), kind='stable')]
    keep = []
    for v in Z[:3 * ndom]:
        if keep and np.any(np.all(np.array(keep) >= v, axis=1)):
            continue
        keep.append(v)
        if len(keep) >= ndom: break
    Dm = np.array(keep)
    mask = np.ones(len(Z), dtype=bool)
    for c in range(0, len(Z), 2000):
        blk = Z[c:c + 2000]
        dom = (Dm[None, :, :] >= blk[:, None, :]).all(axis=2)
        same = (Dm[None, :, :] == blk[:, None, :]).all(axis=2)
        mask[c:c + 2000] = ~((dom & ~same).any(axis=1))
    return Z[mask]


PF = {2: np.array([BASE], dtype=np.int64)}
MX = {}
for s in range(3, NMAX + 1):
    if s < NMAX:
        Z = np.concatenate(list(products(PF, s)))
        assert Z.max() < BIG
        MX[s] = int((Z @ chiv).max())
        PF[s] = prune(Z)
        del Z
    else:
        best = 0
        for Z in products(PF, s):
            assert Z.max() < BIG
            best = max(best, int((Z @ chiv).max()))
        MX[s] = best
    assert MX[s] == EXPECTED[s], (s, MX[s])
    print('    n = %2d: max mm = %5d%s   [%.0fs]' % (s, MX[s], ('   mm(Z_n**) = %d' % ZS[s]) if s >= 10 else '',
                                                    time.time() - T0), flush=True)
assert ZS[10] == 75 and all(ZS[n] == MX[n] for n in range(11, NMAX + 1))
ok('C: exact maxima for 3 <= n <= 17: %s; mm(Z_n**) = max for 11 <= n <= 17'
   % ', '.join(str(MX[n]) for n in range(3, NMAX + 1)))
print('ALL OK  total runtime %.1fs' % (time.time() - T0))
