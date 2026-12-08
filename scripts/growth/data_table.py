"""Exact extremal values of mm(T) over all triangulations T of a convex n-gon, 3 <= n <= 15 (table of the paper).

  python data_table.py      (about 1-3 minutes, numpy int64, exact)

* max: dynamic programming over Pareto-maximal 9-state vectors v(T) of rooted triangulations (core.py).  This is
  exact because the gluing map B has nonnegative coefficients: if v <= v' componentwise then B(v, y) <= B(v', y),
  B(y, v) <= B(y, v') and chi.v <= chi.v', so a maximiser can always be built from Pareto-maximal pieces.
  The entries stay far below 2^62 (asserted).
* cross-checks by brute force (enumeration of all triangulations and of all matchings) for n <= 11:
  the maximum, the minimum f_n (fan), and the zigzag values z_n.
* zigzag z_n = chi^T A^(n-2) e_UU (A = JL), its recurrence for 10 <= n <= 15, and agreement with the
  generating function of Doslic and Zubac (Ars Math. Contemp. 11 (2016), Prop. 5.1).
"""
import sys, time
import numpy as np
from core import TRANS, C, BASE, B, J

T0 = time.time()
NMAX = 15
EXPECTED_MAX = [3, 3, 7, 11, 16, 29, 44, 76, 123, 196, 325, 519, 851]


def prune(X):
    """Pareto-maximal rows of the integer matrix X."""
    X = np.unique(X, axis=0)
    X = X[np.argsort(-X.sum(1), kind='stable')]
    K = np.empty_like(X); cnt = 0
    for a in X:
        if cnt and np.any(np.all(K[:cnt] >= a, axis=1)):
            continue
        K[cnt] = a; cnt += 1
    return K[:cnt].copy()


def Bmany(X, Y):
    out = np.zeros((len(X), len(Y), 9), dtype=np.int64)
    for i, j, k in TRANS:
        out[:, :, k] += np.outer(X[:, i], Y[:, j])
    return out.reshape(-1, 9)


P = {2: np.array([BASE], dtype=np.int64)}
chi = np.array(C, dtype=np.int64)
MX = {}
for n in range(3, NMAX + 1):
    P[n] = prune(np.vstack([Bmany(P[n1], P[n + 1 - n1]) for n1 in range(2, n)]))
    assert P[n].max() < 2 ** 40
    MX[n] = int((P[n] @ chi).max())

# brute force n <= 11
def count_mm_exact(n, edges):
    adj = [[] for _ in range(n)]
    for a, b in edges: adj[a].append(b); adj[b].append(a)
    mate = [-1] * n; tot = 0
    def rec(v):
        nonlocal tot
        if v == n:
            if all(mate[a] >= 0 or mate[b] >= 0 for a, b in edges): tot += 1
            return
        if mate[v] >= 0: rec(v + 1); return
        for u in adj[v]:
            if u > v and mate[u] < 0:
                mate[v] = u; mate[u] = v; rec(v + 1); mate[v] = mate[u] = -1
        if all(mate[u] >= 0 for u in adj[v] if u < v): rec(v + 1)
    rec(0)
    return tot

def triangulations(i, j):
    if j - i < 2: return [()]
    out = []
    for k in range(i + 1, j):
        for left in triangulations(i, k):
            for right in triangulations(k, j):
                d = left + right
                if k - i > 1: d = d + ((i, k),)
                if j - k > 1: d = d + ((k, j),)
                out.append(d)
    return out

def fan(n):
    p = [1, 1, 1]
    while len(p) < n + 5: p.append(p[-2] + p[-3])
    pp = lambda k: p[k] if k >= 0 else 0
    return sum(pp(i - 1) * pp(n - 1 - i) for i in range(1, n)) + (n % 2)

# zigzag by the strip transfer matrix A = JL: B(e_UU, x) = L x, so A x = J B(e_UU, x)
def zig(n):
    x = list(BASE)
    for _ in range(n - 2): x = J(B(BASE, x))
    return sum(C[i] * x[i] for i in range(9))

def zig_edges(n):   # square of the path 0..n-1
    return [(i, i + 1) for i in range(n - 1)] + [(i, i + 2) for i in range(n - 2)]

Z = {n: zig(n) for n in range(2, NMAX + 1)}
# characteristic polynomial of A (A x = J B(e_UU, x)) by the Faddeev-LeVerrier algorithm, exact
from fractions import Fraction as Fr
Amat = [[Fr(J(B(BASE, [1 if k == j else 0 for k in range(9)]))[i]) for j in range(9)] for i in range(9)]
def mmul(X, Y): return [[sum(X[i][k] * Y[k][j] for k in range(9)) for j in range(9)] for i in range(9)]
Mk = [[Fr(0)] * 9 for _ in range(9)]; coef = [Fr(1)]
for k in range(1, 10):
    Mk = mmul(Amat, Mk)
    for i in range(9): Mk[i][i] += coef[-1]
    AM = mmul(Amat, Mk)
    coef.append(-sum(AM[i][i] for i in range(9)) / k)
assert coef == [1, 0, -1, -2, -1, -1, 1, 0, 1, 0], coef    # x^9 - x^7 - 2x^6 - x^5 - x^4 + x^3 + x = x P(x)
for n in range(10, NMAX + 1):
    assert Z[n] == Z[n-2] + 2*Z[n-3] + Z[n-4] + Z[n-5] - Z[n-6] - Z[n-8]
# Doslic-Zubac, Prop. 5.1: sum_k r_k x^k = (1+3x+2x^2+2x^3-x^5-x^6-x^7)/(1-x^2-2x^3-x^4-x^5+x^6+x^8), where r_k
# counts the maximal matchings of the zigzag strip with k triangles (k + 2 vertices)
NUM = [1, 3, 2, 2, 0, -1, -1, -1]
DEN = [1, 0, -1, -2, -1, -1, 1, 0, 1]
r = []
for k in range(NMAX - 1):
    r.append((NUM[k] if k < len(NUM) else 0) - sum(DEN[i] * r[k - i] for i in range(1, min(k, 8) + 1)))
assert all(r[k] == Z[k + 2] for k in range(NMAX - 1)), (r, Z)
for n in range(3, 12):
    P_ = [(i, (i + 1) % n) for i in range(n)]
    vals = [count_mm_exact(n, sorted(set(P_) | set(d))) for d in triangulations(0, n - 1)]
    assert max(vals) == MX[n], n
    assert min(vals) == fan(n), n
    assert count_mm_exact(n, zig_edges(n)) == Z[n], n
print(' n    f_n (min)   z_n (zigzag)   max over all triangulations   max / rho^(n-3)')
rho = 1.6259573554078820
for n in range(3, NMAX + 1):
    print('%2d %10d %14d %20d %26.4f' % (n, fan(n), Z[n], MX[n], MX[n] / rho ** (n - 3)))
assert [MX[n] for n in range(3, NMAX + 1)] == EXPECTED_MAX
print('OK  maxima by Pareto dynamic programming (n <= 15) = brute force (n <= 11); minima = f_n and '
      'zigzag values = brute force (n <= 11); zigzag recurrence (10 <= n <= 15) and = coefficients of the generating function of Doslic-Zubac; char. polynomial of A = x P(x)')
print('ALL OK  total runtime %.1fs' % (time.time() - T0))
