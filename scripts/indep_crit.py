"""Independent checker of the 760-vector certificate of Theorem 10.3 (adapted from the referee audit).

  python indep_crit.py [CERT [R_PKL]]
      defaults: growth/cert_crit_crit635.json.gz and growth/r_exact.pkl, relative to this file's folder;
      a certificate name ending in .gz is read through gzip.

It does NOT import core.py, qrho.py or any other script of this folder.  It has
  * its own arithmetic in Q(rho) = Q[x]/(P), P = x^8 - x^6 - 2x^5 - x^4 - x^3 + x^2 + 1, with Fractions,
    and its own rational enclosure of rho by bisection (P has at most two positive roots by Descartes' rule,
    P(0) = 1 > 0 > P(1) = -2, so exactly one root lies in (1, oo));
  * its own table of the gluing map G, written from the text of Lemma 7.1;
  * its own strip matrix L (L x = G(e_UU, x)), A = J L, and its own eigenvectors r, w_L of A in Q(rho)^9
    (the file r_exact.pkl is only compared with the r computed here);
  * a float filter with rigorous outward rounding and an explicit error margin, and an exact fallback in Q(rho).
It checks conditions (i) and (ii) of Lemma 10.1 with gamma = rho and max_q <chi, q> = 3 rho^-2 (Theorem 10.3).
"""
import gzip
import json
import math
import os
import pickle
import sys
import time
from fractions import Fraction as Fr

import numpy as np

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
cert_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, 'growth', 'cert_crit_crit635.json.gz')
r_path = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, 'growth', 'r_exact.pkl')

# ---------------- Q(rho) = Q[x]/(P);  x^8 = x^6 + 2x^5 + x^4 + x^3 - x^2 - 1
RED = [-1, 0, -1, 1, 1, 2, 1, 0]      # coefficients of x^0..x^7 of x^8 mod P
Z8 = (Fr(0),) * 8


def mul(a, b):
    p = [Fr(0)] * 15
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    p[i + j] += ai * bj
    for k in range(14, 7, -1):
        c = p[k]
        if c:
            p[k] = Fr(0)
            for j in range(8):
                p[k - 8 + j] += c * RED[j]
    return tuple(p[:8])


def add(a, b): return tuple(x + y for x, y in zip(a, b))
def neg(a): return tuple(-x for x in a)
def scal(a, s): return tuple(x * s for x in a)
def cst(q): return (Fr(q),) + (Fr(0),) * 7


X = (Fr(0), Fr(1)) + (Fr(0),) * 6
assert mul(X, (Fr(0),) * 7 + (Fr(1),)) == tuple(Fr(c) for c in RED), 'reduction rule'


def Pval(x): return x**8 - x**6 - 2*x**5 - x**4 - x**3 + x**2 + 1


# coefficient signs + 1 0 - - - - + + : two sign changes -> at most two positive roots (Descartes)
assert Pval(Fr(0)) == 1 and Pval(Fr(1)) == -2
lo, hi = Fr(3, 2), Fr(2)
assert Pval(lo) < 0 < Pval(hi)
for _ in range(400):
    m = (lo + hi) / 2
    if Pval(m) < 0:
        lo = m
    else:
        hi = m
RL, RH = lo, hi
assert RH - RL < Fr(1, 10**100)
POW_L = [RL**k for k in range(8)]
POW_H = [RH**k for k in range(8)]
print('OK  P(0) = 1, P(1) = -2, P(3/2) < 0 < P(2): rho in [%.12f, %.12f], width < 1e-100'
      % (float(RL), float(RH)), flush=True)


def bounds(a):
    lo_, hi_ = Fr(0), Fr(0)
    for k, c in enumerate(a):
        if c > 0:
            lo_ += c * POW_L[k]
            hi_ += c * POW_H[k]
        elif c < 0:
            lo_ += c * POW_H[k]
            hi_ += c * POW_L[k]
    return lo_, hi_


def sign(a):
    if not any(a):
        return 0
    l, h = bounds(a)
    if l > 0:
        return 1
    if h < 0:
        return -1
    raise RuntimeError('undecided sign')


def inv(a):
    """inverse in Q(rho): solve a * z = 1 by Gaussian elimination on the multiplication matrix"""
    M = [[None] * 8 for _ in range(8)]
    for j in range(8):
        e = [Fr(0)] * 8
        e[j] = Fr(1)
        col = mul(a, tuple(e))
        for i in range(8):
            M[i][j] = col[i]
    A_ = [row[:] + [Fr(1) if i == 0 else Fr(0)] for i, row in enumerate(M)]
    for c in range(8):
        p = next(r for r in range(c, 8) if A_[r][c] != 0)
        A_[c], A_[p] = A_[p], A_[c]
        pv = A_[c][c]
        A_[c] = [x / pv for x in A_[c]]
        for r in range(8):
            if r != c and A_[r][c] != 0:
                f = A_[r][c]
                A_[r] = [x - f * y for x, y in zip(A_[r], A_[c])]
    z = tuple(A_[i][8] for i in range(8))
    assert mul(z, a) == cst(1)
    return z


RINV = inv(X)

# ---------------- gluing table from the text of Lemma 7.1
ST = [(a, b) for a in 'MUF' for b in 'MUF']
IX = {s: i for i, s in enumerate(ST)}
REFL = [IX[(b, a)] for a, b in ST]
TR = []
for i, (s1, t1) in enumerate(ST):
    for j, (s2, t2) in enumerate(ST):
        if t1 == 'M' and s2 == 'M':
            continue
        om = 'M' if 'M' in (t1, s2) else ('F' if 'F' in (t1, s2) else 'U')

        def bar(x):
            return 'M' if x == 'M' else 'F'
        if s1 != 'M' and om != 'M':
            TR.append((i, j, IX[('M', t2)]))
        if t2 != 'M' and om != 'M':
            TR.append((i, j, IX[(s1, 'M')]))
        if om == 'M':
            TR.append((i, j, IX[(s1, t2)]))
        if om == 'U':
            TR.append((i, j, IX[(bar(s1), bar(t2))]))
UU = IX[('U', 'U')]
CHI = [1, 1, 0, 1, 1, 1, 0, 1, 1]
NT = max(sum(1 for t in TR if t[2] == k) for k in range(9))     # at most NT products per output entry


def G(x, y):
    o = [Z8] * 9
    for a, b, k in TR:
        if any(x[a]) and any(y[b]):
            o[k] = add(o[k], mul(x[a], y[b]))
    return o


# ---------------- strip matrix L x = G(e_UU, x); A = J L; eigenvectors in Q(rho)
L = [[0] * 9 for _ in range(9)]
for a, b, k in TR:
    if a == UU:
        L[k][b] += 1
A = [[L[REFL[i]][j] for j in range(9)] for i in range(9)]


def nullvec(Mx):
    """Mx: 9x9 over Q(rho); a nonzero null vector (Gaussian elimination in the field); kernel of dimension 1"""
    M = [row[:] for row in Mx]
    piv = []
    r = 0
    for c in range(9):
        p = next((i for i in range(r, 9) if any(M[i][c])), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        iv = inv(M[r][c])
        M[r] = [mul(iv, x) for x in M[r]]
        for i in range(9):
            if i != r and any(M[i][c]):
                f = M[i][c]
                M[i] = [add(x, neg(mul(f, y))) for x, y in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    free = [c for c in range(9) if c not in piv]
    assert len(free) == 1, free
    fc = free[0]
    v = [Z8] * 9
    v[fc] = cst(1)
    for ri, c in enumerate(piv):
        v[c] = neg(M[ri][fc])
    return v


def sub_rhoI(Mi, tr=False):
    out = []
    for i in range(9):
        row = []
        for j in range(9):
            e = cst(Mi[j][i] if tr else Mi[i][j])
            if i == j:
                e = add(e, neg(X))
            row.append(e)
        out.append(row)
    return out


rv = nullvec(sub_rhoI(A))
wl = nullvec(sub_rhoI(A, tr=True))
wl = [mul(x, inv(wl[UU])) for x in wl]
s = Z8
for a, b in zip(wl, rv):
    s = add(s, mul(a, b))
rv = [mul(x, inv(s)) for x in rv]
with open(r_path, 'rb') as f:
    r_file = pickle.load(f)
r_file = [tuple(Fr(c) for c in x) for x in r_file]
assert r_file == rv, 'r_exact.pkl differs from the eigenvector computed here'
assert all(sign(x) > 0 for x in wl), 'w_L not positive'
# L r = rho J r
for i in range(9):
    Lr = Z8
    for j in range(9):
        if L[i][j]:
            Lr = add(Lr, scal(rv[j], L[i][j]))
    assert Lr == mul(X, rv[REFL[i]])
print('OK  own eigenvectors: A r = rho r, L r = rho J r, <w_L, r> = 1, (w_L)_UU = 1, w_L > 0; '
      'r == r_exact.pkl  [%.0fs]' % (time.time() - T0), flush=True)

# ---------------- certificate
if cert_path.endswith('.gz'):
    with gzip.open(cert_path, 'rt', encoding='utf-8') as f:
        d = json.load(f)
else:
    with open(cert_path, encoding='utf-8') as f:
        d = json.load(f)
t = Fr(d['t'][0], d['t'][1])
F = d['F']
rec = {int(k): v for k, v in d['recipes'].items()}
memo = {}


def val(i):
    stack = [i]
    while stack:
        j = stack[-1]
        if j in memo:
            stack.pop()
            continue
        rc = rec[j]
        kids = [rc[1]] if rc[0] == 'J' else ([rc[1], rc[2]] if rc[0] == 'B' else [])
        miss = [k for k in kids if k not in memo]
        if miss:
            stack += miss
            continue
        if rc[0] == 'base':
            v = [Z8] * 9
            v[UU] = RINV
        elif rc[0] == 'eig':
            v = [scal(x, t) for x in rv]
        elif rc[0] == 'J':
            u = memo[rc[1]]
            v = [u[REFL[k]] for k in range(9)]
        elif rc[0] == 'B':
            v = G(memo[rc[1]], memo[rc[2]])
        else:
            raise ValueError(rc)
        memo[j] = v
        stack.pop()
    return memo[i]


Q = [val(i) for i in F]
n = len(Q)
kinds = {k: sum(1 for i in F if rec[i][0] == k) for k in ('base', 'eig', 'J', 'B')}
print('    vectors: %d, recipe kinds: %s, t = %s  [%.0fs]' % (n, kinds, t, time.time() - T0), flush=True)
assert len(set(F)) == n
for q in Q:
    assert all(sign(x) >= 0 for x in q)
b0 = [Z8] * 9
b0[UU] = RINV
dom = [p for p, q in enumerate(Q) if all(sign(add(q[k], neg(b0[k]))) >= 0 for k in range(9))]
assert dom
print('OK  (i) all %d vectors are >= 0, and rho^-1 e_UU <= q for %d of them' % (n, len(dom)), flush=True)
B3 = scal(mul(RINV, RINV), 3)
eq = 0
for q in Q:
    sq = Z8
    for k in range(9):
        if CHI[k]:
            sq = add(sq, q[k])
    sg = sign(add(B3, neg(sq)))
    assert sg >= 0
    eq += sg == 0
assert eq >= 1
print('OK  <chi, q> <= 3 rho^-2 for all q, with equality for %d vector(s): max_q <chi, q> = 3 rho^-2 = %.10f'
      % (eq, float(bounds(B3)[0])), flush=True)


# rigorous float enclosures: Qlo <= q <= Qhi entrywise
def fl_lo(x):
    f = float(x)
    return f if Fr(f) <= x else math.nextafter(f, -math.inf)


def fl_hi(x):
    f = float(x)
    return f if Fr(f) >= x else math.nextafter(f, math.inf)


Qlo = np.zeros((n, 9))
Qhi = np.zeros((n, 9))
for p, q in enumerate(Q):
    for k in range(9):
        if not any(q[k]):
            continue
        l, h = bounds(q[k])
        Qlo[p, k] = max(fl_lo(l), 0.0)
        Qhi[p, k] = fl_hi(h)
assert (Qlo >= 0).all() and (Qhi >= Qlo).all()
# Left side: sum of at most NT products of nonnegative floats; each product and each addition has relative
# rounding error <= 2^-53, so the computed value is >= (1 - 2^-53)^(2 NT) times the exact sum of the Qhi
# products; multiplying by (1 + 1e-12) more than compensates (2 NT 2^-53 < 1e-13).
assert 2 * NT * 2.0**-53 < 1e-13
LHS = np.zeros((n, n, 9))
for a, b, k in TR:
    LHS[:, :, k] += np.outer(Qhi[:, a], Qhi[:, b])
LHS *= (1 + 1e-12)
certs = d['certs']
assert len(certs) == n * n
seen = np.zeros((n, n), dtype=bool)
RHS = np.zeros((n, n, 9))
nint = 0
nterms = 0
maxterms = 0
for key, c in certs.items():
    i, j = (int(z) for z in key.split(','))
    assert key == '%d,%d' % (i, j) and 0 <= i < n and 0 <= j < n and not seen[i, j]
    seen[i, j] = True
    if isinstance(c, int):
        assert 0 <= c < n
        RHS[i, j] = Qlo[c]
        nint += 1
    else:
        tot = 0
        acc = np.zeros(9)
        for m, v in c.items():
            m = int(m)
            v = int(v)
            assert 0 <= m < n and 0 <= v < 2**53
            tot += v
            acc += (v / 2.0**40) * Qlo[m]
            nterms += 1
        assert tot <= 1 << 40
        maxterms = max(maxterms, len(c))
        RHS[i, j] = acc
assert seen.all()
# Right side: at most maxterms products and additions of nonnegative floats, same argument.
assert 2 * maxterms * 2.0**-53 < 1e-13
RHS *= (1 - 1e-12)
ok = (LHS <= RHS).all(axis=2)
bad = list(zip(*np.nonzero(~ok)))
print('    pairs: %d (%d with a single vertex, %d weighted, %d weight terms); float filter inconclusive: %d  [%.0fs]'
      % (n * n, nint, n * n - nint, nterms, len(bad), time.time() - T0), flush=True)
del LHS, RHS
ex = 0
for i, j in bad:
    y = G(Q[i], Q[j])
    c = certs['%d,%d' % (i, j)]
    if isinstance(c, int):
        rhs = Q[c]
    else:
        rhs = [Z8] * 9
        for m, v in c.items():
            rhs = [add(rhs[k], scal(Q[int(m)][k], Fr(int(v), 1 << 40))) for k in range(9)]
    for k in range(9):
        assert sign(add(rhs[k], neg(y[k]))) >= 0, ('FAIL', i, j, k)
    ex += 1
print('OK  (ii) independent check: all %d ordered pairs certified (%d decided exactly in Q(rho))  [%.0fs]'
      % (n * n, ex, time.time() - T0))
print('ALL OK')
