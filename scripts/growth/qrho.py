"""Exact arithmetic in Q(rho) = Q[x]/(P), P = x^8 - x^6 - 2x^5 - x^4 - x^3 + x^2 + 1, with rigorous signs."""
from fractions import Fraction as Fr
PL = [1, 0, 1, -1, -1, -2, -1, 0, 1]
def mul(a, b):
    p = [Fr(0)] * 15
    for i in range(8):
        if a[i]:
            for j in range(8):
                if b[j]: p[i + j] += a[i] * b[j]
    for k in range(14, 7, -1):
        if p[k]:
            cf = p[k]; p[k] = Fr(0)
            for j in range(8): p[k - 8 + j] -= cf * PL[j]
    return p[:8]
def add(a, b): return [x + y for x, y in zip(a, b)]
def sub(a, b): return [x - y for x, y in zip(a, b)]
def sc(a, s): return [x * s for x in a]
def const(q): return [Fr(q)] + [Fr(0)] * 7
ZERO = const(0); ONE = const(1); RHO = [Fr(0), Fr(1)] + [Fr(0)] * 6
RINV = [Fr(x) for x in (0, -1, 1, 1, 2, 1, 0, -1)]
assert mul(RHO, RINV) == ONE
def ev(c, x):
    r = Fr(0)
    for t in reversed(c): r = r * x + t
    return r
lo, hi = Fr(8, 5), Fr(17, 10)
assert ev(PL, lo) < 0 < ev(PL, hi)
for _ in range(160):
    m = (lo + hi) / 2
    if ev(PL, m) < 0: lo = m
    else: hi = m
RLO, RHI = lo, hi            # rho in [RLO, RHI], width < 1e-48
def bounds(a):
    l = h = Fr(0)
    for k in range(8):
        if a[k] > 0: l += a[k] * RLO**k; h += a[k] * RHI**k
        elif a[k] < 0: l += a[k] * RHI**k; h += a[k] * RLO**k
    return l, h
def sign(a):
    if all(x == 0 for x in a): return 0
    l, h = bounds(a)
    if l > 0: return 1
    if h < 0: return -1
    raise RuntimeError('interval too wide')
def inv(a):
    # solve (multiplication by a) z = 1 by Gaussian elimination over Q
    M = [mul(a, [Fr(1) if i == j else Fr(0) for i in range(8)]) for j in range(8)]   # column j = a*x^j
    A = [[M[j][i] for j in range(8)] + [Fr(1) if i == 0 else Fr(0)] for i in range(8)]
    for c in range(8):
        p = next(r for r in range(c, 8) if A[r][c] != 0); A[c], A[p] = A[p], A[c]
        piv = A[c][c]; A[c] = [x / piv for x in A[c]]
        for r in range(8):
            if r != c and A[r][c] != 0:
                f = A[r][c]; A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    z = [A[i][8] for i in range(8)]
    assert mul(z, a) == ONE
    return z
# exact left Perron vector w_L of A = JL (paper, Sec. 4.1) and right Perron vector r with w_L.r = 1
r1 = RINV; r2 = mul(r1, r1); r3 = mul(r2, r1); r4 = mul(r3, r1)
w = [None] * 9
w[4] = ONE; w[1] = r1; w[0] = r2; w[6] = r3; w[8] = add(r2, r4)
w[3] = sub(sub(sub(RHO, r1), r2), r4)
w[7] = mul(r1, add(w[1], w[3])); w[2] = mul(r1, w[7])
w[5] = mul(r1, add(add(w[1], w[6]), w[8]))
WL = w
