"""
cert_small.py -- exact verification that mm(T) <= C rho^n for every strip triangulation
(equivalently JSR{L,R} <= rho), using an 18-class (36-vertex) J-symmetric invariant
downward-closed convex set D = {x >= 0 : x <= sum_j lam_j F_j, lam >= 0, sum lam <= 1}.

Proof scheme (A = JL, L = JA, R = AJ, T_A(u) = rho^{-1} A^T u):
  * T_L(u) = rho^{-1} L^T u = T_A(J u),  T_R(u) = rho^{-1} R^T u = J T_A(u).
  * F = {v, Jv : v in CLASSES} is J-closed, so it suffices that T_A(f) in D for each f in F.
    Each check is either  T_A(f) <= F_j  (single vertex) or  T_A(f) <= sum lam_j F_j, sum lam_j <= 1.
  * w_L in F, hence rho^{-k} W^T w_L in D for every word W of length k, and
    mm(T) = c^T W e_UU <= rho^2 w_L^T W e_UU <= rho^n max_{f in F} f_UU.
Only exact arithmetic in Q(rho) = Q[x]/(P) and exact rational interval bounds on rho are used.
"""
from fractions import Fraction as Fr
from itertools import product

# ---------- matrices (paper, eq. (L)); states MM MU MF UM UU UF FM FU FF ----------
L = [[0,0,0,1,0,0,1,0,0],[0,0,0,0,1,0,0,1,0],[0,0,0,0,0,1,0,0,1],[1,0,0,0,1,1,0,1,1],
     [0,1,0,0,0,0,0,0,0],[0,0,1,0,0,0,0,0,0],[0,0,0,1,0,0,0,0,0],[0,0,0,0,0,0,0,0,0],
     [0,0,0,0,1,1,0,0,0]]
REFL = [0,3,6,1,4,7,2,5,8]                     # (a,b) -> (b,a)
A = [[L[REFL[i]][j] for j in range(9)] for i in range(9)]          # A = J L
R = [[L[REFL[i]][REFL[j]] for j in range(9)] for i in range(9)]    # R = J L J
C_MM = [1,1,0,1,1,1,0,1,1]; UU = 4

# ---------- brute-force sanity check of the transfer matrices (n <= 9) ----------
def mm_brute(n, edges):
    adj = [set() for _ in range(n)]
    for a,b in edges: adj[a].add(b); adj[b].add(a)
    E = sorted(edges); cnt = 0
    def rec(i, used, M):
        nonlocal cnt
        if i == len(E):
            un = [v for v in range(n) if v not in used]
            if all(b not in adj[a] for a in un for b in un): cnt += 1
            return
        a,b = E[i]
        rec(i+1, used, M)
        if a not in used and b not in used: rec(i+1, used|{a,b}, M)
    rec(0, frozenset(), None); return cnt
for n in range(3, 10):
    for word in product('LR', repeat=n-2):
        u, v, nxt, edges = 0, 1, 2, [(0,1)]
        x = [0]*9; x[UU] = 1
        for ch in word:
            M = L if ch == 'L' else R
            x = [sum(M[i][j]*x[j] for j in range(9)) for i in range(9)]
            edges += [(min(nxt,u),max(nxt,u)), (min(nxt,v),max(nxt,v))]
            if ch == 'L': u = nxt
            else: v = nxt
            nxt += 1
        assert sum(C_MM[i]*x[i] for i in range(9)) == mm_brute(n, edges)
print("[OK] L, R, c reproduce brute-force mm for all strips, n = 3..9")

# ---------- Q(rho) arithmetic ----------
PL = [1,0,1,-1,-1,-2,-1,0,1]      # P(x) = x^8 - x^6 - 2x^5 - x^4 - x^3 + x^2 + 1, low degree first
def mul(a, b):
    p = [Fr(0)]*15
    for i in range(8):
        if a[i]:
            for j in range(8):
                if b[j]: p[i+j] += a[i]*b[j]
    for k in range(14, 7, -1):
        if p[k]:
            cf = p[k]; p[k] = Fr(0)
            for j in range(8): p[k-8+j] -= cf*PL[j]
    return p[:8]
def add(a, b): return [x+y for x,y in zip(a,b)]
def sub(a, b): return [x-y for x,y in zip(a,b)]
def sc(a, s): return [x*s for x in a]
def const(q): return [Fr(q)] + [Fr(0)]*7
ZERO = const(0); ONE = const(1); RHO = [Fr(0),Fr(1)]+[Fr(0)]*6
RINV = [Fr(x) for x in (0,-1,1,1,2,1,0,-1)]          # rho^{-1} = -r^7+r^5+2r^4+r^3+r^2-r
assert mul(RHO, RINV) == ONE
def ev(c, x):
    r = Fr(0)
    for t in reversed(c): r = r*x + t
    return r
lo, hi = Fr(8,5), Fr(17,10)
assert ev(PL, lo) < 0 < ev(PL, hi)
for _ in range(100):
    m = (lo+hi)/2
    if ev(PL, m) < 0: lo = m
    else: hi = m
def bounds(a):
    l = h = Fr(0)
    for k in range(8):
        if a[k] > 0: l += a[k]*lo**k; h += a[k]*hi**k
        elif a[k] < 0: l += a[k]*hi**k; h += a[k]*lo**k
    return l, h
def sign(a):              # exact sign of an element of Q(rho)
    if all(x == 0 for x in a): return 0
    l, h = bounds(a)
    if l > 0: return 1
    if h < 0: return -1
    raise RuntimeError("interval too wide")
def le(a, b): return sign(sub(b, a)) >= 0
def vmax(x, y): return [xi if le(yi, xi) else yi for xi, yi in zip(x, y)]

# ---------- exact left Perron vector w_L (paper, Sec. 4.1) ----------
r1 = RINV; r2 = mul(r1,r1); r3 = mul(r2,r1); r4 = mul(r3,r1)
w = [None]*9
w[4] = ONE; w[1] = r1; w[0] = r2; w[6] = r3; w[8] = add(r2, r4)
w[3] = sub(sub(sub(RHO, r1), r2), r4)
w[7] = mul(r1, add(w[1], w[3])); w[2] = mul(r1, w[7])
w[5] = mul(r1, add(add(w[1], w[6]), w[8]))
wL = w
def TA(u):   # rho^{-1} A^T u
    return [mul(RINV, [sum((A[i][j]*u[i][k] for i in range(9)), Fr(0)) for k in range(8)]) for j in range(9)]
def Jv(u): return [u[REFL[i]] for i in range(9)]
assert TA(wL) == wL, "A^T w_L = rho w_L fails"
assert all(sign(x) > 0 for x in wL)
r2rho = mul(RHO, RHO)
assert all(le(const(C_MM[i]), mul(r2rho, wL[i])) for i in range(9))
print("[OK] A^T w_L = rho w_L exactly, w_L > 0, c <= rho^2 w_L")

# ---------- certificate ----------
# vertex classes: componentwise max of op-words applied to w_L (A = rho^-1 A^T, J = swap)
CLASSES = [[''], ['JA'], ['JAA'], ['JAAA'], ['JAAJA'], ['JAAAA'], ['JAAAJA'], ['JAAJAA'], ['JAAJAAA'], ['JAAJAAJA'], ['JAAJAAAA'], ['JAAJAAAJA'], ['JAAJAAJAA'], ['JAAJAAJAAA'], ['JAAJAAJAAJA'], ['JAAAAA', 'JAAJAAAAA'], ['JAAAJAA', 'JAAJAAAJAA'], ['JAJA', 'JAJAJA', 'JAAJAJA', 'JAAJAJAJA', 'JAAJAAJAJA']]
from fractions import Fraction
CERTS = [('single', 0), ('single', 2), ('single', 4), ('single', 34), ('single', 6), ('single', 8), ('single', 10), ('single', 12), ('single', 14), ('single', 34), ('single', 30), ('single', 2), ('single', 32), ('single', 2), ('single', 16), ('single', 18), ('single', 20), ('single', 22), ('single', 24), ('single', 34), ('single', 30), ('single', 2), ('single', 32), ('single', 2), ('single', 26), ('single', 28), ('comb', {0: Fraction(8244002287, 1000000000000), 10: Fraction(37929889887, 62500000000), 12: Fraction(86495478017, 500000000000), 20: Fraction(23858014591, 125000000000), 25: Fraction(17495989793, 1000000000000)}), ('comb', {2: Fraction(14680375289, 125000000000), 22: Fraction(433705160299, 500000000000), 25: Fraction(11322741499, 1000000000000)}), ('comb', {2: Fraction(1821474059, 100000000000), 3: Fraction(166688451, 1000000000000), 24: Fraction(490111810451, 500000000000)}), ('comb', {2: Fraction(11442754209, 250000000000), 8: Fraction(10074483, 976562500), 34: Fraction(187822181711, 200000000000)}), ('comb', {0: Fraction(934999036389, 1000000000000), 2: Fraction(12787527383, 1000000000000), 3: Fraction(21762042499, 1000000000000), 24: Fraction(5945021727, 250000000000)}), ('comb', {2: Fraction(804026797653, 1000000000000), 3: Fraction(13235923299, 1000000000000), 8: Fraction(44839508873, 250000000000)}), ('comb', {0: Fraction(129139314713, 500000000000), 1: Fraction(3434347001, 250000000000), 6: Fraction(88740661067, 125000000000), 9: Fraction(10584890097, 1000000000000)}), ('comb', {2: Fraction(34049691619, 1000000000000), 3: Fraction(13235923299, 1000000000000), 8: Fraction(474667570763, 500000000000)}), ('single', 32), ('single', 34)]

def apply_ops(ops):
    x = wL
    for ch in ops: x = TA(x) if ch == 'A' else Jv(x)
    return x
CLS = []
for ws in CLASSES:
    v = apply_ops(ws[0])
    for o in ws[1:]: v = vmax(v, apply_ops(o))
    CLS.append(v)
F = []
for v in CLS: F += [v, Jv(v)]
assert len(F) == 2*len(CLASSES) == len(CERTS)
nineq = 0
for k, f in enumerate(F):
    y = TA(f); kind, data = CERTS[k]
    if kind == 'single':
        assert all(le(y[i], F[data][i]) for i in range(9)), k
    else:
        assert all(l >= 0 for l in data.values()) and sum(data.values()) <= 1
        rhs = [ZERO]*9
        for j, l in data.items(): rhs = [add(rhs[i], sc(F[j][i], l)) for i in range(9)]
        assert all(le(y[i], rhs[i]) for i in range(9)), k
    nineq += 9
print("[OK] T_A(f) in D for all %d vertices f of D (%d exact componentwise inequalities;"
      " %d single-vertex, %d convex-combination certificates)"
      % (len(F), nineq, sum(c[0]=='single' for c in CERTS), sum(c[0]=='comb' for c in CERTS)))
Cmax = max(bounds(f[UU])[1] for f in F)
print("[OK] Hence mm(T) <= C rho^n for every strip triangulation, C = max f_UU <= %.10f" % float(Cmax))
