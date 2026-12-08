"""Exact verification for research_fan/fan_theorem_v4.tex.  Integer arithmetic only; uses mmcore.py.

  python verify_fan_v4.py                 sections A-F (a few minutes)
  python verify_fan_v4.py --split N K k   only section F for one n (worker k of K): the split (P2) + (E) at
                                          every vertex of maximum degree, and (C+) there

Notation (fan_theorem_v4.tex): T a triangulation of the convex n-gon, v a vertex, pi = z_1 ... z_{n-1} the path
T - v (z_r = v + r mod n), S = {r : z_r ~ v}, pockets Q_j on consecutive r < r' of S with r' - r >= 2.
Path states x_k = A^k e_M; Gamma_Q[s][t] = B(D_Q e_s, e_t), D_Q = M_Q - A^(m+1).
"""
import sys, time, itertools
from functools import lru_cache
from collections import Counter
from mmcore import trees, size, vec, edges_of_tree, brute_mm, fan_formula, close
sys.setrecursionlimit(10000)
T0 = time.time()
def ok(msg): print(f"OK  {msg}   [{time.time() - T0:.1f}s]", flush=True)

P = [1, 1, 1]
while len(P) < 400: P.append(P[-2] + P[-3])
def p(k): return P[k] if k >= 0 else 0
Mi, Ui, Fi = 0, 1, 2
def ix(a, b): return 3 * a + b

# ------------------------------------------------------------------ exact counters
def counter(vs, edges, must0=()):
    """number of maximal matchings of (vs, edges) covering every vertex of must0"""
    ren = {v: i for i, v in enumerate(vs)}; nv = len(vs); up = [0] * nv
    for a, b in edges:
        if a in ren and b in ren:
            i, j = sorted((ren[a], ren[b])); up[i] |= 1 << j
    m0 = 0
    for y in must0:
        if y in ren: m0 |= 1 << ren[y]
    @lru_cache(None)
    def rec(i, cov, must):
        if i == nv: return 1
        bit = 1 << i
        if cov & bit: return rec(i + 1, cov, must)
        tot = 0; avail = up[i] & ~cov; w = avail
        while w:
            lb = w & -w; tot += rec(i + 1, cov | bit | lb, must); w ^= lb
        if not (must & bit): tot += rec(i + 1, cov, must | avail)
        return tot
    return rec(0, 0, m0)

def matchings(edges):
    out = []
    def rec(k, used):
        if k == len(edges): out.append(used); return
        a, b = edges[k]; rec(k + 1, used)
        if not (used >> a & 1 or used >> b & 1): rec(k + 1, used | 1 << a | 1 << b)
    out_all = []
    def rec2(k, cur, used):
        if k == len(edges): out_all.append((tuple(cur), used)); return
        a, b = edges[k]; rec2(k + 1, cur, used)
        if not (used >> a & 1 or used >> b & 1): rec2(k + 1, cur + [(a, b)], used | 1 << a | 1 << b)
    rec2(0, [], 0); return out_all

def MQ_brute(nv, edges, s, t):
    """transfer matrix of superadditivity_v3.tex (rows: state of t, columns: constraint at s), by enumeration"""
    Mx = [[0] * 3 for _ in range(3)]
    nb = [set() for _ in range(nv)]
    for a, b in edges: nb[a].add(b); nb[b].add(a)
    for _, used in matchings(edges):
        cov = lambda x: used >> x & 1
        for sig in range(3):
            if sig == Mi and cov(s): continue
            if sig == Fi and not cov(s): continue
            s_cov = cov(s) or sig == Mi
            if not all((s in (a, b) and s_cov) or cov(a) or cov(b) or t in (a, b) for a, b in edges): continue
            if cov(t): tau = Mi
            else: tau = Fi if any(not cov(x) and not (x == s and s_cov) for x in nb[t]) else Ui
            Mx[tau][sig] += 1
    return Mx

def MQ_from_vec(y):
    """the same matrix from the 9-state pocket vector of mmcore.py (base edge st not in the vector)"""
    Mx = [[0] * 3 for _ in range(3)]
    for tau in range(3):
        Mx[tau][Mi] = y[ix(Ui, tau)] + y[ix(Fi, tau)]
        Mx[tau][Fi] = y[ix(Mi, tau)]
    Mx[Mi][Fi] += sum(y[ix(a, b)] for a in (Ui, Fi) for b in (Ui, Fi))       # matchings using the base st
    for tau in range(3): Mx[tau][Ui] = Mx[tau][Fi]
    Mx[Mi][Ui] += y[ix(Ui, Mi)]; Mx[Fi][Ui] += y[ix(Ui, Ui)] + y[ix(Ui, Fi)]   # s uncovered (state U)
    return Mx

A = [[0, 1, 1], [1, 0, 0], [0, 1, 0]]
def mul(X, Y): return [[sum(X[i][k] * Y[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
def app(X, v): return tuple(sum(X[i][j] * v[j] for j in range(3)) for i in range(3))
APOW = [[[1, 0, 0], [0, 1, 0], [0, 0, 1]]]
for _ in range(60): APOW.append(mul(A, APOW[-1]))
XS = [(1, 0, 0)]
for _ in range(120): XS.append(app(A, XS[-1]))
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

# ------------------------------------------------------------------ A. path states, transfer matrices, Gamma >= 0
for k in range(0, 100):
    x = XS[k]
    assert x[0] + x[1] == p(k) or k == 0                     # a + e = mm(P_k) (k >= 1)
    if k >= 1: assert x[1] + x[2] == p(k - 1)                 # e + h = mm(P_{k-1})
for m in range(0, 8):
    for t in trees(m):
        nv = m + 2; Es = edges_of_tree(t) if m else [(0, 1)]
        assert MQ_from_vec(vec(t)) == MQ_brute(nv, Es, 0, nv - 1)
cnt = 0
for m in range(1, 12):
    for t in trees(m):
        G = Gam(t); cnt += 1
        assert all(G[s][u] >= 0 for s in range(3) for u in range(3))
        if m <= 8:
            nv = m + 2; Es = edges_of_tree(t); V = list(range(nv))
            mmQ = counter(V, Es)
            assert G[Ui][Ui] == mmQ - p(m + 2)
            assert G[Mi][Ui] == counter(V[1:], [e for e in Es if 0 not in e]) - p(m + 1)
            assert G[Ui][Mi] == counter(V[:-1], [e for e in Es if nv - 1 not in e]) - p(m + 1)
            assert G[Fi][Fi] == counter(V, Es, [0, nv - 1]) - (p(m - 2) if m >= 2 else 0)
ok(f"A: path states; M_Q from the 9-vector = enumeration (m <= 7); Gamma_Q >= 0 entrywise for all {cnt} pockets "
   "with 1 <= m <= 11; the four entry identities of Lemma 2 (m <= 8)")

# ------------------------------------------------------------------ triangulation helpers
def tree_diags(t, n):
    D = set()
    def rec(t, i, j):
        if t is None: return
        k = i + size(t[0]) + 1
        if k - i > 1: D.add((i, k))
        if j - k > 1: D.add((k, j))
        rec(t[0], i, k); rec(t[1], k, j)
    rec(t, 0, n - 1); return D
def tri_edges(n, D):
    return sorted(set((min(i, (i + 1) % n), max(i, (i + 1) % n)) for i in range(n)) | set(D))

def analyse(n, Es, v, direct=False):
    Ess = set(Es); z = lambda r: (v + r) % n
    adj = lambda x, y: (min(x, y), max(x, y)) in Ess
    S = [r for r in range(1, n) if adj(v, z(r))]
    def tr(i, j):
        if j - i == 1: return None
        for k in range(i + 1, j):
            if adj(z(i), z(k)) and adj(z(k), z(j)): return (tr(i, k), tr(k, j))
        raise AssertionError
    pockets = []
    for a, b in zip(S, S[1:]):
        if b - a >= 2:
            t = tr(a, b)
            gains = {r: (p(r - 1) * gam(t, a - r, n - b) if r <= a else p(n - 1 - r) * gam(t, a, r - b)) for r in S}
            loss = sum(p(i - 1) * p(n - 1 - i) for i in range(a + 1, b))
            pockets.append(dict(a=a, b=b, t=t, m=b - a - 1, gains=gains, D=sum(gains.values()) - loss))
    path = [z(r) for r in range(1, n)]
    U = counter(path, [e for e in Es if v not in e], [z(r) for r in S])
    C = sum(q['D'] for q in pockets) + U - n % 2
    return S, pockets, U, C

# ------------------------------------------------------------------ B. gain formula against direct counts
cnt = 0
for n in range(5, 11):
    for t in trees(n - 2):
        Es = tri_edges(n, tree_diags(t, n))
        for v in range(n):
            S, pockets, U, C = analyse(n, Es, v)
            z = lambda r: (v + r) % n
            path = [z(r) for r in range(1, n)]
            pe = [tuple(sorted((path[k], path[k + 1]))) for k in range(n - 2)]
            for q in pockets:
                A_ = {z(r) for r in range(q['a'], q['b'] + 1)}
                Cj = [e for e in Es if e[0] in A_ and e[1] in A_ and e not in pe]
                for r in S:
                    u = z(r); vs = [x for x in path if x != u]; pu = [e for e in pe if u not in e]
                    direct = counter(vs, pu + [e for e in Cj if u not in e]) - counter(vs, pu)
                    assert direct == q['gains'][r]; cnt += 1
            # U_v and the exact split mm(T) - f_n = I + C with I >= 0 (Theorem S of superadditivity_v3)
            mmT = close(vec(t))
            sumfull = sum(counter([x for x in path if x != z(r)], [e for e in Es if v not in e and z(r) not in e]) for r in S)
            assert mmT == sumfull + U and mmT == brute_mm(n, Es) if n <= 8 else mmT == sumfull + U
            I = sumfull - sum(counter([x for x in path if x != z(r)], [e for e in pe if z(r) not in e]) for r in S) \
                - sum(sum(q['gains'].values()) for q in pockets)
            assert I >= 0 and mmT - fan_formula(n) == I + C
            if len(S) == 2: assert I == 0 and C == mmT - fan_formula(n)      # ear vertex: C = mm(T) - f_n
ok(f"B: g_j(u) = p * x_L^T Gamma_Q x_R on {cnt} (pocket, u) pairs, all vertices, n <= 10; mm(T) - f_n = I + C, "
   "I >= 0; at a vertex of degree 2, I = 0 and C = mm(T) - f_n")

# ------------------------------------------------------------------ C. lower bound for U_v (Lemma 5)
def mm_inner(t):
    m = size(t); Es = edges_of_tree(t)
    return counter(list(range(1, m + 1)), [e for e in Es if 0 not in e and m + 1 not in e])
cnt = 0
for n in range(5, 13 if '--full' in sys.argv else 12):
    for t in trees(n - 2):
        Es = tri_edges(n, tree_diags(t, n))
        for v in range(n):
            S, pockets, U, C = analyse(n, Es, v)
            if not pockets: assert U == (n % 2); continue
            big = [q for q in pockets if q['m'] >= 2]; ears = [q for q in pockets if q['m'] == 1]
            prod = 1
            for q in big: prod *= mm_inner(q['t'])
            if ears or len(S) % 2 == 0: assert U >= prod
            else: assert U >= prod // max(mm_inner(q['t']) for q in big)
            assert U >= 1; cnt += 1
ok(f"C: U_v >= prod over pockets with >= 2 interior vertices of mm(Q - s - t) (one factor dropped if no ear and d odd), "
   f"U_v >= 1; {cnt} (T, v) pairs with a nontrivial pocket")

# ------------------------------------------------------------------ D. one pocket in the minimal context = fan theorem for v + Q
for m in range(1, 12):
    for t in trees(m):
        G = Gam(t)
        lhs = G[Mi][Ui] + G[Ui][Mi] + G[Fi][Fi] + (p(m - 2) if m >= 2 else 0) - (m + 3) % 2
        rhs = sum(p(i) * p(m + 1 - i) for i in range(1, m + 1))
        R = (t, None)            # the polygon v + Q as a pocket on the edge (s, v): Q then the edge (v, ... )
        assert lhs - rhs == close(vec((None, t))) - fan_formula(m + 3)
        assert lhs - rhs >= 0
ok("D: for every pocket Q with m <= 11: Gamma[M,U] + Gamma[U,M] + Gamma[F,F] + p_{m-2} - [m+3 odd] - sum_i p_i p_{m+1-i} "
   "= mm(v + Q) - f_{m+3} >= 0 (Lemma 4)")

# ------------------------------------------------------------------ E/F. the split (C+) and (P2)+(E)
def split_stats(n, allv, st, worst, K=1, kk=0):
    for i, t in enumerate(trees(n - 2)):
        if i % K != kk: continue
        Es = tri_edges(n, tree_diags(t, n)); deg = [0] * n
        for a, b in Es: deg[a] += 1; deg[b] += 1
        md = max(deg)
        if md == n - 1: continue
        for v in range(n):
            if deg[v] == 2 or (not allv and deg[v] != md): continue
            S, pockets, U, C = analyse(n, Es, v)
            st['cases'] += 1
            assert C > 0
            neg = sum(min(q['D'], 0) for q in pockets)
            if neg < 0:
                st['some D_j < 0'] += 1
                assert neg + U - n % 2 > 0                                   # (C+)
                worst[0] = min(worst[0], neg + U - n % 2)
            if not allv:
                for q in pockets:
                    if q['m'] >= 2: assert q['D'] >= 0                       # (P2)
                ears = [q for q in pockets if q['m'] == 1]
                if ears: assert sum(q['D'] for q in ears) + U - n % 2 > 0    # (E)
                if any(q['D'] < 0 for q in ears): st['negative ear'] += 1

if '--split' in sys.argv:
    i0 = sys.argv.index('--split'); n, K, kk = (int(x) for x in sys.argv[i0 + 1:i0 + 4])
    st = Counter(); worst = [10 ** 18]
    split_stats(n, False, st, worst, K, kk)
    print(f"    n={n} worker {kk}/{K}: {dict(st)}, min slack of (C+) = {worst[0] if worst[0] < 10 ** 18 else '-'}")
    ok(f"F: (P2), (E), (C) and (C+) at every vertex of maximum degree, n = {n}, worker {kk}/{K}")
    sys.exit(0)

for n in range(6, 13):
    st = Counter(); worst = [10 ** 18]; split_stats(n, True, st, worst)
    print(f"    n={n}: {dict(st)}, min slack of (C+) = {worst[0] if worst[0] < 10 ** 18 else '-'}")
ok("E: (C) and (C+) at EVERY vertex of degree >= 3 of every non-fan, n <= 12")
for n in range(6, 14):
    st = Counter(); worst = [10 ** 18]; split_stats(n, False, st, worst)
    print(f"    n={n}: {dict(st)}, min slack of (C+) = {worst[0] if worst[0] < 10 ** 18 else '-'}")
ok("F: (P2), (E), (C), (C+) at every vertex of maximum degree of every non-fan, n <= 13 (n = 14: --split 14 K k)")
print(f"ALL OK  total runtime {time.time() - T0:.1f}s")
