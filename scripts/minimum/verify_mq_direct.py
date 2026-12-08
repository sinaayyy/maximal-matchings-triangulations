"""Cross-validation of the 9-state code used for the pocket transfer matrices.

For every pocket Q with 1 <= m <= 9 triangles (6917 pockets), the 3x3 transfer matrix Theta_Q (M_Q in the scripts)
is computed in two ways: (i) directly from its definition in the paper (transfer lemma: enumerate all matchings of
Q and classify them), (ii) from the 9-state vector of Q by the formula MQ_from_vec used in verify_p3_v7a.py and
verify_fan_v6.py.  They must agree.  The minima mu_m of the scalar gain are then recomputed from (i).

  python verify_mq_direct.py      (about 15 s)
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mmcore import trees, vec, edges_of_tree, size

M, U, F = 0, 1, 2


def MQ_from_vec(y):  # copied verbatim from verify_p3_v7a.py
    Mi, Ui, Fi = 0, 1, 2
    ix = lambda a, b: 3 * a + b
    Mx = [[0] * 3 for _ in range(3)]
    for tau in range(3):
        Mx[tau][Mi] = y[ix(Ui, tau)] + y[ix(Fi, tau)]; Mx[tau][Fi] = y[ix(Mi, tau)]
    Mx[Mi][Fi] += sum(y[ix(a, b)] for a in (Ui, Fi) for b in (Ui, Fi))
    for tau in range(3): Mx[tau][Ui] = Mx[tau][Fi]
    Mx[Mi][Ui] += y[ix(Ui, Mi)]; Mx[Fi][Ui] += y[ix(Ui, Ui)] + y[ix(Ui, Fi)]
    return Mx


def matchings(n, es):
    adj = [[] for _ in range(n)]
    for i, (a, b) in enumerate(es):
        adj[a].append((b, i)); adj[b].append((a, i))
    mate = [-1] * n
    def rec(v):
        if v == n:
            yield list(mate); return
        if mate[v] >= 0:
            yield from rec(v + 1); return
        yield from rec(v + 1)
        for u, _ in adj[v]:
            if u > v and mate[u] < 0:
                mate[v] = u; mate[u] = v
                yield from rec(v + 1)
                mate[v] = mate[u] = -1
    yield from rec(0)


def MQ_direct(t):
    m = size(t); n = m + 2; s, tt = 0, m + 1
    es = edges_of_tree(t)          # base (0, m+1) included
    adj = [set() for _ in range(n)]
    for a, b in es: adj[a].add(b); adj[b].add(a)
    Mx = [[0] * 3 for _ in range(3)]
    for mate in matchings(n, es):
        cov = [x >= 0 for x in mate]
        for sigma in (M, U, F):
            if sigma == M and cov[s]: continue
            if sigma == F and not cov[s]: continue
            c2 = list(cov)
            if sigma == M: c2[s] = True
            if not all(c2[a] or c2[b] for a, b in es if tt not in (a, b)): continue
            if cov[tt]: tau = M
            elif all(c2[w] for w in adj[tt]): tau = U
            else: tau = F
            Mx[tau][sigma] += 1
    return Mx


A = [[0, 1, 1], [1, 0, 0], [0, 1, 0]]
def mul(X, Y): return [[sum(X[i][k] * Y[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
def Bf(x, y): return x[0] * (y[1] + y[2]) + x[1] * (y[0] + y[1]) + x[2] * y[0]
EV = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
MU = {}
for m in range(1, 10):
    Ap = [[1 if i == j else 0 for j in range(3)] for i in range(3)]
    for _ in range(m + 1): Ap = mul(A, Ap)
    best = None
    for t in trees(m):
        D = MQ_direct(t)
        assert D == MQ_from_vec(vec(t)), (m, t)
        cols = [tuple(D[i][sg] - Ap[i][sg] for i in range(3)) for sg in range(3)]
        G = [[Bf(cols[sg], EV[tau]) for tau in range(3)] for sg in range(3)]
        mmin = min(G[1][1], G[0][1] + G[2][1], G[1][0] + G[1][2], G[0][0] + G[0][2] + G[2][0] + G[2][2])
        best = mmin if best is None else min(best, mmin)
    MU[m] = best
    print(m, len(trees(m)), 'M_Q direct == MQ_from_vec; mu_m =', best, flush=True)
assert [MU[m] for m in range(1, 10)] == [1, 1, 4, 5, 10, 15, 24, 36, 55]
print('OK  Theta_Q from the 9-state vector = direct enumeration for all 6917 pockets with m <= 9; '
      'mu_m = 1,1,4,5,10,15,24,36,55')
print('ALL OK')
