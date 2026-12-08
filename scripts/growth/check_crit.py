"""Strict exact checker for a critical certificate cert_crit_<tag>.json (gamma = rho exactly).
  python check_crit.py cert_crit_crit635.json.gz        (env NW <= 3 worker processes for the integer stage)
Proves: mm(T) <= 3 rho^(n-3) for every triangulation T of a convex n-gon.

Certificate: a finite list Q of vectors in Q(rho)^9, each given by a recipe tree
   ('base',) = rho^-1 e_UU | ('eig',) = t r  (t rational, r exact right Perron vector of A = JL, w_L.r = 1)
   | ('J', k) = J q_k | ('B', i, j) = B(q_i, q_j),
and for every ordered pair (i, j) of Q either an index p with B(q_i, q_j) <= q_p, or integer weights v_p
(lambda_p = v_p / 2^40, sum <= 1) with B(q_i, q_j) <= sum_p lambda_p q_p.
Checked: (0) r is exact: w_L.r = 1, L r = rho J r (not needed for soundness, only for the name);
(1) all q >= 0; (2) rho^-1 e_UU <= some q; (3) every one of the |Q|^2 ordered pairs, exactly:
first with rigorous integer interval enclosures (scale 2^160), inconclusive pairs exactly in Q(rho).
(4) chi.q <= 3 rho^-2 exactly for every q.
Then the invariant-set lemma of the paper (Lemma 10.1 of main.tex) gives mm(T) <= 3 rho^(n-3)."""
import os, sys, json, pickle, time
from fractions import Fraction as Fr
from core import TRANS, REFL, C, UU
from qrho import *
S = 160


def load_json(path):
    """Read a certificate; a name ending in .gz is read through gzip."""
    if path.endswith('.gz'):
        import gzip
        with gzip.open(path, 'rt', encoding='utf-8') as f:
            return json.load(f)
    with open(path, encoding='utf-8') as f:
        return json.load(f)

def exact_vertices(recipes, t, need, r):
    memo = {}
    order = []
    # iterative post-order to avoid deep recursion
    for root in need:
        stack = [(root, False)]
        while stack:
            i, done = stack.pop()
            if i in memo: continue
            rec = recipes[i]
            kids = [rec[1]] if rec[0] == 'J' else ([rec[1], rec[2]] if rec[0] == 'B' else [])
            if not done:
                stack.append((i, True)); stack += [(k, False) for k in kids if k not in memo]; continue
            if rec[0] == 'base':
                v = [ZERO] * 9; v[UU] = RINV
            elif rec[0] == 'eig':
                v = [sc(x, t) for x in r]
            elif rec[0] == 'J':
                u = memo[rec[1]]; v = [u[REFL[k]] for k in range(9)]
            elif rec[0] == 'B':
                x, y = memo[rec[1]], memo[rec[2]]; v = [ZERO] * 9
                for a, b, k in TRANS:
                    v[k] = add(v[k], mul(x[a], y[b]))
            else:
                raise ValueError(rec)
            memo[i] = v
    return memo

def enclose(v):
    lo, hi = [], []
    for x in v:
        l, h = bounds(x)
        lo.append((l.numerator << S) // l.denominator)
        hi.append(-((-h.numerator << S) // h.denominator))
    return lo, hi

_E = None
def _init(E):
    global _E; _E = E
def _chunk(items):
    bad = []
    for key, cert in items:
        i, j = map(int, key.split(','))
        xi, yj = _E[i][1], _E[j][1]
        yh = [0] * 9
        for a, b, k in TRANS: yh[k] += xi[a] * yj[b]
        if isinstance(cert, int):
            lo = _E[cert][0]
            ok = all(yh[k] <= lo[k] << S for k in range(9))
        else:
            lam = {int(m): int(v) for m, v in cert.items()}
            ok = all(yh[k] << 40 <= sum(v * _E[m][0][k] for m, v in lam.items()) << S for k in range(9))
        if not ok: bad.append(key)
    return bad

if __name__ == '__main__':
    t0 = time.time()
    d = load_json(sys.argv[1])
    t = Fr(d['t'][0], d['t'][1]); F = d['F']
    recipes = {int(k): tuple(v) for k, v in d['recipes'].items()}
    r = pickle.load(open('r_exact.pkl', 'rb'))
    # (0) sanity of r (exact)
    s = ZERO
    for a, b in zip(WL, r): s = add(s, mul(a, b))
    assert s == ONE
    from strip_dual import Lmat
    for i in range(9):
        Lr = ZERO
        for j in range(9):
            if Lmat[i][j]: Lr = add(Lr, r[j])
        assert Lr == mul(RHO, r[REFL[i]])
    ex = exact_vertices(recipes, t, F, r)
    Q = [ex[i] for i in F]; nQ = len(Q)
    # (1) nonnegativity, (2) base
    for q in Q: assert all(sign(x) >= 0 for x in q)
    b = [ZERO] * 9; b[UU] = RINV
    assert any(all(sign(sub(q[k], b[k])) >= 0 for k in range(9)) for q in Q)
    E = [enclose(q) for q in Q]
    print('exact vertices: %d (ancestors %d), %.0fs' % (nQ, len(ex), time.time() - t0), flush=True)
    # (3) pairs: the key set must be exactly all ordered pairs
    certs = d['certs']
    keys = set()
    for key, cert in certs.items():
        i, j = map(int, key.split(','))
        assert 0 <= i < nQ and 0 <= j < nQ and key == '%d,%d' % (i, j)
        keys.add((i, j))
        if isinstance(cert, int): assert 0 <= cert < nQ
        else:
            lam = {int(m): int(v) for m, v in cert.items()}
            assert all(0 <= m < nQ and v >= 0 for m, v in lam.items()) and sum(lam.values()) <= 1 << 40
    assert len(keys) == nQ * nQ
    items = list(certs.items()); CH = 2000
    chunks = [items[s:s + CH] for s in range(0, len(items), CH)]
    NW = min(3, int(os.environ.get('NW', '3')))
    if NW > 1:
        from multiprocessing import Pool
        with Pool(NW, initializer=_init, initargs=(E,)) as p:
            bad = sum(p.map(_chunk, chunks), [])
    else:
        _init(E); bad = sum(map(_chunk, chunks), [])
    print('integer enclosure stage: %d pairs, %d inconclusive, %.0fs' % (len(items), len(bad), time.time() - t0),
          flush=True)
    for key in bad:
        i, j = map(int, key.split(',')); cert = certs[key]
        y = [ZERO] * 9
        for a, bb, k in TRANS: y[k] = add(y[k], mul(Q[i][a], Q[j][bb]))
        if isinstance(cert, int): rhs = Q[cert]
        else:
            rhs = [ZERO] * 9
            for m, v in cert.items(): rhs = [add(rhs[k], sc(Q[int(m)][k], Fr(int(v), 1 << 40))) for k in range(9)]
        assert all(sign(sub(rhs[k], y[k])) >= 0 for k in range(9)), ('FAILED pair', key)
    # (4) the constant: chi.q <= 3 rho^-2 exactly for every q (chi = closing vector), so
    #     mm(T) = chi.v(T) <= rho^(n-1) max_q chi.q <= 3 rho^(n-3); equality at the triangle (n = 3)
    bound3 = sc(mul(RINV, RINV), 3)
    nEq = 0
    for q in Q:
        s3 = ZERO
        for k in range(9):
            if C[k]: s3 = add(s3, q[k])
        sg = sign(sub(bound3, s3))
        assert sg >= 0, 'chi.q > 3 rho^-2'
        nEq += (sg == 0)
    assert nEq >= 1
    print('[OK] critical certificate (gamma = rho exactly): %d vertices, all %d ordered pairs certified '
          '(%d needed exact Q(rho) arithmetic), %.0fs' % (nQ, len(items), len(bad), time.time() - t0))
    print('[OK] max_q chi.q = 3 rho^-2 exactly (= 1.1347572149...; attained by %d vertex)' % nEq)
    print('     => mm(T) <= 3 rho^(n-3) for every triangulation T of a convex n-gon (equality for n = 3)')
