"""Exact vertices (in Q(rho)) from a crit_*.pkl closure, and exact check (second, independently written checker;
the certificate-generation mode of the research version is omitted here).
  python crit_exact.py check cert_crit_<tn>_<td>.json[.gz]   (exact; ends with an [OK] line)
The certificate stores, for every final vertex, its recipe tree (base | eig | J k | B i j); vertices are
recomputed exactly in Q(rho).  Pair checks: integer interval enclosures first, exact Q(rho) if inconclusive."""
import os, sys, json, pickle
os.environ["OPENBLAS_NUM_THREADS"] = "1"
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

def exact_vertices(recipes, t, need):
    r = pickle.load(open('r_exact.pkl', 'rb')) if os.path.exists('r_exact.pkl') else None
    memo = {}
    def val(i):
        if i in memo: return memo[i]
        rec = recipes[i]
        if rec[0] == 'base':
            v = [ZERO] * 9; v[UU] = RINV
        elif rec[0] == 'eig':
            v = [sc(x, t) for x in r]
        elif rec[0] == 'J':
            u = val(rec[1]); v = [u[REFL[k]] for k in range(9)]
        else:
            x, y = val(rec[1]), val(rec[2]); v = [ZERO] * 9
            for a, b, k in TRANS:
                v[k] = add(v[k], mul(x[a], y[b]))
        memo[i] = v; return v
    import sys as _s; _s.setrecursionlimit(100000)
    return {i: val(i) for i in need}

def enclose(v):
    out_lo, out_hi = [], []
    for x in v:
        l, h = bounds(x)
        L = (l.numerator << S) // l.denominator
        H = -((-h.numerator << S) // h.denominator)
        out_lo.append(L); out_hi.append(H)
    return out_lo, out_hi

def Bint(x, y):
    out = [0] * 9
    for a, b, k in TRANS: out[k] += x[a] * y[b]
    return out

if __name__ == '__main__' and sys.argv[1] == 'check':
    import time
    t0 = time.time()
    d = load_json(sys.argv[2])
    t = Fr(d['t'][0], d['t'][1]); F = d['F']
    recipes = {}
    for k, v in d['recipes'].items(): recipes[int(k)] = tuple(v)
    ex = exact_vertices(recipes, t, F)
    Q = [ex[i] for i in F]
    for q in Q: assert all(sign(x) >= 0 for x in q)
    enc = [enclose(q) for q in Q]
    print('exact vertices computed: %d (%.0fs)' % (len(Q), time.time() - t0), flush=True)
    # (i) base vector rho^{-1} e_UU is dominated by a vertex
    b = [ZERO] * 9; b[UU] = RINV
    assert any(all(sign(sub(q[k], b[k])) >= 0 for k in range(9)) for q in Q)
    nint = nexact = 0
    for key, cert in d['certs'].items():
        i, j = map(int, key.split(','))
        yh = Bint(enc[i][1], enc[j][1])                      # upper enclosure, scale 2^(2S)
        if isinstance(cert, int):
            ok = all(yh[k] <= enc[cert][0][k] << S for k in range(9))
        else:
            lam = {int(m): int(v) for m, v in cert.items()}      # weights num / 2^40
            assert all(v >= 0 for v in lam.values()) and sum(lam.values()) <= 1 << 40
            ok = all(yh[k] << 40 <= sum(v * enc[m][0][k] for m, v in lam.items()) << S for k in range(9))
        if ok: nint += 1; continue
        # exact check in Q(rho)
        y = [ZERO] * 9
        for a, bb, k in TRANS: y[k] = add(y[k], mul(Q[i][a], Q[j][bb]))
        if isinstance(cert, int): rhs = Q[cert]
        else:
            rhs = [ZERO] * 9
            for m, v in lam.items(): rhs = [add(rhs[k], sc(Q[m][k], Fr(v, 1 << 40))) for k in range(9)]
        assert all(sign(sub(rhs[k], y[k])) >= 0 for k in range(9)), ('FAILED pair', key)
        nexact += 1
    assert len(d['certs']) == len(Q) ** 2
    Cst = max(bounds(add(add(add(q[0], q[1]), add(q[3], q[4])), add(add(q[5], q[7]), q[8])))[1] for q in Q)
    print('[OK] critical certificate: %d vertices, %d pairs (%d by enclosure, %d exact in Q(rho)), %.0fs'
          % (len(Q), len(d['certs']), nint, nexact, time.time() - t0))
    print('     => mm(T) <= %.6f * rho^(n-1) for every triangulation of a convex n-gon' % float(Cst))
