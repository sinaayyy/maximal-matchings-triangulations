"""Sharper upper bounds from the certificate of Theorem 10.3 (Lemma 10.6, Theorem 10.7 of main.tex).  Exact arithmetic.

  python sharp_bounds.py cert_crit_crit635.json.gz        (about 1 minute)

Uses the certificate checked by step B2 (check_crit.py): the 760 vectors q of V, computed exactly in Q(rho), and the
stored weights.  Let q0 = rho^-1 e_UU (the vertex with recipe 'base') and q3 = G(q0, q0) (the triangle).
 (1) lambda0 = the largest weight that a stored certificate puts on q0 (a single-vertex certificate "p" counts as
     weight 1 on p), over all 577600 ordered pairs.  Expected: 242062656025 / 2^40 < 0.2201548.  This is a property
     of the stored weights, not of V alone.
 (2) V_ij = C(q3, G(q_i, q_j)) for all ordered pairs (C = closing form of Lemma 7.2): max V_ij = 7 rho^-5 exactly;
     with i0 = index of q0: V_{i0 i0} < 0.429226, max over pairs with exactly one index i0 < 0.615960, max over
     pairs with no index i0 < 0.595304.
 (3) V'_ij = C(q3, G(q0, G(q_i, q_j))): V'_{i0 i0} = 7 rho^-5 exactly, and V'_ij < 0.593643 for (i, j) != (i0, i0).
 (4) the rational inequalities of the proof: the Case n_a = 2 bound is < 0.598557, and the largest value of the
     bilinear bound at the corners of [0, lambda0]^2 is < 0.5998516 (< 0.599852).
All values are first bounded with rigorous integer enclosures (scale 2^160 for every entry, products of upper
bounds of nonnegative numbers); the pairs where an enclosure does not decide (ties with 7 rho^-5) are decided exactly
in Q(rho).  Informational: J V = V (18 fixed vectors, 371 pairs).
"""
import os, sys, time, pickle
from fractions import Fraction as Fr
from core import TRANS, REFL, C, UU
from qrho import *
from check_crit import load_json, exact_vertices, S

T0 = time.time()
LAM0 = 242062656025
M_, U_, F_ = 0, 1, 2


def ok(msg):
    print('OK  %s   [%.1fs]' % (msg, time.time() - T0), flush=True)


def close_table():
    """Closing form C of Lemma 7.2: C(e_{sigma tau}, e_{tau' sigma'}), x' indexed by the states (s, t) in T',
    x'' by the states (t, s) in T''."""
    tab = {}
    for sg in range(3):
        for ta in range(3):
            for tap in range(3):
                for sgp in range(3):
                    cnt = 0
                    for eps in (0, 1):
                        if sg == M_ and sgp == M_: continue
                        if ta == M_ and tap == M_: continue
                        if eps and M_ in (sg, sgp, ta, tap): continue
                        s_cov = sg == M_ or sgp == M_ or eps == 1
                        t_cov = ta == M_ or tap == M_ or eps == 1
                        if not s_cov and (F_ in (sg, sgp)): continue
                        if not t_cov and (F_ in (ta, tap)): continue
                        if not s_cov and not t_cov: continue
                        cnt += 1
                    if cnt:
                        tab[(3 * sg + ta, 3 * tap + sgp)] = cnt
    return tab


def main(path):
    d = load_json(path)
    t = Fr(d['t'][0], d['t'][1]); Fl = d['F']
    recipes = {int(k): tuple(v) for k, v in d['recipes'].items()}
    r = pickle.load(open('r_exact.pkl', 'rb'))
    s = ZERO
    for a, b in zip(WL, r): s = add(s, mul(a, b))
    assert s == ONE
    ex = exact_vertices(recipes, t, Fl, r)
    Q = [ex[i] for i in Fl]; nQ = len(Q)
    i0 = Fl.index(next(k for k in Fl if recipes[k] == ('base',)))
    q0 = [ZERO] * 9; q0[UU] = RINV
    assert Q[i0] == q0
    for q in Q: assert all(sign(x) >= 0 for x in q)

    # (1) lambda0 over all stored certificates
    certs = d['certs']
    assert len(certs) == nQ * nQ
    lam0 = 0
    for key, cert in certs.items():
        if isinstance(cert, int):
            w = (1 << 40) if cert == i0 else 0
        else:
            assert sum(int(v) for v in cert.values()) <= 1 << 40
            w = int(cert.get(str(i0), 0))
        lam0 = max(lam0, w)
    assert lam0 == LAM0, lam0
    LAM = Fr(lam0, 1 << 40)
    ok('(1) lambda0 = max weight on q0 = rho^-1 e_UU over the stored certificates of all %d ordered pairs = '
       '%d / 2^40 = %.10f' % (len(certs), lam0, float(LAM)))

    # the closing form, and checks of it
    CL = close_table()
    for k in range(9):
        assert CL.get((k, UU), 0) == C[k]                         # C(x, e_UU) = <chi, x>
    for (a, b), c in CL.items():
        assert CL.get((b, a), 0) == c and CL.get((REFL[a], REFL[b]), 0) == c     # symmetric, J-invariant
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'minimum'))
    from mmcore import CLOSE as CLOSE_MIN
    assert dict(CLOSE_MIN) == CL                                  # same table as the scripts of Theorem 9.1

    def G(x, y):
        v = [ZERO] * 9
        for a, b, k in TRANS:
            v[k] = add(v[k], mul(x[a], y[b]))
        return v

    def closing(x, y):
        out = ZERO
        for (a, b), c in CL.items():
            out = add(out, sc(mul(x[a], y[b]), c))
        return out

    q3 = G(q0, q0)
    E = [[ZERO] * 9 for _ in range(9)]
    for k in range(9): E[k][k] = ONE
    c3 = [closing(q3, E[k]) for k in range(9)]                        # C(q3, e_k)
    f1 = [closing(q3, G(q0, E[k])) for k in range(9)]                # C(q3, G(q0, e_k))

    def kernel(c):
        K = [[ZERO] * 9 for _ in range(9)]
        for a, b, k in TRANS:
            K[a][b] = add(K[a][b], c[k])
        return K
    K0, K1 = kernel(c3), kernel(f1)          # V_ij = sum_ab q_i[a] K0[a][b] q_j[b], V'_ij likewise with K1

    def hi_int(x):
        l, h = bounds(x)
        assert l >= 0
        return -((-h.numerator << S) // h.denominator)

    def lo_int(x):
        l, h = bounds(x)
        return max(0, (l.numerator << S) // l.denominator)
    QH = [[hi_int(x) for x in q] for q in Q]

    def upper_matrix(K):
        KH = [[hi_int(K[a][b]) for b in range(9)] for a in range(9)]
        out = []
        for i in range(nQ):
            u = [sum(QH[i][a] * KH[a][b] for a in range(9) if QH[i][a]) for b in range(9)]
            out.append([sum(u[b] * QH[j][b] for b in range(9) if u[b]) for j in range(nQ)])
        return out                                                    # upper bounds at scale 2^(3S)

    def exact_value(K, i, j):
        out = ZERO
        for a in range(9):
            if Q[i][a] == ZERO: continue
            for b in range(9):
                if Q[j][b] == ZERO: continue
                out = add(out, mul(mul(Q[i][a], K[a][b]), Q[j][b]))
        return out

    def below(vh, thr):          # rigorous: true value <= vh / 2^(3S) < thr
        return vh * thr.denominator < thr.numerator << (3 * S)

    seven = sc(mul(mul(mul(RINV, RINV), mul(RINV, RINV)), RINV), 7)    # 7 rho^-5
    sev_lo = Fr(lo_int(seven), 1 << S)

    # (2)
    VH = upper_matrix(K0)
    ties = 0; eq = []
    for i in range(nQ):
        for j in range(nQ):
            if not below(VH[i][j], sev_lo):
                ties += 1
                sg = sign(sub(seven, exact_value(K0, i, j)))
                assert sg >= 0, ('V_ij > 7 rho^-5', i, j)
                if sg == 0: eq.append((i, j))
    assert eq
    T00, T01, T11 = Fr('0.429226'), Fr('0.615960'), Fr('0.595304')
    assert below(VH[i0][i0], T00)
    assert all(below(VH[i][j], T01) for i in range(nQ) for j in range(nQ) if (i == i0) != (j == i0))
    assert all(below(VH[i][j], T11) for i in range(nQ) for j in range(nQ) if i != i0 and j != i0)
    eqs = ', '.join('(%s, %s)' % ('q0' if i == i0 else 'q_%d' % i, 'q0' if j == i0 else 'q_%d' % j) for i, j in eq)
    i3 = [k for k in range(nQ) if Q[k] == q3]
    ok('(2) C(q3, G(q, q\')) <= 7 rho^-5 for all %d ordered pairs, with equality exactly at %s (q3 = q_%s); '
       '%d pairs decided in Q(rho); M00 < 0.429226, M01 < 0.615960, M11 < 0.595304'
       % (nQ * nQ, eqs, i3, ties))
    del VH

    # (3)
    V1H = upper_matrix(K1)
    assert exact_value(K1, i0, i0) == seven
    T1 = Fr('0.593643')
    assert all(below(V1H[i][j], T1) for i in range(nQ) for j in range(nQ) if (i, j) != (i0, i0))
    ok('(3) C(q3, G(q0, G(q0, q0))) = 7 rho^-5 exactly, and C(q3, G(q0, G(q, q\'))) < 0.593643 for every other '
       'ordered pair')
    del V1H

    # (4) the rational inequalities
    bound = Fr('0.5998516')
    sev_hi = Fr('0.615960')
    assert sign(sub(sc(ONE, sev_hi), seven)) > 0                  # 7 rho^-5 < 0.615960
    case1 = max(LAM * sev_hi + (1 - LAM) * T1, T1)                # linear in pi = alpha0 beta0 in [0, lambda0]
    assert case1 < Fr('0.598557')
    def f(a, b): return a * b * T00 + (a * (1 - b) + (1 - a) * b) * T01 + (1 - a) * (1 - b) * T11
    corners = [f(a, b) for a in (0, LAM) for b in (0, LAM)]
    assert max(corners) == f(0, LAM) == f(LAM, 0) == T11 + (T01 - T11) * LAM
    assert case1 < bound and max(corners) < bound < Fr('0.599852')
    ok('(4) Case n_a = 2: bound %.7f < 0.598557; case n_a, n_b >= 3: largest corner value %.7f < 0.5998516 '
       '(exact rationals); hence mm(T) <= 7 rho^(n-5) for n >= 4 and mm(T) <= 0.5998516 rho^n < 0.599852 rho^n '
       'for n >= 6' % (float(case1), float(max(corners))))

    # informational: J-invariance of V
    def key(q): return tuple(lo_int(x) for x in q)
    idx = {}
    for k, q in enumerate(Q): idx.setdefault(key(q), []).append(k)
    fixed = 0
    for k, q in enumerate(Q):
        Jq = [q[REFL[c]] for c in range(9)]
        m = [p for p in idx.get(key(Jq), []) if Q[p] == Jq]
        assert len(m) == 1
        fixed += m[0] == k
    print('    informational: J V = V, %d fixed vectors and %d pairs' % (fixed, (nQ - fixed) // 2))
    print('ALL OK  total runtime %.1fs' % (time.time() - T0))


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'cert_crit_crit635.json.gz')
