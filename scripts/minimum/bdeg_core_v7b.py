"""Core for bounded_degree_v7b: 9-state gluing with degree labels, exact DP of min mm over Delta(T) <= D.

Rooted triangulation (pocket) on n >= 2 vertices, root edge uv; v(T) in Z^9 as in research_growth/core.py
(states MM MU MF UM UU UF FM FU FF, index 3*s_u + s_v).  Labels (a, b) = degrees of u, v in T (root edge counted).
Base: n = 2, v = e_UU, labels (1, 1).  Gluing T1 (root uw, labels (a1, b1)) and T2 (root wv, labels (a2, b2)) along the
triangle uwv: v(T) = B(v(T1), v(T2)), labels (a1 + 1, b2 + 1), and w becomes inner with final degree b1 + a2.
mm(T) = c . v(T) with c = (1,1,0,1,1,1,0,1,1).  Delta(T) <= D  <=>  every gluing has b1 + a2 <= D and the final labels
are <= D.
"""
ST = [(a, b) for a in 'MUF' for b in 'MUF']
IX = {s: i for i, s in enumerate(ST)}
REFL = [IX[(b, a)] for (a, b) in ST]
C = [1, 1, 0, 1, 1, 1, 0, 1, 1]
UU = 4
TRANS = []
for i, (u, wl) in enumerate(ST):
    for j, (wr, v) in enumerate(ST):
        if wl == 'M' and wr == 'M':
            continue
        wc = 'M' if 'M' in (wl, wr) else ('F' if 'F' in (wl, wr) else 'U')
        if u != 'M' and wc != 'M':
            TRANS.append((i, j, IX[('M', v)]))
        if v != 'M' and wc != 'M':
            TRANS.append((i, j, IX[(u, 'M')]))
        if wc == 'M':
            TRANS.append((i, j, IX[(u, v)]))
        elif wc == 'U':
            TRANS.append((i, j, IX[('M' if u == 'M' else 'F', 'M' if v == 'M' else 'F')]))
BASE = (0, 0, 0, 0, 1, 0, 0, 0, 0)


def B(x, y):
    out = [0] * 9
    for i, j, k in TRANS:
        out[k] += x[i] * y[j]
    return tuple(out)


def mmc(v):
    return sum(C[i] * v[i] for i in range(9))


def J(x):
    return tuple(x[REFL[i]] for i in range(9))


def pareto_min(items):
    """items: list of (labels, vec). Keep (L, x) unless some other (L', x') has L' <= L and x' <= x (componentwise).
    Exact integer comparisons."""
    items = sorted(set(items), key=lambda t: (sum(t[1]), t[0]))
    out = []
    for L, x in items:
        dom = False
        for L2, y in out:
            if L2[0] <= L[0] and L2[1] <= L[1] and all(y[k] <= x[k] for k in range(9)):
                dom = True
                break
        if not dom:
            out.append((L, x))
    return out


def dp_min(D, NMAX, keep=False, verbose=False):
    """Exact minimum of mm over triangulations of the n-gon with Delta <= D, 3 <= n <= NMAX.
    F[n] = Pareto-minimal list of (labels, vec) over pockets on n vertices (labels <= D-1 needed for further gluing,
    labels <= D for closing).  Returns dict n -> min mm (and F if keep)."""
    import time
    t0 = time.time()
    F = {2: [((1, 1), BASE)]}
    res = {}
    for n in range(3, NMAX + 1):
        cand = []
        for n1 in range(2, n):
            n2 = n + 1 - n1
            for (a1, b1), x in F[n1]:
                if a1 + 1 > D:
                    continue
                for (a2, b2), y in F[n2]:
                    if b2 + 1 > D or b1 + a2 > D:
                        continue
                    cand.append(((a1 + 1, b2 + 1), B(x, y)))
        F[n] = pareto_min(cand)
        res[n] = min(mmc(x) for L, x in F[n])
        if verbose:
            print(n, len(F[n]), res[n], '%.0fs' % (time.time() - t0), flush=True)
    return (res, F) if keep else res
