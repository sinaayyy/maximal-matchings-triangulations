"""Core: 9-state vectors of rooted triangulations and the bilinear gluing B.
States (a,b) for root (u,v): a,b in M (matched), U (unmatched, no unmatched internal nbr),
F (unmatched, has an unmatched internal nbr). Order MM MU MF UM UU UF FM FU FF.
A rooted triangulation on n>=2 vertices with root edge uv (root edge NOT counted) has vector v(T).
Base: 2 vertices, v = e_UU.  Gluing T1 on (u,w), T2 on (w,v) along triangle uwv gives v = B(v1,v2).
mm(T) = c . v(T), c = (1,1,0,1,1,1,0,1,1).
"""
ST = [(a, b) for a in 'MUF' for b in 'MUF']
IX = {s: i for i, s in enumerate(ST)}
REFL = [IX[(b, a)] for (a, b) in ST]
C = [1, 1, 0, 1, 1, 1, 0, 1, 1]
UU = 4
# TRANS: list of (i, j, k): out[k] += x[i]*y[j]
TRANS = []
for i, (u, wl) in enumerate(ST):
    for j, (wr, v) in enumerate(ST):
        if wl == 'M' and wr == 'M':
            continue
        wc = 'M' if 'M' in (wl, wr) else ('F' if 'F' in (wl, wr) else 'U')
        if u != 'M' and wc != 'M':
            TRANS.append((i, j, IX[('M', v)]))          # match uw
        if v != 'M' and wc != 'M':
            TRANS.append((i, j, IX[(u, 'M')]))          # match wv
        if wc == 'M':
            TRANS.append((i, j, IX[(u, v)]))            # neither, w already matched
        elif wc == 'U':                                 # neither, w unmatched internal
            TRANS.append((i, j, IX[('M' if u == 'M' else 'F', 'M' if v == 'M' else 'F')]))
        # wc == 'F': w internal unmatched with unmatched internal nbr: forbidden

def B(x, y, zero=0):
    out = [zero] * 9
    for i, j, k in TRANS:
        if x[i] and y[j]:
            out[k] = out[k] + x[i] * y[j]
    return out

def J(x):
    return [x[REFL[i]] for i in range(9)]

BASE = [0, 0, 0, 0, 1, 0, 0, 0, 0]

def mmc(v):
    return sum(C[i] * v[i] for i in range(9))
