"""Core objects for research_fan: pockets, 9-state vectors, gluing, closing, brute force.

A *pocket* is a triangulated convex polygon with a marked boundary edge st (the base), vertices
s = 0, 1, ..., m+1 = t in boundary order (m = number of triangles).  Its vector x in Z^9 counts the
matchings M of the pocket MINUS the base edge st such that every edge not incident to s or t has a
covered endpoint, classified by the states of (s, t):
  M = covered,  U = uncovered and all neighbours (base edge excluded) covered,
  F = uncovered with an uncovered neighbour (so it must be covered later).
Index 3*state(s) + state(t), states M=0, U=1, F=2.  All arithmetic is in Python integers.
"""
import itertools
from functools import lru_cache

M, U, F = 0, 1, 2
def idx(a, b): return 3 * a + b
E = tuple(1 if i == idx(U, U) else 0 for i in range(9))   # pocket with 0 triangles (a single edge)

def _glue_table():
    """pocket with root triangle (s,k,t) from pockets x at (s,k) and y at (k,t)"""
    tab = {}
    for a, b1, b2, c in itertools.product(range(3), repeat=4):
        if b1 == M and b2 == M:
            continue
        kcov = (b1 == M or b2 == M)
        for ch in ('none', 'sk', 'kt'):
            na, nc = a, c
            if ch == 'sk':
                if a == M or kcov: continue
                na = M
            if ch == 'kt':
                if c == M or kcov: continue
                nc = M
            if not (kcov or ch != 'none'):          # k stays uncovered: it becomes internal
                if b1 == F or b2 == F: continue
                if na != M: na = F
                if nc != M: nc = F
            key = (idx(a, b1), idx(b2, c), idx(na, nc))
            tab[key] = tab.get(key, 0) + 1
    return tab
GLUE = _glue_table()

def glue(x, y):
    out = [0] * 9
    for (i, j, o), w in GLUE.items():
        if x[i] and y[j]:
            out[o] += w * x[i] * y[j]
    return tuple(out)

def _close_table():
    """mm of the triangulation P u Q, P a pocket at (s,t), Q a pocket at (t,s), base edge st added"""
    tab = {}
    for a, b, a2, b2 in itertools.product(range(3), repeat=4):
        if (a == M and a2 == M) or (b == M and b2 == M): continue
        sc, tc = (a == M or a2 == M), (b == M or b2 == M)
        for use in (0, 1):
            if use and (sc or tc): continue
            sm, tm = sc or use, tc or use
            if not sm and F in (a, a2): continue
            if not tm and F in (b, b2): continue
            if not sm and not tm: continue
            key = (idx(a, b), idx(b2, a2))
            tab[key] = tab.get(key, 0) + 1
    return tab
CLOSE = _close_table()
def B(x, y): return sum(w * x[i] * y[j] for (i, j), w in CLOSE.items())
def close(x): return B(x, E)          # mm of the polygon whose base edge is a polygon edge

# pockets as binary trees: None = edge, (l, r) = root triangle with sub-pockets l, r
@lru_cache(None)
def trees(m):
    if m == 0: return (None,)
    return tuple((l, r) for i in range(m) for l in trees(i) for r in trees(m - 1 - i))
@lru_cache(None)
def vec(t): return E if t is None else glue(vec(t[0]), vec(t[1]))
def size(t): return 0 if t is None else 1 + size(t[0]) + size(t[1])

def edges_of_tree(t):
    """edge list of the pocket polygon (base edge INCLUDED), vertices 0..m+1"""
    m = size(t); Es = set((i, i + 1) for i in range(m + 1)); Es.add((0, m + 1))
    def rec(t, i, j):
        if t is None: return
        k = i + size(t[0]) + 1
        Es.add((i, k)); Es.add((k, j)); rec(t[0], i, k); rec(t[1], k, j)
    rec(t, 0, m + 1)
    return sorted(Es)

def brute_mm(n, edges):
    adj = [[] for _ in range(n)]
    for a, b in edges: adj[a].append(b); adj[b].append(a)
    mate = [-1] * n; total = 0
    def rec(v):
        nonlocal total
        if v == n:
            if all(mate[a] >= 0 or mate[b] >= 0 for a, b in edges): total += 1
            return
        if mate[v] >= 0: rec(v + 1); return
        for u in adj[v]:
            if u > v and mate[u] < 0:
                mate[v] = u; mate[u] = v; rec(v + 1); mate[v] = mate[u] = -1
        if all(mate[u] >= 0 for u in adj[v] if u < v): rec(v + 1)
    rec(0)
    return total

def fan_A(m):   # fan pocket, apex s (all diagonals from s)
    x = E
    for _ in range(m): x = glue(x, E)
    return x
def fan_Ap(m):  # fan pocket, apex t
    x = E
    for _ in range(m): x = glue(E, x)
    return x
def fan_value(n): return close(fan_A(n - 2))

def path_mm(k):
    p = [1, 1, 1]
    while len(p) <= k: p.append(p[-2] + p[-3])
    return p[k]
def fan_formula(n):
    return sum(path_mm(i - 1) * path_mm(n - 1 - i) for i in range(1, n)) + (1 if n % 2 == 1 else 0)
