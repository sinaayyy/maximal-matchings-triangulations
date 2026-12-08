"""Exact verification for research_fan/fan_min.tex.  Integer arithmetic only.

  python verify_fan_min.py           sections A-H; section D: exhaustive search for 3 <= n <= 9 (625 triangulations),
                                     the base case of the induction (Proposition 9.1 of main.tex)
  python verify_fan_min.py --full    section D up to n = 16 (3,707,851 triangulations, about 1 minute more): an
                                     optional cross-check, not part of the proof
"""
import sys, time, itertools
from mmcore import *

T0 = time.time()
def ok(msg): print(f"OK  {msg}   [{time.time() - T0:.1f}s]", flush=True)

# A. pocket vectors, gluing and closing agree with brute force
for m in range(0, 8):
    for t in trees(m):
        assert close(vec(t)) == brute_mm(m + 2, edges_of_tree(t))
for m1 in range(0, 6):
    for m2 in range(0, 7 - m1):
        for t1 in trees(m1):
            for t2 in trees(m2):
                n = m1 + m2 + 2
                mp = lambda j: (m1 + 1 + j) if j <= m2 else 0
                Es = set(edges_of_tree(t1))
                for a, b in edges_of_tree(t2):
                    a, b = mp(a), mp(b); Es.add((min(a, b), max(a, b)))
                assert B(vec(t1), vec(t2)) == brute_mm(n, sorted(Es))
ok("A: closing c and bilinear gluing B agree with brute force (all triangulations n <= 9, all splits n <= 8)")

# B. Lemma 1 (adding an edge never decreases mm): sanity check on all graphs with <= 5 vertices
for n in range(2, 6):
    pairs = list(itertools.combinations(range(n), 2))
    for mask in range(1 << len(pairs)):
        Es = [pairs[i] for i in range(len(pairs)) if mask >> i & 1]
        base = brute_mm(n, Es)
        for p in pairs:
            if p not in Es:
                assert brute_mm(n, sorted(Es + [p])) >= base
ok("B: mm(G+e) >= mm(G) for all graphs on <= 5 vertices (Lemma 1 is proved; this is a sanity check)")

# C. formula for the fan
for k in range(0, 16):
    assert path_mm(k) == brute_mm(k, [(i, i + 1) for i in range(k - 1)])
for n in range(3, 81):
    assert fan_value(n) == fan_formula(n)
for n in range(3, 12):
    Es = [(0, i) for i in range(1, n)] + [(i, i + 1) for i in range(1, n - 1)]
    assert brute_mm(n, Es) == fan_formula(n)
print("    fan values n=3..20:", [fan_formula(n) for n in range(3, 21)])
ok("C: p_k recurrence (k <= 15) and f_n = sum p_{i-1} p_{n-1-i} + [n odd] (transfer n <= 80, brute force n <= 11)")

# D. exhaustive: min over all triangulations and number of minimizers
NMAX = 16 if "--full" in sys.argv else 9     # n <= 9 is the base case of the proof; n <= 16 is a cross-check
V = {0: {E: 1}}
for m in range(1, NMAX - 1):
    d = {}
    for a in range(m):
        for x, cx in V[a].items():
            for y, cy in V[m - 1 - a].items():
                g = glue(x, y); d[g] = d.get(g, 0) + cx * cy
    V[m] = d
    n = m + 2
    vals = {}
    for x, c in d.items():
        v = close(x); vals[v] = vals.get(v, 0) + c
    mn = min(vals)
    assert sum(d.values()) == sum(vals.values())
    assert mn == fan_formula(n)
    nfans = {3: 1, 4: 2}.get(n, n)          # number of distinct fans of the labelled n-gon
    assert vals[mn] == nfans, (n, vals[mn])
    print(f"    n={n:2d}: {sum(d.values())} triangulations, min mm = {mn} = f_n, attained by exactly {vals[mn]} (= number of fans)", flush=True)
print(f"    total: {sum(sum(V[m].values()) for m in range(1, NMAX - 1))} triangulations for 3 <= n <= {NMAX}")
ok(f"D: for 3 <= n <= {NMAX} the minimum of mm over all triangulations is f_n and the fans are the only minimizers")

# E. the fan-only version of the pocket lemma is FALSE: explicit counterexample (n = 13)
x_bad = glue(fan_A(1), fan_Ap(2))                       # pocket with 4 triangles: glue(A_1, A'_2)
y_ctx = vec(((None, None), (None, ((None, ((None, None), None)), None))))   # context with 7 triangles
assert (B(x_bad, y_ctx), B(fan_A(4), y_ctx), B(fan_Ap(4), y_ctx)) == (250, 252, 252)
ok("E: S(4) fails: in a context with 7 triangles, glue(A_1,A'_2) gives 250 < 252 = both fan pockets")

# F. double-fan version (Conjecture S2), pointwise, total size <= TOT
TOT = 11 if "--full" in sys.argv else 10
def dfans(m):
    S = {fan_A(m), fan_Ap(m)}
    for m1 in range(m):
        for f1 in (fan_A(m1), fan_Ap(m1)):
            for f2 in (fan_A(m - 1 - m1), fan_Ap(m - 1 - m1)):
                S.add(glue(f1, f2))
    return S
Vs = {m: (list(V[m]) if m in V else sorted(set(vec(t) for t in trees(m)))) for m in range(0, TOT + 1)}
cnt = 0
for m in range(0, TOT + 1):
    Cm = dfans(m)
    for m2 in range(0, TOT - m + 1):
        for y in Vs[m2]:
            bound = min(B(c, y) for c in Cm)
            assert all(B(x, y) >= bound for x in Vs[m]); cnt += len(Vs[m])
ok(f"F: S2(m) holds pointwise (double-fan pockets minimize in every context) for m + m' <= {TOT} ({cnt} pairs)")

# G. failure of the convex (cone) certificate for the double fan glue(A_1, A'_2) against {A_4, A'_4}
from fractions import Fraction as Fr
lo, hi = Fr(0), Fr(1)
for m2 in range(0, 7):
    for y in Vs[m2]:
        d, u, w = B(x_bad, y), B(fan_A(4), y), B(fan_Ap(4), y)
        if u > w: hi = min(hi, Fr(d - w, u - w))
        if u < w: lo = max(lo, Fr(d - w, u - w))
assert lo > hi
ok(f"G: no lambda in [0,1] with glue(A_1,A'_2) >= lambda A_4 + (1-lambda) A'_4 on contexts of size <= 6 (interval [{lo}, {hi}] empty)")

# H. double fans of the whole polygon: close(D) >= f_n, with equality only for fans (n >= 6)
NH = 120
for n in range(3, NH + 1):
    m = n - 2; f = fan_formula(n)
    fanpockets = {fan_A(m), fan_Ap(m)} | {glue(fan_Ap(k), fan_A(m - 1 - k)) for k in range(m)}
    for c in dfans(m):
        v = close(c)
        assert v >= f
        if n >= 6: assert (v == f) == (c in fanpockets)
ok(f"H: every double-fan pocket of size n-2 has mm >= f_n, equality iff it is a fan (n >= 6), for 3 <= n <= {NH}")
print(f"ALL OK  total runtime {time.time() - T0:.1f}s")
