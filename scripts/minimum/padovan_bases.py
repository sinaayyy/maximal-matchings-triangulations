"""Padovan inequalities of Lemma 2.5 of the paper (main.tex).

The base values of parts (c), (d), (g) are listed in the proof in the paper and are re-checked here; the 30 base
values of part (f) (on {1,3,5,6,7} x {0,1,3,5,6,7}) are covered by the direct check of (f) below, whose range
contains them (they are also checked in verify_p3_v7a.py, section A).  Every part is moreover checked directly on
a large range (a cross-check only; the proofs are in the paper).

  python padovan_bases.py      (< 1 s)
"""
from fractions import Fraction as Fr
P = [1, 1, 1]
while len(P) < 500: P.append(P[-2] + P[-3])
def p(k): return P[k] if k >= 0 else 0
assert P[:16] == [1, 1, 1, 2, 2, 3, 4, 5, 7, 9, 12, 16, 21, 28, 37, 49]
assert all(p(k + 3) == p(k + 1) + p(k) for k in range(-1, 400))
# (a)
assert all(p(k) <= p(k + 1) <= 2 * p(k) for k in range(0, 400))
assert all(p(k + 1) - p(k) == p(k - 4) for k in range(4, 400))
# (b)
assert all(p(i) * p(j) >= p(i + j - 2) for i in range(1, 150) for j in range(1, 150))
# (c) base points [0,2]^2 and [3,5]^2, rows a in {0,1}; then directly
assert all(p(a + b + 2) <= 4 * p(a) * p(b) for a in range(3) for b in range(3))
assert all(p(a + b + 2) <= 3 * p(a) * p(b) for a in range(3, 6) for b in range(3, 6))
assert all(p(a + b + 2) <= 4 * p(a) * p(b) for a in range(150) for b in range(150))
assert all(p(a + b + 2) <= 3 * p(a) * p(b) for a in range(150) for b in range(150) if a != 2 and b != 2)
# (d) base points l in {0,1,3,4,5}, then directly
assert all(3 * p(l) >= 2 * p(l + 1) for l in (0, 1, 3, 4, 5))
assert all(3 * p(l) >= 2 * p(l + 1) for l in range(400) if l != 2)
assert all(2 * p(l - 1) >= p(l + 1) for l in range(1, 400))
# (f) the 30 base values used in the proof
assert all(3 * p(x) * p(y) - 2 * p(x + y) >= 0 for x in (1, 3, 5, 6, 7) for y in (0, 1, 3, 5, 6, 7))
# (e), (f) directly (their base points are checked in verify_fan_v6.py / verify_p3_v7a.py)
assert all(p(x) * p(y) >= 2 * p(x + y - 4) for x in range(1, 150) for y in range(1, 150) if 2 not in (x, y))
assert all(3 * p(x) * p(y) >= 2 * p(x + y) for x in range(1, 150) for y in range(0, 150)
           if x not in (2, 4) and y not in (2, 4))
# (g) base points l = 12, 13, 14, then directly
assert (p(11), p(12), p(13)) == (16, 21, 28) and (p(7), p(8), p(9)) == (5, 7, 9)
assert all(p(l - 1) >= 3 * p(l - 5) and p(l - 3) <= 2 * p(l - 5) for l in range(12, 400))
print('OK  Padovan inequalities (a)-(g): base points, and direct check on large ranges')
print('ALL OK')
