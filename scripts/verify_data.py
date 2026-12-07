"""Recompute the table of the paper "Maximal matchings in strip triangulations of a convex polygon".

For each n, by brute force (no transfer matrices):
  * z_n = number of maximal matchings of the zigzag (square of a path),
  * the maximum over strip triangulations,
  * the maximum and the minimum over all triangulations of the convex n-gon.
Also checks the recurrence of the zigzag and, with the transfer matrices, the strip maxima up to n = 22.

Usage:  python verify_data.py            (all triangulations up to n = 12, about a minute)
        python verify_data.py --full     (up to n = 14, several minutes)
"""
import sys
from itertools import product

def count_maximal_matchings(n, edges):
    adj = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(b); adj[b].append(a)
    mate = [-1] * n
    total = 0
    def rec(v):
        nonlocal total
        if v == n:
            if all(mate[a] >= 0 or mate[b] >= 0 for a, b in edges):
                total += 1
            return
        if mate[v] >= 0:
            rec(v + 1); return
        for u in adj[v]:
            if u > v and mate[u] < 0:
                mate[v] = u; mate[u] = v; rec(v + 1); mate[v] = mate[u] = -1
        if all(mate[u] >= 0 for u in adj[v] if u < v):   # v stays unmatched
            rec(v + 1)
    rec(0)
    return total

def polygon_edges(n):
    return [(i, (i + 1) % n) for i in range(n)]

def triangulations(i, j):
    """all sets of diagonals triangulating the polygon i, i+1, ..., j (as frozensets of pairs)"""
    if j - i < 2:
        return [frozenset()]
    out = []
    for k in range(i + 1, j):
        for left in triangulations(i, k):
            for right in triangulations(k, j):
                d = set(left) | set(right)
                if k - i > 1: d.add((i, k))
                if j - k > 1: d.add((k, j))
                out.append(frozenset(d))
    return out

def strip_edges(word):
    """strip from a word in {L,R}: start with edge (0,1), L adds vertex a-1, R adds b+1 (mod n)"""
    n = len(word) + 3
    a, b, E = 0, 1, set()
    for ch in word + "L":
        c = (a - 1) % n if ch == "L" else (b + 1) % n
        tri = (c, a, b)
        for x, y in ((tri[0], tri[1]), (tri[1], tri[2]), (tri[0], tri[2])):
            E.add((min(x, y), max(x, y)))
        if ch == "L": a = c
        else: b = c
    return n, sorted(E)

# transfer matrices (for the strip maxima up to n = 22)
L = [[0,0,0,1,0,0,1,0,0],[0,0,0,0,1,0,0,1,0],[0,0,0,0,0,1,0,0,1],[1,0,0,0,1,1,0,1,1],
     [0,1,0,0,0,0,0,0,0],[0,0,1,0,0,0,0,0,0],[0,0,0,1,0,0,0,0,0],[0,0,0,0,0,0,0,0,0],
     [0,0,0,0,1,1,0,0,0]]
REFL = [0,3,6,1,4,7,2,5,8]
R = [[L[REFL[i]][REFL[j]] for j in range(9)] for i in range(9)]
C = [1,1,0,1,1,1,0,1,1]
def mm_word(word):
    x = [0] * 9; x[4] = 1
    for ch in word:
        M = L if ch == "L" else R
        x = [sum(M[i][j] * x[j] for j in range(9)) for i in range(9)]
    return sum(C[i] * x[i] for i in range(9))

if __name__ == "__main__":
    NMAX = 14 if "--full" in sys.argv else 12
    zig = {2: 1}   # two vertices joined by one edge: one maximal matching
    print(" n  zigzag  best-strip  best-all  min-all(fan)")
    for n in range(3, NMAX + 1):
        zword = "".join("LR"[i % 2] for i in range(n - 3))
        zn, ze = strip_edges(zword)
        zig[n] = count_maximal_matchings(zn, ze)
        best_strip = max(count_maximal_matchings(*strip_edges("".join(w))) for w in product("LR", repeat=n - 3))
        P = polygon_edges(n)
        vals = [count_maximal_matchings(n, sorted(set(P) | set(d))) for d in triangulations(0, n - 1)]
        fan = count_maximal_matchings(*strip_edges("L" * (n - 3)))
        assert min(vals) == fan
        print(f"{n:2d} {zig[n]:7d} {best_strip:11d} {max(vals):9d} {min(vals):13d}")
    for n in range(10, NMAX + 1):
        assert zig[n] == zig[n-2] + 2*zig[n-3] + zig[n-4] + zig[n-5] - zig[n-6] - zig[n-8]
    print("zigzag recurrence verified for 10 <= n <=", NMAX)
    for n in range(3, 10):   # transfer matrices agree with brute force on all strips
        for w in product("LR", repeat=n - 2):
            assert mm_word("".join(w)) == count_maximal_matchings(*strip_edges("".join(w[:-1])))
    print("transfer matrices agree with brute force for n <= 9")
    for n in range(15, 23):
        best = max(mm_word("".join(w)) for w in product("LR", repeat=n - 2))
        z = mm_word("".join("LR"[i % 2] for i in range(n - 2)))
        print(f"n = {n}: best strip {best}, zigzag {z}")
