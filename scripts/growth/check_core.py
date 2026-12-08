"""Check B against brute force on all triangulations n<=9 (all rootings)."""
from core import *
import sys
sys.setrecursionlimit(10000)

def count_mm(n, edges):
    adj = [[] for _ in range(n)]
    for a, b in edges: adj[a].append(b); adj[b].append(a)
    mate = [-1]*n; tot = 0
    def rec(v):
        nonlocal tot
        if v == n:
            if all(mate[a] >= 0 or mate[b] >= 0 for a, b in edges): tot += 1
            return
        if mate[v] >= 0: rec(v+1); return
        for u in adj[v]:
            if u > v and mate[u] < 0:
                mate[v] = u; mate[u] = v; rec(v+1); mate[v] = mate[u] = -1
        if all(mate[u] >= 0 for u in adj[v] if u < v): rec(v+1)
    rec(0); return tot

def rooted(i, j):
    """yield (vector, edges) for polygon i..j rooted at (i,j); edges exclude root"""
    if j - i == 1:
        yield BASE[:], []
        return
    for k in range(i+1, j):
        for v1, e1 in rooted(i, k):
            for v2, e2 in rooted(k, j):
                yield B(v1, v2), e1 + e2 + [(i, k), (k, j)]

for n in range(3, 10):
    cnt = 0
    for v, e in rooted(0, n-1):
        assert mmc(v) == count_mm(n, e + [(0, n-1)]), (n, e)
        cnt += 1
    print(n, cnt, 'ok')
# strip consistency: B(BASE,x) = L x
L = [[0,0,0,1,0,0,1,0,0],[0,0,0,0,1,0,0,1,0],[0,0,0,0,0,1,0,0,1],[1,0,0,0,1,1,0,1,1],
     [0,1,0,0,0,0,0,0,0],[0,0,1,0,0,0,0,0,0],[0,0,0,1,0,0,0,0,0],[0,0,0,0,0,0,0,0,0],
     [0,0,0,0,1,1,0,0,0]]
import random
for _ in range(100):
    x = [random.randint(0, 9) for _ in range(9)]
    assert B(BASE, x) == [sum(L[i][j]*x[j] for j in range(9)) for i in range(9)]
    assert B(x, BASE) == J(B(BASE, J(x)))
    y = [random.randint(0, 9) for _ in range(9)]
    assert J(B(x, y)) == B(J(y), J(x))
print('B(e,x)=Lx, B(x,e)=JLJx = Rx, J-symmetry OK')
