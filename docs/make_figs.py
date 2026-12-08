"""Figures for docs/img: growth{,.fr}.png and fan{,.fr}.png. Numbers from scripts/growth/data_table.py and brute force."""
import sys, os, re, subprocess, math
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
REPO = sys.argv[1]
IMG = os.path.join(REPO, 'docs', 'img')
out = subprocess.run([sys.executable, '-B', 'data_table.py'], cwd=os.path.join(REPO, 'scripts', 'growth'),
                     capture_output=True, text=True, check=True).stdout
assert 'ALL OK' in out
rows = [list(map(int, l.split()[:4])) for l in out.splitlines() if re.match(r'^\s*\d+\s+\d+\s+\d+\s+\d+\s', l)]
N = [r[0] for r in rows]; FAN = [r[1] for r in rows]; ZIG = [r[2] for r in rows]; MAX = [r[3] for r in rows]
print(list(zip(N, FAN, ZIG, MAX)))
# rho: largest real root of x^8 - x^6 - 2x^5 - x^4 - x^3 + x^2 + 1 (bisection)
P = lambda x: x**8 - x**6 - 2*x**5 - x**4 - x**3 + x**2 + 1
lo, hi = 1.5, 1.7
for _ in range(100):
    mid = (lo + hi) / 2
    (lo, hi) = (mid, hi) if P(mid) < 0 else (lo, mid)
rho = lo; print('rho', rho)
CEIL = [3 * rho ** (n - 3) for n in N]
assert all(m <= c + 1e-9 for m, c in zip(MAX, CEIL))

B, O, G, TXT, SEC, GRID, AX, EDGE = '#257de0', '#f47230', '#00b894', '#191919', '#5f6368', '#e7e7e7', '#c2c2c2', '#b9b9b9'
plt.rcParams.update({'font.family': 'Segoe UI', 'font.size': 12})
L = {'en': dict(best='best shape', zig='zigzag', fan='fan (fewest)', ceil='proved ceiling\n3 × 1.626$^{n-3}$',
                x='number of corners', y='complete pairings',
                names=['fan', 'zigzag', 'best shape'], fewest='fewest', most='most'),
     'fr': dict(best='meilleure forme', zig='zigzag', fan='éventail (le moins)', ceil='plafond démontré\n3 × 1,626$^{n-3}$',
                x='nombre de coins', y='appariements complets',
                names=['éventail', 'zigzag', 'meilleure forme'], fewest='le moins', most='le plus')}
for lang, t in L.items():
    fig, ax = plt.subplots(figsize=(9.4, 4.2), dpi=110)
    fig.patch.set_facecolor('white'); ax.set_facecolor('white')
    ax.plot(N, CEIL, color=SEC, lw=1.5, ls=(0, (4, 3)))
    for ys, c in ((FAN, G), (ZIG, O), (MAX, B)):
        ax.plot(N, ys, color=c, lw=2.5, marker='o', ms=4.5, mec='white', mew=1)
    xe = N[-1] + 0.25
    ax.text(xe, CEIL[-1], t['ceil'], va='center', color=SEC, fontsize=11)
    ax.text(xe, MAX[-1] + 30, f"{t['best']}  {MAX[-1]}", va='center', color=TXT)
    ax.text(xe, ZIG[-1] - 30, f"{t['zig']}  {ZIG[-1]}", va='center', color=TXT)
    ax.text(xe, FAN[-1], f"{t['fan']}  {FAN[-1]}", va='center', color=TXT)
    ax.set_xlim(2.6, 15.4); ax.set_ylim(0, 1100)
    ax.set_xticks(range(3, 16)); ax.set_yticks(range(0, 1001, 250))
    ax.grid(axis='y', color=GRID, lw=1); ax.set_axisbelow(True)
    for s in ('top', 'right', 'left'): ax.spines[s].set_visible(False)
    ax.spines['bottom'].set_color(AX); ax.tick_params(colors=SEC, length=0)
    ax.set_xlabel(t['x'], color=SEC); ax.set_ylabel(t['y'], color=SEC)
    fig.subplots_adjust(left=0.09, right=0.76, top=0.96, bottom=0.14)
    fig.savefig(os.path.join(IMG, 'growth.png' if lang == 'en' else 'growth.fr.png'))
    plt.close(fig)

# fan figure: the three shapes with 8 corners
def mm_count(n, edges):
    adj = [[] for _ in range(n)]
    for a, b in edges: adj[a].append(b); adj[b].append(a)
    mate = [-1] * n; tot = 0; first = None
    def rec(v):
        nonlocal tot, first
        if v == n:
            if all(mate[a] >= 0 or mate[b] >= 0 for a, b in edges):
                tot += 1; first = first or mate[:]
            return
        if mate[v] >= 0: rec(v + 1); return
        for u in adj[v]:
            if u > v and mate[u] < 0: mate[v] = u; mate[u] = v; rec(v + 1); mate[v] = mate[u] = -1
        if all(mate[u] >= 0 for u in adj[v] if u < v): rec(v + 1)
    rec(0); return tot, first
n = 8
sides = [(i, (i + 1) % n) for i in range(n)]
shapes = [[(0, k) for k in range(2, n - 1)],          # fan, apex 0
          [(1, 7), (2, 7), (2, 6), (3, 6), (3, 5)],       # zigzag
          [(2, 4), (4, 6), (2, 6), (2, 7), (1, 7)]]       # a best shape: inner triangle 2-4-6
counts = []
for d in shapes:
    E = sorted({tuple(sorted(e)) for e in sides + d})
    assert len(d) == n - 3
    counts.append(mm_count(n, E)[0])
print('counts', counts)
assert counts == [FAN[N.index(8)], ZIG[N.index(8)], MAX[N.index(8)]]

def draw(ax, d, col):
    R = 1.0
    P = [(R * math.cos(math.pi / 2 - 2 * math.pi * i / n), R * math.sin(math.pi / 2 - 2 * math.pi * i / n)) for i in range(n)]
    ax.fill([p[0] for p in P], [p[1] for p in P], color=col, alpha=0.08, lw=0)
    for a, b in sides + d:
        ax.plot([P[a][0], P[b][0]], [P[a][1], P[b][1]], color=EDGE if (a, b) in d else '#8d8d8d', lw=1.6, zorder=1)
    for p in P:
        ax.plot(*p, 'o', ms=7, mfc='white', mec=SEC, mew=1.6, zorder=2)
    ax.set_xlim(-1.15, 1.15); ax.set_ylim(-1.15, 1.15); ax.set_aspect('equal'); ax.axis('off')

for lang, t in L.items():
    fig, axs = plt.subplots(1, 3, figsize=(9.4, 3.9), dpi=110)
    fig.patch.set_facecolor('white')
    for ax, d, c, name, col in zip(axs, shapes, counts, t['names'], (G, O, B)):
        draw(ax, d, col)
        ax.text(0, -1.38, f'{c}', ha='center', va='center', fontsize=26, fontweight='bold', color=TXT)
        ax.text(0, -1.68, name, ha='center', va='center', fontsize=13, color=SEC)
        ax.set_ylim(-1.85, 1.15)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.98, bottom=0.02, wspace=0.08)
    fig.savefig(os.path.join(IMG, 'fan.png' if lang == 'en' else 'fan.fr.png'))
    plt.close(fig)
print('done')
