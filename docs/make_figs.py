"""Figures of the page docs/index.html and of the README files: question.svg, three{,.fr}.svg, growth{,.fr}.svg.

  python make_figs.py [output folder]        (default: the folder img next to this file; about 15 seconds)

Pure Python, no package needed.  Every number drawn is computed here, in exact integer arithmetic:
  * by listing all maximal matchings of all triangulations, for 3 <= n <= 9 corners (625 triangulations);
  * by the 9-state gluing rule of the paper (Lemma 2.7) and its closing form (Lemma 2.8), written here from the text
    of the paper, for n <= 15; the two methods are compared for n <= 9.
This file shares no code with the folder scripts.
"""
import itertools, math, os, sys
from fractions import Fraction
from functools import lru_cache

OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), 'img')
NMAX = 15


# ----------------------------------------------------------------------------- counting, by brute force
def maximal_matchings(n, edges):
    """all maximal matchings of a graph on the vertices 0..n-1, each as a sorted list of edges"""
    adj = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(b); adj[b].append(a)
    mate = [-1] * n
    found = []

    def rec(v):
        if v == n:
            if all(mate[a] >= 0 or mate[b] >= 0 for a, b in edges):
                found.append(sorted((a, mate[a]) for a in range(n) if mate[a] > a))
            return
        if mate[v] >= 0:
            rec(v + 1)
            return
        for u in adj[v]:
            if u > v and mate[u] < 0:
                mate[v] = u; mate[u] = v
                rec(v + 1)
                mate[v] = mate[u] = -1
        if all(mate[u] >= 0 for u in adj[v] if u < v):
            rec(v + 1)
    rec(0)
    return found


@lru_cache(None)
def cuts(i, j):
    """all sets of diagonals that cut the polygon i, i+1, ..., j into triangles"""
    if j - i < 2:
        return (frozenset(),)
    out = []
    for k in range(i + 1, j):
        for A in cuts(i, k):
            for B in cuts(k, j):
                d = set(A) | set(B)
                if k - i >= 2: d.add((i, k))
                if j - k >= 2: d.add((k, j))
                out.append(frozenset(d))
    return tuple(out)


def sides(n): return [(i, i + 1) for i in range(n - 1)] + [(0, n - 1)]
def graph(n, diagonals): return sorted(set(sides(n)) | {tuple(sorted(d)) for d in diagonals})
def count(n, diagonals): return len(maximal_matchings(n, graph(n, diagonals)))
def fan(n): return [(0, k) for k in range(2, n - 1)]


def zigzag(n):
    """corners w_1..w_n, two of them joined when their indices differ by 1 or 2; returns the diagonals"""
    order = [i for i in range(1, n + 1) if i % 2 == 1] + [i for i in range(n, 0, -1) if i % 2 == 0]
    pos = {w: k for k, w in enumerate(order)}                                  # place around the polygon
    E = {tuple(sorted((pos[i], pos[j]))) for i in range(1, n + 1) for j in (i + 1, i + 2) if j <= n}
    assert set(sides(n)) <= E and len(E) == 2 * n - 3
    return sorted(E - set(sides(n)))


# ----------------------------------------------------------------------------- counting, by the 9 states of a side
M, U, F = 0, 1, 2                                     # matched; unmatched, all neighbours matched; unmatched, not all
GLUE = {}
for s1, t1, s2, t2 in itertools.product(range(3), repeat=4):          # Lemma 2.7
    if t1 == M and s2 == M:
        continue
    w = M if M in (t1, s2) else (F if F in (t1, s2) else U)
    bar = lambda x: M if x == M else F
    outs = []
    if s1 != M and w != M: outs.append((M, t2))
    if t2 != M and w != M: outs.append((s1, M))
    if w == M: outs.append((s1, t2))
    if w == U: outs.append((bar(s1), bar(t2)))
    GLUE[(3 * s1 + t1, 3 * s2 + t2)] = [3 * a + b for a, b in outs]
CLOSE = {}
for s, t, t2, s2 in itertools.product(range(3), repeat=4):            # Lemma 2.8
    if (s == M and s2 == M) or (t == M and t2 == M):
        continue
    c = 0
    for e in (0, 1):
        if e and M in (s, s2, t, t2): continue
        s_cov = e or M in (s, s2); t_cov = e or M in (t, t2)
        if not s_cov and F in (s, s2): continue
        if not t_cov and F in (t, t2): continue
        if not s_cov and not t_cov: continue
        c += 1
    if c: CLOSE[(3 * s + t, 3 * t2 + s2)] = c
EDGE = tuple(int(i == 3 * U + U) for i in range(9))
CHI = (1, 1, 0, 1, 1, 1, 0, 1, 1)


def glue(x, y):
    out = [0] * 9
    for (i, j), os_ in GLUE.items():
        if x[i] and y[j]:
            for o in os_: out[o] += x[i] * y[j]
    return tuple(out)


def close(x, y): return sum(c * x[i] * y[j] for (i, j), c in CLOSE.items())
def total(x): return sum(c * a for c, a in zip(CHI, x))


def extreme(vectors, sign):
    """the vectors not below (sign = +1) or not above (sign = -1) another one, entry by entry"""
    keep = []
    for v in sorted(set(vectors), key=lambda v: -sign * sum(v)):
        if not any(all(sign * a >= sign * b for a, b in zip(w, v)) for w in keep):
            keep.append(v)
    return keep


def compute():
    data = {}
    brute = {}
    for n in range(3, 10):                                                    # all cuts, all matchings
        vals = [count(n, d) for d in cuts(0, n - 1)]
        brute[n] = (min(vals), max(vals), len(vals), vals.count(min(vals)))
    hi, lo = {2: [EDGE]}, {2: [EDGE]}
    K = 11                                                                    # sizes kept for the gluing
    for n in range(3, K + 1):
        hi[n] = extreme([glue(x, y) for a in range(2, n) for x in hi[a] for y in hi[n + 1 - a]], +1)
        lo[n] = extreme([glue(x, y) for a in range(2, n) for x in lo[a] for y in lo[n + 1 - a]], -1)
    for n in range(3, NMAX + 1):
        if n <= K:
            mx = max(total(x) for x in hi[n]); mn = min(total(x) for x in lo[n])
        else:
            # every cut has a line that splits it into two parts with at most K corners each (Lemma 5.4)
            assert (n - 2) // 2 + 2 <= K and n - math.ceil((n - 3) / 3) <= K
            pairs = [(a, n + 2 - a) for a in range(3, K + 1) if 3 <= n + 2 - a <= K]
            mx = max(close(x, y) for a, b in pairs for x in hi[a] for y in hi[b])
            mn = min(close(x, y) for a, b in pairs for x in lo[a] for y in lo[b])
        data[n] = dict(fan=count(n, fan(n)), zigzag=count(n, zigzag(n)), most=mx, fewest=mn)
        z = EDGE                                                              # the zigzag again, by gluing
        for k in range(n - 2):
            z = glue(EDGE, z) if k % 2 == 0 else glue(z, EDGE)
        assert total(z) == data[n]['zigzag'], n
        assert mn == data[n]['fan'], n                                        # the fan has the fewest
        if n in brute:
            assert (mn, mx) == brute[n][:2], n
            assert brute[n][3] == (1 if n == 3 else 2 if n == 4 else n)       # only the fans have the fewest (n >= 6)
    return data, brute


# ----------------------------------------------------------------------------- drawing
INK, INK2, GRID, AXIS = '#191919', '#5f6368', '#e7e7e7', '#c2c2c2'
SIDE, DIAG, PAIR = '#8d8d8d', '#b9b9b9', '#f47230'
C_FAN, C_MOST = '#00b894', '#257de0'
FONT = "system-ui, -apple-system, 'Segoe UI', Helvetica, Arial, sans-serif"


def corners(n, cx, cy, r):
    return [(cx + r * math.cos(-math.pi / 2 + 2 * math.pi * i / n), cy + r * math.sin(-math.pi / 2 + 2 * math.pi * i / n))
            for i in range(n)]


def polygon(n, diagonals, cx, cy, r, matching=None, tint=None, dot=None):
    P = corners(n, cx, cy, r)
    dot = dot or max(2.6, r * 0.075)
    s = []
    if tint:
        s.append('<polygon points="%s" fill="%s" fill-opacity="0.09"/>' % (' '.join('%.1f,%.1f' % p for p in P), tint))
    for a, b in diagonals:
        s.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="1.3"/>' % (*P[a], *P[b], DIAG))
    for a, b in sides(n):
        s.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="1.6"/>' % (*P[a], *P[b], SIDE))
    used = set()
    for a, b in matching or []:
        used |= {a, b}
        s.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="%.1f" stroke-linecap="round"/>'
                 % (*P[a], *P[b], PAIR, dot * 1.5))
    for i, p in enumerate(P):
        if i in used:
            s.append('<circle cx="%.1f" cy="%.1f" r="%.1f" fill="%s"/>' % (*p, dot, PAIR))
        else:
            s.append('<circle cx="%.1f" cy="%.1f" r="%.1f" fill="#ffffff" stroke="%s" stroke-width="1.4"/>' % (*p, dot, INK2))
    return '\n'.join(s)


def svg(w, h, body, title):
    return ('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" width="%d" height="%d" font-family="%s" role="img">\n'
            '<title>%s</title>\n<rect width="%d" height="%d" fill="#ffffff"/>\n%s\n</svg>\n' % (w, h, w, h, FONT, title, w, h, body))


def text(x, y, s, size=14, fill=INK2, anchor='middle', weight='normal'):
    return '<text x="%.1f" y="%.1f" font-size="%d" fill="%s" text-anchor="%s" font-weight="%s">%s</text>' % (x, y, size, fill, anchor, weight, s)


def fig_question():
    """the same hexagon cut in two ways, with all the complete pairings of each cut"""
    n = 6
    shapes = [fan(n), [(0, 2), (2, 4), (0, 4)]]
    W, cell, left, per_row = 760, 96, 168, 6
    body, y0, counts = [], 8, []
    for d in shapes:
        ms = maximal_matchings(n, graph(n, d))
        counts.append(len(ms))
        rows = -(-len(ms) // per_row)
        hgt = rows * cell
        body.append(polygon(n, d, 70, y0 + hgt / 2 - 14, 46))
        body.append(text(70, y0 + hgt / 2 + 66, str(len(ms)), size=30, fill=INK, weight='700'))
        for k, m in enumerate(ms):
            cx = left + cell / 2 + (k % per_row) * cell
            cy = y0 + cell / 2 + (k // per_row) * cell
            body.append(polygon(n, d, cx, cy, 33, matching=m, dot=4.2))
        y0 += hgt + 18
        body.append('<line x1="0" y1="%.1f" x2="%d" y2="%.1f" stroke="%s" stroke-width="1"/>' % (y0 - 9, W, y0 - 9, GRID))
    body.pop()
    return svg(W, y0 - 14, '\n'.join(body), 'A hexagon cut in two ways: %d and %d complete pairings' % tuple(counts)), counts


def fig_three(lang, data):
    n = 8
    best = [(1, 7), (2, 7), (2, 6), (2, 5), (3, 5)]
    names = {'en': ['fan', 'zigzag', 'a best cut'], 'fr': ['éventail', 'zigzag', 'un meilleur découpage']}[lang]
    shapes = [(fan(n), C_FAN), (zigzag(n), None), (best, C_MOST)]
    counts = [count(n, d) for d, _ in shapes]
    assert counts == [data[n]['fan'], data[n]['zigzag'], data[n]['most']], counts
    assert all(len(d) == n - 3 for d, _ in shapes)
    W, H, body = 720, 304, []
    for k, ((d, tint), c, name) in enumerate(zip(shapes, counts, names)):
        cx = W / 6 + k * W / 3
        body.append(polygon(n, d, cx, 112, 96, tint=tint, dot=5.5))
        body.append(text(cx, 256, str(c), size=36, fill=INK, weight='700'))
        body.append(text(cx, 286, name, size=19))
    return svg(W, H, '\n'.join(body), '8 corners: fan %d, zigzag %d, best %d' % tuple(counts)), counts


def rho_enclosure():
    """the largest real root of x^8 - x^6 - 2x^5 - x^4 - x^3 + x^2 + 1, by bisection in exact arithmetic"""
    P = lambda x: x**8 - x**6 - 2 * x**5 - x**4 - x**3 + x**2 + 1
    a, b = Fraction(8, 5), Fraction(17, 10)
    assert P(a) < 0 < P(b)
    for _ in range(60):
        m = (a + b) / 2
        if P(m) < 0: a = m
        else: b = m
    return a, b


def fig_growth(lang, data, rho):
    t = {'en': dict(x='number of corners', y='complete pairings (log scale)', most='the most: %d', fan='fan: %d',
                    ceil='proved ceiling', title='Fewest and most complete pairings, 3 to 15 corners'),
         'fr': dict(x='nombre de coins', y='appariements complets (échelle log)', most='le plus : %d',
                    fan='éventail : %d', ceil='plafond démontré', title="Le moins et le plus d'appariements complets, 3 à 15 coins")}[lang]
    W, H, L, R, T, B = 640, 400, 76, 130, 20, 58
    ns = list(range(3, NMAX + 1))
    X = lambda n: L + (n - 3) * (W - L - R) / (NMAX - 3)
    y_lo, y_hi = math.log10(2), math.log10(1600)
    Y = lambda v: T + (y_hi - math.log10(v)) * (H - T - B) / (y_hi - y_lo)
    ceil = {n: 3 * rho ** (n - 3) for n in ns}
    assert all(data[n]['most'] <= ceil[n] + 1e-9 for n in ns)
    body = []
    for v in (10, 100, 1000):
        body.append('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="%s" stroke-width="1"/>' % (L, Y(v), W - R, Y(v), GRID))
        body.append(text(L - 10, Y(v) + 5, str(v), size=15, anchor='end'))
    body.append('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="%s" stroke-width="1"/>' % (L, H - B, W - R, H - B, AXIS))
    for n in ns:
        body.append(text(X(n), H - B + 22, str(n), size=15))
    body.append(text((L + W - R) / 2, H - 10, t['x'], size=15))
    body.append('<text transform="translate(18 %.1f) rotate(-90)" font-size="15" fill="%s" text-anchor="middle">%s</text>'
                % ((T + H - B) / 2, INK2, t['y']))
    band = ' '.join('%.1f,%.1f' % (X(n), Y(data[n]['most'])) for n in ns) + ' ' + \
           ' '.join('%.1f,%.1f' % (X(n), Y(data[n]['fan'])) for n in reversed(ns))
    body.append('<polygon points="%s" fill="%s" fill-opacity="0.08"/>' % (band, C_MOST))
    body.append('<polyline points="%s" fill="none" stroke="%s" stroke-width="1.5" stroke-dasharray="5 4"/>'
                % (' '.join('%.1f,%.1f' % (X(n), Y(ceil[n])) for n in ns), INK2))
    for key, col in (('fan', C_FAN), ('most', C_MOST)):
        body.append('<polyline points="%s" fill="none" stroke="%s" stroke-width="2" stroke-linejoin="round"/>'
                    % (' '.join('%.1f,%.1f' % (X(n), Y(data[n][key])) for n in ns), col))
        for n in ns:
            body.append('<circle cx="%.1f" cy="%.1f" r="4" fill="%s" stroke="#ffffff" stroke-width="2"><title>%d: %d</title></circle>'
                        % (X(n), Y(data[n][key]), col, n, data[n][key]))
    xe = X(NMAX) + 12
    body.append(text(xe, Y(data[NMAX]['most']) + 5, t['most'] % data[NMAX]['most'], size=16, fill=INK, anchor='start'))
    body.append(text(xe, Y(data[NMAX]['fan']) + 5, t['fan'] % data[NMAX]['fan'], size=16, fill=INK, anchor='start'))
    num = ('%.3f' % rho).replace('.', ',' if lang == 'fr' else '.')
    label = '%s%s 3 × %s<tspan dy="-7" font-size="11">n − 3</tspan>' % (t['ceil'], ' :' if lang == 'fr' else ':', num)
    x0 = X(7.6)                                                               # key of the dashed line, in the empty corner
    body.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="1.5" stroke-dasharray="5 4"/>'
                % (x0, Y(4.2), x0 + 28, Y(4.2), INK2))
    body.append(text(x0 + 36, Y(4.2) + 5, label, size=15, anchor='start'))
    return svg(W, H, '\n'.join(body), t['title'])


def main():
    data, brute = compute()
    a, b = rho_enclosure()
    rho = float(a)
    os.makedirs(OUT, exist_ok=True)

    def write(name, s):
        with open(os.path.join(OUT, name), 'w', encoding='utf-8', newline='\n') as f:
            f.write(s)
    q, qc = fig_question()
    write('question.svg', q)
    for lang, suffix in (('en', ''), ('fr', '.fr')):
        s3, c3 = fig_three(lang, data)
        write('three%s.svg' % suffix, s3)
        write('growth%s.svg' % suffix, fig_growth(lang, data, rho))
    print('hexagon, fan and inner triangle:', qc)
    print('8 corners, fan / zigzag / best:', c3, '  number of cuts:', brute[8][2])
    print('number of cuts with 3..9 corners:', [brute[n][2] for n in range(3, 10)], ' total', sum(brute[n][2] for n in range(3, 10)))
    print('rho = %.10f   3/rho^3 = %.4f' % (rho, 3 / rho ** 3))
    print(' n   fan  zigzag  most   most/rho^n   ceiling 3 rho^(n-3)')
    for n in range(3, NMAX + 1):
        d = data[n]
        print('%2d  %4d  %4d  %4d     %.4f     %8.1f' % (n, d['fan'], d['zigzag'], d['most'], d['most'] / rho ** n, 3 * rho ** (n - 3)))
    print('OK  fewest = fan for 3 <= n <= %d; most <= 3 rho^(n-3); gluing = brute force for n <= 9' % NMAX)


if __name__ == '__main__':
    main()
