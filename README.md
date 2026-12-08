**English** | [Français](README.fr.md)

# Pairing up corners

**Cut a polygon into triangles, then pair up corners along the lines until no pair fits anymore. How many ways
can you do it?** The fan always has the fewest. The best shapes gain a factor of about 1.626 with each new corner,
and never more.

**[See the interactive explanation](https://sinaayyy.github.io/maximal-matchings-triangulations/)**
&nbsp;·&nbsp; [Read the paper (PDF)](paper/main.pdf)

## The question

![A polygon with 10 corners cut into triangles, with one of its 76 complete pairings](docs/img/pairing.png)

*Pairs are formed along the drawn lines, each corner used at most once (orange). The pairing is complete when
every line left over touches a corner that is already paired: here the two white corners are not joined by a
line. This way of cutting 10 corners has 76 complete pairings, the most possible with 10 corners.*

The number of complete pairings depends on how the polygon is cut. Which cut gives the fewest, and which gives the
most?

## Answer 1: the fan has the fewest

![Three ways to cut 8 corners: the fan (22), the zigzag (28) and a best shape (29)](docs/img/fan.png)

*With 8 corners there are 132 ways to cut the polygon. The fan, where every cut starts from the same corner, has
22 complete pairings. Every other way has more.*

This holds for any number of corners, and from 6 corners on the fan is the only shape with this smallest number.

## Answer 2: the most grows by about ×1.626 per corner

![Complete pairings by number of corners: best shape, zigzag, fan, and the proved ceiling](docs/img/growth.png)

*The best shapes stay below a ceiling that grows by a factor of about 1.626 per corner (dashed line). The zigzag,
which alternates its cuts from one side to the other, grows at this same rate, so the ceiling cannot be lowered
much. The fan grows much more slowly.*

| corners | 6 | 8 | 10 | 12 | 14 | 15 |
|---|---|---|---|---|---|---|
| fan (fewest) | 9 | 22 | 48 | 101 | 208 | 297 |
| zigzag | 10 | 28 | 73 | 188 | 493 | 812 |
| best shape | 11 | 29 | 76 | 196 | 519 | 851 |

## What is new

* **Known before**: the counts for the fan and for the zigzag, and the growth rate 1.626 of the zigzag (Došlić and
  Zubac, 2016).
* **New**: that the fan is always the minimum, and that no shape, of any kind, grows faster than the zigzag.
* **How**: parts of the proofs are done by hand, the other parts are checked by computer in exact arithmetic. One
  script reruns all the checks in about 17 minutes.

The exact best shapes are not known in general: the zigzag is close to the best, but not the best (see the table).

<details>
<summary><b>For mathematicians</b></summary>

A triangulation of a convex n-gon is a maximal outerplanar graph; mm(T) is its number of maximal matchings. Let
p<sub>k</sub> be the Padovan numbers (p<sub>0</sub> = p<sub>1</sub> = p<sub>2</sub> = 1,
p<sub>k</sub> = p<sub>k−2</sub> + p<sub>k−3</sub>).

**Theorem 1 (minimum).** For every triangulation T of a convex n-gon,
mm(T) ≥ f<sub>n</sub> = Σ<sub>i=1..n−1</sub> p<sub>i−1</sub> p<sub>n−1−i</sub> + [n odd], the number of maximal
matchings of the fan. For n ≥ 6, equality holds only for the fans.

**Theorem 2 (maximum).** For every triangulation T of a convex n-gon, mm(T) ≤ 3 ρ<sup>n−3</sup>, where
ρ ≈ 1.6259573554 is the largest real root of x⁸ − x⁶ − 2x⁵ − x⁴ − x³ + x² + 1. Since the zigzag (the square of a
path) has (c₀ + o(1)) ρⁿ maximal matchings with c₀ > 0 (Došlić and Zubac), the largest value of mm over the
triangulations of the n-gon is ρ<sup>n + O(1)</sup>. More precisely, mm(T) < 0.5999 ρⁿ for n ≥ 6, and a zigzag with
both ends capped by a small fork reaches the exact maximum for 11 ≤ n ≤ 17, which gives
0.5792 ρⁿ ≲ max mm ≤ 0.5999 ρⁿ.

**Method.** For the minimum: an exact decomposition of mm(T) − f<sub>n</sub> at a vertex into an interaction term,
nonnegative by a cone argument for 3 × 3 transfer matrices, and local surpluses of the pockets cut off by the
neighbours of the vertex; a vertex of degree at least 9 is handled by induction, triangulations of maximum degree
at most 8 by a finite certificate showing that they have at least a constant times (7/5)ⁿ maximal matchings; the
base case is n ≤ 9. For the maximum: rooted triangulations carry a vector of 9 counts, and gluing two of them along
a triangle is a bilinear map G with nonnegative integer coefficients. A set of 760 vectors in Q(ρ)⁹ has a
down-closed convex hull that is mapped into itself by G after rescaling by ρ, which gives the bound.

The closed form of f<sub>n</sub> and the zigzag counts are due to Došlić and Zubac, *Ars Math. Contemp.* 11 (2016),
Prop. 7.1 and Prop. 5.1. New here: the minimum with its uniqueness, and the growth rate of the maximum over all
triangulations (for strips alone, ρ is the joint spectral radius of two 9 × 9 transfer matrices).

**Files.** `paper/` (LaTeX and PDF). `scripts/verify_all.py` runs every computer check of the paper and ends with
`ALL OK` (Python 3 and numpy; about 17 minutes on a laptop, under 1 GB of memory, at most 2 processes). The checks
for Theorem 1 are in `scripts/minimum/`, those for Theorem 2 in `scripts/growth/` (with the certificate
`cert_crit_crit635.json.gz`, read through gzip), and `scripts/bf_states.py` and `scripts/indep_crit.py` are
independent rechecks, the second one a third exact checker of the 760-vector certificate. Appendix A of the paper
lists every step and the statements it supports. `docs/` is the interactive page.

```
cd scripts
python verify_all.py
```

</details>

Code: MIT (see `LICENSE`). Paper: © Yanis Bardes, 2026.
