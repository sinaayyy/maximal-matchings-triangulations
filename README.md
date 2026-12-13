**English** | [Français](README.fr.md)

# Pairing up corners

Cut a polygon into triangles. Pair up corners along the lines, each corner at most once, until no pair can be
added. How many ways are there? **It depends on the cut.**

**[The explanation in pictures](https://sinaayyy.github.io/maximal-matchings-triangulations/)**
&nbsp;·&nbsp; [The paper (PDF)](paper/main.pdf): *The fewest and the most maximal matchings in a triangulated
polygon*

![A hexagon cut in two ways, with all complete pairings of each cut: 9 and 11](docs/img/question.svg)

*One hexagon, two cuts. Orange: the pairs. Each small drawing is a **complete pairing**: no line joins two free
(white) corners. The first cut has 9, the second has 11.*

## Three results

1. **The fan has the fewest.** With any number of corners, no cut has fewer complete pairings than the fan, where
   all lines start from one corner. From 6 corners on, every other cut has more.
2. **The most grows by ×1.626 per corner.** A cut with n corners has at most 3 × 1.626<sup>n−3</sup> complete
   pairings, and the zigzag grows at exactly this rate.
3. **The most is known within 4 %.** For large n it lies between 0.5792 × ρ<sup>n</sup> and 0.5999 × ρ<sup>n</sup>,
   where ρ ≈ 1.626.

![Three cuts with 8 corners: the fan (22), the zigzag (28) and a best cut (29)](docs/img/three.svg)

*With 8 corners there are 132 cuts. The fan has 22 complete pairings, the zigzag 28, the best cuts 29.*

![Fewest (fan) and most complete pairings for 3 to 15 corners, with the proved ceiling](docs/img/growth.svg)

*Every cut lies in the blue band, between the fan and the most. The most stays under the proved ceiling (dashed) and
runs along it: same growth rate.*

| corners | 6 | 8 | 10 | 12 | 14 | 15 |
|---|---|---|---|---|---|---|
| fan (fewest) | 9 | 22 | 48 | 101 | 208 | 297 |
| zigzag | 10 | 28 | 73 | 188 | 493 | 812 |
| most | 11 | 29 | 76 | 196 | 519 | 851 |

## How it is proved

* **Fewest.** Compare a cut with the fan at one of its corners. If this corner has 9 lines or more, the cut has more
  pairings (induction on the number of corners). If every corner has at most 8 lines, a list of 4466 vectors, checked
  by computer, shows it. The 625 cuts with at most 9 corners are counted one by one.
* **Most.** Seen from one side, a cut is described by 9 counts, and gluing two cuts combines them by a fixed rule.
  A list of 760 exact vectors is checked to be closed under this rule; this gives the ceiling.
* **Checks.** All computations are exact, and one script reruns them in about 20 minutes.

Known before: the counts of the fan and of the zigzag, and the rate 1.626 of the zigzag (Došlić and Zubac, 2016).
Which cuts have the most is not known in general; a zigzag with two extra triangles at each end has the most for
11 to 17 corners.

## Run the checks

```
cd scripts
python verify_all.py
```

It needs Python ≥ 3.8 with numpy and ends with `ALL OK` (last full run: Python 3.10.15, numpy 1.26.4, under 1 GB of
memory, at most 2 processes). Appendix B of the paper lists every step and the statements it supports.

`paper/`: the paper. `scripts/minimum/` and `scripts/growth/`: the checks for the fewest and for the most, with
their certificates. `scripts/minimum/check_deg8_independent.py`, `scripts/bf_states.py` and `scripts/indep_crit.py`:
checkers written separately. `docs/`: the page; `python docs/make_figs.py` redraws its figures and recomputes every
number on them (no package needed).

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
path) has about 0.55 ρⁿ maximal matchings (Došlić and Zubac), ρ is the exact growth rate of the maximum.

**Corollary 3.** Let mm<sub>max</sub>(n) be the largest value of mm over the triangulations of the n-gon. Then
0.579219 < liminf mm<sub>max</sub>(n)/ρⁿ ≤ limsup mm<sub>max</sub>(n)/ρⁿ < 0.599852. The lower bound comes from a zigzag
with two ears added at each end (the doubly capped zigzag); the upper bound holds for every n ≥ 6.

**Conjecture** (not a theorem). The doubly capped zigzag has the most maximal matchings for every n ≥ 11; this is
checked by exact computation for 11 ≤ n ≤ 17.

The closed form of f<sub>n</sub> and the zigzag counts are due to Došlić and Zubac, *Ars Math. Contemp.* 11 (2016),
Prop. 7.1 and Prop. 5.1. New here: the minimum with its uniqueness, and the growth rate of the maximum over all
triangulations.

</details>

Code: MIT (see `LICENSE`). Paper: © Yanis Bardes, 2026.
