# How many ways can you pair up the corners of a triangulated polygon?

Paper and verification scripts for

> **Maximal matchings in strip triangulations of a convex polygon**
> Yanis Bardes, 2026. [PDF](paper/main.pdf)

**Interactive visual explanation (no math background needed):**
https://sinaayyy.github.io/maximal-matchings-triangulations/

## The idea in plain words

Cut a convex polygon into triangles by drawing diagonals that do not cross. Then pair up some corners, using
only drawn segments, so that no corner is used twice. Such a pairing is **maximal** if no pair can be added:
every segment that is left has at least one end already used.

![A strip of triangles on 10 corners, with one of its 76 maximal pairings](docs/img/pairing.png)

*A polygon with 10 corners cut into a strip of triangles. The orange segments form one maximal pairing; the two
white corners are unpaired and not joined by a segment. This strip has 76 maximal pairings, the most possible
for a strip with 10 corners.*

> **Which way of cutting the polygon gives the most maximal pairings, and how fast does that number grow?**

## The answer for strips

We look at **strips**: chains of triangles in which every triangle touches at most two others. Always adding
the next triangle on the same side gives a **fan**; alternating gives a **zigzag**.

1. **The best strips grow like the zigzag.** At each new corner, the number of maximal pairings is multiplied
   by about **1.626**, and never more: for every strip with n corners there are at most 1.01 × 1.626ⁿ maximal
   pairings.
2. **But the zigzag is not the champion.** From 8 corners on it is usually beaten by a zigzag with slightly
   changed ends, by a few percent.
3. **The fan is the worst**, and grows much more slowly.

![Maximal pairings by number of corners: best strip, zigzag and fan](docs/img/growth.png)

| corners | 6 | 8 | 10 | 12 | 14 |
|---|---|---|---|---|---|
| zigzag | 10 | 28 | 73 | 188 | 493 |
| best strip | 10 | 29 | 76 | 195 | 507 |
| best cutting (any) | 11 | 29 | 76 | 196 | 519 |
| fan (fewest) | 9 | 22 | 48 | 101 | 208 |

## What is new

* **The growth rate over all strips**, with a proof. Došlić and Zubac (2016) had counted the maximal pairings
  of the zigzag; we prove that no strip grows faster, and that the bound holds for every number of corners.
* **A small certificate checked by computer.** The proof reduces to 36 vectors and 324 inequalities, checked in
  exact arithmetic in about a second.
* **Observations for future work.** When the triangles may branch (each touching three others), the best cutting
  does better than any strip from 6 corners on. Computations suggest that the growth rate is still about 1.626
  and that the fan always has the fewest pairings, but this is not proved.

It is a modest, precise result: a sharp answer for strips and two open questions for general triangulations.

## For mathematicians

A triangulation of a convex n-gon is a maximal outerplanar graph; mm(T) is its number of maximal matchings.
For strip triangulations (weak dual a path), mm(T) = cᵀ W e for a word W in two 9 × 9 transfer matrices L and
R = JLJ. We prove mm(T) ≤ 1.01 ρⁿ, where ρ ≈ 1.6259573554 is the largest real root of
x⁸ − x⁶ − 2x⁵ − x⁴ − x³ + x² + 1, so the joint spectral radius of {L, R} is ρ. The proof uses L = JA, R = AJ to
reduce to a single map, and a J-symmetric invariant set with 36 vertices. The zigzag counts and their growth
rate are due to Došlić and Zubac, *Ars Math. Contemp.* 11 (2016), Prop. 5.1.

## Contents

| Path | What it is |
|---|---|
| `paper/main.tex`, `paper/main.pdf` | the paper |
| `scripts/verify_certificate.py` | exact check of the certificate (Python fractions, about a second) |
| `scripts/verify_data.py` | recomputes the table by brute force (`--full` goes up to 14 corners) |
| `docs/` | the interactive explanation (GitHub Pages) and the figures of this page |

## License

Code (`scripts/`, `docs/`): MIT, see `LICENSE`. Paper: © Yanis Bardes.
