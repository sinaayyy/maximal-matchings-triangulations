**English** | [Français](README.fr.md)

# Pairing up corners

**Cut a polygon into triangles, then pair up corners along the lines until no pair fits anymore. How many ways
can you do it?** For chains of triangles, the best shape gains a factor of about 1.626 with each new corner, and
never more.

**[See the interactive explanation](https://sinaayyy.github.io/maximal-matchings-triangulations/)**
&nbsp;·&nbsp; [Read the paper (PDF)](paper/main.pdf)

## The question

![A chain of triangles on 10 corners, with one of its 76 complete pairings](docs/img/pairing.png)

*Pairs are formed along the drawn lines, each corner used at most once (orange). The pairing is complete when
every line left over touches a corner that is already paired: here the two white corners are not joined by a
line. This chain of 8 triangles has 76 complete pairings, the most possible with 10 corners.*

## The answer: the best chains grow like the zigzag

![Complete pairings by number of corners: best chain, zigzag and fan](docs/img/growth.png)

*Gluing every new triangle on the same side gives a fan; alternating gives a zigzag. The best chains grow
exactly like the zigzag, about ×1.626 per corner. The fan grows much more slowly.*

| corners | 6 | 8 | 10 | 12 | 14 |
|---|---|---|---|---|---|
| zigzag | 10 | 28 | 73 | 188 | 493 |
| best chain | 10 | 29 | 76 | 195 | 507 |
| best shape (any) | 11 | 29 | 76 | 196 | 519 |
| fan (fewest) | 9 | 22 | 48 | 101 | 208 |

## What we proved

* **×1.626**: the best chains of triangles grow by a factor of about 1.626 per corner, like the zigzag.
* **Never more**: every chain with n corners has at most 1.01 × 1.626ⁿ complete pairings.
* **Checked**: the proof reduces to 36 vectors and 324 inequalities, checked by computer in exact arithmetic.

The count for the zigzag itself was found by Došlić and Zubac (2016); what is new is that no chain does better.
Two questions remain open: when triangles may branch (each touching three others), computations suggest the same
growth rate, and that the fan always has the fewest pairings. Neither is proved yet.

<details>
<summary><b>For mathematicians</b></summary>

A triangulation of a convex n-gon is a maximal outerplanar graph; mm(T) is its number of maximal matchings.
For strip triangulations (weak dual a path), mm(T) = cᵀ W e for a word W in two 9 × 9 transfer matrices L and
R = JLJ. We prove mm(T) ≤ 1.01 ρⁿ, where ρ ≈ 1.6259573554 is the largest real root of
x⁸ − x⁶ − 2x⁵ − x⁴ − x³ + x² + 1, so the joint spectral radius of {L, R} is ρ. The proof uses L = JA, R = AJ to
reduce to a single map, and a J-symmetric invariant set with 36 vertices. The zigzag counts and their growth
rate are due to Došlić and Zubac, *Ars Math. Contemp.* 11 (2016), Prop. 5.1.

**Files.** `paper/` (LaTeX and PDF), `scripts/verify_certificate.py` (exact check of the certificate, about a
second), `scripts/verify_data.py` (recomputes the table by brute force; `--full` goes up to 14 corners),
`docs/` (the interactive page).

</details>

Code: MIT (see `LICENSE`). Paper: © Yanis Bardes, 2026.
