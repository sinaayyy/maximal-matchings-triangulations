[English](README.md) | **Français**

# Apparier les coins

Découpez un polygone en triangles. Formez des paires de coins le long des traits, chaque coin servant au plus une
fois, jusqu'à ne plus pouvoir en ajouter. De combien de façons ? **Cela dépend du découpage.**

**[L'explication en images](https://sinaayyy.github.io/maximal-matchings-triangulations/?lang=fr)**
&nbsp;·&nbsp; [L'article (PDF, en anglais)](paper/main.pdf) : *The fewest and the most maximal matchings in a
triangulated polygon*

![Un hexagone découpé de deux façons, avec tous les appariements complets de chaque découpage : 9 et 11](docs/img/question.svg)

*Un hexagone, deux découpages. En orange : les paires. Chaque petit dessin est un **appariement complet** : aucun
trait ne relie deux coins libres (blancs). Le premier découpage en a 9, le second 11.*

## Trois résultats

1. **L'éventail en a le moins.** Quel que soit le nombre de coins, aucun découpage n'a moins d'appariements complets
   que l'éventail, où tous les traits partent du même coin. À partir de 6 coins, tous les autres en ont plus.
2. **Le maximum grandit de ×1,626 par coin.** Un découpage à n coins a au plus 3 × 1,626<sup>n−3</sup> appariements
   complets, et le zigzag grandit exactement à ce rythme.
3. **Le maximum est connu à 4 % près.** Pour n grand, il est compris entre 0,5792 × ρ<sup>n</sup> et
   0,5999 × ρ<sup>n</sup>, où ρ ≈ 1,626.

![Trois découpages à 8 coins : l'éventail (22), le zigzag (28) et un meilleur découpage (29)](docs/img/three.fr.svg)

*Avec 8 coins, il y a 132 découpages. L'éventail a 22 appariements complets, le zigzag 28, les meilleurs
découpages 29.*

![Le moins (éventail) et le plus d'appariements complets pour 3 à 15 coins, avec le plafond démontré](docs/img/growth.fr.svg)

*Tout découpage est dans la bande bleue, entre l'éventail et le maximum. Le maximum reste sous le plafond démontré
(pointillés) et le longe : même rythme de croissance.*

| coins | 6 | 8 | 10 | 12 | 14 | 15 |
|---|---|---|---|---|---|---|
| éventail (le moins) | 9 | 22 | 48 | 101 | 208 | 297 |
| zigzag | 10 | 28 | 73 | 188 | 493 | 812 |
| le plus | 11 | 29 | 76 | 196 | 519 | 851 |

## Comment c'est démontré

* **Le moins.** On compare un découpage à l'éventail en l'un de ses coins. Si ce coin a 9 traits ou plus, le
  découpage a plus d'appariements (récurrence sur le nombre de coins). Si tous les coins ont au plus 8 traits, une
  liste de 4466 vecteurs, vérifiée par ordinateur, le montre. Les 625 découpages à 9 coins au plus sont comptés un
  par un.
* **Le plus.** Vu depuis un côté, un découpage est décrit par 9 comptes, et coller deux découpages les combine par
  une règle fixe. On vérifie qu'une liste de 760 vecteurs exacts est stable par cette règle ; cela donne le plafond.
* **Vérifications.** Tous les calculs sont exacts, et un script les relance en 20 minutes environ.

Déjà connu : les comptes de l'éventail et du zigzag, et le rythme 1,626 du zigzag (Došlić et Zubac, 2016). On ne
sait pas en général quels découpages en ont le plus ; un zigzag avec deux triangles de plus à chaque bout en a le
plus de 11 à 17 coins.

## Relancer les vérifications

```
cd scripts
python verify_all.py
```

Il faut Python ≥ 3.8 avec numpy ; le script se termine par `ALL OK` (dernière exécution complète : Python 3.10.15,
numpy 1.26.4, moins de 1 Go de mémoire, 2 processus au plus). L'annexe B de l'article liste chaque étape et les
énoncés qu'elle appuie.

`paper/` : l'article. `scripts/minimum/` et `scripts/growth/` : les vérifications pour le minimum et pour le
maximum, avec leurs certificats. `scripts/minimum/check_deg8_independent.py`, `scripts/bf_states.py` et
`scripts/indep_crit.py` : vérificateurs écrits séparément. `docs/` : la page ; `python docs/make_figs.py` redessine
ses figures et recalcule chaque nombre qui y figure (aucun paquet nécessaire).

<details>
<summary><b>Pour les mathématiciens</b></summary>

Une triangulation d'un n-gone convexe est un graphe planaire extérieur maximal ; mm(T) est son nombre de couplages
maximaux. Soit p<sub>k</sub> les nombres de Padovan (p<sub>0</sub> = p<sub>1</sub> = p<sub>2</sub> = 1,
p<sub>k</sub> = p<sub>k−2</sub> + p<sub>k−3</sub>).

**Théorème 1 (minimum).** Pour toute triangulation T d'un n-gone convexe,
mm(T) ≥ f<sub>n</sub> = Σ<sub>i=1..n−1</sub> p<sub>i−1</sub> p<sub>n−1−i</sub> + [n impair], le nombre de couplages
maximaux de l'éventail. Pour n ≥ 6, l'égalité n'a lieu que pour les éventails.

**Théorème 2 (maximum).** Pour toute triangulation T d'un n-gone convexe, mm(T) ≤ 3 ρ<sup>n−3</sup>, où
ρ ≈ 1,6259573554 est la plus grande racine réelle de x⁸ − x⁶ − 2x⁵ − x⁴ − x³ + x² + 1. Comme le zigzag (le carré
d'un chemin) a environ 0,55 ρⁿ couplages maximaux (Došlić et Zubac), ρ est le taux de croissance exact du maximum.

**Corollaire 3.** Soit mm<sub>max</sub>(n) la plus grande valeur de mm sur les triangulations du n-gone. Alors
0,579219 < liminf mm<sub>max</sub>(n)/ρⁿ ≤ limsup mm<sub>max</sub>(n)/ρⁿ < 0,599852. La borne inférieure vient d'un
zigzag auquel on ajoute deux oreilles à chaque bout (le zigzag doublement coiffé) ; la borne supérieure vaut pour
tout n ≥ 6.

**Conjecture** (pas un théorème). Le zigzag doublement coiffé a le plus de couplages maximaux pour tout n ≥ 11 ;
c'est vérifié par un calcul exact pour 11 ≤ n ≤ 17.

La formule close de f<sub>n</sub> et les comptes du zigzag sont dus à Došlić et Zubac, *Ars Math. Contemp.* 11
(2016), Prop. 7.1 et Prop. 5.1. Nouveau ici : le minimum avec son unicité, et le taux de croissance du maximum sur
toutes les triangulations.

</details>

Code : MIT (voir `LICENSE`). Article : © Yanis Bardes, 2026.
