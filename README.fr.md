[English](README.md) | **Français**

# Apparier les coins

**Découpez un polygone en triangles, puis formez des paires de coins le long des traits, jusqu'à ce qu'aucune
paire ne puisse plus être ajoutée. De combien de façons ?** L'éventail en a toujours le moins. Les meilleures
formes gagnent un facteur d'environ 1,626 à chaque nouveau coin, et jamais plus.

**[Voir l'explication interactive](https://sinaayyy.github.io/maximal-matchings-triangulations/?lang=fr)**
&nbsp;·&nbsp; [Lire l'article (PDF, en anglais)](paper/main.pdf) : *The fewest and the most maximal matchings in a
triangulated polygon*

## La question

![Un polygone à 10 coins découpé en triangles, avec l'un de ses 76 appariements complets](docs/img/pairing.png)

*Les paires se forment le long des traits, chaque coin servant au plus une fois (en orange). L'appariement est
complet quand chaque trait restant touche un coin déjà pris : ici, les deux coins blancs ne sont pas reliés par un
trait. Ce découpage à 10 coins a 76 appariements complets, le maximum possible avec 10 coins.*

Le nombre d'appariements complets dépend du découpage. Quel découpage en donne le moins, et lequel en donne le
plus ?

## Réponse 1 : l'éventail en a le moins

![Trois découpages à 8 coins : l'éventail (22), le zigzag (28) et une meilleure forme (29)](docs/img/fan.fr.png)

*Avec 8 coins, il y a 132 façons de découper le polygone. L'éventail, où tous les traits partent du même coin, a
22 appariements complets. Tous les autres découpages en ont plus.*

C'est vrai pour tout nombre de coins, et à partir de 6 coins l'éventail est le seul découpage à atteindre ce
minimum.

## Réponse 2 : le maximum grandit d'environ ×1,626 par coin

![Appariements complets selon le nombre de coins : meilleure forme, zigzag, éventail et plafond démontré](docs/img/growth.fr.png)

*Les meilleures formes restent sous un plafond qui grandit d'un facteur d'environ 1,626 par coin (en pointillés).
Le zigzag, qui alterne ses traits d'un côté à l'autre, grandit à ce même rythme : on ne peut donc pas beaucoup
abaisser le plafond. L'éventail grandit bien plus lentement.*

| coins | 6 | 8 | 10 | 12 | 14 | 15 |
|---|---|---|---|---|---|---|
| éventail (le moins) | 9 | 22 | 48 | 101 | 208 | 297 |
| zigzag | 10 | 28 | 73 | 188 | 493 | 812 |
| meilleure forme | 11 | 29 | 76 | 196 | 519 | 851 |

## Ce qui est nouveau

* **Déjà connu** : les comptes pour l'éventail et pour le zigzag, et le rythme 1,626 du zigzag (Došlić et Zubac,
  2016).
* **Nouveau** : l'éventail est toujours le minimum, et aucun découpage, quel qu'il soit, ne grandit plus vite que
  le zigzag.
* **Comment** : une partie des preuves est faite à la main, l'autre est vérifiée par ordinateur en arithmétique
  exacte. Un seul script relance toutes les vérifications, en 20 minutes environ (il demande Python 3 avec numpy).

Les meilleures formes exactes ne sont pas connues en général : le zigzag est proche du meilleur, sans l'être
(voir le tableau). Un zigzag avec deux triangles ajoutés à chaque bout est la meilleure forme pour tout nombre de
coins de 11 à 17 (vérifié par un calcul exact) ; qu'il le reste au-delà est une conjecture, pas un théorème.

<details>
<summary><b>Pour les mathématiciens</b></summary>

Une triangulation d'un n-gone convexe est un graphe planaire extérieur maximal ; mm(T) est son nombre de couplages
maximaux. Soient p<sub>k</sub> les nombres de Padovan (p<sub>0</sub> = p<sub>1</sub> = p<sub>2</sub> = 1,
p<sub>k</sub> = p<sub>k−2</sub> + p<sub>k−3</sub>).

**Théorème 1 (minimum).** Pour toute triangulation T d'un n-gone convexe,
mm(T) ≥ f<sub>n</sub> = Σ<sub>i=1..n−1</sub> p<sub>i−1</sub> p<sub>n−1−i</sub> + [n impair], le nombre de
couplages maximaux de l'éventail. Pour n ≥ 6, il y a égalité seulement pour les éventails.

**Théorème 2 (maximum).** Pour toute triangulation T d'un n-gone convexe, mm(T) ≤ 3 ρ<sup>n−3</sup>, où
ρ ≈ 1,6259573554 est la plus grande racine réelle de x⁸ − x⁶ − 2x⁵ − x⁴ − x³ + x² + 1. Comme le zigzag (le carré
d'un chemin) a environ 0,55 ρⁿ couplages maximaux (Došlić et Zubac), ρ est le taux de croissance exact du maximum.

**Corollaire.** Soit mm<sub>max</sub>(n) la plus grande valeur de mm sur les triangulations du n-gone. Alors
0,579219 < liminf mm<sub>max</sub>(n)/ρⁿ ≤ limsup mm<sub>max</sub>(n)/ρⁿ < 0,599852. La borne inférieure vient d'un
zigzag auquel on ajoute deux oreilles à chaque bout (le zigzag doublement coiffé) ; la borne supérieure vaut pour tout
n ≥ 6.

**Conjecture** (pas un théorème). Le zigzag doublement coiffé a le plus de couplages maximaux pour tout n ≥ 11 ; c'est
vérifié par un calcul exact pour 11 ≤ n ≤ 17.

**Méthode.** Pour le minimum : on fixe un sommet v et on compare T à l'éventail de sommet v. La différence
mm(T) − f<sub>n</sub> se coupe en un terme d'interaction entre les parties du polygone séparées par les voisins de v
(les poches), positif, démontré à la main avec des matrices 3 × 3 qui suivent l'état d'un sommet, et un surplus par
poche. Un sommet de degré au moins 9 se traite par récurrence ; les triangulations dont tous les sommets sont de
degré au plus 8, par un certificat fini qui montre qu'elles ont au moins une constante fois (7/5)ⁿ couplages
maximaux ; le cas de base est n ≤ 9. Pour le maximum : une triangulation avec un côté marqué porte 9 comptes, et
recoller deux triangulations sur un triangle est une règle fixe G. Un ensemble de 760 vecteurs de Q(ρ)⁹ est tel que,
après division par ρ par sommet, G ne fait jamais sortir des vecteurs situés sous une moyenne pondérée de ces 760
vecteurs ; cela donne la borne.

La forme close de f<sub>n</sub> et les comptes du zigzag sont dus à Došlić et Zubac, *Ars Math. Contemp.* 11 (2016),
Prop. 7.1 et Prop. 5.1. Nouveau ici : le minimum avec son unicité, et le taux de croissance du maximum sur toutes
les triangulations.

**Fichiers.** `paper/` (LaTeX et PDF). `scripts/verify_all.py` lance toutes les vérifications par ordinateur de
l'article et se termine par `ALL OK`. Il demande Python ≥ 3.8 **et numpy**, souvent absent d'un Python système :
utiliser un environnement qui l'a (la dernière exécution complète a utilisé Python 3.10.15 et numpy 1.26.4 dans un
environnement conda, environ 20 minutes, moins de 1 Go de mémoire, au plus 2 processus). Les vérifications du
théorème 1 sont dans `scripts/minimum/` (avec le certificat `cert_v7b_D8_N8_7_5.pkl`), celles du théorème 2 dans
`scripts/growth/` (avec le certificat `cert_crit_crit635.json.gz`, lu via gzip). Vérificateurs écrits séparément :
`scripts/minimum/check_deg8_independent.py` (second vérificateur du certificat de degré ≤ 8, Python pur, non lancé
par `verify_all.py`), `scripts/bf_states.py` (la règle de recollement à 9 comptes) et `scripts/indep_crit.py`
(troisième vérificateur du certificat à 760 vecteurs). L'annexe B de l'article liste chaque étape et les énoncés
qu'elle couvre. `docs/` contient la page interactive.

```
cd scripts
python verify_all.py
```

</details>

Code : MIT (voir `LICENSE`). Article : © Yanis Bardes, 2026.
