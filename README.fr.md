[English](README.md) | **Français**

# Apparier les coins

**Découpez un polygone en triangles, puis formez des paires de coins le long des traits, jusqu'à ce qu'aucune
paire ne puisse plus être ajoutée. De combien de façons ?** Pour les chaînes de triangles, la meilleure forme
gagne un facteur d'environ 1,626 à chaque nouveau coin, et jamais plus.

**[Voir l'explication interactive](https://sinaayyy.github.io/maximal-matchings-triangulations/?lang=fr)**
&nbsp;·&nbsp; [Lire l'article (PDF, en anglais)](paper/main.pdf)

## La question

![Une chaîne de triangles à 10 coins, avec l'un de ses 76 appariements complets](docs/img/pairing.png)

*Les paires se forment le long des traits, chaque coin servant au plus une fois (en orange). L'appariement est
complet quand chaque trait restant touche un coin déjà pris : ici, les deux coins blancs ne sont pas reliés par un
trait. Cette chaîne de 8 triangles a 76 appariements complets, le maximum possible avec 10 coins.*

## La réponse : les meilleures chaînes grandissent comme le zigzag

![Appariements complets selon le nombre de coins : meilleure chaîne, zigzag et éventail](docs/img/growth.png)

*Coller chaque nouveau triangle du même côté donne un éventail ; alterner donne un zigzag. Les meilleures
chaînes grandissent exactement comme le zigzag, d'environ ×1,626 par coin. L'éventail grandit bien plus
lentement.*

| coins | 6 | 8 | 10 | 12 | 14 |
|---|---|---|---|---|---|
| zigzag | 10 | 28 | 73 | 188 | 493 |
| meilleure chaîne | 10 | 29 | 76 | 195 | 507 |
| meilleure forme (quelconque) | 11 | 29 | 76 | 196 | 519 |
| éventail (le moins) | 9 | 22 | 48 | 101 | 208 |

## Ce que nous avons démontré

* **×1,626** : les meilleures chaînes de triangles gagnent un facteur d'environ 1,626 par coin, comme le zigzag.
* **Jamais plus** : une chaîne à n coins a au plus 1,01 × 1,626ⁿ appariements complets.
* **Vérifié** : la preuve se ramène à 36 vecteurs et 324 inégalités, vérifiés par ordinateur en arithmétique
  exacte.

Le compte pour le zigzag lui-même est dû à Došlić et Zubac (2016) ; ce qui est nouveau, c'est qu'aucune chaîne
ne fait mieux. Deux questions restent ouvertes : quand les triangles peuvent se ramifier (chacun en touchant trois
autres), les calculs suggèrent le même rythme de croissance, et que l'éventail a toujours le moins
d'appariements. Rien de cela n'est encore démontré.

<details>
<summary><b>Pour les mathématiciens</b></summary>

Une triangulation d'un n-gone convexe est un graphe planaire extérieur maximal ; mm(T) est son nombre de
couplages maximaux. Pour les triangulations en bande (dual faible un chemin), mm(T) = cᵀ W e pour un mot W en
deux matrices de transfert 9 × 9, L et R = JLJ. Nous montrons mm(T) ≤ 1,01 ρⁿ, où ρ ≈ 1,6259573554 est la plus
grande racine réelle de x⁸ − x⁶ − 2x⁵ − x⁴ − x³ + x² + 1 ; le rayon spectral joint de {L, R} vaut donc ρ. La
preuve utilise L = JA, R = AJ pour se ramener à une seule application, et un ensemble invariant J-symétrique à
36 sommets. Les comptes du zigzag et leur taux de croissance sont dus à Došlić et Zubac, *Ars Math. Contemp.* 11
(2016), Prop. 5.1.

**Fichiers.** `paper/` (LaTeX et PDF), `scripts/verify_certificate.py` (vérification exacte du certificat,
environ une seconde), `scripts/verify_data.py` (recalcule le tableau par force brute ; `--full` va jusqu'à
14 coins), `docs/` (la page interactive).

</details>

Code : MIT (voir `LICENSE`). Article : © Yanis Bardes, 2026.
