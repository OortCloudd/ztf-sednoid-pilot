# Bruit spatial des cartes d’entrée

Ce diagnostic mesure les corrélations de voisinage avant tout empilement de recherche. Il utilise NumPy et la bibliothèque standard de Python 3.10 ou ultérieur. Les huit tests fonctionnent sur des exemples synthétiques sans téléchargement.

```bash
python -m unittest noise.test_spatial
python noise/spatial.py --cache "$CACHE" --quadrants "$Q1" "$Q2" --output bruit.json
```

Chaque répertoire de quadrant porte un nom de la forme `ztf_f000001_c01_q1` et contient trois fichiers.

- `ready.json` fournit `key` et `frames`. Le programme rejette les marqueurs de cache injecté ou retraité. La vérification des empreintes des fichiers reste à la charge du producteur des cartes.
- `visits.csv` comporte les colonnes `mjd` en jours UTC, `sw` pour le poids racine et `filtercode` valant `zg` ou `zr`.
- `planes.i8` contient une carte de 1 540 lignes et 1 536 colonnes par ligne du CSV dans le même ordre, sans en-tête, en entiers signés sur huit bits. Une unité représente 0,05 unité de bruit. La valeur −128 marque un pixel invalide.

## Échantillonnage

Le diagnostic conserve les poses de poids strictement positif sur les nuits d’entraînement. Il écarte toute nuit dont l’entier ⌊MJD + 4/24⌋ est divisible par quatre. Pour chaque détecteur et filtre séparément, il échantillonne la première pose admissible puis une pose toutes les 17, en ordre du fichier. L’option `--stride` modifie ce pas. Les lectures se font par indices croissants et une seule carte réside en mémoire à la fois.

Pour chaque pose sélectionnée, neuf carrés disjoints de 128 pixels de côté couvrent les quatre coins, le centre et les milieux des bords. Le côté est réglable par `--tile`. Le calcul conserve uniquement les groupes de quatre pixels valides sur une grille 2 × 2 régulière d’origine paire. Les deux résolutions utilisent donc exactement les mêmes pixels. Après retrait de la médiane dans chaque carré, les échantillons d’une pose sont réunis pour mesurer la dispersion.

## Lire le JSON

Les sections `zg`, `zr` et `combined` de `by_filter` décrivent chacune les poses admissibles, échantillonnées et mesurées. Les compteurs de pixels et de blocs sont sommés. Les statistiques de bruit sont les quantiles 10 %, 50 % et 90 % des mesures par pose, à poids égaux. Une pose avec moins de 64 blocs complets ou une dispersion robuste initiale nulle est exclue des quantiles. Chaque mesure indique son propre effectif.

- `sigma_1x` et `sigma_2x` valent 1,4826 fois la médiane des écarts absolus à la médiane. À 1×, chaque pixel est un échantillon. À 2×, chaque bloc fournit la somme de ses quatre pixels divisée par deux, normalisation qui conserverait la variance de pixels indépendants de même bruit.
- `sigma_ratio` est le quotient des dispersions robustes 2× et 1×. `mad_variance_ratio` en est le carré. La quantification discrète peut rendre ces mesures sensibles au pas 0,05.
- `variance_ratio` est le rapport des variances ordinaires. Les corrélations de Pearson `rho_x`, `rho_y` et `rho_diagonal` portent respectivement sur les deux paires horizontales, les deux verticales et les deux diagonales de chaque bloc. À variance égale et moyenne commune sur les quatre positions, le rapport prévu est 1 + ρₓ + ρᵧ + ρ_diagonale, stocké dans `predicted_variance_ratio`. L’égalité est approximative en présence d’inhomogénéités.

Avec un bruit indépendant, le rapport de variance tend vers 1. Avec quatre pixels identiques par bloc, il vaut 4. Ces grandeurs caractérisent le bruit spatial des cartes d’entrée. Il faut encore mesurer la réponse des sources et les fluctuations après décalage des cartes. La calibration par sous-époque d’un empilement dépend aussi des mouvements, des poids, des masques et des interpolations. Le diagnostic ne mesure ni cette calibration, ni la complétude de la recherche, ni la largeur de la PSF.

## Résultats sur les deux champs pilotes

Les rapports [612](612.json) et [613](613.json) concernent respectivement C02 Q1 + Q2 et C06 Q3 + Q4. Le calcul utilise la même géométrie de fenêtres et le même filtre de validité pour comparer chaque image à elle-même.

| Champ | Poses mesurées | σ robuste 1× | σ robuste 2×2 | Rapport des variances empiriques | Rapport prédit par les covariances |
|---|---:|---:|---:|---:|---:|
| 612 | 93 | 1,038 | 1,408 | 1,919 | 1,920 |
| 613 | 110 | 1,038 | 1,371 | 1,912 | 1,912 |

Les colonnes sont des médianes sur les poses mesurées. Le rapport des variances empiriques utilise les moments centrés sur les mêmes blocs complets. Il est distinct du carré du rapport de deux médianes. Le calcul prédit par les covariances est une identité de décomposition du bruit sur les pixels voisins. Il vérifie la cohérence du calcul sans constituer une validation indépendante.

La question scientifique est de savoir si le signal supplémentaire accumulé compense ce bruit. Pour y répondre il faut confronter les deux chemins à couvertures et mouvements identiques, avec la calibration du fond et un contrôle des fausses alertes. Un facteur calculé pour une autre mosaïque, après empilement, ne doit pas être appliqué comme une constante universelle.
