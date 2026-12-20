# Correction multisaison sur CPU

Ce module autonome traite des cartes d’images de différence déjà alignées et exprimées en unités de bruit. Seule dépendance externe, NumPy 1.26 ou ultérieur. Les essais suivants fonctionnent avec Python 3.10 ou ultérieur depuis la racine du dépôt.

```sh
python -m unittest cleaning.test_seasonal
```

## Exemple synthétique

```python
import numpy as np
from cleaning import clean_training_maps

mjd = (60000 + 365 * np.arange(5)[:, None] + np.arange(12)).ravel()
maps = np.random.default_rng(3).normal(size=(mjd.size, 16, 16)).astype("f4")
output = np.empty_like(maps)
reserved = np.floor(mjd + 4 / 24).astype(int) % 4 == 0
sensitivity, report = clean_training_maps(
    maps, mjd, ["r"] * mjd.size, np.ones(mjd.size), reserved, output
)
print(report)
```

Les tableaux d’entrée et de sortie sont distincts, de forme (pose, ligne, colonne), en float32 ou float64. Les échantillons absents valent NaN. Fournir les dates MJD en UTC, le nom du filtre, l’inverse de l’incertitude du flux et un masque booléen de nuits réservées. La frontière de nuit est fixée à 20 h UTC pour Palomar. Les poses réservées et celles de sensibilité nulle ressortent avec des cartes NaN et une sensibilité nulle. Conserver les originaux pour une mesure indépendante après sélection.

## Hypothèses et limites

Les poses proches sont regroupées sur 90 minutes par filtre et par nuit. Une interruption de 45 jours sépare les saisons. Le modèle de référence de chaque pixel utilise les autres saisons du même filtre, avec au moins trois saisons, une couverture de 700 jours et 30 groupes externes valides. Les pixels de variance anormalement élevée sont atténués. Les résidus persistants sont masqués sur les seules données de recherche. Les poids sont plafonnés par groupe puis, à partir de cinq saisons, à un quart du total par saison.

Le calcul conserve une sensibilité scalaire par pose. Une source sur un pixel bruyant peut donc perdre du signal. Les tests synthétiques vérifient les corrections et l’isolement de la réserve. Ils ne mesurent pas la complétude d’une recherche en aveugle.

Pour les grands cubes, utiliser des tableaux `numpy.memmap` dans deux fichiers distincts. Le paramètre `memory_mib` dimensionne les tampons des tuiles. Le processus demande aussi la mémoire des bibliothèques, des tables et des pages de fichiers. Écarter toute sortie interrompue.
