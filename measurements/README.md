# Test sur cartes réelles du plan galactique

Les sources sont artificielles et les fonds proviennent de ZTF. Les tableaux donnent la médiane du changement de score au passage de la source, à trajectoire connue, après retrait du fond non injecté au même endroit. La dernière colonne compte les objets dont cette différence atteint huit, toutes distances confondues. Les CSV contiennent les effectifs et les quantiles. Les valeurs ne sont ni une complétude à l’aveugle ni des probabilités de découverte.

Les objets sont répartis à parts égales sur douze cellules avec 20 objets par cellule. Les positions de départ et les dates d’observation sont tirées dans les quadrants. Les empreintes d’injection ne se superposent pas sur les poses actives. Une injection est ici un profil de réponse adapté aux cartes filtrées et quantifiées, déjà issues d’images de différence. Elle ne mesure pas les pertes de la soustraction initiale ZTF, de la détection d’amorces ou de l’ajustement orbital.

Les nuits réservées suivent un partage déterministe par date physique. Les quatre colonnes de signal dans les CSV doivent être interprétées en fonction de l’échantillon. raw_train représente les cartes de base avec nuits réservées exclues, raw_holdout uniquement les nuits réservées et raw_all toutes les nuits. La mesure brute utilise les pixels valides avant le masque de persistance supplémentaire de la recherche. Les mesures de contrôle à orbite exacte servent à diagnostiquer les pertes de signal. Aucun seuil de recherche n’est ajusté sur ces résultats.


## 612 C02 Q1 et Q2 · 2 038 poses

### Nuits d’entraînement

| r | 90 UA | 120 UA | 150 UA | Δ ≥ 8 |
|---|---:|---:|---:|---:|
| 22,0 | 19,21 | 22,89 | 24,94 | 58 / 60 |
| 22,5 | 12,51 | 14,24 | 17,95 | 54 / 60 |
| 23,0 | 8,11 | 9,47 | 10,90 | 43 / 60 |
| 23,5 | 4,38 | 5,90 | 6,76 | 5 / 60 |

### Nuits réservées

| r | 90 UA | 120 UA | 150 UA | Δ ≥ 8 |
|---|---:|---:|---:|---:|
| 22,0 | 10,40 | 13,09 | 14,58 | 51 / 60 |
| 22,5 | 7,19 | 7,73 | 9,41 | 31 / 60 |
| 23,0 | 4,39 | 4,93 | 5,91 | 0 / 60 |
| 23,5 | 2,68 | 3,54 | 3,73 | 0 / 60 |

Les données de contrôle restent agrégées. Le prototype public sur données simulées est disponible dans [le dossier photometry](https://github.com/OortCloudd/ztf-sednoid-pilot/tree/pilot/repro/photometry). Le pipeline de production sur images ZTF est distinct.
