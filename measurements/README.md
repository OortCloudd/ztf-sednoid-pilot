# Test sur cartes réelles du plan galactique

[Comparaison des moteurs, essai VP113 et prochaine expérience](moteurs.md) · [Décision et critères de réussite](decision.md) · [Résultats de la recherche à l’aveugle](blind.md) · [Diagnostic du bruit spatial](https://github.com/OortCloudd/ztf-sednoid-pilot/pull/5)

Les sources sont artificielles et les fonds proviennent de ZTF. Les tableaux donnent la médiane du changement de score au passage de la source, à trajectoire connue, après retrait du fond non injecté au même endroit. La dernière colonne compte les objets dont cette différence atteint huit, toutes distances confondues. Les CSV contiennent les effectifs et les quantiles. Les valeurs ne sont ni une complétude à l’aveugle ni des probabilités de découverte.

Les objets sont répartis à parts égales sur douze cellules avec 20 objets par cellule. Les positions de départ et les dates d’observation sont tirées dans les quadrants. Les empreintes d’injection ne se superposent pas sur les poses actives. Une injection est ici un profil de réponse adapté aux cartes filtrées et quantifiées, déjà issues d’images de différence. Elle ne mesure pas les pertes de la soustraction initiale ZTF, de la détection d’amorces ou de l’ajustement orbital.

Les nuits réservées suivent un partage déterministe par date physique. Les mesures dans les CSV doivent être interprétées en fonction de l’échantillon. raw_train représente les cartes de base avec nuits réservées exclues, raw_holdout uniquement les nuits réservées et raw_all toutes les nuits. La mesure brute utilise les pixels valides avant le masque de persistance supplémentaire de la recherche. Les mesures de contrôle à orbite exacte servent à diagnostiquer les pertes de signal. Aucun seuil de recherche n’est ajusté sur ces résultats.


## 612 C02 Q1 et Q2 · 2 038 poses

### Nuits d’entraînement

| r | 90 UA | 120 UA | 150 UA | Δ ≥ 8 |
|---|---:|---:|---:|---:|
| 22,0 | 19,21 | 22,89 | 24,94 | 58 / 60 |
| 22,5 | 12,51 | 14,24 | 17,95 | 54 / 60 |
| 23,0 | 8,11 | 9,47 | 10,90 | 43 / 60 |
| 23,5 | 4,38 | 5,90 | 6,76 | 5 / 60 |

### Nuits d’entraînement après correction

| r | 90 UA | 120 UA | 150 UA | Δ ≥ 8 |
|---|---:|---:|---:|---:|
| 22,0 | 15,74 | 20,08 | 22,01 | 58 / 60 |
| 22,5 | 10,68 | 12,73 | 14,78 | 48 / 60 |
| 23,0 | 7,04 | 8,15 | 9,07 | 30 / 60 |
| 23,5 | 3,81 | 5,18 | 5,72 | 0 / 60 |

### Nuits réservées

| r | 90 UA | 120 UA | 150 UA | Δ ≥ 8 |
|---|---:|---:|---:|---:|
| 22,0 | 10,40 | 13,09 | 14,58 | 51 / 60 |
| 22,5 | 7,19 | 7,73 | 9,41 | 31 / 60 |
| 23,0 | 4,39 | 4,93 | 5,91 | 0 / 60 |
| 23,5 | 2,68 | 3,54 | 3,73 | 0 / 60 |

La correction combine masquage de persistance, pondération et retrait des résidus par filtre à partir des autres saisons. Les pixels considérés et la normalisation peuvent changer. Le contraste entre tableaux ne suffit donc pas pour décider de sa rentabilité. Il faut comparer les pertes et gains sur les mêmes objets à nombre comparable de pistes inversées.

## 613 C06 Q3 et Q4 · 2 373 poses

### Nuits d’entraînement

| r | 90 UA | 120 UA | 150 UA | Δ ≥ 8 |
|---|---:|---:|---:|---:|
| 22,0 | 17,68 | 21,48 | 31,70 | 56 / 60 |
| 22,5 | 12,29 | 17,26 | 20,45 | 57 / 60 |
| 23,0 | 6,21 | 9,05 | 11,93 | 31 / 60 |
| 23,5 | 4,12 | 5,92 | 7,46 | 18 / 60 |

### Nuits réservées

| r | 90 UA | 120 UA | 150 UA | Δ ≥ 8 |
|---|---:|---:|---:|---:|
| 22,0 | 9,47 | 11,60 | 16,13 | 49 / 60 |
| 22,5 | 6,32 | 8,94 | 12,66 | 30 / 60 |
| 23,0 | 3,17 | 5,41 | 6,27 | 11 / 60 |
| 23,5 | 2,15 | 3,16 | 4,60 | 0 / 60 |

## 612 C05 Q3 et C06 Q4 · validation sur 2 178 poses

### Nuits d’entraînement

| r | 90 UA | 120 UA | 150 UA | Δ ≥ 8 |
|---|---:|---:|---:|---:|
| 22,0 | 17,67 | 22,94 | 22,26 | 58 / 60 |
| 22,5 | 12,71 | 14,71 | 16,08 | 54 / 60 |
| 23,0 | 7,28 | 8,92 | 10,11 | 34 / 60 |
| 23,5 | 4,68 | 5,96 | 6,40 | 3 / 60 |

### Nuits réservées

| r | 90 UA | 120 UA | 150 UA | Δ ≥ 8 |
|---|---:|---:|---:|---:|
| 22,0 | 9,75 | 12,61 | 12,09 | 48 / 60 |
| 22,5 | 7,05 | 7,69 | 8,54 | 22 / 60 |
| 23,0 | 3,90 | 4,49 | 5,39 | 0 / 60 |
| 23,5 | 2,76 | 3,16 | 3,45 | 0 / 60 |

Les données de contrôle restent agrégées. Le prototype public sur données simulées est disponible dans [le dossier photometry](https://github.com/OortCloudd/ztf-sednoid-pilot/tree/pilot/repro/photometry). Le pipeline de production sur images ZTF est distinct.
