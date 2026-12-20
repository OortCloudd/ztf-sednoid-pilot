# Recherche par paires sur L4

[Comparaison des moteurs, essai VP113 et prochaine expérience](moteurs.md)

Sur les 240 objets injectés dans les cartes de différence de 612 C02 Q1 et Q2, **20 ont franchi la sélection et ont été associés à une trajectoire injectée**. Tous avaient r = 22. Le score à l’orbite exacte peut donc être élevé alors que la recherche échoue. Les cartes d’entrée contiennent le fond réel. Les seuils de cette expérience n’utilisent aucune position vraie. Les répertoires de réponses et de recherche ont été séparés. Les paramètres du calcul ont été fixés avant l’examen des tableaux de réponse et les sorties scellées avant l’association. L’expérience reste un test interne, sans juge externe indépendant.

| Magnitude r | 90 UA | 120 UA | 150 UA | Ensemble |
|---|---:|---:|---:|---:|
| 22 | 2 / 19 | 11 / 20 | 7 / 19 | 20 / 58 |
| 22,5 | 0 / 19 | 0 / 19 | 0 / 20 | 0 / 58 |
| 23 | 0 / 19 | 0 / 18 | 0 / 19 | 0 / 56 |
| 23,5 | 0 / 19 | 0 / 19 | 0 / 20 | 0 / 58 |

Chaque cellule a reçu 20 objets. Les dénominateurs comptent les objets couvrant au moins dix nuits d’entraînement sur un arc de 240 jours, avant les masques additionnels du détecteur. Le catalogue retient une famille par trajectoire et l’association impose une erreur médiane au plus égale à 1,5 seconde d’arc et un 90ᵉ percentile au plus égal à 3 secondes d’arc sur les nuits couvertes. Les dix objets hors couverture restent dans le [décompte complet](pairs.csv). Le diagnostic forcé utilise un critère de support supplémentaire de douze poses.

### Limites

- Les 160 objets à 90 et 150 UA sont sur les bornes nominales. Leur distance à l’époque de référence peut sortir de l’intervalle. Cela n’explique pas à lui seul l’absence de récupération à r = 22,5 au centre, à 120 UA.
- La recherche sur le lot entier peut mettre les injections en concurrence aux plafonds de pics et de liens. Les résultats ne sont pas directement transposables à des objets isolés.
- Le direct produit 32 familles à examiner dont 12 sans association stricte. Le contrôle inversé en produit zéro. Aucune des douze n’est une découverte établie. La pureté sur ciel réel et le rendement sur toute la population restent inconnus.
- Le calcul a utilisé une L4 sur des cartes déjà préparées. Le temps mesuré de la commande est de 125,84 s pour les deux sens. Le pic de mémoire réservé par PyTorch est de 4,68 Gio. Le lot a partagé la VM, les temps sont indicatifs.
- Les 2 067 pics du direct ont été réduits à 512 paires avant affinage. Les données réservées ne servent pas à ce classement. Une confirmation indépendante et une orbite seraient requises pour classer un objet réel.

### Contrôle restreint

Un test séparé sur la fenêtre de 119,95 à 120,05 UA et 16 × 16 pixels de mosaïque a placé trois objets artificiels de r = 22, dont un seul à la distance testée. En mode intermédiaire 2×2 sur CPU, ce dernier a été récupéré en aveugle dans la fenêtre et le contrôle inversé est resté vide. Sur la même petite région sans injection, les deux amorces directes ont été écartées au classement. La petite couverture et le choix de l’intervalle empêchent toute extrapolation à l’ensemble du champ.

### À quel moment les trajectoires sont-elles perdues ?

La comparaison a été réalisée après scellement des listes. Elle couvre les 60 injections par niveau de luminosité, y compris les cas peu observés. Le tableau compte une injection une seule fois par colonne. Le critère de proximité cherche un pic à moins de trois secondes d’arc à la date centrale des images. Deux pics doivent être séparés d’au moins 240 jours pour la troisième colonne. On vérifie ensuite si une telle paire figure dans les 512 liens conservés.

| r | Pic proche | Deux pics espacés | Lien retenu | Association finale stricte |
|---|---:|---:|---:|---:|
| 22,0 | 50 | 35 | 29 | 20 |
| 22,5 | 12 | 1 | 0 | 0 |
| 23,0 | 0 | 0 | 0 | 0 |
| 23,5 | 0 | 0 | 0 | 0 |

En élargissant le rayon à cinq secondes d’arc, deux sources de magnitude 22,5 présentent deux pics suffisamment espacés. Aucune n’obtient de lien retenu. [Comptages par distance](links.csv). Le rapprochement ignore la pente du mouvement et admet des coïncidences. Inversement, un pic décalé peut mener à une orbite correcte. La dernière colonne applique le juge orbital indépendant.

À r = 22,5, la variation mesurée à position connue dépasse ou atteint huit dans 54 cas sur 60 avant le masque supplémentaire, alors que la recherche par paires n’aboutit à aucune association. Ce constat motive une accumulation avant la sélection de pics et des contrôles sur la même surface.

### Pas d’accumulation et résolution

Le même lot restreint a été rejoué sur CPU aux deux pas, avec 96 012 hypothèses de mouvement en direct et le même nombre en contrôle, deux saisons pour la sélection et les autres nuits de recherche pour l’affinage. La surface est identique, avec 16 × 16 cellules de 4,048″ ou 32 × 32 cellules de 2,024″. Le passage 1× traite quatre fois plus de positions. Les mouvements testés n’ont pas été densifiés. Les deux tests ont retrouvé le seul objet dans la tranche (r = 22) et aucun des deux contrôles inversés n’a produit de famille retenue. Les fenêtres temporelles choisies dans les deux sens diffèrent légèrement.

| Pas initial | Score d’amorce de l’objet | Score après affinage | Associations | Familles en contrôle |
|---|---:|---:|---:|---:|
| 2×2 | 8,86 | 11,52 | 1/1 | 0 |
| 1× | 7,87 | 11,79 | 1/1 | 0 |

Cette seule injection, à phase de pixel particulière, ne permet pas de départager les méthodes. L’amorce 2×2 était plus forte dans ce cas précis et les deux classements finaux ont conservé l’objet. L’écart de score après optimisation ne correspond pas à un gain mesuré de profondeur. Le test à grande échelle d’une source faible critiquement dépendante de la phase reste nécessaire. Les deux modes ont aussi passé le test de bout en bout sur une orbite artificielle à 149,95 UA sur CPU et sur L4.

### Bruit par sous-époque et réponse à position connue

Sur les mêmes cartes injectées du petit essai à r = 22, les 27 sous-époques du sens direct ont été calibrées aux deux pas. La médiane des dispersions estimées passe de 1,388 en 2×2 à 1,031 en 1×. Sur 613, sans injection, les valeurs correspondantes sont 1,310 et 1,049. Ces mesures dépendent du champ, du masque et de la fenêtre temporelle. Elles ne donnent pas un facteur universel de correction.

Sur l’ensemble des 240 injections de 612 C02, 230 ont une couverture suffisante pour le diagnostic de réponse. Parmi elles, 229 ont une calibration exploitable et une réponse 1× positive. Sur **228 de ces 229 trajectoires**, le signal injecté rapporté au bruit local est supérieur au pas natif des cartes. La médiane des rapports individuels 2×2 / 1× vaut **0,596**. Les 10ᵉ et 90ᵉ percentiles sont de 0,453 et 0,768. Le test utilise 48 décalages de contrôle par trajectoire avant sélection des pics. [Méthode, effectifs et données agrégées](https://github.com/OortCloudd/ztf-sednoid-pilot/tree/pilot/noise/noise).

Ce constat motive une première accumulation en 1× sur les petites zones destinées aux sources faibles. Une source éliminée à l’amorçage ne bénéficie jamais de l’affinage. La grille de mouvement, le nombre de positions et les maxima du bruit peuvent changer le résultat d’une recherche à l’aveugle.

### Contrôles sur ciel sans injection

Une petite fenêtre par paire de quadrants, avec les mêmes bornes de distance et la même surface aux deux pas. Chaque ligne couvre 96 012 hypothèses de mouvement dans chaque sens. L’indicateur de réserve est la médiane du score à trajectoire gelée sur les nuits écartées, pour toutes les propositions directes avant la sélection finale.

| Groupe | Pas | Propositions directes / inversées | Familles retenues directes / inversées | Médiane en réserve |
|---|---:|---:|---:|---:|
| 612 C02 Q1 et Q2 | 1× | 1 / 0 | 0 / 0 | −0,77 |
| 612 C02 Q1 et Q2 | 2×2 | 2 / 0 | 0 / 0 | −0,15 |
| 613 C06 Q3 et Q4 | 1× | 6 / 6 | 0 / 0 | −0,42 |
| 613 C06 Q3 et Q4 | 2×2 | 6 / 6 | 0 / 0 | +0,30 |

Aucune piste n’est promue à partir de la réserve. Les fenêtres sont trop petites pour établir le taux de faux positifs à l’échelle d’un champ. Ces essais CPU ne permettent pas d’exclure un objet dans les quadrants observés.

### Deux injections isolées à r = 22,5

Pour tester la concurrence entre sources artificielles, on a créé deux nouvelles fenêtres d’essai sur 612 C02 avec une seule injection chacune à 120 UA, dans deux petites régions, et comparé les deux pas sur chaque injection. La première région est celle du test à r = 22. La seconde est décalée de 40 cellules de mosaïque. L’intervalle reste 119,95 à 120,05 UA. La recherche ignore l’état orbital de la source dans cet intervalle. Les deux injections sont couvertes.

| Cas | Nuits utiles d’entraînement à position connue | Δ forcé | Propositions 1× / 2×2 | Récupérations 1× / 2×2 |
|---|---:|---:|---:|---:|
| A | 59 | 7,67 | 1 / 2 | 0 / 0 |
| B | 77 | 8,42 | 6 / 7 | 0 / 0 |

Aucune famille ne franchit le classement final, y compris dans les contrôles inversés. Les deux trajectoires ont été manquées même en l’absence d’autres injections dans le lot. Leur réponse à orbite exacte a été mesurée après scellement sur toutes les nuits d’entraînement avec des pixels valides. L’amorçage utilise seulement deux saisons, un masque supplémentaire et une grille discrète. Comparer directement le Δ forcé au seuil d’amorçage serait trompeur. Deux exemples ne suffisent pas pour chiffrer un gain ou une perte de complétude.

Le [tableau des fenêtres](windows.csv) donne les deux sens de chaque calcul, le nombre de couples position et mouvement testés, les propositions et les décisions. Les colonnes de récupération s’appliquent seulement aux injections en sens direct. Les premières exécutions 2×2 sur 612 ne consignaient pas la dispersion. La valeur de 1,388 citée ci-dessus provient d’une répétition du sens direct avec journalisation. Les temps correspondent à chaque sens sur CPU partagé et excluent l’initialisation commune. Ils ne prédisent pas un coût L4.
