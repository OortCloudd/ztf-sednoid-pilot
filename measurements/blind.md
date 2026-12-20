# Recherche par paires sur L4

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
