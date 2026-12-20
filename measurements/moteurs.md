# Quel moteur tester à 120 et 150 UA ?

*Note de décision du 20 décembre 2026 · [Mesures du pilote](README.md) · [Critères d’extension](decision.md)*

## Proposition pour le prochain essai sur 612 C02 Q1 et Q2

Tester en priorité l’empilement profond de Deep Ladder à 1×. Exécuter le moteur intermédiaire à 1× en parallèle sur les mêmes petites zones pour comparer le rendement par unité de calcul Colab. Si une source échappe à la première sélection du moteur intermédiaire, elle doit garder toutes ses chances dans la recherche profonde.

Le moteur intermédiaire sélectionne des mouvements sur deux ou trois saisons avant de les ajuster sur les autres observations. Il peut économiser du calcul si cette sélection préserve suffisamment de sources faibles. Deep Ladder commence ici par quatre saisons et explore davantage de variantes de mouvement. Aucune comparaison à couverture, injections et faux positifs équivalents n’a encore départagé les deux moteurs. **Ces essais n’ont confirmé aucun nouvel objet.**

## Ce que montre la reprise de 2012 VP113

Dans le calcul direct sur L4, une seule trajectoire atteint le classement final. Elle suit 2012 VP113. La séparation médiane entre la prédiction et l’éphéméride de référence vaut 0,425″ et le 90ᵉ percentile vaut 1,001″. La comparaison porte sur 3 319 dates journalières corrélées. Elle mesure l’accord de la trajectoire avec l’éphéméride, sans ajouter d’observations au relevé.

Le moteur devait trouver le mouvement dans une tuile de départ de 256 × 256 cellules, entre 84,1 et 84,6 UA. Cette région et cette plage de distance ont été choisies pour un objet connu. Les douze quadrants fournissent les observations utiles au suivi du mouvement. L’essai ne couvre qu’une fraction des positions et des distances d’une prospection à l’aveugle.

| Essai L4 | Propositions | Pistes affinées | Finalistes avant décision | Durée de la commande |
|---|---:|---:|---:|---:|
| Sens direct | 19 682 | 4 096 | 1 | 41 min 10 s |
| Dates inversées | 19 609 | 4 096 | 0 | 40 min 25 s |
| Parallaxe et sens du mouvement inversés | 19 509 | 4 096 | 0 | 39 min 30 s |

**Une piste retrouvée et zéro validation automatique dans le calcul d’origine.** La piste obtient 8,088 sur les nuits d’entraînement, 3,817 sur les nuits réservées et 8,875 en combinant les deux. Le minimum combiné ciblé était de 9,0. Le seuil ciblé révisé à 8,6 après l’essai accepterait cette piste. Les seuils généraux révisés, 8,2 en entraînement et 9,0 en combiné, l’écarteraient encore. Il faut éprouver les nouveaux seuils sur de nouvelles injections cachées et d’autres zones de contrôle. Deux contrôles sans finaliste sur une seule tuile laissent le taux global de fausses alertes incertain.

## Pourquoi garder un essai du moteur intermédiaire ?

Sur [deux injections individuelles dans 612 C02](blind.md) à 120 UA et r = 22,5, le moteur intermédiaire n’a retrouvé aucun objet aux deux pas. La comparaison après classement montre deux causes de perte possibles. Pour chaque injection, on choisit après coup la meilleure piste disponible selon l’erreur médiane sur les nuits d’entraînement couvertes. Ce choix sert uniquement au diagnostic.

| Essai à 1× | Nuits du bloc initial / total | Erreur médiane dans le bloc | Médiane sur les autres nuits d’entraînement | 90ᵉ percentile global | Score final |
|---|---:|---:|---:|---:|---:|
| A, r = 22,5 | 52 / 59 | 179,91″ | 507,13″ | 489,59″ | 4,78 |
| B, r = 22,5 | 58 / 77 | 0,83″ | 15,24″ | 15,36″ | 7,28 |
| Témoin, r = 22 | 52 / 59 | 0,22″ | 0,66″ | 1,08″ | 11,79 |

- **Cas A.** Aucune piste conservée ne suit la source dès le premier bloc. Il faut mesurer les pertes lors de la création et de la sélection des amorces.
- **Cas B.** La meilleure piste suit bien la source pendant les deux premières saisons. Sur les 19 autres nuits d’entraînement, l’erreur médiane atteint 15,24″. Le juge exige notamment un 90ᵉ percentile global au plus égal à 3″. Abaisser le seuil de score laisserait l’erreur orbitale intacte. Tester une saison supplémentaire et plusieurs ajustements du mouvement permettrait de vérifier si cette perte est évitable.

Les nuits réservées sont exclues de ce tableau. Ces deux exemples ne permettent pas de mesurer la complétude.

## Deux choix à tester avant un balayage profond

### Couvrir les vitesses des objets inconnus

L’essai VP113 imposait une vitesse tangentielle minimale de 1,10 fois la vitesse circulaire locale. Dans le modèle des injections, le demi-grand axe a est uniforme entre 250 et 1 000 UA et le périhélie q entre 65 et 85 UA, indépendamment. Pour une distance héliocentrique R, la conservation du moment cinétique donne

    v_t / v_circ = sqrt(q (2 − q/a) / R)

| Distance à l’injection | Fraction du modèle qui atteint au moins 1,10 |
|---|---:|
| 90 UA | 100 % |
| 120 UA | 33 % |
| 150 UA | 0 % |

Ces fractions décrivent le seul critère de vitesse à la date d’injection, avant projection, changement de date, discrétisation et ajustement. Elles ne prédisent pas les taux de détection. Revenir au minimum général de 0,35 pour mesurer la couverture avant de chercher à réduire le coût.

### Choisir la durée du premier empilement

Sur 612 C02, deux saisons séparées par moins de 100 jours peuvent se retrouver dans le même bloc. Le choix de la coupure change alors la durée de l’arc temporel et le nombre de mouvements à tester. Le calcul géométrique ci-dessous utilise les 2 038 entrées du calendrier des deux quadrants. Après mise en réserve par hachage des nuits, on suppose les 1 499 entrées restantes de poids positif. Seul le premier bloc de quatre saisons est compté, au pas 1× avec une tolérance de 1,2 pixel et les limites générales de vitesse. Les intervalles valent 119,75–120,25 et 149,5–150 UA.

| Coupure | Durée du bloc à 120 UA | Mouvements initiaux à 120 UA | Mouvements initiaux à 150 UA | Variantes fines par mouvement retenu à 120 UA |
|---|---:|---:|---:|---:|
| 100 jours | 6,89 ans | 172 702 042 | 31 698 637 | 21 |
| 85 jours | 4,40 ans | 34 292 568 | 6 378 563 | 28 |
| 55 jours | 2,57 ans | 5 237 055 | 977 365 | 152 |

**Passer de 100 à 85 jours divise par cinq environ le nombre de mouvements initiaux** sur ces deux intervalles. Le temps GPU dépend aussi des variantes fines et du nombre de mouvements qui passent la première sélection. Avec 55 jours, le nombre de variantes monte à 152 et moins de signal peut s’accumuler au départ. Ces calculs de grille ne mesurent aucune accélération GPU.

## Comment décider

1. Fixer avant injection les régions, les dates, le domaine de mouvement, les seuils et le budget. Comparer 85 et 100 jours sur les mêmes fenêtres. Garder une marge autour des distances injectées pour éviter les pertes de bord.
2. Donner aux deux moteurs les mêmes nuits d’entraînement et de réserve. Le pilote historique utilise une règle modulo quatre et l’essai VP113 un hachage. Un partage commun est indispensable pour comparer les résultats.
3. Commencer à r = 22,5, à 120 et 150 UA, avec de nouvelles injections cachées en petits lots. Enregistrer les pertes à la première sélection, après ajustement orbital et au contrôle sur nuits réservées. Inclure le ciel sans injection et les deux contrôles inversés.
4. Comparer les récupérations strictes par unité Colab à couverture et charge de fausses alertes comparables. Si le moteur intermédiaire ne donne aucun avantage mesurable, poursuivre avec les configurations du moteur profond. Conserver le banc de validation dans les deux cas.
