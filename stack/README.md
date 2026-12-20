# Recherche à mouvement inconnu sur deux grilles

Ce petit exemple compare deux façons de combiner des cartes de sous-époques déjà filtrées. Les positions sont des indices de pixels fictifs. Le programme génère toutes ses données localement avec NumPy.

Depuis la racine du dépôt, avec Python 3.10 ou plus récent et NumPy installé, lancer les commandes suivantes.

```sh
python -m stack.experiment
python -m unittest stack.test_experiment
```

## Expérience

La scène comprend onze cartes de 112 × 112 pixels. Un lissage du bruit introduit des corrélations entre voisins. Le générateur ajoute à chaque date une source gaussienne de largeur σ = 1,05 pixel. Seul le générateur reçoit le mouvement injecté.

Le chercheur essaie 75 trajectoires, en combinant deux pentes entières et trois amplitudes d’une oscillation. Le triplet (1, −1, 1) de la démonstration désigne la pente verticale, la pente horizontale et l’amplitude. Tous les décalages sont pairs en pixels natifs afin de pouvoir comparer exactement les mêmes mouvements sur les deux grilles.

1. Au pas natif, on garde chaque pixel. Au pas double, on somme les quatre pixels de chaque bloc 2 × 2 dans chaque carte.
2. Pour chaque hypothèse, on aligne les onze cartes et on les additionne. La recherche utilise la même région intérieure aux deux résolutions. Aucune valeur issue du bord opposé ne complète une carte.
3. On reproduit le calcul sur un cube de fond indépendant, généré avec le même bruit. On soustrait la moyenne spatiale de ce fond empilé et on divise par son écart type spatial. Cette opération est répétée pour chaque trajectoire et chaque pas. Si les quatre pixels d’un bloc sont identiques, la somme quadruple aussi l’écart type. Le contraste ne gagne alors rien.
4. Le seuil illustratif de 6 s’applique uniquement après le choix du meilleur contraste parmi toutes les positions et tous les mouvements. Le résultat garde le meilleur pic même lorsque `selected` vaut faux.

Le programme refait la recherche sans source puis après permutation des dates. Sur la scène déterministe fournie, les deux grilles retrouvent le mouvement injecté et les deux contrôles restent sous le seuil. Les centres des blocs 2 × 2 sont indiqués en coordonnées de la grille native, au demi-pixel.

## Limites

Les 172 800 essais au pas natif et les 43 200 essais au pas double sont corrélés. Le contraste local du gagnant ne donne pas sa probabilité globale de fausse alerte. Une seule réalisation de bruit et deux contrôles ne permettent pas de comparer la complétude. Il faudrait répéter l’expérience sur plusieurs phases, amplitudes et fonds, et calibrer séparément les seuils à charge de fausses alertes égale. Ces mouvements simplifiés ne modélisent aucune orbite physique. L’exemple ne mesure ni sensibilité sur le ciel ni temps de calcul GPU.
