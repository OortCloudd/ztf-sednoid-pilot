# Photométrie forcée sur cartes filtrées

Ce module mesure le signal de sources artificielles à leurs positions connues. Il utilise uniquement NumPy et Astropy sur CPU. Il ne cherche aucune nouvelle orbite. La sortie `blind_recovery_measured` vaut donc toujours `false`.

## Exemple autonome

Depuis la racine du dépôt avec Python 3.10 ou plus récent, lancer les commandes suivantes dans un environnement virtuel.

```bash
python -m pip install -r photometry/requirements.txt
python photometry/experiment.py demo
python -m unittest discover -s photometry -v
```

La démonstration crée 32 cartes de bruit synthétique, ajoute 12 trajectoires, fige les empreintes des données et calcule les scores agrégés. Le répertoire temporaire est supprimé à la fin. La graine des objets est aléatoire et les résultats varient. Le test de couverture de la grille emploie un tirage reproductible de 240 cas. Après installation, ces commandes fonctionnent hors ligne.

## Utiliser des cartes locales

Chaque dossier source contient `maps.json` et un cube NumPy par champ. Le format est indépendant du logiciel de recherche. Le jeu d’entrée doit déjà avoir été soustrait, filtré et reprojeté. Les images FITS originales ne sont pas directement acceptées. Voici une description fictive minimale pour un cube `exemple.npy` contenant deux poses.

```json
{
  "fields": [
    {
      "id": "exemple",
      "ra": 94.0,
      "dec": 23.0,
      "scale_arcsec": 2.024,
      "mjd": [59000.2, 59001.2],
      "sw": [0.05, 0.06],
      "seeing_arcsec": [2.5, 2.7]
    }
  ]
}
```

- Chaque cube est un tableau C contigu de type `int8`, d’axes pose, ligne puis colonne. Les valeurs entre −100 et 100 codent une amplitude normalisée par pas de 0,05. La valeur −128 signale un pixel invalide. Le pixel central est à ((largeur − 1)/2, (hauteur − 1)/2) en indices commençant à zéro.
- Les cartes d’un champ utilisent une projection tangente unique centrée sur `ra` et `dec` en degrés équatoriaux, avec x vers l’ouest et y vers le nord. `scale_arcsec` est la taille d’un pixel de carte en secondes d’arc. `mjd` est la liste triée des dates UTC.
- `sw` donne le rapport signal sur bruit attendu au sommet pour une source de magnitude r = 25, après conversion photométrique propre au filtre. Un poids nul exclut la pose. `seeing_arcsec` donne la largeur à mi-hauteur avant filtrage, identique ou spécifique à chaque pose. Ce modèle suppose des poids et une couleur déjà étalonnés.
- Le programme accepte au plus six champs, 4 096 poses au total, 4 096 pixels par dimension spatiale et dix années d’observation. Prévoir sur disque l’espace d’une seconde copie des cartes. Les cubes sont ouverts par projection mémoire. La vérification des empreintes lit les fichiers en entier.

## Étapes et séparation des réponses

Désigner par `BASE` le dossier d’entrée et par `D` un dossier de travail personnel hors du dépôt. Les chemins de sortie doivent être neufs. Voici un passage avec un objet par cellule.

```bash
python photometry/experiment.py make --base "$BASE" --injected "$D/maps" \
  --truth "$D/answers.json" --count 12
python photometry/experiment.py freeze --base "$BASE" --injected "$D/maps" \
  --commitment "$D/frozen.json"
python photometry/experiment.py measure --base "$BASE" --injected "$D/maps" \
  --commitment "$D/frozen.json" --truth "$D/answers.json" --output "$D/report.json"
```

Conserver les réponses et les cartes hors des résultats publics. Le gel se fait sans ouvrir les réponses. Il enregistre les empreintes du programme et des cartes. Pour une séparation indépendante, conserver ailleurs l’empreinte du gel et confier la clé à la personne chargée de l’évaluation. Seules les statistiques du rapport sont destinées au partage.

La grille est le produit de trois distances (90, 120, 150 UA) et de quatre magnitudes r (22, 22,5, 23, 23,5). Choisir `--count 240` pour vingt cas par cellule sur de grandes cartes, ou répéter vingt fois le passage de douze objets avec des destinations différentes. Des lots trop denses peuvent empêcher les placements sans recouvrement. Le générateur arrête alors le calcul après cent essais par source.

Pour tester une réduction externe sur les seules nuits d’entraînement, ajouter `--base-prep REFERENCE --injected-prep INJECTE` aux étapes de gel et de mesure. Ces deux dossiers emploient le même format avec deux champs JSON supplémentaires à la racine. `method` est le nom identique du traitement appliqué aux deux fonds. `parent_sha256` est l’empreinte correspondante fournie par `freeze` sans réduction dans `maps.raw`, dans l’ordre original puis injecté. Produire un nouveau gel avec les dossiers dérivés. Seuls les poids et les pixels peuvent varier par rapport aux cartes parentes. Les poids des deux réductions doivent être identiques et nuls pour les nuits de réserve.

## Lecture scientifique

L’expérience tire un champ, une nuit et une position dans l’image. La distance nominale est celle de cette époque. Les ellipses progrades ont un demi-grand axe entre 250 et 1 000 UA, un périhélie entre 65 et 85 UA et une dispersion de direction de 15° autour de l’est écliptique. Le modèle à deux corps utilise les positions de la Terre fournies par Astropy et un observateur proche de Palomar. Il néglige perturbations planétaires, temps de lumière et variations de flux.

Le signal ajouté est une réponse gaussienne au filtre adapté, élargie d’un facteur √2 et tronquée à quatre écarts-types. Au sommet, l’amplitude vaut `sw × 10^(0,4 × (25 − r))`. La mesure utilise les mêmes poids et les quatre mêmes pixels valides pour chaque interpolation bilinéaire avant et après injection. Le score est la somme des amplitudes interpolées pondérées par `sw`, divisée par la racine de la somme des `sw²`. Les nuits de Palomar dont `floor(mjd + 4/24)` est divisible par quatre forment la réserve.

Les lignes par distance et magnitude donnent les effectifs, les nombres de poses et de nuits, et les quantiles des scores sur fond initial (`snr_clean`), sur fond injecté (`snr_injected`) et de leur différence objet par objet (`snr_delta`). Une mesure sans support exploitable vaut `null`. Le nombre de signaux au-dessus de 8 ou de 9,5 décrit uniquement les scores forcés. La méthode ne quantifie ni les pertes lors de la soustraction initiale, ni la probabilité de retrouver ces sources en aveugle, ni les faux positifs d’une recherche sur de nombreuses trajectoires.
