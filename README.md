# ZTF · Recherche pilote de sédnoïdes

[Décision scientifique et ordre des champs](https://github.com/OortCloudd/ztf-sednoid-pilot/blob/pilot/measurements/measurements/decision.md) · [Bilan des tests à l’aveugle](https://github.com/OortCloudd/ztf-sednoid-pilot/blob/pilot/measurements/measurements/blind.md)

Le pilote porte sur six quadrants et 6 589 images de différence. La recherche par paires sur 612 C02 a retrouvé 20 des 58 sources couvertes à r = 22 et aucune des 58 à r = 22,5. La réponse à trajectoire connue favorise le pas natif des cartes sur 228 des 229 cas couverts et calibrables. Le gain de complétude en aveugle à grande échelle reste à établir.

## Code et résultats

| Dossier de travail | Contenu |
|---|---|
| [Couverture des paires](https://github.com/OortCloudd/ztf-sednoid-pilot/pull/1) | 109 paires de quadrants, trois distances et prévisions géométriques |
| [Prétraitement multisaison](https://github.com/OortCloudd/ztf-sednoid-pilot/pull/2) | Variante autonome NumPy, correction par filtre, saisons et nuits réservées |
| [Photométrie et injections](https://github.com/OortCloudd/ztf-sednoid-pilot/pull/3) | Démonstration synthétique, empreintes et mesure à trajectoire connue |
| [Mesures sur ciel ZTF](https://github.com/OortCloudd/ztf-sednoid-pilot/pull/4) | 720 injections sur trois paires de quadrants et essais de classement |
| [Bruit et réponse locale](https://github.com/OortCloudd/ztf-sednoid-pilot/pull/5) | Corrélations spatiales, réponse normalisée par 48 témoins |
| [Détection à mouvement inconnu](https://github.com/OortCloudd/ztf-sednoid-pilot/pull/6) | Démonstration sur 75 mouvements synthétiques, aux deux résolutions |

[Mesures sur cartes réelles](https://github.com/OortCloudd/ztf-sednoid-pilot/tree/pilot/measurements/measurements) · [Récupération à l’aveugle](https://github.com/OortCloudd/ztf-sednoid-pilot/blob/pilot/measurements/measurements/blind.md) · [Corrélations entre pixels](https://github.com/OortCloudd/ztf-sednoid-pilot/tree/pilot/noise/noise)

[Consulter la branche de démonstration réunissant les cinq modules et les résultats](https://github.com/OortCloudd/ztf-sednoid-pilot/tree/pilot/repro). La branche permet les essais suivants sous Python 3.10 ou ultérieur.

```bash
git clone -b pilot/repro https://github.com/OortCloudd/ztf-sednoid-pilot.git
cd ztf-sednoid-pilot
python -m pip install -r requirements.txt
python -m unittest test_coverage cleaning.test_seasonal noise.test_spatial noise.test_retention stack.test_experiment
python -m unittest discover -s photometry
python photometry/experiment.py demo
python -m stack.experiment
```

## Périmètre

Ce projet étudie la sensibilité d’une recherche multisaison à des objets distants de 90 à 150 unités astronomiques dans le plan galactique. Il publie le protocole, les outils autonomes et les mesures agrégées de l’expérience. Les images et les positions individuelles des candidats restent hors de ce dépôt.

Une profondeur calculée sur une trajectoire connue est une prévision. La capacité à découvrir un objet inconnu se mesure en le cherchant sans accès à sa trajectoire, à côté de contrôles soumis aux mêmes sélections. La distance de détection ne détermine pas le périhélie. Un classement comme sédnoïde exige une orbite suffisamment contrainte.

Les données publiques ZTF sont accessibles via [IRSA](https://irsa.ipac.caltech.edu/Missions/ztf.html). Les positions et l’identification des expositions doivent être vérifiées à chaque extraction.

## Comparer des paires de quadrants

```bash
python -m pip install -r requirements.txt
python -m unittest -q
python coverage_ztf.py index.csv manifestes sortie.csv --cap 2 --power 7 --orbit 300 80
```

Le fichier index.csv contient une ligne par quadrant et deux colonnes, `quad` (par exemple `ztf_f000612_c02_q1`) et `manifest_sha` (empreinte SHA-256 du fichier parquet). Le répertoire manifestes contient un fichier par clé nommé `<quad>.parquet`. Chaque ligne représente une exposition avec les colonnes ZTF `filefracday`, `mjd`, `filtercode` (zg ou zr), `maglimit`, `crval1`, `crval2`, `ra1` à `ra4` et `dec1` à `dec4` en degrés. Le test inclus fabrique deux manifestes artificiels qui partagent les mêmes expositions. Le programme ne télécharge rien.

Le calcul projette des trajectoires progrades à 90, 120 et 150 UA dans les empreintes des poses. Pour chaque quadrant on tire 2 puissance `power` positions dans un carré central de 0,8° et une nuit observée, avec dispersion de direction de 15°. Les paramètres orbitaux sont le demi-grand axe et le périhélie en UA. Une approximation au troisième ordre avec la parallaxe terrestre sert uniquement à prévoir la couverture. Les paires ont des centres séparés d’environ 1,6° au maximum. Les visites communes sont dédupliquées avant de limiter leur nombre par nuit.

On pondère les images par le carré de c × 10^(0,4 × (maglimit − 21)), avec c = 1 en r et 0,6 en g. À trajectoire connue, la limite théorique est 21 + 1,25 log10(Σ poids) + 2,5 log10(5/9,5). Les colonnes median_limit et lower_quartile donnent la médiane et le quartile bas de cette limite. gain02 indique la fraction gagnant au moins 0,2 mag face au meilleur quadrant parmi les poses conservées. n23 et n235 indiquent les fractions qui atteignent respectivement r = 23 et r = 23,5 dans le modèle.

Ce test ignore notamment la confusion, les masques, les pertes de cohérence, les erreurs de grille et l’effet de la recherche parmi de nombreuses trajectoires. Les échantillons sont conditionnés au passage dans les quadrants. Ils ne mesurent ni l’abondance d’objets ni la probabilité de découverte.

## Résultats du premier calcul

L’inventaire de travail contient 144 quadrants et 123 304 entrées, dont certaines sont issues des mêmes visites. Sur 109 paires voisines, 79 ont leurs deux centres à moins de 10° du plan galactique. Le tableau agrège les deux quadrants de départ à pondération égale. Les chiffres des trois paires sont proches et ne justifient pas de les départager au centième. Les manifestes réels et les images ne sont pas distribués ici.

| Quadrants | 90 UA | 120 UA | 150 UA | Gain ≥ 0,2 mag |
|---|---:|---:|---:|---:|
| 612 C02 Q1 et Q2 | 22,73 | 22,95 | 23,12 | 49 % |
| 612 C05 Q3 et C06 Q4 | 22,74 | 22,94 | 23,11 | 45 % |
| 613 C06 Q3 et Q4 | 22,72 | 22,94 | 23,11 | 54 % |

La première paire sert au développement, la deuxième à la validation hors réglage et la troisième au contrôle dans une autre région. Avant toute conclusion sur la profondeur, injecter à l’aveugle des objets sur les cartes, réserver des nuits, appliquer les mêmes seuils en temps direct et inversé et compter les familles de trajectoires indépendantes.

Les biais de couverture sont décrits dans [OSSOS VI](https://iopscience.iop.org/article/10.3847/1538-3881/aa7aed). Pour la mesure des pertes antérieures à la soustraction des images, voir [DEEP III](https://iopscience.iop.org/article/10.3847/1538-3881/ad1527).
