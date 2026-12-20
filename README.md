# ZTF · Recherche pilote de sédnoïdes

## Code et résultats

| Dossier de travail | Contenu |
|---|---|
| [Couverture des paires](https://github.com/OortCloudd/ztf-sednoid-pilot/pull/1) | 109 paires de quadrants, trois distances et prévisions géométriques |
| [Prétraitement multisaison](https://github.com/OortCloudd/ztf-sednoid-pilot/pull/2) | Variante autonome NumPy, correction par filtre, saisons et nuits réservées |
| [Photométrie et injections](https://github.com/OortCloudd/ztf-sednoid-pilot/pull/3) | Démonstration synthétique, empreintes et mesure à trajectoire connue |

[Mesures sur cartes réelles](https://github.com/OortCloudd/ztf-sednoid-pilot/tree/pilot/measurements/measurements) · [Récupération à l’aveugle](https://github.com/OortCloudd/ztf-sednoid-pilot/blob/pilot/measurements/measurements/blind.md) · [Corrélations entre pixels](https://github.com/OortCloudd/ztf-sednoid-pilot/tree/pilot/noise/noise)

[Consulter la branche de démonstration réunissant les quatre modules](https://github.com/OortCloudd/ztf-sednoid-pilot/tree/pilot/repro). La branche permet les essais suivants sous Python 3.10 ou ultérieur.

```bash
git clone -b pilot/repro https://github.com/OortCloudd/ztf-sednoid-pilot.git
cd ztf-sednoid-pilot
python -m pip install -r requirements.txt
python -m unittest test_coverage cleaning.test_seasonal noise.test_spatial
python -m unittest discover -s photometry
python photometry/experiment.py demo
```

## Périmètre

Ce projet étudie la sensibilité d’une recherche multisaison à des objets distants de 90 à 150 unités astronomiques dans le plan galactique. Il publie le protocole, les outils autonomes et les mesures agrégées de l’expérience. Les images et les positions individuelles des candidats restent hors de ce dépôt.

Une profondeur calculée sur une trajectoire connue est une prévision. La capacité à découvrir un objet inconnu se mesure en le cherchant sans accès à sa trajectoire, à côté de contrôles soumis aux mêmes sélections. La distance de détection ne détermine pas le périhélie. Un classement comme sédnoïde exige une orbite suffisamment contrainte.

Les données publiques ZTF sont accessibles via [IRSA](https://irsa.ipac.caltech.edu/Missions/ztf.html). Les positions et l’identification des expositions doivent être vérifiées à chaque extraction.
