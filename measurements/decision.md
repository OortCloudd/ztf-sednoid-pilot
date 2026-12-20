# Où consacrer le prochain calcul ?

[Comparaison des moteurs, essai VP113 et prochaine expérience](moteurs.md)

**Garder le pilote localisé.** La méthode des paires a retrouvé 20 des 58 objets couverts à r = 22 et aucun des 58 à r = 22,5. Le test sur les cartes complètes échoue au critère d’extension. Pour une nouvelle expérience, privilégier l’accumulation sur les cartes à 2,024″ par pixel, en amont de la sélection, dans des fenêtres déclarées à l’avance. Garder la méthode par paires pour les objets brillants et le regroupement spatial 2×2 comme témoin du coût et de la sensibilité. [Résultats détaillés](blind.md)

Le mot « paire » peut décrire deux quadrants voisins, ou deux pics séparés dans le temps. Le 2×2 désigne encore une autre opération, la somme d’un carré de quatre pixels voisins dans la branche d’accumulation temporelle. On ne peut pas attribuer le résultat du détecteur par paires au seul regroupement de pixels.

## Choisir le ciel

Les simulations de [couverture géométrique](https://github.com/OortCloudd/ztf-sednoid-pilot/pull/1) servent à choisir des observations. Elles ne prédisent pas la densité de sédnoïdes. Sur 109 paires de quadrants comparées, 79 ont leurs deux centres à moins de 10° du plan galactique.

| Ordre | Quadrants | Rôle et limite |
|---|---|---|
| 1 | 612 C02 Q1 et Q2 | Développement près de l’écliptique et du plan galactique. Bonne répartition des poses entre les nuits. |
| 2 | 613 C06 Q3 et Q4 | Refaire les essais dans un environnement différent. Le poids d’une seule nuit est plus élevé. |
| 3 | 612 C05 Q3 et C06 Q4 | Test du classement sur un autre groupe de détecteurs après gel des paramètres. La photométrie agrégée de ce groupe a déjà été examinée. Utiliser de nouvelles injections tenues secrètes pour confirmer la méthode. |
| Contrôle | 562 C11 Q2 | Vérifier la sensibilité au retrait d’une nuit particulièrement dense avant d’engager un balayage. |

Le choix vise une zone où les biais de sélection méritent d’être mesurés. [Shankman et al.](https://arxiv.org/abs/1706.05348) montrent comment les champs et les saisons observés influencent les orbites détectables. Une recherche ZTF de Planète Neuf couvrait déjà une partie du plan galactique, avec une efficacité annoncée à V proche de 20,5 pour ses propres hypothèses orbitales ([Brown et Batygin](https://arxiv.org/abs/2110.13117)). Une étude Pan-STARRS1 souligne l’intérêt de la jonction du plan galactique nord et de l’écliptique dans ce modèle ([Brown et al.](https://arxiv.org/abs/2401.17977)). Ces travaux ne garantissent ni l’absence de recherches antérieures, ni une concentration de sédnoïdes sur ces détecteurs, ni une limite à r = 23,5.

Une détection à 120 UA ne détermine pas le périhélie. L’étude de [2023 KQ14](https://www.nature.com/articles/s41550-025-02595-7) illustre le rôle de la détermination orbitale dans l’identification d’un sédnoïde.

## Critère d’extension proposé

- Chercher à l’aveugle 20 sources par cellule, aux distances de 90, 120 et 150 UA et aux magnitudes r = 22, 22,5, 23 et 23,5. Répartir les injections en petits lots pour contrôler la concurrence pour les places du classement. Distinguer les cas hors support et prévoir une marge aux bornes de distance.
- Exiger au moins 50 % de récupération à r = 22,5 sur deux distances, dont une à 120 UA ou davantage. Comparer les deux pas sur la même surface et borner le contrôle inversé à une famille au plus par paire sur le même domaine exploré. Comptabiliser tous les essais, y compris toutes les tuiles. Rapporter l’incertitude et confirmer sur les détecteurs réservés avant une campagne.
- Mesurer le rendement par heure de calcul à 120 et 150 UA. Conserver r = 23 et 23,5 comme objectifs exploratoires. Un score à position connue ne valide aucune de ces profondeurs.
- Geler les orbites candidates avant le contrôle sur les nuits réservées. Vérifier ensuite les images natives, les résidus de soustraction et les éphémérides des objets connus. Des observations indépendantes restent nécessaires pour une découverte.

Sur la seule référence par paires, les intervalles de Wilson à 95 % pour la proportion à r = 22,5 vont de 0 à 16,8 % à 90 et 120 UA, et de 0 à 16,1 % à 150 UA. Ces repères binomiaux supposent des essais indépendants. Les mêmes images et les plafonds communs rendent cette hypothèse imparfaite. Ils ne décrivent pas une limite sur la population céleste.
