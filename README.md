# Prairies et pâturages secs du Jura : 2000 et 2025

Script d'analyse du travail de Master de Loris Lachat (Université de Neuchâtel, Laboratoire d'écologie fonctionnelle, 2026) :
Évolution floristique des prairies et pâturages secs (PPS) du canton du Jura : analyse comparative des relevés historiques et actuels en vue d’un protocole de suivi écologique.

## Contenu

- `Lachat_Loris_MasterThesis_PPS_2026.R` : script d'analyse complet (version 10.1).
- `data/` : données au format CSV (UTF-8) et `dictionnaire_colonnes.csv`, qui donne le nom d'origine et le type de chaque colonne.
- `figures/` et `resultats/` : créés par le script.

## Utilisation

Ouvrir R (4.4.1) à la racine du dépôt, puis :

```r
source("Lachat_Loris_MasterThesis_PPS_2026.R")
```

Packages : voir la section 14 du script (`sessioninfo::session_info()`) pour la liste complète des packages et de leurs versions.

## Sources des données

- Relevés historiques (2000-2002) : inventaire fédéral des prairies et pâturages secs, export Info Flora.
- Relevés de végétation et analyses de sol (2025) : L. Lachat.
- Valeurs indicatrices : Flora Indicativa (Landolt et al., 2010).
