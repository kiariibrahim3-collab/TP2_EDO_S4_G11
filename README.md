# TP2 — EDO — S4 — Groupe 11

## Groupe et contributions

| Membre | Badge | Identifiant GitHub | Contributions concrètes |
|---|---|---|---|
| Ali Abdraman Djiddo | 20240850 | À compléter | Programmation de Heun et RK4 |
| Kiari Goni CHETIMA Ibrahim | 20240855 | kiariibrahim3-collab | Dépôt GitHub, figures et CSV |
| SALISSOU KACHE DAOUDA Ibrahim | 20240862 | À compléter | Contrôles Q1/Q2 et vérification des calculs |

## Objectif

Comparer Euler, Heun et RK4 puis choisir une méthode et un pas pour un modèle thermique.

## Dépôt

- Lien du dépôt : https://github.com/kiariibrahim3-collab/TP2_EDO_S4_G11
- Le rapport déposé sur Moodle donne le lien du commit final. Le ZIP remis correspond à ce commit.

## Environnement et relance

- Version Scilab utilisée : Scilab 2024.0.0.
- Mettre `TP_02_Outils_EDO.sci` et `TP_02_Application_Etudiant.sce` dans le même dossier.
- Ouvrir ce dossier dans Scilab, puis lancer :

```scilab
exec("TP_02_Application_Etudiant.sce", -1);
```

- Aucune dépendance ajoutée. Les sorties (2 CSV et 2 figures) sont écrites dans le même dossier que le script.
- Les résultats de Q1, Q2 et Q5 à Q10 s'affichent dans la console Scilab.

## Vérifications effectuées

- Q1 (un pas, `y'=-2y`, `h=0,1`) : Euler 0,8 ; Heun 0,82 ; RK4 0,8187333. Coûts 1, 2 et 4.
- Q2 (`y'=1`, `N=10`) : les trois méthodes donnent `2+t` (écart 8,9e-16), avec 11 valeurs,
  `t0=0`, `tN=1` et des coûts 10, 20, 40.
- Test du temps (`y'=t`, `h=0,2`) : Euler 0, Heun 0,02, RK4 0,02.
- Le script s'arrête avec un message d'erreur si un de ces contrôles échoue.
- Dans `TP2_convergence.csv`, `p = NaN` sur la ligne N=80 est normal : il n'y a pas de ligne suivante.
- La colonne `stable` vaut 0 quand |R| ≥ 1 (cas N=5 pour les trois méthodes).
  La colonne `ordre_interpretable` vaut 0 dans ce cas : le nombre calculé n'est pas un ordre.

## Fichiers et résultats

| Fichier | Rôle |
|---|---|
| `TP_02_Outils_EDO.sci` | Solveur commun (Euler du kit, Heun et RK4 complétés) |
| `TP_02_Application_Etudiant.sce` | Contrôles, convergence, stabilité, application thermique, CSV et figures |
| `TP2_methodes.csv` | Correspondance methode_id : 1=euler, 2=heun, 3=rk4 |
| `TP2_convergence.csv` | Q3 : méthode, N, h, Emax, nombre d'évaluations, ordre, diagnostic |
| `TP2_fig1_convergence.png` | Q4 : erreur en fonction de h (log-log), calculs instables marqués |
| `TP2_fig2_stabilite.png` | Q6 : trajectoires pour h = 0,2 et h = 0,1 |

## Synthèse et limites

- Ordres observés : environ 1 (Euler), 2 (Heun), 4 (RK4).
- À 400 évaluations, RK4 est le plus précis. Avec h = 0,2, les trois méthodes sont instables.
- Choix thermique : RK4 avec h = 100 s (erreur 0,071 °C aux nœuds, 40 évaluations).
- Une erreur de 2 W/K sur H change la température jusqu'à 2,5 °C : bien plus que l'erreur numérique.
- Le modèle suppose une température uniforme et P, H, θa constants.
- Détails dans le rapport PDF (3 pages) déposé sur Moodle.

## Sources et aides

Sujet et kit du TP2. Euler et la structure du solveur viennent du kit ; Heun, RK4, les tests,
les CSV et les figures sont nos ajouts. Nous avons utilisé une IA pour nous aider à écrire le code
et le rapport LaTeX.
