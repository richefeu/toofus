# Révision générale de toofus (décembre 2026)

Ce document décrit les changements faits, explique la macro `TOOFUS_LEGACY_NUMERICS`
et garde la liste des [points à trancher](#4-points-à-trancher-plus-tard).

## 1. À savoir avant de mettre à jour une application

- **Tout recompiler.** Les types `vec2`, `vec3`, `mat4`, `mat9`, `quat`, `AABB` et `OBB` sont devenus
  « trivially copyable » : le compilateur les passe autrement aux fonctions. Ne pas mélanger d'anciens `.o`
  (ou `.a`) avec les nouveaux headers.
- **Des résultats numériques peuvent changer**, parce que des calculs faux ont été corrigés (voir § 2).
- Les projets CMake qui récupèrent toofus avec `GIT_TAG main` recevront ces changements dès le push.
- Les noms, les signatures et les membres publics sont conservés (des `const` ont été ajoutés).

Changements de comportement qui **ne dépendent pas** de la macro :

| Où | Avant | Maintenant |
|---|---|---|
| `AABB::getRadius`, `AABB_2D::getRadius` | moitié de la bonne valeur | rayon de la sphère (du cercle) englobante |
| `linkCells::add_body(i, pos)` (sans taille), corps hors de la boîte | accès mémoire invalide possible | rangé dans `oversized_bodies` |
| `linkCells`, 1 ou 2 cellules par côté | paires trouvées plusieurs fois | chaque paire une seule fois |
| `nanoExprParser` (version 1) | `parse` renvoyait toujours `false` | `true` si l'expression est correcte ; `false` sinon (dont variable inconnue) |
| `kwParser`, `kwParser2` | dernier mot-clé ignoré sans retour à la ligne final | exécuté |
| `ElementSelector`, lecture de `ALL` | devenait `NONE` | `ALL` fonctionne |
| `DenseLinearSolver::solve_Gauss_Pivoting`, matrice singulière | solution fausse | renvoie `false`, `x` inchangé |
| `histo` | le maximum pouvait être perdu | compté dans la dernière classe |
| `LSfit`, nom de fonction inconnu | plantage | exception `std::out_of_range` |
| `config_json`, `true`/`false`/`null`/tableaux | erreur obscure | `std::invalid_argument` explicite |

`linkCells` reste **périodique par défaut** (Rockable en dépend). L'option `NON_PERIODIC_LINKCELLS` enlève la
périodicité.

## 2. La macro `TOOFUS_LEGACY_NUMERICS`

### À quoi elle sert

Certains calculs étaient faux. Ils sont corrigés par défaut, mais les corriger change les résultats des
simulations. La macro remet les **anciens calculs**, pour :

- reproduire à l'identique les résultats d'une étude ou d'un article ;
- savoir si un écart observé après la mise à jour vient de ces corrections.

Elle n'est pas faite pour un nouveau projet.

### Ce qu'elle rétablit

| Fonction | Ancien calcul (avec la macro) | Calcul corrigé (par défaut) |
|---|---|---|
| `quat::set_rot_matrix` | cas 2 (la fonction renvoie 2) : signe de `s` inversé, donc mauvaise rotation | rotation exacte dans les 4 cas |
| `quat::ddot` | partie scalaire : mauvais signe du terme en ω² | égale à la dérivée seconde exacte |
| `mat9::sym_eigen` | erreur relative jusqu'à ~1e-2, et matrices de très petites valeurs (~1e-16) non diagonalisées | erreur relative ~1e-15, à toute échelle |
| `mat4::sym_eigen` | ancien critère, dépendant de l'échelle | précis à toute échelle |
| `nanoExprParser2` (`^`) | même priorité que `*` : `2*3^2 = 36`, `2^3^2 = 64` | `2*3^2 = 18`, `2^3^2 = 512` |
| `nanoExprParser2`, variable inconnue | vaut 0, sans erreur | `parse` renvoie `false`, `getValue` donne NaN |
| `exprParser`, `nanoExprParser`, `nanoExprParser2` | `-2^2 = 4` | `-2^2 = -4`, comme Python et Fortran |
| `geoTool::inertiaDivMassTetrahedron` | produits d'inertie `+∫xy` | `-∫xy`, la convention habituelle |
| `histo::pdfNumBinsRange` | valeurs inférieures à `min` comptées dans la première classe | ignorées |
| `ElementSelector`, mode `GRID` | origine `GRID_X0`, `GRID_Y0` oubliée dans la position des lignes | lignes en `X0 + i*LX` et `Y0 + j*LY` |

Tout le reste (bugs mémoire, boucles infinies, voisins oubliés, § 1…) est corrigé **avec ou sans** la macro.

### Comment l'utiliser

La définir pour **toute** l'application, à la compilation :

```sh
g++ -DTOOFUS_LEGACY_NUMERICS ...
```

```cmake
target_compile_definitions(monAppli PRIVATE TOOFUS_LEGACY_NUMERICS)
```

> **Attention.** Ne pas la définir dans un seul `.cpp`. Les fonctions de toofus sont `inline` : si deux fichiers
> du même programme voient deux versions différentes, l'éditeur de liens en garde une au hasard, sans prévenir.

### Qui est concerné ?

- **Rockable et DLEM** utilisent `quat::ddot` pour intégrer les rotations. L'erreur porte sur un terme du second
  ordre en `dt` : l'effet attendu est petit, mais les trajectoires ne seront plus identiques bit à bit. Cet effet
  **n'a pas été mesuré** sur une vraie simulation.
- Les codes qui diagonalisent des tenseurs (contraintes, texture, inertie) verront leurs valeurs propres changer.
- **Code_MPM_2D** utilise `ElementSelector` : vérifier les commandes `GRID` dont l'origine n'est pas 0.

Pour comparer : lancer le même cas avec et sans la macro.

## 3. Changements faits

### Vecteurs, matrices, boîtes
- `quat`, `mat9`, `mat4` : corrections du § 2 ; `acos`/`asin` protégés contre les arrondis (donnaient NaN).
- `vec3` : division des vecteurs d'entiers (donnait 0), normalisation du vecteur nul, `operator<` pour
  `std::map` (les convertisseurs STL de Rockable ne compilaient plus avec une libc++ récente).
- `AABB` : nuage de points vide accepté.
- `OBB_2D::intersects` : rejet rapide par les cercles circonscrits (mêmes réponses).

### Recherche de voisins
- `linkCells`, `linkCells2D` : copie correcte, `init()` vide les cellules, plus de doublons.
- `quadtree`, `octree` : mémoire libérée, copie profonde, points confondus (récursion infinie).
- `AABB_2D_quadtree`, `OBB_2D_quadtree` : des objets étaient perdus.
- `OBBtree` : copie, déplacement et `reset` sans double libération.
- `PeriodicNearestNeighbors` : points sur le bord de la cellule.
- `SweepAndPrune_2D/3D` : liste active élaguée.

### Remplissages
- `geoPack2D/3D` : plus de chevauchement à travers les bords périodiques ; la première sphère est au centre même si
  la boîte n'est pas à l'origine.

### Algèbre, ajustements, statistiques
- `sparseLinearSolver` : valeurs dans n'importe quel ordre, doublons sommés.
- `denseLinearSolver` : matrices singulières ; gradient conjugué quand `x` est déjà solution (NaN).
- `polyreg` : vrai pivot, plus de `pow`.
- `cubicSpline`, `histo` : données vides ou trop courtes ; boucle infinie de `pdfMaxPerBin_minWidth` avec
  `minWidth = 0`.
- `fitCDF` : `C(q)` donnait NaN pour q proche de 1.
- `fittingTools` : fonctions cherchées par leur nom (et non par l'adresse de la chaîne) ; objet réutilisable.
- `transitFunc` : plus de dépassement (NaN).

### Lecture, analyse, fichiers
- `nanoExprParser` : analyse réécrite (boucle infinie sur `2*`, `sqrt(2+2)` faux).
- `nanoExprParser2`, `exprParser` : constantes nombreuses, expressions très longues (débordement de pile).
- `config_json` : exposants, grands entiers, réels sauvés avec toute leur précision.
- `ioDataTable`, `nextToken`, `stringManip`, `ppm`, `stlmesh` : séparateurs, lignes vides, fins de fichier, fichiers
  tronqués ; `stlmesh` garde l'orientation des triangles.
- `fileTool_cpp20` : nom sans extension ; garde d'inclusion différente de celle de `fileTool.hpp` (le second header
  inclus était ignoré en silence).

### Divers
- `Tempo`, `DataTable`, `kwParser2` : copie et `clear()`.
- `ColorTable`, `svgPlot`, `svgtools`, `termMenu`, `termPrompt`, `stackTracer`, `stickBeam`, `message`,
  `PIDServoControl`, `consoleProgressBar`, `triangulatePolygon` : cas limites (tailles nulles, fin d'entrée, fuites…).
- `svgPlot::adjustRangeAndInterval` : l'axe pouvait s'arrêter avant la fin des données.
- `NeuralNetwork`, `DeepNeuralNetwork`, `fittingTools`, `fitCDF`, `periodicTools2D` : inclusion possible dans
  plusieurs `.cpp` (en C++17 pour `DeepNeuralNetwork` et `fittingTools`).
- `main()` d'exemple désactivés par `#if 0` : `sparseLinearSolver`, `functionDispather`, `model_functions`,
  `vectorPolarPlot`, `gitTools`, `OBB_2D_quadtree`, `SweepAndPrune_2D/3D`.

### Vitesse

Mesures sur Mac ARM, `-O3`, avant / après :

| Fonction | Gain |
|---|---|
| `polyreg` (degré 5) | × 27 |
| `SweepAndPrune_3D` | × 27 |
| `linkCells`, initialisation | × 5 |
| `OBB_2D::intersects` | × 4,6 |
| copie de `std::vector<mat9r>` | × 1,4 |
| `PeriodicNearestNeighbors` | × 1,2 |
| `linkCells`, remplissage | **environ 20 % plus lent** (vérifie que les corps sont dans la boîte) |

Le reste est à peu près inchangé.

### Fichiers volontairement non modifiés
- Dérivés de code tiers : `powell_nr3`, `nr3_things`, `delaunay2D`, `KStest`, `Levenberg-Marquardt`, `profiler`.
- Répertoires tiers : `tabulate`, `nano-confedit`, `weighted_voro2D`, `visualbase`, `seeSpheres`, `toofus-gate`,
  doctest, catch, tclap…

### Tests

```sh
cd doctests && make run
```

De 97 à 206 cas de test, plus 5 pour `TOOFUS_LEGACY_NUMERICS` (`doctests/legacy/`, programme séparé car la macro
doit être la même partout). Les tests exécutent environ 79 % des lignes des headers testés. Vérifiés avec clang, GCC 16 et les « sanitizers » mémoire et comportement indéfini.

Sans test : `glTools` et `glutTools` (OpenGL), `fmtLogger`, `profiler`, `TermMenu` dans un vrai terminal,
`delaunay2D`, `Levenberg-Marquardt`.

Les applications ont seulement été **compilées** (vérification de syntaxe) avec les nouveaux headers, pas exécutées.

## 4. Points à trancher plus tard

- [ ] `DeepNeuralNetwork.hpp` et `delaunay2D.hpp` avant C++17 : utilisables dans un seul `.cpp`.

## 5. Fonctions achevées ensuite

- `histo::pdfSpline` (elle était en commentaire) : densité lissée, jamais négative. `histo::entropyFisher` : information
  de Fisher (1/σ² pour une gaussienne) ; elle renvoyait toujours 0.
- `NeuralNetwork::backQuery` : recherche des entrées qui donnent les sorties voulues ; renvoie l'écart restant.
  `invBinary` est aussi corrigée.
- `vectorPolarPlot` : le tracé change. La densité est maintenant une série de Fourier sur le tour complet ;
  `polyDegree` est l'ordre de cette série. Échelle automatique ; `getAngles()` et `getPdf()` ajoutés.
- `proximitySearch/AABB_3D_octree.hpp` et `OBB_3D_octree.hpp` : réécrits (ils ne compilaient pas).
- `linkCells` : `HALF_CONNECTED_LINKCELLS` fonctionne (elle était ignorée). Même résultat, 1,3 à 2 fois plus vite avec un
  test de distance, 1,05 à 1,5 fois avec un test d'OBB (un seul thread). Attention : `if (j <= i) continue;` perd alors
  des paires. `forEachCandidatePair` parcourt les paires correctement quelles que soient les options.
- Réseaux de neurones : l'apprentissage suit maintenant le vrai gradient (vérifié par différences finies pour toutes les
  activations). **Les résultats d'un apprentissage changent** ; un réseau déjà enregistré donne les mêmes réponses.
  - Les dérivées sont toutes des fonctions de la valeur *déjà activée* (`dTanh`, `dBinary`, `dReLU` ; `"tanh"`,
    `"sigmoid"`, `"ELU"`, `"ReLU"` de `DANN`). C'est aussi ce que doivent respecter les fonctions de l'utilisateur.
  - `NeuralNetwork::train` : l'erreur de la couche cachée utilise les poids d'avant la correction, et tient compte de la
    dérivée de la couche de sortie (elle était oubliée : les pas sont plus petits, `learnRate` est peut-être à revoir).
  - `NeuralNetwork` : les poids et les biais initiaux étaient tirés avec la même suite de nombres, identique pour tous les
    réseaux. Ils dépendent maintenant de `srand`. `save` garde tous les chiffres ; un fichier illisible est signalé.
  - `DANN` : `"softmax"` refaite (avec l'entropie croisée) ; paramètre de `"ELU"` à 1 par défaut (0 donnait `"ReLU"`) ;
    un nom d'activation inconnu est signalé et ignoré.
- `PeriodicNearestNeighbors::getNeighbors(dmax)` ne manque plus de voisins quand `dmax > 1/gridSize`.
- `ColorTable` a son propre générateur : `rand()` de l'application n'est plus modifié. **Les couleurs aléatoires changent**
  (deux couleurs successives sont maintenant vraiment différentes), et un programme qui profitait sans le savoir du
  `srand(1234)` aura d'autres tirages. Plus de boucle infinie si `distmax` est trop grand.
- `fileTool::GetFileExt("/a.b/fichier")` renvoie une chaîne vide.
- `delaunay2D.hpp` compile seul, et peut être inclus dans plusieurs `.cpp` (C++17).
- `profiler.hpp` : la partie MPI fonctionne (min, moyenne et max sur les processus). La durée de `root` n'était pas
  initialisée.
- Les choix de comportement en attente sont faits : voir le tableau du § 2 (la macro redonne les anciens calculs).
- `kwParser2::addKw` remplace un mot-clé déjà défini.
- `catch_unit_tests/` est supprimé : ses tests étaient déjà dans `doctests/` (les deux qui manquaient, sur `AABB`, ont été
  ajoutés). `catch.hpp` reste disponible dans l'historique de git.
- GitHub lance les tests et compile les exemples à chaque push (`.github/workflows/tests.yml`).

## 6. Après la version `v2026.12`

- `DANN::save` et `DANN::load` : enregistrer un réseau entraîné, et le relire dans un autre programme. `load` règle aussi
  les fonctions d'activation, qui sont communes à tous les réseaux du programme.
- `examples/Makefile` compile tous les exemples.
- `kwParser` affiche un avertissement avec le mot-clé quand une valeur est illisible. La lecture est la même qu'avant :
  elle s'arrête là, et la suite est ignorée.
- `message.hpp` : `resetBold()` envoie le bon code (22) ; `HumanReadableSeconds` accepte une durée négative.
- Statuts revus d'après les tests et l'usage : `Compliance`, `Properties`, `fastSort3`, `linreg`, `fileTool`, `Tempo`, `Rigidity`, `transformation`, `common`, `OBBtree`,
  `kwParser`, `message` passent en `STABLE` ; 41 headers passent de `DRAFT` à `EXPERIMENTAL`, ainsi que `proximitySearch/linkCells2D.hpp`.
