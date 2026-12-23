# QEC C++20 — bibliothèque pédagogique

Bibliothèque header-only, C++20 standard, sans dépendance externe.

## Modules inclus
- `Pauli`, `Phase`, `PauliString` : opérateurs, phases, composition, poids, commutation.
- `QuantumState` : état quantique en amplitudes complexes, norme, normalisation et application d'une erreur de Pauli.
- `BinaryMatrix` : matrices binaires, rang, transposée, produit modulo 2 et produit symplectique.
- `StabilizerCode` : validation des générateurs, paramètres `[n,k]`, dimension, rendement, matrice `H=(Hz|Hx)`, syndrome et appartenance au stabilisateur.
- `LookupDecoder` : décodage par table de candidats ordonnés et calcul de l'erreur résiduelle.

## Convention du cours
Le cours définit `Y=[[0,i],[-i,0]]`, d'où `XZ=+iY`, `XY=-iZ`, `YZ=-iX`. Cette convention est appliquée partout.

## Compilation
```bash
cmake -S . -B build
cmake --build build
ctest --test-dir build --output-on-failure
./build/qec_example
```

## Limites
Le décodeur est une table de candidats dont l'ordre représente la priorité probabiliste ; il ne construit pas lui-même un modèle de bruit. Le test d'appartenance au stabilisateur explore les combinaisons de générateurs et convient aux petits exemples. Les états sont stockés explicitement, avec une mémoire en O(2^n). Le calcul de distance est exhaustif et donc réservé aux petits n. Le décodeur ne réalise pas un maximum de vraisemblance probabiliste automatique : il utilise l'ordre des candidats donné par le programmeur. La définition de distance du polycopié (min du poids de E hors S) est reproduite littéralement ; elle ne doit pas être confondue avec la distance quantique usuelle min sur N(S)\S.
