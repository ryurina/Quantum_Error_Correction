# QEC C++20 — première étape

Bibliothèque pédagogique de codes correcteurs d'erreurs quantiques, basée sur le cours fourni.

## Étape 1 : opérateurs de Pauli

Cette version implémente :
- I, X, Y, Z ;
- les phases globales `+1`, `+i`, `-1`, `-i` ;
- le produit de deux opérateurs ;
- une chaîne de Pauli (ex. `XIZ`) ;
- le poids d'une erreur.

**Convention importante :** le cours définit `Y = [[0, i], [-i, 0]]`, donc
`XZ = +iY`, `XY = -iZ` et `YZ = -iX`. Cette convention est respectée ici.

## Compilation

```bash
cmake -S . -B build
cmake --build build
ctest --test-dir build --output-on-failure
```

## Exemple

```bash
./build/qec_example
```
