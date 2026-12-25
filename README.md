# QEC C++20 — version 1.1.0

Bibliothèque pédagogique header-only, C++20 standard et sans dépendance externe.

## Modules
- `Pauli`, `Phase`, `PauliString`, `PauliGroup` : opérateurs, phases, produits, poids et commutation.
- `QuantumState` : vecteur d'amplitudes complexes, norme, normalisation et action de Pauli.
- `BinaryMatrix` : calculs sur GF(2), rang, transposée et produit matrice-vecteur.
- `pauli_to_binary` / `pauli_from_binary` : conversion Pauli-binaire.
- `StabilizerCode` : validation des générateurs, matrice `H=(Hz|Hx)`, syndrome et stabilisateur.
- `LookupDecoder` : décodage par table de candidats.
- `PauliChannel` : canal de Pauli indépendant par qubit.
- `MonteCarloSimulator` : estimation empirique du taux d'échec logique.

## Convention de Pauli du cours
Le cours définit `Y=[[0,i],[-i,0]]`, donc `XZ=+iY`, `XY=-iZ`, `YZ=-iX` et `ZY=+iX`.

## Compilation et tests
```bash
cmake -S . -B build
cmake --build build
ctest --test-dir build --output-on-failure
./build/qec_example
./build/qec_noise_simulation
```

## Statistiques Monte-Carlo
- `corrected` : erreur résiduelle dans le stabilisateur.
- `failed` : une erreur logique résiduelle subsiste après correction.
- `undecoded` : aucun candidat ne correspond au syndrome.
- `logical_failure_rate` : `failed / trials`.
- `decode_coverage` : fraction des essais pour lesquels un candidat a été proposé.

Les cas non décodés restent distincts et ne sont pas comptés comme des corrections réussies.

## Limites
Le décodeur est un décodeur par table, pas un maximum de vraisemblance automatique. Le canal suppose des erreurs indépendantes. La simulation d'état utilise une mémoire en `O(2^n)`. Les recherches exhaustives conviennent aux petits codes. Le calcul de distance quantique usuelle fondé sur `N(S)\\S` reste à implémenter.
