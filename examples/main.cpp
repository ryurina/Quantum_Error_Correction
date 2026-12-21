#include "qec/pauli.hpp"

#include <iostream>

int main() {
    const qec::PauliString error{"XIZ"};
    const qec::PauliString stabilizer{"ZZI"};

    std::cout << "Erreur : " << error.to_string() << '\n';
    std::cout << "Poids  : " << error.weight() << '\n';

    const auto product = error * stabilizer;
    std::cout << "Produit erreur * stabilisateur : "
              << product.to_string() << '\n';
}
