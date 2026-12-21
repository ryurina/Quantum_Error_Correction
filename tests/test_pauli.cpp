#include "qec/pauli.hpp"

#include <cassert>
#include <iostream>

int main() {
    using qec::Pauli;
    using qec::PauliString;

    // Vérification de la convention du cours.
    const auto xz = qec::multiply(Pauli::X, Pauli::Z);
    assert(xz.pauli == Pauli::Y);
    assert(xz.phase.exponent() == 1); // XZ = +iY

    const auto zx = qec::multiply(Pauli::Z, Pauli::X);
    assert(zx.pauli == Pauli::Y);
    assert(zx.phase.exponent() == 3); // ZX = -iY

    const PauliString a{"XIZ"};
    assert(a.size() == 3);
    assert(a.weight() == 2);

    const PauliString g1{"ZZI"};
    const PauliString g2{"ZIZ"};
    const auto product = g1 * g2;
    assert(product.to_string() == "+1 IZZ");

    std::cout << "Tous les tests Pauli sont passes.\n";
}
