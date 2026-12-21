#include "qec/pauli.hpp"

#include <array>
#include <stdexcept>

namespace qec {

Phase::Phase(int exponent) : exponent_((exponent % 4 + 4) % 4) {}

int Phase::exponent() const noexcept {
    return exponent_;
}

std::string Phase::to_string() const {
    switch (exponent_) {
        case 0: return "+1";
        case 1: return "+i";
        case 2: return "-1";
        default: return "-i";
    }
}

Phase& Phase::operator*=(const Phase& other) noexcept {
    exponent_ = (exponent_ + other.exponent_) % 4;
    return *this;
}

Phase operator*(Phase lhs, const Phase& rhs) noexcept {
    lhs *= rhs;
    return lhs;
}

std::string to_string(Pauli pauli) {
    switch (pauli) {
        case Pauli::I: return "I";
        case Pauli::X: return "X";
        case Pauli::Y: return "Y";
        case Pauli::Z: return "Z";
    }
    throw std::invalid_argument("Operateur de Pauli invalide");
}

PauliProduct multiply(Pauli lhs, Pauli rhs) {
    // Convention du cours : XZ = iY, XY = -iZ, YZ = -iX.
    using Result = PauliProduct;
    if (lhs == Pauli::I) return {Phase{0}, rhs};
    if (rhs == Pauli::I) return {Phase{0}, lhs};
    if (lhs == rhs) return {Phase{0}, Pauli::I};

    if (lhs == Pauli::X && rhs == Pauli::Y) return {Phase{3}, Pauli::Z};
    if (lhs == Pauli::Y && rhs == Pauli::X) return {Phase{1}, Pauli::Z};
    if (lhs == Pauli::X && rhs == Pauli::Z) return {Phase{1}, Pauli::Y};
    if (lhs == Pauli::Z && rhs == Pauli::X) return {Phase{3}, Pauli::Y};
    if (lhs == Pauli::Y && rhs == Pauli::Z) return {Phase{3}, Pauli::X};
    if (lhs == Pauli::Z && rhs == Pauli::Y) return {Phase{1}, Pauli::X};

    throw std::invalid_argument("Produit de Pauli non defini");
}

PauliString::PauliString(std::string_view symbols) {
    if (symbols.empty()) {
        throw std::invalid_argument("Une PauliString ne peut pas etre vide");
    }

    operators_.reserve(symbols.size());
    for (char symbol : symbols) {
        switch (symbol) {
            case 'I': operators_.push_back(Pauli::I); break;
            case 'X': operators_.push_back(Pauli::X); break;
            case 'Y': operators_.push_back(Pauli::Y); break;
            case 'Z': operators_.push_back(Pauli::Z); break;
            default:
                throw std::invalid_argument("Symbole invalide : utiliser I, X, Y ou Z");
        }
    }
}

std::size_t PauliString::size() const noexcept {
    return operators_.size();
}

std::size_t PauliString::weight() const noexcept {
    std::size_t result = 0;
    for (Pauli op : operators_) {
        if (op != Pauli::I) ++result;
    }
    return result;
}

const std::vector<Pauli>& PauliString::operators() const noexcept {
    return operators_;
}

Phase PauliString::phase() const noexcept {
    return phase_;
}

std::string PauliString::to_string() const {
    std::string result = phase_.to_string() + " ";
    for (Pauli op : operators_) result += qec::to_string(op);
    return result;
}

PauliString& PauliString::operator*=(const PauliString& rhs) {
    if (size() != rhs.size()) {
        throw std::invalid_argument("Les PauliString doivent avoir la meme taille");
    }

    for (std::size_t i = 0; i < size(); ++i) {
        const auto product = multiply(operators_[i], rhs.operators_[i]);
        phase_ *= product.phase;
        operators_[i] = product.pauli;
    }
    phase_ *= rhs.phase_;
    return *this;
}

PauliString operator*(PauliString lhs, const PauliString& rhs) {
    lhs *= rhs;
    return lhs;
}

} // namespace qec
