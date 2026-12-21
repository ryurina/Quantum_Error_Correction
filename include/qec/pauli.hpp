#pragma once

#include <cstddef>
#include <string>
#include <string_view>
#include <vector>

namespace qec {

// Les quatre opérateurs de Pauli, avec la convention du cours.
enum class Pauli {
    I, X, Y, Z
};

// Une phase globale c = i^exponent, où exponent est compris modulo 4.
// 0 -> +1, 1 -> +i, 2 -> -1, 3 -> -i.
class Phase {
public:
    explicit Phase(int exponent = 0);

    [[nodiscard]] int exponent() const noexcept;
    [[nodiscard]] std::string to_string() const;

    Phase& operator*=(const Phase& other) noexcept;

private:
    int exponent_;
};

[[nodiscard]] Phase operator*(Phase lhs, const Phase& rhs) noexcept;
[[nodiscard]] std::string to_string(Pauli pauli);

// Produit de deux opérateurs de Pauli à un qubit.
// Le résultat contient l'opérateur et la phase générée.
struct PauliProduct {
    Phase phase;
    Pauli pauli;
};

[[nodiscard]] PauliProduct multiply(Pauli lhs, Pauli rhs);

// Un produit tensoriel de Pauli : par exemple XIZ.
// La phase est globale et n'est pas répétée dans la chaîne.
class PauliString {
public:
    explicit PauliString(std::string_view symbols);

    [[nodiscard]] std::size_t size() const noexcept;
    [[nodiscard]] std::size_t weight() const noexcept;
    [[nodiscard]] const std::vector<Pauli>& operators() const noexcept;
    [[nodiscard]] Phase phase() const noexcept;
    [[nodiscard]] std::string to_string() const;

    // Composition : lhs * rhs. Les deux chaînes doivent avoir la même taille.
    PauliString& operator*=(const PauliString& rhs);

private:
    std::vector<Pauli> operators_;
    Phase phase_{};
};

[[nodiscard]] PauliString operator*(PauliString lhs, const PauliString& rhs);

} // namespace qec
