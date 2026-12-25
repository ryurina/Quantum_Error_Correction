#pragma once

#include "qec/qec.hpp"
#include <cstddef>
#include <random>
#include <stdexcept>
#include <vector>

namespace qec {

// Canal de Pauli indépendant : p_x, p_y, p_z sont les probabilités
// d'appliquer X, Y ou Z à chaque qubit. Le reste correspond à I.
struct PauliChannel {
    double p_x{};
    double p_y{};
    double p_z{};

    void validate() const {
        if (p_x < 0.0 || p_y < 0.0 || p_z < 0.0 ||
            p_x + p_y + p_z > 1.0)
            throw std::invalid_argument("Probabilites invalides pour le canal de Pauli");
    }

    [[nodiscard]] PauliString sample(std::size_t qubits, std::mt19937_64& rng) const {
        validate();
        if (qubits == 0) throw std::invalid_argument("Le nombre de qubits doit etre positif");
        std::discrete_distribution<int> distribution{
            1.0 - p_x - p_y - p_z, p_x, p_y, p_z
        };
        std::vector<Pauli> operators;
        operators.reserve(qubits);
        for (std::size_t i = 0; i < qubits; ++i) {
            switch (distribution(rng)) {
                case 0: operators.push_back(Pauli::I); break;
                case 1: operators.push_back(Pauli::X); break;
                case 2: operators.push_back(Pauli::Y); break;
                default: operators.push_back(Pauli::Z); break;
            }
        }
        return PauliString{std::move(operators)};
    }
};

struct MonteCarloResult {
    std::size_t trials{};
    std::size_t corrected{};   // erreur résiduelle dans le stabilisateur
    std::size_t failed{};      // décodage effectué, mais erreur logique résiduelle
    std::size_t undecoded{};   // aucun candidat pour le syndrome

    [[nodiscard]] double logical_failure_rate() const noexcept {
        return trials == 0 ? 0.0 : static_cast<double>(failed) / static_cast<double>(trials);
    }
    [[nodiscard]] double decode_coverage() const noexcept {
        return trials == 0 ? 0.0 : static_cast<double>(corrected + failed) / static_cast<double>(trials);
    }
};

// Simulation Monte-Carlo d'un canal de Pauli suivi d'un décodeur par table.
class MonteCarloSimulator {
public:
    MonteCarloSimulator(const StabilizerCode& code,
                        const LookupDecoder& decoder,
                        PauliChannel channel)
        : code_(&code), decoder_(&decoder), channel_(channel) {
        channel_.validate();
    }

    [[nodiscard]] MonteCarloResult run(std::size_t trials, std::uint64_t seed = 0) const {
        std::mt19937_64 rng{seed};
        MonteCarloResult result;
        result.trials = trials;
        for (std::size_t i = 0; i < trials; ++i) {
            const auto error = channel_.sample(code_->qubit_count(), rng);
            const auto residual = decoder_->correct(error);
            if (!residual) {
                ++result.undecoded;
            } else if (code_->is_stabilizer(*residual)) {
                ++result.corrected;
            } else {
                ++result.failed;
            }
        }
        return result;
    }

private:
    const StabilizerCode* code_;
    const LookupDecoder* decoder_;
    PauliChannel channel_;
};

} // namespace qec
