#include "qec/noise.hpp"
#include <iomanip>
#include <iostream>

int main() {
    using namespace qec;

    // Code répétitif à trois qubits : les erreurs X sur un seul qubit
    // sont corrigées par cette table de décodage.
    StabilizerCode code{{PauliString{"ZZI"}, PauliString{"IZZ"}}};
    LookupDecoder decoder{code};
    decoder.add_candidate(PauliString{"III"});
    decoder.add_candidate(PauliString{"XII"});
    decoder.add_candidate(PauliString{"IXI"});
    decoder.add_candidate(PauliString{"IIX"});

    PauliChannel bit_flip{0.05, 0.0, 0.0};
    MonteCarloSimulator simulator{code, decoder, bit_flip};
    const auto result = simulator.run(100000, 20261225);

    std::cout << "Essais             : " << result.trials << '\n'
              << "Corriges           : " << result.corrected << '\n'
              << "Echecs logiques    : " << result.failed << '\n'
              << "Syndromes inconnus : " << result.undecoded << '\n'
              << std::fixed << std::setprecision(4)
              << "Taux d'echec       : " << result.logical_failure_rate() << '\n'
              << "Couverture decodeur: " << result.decode_coverage() << '\n';
}
