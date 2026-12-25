#include <qec/qec.hpp>
#include <qec/noise.hpp>
#include <random>
#include <cassert>
#include <cmath>
#include <iostream>
int main(){using namespace qec;
    auto xz=multiply(Pauli::X,Pauli::Z);assert(xz.pauli==Pauli::Y&&xz.phase.exponent()==1);
    auto xy=multiply(Pauli::X,Pauli::Y);assert(xy.pauli==Pauli::Z&&xy.phase.exponent()==3);
    assert(PauliString{"XIZ"}.weight()==2);
    assert(!PauliString{"XII"}.commutes_with(PauliString{"ZII"}));
    BinaryMatrix m{{{1,1,0},{1,0,1}}};assert(m.rank()==2);assert(m.multiply({1,0,1})==BinaryVector({1,0}));
    StabilizerCode code{{PauliString{"ZZI"},PauliString{"IZZ"}}};
    assert(code.logical_qubit_count()==1&&code.code_dimension()==2);
    assert(code.syndrome(PauliString{"IXI"})==BinaryVector({1,1}));
    assert(code.syndrome_binary(PauliString{"IXI"})==BinaryVector({1,1}));
    PauliGroup group{3}; assert(group.contains(PauliString{"XIZ"}));
    assert(code.syndrome(PauliString{"IZZ"})==BinaryVector({0,0}));
    assert(code.is_stabilizer(PauliString{"IZZ"}));assert(!code.is_stabilizer(PauliString{"ZII"}));
    assert(pauli_from_binary(pauli_to_binary(PauliString{"ZXY"})).symbols()=="ZXY");
    assert(code.course_distance()==1);
    QuantumState zero{{{1,0},{0,0}}};auto one=zero.apply(PauliString{"X"});
    assert(std::abs(one.amplitudes()[1]-std::complex<double>{1,0})<1e-10);
    auto yzero=zero.apply(PauliString{"Y"});assert(std::abs(yzero.amplitudes()[1]-std::complex<double>{0,-1})<1e-10);
    LookupDecoder d{code};d.add_candidate(PauliString{"III"});d.add_candidate(PauliString{"IXI"});
    auto residual=d.correct(PauliString{"IXI"});assert(residual&&residual->symbols()=="III");
    PauliChannel channel{0.05,0.0,0.0};
    std::mt19937_64 rng_a{1234},rng_b{1234};
    assert(channel.sample(5,rng_a).symbols()==channel.sample(5,rng_b).symbols());
    LookupDecoder d2{code};
    d2.add_candidate(PauliString{"III"});
    d2.add_candidate(PauliString{"XII"});
    d2.add_candidate(PauliString{"IXI"});
    d2.add_candidate(PauliString{"IIX"});
    MonteCarloSimulator sim{code,d2,channel};
    const auto stats=sim.run(2000,99);
    assert(stats.trials==2000);
    assert(stats.corrected+stats.failed+stats.undecoded==stats.trials);
    assert(stats.undecoded==0);
    bool bad_channel=false;
    try { PauliChannel{0.7,0.2,0.2}.validate(); }
    catch(const std::invalid_argument&) { bad_channel=true; }
    assert(bad_channel);
    std::cout<<"Tous les tests QEC sont passes.\n";
}
