#include <qec/qec.hpp>
#include <iostream>
int main(){using namespace qec;
    StabilizerCode code{{PauliString{"ZZI"},PauliString{"IZZ"}}};
    PauliString error{"IXI"}; auto s=code.syndrome(error);
    std::cout<<"Qubits physiques : "<<code.qubit_count()<<'\n'
             <<"Qubits logiques  : "<<code.logical_qubit_count()<<'\n'
             <<"Dimension        : "<<code.code_dimension()<<'\n'
             <<"Syndrome de IXI  : ";for(auto b:s)std::cout<<int(b);std::cout<<'\n';
    LookupDecoder decoder{code};decoder.add_candidate(PauliString{"III"});decoder.add_candidate(PauliString{"IXI"});
    if(auto residual=decoder.correct(error))std::cout<<"Erreur residuelle : "<<residual->to_string()<<'\n';
}
