#pragma once
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace qec {
enum class Pauli { I, X, Y, Z };

class Phase {
    int e_{};
public:
    explicit Phase(int e=0): e_((e%4+4)%4) {}
    [[nodiscard]] int exponent() const noexcept { return e_; }
    [[nodiscard]] std::string to_string() const {
        constexpr const char* names[]{"+1", "+i", "-1", "-i"}; return names[e_];
    }
    Phase& operator*=(Phase p) noexcept { e_=(e_+p.e_)%4; return *this; }
};
inline Phase operator*(Phase a, Phase b) noexcept { return a*=b; }
inline Phase inverse(Phase p) noexcept { return Phase{-p.exponent()}; }
inline std::string to_string(Pauli p) {
    switch(p) { case Pauli::I:return "I"; case Pauli::X:return "X"; case Pauli::Y:return "Y"; case Pauli::Z:return "Z"; }
    throw std::invalid_argument("Pauli invalide");
}
struct PauliProduct { Phase phase; Pauli pauli; };
// Convention du cours : Y=[[0,i],[-i,0]], donc XZ=+iY.
inline PauliProduct multiply(Pauli a, Pauli b) {
    if(a==Pauli::I) return {Phase{},b}; if(b==Pauli::I) return {Phase{},a};
    if(a==b) return {Phase{},Pauli::I};
    if(a==Pauli::X&&b==Pauli::Y) return {Phase{3},Pauli::Z};
    if(a==Pauli::Y&&b==Pauli::X) return {Phase{1},Pauli::Z};
    if(a==Pauli::X&&b==Pauli::Z) return {Phase{1},Pauli::Y};
    if(a==Pauli::Z&&b==Pauli::X) return {Phase{3},Pauli::Y};
    if(a==Pauli::Y&&b==Pauli::Z) return {Phase{3},Pauli::X};
    return {Phase{1},Pauli::X}; // ZY=+iX
}

class PauliString {
    std::vector<Pauli> ops_; Phase phase_{};
public:
    explicit PauliString(std::string_view s) {
        if(s.empty()) throw std::invalid_argument("Chaine Pauli vide");
        for(char c:s) { if(c=='I')ops_.push_back(Pauli::I); else if(c=='X')ops_.push_back(Pauli::X); else if(c=='Y')ops_.push_back(Pauli::Y); else if(c=='Z')ops_.push_back(Pauli::Z); else throw std::invalid_argument("Utiliser I, X, Y ou Z"); }
    }
    PauliString(std::vector<Pauli> ops, Phase p=Phase{}):ops_(std::move(ops)),phase_(p) { if(ops_.empty()) throw std::invalid_argument("Chaine Pauli vide"); }
    [[nodiscard]] std::size_t size() const noexcept{return ops_.size();}
    [[nodiscard]] std::size_t weight() const noexcept {return std::count_if(ops_.begin(),ops_.end(),[](Pauli p){return p!=Pauli::I;});}
    [[nodiscard]] const std::vector<Pauli>& operators() const noexcept{return ops_;}
    [[nodiscard]] Phase phase() const noexcept{return phase_;}
    [[nodiscard]] std::string symbols() const {std::string s;for(auto p:ops_)s+=qec::to_string(p);return s;}
    [[nodiscard]] std::string to_string() const{return phase_.to_string()+" "+symbols();}
    [[nodiscard]] PauliString adjoint() const{return PauliString{ops_,inverse(phase_)};}
    [[nodiscard]] bool commutes_with(const PauliString& b) const {
        if(size()!=b.size()) throw std::invalid_argument("Tailles differentes"); unsigned anti=0;
        for(std::size_t i=0;i<size();++i) if(ops_[i]!=Pauli::I&&b.ops_[i]!=Pauli::I&&ops_[i]!=b.ops_[i]) ++anti;
        return anti%2==0;
    }
    PauliString& operator*=(const PauliString& b) {
        if(size()!=b.size()) throw std::invalid_argument("Tailles differentes");
        for(std::size_t i=0;i<size();++i){auto p=multiply(ops_[i],b.ops_[i]);phase_*=p.phase;ops_[i]=p.pauli;} phase_*=b.phase_;return *this;
    }
};
inline PauliString operator*(PauliString a,const PauliString& b){return a*=b;}

// Groupe de Pauli sur n qubits : phases globales et produits tensoriels.
class PauliGroup {
    std::size_t n_{};
public:
    explicit PauliGroup(std::size_t n):n_(n){if(n==0)throw std::invalid_argument("n doit etre >= 1");}
    [[nodiscard]] std::size_t qubit_count()const noexcept{return n_;}
    [[nodiscard]] bool contains(const PauliString& p)const noexcept{return p.size()==n_;}
    [[nodiscard]] PauliString identity()const{return PauliString{std::string(n_,'I')};}
    [[nodiscard]] PauliString compose(const PauliString&a,const PauliString&b)const{
        if(!contains(a)||!contains(b))throw std::invalid_argument("Element hors de ce groupe de Pauli");
        return a*b;
    }
};

using BinaryVector=std::vector<std::uint8_t>;

// Isomorphisme du cours : I->00, X->01, Z->10, Y->11 ; ordre (Pz|Px).
inline BinaryVector pauli_to_binary(const PauliString& p) {
    BinaryVector v(2*p.size(),0);
    for(std::size_t i=0;i<p.size();++i) {
        const auto op=p.operators()[i];
        if(op==Pauli::Z||op==Pauli::Y) v[i]=1;
        if(op==Pauli::X||op==Pauli::Y) v[p.size()+i]=1;
    }
    return v;
}
inline PauliString pauli_from_binary(const BinaryVector& v) {
    if(v.empty()||v.size()%2) throw std::invalid_argument("Vecteur Pauli binaire de taille 2n requis");
    const std::size_t n=v.size()/2; std::vector<Pauli> ops; ops.reserve(n);
    for(std::size_t i=0;i<n;++i) {
        if(v[i]>1||v[n+i]>1) throw std::invalid_argument("Bits 0 ou 1 requis");
        const bool z=v[i],x=v[n+i];
        ops.push_back(z?(x?Pauli::Y:Pauli::Z):(x?Pauli::X:Pauli::I));
    }
    return PauliString{std::move(ops)};
}

class QuantumState {
public: using Amplitude=std::complex<double>;
private: std::vector<Amplitude> a_; std::size_t n_{};
public:
    explicit QuantumState(std::vector<Amplitude> a):a_(std::move(a)) {
        if(a_.empty()||(a_.size()&(a_.size()-1))) throw std::invalid_argument("Dimension = puissance de deux requise");
        for(std::size_t d=a_.size();d>1;d>>=1)++n_;
    }
    [[nodiscard]] std::size_t qubit_count()const noexcept{return n_;}
    [[nodiscard]] const std::vector<Amplitude>& amplitudes()const noexcept{return a_;}
    [[nodiscard]] double norm()const noexcept{double s=0;for(auto x:a_)s+=std::norm(x);return std::sqrt(s);}
    [[nodiscard]] bool is_normalized(double tol=1e-10)const noexcept{return std::abs(norm()-1)<tol;}
    void normalize(){double v=norm();if(v==0)throw std::domain_error("Vecteur nul");for(auto&x:a_)x/=v;}
    [[nodiscard]] QuantumState apply(const PauliString& p)const{
        if(p.size()!=n_)throw std::invalid_argument("Nombre de qubits incompatible");
        std::vector<Amplitude> out(a_.size()); const Amplitude global=std::pow(Amplitude{0,1},p.phase().exponent());
        for(std::size_t basis=0;basis<a_.size();++basis){std::size_t target=basis;Amplitude f=global;
            for(std::size_t q=0;q<n_;++q){std::size_t pos=n_-1-q;bool bit=(basis>>pos)&1U;
                switch(p.operators()[q]){case Pauli::I:break;case Pauli::X:target^=(std::size_t{1}<<pos);break;case Pauli::Z:if(bit)f=-f;break;case Pauli::Y:target^=(std::size_t{1}<<pos);f*=bit?Amplitude{0,1}:Amplitude{0,-1};break;}}
            out[target]+=f*a_[basis];}
        return QuantumState{std::move(out)};
    }
};

class BinaryMatrix {
    std::vector<BinaryVector> a_;std::size_t cols_{};
public:
    BinaryMatrix(std::size_t r,std::size_t c):a_(r,BinaryVector(c)),cols_(c){}
    explicit BinaryMatrix(std::vector<BinaryVector> rows):a_(std::move(rows)){if(!a_.empty())cols_=a_[0].size();for(auto&r:a_){if(r.size()!=cols_)throw std::invalid_argument("Matrice non rectangulaire");for(auto x:r)if(x>1)throw std::invalid_argument("Valeurs binaires requises");}}
    [[nodiscard]] std::size_t rows()const noexcept{return a_.size();} [[nodiscard]] std::size_t cols()const noexcept{return cols_;}
    [[nodiscard]] std::uint8_t at(std::size_t r,std::size_t c)const{return a_.at(r).at(c);}
    void set(std::size_t r,std::size_t c,std::uint8_t v){if(v>1)throw std::invalid_argument("Valeur binaire requise");a_.at(r).at(c)=v;}
    [[nodiscard]] const auto& data()const noexcept{return a_;}
    [[nodiscard]] BinaryMatrix transpose()const{BinaryMatrix t(cols_,rows());for(std::size_t i=0;i<rows();++i)for(std::size_t j=0;j<cols_;++j)t.set(j,i,a_[i][j]);return t;}
    [[nodiscard]] BinaryVector multiply(const BinaryVector&v)const{if(v.size()!=cols_)throw std::invalid_argument("Dimensions incompatibles");BinaryVector o(rows());for(std::size_t i=0;i<rows();++i)for(std::size_t j=0;j<cols_;++j)o[i]^=a_[i][j]&v[j];return o;}
    [[nodiscard]] std::size_t rank()const{auto m=a_;std::size_t pr=0;for(std::size_t c=0;c<cols_&&pr<rows();++c){std::size_t p=pr;while(p<rows()&&!m[p][c])++p;if(p==rows())continue;std::swap(m[p],m[pr]);for(std::size_t r=0;r<rows();++r)if(r!=pr&&m[r][c])for(std::size_t j=c;j<cols_;++j)m[r][j]^=m[pr][j];++pr;}return pr;}
};
inline std::uint8_t dot_mod2(const BinaryVector&a,const BinaryVector&b){if(a.size()!=b.size())throw std::invalid_argument("Dimensions incompatibles");std::uint8_t s=0;for(std::size_t i=0;i<a.size();++i)s^=a[i]&b[i];return s;}
inline std::uint8_t symplectic_product(const BinaryVector&u,const BinaryVector&v){if(u.size()!=v.size()||u.size()%2)throw std::invalid_argument("Taille 2n requise");std::size_t n=u.size()/2;std::uint8_t s=0;for(std::size_t i=0;i<n;++i)s^=(u[i]&v[n+i])^(u[n+i]&v[i]);return s;}

class StabilizerCode {
    std::vector<PauliString> gens_;std::size_t n_{};
    static BinaryVector binary(const PauliString&p){return pauli_to_binary(p);}
public:
    explicit StabilizerCode(std::vector<PauliString> g):gens_(std::move(g)){
        if(gens_.empty())throw std::invalid_argument("Au moins un generateur requis");n_=gens_[0].size();std::vector<BinaryVector> rows;
        for(auto&p:gens_){if(p.size()!=n_||p.phase().exponent()!=0)throw std::invalid_argument("Generateurs de taille identique et phase +1 requis");rows.push_back(binary(p));}
        for(std::size_t i=0;i<gens_.size();++i)for(std::size_t j=i+1;j<gens_.size();++j)if(!gens_[i].commutes_with(gens_[j]))throw std::invalid_argument("Generateurs non commutatifs");
        if(BinaryMatrix(rows).rank()!=gens_.size())throw std::invalid_argument("Generateurs dependants");
        if(gens_.size()>n_)throw std::invalid_argument("Nombre de generateurs superieur a n");
    }
    [[nodiscard]] std::size_t qubit_count()const noexcept{return n_;} [[nodiscard]] std::size_t generator_count()const noexcept{return gens_.size();}
    [[nodiscard]] std::size_t logical_qubit_count()const noexcept{return n_-gens_.size();}
    [[nodiscard]] std::size_t code_dimension()const noexcept{return std::size_t{1}<<logical_qubit_count();}
    [[nodiscard]] double rate()const noexcept{return double(logical_qubit_count())/double(n_);}
    [[nodiscard]] const auto& generators()const noexcept{return gens_;}
    [[nodiscard]] BinaryMatrix check_matrix()const{BinaryMatrix h(gens_.size(),2*n_);for(std::size_t r=0;r<gens_.size();++r)for(std::size_t c=0;c<n_;++c){auto p=gens_[r].operators()[c];if(p==Pauli::Z||p==Pauli::Y)h.set(r,c,1);if(p==Pauli::X||p==Pauli::Y)h.set(r,n_+c,1);}return h;}
    [[nodiscard]] BinaryVector syndrome(const PauliString&e)const{if(e.size()!=n_)throw std::invalid_argument("Taille d'erreur incorrecte");BinaryVector s;for(auto&g:gens_)s.push_back(g.commutes_with(e)?0:1);return s;}
    [[nodiscard]] BinaryVector syndrome_binary(const PauliString&e)const{
        if(e.size()!=n_)throw std::invalid_argument("Taille d'erreur incorrecte");
        const auto h=check_matrix(); const auto p=pauli_to_binary(e); BinaryVector s(h.rows(),0);
        for(std::size_t r=0;r<h.rows();++r)for(std::size_t i=0;i<n_;++i)
            s[r]^=(h.at(r,i)&p[n_+i])^(h.at(r,n_+i)&p[i]);
        return s;
    }
    [[nodiscard]] bool commutes_with_stabilizers(const PauliString&e)const{for(auto&g:gens_)if(!g.commutes_with(e))return false;return true;}
    [[nodiscard]] bool is_stabilizer(const PauliString&e)const{
        if(e.size()!=n_)return false;
        if(gens_.size()>=sizeof(std::size_t)*8)throw std::length_error("Recherche exhaustive trop grande");
        const std::size_t count=std::size_t{1}<<gens_.size();
        for(std::size_t mask=0;mask<count;++mask){
            std::vector<Pauli> identity(n_,Pauli::I); PauliString product{std::move(identity)};
            for(std::size_t r=0;r<gens_.size();++r)if((mask>>r)&1U)product*=gens_[r];
            if(product.symbols()==e.symbols()&&product.phase().exponent()==e.phase().exponent())return true;
        }
        return false;
    }
    [[nodiscard]] bool is_benign(const PauliString&e)const{return is_stabilizer(e);}
    [[nodiscard]] bool is_problematic(const PauliString&e)const{return !is_stabilizer(e);}
    // Distance selon la définition littérale donnée dans le polycopié : min |E| avec E hors S.
    [[nodiscard]] std::size_t course_distance()const{
        if(n_>=sizeof(std::size_t)*8)throw std::length_error("Enumeration exhaustive impossible pour n trop grand");
        std::size_t total=1;for(std::size_t i=0;i<n_;++i){if(total>static_cast<std::size_t>(-1)/4)throw std::overflow_error("Trop de Pauli");total*=4;}
        std::size_t best=n_+1;
        for(std::size_t code=0;code<total;++code){std::size_t value=code;std::vector<Pauli> ops(n_);
            for(std::size_t i=0;i<n_;++i){ops[i]=static_cast<Pauli>(value%4);value/=4;}
            PauliString e{std::move(ops)};if(!is_stabilizer(e)&&e.weight()<best)best=e.weight();
        }
        return best;
    }
};

// Les candidats sont ordonnes par priorite/probabilite : premier syndrome correspondant gagne.
class LookupDecoder {
    const StabilizerCode* code_;std::vector<PauliString> candidates_;
public:
    explicit LookupDecoder(const StabilizerCode&c):code_(&c){}
    void add_candidate(const PauliString&e){if(e.size()!=code_->qubit_count())throw std::invalid_argument("Taille de candidat incorrecte");candidates_.push_back(e);}
    [[nodiscard]] std::optional<PauliString> estimate(const BinaryVector&s)const{if(s.size()!=code_->generator_count())throw std::invalid_argument("Syndrome de taille incorrecte");for(auto&e:candidates_)if(code_->syndrome(e)==s)return e;return std::nullopt;}
    [[nodiscard]] std::optional<PauliString> correct(const PauliString&actual)const{auto est=estimate(code_->syndrome(actual));if(!est)return std::nullopt;return est->adjoint()*actual;}
};
} // namespace qec
