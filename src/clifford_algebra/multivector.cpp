// Implementation of nimblecas.clifford_algebra.multivector.
// @author Olumuyiwa Oluwasanmi

module nimblecas.clifford_algebra.multivector;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.hypercomplex;
import nimblecas.hypercomplex.signature;

namespace nimblecas {

auto as_clifford_element(const Multivector& a) -> Result<CliffordElement<BigRational>> {
    return CliffordAlgebra::make(a.signature()).and_then([&](CliffordAlgebra algebra) {
        return CliffordElement<BigRational>::from_terms(std::move(algebra), a.terms());
    });
}

auto as_multivector(const CliffordElement<BigRational>& a) -> Result<Multivector> {
    const Signature s = a.algebra().signature();
    if (CliffordAlgebra::make(s) != a.algebra()) {
        return make_error<Multivector>(MathError::domain_error);
    }
    Multivector::Terms terms;
    for (std::size_t m = 0; m < a.coefficients().size(); ++m) {
        terms.emplace(static_cast<std::uint32_t>(m), a.coefficients()[m]);
    }
    return Multivector::make(s, std::move(terms));
}

}  // namespace nimblecas
