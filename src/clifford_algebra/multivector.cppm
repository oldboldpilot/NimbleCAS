// Elements of a Clifford algebra as the class Multivector of nimblecas.hypercomplex, and back.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.clifford_algebra.multivector;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.hypercomplex;

export namespace nimblecas {

// To and from the class of nimblecas.hypercomplex. domain_error for more than 12 generators, and unless g is diagonal with
// ones, then minus ones, then zeros.
[[nodiscard]] auto as_clifford_element(const Multivector& a) -> Result<CliffordElement<BigRational>>;
[[nodiscard]] auto as_multivector(const CliffordElement<BigRational>& a) -> Result<Multivector>;

}  // namespace nimblecas
