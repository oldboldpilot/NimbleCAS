// Quaternions and octonions of nimblecas.quaternion as elements of the Cayley-Dickson algebras, and back.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.cayley_dickson.quaternion;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.cayley_dickson;
import nimblecas.quaternion;

export namespace nimblecas {

[[nodiscard]] auto as_cayley_dickson(const Quaternion<BigRational>& q) -> Result<CayleyDickson<BigRational>>;
[[nodiscard]] auto as_cayley_dickson(const Quaternion<double>& q) -> Result<CayleyDickson<double>>;
[[nodiscard]] auto as_cayley_dickson(const Octonion& x) -> Result<CayleyDickson<BigRational>>;
// domain_error unless the algebra is that of the quaternions, or of the octonions, with every gamma = -1.
[[nodiscard]] auto as_quaternion(const CayleyDickson<BigRational>& x) -> Result<Quaternion<BigRational>>;
[[nodiscard]] auto as_quaternion(const CayleyDickson<double>& x) -> Result<Quaternion<double>>;
[[nodiscard]] auto as_octonion(const CayleyDickson<BigRational>& x) -> Result<Octonion>;

}  // namespace nimblecas
