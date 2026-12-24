// Polynomials with rational coefficients for fuzz tests.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.fuzz_exact.ratpoly;

import std;
import nimblecas.fuzz;
export import nimblecas.fuzz_exact.rational;
import nimblecas.ratpoly;

export namespace nimblecas::fuzz {

[[nodiscard]] auto rational_polys(std::size_t max_degree, Domain<Rational> coefficient)
    -> Domain<RationalPoly>;

template <>
struct Arbitrary<RationalPoly> {
    static auto make() -> Domain<RationalPoly> { return rational_polys(6, rationals()); }
};

}  // namespace nimblecas::fuzz
