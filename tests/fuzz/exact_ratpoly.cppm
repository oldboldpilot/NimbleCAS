// Rationals of 64 bits and polynomials with them for fuzz tests.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.fuzz_exact.ratpoly;

import std;
import nimblecas.fuzz;
import nimblecas.ratpoly;

export namespace nimblecas::fuzz {

[[nodiscard]] auto rationals() -> Domain<Rational>;
// Rationals with a small numerator and denominator: use these where the ends of int64 would make
// nearly every case an overflow error.
[[nodiscard]] auto small_rationals(std::int64_t bound = 9) -> Domain<Rational>;
[[nodiscard]] auto rational_polys(std::size_t max_degree, Domain<Rational> coefficient)
    -> Domain<RationalPoly>;

template <>
struct Arbitrary<Rational> {
    static auto make() -> Domain<Rational> { return rationals(); }
};
template <>
struct Arbitrary<RationalPoly> {
    static auto make() -> Domain<RationalPoly> { return rational_polys(6, rationals()); }
};

}  // namespace nimblecas::fuzz
