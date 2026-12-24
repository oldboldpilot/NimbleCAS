// Rationals of 64 bits for fuzz tests.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.fuzz_exact.rational;

import std;
import nimblecas.fuzz;
import nimblecas.ratpoly.rational;

export namespace nimblecas::fuzz {

[[nodiscard]] auto rationals() -> Domain<Rational>;
// Rationals with a small numerator and denominator: use these where the ends of int64 would make
// nearly every case an overflow error.
[[nodiscard]] auto small_rationals(std::int64_t bound = 9) -> Domain<Rational>;

template <>
struct Arbitrary<Rational> {
    static auto make() -> Domain<Rational> { return rationals(); }
};

}  // namespace nimblecas::fuzz
