// Exact numbers of any size for fuzz tests.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.fuzz_exact.bigrational;

import std;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.fuzz;

export namespace nimblecas::fuzz {

[[nodiscard]] auto big_integers(std::size_t max_digits) -> Domain<BigInt>;
[[nodiscard]] auto big_rationals(std::size_t max_digits) -> Domain<BigRational>;

template <>
struct Arbitrary<BigInt> {
    static auto make() -> Domain<BigInt> { return big_integers(60); }
};
template <>
struct Arbitrary<BigRational> {
    static auto make() -> Domain<BigRational> { return big_rationals(30); }
};

}  // namespace nimblecas::fuzz
