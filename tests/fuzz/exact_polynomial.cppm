// Polynomials with integer coefficients for fuzz tests.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.fuzz_exact.polynomial;

import std;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;
import nimblecas.polynomial;

export namespace nimblecas::fuzz {

template <>
struct Arbitrary<Polynomial> {
    static auto make() -> Domain<Polynomial> {
        return mapped(vectors_of(coefficients(), 0, 7),
                      [](std::vector<std::int64_t> c) { return Polynomial(std::move(c)); });
    }
};

}  // namespace nimblecas::fuzz
