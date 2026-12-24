// Polynomials with exact coefficients for fuzz tests.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.fuzz_exact.bigratpoly;

import std;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.bigrational;

export namespace nimblecas::fuzz {

template <>
struct Arbitrary<BigRationalPoly> {
    static auto make() -> Domain<BigRationalPoly> {
        return mapped(vectors_of(big_rationals(12), 0, 6), [](std::vector<BigRational> c) {
            return BigRationalPoly::from_coeffs(std::move(c));
        });
    }
};

}  // namespace nimblecas::fuzz
