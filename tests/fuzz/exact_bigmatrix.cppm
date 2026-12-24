// Matrices of exact numbers for fuzz tests.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.fuzz_exact.bigmatrix;

import std;
import nimblecas.bigmatrix;
import nimblecas.fuzz;

export namespace nimblecas::fuzz {

template <>
struct Arbitrary<BigMatrix> {
    static auto make() -> Domain<BigMatrix>;
};

}  // namespace nimblecas::fuzz
