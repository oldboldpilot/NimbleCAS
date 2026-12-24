// Implementation of nimblecas.fuzz_exact.bigmatrix.
// @author Olumuyiwa Oluwasanmi

module nimblecas.fuzz_exact.bigmatrix;

import std;
import nimblecas.core;
import nimblecas.bigmatrix;
import nimblecas.bigmatrix.matrix;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.matrix;
import nimblecas.fuzz_exact.rational;
import nimblecas.matrix;
import nimblecas.ratpoly.rational;

namespace nimblecas::fuzz {

auto Arbitrary<BigMatrix>::make() -> Domain<BigMatrix> {
    return mapped(square_matrices(4, small_rationals()), [](const Matrix& m) { return to_bigmatrix(m).value_or(BigMatrix::identity(1)); });
}

}  // namespace nimblecas::fuzz
