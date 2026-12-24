// A nimblecas.matrix as a matrix without bounds on its entries.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.bigmatrix.matrix;

import std;
import nimblecas.core;
import nimblecas.matrix;
import nimblecas.bigmatrix;

export namespace nimblecas {

// The same matrix with entries of any size. A Rational always has a denominator above 0, so this does not fail; the
// Result fits into a chain with the operations of BigMatrix.
[[nodiscard]] auto to_bigmatrix(const Matrix& a) -> Result<BigMatrix>;

}  // namespace nimblecas
