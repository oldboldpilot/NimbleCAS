// Implementation of nimblecas.bigmatrix.matrix.
// @author Olumuyiwa Oluwasanmi

module nimblecas.bigmatrix.matrix;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;
import nimblecas.bigmatrix;

namespace nimblecas {

auto to_bigmatrix(const Matrix& a) -> Result<BigMatrix> {
    if (a.rows() == 0 || a.cols() == 0) {
        return BigMatrix::zero(a.rows(), a.cols());
    }
    return try_transform(std::views::iota(0UZ, a.rows()), [&](std::size_t i) {
        return try_transform(std::views::iota(0UZ, a.cols()), [&](std::size_t j) {
            const Rational& e = a.at(i, j);
            return BigRational::make(BigInt::from_i64(e.numerator()), BigInt::from_i64(e.denominator()));
        });
    }).and_then(BigMatrix::from_rows);
}

}  // namespace nimblecas
