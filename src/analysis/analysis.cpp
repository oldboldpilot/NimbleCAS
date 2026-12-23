// Functions of nimblecas.analysis that other modules compute.
// @author Olumuyiwa Oluwasanmi

module nimblecas.analysis;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.matdecomp;
import nimblecas.matstruct;
import nimblecas.semigroup;

namespace nimblecas {

auto is_positive_definite(const Matrix& p) -> Result<bool> {
    return is_symmetric(p) ? Result<bool>{is_symmetric_positive_definite(p)} : make_error<bool>(MathError::domain_error);
}
auto matrix_norm_1(const Matrix& a) -> Result<Rational> {
    return a.rows() == 0 || a.cols() == 0 ? make_error<Rational>(MathError::domain_error) : operator_norm_1(a);
}
auto matrix_norm_inf(const Matrix& a) -> Result<Rational> {
    return a.rows() == 0 || a.cols() == 0 ? make_error<Rational>(MathError::domain_error) : operator_norm_inf(a);
}

}  // namespace nimblecas
