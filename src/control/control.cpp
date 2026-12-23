// Functions of nimblecas.control that nimblecas.analysis computes.
// @author Olumuyiwa Oluwasanmi

module nimblecas.control;

import std;
import nimblecas.core;
import nimblecas.matrix;
import nimblecas.analysis;

namespace nimblecas {

auto is_spd(const Matrix& p) -> Result<bool> { return is_positive_definite(p); }
auto lyapunov_solve(const Matrix& a) -> Result<Matrix> {
    return a.rows() == 0 && a.is_square() ? Result<Matrix>{a} : lyapunov_solve(a, Matrix::identity(a.rows()));
}
auto is_lyapunov_stable(const Matrix& a) -> Result<bool> {
    return a.rows() == 0 && a.is_square() ? Result<bool>{true} : is_stable_lyapunov(a);
}

}  // namespace nimblecas
