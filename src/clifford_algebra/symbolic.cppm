// Expressions as coefficients of CliffordElement.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.clifford_algebra.symbolic;

import std;
import nimblecas.symbolic;
import nimblecas.clifford_algebra;

export namespace nimblecas {

template <>
inline constexpr bool kCliffordScalar<Expr> = true;

}  // namespace nimblecas
