// Expressions as coefficients of CayleyDickson.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.cayley_dickson.symbolic;

import std;
import nimblecas.symbolic;
import nimblecas.cayley_dickson;

export namespace nimblecas {

template <>
inline constexpr bool kCayleyDicksonScalar<Expr> = true;

}  // namespace nimblecas
