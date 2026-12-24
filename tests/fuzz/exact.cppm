// Fuzz domains for the exact and symbolic types (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The parts nimblecas.fuzz_exact.bigrational (BigInt, BigRational), .rational, .ratpoly (RationalPoly), .polynomial, .bigratpoly,
// .matrix, .bigmatrix and .symbolic (Expr) make every function of their types fuzzable from its signature: import those whose
// types a function takes, so that a change of one type does not compile the tests of the others. Sizes are small, because
// exact algorithms grow quickly, and most values are small too; a few sit at the ends of int64, where unchecked arithmetic
// overflows.

export module nimblecas.fuzz_exact;

import std;
import nimblecas.fuzz;

export namespace nimblecas::fuzz {

// Small integers, with the ends of int64 now and then.
[[nodiscard]] auto coefficients() -> Domain<std::int64_t>;

}  // namespace nimblecas::fuzz
