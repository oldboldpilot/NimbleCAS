// Expressions of square roots, nested ones included, in one form for each value.
// @author Olumuyiwa Oluwasanmi
//
// The numbers are those of nimblecas.root_sums, with roots of sums that have no root there added.

export module nimblecas.square_roots;

import std;
import nimblecas.core;
import nimblecas.symbolic;

export namespace nimblecas {

// For an expression of whole and rational numbers, + * and powers with exponents n/2: a sum of rational
// multiples of products of different square roots, with no root in a denominator. The roots are those
// of whole numbers, written by primes, and of sums that are not squares of such numbers. An expression with the
// value 0 gives 0, unless RootSum::root leaves open whether a root is new, which needs more than 6
// independent roots.
//
// Any other expression is returned with its largest subexpressions of that kind in this form.
//
// domain_error for the square root of a negative number, division_by_zero for a denominator that is 0,
// overflow when a number does not fit an expression or a denominator holds more than 6 independent roots,
// and not_implemented for more than 4 nested roots or an exponent above 64.
[[nodiscard]] auto square_root_form(const Expr& e) -> Result<Expr>;

// Whether e is of the kind described first.
[[nodiscard]] auto is_square_root_number(const Expr& e) -> bool;

}  // namespace nimblecas
