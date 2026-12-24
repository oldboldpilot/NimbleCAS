// Fuzz domains for the exact and symbolic types (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Importing this module makes every function of BigInt, Rational, BigRational, Polynomial,
// RationalPoly, BigRationalPoly, Matrix, BigMatrix or Expr fuzzable from its signature. Sizes are small,
// because exact algorithms grow quickly, and most values are small too; a few sit at the ends of
// int64, where unchecked arithmetic overflows.

export module nimblecas.fuzz_exact;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigmatrix;
import nimblecas.bigmatrix.matrix;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.fuzz;
import nimblecas.matrix;
import nimblecas.polynomial;
import nimblecas.ratpoly;
import nimblecas.symbolic;

export namespace nimblecas::fuzz {

// Small integers, with the ends of int64 now and then.
[[nodiscard]] auto coefficients() -> Domain<std::int64_t>;
[[nodiscard]] auto big_integers(std::size_t max_digits) -> Domain<BigInt>;
[[nodiscard]] auto rationals() -> Domain<Rational>;
// Rationals with a small numerator and denominator: use these where the ends of int64 would make
// nearly every case an overflow error.
[[nodiscard]] auto small_rationals(std::int64_t bound = 9) -> Domain<Rational>;
[[nodiscard]] auto big_rationals(std::size_t max_digits) -> Domain<BigRational>;
[[nodiscard]] auto rational_polys(std::size_t max_degree, Domain<Rational> coefficient)
    -> Domain<RationalPoly>;
[[nodiscard]] auto matrices(std::size_t min_rows, std::size_t max_rows, std::size_t min_cols,
                            std::size_t max_cols, Domain<Rational> element) -> Domain<Matrix>;
[[nodiscard]] auto square_matrices(std::size_t max_size, Domain<Rational> element)
    -> Domain<Matrix>;
// Expression trees in x and y with the elementary functions, at most `depth` deep.
[[nodiscard]] auto expressions(int depth) -> Domain<Expr>;

// The exact value of an expression at rational x and y, computed here independently of the
// symbolic modules. A function application is read as an arbitrary rational function fixed by
// the function's name, since no rewriting rule may depend on what the function is. Nothing when
// the value is undefined (0 to a power that is not positive), a symbol is unbound, an exponent
// is not an integer of small size, or the numbers grow past 10^400.
[[nodiscard]] auto exact_value(const Expr& e, const BigRational& x, const BigRational& y)
    -> std::optional<BigRational>;
// The same for symbols of any names: value_of gives each its value, or nothing.
[[nodiscard]] auto exact_value(const Expr& e, const std::function<std::optional<BigRational>(const std::string&)>& value_of)
    -> std::optional<BigRational>;

template <>
struct Arbitrary<BigInt> {
    static auto make() -> Domain<BigInt> { return big_integers(60); }
};
template <>
struct Arbitrary<Rational> {
    static auto make() -> Domain<Rational> { return rationals(); }
};
template <>
struct Arbitrary<BigRational> {
    static auto make() -> Domain<BigRational> { return big_rationals(30); }
};
template <>
struct Arbitrary<Polynomial> {
    static auto make() -> Domain<Polynomial> {
        return mapped(vectors_of(coefficients(), 0, 7),
                      [](std::vector<std::int64_t> c) { return Polynomial(std::move(c)); });
    }
};
template <>
struct Arbitrary<RationalPoly> {
    static auto make() -> Domain<RationalPoly> { return rational_polys(6, rationals()); }
};
template <>
struct Arbitrary<BigRationalPoly> {
    static auto make() -> Domain<BigRationalPoly> {
        return mapped(vectors_of(big_rationals(12), 0, 6), [](std::vector<BigRational> c) {
            return BigRationalPoly::from_coeffs(std::move(c));
        });
    }
};
template <>
struct Arbitrary<Matrix> {
    // Half of the matrices are square: most functions of a matrix accept nothing else.
    static auto make() -> Domain<Matrix> {
        return mixed(square_matrices(4, rationals()), matrices(1, 4, 1, 4, rationals()), 0.5);
    }
};
template <>
struct Arbitrary<BigMatrix> {
    static auto make() -> Domain<BigMatrix> {
        return mapped(square_matrices(4, small_rationals()), [](const Matrix& m) {
            return to_bigmatrix(m).value_or(BigMatrix::identity(1));
        });
    }
};
template <>
struct Arbitrary<Expr> {
    static auto make() -> Domain<Expr> { return expressions(3); }
};

}  // namespace nimblecas::fuzz
