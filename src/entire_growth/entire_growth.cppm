// NimbleCAS: the order, type, genus and exponent of convergence of an entire function, decided exactly, with no estimate from finitely
// many numbers.
// @author Olumuyiwa Oluwasanmi
//
// For an entire function f the order rho is inf { s : |f(z)| <= exp(|z|^s) for large |z| }, the type tau the least c with |f(z)| <=
// exp(c |z|^rho), the exponent of convergence lambda of the zeros a_n is inf { s : sum |a_n|^(-s) converges }, and the genus p is the
// least integer with sum |a_n|^(-(p+1)) < infinity and deg Q <= p in the factorisation f = z^m e^Q prod E_p(z / a_n) of Hadamard and
// Weierstrass (Boas, Entire Functions, chapters 1 and 2). These are decided here
//   (a) for an expression in the grammar of products of z^m, exp(polynomial), sin, cos, sinh, cosh of a polynomial, and the named entire
//       functions reciprocal_gamma, airy_ai, airy_bi and a Bessel function; by rules with proofs;
//   (b) from the ratio of consecutive Taylor coefficients given as a rational function of n (a hypergeometric term): order and type from its
//       behaviour at infinity;
//   (c) from the zeros given as a power law a_n ~ c n^beta: the exponent of convergence and the genus.
// Finitely many numbers give only bounds, never a value.

export module nimblecas.entire_growth;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.symbolic;

export namespace nimblecas {

// A non-negative extended rational: a value, or +infinity.
struct GrowthValue {
    bool infinite = false;
    BigRational value;  // when not infinite; 0 is the least
    auto operator==(const GrowthValue&) const -> bool = default;
};
[[nodiscard]] auto finite_growth(const BigRational& v) -> GrowthValue;
[[nodiscard]] auto infinite_growth() -> GrowthValue;

struct EntireGrowth {
    GrowthValue order;
    GrowthValue type;
    // The genus and the exponent of convergence of the zeros, when they are determined; nothing when the input does not fix them (type from
    // coefficients alone leaves the genus open at an integer order).
    std::optional<std::int64_t> genus;
    std::optional<GrowthValue> convergence_exponent;
    auto operator==(const EntireGrowth&) const -> bool = default;
};

// (b) From c_{n+1} / c_n = numerator(n) / denominator(n), a rational function of n that holds for all large n (c_n != 0 eventually). The
// function is entire exactly when the degree of the denominator exceeds that of the numerator; then the order is 1 / s with s the
// difference of degrees, and the type is |K|^(1/s) s with K the ratio of the leading coefficients. domain_error for the zero denominator
// or a non-entire ratio (s <= 0), and for an order whose type overflows a rational (an irrational type).
[[nodiscard]] auto growth_from_coefficient_ratio(const BigRationalPoly& numerator, const BigRationalPoly& denominator) -> Result<EntireGrowth>;

// (c) From zeros a_n with |a_n| ~ coefficient n^power as n grows (coefficient > 0, power > 0): the exponent of convergence is 1 / power and
// the genus the least p with power (p + 1) > 1. The order of the canonical product equals the exponent of convergence; its type is left
// open (it depends on the finer asymptotics), so `type` is 0 and only `convergence_exponent` and `genus` are filled. domain_error for a
// non-positive coefficient or power.
[[nodiscard]] auto growth_from_zero_power(const BigRational& coefficient, const BigRational& power) -> Result<EntireGrowth>;

// (a) The growth of an entire function given as an expression in the variable `var`. The expression is simplified first. Rules:
//   polynomial: order 0, type 0, genus 0; exp(P), deg P = n >= 1: order n, type |leading coefficient|, genus n; sin, cos, sinh, cosh of a z
//   + b: order 1, type |a|, genus 1, zeros of exponent 1; reciprocal_gamma: order 1, infinite type, genus 1; airy_ai, airy_bi: order 3/2,
//   type 2/3, genus 1; bessel_j of order nu (the entire part): order 1, type 1, genus 1. A product takes the greatest order; its type is
//   that of the unique factor of greatest order, and its genus and exponent of convergence the greatest of the factors'.
// domain_error for the zero function and an expression outside the grammar; not_implemented where several factors share the greatest finite
// order, so the type is not fixed by the rules, or where an argument is not a polynomial.
[[nodiscard]] auto growth_of_expr(const Expr& f, std::string_view var) -> Result<EntireGrowth>;

}  // namespace nimblecas
