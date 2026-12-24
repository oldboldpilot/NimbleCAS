// Is an expression identically 0? Yes and no are proofs, and the third answer carries the evidence.
// @author Olumuyiwa Oluwasanmi
//
// zero: the expression is read into a field in which every relation of its exponentials, logarithms, circular functions,
//   arctangents and roots is known (nimblecas.elementary_tower), and is the element 0 there. Where an absolute value |s| comes up,
//   s and -s are both tried, and both have to give 0.
// nonzero: at a rational point the value has a proved sign (nimblecas.ball_evaluation, up to 4096 bits). Where no point can be
//   evaluated, an element other than 0 of a field whose generators are proved to be independent serves as well.
// undecided: neither. Then `digits` says to how many decimal digits the value was found to be 0, at `points` points. That is
//   evidence, not a proof.
//
// "Identically" refers to the real points at which the expression is defined: a logarithm has a positive argument, a root and a
// power with an exponent that is not a whole number a base that is not negative. So exp(log(x)) = x, while sqrt(x^2) = x is
// false, and true on an interval of positive numbers. What stays undecided: relations of functions that are not known here, of roots
// of roots, of logarithms of algebraic numbers, and of several numbers such as pi and exp(1), for which independence is an open question.

export module nimblecas.zero_test;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.bigrational;

export namespace nimblecas {

enum class ZeroVerdict : std::uint8_t { zero, nonzero, undecided };
[[nodiscard]] auto to_string_view(ZeroVerdict v) -> std::string_view;

struct ZeroDecision {
    ZeroVerdict verdict{ZeroVerdict::undecided};
    bool proved{false};        // for zero and nonzero
    std::int64_t digits{0};    // undecided: |e| < 10^-digits is proved at each of the points
    std::size_t points{0};     // undecided: at which e has a value
    double sample_value{0.0};  // the value at the last point and a bound of its error
    double sample_radius{0.0};
};

// division_by_zero when a denominator is identically 0, domain_error for an expression that is defined nowhere, such as log(-1 - x^2).
[[nodiscard]] auto decide_zero(const Expr& e) -> Result<ZeroDecision>;

// The same for lower < symbol < upper. Signs are those on the interval where that is proved, and an arctangent has its branch there:
// sqrt(x^2) - x is 0 on (0, 1), and atan(x) + atan(1/x) - pi/2 as well. domain_error unless lower < upper.
[[nodiscard]] auto decide_zero_on(const Expr& e, const std::string& symbol, const BigRational& lower, const BigRational& upper) -> Result<ZeroDecision>;

// Whether decide_zero proves that e is 0.
[[nodiscard]] auto is_zero_proved(const Expr& e) -> bool;

}  // namespace nimblecas
