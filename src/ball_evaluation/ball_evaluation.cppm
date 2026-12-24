// The value of an expression at rational points, with a proved bound of its error and any number of bits.
// @author Olumuyiwa Oluwasanmi
//
// The numbers are those of nimblecas.big_ball: no function of the system library takes part. Values are real, with the
// conventions of nimblecas.evalnum: a power with an exponent that is not whole needs a positive base (or the base 0 and a positive
// exponent), acot(x) = pi/2 - atan(x), asec(x) = acos(1/x), and likewise for the others. The symbols pi and e are the constants unless
// the point gives them a value.

export module nimblecas.ball_evaluation;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.bigrational;
import nimblecas.big_ball;

export namespace nimblecas {

using RationalPoint = std::map<std::string, BigRational, std::less<>>;

// The largest expression that is evaluated, and the most bits: beyond them not_implemented.
inline constexpr std::size_t kMaxBallNodes = 100'000;
inline constexpr std::int64_t kMaxBallBits = 1'000'000;

// A ball that holds the value of e, computed with `bits` bits. domain_error for a symbol without a value and for a point where
// e is not a real number; division_by_zero at a pole; not_converged when more bits are needed to say anything; not_implemented for
// a function other than + * ^ exp, ln, log, log2, log10, sqrt, abs, sign, atan2, the circular and hyperbolic functions and
// their inverses.
[[nodiscard]] auto evaluate_ball(const Expr& e, const RationalPoint& at, std::int64_t bits) -> Result<balls::Ball>;

// A ball that holds the values of e at all points between lower and upper, for a single symbol. domain_error unless
// lower <= upper; the other errors are those of evaluate_ball, where not_converged says that the interval is too wide.
[[nodiscard]] auto evaluate_over(const Expr& e, const std::string& symbol, const BigRational& lower, const BigRational& upper, std::int64_t bits) -> Result<balls::Ball>;

// What evaluation says about e = 0 at a point.
struct Separation {
    int sign = 0;               // 1 or -1: a proof that e is not 0 there. 0: nothing is proved, or `exact`
    bool exact = false;         // e is 0 there, exactly
    std::int64_t zero_bits = 0;  // for sign 0: |e| < 2^-zero_bits is proved
    std::int64_t bits = 0;      // the precision that was needed
    double value = 0.0;         // the middle of the last ball and its radius, rounded up
    double radius = 0.0;
};

// Doubles the precision, from 64 bits up to max_bits, until the sign is certain. The errors are those of evaluate_ball, not_converged
// when no precision gave a value.
[[nodiscard]] auto separate_from_zero(const Expr& e, const RationalPoint& at, std::int64_t max_bits = 4096) -> Result<Separation>;

}  // namespace nimblecas
