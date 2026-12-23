// Reduction formulae: an integral with an exponent n in terms of the same integral with a smaller one.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.reduction_formulae;

import std;
import nimblecas.core;
import nimblecas.symbolic;

export namespace nimblecas {

// The integrands, with n = order and u = argument.
enum class ReductionFamily : std::uint8_t {
    sine,                  // sin(u)^n
    cosine,                // cos(u)^n
    tangent,               // tan(u)^n
    cotangent,             // cot(u)^n
    secant,                // sec(u)^n
    cosecant,              // csc(u)^n
    hyperbolic_sine,       // sinh(u)^n
    hyperbolic_cosine,     // cosh(u)^n
    hyperbolic_tangent,    // tanh(u)^n
    hyperbolic_secant,     // sech(u)^n
    power_exponential,     // x^n exp(u)
    power_sine,            // x^n sin(u)
    power_cosine,          // x^n cos(u)
    power_logarithm,       // u^power ln(u)^n
    reciprocal_quadratic,  // (x^2 + u)^(-n), u free of x
};
struct ReducibleIntegral {
    ReductionFamily family;
    Expr order;                     // n: a number or any expression free of x
    Expr argument;                  // a x + b with a not 0, except for reciprocal_quadratic
    Expr power = Expr::integer(0);  // for power_logarithm only
};
[[nodiscard]] auto reducible_integrand(const ReducibleIntegral& integral, std::string_view x) -> Expr;

// The integral = boundary + factor * the integral of rest.
struct ReductionStep {
    Expr boundary;
    Expr factor;
    ReducibleIntegral rest;
};
// One use of the formula, for a symbolic order too. A formula divides by n, n - 1, power + 1 or the argument:
// division_by_zero when that number is 0, and for a symbolic one it is assumed not to be 0.
// domain_error when the argument has not the form named above, or order or power contains x.
[[nodiscard]] auto reduction_step(const ReducibleIntegral& integral, std::string_view x) -> Result<ReductionStep>;

// An antiderivative of a sum of constants times
//   sin(u)^m cos(u)^n tan(u)^p ..  whole exponents, |m| + |n| <= 128 when all is written in sin and cos
//   sinh(u)^n, cosh(u)^n, tanh(u)^n, sech(u)^n
//   x^n exp(v), x^n sin(u), x^n cos(u), x^n exp(v) sin(u), x^n exp(v) cos(u)
//   x^m ln(x)^n             m free of x; a symbolic m is assumed not to be -1
//   (k x^2 + c)^(-n)        c/k a positive number
// with whole n from 0 to 64 and u, v of the form a x + b, and of what nimblecas.symint integrates. Logarithms are written
// so that they are real wherever the integrand is. The result holds on each interval on which the integrand is continuous.
// not_implemented for any other term; overflow when a coefficient does not fit.
[[nodiscard]] auto integrate_by_reduction(const Expr& f, std::string_view x) -> Result<Expr>;

// The integral of sin(x)^m cos(x)^n from 0 to pi/2 (Wallis). not_implemented for m + n above 1000; overflow when the
// fraction does not fit, for one power above about 60.
[[nodiscard]] auto wallis_integral(std::size_t m, std::size_t n) -> Result<Expr>;

}  // namespace nimblecas
