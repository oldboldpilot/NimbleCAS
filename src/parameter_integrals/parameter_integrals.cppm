// Integrals that depend on a parameter: Leibniz's rule and Feynman's technique.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.parameter_integrals;

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.symbolic;
import nimblecas.quadrature;

export namespace nimblecas {

// I(t), the integral over x = variable from lower to upper, t = parameter. The limits are free of x and may contain t;
// Expr::apply("inf", {}) and Expr::apply("neg_inf", {}) are the infinite ones, as in nimblecas.limits.
struct ParameterIntegral {
    Expr integrand;
    std::string variable;
    std::string parameter;
    Expr lower;
    Expr upper;
};

// I'(t) = boundary + integral, with the boundary terms f(b(t), t) b'(t) - f(a(t), t) a'(t). The rule needs a partial
// derivative that is continuous, and dominated by an integrable function when the integral is improper; that is the
// caller's to know. domain_error for a limit with x in it, and when variable and parameter are empty or the same.
struct LeibnizDerivative {
    Expr boundary;
    ParameterIntegral integral;
};
[[nodiscard]] auto leibniz_derivative(const ParameterIntegral& integral) -> Result<LeibnizDerivative>;

// The number I(t) and the number I'(t) by Leibniz's rule, with the errors of integrate_adaptive. domain_error when
// another symbol is left. An integrand that oscillates without decay to infinity is not_converged.
[[nodiscard]] auto parameter_integral_at(const ParameterIntegral& integral, double t) -> Result<QuadratureResult>;
[[nodiscard]] auto leibniz_derivative_at(const ParameterIntegral& integral, double t) -> Result<QuadratureResult>;

// The open interval of t for which a closed form is asked. No upper end means infinity.
struct ParameterRange {
    Rational lower;
    std::optional<Rational> upper = std::nullopt;
};

// I(t) in closed form for all t in the range, proved: from an antiderivative of nimblecas.reduction_formulae and its limits, for an
// integrand that is continuous between the limits; and
//   x^k exp(-p x^2), exp(-p x^2) cos(q x), x exp(-p x^2) sin(q x)      from 0 or -infinity to infinity
//   (k x^2 + c)^(-n), 1 / ((k x^2 + c) (m x^2 + d))                    from 0 or -infinity to infinity
//   (p + q cos x) / (a + b cos x)                                      from 0 to pi
// with coefficients that may contain t. not_implemented for anything else, for a sign that is not decided for
// every t in the range, and for an integral that may diverge.
[[nodiscard]] auto parameter_integral_form(const ParameterIntegral& integral, const ParameterRange& range) -> Result<Expr>;

// A value of I that is known: I(parameter) = value, at a point of the range or an end of it at which I is continuous.
struct IntegralAnchor {
    Expr parameter;
    Expr value;
};
struct FeynmanIntegral {
    Expr derivative;  // I'(t)
    Expr value;       // I(t)
    double error;     // the largest distance from the numerical integral at three points of the range
};
// I(t) by Feynman's technique: I' under the integral sign in closed form, integrated from the anchor. Without an anchor
// one is looked for: I = 0 for t = 0, t = 1 or an end of the range where the integrand is 0 for all x, or for t to infinity
// when every term has a factor exp(-c t x) with c, x > 0. not_implemented when a step has no closed form or no anchor is found.
//
// That I may be differentiated under the integral sign is not proved. Instead the result is compared with the
// numerical integral at three points; not_converged when they differ by more than 1e-6 (1 + |I|), or no numerical value is found.
[[nodiscard]] auto feynman_integral(const ParameterIntegral& integral, const ParameterRange& range, const std::optional<IntegralAnchor>& anchor = std::nullopt)
    -> Result<FeynmanIntegral>;

// From I(t) = value, limits free of t, the integral of the n-th partial derivative of the integrand and its value, the n-th
// derivative of `value`: x^n exp(-t x) from exp(-t x). domain_error for limits with t;
// not_implemented for n above 20.
struct IntegralIdentity {
    ParameterIntegral integral;
    Expr value;
};
[[nodiscard]] auto differentiate_identity(const IntegralIdentity& known, std::size_t n) -> Result<IntegralIdentity>;

}  // namespace nimblecas
