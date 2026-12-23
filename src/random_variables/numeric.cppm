// Internal partition of nimblecas.random_variables: what its numeric units share.
// @author Olumuyiwa Oluwasanmi

module nimblecas.random_variables:numeric;

import std;
import nimblecas.core;
import nimblecas.distributions;

namespace nimblecas {

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kNan = std::numeric_limits<double>::quiet_NaN();
constexpr double kPi = std::numbers::pi;

[[nodiscard]] inline auto finite_or(double v, MathError error) -> Result<double> {
    return std::isfinite(v) ? Result<double>{v} : make_error<double>(error);
}
// NaN for an error, inside callbacks that can only return a number. The quadrature refuses it.
[[nodiscard]] inline auto number(const Result<double>& r) -> double { return r.value_or(kNan); }

// P(X < x).
[[nodiscard]] inline auto below(const Distribution& x, double at) -> Result<double> {
    return x.cdf(x.is_discrete() ? std::nextafter(at, -kInf) : at);
}
// P(X >= x).
[[nodiscard]] inline auto from(const Distribution& x, double at) -> Result<double> {
    return x.survival(x.is_discrete() ? std::nextafter(at, -kInf) : at);
}

// The name of a family and its parameters. The name of a derived distribution matches no family.
struct FamilyName {
    std::string name;
    std::vector<double> p;
    [[nodiscard]] auto is(std::string_view other) const -> bool { return name == other; }
};
[[nodiscard]] inline auto family_of(const Distribution& x) -> FamilyName {
    const std::string text = x.to_string();
    return {.name = text.substr(0, text.find('(')), .p = x.parameters()};
}

// P(lower <= X <= upper), from whichever tail is smaller, and from the density if the tails cancel.
[[nodiscard]] auto interval_mass(const Distribution& x, double lower, double upper) -> Result<double>;

// E[h(X)] with the range of X cut at the given points, where h need not be smooth.
[[nodiscard]] auto piecewise_expectation(const Distribution& x, const RealFunction& h, std::vector<double> cuts)
    -> Result<double>;

}  // namespace nimblecas
