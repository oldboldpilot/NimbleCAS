// The sublinear expectation of Peng for a variance that is known only to lie between two bounds: the G-normal law, the
// G-heat equation and the formula of Ito for G-Brownian motion.
// @author Olumuyiwa Oluwasanmi
//
// With G(a) = (upper a^+ - lower a^-) / 2, 0 <= lower <= upper the bounds of the variance, E f(x + sqrt(t) X) is u(t, x) for the
// solution of u_t = G(u_xx), u(0, .) = f. It is the largest mean of f(x + integral of s dW) over all adapted s with
// lower <= s^2 <= upper; the smallest one is - E(-f).

export module nimblecas.g_expectation;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.symbolic;

export namespace nimblecas {

// domain_error for bounds that are not 0 <= lower <= upper, here and below, or that are not finite.
struct VarianceRange {
    double lower;
    double upper;
};
[[nodiscard]] auto g_function(double a, const VarianceRange& variance) -> Result<double>;

enum class Curvature : std::uint8_t { linear, convex, concave, mixed };
// The sign of the second derivative on the whole line, decided exactly.
[[nodiscard]] auto curvature(const BigRationalPoly& p) -> Result<Curvature>;
// E p(X) for a G-normal X. It is the mean for the normal law with the upper variance when p is convex, and with the lower
// one when p is concave. not_implemented when p is mixed (its second derivative changes sign) and lower != upper.
[[nodiscard]] auto g_normal_mean(const BigRationalPoly& p, const BigRational& lower, const BigRational& upper) -> Result<BigRational>;
// The largest and the smallest probability of X > c. undefined_value for a lower bound 0, where the largest is 1 for every
// c < 0 and jumps there.
struct ProbabilityRange {
    double smallest;
    double largest;
};
[[nodiscard]] auto g_normal_tail(double c, const VarianceRange& variance) -> Result<ProbabilityRange>;

struct GHeatValue {
    double value;
    double difference;  // to the finer of the two grids that were combined: an estimate of the error, not a bound. It can be far
                        // too small when f has a kink, whose place between the points decides the error
};
// u(t, x) for the G-heat equation from f, by an explicit monotone scheme on x +- width deviations, with `points` places and
// with twice as many, and one step of extrapolation. Beyond the ends f is continued by lines; f should not grow faster than
// a polynomial. points = 11 .. 1001, width = 2 .. 40, t > 0. undefined_value when f is not finite.
struct GHeatGrid {
    std::size_t points = 201;
    double width = 8.0;
};
[[nodiscard]] auto solve_g_heat(const std::function<double(double)>& f, const VarianceRange& variance, double t, double x, const GHeatGrid& grid)
    -> Result<GHeatValue>;

// df(t, B) = time dt + noise dB + variation d<B>, with f_t, f_x and f_xx / 2; here d<B> lies between lower dt and
// upper dt. f in the symbols `time` and `path`.
struct GDifferential {
    Expr time;
    Expr noise;
    Expr variation;
};
[[nodiscard]] auto g_ito_formula(const Expr& f, std::string_view time = "t", std::string_view path = "x") -> Result<GDifferential>;

}  // namespace nimblecas
