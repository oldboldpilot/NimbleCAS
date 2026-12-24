// Fuzz tests for nimblecas.quadrature (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The integrands have a closed form with drawn parameters. A result must be right to its own
// error estimate, and the estimate must meet the tolerance.

import std;
import nimblecas.core;
import nimblecas.quadrature;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

// `scale` is the size of what may cancel, whose rounding no integrator can avoid.
auto right(const Result<QuadratureResult>& r, double expected, double scale,
           const QuadratureOptions& options = {}) -> fuzz::Verdict {
    if (!r) {
        return "refused";
    }
    if (r->error > std::max(options.absolute, options.relative * std::abs(r->value))) {
        return "accepted above the tolerance";
    }
    const double miss = std::abs(r->value - expected);
    return holds(miss <= r->error + 1e-14 * scale,
                 std::format("got {}, expected {}, claimed error {}", r->value, expected, r->error));
}

// exp(p x) cos(q x) between any limits in [-3, 3].
auto damped_wave(double a, double b, double p, double q) -> fuzz::Verdict {
    const std::complex<double> s{p, q};
    if (std::abs(s) < 0.1) {  // the closed form cancels
        return fuzz::skip();
    }
    const double expected = ((std::exp(s * b) - std::exp(s * a)) / s).real();
    const double scale = std::exp(3.0 * std::abs(p)) * 6.0;
    // A total that cancels is judged by the absolute tolerance.
    const QuadratureOptions options{.absolute = 1e-13 * scale};
    return right(integrate_adaptive([=](double x) { return std::exp(p * x) * std::cos(q * x); }, a, b, options),
                 expected, scale, options);
}
// A Gaussian with any centre and width, over the line, cut at the centre.
auto gaussian(double centre, double width) -> fuzz::Verdict {
    const auto f = [=](double x) {
        const double u = (x - centre) / width;
        return std::exp(-u * u);
    };
    constexpr double kInf = std::numeric_limits<double>::infinity();
    const double expected = width * std::sqrt(std::numbers::pi);
    const QuadratureOptions cut{.absolute = 1e-11 * expected, .breakpoints = {centre}};
    if (auto bad = right(integrate_adaptive(f, -kInf, kInf, cut), expected, expected, cut)) {
        return bad;
    }
    return right(integrate_adaptive(f, centre, kInf, cut), 0.5 * expected, expected, cut);
}
// A peak of the shape 1 / (1 + u^2), anywhere in [0, 1] or beside it.
auto peak(double centre, double width, double tolerance) -> fuzz::Verdict {
    const double a = -centre;
    const double b = 1.0 - centre;
    const double expected = std::atan2((b - a) * width, width * width + a * b) / width;
    const QuadratureOptions options{.absolute = 0.0, .relative = tolerance};
    const auto f = [=](double x) { return 1.0 / ((x - centre) * (x - centre) + width * width); };
    if (auto bad = right(integrate_endpoint_singular(f, 0.0, 1.0, options), expected, 10.0 * expected, options)) {
        return bad;
    }
    return right(integrate_adaptive(f, 0.0, 1.0, options), expected, 10.0 * expected, options);
}
// A wave that is analytic at both ends, by the rule for singular ends.
auto wave(double rate, double tolerance) -> fuzz::Verdict {
    const QuadratureOptions options{.absolute = tolerance, .relative = 0.0};
    return right(integrate_endpoint_singular([=](double x) { return std::cos(rate * x); }, 0.0, 1.0, options),
                 std::sin(rate) / rate, 1.0, options);
}
// x^p log(x) over [0, b] by bisection, at any tolerance: the logarithm changes its sign.
auto logarithmic_end(double b, double p, double tolerance) -> fuzz::Verdict {
    const double power = std::pow(b, p + 1.0) / (p + 1.0);
    const double scale = power * (1.0 + std::abs(std::log(b))) / (p + 1.0);
    const QuadratureOptions options{.absolute = tolerance * scale, .relative = 0.0};
    return right(integrate_adaptive([p](double x) { return std::pow(x, p) * std::log(x); }, 0.0, b, options),
                 power * (std::log(b) - 1.0 / (p + 1.0)), scale, options);
}
// x^p log(x)^k over [0, b].
auto algebraic_end(double b, double p) -> fuzz::Verdict {
    const double expected = std::pow(b, p + 1.0) / (p + 1.0);
    if (auto bad = right(integrate_endpoint_singular([p](double x) { return std::pow(x, p); }, 0.0, b),
                         expected, expected)) {
        return bad;
    }
    const double with_log = expected * (std::log(b) - 1.0 / (p + 1.0));
    return right(integrate_endpoint_singular([p](double x) { return std::pow(x, p) * std::log(x); }, 0.0, b),
                 with_log, expected * (1.0 + std::abs(std::log(b))) / (p + 1.0));
}
// x^p over [0, b] for p down to and below -1, at any tolerance: the domain of `algebraic_end` stops
// at -0.75, where nothing is lost near 0. An answer has a true error within its estimate, and a
// divergent integral has no answer.
auto strong_end(double b, double p, double tolerance) -> fuzz::Verdict {
    const QuadratureOptions options{.absolute = 0.0, .relative = tolerance};
    const auto f = [p](double x) { return std::pow(x, p); };
    const auto by_distance = [p](double, double from_a, double) { return std::pow(from_a, p); };
    for (const auto& r : {integrate_endpoint_singular(f, 0.0, b, options),
                          integrate_endpoint_distances(by_distance, 0.0, b, options),
                          integrate_adaptive(f, 0.0, b, options)}) {
        if (!r) {
            if (p > -0.9 && tolerance > 1e-9) {
                return "refused";
            }
            continue;
        }
        if (p <= -1.0) {
            return std::format("a divergent integral has the value {}", r->value);
        }
        const double expected = std::pow(b, p + 1.0) / (p + 1.0);
        if (auto bad = right(r, expected, expected, options)) {
            return bad;
        }
    }
    return fuzz::pass();
}
// constant + size x^p exp(-c x) over [0, 1], for layers so thin that every early sample is 0.
auto boundary_layer(double c, double p, double constant, double size) -> fuzz::Verdict {
    const double layer = std::exp(std::lgamma(p + 1.0) - (p + 1.0) * std::log(c));
    const double height = size / layer;  // the layer holds `size` of the integral
    const double expected = constant + size;
    const QuadratureOptions options{.absolute = 1e-10 * (std::abs(constant) + std::abs(size))};
    return right(integrate_endpoint_singular(
                     [=](double x) { return constant + height * std::pow(x, p) * std::exp(-c * x); }, 0.0, 1.0,
                     options),
                 expected, 100.0 * (std::abs(constant) + std::abs(size)), options);
}
// The beta function: algebraic at both ends, of any interval.
auto beta_integral(double a, double length, double p, double q) -> fuzz::Verdict {
    const double b = a + length;
    const double span = b - a;
    const double expected = std::pow(span, p + q + 1.0) *
                            std::exp(std::lgamma(p + 1.0) + std::lgamma(q + 1.0) - std::lgamma(p + q + 2.0));
    return right(integrate_endpoint_distances(
                     [=](double, double u, double v) { return std::pow(u, p) * std::pow(v, q); }, a, b),
                 expected, 10.0 * expected);
}
auto principal_value(double left, double right_side, double pole, double slope) -> fuzz::Verdict {
    // (1 + slope (x - pole)) / (x - pole)
    const double a = pole - left;
    const double b = pole + right_side;
    const double expected = std::log((b - pole) / (pole - a)) + slope * (b - a);
    const double scale = 1.0 + std::abs(slope) * (b - a) + std::abs(pole);
    const QuadratureOptions options{.absolute = 1e-10 * scale};
    const auto r = integrate_principal_value([=](double x) { return 1.0 + slope * (x - pole); }, a, b, pole, options);
    return right(r, expected, 1e3 * scale / std::min({1.0, left, right_side}), options);
}
// The product of exp(k_i x_i), and the volume with the sign of the orientation.
auto box(const std::vector<double>& rates) -> fuzz::Verdict {
    const std::vector<double> lower(rates.size(), -0.5);
    std::vector<double> upper(rates.size(), 1.0);
    upper.front() = -1.0;
    double expected = 1.0;
    for (const auto [k, a, b] : std::views::zip(rates, lower, upper)) {
        expected *= k == 0.0 ? b - a : std::exp(k * a) * std::expm1(k * (b - a)) / k;
    }
    // The number of boxes needed grows quickly with the dimension.
    const double tolerance = rates.size() <= 3 ? 1e-8 : 1e-5;
    const QuadratureOptions options{.absolute = tolerance, .relative = tolerance, .max_evaluations = 2'000'000};
    return right(integrate_box(
                     [&](std::span<const double> x) {
                         double sum = 0.0;
                         for (const auto [k, v] : std::views::zip(rates, x)) {
                             sum += k * v;
                         }
                         return std::exp(sum);
                     },
                     lower, upper, options),
                 expected, std::abs(expected), options);
}

// Peaks, bells and a corner peak over boxes at any tolerance, from Genz's families of test integrands.
auto smooth_box(const std::vector<double>& rates, double shift, double tolerance) -> fuzz::Verdict {
    const std::size_t n = rates.size();
    // What is reached with the budget: the number of boxes grows quickly with the dimension.
    const double reachable = std::max(tolerance, n == 2 ? 1e-8 : n == 3 ? 1e-5 : 1e-3);
    const QuadratureOptions options{.absolute = 0.0, .relative = reachable, .max_evaluations = 400'000};
    const std::vector<double> zero(n, 0.0);
    const std::vector<double> one(n, 1.0);
    double bell = 1.0;
    double peak_value = 1.0;
    double corner = 0.0;
    double corner_size = 0.0;
    for (const double k : rates) {
        bell *= std::sqrt(std::numbers::pi) / (2.0 * k) * (std::erf(k * (1.0 - shift)) + std::erf(k * shift));
        const double width = 1.0 / k;
        peak_value *= std::atan2(width, width * width - shift * (1.0 - shift)) / width;
    }
    // The integral of (1 + k . x)^-(n + 1) is an alternating sum over the corners.
    for (std::size_t signs = 0; signs < std::size_t{1} << n; ++signs) {
        double sum = 1.0;
        for (std::size_t rest = signs; const double k : rates) {
            sum += rest % 2 == 1 ? k : 0.0;
            rest /= 2;
        }
        corner += (std::popcount(signs) % 2 == 1 ? -1.0 : 1.0) / sum;
        corner_size += 1.0 / sum;
    }
    for (double factor = 0.0; const double k : rates) {
        factor += 1.0;
        corner /= k * factor;
        corner_size /= k * factor;
    }
    const auto over = [&](const auto& each, auto start, const auto& join) {
        return [&, start, join](std::span<const double> x) {
            double out = start;
            for (const auto [k, v] : std::views::zip(rates, x)) {
                out = join(out, each(k, v));
            }
            return out;
        };
    };
    const auto bell_part = [shift](double k, double v) { return std::exp(-k * k * (v - shift) * (v - shift)); };
    const auto peak_part = [shift](double k, double v) { return 1.0 / (1.0 / (k * k) + (v - shift) * (v - shift)); };
    const auto linear = [](double k, double v) { return k * v; };
    const FieldIntegrand corner_peak = [&, sum = over(linear, 1.0, std::plus{})](std::span<const double> x) {
        return std::pow(sum(x), -static_cast<double>(n) - 1.0);
    };
    // An answer has to be right; a refusal only says that the budget is spent.
    for (const auto& [f, expected, scale] :
         {std::tuple{FieldIntegrand{over(bell_part, 1.0, std::multiplies{})}, bell, bell},
          std::tuple{FieldIntegrand{over(peak_part, 1.0, std::multiplies{})}, peak_value, peak_value},
          std::tuple{corner_peak, corner, 100.0 * corner_size}}) {
        const auto r = integrate_box(f, zero, one, options);
        if (r == std::unexpected(MathError::not_converged)) {
            continue;
        }
        if (auto bad = right(r, expected, scale, options)) {
            return bad;
        }
    }
    return fuzz::pass();
}

// A rule integrates x^d for every d up to 2n - 1; `moment(d)` is the true value.
template <class Moment>
auto exact_to_degree(const Result<GaussRule>& rule, std::int64_t n, const Moment& moment) -> fuzz::Verdict {
    if (!rule) {
        return "refused";
    }
    if (rule->nodes.size() != static_cast<std::size_t>(n) || rule->weights.size() != rule->nodes.size() ||
        !std::ranges::is_sorted(rule->nodes, std::less_equal{})) {
        return "nodes are not distinct and ascending";
    }
    for (int d = 0; d < 2 * n; ++d) {
        double sum = 0.0;
        double size = 0.0;
        for (const auto [x, w] : std::views::zip(rule->nodes, rule->weights)) {
            if (w <= 0.0) {
                return "a weight is not positive";
            }
            sum += w * std::pow(x, d);
            size += w * std::pow(std::abs(x), d);
        }
        if (std::abs(sum - moment(d)) > 1e-12 * static_cast<double>(d + 1) * size) {
            return std::format("degree {}: {} instead of {}", d, sum, moment(d));
        }
    }
    return fuzz::pass();
}
auto legendre(std::int64_t n) -> fuzz::Verdict {
    return exact_to_degree(gauss_legendre(static_cast<std::size_t>(n)), n,
                           [](int d) { return d % 2 == 1 ? 0.0 : 2.0 / (d + 1.0); });
}
auto hermite(std::int64_t n) -> fuzz::Verdict {
    return exact_to_degree(gauss_hermite(static_cast<std::size_t>(n)), n,
                           [](int d) { return d % 2 == 1 ? 0.0 : std::tgamma(0.5 * (d + 1.0)); });
}
auto laguerre(std::int64_t n, double alpha) -> fuzz::Verdict {
    return exact_to_degree(gauss_laguerre(static_cast<std::size_t>(n), alpha), n,
                           [alpha](int d) { return std::tgamma(alpha + d + 1.0); });
}
// In powers of 1 + x the moments of the Jacobi weight are single beta functions.
auto jacobi(std::int64_t n, double alpha, double beta) -> fuzz::Verdict {
    auto rule = gauss_jacobi(static_cast<std::size_t>(n), alpha, beta);
    if (rule) {
        std::ranges::transform(rule->nodes, rule->nodes.begin(), [](double x) { return 1.0 + x; });
    }
    return exact_to_degree(rule, n, [=](int d) {
        return std::exp((alpha + beta + d + 1.0) * std::numbers::ln2 + std::lgamma(alpha + 1.0) +
                        std::lgamma(beta + d + 1.0) - std::lgamma(alpha + beta + d + 2.0));
    });
}
// Any limits and tolerances at all: an answer or a refusal, never a crash or a NaN.
auto any_limits(double a, double b, double tolerance) -> fuzz::Verdict {
    const QuadratureOptions options{.absolute = tolerance, .relative = 1e-6, .max_evaluations = 5000};
    const auto f = [](double x) { return 1.0 / (1.0 + std::abs(x)); };
    for (const auto& r : {integrate_adaptive(f, a, b, options), integrate_endpoint_singular(f, a, b, options),
                          integrate_principal_value(f, a, b, 0.5 * a + 0.5 * b, options)}) {
        if (r && !(std::isfinite(r->value) && std::isfinite(r->error) && r->evaluations <= 5100)) {
            return "a non-finite answer, or too many evaluations";
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    using fuzz::magnitudes;
    using fuzz::reals;
    const auto exponent = reals(-0.75, 3.0);
    return fuzz::Suite("fuzz: nimblecas.quadrature", 400)
        .function("integrate_adaptive", damped_wave, reals(-3.0, 3.0), reals(-3.0, 3.0), reals(-3.0, 3.0),
                  reals(-40.0, 40.0))
        .law("integrate_adaptive over infinite ranges", gaussian, reals(-50.0, 50.0), magnitudes(-1.0, 2.0))
        .function("integrate_endpoint_singular", algebraic_end, magnitudes(-6.0, 6.0), exponent)
        .law("peaks at any tolerance", peak, reals(-0.2, 1.2), magnitudes(-2.0, 0.0), magnitudes(-12.0, -1.0))
        .law("waves at any tolerance", wave, reals(1.0, 60.0), magnitudes(-12.0, -1.0))
        .law("logarithms at any tolerance", logarithmic_end, magnitudes(-3.0, 3.0), reals(-0.9, 3.0),
             magnitudes(-12.0, -1.0))
        .law("smooth functions over boxes", smooth_box, fuzz::vectors_of(reals(0.2, 5.0), 2, 5), reals(0.0, 1.0),
             magnitudes(-8.0, -1.0))
        .law("strong singularities", strong_end, magnitudes(-6.0, 6.0), reals(-1.05, -0.7), magnitudes(-10.0, -1.0))
        .law("boundary layers", boundary_layer, magnitudes(2.0, 30.0), reals(-0.75, 3.0), reals(-2.0, 2.0),
             reals(0.1, 2.0))
        .function("integrate_endpoint_distances", beta_integral, reals(-100.0, 100.0), magnitudes(-2.0, 2.0),
                  exponent, exponent)
        .function("integrate_principal_value", principal_value, magnitudes(-2.0, 1.0), magnitudes(-2.0, 1.0),
                  reals(-5.0, 5.0), reals(-5.0, 5.0))
        .function("integrate_box", box, fuzz::vectors_of(reals(-2.0, 2.0), 2, 5))
        .function("gauss_legendre", legendre, integers(1, 60))
        .function("gauss_hermite", hermite, integers(1, 40))
        .function("gauss_laguerre", laguerre, integers(1, 40), reals(-0.99, 20.0))
        .function("gauss_jacobi", jacobi, integers(1, 40), reals(-0.99, 20.0), reals(-0.99, 20.0))
        .law("any limits", any_limits, fuzz::any_real(), fuzz::any_real(), magnitudes(-15.0, 3.0))
        .run();
}
