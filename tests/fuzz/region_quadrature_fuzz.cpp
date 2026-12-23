// Fuzz tests for nimblecas.region_quadrature (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Monomials and exponentials whose integrals have closed forms, on drawn simplices, balls and boxes; the error
// returned has to cover the difference.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.quadrature;
import nimblecas.region_quadrature;

using namespace nimblecas;

namespace {

using Point = std::span<const double>;

auto factorial(std::int64_t n) -> double { return std::tgamma(static_cast<double>(n) + 1.0); }

// What is wrong, or nothing.
auto covered(const Result<QuadratureResult>& r, double expected, double scale) -> std::string {
    if (!r) {
        return std::format("refused with {}", static_cast<int>(r.error()));
    }
    const double error = std::abs(r->value - expected);
    return error <= r->error + 1e-13 * scale ? "" : std::format("{} +- {} instead of {}", r->value, r->error, expected);
}
auto verdict(const std::string& fault) -> fuzz::Verdict { return fault.empty() ? fuzz::pass() : fuzz::Verdict{fault}; }

auto rule(const std::vector<std::int64_t>& powers, std::int64_t extra) -> fuzz::Verdict {
    // In barycentric coordinates the mean of prod x_j^a_j is n! prod a_j! / (sum a_j + n)!.
    const auto n = static_cast<std::int64_t>(powers.size()) - 1;
    const std::int64_t degree = std::ranges::fold_left(powers, std::int64_t{0}, std::plus{});
    const auto r = simplex_rule(static_cast<int>(n), static_cast<int>(degree / 2 + extra));
    if (degree / 2 + extra > 10) {
        return r ? fuzz::Verdict{"an order above 10"} : fuzz::pass();
    }
    if (!r) {
        return "refused";
    }
    double expected = factorial(n) / factorial(degree + n);
    for (const auto a : powers) {
        expected *= factorial(a);
    }
    double sum = 0.0;
    double weights = 0.0;
    for (const auto& [x, w] : std::views::zip(r->coordinates, r->weights)) {
        double term = w;
        double all = 0.0;
        for (const auto [v, a] : std::views::zip(x, powers)) {
            term *= std::pow(v, static_cast<double>(a));
            all += v;
        }
        if (std::abs(all - 1.0) > 1e-14) {
            return "coordinates without the sum 1";
        }
        sum += term;
        weights += w;
    }
    return std::abs(weights - 1.0) < 1e-14 * r->magnification && std::abs(sum - expected) <= 1e-14 * r->magnification
               ? fuzz::pass()
               : fuzz::Verdict{std::format("{} instead of {}", sum, expected)};
}
// The integral of exp(a x) over a simplex is n! volume times the divided difference of exp at the values of a x at
// the vertices (Hermite and Genocchi).
auto exponential(const std::vector<double>& slope, const std::vector<double>& corners) -> fuzz::Verdict {
    const std::size_t n = slope.size();
    IntegrationSimplex simplex;
    for (std::size_t i = 0; i <= n; ++i) {
        std::vector<double> p;
        for (std::size_t j = 0; j < n; ++j) {
            p.push_back(corners.at((i * n + j) % corners.size()) + (i == j + 1 ? 2.0 : 0.0));
        }
        simplex.push_back(std::move(p));
    }
    std::vector<double> at;
    for (const auto& p : simplex) {
        at.push_back(std::ranges::fold_left(std::views::zip_transform(std::multiplies{}, p, slope), 0.0, std::plus{}));
    }
    std::ranges::sort(at);
    // Differences of close values lose digits.
    for (const auto [a, b] : at | std::views::adjacent<2>) {
        if (b - a < 0.05) {
            return fuzz::skip();
        }
    }
    std::vector<double> table = at | std::views::transform([](double v) { return std::exp(v); }) | std::ranges::to<std::vector>();
    for (std::size_t width = 1; width <= n; ++width) {
        for (std::size_t i = 0; i + width <= n; ++i) {
            table.at(i) = (table.at(i + 1) - table.at(i)) / (at.at(i + width) - at.at(i));
        }
    }
    const auto volume = simplex_volume(simplex);
    if (!volume) {
        return "no volume";
    }
    const double expected = table.front() * *volume * factorial(static_cast<std::int64_t>(n));
    const auto f = [&](Point x) { return std::exp(std::ranges::fold_left(std::views::zip_transform(std::multiplies{}, x, slope), 0.0, std::plus{})); };
    const auto r = integrate_simplices(f, std::array{simplex}, {.absolute = 0.0, .relative = n < 3 ? 1e-9 : n < 4 ? 1e-6 : 1e-3});
    return verdict(covered(r, expected, *volume * std::exp(at.back()) * std::pow(20.0, static_cast<double>(n))));
}
// Prod x_j^a_j over the sphere of radius r is 2 r^(n - 1 + sum a) prod gamma((a_j + 1) / 2) / gamma((n + sum a) / 2) for even
// a_j, and 0 with an odd one; over the ball it is that times r / (n + sum a).
auto monomials(const std::vector<std::int64_t>& powers, double radius) -> fuzz::Verdict {
    const auto n = static_cast<double>(powers.size());
    const auto degree = static_cast<double>(std::ranges::fold_left(powers, std::int64_t{0}, std::plus{}));
    double expected = 2.0 * std::pow(radius, n - 1.0 + degree) / std::tgamma(0.5 * (n + degree));
    for (const auto a : powers) {
        expected *= a % 2 == 0 ? std::tgamma(0.5 * static_cast<double>(a + 1)) : 0.0;
    }
    const auto f = [&](Point x) {
        double value = 1.0;
        for (const auto [v, a] : std::views::zip(x, powers)) {
            value *= std::pow(v, static_cast<double>(a));
        }
        return value;
    };
    const double size = 20.0 * std::pow(radius, n - 1.0 + degree);
    const Ball ball{.centre = std::vector<double>(powers.size()), .radius = radius};
    const QuadratureOptions options{.absolute = 1e-5 * size * std::min(1.0, radius), .relative = 1e-6};
    const std::string surface = powers.size() > 1 ? covered(integrate_sphere(f, ball, options), expected, size) : "";
    return verdict(surface.empty() ? covered(integrate_ball(f, ball, options), expected * radius / (n + degree), size * radius) : surface);
}
auto unbounded(const std::vector<double>& rates, const std::vector<double>& starts) -> fuzz::Verdict {
    constexpr double kInf = std::numeric_limits<double>::infinity();
    std::vector<double> lower;
    std::vector<double> upper;
    double expected = 1.0;
    std::size_t k = 0;
    for (const double rate : rates) {
        const double a = starts.at(k % starts.size());
        lower.push_back(k % 3 == 1 ? -kInf : a);
        upper.push_back(k % 3 == 0 ? kInf : k % 3 == 1 ? a : a + 1.0);
        expected *= k % 3 == 2 ? (1.0 - std::exp(-rate)) / rate : 1.0 / rate;
        ++k;
    }
    // exp(-rate |x - start|), which falls from 1 at the finite limit.
    const auto f = [&](Point x) {
        double sum = 0.0;
        for (const auto [i, v] : x | std::views::enumerate) {
            const auto j = static_cast<std::size_t>(i);
            sum += rates.at(j) * std::abs(v - starts.at(j % starts.size()));
        }
        return std::exp(-sum);
    };
    return verdict(covered(integrate_unbounded_box(f, lower, upper, {.absolute = 0.0, .relative = rates.size() < 3 ? 1e-6 : 1e-3}), expected, expected));
}
auto contract(const std::vector<double>& data, double radius, double absolute, double relative, std::int64_t order) -> fuzz::Verdict {
    const QuadratureOptions options{.absolute = absolute, .relative = relative, .max_evaluations = 2000};
    const auto f = [](Point x) { return x[0] * x[0] - 1.0 / x[0]; };
    const auto sound = [](const Result<QuadratureResult>& r) { return !r || (std::isfinite(r->value) && r->error >= 0.0); };
    IntegrationSimplex simplex;
    for (const double x : data) {
        simplex.push_back({x, data.front() - x});
    }
    const auto volume = simplex_volume(simplex);
    const auto rule = simplex_rule(static_cast<int>(data.size()), static_cast<int>(order));
    const Ball ball{.centre = data, .radius = radius};
    return sound(integrate_simplices(f, std::array{simplex}, options)) && sound(integrate_ball(f, ball, options)) && sound(integrate_sphere(f, ball, options)) &&
                   sound(integrate_unbounded_box(f, data, std::vector<double>(data.size(), radius), options)) && (!volume || std::isfinite(*volume)) &&
                   (!rule || std::isfinite(rule->magnification))
               ? fuzz::pass()
               : fuzz::Verdict{"not finite"};
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    using fuzz::reals;
    using fuzz::vectors_of;
    return fuzz::Suite("fuzz: nimblecas.region_quadrature", 200)
        .law("rule", rule, vectors_of(integers(0, 3), 2, 6), integers(0, 3))
        .law("exponential", exponential, vectors_of(reals(-1.5, 1.5), 1, 5), vectors_of(reals(-1.0, 1.0), 1, 30))
        .law("monomials", monomials, vectors_of(integers(0, 4), 1, 3), reals(0.2, 3.0))
        .law("unbounded", unbounded, vectors_of(reals(0.3, 3.0), 1, 3), vectors_of(reals(-3.0, 3.0), 1, 3))
        .law("contract", contract, vectors_of(fuzz::any_real(), 1, 4), fuzz::any_real(), fuzz::any_real(), fuzz::any_real(), integers(-1, 11))
        .excluded("simplex_rule", "rule, contract")
        .excluded("simplex_volume", "exponential, contract")
        .excluded("integrate_simplices", "exponential, contract")
        .excluded("integrate_ball", "monomials, contract")
        .excluded("integrate_sphere", "monomials, contract")
        .excluded("integrate_unbounded_box", "unbounded, contract")
        .run();
}
