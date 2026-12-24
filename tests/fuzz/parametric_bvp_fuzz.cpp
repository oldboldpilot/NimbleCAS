// Fuzz tests for nimblecas.parametric_bvp (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Problems whose parameters are known in advance: strings under a constant load that varies from piece to piece,
// rates of growth, and frequencies.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.fuzz;
import nimblecas.odesolve;
import nimblecas.parametric_bvp;

using namespace nimblecas;

namespace {

using In = std::span<const double>;
using Out = std::span<double>;
using Done = Result<void>;

// Within ten times the estimate, which is of the size of the error and no bound, or within rounding.
auto near(double got, double expected, double estimate) -> bool {
    return std::abs(got - expected) <= 10.0 * estimate + 1e-10 * (1.0 + std::abs(expected));
}

// y' = p y + q with y(a) and values at two more points drawn from the solution.
auto growth(double p, double q, double start, double first, double second) -> fuzz::Verdict {
    const auto exact = [&](double t) { return start * std::exp(p * t) + q * std::expm1(p * t) / p; };
    if (std::abs(p) < 0.1 || std::abs(p * start + q) < 0.1) {
        return fuzz::skip();  // y hardly depends on t, and does not tell the parameters
    }
    const std::vector<double> points{0.0, first, first + second};
    const auto s = solve_parametric_bvp({.rhs = [](double, In y, In u, Out d) -> Done {
                                             d[0] = u[0] * y[0] + u[1];
                                             return {};
                                         },
                                         .conditions = [&](In y, In, Out r) -> Done {
                                             for (auto [v, at, t] : std::views::zip(r, y, points)) {
                                                 v = at - exact(t);
                                             }
                                             return {};
                                         },
                                         .points = points,
                                         .guess = [&](double t) { return std::vector{exact(t)}; },
                                         .parameters = {p * 1.1, q}},
                                        {.tolerance = 1e-7});
    if (!s) {
        return "refused";
    }
    const auto u = s->parameters();
    const auto e = s->parameter_errors();
    const double middle = first + 0.4 * second;
    // Three values that are nearly on a line tell p and q badly: the residual may move them by this much.
    const double loose = 1e-6 * (1.0 + std::abs(start) + std::abs(q)) / (p * p * first * second * std::min(1.0, std::abs(p * start + q)));
    return near(u[0], p, e[0] + loose) && near(u[1], q, e[1] + loose * (1.0 + std::abs(q / p) + std::abs(start))) && near(s->at(middle)->at(0), exact(middle), s->error() + 1e-6 * (1.0 + std::abs(exact(middle))))
               ? fuzz::pass()
               : fuzz::Verdict{std::format("p = {} +- {}, q = {} +- {}", u[0], e[0], u[1], e[1])};
}
// y'' = -w^2 y, y(0) = y(length) = 0, y'(0) = 1 has w = k pi / length.
auto frequency(double length, std::int64_t k, double off) -> fuzz::Verdict {
    const double w = static_cast<double>(k) * std::numbers::pi / length;
    const auto s = solve_parametric_bvp({.rhs = [](double, In y, In u, Out d) -> Done {
                                             d[0] = y[1];
                                             d[1] = -u[0] * u[0] * y[0];
                                             return {};
                                         },
                                         .conditions = [](In y, In, Out r) -> Done {
                                             r[0] = y[0];
                                             r[1] = y[1] - 1.0;
                                             r[2] = y[2];
                                             return {};
                                         },
                                         .points = {0.0, length},
                                         .guess = [&](double t) { return std::vector{std::sin(w * t) / w, std::cos(w * t)}; },
                                         .parameters = {w * (1.0 + off)}},
                                        {});
    if (!s) {
        return "refused";
    }
    return near(s->parameters()[0], w, s->parameter_errors()[0]) ? fuzz::pass() : fuzz::Verdict{std::format("{} instead of {}", s->parameters()[0], w)};
}
// y'' = the load of each piece, held at both ends: a parabola on each piece, which the method finds without error.
auto string(const std::vector<double>& loads, const std::vector<double>& widths) -> fuzz::Verdict {
    std::vector<double> points{0.0};
    for (std::size_t i = 0; i < loads.size(); ++i) {
        points.push_back(points.back() + widths.at(i % widths.size()));
    }
    const auto load_at = [&](double t) {
        const auto piece = std::ranges::upper_bound(points, t) - points.begin() - 1;
        return loads.at(std::min(static_cast<std::size_t>(piece), loads.size() - 1));
    };
    const auto s = solve_parametric_bvp({.rhs = [&](double t, In y, In, Out d) -> Done {
                                             d[0] = y[1];
                                             d[1] = load_at(t);
                                             return {};
                                         },
                                         .conditions = [](In y, In, Out r) -> Done {
                                             r[0] = y.front();
                                             r[1] = y.last(2).front();
                                             return {};
                                         },
                                         .points = points,
                                         .guess = [](double) { return std::vector{0.0, 0.0}; },
                                         .parameters = {}},
                                        {});
    if (!s) {
        return "refused";
    }
    // The slope changes by the sum of load times width between two points.
    double expected = 0.0;
    for (const auto [ends, load] : std::views::zip(points | std::views::adjacent<2>, loads)) {
        const auto [a, b] = ends;
        expected += load * (b - a);
    }
    const auto ends = zip_results(s->at(0.0), s->at(points.back()));
    const double got = std::get<1>(*ends).at(1) - std::get<0>(*ends).at(1);
    return std::abs(got - expected) < 1e-9 * points.back() * 10.0 && std::abs(std::get<1>(*ends).at(0)) < 1e-6 ? fuzz::pass()
                                                                                                             : fuzz::Verdict{std::format("{} instead of {}", got, expected)};
}
auto contract(const std::vector<double>& points, const std::vector<double>& parameters, double start, double tolerance) -> fuzz::Verdict {
    const auto s = solve_parametric_bvp({.rhs = [](double t, In y, In u, Out d) -> Done {
                                             d[0] = u.empty() ? t : u[0] * y[0];
                                             return {};
                                         },
                                         .conditions = [&](In y, In u, Out r) -> Done {
                                             std::ranges::fill(r, 0.0);
                                             r[0] = y.front() - start;
                                             if (!u.empty()) {
                                                 r[1] = y.back() - 2.0;
                                             }
                                             return {};
                                         },
                                         .points = points,
                                         .guess = [&](double) { return std::vector{start}; },
                                         .parameters = parameters},
                                        {.tolerance = tolerance, .max_intervals = 100});
    return !s || (std::isfinite(s->error()) && std::isfinite(s->at(points.front())->at(0))) ? fuzz::pass() : fuzz::Verdict{"not finite"};
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    using fuzz::reals;
    using fuzz::vectors_of;
    return fuzz::Suite("fuzz: nimblecas.parametric_bvp", 100)
        .law("growth", growth, reals(-2.0, 2.0), reals(-2.0, 2.0), reals(-2.0, 2.0), reals(0.3, 1.5), reals(0.3, 1.5))
        .law("frequency", frequency, reals(0.2, 5.0), integers(1, 4), reals(-0.05, 0.05))
        .law("string", string, vectors_of(reals(-2.0, 2.0), 1, 5), vectors_of(reals(0.2, 1.0), 1, 5))
        .law("contract", contract, vectors_of(fuzz::any_real(), 1, 3), vectors_of(fuzz::any_real(), 0, 2), fuzz::any_real(), fuzz::any_real())
        .excluded("solve_parametric_bvp", "all of the laws")
        .run();
}
