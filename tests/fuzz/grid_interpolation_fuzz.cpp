// Fuzz tests for nimblecas.grid_interpolation (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Polynomials that a method reproduces, on drawn nodes in one to three variables; and the smoothness, the
// monotony and the integrals of interpolants through drawn values.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.fuzz;
import nimblecas.grid_interpolation;

using namespace nimblecas;

namespace {

// Ascending nodes from 0 with these widths, and the point at a fraction of the range.
auto nodes_from(const std::vector<double>& widths) -> std::vector<double> {
    std::vector<double> nodes{0.0};
    for (const double w : widths) {
        nodes.push_back(nodes.back() + w);
    }
    return nodes;
}
// The polynomial (x + 1)^n and its derivatives and integral.
auto power(double x, int n, int order) -> double {
    double factor = 1.0;
    for (int k = 0; k < order; ++k) {
        factor *= static_cast<double>(n - k);
    }
    return factor == 0.0 ? 0.0 : factor * std::pow(x + 1.0, n - order);
}
auto power_integral(double a, double b, int n) -> double {
    return (std::pow(b + 1.0, n + 1) - std::pow(a + 1.0, n + 1)) / (n + 1.0);
}

// Products of powers, of the degree that the number of nodes allows.
auto reproduces(const std::vector<double>& widths, const std::vector<std::int64_t>& degrees, double at, bool cubic) -> fuzz::Verdict {
    const auto nodes = nodes_from(widths);
    const int most = cubic ? std::min<int>(3, static_cast<int>(widths.size())) : 1;
    const auto n = degrees | std::views::transform([most](std::int64_t d) { return std::min(static_cast<int>(d), most); }) |
                   std::ranges::to<std::vector>();
    const std::size_t variables = n.size();
    std::vector<double> values{1.0};
    for (const int degree : n) {
        std::vector<double> next;
        for (const double v : values) {
            for (const double x : nodes) {
                next.push_back(v * power(x, degree, 0));
            }
        }
        values = std::move(next);
    }
    const auto g = GridInterpolant::make(GridAxes(variables, nodes), values, cubic ? GridMethod::cubic : GridMethod::linear);
    if (!g || g->axes().size() != variables) {
        return "refused";
    }
    const double x = at * nodes.back();
    const std::vector<double> point(variables, x);
    const double size = std::pow(nodes.back() + 1.0, 3.0 * static_cast<double>(variables));
    const double narrow = std::ranges::min(widths);
    for (int order = 0; order <= most; ++order) {
        // The derivative with respect to the last variable, of the value with respect to the others.
        std::vector<int> orders(variables);
        orders.back() = order;
        double expected = 1.0;
        for (const auto& [degree, k] : std::views::zip(n, orders)) {
            expected *= power(x, degree, k);
        }
        const auto value = g->derivative(point, orders);
        if (!value || std::abs(*value - expected) > 1e-12 * size * std::pow(narrow, -order)) {
            return std::format("derivative {}: {} instead of {}", order, value.value_or(-1.0), expected);
        }
    }
    const auto gradient = g->gradient(point);
    const auto value = g->evaluate(point);
    if (!gradient || !value || std::abs(gradient->front() * power(x, n.front(), 0) - *value * power(x, n.front(), 1)) > 1e-11 * size * size / narrow) {
        return "the gradient";
    }
    double integral = 1.0;
    for (const int degree : n) {
        integral *= power_integral(0.5 * x, nodes.back(), degree);
    }
    const auto sum = g->integral(std::vector<double>(variables, 0.5 * x), std::vector<double>(variables, nodes.back()));
    return sum && std::abs(*sum - integral) <= 1e-12 * size * std::pow(nodes.back() + 1.0, static_cast<double>(variables))
               ? fuzz::pass()
               : std::format("integral {} instead of {}", sum.value_or(-1.0), integral);
}

// Through any values: they are met at the nodes, and one-sided derivatives there agree as the method promises.
auto smooth(const std::vector<double>& widths, const std::vector<double>& heights, std::int64_t method) -> fuzz::Verdict {
    const auto nodes = nodes_from(widths);
    std::vector<double> values;
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        values.push_back(heights.at(i % heights.size()) + static_cast<double>(i % 3));
    }
    const auto kind = std::array{GridMethod::linear, GridMethod::cubic, GridMethod::monotone}.at(static_cast<std::size_t>(method));
    const auto g = GridInterpolant::make({nodes}, values, kind);
    if (!g) {
        return "refused";
    }
    const double narrow = std::ranges::min(widths);
    const double wide = std::ranges::max(widths);
    // The spline amplifies the data by at most about the ratio of neighbouring widths.
    const double size = 100.0 * std::pow(wide / narrow, 2.0);
    for (const auto& [x, y] : std::views::zip(nodes, values)) {
        const auto v = g->evaluate(std::vector{x});
        if (!v || std::abs(*v - y) > 1e-13 * size) {
            return std::format("{} instead of {} at the node {}", v.value_or(-1.0), y, x);
        }
    }
    const int continuous = kind == GridMethod::cubic ? 2 : kind == GridMethod::monotone ? 1 : 0;
    for (const double x : nodes | std::views::drop(1) | std::views::take(nodes.size() - 2)) {
        for (int order = 0; order <= continuous; ++order) {
            const double step = 1e-9 * narrow;
            const auto pair = zip_results(g->derivative(std::vector{x - step}, std::vector{order}), g->derivative(std::vector{x}, std::vector{order}));
            if (!pair || std::abs(std::get<0>(*pair) - std::get<1>(*pair)) > 1e-6 * size * std::pow(narrow, -order)) {
                return std::format("derivative {} jumps at {}", order, x);
            }
        }
    }
    if (kind != GridMethod::cubic) {
        for (const auto& [xs, ys] : std::views::zip(nodes | std::views::adjacent<2>, values | std::views::adjacent<2>)) {
            const auto [low, high] = std::minmax(std::get<0>(ys), std::get<1>(ys));
            double before = std::get<0>(ys);
            for (const double t : {0.1, 0.35, 0.5, 0.8, 0.95}) {
                const auto v = g->evaluate(std::vector{std::lerp(std::get<0>(xs), std::get<1>(xs), t)});
                if (!v || *v < low - 1e-12 || *v > high + 1e-12 || (*v - before) * (std::get<1>(ys) - std::get<0>(ys)) < -1e-12) {
                    return "not monotone between two nodes";
                }
                before = *v;
            }
        }
    }
    return fuzz::pass();
}
auto additive(const std::vector<double>& widths, const std::vector<double>& heights, double a, double b, double c) -> fuzz::Verdict {
    const auto nodes = nodes_from(widths);
    std::vector<double> values;
    for (std::size_t i = 0; i < nodes.size() * nodes.size(); ++i) {
        values.push_back(heights.at(i % heights.size()));
    }
    const auto g = GridInterpolant::make({nodes, nodes}, values, GridMethod::cubic);
    if (!g) {
        return "refused";
    }
    const double end = nodes.back();
    const auto part = [&](double from, double to) { return g->integral(std::vector{from * end, 0.1 * end}, std::vector{to * end, 0.7 * end}); };
    const auto sums = zip_results(part(a, b), part(b, c), part(a, c));
    if (!sums) {
        return "refused an integral";
    }
    const auto [ab, bc, ac] = *sums;
    const double size = std::pow(std::ranges::max(widths) / std::ranges::min(widths), 4.0) * end * end;
    return std::abs(ab + bc - ac) <= 1e-12 * size ? fuzz::pass() : fuzz::Verdict{"the integral is not additive"};
}
auto contract(const std::vector<double>& nodes, const std::vector<double>& values, const std::vector<double>& point, std::int64_t method, std::int64_t order)
    -> fuzz::Verdict {
    const auto g = GridInterpolant::make({nodes}, values, static_cast<GridMethod>(method));
    if (!g) {
        return fuzz::pass();
    }
    const std::vector<int> orders(point.size(), static_cast<int>(order));
    const auto sound = [](const Result<double>& r) { return !r || std::isfinite(*r); };
    const auto mid = std::vector{std::midpoint(nodes.front(), nodes.back())};
    const auto gradient = g->gradient(mid);
    return sound(g->evaluate(point)) && sound(g->derivative(point, orders)) && sound(g->integral(point, mid)) && sound(g->evaluate(mid)) &&
                   (!gradient || std::isfinite(gradient->front()))
               ? fuzz::pass()
               : fuzz::Verdict{"not finite"};
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    using fuzz::reals;
    using fuzz::vectors_of;
    return fuzz::Suite("fuzz: nimblecas.grid_interpolation", 300)
        .law("reproduces", reproduces, vectors_of(reals(0.2, 1.0), 1, 6), vectors_of(integers(0, 3), 1, 3), reals(0.0, 1.0), fuzz::one_of(std::vector{false, true}))
        .law("smooth", smooth, vectors_of(reals(0.1, 1.0), 2, 12), vectors_of(reals(-5.0, 5.0), 1, 12), integers(0, 2))
        .law("additive", additive, vectors_of(reals(0.2, 1.0), 1, 8), vectors_of(reals(-5.0, 5.0), 1, 30), reals(0.0, 1.0), reals(0.0, 1.0), reals(0.0, 1.0))
        .law("contract", contract, vectors_of(fuzz::any_real(), 0, 4), vectors_of(fuzz::any_real(), 0, 4), vectors_of(fuzz::any_real(), 0, 2), integers(0, 2), integers(-2, 9))
        .run();
}
