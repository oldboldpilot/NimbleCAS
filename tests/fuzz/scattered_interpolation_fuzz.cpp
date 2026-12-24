// Fuzz tests for nimblecas.scattered_interpolation (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// On drawn points: the data are met, planes are reproduced, units do not matter, and the errors of the
// cross-validation are those of the interpolants that leave a point out.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.fuzz;
import nimblecas.scattered_interpolation;

using namespace nimblecas;

namespace {

using Point = std::vector<double>;
using Points = std::vector<Point>;

auto gather(const std::vector<double>& data, std::size_t variables) -> Points {
    Points points;
    std::size_t k = 0;
    for (std::size_t i = 0; i < std::min<std::size_t>(30, 2 * variables + data.size()); ++i) {
        Point p;
        for (std::size_t j = 0; j < variables; ++j, ++k) {
            // A point of an even sequence, moved a little by the drawn number.
            p.push_back(std::fmod(static_cast<double>(i + 1) * std::sqrt(static_cast<double>(j * j + 2)), 1.0) + 0.02 * data.at(k % data.size()));
        }
        points.push_back(std::move(p));
    }
    return points;
}
auto nearest_pair(const Points& points) -> double {
    double least = 1.0;
    for (std::size_t i = 0; i < points.size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            double sum = 0.0;
            for (const auto [a, b] : std::views::zip(points.at(i), points.at(j))) {
                sum += (a - b) * (a - b);
            }
            least = std::min(least, std::sqrt(sum));
        }
    }
    return least;
}
auto kernel_of(std::int64_t k) -> RadialKernel { return static_cast<RadialKernel>(k); }

auto meets(const std::vector<double>& data, std::int64_t variables, std::int64_t kernel, double unit) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(variables);
    const Points points = gather(data, n);
    const double least = nearest_pair(points);
    if (least < 1e-2) {
        return fuzz::skip();
    }
    std::vector<double> values;
    for (std::size_t i = 0; i < points.size(); ++i) {
        values.push_back(data.at(i % data.size()) + static_cast<double>(i % 3));
    }
    const RadialOptions options{.kernel = kernel_of(kernel), .scale = 0.2};
    const auto s = RadialInterpolant::make(points, values, options);
    if (!s) {
        // Many of these are too flat for the gaussian, whose condition grows faster than any power.
        return options.kernel == RadialKernel::gaussian && points.size() > 15 ? fuzz::skip() : fuzz::Verdict{"refused"};
    }
    for (const auto& [p, v] : std::views::zip(points, values)) {
        const auto value = s->evaluate(p);
        if (!value || std::abs(*value - v) > s->rounding()) {
            return std::format("{} instead of {}", value.value_or(-1.0), v);
        }
    }
    if (s->rounding() > 1e-8) {
        return fuzz::skip();  // flat for this many points: the differences below are noise
    }
    // Lengths in another unit.
    Points other = points;
    for (auto& p : other) {
        for (double& x : p) {
            x = x * unit + 3.0 * unit;
        }
    }
    const auto moved = RadialInterpolant::make(other, values, {.kernel = options.kernel, .scale = 0.2 * unit});
    const Point middle(n, 0.45);
    const Point moved_middle(n, 0.45 * unit + 3.0 * unit);
    const auto pair = zip_results(s->evaluate(middle), moved.and_then([&](const auto& f) { return f.evaluate(moved_middle); }));
    if (!pair || std::abs(std::get<0>(*pair) - std::get<1>(*pair)) > 1e-9 + 1000.0 * s->rounding()) {
        return "another unit gives another value";
    }
    // The gradient by differences.
    const auto gradient = s->gradient(middle);
    if (!gradient) {
        return "no gradient";
    }
    for (std::size_t j = 0; j < n; ++j) {
        Point more = middle;
        Point less = middle;
        more.at(j) += 1e-6;
        less.at(j) -= 1e-6;
        const double difference = (*s->evaluate(more) - *s->evaluate(less)) / 2e-6;
        const double size = 1.0 / least + std::abs(difference);
        if (std::abs(gradient->at(j) - difference) > 1e-3 * size) {
            return std::format("slope {} instead of {}", gradient->at(j), difference);
        }
    }
    return fuzz::pass();
}
// A plane has no bending, so smoothing leaves it alone.
auto plane(const std::vector<double>& data, std::int64_t variables, double smoothing, bool cubic, std::int64_t neighbours) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(variables);
    const Points points = gather(data, n);
    if (nearest_pair(points) < 1e-2) {
        return fuzz::skip();
    }
    const auto at = [&](const Point& p) {
        double sum = 2.0;
        for (std::size_t j = 0; j < p.size(); ++j) {
            sum += data.at(j % data.size()) * p.at(j);
        }
        return sum;
    };
    const auto values = points | std::views::transform(at) | std::ranges::to<std::vector>();
    const auto s = RadialInterpolant::make(points, values,
                                           {.kernel = cubic ? RadialKernel::cubic : RadialKernel::thin_plate,
                                            .smoothing = smoothing,
                                            .neighbours = neighbours == 0 ? 0 : static_cast<std::size_t>(neighbours) + 2 * n + 2});
    const Point far(n, 1.7);
    const auto value = s.and_then([&](const auto& f) { return f.evaluate(far); });
    if (!value) {
        // The nearest points may lie in a plane of a lower dimension.
        return neighbours > 0 ? fuzz::skip() : fuzz::Verdict{"refused"};
    }
    return std::abs(*value - at(far)) < 1e-6 ? fuzz::pass() : fuzz::Verdict{std::format("{} instead of {}", *value, at(far))};
}
auto cross_validation(const std::vector<double>& data, std::int64_t variables, std::int64_t kernel, double smoothing, std::int64_t which) -> fuzz::Verdict {
    Points points = gather(data, static_cast<std::size_t>(variables));
    if (nearest_pair(points) < 1e-2) {
        return fuzz::skip();
    }
    std::vector<double> values;
    for (std::size_t i = 0; i < points.size(); ++i) {
        values.push_back(data.at(i % data.size()) + static_cast<double>(i % 3));
    }
    const RadialOptions options{.kernel = kernel_of(kernel), .scale = 0.2, .smoothing = smoothing};
    const auto all = RadialInterpolant::make(points, values, options);
    const auto errors = all.and_then([](const auto& f) { return f.leave_one_out(); });
    const auto i = static_cast<std::ptrdiff_t>(static_cast<std::size_t>(which) % points.size());
    const Point p = *std::next(points.begin(), i);
    const double v = *std::next(values.begin(), i);
    points.erase(std::next(points.begin(), i));
    values.erase(std::next(values.begin(), i));
    const auto others = RadialInterpolant::make(points, values, options).and_then([&](const auto& f) { return f.evaluate(p); });
    if (!errors || !others) {
        return errors.has_value() == others.has_value() ? fuzz::skip() : fuzz::Verdict{"one of two ways refused"};
    }
    const double expected = v - *others;
    const double got = *std::next(errors->begin(), i);
    return std::abs(got - expected) <= (1e-8 + 1000.0 * all->rounding()) * (1.0 + std::abs(expected)) ? fuzz::pass() : fuzz::Verdict{std::format("{} instead of {}", got, expected)};
}
auto contract(const std::vector<double>& data, const std::vector<double>& point, std::int64_t kernel, double scale, double smoothing) -> fuzz::Verdict {
    Points points;
    for (const double x : data) {
        points.push_back({x, data.front() - x});
    }
    const auto s = RadialInterpolant::make(points, data, {.kernel = kernel_of(kernel), .scale = scale, .smoothing = smoothing});
    if (!s) {
        return fuzz::pass();
    }
    const auto value = s->evaluate(point);
    const auto gradient = s->gradient(point);
    const auto errors = s->leave_one_out();
    const auto sound = [](const auto& r) { return !r || std::ranges::all_of(*r, [](double v) { return std::isfinite(v); }); };
    return (!value || std::isfinite(*value)) && sound(gradient) && sound(errors) ? fuzz::pass() : fuzz::Verdict{"not finite"};
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    using fuzz::reals;
    using fuzz::vectors_of;
    const auto elements = vectors_of(reals(-1.0, 1.0), 1, 40);
    return fuzz::Suite("fuzz: nimblecas.scattered_interpolation", 300)
        .law("meets", meets, elements, integers(1, 4), integers(0, 5), fuzz::magnitudes(-20.0, 20.0))
        .law("plane", plane, elements, integers(1, 4), reals(0.0, 2.0), fuzz::one_of(std::vector{false, true}), integers(0, 5))
        .law("cross validation", cross_validation, elements, integers(1, 3), integers(0, 5), reals(0.0, 1.0), integers(0, 100))
        .law("contract", contract, vectors_of(fuzz::any_real(), 1, 6), vectors_of(fuzz::any_real(), 0, 3), integers(-1, 6), fuzz::any_real(), fuzz::any_real())
        .run();
}
