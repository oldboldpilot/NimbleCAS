// Slopes along the lines of the grid, and products of one-dimensional functionals.
// @author Olumuyiwa Oluwasanmi

module nimblecas.grid_interpolation;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.sparse_solvers;
import nimblecas.stationary;

namespace nimblecas {

namespace {

constexpr std::size_t kMostVariables = 6;
constexpr std::size_t kMostValues = std::size_t{1} << 24;

auto finite(std::span<const double> x) -> bool {
    return std::ranges::all_of(x, [](double v) { return std::isfinite(v); });
}
auto differences(std::span<const double> x) -> std::vector<double> {
    return x | std::views::adjacent_transform<2>([](double a, double b) { return b - a; }) | std::ranges::to<std::vector>();
}
auto secants(std::span<const double> widths, std::span<const double> values) -> std::vector<double> {
    auto d = differences(values);
    std::ranges::transform(d, widths, d.begin(), std::divides{});
    return d;
}

// The slopes m of the spline through values v at nodes with widths h. Continuity of the second derivative
// at node i: h_i m_(i-1) + 2 (h_(i-1) + h_i) m_i + h_(i-1) m_(i+1) = 3 (h_i d_(i-1) + h_(i-1) d_i), with the secants d.
// The two equations at the ends make the third derivative continuous at the nodes next to them.
class SplineSlopes {
public:
    static auto make(std::span<const double> nodes) -> Result<SplineSlopes> {
        SplineSlopes s;
        s.widths_ = differences(nodes);
        const auto& h = s.widths_;
        if (h.size() < 3) {
            return s;
        }
        SparseRows a;
        a.rows.push_back({{0, h[1]}, {1, h[0] + h[1]}});
        for (const auto [i, pair] : h | std::views::adjacent<2> | std::views::enumerate) {
            const auto [before, after] = pair;
            const auto k = static_cast<std::size_t>(i);
            a.rows.push_back({{k, after}, {k + 1, 2.0 * (before + after)}, {k + 2, before}});
        }
        const double last = h.back();
        const double previous = *std::prev(h.end(), 2);
        a.rows.push_back({{h.size() - 1, last + previous}, {h.size(), previous}});
        return SparseLu::factorize(a).transform([&](SparseLu lu) {
            s.lu_ = std::move(lu);
            return std::move(s);
        });
    }
    [[nodiscard]] auto of(std::span<const double> values) const -> Result<std::vector<double>> {
        const auto& h = widths_;
        const auto d = secants(h, values);
        if (d.size() == 1) {
            return std::vector{d[0], d[0]};
        }
        const auto at_end = [](double near, double far, double d_near, double d_far) {
            return ((3.0 * near + 2.0 * far) * far * d_near + near * near * d_far) / (near + far);
        };
        if (d.size() == 2) {
            // Three points have one parabola.
            const double bend = (d[1] - d[0]) / (h[0] + h[1]);
            return std::vector{d[0] - h[0] * bend, d[0] + h[0] * bend, d[1] + h[1] * bend};
        }
        std::vector<double> right{at_end(h[0], h[1], d[0], d[1])};
        for (const auto [hs, ds] : std::views::zip(h | std::views::adjacent<2>, d | std::views::adjacent<2>)) {
            const auto [h_before, h_after] = hs;
            const auto [d_before, d_after] = ds;
            right.push_back(3.0 * (h_after * d_before + h_before * d_after));
        }
        right.push_back(at_end(h.back(), *std::prev(h.end(), 2), d.back(), *std::prev(d.end(), 2)));
        return lu_->solve(right);
    }

private:
    std::vector<double> widths_;
    std::optional<SparseLu> lu_;
};

// Fritsch and Carlson, with the weighted harmonic mean of the secants inside and a limited parabola at the ends.
auto monotone_slopes(std::span<const double> nodes, std::span<const double> values) -> std::vector<double> {
    const auto h = differences(nodes);
    const auto d = secants(h, values);
    if (d.size() == 1) {
        return {d[0], d[0]};
    }
    const auto at_end = [](double near, double far, double d_near, double d_far) {
        const double m = d_near + near * (d_near - d_far) / (near + far);
        if (m * d_near <= 0.0) {
            return 0.0;
        }
        return d_near * d_far <= 0.0 && std::abs(m) > 3.0 * std::abs(d_near) ? 3.0 * d_near : m;
    };
    std::vector<double> m{at_end(h[0], h[1], d[0], d[1])};
    for (const auto [hs, ds] : std::views::zip(h | std::views::adjacent<2>, d | std::views::adjacent<2>)) {
        const auto [h_before, h_after] = hs;
        const auto [d_before, d_after] = ds;
        const double w_before = (h_before + 2.0 * h_after) / (3.0 * (h_before + h_after));
        // The ratio of the smaller to the larger keeps the products in range.
        const double small = std::abs(d_before) < std::abs(d_after) ? d_before : d_after;
        const double large = std::abs(d_before) < std::abs(d_after) ? d_after : d_before;
        const double w_small = std::abs(d_before) < std::abs(d_after) ? w_before : 1.0 - w_before;
        const bool turns = small == 0.0 || std::signbit(small) != std::signbit(large);
        m.push_back(turns ? 0.0 : small / (w_small + (1.0 - w_small) * (small / large)));
    }
    m.push_back(at_end(h.back(), *std::prev(h.end(), 2), d.back(), *std::prev(d.end(), 2)));
    return m;
}

// The derivatives at the nodes along the axis that has `count` nodes `stride` apart in the table.
struct Lines {
    std::size_t count;
    std::size_t stride;
};
auto along_axis(const std::vector<double>& table, const Lines& lines,
                const std::function<Result<std::vector<double>>(std::span<const double>)>& slopes)
    -> Result<std::vector<double>> {
    std::vector<double> result(table.size());
    std::vector<double> line(lines.count);
    const auto entries = [&](auto& values, std::size_t start) {
        return std::span{values}.subspan(start) | std::views::stride(static_cast<std::ptrdiff_t>(lines.stride)) |
               std::views::take(static_cast<std::ptrdiff_t>(lines.count));
    };
    std::size_t block = 0;
    return try_repeat([&] { return block < table.size(); }, [&]() -> Result<void> {
        return try_for_each(std::views::iota(0UZ, lines.stride), [&](std::size_t k) -> Result<void> {
            std::ranges::copy(entries(table, block + k), line.begin());
            return slopes(line).and_then([&](const auto& m) -> Result<void> {
                if (!finite(m)) {
                    return make_error<void>(MathError::overflow);
                }
                std::ranges::copy(m, entries(result, block + k).begin());
                return {};
            });
        }).transform([&] { block += lines.count * lines.stride; });
    }).and_then([&]() -> Result<std::vector<double>> { return std::move(result); });
}

// The four Hermite polynomials on [0, 1]: of the value and slope at 0, then at 1.
struct Hermite {
    double value_0, slope_0, value_1, slope_1;
};
auto hermite(double t, int order) -> Hermite {
    switch (order) {
        case 0: {
            const double u = 1.0 - t;
            return {u * u * (1.0 + 2.0 * t), t * u * u, t * t * (3.0 - 2.0 * t), -t * t * u};
        }
        case 1: return {6.0 * t * (t - 1.0), (1.0 - t) * (1.0 - 3.0 * t), 6.0 * t * (1.0 - t), t * (3.0 * t - 2.0)};
        case 2: return {12.0 * t - 6.0, 6.0 * t - 4.0, 6.0 - 12.0 * t, 6.0 * t - 2.0};
        case 3: return {12.0, 6.0, -12.0, 6.0};
        default: return {};
    }
}
// Their integrals from 0 to t.
auto hermite_integral(double t) -> Hermite {
    const double t2 = t * t;
    const double t3 = t2 * t;
    return {t * (1.0 - t2 + 0.5 * t3), t2 * (0.5 - t * (2.0 / 3.0) + 0.25 * t2), t3 * (1.0 - 0.5 * t),
            t3 * (0.25 * t - 1.0 / 3.0)};
}

}  // namespace

auto GridInterpolant::make(GridAxes axes, std::vector<double> values, GridMethod method) -> Result<GridInterpolant> {
    if (axes.empty() || axes.size() > kMostVariables || (method == GridMethod::monotone && axes.size() > 1)) {
        return make_error<GridInterpolant>(MathError::domain_error);
    }
    std::size_t total = 1;
    for (const auto& nodes : axes) {
        const bool ascending = std::ranges::adjacent_find(nodes, std::greater_equal{}) == nodes.end();
        if (nodes.size() < 2 || nodes.size() > kMostValues / total || !finite(nodes) || !ascending ||
            !std::isfinite(nodes.back() - nodes.front())) {
            return make_error<GridInterpolant>(MathError::domain_error);
        }
        total *= nodes.size();
    }
    if (values.size() != total || !finite(values)) {
        return make_error<GridInterpolant>(MathError::domain_error);
    }
    GridInterpolant g;
    g.axes_ = std::move(axes);
    g.method_ = method;
    g.tables_.push_back(std::move(values));
    if (method == GridMethod::linear) {
        return g;
    }
    // One axis after the other, the last first: the tables so far, and their derivatives along it.
    std::size_t stride = 1;
    return try_for_each(g.axes_ | std::views::reverse, [&](const auto& nodes) -> Result<void> {
        return SplineSlopes::make(nodes).and_then([&](const auto& spline) -> Result<void> {
            const auto slopes = [&](std::span<const double> line) -> Result<std::vector<double>> {
                return method == GridMethod::cubic ? spline.of(line) : monotone_slopes(nodes, line);
            };
            return try_transform(g.tables_, [&](const std::vector<double>& table) {
                return along_axis(table, {.count = nodes.size(), .stride = stride}, slopes);
            }).transform([&](const auto& more) {
                std::ranges::move(more, std::back_inserter(g.tables_));
                stride *= nodes.size();
            });
        });
    }).and_then([&]() -> Result<GridInterpolant> { return std::move(g); });
}

auto GridInterpolant::combined(const std::vector<Weights>& weights) const -> Result<double> {
    // A tree over the variables: a place in the tables, which table, and the product of the weights.
    const auto visit = [&](this const auto& self, std::size_t axis, std::size_t place, std::size_t table) -> double {
        if (axis == axes_.size()) {
            return tables_[table][place];
        }
        const std::size_t row = place * axes_[axis].size();
        double sum = 0.0;
        for (const auto& w : weights[axis]) {
            if (w.of_value != 0.0) {
                sum += w.of_value * self(axis + 1, row + w.node, table * 2);
            }
            if (method_ != GridMethod::linear && w.of_slope != 0.0) {
                sum += w.of_slope * self(axis + 1, row + w.node, table * 2 + 1);
            }
        }
        return sum;
    };
    const double value = visit(0, 0, 0);
    return std::isfinite(value) ? Result<double>{value} : make_error<double>(MathError::overflow);
}

auto GridInterpolant::cell_of(std::size_t axis, double x) const -> std::size_t {
    const auto& nodes = axes_[axis];
    const auto after = static_cast<std::size_t>(std::ranges::upper_bound(nodes, x) - nodes.begin());
    return std::clamp<std::size_t>(after, 1, nodes.size() - 1) - 1;
}

auto GridInterpolant::weights_at(std::size_t axis, double x, int order) const -> Weights {
    const std::size_t cell = cell_of(axis, x);
    const auto [a, b] = std::pair{axes_[axis][cell], *std::next(axes_[axis].begin(), static_cast<std::ptrdiff_t>(cell) + 1)};
    const double h = b - a;
    const double t = (x - a) / h;
    if (method_ == GridMethod::linear) {
        switch (order) {
            case 0: return {{cell, (b - x) / h, 0.0}, {cell + 1, t, 0.0}};
            case 1: return {{cell, -1.0 / h, 0.0}, {cell + 1, 1.0 / h, 0.0}};
            default: return {};
        }
    }
    const auto [v0, s0, v1, s1] = hermite(t, order);
    const double scale = std::pow(h, -order);
    return {{cell, v0 * scale, s0 * h * scale}, {cell + 1, v1 * scale, s1 * h * scale}};
}

auto GridInterpolant::weights_between(std::size_t axis, double from, double to) const -> Weights {
    if (from > to) {
        auto weights = weights_between(axis, to, from);
        for (auto& w : weights) {
            w.of_value = -w.of_value;
            w.of_slope = -w.of_slope;
        }
        return weights;
    }
    Weights weights;
    for (std::size_t cell = cell_of(axis, from); cell <= cell_of(axis, to); ++cell) {
        const auto nodes = std::span{axes_[axis]}.subspan(cell, 2);
        const double h = nodes[1] - nodes[0];
        const double t0 = std::max(0.0, (from - nodes[0]) / h);
        const double t1 = std::min(1.0, (to - nodes[0]) / h);
        Weight left{cell, 0.0, 0.0};
        Weight right{cell + 1, 0.0, 0.0};
        if (method_ == GridMethod::linear) {
            right.of_value = 0.5 * h * (t1 - t0) * (t1 + t0);
            left.of_value = h * (t1 - t0) - right.of_value;
        } else {
            const auto high = hermite_integral(t1);
            const auto low = hermite_integral(t0);
            left.of_value = h * (high.value_0 - low.value_0);
            left.of_slope = h * h * (high.slope_0 - low.slope_0);
            right.of_value = h * (high.value_1 - low.value_1);
            right.of_slope = h * h * (high.slope_1 - low.slope_1);
        }
        if (!weights.empty()) {  // the node in common with the cell before
            left.of_value += weights.back().of_value;
            left.of_slope += weights.back().of_slope;
            weights.pop_back();
        }
        weights.push_back(left);
        weights.push_back(right);
    }
    return weights;
}

namespace {

auto inside(const GridAxes& axes, std::span<const double> point) -> bool {
    return point.size() == axes.size() && std::ranges::all_of(std::views::zip(axes, point), [](const auto& pair) {
               const auto& [nodes, x] = pair;
               return nodes.front() <= x && x <= nodes.back();
           });
}

}  // namespace

auto GridInterpolant::derivative(std::span<const double> point, std::span<const int> orders) const -> Result<double> {
    if (!inside(axes_, point) || orders.size() != point.size() || std::ranges::any_of(orders, [](int n) { return n < 0; })) {
        return make_error<double>(MathError::domain_error);
    }
    std::vector<Weights> weights;
    for (const auto [x, order] : std::views::zip(point, orders)) {
        weights.push_back(weights_at(weights.size(), x, std::min(order, 4)));
    }
    return combined(weights);
}
auto GridInterpolant::evaluate(std::span<const double> point) const -> Result<double> {
    return derivative(point, std::vector<int>(point.size()));
}
auto GridInterpolant::gradient(std::span<const double> point) const -> Result<std::vector<double>> {
    return try_transform(std::views::iota(std::size_t{0}, axes_.size()), [&](std::size_t k) {
        std::vector<int> orders(axes_.size());
        orders[k] = 1;
        return derivative(point, orders);
    });
}
auto GridInterpolant::integral(std::span<const double> from, std::span<const double> to) const -> Result<double> {
    if (!inside(axes_, from) || !inside(axes_, to)) {
        return make_error<double>(MathError::domain_error);
    }
    std::vector<Weights> weights;
    for (const auto [a, b] : std::views::zip(from, to)) {
        weights.push_back(weights_between(weights.size(), a, b));
    }
    return combined(weights);
}

}  // namespace nimblecas
