// Rules on simplices with bisection, and maps of the other regions to boxes.
// @author Olumuyiwa Oluwasanmi

module nimblecas.region_quadrature;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.quadrature;

namespace nimblecas {

namespace {

constexpr double kEpsilon = std::numeric_limits<double>::epsilon();
constexpr std::size_t kMostDimensions = 10;

auto finite(std::span<const double> x) -> bool {
    return std::ranges::all_of(x, [](double v) { return std::isfinite(v); });
}
auto usable(const QuadratureOptions& o) -> bool {
    return o.absolute >= 0.0 && o.relative >= 0.0 && o.absolute + o.relative > 0.0 && o.breakpoints.empty();
}
auto distance_between(std::span<const double> a, std::span<const double> b) -> double {
    double length = 0.0;
    for (const auto [x, y] : std::views::zip(a, b)) {
        length = std::hypot(length, x - y);
    }
    return length;
}

// The points of the rules of Grundmann and Moeller: level m has those with barycentric coordinates
// (2 b_j + 1) / (2 m + dimension + 1) for all b_j >= 0 with the sum m. The rule of the order s uses the levels 0 to s, with
// one weight for each level.
auto level_points(std::size_t vertices, int m) -> std::vector<std::vector<double>> {
    std::vector<std::vector<double>> points;
    std::vector<double> current;
    const double all = 2.0 * m + static_cast<double>(vertices);
    const auto fill = [&](this const auto& self, int left) -> void {
        if (current.size() + 1 == vertices) {
            current.push_back((2.0 * left + 1.0) / all);
            points.push_back(current);
            current.pop_back();
            return;
        }
        for (int b = 0; b <= left; ++b) {
            current.push_back((2.0 * b + 1.0) / all);
            self(left - b);
            current.pop_back();
        }
    };
    fill(m);
    return points;
}
// By level, for a simplex of volume 1: (-1)^i 2^(-2s) (d + n - 2i)^d n! / (i! (d + n - i)!), d = 2s + 1, i = s - m.
auto level_weights(int n, int s) -> std::vector<double> {
    std::vector<double> weights;
    const int d = 2 * s + 1;
    for (int m = 0; m <= s; ++m) {
        const int i = s - m;
        double w = i % 2 == 0 ? 1.0 : -1.0;
        for (int k = 1; k <= i; ++k) {
            w /= k;
        }
        for (int k = n + 1; k <= d + n - i; ++k) {  // as many factors as d - i
            w *= 0.5 * (d + n - 2 * i) / k;
        }
        for (int k = 0; k < i; ++k) {
            w *= 0.5 * (d + n - 2 * i);
        }
        weights.push_back(2.0 * w);
    }
    return weights;
}

}  // namespace

auto simplex_rule(int dimension, int order) -> Result<SimplexRule> {
    if (dimension < 1 || dimension > 20 || order < 0 || order > 10) {
        return make_error<SimplexRule>(MathError::domain_error);
    }
    // binomial(dimension + order + 1, order) points.
    double count = 1.0;
    for (int k = 1; k <= order; ++k) {
        count *= static_cast<double>(dimension + 1 + k) / k;
    }
    if (count > 1048576.0) {
        return make_error<SimplexRule>(MathError::overflow);
    }
    SimplexRule rule{.magnification = 0.0};
    for (const auto [m, w] : level_weights(dimension, order) | std::views::enumerate) {
        for (auto& p : level_points(static_cast<std::size_t>(dimension) + 1, static_cast<int>(m))) {
            rule.coordinates.push_back(std::move(p));
            rule.weights.push_back(w);
            rule.magnification += std::abs(w);
        }
    }
    return rule;
}

auto simplex_volume(const IntegrationSimplex& simplex) -> Result<double> {
    const auto bad = make_error<double>(MathError::domain_error);
    if (simplex.size() < 2 || simplex.front().size() + 1 < simplex.size() ||
        !std::ranges::all_of(simplex, [&](const RegionPoint& p) { return p.size() == simplex.front().size() && finite(p); })) {
        return bad;
    }
    std::vector<RegionPoint> edges;
    for (const auto& p : simplex | std::views::drop(1)) {
        edges.push_back(std::views::zip_transform(std::minus{}, p, simplex.front()) | std::ranges::to<std::vector>());
    }
    const auto length = [](const RegionPoint& e) { return distance_between(e, RegionPoint(e.size())); };
    double volume = 1.0;
    for (std::size_t k = 1; !edges.empty(); ++k) {
        // The longest edge first, and the others less their parts along it.
        std::ranges::iter_swap(std::ranges::max_element(edges, {}, length), std::prev(edges.end()));
        RegionPoint e = std::move(edges.back());
        edges.pop_back();
        const double size = length(e);
        volume *= size / static_cast<double>(k);
        if (volume == 0.0) {
            return 0.0;
        }
        for (double& v : e) {
            v /= size;
        }
        for (auto& other : edges) {
            for (int twice = 0; twice < 2; ++twice) {
                double along = 0.0;
                for (const auto [a, b] : std::views::zip(e, other)) {
                    along += a * b;
                }
                for (auto [a, b] : std::views::zip(other, e)) {
                    a -= along * b;
                }
            }
        }
    }
    return std::isfinite(volume) ? Result<double>{volume} : make_error<double>(MathError::overflow);
}

namespace {

struct Cell {
    IntegrationSimplex simplex;
    double volume = 0.0;
    double value = 0.0;
    double error = 0.0;
};

class SimplexIntegrator {
public:
    SimplexIntegrator(const FieldIntegrand& f, std::size_t vertices) : f_(f) {
        // More points for a cell pay as long as there are few dimensions.
        const int order = vertices <= 4 ? 8 - static_cast<int>(vertices) : vertices <= 7 ? 3 : 2;
        const int n = static_cast<int>(vertices) - 1;
        for (int m = 0; m <= order; ++m) {
            levels_.push_back(level_points(vertices, m));
        }
        for (int s = order - 2; s <= order; ++s) {
            rules_.push_back(level_weights(n, s));
        }
    }
    [[nodiscard]] auto evaluations() const -> std::size_t { return evaluations_; }
    [[nodiscard]] auto points() const -> std::size_t {
        return std::ranges::fold_left(levels_, std::size_t{0}, [](std::size_t n, const auto& level) { return n + level.size(); });
    }
    auto estimate(Cell& cell) -> Result<void> {
        std::vector<double> sums;
        double size = 0.0;
        for (const auto& [level, last] : std::views::zip(levels_, rules_.back())) {
            double sum = 0.0;
            for (const auto& coordinates : level) {
                RegionPoint x(cell.simplex.front().size());
                for (const auto& [c, vertex] : std::views::zip(coordinates, cell.simplex)) {
                    for (auto [a, b] : std::views::zip(x, vertex)) {
                        a += c * b;
                    }
                }
                const double value = f_(x);
                ++evaluations_;
                if (!std::isfinite(value)) {
                    return make_error<void>(MathError::domain_error);
                }
                sum += value;
                size += std::abs(last * value);
            }
            sums.push_back(sum);
        }
        // The rules of three degrees; the zip ends with the levels of each.
        std::vector<double> values;
        for (const auto& rule : rules_) {
            values.push_back(std::ranges::fold_left(std::views::zip_transform(std::multiplies{}, rule, sums), 0.0, std::plus{}));
        }
        const auto [low, middle, high] = std::tie(values.at(0), values.at(1), values.at(2));
        cell.value = cell.volume * high;
        // The first difference can be small by chance, but then the second is not. The last term is rounding.
        const double before = std::abs(middle - low);
        const double cautious = size > 0.0 ? before * (before / size) : 0.0;
        cell.error = cell.volume * (std::max(std::abs(high - middle), cautious) + 8.0 * kEpsilon * size);
        return {};
    }

private:
    const FieldIntegrand& f_;
    std::vector<std::vector<std::vector<double>>> levels_;
    std::vector<std::vector<double>> rules_;
    std::size_t evaluations_ = 0;
};

// The two halves, by the middle of the longest edge. False when the doubles are too coarse for it.
auto bisect(Cell& cell, Cell& other) -> bool {
    std::array<std::size_t, 2> ends{0, 1};
    double longest = -1.0;
    for (std::size_t i = 0; i < cell.simplex.size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            const double length = distance_between(cell.simplex[i], cell.simplex[j]);
            if (length > longest) {
                longest = length;
                ends = {i, j};
            }
        }
    }
    const RegionPoint middle =
        std::views::zip_transform([](double a, double b) { return std::midpoint(a, b); }, cell.simplex[ends[0]], cell.simplex[ends[1]]) |
        std::ranges::to<std::vector>();
    if (middle == cell.simplex[ends[0]] || middle == cell.simplex[ends[1]]) {
        return false;
    }
    cell.volume *= 0.5;
    other = cell;
    cell.simplex[ends[0]] = middle;
    other.simplex[ends[1]] = middle;
    return true;
}

}  // namespace

auto integrate_simplices(const FieldIntegrand& f, std::span<const IntegrationSimplex> simplices, const QuadratureOptions& options)
    -> Result<QuadratureResult> {
    const auto bad = make_error<QuadratureResult>(MathError::domain_error);
    if (simplices.empty() || !usable(options)) {
        return bad;
    }
    const std::size_t vertices = simplices.front().size();
    if (vertices < 2 || vertices > kMostDimensions + 1) {
        return bad;
    }
    SimplexIntegrator integrator(f, vertices);
    std::vector<Cell> cells;
    const auto smaller = [](const Cell& a, const Cell& b) { return a.error < b.error; };
    return try_find_first(simplices, [&](const auto& simplex) -> Result<std::optional<QuadratureResult>> {
        return simplex_volume(simplex).and_then([&](const auto& volume) -> Result<std::optional<QuadratureResult>> {
            if (simplex.size() != vertices || simplex.front().size() != simplices.front().front().size()) {
                return bad;
            }
            Cell cell{.simplex = simplex, .volume = volume};
            if (cell.volume == 0.0) {
                return {};
            }
            if (integrator.evaluations() + integrator.points() > options.max_evaluations) {
                return make_error<std::optional<QuadratureResult>>(MathError::not_converged);
            }
            return integrator.estimate(cell).and_then([&]() -> Result<std::optional<QuadratureResult>> {
                cells.push_back(std::move(cell));
                return {};
            });
        });
    }).and_then([&](auto decided) -> Result<QuadratureResult> {
        if (decided) {
            return *std::move(decided);
        }
        std::ranges::make_heap(cells, smaller);
        // Running sums for the decision when to add up again, which has no rounding from the way.
        double error = std::ranges::fold_left(cells, 0.0, [](double s, const Cell& c) { return s + c.error; });
        double value = std::ranges::fold_left(cells, 0.0, [](double s, const Cell& c) { return s + c.value; });
        std::optional<Result<QuadratureResult>> settled;
        return try_repeat([&] { return !settled; }, [&]() -> Result<void> {
            if (!std::isfinite(value) || !std::isfinite(error)) {
                return make_error<void>(MathError::not_converged);
            }
            if (error <= std::max(options.absolute, options.relative * std::abs(value))) {
                const double sum = std::ranges::fold_left(cells, 0.0, [](double s, const Cell& c) { return s + c.value; });
                error = std::ranges::fold_left(cells, 0.0, [](double s, const Cell& c) { return s + c.error; });
                if (error <= std::max(options.absolute, options.relative * std::abs(sum))) {
                    settled = QuadratureResult{.value = sum, .error = error, .evaluations = integrator.evaluations()};
                    return {};
                }
                value = sum;
            }
            if (cells.empty() || integrator.evaluations() + 2 * integrator.points() > options.max_evaluations) {
                return make_error<void>(MathError::not_converged);
            }
            std::ranges::pop_heap(cells, smaller);
            Cell first = std::move(cells.back());
            cells.pop_back();
            error -= first.error;
            value -= first.value;
            Cell second;
            if (!bisect(first, second)) {
                return make_error<void>(MathError::not_converged);
            }
            return try_for_each(std::array{std::ref(first), std::ref(second)}, [&](auto half) -> Result<void> {
                Cell& cell = half.get();
                return integrator.estimate(cell).transform([&] {
                    error += cell.error;
                    value += cell.value;
                    cells.push_back(std::move(cell));
                    std::ranges::push_heap(cells, smaller);
                });
            });
        }).and_then([&]() -> Result<QuadratureResult> { return *std::move(settled); });
    });
}

namespace {

// An integral over a box in any number of variables from 1 on.
auto over_box(const FieldIntegrand& f, std::span<const double> lower, std::span<const double> upper, const QuadratureOptions& options)
    -> Result<QuadratureResult> {
    if (lower.size() == 1) {
        return integrate_adaptive([&f](double x) { return f(std::array{x}); }, lower.front(), upper.front(), options);
    }
    // Maps of an infinite range are flat at one end and steep near the other, where the estimate of a coarse subdivision can
    // be too small. So the value has to confirm the one for a tolerance ten times as large.
    QuadratureOptions stricter = options;
    stricter.absolute *= 10.0;
    stricter.relative *= 10.0;
    std::optional<double> before;
    std::size_t evaluations = 0;
    std::optional<Result<QuadratureResult>> decided;
    return try_repeat([&] { return !decided; }, [&]() -> Result<void> {
        stricter.max_evaluations = options.max_evaluations - std::min(options.max_evaluations, evaluations);
        return integrate_box(f, lower, upper, stricter).and_then([&](const auto& r) -> Result<void> {
            evaluations += r.evaluations;
            const double error = before ? std::max(r.error, std::abs(r.value - *before)) : std::numeric_limits<double>::infinity();
            if (error <= std::max(options.absolute, options.relative * std::abs(r.value))) {
                decided = QuadratureResult{.value = r.value, .error = error, .evaluations = evaluations};
                return {};
            }
            before = r.value;
            stricter.absolute *= 0.1;
            stricter.relative *= 0.1;
            return {};
        });
    }).and_then([&]() -> Result<QuadratureResult> { return *std::move(decided); });
}

// Sums over directions with weights that integrate every polynomial of degree up to 2 points - 1 over the sphere
// |x| = 1: Gauss rules for the cosines of the polar angles, and equal steps on the last circle.
class Directions {
public:
    static auto make(std::size_t dimensions, std::size_t points) -> Result<Directions> {
        Directions d;
        d.points_ = points;
        // The cosine t of the angle to one of m remaining axes has the density (1 - t^2)^((m - 3) / 2).
        std::size_t m = dimensions;
        return try_repeat([&] { return m > 2; }, [&]() -> Result<void> {
            const double power = 0.5 * (static_cast<double>(m) - 3.0);
            return gauss_jacobi(points, power, power).transform([&](auto rule) {
                d.rules_.push_back(std::move(rule));
                --m;
            });
        }).and_then([&]() -> Result<Directions> { return std::move(d); });
    }
    [[nodiscard]] auto count() const -> double {
        return 2.0 * static_cast<double>(points_) * std::pow(static_cast<double>(points_), static_cast<double>(rules_.size()));
    }
    // The sums of f and of |f|.
    [[nodiscard]] auto sum(const std::function<Result<double>(const RegionPoint&)>& f) const -> Result<std::pair<double, double>> {
        RegionPoint unit;
        std::pair<double, double> total{0.0, 0.0};
        const auto visit = [&](this const auto& self, std::size_t depth, double rest, double weight) -> Result<void> {
            if (depth == rules_.size()) {
                const double step = std::numbers::pi / static_cast<double>(points_);
                return try_for_each(std::views::iota(0UZ, 2 * points_), [&](std::size_t k) -> Result<void> {
                    // Off the axes, where many functions have more symmetry than elsewhere.
                    const double angle = (static_cast<double>(k) + 0.3) * step;
                    unit.push_back(rest * std::cos(angle));
                    unit.push_back(rest * std::sin(angle));
                    const auto value = f(unit);
                    unit.resize(depth);
                    return value.transform([&](const auto& value) {
                        total.first += weight * step * value;
                        total.second += weight * step * std::abs(value);
                    });
                });
            }
            return try_for_each(std::views::zip(rules_[depth].nodes, rules_[depth].weights), [&](const auto entry) -> Result<void> {
                const auto [t, w] = entry;
                unit.push_back(rest * t);
                const auto done = self(depth + 1, rest * std::sqrt((1.0 - t) * (1.0 + t)), weight * w);
                unit.resize(depth);
                return done;
            });
        };
        return visit(0, 1.0, 1.0).transform([&] { return total; });
    }

private:
    std::size_t points_ = 0;
    std::vector<GaussRule> rules_;
};

// More and more directions, until two sums agree. `count` are the evaluations that f has used.
auto over_directions(std::size_t dimensions, const std::function<Result<double>(const RegionPoint&)>& f, const std::size_t& count,
                     const QuadratureOptions& options) -> Result<QuadratureResult> {
    double before = 0.0;
    double change_before = 0.0;
    std::size_t points = 4;
    std::optional<QuadratureResult> settled;
    const auto refused = [] { return make_error<void>(MathError::not_converged); };
    return try_repeat([&] { return !settled; }, [&]() -> Result<void> {
        if (points > kMaxGaussPoints) {
            return refused();
        }
        return Directions::make(dimensions, points).and_then([&](const Directions& directions) {
            const bool affordable = static_cast<double>(count) + directions.count() <= static_cast<double>(options.max_evaluations);
            return affordable ? directions.sum(f) : make_error<std::pair<double, double>>(MathError::not_converged);
        }).and_then([&](const std::pair<double, double>& sums) -> Result<void> {
            const auto& [value, size] = sums;
            if (!std::isfinite(size)) {
                return refused();
            }
            const double change = std::abs(value - before);
            if (points > 6) {
                // Three times the change covers a function that is only bounded. A change can be small by chance, but then
                // the one before is not. The last term is rounding.
                const double cautious = size > 0.0 ? change_before * (change_before / size) : 0.0;
                const double error = 3.0 * std::max(change, cautious) + 16.0 * kEpsilon * size;
                if (error <= std::max(options.absolute, options.relative * std::abs(value))) {
                    settled = QuadratureResult{.value = value, .error = error, .evaluations = count};
                }
            }
            before = value;
            change_before = change;
            points += points / 2;
            return {};
        });
    }).transform([&] { return *settled; });
}
auto valid(const Ball& ball, const QuadratureOptions& options) -> bool {
    return usable(options) && !ball.centre.empty() && ball.centre.size() <= kMostDimensions && finite(ball.centre) && ball.radius > 0.0 &&
           std::isfinite(ball.radius);
}
auto moved(const Ball& ball, double distance, RegionPoint unit) -> RegionPoint {
    for (auto [x, c] : std::views::zip(unit, ball.centre)) {
        x = c + distance * x;
    }
    return unit;
}

}  // namespace

auto integrate_ball(const FieldIntegrand& f, const Ball& ball, const QuadratureOptions& options) -> Result<QuadratureResult> {
    if (!valid(ball, options)) {
        return make_error<QuadratureResult>(MathError::domain_error);
    }
    const std::size_t n = ball.centre.size();
    if (n == 1) {
        // Both sides together, by the distance from the centre.
        const double c = ball.centre.front();
        return integrate_adaptive([&](double r) { return f(std::array{c - r}) + f(std::array{c + r}); }, 0.0, ball.radius, options);
    }
    // Along each ray from the centre first. What those integrals may miss is added to the error at the end.
    const double sphere = 2.0 * std::pow(std::numbers::pi, 0.5 * static_cast<double>(n)) / std::tgamma(0.5 * static_cast<double>(n));
    const auto shell = [&](double r, const RegionPoint& unit) { return f(moved(ball, r, unit)) * std::pow(r, static_cast<double>(n - 1)); };
    std::size_t evaluations = 0;
    const auto few = Directions::make(n, 2).and_then([&](const Directions& directions) {
        return directions.sum([&](const RegionPoint& unit) -> Result<double> {
            evaluations += 3;
            return (std::abs(shell(0.3 * ball.radius, unit)) + std::abs(shell(0.7 * ball.radius, unit)) + std::abs(shell(0.95 * ball.radius, unit))) *
                   ball.radius / 3.0;
        });
    });
    if (!few || !std::isfinite(few->first)) {
        return make_error<QuadratureResult>(MathError::domain_error);
    }
    QuadratureOptions along{.absolute = std::max(0.1 * options.absolute, 0.01 * options.relative * few->first) / sphere, .relative = 0.1 * options.relative};
    double missed = 0.0;
    const auto ray = [&](const RegionPoint& unit) -> Result<double> {
        if (evaluations >= options.max_evaluations) {
            return make_error<double>(MathError::not_converged);
        }
        along.max_evaluations = options.max_evaluations - evaluations;
        return integrate_adaptive([&](double r) { return shell(r, unit); }, 0.0, ball.radius, along).transform([&](const QuadratureResult& r) {
            evaluations += r.evaluations;
            missed = std::max(missed, r.error);
            return r.value;
        });
    };
    return over_directions(n, ray, evaluations, options).and_then([&](QuadratureResult r) {
        r.error += missed * sphere;
        return r.error <= 2.0 * std::max(options.absolute, options.relative * std::abs(r.value)) ? Result<QuadratureResult>{r}
                                                                                                  : make_error<QuadratureResult>(MathError::not_converged);
    });
}

auto integrate_sphere(const FieldIntegrand& f, const Ball& ball, const QuadratureOptions& options) -> Result<QuadratureResult> {
    const std::size_t n = ball.centre.size();
    if (!valid(ball, options) || n < 2) {
        return make_error<QuadratureResult>(MathError::domain_error);
    }
    const double scale = std::pow(ball.radius, static_cast<double>(n - 1));
    std::size_t evaluations = 0;
    const auto at = [&](const RegionPoint& unit) -> Result<double> {
        ++evaluations;
        const double value = f(moved(ball, ball.radius, unit)) * scale;
        return std::isfinite(value) ? Result<double>{value} : make_error<double>(MathError::domain_error);
    };
    return over_directions(n, at, evaluations, options);
}

auto integrate_unbounded_box(const FieldIntegrand& f, std::span<const double> lower, std::span<const double> upper,
                             const QuadratureOptions& options) -> Result<QuadratureResult> {
    constexpr double kInfinity = std::numeric_limits<double>::infinity();
    if (!usable(options) || lower.empty() || lower.size() != upper.size() || lower.size() > 15) {
        return make_error<QuadratureResult>(MathError::domain_error);
    }
    // Each variable that has an infinite limit is a function of t in [0, 1] or [-1, 1].
    std::vector<double> from;
    std::vector<double> to;
    for (const auto [a, b] : std::views::zip(lower, upper)) {
        if (!(a < b)) {
            return make_error<QuadratureResult>(MathError::domain_error);
        }
        const bool low = a == -kInfinity;
        const bool high = b == kInfinity;
        from.push_back(low && high ? -1.0 : low || high ? 0.0 : a);
        to.push_back(low || high ? 1.0 : b);
    }
    return over_box(
        [&](std::span<const double> t) {
            RegionPoint x;
            double density = 1.0;
            for (const auto [v, a, b] : std::views::zip(t, lower, upper)) {
                const double rest = 1.0 - v;
                if (a == -kInfinity && b == kInfinity) {
                    // Without a kink at 0, which v / (1 - |v|) has: the estimates are for smooth functions.
                    const double both = rest * (1.0 + v);
                    x.push_back(v / both);
                    density *= (1.0 + v * v) / (both * both);
                    continue;
                }
                if (a == -kInfinity) {
                    x.push_back(b - v / rest);
                } else if (b == kInfinity) {
                    x.push_back(a + v / rest);
                } else {
                    x.push_back(v);
                    continue;
                }
                density /= rest * rest;
            }
            const double value = f(x);
            return value == 0.0 ? 0.0 : value * density;
        },
        from, to, options);
}

}  // namespace nimblecas
