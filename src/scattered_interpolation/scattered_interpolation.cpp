// The linear system of the radial functions, and their sums.
// @author Olumuyiwa Oluwasanmi

module nimblecas.scattered_interpolation;

import std;
import nimblecas.core;
import nimblecas.dense_solvers;
import nimblecas.spatial_index;
import nimblecas.statbase;

namespace nimblecas {

namespace {

constexpr std::size_t kMostPoints = 2000;
constexpr std::size_t kMostLocalPoints = std::size_t{1} << 20;
constexpr std::size_t kMostNeighbours = 200;
constexpr std::size_t kMostVariables = 20;

using Point = std::vector<double>;

auto finite(std::span<const double> x) -> bool {
    return std::ranges::all_of(x, [](double v) { return std::isfinite(v); });
}
auto valid(const RadialOptions& options) -> bool {
    return options.kernel <= RadialKernel::gaussian && options.scale > 0.0 && std::isfinite(options.scale) &&
           options.smoothing >= 0.0 && std::isfinite(options.smoothing) && options.neighbours <= kMostNeighbours;
}
auto distance_of(std::span<const double> a, std::span<const double> b) -> double {
    double sum = 0.0;
    for (const auto [x, y] : std::views::zip(a, b)) {
        sum += (x - y) * (x - y);
    }
    return std::sqrt(sum);
}

auto kernel_value(const RadialOptions& options, double r) -> double {
    const double q = r / options.scale;
    switch (options.kernel) {
        case RadialKernel::thin_plate: return r > 0.0 ? r * r * std::log(r) : 0.0;
        case RadialKernel::cubic: return r * r * r;
        case RadialKernel::linear: return -r;
        case RadialKernel::multiquadric: return -std::sqrt(1.0 + q * q);
        case RadialKernel::inverse_multiquadric: return 1.0 / std::sqrt(1.0 + q * q);
        case RadialKernel::gaussian: return std::exp(-q * q);
    }
    return 0.0;
}
// K'(r) / r, which times x - x_i is the gradient.
auto kernel_slope(const RadialOptions& options, double r) -> double {
    const double q = r / options.scale;
    const double s2 = options.scale * options.scale;
    switch (options.kernel) {
        case RadialKernel::thin_plate: return r > 0.0 ? 2.0 * std::log(r) + 1.0 : 0.0;
        case RadialKernel::cubic: return 3.0 * r;
        case RadialKernel::linear: return -1.0 / r;
        case RadialKernel::multiquadric: return -1.0 / (s2 * std::sqrt(1.0 + q * q));
        case RadialKernel::inverse_multiquadric: return -1.0 / (s2 * std::pow(1.0 + q * q, 1.5));
        case RadialKernel::gaussian: return -2.0 / s2 * std::exp(-q * q);
    }
    return 0.0;
}
// In coordinates divided by `length` the first kernels are smaller by this factor (thin_plate up to a multiple of r^2,
// which has no effect: the coefficients are orthogonal to the polynomials of degree 1).
auto kernel_factor(RadialKernel kernel, double length) -> double {
    switch (kernel) {
        case RadialKernel::thin_plate: return length * length;
        case RadialKernel::cubic: return length * length * length;
        case RadialKernel::linear: return length;
        default: return 1.0;
    }
}

// The matrix of the kernels, bordered by the polynomials: K c + P d = y, P' c = 0.
auto system_of(std::span<const Point> points, const RadialOptions& options) -> RealMatrix {
    const bool planes = options.kernel == RadialKernel::thin_plate || options.kernel == RadialKernel::cubic;
    const std::size_t n = points.size();
    const std::size_t borders = planes ? 1 + points.front().size() : 1;
    RealMatrix a(n + borders, n + borders);
    const auto set = [&a](std::size_t i, std::size_t j, double value) {
        a.set(i, j, value);
        a.set(j, i, value);
    };
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            set(i, j, kernel_value(options, distance_of(points[i], points[j])));
        }
        a.set(i, i, kernel_value(options, 0.0) + options.smoothing);
        set(i, n, 1.0);
        for (std::size_t k = 1; k < borders; ++k) {
            set(i, n + k, points[i].at(k - 1));
        }
    }
    return a;
}

}  // namespace

auto RadialInterpolant::make(std::vector<Point> points, std::vector<double> values, const RadialOptions& options)
    -> Result<RadialInterpolant> {
    const auto bad = make_error<RadialInterpolant>(MathError::domain_error);
    if (!valid(options) || points.empty() || points.size() != values.size() || !finite(values) ||
        points.size() > (options.neighbours > 0 ? kMostLocalPoints : kMostPoints)) {
        return bad;
    }
    const std::size_t variables = points.front().size();
    if (variables == 0 || variables > kMostVariables ||
        !std::ranges::all_of(points, [&](const Point& p) { return p.size() == variables && finite(p); })) {
        return bad;
    }
    RadialInterpolant r;
    r.options_ = options;
    r.values_ = std::move(values);
    r.centre_.resize(variables);
    if (options.neighbours > 0) {
        r.points_ = points;
        return spatial::KdTree::make(std::move(points)).transform([&](spatial::KdTree tree) {
            r.tree_ = std::move(tree);
            return std::move(r);
        });
    }
    // Into [-1, 1], so that kernels and polynomials have sizes that compare.
    double length = 0.0;
    for (std::size_t k = 0; k < variables; ++k) {
        const auto [low, high] = std::ranges::minmax(points | std::views::transform([k](const Point& p) { return p[k]; }));
        r.centre_[k] = std::midpoint(low, high);
        length = std::max(length, 0.5 * high - 0.5 * low);
    }
    r.length_ = length > 0.0 ? length : 1.0;
    for (Point& p : points) {
        p = r.local(p);
    }
    r.points_ = std::move(points);
    r.options_.scale = options.scale / r.length_;
    r.options_.smoothing = options.smoothing / kernel_factor(options.kernel, r.length_);
    if (!valid(r.options_)) {
        return bad;
    }
    const RealMatrix a = system_of(r.points_, r.options_);
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (const double v : a.row(i)) {
            r.largest_ = std::max(r.largest_, std::abs(v));
        }
    }
    return SymmetricFactors::factorize(a).and_then([&](SymmetricFactors factors) {
        std::vector<double> right = r.values_;
        right.resize(a.rows());
        return factors.solve(right).transform([&](DenseSolution solution) {
            r.coefficients_ = std::move(solution.x);
            for (std::size_t i = 0; i < r.points_.size(); ++i) {
                double sum = 0.0;
                for (const auto [v, c] : std::views::zip(a.row(i), r.coefficients_)) {
                    sum += std::abs(v * c);
                }
                r.rounding_ = std::max(r.rounding_, 4.0 * std::numeric_limits<double>::epsilon() * sum);
            }
            r.factors_ = std::move(factors);
            return std::move(r);
        });
    });
}

auto RadialInterpolant::fits(std::span<const double> point) const -> bool {
    return point.size() == centre_.size() && finite(point);
}
auto RadialInterpolant::local(std::span<const double> point) const -> std::vector<double> {
    return std::views::zip_transform([this](double v, double c) { return (v - c) / length_; }, point, centre_) |
           std::ranges::to<std::vector>();
}
auto RadialInterpolant::near(std::span<const double> point) const -> Result<RadialInterpolant> {
    return tree_->nearest(Point(point.begin(), point.end()), options_.neighbours).and_then([&](const auto& found) {
        std::vector<Point> points;
        std::vector<double> values;
        for (const auto& neighbour : found) {
            points.push_back(points_.at(neighbour.index));
            values.push_back(values_.at(neighbour.index));
        }
        RadialOptions options = options_;
        options.neighbours = 0;
        return make(std::move(points), std::move(values), options);
    });
}

auto RadialInterpolant::evaluate(std::span<const double> point) const -> Result<double> {
    if (!fits(point)) {
        return make_error<double>(MathError::domain_error);
    }
    if (tree_) {
        return near(point).and_then([&](const RadialInterpolant& part) { return part.evaluate(point); });
    }
    const auto x = local(point);
    double sum = 0.0;
    for (const auto& [p, c] : std::views::zip(points_, coefficients_)) {
        sum += c * kernel_value(options_, distance_of(x, p));
    }
    const auto polynomial = std::span{coefficients_}.subspan(points_.size());
    sum += polynomial.front();
    for (const auto [c, v] : std::views::zip(polynomial.subspan(1), x)) {
        sum += c * v;
    }
    return std::isfinite(sum) ? Result<double>{sum} : make_error<double>(MathError::overflow);
}

auto RadialInterpolant::gradient(std::span<const double> point) const -> Result<std::vector<double>> {
    using Gradient = std::vector<double>;
    if (!fits(point)) {
        return make_error<Gradient>(MathError::domain_error);
    }
    if (tree_) {
        return near(point).and_then([&](const RadialInterpolant& part) { return part.gradient(point); });
    }
    const auto x = local(point);
    Gradient sum(x.size());
    std::ranges::copy(coefficients_ | std::views::drop(points_.size() + 1), sum.begin());
    for (const auto& [p, c] : std::views::zip(points_, coefficients_)) {
        const double r = distance_of(x, p);
        if (r == 0.0 && options_.kernel == RadialKernel::linear) {
            return make_error<Gradient>(MathError::undefined_value);
        }
        const double slope = c * kernel_slope(options_, r);
        for (auto [s, a, b] : std::views::zip(sum, x, p)) {
            s += slope * (a - b);
        }
    }
    for (double& s : sum) {
        s /= length_;
    }
    return finite(sum) ? Result<Gradient>{std::move(sum)} : make_error<Gradient>(MathError::overflow);
}

auto RadialInterpolant::leave_one_out() const -> Result<std::vector<double>> {
    using Errors = std::vector<double>;
    if (tree_) {
        return make_error<Errors>(MathError::not_implemented);
    }
    // Without datum i its coefficient c_i has to be 0: the change of y_i that does it is c_i over the element
    // (i, i) of the inverse. That is 0 when the system of the others is singular.
    return factors_->inverse_diagonal().and_then([&](const std::vector<double>& diagonal) -> Result<Errors> {
        Errors errors;
        for (const auto [c, d] : std::views::zip(coefficients_, diagonal) | std::views::take(points_.size())) {
            if (!(std::abs(d) * largest_ > 1e-12)) {
                return make_error<Errors>(MathError::domain_error);
            }
            errors.push_back(c / d);
        }
        return finite(errors) ? Result<Errors>{std::move(errors)} : make_error<Errors>(MathError::overflow);
    });
}

}  // namespace nimblecas
