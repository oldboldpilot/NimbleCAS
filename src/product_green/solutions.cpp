// NimbleCAS Green functions on products: solutions for sources, initial states and boundary data.
// @author Olumuyiwa Oluwasanmi

module nimblecas.product_green;

import std;
import nimblecas.core;
import nimblecas.quadrature;
import nimblecas.railway;

namespace nimblecas::green {
namespace {

using Z = std::complex<double>;
using Point = std::span<const double>;
constexpr std::size_t kNodes = 40;

auto indices(std::size_t n) { return std::views::iota(std::size_t{0}, n); }
auto end_at(const DomainFactor& f, bool upper) -> std::optional<DomainEnd> {
    if (std::holds_alternative<HalfLine>(f) && !upper) {
        return std::get<HalfLine>(f).end;
    }
    if (std::holds_alternative<Interval>(f)) {
        const Interval& i = std::get<Interval>(f);
        return upper ? i.right : i.left;
    }
    return std::nullopt;
}
auto faces_of(const ProductDomain& domain) -> std::vector<DomainFace> {
    std::vector<DomainFace> out;
    for (const std::size_t axis : indices(domain.size())) {
        for (const bool upper : {false, true}) {
            if (end_at(domain[axis], upper)) {
                out.push_back({.axis = axis, .upper = upper});
            }
        }
    }
    return out;
}

// Points along one coordinate with weights that contain the kernel of the factor.
struct AxisRule {
    std::vector<double> points;
    std::vector<double> weights;
};

class Potentials {
public:
    Potentials(const ProductDomain& domain, std::vector<FactorKernel> factors, GaussRule rule, Point x) : domain_{domain}, factors_{std::move(factors)}, rule_{std::move(rule)}, x_{x}, faces_{faces_of(domain)} {}

    // The integral of K(t) f over the domain.
    [[nodiscard]] auto inside(double t, const DomainFunction& f) const -> double {
        std::vector<AxisRule> rules;
        for (const std::size_t axis : indices(factors_.size())) {
            rules.push_back(along(axis, t));
        }
        std::vector<double> y(factors_.size());
        return product(rules, 0, y, f);
    }
    // The integrals of the boundary kernels and g over all faces.
    [[nodiscard]] auto boundary(double t, const BoundaryData& g) const -> double {
        double sum = 0.0;
        for (const DomainFace& face : faces_) {
            const double wall = face.upper ? factors_[face.axis].length() : 0.0;
            const bool value = end_at(domain_[face.axis], face.upper).value_or(DomainEnd{}).kind == EndCondition::value;
            const double kernel = factors_[face.axis].at(t, x_[face.axis], wall, value).whole * (value && face.upper ? -1.0 : 1.0);
            std::vector<AxisRule> rules;
            for (const std::size_t axis : indices(factors_.size())) {
                rules.push_back(axis == face.axis ? AxisRule{.points = {wall}, .weights = {kernel}} : along(axis, t));
            }
            std::vector<double> y(factors_.size());
            sum += product(rules, 0, y, [&](Point p) { return g(face, p); });
        }
        return sum;
    }

private:
    [[nodiscard]] auto along(std::size_t axis, double t) const -> AxisRule {
        const FactorKernel& f = factors_[axis];
        const double x = x_[axis];
        const double reach = 12.0 * std::sqrt(t);
        const bool periodic = std::holds_alternative<PeriodicLine>(domain_[axis]);
        const bool whole = std::holds_alternative<WholeLine>(domain_[axis]);
        const double low = periodic ? x - std::min(reach, f.length() / 2.0) : whole ? x - reach : std::max(0.0, x - reach);
        const double high = periodic ? x + std::min(reach, f.length() / 2.0) : whole ? x + reach : std::min(f.length(), x + reach);
        AxisRule out;
        for (const auto& [node, weight] : std::views::zip(rule_.nodes, rule_.weights)) {
            const double y = low + (high - low) * (node + 1.0) / 2.0;
            out.points.push_back(periodic ? y - f.length() * std::floor(y / f.length()) : y);
            out.weights.push_back(weight * (high - low) / 2.0 * f.at(t, x, y, false).whole);
        }
        return out;
    }
    template <class F>
    auto product(const std::vector<AxisRule>& rules, std::size_t axis, std::vector<double>& y, const F& f) const -> double {
        if (axis == rules.size()) {
            return f(Point{y});
        }
        double sum = 0.0;
        for (const auto& [point, weight] : std::views::zip(rules[axis].points, rules[axis].weights)) {
            if (weight != 0.0) {
                y[axis] = point;
                sum += weight * product(rules, axis + 1, y, f);
            }
        }
        return sum;
    }

    const ProductDomain& domain_;
    std::vector<FactorKernel> factors_;
    GaussRule rule_;
    Point x_;
    std::vector<DomainFace> faces_;
};

auto potentials_at(const ProductDomain& domain, Point x) -> Result<Potentials> {
    return require(domain.size() <= 3 && x.size() == domain.size()).and_then([&] { return zip_results(factors_of(domain), gauss_legendre(kNodes)); }).and_then(unpacked([&](std::vector<FactorKernel> f, GaussRule rule) {
        const bool inside = std::ranges::all_of(std::views::zip(f, x), [](const auto& p) { return std::get<0>(p).contains(std::get<1>(p)); });
        return require(inside).transform([&] { return Potentials{domain, std::move(f), std::move(rule), x}; });
    }));
}
// The shortest and the longest of the lengths of the domain, 1 if there is none.
auto scales(const std::vector<FactorKernel>& factors) -> std::pair<double, double> {
    double low = std::numeric_limits<double>::infinity();
    double high = 0.0;
    for (const FactorKernel& f : factors) {
        if (f.bounded()) {
            low = std::min(low, f.length());
            high = std::max(high, f.length());
        }
    }
    return high > 0.0 ? std::pair{low, high} : std::pair{1.0, 1.0};
}

}  // namespace

auto product_poisson_kernel(const ProductDomain& domain, Z sigma, Point x, const DomainFace& face, Point y) -> Result<Z> {
    return require(face.axis < domain.size() && y.size() == domain.size()).and_then([&] { return factors_of(domain); }).and_then([&](const std::vector<FactorKernel>& factors) -> Result<Z> {
        const auto end = end_at(domain[face.axis], face.upper);
        const double wall = face.upper ? factors[face.axis].length() : 0.0;
        return require(end.has_value() && y[face.axis] == wall).and_then([&] {
            const bool value = end.value_or(DomainEnd{}).kind == EndCondition::value;
            const double sign = value && face.upper ? -1.0 : 1.0;
            return product_green(domain, sigma, x, y, value ? SourceAxis{face.axis} : std::nullopt).transform([&](Z g) { return sign * g; });
        });
    });
}

auto solve_on_product(const ProductDomain& domain, double sigma, const DomainFunction& f, const BoundaryData& g, Point x) -> Result<DomainSolution> {
    return require(sigma >= 0.0 && std::isfinite(sigma)).and_then([&] { return zip_results(potentials_at(domain, x), factors_of(domain)); }).and_then(unpacked([&](const Potentials& p, const std::vector<FactorKernel>& factors) {
        const bool exponential = std::ranges::any_of(factors, [](const FactorKernel& k) { return k.bounded() && !k.zero_mode(); });
        const double power = std::ranges::fold_left(factors, 0.0, [](double s, const FactorKernel& k) { return s + k.decay(); });
        const bool zero_mode = has_zero_mode(domain);
        return require(sigma > 0.0 || exponential || zero_mode || power > 1.0).and_then([&] {
            const auto [low, high] = scales(factors);
            const auto total = [&](double t) { return (f ? p.inside(t, f) : 0.0) + (g ? p.boundary(t, g) : 0.0); };
            // After a long time only the mean is left.
            const double mean = zero_mode ? total(100.0 * high * high) : 0.0;
            const double volume = std::ranges::fold_left(factors, 1.0, [](double v, const FactorKernel& k) { return k.bounded() ? v * k.length() : v; });
            return log_time_integral([&](double t) { return Z{std::exp(-sigma * t) * (total(t) - (sigma == 0.0 ? mean : 0.0))}; }, std::log(low * low / 10.0), false, 1e-14).and_then([&](Z v) {
                return require(std::isfinite(v.real()), MathError::overflow).transform([&] { return DomainSolution{.value = v.real(), .defect = sigma == 0.0 ? mean * volume : 0.0}; });
            });
        });
    }));
}

auto heat_on_product(const ProductDomain& domain, double diffusivity, const HeatData& data, double t, Point x) -> Result<double> {
    return require(diffusivity > 0.0 && std::isfinite(diffusivity) && t > 0.0 && std::isfinite(diffusivity * t)).and_then([&] { return potentials_at(domain, x); }).and_then([&](const Potentials& p) {
        const double start = data.initial ? p.inside(diffusivity * t, data.initial) : 0.0;
        // Over the age of what has come in.
        const auto later = !data.source && !data.boundary ? Result<Z>{Z{}} : log_time_integral([&](double age) {
            const double then = t - age;
            const double inside = data.source ? p.inside(diffusivity * age, [&](Point y) { return data.source(y, then); }) : 0.0;
            const double through = data.boundary ? diffusivity * p.boundary(diffusivity * age, [&](const DomainFace& face, Point y) { return data.boundary(face, y, then); }) : 0.0;
            return Z{inside + through};
        }, std::log(t), true, 1e-14);
        return later.and_then([&](Z v) { return require(std::isfinite(start + v.real()), MathError::overflow).transform([&] { return start + v.real(); }); });
    });
}

}  // namespace nimblecas::green
