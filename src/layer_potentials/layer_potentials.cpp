// NimbleCAS layer potentials and boundary integral equations in the plane.
// @author Olumuyiwa Oluwasanmi

module nimblecas.layer_potentials;

import std;
import nimblecas.core;
import nimblecas.free_green;
import nimblecas.matrix_functions;
import nimblecas.product_green;
import nimblecas.railway;
import nimblecas.special;

namespace nimblecas::green {
namespace {

using Z = std::complex<double>;
constexpr double kPi = std::numbers::pi;
constexpr std::size_t kMostSamples = 20'000;

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> { return condition ? Result<void>{} : std::unexpected(error); }
auto indices(std::size_t n) { return std::views::iota(std::size_t{0}, n); }
auto finite(Z z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
auto finite(const PlaneVector& v) -> bool { return std::isfinite(v.front()) && std::isfinite(v.back()); }
auto dot(const PlaneVector& a, const PlaneVector& b) -> double { return a.front() * b.front() + a.back() * b.back(); }
auto minus(const PlaneVector& a, const PlaneVector& b) -> PlaneVector { return {a.front() - b.front(), a.back() - b.back()}; }
auto length(const PlaneVector& a) -> double { return std::hypot(a.front(), a.back()); }

// ---- The kernel ----------------------------------------------------------------------------------------------------------------------------

struct Medium {
    Z sigma;
    Z kappa;
    bool wave = false;
};
auto medium_of(Z sigma) -> Result<Medium> {
    const bool wave = sigma.imag() == 0.0 && sigma.real() < 0.0;
    return require(finite(sigma)).transform([&] { return Medium{.sigma = sigma, .kappa = wave ? Z{0.0, -std::sqrt(-sigma.real())} : std::sqrt(sigma), .wave = wave}; });
}
// F and dF/dr at r, and the factors of the logarithm in them: F = -(first log r + ..) / (2 pi), dF/dr = -(second log r + ..) / (2 pi).
struct KernelParts {
    Z value;
    Z slope;
    Z first;
    Z second;
};
auto kernel_at(const Medium& m, double r, bool split) -> Result<KernelParts> {
    if (m.sigma == 0.0) {
        return require(r > 0.0).transform([&] { return KernelParts{.value = -std::log(r) / (2.0 * kPi), .slope = -1.0 / (2.0 * kPi * r), .first = 1.0, .second = 0.0}; });
    }
    const Z z = m.kappa * r;
    const auto decaying = [&]() -> Result<std::pair<Z, Z>> {
        if (m.wave) {  // K_0(-i x) = i pi/2 H_0(x), K_1(-i x) = -pi/2 H_1(x)
            return zip_results(hankel_1(0.0, std::abs(z)), hankel_1(1.0, std::abs(z))).transform(unpacked([](Z a, Z b) { return std::pair{Z{0.0, kPi / 2.0} * a, -kPi / 2.0 * b}; }));
        }
        if (m.sigma.imag() == 0.0) {
            return z.real() > 650.0 ? Result<std::pair<Z, Z>>{std::pair{Z{}, Z{}}} : zip_results(bessel_k(0.0, z.real()), bessel_k(1.0, z.real())).transform(unpacked([](double a, double b) { return std::pair{Z{a}, Z{b}}; }));
        }
        return z.real() > 650.0 ? Result<std::pair<Z, Z>>{std::pair{Z{}, Z{}}} : zip_results(complex_bessel_k(0.0, z), complex_bessel_k(1.0, z)).transform(unpacked([](Z a, Z b) { return std::pair{a, b}; }));
    };
    return require(r > 0.0).and_then([&] { return require(std::abs(z) < 1e5, MathError::not_implemented); }).and_then(decaying).and_then([&](const std::pair<Z, Z>& k) -> Result<KernelParts> {
        KernelParts out{.value = k.first / (2.0 * kPi), .slope = -m.kappa * k.second / (2.0 * kPi), .first = 0.0, .second = 0.0};
        if (!split) {
            return out;
        }
        if (m.wave) {
            return zip_results(bessel_j(0.0, std::abs(z)), bessel_j(1.0, std::abs(z))).transform(unpacked([&](double a, double b) {
                out.first = a;
                out.second = -std::abs(m.kappa) * b;
                return out;
            }));
        }
        return zip_results(complex_bessel_i(0.0, z), complex_bessel_i(1.0, z)).transform(unpacked([&](Z a, Z b) {
            out.first = a;
            out.second = m.kappa * b;
            return out;
        }));
    });
}

// ---- The curve ------------------------------------------------------------------------------------------------------------------------------------

struct CurvePoint {
    PlaneVector at{};
    PlaneVector normal{};
    double speed = 0.0;
    double bend = 0.0;  // the diagonal of both double layer kernels
};
auto curve_point(const ClosedCurve& c, double t) -> Result<CurvePoint> {
    const PlaneVector p = c.point(t);
    const PlaneVector v = c.velocity(t);
    const PlaneVector a = c.acceleration(t);
    const double speed = length(v);
    return require(finite(p) && finite(v) && finite(a) && speed > 0.0).transform([&] {
        return CurvePoint{.at = p, .normal = {v.back() / speed, -v.front() / speed}, .speed = speed, .bend = -(v.front() * a.back() - v.back() * a.front()) / (4.0 * kPi * speed * speed)};
    });
}
auto nodes_of(const ClosedCurve& c, std::size_t count) -> Result<std::vector<CurvePoint>> {
    return require(c.point && c.velocity && c.acceleration).and_then([&] { return try_transform(indices(count), [&](std::size_t j) { return curve_point(c, 2.0 * kPi * static_cast<double>(j) / static_cast<double>(count)); }); });
}
auto perimeter(const std::vector<CurvePoint>& nodes) -> double { return std::ranges::fold_left(nodes, 0.0, [](double s, const CurvePoint& p) { return s + p.speed; }) * 2.0 * kPi / static_cast<double>(nodes.size()); }
auto good_curve(const std::vector<CurvePoint>& nodes) -> Result<void> {
    // The area by the divergence theorem is positive for a counterclockwise curve.
    const double area = std::ranges::fold_left(nodes, 0.0, [](double s, const CurvePoint& p) { return s + dot(p.at, p.normal) * p.speed; });
    return require(area > 0.0 && std::isfinite(area));
}

// How many points of the trapezoidal rule the potential at x needs: its error is about exp(-points distance / speed).
struct Approach {
    std::size_t points = 0;
    bool inside = false;
};
auto approach(const ClosedCurve& c, const PlaneVector& x, std::size_t least) -> Result<Approach> {
    return require(finite(x) && least >= 8 && least <= kMostSamples).and_then([&] { return nodes_of(c, 1024); }).and_then([&](const std::vector<CurvePoint>& nodes) {
        double fastest = 0.0;
        double nearest = std::numeric_limits<double>::infinity();
        std::size_t place = 0;
        for (const auto& [j, p] : std::views::enumerate(nodes)) {
            fastest = std::max(fastest, p.speed);
            if (const double d = length(minus(p.at, x)); d < nearest) {
                nearest = d;
                place = static_cast<std::size_t>(j);
            }
        }
        // The nearest point between the samples, by thirds.
        double low = 2.0 * kPi * (static_cast<double>(place) - 1.0) / 1024.0;
        double high = low + 4.0 * kPi / 1024.0;
        const auto distance = [&](double t) { return length(minus(c.point(t), x)); };
        for ([[maybe_unused]] const int step : std::views::iota(0, 60)) {
            const double a = low + (high - low) / 3.0;
            const double b = high - (high - low) / 3.0;
            (distance(a) < distance(b) ? high : low) = distance(a) < distance(b) ? b : a;
        }
        nearest = std::min(nearest, distance((low + high) / 2.0));
        const double wanted = 37.0 * fastest / nearest;
        // The side: along the normal at the nearest point.
        return curve_point(c, (low + high) / 2.0).and_then([&](const CurvePoint& p) {
            return require(wanted <= static_cast<double>(kMostSamples), MathError::not_converged).transform([&] { return Approach{.points = std::max(least, static_cast<std::size_t>(wanted) + 1), .inside = dot(minus(x, p.at), p.normal) < 0.0}; });
        });
    });
}

// The sum of the layers with these weights at x.
struct Layers {
    Z single;
    Z twofold;
};
template <class F>
auto potential(const ClosedCurve& c, Z sigma, const PlaneVector& x, std::size_t points, const F& weights) -> Result<Z> {
    return zip_results(medium_of(sigma), nodes_of(c, points)).and_then(unpacked([&](const Medium& m, const std::vector<CurvePoint>& nodes) {
        const double step = 2.0 * kPi / static_cast<double>(points);
        return try_fold(std::views::enumerate(nodes), Z{}, [&](Z sum, const auto& entry) {
            const auto& [j, p] = entry;
            const PlaneVector d = minus(p.at, x);
            const double r = length(d);
            const Layers w = weights(step * static_cast<double>(j));
            return require(finite(w.single) && finite(w.twofold)).and_then([&] { return kernel_at(m, r, false); }).transform([&](const KernelParts& k) { return sum + step * p.speed * (w.single * k.value + w.twofold * k.slope * dot(d, p.normal) / r); });
        });
    }));
}

// The trigonometric interpolant of values at the points 2 pi j / n for even n.
auto interpolated(const std::vector<Z>& values, double t) -> Z {
    const auto n = static_cast<double>(values.size());
    Z above;
    double below = 0.0;
    double sign = 1.0;
    for (const auto& [j, v] : std::views::enumerate(values)) {
        const double half = (t - 2.0 * kPi * static_cast<double>(j) / n) / 2.0;
        const double sine = std::sin(half);
        if (std::abs(sine) < 1e-15) {
            return v;
        }
        const double w = sign * std::cos(half) / sine;
        above += w * v;
        below += w;
        sign = -sign;
    }
    return above / below;
}

// ---- The equation -------------------------------------------------------------------------------------------------------------------------------------

// The weights of the logarithm log(4 sin^2((t - s) / 2)) at the distance of j points, for n points.
auto logarithm_weights(std::size_t n) -> std::vector<double> {
    const std::size_t half = n / 2;
    return indices(n) | std::views::transform([&](std::size_t j) {
               const double angle = 2.0 * kPi * static_cast<double>(j) / static_cast<double>(n);
               double sum = 0.0;
               for (std::size_t m = 1; m < half; ++m) {
                   sum += std::cos(static_cast<double>(m) * angle) / static_cast<double>(m);
               }
               const double h = static_cast<double>(half);
               return -2.0 * kPi / h * sum - kPi / (h * h) * std::cos(h * angle);
           }) |
           std::ranges::to<std::vector<double>>();
}

struct Boundary {
    ZMatrix single;     // S on the curve
    ZMatrix twofold;    // D, or its transposed: dS/dn
};
auto boundary_matrices(const Medium& m, const std::vector<CurvePoint>& nodes, bool transposed) -> Result<Boundary> {
    const std::size_t n = nodes.size();
    const std::vector<double> logs = logarithm_weights(n);
    const double step = 2.0 * kPi / static_cast<double>(n);
    Boundary b{.single = ZMatrix::zero(n, n), .twofold = ZMatrix::zero(n, n)};
    return try_for_each(indices(n), [&](std::size_t i) {
               const CurvePoint& x = nodes[i];
               return try_for_each(indices(n), [&](std::size_t j) -> Result<void> {
                   const CurvePoint& y = nodes[j];
                   if (i == j) {
                       const Z size = m.sigma == 0.0 ? Z{std::log(y.speed)} : std::log(m.kappa * y.speed / 2.0) + std::numbers::egamma;
                       b.single(i, j) = y.speed * (-logs.front() / (4.0 * kPi) - step * size / (2.0 * kPi));
                       b.twofold(i, j) = step * y.bend;
                       return {};
                   }
                   const PlaneVector d = minus(y.at, x.at);
                   const double r = length(d);
                   const std::size_t apart = i > j ? i - j : j - i;
                   const double sine = std::sin(step * static_cast<double>(apart) / 2.0);
                   const double log = std::log(4.0 * sine * sine);
                   const double facing = transposed ? -dot(d, x.normal) / r : dot(d, y.normal) / r;
                   return kernel_at(m, r, true).transform([&](const KernelParts& k) {
                       const Z s1 = -k.first / (4.0 * kPi);
                       const Z d1 = -k.second / (4.0 * kPi) * facing;
                       b.single(i, j) = y.speed * (logs[apart] * s1 + step * (k.value - s1 * log));
                       b.twofold(i, j) = y.speed * (logs[apart] * d1 + step * (k.slope * facing - d1 * log));
                   });
               });
           })
        .transform([&] { return b; });
}

struct Density {
    std::vector<Z> values;
    Z shift;
    Z defect;
};
auto good_condition(const DomainEnd& e) -> bool { return e.kind == EndCondition::value || e.kind == EndCondition::slope || (e.kind == EndCondition::film && e.film > 0.0 && std::isfinite(e.film)); }

// Whether the integral of the density is part of the solution: for sigma = 0 outside with values and inside with a film.
auto has_constant(const CurveProblem& p) -> bool {
    return p.sigma == 0.0 && (p.condition.kind == EndCondition::value ? p.outside : p.condition.kind == EndCondition::film && !p.outside);
}

auto solved_density(const CurveProblem& p, const Medium& m, std::size_t n, bool checked) -> Result<Density> {
    const bool value = p.condition.kind == EndCondition::value;
    return nodes_of(p.curve, n).and_then([&](const std::vector<CurvePoint>& nodes) {
        return good_curve(nodes).and_then([&] { return boundary_matrices(m, nodes, !value); }).and_then([&](const Boundary& b) {
            const double step = 2.0 * kPi / static_cast<double>(n);
            const bool open = !p.outside && p.condition.kind == EndCondition::slope && m.sigma == 0.0;
            // D q -+ q/2 + kappa S q or the integral of q; or +-(dS/dn q +- q/2) + film S q.
            const double sign = value || !p.outside ? 1.0 : -1.0;
            const double jump = value ? (p.outside ? 0.5 : -0.5) : 0.5;
            const Z of_single = value ? (p.outside ? m.kappa : Z{}) : Z{p.condition.kind == EndCondition::film ? p.condition.film : 0.0};
            // The integral of q makes the inside with a slope solvable, and with a film it is added to S q, whose values for a constant q can vanish.
            const bool film_inside = has_constant(p) && !value;
            const double of_integral = open || (value && has_constant(p)) ? 1.0 : film_inside ? p.condition.film : 0.0;
            ZMatrix a = b.twofold.scaled(sign).plus(b.single.scaled(of_single)).plus(ZMatrix::identity(n).scaled(jump));
            if (of_integral != 0.0) {
                for (const std::size_t i : indices(n)) {
                    for (const std::size_t j : indices(n)) {
                        a(i, j) += of_integral * step * nodes[j].speed;
                    }
                }
            }
            ZMatrix g = ZMatrix::zero(n, 1);
            Z total;
            for (const auto& [j, node] : std::views::enumerate(nodes)) {
                const auto at = static_cast<std::size_t>(j);
                g(at, 0) = p.data(step * static_cast<double>(j));
                total += step * node.speed * g(at, 0);
            }
            if (open) {
                for (const std::size_t j : indices(n)) {
                    g(j, 0) -= total / perimeter(nodes);
                }
            }
            const auto good = require(g.is_finite()).and_then([&]() -> Result<void> {
                return !checked ? Result<void>{} : dense_solve(a, ZMatrix::identity(n)).and_then([&](const ZMatrix& inverse) { return require(inverse.norm1() * a.norm1() < 1e11); });
            });
            return good.and_then([&] { return dense_solve(a, g); }).transform([&](const ZMatrix& q) {
                Density d{.values = q.data, .shift = {}, .defect = open ? total : Z{}};
                if (open) {
                    const ZMatrix u = b.single.times(q);
                    Z mean;
                    for (const std::size_t j : indices(n)) {
                        mean += step * nodes[j].speed * u(j, 0);
                    }
                    d.shift = -mean / perimeter(nodes);
                }
                return d;
            });
        });
    });
}

// The middle of the inside if it lies there, or a point not far from the curve.
auto point_inside(const ClosedCurve& c) -> Result<PlaneVector> {
    return nodes_of(c, 256).and_then([&](const std::vector<CurvePoint>& nodes) {
        PlaneVector middle{};
        const double size = perimeter(nodes) / (2.0 * kPi);
        for (const CurvePoint& p : nodes) {
            middle.front() += p.at.front() / static_cast<double>(nodes.size());
            middle.back() += p.at.back() / static_cast<double>(nodes.size());
        }
        std::vector<PlaneVector> tries{middle};
        for (const double depth : {0.3, 0.1, 0.03}) {
            for (const CurvePoint& p : nodes | std::views::stride(16)) {
                tries.push_back({p.at.front() - depth * size * p.normal.front(), p.at.back() - depth * size * p.normal.back()});
            }
        }
        return try_find_first(tries, [&](const PlaneVector& p) -> Result<std::optional<PlaneVector>> { return encloses(c, p).value_or(false) ? std::optional{p} : std::nullopt; });
    }).and_then([](const std::optional<PlaneVector>& p) { return require(p.has_value(), MathError::not_converged).transform([&] { return p.value_or(PlaneVector{}); }); });
}

}  // namespace

auto ellipse_curve(PlaneVector c, double a, double b) -> Result<ClosedCurve> {
    return require(finite(c) && a > 0.0 && b > 0.0 && std::isfinite(a) && std::isfinite(b)).transform([&] {
        return ClosedCurve{.point = [=](double t) { return PlaneVector{c.front() + a * std::cos(t), c.back() + b * std::sin(t)}; }, .velocity = [=](double t) { return PlaneVector{-a * std::sin(t), b * std::cos(t)}; }, .acceleration = [=](double t) { return PlaneVector{-a * std::cos(t), -b * std::sin(t)}; }};
    });
}
auto star_curve(PlaneVector c, double radius, std::span<const double> amplitudes) -> Result<ClosedCurve> {
    const double size = std::ranges::fold_left(amplitudes, 0.0, [](double s, double a) { return s + std::abs(a); });
    return require(finite(c) && radius > 0.0 && std::isfinite(radius) && size < 1.0 && amplitudes.size() <= 100).transform([&] {
        // z = r(t) exp(i t) and its derivatives.
        const auto derivative = [c, radius, a = std::vector<double>(std::from_range, amplitudes)](double t, int order) {
            const Z turn = std::polar(1.0, t);
            Z r0 = 1.0;
            Z r1;
            Z r2;
            for (const auto& [i, v] : std::views::enumerate(a)) {
                const double k = static_cast<double>(i + 1);
                r0 += v * std::cos(k * t);
                r1 -= v * k * std::sin(k * t);
                r2 -= v * k * k * std::cos(k * t);
            }
            const Z i{0.0, 1.0};
            const Z z = radius * turn * (order == 0 ? r0 : order == 1 ? r1 + i * r0 : r2 + 2.0 * i * r1 - r0);
            return order == 0 ? PlaneVector{c.front() + z.real(), c.back() + z.imag()} : PlaneVector{z.real(), z.imag()};
        };
        return ClosedCurve{.point = [derivative](double t) { return derivative(t, 0); }, .velocity = [derivative](double t) { return derivative(t, 1); }, .acceleration = [derivative](double t) { return derivative(t, 2); }};
    });
}
auto encloses(const ClosedCurve& curve, PlaneVector x) -> Result<bool> {
    return approach(curve, x, 8).transform([](const Approach& a) { return a.inside; });
}

auto single_layer(const ClosedCurve& curve, Z sigma, const CurveFunction& q, PlaneVector x, std::size_t points) -> Result<Z> {
    return require(static_cast<bool>(q)).and_then([&] { return approach(curve, x, points); }).and_then([&](const Approach& a) { return potential(curve, sigma, x, a.points, [&](double t) { return Layers{.single = q(t), .twofold = {}}; }); });
}
auto double_layer(const ClosedCurve& curve, Z sigma, const CurveFunction& q, PlaneVector x, std::size_t points) -> Result<Z> {
    return require(static_cast<bool>(q)).and_then([&] { return approach(curve, x, points); }).and_then([&](const Approach& a) { return potential(curve, sigma, x, a.points, [&](double t) { return Layers{.single = {}, .twofold = q(t)}; }); });
}
auto from_cauchy_data(const ClosedCurve& curve, Z sigma, bool outside, const CurveFunction& u, const CurveFunction& normal_derivative, PlaneVector x, std::size_t points) -> Result<Z> {
    const double sign = outside ? -1.0 : 1.0;
    return require(u && normal_derivative).and_then([&] { return approach(curve, x, points); }).and_then([&](const Approach& a) {
        return potential(curve, sigma, x, a.points, [&](double t) { return Layers{.single = sign * normal_derivative(t), .twofold = -sign * u(t)}; });
    });
}

auto CurveSolution::make(const CurveProblem& problem, std::size_t points) -> Result<CurveSolution> {
    return require(points % 4 == 0 && points >= 16 && points <= 512 && good_condition(problem.condition) && problem.data).and_then([&] { return medium_of(problem.sigma); }).and_then([&](const Medium& m) {
        return zip_results(solved_density(problem, m, points / 2, true), solved_density(problem, m, points, false)).and_then(unpacked([&](const Density& half, const Density& full) {
            CurveSolution s;
            s.curve_ = problem.curve;
            s.sigma_ = problem.sigma;
            s.outside_ = problem.outside;
            const bool value = problem.condition.kind == EndCondition::value;
            s.single_ = value ? (problem.outside ? m.kappa : Z{}) : Z{1.0};
            s.double_ = value ? 1.0 : 0.0;
            s.constant_ = has_constant(problem) ? 1.0 : 0.0;
            s.shift_ = full.shift;
            s.defect_ = full.defect;
            double largest = 0.0;
            double apart = 0.0;
            for (const auto& [a, b] : std::views::zip(half.values, full.values | std::views::stride(2))) {
                largest = std::max(largest, std::abs(b));
                apart = std::max(apart, std::abs(a - b));
            }
            s.change_ = largest > 0.0 ? apart / largest : 0.0;
            s.density_ = full.values;
            return require(std::ranges::all_of(s.density_, [](Z q) { return finite(q); }), MathError::overflow).transform([&] { return s; });
        }));
    });
}
auto CurveSolution::at(PlaneVector x) const -> Result<Z> {
    return approach(curve_, x, density_.size()).and_then([&](const Approach& a) {
        return require(a.inside != outside_).and_then([&] {
            return potential(curve_, sigma_, x, a.points, [&](double t) {
                const Z q = interpolated(density_, t);
                return Layers{.single = single_ * q, .twofold = double_ * q};
            });
        });
    }).and_then([&](Z u) -> Result<Z> {
        if (constant_ == 0.0) {
            return u + shift_;
        }
        // The integral of the density.
        return nodes_of(curve_, density_.size()).transform([&](const std::vector<CurvePoint>& nodes) {
            const double step = 2.0 * kPi / static_cast<double>(nodes.size());
            return u + constant_ * std::ranges::fold_left(std::views::zip(nodes, density_), Z{}, [&](Z sum, const auto& p) { return sum + step * std::get<0>(p).speed * std::get<1>(p); });
        });
    });
}

auto curve_green(const ClosedCurve& curve, Z sigma, bool outside, const DomainEnd& condition, PlaneVector x, PlaneVector s, std::size_t points) -> Result<Z> {
    const bool value = condition.kind == EndCondition::value;
    return require(sigma != 0.0 || value || (condition.kind == EndCondition::film && !outside), MathError::not_implemented)
        .and_then([&] { return require(x != s && finite(x) && finite(s)); })
        .and_then([&] { return zip_results(medium_of(sigma), encloses(curve, s)); })
        .and_then([&](const auto& known) { return (outside && sigma == 0.0 ? point_inside(curve).transform([](const PlaneVector& p) { return std::optional{p}; }) : Result<std::optional<PlaneVector>>{std::nullopt}).transform([&](const auto& p) { return std::tuple_cat(known, std::tuple{p}); }); })
        .and_then(unpacked([&](const Medium& m, bool inside, const std::optional<PlaneVector>& sink) {
            // Outside for sigma = 0 a second source of the other sign inside of the curve keeps the kernel bounded far away.
            const auto in_plane = [&](const PlaneVector& y) { return zip_results(helmholtz_free(2, sigma, length(minus(y, s))), sink ? helmholtz_free(2, sigma, length(minus(y, *sink))) : Result<Z>{Z{}}).transform(unpacked([](Z a, Z b) { return a - b; })); };
            // Minus the conditions of the kernel in all of the plane.
            const CurveFunction data = [&](double t) {
                if (value) {
                    return -in_plane(curve.point(t)).value_or(Z{std::numeric_limits<double>::quiet_NaN()});
                }
                return curve_point(curve, t).and_then([&](const CurvePoint& p) {
                    const PlaneVector d = minus(p.at, s);
                    const double r = length(d);
                    return kernel_at(m, r, false).transform([&](const KernelParts& k) { return -((outside ? -1.0 : 1.0) * k.slope * dot(d, p.normal) / r + condition.film * k.value); });
                }).value_or(Z{std::numeric_limits<double>::quiet_NaN()});
            };
            return require(inside != outside).and_then([&] { return zip_results(in_plane(x), CurveSolution::make({.curve = curve, .sigma = sigma, .outside = outside, .condition = condition, .data = data}, points).and_then([&](const CurveSolution& u) { return u.at(x); })); });
        }))
        .transform(unpacked([](Z free, Z rest) { return free + rest; }));
}

}  // namespace nimblecas::green
