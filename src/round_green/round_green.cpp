// NimbleCAS Green functions on round domains: balls and shells, clamped plates, cylinder, sphere.
// @author Olumuyiwa Oluwasanmi

module nimblecas.round_green;

import std;
import nimblecas.core;
import nimblecas.free_green;
import nimblecas.legendre_general;
import nimblecas.product_green;
import nimblecas.quadrature;
import nimblecas.railway;
import nimblecas.singular_green;

namespace nimblecas::green {
namespace {

using Z = std::complex<double>;
using Point = std::span<const double>;
constexpr double kPi = std::numbers::pi;
constexpr int kMostTerms = 3000;

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> { return condition ? Result<void>{} : std::unexpected(error); }
auto finite(Z v) -> Result<Z> { return require(std::isfinite(v.real()) && std::isfinite(v.imag()), MathError::overflow).transform([&] { return v; }); }
auto dot(Point a, Point b) -> double { return std::inner_product(a.begin(), a.end(), b.begin(), 0.0); }
auto length(Point a) -> double { return std::sqrt(dot(a, a)); }
auto distance(Point a, Point b) -> double { return std::sqrt(std::inner_product(a.begin(), a.end(), b.begin(), 0.0, std::plus{}, [](double p, double q) { return (p - q) * (p - q); })); }
auto sphere_area(int n) -> double { return 2.0 * std::pow(kPi, n / 2.0) / std::tgamma(n / 2.0); }
auto good_end(const DomainEnd& e) -> bool { return e.kind == EndCondition::value || e.kind == EndCondition::slope || (e.kind == EndCondition::film && e.film > 0.0 && std::isfinite(e.film)); }

// Two points by their distances from the middle and the cosine between them.
struct Places {
    double r = 0.0;
    double s = 0.0;
    double cosine = 1.0;
    double distance = 0.0;
};
auto check(const RoundDomain& d) -> Result<void> {
    return require(d.dimension >= 2 && d.dimension <= 20 && d.inner >= 0.0 && d.inner < d.outer && !(d.inner == 0.0 && std::isinf(d.outer)) && good_end(d.at_inner) && good_end(d.at_outer));
}
auto places(const RoundDomain& d, Point x, Point s) -> Result<Places> {
    const auto n = static_cast<std::size_t>(d.dimension);
    return check(d).and_then([&] { return require(x.size() == n && s.size() == n); }).and_then([&] {
        const double a = length(x);
        const double b = length(s);
        // Points on the boundary may lie outside by rounding.
        const auto inside = [&](double r) { return std::isfinite(r) && r >= d.inner * (1.0 - 1e-14) && r <= d.outer * (1.0 + 1e-14); };
        return require(inside(a) && inside(b)).transform([&] { return Places{.r = std::clamp(a, d.inner, d.outer), .s = std::clamp(b, d.inner, d.outer), .cosine = a > 0.0 && b > 0.0 ? std::clamp(dot(x, s) / (a * b), -1.0, 1.0) : 1.0, .distance = distance(x, s)}; });
    });
}
auto free_of_flux(const RoundDomain& d) -> bool {
    return std::isfinite(d.outer) && d.at_outer.kind == EndCondition::slope && (d.inner == 0.0 || d.at_inner.kind == EndCondition::slope);
}
auto radial_problem(const RoundDomain& d, Z sigma, double l) -> RadialProblem {
    // The normal is outward: against r at the inner end.
    const auto end = [](const DomainEnd& e, double outward) { return e.kind == EndCondition::value ? RadialEnd{} : RadialEnd{.value = e.kind == EndCondition::film ? e.film : 0.0, .slope = outward}; };
    return {.dimension = d.dimension, .angular = l, .sigma = sigma, .inner = d.inner, .outer = d.outer, .at_inner = end(d.at_inner, -1.0), .at_outer = end(d.at_outer, 1.0)};
}

// r^(1-n) integrated, with the sign: -log r, or r^(2-n) / (n - 2).
auto decaying(int n, double r) -> double { return n == 2 ? -std::log(r) : std::pow(r, 2.0 - n) / (n - 2.0); }
// The angular number 0 of the generalized function without flux, less that of all of space: f(r) + f(s) + c with (r^(n-1) f')' = r^(n-1) / mass.
auto balanced_mean(const RoundDomain& d, double r, double s) -> double {
    const int n = d.dimension;
    const double a = d.inner;
    const double b = d.outer;
    const double hole = std::pow(a, n);
    const double mass = (std::pow(b, n) - hole) / n;
    const auto f = [&](double x) { return x * x / (2.0 * n * mass) + (a > 0.0 ? hole / (n * mass) * decaying(n, x) : 0.0); };
    // The integrals of r^(n-1) r^2 and of r^(n-1) times the decaying solution.
    const auto moment = [&](double x) { return x == 0.0 ? 0.0 : n == 2 ? -x * x * (std::log(x) / 2.0 - 0.25) : x * x / (2.0 * (n - 2.0)); };
    const double mean = ((std::pow(b, n + 2) - std::pow(a, n + 2)) / ((n + 2.0) * 2.0 * n * mass) + (a > 0.0 ? hole / (n * mass) * (moment(b) - moment(a)) : 0.0)) / mass;
    return f(r) + f(s) - mean - decaying(n, b) - f(b);
}

// The sum over l of weight_l(cosine) term(l), with the weights of the addition theorem: 1 and 2 cos(l a) over 2 pi in the plane, and
// (l + m) / m C_l^m(cosine) over the area of the unit sphere for m = n/2 - 1.
// `terms` gives the first `count` of them; more are asked for until they are small.
template <class F>
auto angular_series(int n, double cosine, const F& terms) -> Result<Z> {
    struct State {
        int l = 0;
        double now = 1.0;     // the polynomials for l and l - 1
        double before = 0.0;
        Z sum;
        double largest = 0.0;
        int small = 0;
        std::vector<Z> known = {};
    };
    const double m = n / 2.0 - 1.0;
    const double area = sphere_area(n);
    // The polynomials grow with l in more than two dimensions, but not faster than their value at 1.
    return try_while(State{}, [](const State& s) { return s.small < 4; }, [&](State s) {
               const auto at = static_cast<std::size_t>(s.l);
               const auto enough = at < s.known.size() ? Result<void>{} : require(s.l < kMostTerms, MathError::not_converged).and_then([&] { return terms(std::max<std::size_t>(48, 2 * at)); }).transform(assign_to(s.known));
               return enough.transform([&] {
                   const Z t = s.known[at];
                   const double weight = n == 2 ? (s.l == 0 ? 1.0 : 2.0) : (s.l + m) / m;
                   s.sum += weight * s.now * t;
                   s.largest = std::max(s.largest, std::abs(s.sum));
                   const double at_one = n == 2 ? 1.0 : std::exp(std::lgamma(s.l + 2.0 * m) - std::lgamma(2.0 * m) - std::lgamma(s.l + 1.0));
                   s.small = std::abs(t) * weight * at_one <= 1e-17 * s.largest ? s.small + 1 : 0;
                   const double next = n == 2 ? (s.l == 0 ? cosine : 2.0 * cosine * s.now - s.before) : (2.0 * cosine * (s.l + m) * s.now - (s.l + 2.0 * m - 1.0) * s.before) / (s.l + 1.0);
                   s.before = s.now;
                   s.now = next;
                   ++s.l;
                   return s;
               });
           })
        .transform([&](const State& s) { return s.sum / area; });
}

// |s| |x - s'| for the image s' of s in the sphere of the radius: the length that makes the image.
auto image_length(double radius, const Places& p) -> double { return std::sqrt(std::max(0.0, p.r * p.r * p.s * p.s - 2.0 * radius * radius * p.r * p.s * p.cosine + std::pow(radius, 4))); }

// What the boundary adds to the kernel in all of space, by closed forms where they are known.
auto reflection(const RoundDomain& d, Z sigma, const Places& p) -> Result<Z> {
    const int n = d.dimension;
    const bool ball = d.inner == 0.0;
    const bool simple = ball || std::isinf(d.outer);
    const double radius = ball ? d.outer : d.inner;
    const EndCondition kind = ball ? d.at_outer.kind : d.at_inner.kind;
    if (sigma == 0.0 && simple && kind == EndCondition::value) {
        const double image = image_length(radius, p) / radius;
        return laplace_free(n, image).transform([](double g) { return Z{-g}; });
    }
    if (sigma == 0.0 && ball && kind == EndCondition::slope && n <= 3) {
        const double image = image_length(radius, p);
        const double r2 = radius * radius;
        const Z middle = balanced_mean(d, 0.0, 0.0);
        const double squares = (p.r * p.r + p.s * p.s) / 2.0 / std::pow(radius, n);
        return require(image > 0.0).transform([&] {
            return n == 2 ? (middle - std::log(image / r2) + squares) / (2.0 * kPi) : (middle - 1.0 / radius + radius / image + std::log(2.0 * r2 / (r2 - p.r * p.s * p.cosine + image)) / radius + squares) / (4.0 * kPi);
        });
    }
    // At the middle only the angular number 0 is left, and the limit is taken close to it.
    const double small = 1e-150;
    const double r = std::max(p.r, small);
    const double s = std::max(p.s, small);
    return angular_series(n, p.cosine, [&](std::size_t count) -> Result<std::vector<Z>> {
        if (sigma != 0.0 && p.r > 0.0 && p.s > 0.0) {
            return radial_reflections(radial_problem(d, sigma, 0.0), r, s, count);
        }
        const bool balanced = sigma == 0.0 && free_of_flux(d);
        const auto rest = p.r == 0.0 || p.s == 0.0 ? Result<std::vector<Z>>{std::vector<Z>(count - 1)} : radial_reflections(radial_problem(d, sigma, 1.0), r, s, count - 1);
        return zip_results(balanced ? Result<Z>{Z{balanced_mean(d, p.r, p.s)}} : radial_reflection(radial_problem(d, sigma, 0.0), r, s), rest).transform(unpacked([](Z first, std::vector<Z> all) {
            all.insert(all.begin(), first);
            return all;
        }));
    });
}

}  // namespace

auto round_green(const RoundDomain& d, Z sigma, Point x, Point s) -> Result<Z> {
    return require(std::isfinite(sigma.real()) && std::isfinite(sigma.imag())).and_then([&] { return places(d, x, s); }).and_then([&](const Places& p) {
        return zip_results(helmholtz_free(d.dimension, sigma, p.distance), reflection(d, sigma, p));
    }).and_then(unpacked([](Z free, Z reflected) { return finite(free + reflected); }));
}

auto round_poisson_kernel(const RoundDomain& d, Z sigma, Point x, Point y) -> Result<Z> {
    return places(d, x, y).and_then([&](const Places& p) -> Result<Z> {
        const bool outer = p.s == d.outer || std::abs(p.s - d.outer) <= 1e-13 * p.s;
        const bool inner = d.inner > 0.0 && std::abs(p.s - d.inner) <= 1e-13 * p.s;
        const EndCondition kind = outer ? d.at_outer.kind : d.at_inner.kind;
        return require((outer || inner) && p.distance > 0.0).and_then([&]() -> Result<Z> {
            if (kind != EndCondition::value) {
                return round_green(d, sigma, x, y);
            }
            const double radius = outer ? d.outer : d.inner;
            if (sigma == 0.0 && (d.inner == 0.0 || std::isinf(d.outer))) {
                return finite(std::abs((radius - p.r) * (radius + p.r)) / (sphere_area(d.dimension) * radius * std::pow(p.distance, d.dimension)));
            }
            // Each harmonic on the sphere is carried inside by the solution that is 1 there.
            const double r = std::max(p.r, 1e-150);
            return angular_series(d.dimension, p.cosine, [&](std::size_t count) { return radial_carriers(radial_problem(d, sigma, 0.0), r, outer, count); }).transform([&](Z g) { return g / std::pow(radius, d.dimension - 1); });
        });
    });
}

auto round_heat_kernel(const RoundDomain& d, double t, Point x, Point s) -> Result<double> {
    constexpr int kNodes = 24;
    return require(t > 0.0 && std::isfinite(t)).and_then([&] { return places(d, x, s); }).and_then([&](const Places& p) {
        // The reflection only, on z = (N / t) (0.1309 - 0.1194 u^2 + 0.25 i u); the lower half is the conjugate of the upper one.
        return zip_results(heat_free(d.dimension, 1.0, t, p.distance), try_fold(std::views::iota(0, kNodes / 2), 0.0, [&](double sum, int k) {
            const double u = (2.0 * k + 1.0) * kPi / kNodes;
            const double scale = kNodes / t;
            const Z z = scale * Z{0.1309 - 0.1194 * u * u, 0.25 * u};
            const Z step = scale * Z{-0.2388 * u, 0.25};
            return reflection(d, z, p).transform([&](Z g) { return sum + 2.0 / kNodes * (std::exp(z * t) * step * g).imag(); });
        })).transform(unpacked([](double free, double reflected) { return free + reflected; }));
    });
}

namespace {

// distance^(4-n) times the integral of (v^2 - 1) v^(1-n) from 1 to a, over four times the area of the unit sphere (Boggio).
auto boggio(int n, double distance, double a) -> Result<double> {
    return gauss_legendre(16).and_then([&](const GaussRule& rule) {
        const double integral = [&] {
            if (a < 2.0) {  // where the closed form is a small difference
                return std::ranges::fold_left(std::views::zip(rule.nodes, rule.weights), 0.0, [&](double sum, const auto& p) {
                    const double v = 1.0 + (a - 1.0) * (std::get<0>(p) + 1.0) / 2.0;
                    return sum + std::get<1>(p) * (a - 1.0) / 2.0 * (v - 1.0) * (v + 1.0) * std::pow(v, 1.0 - n);
                });
            }
            const auto power = [&](double e) { return e == 0.0 ? std::log(a) : std::expm1(e * std::log(a)) / e; };
            return power(4.0 - n) - power(2.0 - n);
        }();
        const double g = std::pow(distance, 4.0 - n) * integral / (4.0 * sphere_area(n));
        return require(std::isfinite(g), MathError::overflow).transform([&] { return g; });
    });
}
// The value for x = s in two and three dimensions, where it is finite: the limit d^(4-n) a^(4-n) / (4 - n) for large a.
auto boggio_middle(int n, double image) -> Result<double> { return require(n <= 3).transform([&] { return std::pow(image, 4.0 - n) / (4.0 - n) / (4.0 * sphere_area(n)); }); }

}  // namespace

auto clamped_ball_green(double radius, Point x, Point s) -> Result<double> {
    const RoundDomain d{.dimension = static_cast<int>(std::min<std::size_t>(x.size(), 21)), .outer = radius};
    return require(std::isfinite(radius)).and_then([&] { return places(d, x, s); }).and_then([&](const Places& p) {
        const double image = image_length(radius, p) / radius;
        return p.distance == 0.0 ? boggio_middle(d.dimension, image) : boggio(d.dimension, p.distance, std::max(1.0, image / p.distance));
    });
}
auto clamped_half_space_green(Point x, Point s) -> Result<double> {
    return require(x.size() >= 2 && x.size() <= 20 && s.size() == x.size() && x.back() >= 0.0 && s.back() >= 0.0 && std::isfinite(length(x)) && std::isfinite(length(s))).and_then([&] {
        const double d = distance(x, s);
        const double image = std::sqrt(d * d + 4.0 * x.back() * s.back());
        const int n = static_cast<int>(x.size());
        return d == 0.0 ? boggio_middle(n, image) : boggio(n, d, image / d);
    });
}

// ---- Cylinder and sphere ------------------------------------------------------------------------------------------------------------------------------

namespace {

struct HeightMode {
    double eigenvalue = 0.0;
    double product = 0.0;
};
// The eigenfunctions of a bounded factor with value and slope ends at the two heights.
auto height_mode(const DomainFactor& f, int n, double z, double w) -> HeightMode {
    if (std::holds_alternative<PeriodicLine>(f)) {
        const double l = std::get<PeriodicLine>(f).length;
        const double k = 2.0 * kPi * n / l;
        return {.eigenvalue = k * k, .product = (n == 0 ? 1.0 : 2.0) / l * std::cos(k * (z - w))};
    }
    const Interval& i = std::get<Interval>(f);
    const bool first = i.left.kind == EndCondition::value;
    const bool second = i.right.kind == EndCondition::value;
    const double k = (first && second ? n + 1.0 : first || second ? n + 0.5 : n) * kPi / i.length;
    return {.eigenvalue = k * k, .product = (k == 0.0 ? 1.0 : 2.0) / i.length * (first ? std::sin(k * z) * std::sin(k * w) : std::cos(k * z) * std::cos(k * w))};
}

// About the number of terms for a bounded factor: a series over angular numbers for each mode, both as long as the wave number is large.
auto work_of(const RoundDomain& section, const DomainFactor& height, Z sigma) -> double {
    const double waves = std::sqrt(std::max(0.0, -sigma.real()));
    const double length = std::holds_alternative<PeriodicLine>(height) ? std::get<PeriodicLine>(height).length / 2.0 : std::get<Interval>(height).length;
    const double radius = std::isfinite(section.outer) ? section.outer : section.inner;
    return (10.0 + waves * length / kPi) * (50.0 + waves * radius);
}

// What the wall of a cylinder without end adds: the integral over the wave numbers k along it, in panels of log k, since the reflection has a logarithm at k = 0 for sigma = 0. For waves the
// reflection has poles at the guided ones, k^2 = -sigma - an eigenvalue of the section, and a branch point at k^2 = -sigma: outgoing waves leave them above the path, which is
// bent below the axis there, by so little that exp(i k z) does not grow much.
auto by_wave_numbers(const RoundDomain& section, Z sigma, const Places& p, double z, double w, double sign) -> Result<Z> {
    if (sigma.imag() > 0.0) {
        return by_wave_numbers(section, std::conj(sigma), p, z, w, sign).transform([](Z g) { return std::conj(g); });
    }
    struct Walk {
        Z sum;
        double largest = 0.0;
        int panel = 0;
        int small = 0;
    };
    const double reach = std::isfinite(section.outer) ? 2.0 * section.outer - p.r - p.s : p.r + p.s - 2.0 * section.inner;
    const double start = std::log(1.0 / std::max(reach, 1e-3 * p.r));
    const double farthest = sign == 0.0 ? std::abs(z - w) : z + w;
    const double waves = std::sqrt(std::max(0.0, -sigma.real()));
    const double bend = waves == 0.0 ? 0.0 : std::min(0.25 * waves, 1.5 / std::max(farthest, 1e-300));
    // k = t - i bend u exp(1 - u) for u = t / waves: deepest at the last branch point, and back at the axis after it.
    const auto path = [&](double t) { return bend == 0.0 ? Z{t} : Z{t, -bend * t / waves * std::exp(1.0 - t / waves)}; };
    const auto slope = [&](double t) { return bend == 0.0 ? Z{1.0} : Z{1.0, -bend / waves * (1.0 - t / waves) * std::exp(1.0 - t / waves)}; };
    const auto whole = [&](const GaussRule& rule, int refined) {
        const auto walk = [&](Walk first, int direction) {
            first.panel = 0;
            first.small = 0;
            return try_while(first, [](const Walk& a) { return a.small < 3; }, [&](Walk a) {
                const double from = start + 0.7 * (direction > 0 ? a.panel : -a.panel - 1);
                const double top = std::exp(from + 0.7);
                // Shorter ones where the waves are fast, and where the path is close to the poles.
                const double fastest = 0.7 * top * farthest;
                const double narrow = bend > 0.0 && top > 0.1 * bend && top < 8.0 * waves ? 0.7 * top / bend : 0.0;
                const int pieces = refined * (1 + static_cast<int>(std::min(1000.0, fastest / 6.0 + narrow)));
                const double half = 0.35 / pieces;
                return require(a.panel < 80, MathError::not_converged).and_then([&] {
                    return try_fold(std::views::iota(0, pieces), Z{}, [&](Z so_far, int piece) {
                        return try_fold(std::views::zip(rule.nodes, rule.weights), so_far, [&](Z sum, const auto& q) {
                            const double t = std::exp(from + half * (2.0 * piece + std::get<0>(q) + 1.0));
                            const Z k = path(t);
                            const Z wave = std::cos(k * (z - w)) + sign * std::cos(k * (z + w));
                            return reflection(section, sigma + k * k, p).transform([&](Z g) { return sum + half * std::get<1>(q) * t * slope(t) * wave * g / kPi; });
                        });
                    });
                }).transform([&](Z part) {
                    a.sum += part;
                    a.largest = std::max(a.largest, std::abs(a.sum));
                    // Not before the poles are behind it.
                    a.small = std::abs(part) <= 1e-13 * a.largest && (direction < 0 || top > 2.0 * waves) ? a.small + 1 : 0;
                    ++a.panel;
                    return a;
                });
            });
        };
        return walk({}, -1).and_then([&](const Walk& a) { return walk(a, 1); }).transform([](const Walk& a) { return a.sum; });
    };
    if (waves == 0.0) {
        return gauss_legendre(10).and_then([&](const GaussRule& rule) { return whole(rule, 1); });
    }
    struct Refined {
        Z value;
        double error = std::numeric_limits<double>::infinity();
        int pieces = 1;
    };
    return gauss_legendre(16).and_then([&](const GaussRule& rule) {
        return whole(rule, 1).and_then([&](Z first) {
            return try_while(Refined{.value = first}, [](const Refined& r) { return !(r.error <= 1e-10 * std::abs(r.value) + 1e-15); }, [&](const Refined& r) {
                return require(r.pieces < 16, MathError::not_converged).and_then([&] { return whole(rule, 2 * r.pieces); }).transform([&](Z next) { return Refined{.value = next, .error = std::abs(next - r.value), .pieces = 2 * r.pieces}; });
            });
        });
    }).transform([](const Refined& r) { return r.value; });
}

}  // namespace

auto cylinder_green(const RoundDomain& section, const DomainFactor& height, Z sigma, Point x, Point s) -> Result<Z> {
    const bool bounded = std::holds_alternative<Interval>(height) || std::holds_alternative<PeriodicLine>(height);
    const bool film = (std::holds_alternative<Interval>(height) && (std::get<Interval>(height).left.kind == EndCondition::film || std::get<Interval>(height).right.kind == EndCondition::film)) ||
                      (std::holds_alternative<HalfLine>(height) && std::get<HalfLine>(height).end.kind == EndCondition::film);
    return require(section.dimension == 2 && x.size() == 3 && s.size() == 3 && !film)
        .and_then([&] { return require(!bounded || work_of(section, height, sigma) <= 1e6, MathError::not_converged); })
        // Between the ends without the wall, which also checks the heights.
        .and_then([&] { return zip_results(places(section, x.first(2), s.first(2)), product_green({WholeLine{}, WholeLine{}, height}, sigma, x, s)); })
        .and_then(unpacked([&](const Places& p, Z between) -> Result<Z> {
            const double z = x.back();
            const double w = s.back();
            if (bounded) {
                struct State {
                    Z sum;
                    int n = 0;
                    int small = 0;
                };
                return try_while(State{.sum = between}, [](const State& a) { return a.small < 4; }, [&](State a) {
                           const HeightMode m = height_mode(height, a.n, z, w);
                           return require(a.n < kMostTerms, MathError::not_converged).and_then([&] { return reflection(section, sigma + m.eigenvalue, p); }).transform([&](Z g) {
                               a.sum += m.product * g;
                               a.small = std::abs(g) <= 1e-16 * std::abs(a.sum) ? a.small + 1 : 0;
                               ++a.n;
                               return a;
                           });
                       })
                    .transform([](const State& a) { return a.sum; });
            }
            const double sign = !std::holds_alternative<HalfLine>(height) ? 0.0 : std::get<HalfLine>(height).end.kind == EndCondition::value ? -1.0 : 1.0;
            return by_wave_numbers(section, sigma, p, z, w, sign).transform([&](Z rest) { return between + rest; });
        }))
        .and_then(finite);
}

auto sphere_surface_green(double radius, Z sigma, double angle) -> Result<Z> {
    return require(radius > 0.0 && std::isfinite(radius) && std::isfinite(sigma.real()) && std::isfinite(sigma.imag()) && angle > 0.0 && angle <= kPi).and_then([&]() -> Result<Z> {
        const double half = std::sin(angle / 2.0);
        if (sigma == 0.0) {
            return Z{-(2.0 * std::log(half) + 1.0) / (4.0 * kPi)};
        }
        // nu = -1/2 + sqrt(1/4 - sigma R^2); at the angle pi the function of Legendre is 1.
        const Z nu = -0.5 + std::sqrt(Z{0.25} - sigma * radius * radius);
        const Z sine = std::sin(kPi * nu);
        return require(std::abs(sine) > 1e-14 * (1.0 + std::abs(nu))).and_then([&] { return angle == kPi ? Result<Z>{Z{1.0}} : ferrers_p(nu, 0.0, 2.0 * half * half - 1.0); }).and_then([&](Z p) { return finite(-p / (4.0 * sine)); });
    });
}

}  // namespace nimblecas::green
