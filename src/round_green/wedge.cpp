// NimbleCAS Green functions on a wedge: images on a cone, and the wave from its tip.
// @author Olumuyiwa Oluwasanmi

module nimblecas.round_green;

import std;
import nimblecas.core;
import nimblecas.free_green;
import nimblecas.product_green;
import nimblecas.quadrature;
import nimblecas.railway;
import nimblecas.special;

namespace nimblecas::green {
namespace {

using Z = std::complex<double>;
constexpr double kPi = std::numbers::pi;

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> { return condition ? Result<void>{} : std::unexpected(error); }

// A kernel in all of space as an analytic function of the square of the distance, and the angle by which the way of the integral below leaves the real axis:
// there waves fall instead of turning faster and faster.
struct Radial {
    std::function<Result<Z>(Z)> value;
    double turn = 0.0;
};
struct Pair {
    double r = 0.0;
    double s = 0.0;
    double height = 0.0;
    [[nodiscard]] auto squared(Z cosine) const -> Z { return (r - s) * (r - s) + 2.0 * r * s * (1.0 - cosine) + height * height; }
};

// The kernel on the cone with the whole angle `period` for the difference `turn` of the angles: the images that are seen directly, and
//   the integral over y of S(y) f(r^2 + s^2 + 2 r s cosh y),
//   S = (q(turn - pi) - q(turn + pi)) / (2 period),   q(a) = sin(2 pi a / period) / (cosh(2 pi y / period) - cos(2 pi a / period)).
auto on_cone(double period, double turn, const Pair& p, const Radial& f) -> Result<Z> {
    const double c = 2.0 * kPi / period;
    const double near = std::remainder(turn, period);
    Result<Z> direct = Z{};
    const auto most = static_cast<int>(std::ceil(kPi / period)) + 1;
    for (const int j : std::views::iota(-most, most + 1)) {
        const double angle = near + j * period;
        // At the border of the shadow an image counts half, as its part of S goes to zero with the distance from there.
        const double weight = std::abs(std::abs(angle) - kPi) < 1e-9 ? 0.5 : std::abs(angle) < kPi ? 1.0 : 0.0;
        if (weight > 0.0) {
            const Result<Z> image = f.value(p.squared(std::cos(angle)));
            direct = zip_results(direct, image).transform(unpacked([&](Z a, Z b) { return a + weight * b; }));
        }
    }
    // The poles of S lie on the imaginary axis, so that a way through 0 with no other point there is as good as the real axis.
    const auto edge = [&](double a, Z y) -> Z {
        const double angle = std::remainder(c * a, 2.0 * kPi);
        if (std::abs(angle) < c * 1e-9) {
            return 0.0;
        }
        // cosh - cos without a difference.
        const Z low = std::sinh(c * y / 2.0);
        const double side = std::sin(angle / 2.0);
        return std::sin(angle) / (2.0 * (low * low + side * side));
    };
    const auto scattered = [&](Z y) { return (edge(near - kPi, y) - edge(near + kPi, y)) / (2.0 * period); };
    // Where the images of the cone fit into the plane nothing is scattered.
    if (std::abs(2.0 * kPi / period - std::round(2.0 * kPi / period)) < 1e-13) {
        return direct;
    }
    const auto integrand = [&](double u) {
        const double bend = std::tanh(u);
        const Z y{u, f.turn * bend};
        const Z weight = 2.0 * scattered(y) * Z{1.0, f.turn * (1.0 - bend * bend)};
        return f.value(p.squared(-std::cosh(y))).transform([&](Z v) { return weight * v; });
    };
    return zip_results(direct, gauss_legendre(16)).and_then(unpacked([&](Z images, const GaussRule& rule) {
        const auto panel = [&](double a, double b) {
            return try_fold(std::views::zip(rule.nodes, rule.weights), Z{}, [&](Z sum, const auto& q) { return integrand(a + (b - a) * (std::get<0>(q) + 1.0) / 2.0).transform([&](Z v) { return sum + std::get<1>(q) * (b - a) / 2.0 * v; }); });
        };
        // Close to the border of a shadow S has a narrow peak at y = 0, as wide as the angle to it: panels that grow from there.
        double width = 0.5;
        for (const double a : {near - kPi, near + kPi}) {
            const double angle = std::abs(std::remainder(c * a, 2.0 * kPi)) / c;
            width = angle > 1e-9 ? std::min(width, angle) : width;
        }
        struct State {
            Z sum;
            double from = 0.0;
            double to = 0.0;
            int small = 0;
        };
        // S falls like exp(-c y), which ends all that f does.
        return try_while(State{.sum = images, .from = 0.0, .to = width}, [](const State& s) { return s.small < 3; }, [&](State s) {
                   return panel(s.from, s.to).transform([&](Z v) {
                       s.sum += v;
                       s.small = s.to > 1.0 && std::abs(v) <= 1e-17 * (1e-3 + std::abs(s.sum)) ? s.small + 1 : 0;
                       const double next = s.to + std::min(1.0, 2.0 * (s.to - s.from));
                       s.from = s.to;
                       s.to = next;
                       return s;
                   });
               })
            .transform([](const State& s) { return s.sum; });
    }));
}

auto in_wedge(const Wedge& w, const WedgePoint& x, const WedgePoint& s, double height, const Radial& f) -> Result<Z> {
    const auto inside = [&](const WedgePoint& p) { return p.r > 0.0 && std::isfinite(p.r) && p.angle >= 0.0 && p.angle <= w.opening; };
    const auto known = [](EndCondition k) { return k == EndCondition::value || k == EndCondition::slope; };
    return require(w.opening > 0.0 && w.opening <= 2.0 * kPi * (1.0 + 1e-15) && known(w.first) && known(w.second) && inside(x) && inside(s) && std::isfinite(height) && (x.r != s.r || x.angle != s.angle || height != 0.0)).and_then([&] {
        const Pair p{.r = x.r, .s = s.r, .height = height};
        const double sign = w.first == EndCondition::value ? -1.0 : 1.0;
        const auto combined = [&](double weight, const Result<Z>& a, const Result<Z>& b) { return zip_results(a, b).transform(unpacked([&](Z u, Z v) { return u + weight * v; })); };
        if (w.first == w.second) {
            // Reflected in one side the wedge is a cone of twice the opening.
            const double period = 2.0 * w.opening;
            return combined(sign, on_cone(period, x.angle - s.angle, p, f), on_cone(period, x.angle + s.angle, p, f));
        }
        // Reflected in both sides, a cone of four times the opening with signs.
        const double period = 4.0 * w.opening;
        const double other = -sign;
        const auto pair = combined(sign, on_cone(period, x.angle - s.angle, p, f), on_cone(period, x.angle + s.angle, p, f));
        const auto turned = combined(sign, on_cone(period, x.angle + s.angle - period / 2.0, p, f), on_cone(period, x.angle - s.angle + period / 2.0, p, f));
        return combined(other, pair, turned);
    });
}

}  // namespace

auto wedge_green(const Wedge& wedge, Z sigma, const WedgePoint& x, const WedgePoint& s, std::optional<double> height) -> Result<Z> {
    const int n = height ? 3 : 2;
    const bool wave = sigma.imag() == 0.0 && sigma.real() < 0.0;
    const Z kappa = wave ? Z{0.0, -std::sqrt(-sigma.real())} : std::sqrt(sigma);
    // exp(-kappa r) falls fastest where the phase of r, half of that of cosh, is against that of kappa.
    const Radial f{.value = [=](Z squared) -> Result<Z> {
                       if (squared.imag() == 0.0) {
                           return helmholtz_free(n, sigma, std::sqrt(squared.real()));
                       }
                       const Z z = kappa * std::sqrt(squared);
                       if (z.real() > 700.0) {
                           return Z{};
                       }
                       return n == 3 ? Result<Z>{std::exp(-z) / (4.0 * kPi * std::sqrt(squared))} : complex_bessel_k(0.0, z).transform([](Z k) { return k / (2.0 * kPi); });
                   },
                   .turn = sigma == 0.0 ? 0.0 : std::clamp(-2.0 * std::arg(kappa), -1.2, 1.2)};
    return require(std::isfinite(sigma.real()) && std::isfinite(sigma.imag())).and_then([&] { return in_wedge(wedge, x, s, height.value_or(0.0), f); });
}
auto wedge_heat_kernel(const Wedge& wedge, double t, const WedgePoint& x, const WedgePoint& s) -> Result<double> {
    // For x = s the kernel is finite too: the height only tells the points apart.
    return require(t > 0.0 && std::isfinite(t)).and_then([&] { return in_wedge(wedge, x, s, 1e-160, {.value = [&](Z squared) { return heat_free(2, 1.0, t, std::sqrt(squared.real())).transform([](double v) { return Z{v}; }); }}); }).transform([](Z v) { return v.real(); });
}

}  // namespace nimblecas::green
