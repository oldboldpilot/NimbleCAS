// @author Olumuyiwa Oluwasanmi

module nimblecas.fractals;

import std;
import nimblecas.core;
import nimblecas.planar_systems;

// The orbits are the same on every platform: no fused multiply-add.
#pragma STDC FP_CONTRACT OFF

namespace nimblecas {
namespace {

constexpr double kUnit = std::numeric_limits<double>::epsilon() / 2.0;

// Iterate z^2 + c, carrying a bound of the distance between the computed and the true orbit.
auto run(double cx, double cy, double x, double y, double inside_radius, std::size_t max_iterations)
    -> Membership {
    const double size_c = std::hypot(cx, cy) * (1.0 + 4.0 * kUnit);
    const double escape = std::max(2.0, size_c) * (1.0 + 4.0 * kUnit);
    double error = 0.0;
    for (std::size_t k = 0;; ++k) {
        const double m = std::hypot(x, y);
        if (m * (1.0 - 4.0 * kUnit) - error > escape) {
            return {DynamicsVerdict::refuted, k};
        }
        if ((m * (1.0 + 4.0 * kUnit) + error) < inside_radius) {
            return {DynamicsVerdict::proved, k};
        }
        if (k == max_iterations || !std::isfinite(m) || !(error < 1.0)) {
            return {DynamicsVerdict::undecided, k};
        }
        const double next_x = x * x - y * y + cx;
        const double next_y = 2.0 * x * y + cy;
        error = (2.0 * m * (1.0 + 4.0 * kUnit) * error + error * error +
                 8.0 * kUnit * (m * m + size_c) + 1e-300) *
                (1.0 + 8.0 * kUnit);
        x = next_x;
        y = next_y;
    }
}

}  // namespace

auto similarity_dimension(std::span<const double> ratios) -> Result<SimilarityDimension> {
    using Out = SimilarityDimension;
    if (ratios.empty() || !std::ranges::all_of(ratios, [](double r) { return r > 0.0 && r < 1.0; })) {
        return make_error<Out>(MathError::domain_error);
    }
    if (ratios.size() > 4096) {
        return make_error<Out>(MathError::not_implemented);
    }
    if (ratios.size() == 1) {
        return Out{0.0, 0.0};
    }
    const auto n = static_cast<double>(ratios.size());
    const auto excess = [&](double s) {
        double sum = 0.0;
        for (const double r : ratios) {
            sum += std::pow(r, s);
        }
        return std::pair{sum - 1.0, 2.0 * kUnit * (n + 8.0) * (sum + 1.0)};
    };
    // r^s <= largest^s, so the sum is below 1 once n largest^s is.
    const double top = 2.0 * std::log(n) / -std::log(std::ranges::max(ratios));
    if (!std::isfinite(top)) {
        return make_error<Out>(MathError::overflow);
    }
    const auto edge = [&](bool lower) {
        double low = 0.0;
        double high = top;
        for (int i = 0; i < 200; ++i) {
            const double mid = 0.5 * (low + high);
            const auto [value, slack] = excess(mid);
            // The lower end moves only past points where the sum is surely above 1, the upper
            // end only to points where it is surely below.
            const bool right = lower ? value > slack : !(value < -slack);
            (right ? low : high) = mid;
        }
        return lower ? low : high;
    };
    return Out{edge(true), edge(false)};
}

auto ifs_attractor(std::span<const AffineMap2d> maps, std::size_t count, std::uint64_t seed)
    -> Result<std::vector<std::array<double, 2>>> {
    using Out = std::vector<std::array<double, 2>>;
    if (maps.empty() || !std::ranges::all_of(maps, [](const AffineMap2d& m) {
            return std::isfinite(m.a) && std::isfinite(m.b) && std::isfinite(m.c) && std::isfinite(m.d) &&
                   std::isfinite(m.e) && std::isfinite(m.f);
        })) {
        return make_error<Out>(MathError::domain_error);
    }
    if (count > 1'000'000 || maps.size() > 4096) {
        return make_error<Out>(MathError::not_implemented);
    }
    std::mt19937_64 random{seed};
    double x = 0.0;
    double y = 0.0;
    Out out;
    out.reserve(count);
    for (std::size_t k = 0; k < count + 100; ++k) {
        const auto pick = static_cast<std::size_t>(random() % maps.size());
        const AffineMap2d& m = maps[pick];
        const double next_x = m.a * x + m.b * y + m.e;
        y = m.c * x + m.d * y + m.f;
        x = next_x;
        if (!std::isfinite(x) || !std::isfinite(y)) {
            return make_error<Out>(MathError::overflow);
        }
        if (k >= 100) {
            out.push_back({x, y});
        }
    }
    return out;
}

auto mandelbrot_membership(double re, double im, std::size_t max_iterations) -> Result<Membership> {
    if (!std::isfinite(re) || !std::isfinite(im)) {
        return make_error<Membership>(MathError::domain_error);
    }
    if (max_iterations > 10'000'000) {
        return make_error<Membership>(MathError::not_implemented);
    }
    if (std::abs(re) < 2.0 && std::abs(im) < 2.0) {
        const double shifted = re - 0.25;
        const double q = shifted * shifted + im * im;
        const double cardioid = q * (q + shifted) - 0.25 * im * im;
        const double disc = (re + 1.0) * (re + 1.0) + im * im - 0.0625;
        // The margin is far above the rounding of both expressions.
        if (cardioid < -1e-12 || disc < -1e-12) {
            return Membership{DynamicsVerdict::proved, 0};
        }
    }
    return run(re, im, 0.0, 0.0, -1.0, max_iterations);
}

auto julia_membership(double c_re, double c_im, double z_re, double z_im, std::size_t max_iterations)
    -> Result<Membership> {
    if (!std::isfinite(c_re) || !std::isfinite(c_im) || !std::isfinite(z_re) || !std::isfinite(z_im)) {
        return make_error<Membership>(MathError::domain_error);
    }
    if (max_iterations > 10'000'000) {
        return make_error<Membership>(MathError::not_implemented);
    }
    const double size_c = std::hypot(c_re, c_im) * (1.0 + 4.0 * kUnit);
    const double inside = 4.0 * size_c <= 1.0
                              ? 0.5 * (1.0 + std::sqrt(1.0 - 4.0 * size_c) * (1.0 - 4.0 * kUnit)) - 1e-12
                              : -1.0;
    return run(c_re, c_im, z_re, z_im, inside, max_iterations);
}

}  // namespace nimblecas
