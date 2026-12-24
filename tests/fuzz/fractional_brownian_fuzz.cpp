// Fuzz tests for nimblecas.fractional_brownian (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.diff;
import nimblecas.expr_operators;
import nimblecas.expr_points;
import nimblecas.fractional_brownian;
import nimblecas.fuzz;
import nimblecas.rng;
import nimblecas.symbolic;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto s(std::string_view name) -> Expr { return Expr::symbol(std::string{name}); }
auto n(std::int64_t v) -> Expr { return Expr::integer(v); }

// The covariances of the increments add up to that of the path: Var B_m = m^(2 H) = sum over i, j < m of r(i - j).
auto covariance(double h, std::int64_t steps) -> fuzz::Verdict {
    double sum = 0.0;
    for (std::int64_t lag = 0; lag < steps; ++lag) {
        const auto r = fractional_noise_covariance(h, static_cast<std::uint64_t>(lag));
        if (!(h > 0.0 && h < 1.0)) {
            return holds(r == std::unexpected(MathError::domain_error), "H out of range");
        }
        if (!r || std::abs(*r) > 1.0 || (lag > 0 && *r * (h - 0.5) < 0.0)) {
            return "the size or the sign";
        }
        sum += static_cast<double>(steps - lag) * *r * (lag == 0 ? 1.0 : 2.0);
    }
    const double want = std::pow(static_cast<double>(steps), 2.0 * h);
    return holds(std::abs(sum - want) <= 1e-9 * static_cast<double>(steps), "the variance of the path");
}
// Near H = 1/2 it is (H - 1/2) times its derivative there, which is written without a loss of digits.
auto near_brownian(double tenth, std::int64_t lag) -> fuzz::Verdict {
    const double shift = 1e-3 * std::pow(tenth, 5.0);
    const double h = 0.5 + shift;
    const double k = static_cast<double>(lag);
    const double slope = lag == 1 ? 2.0 * std::numbers::ln2 : (k + 1.0) * std::log1p(1.0 / k) + (k - 1.0) * std::log1p(-1.0 / k);
    const double want = (h - 0.5) * slope;
    return fractional_noise_covariance(h, static_cast<std::uint64_t>(lag))
        .transform([&](double got) { return holds(std::abs(got - want) <= (1e-11 + 40.0 * std::abs(h - 0.5)) * std::abs(want), std::format("{} for {}", got, want)); })
        .value_or(fuzz::Verdict{"refused"});
}
auto symbolic_covariance(std::int64_t p, std::int64_t a, std::int64_t b) -> fuzz::Verdict {
    const Expr h = n(p) / n(8);
    const auto c = fractional_covariance(h, n(a), n(a + b));
    if (p <= 0 || p >= 8) {
        return holds(!c, "H out of range");
    }
    // Self-similar: a factor 4 of the times is a factor 4^(2 H).
    const auto scaled = fractional_covariance(h, n(4 * a), n(4 * (a + b)));
    return c.transform([&](const auto& value) -> fuzz::Verdict { return holds(testing::same_values(scaled, Expr::power(n(4), n(2) * h) * value), "self-similarity"); }).value_or(fuzz::Verdict{"c gives an error"});
}
// d/dt E f(t, B) = E of the drift, and the drift of the Wick-Ito integral of a product.
auto wick_ito(std::int64_t p, const std::vector<std::int64_t>& c, std::int64_t k) -> fuzz::Verdict {
    const Expr h = n(p) / n(8);
    Expr f = n(0);
    for (const auto& [i, v] : std::views::enumerate(c)) {
        f = f + n(v) * Expr::power(s("w"), n(i)) * (i % 2 == 0 ? s("t") : n(1));
    }
    f = f * exp_of(n(k) * s("w") / n(4));
    const auto d = fractional_ito_formula(f, h, FractionalIntegral::wick_ito);
    const auto young = fractional_ito_formula(f, h, FractionalIntegral::young);
    const auto mean = fractional_mean(f, h);
    if (!d || !young || !mean) { return "fractional_ito_formula or fractional_mean gives an error"; }
    const auto rate = fractional_mean(d->drift, h);
    return zip_results(differentiate(*mean, "t"), differentiate(f, "t")).transform(unpacked([&](const auto& first, const auto& second) -> fuzz::Verdict { return holds(testing::same_values(rate, first, 1.0, 1e-7) && testing::same_values(young->noise, d->noise) &&
                     testing::same_values(young->drift, second) && !fractional_ito_formula(f, h, FractionalIntegral::young, "w", "w"),
                 "the derivative of the mean"); })).value_or(fuzz::Verdict{"differentiate gives an error"});
}
// The geometric motion solves its equation: drift m X and noise s X.
auto geometric(std::int64_t p, bool young) -> fuzz::Verdict {
    const Expr h = n(p) / n(8);
    const auto kind = young ? FractionalIntegral::young : FractionalIntegral::wick_ito;
    const auto x = fractional_geometric_motion(s("m"), s("c"), s("x"), h, kind);
    if (!x) { return "fractional_geometric_motion gives an error"; }
    const auto d = fractional_ito_formula(*x, h, kind);
    if (!d) { return "fractional_ito_formula gives an error"; }
    return holds(testing::same_values(d->drift, s("m") * *x) && testing::same_values(d->noise, s("c") * *x), "the equation");
}
auto noise(double h, std::int64_t count, double step) -> fuzz::Verdict {
    auto rng = Rng::seeded(static_cast<std::uint64_t>(count));
    const auto x = draw_fractional_noise(h, static_cast<std::size_t>(count), step, rng);
    const bool good = h > 0.0 && h < 1.0 && count > 0 && step > 0.0;
    return holds(x.has_value() == good && (!good || (x->size() == static_cast<std::size_t>(count) && std::ranges::all_of(*x, [](double v) { return std::isfinite(v); }))),
                 "which arguments are accepted");
}
// int y dx + int x dy = the change of x y, also for these sums; and int x dx.
auto young_parts(const std::vector<double>& points) -> fuzz::Verdict {
    const auto& x = points;
    std::vector<double> y;
    std::ranges::transform(points | std::views::reverse, std::back_inserter(y), [](double v) { return v * v - v; });
    const auto xy = young_integral(x, y);
    const auto yx = young_integral(y, x);
    if (points.size() < 3 || points.size() % 2 == 0) {
        return holds(!xy && !yx, "the number of points");
    }
    const double change = x.back() * y.back() - x.front() * y.front();
    const auto xx = young_integral(x, x);
    if (!xx) { return "young_integral gives an error"; }
    return holds(std::abs(xy->value + yx->value - change) < 1e-9 && std::abs(2 * xx->value - x.back() * x.back() + x.front() * x.front()) < 1e-9 && xx->difference < 1e-9,
                 "integration by parts");
}

}  // namespace

auto main() -> int {
    const auto h = fuzz::reals(-0.1, 1.1);
    const auto eighths = fuzz::integers(1, 7);
    return fuzz::Suite("fuzz: nimblecas.fractional_brownian", 60)
        .function("fractional_covariance", symbolic_covariance, fuzz::integers(0, 8), fuzz::integers(1, 5), fuzz::integers(1, 5))
        .function("fractional_noise_covariance", covariance, h, fuzz::integers(1, 60))
        .law("fractional_noise_covariance near H = 1/2", near_brownian, fuzz::reals(-1, 1), fuzz::integers(1, 40))
        .function("draw_fractional_noise", noise, h, fuzz::integers(0, 70), fuzz::reals(-0.2, 2.0))
        .function("young_integral", young_parts, fuzz::vectors_of(fuzz::reals(-5, 5), 0, 12))
        .function("fractional_ito_formula", wick_ito, eighths, fuzz::vectors_of(fuzz::integers(-3, 3), 1, 5), fuzz::integers(-3, 3))
        .function("fractional_mean", wick_ito, eighths, fuzz::vectors_of(fuzz::integers(-3, 3), 1, 5), fuzz::integers(-3, 3))
        .function("fractional_geometric_motion", geometric, eighths, fuzz::Arbitrary<bool>::make())
        .run();
}
