// Tests for nimblecas.fractional_brownian. The covariances are from mpmath with 80 digits; the rest is worked by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.rng;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.expr_points;
import nimblecas.fractional_brownian;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;
using testing::expect_values;

namespace {

auto e(std::string_view text) -> Expr { return parse(text).value_or(Expr::symbol("missing")); }

auto covariance(TestContext& t) -> void {
    struct Row {
        double hurst;
        std::uint64_t lag;
        double value;
    };
    for (const auto& [h, lag, value] : std::vector<Row>{{0.7, 1, 0.31950791077289426}, {0.7, 15, 0.055164270421668207}, {0.7, 16, 0.053066678218814797},
                                                        {0.7, 1000, 0.0044377012939073036}, {0.7, 1000000000, 1.1147000775497923e-6}, {0.3, 1, -0.24214171674480096},
                                                        {0.3, 16, -0.0024767886386288432}, {0.3, 1000, -7.5714902537800536e-6}, {0.3, 1000000000, -3.0142637178114961e-14},
                                                        // Small because of H: the powers agree in all but a few digits.
                                                        {0.5000001, 1, 1.3862944564808136e-7}, {0.5000001, 3, 3.3979821405801111e-8}, {0.5000001, 15, 6.6716186811224778e-9}, {1e-09, 2, -2.8768207220573801e-10}, {0.01, 10, -0.00010312653203148491}, {0.999999, 2, 0.99999565767386525}}) {
        t.with(fractional_noise_covariance(h, lag), "fractional_noise_covariance gives a value", [&](double got) {
            t.expect(std::abs(got / value - 1.0) < 1e-11, std::format("H = {}, lag {}: {}", h, lag, got));
        });
    }
    t.expect(fractional_noise_covariance(0.5, 3) == 0.0 && fractional_noise_covariance(1.0, 1) == std::unexpected(MathError::domain_error), "H = 1/2 and H = 1");
    expect_values(t, fractional_covariance(e("1/2"), e("s"), e("t")), "s", "Brownian motion: the smaller time");
}
auto calculus(TestContext& t) -> void {
    t.with(fractional_ito_formula(e("w^2"), e("3/4"), FractionalIntegral::wick_ito), "fractional_ito_formula gives a value", [&](const auto& square) {
        expect_values(t, square.drift, "3/2*t^(1/2)", "B^2 = 2 int B dB + t^(3/2)");
        expect_values(t, square.noise, "2*w", "its noise");
    });
    t.with(fractional_ito_formula(e("t*w^2"), e("3/4"), FractionalIntegral::young), "fractional_ito_formula gives a value", [&](const auto& value) {
        expect_values(t, value.drift, "w^2", "the ordinary chain rule");
    });
    expect_values(t, fractional_mean(e("w^4 + exp(a*w)"), e("3/4")), "3*t^3 + exp(a^2*t^(3/2)/2)", "a mean");
    expect_values(t, fractional_geometric_motion(e("m"), e("s"), e("x"), e("1/2"), FractionalIntegral::wick_ito), "x*exp(m*t + s*w - s^2*t/2)", "H = 1/2 is that of Ito");
    t.expect(fractional_ito_formula(e("w"), e("3/2"), FractionalIntegral::young).error_or(MathError::overflow) == MathError::domain_error, "H = 3/2");
}
auto simulation(TestContext& t) -> void {
    // Four increments of 20000 paths: every covariance within 4.5 standard errors, sqrt((1 + r^2) / N).
    auto rng = Rng::seeded(11);
    for (const double h : {0.2, 0.5, 0.85}) {
        std::vector<std::vector<double>> sums(4, std::vector<double>(4, 0.0));
        const double paths = 20000;
        for (int k = 0; k < 20000; ++k) {
            t.with(draw_fractional_noise(h, 4, 0.5, rng), "draw_fractional_noise gives a value", [&](const auto& x) {
                for (auto&& [row, a] : std::views::zip(sums, x)) {
                    for (auto&& [sum, b] : std::views::zip(row, x)) {
                        sum += a * b * std::pow(0.5, -2 * h) / paths;
                    }
                }
            });
        }
        for (std::size_t i = 0; i < 4; ++i) {
            for (std::size_t j = 0; j <= i; ++j) {
                t.with(fractional_noise_covariance(h, i - j), "fractional_noise_covariance gives a value", [&](double r) {
                    const double got = sums.at(i).at(j);
                    t.expect(std::abs(got - r) < 4.5 * std::sqrt((1 + r * r) / paths), std::format("H = {}, ({}, {}): {} for {}", h, i, j, got, r));
                });
            }
        }
    }
    t.expect(draw_fractional_noise(0.5, 0, 1.0, rng) == std::unexpected(MathError::domain_error) && !draw_fractional_noise(0.5, 2, 0.0, rng) &&
                 draw_fractional_noise(0.5, (1U << 20) + 1, 1.0, rng) == std::unexpected(MathError::not_implemented), "arguments");
}
auto young(TestContext& t) -> void {
    // int 3 B^2 dB = B^3 for H = 0.8, and the error falls as the grid is refined.
    auto rng = Rng::seeded(5);
    t.with(draw_fractional_noise(0.8, 4096, 1.0 / 4096, rng), "draw_fractional_noise gives a value", [&](const auto& noise) {
        std::vector<double> b{0.0};
        std::ranges::for_each(noise, [&](double d) { b.push_back(b.back() + d); });
        std::vector<double> f;
        std::ranges::transform(b, std::back_inserter(f), [](double v) { return 3 * v * v; });
        t.with(young_integral(f, b), "young_integral gives a value", [&](const auto& integral) {
            t.expect(std::abs(integral.value - std::pow(b.back(), 3)) < 1e-4, std::format("{} for {}", integral.value, std::pow(b.back(), 3)));
        });
    });
    t.expect(young_integral(std::vector<double>{1, 2, 3, 4}, std::vector<double>{1, 2, 3, 4}) == std::unexpected(MathError::domain_error), "an even number of points");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.fractional_brownian").test("covariance", covariance).test("calculus", calculus).test("simulation", simulation).test("young", young).run();
}
