// Tests for nimblecas.jump_calculus. The cumulants of the variance gamma process are those of Madan, Carr
// and Chang (1998); the other known answers are worked by hand from the laws of the increments. The integrals against a
// measure are compared with a quadrature of its density, and the simulated laws with their transforms.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.rng;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.evalnum;
import nimblecas.jump_calculus;
import nimblecas.expr_operators;
import nimblecas.expr_points;
import nimblecas.testing;

using namespace nimblecas;
using testing::expect_values;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto e(std::string_view text) -> Expr { return parse(text).value_or(Expr::symbol("missing")); }

auto processes(TestContext& t) -> void {
    t.with(levy_variance_gamma(e("m"), e("v"), e("r")), "levy_variance_gamma gives a value", [&](const auto& vg) {
        expect_values(t, levy_cumulant(vg, 1), "m", "variance gamma, mean", 0.3);
        expect_values(t, levy_cumulant(vg, 2), "v + r*m^2", "variance", 0.3);
        expect_values(t, levy_cumulant(vg, 3), "2*m^3*r^2 + 3*v*m*r", "third central moment", 0.3);
        expect_values(t, levy_cumulant(vg, 4), "3*v^2*r + 12*v*m^2*r^2 + 6*m^4*r^3", "fourth cumulant", 0.3);
    });
    t.with(levy_gamma(e("a"), e("b")), "levy_gamma gives a value", [&](const auto& value) {
        expect_values(t, levy_cumulant(value, 4), "6*a/b^4", "gamma");
    });
    t.with(levy_inverse_gaussian(e("d"), e("c")), "levy_inverse_gaussian gives a value", [&](const auto& value) {
        expect_values(t, levy_cumulant(value, 2), "d/c^3", "inverse Gaussian");
    });
    t.with(levy_normal_inverse_gaussian(e("2 + a"), e("b"), e("d")), "levy_normal_inverse_gaussian gives a value", [&](const auto& value) {
        expect_values(t, levy_cumulant(value, 2),
                      "d*(2 + a)^2/((2 + a)^2 - b^2)^(3/2)", "normal inverse Gaussian");
    });
    t.with(levy_normal_jumps(e("l"), e("m"), e("v")), "levy_normal_jumps gives a value", [&](const auto& value) {
        expect_values(t, levy_cumulant(value, 2), "l*(m^2 + v)", "Merton");
    });
    t.with(levy_double_exponential_jumps(e("l"), e("p"), e("a"), e("b")), "levy_double_exponential_jumps gives a value", [&](const auto& value) {
        expect_values(t, levy_cumulant(value, 1),
                      "l*(p/a - (1 - p)/b)", "Kou");
    });
    // Finite variation: the mean is the integral of z c z^(-1 - alpha) exp(-d z).
    t.with(levy_tempered_stable(e("c"), e("1/2"), e("d")), "levy_tempered_stable gives a value", [&](const auto& value) {
        expect_values(t, levy_cumulant(value, 1), "c*gamma(1/2)*d^(-1/2)", "tempered stable");
    });
    t.with(levy_tempered_stable(e("c"), e("3/2"), e("d")), "levy_tempered_stable gives a value", [&](const auto& value) {
        expect_values(t, levy_cumulant(value, 1), "0", "compensated");
    });
    t.with(levy_tempered_stable(e("c"), e("3/2"), e("d")), "levy_tempered_stable gives a value", [&](const auto& value) {
        expect_values(t, levy_cumulant(value, 2), "c*gamma(1/2)*d^(-1/2)", "its variance");
    });
    t.expect_that(levy_tempered_stable(e("c"), e("1/2"), e("0")), [&](const auto& value) {
        return levy_cumulant(value, 1) == std::unexpected(MathError::undefined_value);
    }, "a stable subordinator has no mean");
}
auto operations(TestContext& t) -> void {
    // Variance gamma and normal inverse Gaussian as Brownian motions at a random time.
    t.with(levy_gamma(e("1/r"), e("1/r")), "levy_gamma gives a value", [&](const auto& clock) {
        t.with(levy_brownian(e("m"), e("v")).and_then([&](const auto& value) { return levy_subordinate(value, clock); }), "levy_brownian gives a value", [&](const auto& vg) {
            t.expect_that(levy_variance_gamma(e("m"), e("v"), e("r")), [&](const auto& value) {
                return testing::same_values(vg.exponent, value.exponent, 0.3);
            }, "variance gamma");
        });
    });
    t.with(zip_results(levy_brownian(e("b"), e("1")), levy_inverse_gaussian(e("d"), e("((3 + a)^2 - b^2)^(1/2)"))), "levy_brownian and levy_inverse_gaussian give values", [&](const auto& made) {
        const auto& [first, second] = made;
        const auto nig = levy_subordinate(first, second);
        t.expect_that(levy_normal_inverse_gaussian(e("3 + a"), e("b"), e("d")), [&](const auto& value) {
            return nig && testing::same_values(nig->exponent, value.exponent);
        }, "normal inverse Gaussian");
    });
    // A gamma process less an independent copy is a variance gamma process without drift.
    t.with(levy_gamma(e("a"), e("2 + b")), "levy_gamma gives a value", [&](const auto& g) {
        t.with(levy_reflected(g).and_then([&](const auto& value) { return levy_sum(g, value); }), "levy_reflected gives a value", [&](const auto& difference) {
            t.expect_that(levy_variance_gamma(e("0"), e("2*a/(2 + b)^2"), e("1/a")), [&](const auto& value) {
                return testing::same_values(difference.exponent, value.exponent, 0.5);
            }, "difference");
            expect_values(t, difference.negative.value_or(e("0")), "-a*exp((2 + b)*z)/z", "the density on the left");
        });
    });
    // Two sizes that agree are one.
    t.with(zip_results(levy_jumps({{e("1"), e("2")}}), levy_jumps({{e("1"), e("3")}, {e("-1"), e("1")}})).and_then(unpacked([&](const auto& first, const auto& second) { return levy_sum(first, second); })), "zip_results gives a value", [&](const auto& twice) {
        t.expect(twice.atoms.size() == 2 && twice.atoms.front().rate == e("5"), "atoms");
    });
}
auto esscher(TestContext& t) -> void {
    t.with(levy_gamma(e("a"), e("4 + b")).and_then([&](const auto& value) { return esscher_transform(value, e("c")); }), "levy_gamma gives a value", [&](const auto& g) {
        t.expect_that(levy_gamma(e("a"), e("4 + b - c")), [&](const auto& value) { return testing::same_values(g.exponent, value.exponent); }, "gamma stays gamma");
        expect_values(t, *g.positive, "a*exp((c - b - 4)*z)/z", "its density");
    });
    t.with(levy_normal_jumps(e("l"), e("m"), e("v")).and_then([&](const auto& value) { return esscher_transform(value, e("c")); }), "levy_normal_jumps gives a value", [&](const auto& merton) {
        expect_values(t, *merton.intensity, "l*exp(m*c + v*c^2/2)", "the new intensity");
    });
    // Every atom has its own weight.
    const auto tilted = levy_jumps({{e("1/2"), e("2")}, {e("-1/3"), e("l")}}).and_then([](const LevyModel& m) { return esscher_transform(m, e("c")); });
    t.with(tilted, "atoms", [&](const LevyModel& m) {
        expect_values(t, m.atoms.at(0).rate, "2*exp(c/2)", "the first atom");
        expect_values(t, m.atoms.at(1).rate, "l*exp(-c/3)", "the second atom");
        expect_values(t, m.atoms.at(1).size, "-1/3", "its size");
    });
    // Brownian motion: theta = (r - mean - variance / 2) / variance.
    t.with(levy_brownian(e("0.1"), e("0.04")), "levy_brownian gives a value", [&](const auto& value) {
        const auto theta = esscher_martingale_parameter(value, 0.03).value_or(0.0);
        t.expect(std::abs(theta - (0.03 - 0.1 - 0.02) / 0.04) < 1e-12, std::format("theta is {}", theta));
    });
    // For a gamma process, a ln((b - theta) / (b - theta - 1)) = r.
    t.with(levy_gamma(e("2"), e("5")), "levy_gamma gives a value", [&](const auto& value) {
        const auto root = esscher_martingale_parameter(value, 1.0).value_or(0.0);
        t.expect(std::abs(root - (5.0 - 1.0 / (1.0 - std::exp(-0.5)))) < 1e-12, std::format("theta is {}", root));
    });
    t.expect_that(levy_gamma(e("2"), e("5")), [&](const auto& value) {
        return esscher_martingale_parameter(value, -1.0) == std::unexpected(MathError::undefined_value);
    }, "an increasing process has no martingale below r = 0");
    t.expect_that(levy_gamma(e("2"), e("5")), [&](const auto& value) { return !esscher_transform(value, e("6")); }, "outside the strip");
}

// The integral of g(z) nu(dz) with z = +-exp(y), by the trapezoidal rule.
auto quadrature(const LevyModel& a, std::string_view text) -> double {
    const Expr g = e(text);
    // Where the terms cancel, the start of the series.
    const Expr small = text == "exp(z) - 1 - z" ? e("z^2/2 + z^3/6 + z^4/24 + z^5/120") : g;
    double sum = 0.0;
    constexpr double kStep = 0.01;
    for (int i = -4000; i <= 700; ++i) {
        const double size = std::exp(kStep * i);
        for (const double sign : {1.0, -1.0}) {
            const auto& density = sign > 0 ? a.positive : a.negative;
            if (density) {
                // A product below the range of double is 0.
                const auto value = eval_double(*density, "z", sign * size);
                const auto weight = eval_double(size < 0.01 ? small : g, "z", sign * size);
                sum += value && weight ? *value * *weight * size * kStep : 0.0;
            }
        }
    }
    return sum;
}
auto integrals(TestContext& t) -> void {
    t.with(zip_results(levy_gamma(e("2"), e("3")), levy_inverse_gaussian(e("1"), e("2")), levy_variance_gamma(e("0.2"), e("0.5"), e("0.3")), levy_normal_jumps(e("2"), e("-0.1"), e("0.3")), levy_double_exponential_jumps(e("2"), e("0.3"), e("4"), e("3")), levy_tempered_stable(e("0.7"), e("1/2"), e("2")), levy_tempered_stable(e("0.7"), e("3/2"), e("2"))), "levy_gamma, levy_inverse_gaussian, levy_variance_gamma, levy_normal_jumps, levy_double_exponential_jumps and levy_tempered_stable give values", [&](const auto& made) {
        const auto& [first, second, third, fourth, fifth, sixth, seventh] = made;
        const std::vector<std::pair<std::string, LevyModel>> models{
            {"gamma", first},
            {"inverse Gaussian", second},
            {"variance gamma", third},
            {"Merton", fourth},
            {"Kou", fifth},
            {"tempered 1/2", sixth},
            {"tempered 3/2", seventh}};
        for (const auto& [name, model] : models) {
            for (const std::string_view g : {"z^2", "z^3*exp(-z)", "exp(z) - 1 - z", "z*(exp(z/2) - 1)", "(exp(z) - 1)^2"}) {
                const bool finite = !(g == "(exp(z) - 1)^2" && (name == "tempered 1/2" || name == "tempered 3/2" || name == "inverse Gaussian"));
                if (!finite) {  // exp(2 z) is at the end of the strip
                    t.expect(jump_compensator(model, e(g)) == std::unexpected(MathError::undefined_value), "the end of the strip");
                    continue;
                }
                const auto exact = jump_compensator(model, e(g)).and_then([](const Expr& v) { return eval_double(v, "z", 0.0); });
                const double numeric = quadrature(model, g);
                t.expect(exact && std::abs(*exact - numeric) < 1e-6 * (1.0 + std::abs(numeric)),
                         std::format("{}, {}: {} and {}", name, g, exact.value_or(std::nan("")), numeric));
            }
        }
    });
    // A continuous part and its drift do not count: only the jumps of size a do.
    t.with(zip_results(levy_brownian(e("m"), e("v")), levy_jumps({{e("a"), e("l")}})).and_then(unpacked([&](const auto& first, const auto& second) { return levy_sum(first, second); })), "zip_results gives a value", [&](const auto& mixed) {
        expect_values(t, jump_compensator(mixed, e("exp(3*z) + z*exp(2*z) + z^2")), "l*(exp(3*a) + a*exp(2*a) + a^2)", "jumps only");
    });
    t.with(levy_gamma(e("a"), e("b")), "levy_gamma gives a value", [&](const auto& infinite) {
        t.expect(jump_compensator(infinite, e("1")) == std::unexpected(MathError::undefined_value), "the number of jumps is infinite");
        expect_values(t, jump_compensator(infinite, e("z")), "a/b", "the sum of the jumps");
    });
    t.expect_that(levy_tempered_stable(e("c"), e("3/2"), e("d")), [&](const auto& value) {
        return jump_compensator(value, e("z")) == std::unexpected(MathError::undefined_value);
    }, "the sum of the jumps diverges");
}
auto exponentials(TestContext& t) -> void {
    const std::vector<Expr> jumps{e("1/2"), e("-1/3")};
    expect_values(t, stochastic_exponential(e("m*t + s*W"), e("s^2*t"), jumps), "exp(m*t + s*W - s^2*t/2)", "3/2 times 2/3 is 1");
    // X = m t + s W + jumps of size a at the rate l; ln E(X) = (m - s^2 / 2) t + s W + ln(1 + a) N.
    t.with(zip_results(levy_brownian(e("m"), e("v")), levy_jumps({{e("a"), e("l")}})).and_then(unpacked([&](const auto& first, const auto& second) { return levy_sum(first, second); })), "zip_results gives a value", [&](const auto& x) {
        t.with(log_of_stochastic_exponential(x), "log_of_stochastic_exponential gives a value", [&](const auto& l) {
            expect_values(t, l.exponent, "(m - v/2)*s + v*s^2/2 + l*((1 + a)^s - 1)", "the logarithm");
            expect_values(t, substitute(l.exponent, e("s"), e("1")), "m + l*a", "E E(X) = exp(t E X_1)");
            t.with(stochastic_logarithm(l), "stochastic_logarithm gives a value", [&](const auto& back) {
                t.expect(testing::same_values(back.exponent, x.exponent), "and back");
            });
        });
        expect_values(t, stochastic_exponential_growth(x, 2), "2*m + v + l*(2*a + a^2)", "the second moment");
    });
    t.expect_that(levy_jumps({{e("-1"), e("1")}}), [&](const auto& value) { return !log_of_stochastic_exponential(value); }, "a jump to 0");
}
auto equations(TestContext& t) -> void {
    // The jump diffusion of Merton: dS = m S dt + s S dW + S (exp(z) - 1) dN~.
    t.with(levy_normal_jumps(e("l"), e("q"), e("v")), "levy_normal_jumps gives a value", [&](const auto& value) {
        const LevySde merton{.variable = "x", .drift = e("m*x"), .noise = e("h*x"), .jump = e("x*(exp(z) - 1)"),
                             .driver = value};
        t.with(ito_levy_formula(merton, e("ln(x)")), "ito_levy_formula gives a value", [&](const auto& log) {
            expect_values(t, log.drift, "m - h^2/2 + l*(q - exp(q + v/2) + 1)", "the logarithm, drift");
            expect_values(t, log.jump, "z", "the logarithm, jumps");
        });
        expect_values(t, levy_generator(merton, e("x^2")), "(2*m + h^2 + l*(exp(2*q + 2*v) - 2*exp(q + v/2) + 1))*x^2", "the square");
        t.with(integro_differential_operator(merton, e("sin(x)")), "integro_differential_operator gives a value", [&](const auto& parts) {
            expect_values(t, parts.integrand, "sin(x*exp(z)) - sin(x) - x*(exp(z) - 1)*cos(x)", "an integrand that is not integrated");
        });
        t.expect(levy_generator(merton, e("sin(x)")) == std::unexpected(MathError::domain_error), "for which there is no closed form");
        // u = x exp(-(r - m)(T - t)) solves the equation of Feynman and Kac with the rate r.
        expect_values(t, levy_feynman_kac_residual(merton, e("x*exp((m - r)*(T - t))"), e("r"), e("0")), "0", "a price");
        // Ornstein-Uhlenbeck with gamma jumps: the variance has the stationary value a / (2 k b^2), where L x^2 = 0 in the mean.
        t.with(levy_gamma(e("a"), e("b")), "levy_gamma gives a value", [&](const auto& value) {
            const LevySde ou{.variable = "x", .drift = e("-k*x"), .noise = e("0"), .jump = e("z"), .driver = value};
            expect_values(t, levy_generator(ou, e("x^2")), "-2*k*x^2 + a/b^2", "Ornstein-Uhlenbeck");
        });
        // Under the tilt c, the drift of the Merton equation gets S times the integral of (exp(z) - 1)(exp(c z) - 1).
        t.with(levy_girsanov(merton, e("-g"), e("c")), "levy_girsanov gives a value", [&](const auto& q) {
            expect_values(t, q.drift, "x*(m - h*g + l*(exp((1 + c)*q + (1 + c)^2*v/2) - exp(q + v/2) - exp(c*q + c^2*v/2) + 1))", "Girsanov");
            t.expect(!levy_girsanov(merton, e("0"), e("x")) && !ito_levy_formula({.variable = "z", .drift = e("0"), .noise = e("0"), .jump = e("0"), .driver = q.driver}, e("1")),
                     "names");
        });
    });
}

// Monte Carlo: the mean of f over the draws, within 4.5 standard errors of the known value.
template <class F>
auto expect_mean(TestContext& t, F draw, double want, std::string_view what) -> void {
    constexpr int kDraws = 200000;
    double sum = 0.0;
    double squares = 0.0;
    for (int i = 0; i < kDraws; ++i) {
        const double v = draw();
        sum += v;
        squares += v * v;
    }
    const double mean = sum / kDraws;
    const double error = std::sqrt((squares / kDraws - mean * mean) / kDraws);
    t.expect(std::abs(mean - want) < 4.5 * error, std::format("{}: {} with the standard error {}, expected {}", what, mean, error, want));
}
auto simulation(TestContext& t) -> void {
    auto rng = Rng::seeded(20261223);
    for (const auto& [alpha, beta] : std::vector<std::pair<double, double>>{{0.5, 1.0}, {0.8, -0.4}, {1.0, 0.0}, {1.0, 0.7}, {1.5, 0.5}, {2.0, 0.0}}) {
        constexpr double u = 0.8;
        const double shift = alpha == 1.0 ? -beta * 2.0 / std::numbers::pi * std::log(u) * u
                                          : beta * std::tan(0.5 * std::numbers::pi * alpha) * std::pow(u, alpha);
        const double size = std::exp(-std::pow(u, alpha));
        expect_mean(t, [&] { return std::cos(u * draw_stable(alpha, beta, rng).value_or(1e9)); }, size * std::cos(shift), std::format("stable {} {}, cos", alpha, beta));
        expect_mean(t, [&] { return std::sin(u * draw_stable(alpha, beta, rng).value_or(1e9)); }, size * std::sin(shift), std::format("stable {} {}, sin", alpha, beta));
    }
    t.with(levy_tempered_stable(e("0.7"), e("0.6"), e("2")), "levy_tempered_stable gives a value", [&](const auto& model) {
        const double time = 2.5;
        const auto law = TemperedStable{.c = 0.7, .alpha = 0.6, .decay = 2.0};
        const auto kappa = [&](double at) { return eval_double(model.exponent, "s", at).value_or(0.0); };
        expect_mean(t, [&] { return std::exp(-1.5 * draw_tempered_stable(law, time, rng).value_or(-1e9)); }, std::exp(time * kappa(-1.5)), "tempered, transform");
        expect_mean(t, [&] { return draw_tempered_stable(law, time, rng).value_or(-1e9); },
                    time * levy_cumulant(model, 1).and_then([](const Expr& m) { return eval_double(m, "s", 0.0); }).value_or(0.0), "tempered, mean");
    });
    t.expect(!draw_stable(0.0, 0.0, rng) && !draw_stable(1.5, 1.1, rng) && !draw_tempered_stable({1.0, 1.0, 1.0}, 1.0, rng), "ranges");
    t.expect(draw_tempered_stable({1.0, 0.5, 1e12}, 1.0, rng) == std::unexpected(MathError::not_implemented), "too many steps");
}
auto refusals(TestContext& t) -> void {
    t.expect(!levy_brownian(e("0"), e("-1")) && !levy_jumps({{e("0"), e("1")}}) && !levy_jumps({{e("1"), e("0")}}), "signs");
    t.expect(!levy_gamma(e("1"), e("-2")) && !levy_normal_inverse_gaussian(e("1"), e("-2"), e("1")), "ranges");
    t.expect(!levy_tempered_stable(e("1"), e("1"), e("1")) && !levy_tempered_stable(e("1"), e("3/2"), e("0")), "index");
    t.expect_that(levy_gamma(e("a"), e("1")), [&](const auto& value) { return !levy_gamma(e("s"), e("1")) && !levy_cumulant(value, 13); }, "a reserved name, an order");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.jump_calculus")
        .test("processes", processes)
        .test("operations", operations)
        .test("esscher", esscher)
        .test("integrals", integrals)
        .test("exponentials", exponentials)
        .test("equations", equations)
        .test("simulation", simulation)
        .test("refusals", refusals)
        .run();
}
