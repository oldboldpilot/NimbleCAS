// Tests for nimblecas.stochastic_calculus. The expected results are the textbook ones (Oksendal,
// "Stochastic Differential Equations"; Kloeden and Platen, "Numerical Solution of Stochastic
// Differential Equations"), written out by hand and compared at several points.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.diff;
import nimblecas.evalnum;
import nimblecas.stochastic_calculus;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto e(std::string_view text) -> Expr { return parse(text).value_or(Expr::symbol("missing")); }
auto half() -> Rational { return Rational::make(1, 2).value_or(Rational::from_int(-987654321)); }

// Equal at four points, all names positive.
auto same(TestContext& t, const Result<Expr>& got, std::string_view want, std::string_view what) -> void {
    if (!got) {
        t.expect(false, std::format("{}: {}", what, to_string_view(got.error())));
        return;
    }
    const Expr expected = e(want);
    for (const double shift : {0.31, 0.67, 1.03, 1.57}) {
        std::unordered_map<std::string, double> at;
        double x = shift;
        for (const std::string_view name : {"t", "x", "y", "v", "a", "b", "c", "d", "k", "m", "s", "r", "q", "l", "W"}) {
            at.emplace(name, x);
            x = 0.77 * x + 0.19;
        }
        const auto g = eval_double(*got, at);
        const auto w = eval_double(expected, at);
        t.expect(g && w && std::abs(*g - *w) <= 1e-9 * (1 + std::abs(*w)),
                 std::format("{}: {} is {}, not {}", what, got->to_string(), g.value_or(std::nan("")), w.value_or(std::nan(""))));
    }
}

auto geometric(Rational alpha = {}) -> Sde {
    return {.variables = {"x"}, .drift = {e("m*x")}, .noise = {{e("s*x")}}, .alpha = alpha};
}

auto ito(TestContext& t) -> void {
    t.with(ito_formula(geometric(), e("ln(x)")), "ito_formula gives a value", [&](const auto& log) {
        same(t, log.drift, "m - s^2/2", "d ln X, drift");
        same(t, log.noise.front(), "s", "d ln X, noise");
    });
    t.with(ito_formula(geometric(half()), e("ln(x)")), "ito_formula gives a value", [&](const auto& chain) {
        same(t, chain.drift, "m", "Stratonovich: the ordinary chain rule");
    });
    t.with(ito_formula(geometric(Rational::from_int(1)), e("ln(x)")), "ito_formula gives a value", [&](const auto& value) {
        same(t, value.drift, "m + s^2/2", "backward");
    });
    const Sde w{.variables = {"x"}, .drift = {e("0")}, .noise = {{e("1")}}};
    t.with(ito_formula(w, e("t*x^2")), "ito_formula gives a value", [&](const auto& value) {
        same(t, value.drift, "x^2 + t", "a function of time");
    });
}
auto conversion(TestContext& t) -> void {
    t.with(convert_integral(geometric(), half()), "convert_integral gives a value", [&](const auto& value) {
        same(t, value.drift.front(), "(m - s^2/2)*x", "Ito to Stratonovich");
    });
    t.with(convert_integral(geometric(half()), Rational{}), "convert_integral gives a value", [&](const auto& value) {
        same(t, value.drift.front(), "(m + s^2/2)*x", "and back");
    });
    // Two dimensions, correlated: the noise of x depends on y, which W2 drives.
    const Sde heston{.variables = {"x", "v"},
                     .drift = {e("m*x"), e("k*(q - v)")},
                     .noise = {{e("x*sqrt(v)"), e("0")}, {e("0"), e("s*sqrt(v)")}},
                     .correlation = {{e("1"), e("r")}, {e("r"), e("1")}}};
    t.with(convert_integral(heston, half()), "convert_integral gives a value", [&](const auto& strat) {
        same(t, strat.drift.front(), "m*x - x*v/2 - r*s*x/4", "Heston, price");
        same(t, strat.drift.back(), "k*(q - v) - s^2/4", "Heston, variance");
    });
    same(t, covariation(heston, e("x"), e("v")), "r*s*x*v", "covariation of price and variance");
    same(t, generator(heston, e("x*v")), "m*x*v + k*(q - v)*x + r*s*x*v", "generator of Heston");
}
auto equations(TestContext& t) -> void {
    const Sde ou{.variables = {"x"}, .drift = {e("-k*x")}, .noise = {{e("s")}}};
    const auto density = e("exp(-k*x^2/s^2)");
    same(t, fokker_planck(ou, density), "0", "Ornstein-Uhlenbeck is stationary");
    same(t, stationary_density(ou), "exp(-k*x^2/s^2)/s^2", "and found");
    same(t, fokker_planck(geometric(), e("x")), "3*s^2*x - 2*m*x", "adjoint of the geometric motion");
    // E[X_T^2] discounted, for the geometric motion.
    same(t, feynman_kac_residual(geometric(), e("x^2*exp((2*m + s^2 - r)*(1 - t))"), e("r"), e("0")), "0", "Feynman-Kac");
    t.with(lamperti_transform(geometric()), "lamperti_transform gives a value", [&](const auto& transform) {
        same(t, differentiate(transform.transform, "x"), "1/(s*x)", "Lamperti, up to a constant");
        same(t, transform.drift, "m/s - s/2", "drift with unit noise");
    });
}
auto jumps(TestContext& t) -> void {
    Sde sde = geometric();
    sde.jumps = {{.size = {e("c*x")}, .intensity = e("l")}};
    same(t, generator(sde, e("x^2")), "(2*m + s^2 + l*((1 + c)^2 - 1))*x^2", "Merton");
    t.with(ito_formula(sde, e("ln(x)")), "ito_formula gives a value", [&](const auto& value) {
        same(t, value.jumps.front(), "ln(x + c*x) - ln(x)", "jump of the logarithm");
    });
    t.expect(fokker_planck(sde, e("x")) == std::unexpected(MathError::not_implemented), "no adjoint with jumps");
    // x and y exchange places: the variables must move together.
    const Sde swap{.variables = {"x", "y"}, .drift = {e("0"), e("0")}, .noise = {{e("0")}, {e("0")}},
                   .jumps = {{.size = {e("y - x"), e("x - y")}, .intensity = e("1")}}};
    same(t, generator(swap, e("x^2*y")), "y^2*x - x^2*y", "simultaneous jumps");
}
auto measures(TestContext& t) -> void {
    t.with(girsanov(geometric(), {e("(m - r)/s")}), "girsanov gives a value", [&](const auto& q) {
        same(t, q.sde.drift.front(), "r*x", "the drift is the interest rate under Q");
        same(t, q.log_density.drift, "-((m - r)/s)^2/2", "density, drift");
        same(t, q.log_density.noise.front(), "-(m - r)/s", "density, noise");
        same(t, q.novikov, "((m - r)/s)^2/2", "Novikov");
    });
    const Sde w{.variables = {"x"}, .drift = {e("0")}, .noise = {{e("1")}}};
    t.expect(martingale_test(w, e("x^3 - 3*t*x")) == Martingale::local, "W^3 - 3 t W");
    t.expect(martingale_test(w, e("x^2")) == Martingale::no, "W^2");
    t.expect(martingale_test(w, e("exp(x - t/2)")) == Martingale::local, "the exponential martingale");
}
auto closed_forms(TestContext& t) -> void {
    const auto moments = [](std::string_view a, std::string_view c, std::string_view b, std::string_view d) {
        return linear_sde_moments(e(a), e(c), e(b), e(d), e("x"));
    };
    t.with(moments("-k", "0", "0", "s"), "moments gives a value", [&](const auto& value) {
        same(t, value.mean, "x*exp(-k*t)", "Ornstein-Uhlenbeck, mean");
    });
    t.with(moments("-k", "0", "0", "s"), "moments gives a value", [&](const auto& value) {
        same(t, value.variance, "s^2*(1 - exp(-2*k*t))/(2*k)", "Ornstein-Uhlenbeck, variance");
    });
    t.with(moments("m", "0", "s", "0"), "moments gives a value", [&](const auto& value) {
        same(t, value.variance, "x^2*exp(2*m*t)*(exp(s^2*t) - 1)", "geometric, variance");
    });
    t.with(moments("0", "c", "0", "d"), "moments gives a value", [&](const auto& value) {
        same(t, value.variance, "d^2*t", "Brownian motion with drift");
    });
    t.with(moments("0", "0", "s", "0"), "moments gives a value", [&](const auto& value) {
        same(t, value.variance, "x^2*(exp(s^2*t) - 1)", "no drift");
    });
    // v' = v + (1 + t)^2 with v(0) = 0, x0 = 1, a = 0, c = b = 1, d = 0.
    t.with(linear_sde_moments(e("0"), e("1"), e("1"), e("0"), e("1")), "linear_sde_moments gives a value", [&](const auto& value) {
        same(t, value.variance, "5*exp(t) - t^2 - 4*t - 5", "a = 0");
    });
    // k = 2a + b^2 = 0: v' = exp(-t), and a = -b^2: v' = -v + exp(-2 t).
    t.with(linear_sde_moments(e("-1/2"), e("0"), e("1"), e("0"), e("1")), "linear_sde_moments gives a value", [&](const auto& value) {
        same(t, value.variance, "1 - exp(-t)", "2a = -b^2");
    });
    t.with(linear_sde_moments(e("-1"), e("0"), e("1"), e("0"), e("1")), "linear_sde_moments gives a value", [&](const auto& value) {
        same(t, value.variance, "exp(-t) - exp(-2*t)", "a = -b^2");
    });
    same(t, geometric_brownian_motion(e("m"), e("s"), e("x")), "x*exp((m - s^2/2)*t + s*W)", "geometric motion");
    same(t, iterated_ito_integral(0), "1", "I_0");
    same(t, iterated_ito_integral(3), "W^3/6 - t*W/2", "I_3");
    t.expect(iterated_ito_integral(20).value_or(e("0")).to_string().contains("1/2432902008176640000 * W^20"), "I_20 is exact");
    same(t, iterated_ito_integral(4), "W^4/24 - t*W^2/4 + t^2/8", "I_4");
}
auto refusals(TestContext& t) -> void {
    Sde bad = geometric();
    bad.variables = {"t"};
    t.expect(!check_sde(bad), "a variable named as the time");
    bad = geometric();
    bad.noise = {};
    t.expect(!check_sde(bad), "no noise row");
    bad = geometric();
    bad.correlation = {{e("2")}};
    t.expect(!check_sde(bad), "correlation 2 on the diagonal");
    t.expect(!convert_integral(geometric(), Rational::from_int(2)), "alpha = 2");
    t.expect(!girsanov(geometric(), {}), "no kernel");
    t.expect(!stationary_density({.variables = {"x"}, .drift = {e("t*x")}, .noise = {{e("1")}}}), "depends on time");
    t.expect(!linear_sde_moments(e("t"), e("0"), e("1"), e("0"), e("1")), "a coefficient that depends on time");
    t.expect(!iterated_ito_integral(21), "order 21");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.stochastic_calculus")
        .test("ito", ito)
        .test("conversion", conversion)
        .test("equations", equations)
        .test("jumps", jumps)
        .test("measures", measures)
        .test("closed_forms", closed_forms)
        .test("refusals", refusals)
        .run();
}
