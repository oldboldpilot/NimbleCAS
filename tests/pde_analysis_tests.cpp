// Tests for nimblecas.pde_analysis. The expected results are classical ones, derived by hand at each check
// or taken from Evans, Partial Differential Equations (chapters 2 to 4).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.ratpoly.rational;
import nimblecas.reader;
import nimblecas.evalnum;
import nimblecas.tensor_algebra.zero;
import nimblecas.operator_theory;
import nimblecas.pde_analysis;
import nimblecas.pde_analysis.type;
import nimblecas.pde_analysis.evolution;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

// The value in a result that may also be "none", which is an error here.
auto present(const auto& result) {
    return result.and_then([](const auto& found) {
        using Found = std::remove_cvref_t<decltype(*found)>;
        return found ? Result<Found>{*found} : make_error<Found>(MathError::undefined_value);
    });
}

auto e(std::string_view s) -> Expr { return parse(s).value_or(Expr::symbol("missing")); }
auto pde(std::string_view s, std::vector<std::string> v) -> Result<Pde> { return make_pde(e(s), std::move(v)); }
auto same(const Result<Expr>& a, std::string_view b) -> bool { return a.transform([&](const Expr& value) { return prove_zero(value.add(Expr::integer(-1).mul(e(b)))) == Proof::yes; }).value_or(false); }
auto q(std::int64_t a, std::int64_t b = 1) -> Rational { return Rational::make(a, b).value_or(Rational::from_int(-987654321)); }
auto near(TestContext& t, const Result<double>& got, double want, double absolute, std::string_view what) -> void {
    t.expect_that(got, [&](double value) { return std::abs(value - want) <= absolute; }, std::format("{}: {}, not {}", what, got.value_or(std::nan("")), want));
}

auto equations(TestContext& t) -> void {
    t.with(pde("u_tx + u*u_x", {"x", "t"}), "pde gives a value", [&](const Pde& p) {
        t.expect(p.equation == e("u_xt + u*u_x"), "the standard order of the letters");
        t.expect(derivative_orders(p, "u_xxt") == DerivativeOrders{2, 1}, "u_xxt");
        t.expect(!derivative_orders(p, "u_y") && !derivative_orders(p, "v"), "not derivatives");
        t.expect(same(jet_derivative(p, e("x*u*u_x"), 0), "u*u_x + x*u_x^2 + x*u*u_xx"), "D_x (x u u_x)");
        t.expect(jet_derivative(p, e("u_xxxxtttt"), 1) == e("u_xxxxttttt"), "a derivative above the order of an equation");
        t.expect(jet_derivative(p, Expr::symbol("u_" + std::string(16, 'x')), 0) == std::unexpected(MathError::not_implemented), "order 17");
    });
    t.expect(!make_pde(e("u_y"), {"x"}) && !make_pde(e("u_x"), {"x", "x"}) && !make_pde(e("u"), {}), "unknown, repeated and no letters");
    t.expect(!make_pde(e("u_x"), {"x", "e"}), "e is a number");
    t.with(pde("u_t - u_xx", {"x", "t"}), "pde gives a value", [&](const Pde& heat) {
        t.expect(verify_solution(heat, e("x^2 + 2*t")) == Proof::yes, "a heat polynomial");
        t.expect(verify_solution(heat, e("x^2 + t")) == Proof::no, "not a solution");
    });
}
auto types(TestContext& t) -> void {
    const auto type = [](std::string_view s, std::vector<std::string> v) { return pde(s, std::move(v)).and_then([&](const auto& value) { return classify_pde(value); }); };
    t.expect_that(type("u_xx + u_yy + u_zz", {"x", "y", "z"}), [&](const auto& value) { return value.type == PdeType::elliptic; }, "Laplace");
    t.expect_that(type("u_tt - u_xx - u_yy", {"x", "y", "t"}), [&](const auto& value) { return value.type == PdeType::hyperbolic; }, "wave");
    t.expect_that(type("u_t - u_xx - u_yy", {"x", "y", "t"}), [&](const auto& value) { return value.type == PdeType::parabolic; }, "heat");
    t.expect_that(type("u_xx + u_yy - u_zz - u_ww", {"x", "y", "z", "w"}), [&](const auto& value) { return value.type == PdeType::ultrahyperbolic; }, "2 + 2");
    t.expect_that(type("u_t + u*u_x - u_xx + u_xy", {"x", "y", "t"}), [&](const auto& value) {
        return value.type == PdeType::degenerate;
    }, "one of each sign and a zero");
    // u_xx + 4 u_xy + u_yy: eigenvalues 1 +- 2.
    t.expect_that(type("u_xx + 4*u_xy + u_yy", {"x", "y"}), [&](const auto& value) { return value.type == PdeType::hyperbolic; }, "a mixed term");
    // Tricomi: y u_xx + u_yy.
    t.with(pde("y*u_xx + u_yy", {"x", "y"}), "pde gives a value", [&](const Pde& tricomi) {
        const auto at = [&](std::int64_t y) { return classify_pde(tricomi, std::array{std::pair{std::string{"y"}, q(y)}}).transform([&](const auto& value) { return value.type; }); };
        t.expect(at(1) == PdeType::elliptic && at(0) == PdeType::parabolic && at(-1) == PdeType::hyperbolic, "Tricomi changes type at y = 0");
        t.expect(!classify_pde(tricomi), "no value for y");
    });
    t.with(pde("u_xx - c^2*u_yy", {"x", "y"}).and_then([&](const auto& value) { return characteristic_slopes(value); }), "pde gives a value", [&](const auto& wave) {
        t.expect(same(wave.discriminant, "c^2"), "discriminant");
    });
    t.with(pde("u_xx + 5*u_xy + 6*u_yy", {"x", "y"}).and_then([&](const auto& value) { return present(characteristic_slopes(value).transform([](const auto& found) { return found.slopes; })); }), "pde gives a value", [&](const auto& slopes) {
        t.expect(same(slopes.first, "3") && same(slopes.second, "2"), slopes.first.to_string());
    });
    t.expect_that(pde("u_xy", {"x", "y"}).and_then([&](const auto& value) { return characteristic_slopes(value); }), [&](const auto& got) {
        return !got.slopes;
    }, "x = const");
}
auto first_order(TestContext& t) -> void {
    // u_x u_y = u (Evans 3.2.2): x' = q, y' = p, u' = 2pq, p' = p, q' = q.
    t.with(pde("u_x*u_y - u", {"x", "y"}), "pde gives a value", [&](const Pde& product) {
        t.with(characteristic_system(product), "characteristic_system gives a value", [&](const auto& s) {
            t.expect(same(s.variables.front(), "u_y") && same(s.unknown, "2*u_x*u_y") && same(s.derivatives.front(), "u_x"), "Charpit");
        });
        // With u = y^2 on x = 0: from (0, y0), p = y0/2, q = 2 y0, and u = (x + 4y)^2/16.
        t.with(trace_characteristic(product, {.x = {0, 1}, .u = 1, .p = {0.5, 2}}, 1, 11), "trace_characteristic gives a value", [&](const auto& strip) {
            const auto& end = strip.points.back();
            near(t, end.u, std::pow(end.x.front() + 4 * end.x.back(), 2) / 16, 1e-9, "Evans, example 3");
            near(t, end.x.front(), 2 * (std::exp(1.0) - 1), 1e-9, "x = 2 y0 (e^s - 1)");
            t.expect(strip.drift < 1e-8, "F stays 0");
        });
        t.expect(!trace_characteristic(product, {.x = {0, 1}, .u = 2, .p = {0.5, 2}}, 1, 11), "F is not 0 at the start");
    });
    t.with(pde("u_x^2 + u_y^2 - 1", {"x", "y"}).and_then([&](const auto& value) { return complete_integral(value); }), "pde gives a value", [&](const auto& eikonal) {
        t.expect(same(eikonal, "sqrt(1 - a1^2)*x + a1*y + a2") || same(eikonal, "a1*x + sqrt(1 - a1^2)*y + a2"), eikonal.to_string());
    });
    t.with(pde("x*u_x + y*u_y + u_x*u_y - u", {"x", "y"}).and_then([&](const auto& value) { return complete_integral(value); }), "pde gives a value", [&](const auto& clairaut) {
        t.expect(same(clairaut, "a1*x + a2*y + a1*a2"), clairaut.to_string());
    });
    t.with(solve_transport({.variables = {"x", "y", "t"}, .speeds = {e("a"), e("2")}, .growth = e("-1"), .source = e("3"), .initial = e("exp(x)*y")}), "solve_transport gives a value", [&](const auto& moved) {
        t.expect(same(moved, "exp(x - a*t)*(y - 2*t)*exp(-t) + 3 - 3*exp(-t)"), moved.to_string());
    });
    t.with(conservation_law_solution(e("u"), e("sin(x)")), "conservation_law_solution gives a value", [&](const auto& burgers) {
        t.expect(burgers == e("u - sin(x - u*t)") || same(burgers, "u - sin(x - u*t)"), burgers.to_string());
    });
    t.with(breaking_time(e("u"), e("sin(x)"), -4, 4), "a breaking time of sin x", [&](const std::optional<double>& at) { near(t, at.value_or(std::nan("")), 1, 1e-12, "sin x breaks at t = 1"); });
    t.with(breaking_time(e("u"), e("exp(-x^2)"), -4, 4), "a breaking time of a Gaussian", [&](const std::optional<double>& at) { near(t, at.value_or(std::nan("")), std::sqrt(std::numbers::e / 2), 1e-9, "a Gaussian"); });
    t.expect_that(breaking_time(e("u"), e("tanh(x)"), -4, 4), [&](const auto& value) { return value == std::nullopt; }, "a rarefaction");
}
auto principal_part_values(TestContext& t) -> void {
    const auto at = [](std::string_view equation, const std::vector<std::pair<std::string, Rational>>& point) {
        return pde(equation, {"x", "y"}).and_then([&](const Pde& p) { return principal_part_at(p, point); });
    };
    const auto whole = [](std::int64_t n) { return Rational::from_int(n); };
    t.expect(at("u_xx + 3*x*u_xy + x*u_yy", {{"x", whole(-2)}}) == std::vector<std::vector<Rational>>{{whole(1), whole(-3)}, {whole(-3), whole(-2)}}, "values at x = -2");
    t.expect_error(at("u_xx + x*u_yy", {}), MathError::domain_error, "x has no value");
    t.expect_error(at("u_xx + sin(x)*u_yy", {{"x", whole(1)}}), MathError::not_implemented, "sin(1) is not rational");
}
auto constant_coefficients(TestContext& t) -> void {
    const auto posed = [](std::string_view s) {
        return pde(s, {"x", "t"}).and_then([&](const auto& value) { return evolution_symbol(value); }).and_then([&](const auto& got) { return classify_symbol(got, SymbolDomain::reals); });
    };
    t.expect_that(posed("u_t - u_xx + 3*u_x"), [&](const auto& value) { return value.analytic; }, "advection and diffusion");
    t.expect_that(posed("u_t + u_xx"), [&](const auto& value) { return !value.generates; }, "backward");
    t.expect_that(posed("2*u_t + u_xxx"), [&](const auto& value) { return value.group; }, "Airy");
    t.expect_that(zip_results(posed("-u_t - u_xx"), posed("-u_t + u_xx")), [&](const auto& made) {
        const auto& [first, second] = made;
        return !first.generates && second.generates;
    }, "a negative factor");
    t.expect_that(pde("u_t - x*u_xx", {"x", "t"}), [&](const auto& value) { return !evolution_symbol(value); }, "variable coefficients");
    t.with(dalembert_solution(e("0"), e("cos(x)"), e("c")), "dalembert_solution gives a value", [&](const auto& wave) {
        t.expect(same(wave, "(sin(x + c*t) - sin(x - c*t))/(2*c)"), wave.to_string());
    });
}
auto reductions(TestContext& t) -> void {
    t.with(pde("u_t + 6*u*u_x + u_xxx", {"x", "t"}), "pde gives a value", [&](const Pde& kdv) {
        t.with(travelling_wave_reduction(kdv, std::array{e("1"), e("-c")}), "travelling_wave_reduction gives a value", [&](const auto& wave) {
            t.expect(same(wave.equation.equation, "-c*f_z + 6*f*f_z + f_zzz"), wave.equation.equation.to_string());
            t.expect(verify_solution(wave.equation, e("c/2*cosh(c^(1/2)*z/2)^(-2)")) == Proof::yes, "a soliton of the reduced equation");
        });
        t.with(travelling_wave_reduction(kdv, std::array{e("0"), e("2")}), "travelling_wave_reduction gives a value", [&](const auto& still) {
            t.expect(same(still.equation.equation, "2*f_z"), "a wave vector with a zero");
        });
        t.with(scaling_symmetries(kdv), "scaling_symmetries gives a value", [&](const auto& scalings) {
            t.expect(scalings.size() == 1 && scalings.front().unknown == q(1) && scalings.front().variables == std::vector{q(-1, 2), q(-3, 2)},
                     "x ~ u^(-1/2), t ~ x^3");
        });
    });
    // The heat equation: (x, t, u) -> (s x, s^2 t, s^c u), two free exponents.
    t.with(pde("u_t - u_xx", {"x", "t"}), "pde gives a value", [&](const Pde& heat) {
        t.expect_that(scaling_symmetries(heat), [&](const auto& value) { return value.size() == 2; }, "two exponents");
        t.with(similarity_reduction(heat, {.variables = {q(1), q(2)}, .unknown = q(-1)}), "similarity_reduction gives a value", [&](const auto& source) {
            t.expect(same(source.equation.equation, "-f/2 - z*f_z/2 - f_zz"), source.equation.equation.to_string());
            t.expect(verify_solution(source.equation, e("exp(-z^2/4)")) == Proof::yes, "a Gaussian");
            t.expect(verify_solution(heat, lift_reduction(source, e("exp(-z^2/4)"))) == Proof::yes, "the heat kernel");
        });
        t.with(pde("u_tt - u_xx", {"x", "t"}).and_then([&](const auto& value) { return similarity_reduction(value, {.variables = {q(1), q(1)}, .unknown = q(0)}); }), "pde gives a value", [&](const auto& fan) {
            t.expect(same(fan.equation.equation, "2*z*f_z + z^2*f_zz - f_zz"), fan.equation.equation.to_string());
        });
        t.expect(similarity_reduction(heat, {.variables = {q(1), q(1)}, .unknown = q(0)}).error_or(MathError::overflow) == MathError::domain_error,
                 "not a symmetry");
    });
}
auto point_sources(TestContext& t) -> void {
    using enum FundamentalOperator;
    for (const auto which : {laplace, screened_laplace, biharmonic, heat, advection_diffusion}) {
        for (std::size_t n = 1; n <= 3; ++n) {
            t.expect(verify_fundamental_solution(which, n) == Proof::yes, std::format("operator {} in dimension {}", static_cast<int>(which), n));
        }
    }
    for (const auto where : {GreenDomain::half_space_dirichlet, GreenDomain::half_space_neumann, GreenDomain::ball_dirichlet}) {
        t.expect(verify_green_function(where, 2) == Proof::yes, std::format("domain {} in the plane", static_cast<int>(where)));
        t.expect(verify_green_function(where, 3) == Proof::yes, std::format("domain {} in space", static_cast<int>(where)));
    }
    // From the centre of the unit ball: 1/(4 pi) (1/r - 1) at r = 1/2.
    t.with(laplace_green_function(GreenDomain::ball_dirichlet, 3), "laplace_green_function gives a value", [&](const auto& ball) {
        const std::unordered_map<std::string, double> at{{"x", 0.0}, {"y", 0.5}, {"z", 0.0}, {"a", 0.0}, {"b", 0.0}, {"c", 0.0}, {"R", 1.0}};
        near(t, eval_double(ball.value, at), 1 / (4 * std::numbers::pi), 1e-15, "the centre of a ball");
    });
}
auto named(TestContext& t) -> void {
    for (int k = 0; k <= 10; ++k) {
        t.expect(exact_solution(static_cast<ExactSolution>(k)).has_value(), std::format("solution {}", k));
    }
    // At x = t = 0: tau = 28/9, tau' = 20/3, tau'' = 24, so u = 2 (tau tau'' - tau'^2) / tau^2 = 306/49.
    t.with(exact_solution(ExactSolution::kdv_two_solitons), "exact_solution gives a value", [&](const auto& two) {
        near(t, eval_double(two.solution, {{"x", 0.0}, {"t", 0.0}}), 306.0 / 49, 1e-13, "two solitons");
    });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.pde_analysis")
        .test("equations", equations)
        .test("types", types)
        .test("first order", first_order)
        .test("the principal part at a point", principal_part_values)
        .test("constant coefficients", constant_coefficients)
        .test("reductions", reductions)
        .test("point sources", point_sources)
        .test("named solutions", named)
        .run();
}
