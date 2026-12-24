// Tests for nimblecas.exact_green. References: Stakgold and Holst, Green's Functions and Boundary Value Problems (3rd ed.), sections 1.1,
// 3.2, 3.4 and 3.5 (string, beam, generalized Green functions); Duffy, Green's Functions with Applications (2nd ed.), chapter 2; Roach,
// Green's Functions (2nd ed.), chapter 7. The kernels are written down here as they stand there, with L G = delta.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.evalnum;
import nimblecas.exact_green;
import nimblecas.expr_operators;
import nimblecas.matrix;
import nimblecas.pde_separation;
import nimblecas.ratpoly.rational;
import nimblecas.reader;
import nimblecas.symbolic;
import nimblecas.testing;
import nimblecas.tensor_algebra.zero;

using namespace nimblecas;
using namespace nimblecas::green;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

constexpr auto kDomain = std::unexpected(MathError::domain_error);
using Forms = std::vector<BoundaryForm>;

auto e(std::string_view text) -> Expr { return parse(text).value_or(Expr::symbol("unread")); }
auto all(std::initializer_list<std::string_view> texts) -> std::vector<Expr> { return texts | std::views::transform(e) | std::ranges::to<std::vector<Expr>>(); }
auto op(std::initializer_list<std::string_view> c) -> LinearOperator { return {.coefficients = all(c)}; }
auto refused(const auto& result) -> bool { return result.transform([](const auto&) { return true; }) == kDomain; }
auto same(const Expr& a, std::string_view b) -> bool { return vanishes(a - e(b)); }
auto same(const Result<Expr>& a, std::string_view b) -> bool { return a.transform([&](const Expr& u) { return same(u, b); }) == true; }
auto one_piece(const Result<OdeGreen>& g, std::string_view below, std::string_view above) -> bool {
    return g.transform([&](const OdeGreen& k) { return k.pieces.size() == 1 && same(k.pieces.front().below, below) && same(k.pieces.front().above, above); }) == true;
}
auto split(const Result<SplitGreen>& g, std::string_view below, std::string_view above) -> bool {
    return g.transform([&](const SplitGreen& k) { return same(k.below, below) && same(k.above, above); }) == true;
}
auto dirichlet(LinearOperator l, std::string_view a, std::string_view b) -> BoundaryProblem { return separated_problem(std::move(l), e(a), e(b), {e("1"), e("0")}, {e("1"), e("0")}); }
auto neumann(LinearOperator l, std::string_view a, std::string_view b) -> BoundaryProblem { return separated_problem(std::move(l), e(a), e(b), {e("0"), e("1")}, {e("0"), e("1")}); }
auto near(const Result<double>& got, double want) -> bool { return got.transform([&](double v) { return std::abs(v - want) < 1e-14; }) == true; }
auto proved(const Result<OdeGreen>& g) -> bool { return g.and_then(verify_ode_green) == Proof::yes; }
// u'' with u(0) = 0 and u(1) = u(2).
auto three_points() -> BoundaryProblem {
    return {.op = op({"0", "0", "1"}), .points = all({"0", "1", "2"}), .conditions = Forms{{.weights = {all({"1"}), {}, {}}}, {.weights = {{}, all({"1"}), all({"-1"})}}}};
}

auto operators(TestContext& t) -> void {
    const LinearOperator bessel = op({"x^2 - n^2", "x", "x^2"});
    t.expect(is_formally_self_adjoint(op({"q", "0", "-1"})) == Proof::yes && is_formally_self_adjoint(bessel) != Proof::yes && is_formally_self_adjoint(op({"0", "2*x", "x^2 - 1"})) == Proof::yes, "that of Legendre is self-adjoint, that of Bessel is not");
    t.with(adjoint_linear(bessel), "adjoint", [&](const LinearOperator& a) { t.expect(same(a.coefficients[0], "x^2 - n^2 + 1") && same(a.coefficients[1], "3*x") && same(a.coefficients[2], "x^2"), "x^2 v'' + 3 x v' + (x^2 - n^2 + 1) v"); });
    t.with(sturm_liouville_form(bessel), "Sturm and Liouville", [&](const SturmLiouville& s) { t.expect(same(s.p, "x") && same(s.w, "-x^(-1)") && same(s.q, "n^2*x^(-1) - x"), "-(x u')' + (n^2/x - x) u = -f/x"); });
    t.expect(same(apply_linear(op({"0", "0", "1"}), e("x^3")), "6*x") && apply_linear(op({"1"}), e("x")) == kDomain && apply_linear(op({"1", "0"}), e("x")) == kDomain, "applied");
}

auto solutions(TestContext& t) -> void {
    const auto wronskian = [](std::initializer_list<std::string_view> c) { return homogeneous_solutions(op(c)).transform([](const FundamentalSet& s) { return s.wronskian; }); };
    t.expect(same(wronskian({"k^2", "0", "1"}), "k"), "waves");
    t.expect(same(wronskian({"-k^2", "0", "1"}), "2*k"), "exponentials");
    t.expect(same(wronskian({"-x", "0", "1"}), "pi^(-1)"), "Airy");
    t.expect(same(wronskian({"x^2 - n^2", "x", "x^2"}), "2*(pi*x)^(-1)"), "Bessel");
    t.expect(same(wronskian({"-x^2*k^2 - 4", "x", "x^2"}), "-x^(-1)"), "modified Bessel");
    t.expect(same(homogeneous_solutions(op({"2*x", "1"})).transform([](const FundamentalSet& s) { return s.functions.front(); }), "exp(-x^2)"), "first order");
    const auto none = [](std::initializer_list<std::string_view> u) { return refused(fundamental_set(op({"0", "0", "1"}), all(u))); };
    t.expect(none({"1", "x^2"}) && none({"x", "2*x"}) && none({"x"}), "no solutions");
}

auto two_points(TestContext& t) -> void {
    t.expect(one_piece(ode_green(dirichlet(op({"0", "0", "-1"}), "0", "1")), "x*(1 - s)", "s*(1 - x)"), "string");
    t.expect(one_piece(ode_green(dirichlet(op({"0", "0", "-1"}), "a", "b")), "(x - a)*(b - s)/(b - a)", "(s - a)*(b - x)/(b - a)"), "string between a and b");
    t.with(ode_green(dirichlet(op({"k^2", "0", "1"}), "0", "L")), "waves", [&](const OdeGreen& g) {
        t.expect(is_symmetric_green(g) == Proof::yes && near(ode_green_value(g, {{"k", 1.3}, {"L", 2.0}, {"x", 0.4}, {"s", 1.5}}), -std::sin(1.3 * 0.4) * std::sin(1.3 * 0.5) / (1.3 * std::sin(2.6))), "-sin(k x) sin(k (L - s)) / (k sin(k L))");
    });
    // A clamped beam, and one on two supports, u'''' = f.
    BoundaryProblem beam{.op = op({"0", "0", "0", "0", "1"}), .points = all({"0", "1"}), .conditions = Forms{{.weights = {all({"1"}), {}}}, {.weights = {all({"0", "1"}), {}}}, {.weights = {{}, all({"1"})}}, {.weights = {{}, all({"0", "1"})}}}};
    t.expect(one_piece(ode_green(beam), "x^2*(1 - s)^2*(3*s - x - 2*x*s)/6", "s^2*(1 - x)^2*(3*x - s - 2*x*s)/6"), "clamped");
    beam.conditions[1].weights = {all({"0", "0", "1"}), {}};
    beam.conditions[3].weights = {{}, all({"0", "0", "1"})};
    t.expect(one_piece(ode_green(beam), "x*(1 - s)*(2*s - s^2 - x^2)/6", "s*(1 - x)*(2*x - x^2 - s^2)/6"), "supported");
    t.with(ode_green(periodic_problem(op({"1", "0", "-1"}), e("0"), e("1"))), "periodic", [&](const OdeGreen& g) { t.expect(near(ode_green_value(g, {{"x", 0.9}, {"s", 0.2}}), std::cosh(0.2) / (2 * std::sinh(0.5))), "cosh(1/2 - |x - s|) / (2 sinh(1/2))"); });
    // exp(20) stands beside exp(-20): doubles lose all digits of the smaller one, a proof does not.
    const auto stiff = ode_green(dirichlet(op({"400", "0", "-1"}), "0", "1"));
    t.expect(one_piece(stiff, "sinh(20*x)*sinh(20*(1 - s))/(20*sinh(20))", "sinh(20*s)*sinh(20*(1 - x))/(20*sinh(20))"), "-u'' + 400 u");
    t.expect(proved(stiff), "the Green function of -u'' + 400 u is proved");
    t.with(stiff, "stiff", [&](const OdeGreen& g) { t.expect(near(ode_green_value(g, {{"x", 0.3}, {"s", 0.6}}), std::sinh(6.0) * std::sinh(8.0) / (20 * std::sinh(20.0))), "its value"); });
    // Robin at the left end: u'(0) = h u(0).
    t.expect(one_piece(ode_green(separated_problem(op({"0", "0", "-1"}), e("0"), e("1"), {e("h"), e("-1")}, {e("1"), e("0")})), "(1 + h*x)*(1 - s)/(1 + h)", "(1 + h*s)*(1 - x)/(1 + h)"), "Robin");
    t.expect(refused(ode_green(neumann(op({"0", "0", "-1"}), "0", "1"))) && refused(ode_green(dirichlet(op({"0", "0", "-1"}), "0", "1"), std::nullopt, "x")), "refused");
    t.expect(refused(ode_green(periodic_problem(op({"x", "0", "1"}), e("0"), e("exp(x)")))) && refused(ode_green(initial_problem(op({"1", "0", "1"}), e("x")))), "a point that depends on the variable");
    t.expect(ode_green(periodic_problem(op({"x", "0", "1"}), e("0"), e("b"))).has_value(), "but another symbol is a point");
    t.expect(proved(ode_green(dirichlet(op({"-1", "x", "x^2"}), "1", "2"))), "Euler");
    t.expect(proved(ode_green(dirichlet(op({"-x", "0", "1"}), "0", "1"))), "Airy");
    t.expect(proved(ode_green(dirichlet(op({"k^2*x^2 - 1", "x", "x^2"}), "1", "2"))), "Bessel");
}

auto one_point_and_more(TestContext& t) -> void {
    // The oscillator: sin(w (x - s)) / w after the blow.
    t.with(ode_green(initial_problem(op({"w^2", "0", "1"}), e("0"))), "initial values", [&](const OdeGreen& g) {
        t.expect(g.pieces.size() == 2 && same(g.pieces.back().below, "0") && same(g.pieces.back().above, "(sin(w*x)*cos(w*s) - cos(w*x)*sin(w*s))/w") && same(g.pieces.front().above, "0"), "causal");
        t.expect(near(ode_green_value(g, {{"w", 2.0}, {"x", -2.0}, {"s", -1.0}}), std::sin(2.0) / 2), "backward before the point");
    });
    t.expect(split(causal_green(op({"g", "1"})), "0", "exp(-g*x)*exp(g*s)") && split(anticausal_green(op({"g", "1"})), "-exp(-g*x)*exp(g*s)", "0"), "decay");
    t.with(ode_green(three_points()), "three points", [&](const OdeGreen& g) {
        t.expect(g.pieces.size() == 2 && same(g.pieces.front().below, "-x") && same(g.pieces.front().above, "-s") && same(g.pieces.back().below, "x*(s - 2)") && same(g.pieces.back().above, "x*(s - 1) - s"), "both pieces");
        t.expect(is_symmetric_green(g) == kDomain && ode_green_value(g, {{"x", 1.0}, {"s", 3.0}}) == kDomain, "refused");
    });
    // On the line and the half line: exp(-k |x - s|) / (2 k), and with the image at -s.
    const LinearOperator damped = op({"k^2", "0", "-1"});
    t.expect(split(split_green(damped, all({"exp(k*x)"}), all({"exp(-k*x)"})), "exp(k*x)*exp(-k*s)/(2*k)", "exp(-k*x)*exp(k*s)/(2*k)"), "line");
    t.expect(split(split_green(damped, all({"exp(k*x) - exp(-k*x)"}), all({"exp(-k*x)"})), "(exp(k*x) - exp(-k*x))*exp(-k*s)/(2*k)", "exp(-k*x)*(exp(k*s) - exp(-k*s))/(2*k)"), "half line");
    t.expect(refused(split_green(damped, {}, all({"exp(-k*x)"}))), "one solution only");
    // The radial part of -Delta + k^2 in the plane: s I_n(k x<) K_n(k x>).
    t.expect(split(split_green(op({"k^2 + n^2/x^2", "-1/x", "-1"}), {Expr::apply("besselI", all({"n", "k*x"}))}, {Expr::apply("besselK", all({"n", "k*x"}))}), "s*besselI(n, k*x)*besselK(n, k*s)", "s*besselK(n, k*x)*besselI(n, k*s)"), "Bessel");
}

auto generalized(TestContext& t) -> void {
    // -u'' with u' = 0 at both ends (Stakgold and Holst, 3.5): 1/3 - max(x, s) + (x^2 + s^2)/2.
    const auto g = generalized_green(neumann(op({"0", "0", "-1"}), "0", "1"));
    t.expect(one_piece(g, "1/3 - s + (x^2 + s^2)/2", "1/3 - x + (x^2 + s^2)/2"), "free string");
    t.expect(g.transform([](const OdeGreen& k) { return k.null_functions.size() == 1 && k.adjoint_null_functions.size() == 1; }) == true && g.and_then(is_symmetric_green) == Proof::yes, "one null function");
    t.expect(one_piece(generalized_green(periodic_problem(op({"0", "0", "-1"}), e("0"), e("1"))), "(x - s)^2/2 + (x - s)/2 + 1/12", "(x - s)^2/2 - (x - s)/2 + 1/12"), "circle");
    // -u'' - u on (0, pi) has the null function sin x.
    t.with(generalized_green(dirichlet(op({"-1", "0", "-1"}), "0", "pi")), "resonance", [&](const OdeGreen& k) {
        t.expect(is_symmetric_green(k) == Proof::yes && refused(solve_with_green(k, e("sin(x)"))), "sin x is not in the range");
        t.expect(same(solve_with_green(k, e("sin(2*x)")), "2*sin(x)*cos(x)/3"), "sin 2x is");
    });
    t.expect(generalized_green(periodic_problem(op({"-1", "0", "-1"}), e("0"), e("2*pi"))).transform([](const OdeGreen& k) { return k.null_functions.size(); }) == 2U, "two null functions");
    t.expect(one_piece(generalized_green(periodic_problem(op({"0", "1"}), e("0"), e("1"))), "s - x - 1/2", "s - x + 1/2"), "first order");
    // The free beam moves along and turns: 1 and x - 1/2.
    const Forms free{{.weights = {all({"0", "0", "1"}), {}}}, {.weights = {all({"0", "0", "0", "1"}), {}}}, {.weights = {{}, all({"0", "0", "1"})}}, {.weights = {{}, all({"0", "0", "0", "1"})}}};
    t.with(generalized_green({.op = op({"0", "0", "0", "0", "1"}), .points = all({"0", "1"}), .conditions = free}), "free beam", [&](const OdeGreen& k) { t.expect(k.null_functions.size() == 2 && same(k.null_functions.front(), "1") && same(k.null_functions.back(), "x - 1/2"), "null functions"); });
    // u'' with u(0) = 0 and u'(1) = u(1) has the null function x.
    t.expect(proved(generalized_green(separated_problem(op({"0", "0", "1"}), e("0"), e("1"), {e("1"), e("0")}, {e("1"), e("-1")}))) && refused(generalized_green(dirichlet(op({"0", "0", "-1"}), "0", "1"))), "Robin, and no null function");
    t.expect(refused(generalized_green(separated_problem(op({"0", "0", "1"}), e("0"), e("1"), {e("0"), e("0")}, {e("1"), e("0")}))), "a condition that says nothing");
}

auto solved(TestContext& t) -> void {
    const auto solve = [](const BoundaryProblem& p, std::string_view f) { return ode_green(p).and_then([&](const OdeGreen& g) { return solve_with_green(g, e(f)); }); };
    BoundaryProblem string = dirichlet(op({"0", "0", "-1"}), "0", "1");
    t.expect(same(solve(string, "1"), "x*(1 - x)/2") && same(solve(string, "x"), "x*(1 - x^2)/6"), "loads on a string");
    string.conditions.front().value = e("p");
    string.conditions.back().value = e("q");
    t.expect(same(solve(string, "0"), "p + (q - p)*x"), "ends that are held elsewhere");
    t.expect(same(solve(initial_problem(op({"1", "0", "1"}), e("0")), "sin(x)"), "(sin(x) - x*cos(x))/2") && same(solve(initial_problem(op({"w^2", "0", "1"}), e("0")), "1"), "(1 - cos(w*x))/w^2"), "resonance, and a step");
    t.expect(same(solve(initial_problem(op({"g", "1"}), e("0")), "exp(-c*x)"), "(exp(-c*x) - exp(-g*x))/(g - c)"), "parameters");
    // x^2 u'' + x u' - u = x^2 with u(1) = u(2) = 0.
    t.expect(same(solve(dirichlet(op({"-1", "x", "x^2"}), "1", "2"), "x^2"), "x^2/3 - 7*x/9 + 4/(9*x)"), "Euler");
    t.expect(same(solve(three_points(), "2"), "x^2 - 3*x") && verify_ode_solution(three_points(), e("2"), e("x^2 - 3*x + 1")) == Proof::no, "three points");
    t.expect(solve(string, "tan(x)") == std::unexpected(MathError::not_implemented), "no integral");
}

auto other_arguments(TestContext& t) -> void {
    const auto solve = [](const BoundaryProblem& p, std::string_view f) { return ode_green(p).and_then([&](const OdeGreen& g) { return solve_with_green(g, e(f)); }); };
    const BoundaryProblem string = dirichlet(op({"0", "0", "-1"}), "0", "1");
    // The answer was proved by substitution before it came back; here are its values at 1/2.
    const auto at_half = [&](std::string_view f, double want) { return near(solve(string, f).and_then([](const Expr& u) { return eval_double(u, "x", 0.5); }), want); };
    t.expect(at_half("sin(2*x + 1)", std::sin(2.0) / 4 - (std::sin(1.0) + std::sin(3.0)) / 8), "a sum in a sine");
    t.expect(at_half("exp(-(2*x + 1))", -std::exp(-2.0) / 4 + (std::exp(-1.0) + std::exp(-3.0)) / 8) && at_half("exp(x)^2", -std::exp(1.0) / 4 + (1 + std::exp(2.0)) / 8), "exponentials");
    t.expect(at_half("cosh(3*x)", -std::cosh(1.5) / 9 + (1 + std::cosh(3.0)) / 18) && at_half("sin(-x)", -std::sin(0.5) + std::sin(1.0) / 2) && at_half("(x + 1)^2", 17.0 / 24 - 81.0 / 192) && at_half("2", 0.25), "a hyperbolic cosine, a minus, a square and a constant");
    t.expect(solve(string, "exp(x^2)") == std::unexpected(MathError::not_implemented) && solve(string, "sin(x^2)") == std::unexpected(MathError::not_implemented), "not covered");
    // Another variable and source, and scaled arguments of Airy and Bessel.
    t.expect(causal_green({.coefficients = all({"9", "0", "1"}), .variable = "t"}, "tau").transform([](const SplitGreen& g) { return same(g.above, "(sin(3*t)*cos(3*tau) - cos(3*t)*sin(3*tau))/3") && g.above.to_string().size() < 90; }) == true && refused(causal_green({.coefficients = all({"9", "0", "1"}), .variable = "t"}, "t")), "names");
    t.expect(proved(ode_green(dirichlet(op({"-8*x", "0", "1"}), "0", "1"))) && proved(ode_green(dirichlet(op({"4*x^2 - 1/4", "x", "x^2"}), "1", "2"))) && proved(ode_green(dirichlet(op({"-9*x^2 - m^2", "x", "x^2"}), "1", "2"))), "Ai(2 x), J(2 x) of the order 1/2, I(3 x) of the order m");
    // Numbers whose exponentials are far apart: -u'' + 400 u and + 10000 u with u(0) = 0 and 2 u(1) + u'(1) = 0, against sinh(k x) times the solution from the right.
    for (const double k : {20.0, 100.0}) {
        const auto right = [&](double x) { return std::cosh(k * (1 - x)) + 2 / k * std::sinh(k * (1 - x)); };
        const double want = std::sinh(k * 0.4) * right(0.5) / (k * right(0.0));
        const auto stiff = ode_green(separated_problem(op({k == 20.0 ? "400" : "10000", "0", "-1"}), e("0"), e("1"), {e("1"), e("0")}, {e("2"), e("1")}));
        t.expect(stiff.and_then([](const OdeGreen& g) { return ode_green_value(g, {{"x", 0.4}, {"s", 0.5}}); }).transform([&](double v) { return std::abs(v / want - 1) < 1e-12; }) == true, std::format("k = {}", k));
    }
    t.expect(!homogeneous_solutions(op({"-(x + 1)", "0", "1"})) && !homogeneous_solutions(op({"x^4", "0", "1"})), "not covered either");
}

auto systems(TestContext& t) -> void {
    const auto matrix = [](std::vector<std::vector<std::int64_t>> rows) {
        return Matrix::from_rows(rows | std::views::transform([](const auto& row) { return row | std::views::transform(&Rational::from_int) | std::ranges::to<std::vector<Rational>>(); }) | std::ranges::to<std::vector<std::vector<Rational>>>()).value_or(Matrix::identity(1));
    };
    // u'' = f as a system with u(0) = u(L) = 0: the kernel of u in the upper right corner.
    t.with(system_green(matrix({{0, 1}, {0, 0}}), matrix({{1, 0}, {0, 0}}), matrix({{0, 0}, {1, 0}}), e("L")), "string", [&](const SystemGreen& g) {
        t.expect(same(g.below.front().back(), "-x*(L - s)/L") && same(g.above.front().back(), "-s*(L - x)/L") && same(g.above.back().back(), "s/L") && same(g.determinant, "L"), "kernel");
        t.expect(same(g.responses.front().front(), "1 - x/L") && same(g.responses.front().back(), "x/L"), "responses");
    });
    // The initial value problem has the matrix exponential, a rotation here; the periodic one after a whole turn has no Green function.
    const Matrix turn = matrix({{0, 1}, {-1, 0}});
    const Matrix minus = matrix({{-1, 0}, {0, -1}});
    t.with(system_green(turn, Matrix::identity(2), Matrix::zero(2, 2), e("L")), "rotation", [&](const SystemGreen& g) { t.expect(same(g.below.front().front(), "0") && same(g.above.front().back(), "sin(x)*cos(s) - cos(x)*sin(s)"), "causal"); });
    t.expect(refused(system_green(turn, Matrix::identity(2), minus, e("2*pi"))) && refused(system_green(turn, Matrix::identity(2), Matrix::identity(3), e("1"))), "refused");
    t.expect(system_green(turn, Matrix::identity(2), minus, e("L")).has_value() && system_green(matrix({{1, 2}, {3, 4}}), matrix({{1, 1}, {0, 0}}), matrix({{0, 0}, {1, 2}}), e("1")).and_then(verify_system_green) == Proof::yes, "proved");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.exact_green")
        .test("operators", operators)
        .test("solutions", solutions)
        .test("two points", two_points)
        .test("one point and more", one_point_and_more)
        .test("generalized", generalized)
        .test("solved", solved)
        .test("other arguments", other_arguments)
        .test("systems", systems)
        .run();
}
