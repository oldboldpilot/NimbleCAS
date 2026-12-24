// Tests for nimblecas.numerical_green. References: closed forms as in Stakgold and Holst, Green's Functions and Boundary Value Problems
// (3rd ed.), sections 1.1, 3.2 and 3.5; each is written down where it is used.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.collocation;
import nimblecas.eigensolve;
import nimblecas.exact_green;
import nimblecas.matrix_functions;
import nimblecas.numerical_green;
import nimblecas.pde_separation;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::green;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Z = std::complex<double>;
constexpr auto kDomain = std::unexpected(MathError::domain_error);

auto number(Z z) -> Coefficient { return [z](double) { return z; }; }
auto near(const Result<Z>& got, Z want, double error = 1e-12) -> bool { return got.transform([&](Z v) { return std::abs(v - want) <= error * std::max(1e-3, std::abs(want)); }) == true; }
auto refused(const auto& result, MathError error = MathError::domain_error) -> bool { return result.transform([](const auto&) { return true; }) == std::unexpected(error); }
// Order 2 on (a, b) with left[0] u + left[1] u' = 0 at a, and right at b.
auto two_ends(DifferentialOperator op, double a, double b, ComplexVector left, ComplexVector right) -> NumericalProblem {
    return {.op = std::move(op), .from = a, .to = b, .points = {a, b}, .conditions = {{.weights = {std::move(left), {}}}, {.weights = {{}, std::move(right)}}}, .breaks = {}};
}
auto dirichlet(DifferentialOperator op, double a, double b) -> NumericalProblem { return two_ends(std::move(op), a, b, {1.0}, {1.0}); }
auto at(const Result<NumericalGreen>& g, double x, double s, std::size_t order = 0) -> Result<Z> { return g.and_then([&](const NumericalGreen& k) { return k.value(x, s, order); }); }

auto two_points(TestContext& t) -> void {
    const auto string = NumericalGreen::make(dirichlet({{}, {}, number(-1.0)}, 0, 1));
    t.expect(near(at(string, 0.3, 0.8), 0.06) && near(at(string, 0.9, 0.8), 0.08) && near(at(string, 0.3, 0.8, 1), 0.2) && near(at(string, 0.9, 0.8, 1), -0.8) && near(at(string, 1, 0.5), 0.0), "x< (1 - x>)");
    t.expect(near(at(string, 0.8, 0.8, 1), -0.8), "at the source: the value from the right");
    // -u'' - k^2 u with a complex k: sin(k x<) sin(k (1 - x>)) / (k sin k).
    const Z k{3.0, 0.2};
    t.expect(near(at(NumericalGreen::make(dirichlet({number(-k * k), {}, number(-1.0)}, 0, 1)), 0.7, 0.4), std::sin(k * 0.4) * std::sin(k * 0.3) / (k * std::sin(k))), "damped waves");
    // Euler's operator x^2 u'' + x u' - u on (1, 2): p = x, solutions x and 1/x.
    const DifferentialOperator euler{number(-1.0), [](double x) { return Z{x}; }, [](double x) { return Z{x * x}; }};
    const auto kernel = [](double x, double s) {
        const double low = std::min(x, s);
        const double high = std::max(x, s);
        return (low - 1 / low) * (high - 4 / high) / (6 * s);
    };
    t.expect(near(at(NumericalGreen::make(dirichlet(euler, 1, 2)), 1.2, 1.7), kernel(1.2, 1.7)) && near(at(NumericalGreen::make(dirichlet(euler, 1, 2)), 1.9, 1.1), kernel(1.9, 1.1)), "Euler");
    // Robin with u'(0) = 2 u(0), u(1) = 0.
    t.expect(near(at(NumericalGreen::make(two_ends({{}, {}, number(-1.0)}, 0, 1, {2.0, -1.0}, {1.0})), 0.25, 0.5), 1.5 * 0.5 / 3), "Robin");
    // The clamped beam: x^2 (1 - s)^2 (3 s - x - 2 x s) / 6.
    const NumericalProblem beam{.op = {{}, {}, {}, {}, number(1.0)}, .from = 0, .to = 1, .points = {0, 1}, .conditions = {{.weights = {{1.0}, {}}}, {.weights = {{0.0, 1.0}, {}}}, {.weights = {{}, {1.0}}}, {.weights = {{}, {0.0, 1.0}}}}, .breaks = {}};
    t.expect(near(at(NumericalGreen::make(beam), 0.3, 0.6), 0.09 * 0.16 * (1.8 - 0.3 - 0.36) / 6), "beam");
}

// Values far below the largest one, to 13 digits of their own. By mpmath with 1200 digits, from the exponentials of the matrix of the system.
auto small_values(TestContext& t) -> void {
    const auto are = [&](const Result<NumericalGreen>& g, double s, std::initializer_list<std::pair<double, double>> values, std::string_view what) {
        for (const auto& [x, want] : values) {
            const double off = at(g, x, s).transform([&](Z v) { return std::abs(v / want - 1.0); }).value_or(1.0);
            t.expect(off < 1e-12, std::format("{} at {}: relative error {}", what, x, off));
        }
    };
    const DifferentialOperator stiff{number(1e6), {}, number(-1.0)};
    are(NumericalGreen::make(dirichlet(stiff, 0, 1)), 0.5, {{0.0005, 3.7125833191843951e-221}, {0.04, 8.3851015930076796e-204}, {0.25, 1.3345951077706382e-112}, {0.5, 0.0005}, {0.52, 1.0305768112192606e-12}, {0.6, 1.8600379880104593e-47}, {0.75, 1.3345951077706382e-112}, {0.96, 8.3851015930079705e-204}, {0.998, 2.5839844092290994e-220}}, "Dirichlet");
    // u'(0) = 3 u(0), u'(1) = -2 u(1)
    are(NumericalGreen::make(two_ends(stiff, 0, 1, {-3.0, 1.0}, {2.0, 1.0})), 0.5, {{0.0005, 8.0209323003946196e-221}, {0.6, 1.8600379880104593e-47}, {0.998, 2.6802126094234326e-220}}, "Robin");
    // (-D^2 + 500^2) (-D^2 + 700^2) u, clamped at both ends.
    const NumericalProblem beam{.op = {number(1.225e11), {}, number(-7.4e5), {}, number(1.0)}, .from = 0, .to = 1, .points = {0, 1}, .conditions = {{.weights = {{1.0}, {}}}, {.weights = {{0.0, 1.0}, {}}}, {.weights = {{}, {1.0}}}, {.weights = {{}, {0.0, 1.0}}}}, .breaks = {}};
    are(NumericalGreen::make(beam), 0.375, {{0.01, 2.2958358785714881e-88}, {0.125, 2.1526752636824421e-63}, {0.375, 1.1904761904761905e-9}, {0.4, 1.5452989432597149e-14}, {0.75, 1.5472959950424956e-90}, {0.99, 1.1861253852661225e-142}}, "order 4");
    // A coefficient that varies: -u'' + 120^3 x u, by the functions of Airy.
    are(NumericalGreen::make(dirichlet({[](double x) { return Z{1728000 * x}; }, {}, number(-1.0)}, 0, 1)), 0.5, {{0.03125, 3.8020103029057245e-136}, {0.5, 0.00053791474276270743}, {0.75, 1.1046016491938381e-116}, {0.875, 5.2196403741772489e-181}}, "Airy");
    // Three functions with the rates -700, 400 and -300 and a matrix that is not symmetric; the error is relative to the largest entry at that time.
    const auto matrix = [](std::vector<double> m) { return ZMatrix::from_real(3, 3, m).value_or(ZMatrix{}); };
    const SystemProblem mixed{.a = [=](double) -> Result<ZMatrix> { return matrix({-150, 1100, -550, 175, 50, -175, -200, 400, -500}); }, .dimension = 3, .from = 0, .to = 1, .points = {0, 1}, .weights = {matrix({1, 0, 0, 0, 1, 1, 0, 0, 0}), matrix({0, 0, 0, 0, 0, 0, 1, 1, 0})}, .breaks = {}};
    const std::vector<std::pair<double, std::vector<double>>> values{
        {0.0625, {-1.339318480904039e-33, -2.6786369618080779e-33, 1.339318480904039e-33, -6.6965924045201949e-34, -1.339318480904039e-33, 6.6965924045201949e-34, -4.4604535755493996e-53, -8.9209071510987993e-53, 4.4604535755493996e-53}},
        {0.26, {0.00045594098277725527, -0.00091188196555451054, 0.00045594098277725527, -0.012446767091965953, 0.024893534183931905, 0.012446767091965953, -0.02443759320115465, 0.0488751864023093, 0.02534947516670916}},
        {0.96875, {1.1937387660773569e-104, -2.3874775321547138e-104, -1.1937387660773569e-104, -5.6649013093601085e-95, 1.1329802618720217e-94, 5.6649013093601085e-95, -1.1329802619913956e-94, 2.2659605239827912e-94, 1.1329802619913956e-94}}};
    t.with(NumericalSystemGreen::make(mixed), "a system", [&](const NumericalSystemGreen& g) {
        for (const auto& [time, want] : values) {
            t.with(zip_results(g.value(time, 0.25), ZMatrix::from_real(3, 3, want)).transform(unpacked([](const ZMatrix& a, const ZMatrix& b) { return a.minus(b).norm1() / b.norm1(); })), "a value", [&](double off) { t.expect(off < 1e-12, std::format("system at {}: relative error {}", time, off)); });
        }
    });
    // The solution of u(0) = 1 falls like exp(-k x) and keeps its digits too.
    NumericalProblem layer = dirichlet(stiff, 0, 1);
    layer.conditions.front().value = 1.0;
    const auto u = NumericalGreen::make(layer).and_then([](const NumericalGreen& g) { return g.solve({}); });
    t.expect(std::ranges::all_of(std::array{0.01, 0.1, 0.25, 0.46}, [&](double x) { return u.and_then([&](const NumericalSolution& v) { return v.at(x); }).transform([&](Z v) { return std::abs(v / std::exp(-1000 * x) - 1.0) < 1e-12; }) == true; }), "a layer at the end");
}

// The kernel of -u'' + k^2 u from nimblecas.exact_green, which proves it, for k = 20.
auto against_exact(TestContext& t) -> void {
    const auto whole = [](std::int64_t v) { return Expr::integer(v); };
    const auto exact = ode_green(separated_problem({.coefficients = {Expr::power(Expr::symbol("k"), whole(2)), whole(0), whole(-1)}}, whole(0), whole(1), {whole(1), whole(0)}, {whole(2), whole(1)}));
    const auto numeric = NumericalGreen::make(two_ends({number(400.0), {}, number(-1.0)}, 0, 1, {1.0}, {2.0, 1.0}));
    for (const auto& [x, s] : {std::pair{0.05, 0.9}, std::pair{0.9, 0.05}, std::pair{0.4, 0.5}, std::pair{0.95, 0.5}}) {
        t.with(exact.and_then([&](const OdeGreen& g) { return ode_green_value(g, {{"x", x}, {"s", s}, {"k", 20.0}}); }), "exact", [&](double want) { t.expect(at(numeric, x, s).transform([&](Z v) { return std::abs(v / want - 1.0) < 1e-9; }) == true, std::format("{} {}", x, s)); });
    }
}

auto other_conditions(TestContext& t) -> void {
    // u(0) = 0, u(1) = u(2): -x for x < s < 1, x (s - 2) for x < s, s > 1.
    const NumericalProblem three{.op = {{}, {}, number(1.0)}, .from = 0, .to = 2, .points = {0, 1, 2}, .conditions = {{.weights = {{1.0}, {}, {}}}, {.weights = {{}, {1.0}, {-1.0}}}}, .breaks = {}};
    const auto g = NumericalGreen::make(three);
    t.expect(near(at(g, 0.2, 0.5), -0.2) && near(at(g, 1.8, 0.5), -0.5) && near(at(g, 0.5, 1.5), -0.25) && near(at(g, 1.8, 1.5), 1.8 * 0.5 - 1.5), "three points");
    // Periodic -u'' + u on (0, 1).
    const NumericalProblem circle{.op = {number(1.0), {}, number(-1.0)}, .from = 0, .to = 1, .points = {0, 1}, .conditions = {{.weights = {{1.0}, {-1.0}}}, {.weights = {{0.0, 1.0}, {0.0, -1.0}}}}, .breaks = {}};
    t.expect(near(at(NumericalGreen::make(circle), 0.9, 0.2), std::cosh(0.2) / (2 * std::sinh(0.5))), "circle");
    // Values at a point inside: u'' + u with u(1) = u'(1) = 0 on (0, 3) gives the forward solution above 1 and the backward one below.
    const NumericalProblem inside{.op = {number(1.0), {}, number(1.0)}, .from = 0, .to = 3, .points = {1}, .conditions = {{.weights = {{1.0}}}, {.weights = {{0.0, 1.0}}}}, .breaks = {}};
    const auto h = NumericalGreen::make(inside);
    t.expect(near(at(h, 2.9, 2.0), std::sin(0.9)) && near(at(h, 1.5, 2.0), 0.0) && near(at(h, 0.1, 0.5), -std::sin(-0.4)) && near(at(h, 0.7, 0.5), 0.0), "initial values inside");
    t.expect(refused(NumericalGreen::make(two_ends({{}, {}, number(-1.0)}, 0, 1, {0.0, 1.0}, {0.0, 1.0}))) && refused(NumericalGreen::make(two_ends({{}, {}, number(-1.0)}, 1, 0, {1.0}, {1.0}))) && refused(NumericalGreen::make(two_ends({{}, number(1.0)}, 0, 1, {1.0}, {1.0}))), "refused");
    t.expect(at(g, 2.5, 1) == kDomain && at(g, 1, 1, 2) == kDomain && refused(NumericalGreen::make(dirichlet({number(1.0), {}, [](double x) { return Z{x}; }}, 0, 1)), MathError::not_converged), "outside, and a singular end");
}

auto generalized(TestContext& t) -> void {
    // -u'' with u' = 0 at both ends: 1/3 - max(x, s) + (x^2 + s^2) / 2.
    t.with(NumericalGreen::make_generalized(two_ends({{}, {}, number(-1.0)}, 0, 1, {0.0, 1.0}, {0.0, 1.0})), "free string", [&](const NumericalGreen& g) {
        t.expect(g.null_count() == 1 && near(g.value(0.3, 0.8), 1.0 / 3 - 0.8 + 0.365, 1e-11) && near(g.value(0.9, 0.8), 1.0 / 3 - 0.9 + 0.725, 1e-11), "kernel");
        t.expect(g.null_function(0, 0.4).transform([](Z v) { return std::abs(std::abs(v) - 1) < 1e-12; }) == true && g.null_function(1, 0.4) == kDomain && g.adjoint_null_function(0, 2) == kDomain, "the constant");
        // cos(pi x) has the solution cos(pi x) / pi^2; 1 + cos(pi x) the same one, and 1 is left out.
        const auto u = g.solve([](double x) { return Z{1 + std::cos(std::numbers::pi * x)}; });
        t.expect(near(u.and_then([](const NumericalSolution& v) { return v.at(0.25); }), std::sqrt(0.5) / (std::numbers::pi * std::numbers::pi), 1e-10) && u.transform([](const NumericalSolution& v) { return std::abs(v.defect() - 1) < 1e-10; }) == true, "the part without a solution");
    });
    // u' with u(0) = u(1), the kernel 1/2 - (x - s) for x > s; and -i u' - 2 pi u, whose null function is a wave.
    const NumericalProblem slope{.op = {{}, number(1.0)}, .from = 0, .to = 1, .points = {0, 1}, .conditions = {{.weights = {{1.0}, {-1.0}}}}, .breaks = {}};
    t.expect(near(at(NumericalGreen::make_generalized(slope), 0.7, 0.4), 0.2, 1e-11) && near(at(NumericalGreen::make_generalized(slope), 0.1, 0.4), -0.2, 1e-11), "first order");
    NumericalProblem wave = slope;
    wave.op = {number(-2 * std::numbers::pi), number({0.0, -1.0})};
    t.expect(near(at(NumericalGreen::make_generalized(wave), 0.7, 0.4), 0.2 * Z{0, 1} * std::exp(Z{0, 2 * std::numbers::pi * 0.3}), 1e-10), "complex null function");
    // The free beam moves along and turns: two null functions.
    const NumericalProblem beam{.op = {{}, {}, {}, {}, number(1.0)}, .from = 0, .to = 1, .points = {0, 1}, .conditions = {{.weights = {{0.0, 0.0, 1.0}, {}}}, {.weights = {{0.0, 0.0, 0.0, 1.0}, {}}}, {.weights = {{}, {0.0, 0.0, 1.0}}}, {.weights = {{}, {0.0, 0.0, 0.0, 1.0}}}}, .breaks = {}};
    t.with(NumericalGreen::make_generalized(beam), "free beam", [&](const NumericalGreen& g) {
        const auto twice = zip_results(g.value(0.2, 0.7), g.value(0.7, 0.2)).transform(unpacked([](Z a, Z b) { return std::abs(a - b); }));
        // Straight lines: Simpson's rule is exact for their products.
        const auto inner = [&](std::size_t i, std::size_t j) {
            return try_fold(std::array{std::pair{0.0, 1.0}, std::pair{0.5, 4.0}, std::pair{1.0, 1.0}}, Z{}, [&](Z sum, const auto& p) { return zip_results(g.null_function(i, p.first), g.null_function(j, p.first)).transform(unpacked([&](Z a, Z b) { return sum + std::conj(a) * b * p.second / 6.0; })); });
        };
        t.expect(inner(0, 1).transform([](Z v) { return std::abs(v) < 1e-12; }) == true && near(inner(0, 0), 1.0) && near(inner(1, 1), 1.0), "orthonormal");
        t.expect(g.null_count() == 2 && twice.transform([](double d) { return d < 1e-12; }) == true, "symmetric");
    });
    // -((1 + x) u')' with u' = 0 at both ends and the load 1 + L cos(pi x): the solution is cos(pi x), whose mean is 0, and 1 is left out.
    const DifferentialOperator bar{{}, number(-1.0), [](double x) { return Z{-1 - x}; }};
    const auto u = NumericalGreen::make_generalized(two_ends(bar, 0, 1, {0.0, 1.0}, {0.0, 1.0})).and_then([](const NumericalGreen& g) {
        return g.solve([](double x) { return Z{1 + std::numbers::pi * std::sin(std::numbers::pi * x) + (1 + x) * std::numbers::pi * std::numbers::pi * std::cos(std::numbers::pi * x)}; });
    });
    t.expect(near(u.and_then([](const NumericalSolution& v) { return v.at(0.25); }), std::sqrt(0.5), 1e-10) && u.transform([](const NumericalSolution& v) { return std::abs(v.defect() - 1) < 1e-10; }) == true, "a coefficient that varies");
    t.expect(refused(NumericalGreen::make_generalized(dirichlet({{}, {}, number(-1.0)}, 0, 1))), "no null function");
}

auto solved(TestContext& t) -> void {
    NumericalProblem string = dirichlet({{}, {}, number(-1.0)}, 0, 1);
    string.conditions.front().value = 2.0;
    string.conditions.back().value = 3.0;
    const auto u = NumericalGreen::make(string).and_then([](const NumericalGreen& g) { return g.solve(number(1.0)); });
    t.expect(near(u.and_then([](const NumericalSolution& v) { return v.at(0.5); }), 2.625) && near(u.and_then([](const NumericalSolution& v) { return v.at(0, 1); }), 1.5), "load and ends");
    // A load on the right half only: u = x / 8 on the left.
    const auto half = NumericalGreen::make(dirichlet({{}, {}, number(-1.0)}, 0, 1)).and_then([](const NumericalGreen& g) { return g.solve([](double x) { return Z{x < 0.5 ? 0.0 : 1.0}; }, {0.5}); });
    t.expect(near(half.and_then([](const NumericalSolution& v) { return v.at(0.4); }), 0.05), "a jump of the load");
    // A narrow load that the panels of the equation alone do not see.
    const auto narrow = NumericalGreen::make(dirichlet({{}, {}, number(-1.0)}, 0, 1)).and_then([](const NumericalGreen& g) { return g.solve([](double x) { return Z{std::exp(-std::pow((x - 0.3) / 0.01, 2)) / (0.01 * std::sqrt(std::numbers::pi))}; }, {0.3}); });
    t.expect(near(narrow.and_then([](const NumericalSolution& v) { return v.at(0.8); }), 0.06, 1e-10), "a narrow load");
}

auto systems(TestContext& t) -> void {
    const auto matrix = [](std::vector<double> m) { return ZMatrix::from_real(2, 2, m).value_or(ZMatrix{}); };
    const SystemProblem turning{.a = [=](double) -> Result<ZMatrix> { return matrix({0, 1, -1, 0}); }, .dimension = 2, .from = 0, .to = 10, .points = {0}, .weights = {ZMatrix::identity(2)}, .breaks = {}};
    t.with(NumericalSystemGreen::make(turning), "rotation", [&](const NumericalSystemGreen& g) {
        const auto after = g.value(7, 2);
        t.expect(near(after.transform([](const ZMatrix& m) { return m(0, 1); }), std::sin(5.0)) && near(after.transform([](const ZMatrix& m) { return m(1, 1); }), std::cos(5.0)) && g.value(1, 2).transform([](const ZMatrix& m) { return m.norm1() < 1e-12; }) == true, "causal");
        // y' = A y + (1, 0) from (0, 0): (sin t, cos t - 1).
        const auto y = g.solve([](double) -> Result<ComplexVector> { return ComplexVector{1.0, 0.0}; }, {0.0, 0.0});
        t.expect(near(y.and_then([](const NumericalCurve& c) { return c.at(4); }).transform([](const ComplexVector& v) { return v.back(); }), std::cos(4.0) - 1) && g.panels() >= 1 && g.condition() < 1e4, "solution");
    });
    // A matrix that depends on the time: y' = diag(2 t, -2 t) y with y_0(1) = 0 and y_1(0) = 0.
    const SystemProblem split{.a = [=](double u) -> Result<ZMatrix> { return matrix({2 * u, 0, 0, -2 * u}); }, .dimension = 2, .from = 0, .to = 1, .points = {0, 1}, .weights = {matrix({0, 0, 0, 1}), matrix({1, 0, 0, 0})}, .breaks = {}};
    const auto g = NumericalSystemGreen::make(split);
    t.expect(near(g.and_then([](const NumericalSystemGreen& k) { return k.value(0.2, 0.9); }).transform([](const ZMatrix& m) { return m(0, 0); }), -std::exp(0.04 - 0.81)) && near(g.and_then([](const NumericalSystemGreen& k) { return k.value(0.9, 0.2); }).transform([](const ZMatrix& m) { return m(1, 1); }), std::exp(0.04 - 0.81)), "both directions");
}

auto expansion(TestContext& t) -> void {
    // -((1 + x) u')' + x u - 2 u on (0, 1), Dirichlet and Robin.
    const Expr x = Expr::symbol("x");
    const SturmLiouville problem{.p = Expr::sum({Expr::integer(1), x}), .q = x, .w = Expr::integer(1), .variable = "x", .a = 0, .b = 1, .left = {1.0, 0.0}, .right = {1.0, 1.0}};
    const auto closed = sturm_liouville_operator(problem, 2.0).and_then([](const NumericalProblem& p) { return NumericalGreen::make(p); });
    const auto modes = sturm_liouville_modes(problem, 40);
    const auto sum = modes.and_then([](const auto& m) { return mode_green(m, 2.0, 0.3, 0.7); });
    t.expect(zip_results(at(closed, 0.3, 0.7), sum).transform(unpacked([](Z a, const ModeSum& b) { return std::abs(a - b.value) < 1e-3 * std::abs(a) && b.omitted == 0; })) == true, "the sum over the modes");
    // At an eigenvalue: the generalized Green function of -u'' with u' = 0 at the ends.
    const SturmLiouville free{.a = 0, .b = 1, .left = {0.0, 1.0}, .right = {0.0, 1.0}};
    const auto rest = sturm_liouville_modes(free, 40).and_then([](const auto& m) { return mode_green(m, 0.0, 0.3, 0.8, 1e-6); });
    t.expect(rest.transform([](const ModeSum& s) { return s.omitted == 1 && std::abs(s.value - (1.0 / 3 - 0.8 + 0.365)) < 2e-3; }) == true && mode_green({}, 0.0, 0.0, 0.0).transform([](const ModeSum&) { return true; }) == kDomain, "without the zero mode");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.numerical_green").test("two points", two_points).test("small values", small_values).test("against exact", against_exact).test("other conditions", other_conditions).test("generalized", generalized).test("solved", solved).test("systems", systems).test("expansion", expansion).run();
}
