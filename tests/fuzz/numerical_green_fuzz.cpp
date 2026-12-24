// Fuzz tests for nimblecas.numerical_green (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The equation and the values of its conditions are made from a function that is chosen first: the solution is that function, and so is the
// integral of the Green function and the load by a rule of Gauss. Kernels of self-adjoint problems are symmetric.

import std;
import nimblecas.core;
import nimblecas.collocation;
import nimblecas.eigensolve;
import nimblecas.fuzz;
import nimblecas.matrix_functions;
import nimblecas.numerical_green;
import nimblecas.pde_separation;
import nimblecas.quadrature;
import nimblecas.railway;
import nimblecas.symbolic;

using namespace nimblecas;
using namespace nimblecas::green;

namespace {

using Z = std::complex<double>;

auto verdict(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
template <class F, class... Ts>
auto checked(F law, const Result<Ts>&... results) -> fuzz::Verdict {
    return zip_results(results...).transform(unpacked(std::move(law))).value_or(fuzz::Verdict{"an error where a value was due"});
}
auto real(fuzz::Source& s, double most) -> double { return most * (static_cast<double>(s.below(2'000'001)) - 1'000'000.0) / 1'000'000.0; }

// exp(rate x), whose derivatives are known, and coefficients a + b x + c sin x.
struct Case {
    NumericalProblem problem;
    Z rate;
    [[nodiscard]] auto solution(double x, std::size_t order = 0) const -> Z { return std::pow(rate, static_cast<double>(order)) * std::exp(rate * x); }
    [[nodiscard]] auto load(double x) const -> Z {
        Z sum;
        for (const auto& [k, c] : std::views::enumerate(problem.op)) {
            sum += c(x) * solution(x, static_cast<std::size_t>(k));
        }
        return sum;
    }
};
auto case_from(fuzz::Source& s) -> Case {
    const std::size_t n = 1 + s.below(4);
    Case out;
    out.rate = {real(s, 2), real(s, 5)};
    for (std::size_t k = 0; k <= n; ++k) {
        const Z a{real(s, 3), real(s, 1)};
        const double b = real(s, 2);
        const double c = real(s, 2);
        // The leading one stays away from 0.
        const Z shift = k == n ? Z{8.0} : Z{};
        out.problem.op.push_back([=](double x) { return shift + a + b * x + c * std::sin(x); });
    }
    out.problem.from = real(s, 1);
    out.problem.to = out.problem.from + 0.3 + std::abs(real(s, 1));
    const std::size_t points = 1 + s.below(3);
    for (std::size_t j = 0; j < points; ++j) {
        out.problem.points.push_back(points == 1 ? out.problem.from : out.problem.from + (out.problem.to - out.problem.from) * static_cast<double>(j) / static_cast<double>(points - 1));
    }
    for (std::size_t i = 0; i < n; ++i) {
        PointCondition c;
        for (std::size_t j = 0; j < points; ++j) {
            ComplexVector w;
            for (std::size_t k = 0; k < n; ++k) {
                const double re = real(s, 1);
                const double im = real(s, 1);
                w.emplace_back(re, im);
                c.value += w.back() * out.solution(out.problem.points[j], k);
            }
            c.weights.push_back(std::move(w));
        }
        out.problem.conditions.push_back(std::move(c));
    }
    return out;
}

auto chosen_solution(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Case c = case_from(s);
    const auto g = NumericalGreen::make(c.problem);
    const double condition = g.transform([](const NumericalGreen& k) { return k.condition(); }).value_or(1e30);
    if (condition > 1e6) {
        return g || g.transform([](const NumericalGreen&) { return true; }) == std::unexpected(MathError::domain_error) ? fuzz::skip() : fuzz::Verdict{std::format("an error {} {} {} {}", to_string_view(g.error()), c.problem.op.size(), c.problem.from, c.problem.to)};
    }
    const double x = c.problem.from + (c.problem.to - c.problem.from) * std::abs(real(s, 1));
    const auto u = g.and_then([&](const NumericalGreen& k) { return k.solve([&](double t) { return c.load(t); }); });
    // The same by the integral of G f and the solution for the values alone.
    const auto values = g.and_then([](const NumericalGreen& k) { return k.solve({}); }).and_then([&](const NumericalSolution& v) { return v.at(x); });
    const auto integral = g.and_then([&](const NumericalGreen& k) {
        return gauss_legendre(20).and_then([&](const GaussRule& rule) {
            const std::array cuts{c.problem.from, std::clamp(x, c.problem.from, c.problem.to), c.problem.to};
            return try_fold(std::array{0, 1}, Z{}, [&](Z sum, int part) {
                const double a = part == 0 ? cuts.front() : x;
                const double b = part == 0 ? x : cuts.back();
                // Pieces between the points of the conditions, where G is smooth in the source.
                std::vector<double> ends{a};
                for (const double p : c.problem.points) {
                    if (p > a && p < b) {
                        ends.push_back(p);
                    }
                }
                ends.push_back(b);
                return try_fold(std::views::zip(ends, ends | std::views::drop(1)), sum, [&](Z so_far, const auto& piece) {
                    const auto [from, to] = piece;
                    return try_fold(std::views::zip(rule.nodes, rule.weights), so_far, [&](Z all, const auto& p) {
                        const double t = from + (to - from) * (std::get<0>(p) + 1) / 2;
                        return k.value(x, t).transform([&](Z v) { return all + v * c.load(t) * std::get<1>(p) * (to - from) / 2.0; });
                    });
                });
            });
        });
    });
    const Z want = c.solution(x);
    return checked([&](Z direct, Z slope, Z first, Z second) {
        const double size = 1e-13 * condition * (1 + std::abs(want)) * 100;
        return verdict(std::abs(direct - want) < size && std::abs(first + second - want) < size && std::abs(slope - want) < size, std::format("another solution: {} {} for {}", std::abs(direct - want), std::abs(first + second - want), size));
    }, u.and_then([&](const NumericalSolution& v) { return v.at(x); }), u.and_then([&](const NumericalSolution& v) { return v.at(x, 0); }), values, integral);
}

auto symmetric(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Expr x = Expr::symbol("x");
    const auto line = [&](std::int64_t base) { return Expr::sum({Expr::integer(base + static_cast<std::int64_t>(s.below(4))), Expr::product({Expr::integer(static_cast<std::int64_t>(s.below(3))), x})}); };
    const Expr p = line(1);
    const Expr q = line(-3);
    const double l1 = real(s, 1);
    const double r1 = real(s, 1);
    const auto g = sturm_liouville_operator({.p = p, .q = q, .w = Expr::integer(1), .variable = "x", .a = 0, .b = 1, .left = {1.0, l1}, .right = {1.0, r1}}, Z{0.0, 0.5}).and_then([](const NumericalProblem& k) { return NumericalGreen::make(k); });
    const double a = std::abs(real(s, 1));
    const double b = std::abs(real(s, 1));
    return checked([&](const NumericalGreen& k, Z ab, Z ba) { return verdict(std::abs(ab - ba) < 1e-12 * k.condition() * (1 + std::abs(ab)), "not symmetric"); }, g, g.and_then([&](const NumericalGreen& k) { return k.value(a, b); }), g.and_then([&](const NumericalGreen& k) { return k.value(b, a); }));
}

// A shift by an eigenvalue makes a null function; the kernel is orthogonal to it.
auto resonant(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto mode = static_cast<double>(1 + s.below(4));
    const double length = 0.5 + std::abs(real(s, 2));
    const double wave = mode * std::numbers::pi / length;
    const NumericalProblem p{.op = {[=](double) { return Z{-wave * wave}; }, {}, [](double) { return Z{-1.0}; }}, .from = 0, .to = length, .points = {0, length}, .conditions = {{.weights = {{1.0}, {}}}, {.weights = {{}, {1.0}}}}, .breaks = {}};
    const double x = length * std::abs(real(s, 1));
    const double t = length * std::abs(real(s, 1));
    const auto g = NumericalGreen::make_generalized(p);
    // The kernel: the sum over the other modes, in closed form.
    const auto closed = [&](double low, double high) {
        const double c = std::sin(wave * low) * (length - high) * std::cos(wave * high) - low * std::cos(wave * low) * std::sin(wave * high);
        return (c + std::sin(wave * low) * std::sin(wave * high) / (2 * wave)) / (wave * length);
    };
    return checked([&](const NumericalGreen& k, Z v, Z at_x) {
        const double want = closed(std::min(x, t), std::max(x, t));
        return verdict(k.null_count() == 1 && std::abs(std::abs(at_x) - std::sqrt(2 / length) * std::abs(std::sin(wave * x))) < 1e-9 && std::abs(v - want) < 1e-9 * (1 + length), std::format("{} for {}", v.real(), want));
    }, g, g.and_then([&](const NumericalGreen& k) { return k.value(x, t); }), g.and_then([&](const NumericalGreen& k) { return k.null_function(0, x); }));
}

auto any_modes() -> const Result<std::vector<SturmLiouvilleMode>>& {
    static const auto modes = sturm_liouville_modes({}, 5);
    return modes;
}

// -u'' + k^2 u with u'(0) = h u(0), u'(1) = -g u(1): the kernel from exponentials, compared relative to its own size, which goes down to exp(-600).
auto small_values(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source{seed};
    const auto between = [&](double low, double high) { return low + (high - low) * (static_cast<double>(source.below(1'000'000)) + 0.5) / 1'000'000.0; };
    const double k = std::exp(between(0.0, std::log(600.0)));
    const double h = between(0.0, 5.0);
    const double g = between(0.0, 5.0);
    const double x = between(0.0, 1.0);
    const double s = between(0.0, 1.0);
    const NumericalProblem problem{.op = {[k](double) { return ComplexDouble{k * k}; }, {}, [](double) { return ComplexDouble{-1.0}; }}, .from = 0, .to = 1, .points = {0, 1}, .conditions = {{.weights = {{-h, 1.0}, {}}}, {.weights = {{}, {g, 1.0}}}}, .breaks = {}};
    const double low = std::min(x, s);
    const double high = std::max(x, s);
    const double left = (1 + h / k) + (1 - h / k) * std::exp(-2 * k * low);
    const double right = (1 + g / k) + (1 - g / k) * std::exp(-2 * k * (1 - high));
    const double want = std::exp(k * (low - high)) * left * right / (2 * k * ((1 + h / k) * (1 + g / k) - (1 - h / k) * (1 - g / k) * std::exp(-2 * k)));
    return NumericalGreen::make(problem)
        .and_then([&](const NumericalGreen& n) { return n.value(x, s); })
        .transform([&](ComplexDouble v) { return std::abs(v / want - 1.0) <= 1e-11 ? fuzz::pass() : fuzz::Verdict{std::format("k = {}: {} and not {} at {}, {}", k, v.real(), want, x, s)}; })
        .value_or(fuzz::Verdict{"no kernel"});
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::mapped(fuzz::integers(0, 1'000'000'000), [](std::int64_t v) { return static_cast<std::uint64_t>(v); });
    const auto real_number = fuzz::mixed(fuzz::magnitudes(-2, 1, true), fuzz::any_real(), 0.2);
    // -u'' + c u with u(0) = 0 and u(b) = 0, also for numbers that are no good.
    const auto simple = [](double c, double b) { return NumericalProblem{.op = {[c](double) { return Z{c}; }, {}, [](double) { return Z{-1.0}; }}, .from = 0, .to = b, .points = {0, b}, .conditions = {{.weights = {{1.0}, {}}}, {.weights = {{}, {1.0}}}}, .breaks = {}}; };
    const auto system = [](double c, double b) { return SystemProblem{.a = [c](double) { return ZMatrix::from_real(1, 1, std::array{c}); }, .dimension = 1, .from = 0, .to = b, .points = {0}, .weights = {ZMatrix::identity(1)}, .breaks = {}}; };
    const auto any = [](const auto& r) { return r.transform([](const auto&) { return true; }); };
    const auto loose = [](double b) { return NumericalProblem{.op = {{}, {}, [](double) { return Z{-1.0}; }}, .from = 0, .to = b, .points = {0, b}, .conditions = {{.weights = {{0.0, 1.0}, {}}}, {.weights = {{}, {0.0, 1.0}}}}, .breaks = {}}; };
    return fuzz::Suite("nimblecas.numerical_green", 40)
        .function("NumericalSystemGreen::make", [=](double c, double b) { return any(NumericalSystemGreen::make(system(c, b))); }, real_number, real_number)
        .function("NumericalSystemGreen::value", [=](double c, double b, double t) { return NumericalSystemGreen::make(system(c, b)).and_then([&](const NumericalSystemGreen& g) { return g.value(t, b / 2); }).transform([](const ZMatrix& m) { return m.column(0); }); }, real_number, real_number, real_number)
        .function("NumericalSystemGreen::solve", [=](double c, double b, double f) { return any(NumericalSystemGreen::make(system(c, b)).and_then([&](const NumericalSystemGreen& g) { return g.solve([f](double) -> Result<ComplexVector> { return ComplexVector{f}; }, {1.0}, {b / 3}); })); }, real_number, real_number, real_number)
        .function("NumericalSystemGreen::panels", [=](double c) { return NumericalSystemGreen::make(system(c, 1.0)).transform([](const NumericalSystemGreen& g) { return g.panels(); }); }, real_number)
        .function("NumericalSystemGreen::condition", [=](double c) { return NumericalSystemGreen::make(system(c, 1.0)).transform([](const NumericalSystemGreen& g) { return g.condition(); }); }, real_number)
        .function("NumericalCurve::at", [=](double c, double t) { return NumericalSystemGreen::make(system(c, 1.0)).and_then([&](const NumericalSystemGreen& g) { return g.solve([](double) -> Result<ComplexVector> { return ComplexVector{1.0}; }, {1.0}); }).and_then([&](const NumericalCurve& y) { return y.at(t); }); }, real_number, fuzz::magnitudes(-3, 1, true))
        .function("sturm_liouville_operator", [=](double a, double b) { return any(sturm_liouville_operator({.a = a, .b = b})); }, real_number, real_number)
        .function("NumericalGreen::make", [=](double c, double b) { return any(NumericalGreen::make(simple(c, b))); }, real_number, real_number)
        .function("NumericalGreen::make_generalized", [=](double b) { return any(NumericalGreen::make_generalized(loose(b))); }, real_number)
        .function("NumericalGreen::value", [=](double c, double x, double s, std::int64_t order) { return NumericalGreen::make(simple(c, 1.0)).and_then([&](const NumericalGreen& g) { return g.value(x, s, static_cast<std::size_t>(order)); }); }, real_number, fuzz::magnitudes(-3, 0, true), fuzz::magnitudes(-3, 0, false), fuzz::integers(0, 2))
        .function("NumericalGreen::solve", [=](double c, double f) { return any(NumericalGreen::make(simple(c, 1.0)).and_then([&](const NumericalGreen& g) { return g.solve([f](double) { return Z{f}; }); })); }, real_number, real_number)
        .function("NumericalGreen::null_function", [=](double b, std::int64_t i, double x) { return NumericalGreen::make_generalized(loose(b)).and_then([&](const NumericalGreen& g) { return g.null_function(static_cast<std::size_t>(i), x); }); }, fuzz::magnitudes(-1, 1, false), fuzz::integers(0, 1), fuzz::magnitudes(-3, 0, true))
        .function("NumericalGreen::adjoint_null_function", [=](double b, std::int64_t i, double x) { return NumericalGreen::make_generalized(loose(b)).and_then([&](const NumericalGreen& g) { return g.adjoint_null_function(static_cast<std::size_t>(i), x); }); }, fuzz::magnitudes(-1, 1, false), fuzz::integers(0, 1), fuzz::magnitudes(-3, 0, true))
        .function("NumericalGreen::condition", [=](double c) { return NumericalGreen::make(simple(c, 1.0)).transform([](const NumericalGreen& g) { return g.condition(); }); }, real_number)
        .function("NumericalGreen::null_count", [=](double b) { return NumericalGreen::make_generalized(loose(b)).transform([](const NumericalGreen& g) { return g.null_count(); }); }, real_number)
        .function("NumericalSolution::at", [=](double c, double x, std::int64_t order) { return NumericalGreen::make(simple(c, 1.0)).and_then([](const NumericalGreen& g) { return g.solve([](double t) { return Z{t}; }); }).and_then([&](const NumericalSolution& u) { return u.at(x, static_cast<std::size_t>(order)); }); }, real_number, fuzz::magnitudes(-3, 0, true), fuzz::integers(0, 2))
        .function("NumericalSolution::defect", [=](double b) { return NumericalGreen::make_generalized(loose(b)).and_then([](const NumericalGreen& g) { return g.solve([](double t) { return Z{t}; }); }).transform([](const NumericalSolution& u) { return u.defect(); }); }, real_number)
        .function("mode_green", [](double lambda, double x, double gap) { return any_modes().and_then([&](const auto& m) { return mode_green(m, lambda, x, 0.5, gap); }).transform([](const ModeSum& s) { return s.value; }); }, real_number, fuzz::magnitudes(-3, 0, true), real_number)
        .law("chosen_solution", chosen_solution, seeds)
        .law("symmetric", symmetric, seeds)
        .law("resonant", resonant, seeds)
        .law("small_values", small_values, seeds)
        .run();
}
