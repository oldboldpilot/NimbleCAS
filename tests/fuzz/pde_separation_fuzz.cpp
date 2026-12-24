// Fuzz tests for nimblecas.pde_separation (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.evalnum;
import nimblecas.special;
import nimblecas.tensor_algebra.zero;
import nimblecas.collocation;
import nimblecas.pde_analysis;
import nimblecas.pde_separation;
import nimblecas.pde_separation.equations;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.symbolic;

using namespace nimblecas;
using std::numbers::pi;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto close(const Result<double>& a, const Result<double>& b, double tolerance) -> bool { return zip_results(a, b).transform(unpacked([&](double x, double y) { return std::abs(x - y) <= tolerance; })).value_or(false); }
auto e(std::string_view s) -> Expr { return parse(s).value_or(Expr::symbol("missing")); }

// The left sides of the two factors, divided by f_i and added, are a multiple of F[f_1 f_2] / (f_1 f_2) that
// does not depend on the functions nor on the constant k1.
auto separation(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto number = [&](std::uint64_t bound) { return static_cast<std::int64_t>(s.below(bound)) + 1; };
    const auto a = number(5);
    const auto b = number(5);
    const auto c = number(5);
    const auto n = s.below(3);
    const auto m = s.below(3);
    const auto g = s.below(3);
    const std::string time = s.chance(0.5) ? "u_t" : "u_tt";
    const auto pde = make_pde(e(std::format("x^{0}*t^{1}*({2}*u_xx + {3}*x^{4}*u_x) - {5}*x^{0}*{6} + t*x^{0}*u", n, m, a, b, g, c, time)), {"x", "t"});
    const auto parts = separate_variables(*pde);
    if (!parts || parts->factors.size() != 2 || parts->constants.size() != 1) {
        return "not separated";
    }
    const auto ratio = [&](const std::string& fx, const std::string& ft, double k) {
        const Bindings at{{"x", 0.7}, {"t", 1.3}, {"k1", k}};
        double sum = 0;
        for (const Pde& factor : parts->factors) {
            const Expr f = e(factor.variables.front() == "x" ? fx : ft);
            sum += pde_residual(factor, f).and_then([&](const Expr& r) { return eval_double(r, at); }).value_or(std::nan("")) / eval_double(f, at).value_or(std::nan(""));
        }
        const Expr u = e(std::format("({})*({})", fx, ft));
        return sum / (pde_residual(*pde, u).and_then([&](const Expr& r) { return eval_double(r, at); }).value_or(std::nan("")) / eval_double(u, at).value_or(std::nan("")));
    };
    const double first = ratio("x^3 + 2", "t^2 + 1", 0.6);
    const double second = ratio("exp(x)", "exp(2*t)", -3);
    return holds(std::isfinite(first) && first != 0 && close(first, second, 1e-8 * std::abs(first)), std::format("{} and {}", first, second));
}
// Orthogonality, the Rayleigh quotient, and a comparison: a larger q gives larger eigenvalues.
auto sturm(std::int64_t q, std::int64_t w, double end, std::int64_t kind) -> fuzz::Verdict {
    SturmLiouville problem{.p = e("1 + x^2"), .q = e(std::format("{}*x", q)), .w = e(std::format("{} + x", w)), .b = end};
    if (kind == 1) {
        problem.left = {0, 1};
    }
    if (kind == 2) {
        problem.right = {1, 2};
    }
    const auto modes = sturm_liouville_modes(problem, 3);
    problem.q = e(std::format("{}*x + 1 + x", q));
    const auto raised = sturm_liouville_modes(problem, 3);
    if (!modes || !raised) {
        return "refused";
    }
    // The three modes and their slopes at the points of Simpson's rule.
    constexpr int points = 2000;
    struct Sample {
        double x;
        double weight;
        std::array<double, 3> value;
        std::array<double, 3> slope;
    };
    const auto at = std::views::iota(0, points + 1) | std::views::transform([&](int k) {
                        // Rounding could pass the end.
                        Sample s{.x = std::min(end, end * k / points),
                                 .weight = (k == 0 || k == points ? 1 : k % 2 == 1 ? 4 : 2) * end / (3 * points)};
                        for (std::size_t i = 0; i < 3; ++i) {
                            s.value.at(i) = evaluate_solution(modes->at(i).function, s.x, 0).transform([](const auto& u) { return u.real(); }).value_or(std::nan(""));
                            s.slope.at(i) = evaluate_solution(modes->at(i).function, s.x, 1).transform([](const auto& u) { return u.real(); }).value_or(std::nan(""));
                        }
                        return s;
                    }) |
                    std::ranges::to<std::vector>();
    for (std::size_t i = 0; i < 3; ++i) {
        // At least by the minimum of (1 + x)/w.
        const double least = std::min(1.0 / static_cast<double>(w), (1 + end) / (static_cast<double>(w) + end));
        if (raised->at(i).value < modes->at(i).value + least - 1e-6) {
            return "comparison";
        }
        for (std::size_t j = 0; j <= i; ++j) {
            double inner = 0;
            double energy = 0;
            for (const Sample& s : at) {
                const double uv = s.value.at(i) * s.value.at(j);
                inner += s.weight * (static_cast<double>(w) + s.x) * uv;
                energy += s.weight * ((1 + s.x * s.x) * s.slope.at(i) * s.slope.at(j) + static_cast<double>(q) * s.x * uv);
            }
            if (!close(inner, i == j ? 1 : 0, 1e-7)) {
                return std::format("orthogonality: {}", inner);
            }
            if (kind != 2 && !close(energy, i == j ? modes->at(i).value : 0, 1e-5 * (1 + std::abs(modes->at(i).value)))) {
                return std::format("energy: {}", energy);
            }
        }
    }
    return fuzz::pass();
}
auto bessel(double nu, std::int64_t k) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(k);
    const auto z = bessel_j_zero(nu, n);
    if (z.has_value() != (nu >= 0 && nu <= 100 && k >= 1)) {
        return "the range";
    }
    if (!z) {
        return fuzz::pass();
    }
    // The zeros of J_nu and J_(nu+1) interlace.
    const auto above = nu + 1 <= 100 ? bessel_j_zero(nu + 1, n) : bessel_j_zero(nu, n + 1);
    const auto next = bessel_j_zero(nu, n + 1);
    const double step = 1e-9 * *z;
    return zip_results(bessel_j(nu, *z - step), bessel_j(nu, *z + step)).transform(unpacked([&](const auto& first, const auto& second) -> fuzz::Verdict { return holds(*z > nu && above && next && *z < *above && *above <= *next && first * second < 0, "a zero"); })).value_or(fuzz::Verdict{"bessel_j gives an error"});
}
// On the span of the modes everything is explicit.
auto boxes(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto d = 1 + s.below(3);
    BoxDomain box;
    std::vector<double> x;
    for (std::uint64_t i = 0; i < d; ++i) {
        const auto end = [&] { return s.chance(0.5) ? BoxEnd::dirichlet : BoxEnd::neumann; };
        const auto left = end();
        const auto right = end();
        box.lengths.push_back(0.5 + static_cast<double>(s.below(4)) / 2);
        box.ends.push_back({left, right});
        x.push_back(box.lengths.back() * static_cast<double>(s.below(11)) / 10);
    }
    constexpr std::size_t n = 3;
    auto series = expand_in_modes(box, [](std::span<const double>) { return 0.0; }, n);
    if (!series) {
        return "refused";
    }
    for (EigenMode& mode : series->modes) {
        mode.coefficient = static_cast<double>(s.below(7)) - 3;
    }
    const auto back = expand_in_modes(box, [&](std::span<const double> y) { return evaluate_modes(*series, y).value_or(std::nan("")); }, n);
    for (const auto& [a, b] : std::views::zip(back->modes, series->modes)) {
        if (!close(a.coefficient, b.coefficient, 1e-11)) {
            return "the coefficients of a series";
        }
    }
    // Two steps are one; the wave equation conserves its energy.
    const auto once = diffuse_modes(*series, 0.3, 0.5);
    const auto twice = diffuse_modes(*series, 0.3, 0.2).and_then([](const EigenSeries& u) { return diffuse_modes(u, 0.3, 0.3); });
    if (!close(evaluate_modes(*once, x), evaluate_modes(*twice, x), 1e-11)) {
        return "diffusion";
    }
    const auto u = oscillate_modes(*series, *series, 1.5, 0.7);
    const auto later = oscillate_modes(*series, *series, 1.5, 0.7 + 1e-5);
    const auto earlier = oscillate_modes(*series, *series, 1.5, 0.7 - 1e-5);
    double before = 0;
    double after = 0;
    for (const auto& [a, b, c, start] : std::views::zip(u->modes, later->modes, earlier->modes, series->modes)) {
        const double rate = (b.coefficient - c.coefficient) / 2e-5;
        before += start.coefficient * start.coefficient * (1 + 2.25 * start.eigenvalue);
        after += rate * rate + 2.25 * a.eigenvalue * a.coefficient * a.coefficient;
    }
    if (!close(before, after, 1e-6 * (1 + before))) {
        return "the energy of a wave";
    }
    // (-Delta + sigma) of the solution is f: by differences in the interior.
    const auto solution = solve_poisson_modes(*series, 1);
    double laplacian = 0;
    std::vector<double> y;
    std::ranges::transform(box.lengths, std::back_inserter(y), [](double length) { return 0.4 * length; });
    const auto centre = evaluate_modes(*solution, y);
    if (!centre) { return "evaluate_modes gives an error"; }
    for (double& v : y) {
        constexpr double h = 1e-3;
        v += h;
        const auto right = evaluate_modes(*solution, y);
        if (!right) { return "evaluate_modes gives an error"; }
        v -= 2 * h;
        const auto evaluate_modes_result = evaluate_modes(*solution, y);
        if (!evaluate_modes_result) { return "evaluate_modes gives an error"; }
        laplacian += (*right - 2 * *centre + *evaluate_modes_result) / (h * h);
        v += h;
    }
    return holds(close(*centre - laplacian, evaluate_modes(*series, y), 2e-2), "Poisson");
}
auto disks(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const DiskDomain disk{.radius = 0.5 + static_cast<double>(s.below(4)) / 2};
    auto series = expand_in_modes(disk, [](std::span<const double>) { return 0.0; }, 2);
    if (!series || series->modes.size() != 6) {
        return "the number of modes";
    }
    for (EigenMode& mode : series->modes) {
        mode.coefficient = static_cast<double>(s.below(7)) - 3;
    }
    const auto back = expand_in_modes(disk, [&](std::span<const double> y) { return evaluate_modes(*series, y).value_or(std::nan("")); }, 2);
    for (const auto& [a, b] : std::views::zip(back->modes, series->modes)) {
        if (!close(a.coefficient, b.coefficient, 1e-11)) {
            return "the coefficients of a series";
        }
    }
    const double angle = static_cast<double>(s.below(12)) / 2;
    const std::array rim{disk.radius * (1 - 1e-12) * std::cos(angle), disk.radius * (1 - 1e-12) * std::sin(angle)};
    return holds(close(evaluate_modes(*series, rim), 0, 1e-9) && !evaluate_modes(*series, std::array{disk.radius, disk.radius}), "the rim");
}
auto harmonic(std::int64_t m, double r, double theta, double shift) -> fuzz::Verdict {
    const auto k = static_cast<double>(m);
    const double radius = 2;
    const auto u = disk_harmonic([&](double s) { return std::cos(k * s + shift) + 1; }, radius, r, theta);
    const double c = std::cos(theta);
    const auto v = ball_harmonic([&](double x) { return assoc_legendre_p(static_cast<int>(m), 0, x).value_or(std::nan("")) - shift; }, radius, r, c);
    if (r >= radius) {
        return holds(!u && !v, "outside");
    }
    const double power = std::pow(r / radius, k);
    if (r > 1.95) {  // near the circle the rule may be refused, but not wrong
        return holds((!u || close(*u, power * std::cos(k * theta + shift) + 1, 1e-9)) && (!v || close(*v, power * assoc_legendre_p(static_cast<int>(m), 0, c).value_or(std::nan("")) - shift, 1e-9)),
                     "near the circle");
    }
    return assoc_legendre_p(static_cast<int>(m), 0, c).transform([&](const auto& value) -> fuzz::Verdict { return holds(u && close(*u, power * std::cos(k * theta + shift) + 1, 1e-10) && v &&
                     close(*v, power * value - shift, 1e-10),
                 "a harmonic function"); }).value_or(fuzz::Verdict{"assoc_legendre_p gives an error"});
}
auto hostile(double a, double b, const Expr& f, const Expr& g) -> fuzz::Verdict {
    const auto one = [](std::span<const double>) { return 1.0; };
    const auto finite = [](const Result<double>& r) { return !r || std::isfinite(*r); };
    const EigenSeries odd{.domain = BoxDomain{.lengths = {a}, .ends = {}}, .modes = {EigenMode{.eigenvalue = b, .coefficient = a}}};
    const EigenSeries plain{.domain = BoxDomain{.lengths = {1}, .ends = {{}}}, .modes = {EigenMode{.eigenvalue = b, .coefficient = a}}};
    (void)separate_variables(Pde{.equation = f.add(e("u_x*x + u_y")), .variables = {"x", "y"}});
    (void)sturm_liouville_modes({.p = e("1"), .q = f, .w = g, .a = 0, .b = 1}, 1);
    const auto all_finite = [](const Result<EigenSeries>& s) { return !s || std::ranges::all_of(s->modes, [](const EigenMode& m) { return std::isfinite(m.coefficient); }); };
    return holds(!expand_in_modes(BoxDomain{}, one, 2) && !expand_in_modes(DiskDomain{.radius = -1}, one, 2) && !expand_in_modes(DiskDomain{}, one, 41) &&
                     !evaluate_modes(odd, std::array{0.0}) && !diffuse_modes(odd, 1, 1) && !solve_poisson_modes(odd, a) && finite(evaluate_modes(plain, std::array{0.5})) &&
                     all_finite(diffuse_modes(plain, a, b)) && all_finite(solve_poisson_modes(plain, a)) && all_finite(oscillate_modes(plain, plain, a, b)) &&
                     finite(disk_harmonic([&](double) { return a; }, b, a, b)) && finite(ball_harmonic([&](double) { return b; }, a, b, 0.1)) &&
                     !sturm_liouville_modes({.a = a, .b = a}, 1),
                 "a malformed argument");
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    using fuzz::reals;
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    const auto doubles = fuzz::Arbitrary<double>::make();
    return fuzz::Suite("fuzz: nimblecas.pde_separation", 60)
        .function("separate_variables", separation, seeds)
        .function("sturm_liouville_modes", sturm, integers(-5, 5), integers(1, 4), reals(0.5, 2), integers(0, 2))
        .function("bessel_j_zero", bessel, reals(-1, 101), integers(0, 60))
        .function("expand_in_modes", boxes, seeds)
        .function("evaluate_modes", disks, seeds)
        .function("diffuse_modes", boxes, seeds)
        .function("oscillate_modes", boxes, seeds)
        .function("solve_poisson_modes", boxes, seeds)
        .function("disk_harmonic", harmonic, integers(0, 9), reals(0, 2.2), reals(-4, 4), reals(-2, 2))
        .function("ball_harmonic", harmonic, integers(0, 9), reals(0, 2.2), reals(-4, 4), reals(-2, 2))
        .law("any argument", hostile, doubles, doubles, fuzz::expressions(3), fuzz::expressions(3))
        .run();
}
