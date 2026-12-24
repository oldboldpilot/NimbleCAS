// Fuzz tests for nimblecas.fractional (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.fractional;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.rational;
import nimblecas.ratpoly.rational;

using namespace nimblecas;

namespace nimblecas::fuzz {

template <>
struct Arbitrary<MittagLefflerOrder> {
    static auto make() -> Domain<MittagLefflerOrder> {
        return mapped(complex_of(mixed(reals(0.01, 6.0), any_real(), 0.05),
                                 mixed(reals(-10.0, 20.0), any_real(), 0.05)),
                      [](std::complex<double> z) {
                          return MittagLefflerOrder{.alpha = z.real(), .beta = z.imag()};
                      });
    }
};

}  // namespace nimblecas::fuzz

namespace {

using fuzz::Domain;
using fuzz::Verdict;

auto holds(bool condition, std::string_view what) -> Verdict {
    return condition ? fuzz::pass() : Verdict{std::string{what}};
}

auto q(std::int64_t n, std::int64_t d = 1) -> Rational { return Rational::make(n, d).value_or(Rational::from_int(-987654321)); }

auto to_double(const Rational& r) -> double {
    return static_cast<double>(r.numerator()) / static_cast<double>(r.denominator());
}

// Orders from 0 to 3 in halves, thirds, quarters and fifths.
auto orders() -> Domain<Rational> {
    return fuzz::mapped(fuzz::integers(0, 179), [](std::int64_t k) {
        const std::int64_t d = 1 + k % 5;
        return q(k / 5 % (3 * d + 1), d);
    });
}

// Sums of up to four powers with exponents above -1.
auto terms() -> Domain<std::vector<PowerTerm>> {
    const auto term = fuzz::mapped(fuzz::integers(0, 100'000), [](std::int64_t k) {
        const std::int64_t d = 1 + k % 4;
        const std::int64_t p = k / 4 % (7 * d) - (d - 1);
        const std::int64_t c = k / 128 % 19 - 9;
        return PowerTerm{q(c, 1 + k / 2432 % 5), q(p, d)};
    });
    auto domain = fuzz::vectors_of(term, 0, 4);
    return domain;
}

struct Terms {
    std::vector<PowerTerm> list;

    [[nodiscard]] auto sum() const -> PowerSum { return PowerSum::make(list).value_or(PowerSum{}); }
    [[nodiscard]] auto to_string() const -> std::string { return sum().to_string(); }
};

auto sums() -> Domain<Terms> {
    return fuzz::mapped(terms(), [](std::vector<PowerTerm> v) { return Terms{std::move(v)}; });
}

auto same(const Result<PowerSum>& a, const Result<PowerSum>& b) -> Verdict {
    if (!a || !b) {
        const auto error = a ? b.error() : a.error();
        return error == MathError::overflow ? fuzz::skip()
                                            : Verdict{std::string{to_string_view(error)}};
    }
    if (*a == *b) {
        return fuzz::pass();
    }
    // A ratio too large to reduce leaves two forms of one value.
    const bool unreduced = std::ranges::any_of(
        std::array{*a, *b}, [](const PowerSum& s) {
            return std::ranges::any_of(s.terms(), [](const FractionalTerm& t) {
                return t.gamma && (to_double(t.gamma->numerator) > 1.0 ||
                                   to_double(t.gamma->denominator) > 1.0);
            });
        });
    if (unreduced) {
        return fuzz::agree(a->evaluate(1.0), b->evaluate(1.0), 1e-12);
    }
    return std::format("{} != {}", a->to_string(), b->to_string());
}

auto semigroup(const Terms& s, const Rational& a, const Rational& b) -> Verdict {
    const auto total = a.add(b);
    if (!total) { return "add gives an error"; }
    return same(s.sum().integral(b).and_then([&](const PowerSum& i) { return i.integral(a); }),
                s.sum().integral(*total));
}

auto inverse(const Terms& s, const Rational& a) -> Verdict {
    return same(s.sum().integral(a).and_then([&](const PowerSum& i) { return i.derivative(a); }),
                s.sum());
}

// The Caputo derivative also inverts the integral, where it is defined and no power of I^a s is
// one it annihilates.
auto caputo_inverse(const Terms& s, const Rational& a) -> Verdict {
    const std::int64_t n = (a.numerator() + a.denominator() - 1) / a.denominator();
    const auto raised = s.sum().integral(a);
    if (!raised || std::ranges::any_of(raised->terms(), [n](const FractionalTerm& t) {
            return t.exponent.numerator() <= (n - 1) * t.exponent.denominator();
        })) {
        return fuzz::skip();
    }
    return same(raised->caputo(a), s.sum());
}

// At integer order the rule is d/dx x^p = p x^(p-1), n times.
auto integer_order(const Terms& s, std::int64_t n) -> Verdict {
    std::vector<PowerTerm> expected;
    for (const PowerTerm& t : s.list) {
        auto c = t.coefficient;
        auto p = t.exponent;
        for (std::int64_t k = 0; k < n; ++k) {
            const auto multiply_result = c.multiply(p);
            if (!multiply_result) { return "multiply gives an error"; }
            c = *multiply_result;
            const auto subtract_result = p.subtract(q(1));
            if (!subtract_result) { return "subtract gives an error"; }
            p = *subtract_result;
        }
        expected.push_back({c, p});
    }
    return same(s.sum().derivative(q(n)), PowerSum::make(expected));
}

auto linearity(const Terms& s, const Terms& u, const Rational& a, const Rational& c) -> Verdict {
    const auto left = s.sum().add(u.sum()).and_then(
        [&](const PowerSum& v) { return v.derivative(a); });
    const auto right = s.sum().derivative(a).and_then([&](const PowerSum& v) {
        return u.sum().derivative(a).and_then([&](const PowerSum& w) { return v.add(w); });
    });
    if (const auto verdict = same(left, right)) {
        return verdict;
    }
    return same(
        s.sum().scale(c).and_then([&](const PowerSum& v) { return v.integral(a); }),
        s.sum().integral(a).and_then([&](const PowerSum& v) { return v.scale(c); }));
}

// The exact values against std::tgamma and std::pow.
auto evaluation(const Terms& s, const Rational& a, double x) -> Verdict {
    const auto integral = s.sum().integral(a);
    if (!integral) {
        return fuzz::skip();
    }
    const auto value = integral->evaluate(x);
    if (!value) {
        return value == std::unexpected(MathError::not_converged) ? fuzz::skip()
                                                         : Verdict{"evaluate failed"};
    }
    double expected = 0.0;
    double scale = 0.0;
    for (const FractionalTerm& t : s.sum().terms()) {
        const double p = to_double(t.exponent);
        const double order = to_double(a);
        const double term = to_double(t.coefficient) * std::tgamma(p + 1.0) /
                            std::tgamma(p + order + 1.0) * std::pow(x, p + order);
        expected += term;
        scale += std::abs(term);
    }
    return holds(std::abs(*value - expected) <= 1e-12 * scale,
                 std::format("{} instead of {}", *value, expected));
}

// The exact integral against product integration of the sum itself.
auto quadrature(const Terms& s, const Rational& a) -> Verdict {
    // Smooth summands only: exponent 0 or at least 2.
    if (a.is_zero() || std::ranges::any_of(s.sum().terms(), [](const FractionalTerm& t) {
            const double p = to_double(t.exponent);
            return p != 0.0 && p < 2.0;
        })) {
        return fuzz::skip();
    }
    const auto exact = s.sum().integral(a).and_then(
        [](const PowerSum& i) { return i.evaluate(1.0); });
    const PowerSum f = s.sum();
    const auto numeric = product_integral(
        [&](double x) { return f.evaluate(x).value_or(std::nan("")); }, to_double(a),
        Interval{1.0, 400});
    if (!exact || !numeric) {
        return fuzz::skip();
    }
    double scale = 1e-12;
    for (const PowerTerm& t : s.list) {
        scale += std::abs(to_double(t.coefficient));
    }
    return holds(std::abs(*exact - *numeric) <= 1e-4 * scale,
                 std::format("{} instead of {}", *numeric, *exact));
}

// --- Mittag-Leffler ----------------------------------------------------------

auto ml(double alpha, double beta, double x) -> Result<double> {
    return mittag_leffler({.alpha = alpha, .beta = beta}, x);
}

// Real arguments of both signs and several sizes.
auto arguments() -> Domain<double> {
    return fuzz::mixed(fuzz::reals(-30.0, 30.0), fuzz::magnitudes(-3.0, 6.0, true), 0.3);
}

auto exponential(double x) -> Verdict {
    if (std::abs(x) > 600.0) {
        return fuzz::skip();
    }
    const Result<double> expected = std::exp(x);
    if (const auto v = fuzz::agree(ml(1.0, 1.0, x), expected, 1e-13)) {
        return v;
    }
    // The general method, a hair away from the special case. For x < 0 the change with alpha
    // decays only like 1/|x|, so it is compared on an absolute scale.
    return fuzz::agree(ml(1.0 + 1e-13, 1.0, x), expected, 1e-9, std::max(*expected, 1e-3));
}

auto cosine(double x) -> Verdict {
    const double z = x * x;
    const Result<double> c = std::cos(std::sqrt(z));
    return fuzz::agree(ml(2.0, 1.0, -z), c, 1e-9);
}

auto sine(double x) -> Verdict {
    const double r = std::abs(x);
    if (r == 0.0) {
        return fuzz::skip();
    }
    const Result<double> s = std::sin(r) / r;
    return fuzz::agree(ml(2.0, 2.0, -(r * r)), s, 1e-9);
}

auto error_function(double x) -> Verdict {
    // E_{1/2,1}(-x) = e^(x^2) erfc(x); the square is corrected for its rounding.
    const double r = std::abs(x);
    if (r > 25.0) {
        return fuzz::skip();
    }
    const double square = r * r;
    const Result<double> expected =
        std::exp(square) * (1.0 + std::fma(r, r, -square)) * std::erfc(r);
    return fuzz::agree(ml(0.5, 1.0, -r), expected, 1e-11);
}

// E_{a,b}(x) = 1/Gamma(b) + x E_{a,a+b}(x).
auto recurrence(MittagLefflerOrder order, double x) -> Verdict {
    const auto [a, b] = order;
    // a + b must be exact, or the two sides are different functions.
    if ((a + b) - b != a || (a + b) - a != b || !(b > 0.0 || b != std::floor(b))) {
        return fuzz::skip();
    }
    const auto left = ml(a, b, x);
    const auto shifted = ml(a, a + b, x);
    if (!left || !shifted) {
        return fuzz::skip();
    }
    const double first = 1.0 / std::tgamma(b);
    const double second = x * *shifted;
    const double scale = std::max({std::abs(first), std::abs(second), std::abs(*left)});
    return holds(std::abs(*left - (first + second)) <= 1e-9 * scale,
                 std::format("{} instead of {}", *left, first + second));
}

// E_{2a,b}(x^2) = (E_{a,b}(x) + E_{a,b}(-x)) / 2.
auto duplication(MittagLefflerOrder order, double x) -> Verdict {
    const double z = x * x;
    const double r = std::sqrt(z);
    const auto even = ml(2.0 * order.alpha, order.beta, z);
    const auto plus = ml(order.alpha, order.beta, r);
    const auto minus = ml(order.alpha, order.beta, -r);
    if (!even || !plus || !minus) {
        return fuzz::skip();
    }
    const double scale = std::max({std::abs(*plus), std::abs(*minus), std::abs(*even)});
    return holds(std::abs(*even - (*plus + *minus) / 2.0) <= 1e-9 * scale,
                 std::format("{} instead of {}", *even, (*plus + *minus) / 2.0));
}

// --- Operators ---------------------------------------------------------------

auto samples() -> Domain<std::vector<double>> {
    return fuzz::vectors_of(fuzz::reals(-10.0, 10.0), 4, 20);
}

auto integer_operators(const std::vector<double>& v, double h) -> Verdict {
    const UniformSamples f{v, h};
    auto last = v.rbegin();
    const double a = *last++;
    const double b = *last;
    double trapezoid = 0.0;
    double size = 0.0;
    for (const auto [x, y] : v | std::views::adjacent<2>) {
        trapezoid += (x + y) * h / 2.0;
        size += (std::abs(x) + std::abs(y)) * h / 2.0;
    }
    const Result<double> slope = (a - b) / h;
    if (const auto verdict = fuzz::agree(grunwald_letnikov(f, 1.0), slope, 1e-12, 10.0 / h)) {
        return verdict;
    }
    if (const auto verdict = fuzz::agree(product_integral(f, 1.0),
                                         Result<double>{trapezoid}, 1e-12, size + 1e-300)) {
        return verdict;
    }
    return fuzz::agree(caputo_l1(f, 1.0 - 1e-10), slope, 1e-7, 100.0 / h);
}

// The derivative of a linear function is exact for L1; L2 annihilates it.
auto linear_functions(double c0, double c1, double alpha) -> Verdict {
    const auto f = [=](double t) { return c0 + c1 * t; };
    const double size = std::abs(c0) + std::abs(c1) + 1.0;
    const Result<double> expected = c1 / std::tgamma(2.0 - alpha);
    if (const auto v = fuzz::agree(caputo_l1(f, alpha, {1.0, 32}), expected, 1e-11, size)) {
        return v;
    }
    return fuzz::agree(caputo_l2(f, 1.0 + alpha, {1.0, 32}), Result<double>{0.0}, 1e-9, size);
}

// --- Initial value problems --------------------------------------------------

struct Problem {
    LinearFractionalIvp ivp;

    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("{{{}, {}, {}, {}, {}}}", ivp.alpha.to_string(), ivp.lambda.to_string(),
                           ivp.forcing.to_string(), ivp.y0.to_string(), ivp.y1.to_string());
    }
};

auto problems() -> Domain<Problem> {
    return fuzz::mapped(fuzz::integers(0, 10'000'000), [](std::int64_t k) {
        const std::int64_t d = 1 + k % 4;
        const Rational alpha = q(1 + k / 4 % (2 * d), d);
        const Rational lambda = q(k / 32 % 9 - 4, 1 + k / 288 % 3);
        const Rational forcing = q(k / 864 % 7 - 3);
        const Rational y0 = q(k / 6048 % 7 - 3);
        const Rational y1 = alpha.numerator() > alpha.denominator() ? q(k / 42336 % 5 - 2) : q(0);
        return Problem{{alpha, lambda, forcing, y0, y1}};
    });
}

auto series_solves(const Problem& p, std::int64_t n) -> Verdict {
    const auto longer = linear_series(p.ivp, static_cast<std::size_t>(n));
    const auto shorter = linear_series(p.ivp, static_cast<std::size_t>(n - 1));
    if (!longer || !shorter) {
        return fuzz::skip();
    }
    const std::array forcing{PowerTerm{p.ivp.forcing, Rational{}}};
    const auto right = shorter->scale(p.ivp.lambda).and_then([&](const PowerSum& s) {
        return PowerSum::make(forcing).and_then([&](const PowerSum& c) { return s.add(c); });
    });
    return same(longer->caputo(p.ivp.alpha), right);
}

auto series_value(const Problem& p, double t) -> Verdict {
    // Eight powers at t <= 1/8 with |lambda| <= 4.
    if (to_double(p.ivp.alpha) < 1.0) {
        return fuzz::skip();
    }
    const auto series = linear_series(p.ivp, 12);
    if (!series) {
        return fuzz::skip();
    }
    return fuzz::agree(series->evaluate(t), linear_solution(p.ivp, t), 1e-9, 10.0);
}

auto predictor_corrector(const Problem& p) -> Verdict {
    const double alpha = to_double(p.ivp.alpha);
    FractionalIvp problem{.alpha = alpha, .initial = {to_double(p.ivp.y0)}, .t_end = 0.5,
                          .steps = 400};
    if (alpha > 1.0) {
        problem.initial.push_back(to_double(p.ivp.y1));
    }
    const double lambda = to_double(p.ivp.lambda);
    const double forcing = to_double(p.ivp.forcing);
    const auto solved = solve_fractional_ivp(
        [=](double, double y) { return lambda * y + forcing; }, problem);
    const auto exact = linear_solution(p.ivp, 0.5);
    if (!solved || !exact) {
        return fuzz::skip();
    }
    // Below alpha = 1/2 the solution is too rough at 0 for a useful bound.
    const double tolerance = alpha < 0.5 ? 0.2 : alpha < 1.0 ? 0.02 : 1e-3;
    return holds(std::abs(solved->values.back() - *exact) <= tolerance * (1.0 + std::abs(*exact)),
                 std::format("{} instead of {}", solved->values.back(), *exact));
}

// --- The contract of the functions that take a function or a span -------------

auto numeric_operator(int which, const std::vector<double>& v, double step, double alpha)
    -> Result<double> {
    const UniformSamples f{v, step};
    switch (which) {
        case 0: return grunwald_letnikov(f, alpha);
        case 1: return product_integral(f, alpha);
        case 2: return caputo_l1(f, alpha);
        default: return caputo_l2(f, alpha);
    }
}

auto numeric_operator_of_function(int which, double c, double end, std::int64_t steps,
                                  double alpha) -> Result<double> {
    const std::function<double(double)> f = [c](double t) { return std::sin(c * t) + c; };
    const Interval i{end, static_cast<std::size_t>(std::max<std::int64_t>(steps, 0))};
    switch (which) {
        case 0: return grunwald_letnikov(f, alpha, i);
        case 1: return product_integral(f, alpha, i);
        case 2: return caputo_l1(f, alpha, i);
        default: return caputo_l2(f, alpha, i);
    }
}

}  // namespace

auto main() -> int {
    const auto anything = fuzz::any_real();
    const auto steps_any = fuzz::mixed(
        fuzz::integers(-1, 60), fuzz::one_of(std::vector<std::int64_t>{2'000'000, 1'000'001}),
        0.02);
    const auto order_any = fuzz::mixed(fuzz::reals(0.0, 3.0), fuzz::any_real(), 0.2);
    const auto positive = fuzz::mixed(fuzz::magnitudes(-3.0, 3.0), fuzz::any_real(), 0.2);
    const auto operators = fuzz::integers(0, 3);
    const auto which = fuzz::mapped(operators, [](std::int64_t k) { return static_cast<int>(k); });
    const auto points = fuzz::mixed(fuzz::reals(0.0, 5.0), fuzz::any_real(), 0.2);

    return fuzz::Suite("fuzz: nimblecas.fractional")
        .function("mittag_leffler", mittag_leffler, fuzz::Arbitrary<MittagLefflerOrder>::make(),
                  fuzz::mixed(arguments(), anything, 0.15))
        .function(
            "mittag_leffler_estimate",
            [](MittagLefflerOrder o, double x) {
                return mittag_leffler_estimate(o, x).transform(
                    [](const MittagLefflerValue& v) { return std::pair{v.value, v.error}; });
            },
            fuzz::Arbitrary<MittagLefflerOrder>::make(), fuzz::mixed(arguments(), anything, 0.15))
        .function("grunwald_letnikov",
                  [](int w, const std::vector<double>& v, double h, double a) {
                      return numeric_operator(w, v, h, a);
                  },
                  which, fuzz::Arbitrary<std::vector<double>>::make(), positive, order_any)
        .function("product_integral", numeric_operator_of_function, which, anything, positive,
                  steps_any, order_any)
        .excluded("caputo_l1", "drawn through the two tests above, operator 2")
        .excluded("caputo_l2", "drawn through the two tests above, operator 3")
        .function(
            "solve_fractional_ivp",
            [](double alpha, double y0, double t_end, std::int64_t steps) {
                FractionalIvp p{.alpha = alpha, .initial = {y0}, .t_end = t_end,
                                .steps = static_cast<std::size_t>(
                                    std::max<std::int64_t>(steps, 0))};
                if (alpha > 1.0) {
                    p.initial.push_back(y0);
                }
                return solve_fractional_ivp(
                           [](double t, double y) { return t - y * y; }, p)
                    .transform([](const FractionalSolution& s) { return s.values; });
            },
            order_any, anything, positive, steps_any)
        .function("linear_solution",
                  [](const Problem& p, double t) { return linear_solution(p.ivp, t); },
                  problems(), points)
        .function(
            "linear_series",
            [](const Problem& p, std::int64_t n, double t) {
                return linear_series(p.ivp, static_cast<std::size_t>(std::max<std::int64_t>(n, 0)))
                    .and_then([t](const PowerSum& s) { return s.evaluate(t); });
            },
            problems(), fuzz::integers(-1, 30), points)
        // PowerSum: make, terms, is_zero, evaluate and to_string on any sum.
        .function(
            "evaluate",
            [](const Terms& s, const Rational& a, double x) {
                const PowerSum sum = s.sum();
                const auto caputo = sum.caputo(a);
                const std::size_t shown = sum.to_string().size() + sum.terms().size() +
                                          (sum.is_zero() ? 1 : 0);
                return (caputo ? *caputo : sum).evaluate(x).transform(
                    [shown](double v) { return std::pair{v, shown}; });
            },
            sums(), fuzz::rationals(), points)
        .function(
            "integral",
            [](const Terms& s, const Rational& a) {
                return s.sum().integral(a).and_then(
                    [](const PowerSum& i) { return i.evaluate(1.5); });
            },
            sums(), fuzz::rationals())
        .law("semigroup", semigroup, sums(), orders(), orders())
        .law("derivative_inverts_integral", inverse, sums(), orders())
        .law("caputo_inverts_integral", caputo_inverse, sums(), orders())
        .law("integer_order", integer_order, sums(), fuzz::integers(0, 4))
        .law("linearity", linearity, sums(), sums(), orders(), fuzz::small_rationals())
        .law("evaluation", evaluation, sums(), orders(), fuzz::magnitudes(-2.0, 2.0))
        .law("quadrature", quadrature, sums(), orders())
        .law("exponential", exponential, arguments())
        .law("cosine", cosine, fuzz::mixed(fuzz::reals(0.0, 30.0), fuzz::reals(30.0, 600.0), 0.4))
        .law("sine", sine, fuzz::mixed(fuzz::reals(0.0, 30.0), fuzz::reals(30.0, 600.0), 0.4))
        .law("error_function", error_function, fuzz::reals(0.0, 25.0))
        .law("recurrence", recurrence, fuzz::Arbitrary<MittagLefflerOrder>::make(), arguments())
        .law("duplication", duplication, fuzz::Arbitrary<MittagLefflerOrder>::make(),
             fuzz::reals(0.0, 8.0))
        .law("integer_operators", integer_operators, samples(), fuzz::magnitudes(-2.0, 1.0))
        .law("linear_functions", linear_functions, fuzz::reals(-5.0, 5.0),
             fuzz::reals(-5.0, 5.0), fuzz::reals(0.01, 0.99))
        .law("series_solves_the_equation", series_solves, problems(), fuzz::integers(2, 8))
        .law("series_value", series_value, problems(), fuzz::reals(0.0, 0.125))
        .law("predictor_corrector", predictor_corrector, problems())
        .run();
}
