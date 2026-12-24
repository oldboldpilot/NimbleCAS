// Tests for nimblecas.contour_integrals: the integrals are those of Brown and Churchill, Complex
// Variables, chapter 7, and of Ahlfors, Complex Analysis, 5.3; each has a closed form that follows by
// hand. The zero counts follow from the roots.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.quadrature;
import nimblecas.reader;
import nimblecas.expr_operators;
import nimblecas.complex_expressions;
import nimblecas.contour_integrals;
import nimblecas.testing;

using namespace nimblecas;
using std::numbers::pi;
using testing::TestContext;
using testing::TestSuite;

namespace {

using C = std::complex<double>;

auto read(std::string_view text) -> Expr { return parse(text).value_or(Expr::symbol("unreadable")); }
auto is_same(const Result<Expr>& e, std::string_view want) -> bool {
    const auto d = e ? cartesian_form(*e - read(want)) : make_error<Expr>(MathError::undefined_value);
    return d && vanishes(*d);
}
auto near(C a, C b, double tolerance = 1e-10) -> bool { return std::abs(a - b) <= tolerance; }
constexpr auto refused = std::unexpected(MathError::domain_error);

auto shapes(TestContext& t) -> void {
    t.with(Contour::circle({1.0, 0.0}, 2.0), "circle gives a value", [&](const auto& circle) {
        t.expect(circle.is_closed() && std::abs(circle.length() - 4 * pi) < 1e-12, "a circle");
        t.expect(winding_about(circle, {0.0, 0.0}) == 1 && winding_about(circle, {3.5, 0.0}) == 0, "in and out");
        t.expect(winding_about(circle.reversed(), {0.0, 1.0}) == -1, "reversed");
        t.expect(winding_about(circle, {3.0, 0.0}) == refused, "on the circle");
        t.expect_that(Contour::arc(0.0, 1.0, 0.4, 6 * pi), [&](const auto& value) { return winding_about(value, {0.2, 0.3}) == 3; }, "three turns");
        const std::vector<C> corners{{0, 0}, {2, 0}, {2, 2}, {0, 2}};
        t.with(Contour::polygon(corners), "polygon gives a value", [&](const auto& square) {
            t.expect(square.length() == 8.0 && winding_about(square, {1.0, 1.0}) == 1 && winding_about(square, {1.0, 0.0}) == refused, "a square");
        });
        // A pentagram winds twice round its middle.
        std::vector<C> star;
        for (int k = 0; k < 5; ++k) {
            star.push_back(std::polar(1.0, 4 * pi * k / 5));
        }
        t.with(Contour::polygon(star), "polygon gives a value", [&](const auto& pentagram) {
            t.expect(winding_about(pentagram, 0.0) == 2 && winding_about(pentagram, std::polar(0.6, 0.0)) == 1, "a pentagram");
        });
        t.with(Contour::upper_semicircle(3.0), "upper_semicircle gives a value", [&](const auto& top) {
            t.expect(winding_about(top, {0.0, 1.0}) == 1 && winding_about(top, {0.0, -1.0}) == 0, "a half disc");
        });
        t.with(Contour::keyhole(0.1, 5.0, 0.2), "keyhole gives a value", [&](const auto& key) {
            t.expect(key.is_closed() && key.pieces().size() == 4 && winding_about(key, -1.0) == 1 && winding_about(key, 1.0) == 0 && winding_about(key, 0.0) == 0,
                     "a keyhole");
        });
        t.expect(!Contour::circle(0.0, 0.0) && !Contour::line(1.0, 1.0) && !Contour::keyhole(2.0, 1.0, 0.1) && !Contour::polygon(std::span(corners).first(2)),
                 "bad shapes");
    });
    t.with(Contour::line(0.0, 1.0), "line gives a value", [&](const auto& open) {
        t.expect(!open.is_closed() && winding_about(open, {5.0, 0.0}) == refused, "an open path");
        t.expect_that(zip_results(Contour::line(2.0, 3.0), Contour::line(1.0, C{1.0, 1.0})), [&](const auto& made) {
            const auto& [first, second] = made;
            return !open.then(first) && open.then(second).has_value();
        }, "chains");
    });
}

auto numerical(TestContext& t) -> void {
    t.with(Contour::circle(0.0, 2.0), "circle gives a value", [&](const auto& value) {
        const auto one_over = integrate_along([](C z) { return 1.0 / z; }, value);
        t.expect(one_over && near(one_over->value, {0.0, 2 * pi}) && one_over->error < 1e-8, "1/z");
    });
    // An open path: the difference of the antiderivative z^3/3.
    t.with(Contour::line(0.0, {1.0, 1.0}), "line gives a value", [&](const auto& value) {
        const auto open = integrate_along([](C z) { return z * z; }, value);
        t.expect(open && near(open->value, C{-2.0, 2.0} / 3.0), "z^2 from 0 to 1 + i");
    });
    t.with(Contour::circle(0.0, 1.0), "circle gives a value", [&](const auto& value) {
        const auto conj = integrate_along([](C z) { return std::conj(z); }, value);
        t.expect(conj && near(conj->value, {0.0, 2 * pi}), "twice the area");
    });
    const auto gamma = numerical_laurent([](C z) { return std::exp(1.0 / z); }, 0.0, 1.0, -3, 1);
    t.expect(gamma && near(gamma->coefficients.at(0), 1.0 / 6) && near(gamma->coefficients.at(2), 1.0) && near(gamma->coefficients.at(3), 1.0) && near(gamma->coefficients.at(4), 0.0),
             "exp(1/z)");
    t.expect(!numerical_laurent([](C z) { return std::sqrt(z); }, 0.0, 1.0, -1, 0), "a cut on the circle");
    t.expect(numerical_laurent([](C z) { return z; }, 0.0, 1.0, 1, 0).transform([](const auto&) { return 0; }) == refused, "from > to");
}

auto counting(TestContext& t) -> void {
    t.with(Contour::circle(0.0, 1.5), "circle gives a value", [&](const auto& disc) {
        t.expect(zeros_minus_poles([](C z) { return z * z * (z - 1.0) / (z + C{0.0, 1.0}); }, disc) == 2, "3 zeros, 1 pole");
        t.expect(zeros_minus_poles([](C z) { return std::exp(z); }, disc) == 0, "exp");
        t.expect_that(Contour::circle(0.0, 10.5), [&](const auto& value) { return zeros_minus_poles([](C z) { return std::sin(pi * z); }, value) == 21; }, "sin(pi z)");
        t.expect(zeros_minus_poles([](C z) { return std::pow(z, 40) - 1.0; }, disc) == 40, "z^40 - 1");
        t.expect(zeros_minus_poles([](C z) { return z - 1.5; }, disc) == refused, "a zero on the circle");
    });
    // z^4 + 6 z + 3 has one zero in |z| < 1 and four in |z| < 2 (Rouche).
    t.with(Contour::circle(0.0, 1.0), "circle gives a value", [&](const auto& value) {
        const auto one = rouche_test([](C z) { return 6.0 * z; }, [](C z) { return (z * z * z * z) + 3.0; }, value);
        t.expect(one && one->margin > 0.3 && one->margin < 0.34 && one->of_f == 1 && one->of_sum == 1, "|z| = 1");
    });
    t.with(Contour::circle(0.0, 1.0), "circle gives a value", [&](const auto& value) {
        const auto no = rouche_test([](C z) { return z; }, [](C) { return C{3.0, 0.0}; }, value);
        t.expect(no && no->margin < 0.0 && no->of_f == 1 && no->of_sum == 0, "the condition fails");
    });
    const auto poly = [](std::vector<std::int64_t> c) {
        std::vector<BigRational> q;
        std::ranges::transform(c, std::back_inserter(q), [](std::int64_t n) { return BigRational::from_int(n); });
        return BigRationalPoly::from_coeffs(std::move(q));
    };
    // -1 where no term dominates.
    const auto dominated = [](const BigRationalPoly& q, const BigRational& r) {
        return dominated_zero_count(q, r).transform([](const std::optional<std::size_t>& k) { return k ? static_cast<int>(*k) : -1; });
    };
    const auto p = poly({3, 6, 0, 0, 1});
    t.expect(dominated(p, BigRational::from_int(1)) == 1, "exactly: one");
    t.expect(dominated(p, BigRational::from_int(2)) == 4, "exactly: four");
    t.expect_that(BigRational::from_int(2).divide(BigRational::from_int(5)), [&](const auto& value) { return dominated(p, value) == 0; }, "exactly: none");
    t.expect(dominated(poly({1, 1}), BigRational::from_int(1)) == -1, "no term dominates");
    t.expect(dominated(poly({}), BigRational::from_int(1)) == refused, "p = 0");
}

auto theorem(TestContext& t) -> void {
    const auto disc = [](double r) { return Contour::circle(0.0, r); };
    t.expect_that(disc(2.0), [&](const auto& value) { return is_same(residue_theorem(read("(5*z - 2)/(z*(z - 1))"), "z", value), "10*pi*i"); }, "both poles");
    t.expect_that(disc(1.0), [&](const auto& value) { return is_same(residue_theorem(read("exp(1/z)"), "z", value), "2*pi*i"); }, "an essential singularity");
    t.expect_that(disc(2.0), [&](const auto& value) { return is_same(residue_theorem(read("tan(z)"), "z", value), "-4*pi*i"); }, "tan");
    t.expect_that(disc(1.0), [&](const auto& value) { return is_same(residue_theorem(read("1/z"), "z", value.reversed()), "-2*pi*i"); }, "clockwise");
    t.expect_that(disc(1.0), [&](const auto& value) { return is_same(residue_theorem(read("exp(z)"), "z", value), "0"); }, "Cauchy's theorem");
    t.expect_that(disc(1.0), [&](const auto& value) { return residue_theorem(read("1/(z - 1)"), "z", value) == refused; }, "a pole on the contour");
}

auto real_integrals(TestContext& t) -> void {
    const auto line = [](std::string_view f, RealPoles p = RealPoles::refuse) { return real_line_integral(read(f), "x", p); };
    t.expect(is_same(line("1/(1 + x^2)"), "pi"), "1/(1 + x^2)");
    t.expect(is_same(line("1/(1 + x^4)"), "pi*2^(1/2)/2"), "1/(1 + x^4)");
    t.expect(is_same(line("1/(1 + x^6)"), "2*pi/3"), "1/(1 + x^6)");
    t.expect(is_same(line("1/(1 + x^2)^2"), "pi/2"), "a double pole");
    t.expect(is_same(line("(x^2 - x + 2)/(x^4 + 10*x^2 + 9)"), "5*pi/12"), "Ahlfors 5.3, 3");
    t.expect(is_same(line("1/(x^2 + 2*x + 5)"), "pi/2"), "a shifted one");
    t.expect(line("x/(1 + x^2)") == refused && line("1/(x^2 - 1)") == refused && line("exp(x)") == refused, "divergent ones");
    t.expect(is_same(line("1/(x^2 - 1)", RealPoles::principal_value), "0") && is_same(line("1/((x - 1)*(x^2 + 1))", RealPoles::principal_value), "-pi/2"), "principal values");
    t.expect(line("1/x^2", RealPoles::principal_value) == refused, "a double pole on the axis");

    const auto wave = [](std::string_view f, std::string_view a, RealPoles p = RealPoles::refuse) { return fourier_integral(read(f), "x", read(a), p); };
    t.expect(is_same(wave("1/(1 + x^2)", "1"), "pi*exp(-1)"), "cos x/(1 + x^2)");
    t.expect(is_same(wave("x/(1 + x^2)", "1"), "i*pi*exp(-1)"), "x sin x/(1 + x^2)");
    t.expect(is_same(wave("1/(x^2 + 4)", "a"), "pi*exp(-2*a)/2"), "a symbolic frequency");
    t.expect(is_same(wave("1/(1 + x^2)", "-2"), "pi*exp(-2)"), "a negative frequency");
    t.expect(is_same(wave("1/x", "1", RealPoles::principal_value), "i*pi"), "sin x/x");
    t.expect(wave("1/x", "1") == refused && wave("x^2/(1 + x^2)", "1") == refused && wave("1/(1 + x^2)", "0") == refused, "refused");

    const auto half = [](std::string_view f) { return half_line_integral(read(f), "x"); };
    t.expect(is_same(half("1/(1 + x)^2"), "1"), "1/(1 + x)^2");
    t.expect(is_same(half("1/(1 + x^3)"), "2*pi/(3*3^(1/2))"), "1/(1 + x^3)");
    t.expect(is_same(half("1/((x + 1)*(x + 2))"), "ln(2)"), "ln 2");
    t.expect(half("1/(1 + x)") == refused && half("1/(x*(1 + x)^2)") == refused && half("1/(x - 1)^2") == refused, "divergent on a half line");
    t.expect(is_same(half_line_log_integral(read("1/(1 + x^2)"), "x"), "0"), "ln x/(1 + x^2)");
    t.expect(is_same(half_line_log_integral(read("1/(4 + x^2)"), "x"), "pi*ln(2)/4"), "ln x/(4 + x^2)");
    const auto mellin = [](std::string_view f, std::string_view s) { return mellin_integral(read(f), "x", read(s)); };
    t.expect(is_same(mellin("1/(1 + x)", "1/2"), "pi"), "x^(-1/2)/(1 + x)");
    t.expect(is_same(mellin("1/(1 + x)^2", "4/3"), "2*pi/(3*3^(1/2))"), "x^(1/3)/(1 + x)^2");
    t.expect(is_same(mellin("1/(1 + x^2)", "1/2"), "pi*2^(1/2)/2") && is_same(mellin("1/(1 + x)^2", "1"), "1"), "s = 1/2 and a whole s");
    t.expect(mellin("1/(1 + x)", "3/2") == refused && mellin("1/(1 + x)", "-1/2") == refused, "outside the strip");

    const auto turn = [](std::string_view f) { return full_period_integral(read(f), "x"); };
    t.expect(is_same(turn("1/(2 + cos(x))"), "2*pi/3^(1/2)"), "1/(2 + cos x)");
    t.expect(is_same(turn("cos(3*x)/(5 - 4*cos(x))"), "pi/12"), "cos 3 x/(5 - 4 cos x)");
    t.expect(is_same(turn("sin(x)^2"), "pi") && is_same(turn("sin(x)^3"), "0"), "powers of sin");
    t.expect(turn("1/cos(x)") == refused && turn("x*cos(x)") == refused && turn("cos(x/2)") == refused, "not of that kind");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.contour_integrals")
        .test("shapes", shapes)
        .test("numerical", numerical)
        .test("counting", counting)
        .test("theorem", theorem)
        .test("real_integrals", real_integrals)
        .run();
}
