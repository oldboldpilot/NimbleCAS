// Tests for nimblecas.complex_expressions. The values of the functions are from mpmath 1.3 at 30
// digits; the parts, conjugates and completions are derived by hand (Ahlfors, Complex Analysis, 2.1).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.evalnum;
import nimblecas.expr_operators;
import nimblecas.tensor_algebra.zero;
import nimblecas.complex_expressions;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

using C = std::complex<double>;

auto read(std::string_view text) -> Expr { return parse(text).value_or(Expr::symbol("unreadable")); }
auto value(std::string_view text, C z = {}) -> C {
    return eval_complex(read(text), {{"z", z}}).value_or(C{std::nan(""), 0.0});
}
auto near(C a, C b, double tolerance = 1e-14) -> bool { return std::abs(a - b) <= tolerance * (1.0 + std::abs(b)); }
auto is_same(const Result<Expr>& e, std::string_view want) -> bool { return e && vanishes(*e - read(want)); }

auto values(TestContext& t) -> void {
    const C z{0.3, 0.7};
    const std::vector<std::pair<std::string, C>> table{
        {"sin", {0.37092780393896438, 0.72470269042328546}},     {"cos", {1.1991087510987431, -0.22417681233754294}},
        {"tan", {0.18971709151908692, 0.63983593026318}},        {"cot", {0.42596431635746106, -1.4365984236484848}},
        {"sec", {0.80578927513439335, 0.15064461079938573}},     {"csc", {0.55965328811633302, -1.0934263737988286}},
        {"sinh", {0.23290996731262683, 0.67342555995257893}},    {"cosh", {0.79951899559903476, 0.19617735916146122}},
        {"tanh", {0.46970516596755817, 0.72703718624352005}},    {"coth", {0.62693726123883785, -0.97041023899188968}},
        {"sech", {1.1797254049993487, -0.2894683125259031}},     {"csch", {0.45871080008532984, -1.3262960832806395}},
        {"asin", {0.24573200610107972, 0.67033674298778974}},    {"acos", {1.3250643206938169, -0.67033674298778974}},
        {"atan", {0.480035181202844, 0.70168043215230994}},      {"asinh", {0.38559098731817491, 0.70890344096550527}},
        {"acosh", {0.67033674298778974, 1.3250643206938169}},    {"atanh", {0.19988189602962927, 0.63966976615851476}},
        {"exp", {1.0324289629116616, 0.86960291911404016}},      {"ln", {-0.27236358772083602, 1.1659045405098132}},
        {"sqrt", {0.72855243825904214, 0.48040467867538032}},    {"gamma", {0.30968625674374913, -0.8567877529392705}}};
    for (const auto& [name, want] : table) {
        t.expect(near(value(name + "(z)", z), want), name);
        // The symbolic parts at the same point.
        const auto p = complex_parts(read(name + "(z)"), "z", "x", "y");
        if (name == "gamma") {
            t.expect(!p, "no parts of gamma");
            continue;
        }
        const std::unordered_map<std::string, double> at{{"x", 0.3}, {"y", 0.7}};
        const auto re = p ? eval_double(p->re, at) : make_error<double>(MathError::undefined_value);
        const auto im = p ? eval_double(p->im, at) : make_error<double>(MathError::undefined_value);
        t.expect(re && im && near({*re, *im}, want, 1e-13), "the parts of " + name);
    }
    t.expect(near(value("z^(1/2 - i/4)", z), {0.92908935369487928, 0.70782833217250082}), "a complex power");
    t.expect(near(value("z^(-3)", z), {-2.1218582147689532, 0.78929025380294395}), "a negative power");
    t.expect(near(value("ln(z)", {-1.0, -0.0}), {0.0, std::numbers::pi}), "the cut belongs to the upper side");
    t.expect(near(value("conj(z)*z + arg(i) + re(z) + im(z) + abs(3 + 4*i)", z), {0.58 + (std::numbers::pi / 2) + 1.0 + 5.0, 0.0}), "conj");
    t.expect(eval_complex(read("1/z"), {{"z", 0.0}}) == std::unexpected(MathError::domain_error), "a pole");
    // Small, large and thin arguments; mpmath at 40 digits.
    const std::vector<std::tuple<std::string, C, C>> sizes{
        {"asinh", {-1e8, 0.0}, {-19.11382792451231, 0.0}},
        {"asinh", {1e-12, 0.0}, {1e-12, 0.0}},
        {"asin", {7e-17, 1.25e8}, {5.6e-25, 19.33697147582652}},
        {"asin", {1e200, 1.0}, {1.5707963267948966, 461.2101657793691}},
        {"acos", {-6.5e9, -3e-18}, {3.141592653589793, 23.288215194407947}},
        {"acos", {1.0, 1e-12}, {9.999999999999167e-07, -1.0000000000000834e-06}},
        {"acosh", {-8e7, -2e-18}, {18.890684373198102, -3.141592653589793}},
        {"atanh", {1e-17, 2e-17}, {1e-17, 2e-17}},
        {"atanh", {1.0, 1e-170}, {196.06630649477387, 0.7853981633974483}},
        {"atanh", {-3.0, 1e160}, {0.0, 1.5707963267948966}},
        {"atan", {1e9, 0.0}, {1.5707963257948967, 0.0}},
        {"atan", {1e-9, -1e200}, {1.5707963267948966, 0.0}},
        {"tan", {1.5707963268948966, 3.3333333333333335e-11}, {-9000003812.999168, 3000002859.7503233}},
        {"cot", {1.5707963268948966, 3.3333333333333335e-11}, {-9.999994704169715e-11, -3.3333333333333335e-11}},
        {"tanh", {1e-8, 1.57079633012823}, {90000000.04036883, -29999999.946174897}},
        {"coth", {-1e-13, -1.5707963267949299}, {-1e-13, -3.324545839879733e-14}},
        {"tanh", {-350.0, 1.0}, {-1.0, 0.0}}};
    for (const auto& [name, at, want] : sizes) {
        t.expect(std::abs(value(name + "(z)", at) - want) <= 1e-15 * std::abs(want), std::format("{} at {} {}", name, at.real(), at.imag()));
    }
    // On the cut below -i: from the right, whatever the sign of the zero, and like the exact form.
    const C right{std::numbers::pi / 2, -0.54930614433405485};
    t.expect(near(value("atan(-2*i)"), right) && near(value("atan(z)", {0.0, -2.0}), right) && near(value("atan(z)", {-0.0, -2.0}), right), "atan -2i");
    t.expect(cartesian_form(read("asinh(-2*i)")).and_then([](const Expr& f) { return eval_complex(f, {}); }).transform([](C v) { return near(v, value("asinh(-2*i)")); }) == true, "asinh -2i");
    t.expect(eval_complex(read("w"), {}) == std::unexpected(MathError::domain_error), "an unknown symbol");
    t.expect(eval_complex(read("foo(1)"), {}) == std::unexpected(MathError::domain_error), "an unknown function");
}

auto constants(TestContext& t) -> void {
    const auto form = [](std::string_view text) { return cartesian_form(read(text)); };
    t.expect(is_same(form("1/(1 + i)"), "1/2 - i/2"), "1/(1 + i)");
    t.expect(is_same(form("i^i"), "exp(-pi/2)"), "i^i");
    t.expect(is_same(form("sqrt(i)"), "2^(-1/2) + i*2^(-1/2)"), "sqrt i");
    t.expect(is_same(form("sqrt(-4)"), "2*i"), "sqrt -4");
    t.expect(is_same(form("sqrt(3 - 4*i)"), "2 - i"), "sqrt(3 - 4 i)");
    t.expect(is_same(form("ln(-1)"), "i*pi"), "ln -1");
    t.expect(is_same(form("ln(1 + i)"), "ln(2)/2 + i*pi/4"), "ln(1 + i)");
    t.expect(is_same(form("ln(-1 - i*3^(1/2))"), "ln(4)/2 - 2*i*pi/3"), "third quadrant");
    t.expect(is_same(form("exp(2*pi*i/3)"), "-1/2 + i*3^(1/2)/2"), "a cube root of 1");
    t.expect(is_same(form("exp(7*pi*i/4)"), "2^(-1/2) - i*2^(-1/2)"), "an eighth root of 1");
    t.expect(is_same(form("(-8)^(1/3)"), "1 + i*3^(1/2)"), "the principal cube root");
    t.expect(is_same(form("(1 + i)^8"), "16"), "(1 + i)^8");
    t.expect(is_same(form("sin(i)"), "i*sinh(1)") && is_same(form("cos(i)"), "cosh(1)"), "sin i");
    t.expect(is_same(form("asin(2)"), "pi/2 - i*ln(2 - 3^(1/2))"), "asin 2");
    t.expect(real_form(read("8^(1/2) - 2*2^(1/2)")) == Expr::integer(0) && is_same(real_form(read("(1/2)^(1/2)")), "2^(1/2)/2"), "radicals");
    t.expect(is_same(form("atanh(2)"), "ln(3)/2 + i*pi/2") && near(value("atanh(2)"), {0.54930614433405485, std::numbers::pi / 2}),
             "atanh 2, from above");
    t.expect(form("sqrt(a)") == std::unexpected(MathError::not_implemented), "the sign of a is not known");
    t.expect(form("1/(i^2 + 1)") == std::unexpected(MathError::division_by_zero), "1/0");
    for (const std::string_view pole : {"csch(0)", "coth(i - i)", "cot(pi)", "csc(2*pi)", "tan(pi/2)", "sec(3*pi/2)", "gamma(-1)"}) {
        t.expect(form(pole) == std::unexpected(MathError::division_by_zero), std::string(pole));
    }
    t.expect(form("(i^2 + 1)^0") == std::unexpected(MathError::undefined_value), "0^0");
    t.expect(prove_complex_zero(read("(1 + i)^4 + 4")) == Proof::yes, "(1 + i)^4 = -4");
    t.expect(prove_complex_zero(read("(a + i)^2 - a^2 - 2*i*a + 1")) == Proof::yes, "with a parameter");
    t.expect(prove_complex_zero(read("exp(i) - 1")) == Proof::no, "not 0");
}

auto parts(TestContext& t) -> void {
    const auto p = [](std::string_view text) { return complex_parts(read(text), "z", "x", "y"); };
    const auto cube = p("z^3");
    t.expect(cube && is_same(cube->re, "x^3 - 3*x*y^2") && is_same(cube->im, "3*x^2*y - y^3"), "z^3");
    const auto inverse = p("1/z");
    t.expect(inverse && is_same(inverse->re, "x/(x^2 + y^2)") && is_same(inverse->im, "-y/(x^2 + y^2)"), "1/z");
    const auto wave = p("exp(i*z)");
    t.expect(wave && is_same(wave->re, "exp(-y)*cos(x)") && is_same(wave->im, "exp(-y)*sin(x)"), "exp(i z)");
    const auto affine = p("(a + i*b)*z");
    t.expect(affine && is_same(affine->re, "a*x - b*y") && is_same(affine->im, "a*y + b*x"), "real parameters");
    const auto size = p("abs(z)^2");
    t.expect(size && is_same(size->re, "x^2 + y^2") && is_same(size->im, "0"), "|z|^2");
    const auto log = p("ln(z)");
    t.expect(log && eval_double(log->im, {{"x", -1.0}, {"y", 0.0}}) == std::unexpected(MathError::domain_error), "no value on the cut");
    t.expect(p("ln(z^2)").has_value() && !complex_parts(read("z"), "z", "x", "x") && !complex_parts(read("z"), "i", "x", "y"), "names");
}

auto analytic(TestContext& t) -> void {
    const auto cr = [](std::string_view u, std::string_view v) {
        const auto r = cauchy_riemann(read(u), read(v), "x", "y");
        return r ? r->holds : Proof::undecided;
    };
    t.expect(cr("x^2 - y^2", "2*x*y") == Proof::yes, "z^2");
    t.expect(cr("exp(x)*cos(y)", "exp(x)*sin(y)") == Proof::yes, "exp z");
    t.expect(cr("x^2 - y^2", "-2*x*y") == Proof::no, "the conjugate of z^2");
    t.expect(cr("x/(x^2+y^2)", "-y/(x^2+y^2)") == Proof::yes, "1/z");
    const auto differences = cauchy_riemann(read("x"), read("-y"), "x", "y");
    t.expect(differences && is_same(differences->first, "2") && is_same(differences->second, "0"), "conj z");
    t.expect(is_holomorphic(read("z^2*exp(z) + 1/z"), "z") == Proof::yes, "a product");
    t.expect(is_holomorphic(read("conj(z)"), "z") == Proof::no, "conj");
    t.expect(is_holomorphic(read("z*conj(z)"), "z") == Proof::no, "|z|^2");
    t.expect(is_holomorphic(read("conj(conj(z)^2)"), "z") == Proof::yes, "a reflection");
    t.expect(is_holomorphic(read("ln(z)"), "z") == Proof::yes, "ln");
}

auto harmonic(TestContext& t) -> void {
    const auto conjugate = [](std::string_view u) { return harmonic_conjugate(read(u), "x", "y"); };
    t.expect(is_harmonic(read("x^3 - 3*x*y^2"), "x", "y") == Proof::yes, "Re z^3");
    t.expect(is_harmonic(read("x^2 + y^2"), "x", "y") == Proof::no, "not harmonic");
    t.expect(is_same(conjugate("x^2 - y^2"), "2*x*y"), "2 x y");
    t.expect(is_same(conjugate("exp(x)*cos(y)"), "exp(x)*sin(y)"), "exp");
    t.expect(is_same(conjugate("x^3 - 3*x*y^2 + 2*x - y"), "3*x^2*y - y^3 + 2*y + x"), "a cubic");
    t.expect(conjugate("x^2 + y^2") == std::unexpected(MathError::domain_error), "refused");
    const auto complete = [](std::string_view u) { return holomorphic_completion(read(u), "x", "y", "z"); };
    t.expect(is_same(complete("x^2 - y^2 + 5"), "z^2 + 5"), "z^2 + 5");
    t.expect(is_same(complete("exp(x)*cos(y)"), "exp(z)"), "exp z");
    t.expect(is_same(complete("2*x*y"), "-i*z^2"), "-i z^2");
    t.expect(is_same(complete("sin(x)*cosh(y)"), "sin(z)"), "sin z");
    t.expect(complete("x*y^2") == std::unexpected(MathError::domain_error), "not a real part");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.complex_expressions")
        .test("values", values)
        .test("constants", constants)
        .test("parts", parts)
        .test("analytic", analytic)
        .test("harmonic", harmonic)
        .run();
}
