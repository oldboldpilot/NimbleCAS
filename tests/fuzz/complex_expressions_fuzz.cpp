// Fuzz tests for nimblecas.complex_expressions (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.tensor_algebra;
import nimblecas.tensor_algebra.zero;
import nimblecas.evalnum;
import nimblecas.expr_operators;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.complex_expressions;

using namespace nimblecas;

namespace {

using C = std::complex<double>;
using fuzz::Verdict;
using Codes = std::vector<std::int64_t>;

auto num(std::int64_t n) -> Expr { return Expr::integer(n); }
const Expr kZ = Expr::symbol("z");
const Expr kI = Expr::symbol("i");

// The inverse functions of the standard library fail for large arguments; those of the module have the
// law inverse_functions.
auto inverse(std::string name) -> std::function<C(C)> {
    return [f = Expr::apply(std::move(name), {kZ})](C a) { return eval_complex(f, {{"z", a}}).value_or(C{std::nan(""), 0.0}); };
}

// An expression in z and i from a list of operations on what was built so far, and its value
// computed beside it with the standard library.
struct Built {
    Expr e = kZ;
    C value;
};
auto build(const Codes& codes, C z, bool with_conjugates) -> Built {
    static const std::vector<std::pair<std::string, std::function<C(C)>>> calls{
        {"exp", [](C a) { return std::exp(a); }},   {"sin", [](C a) { return std::sin(a); }},
        {"cos", [](C a) { return std::cos(a); }},   {"sinh", [](C a) { return std::sinh(a); }},
        {"cosh", [](C a) { return std::cosh(a); }}, {"tan", [](C a) { return std::tan(a); }},
        {"tanh", [](C a) { return std::tanh(a); }}, {"ln", [](C a) { return std::log(a); }},
        {"sqrt", [](C a) { return std::sqrt(a); }}, {"atan", inverse("atan")},
        {"asin", inverse("asin")}, {"acosh", inverse("acosh")}};
    Built b{kZ, z};
    for (const std::int64_t code : codes) {
        const std::int64_t k = code % 7 - 3;
        const C ki{static_cast<double>(k), 1.0};
        switch (code / 7 % 6) {
            case 0: b = {b.e + num(k) + kI, b.value + ki}; break;
            case 1: b = {b.e * (num(k) + kI), b.value * ki}; break;
            case 2: b = {b.e * kZ, b.value * z}; break;
            case 3: b = {Expr::power(b.e, num(-1)), 1.0 / b.value}; break;
            case 4: b = {Expr::power(b.e, num(2)), b.value * b.value}; break;
            default:
                if (with_conjugates && k == 0) {
                    b = {Expr::apply("conj", {b.e}), std::conj(b.value)};
                } else {
                    const auto& [name, f] = calls.at(static_cast<std::size_t>(code / 42) % calls.size());
                    b = {Expr::apply(name, {b.e}), f(b.value)};
                }
        }
    }
    return b;
}
auto codes(std::size_t n) -> fuzz::Domain<Codes> { return fuzz::vectors_of(fuzz::integers(0, 503), 0, n); }
auto points() -> fuzz::Domain<C> {
    return {.draw = [](fuzz::Source& s) {
        const double re = 3.0 * s.unit() - 1.5;
        const double im = 3.0 * s.unit() - 1.5;
        return C{re, im};
    }};
}
auto tame(C v) -> bool { return std::isfinite(std::abs(v)) && std::abs(v) < 1e5 && std::abs(v) > 1e-5; }
auto close(C a, C b) -> bool { return std::abs(a - b) <= 1e-7 * (1.0 + std::abs(b)); }

// A point whose parts have any size and sign, or are 0, 1 or nearly 1.
auto wide_points() -> fuzz::Domain<C> {
    return {.draw = [](fuzz::Source& s) {
        const auto part = [&] {
            const double size = std::pow(10.0, 18.0 * s.unit() - 9.0);
            const double kind = s.unit();
            const double x = kind < 0.6 ? size : kind < 0.7 ? 0.0 : kind < 0.8 ? 1.0 : 1.0 + 1e-3 * size / 1e9;
            return s.unit() < 0.5 ? -x : x;
        };
        const double re = part();
        return C{re, part()};
    }};
}
// f(g(z)) = z for the inverse g, whose value lies in the principal strip: that is one value only.
auto inverse_functions(C z) -> Verdict {
    constexpr double pi = std::numbers::pi;
    struct Case {
        std::string name;
        std::function<C(C)> forward;
        std::function<bool(C)> principal;
        bool steep;  // near its limits the inverse says little about z
    };
    static const std::vector<Case> cases{
        {"asin", [](C w) { return std::sin(w); }, [](C w) { return std::abs(w.real()) <= pi / 2; }, false},
        {"acos", [](C w) { return std::cos(w); }, [](C w) { return w.real() >= 0.0 && w.real() <= pi; }, false},
        {"asinh", [](C w) { return std::sinh(w); }, [](C w) { return std::abs(w.imag()) <= pi / 2; }, false},
        {"acosh", [](C w) { return std::cosh(w); }, [](C w) { return w.real() >= 0.0 && std::abs(w.imag()) <= pi; }, false},
        {"atan", [](C w) { return std::sin(w) / std::cos(w); }, [](C w) { return std::abs(w.real()) <= pi / 2; }, true},
        {"atanh", [](C w) { return std::sinh(w) / std::cosh(w); }, [](C w) { return std::abs(w.imag()) <= pi / 2; }, true}};
    for (const Case& f : cases) {
        const auto w = eval_complex(Expr::apply(f.name, {kZ}), {{"z", z}});
        if (!w) {
            const C pole = f.name == "atan" ? z * z + 1.0 : z * z - 1.0;
            if (f.steep && pole == 0.0) {
                continue;
            }
            return f.name + " is refused";
        }
        // The value of acos near 0 and those of cosh have the error of 1.
        const double scale = std::abs(z) + (f.name.starts_with("ac") ? 1.0 : 0.0) + (f.steep ? std::norm(z) : 0.0);
        const bool back = w.transform([&](C v) { return f.principal(v) && std::abs(f.forward(v) - z) <= 1e-13 * scale; }).value_or(false);
        if (!back) {
            return f.name + " is wrong";
        }
    }
    return fuzz::pass();
}

// tan and tanh as quotients, at any distance from their zeros and poles.
auto tangents(std::int64_t quarter, C far, double lg) -> Verdict {
    const C d = far * std::pow(10.0, lg);
    const C x = static_cast<double>(quarter) * std::numbers::pi / 2 + d;
    const C y{d.real(), static_cast<double>(quarter) * std::numbers::pi / 2 + d.imag()};
    const std::vector<std::tuple<std::string, C, C>> cases{
        {"tan", x, std::sin(x) / std::cos(x)},
        {"cot", x, std::cos(x) / std::sin(x)},
        {"tanh", y, std::sinh(y) / std::cosh(y)},
        {"coth", y, std::cosh(y) / std::sinh(y)}};
    for (const auto& [name, at, want] : cases) {
        const auto v = eval_complex(Expr::apply(name, {kZ}), {{"z", at}});
        if (!v.transform([&](C w) { return std::abs(w - want) <= 1e-13 * std::abs(want); }).value_or(false)) {
            return name + " is wrong";
        }
    }
    return fuzz::pass();
}

auto values_match(const Codes& c, C z) -> Verdict {
    const Built b = build(c, z, true);
    if (!tame(b.value)) {
        return fuzz::skip();
    }
    const auto v = eval_complex(b.e, {{"z", z}});
    return v && close(*v, b.value) ? fuzz::pass() : Verdict{b.e.to_string()};
}

// The symbolic parts have the values of the real and the imaginary part, on every principal branch.
auto parts_match(const Codes& c, C z) -> Verdict {
    const Built b = build(c, z, true);
    const auto p = complex_parts(b.e, "z", "x", "y");
    if (!p || !tame(b.value)) {
        return fuzz::skip();
    }
    const std::unordered_map<std::string, double> at{{"x", z.real()}, {"y", z.imag()}};
    const auto re = eval_double(p->re, at);
    const auto im = eval_double(p->im, at);
    if (!re || !im) {
        return fuzz::skip();  // on a cut, or an intermediate value out of range
    }
    return close({*re, *im}, b.value) ? fuzz::pass() : Verdict{b.e.to_string() + " gives " + p->re.to_string() + " ; " + p->im.to_string()};
}

// A constant and its Cartesian form have the same value, and their difference is never called nonzero.
auto constant_form(const Codes& c, std::int64_t re, std::int64_t im) -> Verdict {
    const C z{static_cast<double>(re), static_cast<double>(im)};
    const Expr start = num(re) + kI * num(im);
    const Built b = build(c, z, true);
    const Expr e = substitute(b.e, kZ, start);
    const auto form = cartesian_form(e);
    const auto v = eval_complex(e, {});
    if (!form || !v || !tame(*v)) {
        return fuzz::skip();
    }
    const auto w = eval_complex(*form, {});
    if (!w) {
        return fuzz::skip();  // cosh(1054) is out of range where the tanh is not
    }
    if (!close(*w, *v)) {
        // asin(sinh(11 + 7 i)) as a logarithm loses every digit in double precision: the bounds on the
        // rounding error tell that from a wrong form.
        const auto p = complex_parts(*form);
        const auto a = p ? enclose(p->re, {}) : make_error<Enclosure>(MathError::undefined_value);
        const auto b = p ? enclose(p->im, {}) : make_error<Enclosure>(MathError::undefined_value);
        if (!a || !b || a->radius + b->radius > 1e-8 * (1.0 + std::abs(*v))) {
            return fuzz::skip();
        }
        return e.to_string() + " gives " + form->to_string();
    }
    return prove_complex_zero(e - *form) == Proof::no ? Verdict{"the difference is called nonzero"} : fuzz::pass();
}

// Polynomials in z are holomorphic with harmonic parts; one with a term c conj(z) is not.
auto holomorphic(const Codes& a, const Codes& b, std::int64_t c) -> Verdict {
    const Expr x = Expr::symbol("x");
    const Expr y = Expr::symbol("y");
    Expr f = num(0);
    for (const auto& [n, p, q] : std::views::zip(std::views::iota(0), a, b)) {
        f = f + (num(p) + kI * num(q)) * (n == 0 ? num(1) : Expr::power(kZ, num(n)));
    }
    if (is_holomorphic(f, "z") != Proof::yes || (c != 0 && is_holomorphic(f + num(c) * Expr::apply("conj", {kZ}), "z") != Proof::no)) {
        return "is_holomorphic";
    }
    const auto p = complex_parts(f, "z", "x", "y");
    const auto cr = p ? cauchy_riemann(p->re, p->im, "x", "y") : make_error<CauchyRiemann>(MathError::undefined_value);
    if (!cr || cr->holds != Proof::yes || is_harmonic(p->re, "x", "y") != Proof::yes ||
        is_harmonic(p->re + num(c) * x * x, "x", "y") != (c == 0 ? Proof::yes : Proof::no)) {
        return "the parts";
    }
    const auto v = harmonic_conjugate(p->re, "x", "y");
    const auto off = v ? constant_in(*v - p->im, "x") : std::nullopt;
    if (!off || !constant_in(*off, "y")) {
        return "the conjugate differs by more than a constant";
    }
    const auto g = holomorphic_completion(p->re, "x", "y", "z");
    if (!g) {
        return "no completion";
    }
    // f - g is i times a constant.
    const auto d1 = eval_complex(f - *g, {{"z", {0.3, 0.4}}});
    const auto d2 = eval_complex(f - *g, {{"z", {-0.7, 0.9}}});
    return d1 && d2 && std::abs(*d1 - *d2) < 1e-9 && std::abs(d1->real()) < 1e-9 ? fuzz::pass() : Verdict{"the completion"};
}

// (p/q)^(m/n) less its square root squared is 0, and the form has the value of the power.
auto radicals(std::int64_t p, std::int64_t q, std::int64_t m, std::int64_t n) -> Verdict {
    const auto power = [&](std::int64_t d) { return Expr::power(*Expr::rational(p, q), *Expr::rational(m, d)); };
    const auto form = real_form(power(n));
    const auto v = form ? eval_double(*form, "x", 0.0) : make_error<double>(MathError::undefined_value);
    const double want = std::pow(static_cast<double>(p) / static_cast<double>(q), static_cast<double>(m) / static_cast<double>(n));
    if (!v || std::abs(*v - want) > 1e-10 * want) {
        return "the value";
    }
    return real_form(power(2 * n) * power(2 * n) - power(n)) == num(0) ? fuzz::pass() : Verdict{"not seen to be 0"};
}

}  // namespace

auto main() -> int {
    const auto trees = fuzz::expressions(2);
    const auto small = fuzz::integers(-4, 4);
    return fuzz::Suite("complex_expressions", 60)
        .function("eval_complex", values_match, codes(6), points())
        .law("eval_complex of inverse functions", inverse_functions, wide_points())
        .law("eval_complex of tangents", tangents, fuzz::integers(-9, 9), points(), fuzz::reals(-13.0, 0.0))
        .function("complex_parts", parts_match, codes(4), points())
        .law("cartesian_form, prove_complex_zero", constant_form, codes(3), small, small)
        .function("is_holomorphic, cauchy_riemann, is_harmonic, harmonic_conjugate, holomorphic_completion", holomorphic,
             fuzz::vectors_of(small, 1, 5), fuzz::vectors_of(small, 1, 5), small)
        .function("real_form", radicals, fuzz::integers(1, 60), fuzz::integers(1, 60), fuzz::integers(-7, 7), fuzz::integers(1, 6))
        .function("cartesian_form of any expression", [](const Expr& e) { return cartesian_form(e); }, fuzz::expressions(2))
        .function("prove_complex_zero", [](const Expr& e) { return prove_complex_zero(e).transform([](Proof p) { return static_cast<int>(p); }); }, trees)
        .function("cauchy_riemann", [](const Expr& u, const Expr& v) { return cauchy_riemann(u, v, "x", "y").transform([](const CauchyRiemann& c) { return c.first; }); }, trees, trees)
        .function("is_harmonic", [](const Expr& u) { return is_harmonic(u, "x", "y").transform([](Proof p) { return static_cast<int>(p); }); }, trees)
        .function("harmonic_conjugate", [](const Expr& u) { return harmonic_conjugate(u, "x", "y"); }, trees)
        .function("holomorphic_completion", [](const Expr& u) { return holomorphic_completion(u, "x", "y", "z"); }, trees)
        .run();
}
