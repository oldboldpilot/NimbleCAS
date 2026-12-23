// Fuzz tests for nimblecas.infinite_products (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.complex_expressions;
import nimblecas.fuzz;
import nimblecas.infinite_products;

using namespace nimblecas;
using std::numbers::pi;

namespace {

using C = std::complex<double>;
using fuzz::Verdict;
using Codes = std::vector<std::int64_t>;

auto num(std::int64_t n) -> Expr { return Expr::integer(n); }
const Expr kN = Expr::symbol("n");

// (n^2 + a n + b)(n + c)/((n^2 + d n + e)(n + a + c - d)): the closed form is the value of the product.
auto closed_form(const Codes& c, std::int64_t from) -> Verdict {
    const auto quadratic = [](std::int64_t p, std::int64_t q) { return Expr::sum({Expr::power(kN, num(2)), Expr::product({num(p), kN}), num(q)}); };
    const auto linear = [](std::int64_t p) { return Expr::sum({kN, num(p)}); };
    const Expr f = Expr::product({quadratic(c.at(0), c.at(1)), linear(c.at(2)), Expr::power(quadratic(c.at(3), c.at(4)), num(-1)), Expr::power(linear(c.at(0) + c.at(2) - c.at(3)), num(-1))});
    const auto exact = rational_product(f, "n", from);
    const auto value = infinite_product([&](std::int64_t n) { return eval_complex(f, {{"n", static_cast<double>(n)}}).value_or(C{std::nan(""), 0.0}); }, from);
    if (!exact || !value) {
        // The numerical one has no value for a pole that a zero cancels, and stops at a zero before a pole.
        return exact || !value || value->value == 0.0 || exact == std::unexpected(MathError::not_implemented) || exact == std::unexpected(MathError::overflow) ? fuzz::skip() : Verdict{"refused: " + f.to_string()};
    }
    const auto v = eval_complex(*exact, {});
    if (!v) {
        return fuzz::skip();  // gamma of a complex number stays in the form
    }
    return std::abs(*v - value->value) <= 1e-7 * (1 + std::abs(*v)) ? fuzz::pass() : Verdict{f.to_string() + " gives " + exact->to_string()};
}
// The same with one parameter: the product of 1 - (p/q)^2/n^2 is sin(pi p/q)/(pi p/q).
auto sines(std::int64_t p, std::int64_t q, bool plus) -> Verdict {
    const double x = pi * static_cast<double>(p) / static_cast<double>(q);
    const auto r = rational_product(Expr::sum({num(1), Expr::product({*Expr::rational(plus ? p * p : -p * p, q * q), Expr::power(kN, num(-2))})}), "n", 1);
    const auto v = r.and_then([](const Expr& e) { return eval_complex(e, {}); });
    const double want = plus ? std::sinh(x) / x : std::sin(x) / x;
    return v && std::abs(*v - want) <= 1e-9 * (1 + std::abs(want)) ? fuzz::pass() : Verdict{r ? r->to_string() : std::string{"refused"}};
}
// The product of (1 + a/n) exp(-a/n) is exp(-gamma a)/gamma(1 + a), up to a few times the estimated error.
auto error_holds(double a) -> bool {
    const double want = std::exp(-std::numbers::egamma * a) / std::tgamma(1.0 + a);
    const auto p = infinite_product([&](std::int64_t n) { const double x = a / static_cast<double>(n); return C{(1.0 + x) * std::exp(-x), 0.0}; }, 1);
    return p.transform([&](const ProductValue& v) { return std::abs(v.value - want) <= 4.0 * v.error; }) == true;
}
auto errors(double a) -> Verdict {
    return error_holds(a) && error_holds(0.1 * a) && error_holds(0.01 * a) ? fuzz::pass() : Verdict{"the error"};
}
auto elementary(C z, std::int64_t which) -> Verdict {
    static const std::array<std::pair<std::string, std::function<C(C)>>, 4> table{{{"sin", [](C a) { return std::sin(a); }}, {"cos", [](C a) { return std::cos(a); }}, {"sinh", [](C a) { return std::sinh(a); }}, {"cosh", [](C a) { return std::cosh(a); }}}};
    const auto& [name, f] = table.at(static_cast<std::size_t>(which));
    const auto p = elementary_product(name, "z", "n");
    const auto first = p.and_then([&](const ElementaryProduct& e) { return eval_complex(e.first, {{"z", z}}); });
    const auto v = p.and_then([&](const ElementaryProduct& e) {
        return infinite_product([&](std::int64_t n) { return eval_complex(e.factor, {{"z", z}, {"n", static_cast<double>(n)}}).value_or(C{}); }, e.from);
    });
    return first && v && std::abs(*first * v->value - f(z)) <= 1e-7 * (1 + std::abs(f(z))) ? fuzz::pass() : Verdict{name};
}
// E_p by its definition, and the product with the zeros 1, -1, 2, -2, ... and p = 1, which is sin(pi z)/(pi z).
auto canonical(C z, std::int64_t p) -> Verdict {
    C sum{};
    for (std::int64_t k = 1; k <= p; ++k) {
        sum += std::pow(z, static_cast<int>(k)) / static_cast<double>(k);
    }
    const C want = (1.0 - z) * std::exp(sum);
    const auto factor = weierstrass_factor(z, static_cast<std::size_t>(p));
    if (!factor || std::abs(*factor - want) > 1e-12 * (1 + std::abs(want)) * std::exp(std::abs(sum))) {
        return "E_p";
    }
    const auto both = [&](double sign) { return canonical_product([&](std::int64_t n) { return C{sign * static_cast<double>(n), 0.0}; }, 1, z); };
    const auto up = both(1.0);
    const auto down = both(-1.0);
    const C sine = z == 0.0 ? C{1.0, 0.0} : std::sin(pi * z) / (pi * z);
    return up && down && std::abs(up->value * down->value - sine) <= 1e-7 * (1 + std::abs(sine)) ? fuzz::pass() : Verdict{"the sine"};
}
auto blaschke(const std::vector<C>& zeros, C z, double angle) -> Verdict {
    const auto on_circle = blaschke_product(zeros, std::polar(1.0, angle));
    const auto inside = blaschke_product(zeros, z);
    if (!on_circle || !inside) {
        return "refused";
    }
    if (std::abs(std::abs(*on_circle) - 1.0) > 1e-9 || std::abs(*inside) > 1.0 + 1e-12) {
        return "the size";
    }
    return std::ranges::all_of(zeros, [&](C a) { return std::abs(blaschke_product(zeros, a).value_or(1.0)) < 1e-12; }) ? fuzz::pass() : Verdict{"a zero"};
}

}  // namespace

auto main() -> int {
    const auto disc = fuzz::complex_of(fuzz::reals(-0.7, 0.7), fuzz::reals(-0.7, 0.7));
    const auto plane = fuzz::complex_of(fuzz::reals(-3.0, 3.0), fuzz::reals(-3.0, 3.0));
    return fuzz::Suite("infinite_products", 12)
        .function("rational_product, infinite_product", closed_form, fuzz::vectors_of(fuzz::integers(-4, 6), 5, 5), fuzz::integers(1, 6))
        .law("rational_product with a parameter", sines, fuzz::integers(1, 12), fuzz::integers(1, 6), fuzz::one_of(std::vector<bool>{false, true}))
        .law("the error of infinite_product", errors, fuzz::reals(-0.9, 5.0))
        .function("elementary_product", elementary, plane, fuzz::integers(0, 3))
        .function("weierstrass_factor, canonical_product", canonical, plane, fuzz::integers(0, 6))
        .function("blaschke_product", blaschke, fuzz::vectors_of(disc, 0, 5), disc, fuzz::reals(0.0, 6.3))
        .function("infinite_product", [](double a, double b) { return infinite_product([&](std::int64_t n) { return C{1.0 + a / std::pow(static_cast<double>(n), 2), b}; }, 1).transform([](const ProductValue& v) { return v.value; }); },
                  fuzz::any_real(), fuzz::one_of(std::vector<double>{0.0, 1e-3}))
        .function("canonical_product", [](C z, std::int64_t p) { return canonical_product([](std::int64_t n) { return C{static_cast<double>(n * n), 0.0}; }, static_cast<std::size_t>(p), z).transform([](const ProductValue& v) { return v.value; }); },
                  plane, fuzz::integers(0, 3))
        .run();
}
