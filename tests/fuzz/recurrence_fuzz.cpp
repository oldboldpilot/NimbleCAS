// Fuzz tests for nimblecas.recurrence (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The reference is the recurrence itself: its terms are computed one after another in big
// rationals, and the characteristic polynomial, the closed form and the generating function
// must all agree with them.

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.ratpoly;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.fuzz_exact.values;
import nimblecas.ratpoly;
import nimblecas.recurrence;
import nimblecas.symbolic;

using namespace nimblecas;

namespace {

using Values = std::vector<Rational>;

auto widen(const Rational& r) -> BigRational {
    return to_bigratpoly(RationalPoly::constant(r)).coefficient(0);
}

auto terms(const Values& c, const Values& initial, std::size_t count) -> std::vector<BigRational> {
    std::vector<BigRational> a;
    for (const Rational& v : initial) {
        a.push_back(widen(v));
    }
    while (a.size() < count) {
        BigRational next;
        auto back = a.rbegin();
        for (const Rational& weight : c) {
            next = next.add(widen(weight).multiply(*back++));
        }
        a.push_back(next);
    }
    return a;
}

// The recurrence whose characteristic roots are the given ones: c = -(low coefficients).
auto from_roots(const Values& roots) -> std::optional<Values> {
    std::vector<BigRational> poly{BigRational::from_int(1)};  // highest degree first
    for (const Rational& r : roots) {
        poly.push_back(BigRational{});
        for (auto it = poly.rbegin(); std::next(it) != poly.rend(); ++it) {
            *it = it->subtract(widen(r).multiply(*std::next(it)));
        }
    }
    Values c;
    for (const BigRational& v : poly | std::views::drop(1)) {
        auto narrow = to_ratpoly(BigRationalPoly::constant(v.negate()));
        if (!narrow) {
            return std::nullopt;
        }
        c.push_back(narrow->coefficient(0));
    }
    return c;
}

// q(x) * sum a_n x^n = p(x), term by term.
auto generates(const Values& c, const Values& initial) -> fuzz::Verdict {
    const auto got = generating_function(c, initial);
    if (c.empty() || c.size() != initial.size()) {
        return !got && got == std::unexpected(MathError::domain_error)
                   ? fuzz::pass()
                   : fuzz::Verdict{"a bad shape was accepted"};
    }
    if (!got) {
        return fuzz::skip();
    }
    const std::size_t count = 2 * c.size() + 4;
    const auto a = terms(c, initial, count);
    for (std::size_t n = 0; n < count; ++n) {
        BigRational sum;
        for (std::size_t j = 0; j <= std::min(n, c.size()); ++j) {
            const Rational q = got->denominator.coefficient(static_cast<std::int64_t>(j));
            sum = sum.add(widen(q).multiply(a.at(n - j)));
        }
        const BigRational want =
            widen(got->numerator.coefficient(static_cast<std::int64_t>(n)));
        if (!(sum == want)) {
            return std::format("Q G differs from P at x^{}", n);
        }
    }
    return fuzz::pass();
}

auto closed(const Values& c, const Values& initial) -> fuzz::Verdict {
    const auto got = closed_form(c, initial);
    if (!got) {
        return fuzz::skip();
    }
    const std::size_t count = c.size() + 6;
    const auto a = terms(c, initial, count);
    for (std::size_t n = 0; n < count; ++n) {
        const Expr at = substitute(*got, Expr::symbol("n"),
                                   Expr::integer(static_cast<std::int64_t>(n)));
        const auto value = fuzz::exact_value(at, BigRational{}, BigRational{});
        if (!value) {
            // 0^0 has no value for the oracle; it arises only from a zero root at n = 0.
            if (n == 0) {
                continue;
            }
            return std::format("no value at n = {}: {}", n, got->to_string());
        }
        if (!(*value == a.at(n))) {
            return std::format("a({}) differs: {}", n, got->to_string());
        }
    }
    return fuzz::pass();
}

// A recurrence built from rational roots: they must be found, and the closed form must exist
// unless zero is a repeated root.
auto planted(const Values& roots, const Values& values) -> fuzz::Verdict {
    const auto c = from_roots(roots);
    if (!c) {
        return fuzz::skip();
    }
    const auto split = all_roots_rational(*c);
    if (!split) {
        return fuzz::skip();
    }
    if (!*split) {
        return "the planted roots are not all rational";
    }
    const auto found = characteristic_roots(*c);
    if (!found) {
        return "no roots";
    }
    std::size_t total = 0;
    for (const auto& [root, multiplicity] : *found) {
        if (std::ranges::count(roots, root) != multiplicity) {
            return std::format("multiplicity of {}", root.to_string());
        }
        total += static_cast<std::size_t>(multiplicity);
    }
    if (total != roots.size()) {
        return "a root is missing";
    }
    Values initial(values);
    initial.resize(roots.size(), Rational::from_int(1));
    return closed(*c, initial);
}

// det(x - companion) = x^k - c_0 x^{k-1} - ...: checked at a point.
auto polynomial(const Values& c, const Rational& x) -> fuzz::Verdict {
    const auto got = characteristic_polynomial(c);
    if (!got) {
        return c.empty() || got == std::unexpected(MathError::overflow) ? fuzz::pass()
                                                               : fuzz::Verdict{"refused"};
    }
    BigRational want = BigRational::from_int(1);
    for (const Rational& weight : c) {
        want = want.multiply(widen(x)).subtract(widen(weight));
    }
    BigRational value;
    for (std::int64_t i = got->degree(); i >= 0; --i) {
        value = value.multiply(widen(x)).add(widen(got->coefficient(i)));
    }
    return value == want ? fuzz::pass() : fuzz::Verdict{"wrong value"};
}

auto roots_size(const Values& c) -> Result<std::size_t> {
    return characteristic_roots(c).transform(
        &std::vector<std::pair<Rational, std::int64_t>>::size);
}

auto closed_text(const Values& c, const Values& initial) -> Result<std::string> {
    return closed_form(c, initial).transform(&Expr::to_string);
}

auto generating_text(const Values& c, const Values& initial) -> Result<std::string> {
    return generating_function(c, initial).transform([](const GeneratingFunction& g) {
        return g.numerator.to_string() + " / " + g.denominator.to_string();
    });
}

auto split_of(const Values& c) -> Result<bool> { return all_roots_rational(c); }

auto polynomial_text(const Values& c) -> Result<std::string> {
    return characteristic_polynomial(c).transform(
        [](const RationalPoly& p) { return p.to_string(); });
}

}  // namespace

auto main() -> int {
    const auto any = fuzz::vectors_of(
        fuzz::mixed(fuzz::small_rationals(4), fuzz::rationals(), 0.2), 0, 5);
    const auto small = fuzz::vectors_of(fuzz::small_rationals(4), 1, 4);
    const auto long_ones = fuzz::mixed(any, fuzz::vectors_of(fuzz::small_rationals(2), 30, 70),
                                       0.03);
    const auto roots = fuzz::vectors_of(fuzz::small_rationals(3), 1, 5);
    return fuzz::Suite("fuzz: nimblecas.recurrence", 200)
        .function("characteristic_polynomial", polynomial_text, long_ones)
        .function("characteristic_roots", roots_size, long_ones)
        .function("all_roots_rational", split_of, long_ones)
        .function("closed_form", closed_text, long_ones, long_ones)
        .function("generating_function", generating_text, long_ones, long_ones)
        .law("polynomial", polynomial, any, fuzz::small_rationals(5))
        .law("generates", generates, any, any)
        .law("closed", closed, small, small)
        .law("planted", planted, roots, roots)
        .run();
}
